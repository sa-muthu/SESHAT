import argparse
import csv
import logging
import math
import os
import re
import shutil
import subprocess
import sys
import textwrap
import warnings
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

try:
    import numpy as np
    from Bio import SeqIO
except ImportError as _import_err:
    _PKG_NAMES = {"Bio": "biopython", "numpy": "numpy"}
    _missing = _PKG_NAMES.get(_import_err.name, _import_err.name or "numpy or biopython")
    print(f"\nMissing package: {_missing}  (pip install {_missing})")
    sys.exit(1)

warnings.filterwarnings("ignore")

VERSION = "1.0.0"
BANNER = textwrap.dedent(
            """ \n
            System for Evaluating Sequence Homology and Amplicon Targeting \n"""
            + VERSION + "\n"
        )

NN_PARAMS_SL98: Dict[str, Tuple[float, float]] = {
    "AA": (-7.9, -22.2),  "TT": (-7.9, -22.2),
    "AT": (-7.2, -20.4),  "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7),  "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4),  "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0),  "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2),  "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2), "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9),  "CC": (-8.0, -19.9),
}
INIT_GC_SL98 = (0.1, -2.8)
INIT_AT_SL98 = (2.3, 4.1)
R_GAS = 1.987
C_T_OLIGO = 250e-9

IUPAC_EXPAND: Dict[str, Set[str]] = {
    "A": {"A"}, "C": {"C"}, "G": {"G"}, "T": {"T"}, "U": {"T"},
    "R": {"A", "G"}, "Y": {"C", "T"}, "S": {"G", "C"},
    "W": {"A", "T"}, "K": {"G", "T"}, "M": {"A", "C"},
    "B": {"C", "G", "T"}, "D": {"A", "G", "T"},
    "H": {"A", "C", "T"}, "V": {"A", "C", "G"},
    "N": {"A", "C", "G", "T"}, "-": {"-"},
}

IUPAC_COLLAPSE: Dict[frozenset, str] = {
    frozenset({"A", "G"}): "R",
    frozenset({"C", "T"}): "Y",
    frozenset({"G", "C"}): "S",
    frozenset({"A", "T"}): "W",
    frozenset({"G", "T"}): "K",
    frozenset({"A", "C"}): "M",
    frozenset({"C", "G", "T"}): "B",
    frozenset({"A", "G", "T"}): "D",
    frozenset({"A", "C", "T"}): "H",
    frozenset({"A", "C", "G"}): "V",
    frozenset({"A", "C", "G", "T"}): "N",
}

COMPLEMENT_TABLE = str.maketrans(
    "ACGTRYSWKMBDHVNacgtryswkmbdhvn",
    "TGCAYRSWMKVHDBNtgcayrswmkvhdbn",
)

GENE_PRIORITY: Dict[str, int] = {
    "cytb": 100, "cytochrome_b": 100, "cob": 100,
    "12S_rRNA": 90, "12S": 90, "s-rRNA": 90,
    "16S_rRNA": 85, "16S": 85, "l-rRNA": 85,
    "COX1": 80, "cox1": 80, "co1": 80,
    "COX2": 70, "COX3": 68,
    "ND1": 60, "ND2": 59, "ND3": 58, "ND4": 57,
    "ND4L": 56, "ND5": 55, "ND6": 54,
    "ATP6": 50, "ATP8": 49,
    "D-loop": 30,
}

D_PRIMER_LEN_MIN  = 18
D_PRIMER_LEN_MAX  = 25
D_AMPLICON_MIN    = 80
D_AMPLICON_MAX    = 150
D_TM_MIN          = 52.0
D_TM_MAX          = 68.0
D_GC_MIN          = 35.0
D_GC_MAX          = 65.0
D_MAX_DEGENERATE  = 2
D_MIN_TAXA_COV    = 0.90
D_MAX_GAP_FRAC    = 0.20

ENTROPY_CONSERVED = 0.50
ENTROPY_VARIABLE  = 0.80

HAIRPIN_DG_CUT    = -2.0
DIMER_DG_CUT      = -6.0
DELTA_TM_MAX      = 5.0

MAX_RUN           = 4
MAX_DINUC_REPEAT  = 3

GENE_COLORS = [
    "#e6e6e6", "#cccccc", "#b3b3b3",
    "#999999", "#808080", "#666666",
    "#4d4d4d", "#333333", "#1a1a1a",
]


def setup_logging(outdir: Path, verbose: bool = False) -> logging.Logger:
    log = logging.getLogger("primer_pipeline")
    log.setLevel(logging.DEBUG)
    fmt = logging.Formatter("[%(asctime)s] %(message)s", datefmt="%H:%M:%S")

    ch = logging.StreamHandler(sys.stdout)
    ch.setLevel(logging.DEBUG if verbose else logging.INFO)
    ch.setFormatter(fmt)
    log.addHandler(ch)

    fh = logging.FileHandler(outdir / "pipeline.log", encoding="utf-8")
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(fmt)
    log.addHandler(fh)

    return log


def check_dependencies() -> bool:
    for pkg in ("matplotlib",):
        try:
            __import__(pkg)
        except ImportError:
            print(f"{pkg} not found - figures will be skipped (pip install {pkg})")

    primer3_ok = False
    try:
        import primer3
        primer3_ok = True
    except ImportError:
        print("primer3-py not found - using SantaLucia NN only (pip install primer3-py)")

    if not shutil.which("mafft"):
        print("mafft not in PATH.  conda install -c bioconda mafft  OR  brew install mafft")
        sys.exit(1)

    return primer3_ok


def reverse_complement(seq: str) -> str:
    return seq.upper().translate(COMPLEMENT_TABLE)[::-1]


def iupac_expand(seq: str) -> List[str]:
    results = [""]
    for base in seq.upper():
        options = sorted(IUPAC_EXPAND.get(base, {"N"}))
        results = [r + b for r in results for b in options]
        if len(results) > 64:
            break
    return results


def bases_to_iupac(base_set: Set[str]) -> str:
    base_set = {b.upper() for b in base_set if b.upper() in "ACGT"}
    if not base_set:
        return "N"
    if len(base_set) == 1:
        return list(base_set)[0]
    return IUPAC_COLLAPSE.get(frozenset(base_set), "N")


def count_degenerate(seq: str) -> int:
    return sum(1 for b in seq.upper() if b not in "ACGT")


def gc_content(seq: str) -> float:
    seq = seq.upper()
    gc = seq.count("G") + seq.count("C")
    total = sum(1 for b in seq if b in "ACGTRYWSKMBDHVN")
    return (gc / total * 100.0) if total else 0.0


def has_long_run(seq: str, max_run: int = MAX_RUN) -> bool:
    for base in "ACGT":
        if base * (max_run + 1) in seq.upper():
            return True
    return False


def has_dinuc_repeat(seq: str, max_rep: int = MAX_DINUC_REPEAT) -> bool:
    seq = seq.upper()
    for i in range(len(seq) - 1):
        di = seq[i : i + 2]
        if len({di[0], di[1]}) == 2 and di * (max_rep + 1) in seq:
            return True
    return False


def gc_clamp_score(seq: str) -> int:
    return sum(1 for b in seq.upper()[-5:] if b in "GC")


def _mean_tm(tms) -> Optional[float]:
    valid = [t for t in tms if t is not None]
    return round(sum(valid) / len(valid), 2) if valid else None


def tm_santalucia(seq: str, c_t: float = C_T_OLIGO) -> Optional[float]:
    return _mean_tm(_tm_sl98_core(s, c_t) for s in iupac_expand(seq.upper()))


def _tm_sl98_core(seq: str, c_t: float) -> Optional[float]:
    dH = 0.0
    dS = 0.0
    if len(seq) < 2:
        return None
    for i in range(len(seq) - 1):
        pair = seq[i : i + 2]
        if pair not in NN_PARAMS_SL98:
            return None
        pdH, pdS = NN_PARAMS_SL98[pair]
        dH += pdH
        dS += pdS

    for end_base in (seq[0], seq[-1]):
        if end_base in "GC":
            dH += INIT_GC_SL98[0]
            dS += INIT_GC_SL98[1]
        elif end_base in "AT":
            dH += INIT_AT_SL98[0]
            dS += INIT_AT_SL98[1]
    denom = dS + R_GAS * math.log(c_t / 4.0)
    return round((dH * 1000.0) / denom - 273.15, 2) if denom != 0 else None


def tm_primer3_model(seq: str) -> Optional[float]:
    try:
        import primer3
        return _mean_tm(primer3.calc_tm(s) for s in iupac_expand(seq.upper())[:16])
    except Exception:
        return None


def _p3_dg(method: str, *seqs: str) -> Optional[float]:
    try:
        import primer3
        return round(getattr(primer3, method)(*[s.upper() for s in seqs]).dg / 1000.0, 2)
    except Exception:
        return None


def hairpin_dg(seq: str) -> float:
    v = _p3_dg("calc_hairpin", seq)
    return v if v is not None else _hairpin_heuristic(seq)


def homodimer_dg(seq: str) -> float:
    v = _p3_dg("calc_homodimer", seq)
    return v if v is not None else _dimer_heuristic(seq, seq)


def heterodimer_dg(seq1: str, seq2: str) -> float:
    v = _p3_dg("calc_heterodimer", seq1, seq2)
    return v if v is not None else _dimer_heuristic(seq1, seq2)


def _hairpin_heuristic(seq: str) -> float:
    seq = seq.upper()
    n = len(seq)
    best = 0.0
    for stem in range(4, n // 2 + 1):
        for i in range(n - stem * 2 - 3):
            rc = reverse_complement(seq[i : i + stem])
            idx = seq.find(rc, i + stem + 3)
            if idx != -1:
                dg = -1.8 * stem + 3.5
                if dg < best:
                    best = dg
    return round(best, 2)


def _dimer_heuristic(seq1: str, seq2: str) -> float:
    seq1, rc2 = seq1.upper(), reverse_complement(seq2)
    best = 0.0
    for end_len in range(4, min(10, len(seq1), len(rc2)) + 1):
        if seq1[-end_len:] in rc2:
            dg = -1.5 * end_len + 2.0
            if dg < best:
                best = dg
    return round(best, 2)


PREFIX_RE = re.compile(r"^(\d+\.\d+)")


def discover_file_pairs(source_dir: Path, log: logging.Logger) -> List[Dict]:
    groups: Dict[str, Dict] = defaultdict(lambda: {"fasta": None, "def": None})

    for f in sorted(source_dir.iterdir()):
        if not f.is_file() or f.name.startswith("."):
            continue

        clean_name = f.name.strip()
        m = PREFIX_RE.match(clean_name)
        if not m:
            continue
        prefix = m.group(1)

        remainder = clean_name[len(prefix) :].lower().strip()
        remainder_clean = re.sub(r"[\s.]", "", remainder)

        is_def = (
            remainder_clean.startswith("def")
            or f.suffix.lower() == ".def"
            or clean_name.lower().endswith(".def")
        )

        if is_def:

            if groups[prefix]["def"] is None:
                groups[prefix]["def"] = f
        else:
            if groups[prefix]["fasta"] is None:
                groups[prefix]["fasta"] = f

    pairs, skipped = [], 0

    for prefix in sorted(groups, key=lambda p: [int(x) for x in p.split(".")]):
        g = groups[prefix]
        if g["fasta"] and g["def"]:
            pairs.append(
                {"prefix": prefix, "fasta_path": g["fasta"], "def_path": g["def"]}
            )
        else:
            missing = "FASTA" if not g["fasta"] else "Def"
            log.warning(f"  prefix {prefix}: no {missing} file - skipped")
            skipped += 1

    log.info(f"  {len(pairs)} pairs ({skipped} skipped)")
    return pairs


def parse_def_file(path: Path, log: logging.Logger) -> Dict:
    try:
        rec = SeqIO.read(str(path), "genbank")
        return {
            "accession": rec.id or rec.name,
            "organism": rec.annotations.get("organism", "Unknown").replace("\n", " "),
            "length": len(rec.seq),
            "genes": _genes_from_record(rec),
        }
    except Exception:
        pass
    try:
        return _def_regex_parse(path)
    except Exception as exc:
        log.warning(f"  {path.name}: parse failed ({exc})")
        return {"accession": path.stem, "organism": "Unknown", "length": 0, "genes": []}


def _genes_from_record(rec) -> List[Dict]:
    keep = {"gene", "CDS", "rRNA", "tRNA", "misc_RNA", "D-loop", "rep_origin"}
    seen, genes = set(), []
    for feat in rec.features:
        if feat.type not in keep:
            continue
        name = None
        for q in ("gene", "product", "note", "standard_name"):
            if q in feat.qualifiers:
                name = feat.qualifiers[q][0].split(",")[0].strip()
                break
        if not name:
            continue
        key = (name.lower(), int(feat.location.start))
        if key in seen:
            continue
        seen.add(key)
        genes.append(
            {
                "name": name,
                "start": int(feat.location.start),
                "end": int(feat.location.end),
                "strand": feat.location.strand,
                "type": feat.type,
            }
        )
    return genes


def _def_regex_parse(path: Path) -> Dict:
    text = path.read_text(encoding="utf-8", errors="ignore")
    acc_m = re.search(r"(?:ACCESSION|VERSION)\s+(\S+)", text)
    org_m = re.search(r"ORGANISM\s+([^\n]+)", text)
    len_m = re.search(r"LOCUS\s+\S+\s+(\d+)\s+bp", text)
    accession = acc_m.group(1) if acc_m else path.stem
    organism = org_m.group(1).strip() if org_m else "Unknown"
    length = int(len_m.group(1)) if len_m else 0

    genes = []
    feat_block = re.search(r"FEATURES.*?(?=ORIGIN|$)", text, re.DOTALL)
    if feat_block:
        ft = feat_block.group(0)
        for fm in re.finditer(
            r"^\s{5}(gene|CDS|rRNA|tRNA|misc_RNA|D-loop)\s+"
            r"(complement\()?(\d+)\.\.(\d+)\)?",
            ft,
            re.MULTILINE,
        ):
            ftype = fm.group(1)
            strand = -1 if fm.group(2) else 1
            start = int(fm.group(3)) - 1
            end = int(fm.group(4))

            block_end = ft.find("\n     ", fm.end())
            block = ft[fm.end() : block_end if block_end > 0 else fm.end() + 400]
            qm = re.search(r'/(?:gene|product)="([^"]+)"', block)
            name = qm.group(1) if qm else ftype
            genes.append(
                {
                    "name": name,
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "type": ftype,
                }
            )
    return {
        "accession": accession,
        "organism": organism,
        "length": length,
        "genes": genes,
    }


def parse_fasta_file(path: Path, log: logging.Logger) -> Optional[Tuple[str, str]]:
    for fmt in ("fasta", "genbank"):
        try:
            recs = list(SeqIO.parse(str(path), fmt))
            if recs:
                return recs[0].id, str(recs[0].seq).upper().replace(" ", "")
        except Exception:
            pass

    try:
        text = path.read_text(encoding="utf-8", errors="ignore")

        m = re.search(r"ORIGIN\s+(.*?)(?://|\Z)", text, re.DOTALL)
        if m:
            seq = re.sub(r"[^ACGTNacgtn]", "", m.group(1)).upper()
            if len(seq) > 500:
                return path.stem, seq

        lines = text.strip().splitlines()
        if lines and lines[0].startswith(">"):
            header = lines[0][1:].split()[0]
            seq = "".join(l.strip() for l in lines[1:] if not l.startswith(">")).upper()
            if seq:
                return header, seq
    except Exception:
        pass

    log.warning(f"  {path.name}: could not parse sequence")
    return None


_GENE_NAME_MAP: Dict[str, str] = {
    "cytochrome b": "cytb",
    "cytochrome_b": "cytb",
    "cob": "cytb",
    "12s ribosomal rna": "12S_rRNA",
    "12s rrna": "12S_rRNA",
    "s-rrna": "12S_rRNA",
    "srrna": "12S_rRNA",
    "16s ribosomal rna": "16S_rRNA",
    "16s rrna": "16S_rRNA",
    "l-rrna": "16S_rRNA",
    "lrrna": "16S_rRNA",
    "cytochrome c oxidase subunit i": "COX1",
    "coi": "COX1",
    "cytochrome c oxidase subunit ii": "COX2",
    "cytochrome c oxidase subunit iii": "COX3",
    "nadh dehydrogenase subunit 1": "ND1",
    "nadh1": "ND1",
    "nadh dehydrogenase subunit 2": "ND2",
    "nadh dehydrogenase subunit 3": "ND3",
    "nadh dehydrogenase subunit 4": "ND4",
    "nadh dehydrogenase subunit 4l": "ND4L",
    "nadh dehydrogenase subunit 5": "ND5",
    "nadh dehydrogenase subunit 6": "ND6",
    "atp synthase f0 subunit 6": "ATP6",
    "atp synthase f0 subunit 8": "ATP8",
    "d-loop": "D-loop",
    "control region": "D-loop",
    "cr": "D-loop",
}


def normalise_gene_name(name: str) -> str:
    return _GENE_NAME_MAP.get(name.lower().strip(), name.strip())


def run_preflight(
    sequences: List[Tuple[str, str]], args: argparse.Namespace, log: logging.Logger
) -> Tuple[Dict, Dict]:
    n = len(sequences)
    lengths = [len(s) for _, s in sequences]
    mean_len = sum(lengths) / n
    gcs = [(s.count("G") + s.count("C")) / len(s) for _, s in sequences if len(s)]
    mean_gc = sum(gcs) / n

    k = 20

    def kset(s):
        return set(s[i : i + k] for i in range(len(s) - k + 1))

    step = max(1, n // 10)
    sample = [sequences[i] for i in range(0, n, step)]
    n_sample_pairs = len(sample) * (len(sample) - 1) // 2
    divs = []
    for i in range(len(sample)):
        for j in range(i + 1, len(sample)):
            ks1 = kset(sample[i][1][:10000])
            ks2 = kset(sample[j][1][:10000])
            union = ks1 | ks2
            divs.append(1 - len(ks1 & ks2) / len(union)) if union else None
    divs = [d for d in divs if d is not None]
    mean_div = sum(divs) / len(divs) if divs else 0.25
    div_level = (
        "low" if mean_div < 0.15 else ("moderate" if mean_div < 0.35 else "high")
    )

    params = {
        "min_taxa_coverage": getattr(args, "min_taxa_coverage", D_MIN_TAXA_COV)
        or D_MIN_TAXA_COV,
        "max_degenerate": getattr(args, "max_degenerate", D_MAX_DEGENERATE)
        or D_MAX_DEGENERATE,
        "amplicon_min": getattr(args, "amplicon_min", D_AMPLICON_MIN) or D_AMPLICON_MIN,
        "amplicon_max": getattr(args, "amplicon_max", D_AMPLICON_MAX) or D_AMPLICON_MAX,
        "primer_len_min": getattr(args, "primer_len_min", D_PRIMER_LEN_MIN),
        "primer_len_max": getattr(args, "primer_len_max", D_PRIMER_LEN_MAX),
        "tm_min": getattr(args, "tm_min", D_TM_MIN),
        "tm_max": getattr(args, "tm_max", D_TM_MAX),
        "gc_min": getattr(args, "gc_min", D_GC_MIN),
        "gc_max": getattr(args, "gc_max", D_GC_MAX),
        "auto_mode": getattr(args, "auto", False),
    }

    auto_choices = {}

    if args.auto and not getattr(args, "explicit_gap", False):
        gap_map = {"low": 0.20, "moderate": 0.25, "high": 0.40}
        params["max_gap_fraction"] = gap_map[div_level]
        auto_choices["max_gap_fraction"] = str(params["max_gap_fraction"])
    else:
        params["max_gap_fraction"] = getattr(args, "max_gap_fraction", D_MAX_GAP_FRAC)

    if args.auto:

        if not getattr(args, "explicit_cov", False):
            if n <= 20 and div_level == "low":
                params["min_taxa_coverage"] = 0.946
            elif n <= 20:
                params["min_taxa_coverage"] = 0.90
            elif n <= 50:
                params["min_taxa_coverage"] = 0.85
            else:
                params["min_taxa_coverage"] = 0.80
            auto_choices["min_taxa_coverage"] = f"{params['min_taxa_coverage']:.1%}"

        if not getattr(args, "explicit_degen", False):
            params["max_degenerate"] = {"low": 1, "moderate": 2, "high": 3}[div_level]
            auto_choices["max_degenerate"] = str(params["max_degenerate"])

        if not getattr(args, "explicit_amp", False):
            params["amplicon_min"] = 80
            params["amplicon_max"] = 120 if min(lengths) < 5000 else 150
            auto_choices["amplicon_min"] = str(params["amplicon_min"])
            auto_choices["amplicon_max"] = str(params["amplicon_max"])

        tm_shift = (mean_gc * 100 - 40) * 0.25
        params["tm_target"] = max(55.0, min(65.0, 60.0 + tm_shift))
    else:
        params["tm_target"] = (params["tm_min"] + params["tm_max"]) / 2

    summary = {
        "n_sequences": n,
        "mean_length_bp": round(mean_len),
        "min_length_bp": min(lengths),
        "max_length_bp": max(lengths),
        "mean_gc_pct": round(mean_gc * 100, 1),
        "mean_pairwise_divergence": round(mean_div, 3),
        "divergence_level": div_level,
        "auto_choices": auto_choices,
    }

    log.info(
        f"  N={n}  mean_len={summary['mean_length_bp']:,}bp  "
        f"mean_GC={summary['mean_gc_pct']}%  "
        f"divergence={mean_div:.3f} ({div_level})  "
        f"[estimated from {n_sample_pairs} sequence pair(s)]"
    )
    if auto_choices:
        log.info("  Auto-configured parameters:")
        for k, v in auto_choices.items():
            log.info(f"    {k}: {v}")

    return params, summary


def run_mafft(combined: Path, aligned: Path, threads: int, log: logging.Logger) -> str:
    cmd = ["mafft", "--auto", "--reorder", "--thread", str(threads), str(combined)]
    log.info("  " + " ".join(cmd))
    try:
        with open(aligned, "w") as out_f:
            result = subprocess.run(
                cmd, stdout=out_f, stderr=subprocess.PIPE, text=True, timeout=7200
            )
        if result.returncode != 0:
            log.error("  MAFFT stderr:\n" + result.stderr[-2000:])
            return ""

        mafft_strategy = "auto"
        lines = result.stderr.splitlines()
        for i, line in enumerate(lines):
            line_s = line.strip()
            if line_s.lower().startswith("strategy:"):
                parsed = line_s.split(":", 1)[1].strip()
                if not parsed and i + 1 < len(lines):
                    parsed = lines[i + 1].strip()
                if parsed:
                    mafft_strategy = parsed
                break

        log.info(f"  {aligned.name} done  ({mafft_strategy})")
        return mafft_strategy
    except subprocess.TimeoutExpired:
        log.error("  MAFFT timed out (> 2 h)")
        return ""


def load_alignment(path: Path) -> List[Tuple[str, str]]:
    return [
        (r.description, str(r.seq).upper()) for r in SeqIO.parse(str(path), "fasta")
    ]


def alignment_qc(aln: List[Tuple[str, str]], log: logging.Logger) -> Dict:
    n, L = len(aln), len(aln[0][1]) if aln else 0
    gap_fracs = [(s.count("-") + s.count("N")) / L for _, s in aln]
    mean_gap = sum(gap_fracs) / n

    sample_cols = min(2000, L)
    rng_cols = sorted(set(int(i * L / sample_cols) for i in range(sample_cols)))
    idents = []
    arr = [[seq[c] for c in rng_cols] for _, seq in aln]
    for ci in range(len(rng_cols)):
        col = [arr[r][ci] for r in range(n) if arr[r][ci] not in "-N"]
        if len(col) < 2:
            continue
        top = Counter(col).most_common(1)[0][1]
        idents.append(top / len(col))
    mean_id = sum(idents) / len(idents) if idents else 0.0

    high_gap = [
        (aln[i][0][:50], round(gap_fracs[i] * 100, 1))
        for i in range(n)
        if gap_fracs[i] > 0.10
    ]

    stats = {
        "n_sequences": n,
        "alignment_length": L,
        "mean_gap_pct": round(mean_gap * 100, 1),
        "mean_identity_pct": round(mean_id * 100, 1),
        "high_gap_sequences": high_gap,
    }

    log.info(f"  {n} seqs, {L:,} cols, identity {stats['mean_identity_pct']}%, mean gap {stats['mean_gap_pct']}%")
    if high_gap:
        log.warning(f"  {len(high_gap)} sequences with >10% gaps")
    return stats


def build_gene_map(
    aln: List[Tuple[str, str]], parsed_files: List[Dict], log: logging.Logger
) -> Dict[int, str]:
    ref_genes, ref_label = [], ""
    for pf in parsed_files:
        if pf["prefix"].endswith(".0") and pf["def_info"]["genes"]:
            ref_genes = pf["def_info"]["genes"]
            ref_label = pf["label"].split("|")[0].strip()
            break

    if not ref_genes:
        log.warning("  no gene annotations found - gene map will be empty")
        return {}

    ref_seq = None
    for label, seq in aln:
        if ref_label in label or ("|" in label and ref_label in label.split("|")[0]):
            ref_seq = seq
            break
    if ref_seq is None and aln:
        ref_seq = aln[0][1]

    ungapped_to_col: Dict[int, int] = {}
    pos = 0
    for col, base in enumerate(ref_seq):
        if base != "-":
            ungapped_to_col[pos] = col
            pos += 1

    col_to_gene: Dict[int, str] = {}
    for gene in ref_genes:
        norm_name = normalise_gene_name(gene["name"])
        s_col = ungapped_to_col.get(gene["start"])
        e_col = ungapped_to_col.get(max(0, gene["end"] - 1))
        if s_col is None or e_col is None:
            continue
        for col in range(s_col, e_col + 1):
            col_to_gene[col] = norm_name

    n_ann = len(col_to_gene)
    L = len(ref_seq)
    log.info(f"  annotated {n_ann:,} of {L:,} columns ({n_ann/L*100:.1f}%)")
    return col_to_gene


def compute_conservation(aln: List[Tuple[str, str]], log: logging.Logger) -> Tuple:
    n, L = len(aln), len(aln[0][1])
    log.info(f"  Computing entropy for {L:,} columns...")

    entropy = np.zeros(L, dtype=np.float64)
    gap_frac = np.zeros(L, dtype=np.float64)
    col_bases = []

    seq_arrays = [list(seq) for _, seq in aln]

    for col in range(L):
        bases = [seq_arrays[r][col] for r in range(n)]
        col_bases.append(bases)
        n_gap = sum(1 for b in bases if b in "-N")
        gap_frac[col] = n_gap / n
        valid = [b for b in bases if b not in "-N"]
        if not valid:
            entropy[col] = 2.0
            continue
        counts = Counter(valid)
        total = len(valid)
        h = -sum((c / total) * math.log2(c / total) for c in counts.values())
        entropy[col] = h

    window = 50
    kernel = np.ones(window) / window
    entropy_smooth = np.convolve(entropy, kernel, mode="same")

    n_con = int(np.sum(entropy <= ENTROPY_CONSERVED))
    n_var = int(np.sum(entropy >= ENTROPY_VARIABLE))
    log.info(f"  conserved (H<={ENTROPY_CONSERVED}): {n_con:,}  variable (H>={ENTROPY_VARIABLE}): {n_var:,}")

    return entropy, gap_frac, col_bases, entropy_smooth


def _select_best_windows(
    entropy, gap_frac, col_bases, params, ent_thresh, max_windows=400,
) -> List[Dict]:
    p_min = params["primer_len_min"]
    p_max = params["primer_len_max"]
    min_cov = params["min_taxa_coverage"]
    max_degen = params["max_degenerate"]
    gap_thresh = params.get("max_gap_fraction", D_MAX_GAP_FRAC)

    L = len(entropy)
    cs_ent = np.concatenate([[0.0], np.cumsum(entropy)])
    cs_gap = np.concatenate([[0.0], np.cumsum(gap_frac)])

    scored = []
    for w in range(p_min, p_max + 1):
        ends = np.arange(w, L + 1)
        mean_ent = (cs_ent[ends] - cs_ent[ends - w]) / w
        mean_gap = (cs_gap[ends] - cs_gap[ends - w]) / w
        mask = (mean_ent <= ent_thresh) & (mean_gap <= gap_thresh)
        for start in np.where(mask)[0]:
            length_bonus = -abs(w - 21) * 0.005
            scored.append(
                (-float(mean_ent[start]) + length_bonus, int(start), int(start) + w - 1)
            )

    if not scored:
        return []

    scored.sort(reverse=True)

    occupied_mask = np.zeros(L, dtype=bool)
    selected = []

    for score, start, end in scored:
        if occupied_mask[start : end + 1].any():
            continue
        seq = _consensus_seq(col_bases, start, end, min_cov, max_degen)
        if seq is None:
            continue
        selected.append({"start": start, "end": end, "seq": seq, "score": score})
        occupied_mask[start : end + 1] = True
        if len(selected) >= max_windows:
            break

    return selected


def _consensus_seq(col_bases, start, end, min_cov, max_degen) -> Optional[str]:
    primer = []
    n_degen = 0
    for col in range(start, end + 1):
        bases = col_bases[col]
        valid = [b.upper() for b in bases if b not in "-N"]
        if not valid:
            return None
        total = len(valid)
        counts = Counter(valid)
        most_base, most_cnt = counts.most_common(1)[0]
        if most_cnt / total >= min_cov:
            primer.append(most_base)
            continue

        cumul, chosen = 0.0, set()
        for base, cnt in counts.most_common():
            chosen.add(base)
            cumul += cnt / total
            if cumul >= min_cov:
                break
        code = bases_to_iupac(chosen)
        if code in "ACGT":
            primer.append(code)
        else:
            n_degen += 1
            if n_degen > max_degen:
                return None
            primer.append(code)
    return "".join(primer)


def _hamming(s1: str, s2: str) -> float:
    pairs = [(a, b) for a, b in zip(s1, s2) if a != "-" and b != "-"]
    if not pairs:
        return 0.0
    return sum(a != b for a, b in pairs) / len(pairs)


def discrimination_score(
    aln: List[Tuple[str, str]], amp_start: int, amp_end: int
) -> float:
    if amp_end <= amp_start:
        return 0.0
    groups: Dict[str, List[str]] = defaultdict(list)
    for label, seq in aln:
        parts = label.split("|")
        sp = parts[1].strip() if len(parts) > 1 else label.split()[0]
        region = seq[amp_start : amp_end + 1].replace("-", "")
        if region:
            groups[sp].append(region)

    sp_list = list(groups.keys())

    inter = [
        _hamming(a, b)
        for i in range(len(sp_list))
        for j in range(i + 1, len(sp_list))
        for a in groups[sp_list[i]]
        for b in groups[sp_list[j]]
    ]
    intra = [
        _hamming(seqs[i], seqs[j])
        for seqs in groups.values()
        for i in range(len(seqs))
        for j in range(i + 1, len(seqs))
    ]
    mi = sum(inter) / len(inter) if inter else 0.0
    wi = sum(intra) / len(intra) if intra else 0.0
    return mi / (1.0 + wi) if mi else 0.0


def _primer_ok(primer: str, seq_region: str, min_match: float = 0.92) -> bool:
    n = min(len(primer), len(seq_region))
    if n == 0:
        return False
    matches = sum(
        1
        for p, s in zip(primer.upper()[:n], seq_region.upper()[:n])
        if s in IUPAC_EXPAND.get(p, {"N"})
    )
    return matches / n >= min_match


def taxa_coverage_fast(
    fwd_vec: List[bool], rev_vec: List[bool], n_seqs: int
) -> Tuple[float, int]:
    hits = sum(f and r for f, r in zip(fwd_vec, rev_vec))
    return hits / n_seqs, hits


def taxa_coverage(
    aln: List[Tuple[str, str]],
    fwd: str,
    rev: str,
    f_start: int,
    f_end: int,
    r_start: int,
    r_end: int,
) -> Tuple[float, int]:
    hits = sum(
        1
        for _, seq in aln
        if _primer_ok(fwd, seq[f_start : f_end + 1])
        and _primer_ok(rev, reverse_complement(seq[r_start : r_end + 1]))
    )
    return hits / len(aln), hits


def design_primer_pairs(
    aln, entropy, gap_frac, col_bases, col_to_gene, params, log
) -> List[Dict]:
    p_min = params["primer_len_min"]
    p_max = params["primer_len_max"]
    amp_min = params["amplicon_min"]
    amp_max = params["amplicon_max"]
    max_deg = params["max_degenerate"]
    min_cov = params["min_taxa_coverage"]
    tm_min = params["tm_min"]
    tm_max = params["tm_max"]
    gc_min = params["gc_min"]
    gc_max = params["gc_max"]

    max_gap = params.get("max_gap_fraction", D_MAX_GAP_FRAC)

    ent_thresh = (
        ENTROPY_CONSERVED if max_gap <= 0.25 else min(ENTROPY_CONSERVED + 0.15, 0.65)
    )
    max_wins = 1200 if max_gap > 0.25 else 600

    log.info(
        f"  Selecting top conserved windows (ent<={ent_thresh:.2f}, gap<={max_gap:.2f})..."
    )
    windows = _select_best_windows(
        entropy, gap_frac, col_bases, params, ent_thresh,
        max_windows=max_wins,
    )
    log.info(f"  {len(windows)} candidate primer windows")

    if not windows:
        log.warning("  no conserved windows - try --max-degenerate 3")
        return []

    win_by_start = {w["start"]: w for w in windows}
    starts_sorted = sorted(win_by_start)

    candidates = []
    pair_counter = 0

    n_seqs = len(aln)
    fwd_match_vecs: Dict[int, List[bool]] = {}
    rev_match_vecs: Dict[int, List[bool]] = {}

    for w in windows:
        s, e = w["start"], w["end"]
        window_seq = w["seq"]
        fwd_match_vecs[s] = [_primer_ok(window_seq, seq[s : e + 1]) for _, seq in aln]

    for w in windows:
        s, e = w["start"], w["end"]
        r_primer_seq = reverse_complement(w["seq"])
        rev_match_vecs[s] = [
            _primer_ok(r_primer_seq, reverse_complement(seq[s : e + 1]))
            for _, seq in aln
        ]

    disc_cache: Dict[Tuple[int, int], float] = {}

    for fw_idx, fw in enumerate(windows):
        f_start, f_end = fw["start"], fw["end"]
        fwd_seq = fw["seq"]

        r_min_start = f_start + amp_min - p_max
        r_max_start = f_start + amp_max - p_min

        lo = bisect_left(starts_sorted, r_min_start)
        hi = bisect_right(starts_sorted, r_max_start)

        for r_start in starts_sorted[lo:hi]:
            rw = win_by_start[r_start]
            r_end = rw["end"]
            rev_seq = reverse_complement(rw["seq"])

            amplicon_size = r_end - f_start + 1
            if not (amp_min <= amplicon_size <= amp_max):
                continue

            if has_long_run(fwd_seq) or has_long_run(rev_seq):
                continue
            if has_dinuc_repeat(fwd_seq) or has_dinuc_repeat(rev_seq):
                continue

            f_tm_sl = tm_santalucia(fwd_seq)
            r_tm_sl = tm_santalucia(rev_seq)
            if f_tm_sl is None or r_tm_sl is None:
                continue
            if not (tm_min <= f_tm_sl <= tm_max) or not (tm_min <= r_tm_sl <= tm_max):
                continue
            if abs(f_tm_sl - r_tm_sl) > DELTA_TM_MAX:
                continue

            f_gc = gc_content(fwd_seq)
            r_gc = gc_content(rev_seq)
            if not (gc_min <= f_gc <= gc_max) or not (gc_min <= r_gc <= gc_max):
                continue

            f_hp = hairpin_dg(fwd_seq)
            r_hp = hairpin_dg(rev_seq)
            if f_hp < HAIRPIN_DG_CUT or r_hp < HAIRPIN_DG_CUT:
                continue
            f_hd = homodimer_dg(fwd_seq)
            r_hd = homodimer_dg(rev_seq)
            het = heterodimer_dg(fwd_seq, rev_seq)
            if f_hd < DIMER_DG_CUT or r_hd < DIMER_DG_CUT or het < DIMER_DG_CUT:
                continue

            f_tm_p3 = tm_primer3_model(fwd_seq)
            r_tm_p3 = tm_primer3_model(rev_seq)

            if f_start in fwd_match_vecs and r_start in rev_match_vecs:
                cov_frac, cov_hits = taxa_coverage_fast(
                    fwd_match_vecs[f_start], rev_match_vecs[r_start], n_seqs
                )
            else:
                cov_frac, cov_hits = taxa_coverage(
                    aln, fwd_seq, rev_seq, f_start, f_end, r_start, r_end
                )

            if cov_frac < params.get("min_taxa_coverage", 0.80):
                continue

            amp_ent = (
                float(entropy[f_end + 1 : r_start].mean())
                if r_start > f_end + 1
                else 0.0
            )

            disc_key = (f_end + 1, r_start - 1)
            if disc_key not in disc_cache:
                disc_cache[disc_key] = discrimination_score(
                    aln, disc_key[0], disc_key[1]
                )
            disc = disc_cache[disc_key]

            gene = col_to_gene.get(f_start) or col_to_gene.get(r_end) or "intergenic"
            gene = normalise_gene_name(gene)
            g_prio = GENE_PRIORITY.get(gene, 0)

            pair_counter += 1
            tag = gene.replace(" ", "_")[:10]

            candidates.append(
                {
                    "rank": 0,
                    "pair_id": f"PP_{tag}_{pair_counter:04d}",
                    "gene_region": gene,
                    "gene_priority": g_prio,
                    "forward_seq": fwd_seq,
                    "reverse_seq": rev_seq,
                    "forward_len": len(fwd_seq),
                    "reverse_len": len(rev_seq),
                    "amplicon_size": amplicon_size,
                    "f_tm_sl98": f_tm_sl,
                    "r_tm_sl98": r_tm_sl,
                    "f_tm_primer3": f_tm_p3,
                    "r_tm_primer3": r_tm_p3,
                    "f_gc_pct": round(f_gc, 1),
                    "r_gc_pct": round(r_gc, 1),
                    "f_hairpin_dg": f_hp,
                    "r_hairpin_dg": r_hp,
                    "f_homodimer_dg": f_hd,
                    "r_homodimer_dg": r_hd,
                    "heterodimer_dg": het,
                    "f_degenerate": count_degenerate(fwd_seq),
                    "r_degenerate": count_degenerate(rev_seq),
                    "f_gc_clamp": gc_clamp_score(fwd_seq),
                    "r_gc_clamp": gc_clamp_score(rev_seq),
                    "taxa_coverage_pct": round(cov_frac * 100, 1),
                    "taxa_hits": cov_hits,
                    "amplicon_entropy": round(amp_ent, 3),
                    "discrimination_score": round(disc, 3),
                    "f_col_start": f_start,
                    "f_col_end": f_end,
                    "r_col_start": r_start,
                    "r_col_end": r_end,
                    "composite_score": 0.0,
                }
            )

        if (fw_idx + 1) % 100 == 0:
            log.info(
                f"  ... {fw_idx + 1}/{len(windows)} forward windows "
                f"| {len(candidates)} pairs so far"
            )

    n_disc_calls = len(disc_cache)
    n_disc_reuses = pair_counter - n_disc_calls if pair_counter > n_disc_calls else 0
    log.info(
        f"  {len(candidates)} pairs passed filters"
        f" (disc_cache: {n_disc_calls} regions, {n_disc_reuses} reused)"
    )
    return candidates



def score_and_rank(
    candidates: List[Dict], params: Dict, log: logging.Logger
) -> List[Dict]:
    if not candidates:
        return []

    tm_target = params.get("tm_target", 60.0)
    max_degen = params["max_degenerate"]

    for c in candidates:

        disc_s = min(c["discrimination_score"] * 8.0, 1.0)

        cov_s = c["taxa_coverage_pct"] / 100.0

        f_tm = c["f_tm_sl98"] or tm_target
        r_tm = c["r_tm_sl98"] or tm_target
        tm_dev = (abs(f_tm - tm_target) + abs(r_tm - tm_target)) / 2.0
        tm_s = max(0.0, 1.0 - tm_dev / 10.0)

        total_degen = c["f_degenerate"] + c["r_degenerate"]
        degen_s = 1.0 - total_degen / max(1, max_degen * 2 + 2)
        degen_s = max(0.0, degen_s)

        worst = min(
            c["f_hairpin_dg"],
            c["r_hairpin_dg"],
            c["f_homodimer_dg"],
            c["r_homodimer_dg"],
            c["heterodimer_dg"],
        )
        struct_s = max(0.0, min(1.0, (worst + 6.0) / 6.0))

        gc_dev = (abs(c["f_gc_pct"] - 50) + abs(c["r_gc_pct"] - 50)) / 2.0
        gc_s = max(0.0, 1.0 - gc_dev / 20.0)

        gene_s = min(c.get("gene_priority", 0) / 100.0, 1.0)

        score = (
            0.35 * disc_s
            + 0.25 * cov_s
            + 0.15 * tm_s
            + 0.10 * degen_s
            + 0.10 * struct_s
            + 0.04 * gc_s
            + 0.01 * gene_s
        ) * 100.0
        c["composite_score"] = round(score, 2)

    candidates.sort(
        key=lambda c: (
            -c["composite_score"],
            -c.get("gene_priority", 0),
            c["f_degenerate"] + c["r_degenerate"],
        )
    )
    for i, c in enumerate(candidates):
        c["rank"] = i + 1

    if candidates:
        top = candidates[0]
        log.info(
            f"  top: {top['pair_id']} ({top['gene_region']}) "
            f"score {top['composite_score']}/100 cov {top['taxa_coverage_pct']}% disc {top['discrimination_score']}"
        )
    return candidates


CSV_COLS = [
    "rank",
    "pair_id",
    "gene_region",
    "forward_seq",
    "reverse_seq",
    "forward_len",
    "reverse_len",
    "amplicon_size",
    "f_tm_sl98",
    "r_tm_sl98",
    "f_tm_primer3",
    "r_tm_primer3",
    "f_gc_pct",
    "r_gc_pct",
    "f_degenerate",
    "r_degenerate",
    "f_hairpin_dg",
    "r_hairpin_dg",
    "f_homodimer_dg",
    "r_homodimer_dg",
    "heterodimer_dg",
    "f_gc_clamp",
    "r_gc_clamp",
    "taxa_coverage_pct",
    "taxa_hits",
    "amplicon_entropy",
    "discrimination_score",
    "composite_score",
    "f_col_start",
    "f_col_end",
    "r_col_start",
    "r_col_end",
]


def write_csv(candidates: List[Dict], outdir: Path, log: logging.Logger) -> Path:
    p = outdir / "primer_candidates.csv"
    with open(p, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLS, extrasaction="ignore")
        w.writeheader()
        w.writerows(candidates)
    log.info(f"  wrote {len(candidates):,} rows to {p.name}")
    return p


def make_conservation_heatmap(
    entropy, entropy_smooth, col_to_gene, candidates, outdir, log
) -> Optional[Path]:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import matplotlib.patches as mpatches
    except ImportError:
        log.warning("  matplotlib not available - skipping heatmap")
        return None

    L = len(entropy)
    x = np.arange(L)

    fig, axes = plt.subplots(
        3, 1, figsize=(22, 10), gridspec_kw={"height_ratios": [1.2, 4.5, 1.8]}
    )
    fig.patch.set_facecolor("#ffffff")

    ax_g = axes[0]
    ax_g.set_facecolor("#ffffff")
    ax_g.set_xlim(0, L)
    ax_g.set_ylim(0, 1)
    ax_g.set_yticks([])
    ax_g.set_xticks([])
    ax_g.set_ylabel("Genes", color="black", fontsize=9, labelpad=4)

    gene_spans: Dict[str, List] = defaultdict(list)
    cur_gene, g_start = None, 0
    for col in range(L):
        g = col_to_gene.get(col)
        if g != cur_gene:
            if cur_gene:
                gene_spans[cur_gene].append((g_start, col))
            g_start, cur_gene = col, g
    if cur_gene:
        gene_spans[cur_gene].append((g_start, L))

    gene_names = sorted(gene_spans, key=lambda g: gene_spans[g][0][0])
    used_colors = {
        g: GENE_COLORS[i % len(GENE_COLORS)]
        for i, g in enumerate(gene_names)
    }

    for gene in gene_names:
        color = used_colors[gene]
        for gs, ge in gene_spans[gene]:
            ax_g.add_patch(
                mpatches.Rectangle(
                    (gs, 0.1),
                    ge - gs,
                    0.8,
                    facecolor=color,
                    edgecolor="none",
                    alpha=0.88,
                )
            )
            if ge - gs > L * 0.018:
                ax_g.text(
                    (gs + ge) / 2,
                    0.5,
                    gene,
                    ha="center",
                    va="center",
                    fontsize=5.5,
                    color="black",
                    fontweight="bold",
                    clip_on=True,
                )

    legend_handles = [
        mpatches.Patch(color=used_colors[g], label=g) for g in gene_names[:14]
    ]
    ax_g.legend(
        handles=legend_handles,
        loc="upper right",
        fontsize=5,
        ncol=min(7, len(legend_handles)),
        facecolor="#ffffff",
        labelcolor="black",
        framealpha=0.85,
    )
    for spine in ax_g.spines.values():
        spine.set_visible(False)

    ax_e = axes[1]
    ax_e.set_facecolor("#ffffff")
    ax_e.set_xlim(0, L)
    ax_e.set_ylim(-0.05, 2.15)

    step = max(1, L // 8000)
    for col in range(0, L - 1, step):
        h = float(entropy[col])
        r_val = min(1.0, h / 1.5)
        b_val = max(0.0, 1.0 - h)
        g_val = max(0.0, 0.35 - abs(h - 1.0) * 0.35)
        ax_e.fill_between(
            [col, col + step], 0, h, color=(r_val, g_val, b_val, 0.55), linewidth=0
        )

    ax_e.plot(
        x,
        entropy_smooth,
        color="#000000",
        lw=1.3,
        alpha=0.95,
        label="Smoothed entropy (50-bp window)",
    )
    ax_e.axhline(
        ENTROPY_CONSERVED,
        color="#666666",
        lw=0.9,
        ls="--",
        alpha=0.75,
        label=f"Primer site threshold (H={ENTROPY_CONSERVED})",
    )
    ax_e.axhline(
        ENTROPY_VARIABLE,
        color="#333333",
        lw=0.9,
        ls="--",
        alpha=0.75,
        label=f"Variable amplicon threshold (H={ENTROPY_VARIABLE})",
    )

    for c in candidates[:10]:
        ax_e.axvspan(
            c["f_col_start"], c["f_col_end"], color="#666666", alpha=0.25, zorder=4
        )
        ax_e.axvspan(
            c["r_col_start"], c["r_col_end"], color="#999999", alpha=0.25, zorder=4
        )
        if c["rank"] <= 5:
            mid = (c["f_col_start"] + c["f_col_end"]) / 2
            ax_e.annotate(
                f"#{c['rank']}",
                xy=(mid, 1.9),
                fontsize=7,
                color="black",
                ha="center",
                fontweight="bold",
            )

    ax_e.set_ylabel("Shannon Entropy (bits)", color="black", fontsize=10)
    ax_e.set_xlabel("Alignment Column", color="black", fontsize=10)
    ax_e.tick_params(colors="black", labelsize=8)
    ax_e.legend(
        loc="upper right",
        fontsize=7.5,
        facecolor="#ffffff",
        labelcolor="black",
        framealpha=0.85,
    )
    for spine in ax_e.spines.values():
        spine.set_color("#000000")

    ax_p = axes[2]
    ax_p.set_facecolor("#ffffff")
    top_n = min(10, len(candidates))
    ax_p.set_xlim(0, L)
    ax_p.set_ylim(0, top_n + 0.5)
    ax_p.set_yticks([])
    ax_p.set_ylabel("Top Pairs", color="black", fontsize=9)
    ax_p.tick_params(colors="black", labelsize=7)
    for spine in ax_p.spines.values():
        spine.set_color("#000000")

    for c in candidates[:top_n]:
        y = top_n - c["rank"] + 0.5
        ax_p.barh(
            y,
            c["f_col_end"] - c["f_col_start"],
            left=c["f_col_start"],
            height=0.55,
            color="#666666",
            alpha=0.88,
        )
        amp_w = c["r_col_start"] - c["f_col_end"] - 1
        if amp_w > 0:
            ax_p.barh(
                y,
                amp_w,
                left=c["f_col_end"] + 1,
                height=0.25,
                color="#cccccc",
                alpha=0.55,
            )
        ax_p.barh(
            y,
            c["r_col_end"] - c["r_col_start"],
            left=c["r_col_start"],
            height=0.55,
            color="#999999",
            alpha=0.88,
        )
        ax_p.text(
            c["f_col_start"] - 20,
            y,
            f"#{c['rank']} {c['gene_region'][:12]} | {c['amplicon_size']}bp | "
            f"score:{c['composite_score']:.0f} | cov:{c['taxa_coverage_pct']}%",
            va="center",
            ha="right",
            fontsize=6,
            color="black",
        )

    fig.suptitle(
        "Mitochondrial Genome Conservation & Universal Primer Design",
        fontsize=13,
        color="black",
        fontweight="bold",
    )

    plt.tight_layout(rect=[0, 0, 1, 0.97])
    png = outdir / "conservation_heatmap.png"
    svg = outdir / "conservation_heatmap.svg"
    fig.savefig(png, dpi=300, bbox_inches="tight", facecolor=fig.get_facecolor())
    fig.savefig(svg, format="svg", bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)
    log.info("  conservation_heatmap.png + .svg")
    return png


def make_genome_map(parsed_files, candidates, outdir, log) -> Optional[Path]:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import matplotlib.patches as mpatches
    except ImportError:
        log.warning("  matplotlib not available - skipping genome map")
        return None

    ref_genes, ref_len = [], 16569
    for pf in parsed_files:
        if pf["prefix"].endswith(".0") and pf["def_info"]["genes"]:
            ref_genes = pf["def_info"]["genes"]
            ref_len = pf["def_info"]["length"] or 16569
            break

    if not ref_genes:
        log.warning("  no reference genes for genome map")
        return None

    type_colors = {
        "CDS": "#e0e0e0",
        "rRNA": "#cccccc",
        "tRNA": "#a0a0a0",
        "D-loop": "#808080",
        "misc_RNA": "#606060",
    }

    seen_keys, unique_genes = set(), []
    for g in sorted(ref_genes, key=lambda x: x["start"]):
        key = normalise_gene_name(g["name"])
        if key not in seen_keys:
            seen_keys.add(key)
            unique_genes.append({**g, "name": key})

    fig, axes = plt.subplots(
        3, 1, figsize=(22, 8), gridspec_kw={"height_ratios": [2.5, 0.5, 2]}
    )
    fig.patch.set_facecolor("#ffffff")

    ax_m = axes[0]
    ax_m.set_facecolor("#ffffff")
    ax_m.set_xlim(0, ref_len)
    ax_m.set_ylim(-1.8, 2.2)
    ax_m.axis("off")

    ax_m.plot(
        [0, ref_len], [0, 0], color="#000000", lw=4, zorder=1, solid_capstyle="round"
    )

    for g in unique_genes:
        color = type_colors.get(g["type"], "#e0e0e0")
        y = 0.85 if g["type"] == "tRNA" else -0.85
        h = 0.55 if g["type"] == "tRNA" else 0.75
        w = max(g["end"] - g["start"], int(ref_len * 0.005))
        ax_m.add_patch(
            mpatches.FancyBboxPatch(
                (g["start"], y - h / 2),
                w,
                h,
                boxstyle="round,pad=0.05",
                facecolor=color,
                edgecolor="#ffffff",
                lw=0.5,
                alpha=0.92,
                zorder=2,
            )
        )
        if w > ref_len * 0.025:
            ax_m.text(
                g["start"] + w / 2,
                y,
                g["name"][:6],
                ha="center",
                va="center",
                fontsize=5.5,
                color="black",
                fontweight="bold",
                clip_on=True,
            )

    sb = 1000
    ax_m.plot([ref_len * 0.01, ref_len * 0.01 + sb], [1.7, 1.7], color="black", lw=2)
    ax_m.text(
        ref_len * 0.01 + sb / 2,
        1.85,
        "1 kb",
        ha="center",
        va="bottom",
        fontsize=8,
        color="black",
    )

    legend_handles = [mpatches.Patch(color=c, label=t) for t, c in type_colors.items()]
    ax_m.legend(
        handles=legend_handles,
        loc="upper right",
        fontsize=8,
        facecolor="#ffffff",
        labelcolor="black",
        framealpha=0.9,
    )
    ax_m.set_title(
        "Mitochondrial Genome Annotation & Top Primer Locations",
        color="black",
        fontsize=12,
        fontweight="bold",
        pad=6,
    )

    ax_a = axes[1]
    ax_a.set_facecolor("#ffffff")
    ax_a.set_xlim(0, ref_len)
    ax_a.set_ylim(0, 1)
    ax_a.axis("off")
    for t in range(0, ref_len + 1, 2000):
        ax_a.axvline(t, color="#888888", lw=0.5, alpha=0.6)
        ax_a.text(
            t, 0.5, f"{t//1000}k", ha="center", va="center", fontsize=7, color="#000000"
        )

    ax_pr = axes[2]
    ax_pr.set_facecolor("#ffffff")
    top_n = min(8, len(candidates))

    if not candidates:
        ax_pr.text(
            ref_len / 2,
            0.5,
            "No primer pairs found",
            ha="center",
            va="center",
            color="black",
            fontsize=12,
        )
        ax_pr.axis("off")
    else:

        aln_max = max(c["r_col_end"] for c in candidates[:top_n])
        scale = ref_len / aln_max if aln_max else 1.0

        ax_pr.set_xlim(0, ref_len)
        ax_pr.set_ylim(0, top_n + 0.5)
        ax_pr.axis("off")

        for c in candidates[:top_n]:
            y = top_n - c["rank"] + 0.5
            fp1 = int(c["f_col_start"] * scale)
            fp2 = int(c["f_col_end"] * scale)
            rp1 = int(c["r_col_start"] * scale)
            rp2 = int(c["r_col_end"] * scale)
            am1 = fp2 + 1
            am2 = rp1 - 1

            ax_pr.plot([fp1, rp2], [y, y], color="#000000", lw=1.5, alpha=0.8)
            ax_pr.barh(y, fp2 - fp1, left=fp1, height=0.55, color="#666666", alpha=0.9)
            if am2 > am1:
                ax_pr.barh(
                    y, am2 - am1, left=am1, height=0.28, color="#cccccc", alpha=0.6
                )
            ax_pr.barh(y, rp2 - rp1, left=rp1, height=0.55, color="#999999", alpha=0.9)

            lbl = (
                f"#{c['rank']} | {c['gene_region'][:14]} | "
                f"Score:{c['composite_score']:.0f} | "
                f"{c['amplicon_size']}bp | "
                f"Cov:{c['taxa_coverage_pct']}% | "
                f"Disc:{c['discrimination_score']:.3f}"
            )
            ax_pr.text(
                fp1 - ref_len * 0.005,
                y,
                lbl,
                va="center",
                ha="right",
                fontsize=6,
                color="black",
            )

        primer_legend = [
            mpatches.Patch(color="#666666", label="Forward primer"),
            mpatches.Patch(color="#999999", label="Reverse primer"),
            mpatches.Patch(color="#cccccc", label="Variable amplicon"),
        ]
        ax_pr.legend(
            handles=primer_legend,
            loc="lower right",
            fontsize=8,
            facecolor="#ffffff",
            labelcolor="black",
            framealpha=0.9,
        )
        ax_pr.set_title(
            "Top Primer Pair Positions (Approximated to Reference Genome)",
            color="black",
            fontsize=10,
            fontweight="bold",
        )

    plt.tight_layout(h_pad=0.2)
    png = outdir / "primer_location_map.png"
    svg = outdir / "primer_location_map.svg"
    fig.savefig(png, dpi=300, bbox_inches="tight", facecolor=fig.get_facecolor())
    fig.savefig(svg, format="svg", bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)
    log.info("  primer_location_map.png + .svg")
    return png


def generate_report(
    parsed_files, preflight, aln_qc, candidates, params, run_meta, outdir, log
):
    mafft_strategy = run_meta.get("mafft_strategy", "auto")

    md = []

    def a(m=""):
        md.append(m)

    def rule():
        a("---")

    ts = run_meta["timestamp"]
    n = preflight["n_sequences"]
    ndiv = preflight["divergence_level"]

    a("# Universal Mitochondrial Primer Design Report")
    a(f"**Generated:** {ts}  |  **Version:** {VERSION}")
    a(f"**Source:** `{run_meta['source_dir']}`  |  **Output:** `{run_meta['outdir']}`")
    a(f"**Mode:** {'AUTO (self-configured)' if params.get('auto_mode') else 'MANUAL'}")
    a()
    rule()

    a("## 1. Dataset Summary")
    a(f"| Parameter | Value |")
    a(f"|---|---|")
    a(f"| Total sequences | {n} |")
    a(f"| Mean genome length | {preflight['mean_length_bp']:,} bp |")
    a(
        f"| Min / Max length | {preflight['min_length_bp']:,} / {preflight['max_length_bp']:,} bp |"
    )
    a(f"| Mean GC content | {preflight['mean_gc_pct']}% |")
    a(
        f"| Mean pairwise divergence | {preflight['mean_pairwise_divergence']} ({ndiv}) |"
    )
    a()

    species_map: Dict[str, List[str]] = defaultdict(list)
    for pf in parsed_files:
        org = pf["def_info"]["organism"]
        acc = pf["def_info"]["accession"]
        species_map[org].append(f"{acc} ({pf['prefix']})")

    a("### Sequences per Organism")
    a("| # | Organism | Accessions (prefix) |")
    a("|---|---|---|")
    for i, (org, accs) in enumerate(species_map.items(), 1):
        a(f"| {i} | *{org}* | {', '.join(accs)} |")
    a()
    rule()

    a("## 2. Analysis Parameters")
    if params.get("auto_mode"):
        a("> auto mode: parameters set from dataset statistics.")
        a()
    a("| Parameter | Value |")
    a("|---|---|")
    rows = [
        ("Min taxa coverage",          f"{params['min_taxa_coverage']:.1%}"),
        ("Max degenerate bases/primer", str(params["max_degenerate"])),
        ("Amplicon size range",         f"{params['amplicon_min']}-{params['amplicon_max']} bp"),
        ("Primer length range",         f"{params['primer_len_min']}-{params['primer_len_max']} bp"),
        ("Tm range",                    f"{params['tm_min']}\u2013{params['tm_max']} \u00b0C"),
        ("GC content range",            f"{params['gc_min']}-{params['gc_max']}%"),
        ("Hairpin \u0394G cutoff",            f"> {HAIRPIN_DG_CUT} kcal/mol"),
        ("Dimer \u0394G cutoff",              f"> {DIMER_DG_CUT} kcal/mol"),
        ("MAFFT strategy",              mafft_strategy),
        ("Tm model",                    "SantaLucia NN + Primer3"),
    ]
    for name, val in rows:
        a(f"| {name} | {val} |")
    a()
    rule()

    a("## 3. Alignment Quality Control (MAFFT)")
    a("| Metric | Value |")
    a("|---|---|")
    a(f"| Sequences aligned | {aln_qc['n_sequences']} |")
    a(f"| Alignment length | {aln_qc['alignment_length']:,} columns |")
    a(f"| Mean pairwise identity | {aln_qc['mean_identity_pct']}% |")
    a(f"| Mean gap fraction | {aln_qc['mean_gap_pct']}% |")
    a()
    if aln_qc["high_gap_sequences"]:
        a("> sequences with >10% gaps (check assemblies):")
        for lbl, pct in aln_qc["high_gap_sequences"][:5]:
            a(f">   {lbl}  {pct}%")
    a()
    rule()

    a("## 4. Primer Design Results")
    a(f"**Total primer pairs passing all filters:** {len(candidates):,}")
    a()
    if candidates:
        gene_counts = Counter(c["gene_region"] for c in candidates)
        best_by_gene = {}
        for c in candidates:
            g = c["gene_region"]
            if g not in best_by_gene or c["composite_score"] > best_by_gene[g]:
                best_by_gene[g] = c["composite_score"]
        a("### Candidates by Gene Region")
        a("| Gene Region | Pairs | Best Score |")
        a("|---|---|---|")
        for gene, cnt in sorted(
            gene_counts.items(), key=lambda x: -best_by_gene.get(x[0], 0)
        ):
            a(f"| {gene} | {cnt:,} | {best_by_gene[gene]:.1f}/100 |")
    a()
    rule()

    a("## 5. Top Primer Pairs - Full Details")
    a()
    for c in candidates[:20]:
        a(
            f"### Rank #{c['rank']}  .  {c['pair_id']}  .  Score: {c['composite_score']:.1f}/100"
        )
        a(
            f"**Gene region:** {c['gene_region']}  |  **Amplicon:** {c['amplicon_size']} bp"
        )
        a()
        a("#### Primer Sequences")
        a("```")
        a(f"Forward (5'->3'): {c['forward_seq']}")
        a(f"Reverse (5'->3'): {c['reverse_seq']}")
        a("```")
        a()
        a("#### Thermodynamics")
        a("| Parameter | Forward | Reverse |")
        a("|---|---|---|")
        a(f"| Length | {c['forward_len']} bp | {c['reverse_len']} bp |")
        a(f"| Tm (SantaLucia 1998) | {c['f_tm_sl98']} °C | {c['r_tm_sl98']} °C |")
        fp3 = f"{c['f_tm_primer3']} °C" if c["f_tm_primer3"] else "N/A"
        rp3 = f"{c['r_tm_primer3']} °C" if c["r_tm_primer3"] else "N/A"
        a(f"| Tm (Primer3) | {fp3} | {rp3} |")
        a(f"| GC% | {c['f_gc_pct']}% | {c['r_gc_pct']}% |")
        a(f"| Degenerate bases | {c['f_degenerate']} | {c['r_degenerate']} |")
        a(f"| 3' GC clamp (last 5) | {c['f_gc_clamp']}/5 | {c['r_gc_clamp']}/5 |")
        a()
        a("#### Secondary Structure")
        a("| Check | Forward | Reverse | Pair |")
        a("|---|---|---|---|")
        a(
            f"| Hairpin ΔG | {c['f_hairpin_dg']} kcal/mol | {c['r_hairpin_dg']} kcal/mol | - |"
        )
        a(
            f"| Self-dimer ΔG | {c['f_homodimer_dg']} kcal/mol | {c['r_homodimer_dg']} kcal/mol | - |"
        )
        a(f"| Heterodimer ΔG | - | - | {c['heterodimer_dg']} kcal/mol |")
        a()
        a("#### Coverage & Discrimination")
        a(
            f"- **Taxa coverage:** {c['taxa_coverage_pct']}% ({c['taxa_hits']}/{n} sequences)"
        )
        a(
            f"- **Amplicon entropy:** {c['amplicon_entropy']:.3f} bits (0=conserved, 2=max variable)"
        )
        a(f"- **Species discrimination score:** {c['discrimination_score']:.4f}")
        a()
        a("#### Alignment Coordinates")
        a(f"- Forward: col {c['f_col_start']:,}-{c['f_col_end']:,}")
        a(f"- Reverse: col {c['r_col_start']:,}-{c['r_col_end']:,}")
        a()
        rule()

    (outdir / "primer_report.md").write_text("\n".join(md), encoding="utf-8")
    log.info("  primer_report.md")


def generate_primer_images(outdir_path, output_images_dir, log: logging.Logger):
    import matplotlib.pyplot as plt
    import matplotlib.patches as patches

    outdir = Path(outdir_path)
    fasta_path = outdir / "all_genomes_aligned.fasta"
    csv_path = outdir / "primer_candidates.csv"
    img_dir = Path(output_images_dir)
    img_dir.mkdir(parents=True, exist_ok=True)

    aln = list(SeqIO.parse(fasta_path, "fasta"))
    seqs = [str(record.seq).lower() for record in aln]
    names = [record.description for record in aln]
    n_seqs = len(seqs)

    base_rgb = {
        "a": (0.878, 0.878, 0.878),
        "t": (0.800, 0.800, 0.800),
        "c": (0.627, 0.627, 0.627),
        "g": (0.502, 0.502, 0.502),
        "-": (1.000, 1.000, 1.000),
        "n": (0.941, 0.941, 0.941),
    }
    _default_rgb = (0.867, 0.867, 0.867)

    with open(csv_path, "r") as f:
        reader = csv.DictReader(f)
        for i, row in enumerate(reader):
            if not row["pair_id"]:
                continue

            f_start = int(row["f_col_start"]) - 1
            f_end = int(row["f_col_end"]) - 1
            r_start = int(row["r_col_start"]) - 1
            r_end = int(row["r_col_end"]) - 1

            pad = 10
            plot_start = max(0, f_start - pad)
            plot_end = min(len(seqs[0]), r_end + pad + 1)
            n_cols = plot_end - plot_start

            img = np.array(
                [
                    [base_rgb.get(seqs[y][col], _default_rgb) for col in range(plot_start, plot_end)]
                    for y in range(n_seqs)
                ],
                dtype=np.float32,
            )

            fig_width = max(10, n_cols * 0.15)
            fig_height = max(5, n_seqs * 0.15)
            fig, ax = plt.subplots(figsize=(fig_width, fig_height), dpi=150)

            ax.imshow(img, aspect="auto", interpolation="nearest")

            for y in range(n_seqs):
                for x, col in enumerate(range(plot_start, plot_end)):
                    base = seqs[y][col]
                    if base != "-":
                        ax.text(
                            x, y, base,
                            ha="center", va="center",
                            fontsize=8,
                            color="black",
                            fontfamily="monospace",
                            fontweight="medium",
                        )

            for col, width in [
                (f_start - plot_start, f_end - f_start + 1),
                (r_start - plot_start, r_end - r_start + 1),
            ]:
                ax.add_patch(patches.Rectangle(
                    (col - 0.5, -0.5), width, n_seqs,
                    linewidth=3, edgecolor="black", facecolor=(0.5, 0.5, 0.5, 0.3), linestyle="--",
                ))

            ticks = np.arange(0, n_cols, 10)
            ax.set_xticks(ticks)
            ax.set_xticklabels(
                [str(plot_start + t + 1) for t in ticks], fontsize=10
            )
            ax.xaxis.tick_top()

            ax.set_yticks(range(n_seqs))
            ax.set_yticklabels(names, fontsize=8, fontfamily="monospace")

            for spine in ax.spines.values():
                spine.set_visible(False)

            plt.title(f"Alignment Region for {row['pair_id']}", pad=25)
            plt.tight_layout()

            out_file = img_dir / f"{row['rank']}_{row['pair_id']}_alignment.png"
            plt.savefig(out_file, bbox_inches="tight")
            plt.close()
            log.info(f"  {out_file.name}")



def get_consensus(aln_col):
    bases = [b for b in aln_col if b != "-"]
    if not bases:
        return "-"
    counts = Counter(bases)

    return counts.most_common(1)[0][0]


def generate_reports(outdir_path, output_reports_dir, log: logging.Logger):
    outdir = Path(outdir_path)
    fasta_path = outdir / "all_genomes_aligned.fasta"
    csv_path = outdir / "primer_candidates.csv"
    rep_dir = Path(output_reports_dir)
    rep_dir.mkdir(parents=True, exist_ok=True)

    aln = list(SeqIO.parse(fasta_path, "fasta"))
    seqs = [str(record.seq).upper() for record in aln]
    names = [record.description for record in aln]
    n_seqs = len(seqs)

    with open(csv_path, "r") as f:
        reader = csv.DictReader(f)
        for row in reader:
            if not row.get("pair_id"):
                continue

            pair_id = row["pair_id"]
            rank = row["rank"]
            f_start = int(row["f_col_start"]) - 1
            r_end = int(row["r_col_end"]) - 1

            report_lines = []
            report_lines.append(f"AMPLICON REPORT: {pair_id} (Rank {rank})")
            report_lines.append(f"Gene Region   : {row['gene_region']}")
            report_lines.append(
                f"Forward Primer: {row['forward_seq']} (Col {row['f_col_start']} to {row['f_col_end']})"
            )
            report_lines.append(
                f"Reverse Primer: {row['reverse_seq']} (Col {row['r_col_start']} to {row['r_col_end']})"
            )
            report_lines.append(f"Target Size   : {row['amplicon_size']} bp\n")

            amp_cols = []
            for col_idx in range(f_start, r_end + 1):
                col_chars = [seq[col_idx] for seq in seqs]
                amp_cols.append(col_chars)

            consensus_seq = "".join([get_consensus(col) for col in amp_cols])

            report_lines.append("\nAMPLICON REGION")
            report_lines.append(f"Length (gapped) : {len(consensus_seq)} columns")
            report_lines.append(f"Consensus Seq   : {consensus_seq}\n")

            variable_sites = []
            for i, col in enumerate(amp_cols):
                unique_bases = set(col)
                if len(unique_bases) > 1:
                    variable_sites.append(i)

            report_lines.append(
                f"\nVARIABLE SITES ({len(variable_sites)}/{len(amp_cols)} columns)"
            )
            if not variable_sites:
                report_lines.append(
                    "None. Amplicon is 100% identical across all species.\n"
                )
            else:
                report_lines.append(
                    f"{len(variable_sites)} columns contain at least one mutation across the dataset.\n"
                )

            report_lines.append("\nPER-SPECIES BREAKDOWN")
            gapped_seqs = []
            for i in range(n_seqs):
                sp_name = names[i]
                sp_amp_gapped = "".join(
                    [amp_cols[col_idx][i] for col_idx in range(len(amp_cols))]
                )
                gapped_seqs.append(sp_amp_gapped)
                sp_amp_ungapped = sp_amp_gapped.replace("-", "")

                snps = []
                for idx in variable_sites:
                    sp_base = sp_amp_gapped[idx]
                    cons_base = consensus_seq[idx]
                    if sp_base != cons_base:
                        snps.append(f"pos {idx + 1}: {sp_base} (ref {cons_base})")

                report_lines.append(f"> {sp_name}")
                report_lines.append(f"  Length : {len(sp_amp_ungapped)} bp")

                if snps:
                    report_lines.append(f"  SNPs   : {', '.join(snps)}")
                else:
                    report_lines.append(f"  SNPs   : identical to consensus")

                seq_chunks = [
                    sp_amp_ungapped[j : j + 80]
                    for j in range(0, len(sp_amp_ungapped), 80)
                ]
                if not seq_chunks:
                    report_lines.append("  Seq    : [No sequence data in this region]")
                else:
                    report_lines.append("  Seq    : " + seq_chunks[0])
                    for chunk in seq_chunks[1:]:
                        report_lines.append("           " + chunk)
                report_lines.append("")

            seq_to_species = defaultdict(list)
            for i in range(n_seqs):
                sp_short = (
                    names[i].split("|")[1].strip() if "|" in names[i] else names[i][:15]
                )
                seq_to_species[gapped_seqs[i]].append(sp_short)

            report_lines.append("\nRESOLUTION REPORT")

            cross_species_groups = []
            resolvable_species = set()

            for sps in seq_to_species.values():
                unique_sp_names = sorted(list(set(sps)))
                if len(unique_sp_names) > 1:
                    cross_species_groups.append(unique_sp_names)
                else:
                    resolvable_species.add(unique_sp_names[0])

            if cross_species_groups:
                report_lines.append(
                    "These species have IDENTICAL amplicons (cannot be distinguished):"
                )
                for idx, group in enumerate(cross_species_groups):
                    report_lines.append(f"- Group {idx+1}: {', '.join(group)}")
            else:
                report_lines.append(
                    "No species share identical amplicons! All are fully resolvable."
                )

            report_lines.append(
                "\nThese species have UNIQUE amplicons (can be perfectly identified):"
            )
            if resolvable_species:
                for sp in sorted(list(resolvable_species)):
                    report_lines.append(f"- {sp}")
            else:
                report_lines.append("- None")

            out_file = rep_dir / f"{rank}_{pair_id}_amplicon_report.txt"
            with open(out_file, "w") as out:
                out.write("\n".join(report_lines) + "\n")

            log.info(f"  {out_file.name}")


def run_pipeline(args: argparse.Namespace) -> None:
    source_dir = Path(args.source).resolve()
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    primer3_ok = check_dependencies()
    log = setup_logging(outdir, verbose=getattr(args, "verbose", False))

    log.info(BANNER)
    log.info(f"Started  : {datetime.now():%Y-%m-%d %H:%M:%S}")
    log.info(f"Source   : {source_dir}")
    log.info(f"Output   : {outdir}")
    log.info(f"Mode     : {'AUTO' if args.auto else 'MANUAL'}")
    log.info(
        f"primer3: {'installed' if primer3_ok else 'not found (SantaLucia NN only)'}"
    )
    log.info("")

    log.info("--- File Discovery ---")
    pairs = discover_file_pairs(source_dir, log)
    if not pairs:
        log.error("no file pairs found - check names share a numeric prefix")
        sys.exit(1)

    parsed_files, sequences = [], []
    for pair in pairs:
        def_info = parse_def_file(pair["def_path"], log)
        fasta_result = parse_fasta_file(pair["fasta_path"], log)
        if not fasta_result:
            continue
        fasta_id, fasta_seq = fasta_result
        organism = def_info.get("organism", "Unknown").replace(" ", "_")
        label = f"{fasta_id} | {organism} | {pair['prefix']}"
        parsed_files.append(
            {
                "prefix": pair["prefix"],
                "label": label,
                "def_info": def_info,
                "seq": fasta_seq,
            }
        )
        sequences.append((label, fasta_seq))

    log.info(f"  {len(sequences)} sequences loaded")

    log.info("\n--- Pre-flight Analysis ---")
    params, preflight = run_preflight(sequences, args, log)

    log.info("\n--- Alignment ---")
    combined = outdir / "all_genomes_combined.fasta"
    aligned = outdir / "all_genomes_aligned.fasta"

    with open(combined, "w", encoding="utf-8") as f:
        for label, seq in sequences:
            f.write(f">{label}\n")
            for i in range(0, len(seq), 70):
                f.write(seq[i : i + 70] + "\n")
    log.info(f"  {combined.name} written ({len(sequences)} sequences)")

    threads = getattr(args, "threads", -1)
    if threads == -1:
        threads = os.cpu_count() or 4

    mafft_strategy = "auto (cached)"
    if aligned.exists() and not getattr(args, "force_realign", False):
        log.info(f"  {aligned.name} exists - skipping MAFFT (--force-realign to redo)")
    else:
        mafft_strategy = run_mafft(combined, aligned, threads, log)
    if not mafft_strategy:
        log.error("MAFFT failed")
        sys.exit(1)

    aln = load_alignment(aligned)
    if not aln:
        log.error("aligned FASTA is empty")
        sys.exit(1)
    aln_qc = alignment_qc(aln, log)

    log.info("\n--- Gene Coordinate Mapping ---")
    col_to_gene = build_gene_map(aln, parsed_files, log)

    log.info("\n--- Conservation Analysis ---")
    entropy, gap_frac, col_bases, entropy_smooth = compute_conservation(aln, log)

    log.info("\n--- Primer Design ---")
    candidates = design_primer_pairs(
        aln, entropy, gap_frac, col_bases, col_to_gene, params, log
    )
    if not candidates:
        log.warning("no primer pairs passed filters - try --auto or --max-degenerate 3")

    log.info("\n--- Scoring & Ranking ---")
    candidates = score_and_rank(candidates, params, log)

    log.info("\n--- Output Generation ---")

    write_csv(candidates, outdir, log)

    try:
        make_conservation_heatmap(
            entropy, entropy_smooth, col_to_gene, candidates, outdir, log
        )
    except Exception as exc:
        log.warning(f"  heatmap: {exc}")

    try:
        make_genome_map(parsed_files, candidates, outdir, log)
    except Exception as exc:
        log.warning(f"  genome map: {exc}")

    run_meta = {
        "timestamp": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        "source_dir": str(source_dir),
        "outdir": str(outdir),
        "version": VERSION,
        "mafft_strategy": mafft_strategy,
    }
    generate_report(
        parsed_files, preflight, aln_qc, candidates, params, run_meta, outdir, log
    )

    try:
        generate_primer_images(str(outdir), str(outdir / "alignment_images"), log)
    except Exception as exc:
        log.warning(f"  alignment images: {exc}")

    try:
        generate_reports(str(outdir), str(outdir / "amplicon_reports"), log)
    except Exception as exc:
        log.warning(f"  amplicon reports: {exc}")

    log.info("")
    log.info(f"done  {len(sequences)} seqs  {aln_qc['alignment_length']:,} cols  {len(candidates):,} pairs")
    if candidates:
        t = candidates[0]
        log.info(
            f"top   {t['pair_id']}  {t['gene_region']}  "
            f"score={t['composite_score']}/100  cov={t['taxa_coverage_pct']}%  "
            f"disc={t['discrimination_score']:.3f}"
        )
    for f in sorted(outdir.iterdir()):
        sz = f.stat().st_size
        log.info(
            f"  {f.name:<45} "
            f"{'%.1f KB' % (sz/1024) if sz < 1e6 else '%.1f MB' % (sz/1e6)}"
        )


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="SESHAT.py",
        description=textwrap.dedent(
            """
            System for Evaluating Sequence Homology and Amplicon Targeting
            """
            + VERSION
            + """

            Designs universal primers from a set of mitochondrial genome
            sequences (.txt FASTA + .Def GenBank).  Works for any number
            of taxa.  Use --auto to set parameters automatically.
        """
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=textwrap.dedent(
            """\
            examples:

            python SESHAT.py --source /path/to/sequences --outdir out --auto

            python SESHAT.py --source /path/to/sequences --outdir out \\
                --auto --amplicon-max 120

            python SESHAT.py --source /path/to/sequences --outdir out \\
                --min-taxa-coverage 0.90 --max-degenerate 2 \\
                --amplicon-min 80 --amplicon-max 150

            add --force-realign to redo the alignment if you changed input files
        """
        ),
    )

    req = p.add_argument_group("Required")
    req.add_argument(
        "--source",
        required=True,
        metavar="DIR",
        help="Directory with .txt (FASTA) and .Def (GenBank) file pairs",
    )
    req.add_argument(
        "--outdir",
        required=True,
        metavar="DIR",
        help="Output directory (created if absent)",
    )

    mode = p.add_argument_group("Mode")
    mode.add_argument(
        "--auto",
        action="store_true",
        help="Self-configure all parameters from dataset statistics",
    )

    design = p.add_argument_group("Primer Design  (manual / semi-auto override)")
    design.add_argument(
        "--min-taxa-coverage",
        type=float,
        default=None,
        metavar="FRAC",
        help="Min fraction of taxa a primer must amplify  [auto]",
    )
    design.add_argument(
        "--max-degenerate",
        type=int,
        default=None,
        metavar="N",
        help="Max IUPAC degenerate bases per primer  [auto]",
    )
    design.add_argument(
        "--amplicon-min",
        type=int,
        default=None,
        metavar="BP",
        help="Minimum amplicon size  [auto]",
    )
    design.add_argument(
        "--amplicon-max",
        type=int,
        default=None,
        metavar="BP",
        help="Maximum amplicon size  [auto]",
    )
    design.add_argument(
        "--primer-len-min",
        type=int,
        default=D_PRIMER_LEN_MIN,
        metavar="BP",
        help=f"Min primer length  [default: {D_PRIMER_LEN_MIN}]",
    )
    design.add_argument(
        "--primer-len-max",
        type=int,
        default=D_PRIMER_LEN_MAX,
        metavar="BP",
        help=f"Max primer length  [default: {D_PRIMER_LEN_MAX}]",
    )
    design.add_argument(
        "--tm-min",
        type=float,
        default=D_TM_MIN,
        metavar="°C",
        help=f"Min Tm  [default: {D_TM_MIN}]",
    )
    design.add_argument(
        "--tm-max",
        type=float,
        default=D_TM_MAX,
        metavar="°C",
        help=f"Max Tm  [default: {D_TM_MAX}]",
    )
    design.add_argument(
        "--gc-min",
        type=float,
        default=D_GC_MIN,
        metavar="%",
        help=f"Min GC%%  [default: {D_GC_MIN}]",
    )
    design.add_argument(
        "--gc-max",
        type=float,
        default=D_GC_MAX,
        metavar="%",
        help=f"Max GC%%  [default: {D_GC_MAX}]",
    )

    misc = p.add_argument_group("Misc")
    misc.add_argument(
        "--max-gap-fraction",
        type=float,
        default=None,
        metavar="FRAC",
        help="Max gap fraction per alignment column to use in primer sites  [auto]",
    )
    misc.add_argument(
        "--threads",
        type=int,
        default=-1,
        metavar="N",
        help="MAFFT threads (-1 = all CPUs)",
    )
    misc.add_argument(
        "--force-realign",
        action="store_true",
        help="Re-run MAFFT even if aligned FASTA already exists",
    )
    misc.add_argument(
        "--verbose", action="store_true", help="Debug-level console logging"
    )
    misc.add_argument("--version", action="version", version=f"%(prog)s {VERSION}")

    return p


def main():
    parser = build_parser()
    args = parser.parse_args()

    args.explicit_cov = args.min_taxa_coverage is not None
    args.explicit_degen = args.max_degenerate is not None
    args.explicit_amp = args.amplicon_min is not None or args.amplicon_max is not None
    args.explicit_gap = args.max_gap_fraction is not None

    if not args.explicit_cov:
        args.min_taxa_coverage = D_MIN_TAXA_COV
    if not args.explicit_degen:
        args.max_degenerate = D_MAX_DEGENERATE
    if args.amplicon_min is None:
        args.amplicon_min = D_AMPLICON_MIN
    if args.amplicon_max is None:
        args.amplicon_max = D_AMPLICON_MAX
    if not args.explicit_gap:
        args.max_gap_fraction = D_MAX_GAP_FRAC

    if not args.auto and not any([args.explicit_cov, args.explicit_degen, args.explicit_amp]):
        print("tip: --auto sets all parameters from the data (good for a first run)")

    run_pipeline(args)


if __name__ == "__main__":
    main()
