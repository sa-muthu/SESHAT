# System for Evaluating Sequence Homology and Amplicon Targeting

![Python Version](https://img.shields.io/badge/python-3.9+-blue.svg)
![License](https://img.shields.io/badge/license-MIT-green.svg)

This Python pipeline automates the design of universal PCR primers across diverse mitochondrial genomes, with a particular focus on ancient DNA (aDNA) and sedimentary ancient DNA (sedaDNA). Because DNA recovered from these sources is often highly fragmented, the pipeline identifies short, highly conserved amplicons, typically between 60 and 150 bp, that are more likely to amplify successfully across divergent taxa. I’ve uploaded a sample dataset (Source files) and its corresponding output (example_run), both of which were used during my Summer 2026 internship at Madurai Kamaraj University, Madurai, to demonstrate the workflow.

Designing universal primers that work across distantly related species is often a tedious, trial-and-error process. This pipeline streamlines that task by aligning sequences, mapping gene coordinates, identifying conserved regions using Shannon entropy, and evaluating candidate primers based on melting temperature (SantaLucia nearest-neighbor model), as well as potential hairpin and primer-dimer formation.

---

## What it does

- Aligns your mitochondrial genomes using MAFFT.
- Maps out gene boundaries from NCBI GenBank annotations (`.Def` files).
- Finds conserved regions using entropy profiling.
- Runs thermodynamic checks (with optional Primer3 integration) to make sure your primers will actually work in the lab.
- Filters out primers with poor taxonomic coverage or excessive gaps.
- Spits out monochrome plots and alignment visuals showing exactly where your primers land.
- Runs everything smoothly from a single Python script.

---

## Setup

You'll need Python 3.9+ and `mafft` installed on your system.

Install the Python dependencies:
```bash
pip install -r requirements.txt
```

*(Optional)* If you want to use the Primer3 thermodynamic model for secondary-structure checks, you can install the python bindings:
```bash
pip install primer3-py>=0.6.1
```

---

## How to use it

### 1. Preparing your data
Make a folder (like `Source Files/`) and dump your NCBI sequences in there. For each genome, you need the FASTA sequence (e.g., `1.0 Bos indicus.txt`) and the GenBank annotation (e.g., `1.0.Def`). The script pairs them up based on the number at the start of the file name.

### 2. Running the script
The script includes an `--auto` flag which automatically tweaks gap tolerance, degeneracy limits, and amplicon sizing based on how messy or divergent your input sequences are.

**Basic auto run:**
```bash
python SESHAT.py --source "Source Files" --outdir my_run --auto
```

**Targeted amplicon run (e.g., for highly degraded aDNA):**
You can run `--auto` while manually restricting the amplicon size:
```bash
python SESHAT.py --source "Source Files" --outdir example_run --auto --amplicon-min 60 --amplicon-max 125
```

**Manual parameters:**
If you don't want to use `--auto`, you can manually set the filters yourself:
```bash
python SESHAT.py --source "Source Files" --outdir my_run \
    --amplicon-min 80 --amplicon-max 150 \
    --max-gap-fraction 0.3 \
    --min-taxa-coverage 0.90 \
    --max-degenerate 2
```

Run `python SESHAT.py --help` to see all the available options.

---

## Outputs

Check the folder you passed to `--outdir`. You'll get:

- `primer_candidates.csv`: The final list of primer pairs, ranked by score.
- `primer_report.md` / `.txt`: A quick summary of the run and the top hits.
- `conservation_heatmap.png`: A plot showing primer locations mapped over sequence entropy.
- `primer_location_map.png`: A circular map showing where the primers hit the mitochondrial genome.
- `all_genomes_aligned.fasta`: The raw MAFFT alignment.
- `pipeline.log`: Full logs in case something breaks.
- `alignment_images/`: AliView-style PNGs of the alignment columns where your primers bind, so you can visually sanity-check the degenerate codes.
- `amplicon_reports/`: Plain-text breakdowns for every primer pair showing the consensus sequence, variable sites, and species distinguishability.
