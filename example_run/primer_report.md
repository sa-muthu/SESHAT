# Universal Mitochondrial Primer Design Report
**Generated:** 2026-07-17 04:48:04  |  **Version:** 1.0.0
**Source:** `/Users/sam/Documents/SESHAT/Source Files`  |  **Output:** `/Users/sam/Documents/SESHAT/output_60_125`
**Mode:** AUTO (self-configured)

---
## 1. Dataset Summary
| Parameter | Value |
|---|---|
| Total sequences | 39 |
| Mean genome length | 16,480 bp |
| Min / Max length | 16,299 / 16,902 bp |
| Mean GC content | 39.4% |
| Mean pairwise divergence | 0.934 (high) |

### Sequences per Organism
| # | Organism | Accessions (prefix) |
|---|---|---|
| 1 | *Bos indicus* | NC_005971.1 (1.0), AF492350.1 (1.1), OR639848.1 (1.2), AY126697.1 (1.3) |
| 2 | *Bos taurus* | NC_006853.1 (2.0), V00654.1 (2.1) |
| 3 | *Bubalus bubalis* | NC_049568.1 (3.0), LC742379.1 (3.1), OR766457.1 (3.2) |
| 4 | *Ovis aries* | NC_001941.1 (4.0), AF010406.1 (4.1), LC880089.1 (4.2) |
| 5 | *Capra hircus* | NC_005044.2 (5.0), KM093871.1 (5.1), KM670319.1 (5.2) |
| 6 | *Boselaphus tragocamelus* | NC_020614.1 (6.0), EF536350.1 (6.1) |
| 7 | *Antilope cervicapra* | NC_012098.1 (7.0), JN632598.1 (7.1) |
| 8 | *Sus scrofa* | NC_000845.1 (8.0), AF034253.1 (8.1) |
| 9 | *Equus caballus* | NC_091244.1 (9.0), AP013101.1 (9.1), AB859014.1 (9.2) |
| 10 | *Axis axis* | NC_020680.1 (10.0), JN632599.1 (10.1) |
| 11 | *Rusa unicolor* | NC_031835.1 (11.0) |
| 12 | *Rusa unicolor swinhoei* | EF035448.1 (11.1) |
| 13 | *Elephas maximus* | NC_005129.2 (12.0) |
| 14 | *Elephas maximus indicus* | OP575307.1 (12.1) |
| 15 | *Canis lupus familiaris* | NC_002008.4 (13.0), OP828680.1 (13.1) |
| 16 | *Bos gaurus* | NC_024818 (14.0), JN632604.1 (14.1) |
| 17 | *Mus musculus* | NC_005089.1 (15.0) |
| 18 | *Rattus rattus* | NC_012374.1 (16.0) |
| 19 | *Homo sapiens* | NC_012920.1 (17.0) |
| 20 | *Bos primigenius* | NC_013996.1 (18.0), GU985279.1 (18.1) |

---
## 2. Analysis Parameters
> auto mode: parameters set from dataset statistics.

| Parameter | Value |
|---|---|
| Min taxa coverage | 85.0% |
| Max degenerate bases/primer | 3 |
| Amplicon size range | 60-125 bp |
| Primer length range | 18-25 bp |
| Tm range | 52.0–68.0 °C |
| GC content range | 35.0-65.0% |
| Hairpin ΔG cutoff | > -2.0 kcal/mol |
| Dimer ΔG cutoff | > -6.0 kcal/mol |
| MAFFT strategy | FFT-NS-2 (Fast but rough) |
| Tm model | SantaLucia NN + Primer3 |

---
## 3. Alignment Quality Control (MAFFT)
| Metric | Value |
|---|---|
| Sequences aligned | 39 |
| Alignment length | 22,661 columns |
| Mean pairwise identity | 87.2% |
| Mean gap fraction | 27.3% |

> sequences with >10% gaps (check assemblies):
>   NC_005971.1 | Bos_indicus | 1.0  27.9%
>   AY126697.1 | Bos_indicus | 1.3  27.9%
>   NC_006853.1 | Bos_taurus | 2.0  27.9%
>   V00654.1 | Bos_taurus | 2.1  27.9%
>   NC_013996.1 | Bos_primigenius | 18.0  27.9%

---
## 4. Primer Design Results
**Total primer pairs passing all filters:** 4

### Candidates by Gene Region
| Gene Region | Pairs | Best Score |
|---|---|---|
| 12S_rRNA | 1 | 85.0/100 |
| 16S_rRNA | 1 | 81.7/100 |
| ND1 | 1 | 73.5/100 |
| CYTB | 1 | 73.3/100 |

---
## 5. Top Primer Pairs - Full Details

### Rank #1  .  PP_12S_rRNA_0001  .  Score: 85.0/100
**Gene region:** 12S_rRNA  |  **Amplicon:** 75 bp

#### Primer Sequences
```
Forward (5'->3'): GATTAGATACCCCACTATGC
Reverse (5'->3'): GTAGTWCTCTGGCGAATA
```

#### Thermodynamics
| Parameter | Forward | Reverse |
|---|---|---|
| Length | 20 bp | 18 bp |
| Tm (SantaLucia 1998) | 63.87 °C | 61.86 °C |
| Tm (Primer3) | 52.32 °C | 50.33 °C |
| GC% | 45.0% | 44.4% |
| Degenerate bases | 0 | 1 |
| 3' GC clamp (last 5) | 2/5 | 1/5 |

#### Secondary Structure
| Check | Forward | Reverse | Pair |
|---|---|---|---|
| Hairpin ΔG | 0.0 kcal/mol | 0.0 kcal/mol | - |
| Self-dimer ΔG | -1.71 kcal/mol | -3.29 kcal/mol | - |
| Heterodimer ΔG | - | - | -1.63 kcal/mol |

#### Coverage & Discrimination
- **Taxa coverage:** 89.7% (35/39 sequences)
- **Amplicon entropy:** 0.401 bits (0=conserved, 2=max variable)
- **Species discrimination score:** 0.2110

#### Alignment Coordinates
- Forward: col 2,099-2,118
- Reverse: col 2,156-2,173

---
### Rank #2  .  PP_16S_rRNA_0003  .  Score: 81.7/100
**Gene region:** 16S_rRNA  |  **Amplicon:** 67 bp

#### Primer Sequences
```
Forward (5'->3'): YTGTTAAYCCRACACAGG
Reverse (5'->3'): GTTTGCCGAGTTCCTTTT
```

#### Thermodynamics
| Parameter | Forward | Reverse |
|---|---|---|
| Length | 18 bp | 18 bp |
| Tm (SantaLucia 1998) | 63.88 °C | 65.01 °C |
| Tm (Primer3) | 52.31 °C | 53.45 °C |
| GC% | 38.9% | 44.4% |
| Degenerate bases | 3 | 0 |
| 3' GC clamp (last 5) | 3/5 | 1/5 |

#### Secondary Structure
| Check | Forward | Reverse | Pair |
|---|---|---|---|
| Hairpin ΔG | 0.0 kcal/mol | 0.0 kcal/mol | - |
| Self-dimer ΔG | -0.74 kcal/mol | -2.75 kcal/mol | - |
| Heterodimer ΔG | - | - | -1.62 kcal/mol |

#### Coverage & Discrimination
- **Taxa coverage:** 94.9% (37/39 sequences)
- **Amplicon entropy:** 0.310 bits (0=conserved, 2=max variable)
- **Species discrimination score:** 0.3480

#### Alignment Coordinates
- Forward: col 3,537-3,554
- Reverse: col 3,586-3,603

---
### Rank #3  .  PP_ND1_0004  .  Score: 73.5/100
**Gene region:** ND1  |  **Amplicon:** 77 bp

#### Primer Sequences
```
Forward (5'->3'): GAAGGAGARTCMGARCTAGT
Reverse (5'->3'): TCTGCTATRAARAAKAGGGC
```

#### Thermodynamics
| Parameter | Forward | Reverse |
|---|---|---|
| Length | 20 bp | 20 bp |
| Tm (SantaLucia 1998) | 66.3 °C | 65.27 °C |
| Tm (Primer3) | 54.65 °C | 53.63 °C |
| GC% | 40.0% | 35.0% |
| Degenerate bases | 3 | 3 |
| 3' GC clamp (last 5) | 2/5 | 4/5 |

#### Secondary Structure
| Check | Forward | Reverse | Pair |
|---|---|---|---|
| Hairpin ΔG | 0.0 kcal/mol | 0.0 kcal/mol | - |
| Self-dimer ΔG | -1.25 kcal/mol | -2.39 kcal/mol | - |
| Heterodimer ΔG | - | - | -2.14 kcal/mol |

#### Coverage & Discrimination
- **Taxa coverage:** 87.2% (34/39 sequences)
- **Amplicon entropy:** 0.378 bits (0=conserved, 2=max variable)
- **Species discrimination score:** 0.1600

#### Alignment Coordinates
- Forward: col 5,077-5,096
- Reverse: col 5,134-5,153

---
### Rank #4  .  PP_CYTB_0002  .  Score: 73.3/100
**Gene region:** CYTB  |  **Amplicon:** 122 bp

#### Primer Sequences
```
Forward (5'->3'): GGAGACCCAGAYAACTAYA
Reverse (5'->3'): ACBCCTCCTAGTTTRTTRGG
```

#### Thermodynamics
| Parameter | Forward | Reverse |
|---|---|---|
| Length | 19 bp | 20 bp |
| Tm (SantaLucia 1998) | 64.26 °C | 67.23 °C |
| Tm (Primer3) | 52.46 °C | 55.4 °C |
| GC% | 42.1% | 40.0% |
| Degenerate bases | 2 | 3 |
| 3' GC clamp (last 5) | 1/5 | 2/5 |

#### Secondary Structure
| Check | Forward | Reverse | Pair |
|---|---|---|---|
| Hairpin ΔG | 0.0 kcal/mol | 0.0 kcal/mol | - |
| Self-dimer ΔG | -1.85 kcal/mol | -2.24 kcal/mol | - |
| Heterodimer ΔG | - | - | -3.77 kcal/mol |

#### Coverage & Discrimination
- **Taxa coverage:** 89.7% (35/39 sequences)
- **Amplicon entropy:** 0.390 bits (0=conserved, 2=max variable)
- **Species discrimination score:** 0.1740

#### Alignment Coordinates
- Forward: col 16,756-16,774
- Reverse: col 16,858-16,877

---