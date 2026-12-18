# PlantsCode — Analysis code for plants-4727127 (MDPI Plants, round 2)

This directory archives the analysis pipeline supporting the round-2 revision of
manuscript **plants-4727127** (*MMM: A Deterministic Mendelian Mismatch Matrix
Framework for Germplasm Collection Quality Assessment, Demonstrated in Apple and
Sweet Cherry*), as requested by Reviewer 2. The deterministic MMM engine itself
(`../MMMAS_v1.5.py`, the v1.5.0 release) lives in the repository root; everything here builds on it.

## Layout

```
PlantsCode/
├── code/
│   ├── r2_supplementary_analyses/   all round-1 + round-2 response analyses (self-contained):
│   │   ├── mmm_core.py              shared MMM/relatedness core (path-resolved via parents[2])
│   │   ├── relatedness.py           Wang r / DPS similarity estimators
│   │   ├── run_analysis.py          MMMAS pipeline driver (panel build, MES grading, MGI)
│   │   ├── analyze_r1_2..7.py       round-1 supplementary analyses 2–7
│   │   ├── make_final_figures.py    response figures
│   │   ├── validate_relatedness.py  relatedness-estimator validation
│   │   ├── verify_all_analyses.py   unified end-to-end re-check of all headline numbers
│   │   ├── rerun_simulation_cherry_freqs.py        13-SSR direct-truth simulation (superseded 5k run)
│   │   ├── rerun_simulation_cherry_freqs_n40k.py   round-2 main point 1: species-pure cherry
│   │   │                                        frequencies, 40,000 pairs, seed 20268001
│   │   ├── archive_main_point_1.py                 archived first version of main point 1
│   │   ├── hub_conditioned_null.py  round-2 main point 3: hub-conditioned null, seed 20267309
│   │   ├── mmmd_pid_tolerant.py     round-2 main point 6: Mmmd dropout check, mismatch-tolerant
│   │   │                            rule, PID/PIDsib — seed 20267409
│   │   ├── auc_bootstrap_and_ch02g09.py  round-2 minor points 7–8: bootstrap AUC (2,000
│   │   │                            replicates, seeds 20267509/20267510) + CH02g09 sensitivity
│   │   └── regenerate_fig3b.py      Figure 3b replacement (sweet-cherry Mavg–Mzmp panel)
│   ├── japanese_pear_validation/
│   │   └── crosscheck.py            Japanese-pear pedigree consistency check (Sawamura 2008)
│   └── benchmark_data_generation/
│       └── moni.R               the ONLY R step: 10,000-accession benchmark dataset generator
├── data/
│   ├── genotypes/               SSR genotype inputs (apple, sweet cherry, Japanese pear)
│   ├── ground_truth/            recorded pedigrees and SSR polymorphism statistics
│   ├── analysis_outputs/        per-analysis output tables and summaries
│   ├── reference_fig3/          original round-1 Figure 3 (source canvas for regenerate_fig3b.py)
│   └── mmm_outputs/             full MMMAS run outputs per collection (incl. v1.5 re-runs)
├── docs/
│   └── AlleleShare_v1.5/        validation of the v1.5 AlleleShare/SharedLoci annotation
│                                columns (Stella-family check, single-locus divergence)
└── results/
    └── cross_analysis_verification.json   unified end-to-end re-check of all headline numbers
```

## Languages used

All analyses and simulations were run in **Python 3.12** (scripts under `code/`). The only R-generated data are the 10,000-accession benchmark dataset (`code/benchmark_data_generation/moni.R`). Figures 1-3 were prepared with Origin 2024; Figure 4 was generated with Matplotlib 3.9 (Python 3.12).

## Requirements

Python 3.12 with `numpy`, `pandas`, `matplotlib` (figures only). No randomness
beyond the fixed seeds listed above; all simulations are reproducible bit-for-bit
in value (TIFF figure bytes may vary across matplotlib versions).

## Data

The complete `data/` tree is **included in this directory** (`PlantsCode/data/`,
≈53 MB): genotypes, ground truth, MMM outputs, analysis outputs and the
original round-1 Figure 3 source canvas. Scripts
resolve it as a `data/` directory **beside** `code/`
(`ROOT = Path(__file__).resolve().parents[2]` in `mmm_core.py`), so the
repository (or any clone containing `PlantsCode/`) runs out of the box. The same
`data/` tree is deposited as supplementary material of the revised manuscript.

```
PlantsCode/
├── code/
│   ├── r2_supplementary_analyses/   (the .py files listed above)
│   ├── japanese_pear_validation/    crosscheck.py
│   └── benchmark_data_generation/   moni.R
└── data/
    ├── genotypes/         apple_15SSR_1085, cherry_13SSR_383, japanese_pear_30,
    │                      Sawamura truth table
    ├── ground_truth/      recorded pedigrees (S3), SSR polymorphism statistics (S1)
    ├── mmm_outputs/       per-accession MMM outputs (main + nested panels 5–17 SSR
    │                      + per-locus allele frequencies)
    ├── reference_fig3/    original round-1 Figure 3 (source canvas for regenerate_fig3b.py)
    ├── docs/
    │   └── AlleleShare_v1.5/   validation of the v1.5 AlleleShare/SharedLoci columns
    └── analysis_outputs/  all JSON/CSV outputs cited in the response letters
```

**Data provenance.** All SSR genotyping data are publicly released datasets of
the German Fruit Genebank (OpenAgrar, e.g. apple 17-SSR dataset
https://doi.org/10.5073/20210209-092933; cited in the manuscript reference
list). The Japanese-pear pedigree truth table is transcribed from Sawamura et
al. 2008 (included under `reference/` in the journal response package). No
restricted or third-party-licensed data are used.

## How to re-run

```bash
cd PlantsCode/code/r2_supplementary_analyses
python verify_all_analyses.py                 # end-to-end re-check of all headline numbers
python rerun_simulation_cherry_freqs_n40k.py  # main point 1 (n = 40,000)
python hub_conditioned_null.py                # main point 3
python mmmd_pid_tolerant.py                   # main point 6
python auc_bootstrap_and_ch02g09.py           # minor points 7–8
python regenerate_fig3b.py                    # Figure 3b
```

All quantitative claims in the response letters are backed by files in
`data/analysis_outputs/`; `verify_all_analyses.py` re-derives each headline
number from the raw inputs.

**Software-feature validation.** `docs/AlleleShare_v1.5/` documents the
definition, validation, and interpretation of the `SharedLoci` / `AlleleShare`
annotation columns added in MMMAS v1.5.0 (Stella-family check on the sweet-cherry
13-SSR panel and a single-locus divergence summary). It validates exactly the
columns carried by the v1.5 re-run outputs under `data/mmm_outputs/v15_*/`; it is
a software documentation supplement, not response evidence (the response letters
do not cite it).
