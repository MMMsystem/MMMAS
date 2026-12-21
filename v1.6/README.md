# Mendelian Mismatch Matrix Analysis System (MMMAS)

[![Python Version](https://img.shields.io/badge/python-3.8%2B-blue)](https://www.python.org/)
[![License](https://img.shields.io/badge/license-MIT-green)](LICENSE)

English | [中文](README_ZH.md)

> **Versioned directory**: this `v1.6/` subdirectory contains MMMAS v1.6 only.
> The parent directory keeps the stable v1.5.0 release unchanged for reproducibility.

## Introduction

MMMAS (Mendelian Mismatch Matrix Analysis System) is a germplasm pre-screening tool based on Boolean Mendelian exclusion principles. Its core innovation extends pairwise exclusion logic into an N×N symmetric mismatch matrix, proposing three key metrics—Mmin (minimum mismatch number), Mavg (average mismatch number), and Mzmp (zero-mismatch partner count)—to construct the Mendelian Exhaustive Stratification (MES) framework for duplicate detection, pedigree validation, hierarchical evaluation, germplasm mining, and genetic compatibility analysis. Assuming no prior genetic model, the system relies solely on Boolean exclusion logic derived from Mendelian segregation laws, ensuring objective and reproducible results. With a computational complexity of O(N²L) (N = number of accessions, L = number of marker loci), it is suitable for rapid pre-screening of germplasm collections. The current version is optimized for SSR markers; SNP support will be added in future updates.

**New in v1.6**: alongside the mismatch matrix, the system now also outputs a collection-wide **N×N AlleleShare matrix** (`MMM_AlleleShare_Matrix.csv`) and an **AlleleShare distribution frequency report** (`MMM_AlleleShare_Frequency_Report.csv`) that stratifies pair-level allele sharing by Mmn class and summarizes the key interpretation bands. All MMM core metrics remain derived exclusively from the mismatch matrix; AlleleShare outputs stay an annotation layer.

---

## Core Concepts and Terminology

### Basic Metrics

| Abbreviation | Full Name | Definition |
|---|---|---|
| MMM | Mendelian Mismatch Matrix | N×N matrix where element M[i,j] is the number of Mendelian mismatched loci (Mendelian incompatible loci) between sample i and j |
| Mmn | Mendelian Mismatch Number | Number of mismatched loci (incompatible loci) between two specific samples |
| Mmin | Mendelian Minimum Mismatch Number | Minimum mismatch value of a sample across all pairwise comparisons |
| Mmax | Mendelian Maximum Mismatch Number | Maximum mismatch value of a sample across all pairwise comparisons |
| Mavg | Mendelian Average Mismatch Number | Average mismatch value of a sample across all pairwise comparisons |
| Mzmp | Mendelian Zero-mismatch Partners Number | Number of other samples with zero mismatch (Mmn=0) to a given sample |
| Mmmd | Mendelian Mismatch Mode Duplication | Whether a zero-mismatch pair is a complete duplicate (1=duplicate, 0=non-duplicate) |
| SharedLoci | Shared Effective Loci | Number of loci at which both samples of a pair are non-missing (same effective-locus rule as Mmn) |
| AlleleShare | Allele Sharing Proportion | Sum of shared alleles (multiset, 0–2 per shared locus) divided by 2 × SharedLoci, rounded to 4 decimals (v1.5.0+ pair columns; v1.6+ also as a collection-wide N×N matrix) |
| AS Matrix | AlleleShare Matrix | N×N symmetric matrix with AS(i,j) as defined above; diagonal is NA (v1.6+) |
| L | Mendelian Effective Loci Matrix | N×N matrix recording the number of effectively comparable loci between each pair of samples |
| MMR | Mendelian Mismatch Rate Matrix | N×N matrix recording the Mendelian mismatch rate between each pair of samples (Mmn/L) |

### Grading System

| Abbreviation | Full Name | Definition |
|---|---|---|
| MES | Mendelian Exhaustive Stratification | Germplasm grading system based on Mmin |
| Dk | Difference Grade k | Set of samples with Mmin = k |
| Ck | Cumulative Grade k | Set of samples with Mmin ≥ k |
| MGI | Mendelian Grade Gap Index | Ratio of empty Dk grades to total grades |

---

## Installation and Runtime Environment

### System Requirements

| Item | Requirement |
|---|---|
| Python | ≥ 3.8 |
| Operating System | Windows / macOS / Linux |
| Memory | ≥ 4GB (8GB or more recommended) |

### Dependencies

```bash
pip install numpy>=1.20.0 pandas>=1.3.0 matplotlib networkx psutil
```

### Installation

Extract the package and run directly from the directory:

```bash
python MMMAS_v1.6.py
```

---

## Quick Start

### Method 1: Graphical User Interface (Recommended for Beginners)

Running without parameters automatically launches the GUI:

```bash
python MMMAS_v1.6.py
```

Operation steps:

1. Click "Browse" to select the input CSV file
2. Select the output directory (default: `./MMM_Output/`)
3. Select marker type (optional, auto-detect by default)
4. Set advanced options (optional)
5. Click "Start Analysis"
6. View progress and results

### Method 2: Command Line Mode

#### Basic Usage

```bash
python MMMAS_v1.6.py -i <input_file> -o <output_dir> [options]
```

#### Common Examples

```bash
# Basic usage
python MMMAS_v1.6.py -i apple_genotype.csv -o ./apple_results/

# Specify SNP data
python MMMAS_v1.6.py -i snp_data.csv -m SNP -o ./snp_results/

# Large-scale data (>1000 samples)
python MMMAS_v1.6.py -i large_dataset.csv -o ./large_results/ -cs 500

# English interface
python MMMAS_v1.6.py -i data.csv -o ./results/ -l en
```

### Command Line Arguments

| Argument | Short | Description | Default |
|---|---|---|---|
| `--input` | `-i` | Input genotype data file (CSV) | Required |
| `--output` | `-o` | Output directory | `./MMM_Output/` |
| `--marker-type` | `-m` | Marker type (SSR/SNP) | Auto-detect |
| `--no-grading` | `-ng` | Disable automatic grading | False |
| `--no-checkpoint` | `-nc` | Disable checkpoint | False |
| `--no-multithreading` | `-nm` | Disable multi-threading | False |
| `--chunk-size` | `-cs` | Chunk size | 500 |
| `--engine` | `-e` | Compute engine (auto/batch); auto enables batch mode above 20,000 samples | auto |
| `--sparse-threshold` | - | Batch-mode sparse-pair threshold Mmn≤T | 2 |
| `--batch-block` | - | Batch-mode block size (controls memory; auto-shrunk against the locus count since v1.6.1) | 1024 |
| `--jobs` | - | Batch-mode worker processes | CPU cores |
| `--min-valid-loci-ratio` | - | Per-sample valid-locus ratio floor (0-1). Samples below the threshold trigger a warning-level QC notice after Phase 2; **no sample is auto-excluded**, so core Mmn computation stays parameter-free and deterministic. Set 0 to disable | 0.8 |
| `--language` | `-l` | Interface language (zh/en) | zh |
| `--version` | `-v` | Show version information | - |

### Batch Mode for 10k–500k Samples (National Genebank Scale)

Above 20,000 samples (or with `-e batch`), MMMAS switches to the **batch block engine**: the full
N×N matrix is never materialized; memory is O(N×L + B²×L), independent of N². Pipeline:

1. **S1 Exact-genotype collapse** — hash-merge identical genotypes (clone groups are common in
   genebanks; this often shrinks the workload dramatically);
2. **S2 Block-wise vectorized pairing** (multi-process) — accumulate per-row Mmn histograms with
   group-multiplicity weighting (bit-identical to the full-matrix engine) and extract sparse pairs
   with Mmn≤T (candidate duplicates / near-duplicates / parent-offspring pairs);
3. **S3 Lossless derivation** — Mmin(=Dk grade)/Mmax/Mavg/Mzmp/Ck/Dk groups/MGI are derived from
   the row histograms; verified sample-by-sample against the full-matrix engine on apple (1,085),
   cherry (383) and Henan pear (199) with zero discrepancies.

Outputs: `MMM_Batch_RowStats.csv`, `MMM_Batch_SparsePairs.csv`, `MMM_Batch_Duplicate_Groups.csv`,
`MMM_Batch_Grading_Summary.csv`, `MMM_Batch_Summary.txt`.

```bash
# 50,000-accession SSR pre-screening on 16 processes
python MMMAS_v1.6.py -i germplasm_50000.csv -o ./out_50k -e batch --jobs 16
# Widen the sparse-pair threshold (e.g. include Mmn<=3 candidates)
python MMMAS_v1.6.py -i big.csv -o ./out -e batch --sparse-threshold 3
```

**Interpretation boundary**: batch outputs are candidate indicators; confirm with pedigree/phenotype
records and proceed to SNP + likelihood methods (two-step workflow).

**Batch-mode Mmmd criterion (differs from the full-matrix engine — read before comparing counts)**

| Engine | Mmmd=1 criterion | Coverage |
|---|---|---|
| Full-matrix engine | The two samples' **mismatch-matrix row fingerprints are identical** (same Mmn to every other sample, i/j columns ignored) | All N×N pairs |
| Batch engine | The two samples' **genotype vectors are identical** (same missingness pattern AND same unordered alleles at every valid locus) | Sparse pairs between unique-genotype representatives only |

The batch criterion is a **strictly narrower sufficient condition** for the full-matrix criterion:
a pair can share an identical mismatch-row fingerprint without sharing an identical genotype
(e.g. complementary missingness — one sample missing at locus 1, the other at locus 2, yet both
still show the same Mmn to every third sample). Such a pair is **Mmmd=1 in the full-matrix engine
and Mmmd=0 in the batch engine**. The two are not equivalent; take this into account when comparing
Mmmd counts across engines. In addition, the batch engine collapses exact-duplicate groups, so
intra-group pairs never appear in `MMM_Batch_SparsePairs.csv` — they are summarised in
`MMM_Batch_Duplicate_Groups.csv`. The batch mode's "Mmmd=1 sparse-pair count" is therefore
naturally lower than the full-matrix mode's.

**v1.6.1 adaptive block sizing**: in-block arrays have shape (chunk × blk × L), i.e. memory
O(chunk·blk·L). With the default chunk=blk=1024, a single boolean array at L=5000 is about 5 GB
and OOM is likely. Since v1.6.1 the block size is auto-shrunk against a 64M-element (~64 MB per
array) budget with an explicit notice; `--batch-block` is now an upper bound.

---

## Input Data Format

MMMAS supports the following input formats, all automatically detectable:

### Format A: Single-column Allele Split Format (Recommended)

```csv
SampleID,Locus1_1,Locus1_2,Locus2_1,Locus2_2,...
Sample1,100,102,150,154,...
Sample2,100,104,150,150,...
```

### Format B: Single-column Genotype Format

```csv
SampleID,Locus1,Locus2,Locus3,...
Sample1,100/102,150/154,200/204,...
Sample2,100/104,150/150,200/202,...
```

### Format C: SSR Raw Data Format (Double Header)

```csv
SampleID,Locus1,Locus1,Locus2,Locus2,...
,Allele1,Allele2,Allele1,Allele2,...
Sample1,100,102,150,154,...
Sample2,100,104,150,150,...
```

### Format D: SNP Transposed Format

```csv
SampleID,Sample1,Sample2,Sample3,...
Marker1,AA,AT,TT,...
Marker2,CC,CG,GG,...
```

### SNP 0/1/2 Coded Format

```csv
SampleID,SNP1,SNP2,SNP3,...
Sample1,0,1,2
Sample2,1,2,0
```

### Data Requirements

| Item | Requirement |
|---|---|
| Samples | ≥ 2 |
| Loci | ≥ 5 (≥ 11 recommended) |
| Missing data | SSR markers: Missing data are permitted and can be represented as follows: empty values (None/''), na/nan/NA/NaN, null/NULL, 0, ./., -, ., -9, -1, 000, 999, 9999. Missing loci are excluded from the effective comparable locus count (Lij) during Mendelian mismatch matrix calculation and do not contribute to the mismatch count. SNP markers (0/1/2 encoding): Missing data are permitted and can be represented as follows: empty values (None/''), na/nan/NA/NaN, null/NULL, ./., -, ., -9, -1, 000, 999, 9999. Note: 0 is a valid genotype (homozygous reference allele) and must not be used as a missing value indicator. Missing loci are likewise excluded from the effective comparable locus count. |
| Encoding | SSR/SNP auto-detection |

---

## Output Files

After execution, the output directory will contain the following files:

### Core Matrix Files

| Filename | Description |
|---|---|
| `MMM_Matrix.csv` | N×N symmetric matrix recording Mendelian mismatched loci (Mendelian incompatible loci) between sample i and j; diagonal is NA |
| `MMM_Effective_Loci_Matrix.csv` | N×N matrix recording the number of effectively comparable loci between each pair of samples |
| `MMM_Mmr_Matrix.csv` | N×N matrix recording the Mendelian mismatch rate between each pair of samples (Mmn/L) |
| `MMM_AlleleShare_Matrix.csv` | N×N symmetric AlleleShare matrix, AS(i,j) = multiset shared alleles (0–2 per locus) / (2 × SharedLoci); identical fingerprints = 1.0000; diagonal is NA (v1.6+) |

### Grading Files

| Filename | Description |
|---|---|
| `MMM_basic.csv` | Basic metrics per sample: Mmin, Dk Grade, Mmax, Mavg, Mzmp, Mzmp list. |
| `MMM_Grading_Summary.csv` | Sample count, percentage, and member list for each Dk/Ck grade |

### Zero-Mismatch and Duplicate Files

| Filename | Description |
|---|---|
| `MMM_Zero_Mismatch_Pairs.csv` | Zero-mismatch pairs with Mmmd flag; since v1.5.0 each pair also carries `SharedLoci` and `AlleleShare` |
| `MMM_Duplicate_Samples.csv` | Records with Mmmd=1 only |
| `MMM_Duplicate_Groups.csv` | Duplicate sample groups merged by Union-Find |
| `MMM_only_data.csv` | Genotype data after removing duplicates |

### Frequency Statistics Files

| Filename | Description |
|---|---|
| `MMM_Mnp_Mismatch_Pairs.csv` | List of pairs with mismatch count 0~2; since v1.5.0 each pair also carries `SharedLoci` and `AlleleShare` |
| `MMM_frequency.csv` | Frequency distributions of Mmn, Mmin, Mzmp, and Mavg |
| `MMM_AlleleShare_Frequency_Report.csv` | Three-section AlleleShare report (v1.6+): `AS_Distribution` — collection-wide AS distribution in 0.05 bins with cumulative percentages; `AS_by_Mmn_Class` — AS mean/median/quartiles/range stratified by Mmn class (0 / 1 / 2 / 3–4 / ≥5) (**report strata, not decision tiers** — the only decision rule is Mmn≥2 exclusion of the recorded parent); `Key_Bands` — counts of the interpretation bands below |

### Report Files

| Filename | Description |
|---|---|
| `MMM_Analytical_Report.csv` | Table report with run parameters, validation results, and grading summary |
| `MMM_Build_Report.txt` | Text report with runtime, phase timings, output file list, and descriptions |
| `MMM_MGI.txt` | Mendelian Grade Gap Index, Max Mmin, Total Samples, Empty Dk Grades, Total Dk Grades |

---

## Core Module Architecture

```
MMMAS.py
├── MMMConfig              # Configuration management
├── MMMResults             # Results container
├── DataStructureDetector  # Data format auto-detection
├── MarkerTypeDetector     # Marker type auto-detection
├── GenotypeProcessor      # Genotype array construction
├── MismatchCalculator     # Mismatch calculation (standard/vectorized)
├── ParallelMMMCalculator  # Parallel mismatch calculation
├── MMMValidator           # Matrix compliance validation
├── DkClassifier           # MES grading calculation
├── GradingAnalyzer        # Grading analysis (duplicate detection, etc.)
├── ReportGenerator        # Report generation
└── MMMWorkflow            # Unified workflow orchestration
```

Workflow:

```
Input CSV → Format Detection → Genotype Array Construction → Mismatch Matrix Calculation → Matrix Validation → Dk Grading → Zero-Mismatch Detection → Report Generation
```

---

## Algorithm Principles

### Mendelian Mismatch Criterion (Mendelian Incompatibility Criterion)

For two diploid genotypes `(a,b)` and `(c,d)`:

- Compatible (M=0) if the two genotypes share at least one allele
- Mismatched (M=1, i.e. incompatible) if the two genotypes share no common alleles

Formal expressions:

- Compatible condition: `{a,b} ∩ {c,d} ≠ ∅`
- Mismatch condition (i.e. incompatible condition): `{a,b} ∩ {c,d} = ∅`

### Mismatch Count Calculation

For two samples i and j, the mismatch count M[i,j] is the sum of Mendelian mismatch (incompatibility) decisions across all effective loci:

```
M[i,j] = Σ(Incompatible(G[i,l], G[j,l]))  for all effective loci l
```

where `Incompatible()` returns 1 if mismatched (incompatible) and 0 if compatible.

### MES Grading Algorithm

- Calculate Mmin for each sample (row minimum, excluding diagonal)
- `Dk = {samples | Mmin = k}`
- `Ck = {samples | Mmin ≥ k}`
- `MGI = empty Dk grades / (max Mmin + 1)`

### Duplicate Detection Algorithm

1. Find all sample pairs with Mmn=0
2. For each zero-mismatch pair, compare their mismatch profiles with all third-party samples
3. If two samples have exactly the same mismatch profile → Mmmd=1 (duplicate)
4. Use Union-Find to merge duplicate pairs into duplicate groups

### Allele Sharing Metrics (v1.5.0+)

Starting from v1.5.0, both pair-level output files (`MMM_Zero_Mismatch_Pairs.csv`, `MMM_Mnp_Mismatch_Pairs.csv`) include two additional columns computed directly from the genotype matrix:

- **SharedLoci**: number of loci at which both samples are non-missing, using the same effective-locus rule as Mmn (a locus is skipped if either sample is missing there).
- **AlleleShare**: the proportion of shared alleles over those SharedLoci, counted as a multiset intersection per locus (0–2 shared alleles) divided by `2 × SharedLoci`, rounded to 4 decimals. A pair of identical fingerprints yields AlleleShare = 1.0000.

AlleleShare turns the binary Mmn decision into a continuous scale of the identical-locus fraction. The multiset definition yields the exact identity **AS = 0.5 + (I − Mmn)/(2L)** (L = SharedLoci, I = number of loci where the two genotypes are fully identical), so **AS ∈ [0.5, 1] whenever Mmn = 0** and IBS2 = 2·AS − 1. True parent-offspring pairs have E[AS] = 0.5 + 0.5Σp² > 0.5 (≈0.58–0.68 depending on panel polymorphism); they do **not** cluster near 0.5, and the former "AS ≈ 0.50 → candidate parent-offspring" reading was directionally wrong and has been removed. The bands below are factual descriptions of identical-locus fraction, not relationship classes.

| Pattern | Factual description (no relationship class asserted) |
|---|---|
| AlleleShare = 1.0000 with SharedLoci covering all panel loci | Identical fingerprint = complete genotype duplicate; coincides with Mmmd=1 (cross-check both) |
| Mmn=0 and AS ≥ 0.85 (IBS2 ≥ 0.70) | High identical-locus fraction — duplicate/synonym or close-kin candidates for manual review |
| Mmn=0 and 0.65 ≤ AS < 0.85 (IBS2 0.30–0.70) | Moderate identical-locus fraction — parent-offspring, full-sib, half-sib, grandparent and chance zero-mismatch pairs are all possible; do NOT label "first-degree relatives" (the grandparent pair Sumste × Van, AS=0.7308, falls in this band) |
| Mmn=0 and AS < 0.65 (IBS2 < 0.30) | Low identical-locus fraction (IBS1-dominated sharing) — includes chance zero-mismatch pairs and more distant kinship; most true parent-offspring pairs in the apple panel fall here (E[AS] = 0.5 + 0.5Σp²) |
| Mmn=1 or Mmn=2 (any AS) | One or two zero-sharing loci — full electropherogram / pedigree review; the former "flag only when AS ≥ 0.70" rule missed most Mmn=1 pairs (e.g. Stella × Sumste at AS=0.6538) |

**Documented validation (sweet cherry, 13 SSRs, Stella family)**: 'Sumste' is a documented cross (Stella × Summit, Summerland, cross 1973, tested as 13S-5-22). In the output, Summit × Sumste shows Mmn=0 / AlleleShare=0.8077; 'Lapins' (Van × Stella) shows Mmn=0 against both recorded parents (AS 0.7308 with Van, 0.6923 with Stella); the half-sib pair Lapins × Sumste reaches AS=0.8846; and the single Mmmd=1 duplicate pair in the collection has AlleleShare=1.0000. The only parent-offspring pair showing a single-locus exception (Stella × Sumste, Mmn=1) is precisely the kind of entry the single-locus-divergence screen above flags for manual review.

**Boundary**: AlleleShare is an identity-by-state (IBS) sharing proportion, not an IBD kinship coefficient. High AlleleShare indicates close kinship but does not by itself prove duplication; duplication calls rely on Mmmd=1 — AS=1.0000 together with SharedLoci covering all panel loci coincides with a complete genotype duplicate, whereas Mmmd=1 with AS<1.0 indicates identical mismatch-row fingerprints only (e.g. complementary missingness) and needs manual genotype inspection.

### AlleleShare Matrix and Distribution Report (v1.6+)

Starting from v1.6, MMMAS computes the shared-allele count matrix S (multiset intersection per locus, 0–2 shared alleles) inside all three computation engines (standard / vectorized / parallel) in a single pass together with the mismatch matrix, then derives:

- **AlleleShare matrix** `MMM_AlleleShare_Matrix.csv`: AS(i,j) = S(i,j) / (2 × L(i,j)); NA when L(i,j)=0 or on the diagonal. Its pair values coincide exactly with the `AlleleShare` annotation column of the v1.5.0 pair tables.
- **Distribution report** `MMM_AlleleShare_Frequency_Report.csv`, one CSV with three sections:
  - `AS_Distribution` — frequency, cumulative count and percentage of all valid pairs in 0.05-wide bins over [0,1], plus an `AS_Summary` row (collection-wide mean/median/quartiles/range);
  - `AS_by_Mmn_Class` — pairs, mean, median, Q25/Q75, min, max of AS within each Mmn class (0 / 1 / 2 / 3–4 / ≥5), quantifying how AS grades relationship strength inside a single binary Mmn class;
  - `Key_Bands` — pair counts for the interpretation bands, implemented as **mutually exclusive first-match bins** with a SharedLoci QC gate (SharedLoci ≥ 0.8 × panel loci) and neutral factual labels: (1) SharedLoci below the QC floor — excluded from band interpretation; (2) Mmn=0 & AS=1.0000 & SharedLoci = all panel loci — complete genotype duplicates / synonym candidates (cross-check with Mmmd=1); (3) Mmn=0 & AS≥0.85 (IBS2≥0.70) — high identical-locus fraction, duplicate/synonym or close-kin candidates for manual review; (4) Mmn=0 & 0.65≤AS<0.85 (IBS2 0.30–0.70) — moderate identical-locus fraction, relationship class not asserted; (5) Mmn=0 & AS<0.65 (IBS2<0.30) — low identical-locus fraction, IBS1-dominated sharing; (6) Mmn=1 — one zero-sharing locus, full electropherogram/pedigree review (no AS cutoff); (7) Mmn=2 — two zero-sharing loci, full review; (8) Mmn≥3 — boolean exclusion range. The Cumulative column is an exclusive running total (sum = 100%). Math basis: the multiset definition yields the exact identity **AS = 0.5 + (I − Mmn)/(2L)** (I = fully-identical loci), so Mmn=0 implies AS∈[0.5,1] and IBS2 = 2·AS−1; the former symmetric "0.45≤AS≤0.55 parent-offspring band" was an IBS1-centric misreading and has been removed.

**Interpretation boundary**: the report is a review-priority instrument, not a conclusion engine. AlleleShare is an IBS sharing proportion, not an IBD kinship coefficient, and the bands describe identical-locus fraction only — they do not assert a relationship class. Duplication decisions rely on Mmmd=1 (Mmmd=1 together with AS=1.0000 and SharedLoci covering all panel loci coincides with a complete genotype duplicate; Mmmd=1 with AS<1.0 indicates identical mismatch-row fingerprints only, e.g. complementary missingness). Positive kinship calls (near-duplicate synonyms, parent-offspring) are candidate indicators that require confirmation by likelihood-based methods (CERVUS/COLONY/SPLoSH) plus pedigree, passport and phenotype records — consistent with the two-step workflow of the MMM framework.

---

## Five-Fold Mathematical Validation

Constructed mismatch matrices automatically pass the following compliance validations:

| Validation | Description |
|---|---|
| Symmetry | Matrix satisfies `M[i,j] = M[j,i]` |
| Non-negativity | All mismatch counts ≥ 0 |
| Boundedness | All mismatch counts ≤ total loci count |
| Integrality | All mismatch counts are integers |
| Diagonal Rule | Diagonal elements are missing values (NaN) |

---

## Performance Optimization

### Computation Strategy Selection

| Samples | Strategy | Time Complexity |
|---|---|---|
| ≤ 100 | Standard loop | O(N² × L) |
| ≤ 1,000 | Vectorized computation | O(N² × L) |
| > 1,000 | Parallel block computation | O(N² × L / P) |

### Performance Reference

| Samples | Loci | Estimated Time | Memory |
|---|---|---|---|
| 100 | 15 | < 1 second | ~50MB |
| 500 | 15 | ~5 seconds | ~200MB |
| 1,000 | 15 | ~30 seconds | ~800MB |
| 5,000 | 15 | ~5 minutes | ~4GB |

---

## Frequently Asked Questions

### Q1: How to handle large datasets (>5000 samples)?

Enable multi-threading and adjust the chunk size:

```bash
python MMMAS_v1.6.py -i large.csv -o ./output/ -cs 500
```

### Q2: What does a high Mzmp value indicate?

A high Mzmp (Zero-mismatch partner count) indicates that the sample has many varieties with suspected parent-offspring relationships in the collection, likely due to being:

- A widely cultivated pollinator cultivar
- A historically important core breeding parent

### Q3: What is the difference between Mmmd=0 and Mmmd=1?

- **Mmmd=1**: The two samples have identical mismatch profiles with all other samples — a complete genotype duplicate
- **Mmmd=0**: The two samples are zero-mismatch only to each other, but have different mismatch profiles with third-party samples. This indicates an unusually close match, not a proven kinship class: use AlleleShare to describe the identical-locus fraction and confirm with pedigree records or likelihood methods

> **Batch-mode exception**: the 10k-scale batch engine does not compute mismatch-row fingerprints.
> Its Mmmd criterion is "genotype vectors are identical", a strictly narrower sufficient condition
> for the criterion above. See "Batch-mode Mmmd criterion" in the batch-mode section.

### Q4: How to interpret the MGI value?

| MGI Range | Interpretation |
|---|---|
| MGI = 0 | Grades are continuous, no gaps (ideal state) |
| MGI < 0.1 | Grades are basically continuous |
| MGI 0.1~0.3 | Obvious gaps exist |
| MGI > 0.3 | Grades are seriously discontinuous; data quality may need review |

**Denominator caveat (read with the value)**: `MGI = (number of empty Dk grades) / (max Mmin + 1)`, where `max Mmin` is the largest Mmin in the collection. The denominator is therefore set by a single most-divergent accession: if one accession has Mmin = 4 while the rest stop at 3, the denominator becomes 5 and every grade between is counted as a gap. In the Japanese-pear panel (Mmin distribution 28×0, 1×3, 1×4) the reported MGI = 0.4000 comes from 2 genuinely empty grades (D1, D2) over a denominator of 5; dropping that single Mmin = 4 accession would give 0.5000 over a denominator of 4. **Read MGI together with `MMM_MGI.txt`, which reports `Max Mmin` and `Total Samples`** — the absolute count of empty grades and the denominator are the interpretable quantities, and MGI alone can shift appreciably when one outlier accession enters or leaves the collection.

### Q5: What is the biological significance of Dk grading?

| Dk Grade | Biological Significance |
|---|---|
| Dk=0 | Accessions at this level have at least one other accession in the collection with zero mismatches (all loci conform to Mendelian parent-offspring transmission). A parent-offspring relationship cannot be excluded. |
| Dk=1 | Accessions at this level have at least one mismatch with all other accessions in the collection (one locus does not conform to Mendelian parent-offspring transmission). |
| Dk≥2 | Accessions at this level have at least K mismatches with all other accessions in the collection (K loci do not conform to Mendelian parent-offspring transmission). |

### Q6: How to interpret the AlleleShare and SharedLoci columns (v1.5.0+)?

- **SharedLoci** tells you on how many loci the comparison is actually based — check it before trusting any single-pair value (MMMAS requires ≥ 80% non-missing loci for a qualified pair).
- **AlleleShare** grades the identical-locus fraction within the same Mmn class: on Mmn=0 pairs AS runs from the 0.5 floor up to 1.0000 (complete genotype identity). AS≥0.85 → high identical-locus fraction (near-duplicate / synonym or bud-sport candidates); 0.65≤AS<0.85 → moderate fraction (no relationship class asserted); AS<0.65 → low fraction, IBS1-dominated. Mmn=1–2 pairs are reviewed **in full, without an AS cutoff** — in SSR panels such pairs often flag null alleles, allele-binning errors or single-step mutations.
- **Direction caveat**: the multiset definition gives **AS = 0.5 + (I − Mmn)/(2L)** (I = fully-identical loci), so Mmn=0 ⇒ AS∈[0.5,1] and IBS2 = 2·AS−1. True parent-offspring pairs share 1–2 alleles at every locus, giving E[AS] = 0.5 + 0.5·Σp² > 0.5 — therefore **AS ≈ 0.50 is not a parent-offspring signal**; the former "0.45≤AS≤0.55 parent-offspring band" had the direction reversed and has been removed.
- AlleleShare is an IBS sharing proportion, not a kinship coefficient; use it for ranking candidates, and confirm duplicates by Mmmd=1 / AS=1.0000 plus source and phenotype records.

### Q7: How to use the AlleleShare matrix and distribution report (v1.6+)?

- The matrix gives you the complete pair-level sharing landscape in one file: filter or heatmap it directly; values are identical to the `AlleleShare` column of the pair tables.
- Start your reading with the `Key_Bands` section of the report — it tells you how many pairs fall into each band (insufficient shared loci; complete genotype identity / duplicate-or-synonym candidates; high·moderate·low identical-locus fraction among Mmn=0 pairs; and the Mmn=1 / Mmn=2 pairs awaiting full review), i.e. where manual review effort should go first.
- The `AS_by_Mmn_Class` section quantifies identical-locus-fraction gradients inside each Mmn class (Mmn=0 pairs span AS from the 0.5 floor up to 1.0000; note that Mmn=0 ⇒ AS∈[0.5,1] and the theoretical expectation for true parent-offspring pairs is 0.5+0.5Σp² > 0.5, so ≈0.50 must not be read as a parent-offspring signature).
- Everything AlleleShare-related is annotation: it never enters Mmn, MES grading, Mmmd or MGI.

---

## Version Information

- **Current Version**: v1.6
- **Release Date**: 2026-12-20
- **Author**: Chen Qiliang, Chen Liuxiu, Fan Jing, Yang Xiaoping, Hu Hongju

### Changelog

**v1.6 (2026-12-20)**

- Added collection-wide **AlleleShare matrix** output (`MMM_AlleleShare_Matrix.csv`): AS(i,j) = multiset shared alleles / (2 × SharedLoci), computed in a single pass by all three engines (standard / vectorized / parallel block computation) together with the mismatch matrix; pair values coincide exactly with the v1.5.0 `AlleleShare` annotation columns
- Added **AlleleShare distribution frequency report** (`MMM_AlleleShare_Frequency_Report.csv`): collection-wide AS distribution in 0.05 bins, AS statistics stratified by Mmn class (mean/median/quartiles/range), and key interpretation bands (identical fingerprints / near-duplicates / first-degree relatives / single-locus divergence / parent-offspring configuration candidates) as review-priority indicators
- CLI mode no longer requires tkinter: the GUI dependency is now optional, so the command-line workflow runs on headless/minimal Python installations (GUI mode is still launched automatically when no arguments are given and tkinter is available)
- Validation: independent recomputation of ~500 random pairs (exact match on Mmn/SharedLoci/AlleleShare), engineered duplicate pair (Mmmd=1, AS=1.0000) and single-locus divergence pair (Mmn=1, AS=0.9667) both recovered in the key bands; matrix invariants AS ≥ (L−M)/(2L) and Mmn=0 ⇒ AS ≥ 0.5 hold for all pairs
- v1.6 is shipped in this versioned `v1.6/` subdirectory; the v1.5.0 release remains unchanged in the parent directory
- **Code audit and optimization (2026-12-20, second round)**: (1) the per-pair Python assignment loop in the vectorized engine replaced by block-level vectorized assignment; (2) five O(N²) pure-Python loops (Mnp pair scan, Mmn frequency distribution, Mzmp partner lists, grading-analyzer partner lists) rewritten as row-wise NumPy vectorization — hour-scale workloads at 10k accessions drop to seconds, with the largest gains under memmap mode; (3) Mmmd determination for zero-mismatch pairs changed to batched vectorized exact equality (NaN treated as equal), replacing per-pair `allclose` (which carries a default relative tolerance); (4) SharedLoci/AlleleShare annotation columns now look up precomputed matrices when available, avoiding per-pair per-locus recomputation. Verification: full-matrix independent Counter recomputation of 20,503 pairs (203 × 30 SSR) with zero errors, cell-by-cell symmetry and NaN-pattern agreement; engineered samples (duplicate / single-locus divergence / missing) behave correctly; 1,000-accession vectorized run completes in 8.1 s
- **Mmmd semantics clarified (2026-12-20, fifth round)**: **Mmmd is by definition the mismatch-pattern duplicate judgment** — Mmmd=1 means the two samples have completely identical mismatch-matrix row fingerprints (identical Mmn values against every other sample, NaN treated as equal). Identical fingerprints do not require identical genotypes (complementary missingness can also produce identical fingerprints), and **that distinction is not Mmmd's responsibility**; interpret it together with the AlleleShare annotation column: Mmmd=1 with AS=1.0 (SharedLoci covering all loci) → true genotype duplicate; Mmmd=1 with AS<1 → mismatch-pattern duplicate only (e.g., complementary missingness), handle with care. This round restores the row-fingerprint semantics (both full-engine implementations, Phase 5b and Phase 6, aligned, keeping the batched vectorized O(P×N) implementation). The batch engine cannot compute row fingerprints without the full matrix, so its Mmmd uses "genotype-identical" determination — a sufficient condition (subset) of fingerprint identity; a full-engine rerun yields the complete pattern-duplicate flags. Regression on four real datasets: Mmmd=1 counts unchanged (apple 0 / cherry 1 / Henan pear 309 / Japanese pear 5), published figures unaffected.
- **Code audit and fixes (2026-12-20, third round)**: (1) Mmmd determination unified and vectorized across implementations (semantics clarified/restored to the row-fingerprint definition in the fifth round, see above). (2) Edge-case data with all-missing samples, partial missingness, exact duplicates and single-locus divergence verified sample-by-sample and pair-by-pair identical between the batch engine and the full-matrix engine. (3) The batch engine now validates minimum sample/locus counts consistently with the other engines.
- **Code audit and optimization (2026-12-20, fourth round)**: file-wide review of the three compute engines, data parsing, report generation and validation modules. (1) **Vectorized allele encoding** — `_encode_alleles_static` rewritten from per-sample Python dict loops to per-locus `np.unique` vectorization (seconds → milliseconds at 10k accessions; the batch engine S1 benefits directly); verified that the new encoding is structurally equivalent (pairwise allele-equality structure identical, missing positions preserved — codes are only compared for equality, so ordering carries no meaning). (2) **AlleleShare report memory** — the full `np.triu_indices` materialization (index alone exceeds 3.2 GB at n=20000) replaced by row-wise collection as float32/int16, peak ≈ 1.2 GB. (3) **Mmn frequency memory** — collect-all-rows-then-concatenate (≈1.6 GB peak) replaced by per-row `bincount` accumulation, memory O(max_mismatch). (4) **Matrix CSV writer memory** — whole-matrix float64→int64 temporaries replaced by per-row conversion (2.4 GB peak at n=10000 → O(N) per row). (5) Redundant code cleanup. Regression: four real datasets (full-engine zero-pair/Mmmd counts; batch per-sample metrics and pair-by-pair sparse values) identical to baseline; edge-case data consistent across engines; 20k benchmark 16.9 s with unchanged results.
- **AlleleShare methodology literature supplement (2026-12-20)**: verified literature establishes three lineages for the AS matrix construction and analysis — the shared allele distance (Bowcock et al. 1994, Nature 368:455-457; AS is the shared-proportion counterpart), the molecular coancestry coefficient (Caballero & Toro 2002, Conserv. Genet. 3:289-299; MolKin implementation Gutiérrez et al. 2005, J. Hered. 96:718-721), and large-scale IBS matrix tools (Kim & Beavis 2017, Evol. Bioinform. 13, Numericware i; PLINK --ibs). Genebank duplicate-identification parallels: G-DIRT (Sahu et al. 2022, Brief. Bioinform. 23:bbac348; IBS triple matrices M0/M1/M2 with homozygous-difference threshold — its M0 is conceptually isomorphic to Mmn) and Milner et al. 2019 (Nat. Genet. 51:319-326, barley genebank IBS deduplication). Scope statement: AS is a counting-based IBS shared proportion (pairwise deletion of missing loci) and is not interchangeable with the moment-estimated molecular coancestry (which weights self-comparisons and homozygotes specially); the full "Mmn-primary + AS-annotation cross-validation" framework remains specific to this system. The methodology-lineage note has been added to the framework document §3.5.
- **Standalone executable (2026-12-20)**: packaged with PyInstaller onefile as `dist/mmmas16.exe` (≈77 MB / 80,525,979 bytes, bundles numpy/pandas/psutil; runs directly from double-click or command line, no Python installation required). The build excludes the AI/LLM stack (torch/transformers/openai/cv2/…) that PyInstaller otherwise pulls in transitively via `pandas → scipy → array_api_compat` (whose `if TYPE_CHECKING: import torch` is never executed at run time); all numeric outputs are bit-identical to the previous build — see `mmmas16_slim.spec`. Smoke tests on Japanese pear 30×18SSR: full-matrix engine (0.52 s, all 15 output files) and batch engine (0.16 s, D0=28, 25 unique genotypes, 126 sparse pairs) both pass, values identical to the source-version baseline. Reproduce with: `pyinstaller --onefile --console --name mmmas16 MMMAS_v1.6.py`.
- **Framework-document deep review and interpretation-table revision (2026-12-20)**: software code unchanged; this entry documents framework-document-level revisions. (1) §6.3 interpretation table: sweet cherry Mmn=0 pairs corrected to 66/87 (75.86%) plus 20/87 at Mmn=1 (86/87 = 98.85% ≤1, per the Revised_Manuscript_V2 archival baseline); the "2–4 / ≥5" rows merged into a single **Mmn≥2 exclusion-bound row** — empirical data show no internal boundary within ≥2 separates genotyping-error clusters from pedigree errors (confirmed CERVUS pairs observed at Mmn=2–6, denied recorded pairs at 2–7, overlapping ranges); a new AlleleShare auxiliary-reading sentence and a **denial-direction auxiliary-metrics paragraph** were added (panel cumulative exclusion probability CPE — apple dual-parent >99.9999%, cherry 99.9997%, computed in §5.1; false-denial probability — binomial tail ≈e² under a user-set error rate; both annotation-layer only, they do not alter the exclusion bound; citing Chakraborty et al. 1988, Genetics 118:527-536; Weir 1996). (2) A statement was added throughout: the current version is built and fully empirically validated on **SSR (codominant, diploid) markers**, with "marker-system extension (SSR → SNP)" added as the leading future-work item. (3) Duplicated two-step-workflow keybox and note removed (one of each retained). This report's 0/1/2/3–4/≥5 bins are correspondingly clarified as **report strata, not decision tiers** (see the output-file table note).
- **Framework-document external-review corrections (2026-12-20, second round)**: software code unchanged; documentation-level fixes recorded here (each external-review finding verified against local sources before adoption). (1) **AlleleShare parent-offspring band direction corrected (most severe)** — true parent-offspring pairs share 1–2 alleles at every locus (zero zero-sharing loci), giving E[AS]=0.5+0.5Σp²>0.5; the former "0.45≤AS≤0.55 parent-offspring band, downgrade when deviating from 0.5" had the direction reversed; all 6 occurrences now read "Mmn≤1 with AS≥0.5 as the parent-offspring configuration candidate; AS<0.5 suggests full-sib configuration or chance sharing". (2) False-denial probability corrected from "≈e², negligible" to P(≥2)≈C(L,2)·e² (≈1% at L=15, e=1%, matching the observed 2.69% of 335 confirmed CERVUS pairs at Mmn≥2); the "no further verification needed" wording fixed accordingly. (3) Full-sib "configuration compatibility 0.78" clarified as the simulated P(Mmn≤1|full-sib) per-pair value (cherry 13 SSR 0.78; apple 15 SSR 0.41), 4 occurrences. (4) Cherry NEP bracket split (1.27×10⁻² is the single-parent rate; 99.9997% is the dual-parent CPE); "∏NEP upper bound / false-positive upper bound" rephrased as "theoretical expectation under HWE/linkage equilibrium (not a strict bound)". (5) Three denominator conventions for the 87 cherry recorded pairs stated side by side (86/87, 83/84, and the 83 pairs with ≥80% confidence); Japanese pear exclusion rate 14/15=93.3% with the 'Shusui'×'Hosui' note (Mmn=1; S-RNase locus outside the 18-SSR panel); Sawamura et al. 2008 (J. Jpn. Soc. Hortic. Sci. 77:364–373) added to the references. (6) Zero-mismatch connected components: added the "chained transitivity ≠ genetically identical clusters" boundary; KING IBS0 wording fixed; library-level metrics O(NL)→O(N²); CSR sparse-storage suggestion removed (dense M values make CSR counterproductive); "external validation"→"third-species test"; Odong et al. 2013 pages 703–715→289–305; removed the "（对照稿 ref [48]）" remnant; author names unified as 范静/刘伟 (per the V2 manuscript archive Jing Fan/Wei Liu). (7) Software-version row finalized: **v1.6 is the release (定稿) version**, V2.0 marked as a peer-trial version not yet public.
- **Code audit and verification (2026-12-20, sixth round)**: full re-audit of the codebase (syntax compilation; BatchEngine self-pair exclusion, two-sided histograms with group-multiplicity weighting, single-process fallback reset; Phase 5b/6 row fingerprints with NaN-equality and diagonal-column override; per-locus `_encode_alleles_static`; per-row CSV writing and per-row bincount from the fourth round — each reviewed in place). **No new issues found; zero code changes.** All 21 regression baselines PASS: Japanese pear 30×18SSR ground truth 40/40 pairs and six-parent Mzmp; apple 1085×15SSR (Mmn=0 pairs 1200 / Mmmd=1 pairs 0 / D0=800 / C3=44 / MGI=0.1250); cherry 383×13SSR (2283/1/344/0.5455); Henan pear 199×13SSR (309/128/0.0000/128 unique genotypes); batch engine vs full-matrix engine on three datasets — per-sample (Mmin/Mmax/Mavg/Mzmp) and pair-by-pair sparse values with zero differences. The 21 baselines are frozen in `verify_final.py` for repeatable execution.

- **Code-level corrections (2026-12-20, third round)**: each external-review code finding verified against the local sources before execution; **core metrics unchanged** (smoke-run JP30 output matrix is value-identical to the archived FullJP30 baseline). (1) The dead parameter `min_valid_loci_ratio=0.8` is activated as a **warning-level QC gate**: after Phase 2, the per-sample valid-locus ratio is computed and samples below the threshold are listed in a warning (truncated beyond 10), noting that missingness may inflate Mmn and recommending upstream cleaning; **no automatic sample exclusion** — the core computation stays parameter-free and deterministic (functionally verified on a synthetic missing-data input; silent on real data with no missingness). (2) The only_data hints (desc/hint/direct_input/sum, four places) now read "candidate input + manual confirmation required under the two-step workflow" instead of implying direct replacement of the original data. (3) `desc_zero_pairs` wording fixed: "Pairs with Mzmp=0" → "Zero-mismatch pairs (Mmn=0)" (Mzmp is a per-sample zero-mismatch-partner count; the file lists Mmn=0 pairs). (4) CLI `-cs` default 1000 → `DEFAULT_CHUNK_SIZE` (500), aligned with the config default and the archived validation output (Build_Report Chunk size=500); chunking affects memory blocking only, not metrics. (5) `crosscheck.py` (Reproducibility) criteria unified: the FALSE_PARENT exclusion criterion Mmn≥1 → **Mmn≥2** (removing the overlap with the TRUE_PO Mmn≤1 band at Mmn=1), with the Mmn=1 case annotated separately (S-RNase locus outside the 18-SSR panel); evidence files regenerated with exclusion rate 14/15=**0.9333**, now consistent with the manuscript and the framework document. (6) The complexity/CSR findings verified as requiring no code change (the report row already reads O(N²)). Verification: `py_compile` passes; verify_final.py 21 PASS / 0 FAIL; the crosscheck re-run environment matches the archive (Python 3.14.3/numpy 2.4.4/pandas 3.0.2).

- **scikit-bio statistical reinforcement (2026-12-20, fourth round)**: every external-review statistics finding is now formalized as a permutation test. New script `Reproducibility/code/skbio_reinforcement/run_skbio_reinforcement.py` (Python 3.14 + scikit-bio 0.7.4, fixed seeds from 20261209), 7 analysis outputs. (1) **Matrix-level Mantel** (999 permutations, two-sided p=(k+1)/(R+1), species-pure subsets): Mmn vs DPS/Wang rho=0.841–0.950 (p=0.001) — the former "|rho|<=0.24 -> independent information" claim is now scoped to the **index-aggregation level**: the per-sample weak correlations are weak but real (permutation p<=0.001 except apple Mzmp–Hobs p=0.20), while the underlying pairwise structure is highly shared with classical distances; in this pipeline D_PS is definitionally 1−AS (Mantel rho=1.000). (2) **PERMANOVA/PERMDISP/PCoA** (1−AS distance, grouped by Mmin class): apple F=4.67 / cherry F=3.47 (p=0.001); apple PERMDISP significant (F=55.0, p=0.001, dispersion confound must be reported alongside), cherry is a location effect (p=0.279); PCoA first three axes 7.4/5.5/4.9% and 15.3/10.7/8.7%. (3) **Permutation p for all 32 index-covariate correlations** added (`index_covariate_correlations_with_perm_p.csv`). (4) **MGI robustness**: the archived bootstrap used with-replacement sampling; added Jackknife LOO (SE<=0.0005; cherry bias-corrected 0.3995) and without-replacement subsampling (50%: apple CI95 [0, 0.143], cherry [0, 0.333]). (5) **Hub null p unified**: (k/R)→(k+1)/(R+1); all 6 hubs p<=0.002 (removing spurious 0.0). (6) Incidental finding: the reproducibility package does not archive `results/*_species_pure_pairwise_matrices.npz` and the per_sample CSV (direct dependencies of analyze_r1_2) — the Wang matrix has been re-derived here via the relatedness.py code path. Framework document updated accordingly: three rows of the §5.4 classical-correspondence table, a "statistical reinforcement note" paragraph before §5.5, rows 6.5/6.6, and the scikit-bio reference (Nat. Methods 2025).

**Code review of the scikit-bio reinforcement (2026-12-20, fifth round)**: second-pass review (code-reviewer skill) of the round-four additions (`run_skbio_reinforcement.py` / `crosscheck.py` / the v1.6 QC gate). Four fixes plus one self-correction: (1) constant-vector Spearman returns NaN and the permutation p silently misreported 0.001 — `isfinite` guards added to `perm_p_two_sided`/`masked_mantel` (no NaN in the present data; published numbers unaffected); (2) `dps_mean` treated apple's 2 ineligible pairs as distance 1.0 while `wang_mean` skipped them — aligned with the archived r1_2 methodology (NaN → nanmean skip); the regenerated 7/7 outputs are byte-identical to pre-fix; (3) unknown relationship codes in the crosscheck truth table would silently fall into the FALSE_PARENT branch — an assert now fails loud; regenerated summary unchanged (0.9333 / 1.0 / rho=0.7569); (4) v1.6 QC gate silently skipped when `min_valid_loci_ratio>1.0` — a warning branch added (print-only, the 21-item regression baseline untouched); (5) self-correction: fix (2) initially used a probe-local variable name causing a NameError; corrected, full run completes in 5m34s. Verdict: no blockers; framework-document numbers require no changes.

**Key_Bands redesign (2026-12-20, sixth round)**: an external in-depth review confirmed directional errors and implementation defects in the former six AS interpretation bands; Section 3 of `save_allele_share_report` is redesigned accordingly. Math basis: the multiset definition yields the exact identity **AS = 0.5 + (I − Mmn)/(2L)** (I = number of fully-identical loci); on Mmn=0 pairs AS∈[0.5,1] and IBS2 = 2·AS−1 — the former "0.45≤AS≤0.55 parent-offspring band" was an IBS1-centric misreading (true PO pairs have E[AS]=0.5+0.5Σp²>0.5), "low allele sharing" was a misnomer (Mmn=0 means 100% of shared loci have IBS≥1), "first-degree relatives within family cluster" mixed in half-sibs/grandparents/unrelated pairs, and the "single-locus divergence band (Mmn=1–2 & AS≥0.70)" missed most Mmn=1 pairs (e.g., true PO Stella×Sumste at AS=0.6538). New implementation: **mutually exclusive first-match bins + SharedLoci≥0.8×panel-loci QC gate + neutral factual labels** (QC-insufficient / complete genotype identity (with the SharedLoci=all-loci premise) / high·moderate·low identical-locus fraction / Mmn=1 and Mmn=2 full review / Mmn≥3), with Cumulative restored as an exclusive running total (sum = universe = 100%); desc_as_report/desc_zero_pairs (AS=1.0 now carries the SharedLoci premise) and the docstring updated accordingly. Validation: JP30 8 bins 435=435=435 mutually exclusive and exhaustive, matrix byte-identical to the archived baseline; cherry 383 matches every external anchor (Mmn=0 bins total 2283, moderate band 1466, Mmn=1 7427, Mmn=2 13650, total 73153; the complete-identity bin holds exactly 1 pair = the single Mmmd=1 duplicate). Top-level README (both languages) interpretation guide rewritten with the identity and documented counter-examples.

**Code audit and optimization (2026-12-20, ninth round)**: driven by a new executable numerical audit script `Reproducibility/code/unified_verification/audit_mmmas_v16.py` (38 assertions covering cross-engine consistency / the AS identity / Key_Bands accounting / both Mmmd implementations / batch vs full-matrix engine / genotype parsing), with **zero change to core metrics** (JP30 smoke run: MMM_Matrix / Grading_Summary / Duplicate_Samples / frequency / MGI are value-identical to the archived baseline; `basic` differs only in column names and the zero-pair table only by the two added SharedLoci/AlleleShare columns). (1) **Batch-engine Mmmd criterion comment corrected** — the former comment "consistent with the full engine" was wrong: the full-matrix engine uses "identical mismatch-row fingerprint", the batch engine uses "identical genotype vector", the latter being a **strictly narrower sufficient condition** (complementary missingness yields Mmmd=1 in the full engine and 0 in the batch engine); a minimal counterexample is now pinned in the audit script, and the difference is documented in the batch summary and in this README (batch-mode Mmmd criterion table + Q3 note). (2) **Batch-engine sparse-pair inner loop vectorized** — the former O(P×L) per-pair Python per-locus loop is replaced by block-level vectorization (SharedLoci taken from Lb, shared-allele count accumulated block-wise from full_pair/any_share, genotype identity decided block-wise), removing the Python bottleneck for 10k-locus panels × 100k candidate pairs; sparse-pair values are unchanged pair-by-pair (audit A8: zero discrepancies). (3) **Batch-engine adaptive block sizing** — in-block arrays have shape (chunk×blk×L); with the default 1024 a single boolean array at L=5000 is ~5 GB and OOM is likely, so the block size is now auto-shrunk against a 64M-element budget with an explicit notice, and `--batch-block` becomes an upper bound. (4) **CLI exposes `--min-valid-loci-ratio`** (previously only changeable inside the code), default 0.8, 0 disables. (5) **Structural input validation** — the non-batch path now also checks n_samples≥2 / n_loci≥1 (previously only the batch engine did, so n_loci=0 silently produced empty matrices and divided by zero in the QC ratio); the QC branch gained a matching n_loci=0 guard. (6) **Unpaired-column warning for the reformatted layout** — columns that cannot be paired into loci used to be dropped silently, leaving fewer loci than the user expected with no notice; the column names are now listed (bilingual).

**Audit fixes in the scikit-bio reinforcement script (2026-12-20, ninth round)**: (1) **1-AS distance-matrix edge semantics** — the former construction `1.0 - np.divide(shared, 2*valid_n, out=np.ones(...), where=valid_n>0)` left valid_n==0 pairs at 0.0 (i.e. "maximally similar") and left ineligible-but-has-data pairs carrying a low-information distance; both leaked into PERMANOVA / PERMDISP / PCoA and into the skbio-native Mantel through dm_as. The matrix is now rebuilt with the archived D_PS semantics (real value on eligible pairs, "no edge" = 1.0 on ineligible pairs, 0 on the diagonal) and two asserts pin the semantics; the measured impact is 2 pairs (apple) and 0 pairs (cherry) — no pair has valid_n==0 in the present data, so that branch is latent. (2) **Identity row flagged** — the "1-AS × DPS_dist" Mantel cell is a definitional identity (D_PS ≡ 1−AS, so ρ ≡ 1 and the p-value carries no information); the row is kept for output-schema continuity but now carries an explicit `note` column marking it as a wiring check, so it cannot be read as inferential evidence.

**Metric-definition and output-consistency audit (2026-12-20, tenth round)**: two new executable audit scripts were added alongside the code — `audit_metric_definitions.py` (18 assertions on the metric definitions themselves) and `audit_output_consistency.py` (28 assertions on the published output files). Findings: (1) the AlleleShare multiset semantics are correct — a homozygote × heterozygote pair shares **one** allele per locus (not two), hetero × hetero sharing one allele gives AS = 0.5, identical fingerprints give 1.0000 and disjoint alleles give 0.0000; (2) the identity **AS = 0.5 + (I − Mmn)/(2L)** holds with **zero violations** on three real datasets — Japanese pear 435 pairs, sweet cherry 73,153 pairs and apple 588,070 pairs (the latter with missing data); Mmn = 0 implies AS ≥ 0.5 in every case; (3) all 28 output-consistency assertions pass on both the apple (1,085) and Japanese-pear (30) output sets — matrix symmetry and value ranges, `Mmin`/`Mmax`/`Mavg`/`Mzmp`/`Dk` recomputed from the published matrix, the two pair tables against the matrix, `SharedLoci`/`AlleleShare` columns against the L and AS matrices, the D_k/C_k ladder, and the MGI file against the Mmin distribution; (4) the MGI definition was confirmed as empty Dk grades / (max Mmin + 1) and matches the archive; (5) the Mmmd fingerprint criterion and the SharedLoci QC boundary (ceil(0.8L)) behave as documented. The only code change in this round is the addition of two lines to `MMM_MGI.txt` (**Empty Dk Grades** and **Total Dk Grades**), so that the ratio is self-explanatory — the denominator is set by a single most-divergent accession and can shift MGI appreciably; the existing 38-assertion numerical audit still passes 38/38, and `mmmas16.exe` was rebuilt from the updated source.

**v1.5.0 (2026-12-18)**

- Added `SharedLoci` and `AlleleShare` columns to `MMM_Zero_Mismatch_Pairs.csv` and `MMM_Mnp_Mismatch_Pairs.csv`: per-pair allele sharing computed directly from the genotype matrix with the same effective-locus rule as Mmn
- Validated on apple (15 SSRs, 1,085 accessions) and sweet cherry (13 SSRs): the single Mmmd=1 duplicate pair coincides exactly with AlleleShare=1.0000; documented Stella-family pedigrees (Sumste = Stella × Summit; Lapins = Van × Stella) are recovered with Mmn=0 and graded AlleleShare values
- Fixed: output directory is now created at workflow start, so runs with detected duplicates no longer fail when saving the deduplicated data file in CLI mode

**v1.0.0 (2026-07-19)**

- Initial release: N×N Mendelian mismatch matrix, Mmin/Mmax/Mavg/Mzmp metrics, MES grading (Dk/Ck/MGI), Mmmd duplicate detection, GUI and CLI modes

---

## License

This project is open-sourced under the MIT License. See the [LICENSE](LICENSE) file for details.

---

## Citation

If you use this system in your research, please cite:

[![DOI](https://zenodo.org/badge/1215017107.svg)](https://doi.org/10.5281/zenodo.21441605)

---

## Contact Information

| Item | Information |
|---|---|
| Email | 26451851@qq.com|
| Institution | Institute of Fruit and Tea, Hubei Academy of Agricultural Sciences|

For questions or suggestions, please contact us through the channels above.
## Paper Analysis Code (PlantsCode/)

The `PlantsCode/` directory archives the complete analysis pipeline and data behind
the manuscript *MMM: A Deterministic Mendelian Mismatch Matrix Framework for
Germplasm Collection Quality Assessment, Demonstrated in Apple and Sweet Cherry*
(plants-4727127, MDPI Plants), deposited in response to Reviewer 2: all round-1 and
round-2 reviewer-response analysis scripts with their fixed random seeds, the SSR
genotype inputs (apple, sweet cherry, Japanese pear), and every analysis output cited
in the response letters. See `PlantsCode/README.md` for the layout and how to re-run.

Encoding note: `PlantsCode/data/genotypes/cherry_13SSR_383_genotypes.csv` is
GB18030-encoded (inherited from the source archive); all other CSV files are UTF-8.
