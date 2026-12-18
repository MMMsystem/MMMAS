# Mendelian Mismatch Matrix Analysis System (MMMAS)

[![Python Version](https://img.shields.io/badge/python-3.8%2B-blue)](https://www.python.org/)
[![License](https://img.shields.io/badge/license-MIT-green)](LICENSE)

English | [中文](README_ZH.md)

## Introduction

MMMAS (Mendelian Mismatch Matrix Analysis System) is a germplasm pre-screening tool based on Boolean Mendelian exclusion principles. Its core innovation extends pairwise exclusion logic into an N×N symmetric mismatch matrix, proposing three key metrics—Mmin (minimum mismatch number), Mavg (average mismatch number), and Mzmp (zero-mismatch partner count)—to construct the Mendelian Exhaustive Stratification (MES) framework for duplicate detection, pedigree validation, hierarchical evaluation, germplasm mining, and genetic compatibility analysis. Assuming no prior genetic model, the system relies solely on Boolean exclusion logic derived from Mendelian segregation laws, ensuring objective and reproducible results. With a computational complexity of O(N²L) (N = number of accessions, L = number of marker loci), it is suitable for rapid pre-screening of germplasm collections. The current version is optimized for SSR markers; SNP support will be added in future updates.

---

## Core Concepts and Terminology

### Basic Metrics

| Abbreviation | Full Name | Definition |
|---|---|---|
| MMM | Mendelian Mismatch Matrix | N×N matrix where element M[i,j] is the number of Mendelian incompatible loci between sample i and j |
| Mmn | Mendelian Mismatch Number | Number of incompatible loci between two specific samples |
| Mmin | Mendelian Minimum Mismatch Number | Minimum mismatch value of a sample across all pairwise comparisons |
| Mmax | Mendelian Maximum Mismatch Number | Maximum mismatch value of a sample across all pairwise comparisons |
| Mavg | Mendelian Average Mismatch Number | Average mismatch value of a sample across all pairwise comparisons |
| Mzmp | Mendelian Zero-mismatch Partners Number | Number of other samples with zero mismatch (Mmn=0) to a given sample |
| Mmmd | Mendelian Mismatch Mode Duplication | Whether a zero-mismatch pair is a complete duplicate (1=duplicate, 0=non-duplicate) |
| SharedLoci | Shared Effective Loci | Number of loci at which both samples of a pair are non-missing (same effective-locus rule as Mmn) |
| AlleleShare | Allele Sharing Proportion | Sum of shared alleles (multiset, 0–2 per shared locus) divided by 2 × SharedLoci, rounded to 4 decimals (v1.5.0+) |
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
python MMMAS.py
```

---

## Quick Start

### Method 1: Graphical User Interface (Recommended for Beginners)

Running without parameters automatically launches the GUI:

```bash
python MMMAS.py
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
python MMMAS.py -i <input_file> -o <output_dir> [options]
```

#### Common Examples

```bash
# Basic usage
python MMMAS.py -i apple_genotype.csv -o ./apple_results/

# Specify SNP data
python MMMAS.py -i snp_data.csv -m SNP -o ./snp_results/

# Large-scale data (>1000 samples)
python MMMAS.py -i large_dataset.csv -o ./large_results/ -cs 500

# English interface
python MMMAS.py -i data.csv -o ./results/ -l en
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
| `--chunk-size` | `-cs` | Chunk size | 1000 |
| `--language` | `-l` | Interface language (zh/en) | zh |
| `--version` | `-v` | Show version information | - |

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
| `MMM_Matrix.csv` | N×N symmetric matrix recording Mendelian incompatible loci between sample i and j; diagonal is NA |
| `MMM_Effective_Loci_Matrix.csv` | N×N matrix recording the number of effectively comparable loci between each pair of samples |
| `MMM_Mmr_Matrix.csv` | N×N matrix recording the Mendelian mismatch rate between each pair of samples (Mmn/L) |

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

### Report Files

| Filename | Description |
|---|---|
| `MMM_Analytical_Report.csv` | Table report with run parameters, validation results, and grading summary |
| `MMM_Build_Report.txt` | Text report with runtime, phase timings, output file list, and descriptions |
| `MMM_MGI.txt` | Mendelian Grade Gap Index, Max Mmin, Total Samples |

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

### Mendelian Incompatibility Criterion

For two diploid genotypes `(a,b)` and `(c,d)`:

- Compatible (M=0) if the two genotypes share at least one allele
- Incompatible (M=1) if the two genotypes share no common alleles

Formal expressions:

- Compatible condition: `{a,b} ∩ {c,d} ≠ ∅`
- Incompatible condition: `{a,b} ∩ {c,d} = ∅`

### Mismatch Count Calculation

For two samples i and j, the mismatch count M[i,j] is the sum of Mendelian incompatibility decisions across all effective loci:

```
M[i,j] = Σ(Incompatible(G[i,l], G[j,l]))  for all effective loci l
```

where `Incompatible()` returns 1 if incompatible and 0 if compatible.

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

AlleleShare turns the binary Mmn decision into a continuous relationship scale. Empirical interpretation guide (SSR germplasm panels):

| Pattern | Suggested relationship class |
|---|---|
| AlleleShare = 1.0000 | Identical fingerprint; coincides exactly with Mmmd=1 complete duplicates |
| AlleleShare ≥ 0.85 (Mmn=0) | Near-duplicate / synonym or bud-sport candidates — prioritize manual verification |
| AlleleShare ≈ 0.50 with exactly 1 allele shared at (nearly) every locus | Candidate parent-offspring pairs |
| AlleleShare 0.65–0.85 (Mmn=0) | First-degree relatives (parent-offspring, half-sibs) within a family cluster |
| Mmn=1–2 but AlleleShare ≥ 0.70 | Single-locus divergence in otherwise near-identical pairs; in SSR panels ~80–90% of such pairs differ at exactly one locus, and about one third differ by ≤ 2 bp (one repeat unit) with a heterozygote × homozygote pattern — candidates for null alleles, allele-binning errors, or one-step mutations, flagged for manual re-check |

**Documented validation (sweet cherry, 13 SSRs, Stella family)**: 'Sumste' is a documented cross (Stella × Summit, Summerland, cross 1973, tested as 13S-5-22). In the output, Summit × Sumste shows Mmn=0 / AlleleShare=0.8077; 'Lapins' (Van × Stella) shows Mmn=0 against both recorded parents (AS 0.7308 with Van, 0.6923 with Stella); the half-sib pair Lapins × Sumste reaches AS=0.8846; and the single Mmmd=1 duplicate pair in the collection has AlleleShare=1.0000. The only parent-offspring pair showing a single-locus exception (Stella × Sumste, Mmn=1) is precisely the kind of entry the single-locus-divergence screen above flags for manual review.

**Boundary**: AlleleShare is an identity-by-state (IBS) sharing proportion, not an IBD kinship coefficient. High AlleleShare indicates close kinship but does not by itself prove duplication; duplication calls still rely on Mmmd=1 (equivalently AlleleShare=1.0000 together with identical mismatch profiles).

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
python MMMAS.py -i large.csv -o ./output/ -cs 500
```

### Q2: What does a high Mzmp value indicate?

A high Mzmp (Zero-mismatch partner count) indicates that the sample has many varieties with suspected parent-offspring relationships in the collection, likely due to being:

- A widely cultivated pollinator cultivar
- A historically important core breeding parent

### Q3: What is the difference between Mmmd=0 and Mmmd=1?

- **Mmmd=1**: The two samples have identical mismatch profiles with all other samples, confirming they are duplicates
- **Mmmd=0**: The two samples are zero-mismatch only to each other, but have different mismatch profiles with third-party samples, indicating a very close kinship relationship

### Q4: How to interpret the MGI value?

| MGI Range | Interpretation |
|---|---|
| MGI = 0 | Grades are continuous, no gaps (ideal state) |
| MGI < 0.1 | Grades are basically continuous |
| MGI 0.1~0.3 | Obvious gaps exist |
| MGI > 0.3 | Grades are seriously discontinuous; data quality may need review |

### Q5: What is the biological significance of Dk grading?

| Dk Grade | Biological Significance |
|---|---|
| Dk=0 | Accessions at this level have at least one other accession in the collection with zero mismatches (all loci conform to Mendelian parent-offspring transmission). A parent-offspring relationship cannot be excluded. |
| Dk=1 | Accessions at this level have at least one mismatch with all other accessions in the collection (one locus does not conform to Mendelian parent-offspring transmission). |
| Dk≥2 | Accessions at this level have at least K mismatches with all other accessions in the collection (K loci do not conform to Mendelian parent-offspring transmission). |

### Q6: How to interpret the AlleleShare and SharedLoci columns (v1.5.0+)?

- **SharedLoci** tells you on how many loci the comparison is actually based — check it before trusting any single-pair value (MMMAS requires ≥ 80% non-missing loci for a qualified pair).
- **AlleleShare** grades relationship strength within the same Mmn class: Mmn=0 pairs range from ≈0.50 (exactly one shared allele per locus, typical of candidate parent-offspring pairs) up to 1.0000 (identical fingerprints = Mmmd=1 duplicates). Pairs with Mmn=1–2 but AlleleShare ≥ 0.70 are single-locus divergences worth a manual look (possible null alleles or scoring/binning errors).
- AlleleShare is an IBS sharing proportion, not a kinship coefficient; use it for ranking candidates, and confirm duplicates by Mmmd=1 / AS=1.0000 plus source and phenotype records.

---

## Version Information

- **Current Version**: v1.5.0
- **Release Date**: 2026-12-18
- **Author**: Chen Qiliang, Chen Liuxiu, Fan Jing, Yang Xiaoping, Hu Hongju

### Changelog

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
