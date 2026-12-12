# gt_freq.R

## Introduction

This script computes per-variant genotype counts and frequencies across all individuals from the body of a gVCF file.

Most notably, gVCF files may encode genotypes using a variety of notations beyond the standard `0/0`, `0/1`, and `1/1`.

Examples include `"./."`, `"0/."`, `"0"`, `"0|1"`, `"1|1"`, and `"1"`.

These non-standard genotype values may need to be handled differently (see [Output Modes](#output-modes)).

## Input File Format

The input is a **tab-separated file** (`.tsv`) structured as follows:

- Each row stores information related to a single variant;
- Variants (rows) are sorted by chromosomal location and position;
- Column 1 lists the chromosomal location ("chrN");
- Column 2 lists the genomic coordinate (position) based on the GRCh38 reference version;
- Column 3 lists the rsID;
- Columns 4 and 5 list the reference and alternate allele, respectively;
- Columns 6 onwards list genotypes for each individual.

### Example Input File Format

```
#CHROM  POS     ID          REF  ALT  Sample1  Sample2  Sample3
chr1    12345   rs12345678  A    G    0/0      0/1      1/1
chr1    67890   rs98765432  C    T    0/1      0/1      0/0
```

## Dependencies

This script entirely relies on base R functions, requiring no additional packages.

## Usage

The main recommendation to use this script is to open it and set the file paths at the top of the script:

```r
# input file path (replace this path with the real one)
input_file_path <- "path/to/input/file.tsv"

# output file paths (replace these paths with the real ones)
gt_freq_discard_path  <- "path/to/gt_freq_disc.csv"
gt_freq_distinct_path <- "path/to/gt_freq_distinct.csv"
gt_freq_merged_path   <- "path/to/gt_freq_merged.csv"
```

Additionally, you may want to modify the script so as to count other genotype values than those listed in [Recognized Genotype Values](#recognized-genotype-values).

## Recognized Genotype Values

This script recognizes the following genotype values:

| Label | Value | Category |
|-------|-------|----------|
| `wt` | `0/0` | Wild-type |
| `het` | `0/1` | Heterozygous |
| `hom` | `1/1` | Homozygous |
| `missing` | `./.` | Non-standard |
| `zero_dot` | `0/.` | Non-standard |
| `zero_only` | `0` | Non-standard |
| `het_bar` | `0\|1` | Non-standard |
| `hom_bar` | `1\|1` | Non-standard |
| `one_only` | `1` | Non-standard |

> **Note** Any genotype value not listed above will not be counted by the script.

## Output Modes

This script produces **three output CSV files**, each reflecting a different strategy for handling non-standard genotype values.

### 1. Discard (`gt_freq_disc.csv`)

Non-standard genotype values (`"./."`, `"0/."`, `"0"`, `"0|1"`, `"1|1"`, `"1"`) are grouped and counted as **discarded**. The output includes:

- Counts and frequencies for `0/0`, `0/1`, and `1/1`;
- The number of retained genotypes (`TOT`);
- The number of discarded genotypes (`Discarded`);
- The total across all genotypes (`TOT ALL`), useful as a sanity check.

### 2. Distinct (`gt_freq_distinct.csv`)

All recognized genotype values are **kept as separate categories**, meaning each non-standard value gets its own count and frequency columns.

This may be useful to have full insights into the distribution of all genotype encodings.

### 3. Merged (`gt_freq_merged.csv`)

Non-standard values are **merged into the three standard categories** based on their likely biological meaning:

| Merged category | Includes |
|-----------------|----------|
| Wild-type (`0/0`) | `0/0`, `./.`, `0/.`, `0` |
| Heterozygous (`0/1`) | `0/1`, `0\|1` |
| Homozygous (`1/1`) | `1/1`, `1\|1`, `1` |

This mode yields a simplified output with one count and one frequency column per standard genotype category.
