# coverage_analysis.R

## Introduction

This script visualizes mean coverage distribution across exonic and genomic regions harboring pharmacogenetic variants within two distinct cohorts.

These cohorts include individuals subject either to **whole-exome sequencing (WES)** or **whole-genome sequencing (WGS)**, respectively.

Additionally, this script determines how many samples fail to meet the required quality threshold for a given region (\>30X for WES, \>20X for WGS).

For each cohort (WES and WGS), this script produces two types of output:

1.  **Heatmaps**: visualizing mean coverage distribution across PGx-relevant regions, with two sorting options (alphabetical, by gene/variant name; or by chromosomal position);
2.  **CSV tables**: listing how many samples fail to meet the required quality threshold for each region.

Input files can be prepared via [`coverage_analysis_preprocessing.R`](coverage_analysis_preprocessing.R).

## Input Files Format

The input is a **comma-separated file** (`.csv`) structured as follows:

-   Each row stores information related to a single exonic/genomic region;
-   Regions (rows) are sorted by chromosomal location and starting/ending position;
-   Column 1 lists the chromosomal location (`chrN`);
-   Columns 2 and 3 list the genomic coordinates (starting and ending position, respectively) based on the GRCh38 reference genome version;
-   Column 4 lists the gene each region is mapped to;
-   Column 5 lists average depth values for each region;
-   For WES, column 6 lists the pharmacogenetic variant(s) harbored by each region;
-   Each column from 6 onwards (from 7 onwards for WES) list average depth values of a single sample for a given region.

### Example WES Input File Format

```         
#CHROM  START   END     GENE    AVG     STAR ALLELE  Sample1  Sample2
chr1    11111   22222   GENE1   30.00   GENE1*N      15.00    45.00
chr1    33333   44444   GENE2   25.00   GENE2*N      30.00    20.00
```

### Example WGS Input File Format

```         
#CHROM  START   END     GENE    AVG     Sample1  Sample2
chr1    11111   22222   GENE1   30.00   15.00    45.00
chr1    33333   44444   GENE2   25.00   30.00    20.00
```

## Dependencies

| Package | Source | Purpose |
|-------------------------|----------------------|-------------------------|
| [ComplexHeatmap](https://bioconductor.org/packages/ComplexHeatmap/) | Bioconductor | `Heatmap()` for creating coverage heatmaps |
| [circlize](https://cran.r-project.org/package=circlize) | CRAN | `colorRamp2()` for custom color palettes |

### Installation

``` r
install.packages("BiocManager")
BiocManager::install("ComplexHeatmap")
install.packages("circlize")
```

## Usage

Open the script and set the file paths at the top:

``` r
# input file paths (replace these paths with the real ones)
wes_input_file <- "path/to/wes_input_file.csv"
wgs_input_file <- "path/to/wgs_input_file.csv"

(...)

# output: heatmaps (replace these paths with the real ones)
hm_wes_sorted_name_path <- "path/to/wes_heatmap_sorted_name.png"
hm_wgs_sorted_name_path <- "path/to/wgs_heatmap_sorted_name.png"
hm_wes_sorted_pos_path  <- "path/to/wes_heatmap_sorted_pos.png"
hm_wgs_sorted_pos_path  <- "path/to/wgs_heatmap_sorted_pos.png"

# output: CSV tables (replace these paths with the real ones)
wes_failed_num_path          <- "path/to/wes_failed_num.csv"
wgs_failed_num_path          <- "path/to/wgs_failed_num.csv"
wes_failed_num_nonzero_path  <- "path/to/wes_failed_num_nonzero.csv"
wgs_failed_num_nonzero_path  <- "path/to/wgs_failed_num_nonzero.csv"
```

> **Note** If input files were just prepared via `coverage_analysis_preprocessing.R` and are already loaded in the R session, the input file reading step can be skipped.

## Processing Steps

### 1. Splitting Region Information from Sample Data

The script first splits each input data frame into:

-   A **w(e/g)s_info** portion (columns 1–6 for WES, 1–5 for WGS) containing genomic coordinates, gene names, mean coverage, and — for WES — star allele names;
-   A **w(e/g)s_sample** portion (remaining columns) containing per-sample average depth values, converted to a numeric matrix as required by `Heatmap()`.

``` r
wes_info <- wes[, 1:6]
wes_samples <- as.matrix(wes[, 7:ncol(wes)])
wgs_info <- wgs[, 1:5]
wgs_samples <- as.matrix(wgs[, 6:ncol(wgs)])
```

### 2. Color Palettes

Custom color palettes are created via `colorRamp2()`:

``` r
wes_palette <- colorRamp2(
  c(0, 20, 30, 40, 49.9999, 50, 119.9999, 120, 200, 300), 
  c("black", "darkred", "darkorange", "orange", "yellow", "lightyellow", "lightyellow", "lightgreen", "green", "darkgreen")
)

wgs_palette <- colorRamp2(
  c(0, 10, 15, 20, 25, 30, 49.9999, 50, 75, 100), 
  c("black", "darkred", "red", "darkorange", "orange", "lightyellow", "lightyellow", "lightgreen", "green", "darkgreen")
)
```

> **Implementation note** The palette uses values like `49.9999` and `119.9999` to create sharp color boundaries at 50X and 120X (WES) or 50X (WGS), rather than gradual transitions.

These custom palettes map mean coverage distribution to a color gradient:

| Coverage range       | WES      | WGS     | Color                     |
|----------------------|----------|---------|---------------------------|
| Well below threshold | 0–20X    | 0–10X   | Black to dark red         |
| Below threshold      | 20–40X   | 10–25X  | Dark red to orange        |
| Near/at threshold    | 40–50X   | 25–30X  | Orange to yellow          |
| Adequate             | 50–120X  | 30–50X  | Light yellow              |
| High                 | 120–300X | 50–100X | Light green to dark green |


### 3. Row Sorting and Splitting

The script produces two types of heatmaps per cohort, as regions can be sorted either by alphabetic order of the respective gene/variant labels or by chromosomal position.

In the former, rows are split using gene/variant labels passed to `Heatmap()`'s `row_split` argument, which sorts split groups alphabetically by default.

The latter requires few sorting steps: if e.g., starting positions of each region were provided to `Heatmap()`'s `row_split` argument, regions would be sorted "alphabetically" i.e., from the smallest number of a given starting position to the largest one.

First, chromosome numbers are extracted numerically from the `chrN` format (e.g., `chr2` → `2`).

``` r
wes_chr_num <- as.numeric(sub("chr", "", wes[, 1]))
wgs_chr_num <- as.numeric(sub("chr", "", wgs[, 1]))
```

> **Note** Converting non-autosomal chromosome names (e.g., `chrX`) to numeric produces `NA` values and flags a warning ("NAs introduced by coercion"). This is expected, as `order()` later places `NA` values last by default, so regions on non-autosomal chromosomes appear after all autosomal regions.

Next, chromosome numbers are used together with starting positions to sort row labels by chromosomal location and starting position via `order()`.

``` r
wes_labels_sorted_pos_indices <- order(wes_chr_num, wes[, 2])
wgs_labels_sorted_pos_indices <- order(wgs_chr_num, wgs[, 2])

wes_labels_sorted_pos <- wes_labels[wes_labels_sorted_pos_indices]
wgs_labels_sorted_pos <- wgs_labels[wgs_labels_sorted_pos_indices]
```

> **Technical note** `order()` returns the indices that rearrange its first argument (i.e., labels), and sorts the latter by increasing values (i.e., alphabetically).

The split regions are then wrapped in `factor()` with `levels = unique(...)` to preserve this custom order instead of falling back to `Heatmap()`'s `row_split` default alphabetical sorting.

``` r
wes_split_sorted_pos <- factor(wes_split[wes_labels_sorted_pos_indices], 
                           levels = unique(wes_split[wes_labels_sorted_pos_indices]))
wgs_split_sorted_pos <- factor(wgs_split[wgs_labels_sorted_pos_indices], 
                           levels = unique(wgs_split[wgs_labels_sorted_pos_indices]))
```

### 4. Heatmap Generation

Four heatmaps are generated in total — one per cohort per sorting method — using `ComplexHeatmap::Heatmap()`. Key parameters:

| Parameter | Value | Purpose |
|-----------------------------|-------------------|------------------------|
| `cluster_rows` / `cluster_columns` | `FALSE` | Disable clustering to preserve the intended sort order |
| `row_split` | Labels or split factor | Group rows by gene/variant or by genomic region |
| `row_names_gp` | `gpar(fontsize = 7)` | Control row labels' font size |
| `show_column_names` | `FALSE` | Hide individual sample IDs on the x-axis |
| `gap` | `unit(1, "mm")` | Spacing between row-split sections |

Heatmaps are saved as PNG files (2400 × 1800 px, 300 dpi).

### 5. Quality Threshold Filtering

For each region, the script counts how many samples have mean coverage below the quality threshold (30X for WES, 20X for WGS).

Results are stored in a data frame alongside the region information.

A filtered version retaining only regions where **at least one sample** fails the threshold is also produced.

## Output Files

### Heatmaps (PNG)

| File | Description |
|--------------------------|----------------------------------------------|
| `wes_heatmap_sorted_name.png` | WES heatmap with rows sorted alphabetically by variant name |
| `wgs_heatmap_sorted_name.png` | WGS heatmap with rows sorted alphabetically by gene name |
| `wes_heatmap_sorted_pos.png` | WES heatmap with rows sorted by chromosomal position |
| `wgs_heatmap_sorted_pos.png` | WGS heatmap with rows sorted by chromosomal position |

### CSV Tables

| File | Description |
|--------------------------|----------------------------------------------|
| `wes_failed_num.csv` | All WES regions with a column indicating the number of samples below 30X |
| `wgs_failed_num.csv` | All WGS regions with a column indicating the number of samples below 20X |
| `wes_failed_num_nonzero.csv` | WES regions where at least one sample falls below 30X |
| `wgs_failed_num_nonzero.csv` | WGS regions where at least one sample falls below 20X |

The CSV tables share the following column structure:

| Column                | WES                      | WGS                      |
|--------------------------------|--------------------|--------------------|
| `CHROM`               | Chromosomal location     | Chromosomal location     |
| `START`               | Start position           | Start position           |
| `END`                 | End position             | End position             |
| `GENE`                | Gene name                | Gene name                |
| `AVG COV`             | Mean coverage            | Mean coverage            |
| `STAR ALLELE`         | Variant name(s)          | *(not present)*          |
| `N < 30X` / `N < 20X` | Number of failed samples | Number of failed samples |
