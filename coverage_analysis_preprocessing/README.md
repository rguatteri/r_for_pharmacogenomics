# coverage_analysis_preprocessing.R

## Introduction

This script prepares input files for a coverage assessment on exonic and genomic regions harboring pharmacogenetic variants within two distinct cohorts.

These cohorts include individuals subject either to **whole-exome sequencing (WES)** or **whole-genome sequencing (WGS)**, respectively.

The output files produced by this script are intended to be used as inputs for the `coverage_analysis.R` script.

`coverage_analysis.R` creates heatmaps that visualize mean coverage distribution, and determines how many samples fail to meet a required quality threshold (\>30X for WES, \>20X for WGS).

## Input Files

### `.regions.bed` Files (Mosdepth Output)

Input files for this script are single-sample `.regions.bed` files generated via [Mosdepth](https://github.com/brentp/mosdepth).

`.regions.bed` files from each cohort (WES and WGS) should be stored in **separate folders** (one per cohort).

Each `.regions.bed` file is structured as follows:

-   Each row stores information related to a single exonic/genomic region;
-   Regions (rows) are sorted by chromosomal location and starting/ending position;
-   Column 1 lists the chromosomal location (`chrN`);
-   Columns 2 and 3 list the genomic coordinates (starting and ending position, respectively) based on the GRCh38 reference genome version;
-   Column 4 lists the gene each region is mapped to;
-   Column 5 lists average depth values of a given sample for each region.

#### Example `.regions.bed` File

```         
chr1    100000  100500  GENE1   45.32
chr1    200000  200800  GENE2   12.07
chr2    300000  300600  GENE3   78.91
```

> **Note:** For each cohort, columns 1-4 are identical across all files (samples), as they describe the same set of regions; column 5 is the only sample-specific column.

### Pharmacogenetic Variants File (WES Only)

WES data (wes_coverage_data) may include regions that do not harbor any variant of interest and therefore need to be filtered out.

To this purpose, a file (e.g., in `.csv` format) storing information for the variants of interest is needed.

The minimum requirements on the structure of this file are listed below:

-   Each row stores information related to a single variant;
-   Variants (rows) are sorted by chromosomal location and position;
-   Column 1 lists the chromosomal location (`chrN`);
-   Column 2 lists the genomic coordinate (position) based on the GRCh38 reference genome version;
-   Column 6 lists the name of the pharmacogenetic variant of interest (star allele).

#### Example Pharmacogenetic Variants File

```         
#CHROM  POS     ID          REF  ALT  STAR ALLELE
chr1    12345   rs12345678  A    G    GENE1*N
chr1    67890   rs98765432  C    T    GENE2*N
```

## Dependencies

This script entirely relies on base R functions, requiring no additional packages.

## Usage

Open the script and set the file paths at the top:

``` r
# BED files from each cohort (replace these paths with the real ones)
wes_bed_files <- list.files("path/to/wes_bed/files_folder", pattern = "\\.bed$", full.names = TRUE)
wgs_bed_files <- list.files("path/to/wgs_bed/files_folder", pattern = "\\.bed$", full.names = TRUE)

# file containing information on regions harboring pharmacogenetic variants of interest (replace this path with the real one)
pgx_regions_file_path <- "path/to/file_with_pgx_regions.csv"

# output file paths (replace these paths with the real ones)
wes_path <- "path/to/wes_coverage_data_filtered.csv"
wgs_path <- "path/to/wgs_coverage_data.csv"
```

## Processing Steps

### 1. Extracting Region Information

This script first reads a single example file from each cohort and extracts columns 1-4 to form a shared `w(e/g)s_regions` data frame.

Columns are then renamed as `chr`, `start`, `end`, and `gene`, respectively.

``` r
# example input file paths
wes_example_file_path <- wes_bed_files[1]
wgs_example_file_path <- wgs_bed_files[1]

(...)

wes_regions <- wes_example_file[, 1:4]
wgs_regions <- wgs_example_file[, 1:4]

colnames(wes_regions) <- c("chr", "start", "end", "gene")
colnames(wgs_regions) <- c("chr", "start", "end", "gene")
```

### 2. Collecting Per-Sample Coverage

The script iterates over each `.regions.bed` file, reading column 5 (average depth) and storing it in a named list.

Each list element is named after the sample ID, which is derived from the file name by:

1.  Calling `basename()` to strip the directory path, leaving e.g., `"sample_ID.regions.bed"`;
2.  Calling `sub("\\..*$", "", ...)` to remove the file extension, leaving just the sample ID.

``` r
wes_sample_data_list <- list()
wgs_sample_data_list <- list()

for (file in wes_bed_files) {
  df_wes <- read.table(file, header = FALSE)
  wes_sample_name <- sub("\\..*$", "", basename(file))
  wes_sample_data_list[[wes_sample_name]] <- df_wes[, 5]
}

for (file in wgs_bed_files) {
  df_wgs <- read.table(file, header = FALSE)
  wgs_sample_name <- sub("\\..*$", "", basename(file))
  wgs_sample_data_list[[wgs_sample_name]] <- df_wgs[, 5]
}
```

The list is then coerced into a data frame via `as.data.frame()`, where each column corresponds to a sample.

``` r
wes_samples_df <- as.data.frame(wes_sample_data_list, check.names = FALSE)
wgs_samples_df <- as.data.frame(wgs_sample_data_list, check.names = FALSE)
```

### 3. Computing Average Coverage per Region

A numeric vector of per-region mean coverage values is computed using `rowMeans()` across all samples, rounded to two decimal places.

``` r
wes_average <- round(rowMeans(wes_samples_df, na.rm = TRUE), digits = 2)
wgs_average <- round(rowMeans(wgs_samples_df, na.rm = TRUE), digits = 2)
```

This vector is then combined (via `cbind()`) with the region information and the per-sample data frame to form the full coverage data frame for each cohort.

``` r
wes_coverage_data <- cbind(wes_regions, average = wes_average, wes_samples_df)
wgs <- cbind(wgs_regions, average = wgs_average, wgs_samples_df)
```

### 4. Filtering WES Regions by Pharmacogenetic Variants

WGS data are ready at this point. WES data undergo additional filtering steps.

Most notably, for each region (row) in `wes_coverage_data`, a `sapply()` call:

1.  Identifies which variant positions fall within a given region's start-end range;
2.  Collapses the matching star allele names into a single comma-separated string (regions harboring no variant of interest return an empty string, `""`);
3.  Stores star allele names in a character vector.

``` r
wes_var <- sapply(1:nrow(wes_coverage_data), function(row) paste(variant_names[which(variant_pos >= wes_coverage_data[row, 2] & 
                                                                                       variant_pos <= wes_coverage_data[row, 3])],
                                                                 collapse = ", "))
```

After adding a `star_allele` column, rows with an empty `star_allele` string are filtered out, retaining only exonic regions harboring one or more variants of interest.

``` r
wes <- wes_coverage_data_tofilter[wes_coverage_data_tofilter$star_allele != "", ]
```

## Output Files

The script produces two CSV files:

| File | Description |
|--------------------------|----------------------------------------------|
| WES output | Filtered coverage data containing only exonic regions that harbor pharmacogenetic variants. Includes a `star_allele` column listing the variant(s) in each region. |
| WGS output | Coverage data for all genomic regions. |

Both files share the following structure:

-   Column 1: chromosomal location (`chr`);
-   Columns 2-3: genomic coordinates (`start`, `end`);
-   Column 4: gene name (`gene`);
-   Column 5: mean coverage across all samples (`average`);
-   For WES only, column 6: pharmacogenetic variant(s) in the region (`star_allele`);
-   Remaining columns: per-sample average depth values, each named after the sample ID.

These output files serve as direct inputs for `coverage_analysis.R`.
