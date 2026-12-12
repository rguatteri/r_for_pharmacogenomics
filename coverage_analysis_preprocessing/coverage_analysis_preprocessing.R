# BED files from each cohort (replace these paths with the real ones)
wes_bed_files <- list.files("path/to/wes_bed/files_folder", pattern = "\\.bed$", full.names = TRUE)
wgs_bed_files <- list.files("path/to/wgs_bed/files_folder", pattern = "\\.bed$", full.names = TRUE)

# example input file paths
wes_example_file_path <- wes_bed_files[1]
wgs_example_file_path <- wgs_bed_files[1]

# file containing information on regions harboring pharmacogenetic variants of interest (replace this path with the real one)
pgx_regions_file_path <- "path/to/file_with_pgx_regions.csv"

# output file paths (replace these paths with the real ones)
wes_path <- "path/to/wes_coverage_data_filtered.csv"
wgs_path <- "path/to/wgs_coverage_data.csv"


wes_example_file <- read.table(wes_example_file_path, header = FALSE)
wgs_example_file <- read.table(wgs_example_file_path, header = FALSE)

wes_regions <- wes_example_file[, 1:4]
wgs_regions <- wgs_example_file[, 1:4]

colnames(wes_regions) <- c("chr", "start", "end", "gene")
colnames(wgs_regions) <- c("chr", "start", "end", "gene")


# create a data frame storing the fifth column of each file alongside the related sample ID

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

wes_samples_df <- as.data.frame(wes_sample_data_list, check.names = FALSE)
wgs_samples_df <- as.data.frame(wgs_sample_data_list, check.names = FALSE)

wes_average <- round(rowMeans(wes_samples_df, na.rm = TRUE), digits = 2)
wgs_average <- round(rowMeans(wgs_samples_df, na.rm = TRUE), digits = 2)

wes_coverage_data <- cbind(wes_regions, average = wes_average, wes_samples_df)
wgs <- cbind(wgs_regions, average = wgs_average, wgs_samples_df)


# wes_coverage_data processing to filter out regions that don't harbor any variant of interest

pgx_regions <- read.csv(pgx_regions_file_path)

variant_pos <- pgx_regions[, 2]

variant_names <- pgx_regions[, 6]

# match variants to regions by position and collapse names
wes_var <- sapply(1:nrow(wes_coverage_data), function(row) paste(variant_names[which(variant_pos >= wes_coverage_data[row, 2] & 
                                                                                       variant_pos <= wes_coverage_data[row, 3])],
                                                                 collapse = ", "))

wes_coverage_data_tofilter <- cbind(wes_coverage_data[, 1:5],
                                    star_allele = wes_var,
                                    wes_coverage_data[, 6:ncol(wes_coverage_data)])

# select only exonic regions harboring one or more variants of interest
wes <- wes_coverage_data_tofilter[wes_coverage_data_tofilter$star_allele != "", ]

write.csv(wes, wes_path, row.names = FALSE)
write.csv(wgs, wgs_path, row.names = FALSE)
