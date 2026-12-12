# install.packages("BiocManager")
# BiocManager::install("ComplexHeatmap")
# install.packages("circlize")

library(ComplexHeatmap)
library(circlize)

# input file paths (replace these paths with the real ones)
wes_input_file <- "path/to/wes_input_file.csv"
wgs_input_file <- "path/to/wgs_input_file.csv"
# skip this step if you just prepared input files via coverage_analysis_preprocessing.R

# quality thresholds for WES and WGS
wes_threshold <- 30
wgs_threshold <- 20

# output: heatmaps (replace these paths with the real ones)
hm_wes_sorted_name_path <- "path/to/wes_heatmap_sorted_name.png"
hm_wgs_sorted_name_path <- "path/to/wgs_heatmap_sorted_name.png"
hm_wes_sorted_pos_path <- "path/to/wes_heatmap_sorted_pos.png"
hm_wgs_sorted_pos_path <- "path/to/wgs_heatmap_sorted_pos.png"

# output: files (replace these paths with the real ones)
wes_failed_num_path <- "path/to/wes_failed_num.csv"
wgs_failed_num_path <- "path/to/wgs_failed_num.csv"
wes_failed_num_nonzero_path <- "path/to/wes_failed_num_nonzero.csv"
wgs_failed_num_nonzero_path <- "path/to/wgs_failed_num_nonzero.csv"


wes <- read.csv(wes_input_file)
wgs <- read.csv(wgs_input_file)
# skip this step if you just prepared input files via coverage_analysis_preprocessing.R

wes_info <- wes[, 1:6]
wes_samples <- as.matrix(wes[, 7:ncol(wes)])
wgs_info <- wgs[, 1:5]
wgs_samples <- as.matrix(wgs[, 6:ncol(wgs)])

# set up custom color palettes
wes_palette <- colorRamp2(
  c(0, 20, 30, 40, 49.9999, 50, 119.9999, 120, 200, 300), 
  c("black", "darkred", "darkorange", "orange", "yellow", "lightyellow", "lightyellow", "lightgreen", "green", "darkgreen")
)

wgs_palette <- colorRamp2(
  c(0, 10, 15, 20, 25, 30, 49.9999, 50, 75, 100), 
  c("black", "darkred", "red", "darkorange", "orange", "lightyellow", "lightyellow", "lightgreen", "green", "darkgreen")
)

# store row labels in a character vector
wes_labels <- wes[, 6]
wgs_labels <- wgs[, 4]

# sort labels based on chromosomal location and starting position

wes_chr_num <- as.numeric(sub("chr", "", wes[, 1]))
wgs_chr_num <- as.numeric(sub("chr", "", wgs[, 1]))

wes_labels_sorted_pos_indices <- order(wes_chr_num, wes[, 2])
wgs_labels_sorted_pos_indices <- order(wgs_chr_num, wgs[, 2])

wes_labels_sorted_pos <- wes_labels[wes_labels_sorted_pos_indices]
wgs_labels_sorted_pos <- wgs_labels[wgs_labels_sorted_pos_indices]

# split heatmaps by exonic and genomic regions, respectively
wes_split <- wes[, 2]
wgs_split <- wgs[, 2]

# sort split; factor() with levels = unique() ensures that split regions are sorted based on the sorted labels...
# ... instead of ComplexHeatmap's default alphabetical sorting of the split variable itself
wes_split_sorted_pos <- factor(wes_split[wes_labels_sorted_pos_indices], 
                           levels = unique(wes_split[wes_labels_sorted_pos_indices]))
wgs_split_sorted_pos <- factor(wgs_split[wgs_labels_sorted_pos_indices], 
                           levels = unique(wgs_split[wgs_labels_sorted_pos_indices]))

# create heatmaps
hm_wes_sorted_name <- Heatmap(wes_samples, col = wes_palette, name = "Coverage", border = "black", row_title = NULL,
                  column_title = "individuals", column_title_side = "bottom",
                  cluster_rows = FALSE, cluster_columns = FALSE,
                  row_labels = wes_labels, show_row_names = TRUE, row_names_gp = gpar(fontsize = 7),
                  show_column_names = FALSE, row_split = wes_labels, gap = unit(1, "mm"))

hm_wgs_sorted_name <- Heatmap(wgs_samples, col = wgs_palette, name = "Coverage", border = "black", row_title = NULL,
                  column_title = "individuals", column_title_side = "bottom",
                  cluster_rows = FALSE, cluster_columns = FALSE,
                  row_labels = wgs_labels, show_row_names = TRUE, row_names_gp = gpar(fontsize = 7),
                  show_column_names = FALSE, row_split = wgs_labels, gap = unit(1, "mm"))

hm_wes_sorted_pos <- Heatmap(wes_samples, col = wes_palette, name = "Coverage", border = "black", row_title = NULL,
                              column_title = "individuals", column_title_side = "bottom",
                              cluster_rows = FALSE, cluster_columns = FALSE,
                              row_labels = wes_labels_sorted_pos, show_row_names = TRUE, row_names_gp = gpar(fontsize = 7),
                              show_column_names = FALSE, row_split = wes_split_sorted_pos, gap = unit(1, "mm"))

hm_wgs_sorted_pos <- Heatmap(wgs_samples, col = wgs_palette, name = "Coverage", border = "black", row_title = NULL,
                              column_title = "individuals", column_title_side = "bottom",
                              cluster_rows = FALSE, cluster_columns = FALSE,
                              row_labels = wgs_labels_sorted_pos, show_row_names = TRUE, row_names_gp = gpar(fontsize = 7),
                              show_column_names = FALSE, row_split = wgs_split_sorted_pos, gap = unit(1, "mm"))


# determine how many samples fail to meet the required quality threshold for a given region (30X for WES, 20X for WGS)
wes_failed_num <- apply(wes_samples, 1, function(row) sum(row < wes_threshold))
wgs_failed_num <- apply(wgs_samples, 1, function(row) sum(row < wgs_threshold))

wes_failed_num_df <- data.frame(wes_info, wes_failed_num)
wgs_failed_num_df <- data.frame(wgs_info, wgs_failed_num)

# set up names for the columns storing the number of samples that fail to meet the required quality threshold
wes_threshold_colname <- paste0("N < ", wes_threshold, "X")
wgs_threshold_colname <- paste0("N < ", wgs_threshold, "X")

colnames(wes_failed_num_df) <- c("CHROM", "START", "END", "GENE", "AVG COV", "STAR ALLELE", wes_threshold_colname)
colnames(wgs_failed_num_df) <- c("CHROM", "START", "END", "GENE", "AVG COV", wgs_threshold_colname)

# keep only regions (rows) for which one or more samples fail to meet the required quality threshold
wes_failed_num_nonzero <- wes_failed_num_df[wes_failed_num_df[, 7] != 0, ]
wgs_failed_num_nonzero <- wgs_failed_num_df[wgs_failed_num_df[, 6] != 0, ]

png(filename = hm_wes_sorted_name_path, width = 2400, height = 1800, res = 300)
draw(hm_wes_sorted_name, column_title = "WES PGx-Relevant Regions Coverage", column_title_gp = grid::gpar(fontsize=16))
dev.off()
png(filename = hm_wgs_sorted_name_path, width = 2400, height = 1800, res = 300)
draw(hm_wgs_sorted_name, column_title = "WGS Coverage", column_title_gp = grid::gpar(fontsize=16))
dev.off()
png(filename = hm_wes_sorted_pos_path, width = 2400, height = 1800, res = 300)
draw(hm_wes_sorted_pos, column_title = "WES PGx-Relevant Regions Coverage", column_title_gp = grid::gpar(fontsize=16))
dev.off()
png(filename = hm_wgs_sorted_pos_path, width = 2400, height = 1800, res = 300)
draw(hm_wgs_sorted_pos, column_title = "WGS Coverage", column_title_gp = grid::gpar(fontsize=16))
dev.off()

write.csv(wes_failed_num_df, wes_failed_num_path, row.names = FALSE)
write.csv(wgs_failed_num_df, wgs_failed_num_path, row.names = FALSE)
write.csv(wes_failed_num_nonzero, wes_failed_num_nonzero_path, row.names = FALSE)
write.csv(wgs_failed_num_nonzero, wgs_failed_num_nonzero_path, row.names = FALSE)
