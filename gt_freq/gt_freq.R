# input file path (replace this path with the real one)
input_file_path <- "path/to/input/file.tsv"

# output file paths (replace these paths with the real ones)
gt_freq_discard_path <- "path/to/gt_freq_disc.csv"
gt_freq_distinct_path <- "path/to/gt_freq_distinct.csv"
gt_freq_merged_path <- "path/to/gt_freq_merged.csv"


input <- read.delim(input_file_path, check.names = FALSE)

info <- input[, 1:5]
genotypes <- input[, 6:ncol(input)]

# define a function to compute genotype counts and frequencies
genotype_count <- function(gt, gt_data) {
  num <- rowSums(gt_data == gt)
  freq <- num/ncol(gt_data)
  return(data.frame(COUNT = num, FREQ = freq))
}
# this avoids manually performing these operations for each genotype
# the "gt" argument takes the genotype (e.g., "0/0", "0/1", etc.)
# the "gt_data" argument takes genotype data (here stored in the "genotypes" data frame)

gt_list <- list(wt = "0/0", het = "0/1", hom = "1/1", missing = "./.", zero_dot = "0/.",
                zero_only = "0", het_bar = "0|1", hom_bar = "1|1", one_only = "1")

# compute counts and frequencies for all genotypes, and store them in a list
gts <- lapply(gt_list, genotype_count, gt_data = genotypes)
# this avoids calling genotype_count() multiple times and subsequently getting multiple data frames as results
# indeed lapply() returns a single list where each element holds the count+frequency data frame of a given genotype


# count values other than "0/0", "0/1", and "1/1" as to be discarded

# select data frames related to values other than "0/0", "0/1", and "1/1" as a subset of the "gts" list by name...
# ... and extract the "COUNT" column from each data frame
discarded <- lapply(gts[!(names(gts) %in% c("wt", "het", "hom"))], "[", "COUNT")

num_discarded <- rowSums(data.frame(discarded))

num_keep <- ncol(genotypes) - num_discarded

num_tot <- num_keep + num_discarded
# this is mainly meant to check whether everything is fine and equal to ncol(genotypes)
# a further check can be done using unique(num_tot)

gt_freq_discard <- data.frame(info, gts$wt, gts$het, gts$hom, num_keep, num_discarded, num_tot)

colnames(gt_freq_discard) <- c("CHROM", "POS", "ID", "REF", "ALT", "0/0", "WT FREQ", "0/1", "HET FREQ",
                            "1/1", "HOM FREQ","TOT", "Discarded", "TOT ALL")

write.csv(gt_freq_discard, gt_freq_discard_path, row.names = FALSE)


# keep values other than "0/0", "0/1", and "1/1" as separate genotypes

num_all <- rowSums(data.frame(lapply(gts, "[", "COUNT")))

gt_freq_distinct <- data.frame(info, gts$wt, gts$het, gts$hom, gts$missing, gts$zero_dot, gts$zero_only,
                               gts$het_bar, gts$hom_bar, gts$one_only, num_all)

colnames(gt_freq_distinct) <- c("CHROM", "POS", "ID", "REF", "ALT", "0/0", "WT FREQ", "0/1", "HET FREQ",
                                "1/1", "HOM FREQ", "./.", "./. FREQ", "0/.", "0/. FREQ", "0", "0 FREQ",
                                "0|1", "0|1 FREQ", "1|1", "1|1 FREQ", "1", "1 FREQ", "TOT")

write.csv(gt_freq_distinct, gt_freq_distinct_path, row.names = FALSE)


# count "./.", "0/.", and "0" as wild-types; "0|1" as heterozygotes; "1|1" and "1" homozygotes

# define each genotype as a character vector of names
all_wt <- c("wt", "missing", "zero_dot", "zero_only")
all_het <- c("het", "het_bar")
all_hom <- c("hom", "hom_bar", "one_only")

num_all_wt <- rowSums(data.frame(lapply(gts[all_wt], "[", "COUNT")))
num_all_het <- rowSums(data.frame(lapply(gts[all_het], "[", "COUNT")))
num_all_hom <- rowSums(data.frame(lapply(gts[all_hom], "[", "COUNT")))

freq_all_wt <- num_all_wt/ncol(genotypes)
freq_all_het <- num_all_het/ncol(genotypes)
freq_all_hom <- num_all_hom/ncol(genotypes)

num_all_tot <- rowSums(data.frame(num_all_wt, num_all_het, num_all_hom))

gt_freq_merged <- data.frame(info, num_all_wt, freq_all_wt, num_all_het,
                        freq_all_het, num_all_hom, freq_all_hom, num_all_tot)

colnames(gt_freq_merged) <- c("CHROM", "POS", "ID", "REF", "ALT", "0/0", "WT FREQ",
                              "0/1", "HET FREQ", "1/1", "HOM FREQ", "TOT")

write.csv(gt_freq_merged, gt_freq_merged_path, row.names = FALSE)
