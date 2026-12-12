# install.packages("ggplot2")
library(ggplot2)

# input file path (replace this path with the real one)
kmeans_input_file_path <- "path/to/kmeans_input_file_path.txt"

# output: K-means clustering plot (replace this path with the real one)
kmeans_plot_path <- "path/to/kmeans_plot.png"


kmeans_input <- read.delim(kmeans_input_file_path, check.names = FALSE)

kmeans_data <- kmeans_input[, 3:12]

# store the cohort code to subsequently split the data set for plotting purposes
cohort_code <- unique(kmeans_input[, 1])[unique(kmeans_input[, 1]) != "1KG"]

set.seed(123)

# perform K-means clustering
km <- kmeans(kmeans_data, centers = 5, nstart = 100)

# create a new column in the "kmeans_data_plot" data frame called "cluster_id"...
# ... and assign it the factor values of the "km$cluster" object
kmeans_data_plot <- kmeans_data
kmeans_data_plot$cluster_id <- as.numeric(km$cluster)

# map each cluster ID to the respective superpopulation code using majority vote within 1KGP individuals
cluster_label_map <- tapply(
  kmeans_input[(length(which(kmeans_input[, 1] == cohort_code)) + 1):nrow(kmeans_data_plot), 16],
  km$cluster[(length(which(kmeans_input[, 1] == cohort_code)) + 1):nrow(kmeans_data_plot)],
  function(x) names(sort(table(x), decreasing = TRUE))[1]
)

# add a column - named "Superpopulation.code" - to kmeans_data_plot listing superpopulations' codes
kmeans_data_plot$Superpopulation.code <- cluster_label_map[as.character(km$cluster)]

# plot results
kmeans_plot <- ggplot() +
  geom_point(data = kmeans_data_plot[(length(which(kmeans_input[, 1] == cohort_code)) + 1):nrow(kmeans_data_plot), ], 
             aes(PC1, PC2, color = Superpopulation.code, shape = "1KG"), 
             alpha = 0.5, size = 1.5, stroke = 0) +
  geom_point(data = kmeans_data_plot[1:(length(which(kmeans_input[, 1] == cohort_code))), ], 
             aes(PC1, PC2, color = Superpopulation.code, shape = "COHORT"), 
             alpha = 1, size = 2, fill = "black", stroke = 0.5) +
  theme_minimal() +
  labs(title = "Population Assignment of Individuals by K-Means Clustering", x = "PC1", y = "PC2") +
  scale_color_discrete(name = "Population") +
  scale_shape_manual(
    name  = "Dataset",
    values = c("1KG" = 16, "COHORT" = 24),
    labels = c("1KG" = "1KG", "COHORT" = "COHORT"),
    drop = FALSE
  ) +
  theme(plot.background = element_rect(fill = "white")) +
  guides(
    color = guide_legend(override.aes = list(shape = 16, size = 3, alpha = 1, stroke = 0)),
    shape = guide_legend(override.aes = list(fill = "black", color = "black", size = 3, alpha = 1))
  )

ggsave(filename = kmeans_plot_path, plot = kmeans_plot, width = 7, height = 5, units = "in", dpi = 300)


# store real and predicted 1KGP individuals' respective populations as character vectors
kg_labels_real <- kmeans_input[(length(which(kmeans_input[, 1] == cohort_code)) + 1):nrow(kmeans_input), 16]
kg_labels_predicted <- kmeans_data_plot$Superpopulation.code[(length(which(kmeans_input[, 1] == cohort_code)) + 1):nrow(kmeans_input)]

# check whether real 1KGP individuals' respective populations match predicted's, and store results in a logical vector
check <- (kg_labels_real == kg_labels_predicted)

# build a contingency to quickly visualize results
table(check)
