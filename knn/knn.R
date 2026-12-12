# install.packages("caret")
# install.packages("ggplot2")

library(caret)
library(ggplot2)

# input file path (replace this path with the real one)
knn_input_file_path <- "path/to/knn_input_file.txt"

# output: KNN plot (replace this path with the real one)
knn_plot_path <- "path/to/knn_plot.png"

# output: predicted superpopulation for each individual from the cohort (replace this path with the real one)
cohort_predictions_path <- "path/to/cohort_predictions.csv"


knn_input <- read.delim(knn_input_file_path, check.names = FALSE)

# store the cohort code to subsequently split the data set
cohort_code <- unique(knn_input[, 1])[unique(knn_input[, 1]) != "1KG"]

cohort <- knn_input[knn_input[, 1] == cohort_code, c(3:12, 16)]
kg <- knn_input[knn_input[, 1] != cohort_code, c(3:12, 16)]

kg[, 11] <- factor(kg[, 11])

set.seed(123)

# create a series of training/test partitions to subsequently split "kg" into a training set and a test set
train_index <- createDataPartition(kg[, 11], times = 1, p = 0.8, list = FALSE)

training_set <- kg[train_index, ]
test_set <- kg[-train_index, ]

# separate features (i.e., PCs) and labels both for the training and test set, and extract cohort individuals' features
training_features <- training_set[, -11]
training_labels <- training_set[, 11]
test_features <- test_set[, -11]
test_labels <- test_set[, 11]
cohort_features <- cohort[, -11]

# find the optimal value of k
training_control <- trainControl(method = "cv", number = 10)

# train the KNN model
knn_cv <- train(x = training_features, y = training_labels, method = "knn", 
                 trControl = training_control, tuneGrid = expand.grid(k = seq(1, 25, by = 2)))

# perform predictions on the test set to evaluate the performance of the model
knn_cv_test_predictions <- predict(knn_cv, newdata = test_features)

# create a confusion matrix object
cm_knn_cv <- confusionMatrix(knn_cv_test_predictions, test_labels)

set.seed(123)

# train a KNN model using all 1KGP data and the value of k providing the highest accuracy
knn_best <- train(x = kg[, 1:10], y = kg[, 11], method = "knn", 
                trControl = training_control, tuneGrid = expand.grid(k = knn_cv$bestTune$k))

# predict experimental individuals' labels i.e., superpopulations
cohort_labels <- predict(knn_best, newdata = cohort_features)

# keep only the ID of each sample and the respective predicted superpopulation
cohort_predictions <- data.frame(Sample = knn_input[knn_input[, 1] == cohort_code, 2], Superpopulation.code = cohort_labels)

# merge cohort features with the predicted superpopulations
results <- data.frame(cohort_features, cohort_labels)

# rename the 11th column
names(results)[11] <- "Superpopulation.code"
# this assumes columns 1-10 are named "PC1", "PC2", "PC3", etc. (as they should be in the original input file)

# merge cohort and 1KGP data for plotting purposes
results_1kgp <- rbind(results, kg)

# plot results
knn_plot <- ggplot() +
  geom_point(data = results_1kgp[(length(which(knn_input[, 1] == cohort_code)) + 1):nrow(results_1kgp), ], 
             aes(PC1, PC2, color = Superpopulation.code, shape = "1KG"), 
             alpha = 0.5, size = 1.5, stroke = 0) +
  geom_point(data = results_1kgp[1:length(which(knn_input[, 1] == cohort_code)), ], 
             aes(PC1, PC2, color = Superpopulation.code, shape = "COHORT"), 
             alpha = 1, size = 2, fill = "black", stroke = 0.5) +
  theme_minimal() +
  labs(title = "Population Assignment of Individuals by K-Nearest Neighbors", x = "PC1", y = "PC2") +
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

write.csv(cohort_predictions, file = cohort_predictions_path, row.names = FALSE)

ggsave(filename = knn_plot_path, plot = knn_plot, width = 7, height = 5, units = "in", dpi = 300)
