# knn_easy.R

## Introduction

This script uses K-Nearest Neighbors (KNN) to predict which [1000 Genomes Project (1KGP)](https://www.internationalgenome.org/) superpopulation each individual from an experimental cohort belongs to.

These individuals were previously stratified via Principal Component Analysis (PCA) against the five 1KGP reference superpopulations: African (AFR), American (AMR), East Asian (EAS), European (EUR), and South Asian (SAS).

In light of this, KNN is useful to better assign individuals clustering between two reference populations.

This script is a **simplified version** of [`knn.R`](knn.R): it relies on the [`class`](https://cran.r-project.org/package=class) package for KNN implementation instead of [`caret`](https://topepo.github.io/caret/index.html). The main differences are:

- `class::knn()` is used directly for training and prediction, while `knn.R` uses `caret::train()` with built-in cross-validation;
- Data splitting is performed via `sample()` (purely random), while `knn.R` uses `caret::createDataPartition()` (stratified);
- Hyperparameter tuning is performed via a manual loop over *k* values, while `knn.R` relies on `caret::train()`'s `tuneGrid` argument;
- There is no model retraining step on the full dataset (unlike `knn.R`, which trains a second model `knn_best` on all 1KGP data).

## Input File Format

The input is a **tab-separated file** (`.txt`) storing information related both to the experimental cohort and 1KGP individuals and structured as follows:

- Each row stores information related to a single individual;
- Ideally, all rows (individuals) related to the experimental cohort should be located at the top of the input file; however, this is not a strict requirement for this script to work;
- Column 1 lists the code of the cohort each individual belongs to (for 1KGP individuals, the code is `"1KG"`);
- Column 2 lists the individual ID;
- Columns 3 to 12 list PCA results (PC1–PC10);
- Column 13 lists the population each individual belongs to (for experimental individuals, it can be set equal to the cohort code in column 1; for 1KGP individuals, it's `"???"`);
- Column 14 lists the population code (`"NA"` for experimental individuals);
- Column 15 lists the population name (`"NA"` for experimental individuals);
- Column 16 lists the superpopulation code (for experimental individuals, it can be set equal to the cohort code in column 1; for 1KGP individuals, it's either `"EUR"`, `"EAS"`, `"AMR"`, `"SAS"`, or `"AFR"`).

### Example Input File Format

```
COHORT  ID          PC1     PC2     PC3     PC4     PC5     PC6     PC7     PC8     PC9     PC10    POP     POP_CODE    POP_NAME    SUPERPOP
COH     Sample_001  0.012   0.004   0.001   0.003   0.002   0.001   0.000   0.001   0.000   0.001   COH     NA          NA          COH
1KG     HG00096     0.010   0.003   0.001   0.002   0.001   0.001   0.000   0.001   0.000   0.001   ???     GBR         British     EUR
```

## Dependencies

| Package | Source | Purpose |
|---------|--------|---------|
| [class](https://cran.r-project.org/package=class) | CRAN | `knn()` for K-Nearest Neighbors classification |
| [ggplot2](https://ggplot2.tidyverse.org/) | CRAN | Plotting KNN population assignment results |

### Installation

```r
install.packages("class")
install.packages("ggplot2")
```

## Usage

Open the script and set the file paths at the top.

```r
# input file path (replace this path with the real one)
knn_input_file_path <- "path/to/knn_input_file.txt"

# output: KNN plot (replace this path with the real one)
knn_plot_path <- "path/to/knn_plot.png"

# output: predicted superpopulation for each individual from the cohort (replace this path with the real one)
cohort_predictions_path <- "path/to/cohort_predictions.csv"
```

## Processing Steps

### 1. Data Splitting

The script reads the input file, extracts the cohort code, and splits the data set into experimental cohort individuals and 1KGP individuals.

For both subsets, only the PCA columns (columns 3–12) and the superpopulation code column (column 16) are retained.

```r
cohort_code <- unique(knn_input[, 1])[unique(knn_input[, 1]) != "1KG"]

cohort <- knn_input[knn_input[, 1] == cohort_code, c(3:12, 16)]
kg <- knn_input[knn_input[, 1] != cohort_code, c(3:12, 16)]
```

Additionally, the superpopulation code column of the 1KGP subset (`kg`) — the target variable — is converted to a factor.

```r
kg[, 11] <- factor(kg[, 11])
```

> **Why convert `kg[, 11]` to factor?** Generally speaking, converting the target variable to a factor is a best practice: it provides control on class levels by explicitly defining which categories exist, prevents misinterpretation by ensuring R treats the variable as categorical (not continuous), and ensures that confusion matrices and classification metrics work correctly.

Next, the 1KGP subset is split into a training set (80%) and a test set (20%) using `sample()`, which creates a **purely random** index vector.

```r
# create a random index vector to subsequently split "kg" into a training set and a test set
train_index <- sample(nrow(kg), size = floor(0.8 * nrow(kg)))

training_set <- kg[train_index, ]
test_set <- kg[-train_index, ]
```

> **Alternative: stratified splitting** `caTools::sample.split()` - via `sample.split(kg[, 11], SplitRatio = 0.8)` - can be used for stratified splitting, which preserves the proportion of each class in the training and test sets. `caTools::sample.split()` returns a logical vector indicating which rows belong to the training set (`TRUE`) and which belong to the testing set (`FALSE`). While `caTools::sample.split()` adds a dependency (being the only function of this script requiring `caTools`), its split is stratified — in contrast to `sample()`'s purely random split.

> **N.B.** Individuals from the experimental cohort represent the **target set** (or prediction set), **not the test set**. The test set features individuals whose respective superpopulations are **known**, while the target set features individuals whose respective superpopulations are **unknown**.

Features (PCs) and labels are then separated for training, test, and cohort subsets.

``` r
# separate features (i.e., PCs) and labels both for the training and test set, and extract cohort individuals' features
training_features <- training_set[, -11]
training_labels <- training_set[, 11]
test_features <- test_set[, -11]
test_labels <- test_set[, 11]
cohort_features <- cohort[, -11]
```

### 2. A Note on Feature Scaling

Data should generally be scaled (e.g., using `scale()`) before performing KNN, since the algorithm relies on distance metrics (e.g., Euclidean distance) sensitive to feature magnitudes. However, **scaling PCA-generated data is redundant** (although not harmful), as PCA outputs are already standardized. From experimental evidence, scaled and unscaled data yield nearly identical results.

### 3. Hyperparameter Tuning

The script manually tests a grid of odd *k* values (1, 3, 5, ..., 25) to find the one maximizing accuracy.

For each *k*, a KNN model is trained via `class::knn()`, a confusion matrix is built via `table()`, and accuracy is computed as the sum of the diagonal (true positives + true negatives) divided by the total number of observations.

```r
k_values <- seq(1, 25, by = 2)

accuracy_values <- c()

for (value in k_values) {
  knn_k <- knn(train = training_features, test = test_features, cl = training_labels, k = value)
  cm_k <- table(Predicted = knn_k, Actual = test_labels)
  acc_k <- sum(diag(cm_k)) / sum(cm_k)
  accuracy_values <- c(accuracy_values, acc_k)
}

k_optimal <- data.frame(k = k_values, accuracy = accuracy_values)
```

### 4. Model Training and Evaluation

The KNN model is trained using the value of *k* that maximizes accuracy.

```r
# train the KNN model
test_pred <- knn(train = training_features, test = test_features,
                 cl = training_labels, k = k_optimal$k[which.max(k_optimal$accuracy)])
```

Key arguments:

- `train`: matrix or data frame of training set cases;
- `test`: matrix or data frame of test set cases;
- `cl`: factor of true class labels for the training data;
- `k`: number of neighbors considered.

The output is a factor of predicted class labels for the test data based on the KNN algorithm.

A confusion matrix is then built via `table()` to evaluate the model's performance.

```r
cm <- table(test_labels, test_pred)
```

Accuracy can be computed by summing the elements on the diagonal of the confusion matrix (`TP + TN`) and then dividing by the total length of the target column (test_labels) i.e., the total number of observations (`TP + TN + FP + FN`).

The accuracy value is then printed to the console.

```r
accuracy <- sum(diag(cm)) / sum(cm)

cat(sprintf("Accuracy: %.2f%%", accuracy * 100), "\n")
```

> **Note on `sprintf()`** `sprintf()` formats accuracy as a string with two decimal places (`%.2f`) and a percentage sign (`%%`). Specifically, the `%.2f` placeholder is used to represent a floating-point number, and the `%%` symbol is used to represent a percentage sign. Moreover, the accuracy value is multiplied by 100 to convert it to a percentage.

### 5. Prediction and Visualization

The model is used to predict superpopulations for the experimental cohort, using **all** 1KGP data as the training set.

```r
# predict experimental individuals' labels i.e., superpopulations
cohort_labels <- knn(train = kg[, -11], test = cohort_features,
                          cl = kg[, 11], k = k_optimal$k[which.max(k_optimal$accuracy)])
```

Results are merged with 1KGP data and plotted using `ggplot2`, with PC1 on the x-axis and PC2 on the y-axis. 1KGP individuals are displayed as filled circles, while cohort individuals are displayed as open diamond shapes. Both are colored by predicted superpopulation.

## Output Files

| File | Description |
|------|-------------|
| `cohort_predictions.csv` | CSV file listing each cohort individual's ID and predicted superpopulation code |
| `knn_plot.png` | Scatter plot (PC1 vs PC2) of cohort and 1KGP individuals colored by superpopulation assignment |

### `cohort_predictions.csv` Structure

| Column | Description |
|--------|-------------|
| `Sample` | Individual ID |
| `Superpopulation.code` | Predicted superpopulation (`EUR`, `EAS`, `AMR`, `SAS`, or `AFR`) |
