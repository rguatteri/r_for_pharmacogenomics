# knn.R

## Introduction

This script uses K-Nearest Neighbors (KNN) with cross-validation to predict which [1000 Genomes Project (1KGP)](https://www.internationalgenome.org/) superpopulation each individual from an experimental cohort belongs to.

These individuals were previously stratified via Principal Component Analysis (PCA) against the five 1KGP reference superpopulations: African (AFR), American (AMR), East Asian (EAS), European (EUR), and South Asian (SAS).

In light of this, KNN is useful to better assign individuals clustering between two reference populations.

This script relies on the [`caret`](https://topepo.github.io/caret/index.html) ("Classification And REgression Training") package for model training and cross-validation.

For a simplified version that uses the [`class`](https://cran.r-project.org/package=class) package instead, see [`knn_easy.R`](knn_easy.R).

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
|-------------------------|----------------------|-------------------------|
| [caret](https://topepo.github.io/caret/index.html) | CRAN | `trainControl()` and `train()` for cross-validated KNN model training; `createDataPartition()` for stratified data splitting; `confusionMatrix()` for performance evaluation |
| [ggplot2](https://ggplot2.tidyverse.org/) | CRAN | Plotting KNN population assignment results |

### Installation

``` r
install.packages("caret")
install.packages("ggplot2")
```

## Usage

Open the script and set the file paths at the top.

``` r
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

Additionally, the superpopulation code column of the 1KGP subset (`kg`) — the target variable — is then converted to a factor.

```r
kg[, 11] <- factor(kg[, 11])
```

> **Why convert `kg[, 11]` to factor?** `caret::train()` uses the variable's class to determine whether to perform classification or regression. Generally speaking, converting the target variable to a factor is a best practice: it provides control on class levels by explicitly defining which categories exist, prevents misinterpretation by ensuring R treats the variable as categorical (not continuous), and ensures that confusion matrices and classification metrics work correctly.

Next, the 1KGP subset is split into a training set (80%) and a test set (20%) using `caret::createDataPartition()`, which performs **stratified** splitting (i.e., preserving the proportion of each superpopulation class).

``` r
set.seed(123)

# create a series of training/test partitions to subsequently split "kg" into a training set and a test set
train_index <- createDataPartition(kg[, 11], times = 1, p = 0.8, list = FALSE)

training_set <- kg[train_index, ]
test_set <- kg[-train_index, ]
```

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

Data should generally be scaled before performing KNN, as the algorithm relies on distance metrics (e.g., Euclidean distance) sensitive to feature magnitudes. However, **scaling PCA-generated data is redundant** (although not harmful), as PCA outputs are already standardized. From experimental evidence, scaled and unscaled data yield nearly identical results.

**If scaling is needed**, training and test features can be scaled using `caret::preProcess()`. This function creates a pre-processing object - named e.g., `preproc_values` - via `preProcess(training_features, method = c("center", "scale"))`, which - for each variable - subtracts the mean of all variables and subseqently divides by the standard deviation of the variable itself.

The pre-processing object - along with the centering and scaling it was applied to - is then applied to training, test, and cohort features via e.g., `predict(preproc_values, training_features)`.

> **Implementation note** `preProcess()` should only be applied to training features, so that the same centering and scaling parameters are used for all subsets.

### 3. Cross-Validated Hyperparameter Tuning

The optimal value of *k* is determined via 10-fold cross-validation using `trainControl()`.

``` r
# find the optimal value of k
training_control <- trainControl(method = "cv", number = 10)
```

> **What is cross-validation?** Cross-validation involves dividing the data set into *f* parts (folds), training the model on some of them, and testing it on the remaining ones. The process is repeated for each fold, and the value of *k* providing the highest average accuracy is selected.

> An **alternative resampling method** is **bootstrap resampling** (`"boot"`), which involves randomly generating multiple samples with replacement from the original dataset.

`train()` is then called to train the KNN model across a grid of odd *k* values (1, 3, 5, ..., 25).

``` r
# train the KNN model
knn_cv <- train(x = training_features, y = training_labels, method = "knn", 
                 trControl = training_control, tuneGrid = expand.grid(k = seq(1, 25, by = 2)))
```

Key arguments:

-   `x` and `y` specify the independent (predictor) and dependent (response) variables, respectively; alternatively, a formula interface can be used e.g., `var_1 ~ var_2 + var_3` - where `~` separates dependent (`var_1`) and independent (`var_2 + var_3`) variables - or `var_1 ~ .` - where `.` represents all other variables in the dataset;
-   `method` specifies the model type (all possible values can be listed via `names(getModelInfo())`);
-   `trControl` specifies the type of cross-validation to use during training;
-   `tuneGrid` specifies the values of the tuning parameter *k* to try during training; since `tuneGrid` requires a data frame, `expand.grid()` is used to create one from the supplied vector.

> **Note** If `preProcess()` was not used earlier, one might also add the argument `preProcess = c("center", "scale")` to `train()`.

The optimal *k* can be retrieved via `knn_cv$bestTune$k`. To visualize how accuracy varies with *k*, use `plot(knn_cv)`.

### 4. Model Evaluation

Predictions are performed on the test set using the cross-validated model, and a confusion matrix is built to assess performance.

``` r
# perform predictions on the test set to evaluate the performance of the model
knn_cv_test_predictions <- predict(knn_cv, newdata = test_features)

# create a confusion matrix object
cm_knn_cv <- confusionMatrix(knn_cv_test_predictions, test_labels)
```

The confusion matrix object provides:

-   `cm_knn_cv$table`: the confusion matrix itself;
-   `cm_knn_cv$overall`: overall statistics (e.g., accuracy);
-   `cm_knn_cv$byClass`: statistics by class.

### 5. Final Model Retraining

A second KNN model (`knn_best`) is trained using **all** 1KGP data and the optimal *k* from the cross-validation step.

``` r
set.seed(123)

knn_best <- train(x = kg[, 1:10], y = kg[, 11], method = "knn", 
                trControl = training_control, tuneGrid = expand.grid(k = knn_cv$bestTune$k))
```

> **Why retrain on the full dataset?** `knn_cv` is trained on 80% of 1KGP data and its purposes are model evaluation and hyperparameter tuning. In contrast, `knn_best` is trained on 100% of 1KGP data using the optimal value of **k**, leading to more robust predictions. The literature consistently recommends retraining on the full dataset after cross-validation identifies optimal hyperparameters.

> **N.B.** Beware that the `tuneLength` argument of `caret::train()` does **not** specify which value of *k* to use. It controls how many values to generate in the automatic grid: using `tuneLength = 3` would make `caret::train()` search its own arbitrary grid of 3 values, none of which are guaranteed to be the optimal one found via `knn_cv$bestTune$k`.

### 6. A Note on Performance Evaluation after Retraining

Once `knn_best` is trained, there is no need for an independent evaluation of its performance.

Indeed, `cm_knn_cv` already provides a generalization estimate using a genuinely held-out test set (which `knn_cv` never trained on). Since the test set is a subset of `kg` — and `knn_best` was retrained on the entire `kg` data set — using `kg`'s labels to evaluate `knn_best` would be an **in-sample evaluation**: no held-out `kg` data are left to independently evaluate `knn_best` against.

Building a confusion matrix for `knn_best` by predicting on `kg[, 11]` (the exact same data `knn_best` was trained on) would produce a near-perfect, trivially inflated, unrealistically high accuracy value, uninformative of real generalization performance.

This is the inherent trade-off of retraining on the full dataset after cross-validation (in spite of being standard practice).

> **Bottom line:** `knn_cv` performance metrics are the legitimate generalization estimate, and since `knn_best` uses the same algorithm and the same optimal *k* as `knn_cv`, `cm_knn_cv`'s accuracy is accepted as the definitive performance benchmark for `knn_best`'s real-world performance.

### 7. Prediction and Visualization

The final model is used to predict superpopulations for the experimental cohort.

``` r
# predict experimental individuals' labels i.e., superpopulations
cohort_labels <- predict(knn_best, newdata = cohort_features)
```

Results are merged with 1KGP data and plotted using `ggplot2`, with PC1 on the x-axis and PC2 on the y-axis. 1KGP individuals are displayed as filled circles, while cohort individuals are displayed as open diamond shapes. Both are colored by predicted superpopulation.

## Output Files

| File | Description |
|-------------------------|-----------------------------------------------|
| `cohort_predictions.csv` | CSV file listing each cohort individual's ID and predicted superpopulation code |
| `knn_plot.png` | Scatter plot (PC1 vs PC2) of cohort and 1KGP individuals colored by superpopulation assignment |

### `cohort_predictions.csv` Structure

| Column | Description |
|----------------------------|--------------------------------------------|
| `Sample` | Individual ID |
| `Superpopulation.code` | Predicted superpopulation (`EUR`, `EAS`, `AMR`, `SAS`, or `AFR`) |
