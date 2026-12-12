# kmeans.R

## Introduction

This script tried using K-means clustering to predict which [1000 Genomes Project (1KGP)](https://www.internationalgenome.org/) superpopulation each individual from an experimental cohort belongs to.

These individuals were previously stratified via Principal Component Analysis (PCA) against the five 1KGP reference superpopulations: African (AFR), American (AMR), East Asian (EAS), European (EUR), and South Asian (SAS).

> **Important** K-means clustering ultimately turned out **not** to be the most appropriate method for population stratification purposes. K-means assigned the correct superpopulation to roughly 80.7% of 1KGP individuals, while K-Nearest Neighbors (KNN) achieved accuracy above 99%. Examples of KNN usage for population assignment are provided in [`knn.R`](knn.R) (leveraging the [`caret`](https://topepo.github.io/caret/index.html) package) and [`knn_easy.R`](knn_easy.R) (leveraging the [`class`](https://cran.r-project.org/package=class) package).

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
| [ggplot2](https://ggplot2.tidyverse.org/) | CRAN | Plotting K-means clustering results |

### Installation

```r
install.packages("ggplot2")
```

> **Note** The `kmeans()` function used for clustering is part of base R (the `stats` package), requiring no additional installation.

## Usage

Open the script and set the file paths at the top.

```r
# input file path (replace this path with the real one)
kmeans_input_file_path <- "path/to/kmeans_input_file_path.txt"

# output: K-means clustering plot (replace this path with the real one)
kmeans_plot_path <- "path/to/kmeans_plot.png"
```

## Processing Steps

### 1. Data Preparation

The script reads the input file and retains only the PCA columns (columns 3–12), as `kmeans()` works on numeric data only.

```r
kmeans_data <- kmeans_input[, 3:12]
```

The cohort code is also stored separately to subsequently split the data set for plotting purposes.

```r
cohort_code <- unique(kmeans_input[, 1])[unique(kmeans_input[, 1]) != "1KG"]
```

### 2. K-Means Clustering

K-means clustering is performed using `kmeans()`.

```r
set.seed(123)

# perform K-means clustering
km <- kmeans(kmeans_data, centers = 5, nstart = 100)
```

Key arguments:

- `centers` determines the number of *k* clusters — here set to five, equal to the number of reference superpopulations;
- `nstart` determines the number of random initializations.

> **Technical note** Since the K-means algorithm is sensitive to random starting assignments, a high `nstart` value ensures the algorithm tries many different initial configurations and selects the best result (i.e., the one with the lowest within-cluster variation).

### 3. Cluster-to-Superpopulation Mapping

K-means assigns each individual a numeric cluster ID (1, 2, 3, 4, or 5), which has no inherent meaning.

To map each cluster to a superpopulation label, a **majority vote** is performed within 1KGP individuals.

For each cluster, the script looks at which real superpopulation label is most common among 1KGP individuals assigned to that cluster, and assigns that label to the whole cluster.

```r
cluster_label_map <- tapply(
  kmeans_input[(length(which(kmeans_input[, 1] == cohort_code)) + 1):nrow(kmeans_data_plot), 16],
  km$cluster[(length(which(kmeans_input[, 1] == cohort_code)) + 1):nrow(kmeans_data_plot)],
  function(x) names(sort(table(x), decreasing = TRUE))[1]
)
```

This step converts cluster IDs from continuous values (1, 2, 3, 4, 5) into discrete superpopulation codes (AFR, AMR, EAS, EUR, SAS). This is especially needed for visualization purposes, which require discrete values (AFR, AMR, EAS, EUR, SAS), not continuous (1, 2, 3, 4, 5).

### 4. Visualization

Results are plotted using `ggplot2`, with PC1 on the x-axis and PC2 on the y-axis. 1KGP individuals are displayed as filled circles, while cohort individuals are displayed as open diamond shapes. Both are colored by the superpopulation assigned via majority vote.

### 5. Accuracy Assessment

The script compares predicted (K-means-assigned) and real superpopulation labels for 1KGP individuals to assess accuracy.

```r
# store real and predicted 1KGP individuals' respective populations as character vectors
kg_labels_real <- kmeans_input[(length(which(kmeans_input[, 1] == cohort_code)) + 1):nrow(kmeans_input), 16]
kg_labels_predicted <- kmeans_data_plot$Superpopulation.code[(length(which(kmeans_input[, 1] == cohort_code)) + 1):nrow(kmeans_input)]

# check whether real 1KGP individuals' respective populations match predicted's, and store results in a logical vector
check <- (kg_labels_real == kg_labels_predicted)

# build a contingency to quickly visualize results
table(check)
```

> **Result** K-means clustering assigned the correct superpopulation to 2055 out of 2547 1KGP individuals — roughly 80.7% accuracy. In contrast, KNN achieved accuracy above 99%, confirming that K-means clustering is **not** the most appropriate method for population assignment.

## Output Files

| File | Description |
|------|-------------|
| `kmeans_plot.png` | Scatter plot (PC1 vs PC2) of cohort and 1KGP individuals colored by K-means-assigned superpopulation |

> **Note** Unlike the KNN scripts ([`knn.R`](knn.R) and [`knn_easy.R`](knn_easy.R)), this script does not produce a CSV file with per-individual predictions, as K-means proved unsuitable for population assignment.
