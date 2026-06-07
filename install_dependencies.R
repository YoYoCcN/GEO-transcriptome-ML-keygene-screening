# Install required R packages for the GEO machine-learning workflow

options(repos = c(CRAN = "https://cloud.r-project.org"))
options(timeout = 1000)

cran_pkgs <- c(
  "ggplot2", "dplyr", "tidyr", "stringr", "scales",
  "tibble", "forcats", "pheatmap", "glmnet",
  "randomForest", "e1071", "caret", "kernlab",
  "xgboost", "pROC", "MASS", "rpart", "nnet", "class"
)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

bioc_pkgs <- c(
  "limma", "AnnotationDbi", "org.Hs.eg.db"
)

optional_bioc_pkgs <- c(
  "GEOquery", "sva"
)

for (pkg in cran_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
  }
}

for (pkg in bioc_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

for (pkg in optional_bioc_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

message("Package check finished.")
