#!/usr/bin/env Rscript
# Install CRAN & Bioconductor packages required for downstream scRNA-seq analysis

options(repos = c(CRAN = "https://cloud.r-project.org"))

cran_pkgs <- c("Seurat", "patchwork", "BiocManager")
for (pkg in cran_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message("Installing CRAN package: ", pkg)
    install.packages(pkg)
  } else {
    message("Already installed: ", pkg)
  }
}

bioc_pkgs <- c("clusterProfiler", "org.At.tair.db", "slingshot", "SingleCellExperiment", "DelayedMatrixStats", "enrichplot")
for (pkg in bioc_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message("Installing Bioconductor package: ", pkg)
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  } else {
    message("Already installed: ", pkg)
  }
}

message("Package check:")
print(sapply(c(cran_pkgs, bioc_pkgs), requireNamespace, quietly = TRUE))
