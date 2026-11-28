# =============================================================================
# Tear Fluid Biomarkers for ALS: A Cross-Biofluid NULISA Study
# Demleitner et al. (2026)
#
# 00_packages.R: installs (if missing) and loads all packages.
# R version 4.4.2.
# Run the scripts in numerical order from the repository root (see README).
# =============================================================================

install_if_missing <- function(pkgs) {
  to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
  if (length(to_install)) install.packages(to_install)
}

cran_pkgs <- c("readr", "dplyr", "tidyr", "tibble", "purrr", "stringr", "forcats",
               "ggplot2", "ggpubr", "ggrepel", "ggbreak", "patchwork", "cowplot",
               "pheatmap", "gtsummary", "flextable", "car", "scales")
install_if_missing(cran_pkgs)

# Bioconductor
if (!requireNamespace("limma", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("limma")
}

# Only needed to re-create the UniProt files (code in 01_data_preparation.R, not run):
# install_if_missing(c("UniprotR", "Peptides"))

library(readr)
library(dplyr)
library(tidyr)
library(tibble)
library(purrr)
library(stringr)
library(forcats)
library(ggplot2)
library(ggpubr)      # stat_cor()
library(ggrepel)
library(ggbreak)     # y-axis break (Supplementary Figure 8, plasma)
library(patchwork)
library(cowplot)
library(pheatmap)
library(limma)
library(gtsummary)
library(flextable)
library(car)         # Anova(type = "III"); note: masks dplyr::recode()
