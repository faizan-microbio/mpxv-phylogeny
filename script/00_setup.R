# ============================================================
# 00_setup.R — install packages for MPXV phylogeny project
# Takes 5-10 minutes.
# ============================================================

if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")

BiocManager::install(
  c("Biostrings", "ggtree", "treeio"),
  update = FALSE, ask = FALSE
)

install.packages(c("ape", "phangorn"))

library(Biostrings)
library(ape)
library(phangorn)
library(ggtree)
library(treeio)
library(tidyverse)

cat("\nAll packages loaded successfully.\n")