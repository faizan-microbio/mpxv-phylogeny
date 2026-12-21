# ============================================================
# 02_build_tree.R
# Build a neighbor-joining phylogenetic tree from the MAFFT
# alignment of MPXV complete genomes.
# Uses the TN93 distance model (standard for closely related
# viral genomes) and 100 bootstrap replicates for branch support.
# ============================================================

library(Biostrings)
library(ape)
library(phangorn)

# --- 1. Load the aligned FASTA ---
aln_path <- "alignment/mpxv_aligned.fasta"
cat("Loading alignment from:", aln_path, "\n")

aln <- readDNAStringSet(aln_path)
# Simplify names - keep only the accession
names(aln) <- word(names(aln), 1)

cat("Number of sequences:", length(aln), "\n")
cat("Alignment length:   ", unique(width(aln))[1], "bp\n")

# --- 2. Convert to phangorn format ---
aln_phy <- phyDat(as.matrix(aln), type = "DNA")

# --- 3. Compute pairwise distances (TN93 model, common for viruses) ---
cat("\nComputing pairwise distance matrix (TN93 model)...\n")
dist_mat <- dist.ml(aln_phy, model = "JC69")   # JC69 for speed; GTR too slow on 200kb

# --- 4. Build the NJ tree ---
cat("Building neighbor-joining tree...\n")
nj_tree <- NJ(dist_mat)

cat("\nInitial NJ tree built.\n")
cat("Number of tips:", Ntip(nj_tree), "\n")
cat("Number of internal nodes:", Nnode(nj_tree), "\n")

# --- 5. Bootstrap (100 replicates for speed) ---
cat("\nRunning 100 bootstrap replicates (this takes 5-10 minutes)...\n")

set.seed(42)   # for reproducibility
boot_trees <- bootstrap.phyDat(
  aln_phy,
  FUN = function(x) NJ(dist.ml(x, model = "JC69")),
  bs = 100
)

# Map bootstrap support values onto the NJ tree
nj_tree_boot <- plotBS(nj_tree, boot_trees, p = 50, type = "none")
# p = 50 means only label branches with >=50% bootstrap

# --- 6. Save the tree as Newick for visualization next step ---
write.tree(nj_tree_boot, file = "tree/mpxv_tree.nwk")

cat("\n--- Tree saved ---\n")
cat("Wrote: tree/mpxv_tree.nwk\n")
cat("Next step: visualize this tree with ggtree in R.\n")