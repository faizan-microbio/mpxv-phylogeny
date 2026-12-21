# ============================================================
# 03_visualize_tree.R
# Visualize the NJ phylogenetic tree with clade coloring
# and country/year annotation at the tips.
# ============================================================

library(ggtree)
library(treeio)
library(ape)
library(phangorn)
library(tidyverse)

# --- 1. Load tree and clean tip labels ---
tree <- read.tree("tree/mpxv_tree.nwk")

# Strip accession version suffix (e.g. "NC_003310.1" -> "NC_003310")
tree$tip.label <- str_remove(tree$tip.label, "\\.\\d+$")

# Root the tree at the midpoint for clearer visualization
tree <- midpoint(tree)

cat("Tree loaded:", Ntip(tree), "tips\n")

# --- 2. Load metadata ---
meta <- read_csv("data/mpxv_all_metadata.csv",
                 show_col_types = FALSE,
                 col_types = cols(.default = col_character())) %>%
  mutate(
    Year = str_extract(Collection_Date, "^\\d{4}"),
    Country = str_remove(Geo_Location, ":.*")
  )

# --- 3. Build tip annotation table (match tree tips to metadata) ---
tip_data <- tibble(label = tree$tip.label) %>%
  left_join(meta, by = c("label" = "Accession"))

cat("Tips with metadata:",
    sum(!is.na(tip_data$Genotype)), "of", nrow(tip_data), "\n")

# --- 4. Build the tree plot ---
clade_colors <- c("Ia"  = "#E41A1C",   # red    (Central African historic)
                  "Ib"  = "#FF7F00",   # orange (2024 DRC outbreak)
                  "IIa" = "#4DAF4A",   # green  (West Africa historic)
                  "IIb" = "#377EB8")   # blue   (2022 global outbreak)

p <- ggtree(tree) %<+% tip_data +
  geom_tippoint(aes(color = Genotype), size = 3) +
  geom_tiplab(aes(label = paste0(label, " | ", Country, " ", Year),
                  color = Genotype),
              size = 3,
              hjust = -0.1,
              align = TRUE,
              linesize = 0.2) +
  scale_color_manual(values = clade_colors) +
  theme_tree2() +
  labs(title    = "MPXV Phylogeny — Clades I and II",
       subtitle = "Neighbor-joining tree (JC69 distance, 100 bootstrap replicates)",
       caption  = "24 complete MPXV genomes from NCBI Virus (Dec 2026)",
       color    = "Clade") +
  hexpand(0.5)

# --- 5. Save outputs ---
ggsave("figures/mpxv_tree.png", p,
       width = 12, height = 10, dpi = 300, bg = "white")
ggsave("figures/mpxv_tree.pdf", p,
       width = 12, height = 10)

cat("\nSaved figures:\n")
cat("  figures/mpxv_tree.png\n")
cat("  figures/mpxv_tree.pdf\n")