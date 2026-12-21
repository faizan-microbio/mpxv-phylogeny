# ============================================================
# 01_qc_and_combine.R
# Combine the 4 clade-specific FASTA + CSV files into one
# combined FASTA (for MAFFT) and one metadata table.
# Also do basic sequence QC: length and N content.
# ============================================================

library(Biostrings)
library(tidyverse)

# Read FASTAs
fa_Ia  <- readDNAStringSet("data/mpxv_Ia.fasta")
fa_Ib  <- readDNAStringSet("data/mpxv_Ib.fasta")
fa_IIa <- readDNAStringSet("data/mpxv_IIa.fasta")
fa_IIb <- readDNAStringSet("data/mpxv_IIb.fasta")

cat("Sequences per clade:\n")
cat("   Ia:", length(fa_Ia), "\n")
cat("   Ib:", length(fa_Ib), "\n")
cat("  IIa:", length(fa_IIa), "\n")
cat("  IIb:", length(fa_IIb), "\n")

# Combine
all_seqs <- c(fa_Ia, fa_Ib, fa_IIa, fa_IIb)
cat("\nTotal sequences:", length(all_seqs), "\n")

# Simplify names - keep only the accession
names(all_seqs) <- word(names(all_seqs), 1)
cat("\nFirst 6 names:\n")
print(head(names(all_seqs)))

# Sequence length check
cat("\nLength summary (bp):\n")
print(summary(width(all_seqs)))

# N content check
n_count <- letterFrequency(all_seqs, "N")[, 1]
n_pct   <- round(100 * n_count / width(all_seqs), 2)

n_summary <- tibble(accession = names(all_seqs),
                    length_bp = width(all_seqs),
                    N_pct = n_pct) %>%
  arrange(desc(N_pct))
cat("\nPer-sequence quality (sorted by N%):\n")
print(n_summary)

# Combine metadata CSVs
meta_Ia  <- read_csv("data/mpxv_Ia.csv",  show_col_types = FALSE,
                     col_types = cols(.default = col_character()))
meta_Ib  <- read_csv("data/mpxv_Ib.csv",  show_col_types = FALSE,
                     col_types = cols(.default = col_character()))
meta_IIa <- read_csv("data/mpxv_IIa.csv", show_col_types = FALSE,
                     col_types = cols(.default = col_character()))
meta_IIb <- read_csv("data/mpxv_IIb.csv", show_col_types = FALSE,
                     col_types = cols(.default = col_character()))
meta_all <- bind_rows(meta_Ia, meta_Ib, meta_IIa, meta_IIb)
cat("\nCombined metadata:", nrow(meta_all), "rows\n")

# Save combined outputs
writeXStringSet(all_seqs, filepath = "data/mpxv_all_combined.fasta")
write_csv(meta_all, "data/mpxv_all_metadata.csv")

cat("\n--- Done ---\n")
cat("Wrote: data/mpxv_all_combined.fasta  (next: upload to MAFFT)\n")
cat("Wrote: data/mpxv_all_metadata.csv\n")