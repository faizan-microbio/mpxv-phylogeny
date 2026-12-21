# MPXV Phylogenetic Analysis — Clades I and II

Phylogenetic reconstruction of 24 complete monkeypox virus (MPXV) genomes across clades Ia, Ib, IIa, and IIb, using MAFFT alignment and a neighbor-joining tree in R.

## Background

Monkeypox virus (MPXV) is an *Orthopoxvirus* that causes mpox (formerly monkeypox). Two major clades circulate in humans:

- **Clade I** — historically endemic to the Congo Basin; sub-clade **Ib** emerged during the 2024 DRC/Burundi outbreak and prompted WHO's second PHEIC declaration for mpox.
- **Clade II** — historically West African; sub-clade **IIb** caused the 2022 global multi-country outbreak that spread to over 100 countries.

Reconstructing the phylogeny of these clades is useful for outbreak attribution, surveillance, and understanding how lineages are related.

## Dataset

- **Source:** NCBI Virus portal ([ncbi.nlm.nih.gov/labs/virus](https://www.ncbi.nlm.nih.gov/labs/virus/vssi/)), accessed Dec 2026
- **Total sequences:** 24 complete MPXV genomes
- **Breakdown:**
  - Clade Ia: 6 (Zaire 1996 RefSeq + 5 Central African Republic 2024)
  - Clade Ib: 6 (Netherlands 2026 outbreak)
  - Clade IIa: 4 (Sierra Leone 2025 + historic 2005 isolates)
  - Clade IIb: 8 (Nigeria 2018 RefSeq + Netherlands 2026 + Japan 2022–23)
- **Filters applied:** complete genomes only (180,000–210,000 bp), human host, GenBank records

## Methods

1. **Download**: sequences retrieved per clade via NCBI Virus filters, downloaded as FASTA + metadata CSV.
2. **Quality control** (`01_qc_and_combine.R`): checked sequence length and N content, combined the four per-clade files into one FASTA + one metadata table.
3. **Alignment**: MAFFT v7.511 using the FFT-NS-2 algorithm (web server, `--auto` strategy).
4. **Tree building** (`02_build_tree.R`): neighbor-joining tree on JC69 pairwise distances using the `phangorn` R package, with 100 bootstrap replicates for branch support.
5. **Visualization** (`03_visualize_tree.R`): tree annotated with clade, country, and year using `ggtree` in R.

*Note:* An ML tree with ModelFinder (IQ-TREE) was planned but the IQ-TREE web server was offline. NJ is appropriate for closely related viral genomes within this time scale.

## Results

The recovered tree shows:

- Clear separation of the four clades (Ia, Ib, IIa, IIb) into distinct branches
- Clade I and Clade II as two main super-clusters
- The Netherlands 2026 Ib sequences tightly clustered (single outbreak)
- The 2022 global outbreak IIb sequences from Japan and Netherlands clustering with the Nigeria 2018 reference

### Key outputs

| File | Description |
|------|-------------|
| `alignment/mpxv_aligned.fasta` | MAFFT multiple-sequence alignment |
| `tree/mpxv_tree.nwk` | Newick tree with bootstrap support |
| `figures/mpxv_tree.png` | Annotated tree figure |
| `figures/mpxv_tree.pdf` | Vector version for publication |
| `data/mpxv_all_combined.fasta` | Combined input sequences |
| `data/mpxv_all_metadata.csv` | Combined metadata table |

## Reproducibility

R packages required: `Biostrings`, `ape`, `phangorn`, `ggtree`, `treeio`, `tidyverse`.

Steps:

1. Clone this repository.
2. Open `mpxv-phylogeny.Rproj` in RStudio.
3. Run `script/00_setup.R` once to install packages.
4. Download sequences from NCBI Virus (filters documented above) and place FASTA/CSV files in `data/`.
5. Run scripts in order: `01_qc_and_combine.R` → MAFFT alignment externally → `02_build_tree.R` → `03_visualize_tree.R`.

## Limitations

- 24 sequences is a demonstration dataset, not comprehensive sampling.
- Ib sequences are all from a single Netherlands outbreak, so Ib internal diversity is underestimated.
- Neighbor-joining is faster but less rigorous than full maximum-likelihood inference.
- Two historic IIa isolates (DQ011156, DQ011157) lack collection date/location metadata.

## Author

**Muhammad Faizan** — BS Hons. Applied Microbiology, University of Veterinary and Animal Sciences, Lahore, Pakistan.

Research interests: oncology, host–pathogen interactions, tumor microbiota, biomarker discovery.

GitHub: [@faizan-microbio](https://github.com/faizan-microbio)
