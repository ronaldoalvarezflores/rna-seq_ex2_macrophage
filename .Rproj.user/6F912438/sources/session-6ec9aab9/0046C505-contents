## 01_qc_macrophage.R
## Initial QC for the macrophage RNA-seq dataset (Alasoo et al., Nat Genet 2018)
##
## Required packages:
##   BiocManager (from CRAN)
##   Bioconductor: macrophage, DESeq2, SummarizedExperiment, GenomeInfoDb
##   CRAN: tidyverse, ggrepel
##
## Install them (once) with:
##
##   install.packages("BiocManager")
##   BiocManager::install(c(
##     "macrophage",
##     "DESeq2",
##     "SummarizedExperiment",
##     "GenomeInfoDb"
##   ))
##   install.packages(c("tidyverse", "ggrepel"))
##
## After installation, you can just run this script.

## 1. Load required packages ----
library(macrophage)
library(DESeq2)
library(tidyverse)
library(ggrepel)


## 2. Make sure standard folders exist ----
## (In case you forgot to create them by hand)
if (!dir.exists("data"))    dir.create("data",    showWarnings = FALSE)
if (!dir.exists("results")) dir.create("results", showWarnings = FALSE)

## 3. Load the SummarizedExperiment object and save it "as is" ----
## `gse` contains counts, sample metadata (colData) and gene ranges (rowRanges).
data("gse")   # loads an object called `gse` from the macrophage package

## Save the full object as our "raw data" reference.
## Anyone can later reload it with readRDS("data/macrophage_gse.rds").
saveRDS(gse, file = "data/macrophage_gse.rds")

## 4. Extract count matrix and sample metadata ----

# Count matrix: genes (rows) x samples (columns)
counts_mat <- assay(gse, "counts")

# Sample metadata (one row per sample)
metadata <- as.data.frame(colData(gse))

# Quick checks (these print to the Console)
cat("Counts matrix dimensions (genes x samples):\n")
print(dim(counts_mat))

cat("\nSample metadata columns:\n")
print(names(metadata))
head(metadata)

## 5. Save counts and metadata to data/ as flat files ----
## This makes it easy to inspect them in Excel / another tool,
## and documents exactly what we used as input.

# Add gene IDs as an explicit column before writing to CSV
counts_df <- counts_mat %>%
  as.data.frame() %>%
  rownames_to_column(var = "gene_id")

write.csv(
  counts_df,
  file = "data/macrophage_counts.csv",
  row.names = FALSE
)

# Add sample_id as an explicit column (it should already exist in metadata,
# but we keep everything explicit and human-readable).
# If there is no sample_id column for some reason, we fall back to rownames.
if (!"sample_id" %in% names(metadata)) {
  metadata <- metadata %>%
    rownames_to_column(var = "sample_id")
}

write.csv(
  metadata,
  file = "data/macrophage_metadata.csv",
  row.names = FALSE
)
## 6. Library size QC plot ----

# Total counts per sample
library_sizes <- colSums(counts_mat)

# Start from metadata and add readable labels + library size
metadata2 <- metadata

# Human-readable sample label (SAMEA IDs)
if ("names" %in% names(metadata2)) {
  metadata2 <- metadata2 %>%
    dplyr::rename(sample_label = names)
} else if ("sample_id" %in% names(metadata2)) {
  metadata2 <- metadata2 %>%
    dplyr::rename(sample_label = sample_id)
} else {
  metadata2 <- metadata2 %>%
    rownames_to_column(var = "sample_label")
}

metadata2$library_size <- library_sizes

# Optional check
cat("\nColumns in metadata2:\n")
print(names(metadata2))

# Barplot: one facet per donor (line_id), colour = condition
p_libsize <- ggplot(
  metadata2,
  aes(x = sample_label, y = library_size, fill = condition_name)
) +
  geom_col() +
  facet_wrap(~ line_id, scales = "free_x") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1),
    plot.title  = element_text(face = "bold")
  ) +
  labs(
    title = "Library size per sample (macrophage)",
    x     = "Sample (SAMEA)",
    y     = "Assigned reads (counts)",
    fill  = "Condition"
  )

ggsave(
  filename = "results/library_sizes_macrophage.png",
  plot     = p_libsize,
  width    = 12,
  height   = 6,
  dpi      = 300
)


## 7. PCA on log2(counts + 1) ----
## Filter low-count genes, log2-transform, run PCA and colour by condition.

# Simple filter: keep genes with >= 10 counts in at least 3 samples
keep <- rowSums(counts_mat >= 10) >= 3
counts_filt <- counts_mat[keep, ]

cat("\nNumber of genes kept after filtering:", nrow(counts_filt), "\n")

# Log2 transform
log_counts <- log2(counts_filt + 1)

# PCA expects samples in rows
pca <- prcomp(t(log_counts), scale. = TRUE)

# Build PCA data.frame and attach metadata (same sample order)
pca_df <- as.data.frame(pca$x) %>%
  dplyr::mutate(sample_label = metadata2$sample_label) %>%
  dplyr::bind_cols(
    metadata2 %>%
      dplyr::select(line_id, condition_name)
  )

# Again: if your metadata uses different column names, edit here:
p_pca <- ggplot(
  pca_df,
  aes(x = PC1, y = PC2,
      color = condition_name,
      shape = line_id,
      label = sample_label)
) +
  geom_point(size = 3) +
  ggrepel::geom_text_repel(size = 3, show.legend = FALSE) +
  theme_bw() +
  labs(
    title = "PCA of macrophage RNA-seq",
    x     = "PC1",
    y     = "PC2",
    color = "Condition",
    shape = "Donor"
  )

ggsave(
  filename = "results/pca_macrophage.png",
  plot     = p_pca,
  width    = 8,
  height   = 6,
  dpi      = 300
)

cat("\nQC finished. Files created in data/ and results/.\n")
