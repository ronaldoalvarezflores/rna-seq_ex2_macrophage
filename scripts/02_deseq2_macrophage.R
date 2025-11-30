## 02_deseq2_macrophage.R
## Differential expression analysis for the macrophage RNA-seq dataset
## (Alasoo et al., Nat Genet 2018)
##
## Design:
##   ~ line_id + condition_name
##   - line_id: donor (blocks / paired design)
##   - condition_name: stimulation (naive, IFNg, SL1344, IFNg_SL1344)
##
## Required packages (once, before running the script):
##
## install.packages("BiocManager")
## BiocManager::install(c(
##   "macrophage",
##   "DESeq2",
##   "SummarizedExperiment",
##   "GenomeInfoDb",
##   "org.Hs.eg.db",
##   "AnnotationDbi"
## ))
## install.packages(c("tidyverse", "ggrepel", "pheatmap"))
##
## After installation, you can just run this script.

## 1. Load packages ----
library(macrophage)
library(DESeq2)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(biomaRt) 

## To annotate protein-coding, lncRNA, pseudogenes with Ensembl (biomaRt) ----
if (!requireNamespace("biomaRt", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
  }
  BiocManager::install("biomaRt")
}
library(biomaRt)


## 2. Load data (SummarizedExperiment) ----
## Option A: read from the RDS file created in 01_qc_macrophage.R
if (file.exists("data/macrophage_gse.rds")) {
  gse <- readRDS("data/macrophage_gse.rds")
} else {
  ## Fallback: load from the macrophage package
  data("gse")
  # And save for reproducibility
  if (!dir.exists("data")) dir.create("data", showWarnings = FALSE)
  saveRDS(gse, file = "data/macrophage_gse.rds")
}

gse

## Quick check of sample metadata
coldata <- as.data.frame(colData(gse))
head(coldata)

## 3. Prepare DESeqDataSet ----

# Make sure the condition is a factor and "naive" is the reference level
colData(gse)$condition_name <- factor(colData(gse)$condition_name)
colData(gse)$condition_name <- relevel(colData(gse)$condition_name, ref = "naive")

# Build DESeqDataSet
dds <- DESeqDataSet(gse, design = ~ line_id + condition_name)

# IMPORTANT: clean Ensembl IDs -> remove version suffix (e.g. ".7")
rownames(dds) <- sub("\\.\\d+$", "", rownames(dds))

# Filter low-count genes
dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]

dds

## Run DESeq2 (this fits the model and shrinks dispersion etc.)
dds <- DESeq(dds)

## 4. Get DESeq2 results for each contrast ----
## We compare each stimulated condition vs naive

res_IFNg  <- results(dds, contrast = c("condition_name", "IFNg",         "naive"))
res_SL    <- results(dds, contrast = c("condition_name", "SL1344",       "naive"))
res_combo <- results(dds, contrast = c("condition_name", "IFNg_SL1344",  "naive"))

## Additional pairwise contrasts between stimulated conditions
res_IFNg_vs_SL    <- results(dds, contrast = c("condition_name", "IFNg",        "SL1344"))
res_IFNg_vs_combo <- results(dds, contrast = c("condition_name", "IFNg",        "IFNg_SL1344"))
res_SL_vs_combo   <- results(dds, contrast = c("condition_name", "SL1344",      "IFNg_SL1344"))

## Convert to data.frames with a gene_id column
res_IFNg_df  <- as.data.frame(res_IFNg)  %>% rownames_to_column(var = "gene_id")
res_SL_df    <- as.data.frame(res_SL)    %>% rownames_to_column(var = "gene_id")
res_combo_df <- as.data.frame(res_combo) %>% rownames_to_column(var = "gene_id")
res_IFNg_vs_SL_df    <- as.data.frame(res_IFNg_vs_SL)    %>% rownames_to_column(var = "gene_id")
res_IFNg_vs_combo_df <- as.data.frame(res_IFNg_vs_combo) %>% rownames_to_column(var = "gene_id")
res_SL_vs_combo_df   <- as.data.frame(res_SL_vs_combo)   %>% rownames_to_column(var = "gene_id")

## 5. Annotate genes (ENSEMBL -> SYMBOL, GENENAME) ----

## In this dataset, rownames are ENSEMBL gene IDs (without version).
## We use org.Hs.eg.db to map them to gene symbol and full name.

## Helper: annotate results with org.Hs.eg.db + Ensembl (biomaRt) ----
annot_fun <- function(res_df) {
  # 1) Annotation from org.Hs.eg.db (offline, muy estable)
  ann_org <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys    = res_df$gene_id,
    keytype = "ENSEMBL",
    columns = c("SYMBOL", "GENENAME")
  ) %>%
    dplyr::distinct(ENSEMBL, .keep_all = TRUE)
  
  res_annot <- res_df %>%
    dplyr::left_join(ann_org, by = c("gene_id" = "ENSEMBL"))
  
  # 2) Extra annotation from Ensembl via biomaRt
  #    (symbol, description and gene_biotype)
  ensembl_mart <- biomaRt::useEnsembl(
    biomart = "ensembl",
    dataset = "hsapiens_gene_ensembl"
  )
  
  bm <- biomaRt::getBM(
    attributes = c(
      "ensembl_gene_id",
      "hgnc_symbol",
      "gene_biotype",
      "description"
    ),
    filters    = "ensembl_gene_id",
    values     = unique(res_df$gene_id),
    mart       = ensembl_mart
  ) %>%
    dplyr::rename(
      gene_id     = ensembl_gene_id,
      SYMBOL_bm   = hgnc_symbol,
      GENENAME_bm = description,
      BIOTYPE     = gene_biotype
    )
  
  # 3) Put Everything together:
  #    - complete SYMBOL / GENENAME using Ensembl when they are at NA
  #    - add BIOTYPE
  res_annot <- res_annot %>%
    dplyr::left_join(bm, by = "gene_id") %>%
    dplyr::mutate(
      SYMBOL   = dplyr::coalesce(SYMBOL, SYMBOL_bm),
      GENENAME = dplyr::coalesce(GENENAME, GENENAME_bm)
    ) %>%
    dplyr::select(-SYMBOL_bm, -GENENAME_bm)
  
  res_annot
}


res_IFNg_annot  <- annot_fun(res_IFNg_df)
res_SL_annot    <- annot_fun(res_SL_df)
res_combo_annot <- annot_fun(res_combo_df)
res_IFNg_vs_SL_annot    <- annot_fun(res_IFNg_vs_SL_df)
res_IFNg_vs_combo_annot <- annot_fun(res_IFNg_vs_combo_df)
res_SL_vs_combo_annot   <- annot_fun(res_SL_vs_combo_df)

## 6. Save result tables to results/ ----
if (!dir.exists("results")) dir.create("results", showWarnings = FALSE)

write.csv(res_IFNg_annot,
          file = "results/deseq2_macrophage_IFNg_vs_naive_annotated.csv",
          row.names = FALSE)

write.csv(res_SL_annot,
          file = "results/deseq2_macrophage_SL1344_vs_naive_annotated.csv",
          row.names = FALSE)

write.csv(res_combo_annot,
          file = "results/deseq2_macrophage_IFNgSL1344_vs_naive_annotated.csv",
          row.names = FALSE)
write.csv(res_IFNg_vs_SL_annot,
          file = "results/deseq2_macrophage_IFNg_vs_SL1344_annotated.csv",
          row.names = FALSE)

write.csv(res_IFNg_vs_combo_annot,
          file = "results/deseq2_macrophage_IFNg_vs_IFNgSL1344_annotated.csv",
          row.names = FALSE)

write.csv(res_SL_vs_combo_annot,
          file = "results/deseq2_macrophage_SL1344_vs_IFNgSL1344_annotated.csv",
          row.names = FALSE)

## 7. Small summary: number of DE genes per contrast ----
## padj < 0.05, and with effect size |log2FC| > 1

summary_fun <- function(df, name) {
  sig <- df %>% filter(!is.na(padj) & padj < 0.05)
  up  <- sig %>% filter(log2FoldChange >  1)
  down<- sig %>% filter(log2FoldChange < -1)
  tibble(
    contrast = name,
    n_sig    = nrow(sig),
    n_up     = nrow(up),
    n_down   = nrow(down)
  )
}

summary_table <- bind_rows(
  summary_fun(res_IFNg_annot,          "IFNg_vs_naive"),
  summary_fun(res_SL_annot,            "SL1344_vs_naive"),
  summary_fun(res_combo_annot,         "IFNgSL1344_vs_naive"),
  summary_fun(res_IFNg_vs_SL_annot,    "IFNg_vs_SL1344"),
  summary_fun(res_IFNg_vs_combo_annot, "IFNg_vs_IFNgSL1344"),
  summary_fun(res_SL_vs_combo_annot,   "SL1344_vs_IFNgSL1344")
)


print(summary_table)

write.csv(summary_table,
          file = "results/deseq2_macrophage_DE_summary.csv",
          row.names = FALSE)

## 8. Volcano plots for each contrast ----

volcano_plot <- function(df, title, outfile) {
  
  df2 <- df %>%
    mutate(
      neg_log10_padj = -log10(padj),
      sig_category = case_when(
        !is.na(padj) & padj < 0.05 & log2FoldChange >  1 ~ "Up (padj<0.05,log2FC>1)",
        !is.na(padj) & padj < 0.05 & log2FoldChange < -1 ~ "Down (padj<0.05,log2FC<-1)",
        TRUE                                            ~ "Not significant"
      )
    )
  
  # Label top genes (lowest padj)
  top_labels <- df2 %>%
    arrange(padj) %>%
    slice_head(n = 15)
  
  p <- ggplot(df2, aes(x = log2FoldChange, y = neg_log10_padj,
                       color = sig_category)) +
    geom_point(alpha = 0.6, size = 1.5) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    geom_vline(xintercept = c(-1, 1),      linetype = "dashed") +
    geom_text_repel(
      data = top_labels,
      aes(label = SYMBOL),
      size = 3,
      max.overlaps = 20,
      show.legend = FALSE
    ) +
    theme_bw() +
    labs(
      title = title,
      x     = "log2 fold-change",
      y     = "-log10(adjusted p-value)",
      color = "Category"
    )
  
  ggsave(outfile, p, width = 7, height = 5, dpi = 300)
}

volcano_plot(
  res_IFNg_annot,
  title   = "Macrophage: IFNg vs naive",
  outfile = "results/volcano_macrophage_IFNg_vs_naive.png"
)

volcano_plot(
  res_SL_annot,
  title   = "Macrophage: SL1344 vs naive",
  outfile = "results/volcano_macrophage_SL1344_vs_naive.png"
)

volcano_plot(
  res_combo_annot,
  title   = "Macrophage: IFNg+SL1344 vs naive",
  outfile = "results/volcano_macrophage_IFNgSL1344_vs_naive.png"
)

volcano_plot(
  res_IFNg_vs_SL_annot,
  title   = "Macrophage: IFNg vs SL1344",
  outfile = "results/volcano_macrophage_IFNg_vs_SL1344.png"
)

volcano_plot(
  res_IFNg_vs_combo_annot,
  title   = "Macrophage: IFNg vs IFNg+SL1344",
  outfile = "results/volcano_macrophage_IFNg_vs_IFNgSL1344.png"
)

volcano_plot(
  res_SL_vs_combo_annot,
  title   = "Macrophage: SL1344 vs IFNg+SL1344",
  outfile = "results/volcano_macrophage_SL1344_vs_IFNgSL1344.png"
)

## 9. Heatmap of top DE genes (example: top 30 IFNg vs naive) ----

# Variance-stabilizing transformation for heatmap
vsd <- vst(dds, blind = FALSE)
vsd_mat <- assay(vsd)

# Take top 30 genes by padj (IFNg vs naive)
top30_IFNg <- res_IFNg_annot %>%
  arrange(padj) %>%
  filter(!is.na(padj)) %>%
  slice_head(n = 30) %>%
  pull(gene_id)

heatmat <- vsd_mat[top30_IFNg, ]

# Column annotation: donor and condition
ann_col <- as.data.frame(colData(dds)[, c("line_id", "condition_name")])

# pheatmap is not ggplot; we save using png() / dev.off()
png("results/heatmap_macrophage_top30_IFNg_vs_naive.png",
    width = 1200, height = 900, res = 150)

pheatmap(
  heatmat,
  annotation_col = ann_col,
  show_rownames = FALSE,
  main = "Top 30 IFNg-responsive genes (selected from IFNg vs naive)",

  fontsize_col = 8
)

dev.off()

## 10. Top genes per contrast (for reporting) ----
## We select the most strongly regulated genes (largest |log2FC|)
## among those with padj < 0.05, and compute fold-change in linear scale.

top_genes_per_contrast <- function(df, contrast_name, n = 5) {
  df %>%
    dplyr::filter(!is.na(padj), padj < 0.05) %>%
    dplyr::mutate(
      fold_change = 2^log2FoldChange,
      contrast    = contrast_name
    ) %>%
    dplyr::arrange(dplyr::desc(abs(log2FoldChange))) %>%
    dplyr::slice_head(n = n) %>%
    dplyr::select(
      contrast,
      gene_id,
      SYMBOL,
      GENENAME,
      BIOTYPE,
      log2FoldChange,
      fold_change,
      padj
    )
}

top_genes_all <- dplyr::bind_rows(
  top_genes_per_contrast(res_IFNg_annot,          "IFNg_vs_naive"),
  top_genes_per_contrast(res_SL_annot,            "SL1344_vs_naive"),
  top_genes_per_contrast(res_combo_annot,         "IFNgSL1344_vs_naive"),
  top_genes_per_contrast(res_IFNg_vs_SL_annot,    "IFNg_vs_SL1344"),
  top_genes_per_contrast(res_IFNg_vs_combo_annot, "IFNg_vs_IFNgSL1344"),
  top_genes_per_contrast(res_SL_vs_combo_annot,   "SL1344_vs_IFNgSL1344")
)

print(top_genes_all)

write.csv(
  top_genes_all,
  file = "results/deseq2_macrophage_top_genes_all_contrasts.csv",
  row.names = FALSE
)

cat("\nDESeq2 analysis finished. Results saved in 'results/'.\n")
