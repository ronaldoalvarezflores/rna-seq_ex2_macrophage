---
editor_options: 
  markdown: 
    wrap: 72
---

# Macrophage RNA-seq (IFNg / Salmonella SL1344)

Small project to practice RNA-seq quality control and multi-group
differential expression analysis in R using the Bioconductor
**`macrophage`** dataset.

## Data source

The data come from the Bioconductor **`macrophage`** package, which
provides RNA-seq counts for bone-marrow–derived human macrophages under
four conditions:

-   `naive` – unstimulated macrophages\
-   `IFNg` – stimulated with interferon-γ\
-   `SL1344` – infected with *Salmonella enterica* serovar Typhimurium
    (strain SL1344)\
-   `IFNg_SL1344` – IFN-γ priming followed by SL1344 infection

Each sample is identified by:

-   a **SAMEA…** accession (GEO / ENA sample ID)\
-   a **`line_id`** indicating the donor / cell line (`diku_1`,
    `eiwy_1`, `flkt_3`, `ieki_2`, `podx_1`, `qaqx_1`).

The design `~ line_id + condition` is used to account for donor effects
while testing for condition differences.

------------------------------------------------------------------------

## Repository structure

### Data

-   `data/macrophage_gse.rds`\
    Full `SummarizedExperiment` object (raw reference) from the
    `macrophage` package.

-   `data/macrophage_counts.csv`\
    Gene-level counts matrix (rows = genes, columns = samples).

-   `data/macrophage_metadata.csv`\
    Sample metadata: `condition`, `condition_name`, `line_id`,
    `SAMEA_id`, etc.

### Scripts

-   `scripts/01_qc_macrophage.R` – **QC and exploratory analysis**
    -   Download / load the `macrophage` dataset.
    -   Save counts and metadata into `data/`.
    -   Library size QC plot\
        → `results/library_sizes_macrophage.png`
    -   PCA on log2-transformed counts\
        → `results/pca_macrophage.png`
-   `scripts/02_deseq2_macrophage.R` – **differential expression
    analysis**
    -   Build a `DESeqDataSet` with design `~ line_id + condition`.
    -   Run DESeq2 and extract **six contrasts**:
        1.  `IFNg vs naive`
        2.  `IFNg_SL1344 vs naive`
        3.  `SL1344 vs naive`
        4.  `IFNg_SL1344 vs IFNg`
        5.  `IFNg vs SL1344`
        6.  `SL1344 vs IFNg_SL1344`
    -   Annotate genes using **`org.Hs.eg.db`** and **`biomaRt`**:
        -   gene symbol (`SYMBOL`)
        -   gene name (`GENENAME`)
        -   Ensembl `BIOTYPE` (protein_coding, lncRNA, pseudogene, etc.)
    -   Export annotated result tables:
        -   `results/deseq2_macrophage_IFNg_vs_naive_results_annotated.csv`
        -   `results/deseq2_macrophage_IFNgSL1344_vs_naive_results_annotated.csv`
        -   `results/deseq2_macrophage_SL1344_vs_naive_results_annotated.csv`
        -   `results/deseq2_macrophage_IFNgSL1344_vs_IFNg_results_annotated.csv`
        -   `results/deseq2_macrophage_IFNg_vs_SL1344_results_annotated.csv`
        -   `results/deseq2_macrophage_SL1344_vs_IFNgSL1344_results_annotated.csv`
    -   Volcano plots for each contrast:
        -   `results/volcano_macrophage_IFNg_vs_naive.png`
        -   `results/volcano_macrophage_IFNgSL1344_vs_naive.png`
        -   `results/volcano_macrophage_SL1344_vs_naive.png`
        -   `results/volcano_macrophage_IFNgSL1344_vs_IFNg.png`
        -   `results/volcano_macrophage_IFNg_vs_SL1344.png`
        -   `results/volcano_macrophage_SL1344_vs_IFNgSL1344.png`
    -   Heatmap of top DE genes for IFNg vs naive:
        -   `results/heatmap_macrophage_top30_IFNg_vs_naive.png`
    -   Summary table of top genes across all contrasts:
        -   `results/deseq2_macrophage_top_genes_all_contrasts.csv`

------------------------------------------------------------------------

## Quality control

### Library sizes

-   Total assigned reads per sample are on the order of **3–4.5 × 10⁷**
    counts.
-   All samples have very similar library sizes, with **no obvious
    outliers**.
-   Bars are coloured by `condition` and annotate the `line_id` (donor)
    on the x-axis, so we can see that coverage is comparable across both
    donors and treatments.

(See `results/library_sizes_macrophage.png`.)

### PCA

-   PCA is performed on log2-transformed counts (`log2(counts + 1)`) and
    samples are coloured by **condition** and shaped by **line_id**.
-   IFN-γ–treated conditions (`IFNg`, `IFNg_SL1344`) tend to separate
    from `naive` samples, while `line_id` explains part of the variation
    along another axis.
-   Replicates from the same donor cluster reasonably well, suggesting
    that batch/donor effects are captured by the design term `line_id`.

(See `results/pca_macrophage.png`.)

Overall, QC does **not** reveal any catastrophic outliers, so it is
reasonable to proceed with differential expression analysis.

------------------------------------------------------------------------

### Differential expression (DESeq2)

We used DESeq2 with the design `~ line_id + condition` and extracted six
contrasts. Genes are considered differentially expressed when:

-   adjusted p-value (`padj`) \< 0.05\
-   absolute log2 fold-change `|log2FC| > 1`

Below we summarise the main findings for each contrast.

------------------------------------------------------------------------

#### 1. IFNg vs naive

IFN-γ alone induces a very strong transcriptional response in
macrophages (hundreds of DE genes).

Among the top up-regulated features (very large positive log2FC) are:

-   **EIF1AXP1 – EIF1AX pseudogene 1**
    -   BIOTYPE: *transcribed_processed_pseudogene*\
    -   log2FC ≈ **19.8** (\~**9×10⁵-fold** higher expression in IFNg vs
        naive). Almost absent in naive cells, massively induced after
        IFN-γ.
-   **P3R3URF-PIK3R3 – readthrough transcript**
    -   BIOTYPE: *protein_coding / readthrough*\
    -   log2FC ≈ **17.2** (\~**1.5×10⁵-fold** increase).
-   **TMEM183BP – transmembrane protein 183B, pseudogene**
    -   BIOTYPE: *processed_pseudogene*\
    -   log2FC ≈ **16.4** (\~**8.5×10⁴-fold** increase).
-   **IL36G – interleukin 36 gamma**
    -   BIOTYPE: *protein_coding*\
    -   Strongly up-regulated; pro-inflammatory cytokine.
-   **IL36RN – interleukin 36 receptor antagonist**
    -   BIOTYPE: *protein_coding*\
    -   Also highly induced, indicating tight control of IL-36
        signalling.
-   **TSLP – thymic stromal lymphopoietin**
    -   BIOTYPE: *protein_coding*\
    -   Markedly up-regulated; another powerful immune mediator.
-   **IFNA1 – interferon alpha 1**
    -   BIOTYPE: *protein_coding*\
    -   Strongly induced, reflecting activation of type I interferon
        pathways.

The volcano plot `results/volcano_macrophage_IFNg_vs_naive.png` shows
many strongly up-regulated genes (blue) and a smaller set of
down-regulated genes (red), consistent with a classic IFN-γ response.

------------------------------------------------------------------------

#### 2. IFNg_SL1344 vs naive

This contrast captures the **combined effect of IFN-γ priming + SL1344
infection** relative to naive cells.

-   The number of DE genes is even larger than in IFNg alone.\
-   Effect sizes for many immune genes are extremely strong, suggesting
    a synergistic response.

Representative top genes (see CSV / volcano plot):

-   **EIF1AXP1** and **P3R3URF-PIK3R3** again show huge positive
    log2FC.\
-   Key immune regulators such as **CD40, STAT5A, IRF1, BCL2A1, CCL5,
    MIR155HG** are strongly induced, matching their known roles in
    host-defence and inflammatory signalling.

The volcano plot `results/volcano_macrophage_IFNgSL1344_vs_naive.png`
shows a dense cloud of significantly up-regulated genes with large
log2FC, indicating a very strong transcriptional activation when IFN-γ
priming is combined with infection.

------------------------------------------------------------------------

#### 3. SL1344 vs naive

SL1344 infection **without** IFN-γ priming also drives a substantial
transcriptional response.

-   Many top DE genes overlap with the IFNg-related contrasts, but the
    magnitude of change is generally smaller than with IFN-γ priming.

Strongly modulated genes include:

-   Cytokines and regulators such as **TSLP, IL36G, IL36RN**.\
-   Bacterial-sensing and NF-κB / stress pathway genes such as **RIPK2,
    NFKB1, TNFAIP2**.

The volcano plot `results/volcano_macrophage_SL1344_vs_naive.png` shows
a large set of up-regulated genes and fewer down-regulated ones,
confirming that *Salmonella* infection alone is sufficient to reprogram
macrophage gene expression.

------------------------------------------------------------------------

#### 4. IFNg_SL1344 vs IFNg

This contrast isolates the **additional effect of SL1344 infection on
top of IFN-γ priming**.

-   Some genes are further induced in `IFNg_SL1344` compared with `IFNg`
    (positive log2FC), while others are relatively higher in IFNg alone
    (negative log2FC).
-   Top hits include cytokines, chemokines, interferon-stimulated genes
    and associated pseudogenes / readthrough transcripts.

The volcano plot `results/volcano_macrophage_IFNgSL1344_vs_IFNg.png`
highlights genes that are specifically sensitive to the combination of
IFN-γ plus bacterial infection.

------------------------------------------------------------------------

#### 5. IFNg vs SL1344

Here we directly compare **IFN-γ stimulation** to **SL1344 infection**
(without priming):

-   Genes more highly expressed in IFNg (positive log2FC) tend to be
    classic interferon-stimulated genes and antiviral effectors.
-   Genes more highly expressed in SL1344 (negative log2FC) often relate
    to bacterial sensing, NF-κB signalling and certain stress pathways.

The volcano plot `results/volcano_macrophage_IFNg_vs_SL1344.png` shows a
balanced set of genes favouring each condition, emphasising mechanistic
differences between IFN-γ signalling and bacterial infection.

------------------------------------------------------------------------

#### 6. SL1344 vs IFNg_SL1344

Finally, this contrast compares **SL1344 alone** with **IFNg-primed
SL1344** macrophages:

-   Positive log2FC genes are higher in SL1344-only infection; negative
    log2FC genes are further boosted by prior IFN-γ priming.
-   Many genes with negative log2FC are classical IFN-γ targets whose
    expression is amplified when infection occurs on top of priming.

The volcano plot `results/volcano_macrophage_SL1344_vs_IFNgSL1344.png`
highlights genes for which IFN-γ priming has the largest impact on the
infection response.

------------------------------------------------------------------------

### Heatmap of top DE genes (IFNg vs naive)

The heatmap `results/heatmap_macrophage_top30_IFNg_vs_naive.png` shows
the **top 30 DE genes for IFNg vs naive** across all samples:

-   Columns are annotated with:
    -   `condition_name` (naive, IFNg, IFNg_SL1344, SL1344)
    -   `line_id` (diku_1, eiwy_1, flkt_3, ieki_2, podx_1, qaqx_1)
-   IFNg and IFNg+SL1344 samples cluster together and clearly separate
    from naive samples.
-   SL1344-only samples tend to lie between naive and IFNg conditions.
-   Expression patterns for the top 30 genes show very large log2
    fold-changes, consistent with the volcano plots.

------------------------------------------------------------------------

### Gene biotypes

Using `biomaRt`, each Ensembl gene is annotated with a **`BIOTYPE`**:

-   Many top hits are **protein_coding** genes (e.g. **IL36G, IL36RN,
    TSLP, IFNA1**), corresponding to well-known cytokines and immune
    receptors.
-   Several **processed_pseudogenes** and
    **transcribed_processed_pseudogenes** (e.g. **EIF1AXP1**) are also
    strongly regulated; their expression often tracks that of the
    related protein-coding gene.
-   Having `SYMBOL`, `GENENAME` and `BIOTYPE` together makes it easier
    to interpret whether a hit is a canonical gene, pseudogene, lncRNA
    or other transcript type.

## How to run

-   Open the project in RStudio (`rna-seq_ex2_macrophage.Rproj`).

-   Make sure the following packages are installed:\
    `tidyverse`, `DESeq2`, `SummarizedExperiment`, `macrophage`,
    `pheatmap`,\
    `AnnotationDbi`, `org.Hs.eg.db`, `biomaRt`.

    To install `biomaRt` (Bioconductor): run
    `if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager"); BiocManager::install("biomaRt")`.

-   Run:

    -   `scripts/01_qc_macrophage.R` – for QC and PCA.\
    -   `scripts/02_deseq2_macrophage.R` – for differential expression,
        annotation, summary tables and plots.

## Citation

If you use this repository or the underlying dataset, please cite:

-   Alasoo T, *et al.* (2018). **Shared genetic effects on chromatin and
    gene expression indicate a role for enhancer priming in immune
    response.** *Nature Genetics* 50, 424–431.
    <doi:10.1038/s41588-018-0046-7>.

Useful software references:

-   Love MI, Huber W, Anders S (2014). **Moderated estimation of fold
    change and dispersion for RNA-seq data with DESeq2.** *Genome
    Biology* 15, 550.
-   Bioconductor **macrophage** package: RNA-seq data from Alasoo *et
    al.* (2018), see the package vignette for details.
