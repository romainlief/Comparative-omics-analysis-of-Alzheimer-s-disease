base_dir <- "/Users/romainliefferinckx/RProjects/AHTA-Project-1"
setwd(base_dir)

# BiocManager::install("ggvenn", update = FALSE)

library(dplyr)
library(ggvenn)
library(knitr)
library(ggplot2)

## 1. Load results if not already present in the current R environment
if (!exists("LIMMAout_gene")) {
    LIMMAout_gene <- readRDS(file.path(base_dir, "results_methylation", "LIMMAout_gene_level.rds"))
}
if (!exists("res_edgeR")) {
    res_edgeR <- read.table(file.path(base_dir, "EdgeR", "res_edgeR_Alzheimer.txt"), header = TRUE, sep = "\t")
}
if (!exists("res_DESeq")) {
    res_DESeq <- read.table(file.path(base_dir, "DESeq2", "res_DESeq_Alzheimer.txt"), header = TRUE, sep = "\t")
}
if (!exists("res_limma")) {
    res_limma <- read.table(file.path(base_dir, "limma_voom", "res_limma_Alzheimer.txt"), header = TRUE, sep = "\t")
}

## 2. Standardize column names and filter non-empty gene symbols
LIMMA_methyl <- LIMMAout_gene %>%
    dplyr::rename(Gene_Symbol = Gene_ID) %>%
    dplyr::filter(!is.na(Gene_Symbol), Gene_Symbol != "")
print(head(LIMMA_methyl))

LIMMA_RNAseq <- res_limma %>%
    dplyr::filter(!is.na(Gene_Symbol), Gene_Symbol != "")
print(head(LIMMA_RNAseq))

## 3. Keep only genes present in both datasets
present_in_both <- intersect(LIMMA_methyl$Gene_Symbol, LIMMA_RNAseq$Gene_Symbol)
cat("Number of genes present in both datasets:", length(present_in_both), "\n")

RNAseq_filtered <- LIMMA_RNAseq[LIMMA_RNAseq$Gene_Symbol %in% present_in_both, , drop = FALSE]
Methyl_filtered <- LIMMA_methyl[LIMMA_methyl$Gene_Symbol %in% present_in_both, , drop = FALSE]

RNAseq_filtered <- RNAseq_filtered[order(RNAseq_filtered$Gene_Symbol), , drop = FALSE]
Methyl_filtered <- Methyl_filtered[order(Methyl_filtered$Gene_Symbol), , drop = FALSE]

## 4. Strict FDR < 0.05 gene sets (with |deltaBeta| > 0.05 for methylation)
GENE_RNA <- unique(RNAseq_filtered$Gene_Symbol[
    !is.na(RNAseq_filtered$adj.P.Val) & RNAseq_filtered$adj.P.Val < 0.05
])

GENE_methyl <- unique(Methyl_filtered$Gene_Symbol[
    !is.na(Methyl_filtered$adj.P.Val) &
        !is.na(Methyl_filtered$deltaBeta) &
        Methyl_filtered$adj.P.Val < 0.05 &
        abs(Methyl_filtered$deltaBeta) > 0.05
])

cat("Significant RNA-seq genes (adj.P.Val < 0.05):", length(GENE_RNA), "\n")
cat("Significant Methylation genes (adj.P.Val < 0.05 & |deltaBeta| > 0.05):", length(GENE_methyl), "\n")

overlap_genes <- intersect(GENE_methyl, GENE_RNA)
cat("Overlapping genes (FDR < 0.05):", length(overlap_genes), "\n")
print(overlap_genes)

## 5. Venn diagram (only if both sets are non-empty, otherwise log and skip empty plot)
out_dir <- file.path(base_dir, "Integration")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

if (length(GENE_RNA) > 0 && length(GENE_methyl) > 0) {
    p_venn <- ggvenn(
        list(RNA = GENE_RNA, Methyl = GENE_methyl),
        fill_color = c("#8B2635", "#2B4C7E"),
        stroke_size = 0.5,
        set_name_size = 4
    )
    print(p_venn)
    ggsave(
        filename = file.path(out_dir, "venn_RNA_Methyl_FDR0.05.jpg"),
        plot = p_venn,
        width = 6,
        height = 5,
        dpi = 300
    )
} else {
    cat("Skipping Venn diagram: one or both FDR < 0.05 gene sets are empty.\n")
}

## 6. Overlapping tables (strict FDR < 0.05)
overlap_methyl_tbl <- Methyl_filtered[
    Methyl_filtered$Gene_Symbol %in% overlap_genes &
        !is.na(Methyl_filtered$adj.P.Val) &
        !is.na(Methyl_filtered$deltaBeta) &
        Methyl_filtered$adj.P.Val < 0.05 &
        abs(Methyl_filtered$deltaBeta) > 0.05, ,
    drop = FALSE
]

overlap_rna_tbl <- RNAseq_filtered[
    RNAseq_filtered$Gene_Symbol %in% overlap_genes &
        !is.na(RNAseq_filtered$adj.P.Val) &
        RNAseq_filtered$adj.P.Val < 0.05, ,
    drop = FALSE
]

print(kable(
    overlap_methyl_tbl,
    digits = 4,
    row.names = FALSE,
    caption = "Overlapping Methylation loci (adj.P.Val < 0.05 & |deltaBeta| > 0.05)"
))

print(kable(
    overlap_rna_tbl,
    digits = 4,
    row.names = FALSE,
    caption = "Overlapping RNA-seq genes (limma-voom adj.P.Val < 0.05)"
))

## 7. Export integration summary
write.table(
    overlap_methyl_tbl,
    file = file.path(out_dir, "overlap_methyl_FDR0.05_dB0.05.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)
write.table(
    overlap_rna_tbl,
    file = file.path(out_dir, "overlap_rna_FDR0.05.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)
