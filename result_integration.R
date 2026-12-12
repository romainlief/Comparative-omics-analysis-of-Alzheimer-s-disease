base_dir <- "/Users/romainliefferinckx/RProjects/AHTA-Project-1"
setwd(base_dir)
# BiocManager::install("ggvenn", update = F)
library(dplyr)
library(ggvenn)
library(knitr)

# 1. Load results if not already present in the current R environment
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

# Standardize column names to match the example style (LIMMA_methyl & LIMMA_RNAseq)
LIMMA_methyl <- LIMMAout_gene %>%
    rename(Gene_Symbol = Gene_ID) %>%
    filter(!is.na(Gene_Symbol), Gene_Symbol != "")

LIMMA_RNAseq <- res_limma %>%
    filter(!is.na(Gene_Symbol), Gene_Symbol != "")

# 2. Keep only genes present in both datasets
present_in_both <- intersect(LIMMA_methyl$Gene_Symbol, LIMMA_RNAseq$Gene_Symbol)
cat("Number of genes present in both datasets:", length(present_in_both), "\n")

RNAseq_filtered <- LIMMA_RNAseq[which(LIMMA_RNAseq$Gene_Symbol %in% present_in_both), ]
Methyl_filtered <- LIMMA_methyl[which(LIMMA_methyl$Gene_Symbol %in% present_in_both), ]

RNAseq_filtered <- RNAseq_filtered[order(RNAseq_filtered$Gene_Symbol), ]
Methyl_filtered <- Methyl_filtered[order(Methyl_filtered$Gene_Symbol), ]

# 3. Separate significant / candidate Gene symbols
# Note: On this n = 14 cohort, FDR thresholds (adj.P.Val < 0.1 / 0.2) may yield 0 genes,
# so we also compute nominal exploratory sets right below to ensure non-empty overlap & Venn diagram.
GENE_RNA_fdr <- unique(RNAseq_filtered$Gene_Symbol[RNAseq_filtered$adj.P.Val < 0.1])
GENE_methyl_fdr <- unique(Methyl_filtered$Gene_Symbol[Methyl_filtered$adj.P.Val < 0.2])

cat("FDR overlap (adj.P.Val < 0.1 RNA & < 0.2 Methyl):", length(intersect(GENE_methyl_fdr, GENE_RNA_fdr)), "\n")

# Exploratory nominal thresholds (adapted to cohort size)
GENE_RNA <- unique(RNAseq_filtered$Gene_Symbol[RNAseq_filtered$P.Value < 0.05])
GENE_methyl <- unique(Methyl_filtered$Gene_Symbol[Methyl_filtered$P.Value < 0.01 & abs(Methyl_filtered$deltaBeta) > 0.05])

# 4. Create and save the Venn diagram
dir.create("Integration", showWarnings = FALSE)

p_venn <- ggvenn(
    list(RNA = GENE_RNA, Methyl = GENE_methyl),
    fill_color = c("#8B2635", "#2B4C7E"),
    stroke_size = 0.5,
    set_name_size = 4
)
print(p_venn)
ggsave(file.path(base_dir, "Integration", "venn_RNA_Methyl.jpg"), plot = p_venn, width = 6, height = 5, dpi = 300)

# 5. Inspect overlapping genes and print kable tables
overlap_genes <- intersect(GENE_methyl, GENE_RNA)
cat("Overlapping candidate genes (nominal thresholds):", length(overlap_genes), "\n")
print(overlap_genes)

print(kable(
    Methyl_filtered[
        Methyl_filtered$Gene_Symbol %in% overlap_genes &
            Methyl_filtered$P.Value < 0.01 &
            abs(Methyl_filtered$deltaBeta) > 0.05,
    ],
    digits = 4,
    row.names = FALSE,
    caption = "Overlapping Methylation loci (P.Value < 0.01 & |deltaBeta| > 0.05)"
))

print(kable(
    RNAseq_filtered[
        RNAseq_filtered$Gene_Symbol %in% overlap_genes &
            RNAseq_filtered$P.Value < 0.05,
    ],
    digits = 4,
    row.names = FALSE,
    caption = "Overlapping RNA-seq genes (limma-voom P.Value < 0.05)"
))

# Optional: compare overlap across edgeR and DESeq2 as well
GENE_edgeR <- unique(res_edgeR$Gene_Symbol[!is.na(res_edgeR$Gene_Symbol) & res_edgeR$Gene_Symbol != "" & res_edgeR$PValue < 0.05])
GENE_DESeq <- unique(res_DESeq$Gene_Symbol[!is.na(res_DESeq$Gene_Symbol) & res_DESeq$Gene_Symbol != "" & res_DESeq$pvalue < 0.05])

p_venn_all <- ggvenn(
    list(Methyl = GENE_methyl, limma = GENE_RNA, edgeR = GENE_edgeR, DESeq2 = GENE_DESeq),
    stroke_size = 0.5,
    set_name_size = 3.5
)
ggsave(file.path(base_dir, "Integration", "venn_Methyl_and_all_RNAseq.jpg"), plot = p_venn_all, width = 7, height = 6, dpi = 300)

print("DONE")
