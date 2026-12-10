base_dir <- "/Users/romainliefferinckx/RProjects/AHTA-Project-1"
setwd(base_dir)

# BiocManager::install("edgeR", update = F)
# BiocManager::install("DESeq2", update = F)
# BiocManager::install("limma", update = F)
# BiocManager::install("tximport", update = F)
# BiocManager::install("tximeta", update = F)
# BiocManager::install("biomaRt", update = F)
# BiocManager::install("dplyr", update = F)

library(edgeR)
library(DESeq2)
library(limma)
library(tximport)
library(tximeta)
library(biomaRt)
library(dplyr)


## Extract transcript annotation
######################

# Get annotation data
ensembl <- useMart(
    biomart = "ENSEMBL_MART_ENSEMBL",
    dataset = "hsapiens_gene_ensembl"
)

annotation <- getBM(
    attributes = c("ensembl_gene_id", "ensembl_transcript_id", "hgnc_symbol"),
    mart = ensembl
)

# Select the relevant columns and rename them
tx2gene <- annotation %>%
    dplyr::select(TXNAME = ensembl_transcript_id, GENEID = ensembl_gene_id) %>%
    dplyr::distinct()

print(head(tx2gene))


## Load dataset
######################

## Get tsv file locations
files <- list.files(file.path(base_dir, "kallisto_quant"), pattern = "\\.tsv$")
sample_names <- unlist(strsplit(files, "_"))[c(TRUE, FALSE)]
files <- file.path(base_dir, "kallisto_quant", files)
names(files) <- sample_names

# Define experimental groups with reference ("Control") first
group <- factor(
    rep(c("Control", "Alzheimer"), length.out = length(files)),
    levels = c("Control", "Alzheimer")
)
## Make sample table with tsv file locations and phenotypic data
sampleTable <- data.frame(files = files, names = sample_names, group = group)

## Load RNAseq data
txi <- tximeta(
    sampleTable, # sample table
    type = "kallisto", # used aligner
    skipMeta = TRUE, # skip adding metadata, metadata comes from tx2gene
    txOut = FALSE, # output gene-level data, not transcript-level data
    tx2gene = tx2gene, # transcript to gene mapping
    ignoreTxVersion = TRUE, # ignore transcript version in transcript IDs
    ignoreAfterBar = TRUE # ignore text after bar in transcript names
)

## Have a look at the data
print(txi)
print(colData(txi))
print(head(assays(txi)$counts))
print(dim(assays(txi)$counts))
print(head(assays(txi)$length))
# contains the effective gene length (mean transcript length for each gene per sample)

## Check for duplicate rows
sum(duplicated(rownames(assays(txi)$counts)))


## Statistical analysis
######################


#########
# EdgeR #
#########
setwd(base_dir)
dir.create("EdgeR")
setwd(file.path(base_dir, "EdgeR"))

## make a DGE list object (internally performs transcript length normalization
## and TMM library size normalization using offsets)
y <- makeDGEList(txi)
print(y)


## Filtering
keep <- filterByExpr(y, group = y$samples$group, min.count = 10)
summary(keep)
y <- y[keep, , keep.lib.sizes = FALSE]

# Ensure group factor has "Control" first as reference
group_vec <- factor(y$samples$group, levels = c("Control", "Alzheimer"))

## Check library sizes
jpeg("library_sizes_Alzheimer.jpg")
boxplot(y$samples$lib.size ~ group_vec, xlab = "group", ylab = "library size")
dev.off()
wilcox.test(y$samples$lib.size ~ group_vec)

## MDS plot
jpeg("plotMDS_Alzheimer.jpg")
par(mar = c(6, 6, 6, 6))
plotMDS(y, col = as.numeric(as.factor(group_vec)))
par(xpd = T)
legend(
    par("usr")[2] * 1.1,
    par("usr")[4] * 0.8,
    levels(group_vec),
    pch = 16,
    col = seq_along(levels(group_vec))
)
dev.off()

## Differential expression analysis

# Design matrix (Control as reference, Alzheimer as case)
design <- model.matrix(~group_vec)
rownames(design) <- colnames(y)
colnames(design) <- c("Control", "AlzheimervsControl")
print(design)

# estimate gene-wise, common and trended negative-binomial dispersion
y <- estimateDisp(y, design)

# Plot trended variance
jpeg("BCVplot_Alzheimer.jpg")
plotBCV(y)
dev.off()

# fit negative-binomial generalized linear model and test differential expression
fit_edgeR <- glmQLFit(y, design) # quasi-likelihood also estimates uncertainty of the dispersion, moderation using eBayes
qlf_edgeR <- glmQLFTest(fit_edgeR, coef = "AlzheimervsControl") # F-test

# results
res_edgeR <- topTags(qlf_edgeR, n = Inf)$table
print(head(res_edgeR))
cat("Significant DE genes (FDR < 0.05):", sum(res_edgeR$FDR < 0.05), "\n")


## Annotate results with gene symbols
anno_edgeR <- annotation # gene - transcript annotation from biomaRt
anno_edgeR$ensembl_transcript_id <- NULL # remove transcript IDs
anno_edgeR <- unique(anno_edgeR) # remove duplicate rows

# create an index which matches EdgeR output Ids to annotation IDs
ix <- match(rownames(res_edgeR), anno_edgeR$ensembl_gene_id)

# Add Ensembl ID and Gene Symbol column to edgeR output
res_edgeR$Ensembl_ID <- anno_edgeR$ensembl_gene_id[ix] # add Ensemble ID to edgeR output
res_edgeR$Gene_Symbol <- anno_edgeR$hgnc_symbol[ix] # add gene symbol to edgeR output
print(head(res_edgeR))

## save results
write.table(res_edgeR, file = "res_edgeR_Alzheimer.txt", col.names = T, row.names = T, sep = "\t", quote = F)

## MA plot
jpeg("res_edgeR_Alzheimer_MA.jpg")
with(res_edgeR, plot(logCPM, logFC, pch = 16, cex = 0.2)) # all data points in black
with(res_edgeR, points(logCPM[FDR < 0.05], logFC[FDR < 0.05], pch = 16, col = "red", cex = 0.6)) # significant loci in red
abline(0, 0) # show x-axis
dev.off()

## Volcano plot
jpeg("res_edgeR_Alzheimer_volcano.jpg")
with(res_edgeR, plot(logFC, -log10(PValue), pch = 16, cex = 0.2))
# volcano plot: all data points
with(res_edgeR, points(logFC[FDR < 0.05], -log10(PValue)[FDR < 0.05], pch = 16, col = "red", cex = 0.6))
# volcano plot: significant loci
abline(0, 0)
# X-axis
dev.off()

## Pvalue histogram
jpeg("res_edgeR_Alzheimer_histogram.jpg")
hist(res_edgeR$PValue)
dev.off()

## Plot boxplots for top 20 loci (first make the folder where you want to put them!)
dir.create("Boxplots") # make a directory
setwd("./Boxplots") # move into the "Boxplots" directory in the current folder

cpms <- cpm(y)
for (i in 1:20) {
    counts_part <- as.numeric(cpms[rownames(res_edgeR)[i], ])
    dat_boxplot <- data.frame(counts = counts_part, group = group)
    jpeg(paste("boxplot_", i, "_", rownames(res_edgeR)[i], ".jpg", sep = ""))
    if (!is.na(res_edgeR$Ensembl_ID[i]) && res_edgeR$Ensembl_ID[i] != "") {
        boxplot(counts ~ group, dat_boxplot, main = paste(rownames(res_edgeR)[i], " (", res_edgeR$Ensembl_ID[i], ")", sep = ""))
    } else {
        boxplot(counts ~ group, dat_boxplot, main = paste(rownames(res_edgeR)[i], " (NA)", sep = ""))
    }
    dev.off()
}

##########
# DESeq2 #
##########


## Make an output directory for the output of the DESeq2 analysis and move into it
setwd(base_dir)
dir.create("DESeq2")
setwd(file.path(base_dir, "DESeq2"))

## Design
txi$group <- factor(txi$group, levels = c("Control", "Alzheimer"))
# define your levels with the control group first, then the case group!!

## Prepare object for DESeq2 analysis
dds <- DESeqDataSet(txi, ~group)

## Differential expression analysis (internally performs transcript length normalization, library size normalization and filtering)
dds <- DESeq(dds)

## Plot dispersion estimates
jpeg("Plot_dispEst_Alzheimer.jpg")
plotDispEsts(dds)
dev.off()

## DESeq2 analysis
res_DESeq <- results(dds, name = "group_Alzheimer_vs_Control")
print(head(res_DESeq))

## Sort results and removed filtered probes
res_DESeq_ori <- res_DESeq
res_DESeq <- res_DESeq[order(res_DESeq$padj), ]
res_DESeq <- res_DESeq[is.na(res_DESeq$padj) == F, ]

print(head(res_DESeq))
cat("Significant DE genes (padj < 0.05):", sum(res_DESeq$padj < 0.05), "\n")

## Annotate results with gene symbols
anno_DESeq <- annotation
anno_DESeq$ensembl_transcript_id <- NULL # remove transcript IDs
anno_DESeq <- unique(anno_DESeq) # remove duplicate rows

# create an index which matches DESeq output Ids to annotationS IDs
ix <- match(rownames(res_DESeq), anno_DESeq$ensembl_gene_id)

# Add Ensembl ID and Gene Symbol column to DESeq output
res_DESeq$Ensembl_ID <- anno_DESeq$ensembl_gene_id[ix] # add Ensemble ID to DESeq output
res_DESeq$Gene_Symbol <- anno_DESeq$hgnc_symbol[ix] # add gene symbol to DESeq output
print(head(res_DESeq))

## save results
write.table(res_DESeq, file = "res_DESeq_Alzheimer.txt", col.names = T, row.names = T, sep = "\t", quote = F)

## MA plot
jpeg("res_DESeq_Alzheimer_MA.jpg")
plotMA(res_DESeq)
dev.off()

## Volcano plot
jpeg("res_DESeq_Alzheimer_volcano.jpg")
with(res_DESeq, plot(log2FoldChange, -log10(pvalue), pch = 16, cex = 0.2))
with(res_DESeq, points(log2FoldChange[padj < 0.05], -log10(pvalue)[padj < 0.05], pch = 16, col = "red", cex = 0.6))
abline(0, 0)
dev.off()

## Pvalue histogram
jpeg("res_DESeq_Alzheimer_histogram.jpg")
hist(res_DESeq$pvalue)
dev.off()


##############
# limma-voom #
##############

setwd(base_dir)

## load RNAseq data for limma-voom analysis (tximeta manual)
txi <- tximeta(
    sampleTable,
    type = "kallisto",
    skipMeta = TRUE,
    txOut = FALSE,
    tx2gene = tx2gene,
    ignoreTxVersion = TRUE,
    ignoreAfterBar = TRUE,
    countsFromAbundance = "lengthScaledTPM" # limma expects already transcript-length normalized counts instead of raw counts
)

# Make a directory for the limma-voom analysis
dir.create("limma_voom")
setwd(file.path(base_dir, "limma_voom"))

y <- DGEList(assays(txi)$counts, group = txi$group)

## Filtering
keep <- filterByExpr(y, group = y$samples$group)
y <- y[keep, , keep.lib.sizes = FALSE]
print(summary(keep))

## Calculate TMM normalisation factors
y <- calcNormFactors(y)

## Make design
group_voom <- factor(y$sample$group, levels = c("Control", "Alzheimer"))
# define your levels with the control group first, then the case group!!
design <- model.matrix(~group_voom)
rownames(design) <- colnames(y)
colnames(design) <- c("Control", "AlzheimervsControl")
print(design)

## Differential expression analysis
jpeg("voom_Alzheimer.jpg")
v <- voom(y, design, plot = TRUE)
dev.off()

fit_limma <- lmFit(v, design)
fit_limma <- eBayes(fit_limma)
res_limma <- topTable(fit_limma, coef = "AlzheimervsControl", number = Inf)

print(head(res_limma))
cat("Significant DE genes (adj.P.Val < 0.05):", sum(res_limma$adj.P.Val < 0.05), "\n")

## Annotate results with gene symbols
anno_limma <- annotation
anno_limma$ensembl_transcript_id <- NULL # remove transcript IDs
anno_limma <- unique(anno_limma) # remove duplicate rows

# create an index which matches limma output Ids to annotation IDs
ix <- match(rownames(res_limma), anno_limma$ensembl_gene_id)

res_limma$Ensembl_ID <- anno_limma$ensembl_gene_id[ix] # add ensemble ID to edgeR output
res_limma$Gene_Symbol <- anno_limma$hgnc_symbol[ix] # add gene symbol to edgeR output
print(head(res_limma))

## save results
write.table(res_limma, file = "res_limma_Alzheimer.txt", col.names = T, row.names = T, sep = "\t", quote = F)

## MA plot
jpeg("res_limma_Alzheimer_MA.jpg")
limma::plotMA(fit_limma)
dev.off()

## Volcano plot
jpeg("res_limma_Alzheimer_volcano.jpg")
limma::volcanoplot(fit_limma, coef = 2)
dev.off()

## Pvalue histogram
jpeg("res_limma_Alzheimer_histogram.jpg")
hist(res_limma$P.Value)
dev.off()

## Comparison results
######################

## Top results for all three analyses
print(head(res_edgeR, 10))
print(head(res_DESeq, 10))
print(head(res_limma, 10))
