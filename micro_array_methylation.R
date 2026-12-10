base_dir <- "/Users/romainliefferinckx/RProjects/AHTA-Project-1"
setwd(base_dir)

# BiocManager::install('minfi', update = F)
# BiocManager::install('ENmix', update = F)
# BiocManager::install('IlluminaHumanMethylation450kanno.ilmn12.hg19', update = F)
# BiocManager::install('IlluminaHumanMethylation450kmanifest', update = F)
# BiocManager::install('dplyr', update = F)
# BiocManager::install('tidyr', update = F)

source("utils.R")

## Import Data
####################

## Load the phenotypic annotation data
pheno <- read.table("Infinium450K_Data/Phenotypic_Data_Infinium.txt", header = T, sep = "\t")

## Load the Infinium data
methylation_RG <- read.metharray.exp("Infinium450K_Data", extended = TRUE)

## Match the sample names to the phenotypic sample IDs (first 10 characters)
sampleNames(methylation_RG) <- substr(sampleNames(methylation_RG), 1, 10)

## Reorder the phenotypic data to match the order of the samples in the minfi
pheno <- pheno[match(sampleNames(methylation_RG), pheno$SampleID), ]

# Make sure that they are in the same order!
all(sampleNames(methylation_RG) == pheno$SampleID)

## Add the phenotypic annotation to the methylation_RG object
rownames(pheno) <- pheno$SampleID
pData(methylation_RG) <- DataFrame(pheno)

## Take a look at your data
print(methylation_RG)

# print(class(methylation_RG)) # object type (RGChannelSetExtended)
# print(dim(methylation_RG)) # rows: probes, cols: samples
# print(sampleNames(methylation_RG)) # or colnames(methylation_RG),  sample IDs
# print(head(featureNames(methylation_RG))) # or rownames(methylation_RG), probe IDs
# print(pData(methylation_RG)) # phenotypic data
# print(head(getAnnotation(methylation_RG))) # probe/gene annotation data
# print(annotation(methylation_RG)) # type of microarray
# print(assays(methylation_RG)) # available numeric data

# print(head(getRed(methylation_RG))) # red intensities
# print(head(getGreen(methylation_RG))) # green intensities
# print(head(getNBeads(methylation_RG))) # number of beads on the array

## Change sample names
sampleNames(methylation_RG) <- paste(sampleNames(methylation_RG), pData(methylation_RG)$Diagnosis, sep = "_")

## Take a look at the subset of the data
print(sampleNames(methylation_RG))
print(dim(methylation_RG))
print(pData(methylation_RG))

## Convert RGChannelSetExtended to MethylSet (no preprocessing)
methylation_raw <- preprocessRaw(methylation_RG)

## Take a look at the MethylSet
# print(methylation_raw)
# print(class(methylation_raw)) # object type (MethylSet)
# print(dim(methylation_raw)) # rows: CpGs, cols: samples
# print(sampleNames(methylation_raw)) # or colnames(methylation_raw),  sample IDs
# print(head(featureNames(methylation_raw))) # or rownames(methylation_raw), CpG IDs
# print(pData(methylation_raw)) # phenotypic data
# print(head(getAnnotation(methylation_raw))) # probe/gene annotation data
# print(annotation(methylation_raw)) # type of microarray
# print(assays(methylation_raw)) # available numeric data
# print(head(getMeth(methylation_raw))) # methylated intensities
# print(head(getUnmeth(methylation_raw))) # unmethylated intensities

# ## Take a look at the raw M- and beta-values
# print(head(getB(methylation_raw, offset = 100))) # offset is 100 by default
# print(head(getM(methylation_raw, offset = 1))) # offset is 1 by default


## Quality Control on raw data
####################
rawQCplot(rgset = methylation_RG, methylset = methylation_raw, filename = "RawQC.jpg")


## Filtering

# Quality control function
methylation_QC <- QCinfo(methylation_RG)

names(methylation_QC)
length(methylation_QC$badsample) # bad quality samples
length(methylation_QC$outlier_sample) # outlier samples
length(methylation_QC$badCpG) # bad quality probes

# NA probes
NA_CpGs <- is.na(rowSums(getB(methylation_raw))) # using rowSums is more computationally efficient
sum(NA_CpGs)

NA_CpGs <- names(NA_CpGs)[NA_CpGs]


## Preprocessing
####################

## Background correction & dye-bias correction & filtering

methylation_BC <- preprocessENmix(
    methylation_RG, # RGChannelSetExtended object
    bgParaEst = "oob", # background correction method
    dyeCorr = "RELIC", # dye-bias correction method
    QCinfo = methylation_QC, # QC object
    exQCsample = TRUE, # exclude bad quality and outlier samples?
    exQCcpg = TRUE, # exclude bad quality probes?
    exSample = NULL, # exclude additional samples
    exCpG = NA_CpGs # exclude additional probes (e.g. NA probes)
)

## Normalisation
# quantile2 normalizes the combined set of M & U intensities to avoid bias
methylation_N <- norm.quantile(methylation_BC, method = "quantile2")

betas_norm <- getB(methylation_N)
M_norm <- getM(methylation_N)

## Quality Control on preprocessed data
preproQCplot(methylation_N, filename = "PreProQC.jpg")

## Differential methylation analysis
####################

# Align clinical metadata with the retained samples in M_norm
pheno_clean <- as.data.frame(pData(methylation_N))
pheno_clean <- pheno_clean[colnames(M_norm), ]
stopifnot(all(colnames(M_norm) == rownames(pheno_clean)))

# Check retained sample counts per diagnostic group
print(table(pheno_clean$Diagnosis))

# Set reference level ("Control") and format covariates
pheno_clean$Diagnosis <- factor(pheno_clean$Diagnosis, levels = c("Control", "Alzheimer"))
pheno_clean$Gender <- factor(pheno_clean$Gender)
pheno_clean$Age_centered <- pheno_clean$Age - mean(pheno_clean$Age, na.rm = TRUE) # define your levels with the control group first, then the case group!!

# Design matrix adjusting for gender and centered age
design <- model.matrix(~ Diagnosis + Gender + Age_centered, data = pheno_clean)
colnames(design)[colnames(design) == "DiagnosisAlzheimer"] <- "AlzheimervsControl"

# Sample weights, linear fit on M-values, and empirical Bayes moderation
weights <- arrayWeights(M_norm, design = design)
fit <- lmFit(M_norm, design, weights = weights)
## Limma: moderation
fit2 <- eBayes(fit)

# DM results
LIMMAout <- topTable(fit2, coef = "AlzheimervsControl", adjust = "BH", number = Inf)

## Check methylation for top results
####################

# Check M-values for top results
print(getM(methylation_N)[rownames(head(LIMMAout)), ])
# Check beta-values for top results
print(getB(methylation_N)[rownames(head(LIMMAout)), ])


# Extract sample IDs per diagnostic group from the QC-aligned phenotype table
ctrl_samples <- rownames(pheno_clean)[pheno_clean$Diagnosis == "Control"]
ad_samples <- rownames(pheno_clean)[pheno_clean$Diagnosis == "Alzheimer"]

LIMMAout$controlBeta <- rowMeans(betas_norm[rownames(LIMMAout), ctrl_samples, drop = FALSE], na.rm = TRUE)
LIMMAout$alzheimerBeta <- rowMeans(betas_norm[rownames(LIMMAout), ad_samples, drop = FALSE], na.rm = TRUE)
LIMMAout$deltaBeta <- LIMMAout$alzheimerBeta - LIMMAout$controlBeta

print(head(LIMMAout))
# Significant DMPs with FDR < 0.05 and |deltaBeta| > 0.05
cat(
    "Significant DMPs (adj.P.Val < 0.05 & |deltaBeta| > 0.05):",
    sum(LIMMAout$adj.P.Val < 0.05 & abs(LIMMAout$deltaBeta) > 0.05, na.rm = TRUE), "\n"
)

## QC of results
# Volcano plot
jpeg("Volcanoplot.jpg")
volcanoplot(fit2, coef = "AlzheimervsControl")
dev.off()

# MA plot
jpeg("MAplot.jpg")
limma::plotMA(fit2, coef = "AlzheimervsControl")
dev.off()

# p-value histogram
jpeg("Phist.jpg")
hist(x = LIMMAout$P.Value)
dev.off()


## Annotation
####################
## Load annotation
anno <- getAnnotation(methylation_N)
print(head(anno))

## Check whether all CpGs are present in both sets and that there are no multiple annotations per CpGs
print(dim(anno))
print(dim(LIMMAout))
all(rownames(LIMMAout) %in% anno$Name)
all(anno$Name %in% rownames(LIMMAout))
sum(duplicated(anno$Name)) # 0 = no multiples

## Get matching indices based on CpG names
ix <- match(rownames(LIMMAout), anno$Name)
# match only returns the first match, not all matches (if multiple annotations are present)

## Add interesting annotation columns to limma output
colnames(anno)
LIMMAout$Chromosome <- anno[, "chr"][ix] # chromosome
LIMMAout$Position <- anno[, "pos"][ix] # genomic position
LIMMAout$Gene_ID <- anno[, "UCSC_RefGene_Name"][ix] # gene ID
LIMMAout$CpG_Feature <- anno[, "UCSC_RefGene_Group"][ix] # genomic feature location (promotor, body, intron, ...)
LIMMAout$CpG_Island <- anno[, "Relation_to_Island"][ix] # CpG island location (island, shelf, shore, open sea)
head(LIMMAout)


## Gene-level analysis
####################

## Summarize data on the gene level

# Remove CpGs with no gene annotation
LIMMAout_gene <- LIMMAout[LIMMAout$Gene_ID != "" & !is.na(LIMMAout$Gene_ID), ]

# Save CpG rownames (otherwise these are removed in the next step)
LIMMAout_gene$CpG <- rownames(LIMMAout_gene)

# Separate CpGs with multiple genes/features
LIMMAout_gene <- LIMMAout_gene %>%
    separate_rows(Gene_ID, CpG_Feature, CpG_Island, sep = ";") %>%
    distinct() %>%
    group_by(CpG, Gene_ID) %>%
    mutate(
        CpG_Feature = paste(unique(CpG_Feature), collapse = ";"),
        CpG_Island = paste(unique(CpG_Island), collapse = ";")
    ) %>%
    ungroup() %>%
    distinct() %>%
    as.data.frame()

# Select columns by name (safer than numeric indices)
LIMMAout_gene <- LIMMAout_gene[, c(
    "CpG", "Gene_ID", "CpG_Feature", "CpG_Island",
    "logFC", "P.Value", "adj.P.Val", "controlBeta", "alzheimerBeta", "deltaBeta"
)]

print(head(LIMMAout_gene))

## Number of DM probes and genes
cat("Significant probes (adj.P.Val < 0.05):", sum(LIMMAout$adj.P.Val < 0.05), "\n")
cat("Total annotated unique genes:", length(unique(LIMMAout_gene$Gene_ID)), "\n")
cat("DM genes (adj.P.Val < 0.05):", length(unique(LIMMAout_gene$Gene_ID[LIMMAout_gene$adj.P.Val < 0.05])), "\n")
cat(
    "DM genes (adj.P.Val < 0.05 & |deltaBeta| > 0.05):",
    length(unique(LIMMAout_gene$Gene_ID[LIMMAout_gene$adj.P.Val < 0.05 & abs(LIMMAout_gene$deltaBeta) > 0.05])), "\n"
)
cat(
    "Nominal DM genes (P.Value < 0.01 & |deltaBeta| > 0.05):",
    length(unique(LIMMAout_gene$Gene_ID[LIMMAout_gene$P.Value < 0.01 & abs(LIMMAout_gene$deltaBeta) > 0.05])), "\n"
)

## Look for multiple CpGs in the same gene undergoing similar methylation differences
topgenes <- unique(LIMMAout_gene$Gene_ID)[1:10]
for (gene in topgenes) {
    LIMMAout_subset <- LIMMAout_gene[
        (LIMMAout_gene$Gene_ID == gene) &
            (LIMMAout_gene$adj.P.Val < 0.05) &
            (abs(LIMMAout_gene$deltaBeta) > 0.05),
    ]
    if (nrow(LIMMAout_subset) > 0) {
        print(LIMMAout_subset)
    }
}

## Look for multiple CpGs in promoter regions undergoing similar methylation differences
LIMMAout_prom <- LIMMAout_gene[grepl("TSS|1stExon", LIMMAout_gene$CpG_Feature), ]
topgenes_prom <- unique(LIMMAout_prom$Gene_ID)[1:10]
for (gene in topgenes_prom) {
    LIMMAout_subset <- LIMMAout_prom[
        (LIMMAout_prom$Gene_ID == gene) &
            (LIMMAout_prom$adj.P.Val < 0.05) &
            (abs(LIMMAout_prom$deltaBeta) > 0.05),
    ]
    if (nrow(LIMMAout_subset) > 0) {
        print(LIMMAout_subset)
    }
}

## Look for multiple CpGs in promoter regions undergoing similar methylation differences
LIMMAout_prom <- LIMMAout_gene[grepl("TSS|1stExon", LIMMAout_gene$CpG_Feature), ]
topgenes_prom <- unique(LIMMAout_prom$Gene_ID)[1:10]
for (gene in topgenes_prom) {
    LIMMAout_subset <- LIMMAout_prom[
        (LIMMAout_prom$Gene_ID == gene) &
            (LIMMAout_prom$adj.P.Val < 0.05) &
            (abs(LIMMAout_prom$deltaBeta) > 0.05),
    ]
    if (nrow(LIMMAout_subset) > 0) {
        print(LIMMAout_subset)
    }
}

# Strict FDR hits (0 rows in n = 14 cohort)
print(kable(
    LIMMAout_gene[LIMMAout_gene$adj.P.Val < 0.05, ],
    digits = 4,
    row.names = FALSE,
    caption = "Differentially methylated probes/genes (adj.P.Val < 0.05)"
))

# Top exploratory nominal candidates for reporting / downstream analysis
top_nominal_gene <- head(
    LIMMAout_gene[
        !is.na(LIMMAout_gene$P.Value) &
            !is.na(LIMMAout_gene$deltaBeta) &
            LIMMAout_gene$P.Value < 0.01 &
            abs(LIMMAout_gene$deltaBeta) > 0.05,
    ],
    15
)

print(kable(
    top_nominal_gene,
    digits = 4,
    row.names = FALSE,
    caption = "Top exploratory gene-level methylation candidates (P.Value < 0.01 and |deltaBeta| > 0.05)"
))

## Export Results for Downstream / Multi-Omics Analysis
####################

out_dir <- "results_methylation"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Ensure CpG probe ID is stored as an explicit column in probe-level table
LIMMAout_export <- LIMMAout
LIMMAout_export$CpG <- rownames(LIMMAout_export)
LIMMAout_export <- LIMMAout_export[, c(
    "CpG", "Chromosome", "Position", "Gene_ID", "CpG_Feature", "CpG_Island",
    "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B",
    "controlBeta", "alzheimerBeta", "deltaBeta"
)]

saveRDS(LIMMAout_export, file = file.path(out_dir, "LIMMAout_probe_level.rds"))
saveRDS(LIMMAout_gene, file = file.path(out_dir, "LIMMAout_gene_level.rds"))
saveRDS(betas_norm, file = file.path(out_dir, "betas_norm_matrix.rds"))
saveRDS(M_norm, file = file.path(out_dir, "M_norm_matrix.rds"))
saveRDS(pheno_clean, file = file.path(out_dir, "pheno_clean.rds"))

write.table(
    LIMMAout_export,
    file = file.path(out_dir, "LIMMAout_probe_level.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

write.table(
    LIMMAout_gene,
    file = file.path(out_dir, "LIMMAout_gene_level.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

nominal_candidates <- LIMMAout_gene[
    !is.na(LIMMAout_gene$P.Value) &
        !is.na(LIMMAout_gene$deltaBeta) &
        LIMMAout_gene$P.Value < 0.01 &
        abs(LIMMAout_gene$deltaBeta) > 0.05,
]

write.table(
    nominal_candidates,
    file = file.path(out_dir, "nominal_DM_candidates_p0.01_dB0.05.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)
