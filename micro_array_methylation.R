setwd("/Users/romainliefferinckx/RProjects/AHTA-Project-1")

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

# OKKKKKKKKKKKKK
# OKKKKKKKKKKKKK
# OKKKKKKKKKKKKK


## Quality Control on raw data
####################

# Run the function
rawQCplot(rgset = fibromethyl_RG, methylset = fibromethyl_raw, filename = "RawQC.jpg")


## Filtering

# Quality control function
fibromethyl_QC <- QCinfo(fibromethyl_RG)

names(fibromethyl_QC)
length(fibromethyl_QC$badsample) # bad quality samples
length(fibromethyl_QC$outlier_sample) # outlier samples
length(fibromethyl_QC$badCpG) # bad quality probes

# NA probes
NA_CpGs <- is.na(rowSums(getB(fibromethyl_raw))) # using rowSums is more computationally efficient
sum(NA_CpGs)

NA_CpGs <- names(NA_CpGs)[NA_CpGs]


## Preprocessing
####################

## Background correction & dye-bias correction & filtering

?preprocessENmix

fibromethyl_BC <- preprocessENmix(
    fibromethyl_RG, # RGChannelSetExtended object
    bgParaEst = "oob", # background correction method
    dyeCorr = "RELIC", # dye-bias correction method
    QCinfo = fibromethyl_QC, # QC object
    exQCsample = TRUE, # exclude bad quality and outlier samples?
    exQCcpg = TRUE, # exclude bad quality probes?
    exSample = NULL, # exclude additional samples
    exCpG = NA_CpGs # exclude additional probes (e.g. NA probes)
)

## Normalisation

?norm.quantile

fibromethyl_N <- norm.quantile(fibromethyl_BC, method = "quantile2")
# quantile2 normalizes the combined set of M & U intensities to avoid bias

## Quality Control on preprocessed data
####################

# Run the function
preproQCplot(methylset, filename = "PreProQC.jpg")


## Differential methylation analysis
####################

## Turn categorical variables into factors
celltype <- factor(pData(fibromethyl_N)$Origin, levels = c("NAF", "CAF"))
# define your levels with the control group first, then the case group!!

## Fit a linear model on the M-values
design <- model.matrix(~celltype)
colnames(design) <- c("Normal", "TumorvsNormal")
fit <- lmFit(getM(fibromethyl_N), design)

## Limma: moderation
fit2 <- eBayes(fit2) # more robust variance estimates

# DM results
LIMMAout <- topTable(fit2, coef = "TumorvsNormal", adjust = "BH", number = Inf)
head(LIMMAout)
sum(LIMMAout$adj.P.Val < 0.05)

## QC of results

# Volcano plot
jpeg("Volcanoplot.jpg")
volcanoplot(fit2, coef = "TumorvsNormal")
dev.off()

# MA plot
jpeg("MAplot.jpg")
limma::plotMA(fit2, coef = "TumorvsNormal")
dev.off()

# p-value histogram
jpeg("Phist.jpg")
hist(x = LIMMAout$P.Value)
dev.off()

## Check methylation for top results

# Check M-values for top results
getM(fibromethyl_N)[rownames(head(LIMMAout)), ]

# Check beta-values for top results
getB(fibromethyl_N)[rownames(head(LIMMAout)), ]

# Add the mean betas of the CAF and NAF group, and their absolute difference
LIMMAout$normalBeta <- rowMeans(getB(fibromethyl_N)[rownames(LIMMAout), pData(fibromethyl_N)$Origin == "NAF"])
LIMMAout$tumorBeta <- rowMeans(getB(fibromethyl_N)[rownames(LIMMAout), pData(fibromethyl_N)$Origin == "CAF"])
LIMMAout$deltaBeta <- LIMMAout$tumorB - LIMMAout$normalB
head(LIMMAout)
sum(LIMMAout$adj.P.Val < 0.05 & abs(LIMMAout$deltaBeta) > 0.05)


## Annotation
####################

## Load annotation
anno <- getAnnotation(fibromethyl_N)
head(anno)

## Check whether all CpGs are present in both sets and that there are no multiple annotations per CpGs
dim(anno)
dim(LIMMAout)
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

# remove CpGs with no gene annotation
LIMMAout_gene <- LIMMAout[LIMMAout$Gene_ID != "" & !is.na(LIMMAout$Gene_ID), ]

# Save CpG rownames (otherwise these are removed in the next step)
LIMMAout_gene$CpG <- rownames(LIMMAout_gene)

# Separate CpGs with multiple genes/features (this takes a while to run)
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

# Select the most interesting columns
LIMMAout_gene <- LIMMAout_gene[, c(15, 12, 13, 14, 1, 5, 7, 8, 9)]

head(LIMMAout_gene)

## Number of DM genes
sum(LIMMAout$adj.P.Val < 0.05)
length(unique(LIMMAout_gene$Gene_ID))
length(unique(LIMMAout_gene$Gene_ID[LIMMAout_gene$adj.P.Val < 0.05]))
length(unique(LIMMAout_gene$Gene_ID[LIMMAout_gene$adj.P.Val < 0.05 & abs(LIMMAout_gene$deltaBeta) > 0.05]))

## Look for multiple CpGs in the same gene undergoing similar methylation differences
topgenes <- unique(LIMMAout_gene$Gene_ID)[1:10] # ten most significant genes
for (gene in topgenes) {
    LIMMAout_subset <-
        LIMMAout_gene[(LIMMAout_gene$Gene_ID == gene) &
            (LIMMAout_gene$adj.P.Val < 0.05) &
            (abs(LIMMAout_gene$deltaBeta) > 0.05), ]
    print(LIMMAout_subset)
}

## Look for multiple CpGs in promoter regions undergoing similar methylation differences
LIMMAout_prom <- LIMMAout_gene[grepl("TSS|1stExon", LIMMAout_gene$CpG_Feature), ]
topgenes_prom <- unique(LIMMAout_prom$Gene_ID)[1:10]
for (gene in topgenes_prom) {
    LIMMAout_subset <-
        LIMMAout_prom[(LIMMAout_prom$Gene_ID == gene) &
            (LIMMAout_prom$adj.P.Val < 0.05) &
            (abs(LIMMAout_prom$deltaBeta) > 0.05), ]
    print(LIMMAout_subset)
}
