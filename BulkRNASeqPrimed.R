#### Clean version of BulkRNA-seq, just showing parts used in final analysis

library('DESeq2')
library(tidyverse)
library('apeglm')
library(EnhancedVolcano)
library(ggpubr)
library(enrichplot)

# Read in count data
Counts <- read.csv('/Users/smithg/Library/CloudStorage/OneDrive-BABRAHAM/Side Quests/PRIMED/Figures/Figure 3/BulkMemRNA-seq/CountsTable.csv')

#Read in metadata
Sample_info <- read.csv('/Users/smithg/Library/CloudStorage/OneDrive-BABRAHAM/Side Quests/PRIMED/Figures/Figure 3/BulkMemRNA-seq/sample_info_full.csv')
# Turn rownames in sample_info into the sample name specified in column 1
rownames(Sample_info) <- Sample_info[,1]
Sample_info <- Sample_info[c(1:7),]

#rownames have to be unique for future analysis. Repeats will have a .1 suffix.
rownames(Counts) <- make.unique(as.character(Counts[,1]))
Counts <- Counts[,-1]

Counts_Filt <- Counts[,c(12:18)]

# Check
dim(Counts_Filt)
#Checking column names and rownames match between the two datasets
# matching in both presence and order
all(colnames(Counts_Filt) %in% rownames(Sample_info))
all(colnames(Counts_Filt) == rownames(Sample_info))
Sample_info$Replicate <- factor(Sample_info$Replicate)


#Removing genes with minimum 2 conditions below 200 reads
# Define filter: at least 3 samples have counts >= 200
smallestgroupsize <- 3
keep <- rowSums(Counts_Filt >= 200) >= smallestgroupsize

# Check how many are kept / removed
sum(keep)
sum(!keep)

# Filter the raw counts matrix
Counts_filtered <- Counts_Filt[keep, ]
Counts_filtered[is.na(Counts_filtered)] <- 0


# Total reads for each gene across all samples
gene_totals <- rowSums(Counts_filtered)

# Get the 7,500 genes with the highest total counts
top_genes <- order(gene_totals, decreasing = TRUE)[1:7500]

# Keep only those genes
Counts_filtered <- Counts_filtered[top_genes, ]









#Turn the counts data into a differential expression analysis with Pval and LFC
#~ Replicate + Treatment accounts for batch effects between donors by saying, 
# we will test treatment difference given replicates are the same
dds <- DESeqDataSetFromMatrix(countData = Counts_filtered,
                              colData = Sample_info,
                              design = ~ Replicate + Treatment)




# Determining reference and making conditions factors for comparison
dds$Treatment <- factor(dds$Treatment, levels = c('Primary','Secondary'))
dds$Treatment <- relevel(dds$Treatment, ref = 'Primary')


#Run DESeq and contrast
ddskept <- DESeq(dds)
PrimvsSec <- results(ddskept, contrast=c('Treatment', 'Secondary', 'Primary'))

write.csv(
  as.data.frame(PrimvsSec),
  file = "PrimvsSec.csv"
)


#order based on adjusted P-value
ResOrdered <- PrimvsSec[order(PrimvsSec$padj),]

##########
res <- PrimvsSec

resOrdered <- res[order(res$pvalue),]

# get results that are significant only
res05 <- results(ddskept, alpha = 0.05)

summary(res05)
plotMA(res05, ylim = c(-2,2))


####### Heatmaps 
library(pheatmap)

# Ensure size factors exist
dds_SF <- estimateSizeFactors(ddskept)
norm_counts <- counts(dds_SF, normalized = TRUE)

# Variance-stabilizing transform
vsd <- vst(dds, blind = FALSE)

vst_counts <- assay(vsd)

# Select top 20 genes by fold change
topGenes <- rownames(res05)[order(res$log2FoldChange, decreasing = TRUE)][1:100]

# Optional: sample annotations (make sure condition/Replicate exist in colData)
annotation_df <- as.data.frame(colData(ddskept)[, c("Treatment", "Replicate")])
topGenes <- intersect(topGenes, rownames(vsd))
# Extract VST counts
mat <- assay(vsd)

# Subset to top genes
mat_top <- mat[topGenes, ]

# Scale rows to z-scores
mat_scaled <- t(scale(t(mat)))

genes_to_plot <- c(
  "Tcf7",
  "Eomes",
  "Il2rb",
  "Fas",
  "Ly6a",
  "Cxcr3",
  "Bcl2",
  'Gzmb',
  'Zeb2',
  'Prdm1',
  'Il2ra'
)


norm_counts_subset <- mat[
  rownames(mat) %in% genes_to_plot,
]


# Scale rows to z-scores
norm_counts_scale <- t(scale(t(norm_counts_subset)))

# Plot heatmap of scaled expression
heatmap <- pheatmap(
  (norm_counts_subset),
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  show_rownames = TRUE
)


ggsave("GSEA.svg", plot = p, device = svglite, width = 8, height = 6)

ggsave(
  filename = '/Users/smithg/Library/CloudStorage/OneDrive-BABRAHAM/Side Quests/PRIMED/Supplementary Figs/Fig3/heatmap.pdf',
  plot = heatmap,
  width = 10,
  height = 6
)

######## Volcano plotting #############
library('RColorBrewer')

# Compute sample distances
sampleDists <- dist(t(assay(vsd)))
sampleDistMatrix <- as.matrix(sampleDists)

# Define sample names
sampleNames <- paste(vsd$condition, vsd$Replicate, sep="-")
rownames(sampleDistMatrix) <- sampleNames
colnames(sampleDistMatrix) <- sampleNames

# Colors
colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

# Heatmap of distances
pheatmap(
  sampleDistMatrix,
  col = colors,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean"
)

# PCA plot
plotPCA(vsd, intgroup = c("Treatment"))



# Identifying interesting values based on LFC and adjusted pvalue
keyvals <- ifelse(
  PrimvsSec$log2FoldChange < -0.0 & PrimvsSec$padj < 0.05, '#00a9b7bf',
  ifelse(PrimvsSec$log2FoldChange > 0.0 & PrimvsSec$padj < 0.05, '#fe6affff',
         'lightgrey')
)

keyvals[is.na(keyvals)] <- 'lightgrey'
names(keyvals)[keyvals == '#fe6affff'] <- 'TICA UP'
names(keyvals)[keyvals == 'lightgrey'] <- 'NS'
names(keyvals)[keyvals == '#00a9b7bf'] <- 'TICA DOWN'

# Get top 15 gene names by absolute log2FoldChange
top <- rownames(PrimvsSec)[
  !is.na(PrimvsSec$padj) &
    PrimvsSec$padj < 0.05
]

top <- top[
  order(
    abs(PrimvsSec[top, "log2FoldChange"]),
    decreasing = TRUE
  )
][1:30]

top <- c(
  "Tcf7",
  "Eomes",
  "Il2rb",
  "Fas",
  "Ly6a",
  "Cxcr3",
  "Bcl2"
)


EnhancedVolcano(
  PrimvsSec, 
  lab = rownames(PrimvsSec),
  x = 'log2FoldChange',
  y = 'pvalue', 
  selectLab = top,   # ADP/ATP translocator)),
  colCustom = keyvals,
  pCutoff = 0.0003,
  FCcutoff = 0.0,
  drawConnectors = TRUE,
  labSize = 4,
  pointSize = ,
  title = '',
  subtitle = '',
  # ylim = c(0, 50),
  xlim = c(-3, 3),
  gridlines.major = FALSE,
  gridlines.minor = FALSE,
  legendPosition = 'none',
  widthConnectors = 1,
  colAlpha = 0.9
)

PrimvsSec <- as.data.frame(PrimvsSec)
write.csv(PrimvsSec, '/Users/smithg/Library/CloudStorage/OneDrive-BABRAHAM/BI-Richardlab - Tcm_repeat_stimulation_paper/paper drafts and figures/RNA-DataSets/CD62LHigh_PrimvsSec.csv', row.names = FALSE)



#¢∞############# Heatmapping ###############

################### GO enrichment analysis using GSEA::enrichGO. ########################



#Then you can make a data set just for significantly upregulated genes like this: 
upreg <- rownames(res)[res$pvalue < 0.05 & res$log2FoldChange > 0.5] 

#Then you load your libraries: 
library(clusterProfiler)
library(org.Mm.eg.db)
library(GO.db)
library(AnnotationDbi)
library(ggplot2)
library(svglite)

#Then you do GSEA. Upregulated genes are used with significant genes in the background. Human database is loaded in
# BP = Biological processes

gsea <- enrichGO(
  gene = upreg,
  OrgDb = org.Mm.eg.db,
  keyType = "SYMBOL",
  ont = "BP",
  universe = rownames(res05),
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)


immune_terms <- as.list(GOBPOFFSPRING)[["GO:0002376"]]

immune_terms <- c(
  "GO:0002376",
  immune_terms
)


# Keep only immune-related GO terms

gsea@result <- gsea@result[
  gsea@result$ID %in% immune_terms,
]




# Simplify similar GO terms

gsea <- simplify(
  gsea,
  cutoff = 0.7,
  by = "p.adjust",
  select_fun = min
)


# Extract results as a dataframe

gsea_df <- as.data.frame(gsea)

# View the most significant terms
head(gsea_df)


# Dot plot

p <- dotplot(
  gsea,
  showCategory = 8
) +
  scale_colour_gradientn(
    colours = c("#00a9b7bf", "#fe6affff")
  ) +
  theme_classic() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(
      size = 12
    ),
    axis.text.y = element_text(
      size = 12
    ),
    axis.title = element_text(
      size = 14
    ),
    legend.title = element_text(
      size = 12
    ),
    legend.text = element_text(
      size = 11
    )
  )

barplot(gsea, showCategory =15)

ggsave("GSEA.svg", plot = p, device = svglite, width = 8, height = 6)
write.csv(gsea, "/Users/smithg/Library/CloudStorage/OneDrive-BABRAHAM/BI-Richardlab - Tcm_repeat_stimulation_paper/paper drafts and figures/RNA-DataSets/CD62LHigh_PrimvsSec.csv", row.names = FALSE)








######## Plotting individual genes

vst_counts <- assay(vsd)

counts <- vst_counts

counts <- as.data.frame(counts)
counts$Gene <- rownames(counts)

my_comparisons <- list(c('Primary', 'Secondary'))

Aff3 <- counts %>%
  filter(Gene %in% 'Aff3') %>%
  pivot_longer(
  cols = -Gene,
  names_to = "Sample_Replicate",
  values_to = "LogCounts"
) %>%
  separate(Sample_Replicate, into = c("Condition", "Replicate"), sep = "_", remove = TRUE)
 

Foxp1 <- counts %>%
  filter(Gene %in% 'Foxp1') %>%
  pivot_longer(
    cols = -Gene,
    names_to = "Sample_Replicate",
    values_to = "LogCounts"
  ) %>%
  separate(Sample_Replicate, into = c("Condition", "Replicate"), sep = "_", remove = TRUE)

Bach2 <- counts %>%
  filter(Gene %in% 'Bach2') %>%
  pivot_longer(
    cols = -Gene,
    names_to = "Sample_Replicate",
    values_to = "LogCounts"
  ) %>%
  separate(Sample_Replicate, into = c("Condition", "Replicate"), sep = "_", remove = TRUE)


Zeb2 <- counts %>%
  filter(Gene %in% 'Zeb2') %>%
  pivot_longer(
    cols = -Gene,
    names_to = "Sample_Replicate",
    values_to = "LogCounts"
  ) %>%
  separate(Sample_Replicate, into = c("Condition", "Replicate"), sep = "_", remove = TRUE)




plot <- ggplot(Aff3, aes(x = Condition, y = LogCounts)) + 
  geom_jitter(width = 0.15, size = 2.5, alpha = 0.6, color = 'darkgray') +
  stat_compare_means(
    comparisons = my_comparisons,
    method = 't.test',
    label = "p.format",
    size = 7.5,
    bracket.size = 1
  ) +
  ylim(9.25,14) +
  stat_summary(fun = mean,
               geom = 'crossbar',
               width = .1,
               color = 'black', 
               fatten = 2,
               show.legend = FALSE) +
  stat_summary(fun.data = mean_se,
               geom = "errorbar",
               width = 0.15,
               color = "black",
               linewidth = 1.3) +
  theme_pubr() 
  

ggsave(
  filename = '/Users/smithg/Library/CloudStorage/OneDrive-BABRAHAM/Side Quests/PRIMED/Figures/Figure 4/Cut and Tag/BulkAff3.pdf',
  plot = plot,
  width = 6,
  height = 9
)


ggsave(
  filename = 'Multi_label_Clust1_Pseudobulk.pdf',
  plot = p,
  width = 9,
  height = 6
)


ggsave(
  filename = 'Multi_label_Clust1_Pseudobulk.pdf',
  plot = p,
  width = 9,
  height = 6
)






#############
# Keep only those genes
Counts_filtered_Mat <- Counts_Filt
Counts_filtered_Mat <- as.matrix(Counts_filtered_Mat)
storage.mode(Counts_filtered_Mat) <- "numeric"


TFs <- read.csv('/Users/smithg/Library/CloudStorage/OneDrive-BABRAHAM/Side Quests/PRIMED/Figures/Figure 4/Mouse TFs.csv')
TF_Gene_Names <- TFs$X[-(1:6)]


Sums <- colSums(Counts_filtered_Mat, na.rm = TRUE)

Sumscpm <- Sums/1000000

Counts_Matrix_CPM <- Counts_filtered_Mat/Sumscpm
nrow(Counts_Matrix_CPM)

Counts_Matrix_CPM <- Counts_Matrix_CPM[
  rowSums(Counts_Matrix_CPM > 10) >= ncol(Counts_Matrix_CPM) / 2,
]

Overlapping_Genes_Bulk <- intersect(TF_Gene_Names, rownames(Counts_Matrix_CPM))
### Being lazy and running both environments at the same time so can instantly load in the sc overlap list.. should really save one and import
Combined_TFs <- union(Overlapping_Genes_Bulk, Overlapping_Genes_SC)


write.csv(
  data.frame(Gene_Name = Overlapping_Genes_Bulk),
  "/Users/smithg/Library/CloudStorage/OneDrive-BABRAHAM/Side Quests/PRIMED/Figures/Figure 4/Combined_TFs",
  row.names = FALSE
)


