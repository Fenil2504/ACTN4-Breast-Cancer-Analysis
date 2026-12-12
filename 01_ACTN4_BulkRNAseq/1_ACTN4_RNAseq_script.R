#### ACTN4 RNA-seq preprocessing and DESeq2 normalization

#### 1. Load required libraries

library(DESeq2)
library(tximport)
library(rtracklayer)


#### 2. Define input directories

gtf_file <- "/data1/fenilparmar/data2/DFU/refdata-gex-GRCh38-2020-A/genes/genes.gtf"

kallisto_dir <- "/data1/fenilparmar/data2/Sumon_data/RNAseq/kallisto"


#### 3. Define sample names and experimental conditions

sample_names <- c(
  "85-1", "85-2",
  "CTL1", "CTL2",
  "NES1", "NES2",
  "NLS1", "NLS2"
)

sampleTable <- data.frame(
  sample = sample_names,
  condition = factor(
    c(
      "KD_1", "KD_1",
      "WT", "WT",
      "NES", "NES",
      "NLS", "NLS"
    ),
    levels = c("WT", "KD_1", "NES", "NLS")
  )
)

rownames(sampleTable) <- sampleTable$sample


#### 4. Prepare transcript-to-gene mapping using GTF annotation

gtf <- rtracklayer::import(gtf_file)

tx2gene <- unique(
  data.frame(
    TXNAME = mcols(gtf)$transcript_id,
    GENEID = mcols(gtf)$gene_name
  )
)

tx2gene <- na.omit(tx2gene)

# Check transcript-to-gene mapping
head(tx2gene)

# Check selected genes
tx2gene[
  tx2gene$GENEID %in% c(
    "POU5F1", "MMP2", "MMP9", "SOX2",
    "NANOG", "YAP1", "CTNNB1", "VIM",
    "CD44", "ZEB1", "ITGB4", "ACTN4"
  ),
]


#### 5. Import Kallisto abundance files using tximport

files <- file.path(
  kallisto_dir,
  sample_names,
  "abundance.tsv"
)

names(files) <- sample_names

# Check that all abundance files are available
stopifnot(all(file.exists(files)))

txi <- tximport(
  files,
  type = "kallisto",
  tx2gene = tx2gene,
  ignoreTxVersion = TRUE
)

# Check imported count matrix
dim(txi$counts)
head(txi$counts)

# Confirm sample order
stopifnot(
  identical(colnames(txi$counts), sample_names)
)


#### 6. Construct DESeq2 dataset

dds <- DESeqDataSetFromTximport(
  txi = txi,
  colData = sampleTable,
  design = ~ condition
)

# Check initial DESeq2 object
dds


#### 7. Run DESeq2 normalization and differential expression analysis

dds <- DESeq(dds)

# Check final DESeq2 object
dds

# Check size factors
sizeFactors(dds)

# Check normalized counts
norm <- counts(
  dds,
  normalized = TRUE
)

dim(norm)
head(norm)


#### 8. Variance stabilizing transformation for quality assessment

vsd <- vst(
  dds,
  blind = FALSE
)

vsd_mat <- assay(vsd)


#### 9. Verify the final 8-sample DESeq2 object

colnames(dds)
table(dds$condition)

#### 10. Generate PCA for the 8 samples

pca_data <- plotPCA(
  vsd,
  intgroup = "condition",
  returnData = TRUE
)

percent_var <- round(
  100 * attr(pca_data, "percentVar"),
  1
)

pca_data$Sample <- rownames(pca_data)

pca_data$Condition <- factor(
  pca_data$group,
  levels = c("WT", "KD_1", "NES", "NLS"),
  labels = c("WT", "KD1", "NES", "NLS")
)


#### Plot PCA

ggplot(pca_data, aes(PC1, PC2, fill = Condition)) +
  geom_point(
    shape = 21,
    size = 4.5,
    color = "black",
    stroke = 0.8
  ) +
  scale_fill_manual(
    values = c(
      "WT"  = "#666666",
      "KD1" = "#0072B2",
      "NES" = "#009E73",
      "NLS" = "#D55E00"
    ),
    drop = TRUE
  ) +
  labs(
    x = paste0("PC1 (", percent_var[1], "%)"),
    y = paste0("PC2 (", percent_var[2], "%)")
  ) +
  theme_classic(base_size = 16) +
  theme(
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    legend.title = element_blank(),
    legend.text = element_text(size = 13),
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1)
  )


#### 11. Save the final 8-sample DESeq2 object

saveRDS(
  dds,
  file = "/data1/fenilparmar/data2/Sumon_data/RNAseq/Final_analysis_script_objects/Oct26_Script_object/ACTN4_DESeq2_normalized_8samples_dds.rds"
)




#### 1. Load the existing 8-sample DESeq2 object

library(DESeq2)

dds_KD1 <- readRDS(
  "/data1/fenilparmar/data2/Sumon_data/RNAseq/Final_analysis_script_objects/Oct26_Script_object/ACTN4_DESeq2_normalized_8samples_dds.rds"
)


#### 2. Verify samples and conditions

colnames(dds_KD1)

table(dds_KD1$condition)


#### 3. Set WT as reference

dds_KD1$condition <- relevel(
  dds_KD1$condition,
  ref = "WT"
)


#### 4. Extract the three original comparisons

res_KD1_WT <- results(
  dds_KD1,
  contrast = c("condition", "KD_1", "WT")
)

res_NLS_KD1 <- results(
  dds_KD1,
  contrast = c("condition", "NLS", "KD_1")
)

res_NES_KD1 <- results(
  dds_KD1,
  contrast = c("condition", "NES", "KD_1")
)


#### 5. Generate six gene sets using original strict criteria

KD_down <- rownames(res_KD1_WT)[
  !is.na(res_KD1_WT$padj) &
    res_KD1_WT$padj < 0.05 &
    res_KD1_WT$log2FoldChange < -0.5
]

KD_up <- rownames(res_KD1_WT)[
  !is.na(res_KD1_WT$padj) &
    res_KD1_WT$padj < 0.05 &
    res_KD1_WT$log2FoldChange > 0.5
]

NLS_up <- rownames(res_NLS_KD1)[
  !is.na(res_NLS_KD1$padj) &
    res_NLS_KD1$padj < 0.05 &
    res_NLS_KD1$log2FoldChange > 0.5
]

NLS_down <- rownames(res_NLS_KD1)[
  !is.na(res_NLS_KD1$padj) &
    res_NLS_KD1$padj < 0.05 &
    res_NLS_KD1$log2FoldChange < -0.5
]

NES_up <- rownames(res_NES_KD1)[
  !is.na(res_NES_KD1$padj) &
    res_NES_KD1$padj < 0.05 &
    res_NES_KD1$log2FoldChange > 0.5
]

NES_down <- rownames(res_NES_KD1)[
  !is.na(res_NES_KD1$padj) &
    res_NES_KD1$padj < 0.05 &
    res_NES_KD1$log2FoldChange < -0.5
]


#### 6. Verify gene counts

gene_count_summary <- data.frame(
  Comparison = c(
    "KD-DOWN", "KD-UP",
    "NLS-UP", "NLS-DOWN",
    "NES-UP", "NES-DOWN"
  ),
  Number_of_genes = c(
    length(KD_down), length(KD_up),
    length(NLS_up), length(NLS_down),
    length(NES_up), length(NES_down)
  )
)

print(gene_count_summary)


#### 7. Load plotting packages

library(ggVennDiagram)
library(ggplot2)


#### 8. Venn 1: KD-DOWN, NLS-UP and NES-UP

venn_down_up <- list(
  "KD-DOWN" = KD_down,
  "NLS-UP" = NLS_up,
  "NES-UP" = NES_up
)

p1 <- ggVennDiagram(
  venn_down_up,
  label = "count",
  label_alpha = 0
) +
  scale_fill_gradientn(
    colours = c(
      "#E5F5F0",
      "#66C2A5",
      "#F4A582",
      "#C85A71",
      "#9B8AC4",
      "#594477"
    )
  ) +
  labs(
    title = "KD-DOWN → NLS/NES-UP"
  ) +
  theme(
    plot.title = element_text(
      size = 20,
      face = "bold",
      hjust = 0.5,
      color = "#243447"
    ),
    legend.position = "none",
    text = element_text(color = "#243447")
  )

print(p1)


#### 9. Venn 2: KD-UP, NLS-DOWN and NES-DOWN

venn_up_down <- list(
  "KD-UP" = KD_up,
  "NLS-DOWN" = NLS_down,
  "NES-DOWN" = NES_down
)

p2 <- ggVennDiagram(
  venn_up_down,
  label = "count",
  label_alpha = 0
) +
  scale_fill_gradientn(
    colours = c(
      "#F5F1E8",
      "#C5D6E2",
      "#6689A5",
      "#173F5F"
    )
  ) +
  labs(
    title = "KD-UP → NLS/NES-DOWN"
  ) +
  theme(
    plot.title = element_text(
      size = 20,
      face = "bold",
      hjust = 0.5,
      color = "#243447"
    ),
    legend.position = "none",
    text = element_text(color = "#243447")
  )

print(p2)

