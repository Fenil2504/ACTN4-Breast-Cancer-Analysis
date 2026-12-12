#### Download and prepare TCGA-BRCA STAR counts using TCGAbiolinks

#### 1. Load required libraries

library(TCGAbiolinks)
library(SummarizedExperiment)


#### 2. Define directories

gdc_dir <- "/data1/fenilparmar/data2/Stagewise/GDCdata"

output_dir <- "/data1/fenilparmar/data2/Stagewise/BRCA_NLS_Analysis"

dir.create(gdc_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)


#### 3. Query TCGA-BRCA STAR Counts from GDC

query_brca <- GDCquery(
  project = "TCGA-BRCA",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  sample.type = c("Primary Tumor", "Solid Tissue Normal")
)

#### Inspect query results

results_brca <- getResults(query_brca)

cat("Number of files:", nrow(results_brca), "\n")
print(table(results_brca$sample_type, useNA = "ifany"))


#### 4. Download TCGA-BRCA STAR Counts

GDCdownload(
  query = query_brca,
  method = "api",
  directory = gdc_dir,
  files.per.chunk = 20
)


#### 5. Prepare the SummarizedExperiment object

data_brca <- GDCprepare(
  query = query_brca,
  directory = gdc_dir
)


#### 6. Verify the prepared expression object

print(class(data_brca))
print(dim(data_brca))
print(assayNames(data_brca))

print(table(
  colData(data_brca)$sample_type,
  useNA = "ifany"
))


#### 7. Save the prepared TCGA-BRCA expression object

saveRDS(
  data_brca,
  file = file.path(output_dir, "TCGA_BRCA_STAR_counts.rds"),
  compress = FALSE
)


#### TCGA-BRCA: ACTN4 expression and NLS signature analysis

#### 1. Load libraries and TCGA-BRCA expression object
library(DESeq2)
library(dplyr)
library(ggplot2)

data_brca <- readRDS(
  "/data1/fenilparmar/data2/Stagewise/BRCA_NLS_Analysis/TCGA_BRCA_STAR_counts.rds"
)

meta_brca <- as.data.frame(colData(data_brca))


#### 2. Reconstruct normalized gene expression matrix

#### Extract unstranded raw counts and gene annotations

raw_counts <- assay(data_brca, "unstranded")

gene_symbols <- as.character(
  rowData(data_brca)$gene_name
)

#### Retain valid Ensembl gene IDs and annotated genes

valid_genes <- grepl("^ENSG[0-9]+", rownames(raw_counts)) &
  !is.na(gene_symbols) &
  nzchar(gene_symbols)

raw_counts <- raw_counts[valid_genes, , drop = FALSE]
gene_symbols <- gene_symbols[valid_genes]

#### Remove genes with zero counts across all samples

keep_genes <- rowSums(raw_counts) > 0

raw_counts <- round(
  raw_counts[keep_genes, , drop = FALSE]
)

gene_symbols <- gene_symbols[keep_genes]

#### Perform DESeq2 size-factor normalization

dds <- DESeqDataSetFromMatrix(
  countData = raw_counts,
  colData = meta_brca,
  design = ~ 1
)

dds <- estimateSizeFactors(dds)

norm_counts <- counts(
  dds,
  normalized = TRUE
)

#### Aggregate normalized counts by gene symbol

norm_expr <- rowsum(
  norm_counts,
  group = gene_symbols,
  reorder = FALSE
)

#### 3. Define sample groups and select one sample per patient

meta_groups <- meta_brca

meta_groups$Sample_ID <- rownames(meta_groups)

meta_groups$Patient_ID <- substr(
  meta_groups$sample_submitter_id,
  1,
  12
)

#### Assign sample groups

meta_groups$Group <- NA_character_

meta_groups$Group[
  meta_groups$sample_type == "Solid Tissue Normal"
] <- "Normal"

meta_groups$Group[
  meta_groups$sample_type == "Primary Tumor" &
    meta_groups$paper_BRCA_Subtype_PAM50 %in% c("LumA", "LumB")
] <- "Luminal"

meta_groups$Group[
  meta_groups$sample_type == "Primary Tumor" &
    meta_groups$paper_BRCA_Subtype_PAM50 == "Her2"
] <- "HER2"

meta_groups$Group[
  meta_groups$sample_type == "Primary Tumor" &
    meta_groups$paper_BRCA_Subtype_PAM50 == "Basal"
] <- "Basal"

#### Retain samples belonging to the four groups

meta_groups <- meta_groups[
  !is.na(meta_groups$Group),
  ,
  drop = FALSE
]

#### Prioritize primary tumor samples and retain one sample per patient per group

meta_groups$Sample_priority <- ifelse(
  grepl("-01A$", meta_groups$sample_submitter_id),
  1,
  2
)

meta_groups <- meta_groups %>%
  arrange(
    Group,
    Patient_ID,
    Sample_priority,
    Sample_ID
  ) %>%
  distinct(
    Group,
    Patient_ID,
    .keep_all = TRUE
  )

#### Retain samples present in the expression matrix

meta_groups <- meta_groups[
  meta_groups$Sample_ID %in% colnames(norm_expr),
  ,
  drop = FALSE
]

#### Set the group order

group_levels <- c(
  "Normal",
  "Luminal",
  "HER2",
  "Basal"
)

meta_groups$Group <- factor(
  meta_groups$Group,
  levels = group_levels
)

#### Check sample distribution

print(table(meta_groups$Group))

stopifnot(
  all(meta_groups$Sample_ID %in% colnames(norm_expr))
)


#### 4. Calculate ACTN4 expression and NLS signature scores

#### Extract normalized expression for selected samples

expr_groups <- norm_expr[
  ,
  meta_groups$Sample_ID,
  drop = FALSE
]

stopifnot(
  identical(colnames(expr_groups), meta_groups$Sample_ID)
)

#### Calculate ACTN4 expression

ACTN4_expression <- log2(
  as.numeric(expr_groups["ACTN4", ]) + 1
)

#### Define the original 51-gene NLS signature

NLS_ACTN4_genes <- c(
  "ACTN1", "BCAR1", "PTK2B", "RHOC", "SRC",
  "ARPC1B", "PTPN12", "ITGA6", "ITGB6", "LAMC2",
  "LAMA5", "TGFBI", "PCDH1", "TNFRSF11B", "SNAI1",
  "MMP3", "LY6K", "VEGFA", "BMP2", "TIMP1",
  "SAA1", "SAA2", "POU5F1", "TCF7L2", "FZD1",
  "HES1", "MYC", "LGR5", "CD44", "CCND1",
  "CDK6", "NAPRT", "CA2", "DGAT2", "BHLHE41",
  "NDUFC2", "ATP1B1", "LGR6", "PLA2G7", "SERPINB7",
  "IL27RA", "C19orf57", "SAA4", "KRT15", "PON3",
  "CBLC", "LPAR5", "BCAR3", "CASP1", "PRSS8",
  "GGT7"
)

#### Calculate gene-wise Z-scores and mean NLS signature score

calculate_signature <- function(genes, expr) {
  
  available <- intersect(genes, rownames(expr))
  
  missing <- setdiff(genes, available)
  
  expr_log <- log2(
    expr[available, , drop = FALSE] + 1
  )
  
  gene_sd <- apply(expr_log, 1, sd)
  
  expr_log <- expr_log[
    is.finite(gene_sd) & gene_sd > 0,
    ,
    drop = FALSE
  ]
  
  z <- t(scale(t(expr_log)))
  
  list(
    score = colMeans(z),
    genes_used = rownames(z),
    genes_missing = missing
  )
}

NLS_groups <- calculate_signature(
  NLS_ACTN4_genes,
  expr_groups
)

#### Combine expression scores and sample metadata

group_scores <- data.frame(
  Sample_ID = colnames(expr_groups),
  Patient_ID = meta_groups$Patient_ID,
  Group = meta_groups$Group,
  ACTN4_expression = as.numeric(ACTN4_expression),
  NLS_score = as.numeric(
    NLS_groups$score[colnames(expr_groups)]
  )
)

group_scores$Group <- factor(
  group_scores$Group,
  levels = group_levels
)

#### Verify signature calculation and final sample counts

cat("NLS signature genes:", length(NLS_ACTN4_genes), "\n")
cat("Genes used for scoring:", length(NLS_groups$genes_used), "\n")
cat("Missing genes:", length(NLS_groups$genes_missing), "\n")

print(table(group_scores$Group))

stopifnot(
  all(!is.na(group_scores$ACTN4_expression)),
  all(!is.na(group_scores$NLS_score))
)


#### 5. Visualize ACTN4 expression and NLS signature across groups

#### Define group colours

group_colors <- c(
  "Normal" = "#00A878",
  "Luminal" = "#D9A441",
  "HER2" = "#7A5195",
  "Basal" = "#B71C1C"
)

#### Generate group-wise boxplots

make_group_plot <- function(data, yvar, plot_title, y_label) {
  
  ggplot(
    data,
    aes(x = Group, y = .data[[yvar]], fill = Group)
  ) +
    geom_boxplot(
      width = 0.58,
      linewidth = 0.65,
      outlier.shape = NA,
      color = "#333333"
    ) +
    scale_fill_manual(
      values = group_colors,
      drop = FALSE
    ) +
    labs(
      title = plot_title,
      x = NULL,
      y = y_label
    ) +
    theme_classic(base_size = 14) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = 16,
        color = "black"
      ),
      axis.title.y = element_text(
        face = "bold",
        size = 13
      ),
      axis.text.x = element_text(
        color = "black",
        size = 12
      ),
      axis.text.y = element_text(
        color = "black",
        size = 11
      ),
      legend.position = "none",
      plot.margin = margin(12, 14, 12, 12)
    )
}

####ACTN4 expression across breast cancer groups

p_ACTN4_groups <- make_group_plot(
  group_scores,
  "ACTN4_expression",
  "ACTN4 expression across breast cancer groups",
  "ACTN4 expression (log2 normalized counts + 1)"
)

print(p_ACTN4_groups)

#### NLS signature across breast cancer groups

p_NLS_groups <- make_group_plot(
  group_scores,
  "NLS_score",
  "NLS signature across breast cancer groups",
  "Mean gene-wise Z-score"
)

print(p_NLS_groups)


#### Statistical significance: Normal vs breast cancer subtypes

comparisons <- c("Luminal", "HER2", "Basal")

#### ACTN4 expression

ACTN4_stats <- data.frame(
  Comparison = comparisons,
  p_value = sapply(comparisons, function(grp) {
    wilcox.test(
      ACTN4_expression ~ Group,
      data = group_scores %>%
        dplyr::filter(Group %in% c("Normal", grp)),
      exact = FALSE
    )$p.value
  })
)

ACTN4_stats$p_adj <- p.adjust(ACTN4_stats$p_value, method = "BH")

print(ACTN4_stats)


#### NLS-ACTN4 signature

NLS_stats <- data.frame(
  Comparison = comparisons,
  p_value = sapply(comparisons, function(grp) {
    wilcox.test(
      NLS_score ~ Group,
      data = group_scores %>%
        dplyr::filter(Group %in% c("Normal", grp)),
      exact = FALSE
    )$p.value
  })
)

NLS_stats$p_adj <- p.adjust(NLS_stats$p_value, method = "BH")

print(NLS_stats)

