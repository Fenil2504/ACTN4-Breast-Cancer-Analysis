#### ACTN4 RNA-seq: GO-BP ENRICHMENT ANALYSIS
#### 8-sample DESeq2 dataset


#### 1. Load libraries and DESeq2 object

library(DESeq2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(dplyr)
library(ggplot2)

dds_KD1 <- readRDS(
  "/data1/fenilparmar/data2/Sumon_data/RNAseq/Final_analysis_script_objects/Oct26_Script_object/ACTN4_DESeq2_normalized_8samples_dds.rds"
)


#### 2. Extract DESeq2 comparisons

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


#### 3. Define gene sets using original criteria

KD_down <- rownames(res_KD1_WT)[
  !is.na(res_KD1_WT$padj) &
    res_KD1_WT$padj < 0.05 &
    res_KD1_WT$log2FoldChange < -0.5
]

NLS_up <- rownames(res_NLS_KD1)[
  !is.na(res_NLS_KD1$padj) &
    res_NLS_KD1$padj < 0.05 &
    res_NLS_KD1$log2FoldChange > 0.5
]

NES_up <- rownames(res_NES_KD1)[
  !is.na(res_NES_KD1$padj) &
    res_NES_KD1$padj < 0.05 &
    res_NES_KD1$log2FoldChange > 0.5
]


#### 4. Define contrast-specific backgrounds

KD_background <- rownames(res_KD1_WT)[
  !is.na(res_KD1_WT$padj)
]

NLS_background <- rownames(res_NLS_KD1)[
  !is.na(res_NLS_KD1$padj)
]

NES_background <- rownames(res_NES_KD1)[
  !is.na(res_NES_KD1$padj)
]


#### 5. Summarize gene sets

gene_set_summary <- data.frame(
  Analysis = c("KD-DOWN", "NLS-UP", "NES-UP"),
  Input_genes = c(
    length(KD_down),
    length(NLS_up),
    length(NES_up)
  ),
  Tested_background = c(
    length(KD_background),
    length(NLS_background),
    length(NES_background)
  )
)

print(gene_set_summary)


#### 6. Convert SYMBOL to ENTREZ IDs

map_to_entrez <- function(genes) {
  
  mapping <- bitr(
    unique(genes),
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
  )
  
  mapping <- mapping %>%
    distinct(ENTREZID, .keep_all = TRUE)
  
  return(mapping)
}


#### 7. Map gene sets and backgrounds

KD_mapping <- map_to_entrez(KD_down)
NLS_mapping <- map_to_entrez(NLS_up)
NES_mapping <- map_to_entrez(NES_up)

KD_background_mapping <- map_to_entrez(KD_background)
NLS_background_mapping <- map_to_entrez(NLS_background)
NES_background_mapping <- map_to_entrez(NES_background)


#### 8. Prepare Entrez gene sets and backgrounds

KD_background_entrez <- unique(KD_background_mapping$ENTREZID)
NLS_background_entrez <- unique(NLS_background_mapping$ENTREZID)
NES_background_entrez <- unique(NES_background_mapping$ENTREZID)

KD_entrez <- intersect(
  KD_mapping$ENTREZID,
  KD_background_entrez
)

NLS_entrez <- intersect(
  NLS_mapping$ENTREZID,
  NLS_background_entrez
)

NES_entrez <- intersect(
  NES_mapping$ENTREZID,
  NES_background_entrez
)


#### 9. Check gene mapping

mapping_summary <- data.frame(
  Analysis = c("KD-DOWN", "NLS-UP", "NES-UP"),
  Input_symbols = c(
    length(KD_down),
    length(NLS_up),
    length(NES_up)
  ),
  Mapped_symbols = c(
    length(unique(KD_mapping$SYMBOL)),
    length(unique(NLS_mapping$SYMBOL)),
    length(unique(NES_mapping$SYMBOL))
  ),
  Entrez_IDs_used = c(
    length(KD_entrez),
    length(NLS_entrez),
    length(NES_entrez)
  ),
  Background_Entrez = c(
    length(KD_background_entrez),
    length(NLS_background_entrez),
    length(NES_background_entrez)
  )
)

print(mapping_summary)


#### 10. Run GO-BP enrichment

#### KD-DOWN

ego_KD <- enrichGO(
  gene = KD_entrez,
  universe = KD_background_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)


#### NLS-UP

ego_NLS <- enrichGO(
  gene = NLS_entrez,
  universe = NLS_background_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)


#### NES-UP

ego_NES <- enrichGO(
  gene = NES_entrez,
  universe = NES_background_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)


#### 11. Extract and summarize GO results

GO_KD_df <- as.data.frame(ego_KD)
GO_NLS_df <- as.data.frame(ego_NLS)
GO_NES_df <- as.data.frame(ego_NES)

GO_summary <- data.frame(
  Analysis = c("KD-DOWN", "NLS-UP", "NES-UP"),
  Significant_GO_BP_terms = c(
    nrow(GO_KD_df),
    nrow(GO_NLS_df),
    nrow(GO_NES_df)
  )
)

print(GO_summary)

#### 12. KD-DOWN: TOP 20 SIGNIFICANT GO-BP PATHWAYS

p_KD <- dotplot(
  ego_KD,
  showCategory = 20,
  x = "GeneRatio",
  color = "p.adjust",
  size = "Count",
  font.size = 11,
  orderBy = "p.adjust"
) +
  labs(
    title = "ACTN4 KD-DOWN",
    subtitle = "Top 20 significantly enriched GO-BP pathways"
  ) +
  theme_classic() +
  theme(
    axis.text.y = element_text(
      face = "bold",
      size = 11,
      color = "black"
    ),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    plot.subtitle = element_text(hjust = 0.5)
  )

p_KD


#### 13. NLS-UP: CUSTOMIZED BIOLOGICAL PATHWAYS

#### Unfiltered GO-BP enrichment for selected pathway exploration

ego_NLS_all <- enrichGO(
  gene = NLS_entrez,
  universe = NLS_background_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 1,
  qvalueCutoff = 1,
  readable = TRUE
)

GO_NLS_all_df <- as.data.frame(ego_NLS_all)


#### Predefined NLS-UP pathways

selected_pathways <- c(
  "epithelial to mesenchymal transition",
  "negative regulation of cell adhesion",
  "regulation of epithelial cell differentiation",
  "regulation of cellular response to growth factor stimulus",
  "vascular endothelial growth factor receptor signaling pathway",
  "cell chemotaxis",
  "muscle cell differentiation",
  "vascular associated smooth muscle cell differentiation",
  "cellular response to biotic stimulus",
  "cellular response to tumor necrosis factor",
  "cellular response to lipopolysaccharide",
  "humoral immune response",
  "negative regulation of cell-cell adhesion",
  "cellular response to vascular endothelial growth factor stimulus"
)


#### Extract selected pathways

GO_NLS_selected <- GO_NLS_all_df %>%
  filter(Description %in% selected_pathways) %>%
  arrange(pvalue)

print(
  GO_NLS_selected[
    ,
    c("ID", "Description", "GeneRatio", "Count", "pvalue", "p.adjust")
  ],
  row.names = FALSE
)


#### Plot selected NLS-UP pathways

if (nrow(GO_NLS_selected) > 0) {
  
  GO_NLS_plot <- ego_NLS_all
  GO_NLS_plot@result <- GO_NLS_selected
  
  p_NLS <- dotplot(
    GO_NLS_plot,
    showCategory = nrow(GO_NLS_selected),
    x = "GeneRatio",
    color = "p.adjust",
    size = "Count",
    font.size = 12
  ) +
    scale_color_gradient(
      low = "#B71C1C",
      high = "#5B9BD5"
    ) +
    labs(
      title = "ACTN4 NLS-UP",
      subtitle = "Selected biological pathways; no terms pass FDR < 0.05"
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(
        size = 17,
        face = "bold",
        hjust = 0.5
      ),
      axis.text.y = element_text(
        face = "bold",
        size = 11,
        color = "black"
      ),
      plot.subtitle = element_text(hjust = 0.5)
    )
  
  print(p_NLS)
  
} else {
  message("None of the selected pathways were found in NLS-UP GO results.")
}


#### 14. NES-UP: NO SIGNIFICANT GO-BP PATHWAYS

cat(
  "NES-UP significant GO-BP pathways:",
  nrow(GO_NES_df),
  "\n"
)

GO_NES_df





#### Define NLS signature

NLS_signature <- c(
  "ACTN1", "BCAR1", "PTK2B", "RHOC", "SRC", "ARPC1B", "PTPN12",
  "ITGA6", "ITGB6", "LAMC2", "LAMA5", "TGFBI", "PCDH1", "TNFRSF11B",
  "SNAI1", "MMP3", "LY6K", "VEGFA", "BMP2", "TIMP1", "SAA1", "SAA2",
  "POU5F1", "TCF7L2", "FZD1", "HES1", "MYC", "LGR5", "CD44",
  "CCND1", "CDK6", "NAPRT", "CA2", "DGAT2", "BHLHE41", "NDUFC2", "ATP1B1",
  "LGR6", "PLA2G7", "SERPINB7", "IL27RA", "C19orf57", "SAA4", "KRT15",
  "PON3", "CBLC", "LPAR5", "BCAR3", "CASP1", "PRSS8", "GGT7"
)


#### Map signature and background genes

ACTN4_all_genes <- rownames(dds_KD1)

sig_entrez <- bitr(
  NLS_signature,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
) %>%
  distinct(ENTREZID, .keep_all = TRUE)

bg_entrez <- bitr(
  ACTN4_all_genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
) %>%
  distinct(ENTREZID, .keep_all = TRUE)


#### Run GO-BP enrichment

ego_signature <- enrichGO(
  gene = sig_entrez$ENTREZID,
  universe = bg_entrez$ENTREZID,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

GO_signature_df <- as.data.frame(ego_signature)

cat("Significant GO-BP terms:", nrow(GO_signature_df), "\n")


#### Select predefined biological pathways

GO_focus <- c(
  "regulation of epithelial to mesenchymal transition",
  "mesenchymal cell differentiation",
  "negative regulation of epithelial cell differentiation",
  "canonical Wnt signaling pathway",
  "positive regulation of Wnt signaling pathway",
  "Notch signaling pathway",
  "epidermal growth factor receptor signaling pathway",
  "positive regulation of ERK1 and ERK2 cascade",
  "regulation of epithelial cell proliferation",
  "epithelial tube morphogenesis",
  "morphogenesis of a branching epithelium",
  "integrin-mediated signaling pathway",
  "cell-matrix adhesion",
  "cell-substrate adhesion",
  "cell-substrate junction assembly",
  "cell-substrate junction organization"
)


#### Extract focused pathways

GO_focus_result <- ego_signature

GO_focus_result@result <- ego_signature@result %>%
  filter(Description %in% GO_focus)


#### Plot focused NLS signature pathways

p_GO_signature <- dotplot(
  GO_focus_result,
  x = "GeneRatio",
  color = "p.adjust",
  size = "Count",
  showCategory = nrow(GO_focus_result@result),
  orderBy = "GeneRatio",
  decreasing = TRUE,
  font.size = 11,
  label_format = 50,
  title = "ACTN4 NLS-associated biological pathways"
) +
  scale_color_gradient(
    low = "#B71C1C",
    high = "#5B9BD5"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      size = 17,
      face = "bold",
      hjust = 0.5
    ),
    axis.text.y = element_text(
      size = 11,
      face = "bold",
      color = "black"
    )
  )

p_GO_signature






#### Extract normalized expression

NLS_genes_present <- intersect(
  NLS_signature,
  rownames(dds_KD1)
)

norm_expr <- counts(
  dds_KD1,
  normalized = TRUE
)

norm_expr <- log2(norm_expr + 1)


#### Calculate average expression for each condition

condition_order <- c("WT", "KD_1", "NLS", "NES")

condition_means <- sapply(condition_order, function(cond) {
  
  samples <- colnames(dds_KD1)[
    as.character(colData(dds_KD1)$condition) == cond
  ]
  
  rowMeans(
    norm_expr[NLS_genes_present, samples, drop = FALSE]
  )
})


#### Convert to matrix and calculate row-wise Z-scores

heatmap_matrix <- as.matrix(condition_means)

heatmap_matrix <- heatmap_matrix[
  NLS_genes_present,
  condition_order,
  drop = FALSE
]

heatmap_zscore <- t(scale(t(heatmap_matrix)))

#### Remove genes with zero variance, if any

heatmap_zscore <- heatmap_zscore[
  complete.cases(heatmap_zscore),
  ,
  drop = FALSE
]


#### Generate NLS signature heatmap

pheatmap(
  heatmap_zscore,
  color = colorRampPalette(
    c("#0D47A1", "white", "#B71C1C")
  )(100),
  breaks = seq(-1.5, 1.5, length.out = 101),
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  border_color = NA,
  fontsize = 9,
  fontsize_row = 8,
  fontsize_col = 11,
  angle_col = 0,
  main = "NLS-ACTN4 Signature"
)






