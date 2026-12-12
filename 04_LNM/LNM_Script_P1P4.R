#### GSE180286: Define samples and data directory

library(Seurat)
library(Matrix)
library(dplyr)
library(ggplot2)
library(tidyr)
library(UCell)

samples <- data.frame(
  gsm = c(
    "GSM5457199", "GSM5457200", "GSM5457201",
    "GSM5457208", "GSM5457209", "GSM5457210"
  ),
  patient = c("P1", "P1", "P1", "P4", "P4", "P4"),
  sample = c(
    "Primary", "LN1", "LN2",
    "Primary", "LN1", "LN2"
  ),
  site = c(
    "Primary", "Lymph_node", "Lymph_node",
    "Primary", "Lymph_node", "Lymph_node"
  )
)

base_dir <- "/data1/fenilparmar/data2/BC_Metastasis/GSE180286"

samples


#### 1. Define raw expression matrix loading function

load_gse180286 <- function(file, patient, sample, site, gsm) {
  
  con <- gzfile(file, "rt")
  
  cells <- strsplit(
    readLines(con, n = 1),
    "\t",
    fixed = TRUE
  )[[1]]
  
  mat <- read.table(
    con,
    header = FALSE,
    row.names = 1,
    sep = "\t",
    check.names = FALSE
  )
  
  close(con)
  
  colnames(mat) <- cells
  mat <- as(as.matrix(mat), "dgCMatrix")
  
  obj <- CreateSeuratObject(
    counts = mat,
    project = paste0("GSE180286_", patient, "_", sample)
  )
  
  obj$dataset <- "GSE180286"
  obj$patient <- patient
  obj$sample <- sample
  obj$gsm <- gsm
  obj$site <- site
  obj$subtype <- "TNBC"
  
  return(obj)
}


#### 2. Load six GSE180286 samples

#### P1 Primary

seu_p1_primary <- load_gse180286(
  file.path(base_dir, "GSM5457199_A2019-1.expression_matrix.txt.gz"),
  "P1", "Primary", "Primary", "GSM5457199"
)

#### P1 LN1

seu_p1_ln1 <- load_gse180286(
  file.path(base_dir, "GSM5457200_A2019-2.expression_matrix.txt.gz"),
  "P1", "LN1", "Lymph_node", "GSM5457200"
)

#### P1 LN2

seu_p1_ln2 <- load_gse180286(
  file.path(base_dir, "GSM5457201_A2019-3.expression_matrix.txt.gz"),
  "P1", "LN2", "Lymph_node", "GSM5457201"
)

#### P4 Primary

seu_p4_primary <- load_gse180286(
  file.path(base_dir, "GSM5457208_D2020-1.expression_matrix.txt.gz"),
  "P4", "Primary", "Primary", "GSM5457208"
)

#### P4 LN1

seu_p4_ln1 <- load_gse180286(
  file.path(base_dir, "GSM5457209_D2020-2.expression_matrix.txt.gz"),
  "P4", "LN1", "Lymph_node", "GSM5457209"
)

#### P4 LN2

seu_p4_ln2 <- load_gse180286(
  file.path(base_dir, "GSM5457210_D2020-3.expression_matrix.txt.gz"),
  "P4", "LN2", "Lymph_node", "GSM5457210"
)

#### Check cell numbers

c(
  P1_Primary = ncol(seu_p1_primary),
  P1_LN1 = ncol(seu_p1_ln1),
  P1_LN2 = ncol(seu_p1_ln2),
  P4_Primary = ncol(seu_p4_primary),
  P4_LN1 = ncol(seu_p4_ln1),
  P4_LN2 = ncol(seu_p4_ln2)
)


#### 3. Merge six GSE180286 samples

seu_TNBC_GSE180286_RNA <- merge(
  seu_p1_primary,
  y = list(
    seu_p1_ln1,
    seu_p1_ln2,
    seu_p4_primary,
    seu_p4_ln1,
    seu_p4_ln2
  ),
  add.cell.ids = c(
    "P1_Primary", "P1_LN1", "P1_LN2",
    "P4_Primary", "P4_LN1", "P4_LN2"
  ),
  project = "GSE180286_TNBC_RNA"
)

#### Check patient and sample distribution

table(
  seu_TNBC_GSE180286_RNA$patient,
  seu_TNBC_GSE180286_RNA$sample
)


#### 4. Quality control filtering

seu_TNBC_GSE180286_RNA[["percent.mt"]] <- PercentageFeatureSet(
  seu_TNBC_GSE180286_RNA,
  pattern = "^MT-"
)

seu_TNBC_GSE180286_RNA <- subset(
  seu_TNBC_GSE180286_RNA,
  subset =
    nFeature_RNA >= 100 &
    nCount_RNA >= 200 &
    percent.mt <= 50
)

#### QC summary

qc_summary <- seu_TNBC_GSE180286_RNA[[]] |>
  group_by(patient, sample, site) |>
  summarise(
    cells = n(),
    .groups = "drop"
  )

qc_summary

#### Total cells retained

ncol(seu_TNBC_GSE180286_RNA)


#### 5. Normalization and variable feature selection

seu_TNBC_GSE180286_RNA <- NormalizeData(
  seu_TNBC_GSE180286_RNA,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)

seu_TNBC_GSE180286_RNA <- FindVariableFeatures(
  seu_TNBC_GSE180286_RNA,
  selection.method = "vst",
  nfeatures = 3000
)


#### 6. Scaling and PCA

seu_TNBC_GSE180286_RNA <- ScaleData(
  seu_TNBC_GSE180286_RNA,
  features = VariableFeatures(seu_TNBC_GSE180286_RNA)
)

seu_TNBC_GSE180286_RNA <- RunPCA(
  seu_TNBC_GSE180286_RNA,
  features = VariableFeatures(seu_TNBC_GSE180286_RNA),
  npcs = 50
)


#### 7. Neighbourhood graph and clustering

seu_TNBC_GSE180286_RNA <- FindNeighbors(
  seu_TNBC_GSE180286_RNA,
  dims = 1:30
)

seu_TNBC_GSE180286_RNA <- FindClusters(
  seu_TNBC_GSE180286_RNA,
  resolution = 0.15
)

#### Check cluster distribution

table(seu_TNBC_GSE180286_RNA$seurat_clusters)


#### 8. UMAP

seu_TNBC_GSE180286_RNA <- RunUMAP(
  seu_TNBC_GSE180286_RNA,
  dims = 1:30
)

#### UMAP by Seurat clusters

DimPlot(
  seu_TNBC_GSE180286_RNA,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE
)

#### UMAP by sample site

DimPlot(
  seu_TNBC_GSE180286_RNA,
  reduction = "umap",
  group.by = "site"
)


#### 9. Epithelial marker DotPlot

DefaultAssay(seu_TNBC_GSE180286_RNA) <- "RNA"

epithelial_markers <- c(
  "EPCAM",
  "KRT7",
  "KRT8",
  "KRT18",
  "KRT19",
  "KRT17"
)

DotPlot(
  seu_TNBC_GSE180286_RNA,
  features = epithelial_markers,
  group.by = "seurat_clusters",
  scale = TRUE
) +
  coord_flip() +
  scale_color_gradient(
    low = "lightgrey",
    high = "#2525FF"
  ) +
  labs(
    x = "Seurat clusters",
    y = "Epithelial markers"
  ) +
  theme_classic() +
  theme(
    axis.title = element_text(face = "bold", size = 12),
    axis.text = element_text(
      face = "bold",
      size = 11,
      color = "black"
    ),
    axis.line = element_line(linewidth = 0.7),
    axis.ticks = element_line(linewidth = 0.7)
  )


#### 10. Subset candidate epithelial cells from lymph nodes

Idents(seu_TNBC_GSE180286_RNA) <- "seurat_clusters"

seu_TNBC_GSE180286_epi <- subset(
  seu_TNBC_GSE180286_RNA,
  idents = c("5", "8"),
  subset = site == "Lymph_node"
)

#### Preserve original cluster identities

seu_TNBC_GSE180286_epi$original_clusters <- as.character(
  seu_TNBC_GSE180286_epi$seurat_clusters
)

#### Check retained cells

table(seu_TNBC_GSE180286_epi$original_clusters)

table(
  seu_TNBC_GSE180286_epi$patient,
  seu_TNBC_GSE180286_epi$sample
)

ncol(seu_TNBC_GSE180286_epi)


#### 11. Reprocess candidate epithelial cells

DefaultAssay(seu_TNBC_GSE180286_epi) <- "RNA"

seu_TNBC_GSE180286_epi <- NormalizeData(
  seu_TNBC_GSE180286_epi,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)

seu_TNBC_GSE180286_epi <- FindVariableFeatures(
  seu_TNBC_GSE180286_epi,
  selection.method = "vst",
  nfeatures = 2000
)

seu_TNBC_GSE180286_epi <- ScaleData(
  seu_TNBC_GSE180286_epi,
  features = VariableFeatures(seu_TNBC_GSE180286_epi)
)

seu_TNBC_GSE180286_epi <- RunPCA(
  seu_TNBC_GSE180286_epi,
  features = VariableFeatures(seu_TNBC_GSE180286_epi),
  npcs = 30
)

seu_TNBC_GSE180286_epi <- FindNeighbors(
  seu_TNBC_GSE180286_epi,
  dims = 1:15
)

seu_TNBC_GSE180286_epi <- FindClusters(
  seu_TNBC_GSE180286_epi,
  resolution = 0.2
)

seu_TNBC_GSE180286_epi <- RunUMAP(
  seu_TNBC_GSE180286_epi,
  dims = 1:15
)


#### 12. Define mCSC and hCSC using CD44 >= 0.5

csc_data <- FetchData(
  seu_TNBC_GSE180286_epi,
  vars = c("CD44", "ITGB4", "ACTN4")
)

seu_TNBC_GSE180286_epi$CSC_status <- NA_character_

seu_TNBC_GSE180286_epi$CSC_status[
  csc_data$CD44 >= 0.5 & csc_data$ITGB4 == 0
] <- "mCSC"

seu_TNBC_GSE180286_epi$CSC_status[
  csc_data$CD44 >= 0.5 & csc_data$ITGB4 > 0
] <- "hCSC"

seu_TNBC_GSE180286_epi$CSC_status <- factor(
  seu_TNBC_GSE180286_epi$CSC_status,
  levels = c("mCSC", "hCSC")
)

#### Check finalized CSC classification

table(
  seu_TNBC_GSE180286_epi$CSC_status,
  useNA = "ifany"
)

#### Extract classified CSCs

csc_cells <- subset(
  seu_TNBC_GSE180286_epi,
  subset = !is.na(CSC_status)
)

#### Check CSC distribution

table(csc_cells$CSC_status)

table(csc_cells$patient, csc_cells$sample)


#### 13. ACTN4 expression in mCSC and hCSC

csc_data_05 <- FetchData(
  csc_cells,
  vars = c("ACTN4", "CSC_status")
)

csc_data_05$CSC_status <- factor(
  csc_data_05$CSC_status,
  levels = c("mCSC", "hCSC")
)

#### ACTN4 violin plot

ACTN4_CSC_plot <- ggplot(
  csc_data_05,
  aes(
    x = CSC_status,
    y = ACTN4,
    fill = CSC_status
  )
) +
  geom_violin(
    trim = FALSE,
    scale = "width",
    width = 0.8,
    color = "black",
    linewidth = 0.5,
    alpha = 1
  ) +
  geom_boxplot(
    width = 0.15,
    fill = "white",
    color = "black",
    linewidth = 0.5,
    outlier.shape = NA
  ) +
  scale_fill_manual(
    values = c(
      "mCSC" = "#B54708",
      "hCSC" = "#3F8F5B"
    )
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.02, 0.08))
  ) +
  labs(
    x = NULL,
    y = "ACTN4 expression",
    title = "ACTN4 expression in mCSC and hCSC"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 16,
      hjust = 0.5
    ),
    axis.title.y = element_text(face = "bold", size = 14),
    axis.text = element_text(color = "black", size = 12),
    axis.text.x = element_text(face = "bold", size = 13),
    legend.position = "none",
    axis.line = element_line(linewidth = 0.7),
    axis.ticks = element_line(linewidth = 0.7)
  )

ACTN4_CSC_plot

#### Wilcoxon test

ACTN4_CSC_test <- wilcox.test(
  ACTN4 ~ CSC_status,
  data = csc_data_05,
  exact = FALSE
)

ACTN4_CSC_test


#### 14. Define gene signatures

NLS_ACTN4_genes <- c(
  "ACTN1", "BCAR1", "PTK2B", "RHOC", "SRC", "ARPC1B",
  "PTPN12", "ITGA6", "ITGB6", "LAMC2", "LAMA5", "TGFBI",
  "PCDH1", "TNFRSF11B", "SNAI1", "MMP3", "LY6K", "VEGFA",
  "BMP2", "TIMP1", "SAA1", "SAA2", "POU5F1", "TCF7L2",
  "FZD1", "HES1", "MYC", "LGR5", "CD44", "CCND1", "CDK6",
  "NAPRT", "CA2", "DGAT2", "BHLHE41", "NDUFC2", "ATP1B1",
  "LGR6", "PLA2G7", "SERPINB7", "IL27RA", "C19orf57",
  "SAA4", "KRT15", "PON3", "CBLC", "LPAR5", "BCAR3",
  "CASP1", "PRSS8", "GGT7"
)

pEMT_partial_total <- c(
  "CDC42BPG", "CLDN4", "IL17RE", "JAG2", "KDF1", "MTARC1",
  "PROM2", "RAB25", "TMEM79", "GRB10", "STK38L", "ABCA12",
  "ADGRF1", "ANXA3", "AVPI1", "B3GNT3", "C1orf116", "CCNA1",
  "CLDN1", "CRYBG2", "CTSV", "CXCL16", "DLK2", "DSC2",
  "EPCAM", "EPGN", "EPPK1", "ERVMER34-1", "FGFBP1", "GFOD1",
  "GRAMD2A", "IMPA2", "KLK5", "KRT16", "KRT6B", "LAD1",
  "MROH6", "PKP3", "RTKN", "S100A2", "SDR42E1", "SFN",
  "SKP2", "SLC6A11", "SOX15", "ST14", "SAA1", "TACSTD2",
  "TGM1", "TRIM29", "UNC13D", "ANGPTL4", "EPHB2", "FAM225A",
  "METRNL", "WNT5B", "EVA1C", "FJX1", "GALNT18", "HR",
  "ANG", "ANGPT1", "BVES", "CALU", "CREB3L2", "FBLN5",
  "FOXC2", "GDF11", "GLIPR2", "MARCKSL1", "MT1E", "PHTF1",
  "PID1", "PLOD2", "PTGFR", "SIK1", "SNAI1", "TFPI",
  "TMEM45A", "TWIST1", "VASN", "ENSG00000267748", "SIK1B"
)

Stemness17_genes <- c(
  "POU5F1", "SOX2", "NANOG", "KLF4", "MYC", "CD44",
  "ALDH1A1", "ABCG2", "BMI1", "LGR5", "CTNNB1", "LEF1",
  "TCF7", "YAP1", "WWTR1", "HES1", "GLI1"
)

#### Combine signatures

signatures <- list(
  NLS_ACTN4 = NLS_ACTN4_genes,
  pEMT_partial = pEMT_partial_total,
  Stemness17 = Stemness17_genes
)


#### 15. Calculate UCell scores

DefaultAssay(seu_TNBC_GSE180286_epi) <- "RNA"

seu_TNBC_GSE180286_epi <- UCell::AddModuleScore_UCell(
  seu_TNBC_GSE180286_epi,
  features = signatures
)

#### 16. Extract signature scores from classified CSCs

csc_cells <- subset(
  seu_TNBC_GSE180286_epi,
  subset = !is.na(CSC_status)
)

signature_data <- FetchData(
  csc_cells,
  vars = c(
    "NLS_ACTN4_UCell",
    "pEMT_partial_UCell",
    "Stemness17_UCell",
    "CSC_status"
  )
)

signature_data$CSC_status <- factor(
  signature_data$CSC_status,
  levels = c("mCSC", "hCSC")
)

#### Check cell counts

table(signature_data$CSC_status)

#### 17. Violin plots for all three signatures

signature_long <- signature_data |>
  pivot_longer(
    cols = c(
      NLS_ACTN4_UCell,
      pEMT_partial_UCell,
      Stemness17_UCell
    ),
    names_to = "Signature",
    values_to = "UCell_score"
  )

signature_long$Signature <- factor(
  signature_long$Signature,
  levels = c(
    "NLS_ACTN4_UCell",
    "pEMT_partial_UCell",
    "Stemness17_UCell"
  ),
  labels = c(
    "NLS-ACTN4",
    "Partial EMT",
    "Stemness17"
  )
)

signature_violin_plot <- ggplot(
  signature_long,
  aes(
    x = CSC_status,
    y = UCell_score,
    fill = CSC_status
  )
) +
  geom_violin(
    trim = FALSE,
    scale = "width",
    width = 0.8,
    color = "black",
    linewidth = 0.5,
    alpha = 1
  ) +
  geom_boxplot(
    width = 0.15,
    fill = "white",
    color = "black",
    linewidth = 0.5,
    outlier.shape = NA
  ) +
  facet_wrap(
    ~Signature,
    scales = "free_y",
    nrow = 1
  ) +
  scale_fill_manual(
    values = c(
      "mCSC" = "#B54708",
      "hCSC" = "#3F8F5B"
    )
  ) +
  labs(
    x = NULL,
    y = "UCell score"
  ) +
  theme_classic(base_size = 14) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 13),
    axis.title.y = element_text(face = "bold", size = 14),
    axis.text = element_text(color = "black", size = 12),
    axis.text.x = element_text(face = "bold", size = 12),
    legend.position = "none",
    axis.line = element_line(linewidth = 0.7),
    axis.ticks = element_line(linewidth = 0.7)
  )

signature_violin_plot


#### 18. Wilcoxon tests for all three signatures

wilcox.test(
  NLS_ACTN4_UCell ~ CSC_status,
  data = signature_data,
  exact = FALSE
)

wilcox.test(
  pEMT_partial_UCell ~ CSC_status,
  data = signature_data,
  exact = FALSE
)

wilcox.test(
  Stemness17_UCell ~ CSC_status,
  data = signature_data,
  exact = FALSE
)


#### 19. Pearson correlation: NLS-ACTN4 vs partial EMT in CSCs

cor_df_CSC <- FetchData(
  csc_cells,
  vars = c(
    "NLS_ACTN4_UCell",
    "pEMT_partial_UCell"
  )
)

#### Remove missing values

cor_df_CSC <- cor_df_CSC[
  complete.cases(cor_df_CSC),
]

#### Pearson correlation

NLS_pEMT_CSC_cor <- cor.test(
  cor_df_CSC$NLS_ACTN4_UCell,
  cor_df_CSC$pEMT_partial_UCell,
  method = "pearson"
)

NLS_pEMT_CSC_cor

#### Number of CSCs analysed

nrow(cor_df_CSC)


#### 20. Pearson correlation plot

NLS_pEMT_CSC_cor_plot <- ggplot(
  cor_df_CSC,
  aes(
    x = NLS_ACTN4_UCell,
    y = pEMT_partial_UCell
  )
) +
  geom_point(
    color = "#3F8F5B",
    size = 2,
    alpha = 0.65
  ) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    color = "#B71C1C",
    fill = "#B71C1C",
    alpha = 0.15,
    linewidth = 1
  ) +
  labs(
    x = "NLS-ACTN4 UCell score",
    y = "Partial EMT UCell score",
    title = "NLS-ACTN4 and partial EMT correlation in CSCs",
    subtitle = paste0(
      "Pearson r = ",
      round(unname(NLS_pEMT_CSC_cor$estimate), 4),
      ", p = ",
      format.pval(NLS_pEMT_CSC_cor$p.value, digits = 3),
      ", n = ",
      nrow(cor_df_CSC)
    )
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 16,
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      size = 11,
      hjust = 0.5,
      color = "black"
    ),
    axis.title = element_text(face = "bold", size = 13),
    axis.text = element_text(color = "black", size = 12),
    axis.line = element_line(linewidth = 0.7),
    axis.ticks = element_line(linewidth = 0.7)
  )

NLS_pEMT_CSC_cor_plot


#### 21. Save final Seurat object

saveRDS(seu_TNBC_GSE180286_epi, "seu_TNBC_GSE180286_epi_final_P1P4.rds")

