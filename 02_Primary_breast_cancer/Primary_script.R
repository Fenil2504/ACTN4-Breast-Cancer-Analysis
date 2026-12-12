
#### Preprocessing and Integration of GSE176078 

#### 1. Load required libraries

library(Seurat)
library(SeuratObject)
library(Matrix)
library(dplyr)


#### 2. Define input directory and identify patient folders

base_dir <- "/data1/fenilparmar/data2/Reference_label_transfer/Annotation/Raw_data/Raw"

sample_dirs <- list.dirs(
  base_dir,
  full.names = TRUE,
  recursive = FALSE
)

sample_dirs <- sample_dirs[grepl("^CID", basename(sample_dirs))]

seurat_list <- list()


#### 3. Read individual patient datasets

for (sd in sample_dirs) {
  
  sample_name <- basename(sd)
  
  # Define file paths
  mtx_file <- file.path(sd, "count_matrix_sparse.mtx")
  genes_file <- file.path(sd, "count_matrix_genes.tsv")
  barcodes_file <- file.path(sd, "count_matrix_barcodes.tsv")
  meta_file <- file.path(sd, "metadata.csv")
  
  # Read count matrix, genes and barcodes
  counts <- readMM(mtx_file)
  
  genes <- read.delim(
    genes_file,
    header = FALSE,
    stringsAsFactors = FALSE
  )
  
  barcodes <- read.delim(
    barcodes_file,
    header = FALSE,
    stringsAsFactors = FALSE
  )
  
  rownames(counts) <- make.unique(genes$V1)
  colnames(counts) <- barcodes$V1
  
  # Create Seurat object
  seu <- CreateSeuratObject(
    counts = counts,
    project = sample_name,
    min.cells = 3,
    min.features = 200
  )
  
  # Read and add metadata
  if (file.exists(meta_file)) {
    
    meta <- read.csv(
      meta_file,
      stringsAsFactors = FALSE
    )
    
    barcode_col <- colnames(meta)[1]
    rownames(meta) <- meta[[barcode_col]]
    
    meta <- meta[colnames(seu), , drop = FALSE]
    
    seu <- AddMetaData(
      seu,
      metadata = meta
    )
  }
  
  seu$orig.ident <- sample_name
  
  seurat_list[[sample_name]] <- seu
}


#### 4. Quality control and filtering

filtered_list <- list()

for (s in names(seurat_list)) {
  
  seu <- seurat_list[[s]]
  
  # Calculate mitochondrial percentage
  if (!"percent.mito" %in% colnames(seu@meta.data)) {
    
    seu[["percent.mito"]] <- PercentageFeatureSet(
      seu,
      pattern = "^MT-"
    )
  }
  
  # Apply QC thresholds
  seu <- subset(
    seu,
    subset = nFeature_RNA > 200 &
      nCount_RNA > 250 &
      percent.mito < 20
  )
  
  filtered_list[[s]] <- seu
}

# Total cells before and after QC
total_cells_before <- sum(sapply(seurat_list, ncol))
total_cells_after <- sum(sapply(filtered_list, ncol))

cat("Total cells before QC:", total_cells_before, "\n")
cat("Total cells retained after QC:", total_cells_after, "\n")


#### 5. Merge individual patient datasets

merged_seu_new <- merge(
  filtered_list[[1]],
  y = filtered_list[-1]
)


#### 6. SCTransform normalization

merged_seu_new <- SCTransform(
  merged_seu_new,
  method = "glmGamPoi",
  vars.to.regress = "percent.mito",
  verbose = TRUE
)

# PCA and initial UMAP
merged_seu_new <- RunPCA(
  merged_seu_new,
  verbose = FALSE
)

merged_seu_new <- RunUMAP(
  merged_seu_new,
  dims = 1:20
)

# Visualize initial merged dataset
DimPlot(
  merged_seu_new,
  reduction = "umap",
  group.by = "celltype_major",
  pt.size = 0.8
)

DimPlot(
  merged_seu_new,
  reduction = "umap",
  group.by = "orig.ident",
  pt.size = 0.8
)

DimPlot(
  merged_seu_new,
  reduction = "umap",
  group.by = "subtype",
  pt.size = 0.8
)


#### 7. Split dataset by patient for integration

seurat_list <- SplitObject(
  merged_seu_new,
  split.by = "orig.ident"
)


#### 8. Select integration features

features <- SelectIntegrationFeatures(
  object.list = seurat_list,
  nfeatures = 3000
)


#### 9. Prepare SCT integration

seurat_list <- PrepSCTIntegration(
  object.list = seurat_list,
  anchor.features = features
)


#### 10. Run PCA for individual datasets

for (i in seq_along(seurat_list)) {
  
  seurat_list[[i]] <- RunPCA(
    seurat_list[[i]],
    features = features,
    verbose = FALSE
  )
}


#### 11. Identify integration anchors using RPCA

anchors <- FindIntegrationAnchors(
  object.list = seurat_list,
  normalization.method = "SCT",
  anchor.features = features,
  reduction = "rpca",
  dims = 1:20
)


#### 12. Integrate datasets

seurat_int_smooth <- IntegrateData(
  anchorset = anchors,
  normalization.method = "SCT"
)


#### 13. Scaling and dimensionality reduction

DefaultAssay(seurat_int_smooth) <- "integrated"

seurat_int_smooth <- ScaleData(
  seurat_int_smooth,
  verbose = FALSE
)

seurat_int_smooth <- RunPCA(
  seurat_int_smooth,
  npcs = 20,
  verbose = FALSE
)

# Examine principal components
ElbowPlot(
  seurat_int_smooth,
  ndims = 30
)


#### 14. UMAP, nearest neighbors and clustering

seurat_int_smooth <- RunUMAP(
  seurat_int_smooth,
  dims = 1:20
)

seurat_int_smooth <- FindNeighbors(
  seurat_int_smooth,
  dims = 1:20
)

seurat_int_smooth <- FindClusters(
  seurat_int_smooth,
  resolution = 0.6
)


#### 15. Visualize integrated dataset

DimPlot(
  seurat_int_smooth,
  reduction = "umap",
  group.by = "orig.ident",
  pt.size = 0.8
)

DimPlot(
  seurat_int_smooth,
  reduction = "umap",
  group.by = "celltype_major",
  pt.size = 0.8
)

DimPlot(
  seurat_int_smooth,
  reduction = "umap",
  group.by = "subtype",
  pt.size = 0.8
)


#### 16. Normalize RNA assay for downstream analysis
DefaultAssay(seurat_int_smooth) <- "RNA"

seurat_int_smooth <- NormalizeData(
  seurat_int_smooth,
  assay = "RNA",
  normalization.method = "LogNormalize",
  scale.factor = 10000
)


#### 17. Save final integrated Seurat object

saveRDS(
  seurat_int_smooth,
  file = "scRNAseq_good_2.rds"
)


#### 18. Subset Cancer Basal SC cells

CSC_obj <- subset(
  scRNAseq_good_2,
  subset = celltype_minor == "Cancer Basal SC"
)

CSC_obj

table(CSC_obj$celltype_minor)



#### 19. Preprocessing and dimensionality reduction of Cancer Basal SC cells

DefaultAssay(CSC_obj) <- "integrated"

CSC_obj <- FindVariableFeatures(CSC_obj)

CSC_obj <- ScaleData(
  CSC_obj,
  verbose = FALSE
)

#### Run PCA

CSC_obj <- RunPCA(
  CSC_obj,
  assay = "integrated",
  features = VariableFeatures(CSC_obj[["integrated"]]),
  npcs = 30,
  verbose = FALSE
)

#### Determine PCs

ElbowPlot(CSC_obj)

#### Neighbors and clustering

CSC_obj <- FindNeighbors(
  CSC_obj,
  dims = 1:20
)

CSC_obj <- FindClusters(
  CSC_obj,
  resolution = 0.15
)

#### UMAP

CSC_obj <- RunUMAP(
  CSC_obj,
  dims = 1:20
)

#### Check cluster distribution

table(CSC_obj$seurat_clusters)

#### 20. UMAP by cluster

DimPlot(
  CSC_obj,
  reduction = "umap",
  label = TRUE,
  repel = TRUE,
  group.by = "seurat_clusters"
)

####Set RNA assay for downstream analyses

DefaultAssay(CSC_obj) <- "RNA"



#### 21. Define CSC classification using RNA expression

DefaultAssay(CSC_obj) <- "RNA"

#### Extract CD44 and ITGB4 expression

expr_data <- FetchData(
  CSC_obj,
  vars = c("CD44", "ITGB4"),
  assay = "RNA",
  layer = "data"
)

CSC_obj$CD44_expr <- expr_data$CD44
CSC_obj$ITGB4_expr <- expr_data$ITGB4

#### Define CSC populations

CSC_obj$CSC_new <- NA_character_

CSC_obj$CSC_new[
  CSC_obj$CD44_expr >= 1 &
    CSC_obj$ITGB4_expr > 0
] <- "hCSC"

CSC_obj$CSC_new[
  CSC_obj$CD44_expr >= 1 &
    CSC_obj$ITGB4_expr == 0
] <- "mCSC"

#### Set factor order

CSC_obj$CSC_new <- factor(
  CSC_obj$CSC_new,
  levels = c("mCSC", "hCSC")
)

#### Check CSC classification

table(CSC_obj$CSC_new, useNA = "ifany")


#### 22. UMAP by CSC classification
library(ggplot2)

DimPlot(
  CSC_obj,
  reduction = "umap",
  group.by = "CSC_new",
  cols = c(
    "mCSC" = "#1565C0",
    "hCSC" = "#C62828"
  ),
  na.value = "grey85",
  pt.size = 0.6
) +
  theme_classic(base_size = 15) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank(),
    legend.title = element_blank(),
    legend.text = element_text(face = "bold", size = 13)
  )



#### 23. ACTN4 expression in mCSC and hCSC

DefaultAssay(CSC_obj) <- "RNA"

#### Extract ACTN4 expression from RNA assay

actn4_data <- FetchData(
  CSC_obj,
  vars = c("ACTN4", "CSC_new"),
  assay = "RNA",
  layer = "data"
)

#### Retain classified cells and set group order

actn4_data <- actn4_data[!is.na(actn4_data$CSC_new), ]

actn4_data$CSC_new <- factor(
  actn4_data$CSC_new,
  levels = c("mCSC", "hCSC")
)

#### Check group sizes

table(actn4_data$CSC_new)

#### Violin + boxplot

ggplot(actn4_data, aes(x = CSC_new, y = ACTN4, fill = CSC_new)) +
  geom_violin(
    trim = TRUE,
    scale = "width",
    color = "black",
    linewidth = 0.8
  ) +
  geom_boxplot(
    width = 0.18,
    fill = "white",
    color = "black",
    linewidth = 0.8,
    outlier.shape = NA
  ) +
  scale_fill_manual(
    values = c(
      "mCSC" = "#2166B5",
      "hCSC" = "#C51B1D"
    )
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x = NULL,
    y = "ACTN4 expression"
  ) +
  theme_classic() +
  theme(
    axis.title.y = element_text(size = 16, face = "bold"),
    axis.text = element_text(size = 13, face = "bold", color = "black"),
    axis.text.x = element_text(size = 16, face = "bold"),
    axis.line = element_line(linewidth = 0.8, color = "black"),
    axis.ticks = element_line(linewidth = 0.8, color = "black"),
    legend.position = "none"
  )

#### Wilcoxon test for ACTN4 expression

wilcox.test(
  ACTN4 ~ CSC_new,
  data = actn4_data,
  exact = FALSE
)




#### 24. Calculate independent UCell scores for the three signatures

DefaultAssay(CSC_obj) <- "RNA"

library(UCell)

#### NLS-ACTN4 signature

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

#### Define the complete curated partial EMT signature

pEMT_partial_total <- c(
  "CDC42BPG", "CLDN4", "IL17RE", "JAG2", "KDF1",
  "MTARC1", "PROM2", "RAB25", "TMEM79", "GRB10",
  "STK38L", "ABCA12", "ADGRF1", "ANXA3", "AVPI1",
  "B3GNT3", "C1orf116", "CCNA1", "CLDN1", "CRYBG2",
  "CTSV", "CXCL16", "DLK2", "DSC2", "EPCAM",
  "EPGN", "EPPK1", "ERVMER34-1", "FGFBP1", "GFOD1",
  "GRAMD2A", "IMPA2", "KLK5", "KRT16", "KRT6B",
  "LAD1", "MROH6", "PKP3", "RTKN", "S100A2",
  "SDR42E1", "SFN", "SKP2", "SLC6A11", "SOX15",
  "ST14", "SAA1", "TACSTD2", "TGM1", "TRIM29",
  "UNC13D", "ANGPTL4", "EPHB2", "FAM225A", "METRNL",
  "WNT5B", "EVA1C", "FJX1", "GALNT18", "HR",
  "ANGPT1", "BVES", "CALU", "CREB3L2", "FBLN5",
  "FOXC2", "GDF11", "GLIPR2", "MARCKSL1", "MT1E",
  "PHTF1", "PID1", "PLOD2", "PTGFR", "SIK1",
  "SNAI1", "TFPI", "TMEM45A", "TWIST1", "VASN",
  "ENSG00000267748", "SIK1B"
)

#### CSC-associated 17-gene stemness signature

Stemness17_genes <- c(
  "POU5F1",
  "SOX2",
  "NANOG",
  "KLF4",
  "MYC",
  "CD44",
  "ALDH1A1",
  "ABCG2",
  "BMI1",
  "LGR5",
  "CTNNB1",
  "LEF1",
  "TCF7",
  "YAP1",
  "WWTR1",
  "HES1",
  "GLI1"
)

#### Define signatures separately

UCell_signatures <- list(
  NLS_ACTN4 = NLS_ACTN4_genes,
  pEMT_partial = pEMT_partial_total,
  Stemness17 = Stemness17_genes
)

#### Check genes available in the RNA assay

available_genes <- rownames(CSC_obj[["RNA"]])

gene_overlap <- lapply(UCell_signatures, function(x) {
  intersect(x, available_genes)
})

#### Report signature gene matching

data.frame(
  Signature = names(UCell_signatures),
  Total_genes = lengths(UCell_signatures),
  Matched_genes = lengths(gene_overlap),
  Missing_genes = lengths(UCell_signatures) - lengths(gene_overlap)
)

#### Calculate independent UCell scores

CSC_obj <- AddModuleScore_UCell(
  obj = CSC_obj,
  features = UCell_signatures,
  assay = "RNA",
  slot = "data"
)

#### Check generated metadata columns

grep("UCell$", colnames(CSC_obj@meta.data), value = TRUE)




#### 25. Prepare UCell plotting data

DefaultAssay(CSC_obj) <- "RNA"

ucell_data <- FetchData(
  CSC_obj,
  vars = c(
    "CSC_new",
    "NLS_ACTN4_UCell",
    "pEMT_partial_UCell",
    "Stemness17_UCell"
  ),
  assay = "RNA"
)

#### Retain classified cells

ucell_data <- ucell_data[
  !is.na(ucell_data$CSC_new),
]

#### Set CSC group order

ucell_data$CSC_new <- factor(
  ucell_data$CSC_new,
  levels = c("mCSC", "hCSC")
)

#### Check group sizes

table(ucell_data$CSC_new)

#### Check UCell score summaries

summary(
  ucell_data[, c(
    "NLS_ACTN4_UCell",
    "pEMT_partial_UCell",
    "Stemness17_UCell"
  )]
)




#### 26. Plot independent UCell scores

library(ggplot2)

#### Common theme

ucell_theme <- theme_classic() +
  theme(
    axis.title = element_text(size = 15, face = "bold"),
    axis.text = element_text(
      size = 13,
      face = "bold",
      color = "black"
    ),
    axis.text.x = element_text(size = 16, face = "bold"),
    legend.position = "none"
  )

#### Primary CSC colours

ucell_colors <- c(
  "mCSC" = "#1565C0",
  "hCSC" = "#C62828"
)

#### NLS-ACTN4 score

p1 <- ggplot(
  ucell_data,
  aes(x = CSC_new, y = NLS_ACTN4_UCell, fill = CSC_new)
) +
  geom_violin(trim = TRUE, color = "black") +
  geom_boxplot(
    width = 0.18,
    fill = "white",
    outlier.shape = NA
  ) +
  scale_fill_manual(values = ucell_colors) +
  labs(x = NULL, y = "NLS-ACTN4 UCell score") +
  ucell_theme

#### Partial EMT score

p2 <- ggplot(
  ucell_data,
  aes(x = CSC_new, y = pEMT_partial_UCell, fill = CSC_new)
) +
  geom_violin(trim = TRUE, color = "black") +
  geom_boxplot(
    width = 0.18,
    fill = "white",
    outlier.shape = NA
  ) +
  scale_fill_manual(values = ucell_colors) +
  labs(x = NULL, y = "Partial EMT UCell score") +
  ucell_theme

#### Stemness17 score

p3 <- ggplot(
  ucell_data,
  aes(x = CSC_new, y = Stemness17_UCell, fill = CSC_new)
) +
  geom_violin(trim = TRUE, color = "black") +
  geom_boxplot(
    width = 0.18,
    fill = "white",
    outlier.shape = NA
  ) +
  scale_fill_manual(values = ucell_colors) +
  labs(x = NULL, y = "Stemness17 UCell score") +
  ucell_theme

#### Display plots

p1
p2
p3


#### 27. Wilcoxon tests for UCell scores

#### NLS-ACTN4 signature

wilcox.test(
  NLS_ACTN4_UCell ~ CSC_new,
  data = ucell_data,
  exact = FALSE
)

#### Partial EMT signature

wilcox.test(
  pEMT_partial_UCell ~ CSC_new,
  data = ucell_data,
  exact = FALSE
)

#### Stemness17 signature

wilcox.test(
  Stemness17_UCell ~ CSC_new,
  data = ucell_data,
  exact = FALSE
)




#### 28. Pearson correlation between NLS-ACTN4 and partial EMT

#### Prepare correlation data

cor_data <- ucell_data[, c(
  "NLS_ACTN4_UCell",
  "pEMT_partial_UCell"
)]

cor_data <- na.omit(cor_data)

#### Calculate Pearson correlation

pearson_result <- cor.test(
  cor_data$NLS_ACTN4_UCell,
  cor_data$pEMT_partial_UCell,
  method = "pearson"
)

#### Display correlation results

pearson_result

#### Check number of cells analysed

nrow(cor_data)



#### 29. Scatter plot: NLS-ACTN4 vs partial EMT

p_cor <- ggplot(
  cor_data,
  aes(
    x = NLS_ACTN4_UCell,
    y = pEMT_partial_UCell
  )
) +
  geom_point(
    color = "#1565C0",
    alpha = 0.35,
    size = 1.5
  ) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = FALSE,
    color = "#B71C1C",
    linewidth = 1
  ) +
  labs(
    x = "NLS-ACTN4 signature score",
    y = "Partial EMT signature score"
  ) +
  theme_classic() +
  theme(
    axis.title = element_text(size = 16, face = "bold"),
    axis.text = element_text(size = 13, color = "black"),
    axis.line = element_line(linewidth = 0.8),
    axis.ticks = element_line(linewidth = 0.8)
  )

#### Display correlation plot

p_cor




#### 30. Define epithelial and mesenchymal gene signatures

Epithelial_genes <- c(
  "CDH1", "AGR2", "EPCAM", "KRT19", "RAB25", "TACSTD2",
  "S100P", "CEACAM6", "GALNT3", "FXYD3", "SPINT2", "TMEM30B",
  "SCNN1A", "ST14", "ESRP1", "S100A14", "CLDN7", "ERBB3",
  "RBM47", "SPINT1", "ELF3", "CLDN4", "PRSS8", "SH3YL1",
  "EHF", "LCN2", "JUP", "VAMP8", "KRT8", "C1orf106",
  "KRT7", "DSP", "CDS1", "ITGB4", "TMPRSS4", "LSR",
  "SORL1", "GRHL2", "PPL", "C1orf116", "TSPAN1", "MAP7",
  "SLPI", "TOX3", "ARHGAP8", "F11R", "LAD1", "GPX2",
  "CTSH", "GPR56", "FA2H", "KLF5", "AREG", "KRT18",
  "SCEL", "CDH3", "UGT1A1", "MPZL2", "AIM1", "OVOL2",
  "LLGL2", "ESRP2", "MYO5C", "DDR1", "VGLL1", "IRF6",
  "SFN", "TSPAN13", "KCNK1", "MYO1D", "PKP3", "ITGB6",
  "LY75", "MAPK13", "TTC39A", "ELMO3", "CEACAM1", "DTX4",
  "ERBB2", "RAB11FIP1", "ATP2C2", "MST1R", "AP1M2", "TGFA",
  "MYO6", "PTK6", "OAS1", "FBP1", "AQP3", "CBLC",
  "EPHA1", "BSPRY", "SH2D3A", "EPS8L1", "GRB7", "C4orf19",
  "KLK6", "TJP2", "PLS1", "DENND2D", "EPS8L2", "IL20RA",
  "HES1", "IL1RN", "EXPH5", "ARHGDIB", "C19orf21", "CAMK2N1",
  "HPGD", "SYNGR2", "C10orf116", "PERP", "MANSC1", "DSC2",
  "POF1B", "SERINC5", "BIK", "ANXA9", "MALL", "EPN3",
  "STAP2", "FOXA1", "PYCARD", "ZNF165", "SLC37A1", "ANK3",
  "TSPAN15", "HNMT", "ABCC3", "SDC1", "CKMT1A", "TOB1",
  "B3GNT3", "TMC6", "CD9", "ADAP1", "ATP1B1", "SHANK2",
  "CYB561", "ERMP1", "RAB20", "MYH14", "CAPN1", "ALDH3B2",
  "TRIM31", "ARAP2", "SSH3", "ICA1", "ARHGEF5", "ALOX5",
  "RHOD", "TMPRSS2", "MTUS1", "CYP4F3", "PPFIBP2", "RABGAP1L",
  "PLXNB2", "MGST2", "OR7E14P", "EVPL", "CD46", "KRT15",
  "CNKSR1", "BLNK", "COMT", "ANXA4", "TNFSF13", "OCLN",
  "SLC9A3R1", "XBP1"
)

Mesenchymal_genes <- c(
  "VIM", "ZEB1", "EMP3", "SACS", "AXL", "LOXL2",
  "SPARC", "FHL1", "FERMT2", "TUBA1A", "TMEM158", "CALD1",
  "LGALS1", "PMP22", "MSN", "GLYR1", "MAP1B", "AP1S2",
  "GJA1", "DENND5A", "C12orf24", "TPM2", "TUBB6", "SRPX",
  "ANK2", "CHN1", "SH2B3", "LEPRE1", "ETV1", "SOBP",
  "AKAP12", "TGFB1I1", "SERPINE1", "SOAT1", "COL5A2", "LHFP",
  "CEP170", "POPDC3", "TRPC1", "KDELC1", "MYL9", "BAG2",
  "FSTL1", "MXRA7", "GFPT2", "RECK", "TMEFF1", "PTRF"
)

#### Check signature sizes

length(Epithelial_genes)
length(Mesenchymal_genes)




#### 31. Check gene availability in RNA assay

DefaultAssay(CSC_obj) <- "RNA"

available_genes <- rownames(CSC_obj[["RNA"]])

#### Identify matched and missing genes

Epithelial_present <- intersect(
  Epithelial_genes,
  available_genes
)

Epithelial_missing <- setdiff(
  Epithelial_genes,
  available_genes
)

Mesenchymal_present <- intersect(
  Mesenchymal_genes,
  available_genes
)

Mesenchymal_missing <- setdiff(
  Mesenchymal_genes,
  available_genes
)

#### Summarise gene availability

data.frame(
  Signature = c("Epithelial", "Mesenchymal"),
  Total_genes = c(
    length(Epithelial_genes),
    length(Mesenchymal_genes)
  ),
  Matched_genes = c(
    length(Epithelial_present),
    length(Mesenchymal_present)
  ),
  Missing_genes = c(
    length(Epithelial_missing),
    length(Mesenchymal_missing)
  )
)

#### List missing genes

Epithelial_missing
Mesenchymal_missing


#### 32. Calculate epithelial and mesenchymal UCell scores

UCell_EMT_signatures <- list(
  Epithelial = Epithelial_present,
  Mesenchymal = Mesenchymal_present
)

#### Calculate UCell scores using RNA assay

CSC_obj <- AddModuleScore_UCell(
  obj = CSC_obj,
  features = UCell_EMT_signatures,
  assay = "RNA",
  slot = "data"
)

#### Check generated metadata columns

grep(
  "Epithelial|Mesenchymal",
  colnames(CSC_obj@meta.data),
  value = TRUE
)



#### 33. Prepare epithelial and mesenchymal plotting data

EMT_score_data <- FetchData(
  CSC_obj,
  vars = c(
    "CSC_new",
    "Epithelial_UCell",
    "Mesenchymal_UCell"
  ),
  assay = "RNA"
)

#### Retain classified cells

EMT_score_data <- EMT_score_data[
  !is.na(EMT_score_data$CSC_new),
]

#### Set CSC group order

EMT_score_data$CSC_new <- factor(
  EMT_score_data$CSC_new,
  levels = c("mCSC", "hCSC")
)

#### Check group sizes

table(EMT_score_data$CSC_new)

#### Summarise scores

summary(
  EMT_score_data[, c(
    "Epithelial_UCell",
    "Mesenchymal_UCell"
  )]
)


#### 34. Plot epithelial and mesenchymal UCell scores

#### Epithelial score

p_epithelial <- ggplot(
  EMT_score_data,
  aes(x = CSC_new, y = Epithelial_UCell, fill = CSC_new)
) +
  geom_violin(
    trim = TRUE,
    color = "black"
  ) +
  geom_boxplot(
    width = 0.18,
    fill = "white",
    outlier.shape = NA
  ) +
  scale_fill_manual(values = ucell_colors) +
  labs(
    x = NULL,
    y = "Epithelial UCell score"
  ) +
  ucell_theme

#### Mesenchymal score

p_mesenchymal <- ggplot(
  EMT_score_data,
  aes(x = CSC_new, y = Mesenchymal_UCell, fill = CSC_new)
) +
  geom_violin(
    trim = TRUE,
    color = "black"
  ) +
  geom_boxplot(
    width = 0.18,
    fill = "white",
    outlier.shape = NA
  ) +
  scale_fill_manual(values = ucell_colors) +
  labs(
    x = NULL,
    y = "Mesenchymal UCell score"
  ) +
  ucell_theme

#### Display plots

p_epithelial
p_mesenchymal

#### 35. Wilcoxon tests for epithelial and mesenchymal scores

#### Epithelial signature

wilcox.test(
  Epithelial_UCell ~ CSC_new,
  data = EMT_score_data,
  exact = FALSE
)

#### Mesenchymal signature

wilcox.test(
  Mesenchymal_UCell ~ CSC_new,
  data = EMT_score_data,
  exact = FALSE
)


#### 36. Define genes for dot plots

#### First panel: ACTN4, cytoskeletal and EMT markers

dot_genes_1 <- c(
  "ACTN4", "ACTN1", "MYH9", "MYH10", "FLNB",
  "PXN", "VCL", "ITGB1", "ITGB3", "ITGB4",
  "EPCAM", "VIM", "KRT14", "KRT5", "KRT8",
  "KRT19", "CDH2", "CDH1", "SNAI1", "SNAI2",
  "TWIST1", "TWIST2", "ZEB1", "ZEB2"
)

#### Second panel: CSC and YAP/β-catenin markers

dot_genes_2 <- c(
  "POU5F1", "SOX2", "NANOG", "KLF4", "BMI1",
  "CD44", "ITGB4", "MYC", "ALDH1A1", "CTNNB1",
  "AXIN2", "TCF7", "LGR5", "WNT5A", "WNT7B",
  "FZD1", "FZD2", "FZD3", "FZD4", "FZD5",
  "FZD6", "FZD7", "FZD8", "FZD9", "FZD10",
  "YAP1", "WWTR1", "CTGF", "CYR61", "ANKRD1",
  "EGFR", "THY1", "CXCR4"
)
#### Set CSC identities

Idents(CSC_obj) <- "CSC_new"

#### Check classification

table(Idents(CSC_obj), useNA = "ifany")

#### Keep classified cells for plotting

CSC_plot <- subset(
  CSC_obj,
  subset = !is.na(CSC_new)
)


#### First panel: Cytoskeletal and EMT markers

p1 <- DotPlot(
  CSC_plot,
  features = rev(dot_genes_1),
  group.by = "CSC_new",
  assay = "RNA",
  scale = TRUE
) +
  scale_color_gradient(
    low = "#D9D9D9",
    high = "#0000FF"
  ) +
  scale_size(range = c(1.5, 8)) +
  coord_flip() +
  labs(
    x = NULL,
    y = NULL,
    color = "Average Expression",
    size = "Percent Expressed"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.y = element_text(
      size = 13,
      face = "bold",
      color = "black"
    ),
    axis.text.x = element_text(
      size = 15,
      face = "bold",
      color = "black"
    ),
    axis.line = element_line(
      linewidth = 0.9,
      color = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.8,
      color = "black"
    ),
    axis.ticks.length = unit(3, "pt"),
    legend.title = element_text(
      size = 12,
      face = "bold"
    ),
    legend.text = element_text(size = 11),
    plot.margin = margin(10, 12, 10, 10)
  )

p1


#### Second panel: CSC and YAP/beta-catenin markers

p2 <- DotPlot(
  CSC_plot,
  features = rev(dot_genes_2),
  group.by = "CSC_new",
  assay = "RNA",
  scale = TRUE
) +
  scale_color_gradient(
    low = "#D9D9D9",
    high = "#0000FF"
  ) +
  scale_size(range = c(1.5, 8)) +
  coord_flip() +
  labs(
    x = NULL,
    y = NULL,
    color = "Average Expression",
    size = "Percent Expressed"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.y = element_text(
      size = 13,
      face = "bold",
      color = "black"
    ),
    axis.text.x = element_text(
      size = 15,
      face = "bold",
      color = "black"
    ),
    axis.line = element_line(
      linewidth = 0.9,
      color = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.8,
      color = "black"
    ),
    axis.ticks.length = unit(3, "pt"),
    legend.title = element_text(
      size = 12,
      face = "bold"
    ),
    legend.text = element_text(size = 11),
    plot.margin = margin(10, 12, 10, 10)
  )

p2


#### Save processed CSC Seurat object

saveRDS(
  CSC_obj,
  file = "CSC_obj_processed.rds"
)
