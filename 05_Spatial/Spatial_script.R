#### Spatial transcriptomics preprocessing - CID44971
#### Preparation of Seurat object for downstream gene-signature scoring

#### 1. Load required libraries

library(Seurat)
library(SeuratObject)
library(Matrix)
library(dplyr)


#### 2. Define input directory

base_dir <- "/data1/fenilparmar/data2/Spatial"


#### 3. Read raw spatial counts

counts <- ReadMtx(
  mtx = file.path(
    base_dir,
    "seurat_spatial",
    "CID44971",
    "filtered_feature_bc_matrix",
    "matrix.mtx.gz"
  ),
  features = file.path(
    base_dir,
    "seurat_spatial",
    "CID44971",
    "filtered_feature_bc_matrix",
    "features.tsv.gz"
  ),
  cells = file.path(
    base_dir,
    "seurat_spatial",
    "CID44971",
    "filtered_feature_bc_matrix",
    "barcodes.tsv.gz"
  ),
  feature.column = 1
)


#### 4. Create Seurat object

obj <- CreateSeuratObject(
  counts = counts,
  project = "CID44971"
)


#### 5. Add original metadata

meta <- read.csv(
  file.path(
    base_dir,
    "seurat_spatial",
    "CID44971",
    "CID44971_metadata.csv"
  ),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

colnames(meta)[1] <- "barcode"

# Match metadata with Seurat barcodes
meta <- meta[
  match(colnames(obj), meta$barcode),
  ,
  drop = FALSE
]

stopifnot(
  all(meta$barcode == colnames(obj))
)

# Add metadata
obj$patientid <- meta$patientid
obj$subtype <- meta$subtype
obj$Classification <- meta$Classification


#### 6. Read spatial coordinates

coords <- read.csv(
  file.path(
    base_dir,
    "seurat_spatial",
    "CID44971",
    "spatial",
    "tissue_positions_list.csv"
  ),
  header = FALSE,
  stringsAsFactors = FALSE
)

colnames(coords) <- c(
  "barcode",
  "in_tissue",
  "array_row",
  "array_col",
  "pxl_row_in_fullres",
  "pxl_col_in_fullres"
)


#### 7. Match spatial coordinates with expression barcodes

# Retain all expression barcodes
# Do not filter using in_tissue

coords <- coords[
  match(colnames(obj), coords$barcode),
  ,
  drop = FALSE
]

stopifnot(
  all(coords$barcode == colnames(obj))
)

rownames(coords) <- coords$barcode

# Generate spatial spot identifiers
coords$stereo_id <- paste0(
  coords$pxl_col_in_fullres,
  "x",
  coords$pxl_row_in_fullres
)


#### 8. Add spatial information to Seurat metadata

obj$in_tissue <- coords$in_tissue
obj$array_row <- coords$array_row
obj$array_col <- coords$array_col
obj$pxl_row_in_fullres <- coords$pxl_row_in_fullres
obj$pxl_col_in_fullres <- coords$pxl_col_in_fullres
obj$stereo_id <- coords$stereo_id


#### 9. Normalize RNA expression

DefaultAssay(obj) <- "RNA"

obj <- NormalizeData(
  obj,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)


#### 10. Check processed object

obj

# Check available assays
Assays(obj)

# Check metadata
head(obj@meta.data)

# Check normalized expression
GetAssayData(
  obj,
  assay = "RNA",
  layer = "data"
)[1:5, 1:5]

# Check spatial coordinates
head(
  obj@meta.data[, c(
    "pxl_col_in_fullres",
    "pxl_row_in_fullres"
  )]
)









#### Spatial pathology annotation

library(ggplot2)
library(dplyr)

# Prepare plotting data
pathology_df <- obj@meta.data %>%
  mutate(
    Pathology = as.character(Classification),
    Pathology = ifelse(
      is.na(Pathology) | Pathology == "",
      "NA",
      Pathology
    )
  ) %>%
  filter(
    !is.na(pxl_col_in_fullres),
    !is.na(pxl_row_in_fullres)
  )

# Define pathology category order
pathology_df$Pathology <- factor(
  pathology_df$Pathology,
  levels = c(
    "Invasive cancer + lymphocytes",
    "DCIS",
    "Stroma",
    "Stroma + adipose tissue",
    "Normal + stroma + lymphocytes",
    "Lymphocytes",
    "Artefact",
    "NA"
  )
)

# Pathology colours
pathology_colors <- c(
  "Invasive cancer + lymphocytes" = "#D73027",
  "DCIS" = "#F46D43",
  "Stroma" = "#3F75AD",
  "Stroma + adipose tissue" = "#6BAED6",
  "Normal + stroma + lymphocytes" = "#9BD7E8",
  "Lymphocytes" = "#7B3294",
  "Artefact" = "#999999",
  "NA" = "#E8E8E8"
)

# Generate pathology annotation plot
p_pathology <- ggplot(
  pathology_df,
  aes(
    x = pxl_col_in_fullres,
    y = pxl_row_in_fullres,
    color = Pathology
  )
) +
  geom_point(
    size = 1.8,
    alpha = 1
  ) +
  coord_fixed() +
  scale_y_reverse() +
  scale_color_manual(
    values = pathology_colors,
    drop = FALSE
  ) +
  theme_void() +
  theme(
    legend.position = "right",
    legend.title = element_text(
      size = 11,
      face = "bold"
    ),
    legend.text = element_text(
      size = 10
    ),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14
    )
  ) +
  labs(
    title = "Pathology annotation",
    color = "Pathology"
  )

# Display plot
p_pathology






#### Spatial pEMT signature scoring using UCell

library(Seurat)
library(UCell)
library(ggplot2)
library(dplyr)

#### Identify pEMT signature genes present in the spatial object

pEMT_partial_spatial_present <- intersect(
  pEMT_partial_total,
  rownames(obj)
)

pEMT_partial_spatial_absent <- setdiff(
  pEMT_partial_total,
  rownames(obj)
)

cat("pEMT genes present:", length(pEMT_partial_spatial_present), "\n")
cat("pEMT genes absent:", length(pEMT_partial_spatial_absent), "\n")

print(pEMT_partial_spatial_absent)


#### Calculate pEMT UCell score

obj <- AddModuleScore_UCell(
  obj,
  features = list(
    pEMT_partial = pEMT_partial_spatial_present
  ),
  assay = "RNA"
)


#### Check pEMT UCell score

summary(obj$pEMT_partial_UCell)



#### Spatial NLS-ACTN4 signature scoring using UCell

#### Identify NLS-ACTN4 signature genes present in the spatial object

NLS_ACTN4_spatial_present <- intersect(
  NLS_ACTN4_genes,
  rownames(obj)
)

NLS_ACTN4_spatial_absent <- setdiff(
  NLS_ACTN4_genes,
  rownames(obj)
)

cat("NLS-ACTN4 genes present:", length(NLS_ACTN4_spatial_present), "\n")
cat("NLS-ACTN4 genes absent:", length(NLS_ACTN4_spatial_absent), "\n")

print(NLS_ACTN4_spatial_absent)


#### Calculate NLS-ACTN4 UCell score

obj <- AddModuleScore_UCell(
  obj,
  features = list(
    NLS_ACTN4 = NLS_ACTN4_spatial_present
  ),
  assay = "RNA"
)


#### Check NLS-ACTN4 UCell score

summary(obj$NLS_ACTN4_UCell)


#### Check both newly generated scores

grep(
  "UCell",
  colnames(obj@meta.data),
  value = TRUE
)




#### Spatial distribution of pEMT UCell score
#### Prepare plotting data

pEMT_plot_df <- obj@meta.data %>%
  mutate(
    x = pxl_col_in_fullres,
    y = pxl_row_in_fullres
  ) %>%
  filter(
    !is.na(x),
    !is.na(y),
    !is.na(pEMT_partial_UCell)
  )


#### Generate spatial pEMT plot

p_pEMT_spatial <- ggplot(
  pEMT_plot_df,
  aes(
    x = x,
    y = y,
    color = pEMT_partial_UCell
  )
) +
  geom_point(
    size = 1.8,
    alpha = 1
  ) +
  coord_fixed() +
  scale_y_reverse() +
  scale_color_gradientn(
    colours = c(
      "#0D47A1",
      "#4FA3A2",
      "#E8E7B0",
      "#E79A55",
      "#B71C1C"
    )
  ) +
  theme_void() +
  theme(
    legend.position = "right",
    legend.title = element_text(
      size = 11
    ),
    legend.text = element_text(
      size = 9
    ),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14
    )
  ) +
  labs(
    color = "UCell score",
    title = "pEMT signature score"
  )


#### Display plot

p_pEMT_spatial




#### Spatial distribution of NLS-ACTN4 UCell score
#### Prepare plotting data

NLS_ACTN4_plot_df <- obj@meta.data %>%
  mutate(
    x = pxl_col_in_fullres,
    y = pxl_row_in_fullres
  ) %>%
  filter(
    !is.na(x),
    !is.na(y),
    !is.na(NLS_ACTN4_UCell)
  )


#### Generate spatial NLS-ACTN4 plot

p_NLS_ACTN4_spatial <- ggplot(
  NLS_ACTN4_plot_df,
  aes(
    x = x,
    y = y,
    color = NLS_ACTN4_UCell
  )
) +
  geom_point(
    size = 1.8,
    alpha = 1
  ) +
  coord_fixed() +
  scale_y_reverse() +
  scale_color_gradientn(
    colours = c(
      "#0D47A1",
      "#4FA3A2",
      "#E8E7B0",
      "#E79A55",
      "#B71C1C"
    )
  ) +
  theme_void() +
  theme(
    legend.position = "right",
    legend.title = element_text(
      size = 11
    ),
    legend.text = element_text(
      size = 9
    ),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14
    )
  ) +
  labs(
    color = "UCell score",
    title = "NLS-ACTN4 signature score"
  )


#### Display plot

p_NLS_ACTN4_spatial


#### Summary of both spatial UCell scores

summary(
  obj@meta.data[, c(
    "pEMT_partial_UCell",
    "NLS_ACTN4_UCell"
  )]
)




#### Correlation between NLS-ACTN4 and pEMT signatures in spatial spots

cor_df <- obj@meta.data %>%
  dplyr::select(
    NLS_ACTN4_UCell,
    pEMT_partial_UCell
  ) %>%
  filter(
    complete.cases(.)
  )


#### Calculate Pearson correlation

cor_NLS_pEMT <- cor.test(
  cor_df$NLS_ACTN4_UCell,
  cor_df$pEMT_partial_UCell,
  method = "pearson"
)


#### Display correlation results

cat("NLS-ACTN4 vs pEMT — Pearson correlation\n")
cat("r =", round(cor_NLS_pEMT$estimate, 3), "\n")
cat(
  "P =",
  format.pval(cor_NLS_pEMT$p.value, digits = 4),
  "\n"
)

cat(
  "Number of spatial spots analysed:",
  nrow(cor_df),
  "\n"
)




##########################################################################
#### Scatter plot: NLS-ACTN4 vs pEMT UCell scores
##########################################################################

library(ggplot2)

p_NLS_pEMT_correlation <- ggplot(
  cor_df,
  aes(
    x = NLS_ACTN4_UCell,
    y = pEMT_partial_UCell
  )
) +
  geom_point(
    color = "grey50",
    size = 2,
    alpha = 0.45
  ) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    color = "#9E1B1B",
    fill = "#E6B8B8",
    linewidth = 1.2,
    alpha = 0.4
  ) +
  labs(
    x = "NLS signature score",
    y = "pEMT signature score"
  ) +
  theme_classic() +
  theme(
    axis.text = element_text(
      color = "black",
      face = "bold",
      size = 12
    ),
    axis.title = element_text(
      color = "black",
      face = "bold",
      size = 14
    ),
    axis.line = element_line(
      color = "black",
      linewidth = 1
    ),
    axis.ticks = element_line(
      color = "black",
      linewidth = 1
    )
  )


#### Display correlation plot

p_NLS_pEMT_correlation

#### Pearson correlation: NLS-ACTN4 vs pEMT in spatial spots

cor_NLS_pEMT

#### Save spatial object with NLS-ACTN4 and pEMT UCell scores
saveRDS(obj, file = "Spatial_CID44971_UCell_scored.rds")

obj <- readRDS("Spatial_CID44971_UCell_scored.rds")
