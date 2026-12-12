#### STEP 1 — Load the original GSE109761 dataset

library(SingleCellExperiment)

sce_hs <- readRDS(
  gzfile("GSE109761_sce_hs.rds.gz")
)

#### Inspect the original object

print(sce_hs)

dim(sce_hs)

assayNames(sce_hs)

class(sce_hs)

colnames(colData(sce_hs))

head(as.data.frame(colData(sce_hs)))




#### STEP 2 — Select pure patient-derived CTCs

meta <- as.data.frame(colData(sce_hs))

pure_patient_ctc <- meta$origin == "patient" &
  meta$sample_cell_cat %in% c(
    "CTC.single.ctc",
    "CTC.cluster.ctc"
  )

sce_ctc96 <- sce_hs[, pure_patient_ctc]

#### Check selected CTCs

dim(sce_ctc96)

table(sce_ctc96$sample_cell_cat)

table(sce_ctc96$use)




#### STEP 3 — Calculate QC metrics for 96 patient CTCs

meta_ctc96 <- as.data.frame(colData(sce_ctc96))

#### Identify ERCC genes

ercc_genes <- rownames(sce_ctc96)[
  rowData(sce_ctc96)$is.ercc
]

#### Extract raw counts

counts_ctc96 <- assay(sce_ctc96, "counts")

#### Calculate detected genes per cell

detected_genes <- colSums(counts_ctc96 > 0)

#### Calculate ERCC counts

ercc_counts <- colSums(
  counts_ctc96[
    rownames(counts_ctc96) %in% ercc_genes,
    ,
    drop = FALSE
  ]
)

#### Calculate endogenous counts

endogenous_counts <- colSums(
  counts_ctc96[
    !rownames(counts_ctc96) %in% ercc_genes,
    ,
    drop = FALSE
  ]
)

#### Calculate ERCC percentage

percent_ercc <- 100 * ercc_counts /
  (ercc_counts + endogenous_counts)

#### Assemble QC table

qc96 <- data.frame(
  cell = colnames(sce_ctc96),
  CTC_type = meta_ctc96$sample_cell_cat,
  use = meta_ctc96$use,
  detected_genes = detected_genes,
  ercc_counts = ercc_counts,
  endogenous_counts = endogenous_counts,
  percent_ercc = percent_ercc
)

#### Inspect QC metrics

summary(qc96$detected_genes)
summary(qc96$percent_ercc)






#### STEP 4 — Apply QC criterion

qc96$our_QC <- ifelse(
  qc96$detected_genes < 2000 &
    qc96$percent_ercc > 80,
  "FAIL",
  "PASS"
)

#### Compare our QC with the authors' use flag

table(qc96$our_QC, useNA = "ifany")

table(
  Our_QC = qc96$our_QC,
  Authors_use = qc96$use
)

#### Identify cells failing reference QC

qc_failed_now <- qc96$cell[
  qc96$our_QC == "FAIL"
]

length(qc_failed_now)

qc_failed_now

#### Compare independently calculated QC with authors' annotation

table(
  Our_QC = qc96$our_QC,
  Authors_use = qc96$use
)





#### STEP 5 — Retain the original reference QC exclusions

qc_failed_reference <- c(
  "Br45_CTC_3",
  "Br38_12",
  "Br39_21",
  "Br38_6",
  "Br39_20",
  "Br16_2",
  "Br46_1_45",
  "Br38_5",
  "Br61_CTC___46"
)

sce_ctc87 <- sce_ctc96[
  ,
  !colnames(sce_ctc96) %in% qc_failed_reference
]

#### Check selected CTCs

dim(sce_ctc87)

table(sce_ctc87$sample_cell_cat)

table(sce_ctc87$use)





#### STEP 6 — Remove ERCC genes

is_ercc <- grepl("^ERCC-", rownames(sce_ctc87))

table(is_ercc)

sce_ctc87_noERCC <- sce_ctc87[!is_ercc, ]

#### Verify ERCC removal

dim(sce_ctc87_noERCC)

sum(grepl("^ERCC-", rownames(sce_ctc87_noERCC)))







#### STEP 7 — Custom library-size normalization

#### Extract raw counts
counts_raw <- assay(sce_ctc87_noERCC, "counts")

#### Calculate library size for each cell
library_size <- colSums(counts_raw)

#### Normalize to 10,000 counts per cell
counts_norm10k <- sweep(
  counts_raw,
  2,
  library_size,
  "/"
) * 10000

#### Log1p transformation
logcounts_ref <- log1p(counts_norm10k)

#### Store normalized expression as a separate assay
assay(sce_ctc87_noERCC, "logcounts_ref") <- logcounts_ref

#### Verify normalization
dim(assay(sce_ctc87_noERCC, "logcounts_ref"))

summary(colSums(counts_norm10k))

range(logcounts_ref)






#### STEP 8 — Identify variable genes

expr_ref <- assay(sce_ctc87_noERCC, "logcounts_ref")

#### Number of cells in which each gene is detected
detected_cells <- rowSums(expr_ref > 0)

#### Retain genes detected in at least 5 cells
expr_filtered <- expr_ref[detected_cells >= 5, ]

#### Calculate gene-wise variance
gene_variance_ref <- apply(
  expr_filtered,
  1,
  var
)

#### Rank genes by decreasing variance
gene_variance_ref <- sort(
  gene_variance_ref,
  decreasing = TRUE
)

#### Select top 2,000 variable genes
top2000_ref <- names(gene_variance_ref)[1:2000]

#### Extract expression matrix
expr_top2000 <- expr_ref[top2000_ref, ]

#### Verify
dim(expr_filtered)
length(top2000_ref)
dim(expr_top2000)
head(gene_variance_ref)




#### STEP 9 — Perform PCA

pca_input <- t(expr_top2000)

pca_ref <- prcomp(
  pca_input,
  center = TRUE,
  scale. = FALSE
)

#### Verify PCA

dim(pca_ref$x)

head(pca_ref$sdev)

head(
  summary(pca_ref)$importance,
  3
)





#### STEP 10 — UMAP using first 15 PCs

set.seed(123)

umap_ref <- uwot::umap(
  pca_ref$x[, 1:15],
  n_neighbors = 10,
  min_dist = 0.3,
  metric = "cosine",
  n_components = 2
)

#### Assign cell names
rownames(umap_ref) <- rownames(pca_ref$x)

#### Store UMAP in SingleCellExperiment
reducedDim(sce_ctc87_noERCC, "UMAP") <- umap_ref

#### Verify UMAP
dim(reducedDim(sce_ctc87_noERCC, "UMAP"))

head(reducedDim(sce_ctc87_noERCC, "UMAP"))




#### STEP 11 — Plot reference UMAP

umap_df <- as.data.frame(
  reducedDim(sce_ctc87_noERCC, "UMAP")
)

colnames(umap_df) <- c("UMAP_1", "UMAP_2")

umap_df$cell <- rownames(umap_df)

umap_df$CTC_type <- sce_ctc87_noERCC$sample_cell_cat[
  match(umap_df$cell, colnames(sce_ctc87_noERCC))
]

library(ggplot2)

ggplot(
  umap_df,
  aes(x = UMAP_1, y = UMAP_2, color = CTC_type)
) +
  geom_point(size = 2.8, alpha = 0.85) +
  theme_classic() +
  labs(
    title = "UMAP of 87 patient-derived CTCs",
    x = "UMAP 1",
    y = "UMAP 2",
    color = "CTC type"
  )






#### STEP 11 — Louvain clustering using first 15 PCs

pc_use87 <- pca_ref$x[, 1:15]

k <- 8

knn87 <- FNN::get.knn(
  pc_use87,
  k = k
)

edges87 <- cbind(
  rep(seq_len(nrow(pc_use87)), each = k),
  as.vector(t(knn87$nn.index))
)

g87 <- igraph::graph_from_edgelist(
  edges87,
  directed = FALSE
)

clust87 <- igraph::cluster_louvain(g87)

cluster_id87 <- factor(
  igraph::membership(clust87)
)

names(cluster_id87) <- rownames(pc_use87)

sce_ctc87_noERCC$cluster <- cluster_id87

#### Verify cluster assignments

table(sce_ctc87_noERCC$cluster)

length(unique(sce_ctc87_noERCC$cluster))






#### STEP 12 — UMAP coloured by Louvain clusters

umap_df <- as.data.frame(
  reducedDim(sce_ctc87_noERCC, "UMAP")
)

colnames(umap_df) <- c("UMAP1", "UMAP2")

umap_df$Cluster <- factor(
  sce_ctc87_noERCC$cluster[
    match(
      rownames(umap_df),
      colnames(sce_ctc87_noERCC)
    )
  ],
  levels = as.character(1:7)
)

library(ggplot2)

ggplot(
  umap_df,
  aes(x = UMAP1, y = UMAP2, color = Cluster)
) +
  geom_point(size = 2.8, alpha = 0.85) +
  labs(
    x = "UMAP1",
    y = "UMAP2",
    color = "Cluster"
  ) +
  theme_classic()




#### STEP 13 — Define hCSC and mCSC using CD44 and ITGB4

#### Extract expression from logcounts_ref
cd44_87 <- as.numeric(
  assay(sce_ctc87_noERCC, "logcounts_ref")[
    "CD44",
    colnames(sce_ctc87_noERCC)
  ]
)

itgb4_87 <- as.numeric(
  assay(sce_ctc87_noERCC, "logcounts_ref")[
    "ITGB4",
    colnames(sce_ctc87_noERCC)
  ]
)

#### Construct CSC classification table
csc87 <- data.frame(
  GSM = colnames(sce_ctc87_noERCC),
  CD44 = cd44_87,
  ITGB4 = itgb4_87,
  CTC_type = sce_ctc87_noERCC$sample_cell_cat
)

#### Classify CSC populations
csc87$CSC_status <- ifelse(
  csc87$CD44 >= 1.0 & csc87$ITGB4 > 0,
  "hCSC",
  ifelse(
    csc87$CD44 >= 1.0 & csc87$ITGB4 == 0,
    "mCSC",
    NA
  )
)

#### Check CSC classification
table(csc87$CSC_status, useNA = "ifany")

#### Check CSC distribution across CTC types
table(
  csc87$CSC_status,
  csc87$CTC_type,
  useNA = "ifany"
)





#### STEP 14 — UMAP highlighting mCSC and hCSC

umap_csc_df <- as.data.frame(
  reducedDim(sce_ctc87_noERCC, "UMAP")
)

colnames(umap_csc_df) <- c("UMAP1", "UMAP2")

umap_csc_df$GSM <- rownames(umap_csc_df)

umap_csc_df$CSC_status <- csc87$CSC_status[
  match(umap_csc_df$GSM, csc87$GSM)
]

umap_csc_df$CSC_group <- ifelse(
  is.na(umap_csc_df$CSC_status),
  "Other CTCs",
  umap_csc_df$CSC_status
)

umap_csc_df$CSC_group <- factor(
  umap_csc_df$CSC_group,
  levels = c("Other CTCs", "mCSC", "hCSC")
)

#### Plot UMAP

ggplot(
  umap_csc_df,
  aes(x = UMAP1, y = UMAP2, color = CSC_group)
) +
  geom_point(size = 2.8, alpha = 0.85) +
  scale_color_manual(
    values = c(
      "Other CTCs" = "#BDBDBD",
      "mCSC" = "#D9A441",
      "hCSC" = "#7A5195"
    )
  ) +
  labs(
    x = "UMAP1",
    y = "UMAP2",
    color = "CSC population"
  ) +
  theme_classic()






#### Plot CD44 vs ITGB4 expression for CSC classification

library(ggplot2)

csc87$CSC_state <- ifelse(
  is.na(csc87$CSC_status),
  "NA",
  csc87$CSC_status
)

csc87$CSC_state <- factor(
  csc87$CSC_state,
  levels = c("hCSC", "mCSC", "NA")
)

ggplot(
  csc87,
  aes(x = CD44, y = ITGB4, color = CSC_state)
) +
  geom_point(size = 3, alpha = 0.9) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    color = "black",
    linewidth = 0.7
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "black",
    linewidth = 0.7
  ) +
  scale_color_manual(
    values = c(
      "hCSC" = "#C43B3B",
      "mCSC" = "#2166AC",
      "NA" = "#BDBDBD"
    )
  ) +
  scale_x_continuous(
    limits = c(0, 3),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    x = "CD44 expression",
    y = "ITGB4 expression",
    color = "CSC state"
  ) +
  theme_classic() +
  theme(
    axis.title = element_text(
      size = 13,
      face = "bold"
    ),
    axis.text = element_text(size = 11),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10)
  )





#### Percentage of mCTC and hCTC populations

library(ggplot2)

csc_percentage <- data.frame(
  CSC_type = factor(
    c("mCTC", "hCTC"),
    levels = c("mCTC", "hCTC")
  ),
  Percentage = c(
    sum(csc87$CSC_status == "mCSC", na.rm = TRUE),
    sum(csc87$CSC_status == "hCSC", na.rm = TRUE)
  )
)

csc_percentage$Percentage <-
  csc_percentage$Percentage /
  sum(csc_percentage$Percentage) * 100

ggplot(
  csc_percentage,
  aes(x = CSC_type, y = Percentage, fill = CSC_type)
) +
  geom_col(
    width = 0.65,
    color = "black",
    linewidth = 0.4
  ) +
  scale_fill_manual(
    values = c(
      "mCTC" = "#D9A441",
      "hCTC" = "#7A5195"
    )
  ) +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, 20),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = NULL,
    y = "Percentage of CTCs"
  ) +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.title.y = element_text(size = 13),
    axis.text = element_text(size = 11),
    axis.line = element_line(color = "black")
  )






#### ACTN4 expression in mCSC and hCSC

library(ggplot2)

#### Extract ACTN4 expression
actn4_expr <- assay(
  sce_ctc87_noERCC,
  "logcounts_ref"
)["ACTN4", ]

#### Add expression to CSC metadata
csc87$ACTN4 <- as.numeric(
  actn4_expr[match(csc87$GSM, names(actn4_expr))]
)

#### Retain classified CSC populations
ACTN4_CSC <- csc87[
  csc87$CSC_status %in% c("mCSC", "hCSC"),
]

ACTN4_CSC$CSC_status <- factor(
  ACTN4_CSC$CSC_status,
  levels = c("mCSC", "hCSC")
)

#### Violin plot with embedded boxplot
ggplot(
  ACTN4_CSC,
  aes(x = CSC_status, y = ACTN4, fill = CSC_status)
) +
  geom_violin(
    trim = TRUE,
    width = 0.85,
    color = "black",
    linewidth = 0.8
  ) +
  geom_boxplot(
    width = 0.20,
    fill = "white",
    color = "black",
    linewidth = 0.8,
    outlier.shape = NA
  ) +
  scale_fill_manual(
    values = c(
      "mCSC" = "#D9A441",
      "hCSC" = "#7A5195"
    )
  ) +
  labs(
    x = NULL,
    y = "ACTN4 expression"
  ) +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.title.y = element_text(
      size = 16,
      face = "bold"
    ),
    axis.text.x = element_text(
      size = 14,
      face = "bold",
      color = "black"
    ),
    axis.text.y = element_text(
      size = 12,
      color = "black"
    ),
    axis.line = element_line(
      linewidth = 1
    ),
    axis.ticks = element_line(
      linewidth = 1
    )
  )




#### NLS-ACTN4 signature scoring using UCell

#### Use the 43 classified CTCs
csc_cells <- csc87$GSM[!is.na(csc87$CSC_status)]

#### Extract normalized expression matrix
expr_csc <- assay(
  sce_ctc87_noERCC,
  "logcounts_ref"
)[, csc_cells, drop = FALSE]

#### Check NLS-ACTN4 gene overlap
NLS_ACTN4_present <- intersect(
  NLS_ACTN4_genes,
  rownames(expr_csc)
)

NLS_ACTN4_missing <- setdiff(
  NLS_ACTN4_genes,
  NLS_ACTN4_present
)

data.frame(
  Signature = "NLS_ACTN4",
  Total_genes = length(NLS_ACTN4_genes),
  Matched_genes = length(NLS_ACTN4_present),
  Missing_genes = length(NLS_ACTN4_missing)
)

#### Calculate independent UCell score
nls_ucell <- UCell::ScoreSignatures_UCell(
  expr_csc,
  features = list(
    NLS_ACTN4 = NLS_ACTN4_present
  )
)

#### Inspect UCell output structure

class(nls_ucell)
dim(nls_ucell)
str(nls_ucell)
head(nls_ucell)





#### Extract NLS-ACTN4 scores

nls_df <- data.frame(
  GSM = rownames(nls_ucell),
  NLS_ACTN4_UCell = as.numeric(
    nls_ucell[, "NLS_ACTN4_UCell"]
  )
)

#### Add CSC classification

nls_df$CSC_status <- csc87$CSC_status[
  match(nls_df$GSM, csc87$GSM)
]

nls_df$CSC_status <- factor(
  nls_df$CSC_status,
  levels = c("mCSC", "hCSC")
)

#### Verify scores

head(nls_df)

table(nls_df$CSC_status)

aggregate(
  NLS_ACTN4_UCell ~ CSC_status,
  data = nls_df,
  FUN = median
)





#### Partial EMT signature scoring using UCell

#### Check gene overlap
pEMT_partial_present <- intersect(
  pEMT_partial_total,
  rownames(expr_csc)
)

pEMT_partial_missing <- setdiff(
  pEMT_partial_total,
  rownames(expr_csc)
)

data.frame(
  Signature = "pEMT_partial",
  Total_genes = length(pEMT_partial_total),
  Matched_genes = length(pEMT_partial_present),
  Missing_genes = length(pEMT_partial_missing)
)

#### Calculate independent UCell score
pEMT_ucell <- UCell::ScoreSignatures_UCell(
  expr_csc,
  features = list(
    pEMT_partial = pEMT_partial_present
  )
)

#### Extract pEMT scores
pEMT_df <- data.frame(
  GSM = rownames(pEMT_ucell),
  pEMT_partial_UCell = as.numeric(
    pEMT_ucell[, "pEMT_partial_UCell"]
  )
)

#### Add CSC classification
pEMT_df$CSC_status <- csc87$CSC_status[
  match(pEMT_df$GSM, csc87$GSM)
]

pEMT_df$CSC_status <- factor(
  pEMT_df$CSC_status,
  levels = c("mCSC", "hCSC")
)

#### Verify scores
head(pEMT_df)

table(pEMT_df$CSC_status)

aggregate(
  pEMT_partial_UCell ~ CSC_status,
  data = pEMT_df,
  FUN = median
)






#### Stemness17 signature scoring using UCell

#### Check gene overlap
Stemness17_present <- intersect(
  Stemness17_genes,
  rownames(expr_csc)
)

Stemness17_missing <- setdiff(
  Stemness17_genes,
  rownames(expr_csc)
)

data.frame(
  Signature = "Stemness17",
  Total_genes = length(Stemness17_genes),
  Matched_genes = length(Stemness17_present),
  Missing_genes = length(Stemness17_missing)
)

#### Calculate independent UCell score
stemness_ucell <- UCell::ScoreSignatures_UCell(
  expr_csc,
  features = list(
    Stemness17 = Stemness17_present
  )
)

#### Extract Stemness17 scores
stemness_df <- data.frame(
  GSM = rownames(stemness_ucell),
  Stemness17_UCell = as.numeric(
    stemness_ucell[, "Stemness17_UCell"]
  )
)

#### Add CSC classification
stemness_df$CSC_status <- csc87$CSC_status[
  match(stemness_df$GSM, csc87$GSM)
]

stemness_df$CSC_status <- factor(
  stemness_df$CSC_status,
  levels = c("mCSC", "hCSC")
)

#### Verify scores
head(stemness_df)

table(stemness_df$CSC_status)

aggregate(
  Stemness17_UCell ~ CSC_status,
  data = stemness_df,
  FUN = median
)





#### Plot independent UCell scores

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

#### CTC CSC colours
ucell_colors <- c(
  "mCSC" = "#D9A441",
  "hCSC" = "#7A5195"
)

#### 1. NLS-ACTN4
p1 <- ggplot(
  nls_df,
  aes(x = CSC_status, y = NLS_ACTN4_UCell, fill = CSC_status)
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

#### 2. Partial EMT
p2 <- ggplot(
  pEMT_df,
  aes(x = CSC_status, y = pEMT_partial_UCell, fill = CSC_status)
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

#### 3. Stemness17
p3 <- ggplot(
  stemness_df,
  aes(x = CSC_status, y = Stemness17_UCell, fill = CSC_status)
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

#### Display separately
p1
p2
p3

#### Statistical significance testing

#### ACTN4 expression

wilcox.test(
  ACTN4 ~ CSC_status,
  data = ACTN4_CSC,
  exact = FALSE
)

#### NLS-ACTN4 signature

wilcox.test(
  NLS_ACTN4_UCell ~ CSC_status,
  data = nls_df,
  exact = FALSE
)

#### Partial EMT signature

wilcox.test(
  pEMT_partial_UCell ~ CSC_status,
  data = pEMT_df,
  exact = FALSE
)

#### Stemness17 signature

wilcox.test(
  Stemness17_UCell ~ CSC_status,
  data = stemness_df,
  exact = FALSE
)








#### Correlation between NLS-ACTN4 and partial EMT signatures

#### Merge scores using common CTC identifiers
cor_data <- merge(
  nls_df[, c("GSM", "NLS_ACTN4_UCell")],
  pEMT_df[, c("GSM", "pEMT_partial_UCell")],
  by = "GSM"
)

#### Keep complete observations
cor_data <- cor_data[
  complete.cases(cor_data),
]

#### Pearson correlation
cor_test <- cor.test(
  cor_data$NLS_ACTN4_UCell,
  cor_data$pEMT_partial_UCell,
  method = "pearson"
)

#### Display results
cor_test

#### Verify number of CTCs
nrow(cor_data)



#### NLS-ACTN4 versus partial EMT correlation plot

ggplot(
  cor_data,
  aes(x = NLS_ACTN4_UCell, y = pEMT_partial_UCell)
) +
  geom_point(
    color = "#D9A441",
    size = 2.5,
    alpha = 0.65
  ) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    color = "#7A5195",
    fill = "#7A5195",
    linewidth = 1,
    alpha = 0.15
  ) +
  labs(
    title = "CTC",
    x = "NLS signature score",
    y = "Partial EMT signature score"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 12, color = "black")
  )




############Save
#### Add CSC classification to the final CTC object

sce_ctc87_noERCC$CSC_status <- csc87$CSC_status[
  match(
    colnames(sce_ctc87_noERCC),
    csc87$GSM
  )
]

table(sce_ctc87_noERCC$CSC_status, useNA = "ifany")



#### Final CTC object verification

dim(sce_ctc87_noERCC)

assayNames(sce_ctc87_noERCC)

reducedDimNames(sce_ctc87_noERCC)

colnames(colData(sce_ctc87_noERCC))

table(sce_ctc87_noERCC$cluster)

table(sce_ctc87_noERCC$CSC_status, useNA = "ifany")

#### Save final CTC analysis object

saveRDS(
  sce_ctc87_noERCC,
  file = "CTC_final_analysis.rds"
)
