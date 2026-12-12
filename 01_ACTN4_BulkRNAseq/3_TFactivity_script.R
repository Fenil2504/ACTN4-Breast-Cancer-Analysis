#### Prepare clean 8-sample DESeq2 object

library(DESeq2)
library(decoupleR)
library(dplyr)
library(ggplot2)

selected_samples <- c(
  "CTL1", "CTL2",
  "85-1", "85-2",
  "NLS1", "NLS2",
  "NES1", "NES2"
)

#### Extract raw counts

raw_counts_8 <- counts(
  dds_KD1[, selected_samples],
  normalized = FALSE
)

#### Extract sample metadata

sample_metadata_8 <- as.data.frame(
  colData(dds_KD1[, selected_samples])
)

sample_metadata_8 <- sample_metadata_8[
  colnames(raw_counts_8),
  ,
  drop = FALSE
]

sample_metadata_8$condition <- factor(
  as.character(sample_metadata_8$condition),
  levels = c("WT", "KD_1", "NLS", "NES")
)

#### Reconstruct 8-sample DESeq2 object

dds_8_clean <- DESeqDataSetFromMatrix(
  countData = round(raw_counts_8),
  colData = sample_metadata_8,
  design = ~ condition
)

dds_8_clean <- estimateSizeFactors(dds_8_clean)

dds_8_clean <- DESeq(dds_8_clean)


#### Load CollecTRI network

collectri_file <- "/data1/fenilparmar/data2/Sumon_data/RNAseq/Final_analysis_script_objects/Oct26_Script_object/Raw_bulk/CollecTRI.csv"

collectri_raw <- read.csv(
  collectri_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

collectri <- unique(data.frame(
  source = collectri_raw$source,
  target = collectri_raw$target,
  mor = as.numeric(collectri_raw$weight)
))

collectri <- collectri[
  collectri$target %in% rownames(dds_8_clean),
]

cat("Interactions retained:", nrow(collectri), "\n")
cat("Unique TFs:", length(unique(collectri$source)), "\n")


#### Calculate TF activity using ULM

res_NLS_NES <- results(
  dds_8_clean,
  contrast = c("condition", "NLS", "NES")
)

stats <- res_NLS_NES$stat
names(stats) <- rownames(res_NLS_NES)

stats <- stats[is.finite(stats)]
stats <- stats[!duplicated(names(stats))]

stat_mat <- matrix(
  stats,
  ncol = 1,
  dimnames = list(names(stats), "NLS_vs_NES")
)

ulm_res <- decoupleR::run_ulm(
  mat = stat_mat,
  network = collectri,
  .source = "source",
  .target = "target",
  .mor = "mor",
  minsize = 5
)


#### Apply BH correction

tf_activity <- as.data.frame(ulm_res) %>%
  mutate(
    padj = p.adjust(p_value, method = "BH")
  )


#### Select pathway-associated transcriptional regulators

pathway_tfs <- c(
  "TEAD4", "TEAD3", "TEAD2", "TEAD1",
  "TCF7L2", "TCF7L1", "TCF7", "LEF1",
  "CTNNB1", "WWTR1", "YAP1"
)

NLS_NES_TF_data <- tf_activity %>%
  filter(source %in% pathway_tfs) %>%
  mutate(
    neg_log10_p = -log10(pmax(p_value, 1e-300)),
    TF = factor(source, levels = rev(pathway_tfs))
  )


#### Check regulator availability

data.frame(
  TF = pathway_tfs,
  Present = pathway_tfs %in% NLS_NES_TF_data$source
)


#### Inspect TF activity results

NLS_NES_TF_data %>%
  dplyr::select(source, score, p_value, padj)


#### TF activity bubble plot: NLS vs NES

p_NLS_NES_TF <- ggplot(
  NLS_NES_TF_data,
  aes(
    x = score,
    y = TF,
    color = score
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey60",
    linewidth = 0.6
  ) +
  geom_point(
    size = 5,
    alpha = 0.9
  ) +
  scale_color_gradient2(
    low = "#3155B7",
    mid = "#F7F4F0",
    high = "#D94B45",
    midpoint = 0,
    name = "ULM score"
  ) +
  labs(
    title = "TF activity NLS vs NES",
    x = "ULM score",
    y = NULL
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 16,
      hjust = 0.5
    ),
    axis.text = element_text(color = "black"),
    axis.text.y = element_text(face = "bold"),
    axis.ticks.y = element_blank(),
    legend.position = "right"
  )

p_NLS_NES_TF