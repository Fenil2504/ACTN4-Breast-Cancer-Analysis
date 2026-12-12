#### Divide Basal samples into ACTN4 Low and High groups

basal_scores <- group_scores %>%
  filter(Group == "Basal")

ACTN4_median <- median(
  basal_scores$ACTN4_expression,
  na.rm = TRUE
)

basal_scores$ACTN4_median_group <- ifelse(
  basal_scores$ACTN4_expression <= ACTN4_median,
  "Low",
  "High"
)

basal_scores$ACTN4_median_group <- factor(
  basal_scores$ACTN4_median_group,
  levels = c("Low", "High")
)

#### Check median cutoff and group sizes

cat("ACTN4 median cutoff:", ACTN4_median, "\n")
print(table(basal_scores$ACTN4_median_group))

#### ACTN4 expression in Basal Low and High groups

ACTN4_median_colors <- c(
  "Low" = "#2F7548",
  "High" = "#B71C1C"
)

p_ACTN4_median <- ggplot(
  basal_scores,
  aes(
    x = ACTN4_median_group,
    y = ACTN4_expression,
    fill = ACTN4_median_group
  )
) +
  geom_boxplot(
    width = 0.58,
    linewidth = 0.65,
    outlier.shape = NA,
    color = "#333333"
  ) +
  scale_fill_manual(values = ACTN4_median_colors) +
  labs(
    x = NULL,
    y = "ACTN4 expression"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.title.y = element_text(face = "bold", size = 13),
    axis.text.x = element_text(
      face = "bold",
      color = "black",
      size = 13
    ),
    axis.text.y = element_text(color = "black", size = 11),
    legend.position = "none"
  )

print(p_ACTN4_median)

#### Define signatures for scoring

signatures <- list(
  NLS = NLS_ACTN4_genes,
  pEMT = pEMT_partial_total,
  Stemness = Stemness17_genes
)

#### Calculate signature scores within Basal samples

expr_basal <- expr_groups[
  ,
  basal_scores$Sample_ID,
  drop = FALSE
]

signature_results <- lapply(
  signatures,
  calculate_signature,
  expr = expr_basal
)

#### Combine signature scores

signature_scores <- data.frame(
  Sample_ID = colnames(expr_basal),
  NLS_score = signature_results$NLS$score[colnames(expr_basal)],
  pEMT_score = signature_results$pEMT$score[colnames(expr_basal)],
  Stemness_score = signature_results$Stemness$score[colnames(expr_basal)]
)

#### Check signature gene availability

for (i in names(signature_results)) {
  cat("\n", i, "\n")
  cat("Genes scored:", length(signature_results[[i]]$genes_used), "\n")
  cat("Missing genes:", length(signature_results[[i]]$genes_missing), "\n")
}

#### Check score distributions

summary(signature_scores[, -1])

#### Combine signature scores with ACTN4 groups

signature_data <- merge(
  basal_scores[, c(
    "Sample_ID",
    "Patient_ID",
    "ACTN4_expression",
    "ACTN4_median_group"
  )],
  signature_scores,
  by = "Sample_ID"
)

signature_data$ACTN4_median_group <- factor(
  signature_data$ACTN4_median_group,
  levels = c("Low", "High")
)

#### Verify sample matching and group sizes

stopifnot(
  nrow(signature_data) == 190,
  !anyDuplicated(signature_data$Sample_ID),
  !anyNA(signature_data[, c(
    "NLS_score",
    "pEMT_score",
    "Stemness_score"
  )])
)

print(table(signature_data$ACTN4_median_group))

#### Prepare signature data for plotting

signature_plot_data <- dplyr::bind_rows(
  signature_data %>%
    dplyr::transmute(
      ACTN4_group = ACTN4_median_group,
      Signature = "NLS signature",
      Score = NLS_score
    ),
  signature_data %>%
    dplyr::transmute(
      ACTN4_group = ACTN4_median_group,
      Signature = "Stemness signature",
      Score = Stemness_score
    ),
  signature_data %>%
    dplyr::transmute(
      ACTN4_group = ACTN4_median_group,
      Signature = "pEMT signature",
      Score = pEMT_score
    )
)

#### Calculate mean and 95% confidence intervals

signature_summary <- signature_plot_data %>%
  dplyr::group_by(Signature, ACTN4_group) %>%
  dplyr::summarise(
    N = dplyr::n(),
    Mean = mean(Score),
    SD = sd(Score),
    SE = SD / sqrt(N),
    CI_lower = Mean - qt(0.975, df = N - 1) * SE,
    CI_upper = Mean + qt(0.975, df = N - 1) * SE,
    .groups = "drop"
  )

print(signature_summary)


#### Define ACTN4 group colours

ACTN4_colors <- c(
  "Low" = "#2F7548",
  "High" = "#B71C1C"
)

#### Function to plot signature scores

plot_signature <- function(signature_name) {
  
  plot_df <- signature_summary %>%
    dplyr::filter(Signature == signature_name)
  
  ggplot(
    plot_df,
    aes(
      x = ACTN4_group,
      y = Mean,
      color = ACTN4_group
    )
  ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      color = "grey60",
      linewidth = 0.5
    ) +
    geom_errorbar(
      aes(ymin = CI_lower, ymax = CI_upper),
      width = 0.10,
      linewidth = 0.9
    ) +
    geom_point(size = 4) +
    scale_color_manual(values = ACTN4_colors) +
    scale_x_discrete(
      limits = c("Low", "High"),
      labels = c("Low", "High")
    ) +
    labs(
      x = NULL,
      y = "Mean signature score (95% CI)",
      title = signature_name
    ) +
    theme_classic(base_size = 13) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold", size = 14),
      axis.title.y = element_text(face = "bold"),
      axis.text = element_text(color = "black")
    )
}

#### NLS signature

p_NLS <- plot_signature("NLS signature")
print(p_NLS)

#### Stemness signature

p_Stemness <- plot_signature("Stemness signature")
print(p_Stemness)

#### pEMT signature

p_pEMT <- plot_signature("pEMT signature")
print(p_pEMT)





#### Calculate statistical significance between ACTN4-Low and ACTN4-High groups

stat_results <- data.frame(
  Signature = c("NLS signature", "Stemness signature", "pEMT signature"),
  p_value = c(
    wilcox.test(NLS_score ~ ACTN4_median_group, data = signature_data)$p.value,
    wilcox.test(Stemness_score ~ ACTN4_median_group, data = signature_data)$p.value,
    wilcox.test(pEMT_score ~ ACTN4_median_group, data = signature_data)$p.value
  )
)

#### Adjust p-values for multiple testing

stat_results$p_adj <- p.adjust(
  stat_results$p_value,
  method = "BH"
)

#### Display statistical results

print(stat_results)