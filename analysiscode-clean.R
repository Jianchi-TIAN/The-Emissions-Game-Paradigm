# Regression analyses for the Emissions Game Paradigm.
# P1 = early; P2 = middle; P3 = late.
# S1 = high emissions; S3 = negative emissions; S24 = net-zero emissions.

library(readxl)
library(sandwich)
library(lmtest)
library(emmeans)
library(interactions)
library(ggplot2)

# Data preparation ------------------------------------------------------------

analysis_args <- commandArgs(trailingOnly = TRUE)
data_directory <- if (length(analysis_args) > 0L) analysis_args[[1L]] else "."
player_data <- read_xlsx(
  file.path(data_directory, "subject-data.xlsx"),
  sheet = "Sheet1"
)

player_data$Incomelevel <- factor(player_data$Incomelevel, levels = c(0, 1))
player_data$Sex <- factor(player_data$Sex)

standardize_columns <- c(
  "P1S1", "P1S3", "P1S24",
  "P2S1", "P2S3", "P2S24",
  "P3S1", "P3S3", "P3S24",
  "Age", "Initialproduction", "PersonalNorm"
)
player_data[paste0(standardize_columns, "_std")] <- lapply(
  player_data[standardize_columns],
  function(values) as.numeric(scale(values))
)

# Group success: alternative omitted strategies (Tables S1-S3) -----------------

success_model_ref_high <- glm(
  Success ~
    (P1S3 + P1S24 + P2S3 + P2S24 + P3S3 + P3S24) * Incomelevel +
    Age + Sex + Initialproduction,
  data = player_data,
  family = binomial(link = "logit")
)

success_model_ref_negative <- glm(
  Success ~
    (P1S1 + P1S24 + P2S1 + P2S24 + P3S1 + P3S24) * Incomelevel +
    Age + Sex + Initialproduction,
  data = player_data,
  family = binomial(link = "logit")
)

success_model_ref_net_zero <- glm(
  Success ~
    (P1S3 + P1S1 + P2S3 + P2S1 + P3S3 + P3S1) * Incomelevel +
    Age + Sex + Initialproduction,
  data = player_data,
  family = binomial(link = "logit")
)

success_models <- list(
  ref_high = success_model_ref_high,
  ref_net_zero = success_model_ref_net_zero,
  ref_negative = success_model_ref_negative
)

success_cluster_vcov <- lapply(
  success_models,
  function(model) vcovCL(model, cluster = ~ ExpID, type = "HC1")
)

success_cluster_tests <- Map(
  function(model, covariance) coeftest(model, vcov. = covariance),
  success_models,
  success_cluster_vcov
)
print(success_cluster_tests)

success_late_net_zero_trends <- emtrends(
  success_model_ref_high,
  specs = ~ Incomelevel,
  var = "P3S24",
  vcov. = success_cluster_vcov$ref_high
)
success_late_net_zero_slopes <- summary(
  success_late_net_zero_trends,
  infer = c(TRUE, TRUE),
  adjust = "none"
)
print(success_late_net_zero_slopes)

# Use the same clustered covariance matrix for the plotted confidence bands.
success_late_net_zero_plot <- interact_plot(
  success_model_ref_high,
  pred = "P3S24",
  modx = "Incomelevel",
  data = player_data,
  plot.points = FALSE,
  colors = "Qual1",
  interval = TRUE,
  int.width = 0.95,
  vcov = success_cluster_vcov$ref_high,
  modx.labels = c("Low Income", "High Income")
) +
  labs(
    x = "Late-period net-zero strategy proportion\n(high-emission strategy omitted)",
    y = "Predicted probability of group success",
    color = "Income Level"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(size = 12)
  )
print(success_late_net_zero_plot)

# Personal norms: early and late strategies (Tables S4-S9) ----------------------

norm_model_formulas <- list(
  early_high = P1S1_std ~ PersonalNorm_std * Incomelevel +
    Age_std + Sex + Initialproduction_std,
  early_negative = P1S3_std ~ PersonalNorm_std * Incomelevel +
    Age_std + Sex + Initialproduction_std,
  early_net_zero = P1S24_std ~ PersonalNorm_std * Incomelevel +
    Age_std + Sex + Initialproduction_std,
  late_high = P3S1_std ~ PersonalNorm_std * Incomelevel +
    P1S1_std + P2S1_std + Age_std + Sex + Initialproduction_std,
  late_negative = P3S3_std ~ PersonalNorm_std * Incomelevel +
    P1S3_std + P2S3_std + Age_std + Sex + Initialproduction_std,
  late_net_zero = P3S24_std ~ PersonalNorm_std * Incomelevel +
    P1S24_std + P2S24_std + Age_std + Sex + Initialproduction_std
)

norm_models <- lapply(
  norm_model_formulas,
  function(model_formula) lm(model_formula, data = player_data)
)
norm_model_summaries <- lapply(norm_models, summary)

norm_cluster_vcov <- lapply(
  norm_models,
  function(model) vcovCL(model, cluster = ~ ExpID, type = "HC1")
)
norm_cluster_tests <- Map(
  function(model, covariance) coeftest(model, vcov. = covariance),
  norm_models,
  norm_cluster_vcov
)
print(norm_model_summaries)
print(norm_cluster_tests)

# Income-specific slopes ------------------------------------------------------

calculate_norm_slopes <- function(model, covariance) {
  norm_term <- "PersonalNorm_std"
  interaction_term <- "PersonalNorm_std:Incomelevel1"
  model_coefficients <- coef(model)

  low_slope <- unname(model_coefficients[norm_term])
  high_slope <- unname(
    model_coefficients[norm_term] + model_coefficients[interaction_term]
  )
  low_se <- sqrt(covariance[norm_term, norm_term])
  high_se <- sqrt(
    covariance[norm_term, norm_term] +
      covariance[interaction_term, interaction_term] +
      2 * covariance[norm_term, interaction_term]
  )

  data.frame(
    Incomelevel = c("Low-income Players", "High-income Players"),
    Slope = c(low_slope, high_slope),
    Lower = c(low_slope - 1.96 * low_se, high_slope - 1.96 * high_se),
    Upper = c(low_slope + 1.96 * low_se, high_slope + 1.96 * high_se)
  )
}

norm_simple_slopes <- Map(
  calculate_norm_slopes,
  norm_models,
  norm_cluster_vcov
)

strategy_labels <- c(
  "high emissions", "negative emissions", "net-zero emissions"
)
norm_model_metadata <- data.frame(
  Model = names(norm_models),
  Strategy = rep(strategy_labels, times = 2),
  Period = rep(c("Early period", "Late period"), each = 3)
)

norm_slopes_by_model <- lapply(seq_along(norm_simple_slopes), function(index) {
  model_slopes <- norm_simple_slopes[[index]]
  data.frame(
    Strategy = norm_model_metadata$Strategy[index],
    model_slopes,
    Period = norm_model_metadata$Period[index]
  )
})
norm_plot_data <- do.call(rbind, norm_slopes_by_model)
rownames(norm_plot_data) <- NULL

norm_early_slopes <- norm_plot_data[
  norm_plot_data$Period == "Early period",
  c("Strategy", "Incomelevel", "Slope", "Lower", "Upper")
]
norm_late_slopes <- norm_plot_data[
  norm_plot_data$Period == "Late period",
  c("Strategy", "Incomelevel", "Slope", "Lower", "Upper")
]
rownames(norm_late_slopes) <- NULL
print(norm_early_slopes)
print(norm_late_slopes)

# Combined figure: computed directly from the six fitted models ----------------

norm_plot_data$Period <- factor(
  norm_plot_data$Period,
  levels = c("Early period", "Late period")
)
norm_plot_data$Incomelevel <- factor(
  norm_plot_data$Incomelevel,
  levels = c("High-income Players", "Low-income Players")
)
norm_plot_data$Strategy <- factor(
  norm_plot_data$Strategy,
  levels = strategy_labels
)

norm_early_late_plot <- ggplot(
  norm_plot_data,
  aes(x = Slope, y = Strategy, colour = Incomelevel)
) +
  geom_vline(
    xintercept = 0,
    colour = "grey50",
    linetype = "dashed",
    linewidth = 0.4
  ) +
  geom_errorbar(
    aes(xmin = Lower, xmax = Upper),
    orientation = "y",
    width = 0.15,
    linewidth = 0.5
  ) +
  geom_point(size = 3.5) +
  facet_grid(Incomelevel ~ Period, scales = "fixed") +
  scale_colour_manual(values = c(
    "High-income Players" = "#E41A1C",
    "Low-income Players" = "#377EB8"
  )) +
  labs(
    x = "Association with personal norms",
    y = "Emissions strategy"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(colour = "black", linewidth = 0.4),
    axis.text = element_text(size = 13, colour = "black"),
    axis.title.x = element_text(size = 16, margin = margin(t = 10)),
    strip.background = element_blank(),
    strip.text.x = element_text(size = 16, face = "bold"),
    strip.text.y = element_text(size = 12, face = "bold", angle = 0),
    panel.spacing.x = grid::unit(1, "lines"),
    panel.spacing.y = grid::unit(1, "lines"),
    legend.position = "none",
    plot.margin = margin(10, 15, 10, 10)
  )
print(norm_early_late_plot)
