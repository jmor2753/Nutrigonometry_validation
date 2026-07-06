# ============================================================================
# nutrigonometry_FIGURES_AND_TABLES.R
#
# Produces all main-text and supplementary figures and tables for:
#   Morimoto, J. (in review). Trigonometric functions can be robust tools
#   for quantifying nutritional trade-offs in nutritional geometry landscapes.
#
# DEPENDENCIES: run AFTER all validation and application scripts, since this
# script reads their CSV outputs from outputs/. The only exception is the
# matrix figures (Figure 8), which are produced inline in
# applications/nutrigonometry_TRAITxENV_MATRIX.R.
#
# RUN ORDER:
#   1. validation/nutrigonometry_CENTRALITY_COMPARISON_STUDY.R
#   2. validation/nutrigonometry_TWOSURFACE_COVERAGE_STUDY.R
#   3. validation/nutrigonometry_CONVERGENCE_STUDY.R
#   4. validation/nutrigonometry_ANGLE_SEPARATION_UNIFIED_SWEEP.R
#   5. validation/nutrigonometry_EDGE_EDGE_STUDY.R
#   6. validation/nutrigonometry_PREVALENCE_STUDY.R
#   7. validation/nutrigonometry_CI_RELIABILITY.R
#   8. applications/nutrigonometry_REALDATA_LEE_EXAMPLE.R
#   9. applications/nutrigonometry_TRAITxENV_MATRIX.R
#  10. THIS SCRIPT
#
# Set working directory to the repository root before running:
#   setwd("/path/to/repository")
# ============================================================================

library(ggplot2)
library(patchwork)
library(dplyr)

# ============================================================================
# LOAD ALL OUTPUTS
# ============================================================================

# Centrality study
coverage_df    <- read.csv("outputs/Centrality_Coverage_Full.csv")
convergence_df <- read.csv("outputs/Centrality_Convergence_Full.csv")
cov_summary    <- aggregate(covered ~ method + curvature + position,
                            data = coverage_df, FUN = mean)

# Two-surface coverage study
coverage_study_df <- read.csv("outputs/Coverage_Full_Publication.csv")

# Convergence study
convergence_main_df <- read.csv("outputs/Convergence_Full_Publication.csv")
rate_df             <- read.csv("outputs/ConvergenceRate_Full_Publication.csv")

# Unified sweep
sweep_coverage_df    <- read.csv("outputs/UnifiedSweep_Coverage.csv")
sweep_convergence_df <- read.csv("outputs/UnifiedSweep_Convergence.csv")
sweep_rate_df        <- read.csv("outputs/UnifiedSweep_ConvergenceRate.csv")

# Prevalence
stage3_summary_df <- read.csv("outputs/Stage3_Prevalence_Summary.csv")

# Edge-edge
edge_edge_coverage_df   <- read.csv("outputs/EdgeEdge_Coverage.csv")
edge_edge_convergence_df <- read.csv("outputs/EdgeEdge_Convergence.csv")
edge_edge_rate_df        <- read.csv("outputs/EdgeEdge_ConvergenceRate.csv")

# ============================================================================
# TABLES (produced from loaded CSVs, written to outputs/)
# ============================================================================

# ---- Table 2: Centrality performance summary --------------------------------
cov_stats    <- aggregate(cbind(covered, ci_width, point_err) ~ method,
                          data = coverage_df, FUN = mean)
cov_width_cv <- aggregate(ci_width ~ method, data = coverage_df,
                          FUN = function(x) sd(x)/mean(x))
names(cov_width_cv)[2] <- "ci_width_cv"
cov_bias_sd  <- aggregate(point_err ~ method, data = coverage_df, FUN = sd)
names(cov_bias_sd)[2]  <- "sd_bias"
largest_N    <- max(convergence_df$N)
bias_large_N <- aggregate(bias ~ method,
                          data = convergence_df[convergence_df$N == largest_N, ],
                          FUN = mean)
names(bias_large_N)[2] <- "bias_at_largest_N"

table2 <- merge(cov_stats,    cov_width_cv, by = "method")
table2 <- merge(table2,       bias_large_N, by = "method")
table2 <- merge(table2,       cov_bias_sd,  by = "method")
table2 <- table2[, c("method", "covered", "ci_width", "ci_width_cv",
                     "point_err", "sd_bias", "bias_at_largest_N")]
names(table2) <- c("Method", "Empirical_coverage", "Mean_CI_width_deg",
                   "CI_width_CV", "Mean_bias", "SD_bias", "Bias_at_largest_N_deg")
method_order <- c("max", "circular_mean", "weighted_mean",
                  "trimmed_mean", "centroid")
table2 <- table2[match(method_order, table2$Method), ]
table2[, -1] <- round(table2[, -1], 4)
write.csv(table2, "outputs/Table1_Centrality_Summary.csv", row.names = FALSE)
cat("Table 2 (centrality) saved.\n")

# ---- Supplementary Table 1: Full 144-cell coverage -------------------------
supp1 <- coverage_study_df[, c("n_rails","magnitude","curvature",
                               "position","density","model",
                               "true_diff","coverage","coverage_se",
                               "mean_width","bias","rmse","bias_fraction_of_mse")]
names(supp1) <- c("N_rails","Magnitude","Curvature","Position","Density","Model",
                  "True_separation_deg","Empirical_coverage","Coverage_SE",
                  "Mean_CI_width_deg","Bias_deg","RMSE_deg","Bias_fraction_MSE")
supp1$Magnitude <- factor(supp1$Magnitude, levels = c("small","moderate","large"),
                          labels = c("Small (12\u00b0)","Moderate (35\u00b0)","Large (65\u00b0)"))
supp1$Position  <- ifelse(supp1$Position == "both_interior", "Both interior", "Interior and edge")
supp1$Curvature <- ifelse(supp1$Curvature == "symmetric", "Symmetric", "Elongated")
supp1$Model     <- ifelse(supp1$Model == "correctly_specified", "Correct", "Misspecified")
supp1$Density   <- ifelse(supp1$Density == "realistic_min", "3 levels/rail", "5 levels/rail")
supp1 <- supp1[order(supp1$Magnitude, supp1$N_rails,
                     supp1$Curvature, supp1$Position, supp1$Density, supp1$Model), ]
num_cols <- c("True_separation_deg","Empirical_coverage","Coverage_SE",
              "Mean_CI_width_deg","Bias_deg","RMSE_deg","Bias_fraction_MSE")
supp1[, num_cols] <- round(supp1[, num_cols], 4)
supp1$Below_0.90 <- ifelse(supp1$Empirical_coverage < 0.90, "Yes", "No")
write.csv(supp1, "outputs/SuppTable1_Coverage_Full144cells.csv", row.names = FALSE)
cat(sprintf("Supp Table 1 saved: %d rows, %d below 0.90.\n",
            nrow(supp1), sum(supp1$Below_0.90 == "Yes")))

# ---- Supplementary Table 2: Unified sweep -----------------------------------
supp2 <- sweep_coverage_df[, c("position","curvature","zone",
                               "true_diff","coverage","coverage_se",
                               "mean_width","bias","rmse","n_valid")]
names(supp2) <- c("Position","Curvature","Zone","True_separation_deg",
                  "Empirical_coverage","Coverage_SE","Mean_CI_width_deg",
                  "Bias_deg","RMSE_deg","N_valid_sims")
supp2$Position  <- ifelse(supp2$Position == "both_interior", "Both interior", "Interior and edge")
supp2$Curvature <- ifelse(supp2$Curvature == "symmetric", "Symmetric", "Elongated")
supp2$Zone      <- factor(supp2$Zone,
                          levels = c("boundary","lower_mid","middle","upper"),
                          labels = c("Boundary (0-2\u00b0)","Lower-middle (3-20\u00b0)",
                                     "Middle (25-55\u00b0)","Upper (65-70.7\u00b0)"))
supp2 <- supp2[order(supp2$Position, supp2$Curvature, supp2$True_separation_deg), ]
supp2[, c("True_separation_deg","Empirical_coverage","Coverage_SE",
          "Mean_CI_width_deg","Bias_deg","RMSE_deg")] <-
  round(supp2[, c("True_separation_deg","Empirical_coverage","Coverage_SE",
                  "Mean_CI_width_deg","Bias_deg","RMSE_deg")], 4)
supp2$Recovers_here <- FALSE
for (pos in unique(supp2$Position)) {
  for (curv in unique(supp2$Curvature)) {
    idx <- which(supp2$Position == pos & supp2$Curvature == curv &
                   supp2$Zone == "Boundary (0-2\u00b0)" &
                   supp2$Empirical_coverage >= 0.95)
    if (length(idx) > 0) supp2$Recovers_here[min(idx)] <- TRUE
  }
}
write.csv(supp2, "outputs/SuppTable2_UnifiedSweep.csv", row.names = FALSE)
cat(sprintf("Supp Table 2 saved: %d rows.\n", nrow(supp2)))

# ---- Supplementary Table 3: Prevalence -------------------------------------
supp3 <- stage3_summary_df[, c("n_rails","regime","prevalence","se","n_risky","n_total")]
names(supp3) <- c("N_rails","Sampling","Prevalence_degraded","Binomial_SE",
                  "N_classified_degraded","N_total_configurations")
supp3$Sampling  <- ifelse(supp3$Sampling == "uniform",
                          "Uniform [1, 50]", "Concentrated (1 + Exp(0.3))")
supp3$CI_lower  <- pmax(0, supp3$Prevalence_degraded - 1.96 * supp3$Binomial_SE)
supp3$CI_upper  <- pmin(1, supp3$Prevalence_degraded + 1.96 * supp3$Binomial_SE)
supp3           <- supp3[order(supp3$Sampling, supp3$N_rails), ]
supp3[, c("Prevalence_degraded","Binomial_SE","CI_lower","CI_upper")] <-
  round(supp3[, c("Prevalence_degraded","Binomial_SE","CI_lower","CI_upper")], 4)
supp3$Prevalence_pct <- round(supp3$Prevalence_degraded * 100, 1)
write.csv(supp3, "outputs/SuppTable3_Prevalence.csv", row.names = FALSE)
cat("Supp Table 3 saved.\n")

# ============================================================================
# FIGURE 2 (main text): Centrality comparison
# ============================================================================

p_coverage_by_method <- ggplot(cov_summary,
                               aes(x = method, y = covered, fill = method)) +
  geom_col() +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey40") +
  facet_grid(curvature ~ position) +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(x = "Centrality measure", y = "Empirical coverage (proportion)") +
  theme_linedraw(base_size = 15) +
  theme(axis.text.x  = element_text(angle = 90, hjust = 1, vjust = 0.5),
        legend.position  = "none",
        strip.text       = element_text(face = "bold", colour = "black"),
        strip.background = element_rect(fill = "grey95"),
        axis.title       = element_text(face = "bold")) +
  scale_fill_brewer(palette = "Set2")

p_convergence_bias <- ggplot(convergence_df,
                             aes(x = log10(N), y = bias, colour = method)) +
  geom_point(size = 1.8) + geom_line() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  facet_grid(curvature ~ position) +
  labs(x = "N (log scale)", y = "Bias (degrees)", colour = "Method") +
  theme_linedraw(base_size = 15) +
  theme(legend.position  = "none",
        strip.text       = element_text(face = "bold", colour = "black"),
        strip.background = element_rect(fill = "grey95"),
        axis.title       = element_text(face = "bold")) +
  scale_colour_brewer(palette = "Set2") +
  scale_x_continuous(labels = unique(round(log10(convergence_df$N), 2)),
                     breaks = unique(round(log10(convergence_df$N), 2)))

p_centrality_final <- wrap_plots(p_coverage_by_method, p_convergence_bias,
                                 ncol = 1) +
  plot_annotation(tag_levels = "a", tag_suffix = ".")

ggsave("outputs/Figure2_Centrality.png", p_centrality_final,
       width = 7, height = 10, dpi = 300, bg = "white")
cat("Figure 2 (centrality) saved.\n")

# ============================================================================
# FIGURES 3 + 4 (main text): Two-surface coverage and convergence
# ============================================================================

p_coverage_grid <- ggplot(coverage_study_df,
                          aes(x = position, y = coverage, color = model,
                              group = interaction(model, n_rails),
                              shape = as.factor(n_rails))) +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(ymin = pmax(0, coverage - 1.96*coverage_se),
                    ymax = pmin(1, coverage + 1.96*coverage_se)),
                width = 0.15, position = position_dodge(width = 0.45),
                linewidth = 0.4) +
  geom_point(alpha = 0.8, size = 2.5, position = position_dodge(width = 0.45)) +
  facet_grid(curvature + density ~ magnitude) +
  scale_y_continuous(limits = c(0, 1.05), breaks = seq(0, 1, 0.25)) +
  labs(x = "Position (Peaks)", y = "Empirical coverage",
       colour = "Model", shape = "Number of rails") +
  theme_linedraw(base_size = 20) +
  theme(axis.text.x    = element_text(angle = 90, hjust = 1, vjust = 0.5),
        legend.position  = "right",
        strip.text       = element_text(face = "bold", colour = "black", size = 12),
        strip.background = element_rect(fill = "grey95"),
        axis.title       = element_text(face = "bold")) +
  scale_color_manual("Model", values = c("chartreuse3","tomato3")) +
  scale_shape_manual("n rails",  values = c(19, 17, 15))

p_bias_main <- ggplot(convergence_main_df,
                      aes(x = log10(N), y = bias, colour = model,
                          linetype = position)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 1, alpha = 0.8) +
  geom_point(size = 2.5) +
  facet_grid(curvature ~ magnitude) +
  labs(x = "", y = "Bias (degrees)") +
  theme_linedraw(base_size = 20) +
  theme(legend.position  = "right",
        strip.text       = element_text(face = "bold", colour = "black"),
        strip.background = element_rect(fill = "grey95"),
        axis.title       = element_text(face = "bold"),
        axis.text.x      = element_text(angle = 90, vjust = 0.5)) +
  scale_color_manual("Model",           values = c("chartreuse3","tomato3")) +
  scale_linetype_manual("Position (Peaks)", values = c("solid","dotted")) +
  scale_x_continuous(labels = unique(round(log10(convergence_main_df$N), 1)),
                     breaks = unique(round(log10(convergence_main_df$N), 1)))

p_exponents_main <- ggplot(rate_df,
                           aes(x = exponent, xmin = ci_lower, xmax = ci_upper,
                               y = interaction(position, model, sep = "\n"),
                               colour = curvature)) +
  geom_vline(xintercept = -0.5, linetype = "solid",  colour = "black", linewidth = 0.5) +
  geom_vline(xintercept = -1/3, linetype = "dashed", colour = "black", linewidth = 0.5) +
  geom_errorbarh(height = 0.05) + geom_point(size = 3) +
  facet_wrap(~ magnitude, ncol = 3) +
  labs(x = "Rate exponent", y = NULL, colour = "Curvature") +
  theme_linedraw(base_size = 20) +
  theme(strip.text       = element_text(face = "bold", colour = "black"),
        strip.background = element_rect(fill = "grey95"),
        axis.text.x      = element_text(angle = 90, vjust = 0.5),
        axis.title       = element_text(face = "bold")) +
  scale_color_manual("Peak curvature", values = c("purple","orange"))

p_fallback <- ggplot(convergence_main_df,
                     aes(x = log10(N), y = fallback_rate, colour = model,
                         linetype = position)) +
  geom_line(linewidth = 1, alpha = 0.8) +
  geom_point(size = 2.5) +
  facet_grid(curvature ~ magnitude) +
  labs(x = "N (log scale)", y = "MC Fallback rate") +
  theme_linedraw(base_size = 20) +
  theme(legend.position  = "none",
        axis.text.x      = element_text(angle = 90, vjust = 0.5),
        strip.text       = element_text(face = "bold", colour = "black"),
        strip.background = element_rect(fill = "grey95"),
        axis.title       = element_text(face = "bold")) +
  scale_color_manual("Model",           values = c("chartreuse3","tomato3")) +
  scale_linetype_manual("Position (Peaks)", values = c("solid","dotted")) +
  scale_x_continuous(labels = unique(round(log10(convergence_main_df$N), 1)),
                     breaks = unique(round(log10(convergence_main_df$N), 1)))

# Figure 3: coverage grid only
ggsave("outputs/Figure3_Coverage.png", p_coverage_grid,
       width = 10, height = 8, dpi = 300, bg = "white")

# Figure 4: bias + fallback
p_fig4 <- wrap_plots(p_bias_main, p_fallback, ncol = 1) +
  plot_annotation(tag_levels = "a", tag_suffix = ".")
ggsave("outputs/Figure4_Coverage2.png", p_fig4,
       width = 12, height = 12, dpi = 300, bg = "white")

# Supplementary Figure S2: rate exponents
ggsave("outputs/FigureS2_Exponents_Coverage.png", p_exponents_main,
       width = 12, height = 5, dpi = 300, bg = "white")
cat("Figures 3, 4, S2 saved.\n")

# ============================================================================
# FIGURE 5 (main text): Angular separation sweep
# ============================================================================

p_coverage_full <- ggplot(sweep_coverage_df,
                          aes(x = true_diff, y = coverage,
                              colour = position, fill = position)) +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey40") +
  geom_ribbon(aes(ymin = coverage - 1.96*coverage_se,
                  ymax = coverage + 1.96*coverage_se),
              alpha = 0.15, colour = NA) +
  geom_line() + geom_point(size = 3) +
  facet_wrap(~ curvature, ncol = 2) +
  scale_x_continuous(trans = "log1p",
                     breaks = c(0.2, 0.5, 1, 2, 5, 10, 20, 35, 55, 70)) +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(x = "True angular separation (degrees, log1p scale)",
       y = "Empirical coverage") +
  theme_linedraw(base_size = 15) +
  theme(legend.position  = "top",
        strip.text       = element_text(face = "bold", colour = "black"),
        strip.background = element_rect(fill = "grey95"),
        axis.title       = element_text(face = "bold")) +
  scale_color_manual("Position (Peaks)", values = c("steelblue3","orchid3")) +
  scale_fill_manual("Position (Peaks)",  values = c("steelblue2","orchid2"))

p_exponents_sweep <- ggplot(
  sweep_rate_df %>% filter(target_sep <= 10) %>%
    mutate(true_diff_rounded = round(true_diff, 2)),
  aes(x = exponent, xmin = ci_lower, xmax = ci_upper,
      y = factor(true_diff_rounded),
      colour = position, shape = curvature)) +
  geom_vline(xintercept = -0.5,  linetype = "solid",  colour = "black", linewidth = 0.5) +
  geom_vline(xintercept = -1/3, linetype = "dashed", colour = "black", linewidth = 0.5) +
  geom_errorbarh(height = 0.08, linewidth = 0.6, alpha = 0.85,
                 position = position_dodge(width = 0.5)) +
  geom_point(size = 3, alpha = 0.95, position = position_dodge(width = 0.5)) +
  facet_grid(~ position, scales = "free_y", space = "free_y") +
  labs(x = "Rate exponent", y = "True angular separation") +
  theme_linedraw(base_size = 15) +
  theme(legend.position  = "top",
        strip.text       = element_text(face = "bold", colour = "black"),
        strip.background = element_rect(fill = "grey95", colour = "grey40"),
        axis.title       = element_text(face = "bold"),
        panel.grid.minor = element_blank()) +
  scale_color_manual("Position (Peaks)", values = c("steelblue3","orchid3")) +
  scale_shape_manual("Peak curvature",   values = c(16, 17))

p_sweep_final <- wrap_plots(p_coverage_full, p_exponents_sweep, ncol = 1) +
  plot_annotation(tag_levels = "a", tag_suffix = ".")

ggsave("outputs/Figure5_Sweep.png", p_sweep_final,
       width = 14, height = 14, dpi = 300, bg = "white")
cat("Figure 5 (sweep) saved.\n")

# ============================================================================
# FIGURE 6 (main text): Prevalence
# NOTE: p_validation_grid requires validation_grid and my_point_df objects
# which are produced by validation/nutrigonometry_CI_RELIABILITY.R.
# Source that script first, or load the saved validation grid object.
# ============================================================================

p_prevalence_by_rails <- ggplot(stage3_summary_df,
                                aes(x = factor(n_rails), y = prevalence,
                                    fill = regime)) +
  geom_col(position = "dodge") +
  geom_errorbar(aes(ymin = pmax(0, prevalence - 1.96*se),
                    ymax = pmin(1, prevalence + 1.96*se)),
                position = position_dodge(width = 0.9), width = 0.2) +
  scale_y_continuous(labels = scales::percent_format(), limits = c(0, 1)) +
  labs(x = "Number of rails", y = "Proportion classified risky", fill = NULL) +
  theme_linedraw(base_size = 15) +
  theme(legend.position  = "top",
        strip.text       = element_text(face = "bold", colour = "black"),
        strip.background = element_rect(fill = "grey95", colour = "grey40"),
        axis.title       = element_text(face = "bold"),
        panel.grid.minor = element_blank()) +
  scale_fill_manual("Sampling", values = c("turquoise3","khaki3"))

# p_validation_grid requires validation_grid and my_point_df from
# nutrigonometry_CI_RELIABILITY.R — load or source that script before
# running the block below.
#
# p_ci_reliability <- wrap_plots(p_prevalence_by_rails, p_validation_grid,
#                                ncol = 1) +
#   plot_annotation(tag_levels = "a", tag_suffix = ".")
# ggsave("outputs/Figure6_Reliability.png", p_ci_reliability,
#        width = 8, height = 12, dpi = 300, bg = "white")
# cat("Figure 6 (reliability) saved.\n")
#
# To produce Figure 6 in one step, source nutrigonometry_CI_RELIABILITY.R
# (which builds validation_grid and my_point_df) then run the lines above.

# ============================================================================
# SUPPLEMENTARY FIGURE S3: Edge-edge analysis
# ============================================================================

edge_edge_coverage_df$position <- factor(edge_edge_coverage_df$position)
edge_only <- subset(edge_edge_coverage_df, position == "edge_edge")

p_coverage_3way <- ggplot(edge_only,
                          aes(x = factor(n_rails), y = coverage,
                              col = model, group = model)) +
  geom_point(size = 2.5) +
  stat_summary(fun = mean, geom = "line", aes(group = model)) +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(ymin = pmax(0, coverage - 1.96*coverage_se),
                    ymax = pmin(1, coverage + 1.96*coverage_se)),
                width = 0.05) +
  facet_grid(curvature ~ density) +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(x = "Number of rails", y = "Empirical coverage") +
  theme_linedraw(base_size = 15) +
  theme(legend.position  = "none",
        strip.text       = element_text(face = "bold", colour = "black"),
        strip.background = element_rect(fill = "grey95", colour = "grey40"),
        axis.title       = element_text(face = "bold"),
        panel.grid.minor = element_blank()) +
  scale_color_manual("Model", values = c("chartreuse3","tomato3"))

p_width_3way <- ggplot(edge_only,
                       aes(x = factor(n_rails), y = mean_width,
                           colour = model, group = model)) +
  geom_point(size = 2) +
  stat_summary(fun = mean, geom = "line", aes(group = model)) +
  facet_grid(curvature ~ density) +
  labs(x = "Number of rails", y = "Mean CI width (degrees)") +
  theme_linedraw(base_size = 15) +
  theme(legend.position  = "right",
        strip.text       = element_text(face = "bold", colour = "black"),
        strip.background = element_rect(fill = "grey95", colour = "grey40"),
        axis.title       = element_text(face = "bold"),
        panel.grid.minor = element_blank()) +
  scale_color_manual("Model", values = c("chartreuse3","tomato3"))

p_conv_3way <- ggplot(subset(edge_edge_convergence_df, position == "edge_edge"),
                      aes(x = log10(N), y = bias, colour = model, group = model)) +
  geom_point(size = 2) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_line() +
  facet_grid(curvature ~ .) +
  labs(x = "N (log scale)", y = "Bias (degrees)") +
  theme_linedraw(base_size = 15) +
  theme(legend.position  = "none",
        strip.text       = element_text(face = "bold", colour = "black"),
        strip.background = element_rect(fill = "grey95", colour = "grey40"),
        axis.title       = element_text(face = "bold"),
        panel.grid.minor = element_blank()) +
  scale_color_manual("Model", values = c("chartreuse3","tomato3"))

p_exp_3way <- ggplot(subset(edge_edge_rate_df, position == "edge_edge"),
                     aes(x = exponent, xmin = ci_lower, xmax = ci_upper,
                         y = model, colour = model)) +
  geom_vline(xintercept = -0.5,  linetype = "solid",  colour = "black", linewidth = 0.5) +
  geom_vline(xintercept = -1/3, linetype = "dashed", colour = "black", linewidth = 0.5) +
  geom_errorbarh(height = 0.08, linewidth = 0.6, alpha = 0.85,
                 position = position_dodge(width = 0.5)) +
  geom_point(size = 3, position = position_dodge(width = 0.5)) +
  facet_grid(curvature ~ ., scales = "free_y", space = "free_y") +
  labs(x = "Rate exponent", y = "Model") +
  theme_linedraw(base_size = 15) +
  theme(legend.position  = "right",
        strip.text       = element_text(face = "bold", colour = "black"),
        strip.background = element_rect(fill = "grey95", colour = "grey40"),
        axis.title       = element_text(face = "bold"),
        panel.grid.minor = element_blank()) +
  scale_color_manual("Model", values = c("chartreuse3","tomato3"))

p_edge_edge <- wrap_plots(p_coverage_3way, p_width_3way,
                          p_conv_3way, p_exp_3way, ncol = 2) +
  plot_annotation(tag_levels = "a", tag_suffix = ".")

ggsave("outputs/FigureS3_Edge_Edge.png", p_edge_edge,
       width = 12, height = 8, dpi = 300, bg = "white")
cat("Supplementary Figure S3 (edge-edge) saved.\n")

# ============================================================================
# FIGURE 8 (main text): Zanco trade-off matrix
# NOTE: p_overlay, p_headline, p_dendro, p_mds are produced by
# applications/nutrigonometry_TRAITxENV_MATRIX.R.
# Source that script first, then run the block below.
# ============================================================================

# source("applications/nutrigonometry_TRAITxENV_MATRIX.R")
#
# p_kutz <- wrap_plots(p_overlay, p_headline, p_dendro, p_mds, ncol = 2) +
#   plot_annotation(tag_levels = "a", tag_suffix = ".")
#
# ggsave("outputs/Figure8_Zanco.png", p_kutz,
#        width = 16, height = 12, dpi = 300, bg = "white")
# cat("Figure 8 (Zanco matrix) saved.\n")

cat("\n=== All outputs written to outputs/ ===\n")
