# ============================================================================
# nutrigonometry_FIGURES_AND_TABLES.R
#
# Builds every main-text and supplementary table and figure from SAVED
# outputs in OUT_DIR. It does not re-run any simulation and does not rely on
# objects left in memory by other scripts.
#
# INPUTS (all in OUT_DIR = <REPO_DIR>/outputs):
#   from the validation scripts (or copy previously generated CSVs into
#   outputs/ if you are not re-running them):
#     Centrality_Coverage_Full.csv, Centrality_Convergence_Full.csv
#     Coverage_Full_Publication.csv
#     Convergence_Full_Publication.csv, ConvergenceRate_Full_Publication.csv
#     UnifiedSweep_Coverage.csv, UnifiedSweep_Convergence.csv,
#       UnifiedSweep_ConvergenceRate.csv
#     Stage1_Prevalence.csv, Stage3_Prevalence.csv
#     EdgeEdge_Coverage.csv, EdgeEdge_Convergence.csv
#   from nutrigonometry_REALDATA_LEE_EXAMPLE.R:
#     Lee_plots.rds, Lee_reliability.rds, ValidationGrid_Lee_design_snr.rds
#   from nutrigonometry_TRAITxENV_MATRIX.R:
#     TraitEnv_plots.rds
#
# OUTPUTS: OUT_DIR/tables/*.csv and OUT_DIR/figures/*.png
#
# NOTES:
#   - Supp. Table 3 uses exact (Clopper-Pearson) binomial CIs and prints the
#     number of Stage-1 configurations with coverage < 0.85.
#   - A summary table reports coverage jointly with CI width.
#   - The reliability figure (panel b) shows the Lee et al. design- and
#     SNR-matched validation grid with the Lee result marked.
#   - Trait x environment figure panels: a = peak regions, b = headline
#     angles, c = dendrogram, d = 1-D ordering of optima with bootstrap CIs.
# ============================================================================

# ---- Paths (edit REPO_DIR only if you move the folder) ----------------------
REPO_DIR <- getwd()   # run from the Supplementary Code 1 folder (setwd() to it first)
OUT_DIR  <- file.path(REPO_DIR, "outputs")
TAB_DIR  <- file.path(OUT_DIR, "tables");  dir.create(TAB_DIR, showWarnings = FALSE, recursive = TRUE)
FIG_DIR  <- file.path(OUT_DIR, "figures"); dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
library(ggplot2)
library(patchwork)

in_out <- function(f) {
  p <- file.path(OUT_DIR, f)
  if (!file.exists(p)) stop("Missing input: ", p, " - see the INPUTS list at the top of this script.")
  p
}
exact_ci <- function(x, n, conf = 0.95) {
  t(mapply(function(xx, nn) binom.test(xx, nn, conf.level = conf)$conf.int, x, n))
}
# convergence-rate regression: log(sd) ~ log(N) per group
rate_by <- function(df, groups, sd_col) {
  keys <- unique(df[, groups, drop = FALSE])
  do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
    sub <- merge(df, keys[i, , drop = FALSE], by = groups)
    sub <- sub[sub[[sd_col]] > 0 & is.finite(sub[[sd_col]]), ]
    if (nrow(sub) < 3) return(NULL)
    m <- lm(log(sub[[sd_col]]) ~ log(sub$N)); ci <- confint(m)[2, ]
    cbind(keys[i, , drop = FALSE], exponent = unname(coef(m)[2]),
          ci_lower = ci[1], ci_upper = ci[2], r_squared = summary(m)$r.squared,
          row.names = NULL)
  }))
}


# ############################################################################
# TABLES
# ############################################################################

# ============================================================================
# TABLE 1: Centrality measure summary (main text)
# ============================================================================

cent_cov  <- read.csv(in_out("Centrality_Coverage_Full.csv"))
cent_conv <- read.csv(in_out("Centrality_Convergence_Full.csv"))

cov_stats    <- aggregate(cbind(covered, ci_width, point_err) ~ method, data = cent_cov, FUN = mean)
cov_width_cv <- aggregate(ci_width ~ method, data = cent_cov, FUN = function(x) sd(x) / mean(x))
names(cov_width_cv)[2] <- "ci_width_cv"
cov_bias_sd  <- aggregate(point_err ~ method, data = cent_cov, FUN = sd)
names(cov_bias_sd)[2] <- "sd_bias"
largest_N    <- max(cent_conv$N)
bias_large_N <- aggregate(bias ~ method, data = cent_conv[cent_conv$N == largest_N, ], FUN = mean)
names(bias_large_N)[2] <- "bias_at_largest_N"

table1 <- Reduce(function(a, b) merge(a, b, by = "method"),
                 list(cov_stats, cov_width_cv, cov_bias_sd, bias_large_N))
table1 <- table1[, c("method", "covered", "ci_width", "ci_width_cv",
                     "point_err", "sd_bias", "bias_at_largest_N")]
names(table1) <- c("Method", "Empirical_coverage", "Mean_CI_width_deg", "CI_width_CV",
                   "Mean_bias_deg", "SD_bias_deg", "Bias_at_largest_N_deg")
table1[, -1] <- round(table1[, -1], 4)
method_order <- c("max", "trimmed_mean", "weighted_mean", "circular_mean", "centroid")
table1 <- table1[match(method_order, table1$Method), ]
print(table1, row.names = FALSE)
write.csv(table1, file.path(TAB_DIR, "Table1_Centrality_Summary.csv"), row.names = FALSE)


# ============================================================================
# TABLE 2: Rate-of-convergence exponents (main text)
# ============================================================================

rate_df <- read.csv(in_out("ConvergenceRate_Full_Publication.csv"))
table2 <- rate_df[, c("magnitude", "position", "curvature", "model",
                      "exponent", "ci_lower", "ci_upper",
                      "r_squared", "includes_root_n", "includes_cube_root")]
names(table2) <- c("Magnitude", "Position", "Curvature", "Model",
                   "Rate_exponent", "CI_lower", "CI_upper",
                   "R_squared", "Root_N_in_CI", "Cube_N_in_CI")
table2$Position  <- ifelse(table2$Position == "both_interior", "Both interior", "Interior and edge")
table2$Curvature <- ifelse(table2$Curvature == "symmetric", "Symmetric", "Elongated")
table2$Model     <- ifelse(table2$Model == "correctly_specified", "Correct", "Misspecified")
table2$Magnitude <- factor(table2$Magnitude, levels = c("small", "moderate", "large"),
                           labels = c("Small (12°)", "Moderate (35°)", "Large (65°)"))
table2$Root_N_in_CI <- ifelse(as.logical(table2$Root_N_in_CI), "Yes", "No")
table2$Cube_N_in_CI <- ifelse(as.logical(table2$Cube_N_in_CI), "Yes", "No")
table2 <- table2[order(table2$Magnitude, table2$Position, table2$Curvature), ]
table2[, c("Rate_exponent", "CI_lower", "CI_upper", "R_squared")] <-
  round(table2[, c("Rate_exponent", "CI_lower", "CI_upper", "R_squared")], 3)
print(table2, row.names = FALSE)
write.csv(table2, file.path(TAB_DIR, "Table2_ConvergenceRates.csv"), row.names = FALSE)


# ============================================================================
# SUPPLEMENTARY TABLE 1: Full 144-cell coverage grid
# ============================================================================

coverage_study_df <- read.csv(in_out("Coverage_Full_Publication.csv"))
supp1 <- coverage_study_df[, c("n_rails", "magnitude", "curvature", "position", "density", "model",
                               "true_diff", "coverage", "coverage_se", "mean_width",
                               "bias", "rmse", "bias_fraction_of_mse")]
names(supp1) <- c("N_rails", "Magnitude", "Curvature", "Position", "Density", "Model",
                  "True_separation_deg", "Empirical_coverage", "Coverage_SE",
                  "Mean_CI_width_deg", "Bias_deg", "RMSE_deg", "Bias_fraction_MSE")
supp1$Magnitude <- factor(supp1$Magnitude, levels = c("small", "moderate", "large"),
                          labels = c("Small (12°)", "Moderate (35°)", "Large (65°)"))
supp1$Position  <- ifelse(supp1$Position == "both_interior", "Both interior", "Interior and edge")
supp1$Curvature <- ifelse(supp1$Curvature == "symmetric", "Symmetric", "Elongated")
supp1$Model     <- ifelse(supp1$Model == "correctly_specified", "Correct", "Misspecified")
supp1$Density   <- ifelse(supp1$Density == "realistic_min", "3 levels/rail", "5 levels/rail")
supp1 <- supp1[order(supp1$Magnitude, supp1$N_rails, supp1$Curvature,
                     supp1$Position, supp1$Density, supp1$Model), ]
num_cols <- c("True_separation_deg", "Empirical_coverage", "Coverage_SE",
              "Mean_CI_width_deg", "Bias_deg", "RMSE_deg", "Bias_fraction_MSE")
supp1[, num_cols] <- round(supp1[, num_cols], 4)
supp1$Below_0.90 <- ifelse(supp1$Empirical_coverage < 0.90, "Below 0.9", "Above 0.9")
write.csv(supp1, file.path(TAB_DIR, "SuppTable1_Coverage_Full144cells.csv"), row.names = FALSE)
cat(sprintf("Supplementary Table 1: %d cells; %d below 0.90; %d at exactly 1.00; %d >= 0.95\n",
            nrow(supp1), sum(supp1$Empirical_coverage < 0.90),
            sum(supp1$Empirical_coverage == 1), sum(supp1$Empirical_coverage >= 0.95)))


# ============================================================================
# TABLE: coverage reported jointly with CI width
# Per magnitude x curvature x position (pooled over rails, density, model).
# ============================================================================

cw <- coverage_study_df
cw_keys <- unique(cw[, c("magnitude", "curvature", "position")])
table_cw <- do.call(rbind, lapply(seq_len(nrow(cw_keys)), function(i) {
  s <- merge(cw, cw_keys[i, , drop = FALSE], by = c("magnitude", "curvature", "position"))
  data.frame(cw_keys[i, , drop = FALSE],
             n_cells = nrow(s),
             mean_coverage = mean(s$coverage), min_coverage = min(s$coverage),
             cells_at_1.00 = sum(s$coverage == 1), cells_below_0.90 = sum(s$coverage < 0.90),
             mean_CI_width_deg = mean(s$mean_width), min_CI_width_deg = min(s$mean_width),
             max_CI_width_deg = max(s$mean_width), mean_RMSE_deg = mean(s$rmse),
             row.names = NULL)
}))
table_cw$magnitude <- factor(table_cw$magnitude, levels = c("small", "moderate", "large"))
table_cw <- table_cw[order(table_cw$magnitude, table_cw$curvature, table_cw$position), ]
num <- sapply(table_cw, is.numeric); table_cw[num] <- lapply(table_cw[num], round, 3)
print(table_cw, row.names = FALSE)
write.csv(table_cw, file.path(TAB_DIR, "Table_CoverageAndWidth_Summary.csv"), row.names = FALSE)
cat(sprintf("Spearman correlation between cell coverage and mean CI width: %.2f\n",
            cor(coverage_study_df$coverage, coverage_study_df$mean_width, method = "spearman")))


# ============================================================================
# SUPPLEMENTARY TABLE 2: Boundary and unified separation sweep
# ============================================================================

sweep <- read.csv(in_out("UnifiedSweep_Coverage.csv"))
supp2 <- sweep[, c("position", "curvature", "zone", "true_diff", "coverage", "coverage_se",
                   "mean_width", "bias", "rmse", "n_valid")]
names(supp2) <- c("Position", "Curvature", "Zone", "True_separation_deg", "Empirical_coverage",
                  "Coverage_SE", "Mean_CI_width_deg", "Bias_deg", "RMSE_deg", "N_valid_sims")
supp2$Position  <- ifelse(supp2$Position == "both_interior", "Both interior", "Interior and edge")
supp2$Curvature <- ifelse(supp2$Curvature == "symmetric", "Symmetric", "Elongated")
supp2$Zone      <- factor(supp2$Zone, levels = c("boundary", "lower_mid", "middle", "upper"),
                          labels = c("Boundary (0-2°)", "Lower-middle (3-20°)",
                                     "Middle (25-55°)", "Upper (65-70.7°)"))
supp2 <- supp2[order(supp2$Position, supp2$Curvature, supp2$True_separation_deg), ]
num_cols <- c("True_separation_deg", "Empirical_coverage", "Coverage_SE",
              "Mean_CI_width_deg", "Bias_deg", "RMSE_deg")
supp2[, num_cols] <- round(supp2[, num_cols], 4)
supp2$Recovers_here <- ""
for (pos in unique(supp2$Position)) {
  for (curv in unique(supp2$Curvature)) {
    idx <- which(supp2$Position == pos & supp2$Curvature == curv &
                   supp2$Zone == "Boundary (0-2°)" & supp2$Empirical_coverage >= 0.95)
    if (length(idx) > 0) supp2$Recovers_here[min(idx)] <- "Boundary"
  }
}
write.csv(supp2, file.path(TAB_DIR, "SuppTable2_UnifiedSweep.csv"), row.names = FALSE)
cat("\nRecovery thresholds (first separation with coverage >= 0.95, per condition):\n")
print(supp2[supp2$Recovers_here != "", c("Position", "Curvature", "True_separation_deg", "Empirical_coverage")],
      row.names = FALSE)
# Interior conditions with coverage < 0.95
cat("\nBoth-interior rows with coverage < 0.95 (check against the Figure 3/4 text):\n")
print(supp2[supp2$Position == "Both interior" & supp2$Empirical_coverage < 0.95,
            c("Curvature", "True_separation_deg", "Empirical_coverage", "Coverage_SE")], row.names = FALSE)


# ============================================================================
# SUPPLEMENTARY TABLE 3: Prevalence of configurations flagged by the
# screening rule (exact CIs; results sentence generated from the table)
# ============================================================================

stage1 <- read.csv(in_out("Stage1_Prevalence.csv"))
n_degraded_stage1 <- sum(stage1$coverage_expensive < 0.85, na.rm = TRUE)
cat(sprintf("\nStage 1: %d of %d configurations had coverage < 0.85 (the 'degraded' definition).\n",
            n_degraded_stage1, nrow(stage1)))

stage3 <- read.csv(in_out("Stage3_Prevalence.csv"))
supp3 <- data.frame(Sampling = ifelse(stage3$regime == "uniform", "Uniform [1, 50]",
                                      "Concentrated (1 + Exp(0.3))"),
                    N_rails = stage3$n_rails,
                    N_flagged = stage3$n_risky, N_configurations = stage3$n_total,
                    Proportion_flagged = stage3$n_risky / stage3$n_total)
ci3 <- exact_ci(supp3$N_flagged, supp3$N_configurations)
supp3$CI_lower <- ci3[, 1]; supp3$CI_upper <- ci3[, 2]
supp3 <- supp3[order(supp3$Sampling != "Concentrated (1 + Exp(0.3))", supp3$N_rails), ]
supp3$Percent_flagged <- round(100 * supp3$Proportion_flagged, 1)
supp3[, c("Proportion_flagged", "CI_lower", "CI_upper")] <-
  round(supp3[, c("Proportion_flagged", "CI_lower", "CI_upper")], 4)
print(supp3, row.names = FALSE)
write.csv(supp3, file.path(TAB_DIR, "SuppTable3_Prevalence.csv"), row.names = FALSE)
conc <- supp3[supp3$Sampling == "Concentrated (1 + Exp(0.3))", ]
cat("\nResults sentence generated from Supp. Table 3:\n")
cat(sprintf(paste0("Under the concentrated elongation regime, the screening rule flagged %s of sampled ",
                   "configurations for %s rails, respectively (exact 95%% CIs %s; Supplementary Table S3).\n"),
            paste0(sprintf("%.1f%%", conc$Percent_flagged), collapse = ", "),
            paste(conc$N_rails, collapse = ", "),
            paste0(sprintf("[%.1f%%, %.1f%%]", 100 * conc$CI_lower, 100 * conc$CI_upper), collapse = ", ")))


# ############################################################################
# FIGURES
# ############################################################################

# ============================================================================
# FIGURE 1: Centrality tests
# ============================================================================

cov_summary <- aggregate(cbind(covered, ci_width, point_err) ~ method + position + curvature,
                         data = cent_cov, FUN = mean)

p_convergence_bias <- ggplot(cent_conv, aes(x = log10(N), y = bias, colour = method)) +
  geom_point(size = 1.8) + geom_line() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  facet_grid(curvature ~ position) +
  labs(x = "N (log scale)", y = "Bias (degrees)", colour = "Method") +
  theme_linedraw(base_size = 15) +
  theme(legend.position = "none",
        strip.text = element_text(face = "bold", colour = "black"),
        strip.background = element_rect(fill = "grey95"),
        axis.title = element_text(face = "bold")) +
  scale_colour_brewer(palette = "Set2") +
  scale_x_continuous(labels = unique(round(log10(cent_conv$N), 2)),
                     breaks = unique(round(log10(cent_conv$N), 2)))

p_coverage_by_method <- ggplot(cov_summary, aes(x = method, y = covered, fill = method)) +
  geom_col() +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey40") +
  facet_grid(curvature ~ position) +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(x = "Centrality measure", y = "Empirical coverage (proportion)") +
  theme_linedraw(base_size = 15) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        legend.position = "none",
        strip.text = element_text(face = "bold", colour = "black"),
        strip.background = element_rect(fill = "grey95"),
        axis.title = element_text(face = "bold")) +
  scale_fill_brewer(palette = "Set2")

p_centrality_final <- wrap_plots(p_coverage_by_method, p_convergence_bias, ncol = 1) +
  plot_annotation(tag_levels = "a", tag_suffix = ".")
ggsave(file.path(FIG_DIR, "Figure1_Centrality.png"), p_centrality_final,
       width = 7, height = 10, units = "in", dpi = 300, bg = "white")


# ============================================================================
# FIGURE 2: Two-surface coverage, bias, rate exponents, fallback rate
# ============================================================================

convergence_df <- read.csv(in_out("Convergence_Full_Publication.csv"))

p_coverage_grid <- ggplot(coverage_study_df,
                          aes(x = position, y = coverage, color = model,
                              group = interaction(model, n_rails), shape = as.factor(n_rails))) +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(ymin = pmax(0, coverage - 1.96 * coverage_se),
                    ymax = pmin(1, coverage + 1.96 * coverage_se)),
                width = 0.15, position = position_dodge(width = 0.45), linewidth = 0.4) +
  geom_point(alpha = 0.8, size = 2.5, position = position_dodge(width = 0.45)) +
  facet_grid(curvature + density ~ magnitude) +
  scale_y_continuous(limits = c(0, 1.05), breaks = seq(0, 1, 0.25)) +
  labs(x = "Position (Peaks)", y = "Empirical coverage", colour = "Model", shape = "Number of rails") +
  theme_linedraw(base_size = 20) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        legend.position = "right",
        strip.text = element_text(face = "bold", colour = "black", size = 12),
        strip.background = element_rect(fill = "grey95"),
        axis.title = element_text(face = "bold")) +
  scale_color_manual("Model", values = c("chartreuse3", "tomato3")) +
  scale_shape_manual("n rails", values = c(19, 17, 15))

p_bias <- ggplot(convergence_df, aes(x = log10(N), y = bias, colour = model, linetype = position)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 1, alpha = 0.8) +
  geom_point(size = 2.5) +
  facet_grid(curvature ~ magnitude) +
  labs(x = "", y = "Bias (degrees)", colour = "Model", linetype = "Position (Peaks)") +
  theme_linedraw(base_size = 20) +
  theme(legend.position = "right",
        strip.text = element_text(face = "bold", colour = "black"),
        strip.background = element_rect(fill = "grey95"),
        axis.title = element_text(face = "bold"),
        axis.text.x = element_text(angle = 90, vjust = 0.5)) +
  scale_color_manual("Model", values = c("chartreuse3", "tomato3")) +
  scale_linetype_manual("Position (Peaks)", values = c("solid", "dotted")) +
  scale_x_continuous(labels = unique(round(log10(convergence_df$N), 1)),
                     breaks = unique(round(log10(convergence_df$N), 1)))

p_exponents <- ggplot(rate_df, aes(x = exponent, xmin = ci_lower, xmax = ci_upper,
                                   y = interaction(position, model, sep = "\n"), colour = curvature)) +
  geom_vline(xintercept = -0.5, linetype = "solid", colour = "black", linewidth = 0.5) +
  geom_vline(xintercept = -1/3, linetype = "dashed", colour = "black", linewidth = 0.5) +
  geom_errorbarh(height = 0.05) + geom_point(size = 3) +
  facet_wrap(~ magnitude, ncol = 3) +
  labs(x = "Rate exponent", y = NULL, colour = "Curvature") +
  theme_linedraw(base_size = 20) +
  theme(strip.text = element_text(face = "bold", colour = "black"),
        strip.background = element_rect(fill = "grey95"),
        axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title = element_text(face = "bold")) +
  scale_color_manual("Peak curvature", values = c("purple", "orange"))

p_fallback <- ggplot(convergence_df, aes(x = log10(N), y = fallback_rate, colour = model, linetype = position)) +
  geom_line(linewidth = 1, alpha = 0.8) +
  geom_point(size = 2.5) +
  facet_grid(curvature ~ magnitude) +
  labs(x = "N (log scale)", y = "MC Fallback rate", colour = "Model", linetype = "Position (Peaks)") +
  theme_linedraw(base_size = 20) +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 90, vjust = 0.5),
        strip.text = element_text(face = "bold", colour = "black"),
        strip.background = element_rect(fill = "grey95"),
        axis.title = element_text(face = "bold")) +
  scale_color_manual("Model", values = c("chartreuse3", "tomato3")) +
  scale_linetype_manual("Position (Peaks)", values = c("solid", "dotted")) +
  scale_x_continuous(labels = unique(round(log10(convergence_df$N), 1)),
                     breaks = unique(round(log10(convergence_df$N), 1)))

p_twosurfaces_final <- wrap_plots(p_coverage_grid, p_bias, p_exponents, p_fallback, ncol = 2) +
  plot_annotation(tag_levels = "a", tag_suffix = ".")
ggsave(file.path(FIG_DIR, "Figure2_Coverage.png"), p_twosurfaces_final,
       width = 23, height = 16, units = "in", dpi = 300, bg = "white")
ggsave(file.path(FIG_DIR, "Figure2_Coverage1.png"), p_coverage_grid,
       width = 10, height = 8, units = "in", dpi = 300, bg = "white")
ggsave(file.path(FIG_DIR, "Figure2_Coverage2.png"),
       wrap_plots(p_bias, p_fallback, ncol = 1) + plot_annotation(tag_levels = "a", tag_suffix = "."),
       width = 12, height = 12, units = "in", dpi = 300, bg = "white")
ggsave(file.path(FIG_DIR, "Figure2_Coverage3.png"), p_exponents,
       width = 12, height = 5, units = "in", dpi = 300, bg = "white")


# ============================================================================
# FIGURE 3: Angle-separation sweep
# ============================================================================

sweep_rate_df <- read.csv(in_out("UnifiedSweep_ConvergenceRate.csv"))

p_coverage_full <- ggplot(sweep, aes(x = true_diff, y = coverage, colour = position, fill = position)) +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey40") +
  geom_ribbon(aes(ymin = coverage - 1.96 * coverage_se, ymax = coverage + 1.96 * coverage_se),
              alpha = 0.15, colour = NA) +
  geom_line() + geom_point(size = 3) +
  facet_wrap(~ curvature, ncol = 2) +
  scale_x_continuous(trans = "log1p", breaks = c(0.2, 0.5, 1, 2, 5, 10, 20, 35, 55, 70)) +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(x = "True angular separation (degrees, log1p scale)", y = "Empirical coverage") +
  theme_linedraw(base_size = 15) +
  theme(legend.position = "top",
        strip.text = element_text(face = "bold", colour = "black"),
        strip.background = element_rect(fill = "grey95"),
        axis.title = element_text(face = "bold")) +
  scale_color_manual("Position (Peaks)", values = c("steelblue3", "orchid3")) +
  scale_fill_manual("Position (Peaks)", values = c("steelblue2", "orchid2"))

sweep_rate_sub <- sweep_rate_df[sweep_rate_df$target_sep <= 10, ]
sweep_rate_sub$true_diff_rounded <- round(sweep_rate_sub$true_diff, 2)
p_sweep_exponents <- ggplot(sweep_rate_sub,
                            aes(x = exponent, xmin = ci_lower, xmax = ci_upper,
                                y = factor(true_diff_rounded), colour = position, shape = curvature)) +
  geom_vline(xintercept = -0.5, linetype = "solid", colour = "black", linewidth = 0.5) +
  geom_vline(xintercept = -1/3, linetype = "dashed", colour = "black", linewidth = 0.5) +
  geom_errorbarh(height = 0.08, linewidth = 0.6, alpha = 0.85, position = position_dodge(width = 0.5)) +
  geom_point(size = 3, alpha = 0.95, position = position_dodge(width = 0.5)) +
  facet_grid(~ position, scales = "free_y", space = "free_y") +
  labs(x = "Rate exponent", y = "True angular separation", shape = "Peak curvature") +
  theme_linedraw(base_size = 15) +
  theme(legend.position = "top",
        legend.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold", colour = "black"),
        strip.background = element_rect(fill = "grey95", colour = "grey40"),
        axis.title = element_text(face = "bold"),
        axis.text.y = element_text(size = 10),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(colour = "grey85")) +
  scale_color_manual("Position (Peaks)", values = c("steelblue3", "orchid3")) +
  scale_shape_manual("Peak curvature", values = c(16, 17))

p_sweep_final1 <- wrap_plots(p_coverage_full, p_sweep_exponents, ncol = 1) +
  plot_annotation(tag_levels = "a", tag_suffix = ".")
ggsave(file.path(FIG_DIR, "Figure3_Sweep.png"), p_sweep_final1,
       width = 14, height = 14, units = "in", dpi = 300, bg = "white")


# ============================================================================
# FIGURE 4: Prevalence (a) and the Lee et al. design- and SNR-matched
# validation grid with the Lee result marked (b)
# ============================================================================

p_prevalence_by_rails <- ggplot(supp3, aes(x = factor(N_rails), y = Proportion_flagged, fill = Sampling)) +
  geom_col(position = "dodge") +
  geom_errorbar(aes(ymin = CI_lower, ymax = CI_upper), position = position_dodge(width = 0.9), width = 0.2) +
  scale_y_continuous(labels = scales::percent_format(), limits = c(0, NA),
                     expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Number of rails", y = "Proportion flagged by screening rule", fill = NULL) +
  theme_linedraw(base_size = 15) +
  theme(legend.position = "top",
        axis.title = element_text(face = "bold"),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(colour = "grey85")) +
  scale_fill_manual("Sampling", values = c("turquoise3", "khaki3"))

lee_grid <- readRDS(in_out("ValidationGrid_Lee_design_snr.rds"))
lee_rel  <- readRDS(in_out("Lee_reliability.rds"))
lee_pt   <- as.data.frame(lee_rel$risk_factors)
p_validation_grid <- ggplot(lee_grid, aes(x = min_edge_distance, y = max_elongation,
                                          colour = coverage, size = angle_diff)) +
  geom_point(alpha = 0.85) +
  scale_colour_gradient(low = "#D85A30", high = "#1D9E75", limits = c(0, 1)) +
  geom_point(data = lee_pt, aes(x = min_edge_distance, y = max_elongation),
             colour = "black", shape = 18, size = 6, inherit.aes = FALSE) +
  labs(x = "Min edge distance (degrees)", y = "Max elongation", colour = "Coverage",
       size = "Angle\ndifference") +
  theme_linedraw(base_size = 15) +
  theme(legend.position = "right",
        legend.title = element_text(face = "bold"),
        axis.title = element_text(face = "bold"),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(colour = "grey85"))

p_ci_reliability <- wrap_plots(p_prevalence_by_rails, p_validation_grid, ncol = 1) +
  plot_annotation(tag_levels = "a", tag_suffix = ".")
ggsave(file.path(FIG_DIR, "Figure4_Reliability.png"), p_ci_reliability,
       width = 8, height = 12, units = "in", dpi = 300, bg = "white")


# ============================================================================
# FIGURE 5: Lee et al. surfaces with the estimator's optima
# ============================================================================

lee_plots  <- readRDS(in_out("Lee_plots.rds"))
p_lee_real <- wrap_plots(lee_plots$lifespan_plot, lee_plots$dailyeggs_plot, ncol = 2) +
  plot_annotation(tag_levels = "a", tag_suffix = ".")
ggsave(file.path(FIG_DIR, "Figure5_Lee.png"), p_lee_real,
       width = 12, height = 8, units = "in", dpi = 300, bg = "white")


# ============================================================================
# SUPPLEMENTARY FIGURE S1: Edge-edge condition
# ============================================================================

edge_edge_coverage_df    <- read.csv(in_out("EdgeEdge_Coverage.csv"))
edge_edge_convergence_df <- read.csv(in_out("EdgeEdge_Convergence.csv"))
edge_edge_rate_df <- rate_by(edge_edge_convergence_df, c("position", "curvature", "model"), "sd_data")
write.csv(edge_edge_rate_df, file.path(TAB_DIR, "SuppTable_EdgeEdge_Rates.csv"), row.names = FALSE)
ee_cov  <- edge_edge_coverage_df[edge_edge_coverage_df$position == "edge_edge", ]
ee_conv <- edge_edge_convergence_df[edge_edge_convergence_df$position == "edge_edge", ]
ee_rate <- edge_edge_rate_df[edge_edge_rate_df$position == "edge_edge", ]

theme_s1 <- theme_linedraw(base_size = 15) +
  theme(legend.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold", colour = "black"),
        strip.background = element_rect(fill = "grey95", colour = "grey40"),
        axis.title = element_text(face = "bold"),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(colour = "grey85"))

p_coverage_3way <- ggplot(ee_cov, aes(x = factor(n_rails), y = coverage, col = model, group = model)) +
  geom_point(size = 2.5) + stat_summary(fun = mean, geom = "line", aes(group = model)) +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(ymin = pmax(0, coverage - 1.96 * coverage_se),
                    ymax = pmin(1, coverage + 1.96 * coverage_se)), width = 0.05) +
  facet_grid(curvature ~ density) + scale_y_continuous(limits = c(0, 1.05)) +
  labs(x = "Number of rails", y = "Empirical coverage", colour = "Model") +
  theme_s1 + theme(legend.position = "none") +
  scale_color_manual("Model", values = c("chartreuse3", "tomato3"))
p_width_3way <- ggplot(ee_cov, aes(x = factor(n_rails), y = mean_width, colour = model, group = model)) +
  geom_point(size = 2) + stat_summary(fun = mean, geom = "line", aes(group = model)) +
  facet_grid(curvature ~ density) +
  labs(x = "Number of rails", y = "Mean CI width (degrees)", colour = "Model") +
  theme_s1 + theme(legend.position = "right") +
  scale_color_manual("Model", values = c("chartreuse3", "tomato3"))
p_convergence_bias_3way <- ggplot(ee_conv, aes(x = log10(N), y = bias, colour = model, group = model)) +
  geom_point(size = 2) + geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_line() + facet_grid(curvature ~ .) +
  labs(x = "N (log scale)", y = "Bias (degrees)", colour = "Model") +
  theme_s1 + theme(legend.position = "none") +
  scale_color_manual("Model", values = c("chartreuse3", "tomato3"))
p_exponents_edge_edge <- ggplot(ee_rate, aes(x = exponent, xmin = ci_lower, xmax = ci_upper,
                                             y = model, colour = model)) +
  geom_vline(xintercept = -0.5, linetype = "solid", colour = "black", linewidth = 0.5) +
  geom_vline(xintercept = -1/3, linetype = "dashed", colour = "black", linewidth = 0.5) +
  geom_errorbarh(height = 0.08, linewidth = 0.6, alpha = 0.85) +
  geom_point(size = 3, alpha = 0.95) +
  facet_grid(curvature ~ ., scales = "free_y", space = "free_y") +
  labs(x = "Rate exponent", y = "Model") +
  theme_s1 + theme(legend.position = "right") +
  scale_color_manual("Model", values = c("chartreuse3", "tomato3"))

p_edge_edge <- wrap_plots(p_coverage_3way, p_width_3way, p_convergence_bias_3way, p_exponents_edge_edge,
                          ncol = 2) + plot_annotation(tag_levels = "a", tag_suffix = ".")
ggsave(file.path(FIG_DIR, "FigureS1_Edge_Edge.png"), p_edge_edge,
       width = 12, height = 8, units = "in", dpi = 300, bg = "white")


# ============================================================================
# TRAIT x ENVIRONMENT FIGURE (Zanco et al.)
# Panels: a = peak regions overlaid, b = headline survival-vs-wing angles,
#         c = dendrogram, d = 1-D ordering of optima with bootstrap CIs
#         (with two nutrients the angular matrix is one-dimensional).
# ============================================================================

te <- readRDS(in_out("TraitEnv_plots.rds"))
p_traitenv <- wrap_plots(te$p_overlay, te$p_headline, te$p_dendro, te$p_theta1d, ncol = 2) +
  plot_annotation(tag_levels = "a", tag_suffix = ".")
ggsave(file.path(FIG_DIR, "Figure_TraitEnv.png"), p_traitenv,
       width = 16, height = 12, units = "in", dpi = 300, bg = "white")


cat("\n================ FIGURES AND TABLES COMPLETE ================\n")
cat("Tables in:  ", TAB_DIR, "\n")
cat("Figures in: ", FIG_DIR, "\n")
