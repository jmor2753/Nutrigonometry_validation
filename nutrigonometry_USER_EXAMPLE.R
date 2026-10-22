# ============================================================================
# nutrigonometry_USER_EXAMPLE.R
#
# Worked example of the user-facing workflow on Lee et al. (2008):
# lifespan vs daily fecundity in Drosophila melanogaster (paired: both traits
# measured on the same flies). Settings match the paper, so the output
# reproduces the reported estimate (20.51 deg, 95% CI 10.99-26.14 deg) and
# the design- and SNR-matched coverage check.
#
# For the N-surface angular trade-off matrix (Zanco et al. 2025; survival
# fitted as a quasi-binomial GLM, wing size by OLS; unpaired), run
# nutrigonometry_TRAITxENV_MATRIX.R.
#
# Run from the Supplementary Code 1 folder:
#   setwd("<path to Supplementary Code 1>")
#   source("nutrigonometry_USER_EXAMPLE.R")
#
# REFERENCES
# Lee KP et al. (2008) PNAS 105: 2498-2503.
# Zanco B et al. (2025) J Insect Physiol 163: 104815.
# ============================================================================

source("nutrigonometry_USER_FUNCTIONS.R")

# ---- 1. Data ---------------------------------------------------------------
lee <- read.csv(file.path("data", "Dataset_Lee_Nutrigonometry.csv"), na.strings = ".")
lee <- lee[complete.cases(lee[, c("protein_eaten", "carb_eaten",
                                  "lifespan", "dailyeggs", "treatment")]), ]
cat(sprintf("Lee et al. data: %d flies, %d diets\n",
            nrow(lee), length(unique(lee$treatment))))

# ---- 2. Fit both surfaces (regions for plotting; elongation; SNR) ----------
fit_lifespan <- nutrigon_fit(lee, "protein_eaten", "carb_eaten", "lifespan",
                             design_id_col = "treatment")
fit_eggs     <- nutrigon_fit(lee, "protein_eaten", "carb_eaten", "dailyeggs",
                             design_id_col = "treatment")
elong <- c(lifespan = nutrigon_elongation(fit_lifespan),
           eggs     = nutrigon_elongation(fit_eggs))
snr   <- c(lifespan = nutrigon_snr(fit_lifespan),
           eggs     = nutrigon_snr(fit_eggs))
print(round(rbind(elongation = elong, SNR = snr), 2))

# ---- 3. Angular separation with bootstrap CI (the main result) -------------
result <- nutrigon_compare(
  lee, "protein_eaten", "carb_eaten", "lifespan",
  lee, "protein_eaten", "carb_eaten", "dailyeggs",
  design_id_col1 = "treatment", design_id_col2 = "treatment",
  paired = TRUE, B = 500, n_cloud_points = 100, n_reps_cloud = 10, seed = 1)
print(result)
cat(sprintf("Unsigned 95%% CI: [%.2f, %.2f] deg\n",
            result$ci_percentile_unsigned$lower, result$ci_percentile_unsigned$upper))
cat("Angular support of each design hull (deg):\n")
print(lapply(result$angular_support, round, 2))

# ---- 4. Design- and SNR-matched coverage check (slow) ----------------------
# The grid is simulated on the Lee et al. design and at the SNR of the two
# fitted surfaces. 100 configurations x 20 datasets x B = 50 takes tens of
# minutes; it is saved and re-used. For a quick test, use n_grid_points = 10
# and n_sim_per_point = 5.
RUN_CHECK <- TRUE
GRID_FILE <- "ValidationGrid_Lee_user_example.rds"
if (RUN_CHECK) {
  grid <- if (file.exists(GRID_FILE)) readRDS(GRID_FILE) else {
    g <- nutrigon_build_grid(design = lee, x_col = "protein_eaten",
                             y_col = "carb_eaten", design_id_col = "treatment",
                             snr = unname(snr), paired = TRUE,
                             n_grid_points = 100, n_sim_per_point = 20,
                             B_boot = 50, seed = 99)
    saveRDS(g, GRID_FILE); g
  }
  check <- nutrigon_check(result, elong1 = elong[["lifespan"]],
                          elong2 = elong[["eggs"]], validation_grid = grid,
                          k = 10, min_angle = 5)
  cat("\n", check$flag, "\n", sep = "")
  cat(sprintf("Estimated coverage: %.1f%% [95%% CI %.1f-%.1f%%] from %d simulated datasets\n",
              100 * check$estimated_coverage, 100 * check$coverage_ci[1],
              100 * check$coverage_ci[2], check$n_sims_pooled))
  str(check$risk_factors)
}

# ---- 5. Plot both surfaces with their top-5% regions and optima ------------
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  surface_plot <- function(fit, opt, label, col) {
    hv  <- fit$design_hull$hull_vertices
    xr  <- range(fit$data$protein_eaten); yr <- range(fit$data$carb_eaten)
    g   <- expand.grid(.x = seq(xr[1], xr[2], length.out = 120),
                       .y = seq(yr[1], yr[2], length.out = 120))
    g$pred <- predict(fit$model, newdata = g)
    g <- g[.point_in_polygon_vec(g$.x, g$.y, hv$protein_eaten, hv$carb_eaten), ]
    reg <- fit$region[chull(fit$region$protein_eaten, fit$region$carb_eaten), ]
    ggplot(g, aes(.x, .y, fill = pred)) +
      geom_raster(interpolate = TRUE) +
      geom_polygon(data = reg, aes(protein_eaten, carb_eaten), inherit.aes = FALSE,
                   fill = NA, colour = "grey30", linewidth = 0.7) +
      geom_point(data = data.frame(x = opt[["x"]], y = opt[["y"]]), aes(x, y),
                 inherit.aes = FALSE, shape = 21, size = 3, fill = col) +
      scale_fill_distiller(palette = "Spectral", name = label) +
      labs(x = "Protein (mg)", y = "Carbohydrate (mg)") + theme_bw()
  }
  p1 <- surface_plot(fit_lifespan, result$point_estimate$point1, "Lifespan (days)", "red")
  p2 <- surface_plot(fit_eggs,     result$point_estimate$point2, "Daily eggs", "steelblue")
  print(p1); print(p2)
}
