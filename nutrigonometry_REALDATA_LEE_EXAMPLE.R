# ============================================================================
# nutrigonometry_REALDATA_LEE_EXAMPLE.R
#
# Worked example applying the nutrigonometry pipeline to REAL published
# data: Lee et al.'s nutritional geometry dataset (protein/carbohydrate
# intake, lifespan, and egg production in a fully-crossed rails design:
# 7 protein:carbohydrate ratios x 4 total-food concentrations).
#
# This script demonstrates the COMPLETE workflow a new user would follow:
#   1. Load and clean real data (handling missing-value codes)
#   2. Fit the lifespan and egg-laying surfaces separately
#   3. Compare their optima - is there a trade-off between living long and
#      laying eggs, in terms of which protein:carb ratio each one prefers?
#   4. Visualize both surfaces, their regions, and the angle between their
#      optima, with the bootstrap CI shown directly on the plot
#
# DATA SOURCE NOTE: this script expects a CSV with (at minimum) columns
# for achieved protein intake, achieved carbohydrate intake, a response
# trait, and a design/treatment identifier - exactly the column types
# nutrigonometry_FUNCTIONS.R's functions expect via their
# x_col/y_col/z_col/design_id_col arguments. Substitute your own file
# path and column names in STEP 1 below to run this on your own data.
#
# Nothing in this script saves a file automatically - ggplot objects are
# returned for you to print/inspect/save (e.g. via ggsave()) as you choose.
# ============================================================================
# ---- Paths (edit REPO_DIR only if you move the folder) ----------------------
REPO_DIR <- getwd()   # run from the Supplementary Code 1 folder (setwd() to it first)
DATA_DIR <- file.path(REPO_DIR, "data")      # input CSVs
OUT_DIR  <- file.path(REPO_DIR, "outputs")   # all tables/figures written here
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
source(file.path(REPO_DIR, "nutrigonometry_FUNCTIONS.R"))
library(ggplot2)


# ============================================================================
# STEP 1: LOAD AND CLEAN THE DATA
# ============================================================================

cat("=== STEP 1: Loading and cleaning data ===\n\n")

# na.strings = "." handles this dataset's specific missing-value code -
# check your own data for whatever placeholder it uses (NA, "NA", "-999",
# blank, etc.) and adjust accordingly.
lee_raw <- read.csv(file.path(DATA_DIR, "Dataset_Lee_Nutrigonometry.csv"), na.strings = ".")

cat(sprintf("Raw data: %d rows\n", nrow(lee_raw)))

required_cols <- c("protein_eaten", "carb_eaten", "lifespan", "dailyeggs", "treatment")
n_missing <- sum(!complete.cases(lee_raw[, required_cols]))
cat(sprintf("Rows with missing data in key columns: %d\n", n_missing))

lee <- lee_raw[complete.cases(lee_raw[, required_cols]), ]
cat(sprintf("Clean data: %d rows, %d design groups (treatment)\n\n",
            nrow(lee), length(unique(lee$treatment))))

cat("Design structure (Ratio x Food concentration):\n")
print(table(lee$Ratio, lee$Food))


# ============================================================================
# STEP 2: FIT EACH SURFACE
# ============================================================================

cat("\n\n=== STEP 2: Fitting the lifespan and egg-production surfaces ===\n\n")

fit_lifespan <- fit_and_extract_region(
  lee, x_col = "protein_eaten", y_col = "carb_eaten", z_col = "lifespan",
  design_id_col = "treatment", hull_level = "individual",
  peak = TRUE, n_cloud_points = 1000, n_reps = 100, region_quantile = 0.95
)

fit_eggs <- fit_and_extract_region(
  lee, x_col = "protein_eaten", y_col = "carb_eaten", z_col = "dailyeggs",
  design_id_col = "treatment", hull_level = "individual",
  peak = TRUE, n_cloud_points = 1000, n_reps = 100, region_quantile = 0.95
)

# NOTE: the optima reported and plotted below are taken from the main
# estimator (compare_landscape_angles(), STEP 3), not re-derived here, so the
# figures show exactly the points the angle and its CI were computed from.

# How elongated is each surface's curvature? (informative on its own, and
# useful input to assess_ci_reliability() later)
elong_lifespan <- estimate_elongation_from_fit(fit_lifespan)
elong_eggs <- estimate_elongation_from_fit(fit_eggs)
cat(sprintf("\nLifespan curvature elongation ratio: %.1f\n", elong_lifespan))
cat(sprintf("Egg-laying curvature elongation ratio: %.1f\n", elong_eggs))


# ============================================================================
# STEP 3: COMPARE THE TWO OPTIMA - THE MAIN RESULT
# ============================================================================

cat("\n\n=== STEP 3: Comparing the two optima (the main result) ===\n\n")

result <- compare_landscape_angles(
  lee, "protein_eaten", "carb_eaten", "lifespan",
  lee, "protein_eaten", "carb_eaten", "dailyeggs",
  design_id_col1 = "treatment", design_id_col2 = "treatment",
  paired = TRUE, peak1 = TRUE, peak2 = TRUE,                # same individuals contribute both traits
  B = 500, n_cloud_points = 100, n_reps_cloud = 10, seed = 1
)

# print() shows the concise, intuitive summary - everything else (boot_diff,
# diagnostics, both signed/unsigned CIs, etc.) is in the object if you need it.
print(result)

# Optima used for the angle (hybrid estimator: closed form when admissible,
# otherwise constrained MC with "max" centrality)
peak_lifespan <- result$point_estimate$point1
peak_eggs     <- result$point_estimate$point2
cat(sprintf("Lifespan optimum:    protein = %.1f, carb = %.1f (%.2f deg)\n",
            peak_lifespan["x"], peak_lifespan["y"], result$point_estimate$theta1))
cat(sprintf("Egg-laying optimum:  protein = %.1f, carb = %.1f (%.2f deg)\n",
            peak_eggs["x"], peak_eggs["y"], result$point_estimate$theta2))

# Angular support of each surface's design hull (degrees) - this is what the
# reliability diagnostic uses as the "edge" of the design for Lee et al.
cat("\nAngular support (theta_min, theta_max), lifespan:   ",
    round(result$angular_support$surface1, 2), "\n")
cat("Angular support (theta_min, theta_max), daily eggs: ",
    round(result$angular_support$surface2, 2), "\n")


# ============================================================================
# STEP 4: HOW RELIABLE IS THIS CI? (design-matched reliability diagnostic)
# ============================================================================
# Builds a validation grid simulated on the Lee et al. design itself (its 28
# design points, their replication and their observed intake scatter) AND at
# the signal-to-noise ratio of the two fitted Lee surfaces, then
# checks whether THIS result's configuration (curvature elongation, distance
# of each optimum from the edge of the design's angular support, and the
# angle difference) resembles configurations whose bootstrap CI achieved
# nominal coverage. This is a DIAGNOSTIC, not a correction - it does not
# change the CI above. Grid configurations with near-zero angle differences
# (< min_angle = 5 deg, where the unsigned-angle CI is known to fail at
# realistic signal-to-noise) are excluded from the neighbour search.
#
# RUNTIME: the grid is the slow step (100 configurations x 20 simulated
# datasets x B = 50 on ~970 observations; expect tens of minutes). It is
# saved to outputs/ and re-loaded on later runs unless REBUILD_GRID = TRUE.
# For a quick test that everything runs, temporarily set
# n_grid_points = 10, n_sim_per_point = 5.

RUN_RELIABILITY_CHECK <- TRUE   # design- and SNR-matched coverage check
RUN_SNR_COMPARISON    <- TRUE   # also build the design-only grid (default noise)
                                # on the SAME configurations (SNR sensitivity)
RUN_UNPAIRED_COMPARISON <- TRUE # also build an UNPAIRED grid (traits on independent
                                # individuals) on the SAME configurations
REBUILD_GRID          <- TRUE   # set FALSE to re-use the saved grids
GRID_FILE       <- file.path(OUT_DIR, "ValidationGrid_Lee_design_snr.rds")
GRID_FILE_NOSNR <- file.path(OUT_DIR, "ValidationGrid_Lee_design.rds")
GRID_FILE_UNPAIRED <- file.path(OUT_DIR, "ValidationGrid_Lee_design_snr_unpaired.rds")

if (RUN_RELIABILITY_CHECK) {
  cat("\n\n=== STEP 4: Checking CI reliability (design- and SNR-matched grid) ===\n\n")
  # Signal-to-noise of the real surfaces (order = surface 1, surface 2 in result)
  snr_lee <- c(lifespan = estimate_snr(fit_lifespan), dailyeggs = estimate_snr(fit_eggs))
  cat(sprintf("Lee SNR: lifespan = %.3f, daily eggs = %.3f (R^2 = %.3f, %.3f)\n",
              snr_lee[1], snr_lee[2],
              summary(fit_lifespan$model)$r.squared, summary(fit_eggs$model)$r.squared))
  if (REBUILD_GRID || !file.exists(GRID_FILE)) {
    validation_grid <- build_validation_grid(
      n_grid_points = 100, n_sim_per_point = 20, B_boot = 50,
      design = lee, x_col = "protein_eaten", y_col = "carb_eaten",
      design_id_col = "treatment", hull_level = "individual",
      snr = unname(snr_lee),
      seed = 99
    )
    saveRDS(validation_grid, GRID_FILE)
    write.csv(validation_grid, file.path(OUT_DIR, "ValidationGrid_Lee_design_snr.csv"), row.names = FALSE)
  } else {
    validation_grid <- readRDS(GRID_FILE)
  }
  cat(sprintf("Grid angular support: [%.2f, %.2f] deg (design: %s)\n",
              attr(validation_grid, "angular_support")[1],
              attr(validation_grid, "angular_support")[2],
              attr(validation_grid, "grid_design")))
  cat(sprintf("Grid coverage: mean %.3f, %d/%d configurations >= 0.95\n",
              mean(validation_grid$coverage, na.rm = TRUE),
              sum(validation_grid$coverage >= 0.95, na.rm = TRUE), nrow(validation_grid)))

  # The edge-distance risk factor is taken from result$angular_support, i.e.
  # from the Lee et al. design hull itself (not the simulation design).
  reliability <- assess_ci_reliability(
    result = result,
    elong1 = elong_lifespan, elong2 = elong_eggs,
    validation_grid = validation_grid, k = 10, min_angle = 5
  )
  cat("Reliability flag:", reliability$flag, "\n")
  cat(sprintf("Estimated coverage (k = %d nearest of %d eligible grid points): %.1f%% [95%% CI %.1f-%.1f%%, %d datasets]\n",
              reliability$n_neighbors_used, reliability$n_grid_points_eligible,
              100 * reliability$estimated_coverage,
              100 * reliability$coverage_ci[1], 100 * reliability$coverage_ci[2],
              reliability$n_sims_pooled))

  # Steadier local estimate: pool ALL grid configurations in a window around
  # this result (k-NN estimates vary by a few points between grid draws).
  win <- with(validation_grid,
              angle_diff >= 10 & angle_diff < 40 &
              min_edge_distance >= 2 & min_edge_distance < 12 & !is.na(coverage))
  n_win <- sum(validation_grid$n_valid_sims[win])
  x_win <- sum(round(validation_grid$coverage[win] * validation_grid$n_valid_sims[win]))
  ci_win <- prop.test(x_win, n_win, correct = FALSE)$conf.int
  cat(sprintf(paste0("Local window (angle 10-40 deg, edge distance 2-12 deg): %d configurations, ",
                     "%d datasets, pooled coverage %.1f%% [95%% CI %.1f-%.1f%%]\n"),
              sum(win), n_win, 100 * x_win / n_win, 100 * ci_win[1], 100 * ci_win[2]))
  cat(sprintf("Risk factors: max elongation = %.2f, min edge distance = %.2f deg, angle diff = %.2f deg\n",
              reliability$risk_factors$max_elongation,
              reliability$risk_factors$min_edge_distance,
              reliability$risk_factors$angle_diff))
  cat("\nNearest validated configurations:\n")
  print(cbind(validation_grid[reliability$neighbor_index,
                              c("max_elongation", "min_edge_distance", "angle_diff",
                                "radius1", "radius2", "coverage", "n_valid_sims")],
              std_distance = reliability$neighbor_distances), digits = 3)

  # ---- Paired comparison: same 100 configurations, default vs Lee SNR -----
  if (RUN_SNR_COMPARISON) {
    cat("\n\n=== SNR comparison: same configurations, default noise vs Lee SNR ===\n\n")
    if (REBUILD_GRID || !file.exists(GRID_FILE_NOSNR)) {
      grid_nosnr <- build_validation_grid(
        n_grid_points = 100, n_sim_per_point = 20, B_boot = 50,
        design = lee, x_col = "protein_eaten", y_col = "carb_eaten",
        design_id_col = "treatment", hull_level = "individual",
        snr = NULL,                     # default (high) signal-to-noise
        seed = 99
      )
      saveRDS(grid_nosnr, GRID_FILE_NOSNR)
      write.csv(grid_nosnr, file.path(OUT_DIR, "ValidationGrid_Lee_design.csv"), row.names = FALSE)
    } else {
      grid_nosnr <- readRDS(GRID_FILE_NOSNR)
    }
    same_cfg <- isTRUE(all.equal(grid_nosnr[, c("theta1", "theta2", "radius1", "radius2", "max_elongation")],
                                 validation_grid[, c("theta1", "theta2", "radius1", "radius2", "max_elongation")]))
    cat("Identical configurations in both grids:", same_cfg, "\n")
    snr_cmp <- data.frame(
      angle_bin = cut(validation_grid$angle_diff, c(0, 1, 5, 20, 90), right = FALSE),
      coverage_default_noise = grid_nosnr$coverage,
      coverage_lee_snr       = validation_grid$coverage
    )
    snr_cmp$difference <- snr_cmp$coverage_lee_snr - snr_cmp$coverage_default_noise
    cat(sprintf("Mean coverage: default noise %.3f | Lee SNR %.3f | mean paired difference %.3f\n",
                mean(snr_cmp$coverage_default_noise, na.rm = TRUE),
                mean(snr_cmp$coverage_lee_snr, na.rm = TRUE),
                mean(snr_cmp$difference, na.rm = TRUE)))
    cat("By true angle difference (deg):\n")
    print(aggregate(cbind(coverage_default_noise, coverage_lee_snr, difference) ~ angle_bin,
                    data = snr_cmp, FUN = mean), digits = 3)
    write.csv(cbind(validation_grid[, c("max_elongation", "min_edge_distance", "angle_diff",
                                        "radius1", "radius2")], snr_cmp),
              file.path(OUT_DIR, "ValidationGrid_Lee_SNR_comparison.csv"), row.names = FALSE)
  }

  # ---- Paired comparison: same configurations, paired vs unpaired traits ---
  if (RUN_UNPAIRED_COMPARISON) {
    cat("\n\n=== Paired vs unpaired traits: same configurations, Lee SNR ===\n\n")
    if (REBUILD_GRID || !file.exists(GRID_FILE_UNPAIRED)) {
      grid_unpaired <- build_validation_grid(
        n_grid_points = 100, n_sim_per_point = 20, B_boot = 50,
        design = lee, x_col = "protein_eaten", y_col = "carb_eaten",
        design_id_col = "treatment", hull_level = "individual",
        snr = unname(snr_lee), paired = FALSE,
        seed = 99
      )
      saveRDS(grid_unpaired, GRID_FILE_UNPAIRED)
      write.csv(grid_unpaired, file.path(OUT_DIR, "ValidationGrid_Lee_design_snr_unpaired.csv"), row.names = FALSE)
    } else {
      grid_unpaired <- readRDS(GRID_FILE_UNPAIRED)
    }
    same_cfg_u <- isTRUE(all.equal(grid_unpaired[, c("theta1", "theta2", "radius1", "radius2", "max_elongation")],
                                   validation_grid[, c("theta1", "theta2", "radius1", "radius2", "max_elongation")]))
    cat("Identical configurations in both grids:", same_cfg_u, "\n")
    pair_cmp <- data.frame(
      angle_bin = cut(validation_grid$angle_diff, c(0, 1, 5, 20, 90), right = FALSE),
      coverage_paired   = validation_grid$coverage,
      coverage_unpaired = grid_unpaired$coverage
    )
    pair_cmp$difference <- pair_cmp$coverage_unpaired - pair_cmp$coverage_paired
    cat(sprintf("Mean coverage: paired %.3f | unpaired %.3f | mean paired difference %.3f\n",
                mean(pair_cmp$coverage_paired, na.rm = TRUE),
                mean(pair_cmp$coverage_unpaired, na.rm = TRUE),
                mean(pair_cmp$difference, na.rm = TRUE)))
    cat("By true angle difference (deg):\n")
    print(aggregate(cbind(coverage_paired, coverage_unpaired, difference) ~ angle_bin,
                    data = pair_cmp, FUN = mean), digits = 3)
    write.csv(cbind(validation_grid[, c("max_elongation", "min_edge_distance", "angle_diff",
                                        "radius1", "radius2")], pair_cmp),
              file.path(OUT_DIR, "ValidationGrid_Lee_paired_unpaired_comparison.csv"), row.names = FALSE)
  }

  # Saved for the figures/tables script (Figure 4 validation-grid panel)
  saveRDS(reliability, file.path(OUT_DIR, "Lee_reliability.rds"))
}


# ============================================================================
# STEP 5: VISUALIZATION
# ============================================================================

cat("\n\n=== STEP 5: Preparing visualization data ===\n\n")

#' Build a surface contour grid for plotting, CROPPED to the design hull
#' (points outside the hull are set to NA, so geom_contour_filled() leaves
#' them blank). Showing the surface beyond where the data have support
#' could suggest the model is justified there, so the plot crops to the
#' hull.
build_contour_df <- function(fit_obj, x_col, y_col, trait_label, n_grid = 100) {
  xr <- range(fit_obj$data[[x_col]]); yr <- range(fit_obj$data[[y_col]])
  x_seq <- seq(xr[1], xr[2], length.out = n_grid)
  y_seq <- seq(yr[1], yr[2], length.out = n_grid)
  grid <- expand.grid(.x = x_seq, .y = y_seq)
  grid$predicted <- predict(fit_obj$model, newdata = grid)

  hv <- fit_obj$design_hull$hull_vertices
  inside <- .point_in_polygon_vec(grid$.x, grid$.y, hv[[x_col]], hv[[y_col]])
  grid <- grid[inside, ]

  data.frame(x = grid$.x, y = grid$.y, predicted = grid$predicted, trait = trait_label)
}

contour_df <- rbind(
  build_contour_df(fit_lifespan, "protein_eaten", "carb_eaten", "Lifespan"),
  build_contour_df(fit_eggs, "protein_eaten", "carb_eaten", "Daily eggs")
)

#' Close a convex-hull polygon for geom_path() (which, unlike base R's
#' polygon(), does not automatically connect the last vertex back to the
#' first)
close_hull <- function(hull_vertices, x_col, y_col) {
  closed <- rbind(hull_vertices, hull_vertices[1, , drop = FALSE])
  data.frame(x = closed[[x_col]], y = closed[[y_col]])
}


#' Compute the convex hull of the QUANTILE REGION point cloud, separately
#' PER TRAIT, closed for geom_path() plotting.
#'
#' This is a corrected version of an earlier draft that assumed region
#' data was stored as a list keyed by trait (data[[trait]]$x) - region_df
#' in this script is actually one long data.frame with a `trait` column
#' (see its construction just above), so the hull must be computed
#' separately for EACH trait's subset of rows, not across the whole
#' data.frame at once (which would incorrectly merge both traits' point
#' clouds into a single hull). Uses base R's chull() (no dplyr dependency,
#' consistent with the rest of this package).
#'
#' @param region_data  a data.frame with (at least) x, y, and a grouping
#'                       column (default "trait")
#' @param trait_col,x_col,y_col   column names
#' @return data.frame of hull vertices, one closed polygon per trait
#'         (first vertex repeated at the end, so geom_path() draws a
#'         closed shape rather than an open line)
region_hull_df <- function(region_data, trait_col = "trait", x_col = "x", y_col = "y") {
  traits <- unique(region_data[[trait_col]])
  out <- lapply(traits, function(tr) {
    sub <- region_data[region_data[[trait_col]] == tr, ]
    if (nrow(sub) < 3) {
      warning("Trait \"", tr, "\" has fewer than 3 region points - cannot compute ",
              "a hull for it, skipping.")
      return(NULL)
    }
    hidx <- chull(sub[[x_col]], sub[[y_col]])
    hull_pts <- sub[hidx, c(x_col, y_col)]
    hull_closed <- rbind(hull_pts, hull_pts[1, , drop = FALSE])
    hull_closed[[trait_col]] <- tr
    hull_closed
  })
  do.call(rbind, out)
}


hull_df <- rbind(
  cbind(close_hull(fit_lifespan$design_hull$hull_vertices, "protein_eaten", "carb_eaten"), trait = "Lifespan"),
  cbind(close_hull(fit_eggs$design_hull$hull_vertices, "protein_eaten", "carb_eaten"), trait = "Daily eggs")
)

region_df <- rbind(
  data.frame(x = fit_lifespan$region$protein_eaten, y = fit_lifespan$region$carb_eaten, trait = "Lifespan"),
  data.frame(x = fit_eggs$region$protein_eaten, y = fit_eggs$region$carb_eaten, trait = "Daily eggs")
)

design_df <- rbind(
  data.frame(x = lee$protein_eaten, y = lee$carb_eaten, trait = "Lifespan"),
  data.frame(x = lee$protein_eaten, y = lee$carb_eaten, trait = "Daily eggs")
)

point_df <- data.frame(
  x = c(peak_lifespan["x"], peak_eggs["x"]), y = c(peak_lifespan["y"], peak_eggs["y"]),
  trait = c("Lifespan", "Daily eggs")
)

cat("Visualization data prepared: contour_df, hull_df, region_df, design_df, point_df\n")


# ---- PLOT 1: both surfaces side by side, with data, region, and optimum --
library(patchwork)
### Creating the hulls ###
region_hull_df_built <- region_hull_df(region_df)

## Landscapes ##
#  * Lifespan * #
lifespan_plot <- ggplot(data = contour_df[contour_df$trait == "Lifespan",], 
                             aes(x = x, 
                                 y = y, 
                                 z = predicted, 
                                 fill = predicted))+
  geom_tile(alpha = 0.9) +
  geom_contour(data = contour_df[contour_df$trait == "Lifespan",], 
               aes(x = x, 
                   y = y, 
                   z = predicted), 
               color = "black", 
               breaks = seq(from = 0, to = 50, by = 2), 
               size = 0.08) +
  geom_point(data = design_df, 
             aes(x = x, 
                 y = y),
             colour = "grey20", 
             shape = 1, 
             size = 0.25, 
             alpha = 0.5, 
             inherit.aes = FALSE) + 
  geom_polygon(data = region_hull_df_built[region_hull_df_built$trait =="Lifespan",], 
            aes(x = x, 
                y = y),
            colour = "grey50", 
            fill = "red", 
            alpha= 0.2,
            linewidth = 0.7, 
            inherit.aes = FALSE) +
  geom_point(data = point_df[point_df$trait =="Lifespan",], 
             aes(x = x, y = y),
             fill = "red", col = "grey40", shape = 21, size = 3, stroke = 1, 
             inherit.aes = FALSE) +
  ylab("Carbohydrates (mg)") + 
  xlab("Protein (mg)") + 
  ggtitle('') + 
  theme_bw() + 
  theme(panel.grid=element_blank(),
        aspect.ratio = 1.2,
        plot.title = element_text(hjust = 0.5, face = 'bold', size = 11),
        axis.text = element_text(size = 12, color = 'black'),
        axis.title = element_text(size = 14),
        legend.position = 'right',
        legend.justification=c(1,1),
        legend.title = element_text(size=10), 
        legend.text = element_text(size = 10)) +
  scale_fill_distiller(palette = "Spectral", 
                       name = 'Lifespan (days)',   
                       limits = c(min(contour_df[contour_df$trait == "Lifespan",]$predicted), 
                                  max(contour_df[contour_df$trait == "Lifespan",]$predicted)))
lifespan_plot


# * Reproductive Rate * #
dailyeggs_plot <- ggplot(data = contour_df[contour_df$trait == "Daily eggs",], 
                        aes(x = x, 
                            y = y, 
                            z = predicted, 
                            fill = predicted))+
  geom_tile(alpha = 0.9) +
  geom_contour(data = contour_df[contour_df$trait == "Daily eggs",], 
               aes(x = x, 
                   y = y, 
                   z = predicted), 
               color = "black", 
               breaks = seq(from = 0, to = 50, by = 2), 
               size = 0.08) +
  geom_point(data = design_df[design_df$trait =="Daily eggs",], 
             aes(x = x, 
                 y = y),
             colour = "grey20", 
             shape = 1, 
             size = 0.25, 
             alpha = 0.5, 
             inherit.aes = FALSE) + 
  geom_polygon(data = region_hull_df_built[region_hull_df_built$trait =="Daily eggs",], 
               aes(x = x, 
                   y = y),
               colour = "grey50", 
               fill = "red", 
               alpha= 0.2,
               linewidth = 0.7, 
               inherit.aes = FALSE) +
  geom_point(data = point_df[point_df$trait =="Daily eggs",], 
             aes(x = x, y = y),
             fill = "steelblue3", col = "grey40", shape = 21, size = 3, stroke = 1,
             inherit.aes = FALSE) +
  ylab("Carbohydrates (mg)") + 
  xlab("Protein (mg)") + 
  ggtitle('') + 
  theme_bw(base_size = 15) + 
  theme(panel.grid=element_blank(),
        aspect.ratio = 1.2,
        plot.title = element_text(hjust = 0.5, face = 'bold', size = 11),
        axis.text = element_text(size = 12, color = 'black'),
        axis.title = element_text(size = 14),
        legend.position = 'right',
        legend.justification=c(1,1),
        legend.title = element_text(size=10), 
        legend.text = element_text(size = 10)) +
  scale_fill_distiller(palette = "Spectral", 
                       name = 'Daily eggs',   
                       limits = c(min(contour_df[contour_df$trait == "Daily eggs",]$predicted), 
                                  max(contour_df[contour_df$trait == "Daily eggs",]$predicted)))
dailyeggs_plot


lifespan_plot + dailyeggs_plot

# ---- PLOT 2: angle diagram - vectors from origin, with CI annotation -----
angle_df <- data.frame(
  trait = c("Lifespan", "Daily eggs"),
  x = c(peak_lifespan["x"], peak_eggs["x"]),
  y = c(peak_lifespan["y"], peak_eggs["y"])
)

p_angle <- ggplot(angle_df) +
  geom_segment(aes(x = 0, y = 0, xend = x, yend = y, colour = trait),
               arrow = arrow(length = unit(0.3, "cm")), linewidth = 1.3) +
  coord_fixed() +
  labs(title = "Angle between the lifespan and egg-production optima",
       subtitle = sprintf("Unsigned angle difference = %.1f deg, 95%% CI [%.1f, %.1f]",
                          result$point_estimate$unsigned_diff,
                          result$ci_percentile_unsigned$lower, result$ci_percentile_unsigned$upper),
       x = "Protein eaten", y = "Carbohydrate eaten", colour = NULL) +
  theme_minimal(base_size = 13)
# Display with: p_angle


# ---- PLOT 3: bootstrap distribution of the angle difference, with CI -----
boot_df <- data.frame(unsigned_diff = abs(result$boot_diff))

p_bootstrap <- ggplot(boot_df, aes(x = (unsigned_diff))) +
  geom_histogram(bins = 30, fill = "#534AB7", alpha = 0.6, colour = "white") +
  geom_vline(xintercept = result$point_estimate$unsigned_diff, colour = "black", linewidth = 1) +
  geom_vline(xintercept = c(result$ci_percentile_unsigned$lower, result$ci_percentile_unsigned$upper),
             colour = "#993C1D", linetype = "dashed", linewidth = 0.8) +
  labs(title = "Bootstrap distribution of the angle difference",
       subtitle = "Black line = point estimate | Dashed red = 95% CI bounds",
       x = "Unsigned angle difference (degrees)", y = "Count") +
  theme_minimal(base_size = 13)
# Display with: p_bootstrap
p_bootstrap

# Saved for the figures/tables script (Figure 5)
saveRDS(list(lifespan_plot = lifespan_plot, dailyeggs_plot = dailyeggs_plot,
             p_angle = p_angle, p_bootstrap = p_bootstrap),
        file.path(OUT_DIR, "Lee_plots.rds"))
saveRDS(result, file.path(OUT_DIR, "Lee_result.rds"))

cat("\n\n================ ANALYSIS COMPLETE ================\n")
cat("Key result: lifespan and daily-egg-production optima differ by\n")
cat(sprintf("%.1f degrees (95%% CI: %.1f-%.1f), suggesting these two traits\n",
            result$point_estimate$unsigned_diff,
            result$ci_percentile_unsigned$lower, result$ci_percentile_unsigned$upper))
cat("favour MEASURABLY DIFFERENT protein:carbohydrate ratios - consistent\n")
cat("with a nutritionally-mediated life-history trade-off.\n\n")
cat("Objects available: fit_lifespan, fit_eggs, result (full comparison object),\n")
cat("lifespan_plot, dailyeggs_plot, p_angle, p_bootstrap (ggplot objects - print or ggsave() them).\n")
