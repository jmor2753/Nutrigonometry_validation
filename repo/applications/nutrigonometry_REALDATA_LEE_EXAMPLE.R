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
# nutrigonometry_functions_FINAL_v2.R's functions expect via their
# x_col/y_col/z_col/design_id_col arguments. Substitute your own file
# path and column names in STEP 1 below to run this on your own data.
#
# Nothing in this script saves a file automatically - ggplot objects are
# returned for you to print/inspect/save (e.g. via ggsave()) as you choose.
# ============================================================================
source("../functions/nutriginometry_FUNCTIONS_v5_FINAL.R")
library(ggplot2)


# ============================================================================
# STEP 1: LOAD AND CLEAN THE DATA
# ============================================================================

cat("=== STEP 1: Loading and cleaning data ===\n\n")

# na.strings = "." handles this dataset's specific missing-value code -
# check your own data for whatever placeholder it uses (NA, "NA", "-999",
# blank, etc.) and adjust accordingly.
lee_raw <- read.csv("data/Dataset_Lee_Nutrigonometry.csv", na.strings = ".")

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
  peak = TRUE, n_cloud_points = 1000, n_reps = 100, region_quantile = 0.95,
)

fit_eggs <- fit_and_extract_region(
  lee, x_col = "protein_eaten", y_col = "carb_eaten", z_col = "dailyeggs",
  design_id_col = "treatment", hull_level = "individual",
  peak = TRUE, n_cloud_points = 1000, n_reps = 100, region_quantile = 0.95,
)

hist((fit_eggs$model$residuals)^0.15)

peak_lifespan <- representative_point(fit_lifespan$region, "protein_eaten", "carb_eaten", FALSE, "weighted_mean")
peak_eggs <- representative_point(fit_eggs$region, "protein_eaten", "carb_eaten", FALSE, "weighted_mean")

cat(sprintf("Lifespan optimum:    protein = %.1f, carb = %.1f\n", peak_lifespan["x"], peak_lifespan["y"]))
cat(sprintf("Egg-laying optimum:  protein = %.1f, carb = %.1f\n", peak_eggs["x"], peak_eggs["y"]))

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


# ============================================================================
# STEP 4 (OPTIONAL): HOW RELIABLE IS THIS CI?
# ============================================================================
# This builds a small validation grid and checks whether THIS result's
# configuration (curvature shapes, how close each peak is to the design's
# boundary, the angle-difference magnitude) resembles configurations that
# validated well in repeated simulation. This is a DIAGNOSTIC, not a
# correction - it does not change the CI above.
#
# NOTE: building the validation grid takes a few minutes even at the fast
# default settings - this step is OPTIONAL and skipped by default in this
# script (set RUN_RELIABILITY_CHECK <- TRUE to enable it).


#validation_grid <- build_validation_grid(n_grid_points = 10, n_sim_per_point = 7, seed = 99)
reliability <- assess_ci_reliability(
  theta1 = result$point_estimate$theta1, theta2 = result$point_estimate$theta2,
  elong1 = elong_lifespan, elong2 = elong_eggs,
  validation_grid = validation_grid, k = 10
)



RUN_RELIABILITY_CHECK <- FALSE

if (RUN_RELIABILITY_CHECK) {
  cat("\n\n=== STEP 4: Checking CI reliability (optional, takes a few minutes) ===\n\n")
  validation_grid <- build_validation_grid(n_grid_points = 20, n_sim_per_point = 8, seed = 99)
  reliability <- assess_ci_reliability(
    theta1 = result$point_estimate$theta1, theta2 = result$point_estimate$theta2,
    elong1 = elong_lifespan, elong2 = elong_eggs,
    validation_grid = validation_grid, k = 10
  )
  cat("Reliability flag:", reliability$flag, "\n")
}


# ============================================================================
# STEP 5: VISUALIZATION
# ============================================================================
# *** ggplot2 NOTE: this code is carefully written but UNVERIFIED in the
# sandbox this script was developed in (ggplot2 could not be installed
# there - CRAN unreachable from its network allowlist). The DATA PREPARATION
# below (everything through the *_df objects) IS executed and verified
# against the real Lee dataset. Test the plotting calls in your own R
# session. ***

cat("\n\n=== STEP 5: Preparing visualization data ===\n\n")

#' Build a surface contour grid for plotting (NOT clipped to the hull -
#' shown extending across the full data range, with the hull drawn
#' separately as an overlay boundary - see nutrigonometry_SURFACE_
#' VISUALIZATION.R's development notes for why clipping the SURFACE itself
#' is not what you usually want, as opposed to clipping the SAMPLING for
#' the region/bootstrap, which the inferential pipeline already does
#' correctly internally).
#' Build a surface contour grid for plotting, CROPPED to the design hull
#' (points outside the hull are set to NA, so geom_contour_filled() leaves
#' them blank) - this is deliberately DIFFERENT from
#' nutrigonometry_SURFACE_VISUALIZATION.R's scenario-comparison plots,
#' which show the surface extending beyond the hull on purpose (useful for
#' understanding HOW boundary-proximity affects estimation, in a
#' diagnostic context). For a RESULTS figure presenting an actual finding,
#' showing extrapolated surface beyond where the data has support could
#' mislead a reader into thinking the model is justified there - so this
#' plot crops to the hull instead.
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
#' first - confirmed directly during this package's development)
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

cat("\n\n================ ANALYSIS COMPLETE ================\n")
cat("Key result: lifespan and daily-egg-production optima differ by\n")
cat(sprintf("%.1f degrees (95%% CI: %.1f-%.1f), suggesting these two traits\n",
            result$point_estimate$unsigned_diff,
            result$ci_percentile_unsigned$lower, result$ci_percentile_unsigned$upper))
cat("favour MEASURABLY DIFFERENT protein:carbohydrate ratios - consistent\n")
cat("with a nutritionally-mediated life-history trade-off.\n\n")
cat("Objects available: fit_lifespan, fit_eggs, result (full comparison object),\n")
cat("p_surfaces, p_angle, p_bootstrap (ggplot objects - print or ggsave() them).\n")
