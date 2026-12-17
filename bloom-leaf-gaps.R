# SI-x indices, Northern Hemisphere <start year>-<end year>: BLOOM-LEAF GAP
# Models WITHOUT a spatially varying trend (no SVC)
#
# Evaluate trends in the length of time between when bloom and leaf indices
# are reached.
#
# SENSITIVITY CHECK. The main gap results come from a model fit directly to
# the gap (index "gap" in hpc-R-scripts, plotted with visualizing-results.R).
# Bloom and leaf anomalies are strongly correlated (r ~ 0.67 within stations),
# and the two separate models cannot represent that correlation, so the
# intervals here are too wide. Point estimates should be close to the direct
# model's; the last section compares the two when the direct-model results
# exist.

library(dplyr)
library(tidyr)
library(sf)
library(rnaturalearth)
library(ggplot2)
library(terra)

# Steps
# 1) Load results from the bloom & leaf models (hpc-R-scripts/si-3-run.R)
# 2) For each period in the results (full = <start year>-<end year>, and
#    recent = 1991-<end year> when the models start before 1991):
  # 2a) Generate rasters for each index with local trend estimates (realized trends)
  # 2b) Difference the rasters (bloom - leaf) to estimate whether the gap between
  #     the two indexes is compressing or lengthening over time
#
# The gap is bloom DOY minus leaf DOY, so the trend in the gap equals the bloom
# trend minus the leaf trend. Positive = gap lengthening; negative = gap
# shrinking (days/decade).
#
# The two models were fit separately, so once the leaf draws are shuffled
# (see "Re-pair the draws") draw i of one is independent of draw i of the
# other. Differencing draws pairwise then gives valid draws of the gap trend
# (uncertainty from both models is carried through).
#
# Also plots the land-averaged annual gap with realized trends for each
# period, like the hemisphere plots in visualizing-results.R.
#
# Each period gets two maps that share a color scale: (1) all cells, no
# indication of significance; (2) the same colors with diagonal hatching over
# areas that are not significant (simultaneous 95% band), as in
# visualizing-results.R.

# Settings --------------------------------------------------------------------#

indices  <- c("bloom", "leaf")
start_yr <- 1955     # first year in the models

# Data file the models were run with (SI-x_NH_1950_<end year>.csv); only its
# name is used, to find the end year and the results files
data_file  <- "SI-x_NH_1950_2026.csv"

results_dir <- "model-fits-results"   # where the results .rds files are
out_dir     <- "output"               # where figures are saved

region <- "Northern Hemisphere"
q      <- 0.05   # error rate for significance (sign) calls

shuffle_seed <- 2026   # seed for re-pairing the leaf draws (see below)

# TRUE: one color scale shared by maps of all periods. FALSE: each period gets
# its own scale (see visualizing-results.R).
shared_color_ramp <- FALSE

# Hatching over areas that are not significant
hatch_spacing_km <- 150      # distance between hatch lines
hatch_linewidth  <- 0.25
hatch_color      <- "grey15"

# 1) Load results -------------------------------------------------------------#

yr_pattern <- "^SI-x_NH_1950_([0-9]{4})\\.csv$"
stopifnot(grepl(yr_pattern, basename(data_file)))
end_yr <- as.integer(sub(yr_pattern, "\\1", basename(data_file)))

run_names <- setNames(sprintf("si-%s-%d-%d-northhemis-noSVC",
                              indices, start_yr, end_yr), indices)

res <- lapply(run_names, function(r) {
  readRDS(file.path(results_dir, paste0(r, "-results.rds")))
})

for (ix in indices) {
  stopifnot(res[[ix]]$model == "noSVC",
            min(res[[ix]]$years) == start_yr, max(res[[ix]]$years) == end_yr)
}

# Settings that must agree between the two runs
for (k in c("periods", "nsim", "laea_km", "cellsize_km", "years")) {
  if (!identical(res$bloom[[k]], res$leaf[[k]])) {
    stop("'", k, "' differs between the bloom and leaf results")
  }
}
for (ix in indices) {
  for (p in names(res[[ix]]$periods)) {
    stopifnot(nrow(res[[ix]]$lg) == nrow(res[[ix]]$tr_real[[p]]))
  }
}

periods     <- res$bloom$periods
years       <- res$bloom$years
laea_km     <- res$bloom$laea_km
cellsize_km <- res$bloom$cellsize_km
period_lab  <- sapply(periods, function(p) paste0(min(p), "-", max(p)))

dir.create(out_dir, showWarnings = FALSE)

# Re-pair the draws -----------------------------------------------------------#
# Differencing draws pairwise is valid only if the two models' draws are
# independent. They are not as saved: si-3-run.R uses the same seed for every
# index and both models have the same number of parameters, so draw i of bloom
# and draw i of leaf are built from the same random numbers. This makes them
# correlated (b1 draws correlated ~1; hemisphere realized trends ~0.13-0.15),
# which makes gap intervals too narrow. Draws within a model are
# interchangeable, so shuffling the order of the leaf draws (the same order for
# every leaf object) removes this artificial correlation. Not needed once each
# index is run with its own seed.

cor_before <- cor(res$bloom$realized_by_period$full,
                  res$leaf$realized_by_period$full)

set.seed(shuffle_seed)
perm <- sample(res$leaf$nsim)
res$leaf$ann_draws        <- res$leaf$ann_draws[, perm, drop = FALSE]
res$leaf$tr_real          <- lapply(res$leaf$tr_real, function(m) m[, perm, drop = FALSE])
res$leaf$underlying_trend <- res$leaf$underlying_trend[perm]
res$leaf$realized_by_period <- lapply(res$leaf$realized_by_period, function(v) v[perm])
res$leaf$realized_trend   <- res$leaf$realized_trend[perm]

cat("Bloom-leaf correlation of hemisphere realized trend draws (full period):",
    round(cor_before, 3), "before shuffle,",
    round(cor(res$bloom$realized_by_period$full,
              res$leaf$realized_by_period$full), 3),
    "after (independent: about +/-", round(2 / sqrt(res$leaf$nsim), 3), ")\n")

# Align prediction grids ------------------------------------------------------#
# Each model's land grid is built around its own stations, so the grids can
# differ at the margins. Keep cells present in both.

grid_b <- res$bloom$lg %>%
  transmute(x = round(x, 6), y = round(y, 6), ib = row_number())
grid_l <- res$leaf$lg %>%
  transmute(x = round(x, 6), y = round(y, 6), il = row_number())
cells <- inner_join(grid_b, grid_l, by = c("x", "y"))
ib <- cells$ib
il <- cells$il
cells <- cells[, c("x", "y")]

cat("Bloom cells:", nrow(grid_b), "| leaf cells:", nrow(grid_l),
    "| shared:", nrow(cells), "\n")
cat("Dropped (bloom only):", nrow(grid_b) - nrow(cells),
    "| dropped (leaf only):", nrow(grid_l) - nrow(cells), "\n")

# Helpers (from visualizing-results.R) ----------------------------------------#

# Per-cell summaries of a cells x draws matrix of trend draws
#   sig_simul: simultaneous band excludes 0. This is the significance call
#     used for all maps below. Each cell's interval is est +/- c95 * sd, with
#     c95 chosen so that (1 - q) of draws fall inside the intervals of ALL
#     cells at once. This controls the chance of any false call across the
#     whole map, not just at one cell.
#   lfsr: local false sign rate = share of draws with the less likely sign
#   sig_cell: cell's own lfsr <= q (per-cell test; kept for comparison only)
summarize_trend_draws <- function(m, q = 0.05) {
  est   <- rowMeans(m)
  sd    <- apply(m, 1, sd)
  p_pos <- rowMeans(m > 0)
  lfsr  <- pmin(p_pos, 1 - p_pos)
  zmax  <- apply(abs((m - est) / sd), 2, max)
  c95   <- unname(quantile(zmax, 1 - q))
  data.frame(
    est = est, sd = sd,
    lwr = apply(m, 1, quantile, q / 2),
    upr = apply(m, 1, quantile, 1 - q / 2),
    p_pos = p_pos, lfsr = lfsr,
    sig_cell  = lfsr <= q,
    sig_simul = (est - c95 * sd > 0) | (est + c95 * sd < 0),
    c95 = c95
  )
}

# Caption for a hatched map: share of cells significant and band multiplier
sig_caption <- function(s) {
  sprintf("Hatched: not significant (simultaneous 95%% band). Significant: %.0f%% of land cells; c95 = %.2f",
          100 * mean(s$sig_simul), s$c95[1])
}

# Base map layers
world <- ne_countries(scale = "medium", returnclass = "sf")
sf_use_s2(FALSE)
north <- st_crop(world, xmin = -180, xmax = 180, ymin = 20, ymax = 90)
north <- st_transform(north, laea_km)
land  <- st_union(st_make_valid(north))
sf_use_s2(TRUE)

# Color-scale limit for a set of values: largest absolute 2nd/98th percentile
scale_lim <- function(v) max(abs(quantile(v, c(0.02, 0.98))))

# Limits for a named list of value vectors (one per period)
period_lims <- function(vals) {
  lims <- sapply(vals, scale_lim)
  if (shared_color_ramp) lims[] <- max(lims)
  lims
}

# Diagonal hatch lines over a set of grid cells (x, y = cell centers, km).
# The cells are merged into polygons and a set of 45-degree lines,
# hatch_spacing_km apart, is clipped to them. Returns an sfc (or NULL if
# there are no cells).
hatch_lines <- function(cells, spacing = hatch_spacing_km) {
  if (nrow(cells) == 0) return(NULL)
  # Squares slightly larger than a cell so neighbors merge without slivers
  sq <- st_buffer(st_as_sf(cells[, c("x", "y")], coords = c("x", "y"),
                           crs = laea_km),
                  dist = cellsize_km / 2 * 1.001,
                  endCapStyle = "SQUARE", nQuadSegs = 1)
  poly <- st_union(sq)
  bb   <- st_bbox(poly)
  # Lines y = x + b; perpendicular spacing = step / sqrt(2)
  step <- spacing * sqrt(2)
  b    <- seq(bb[["ymin"]] - bb[["xmax"]], bb[["ymax"]] - bb[["xmin"]], by = step)
  x0   <- bb[["xmin"]]; x1 <- bb[["xmax"]]
  ln   <- st_sfc(st_multilinestring(lapply(b, function(bi) {
    matrix(c(x0, x1, x0 + bi, x1 + bi), ncol = 2)
  })), crs = laea_km)
  st_intersection(ln, poly)
}

# Map of a trend surface. `hatch`: logical per cell, TRUE where the cell is
# hatched (not significant); NULL for no hatching.
# RdBu with direction = 1: red = negative (gap shrinking), blue = positive
# (gap lengthening).
trend_map <- function(cells, fill, hatch = NULL, lim = NULL, title = NULL,
                      caption = NULL,
                      legend_name = "Change in gap\n(days/decade)") {
  cells$fill <- fill
  if (is.null(lim)) lim <- scale_lim(fill)
  p <- ggplot() +
    geom_sf(data = land, fill = "gray", color = "grey30", linewidth = 0.25) +
    geom_tile(data = cells, aes(x, y, fill = fill),
              width = cellsize_km, height = cellsize_km)
  if (!is.null(hatch) && any(hatch)) {
    p <- p + geom_sf(data = hatch_lines(cells[hatch, ]),
                     color = hatch_color, linewidth = hatch_linewidth)
  }
  p +
    geom_sf(data = north, fill = NA, color = "grey30", linewidth = 0.25) +
    scale_fill_distiller(palette = "RdBu", limits = c(-lim, lim),
                         oob = scales::squish, direction = 1,
                         name = legend_name) +
    coord_sf(crs = laea_km, xlim = range(cells$x), ylim = range(cells$y),
             expand = FALSE) +
    labs(title = title, caption = caption) +
    theme(axis.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          panel.grid = element_blank(),
          panel.background = element_rect(fill = "white"),
          plot.caption = element_text(size = 7, hjust = 0),
          legend.position = "bottom")
}

# Raster from cell coordinates + numeric layer columns
cells_to_rast <- function(df, layers) {
  r <- rast(df[, c("x", "y", layers)], type = "xyz", crs = laea_km)
  names(r) <- layers
  r
}

# 2a) Realized local trends for each index, on shared cells -------------------#

real_idx <- lapply(indices, function(ix) {
  rows <- if (ix == "bloom") ib else il
  out <- lapply(names(periods), function(p) {
    bind_cols(cells,
              summarize_trend_draws(res[[ix]]$tr_real[[p]][rows, , drop = FALSE],
                                    q))
  })
  setNames(out, names(periods))
})
names(real_idx) <- indices

# 2b) Gap trend: bloom minus leaf, per draw -----------------------------------#

gap <- lapply(names(periods), function(p) {
  gd <- res$bloom$tr_real[[p]][ib, , drop = FALSE] -
    res$leaf$tr_real[[p]][il, , drop = FALSE]
  bind_cols(cells, summarize_trend_draws(gd, q))
})
names(gap) <- names(periods)

# Check: mean of differenced draws equals difference of means
for (p in names(periods)) {
  stopifnot(isTRUE(all.equal(gap[[p]]$est,
                             real_idx$bloom[[p]]$est - real_idx$leaf[[p]]$est)))
}

for (p in names(periods)) {
  s <- gap[[p]]
  cat("\n== Bloom-leaf gap trend,", period_lab[[p]], "==\n")
  cat("Mean gap trend (days/decade):", round(mean(s$est), 3), "\n")
  cat("Area significant (simultaneous band):", round(mean(s$sig_simul), 3),
      "  band multiplier:", round(s$c95[1], 2), "\n")
  cat("  ...lengthening:", round(mean(s$sig_simul & s$est > 0), 3), "\n")
  cat("  ...shrinking:  ", round(mean(s$sig_simul & s$est < 0), 3), "\n")
  cat("Per-cell lfsr <= q, for comparison:", round(mean(s$sig_cell), 3), "\n")
}

# Maps ------------------------------------------------------------------------#

lim_gap <- period_lims(lapply(gap, function(s) s$est))

# Map 1: all cells, no indication of significance
maps_gap <- lapply(names(periods), function(p) {
  trend_map(gap[[p]], gap[[p]]$est, lim = lim_gap[[p]],
            title = paste("Trend in bloom-leaf gap,", period_lab[[p]]))
})
names(maps_gap) <- names(periods)
for (p in names(periods)) print(maps_gap[[p]])

# Map 2: same colors, hatching where not significant
maps_gap_hatch <- lapply(names(periods), function(p) {
  trend_map(gap[[p]], gap[[p]]$est, hatch = !gap[[p]]$sig_simul,
            lim = lim_gap[[p]],
            title = paste("Trend in bloom-leaf gap,", period_lab[[p]]),
            caption = sig_caption(gap[[p]]))
})
names(maps_gap_hatch) <- names(periods)
for (p in names(periods)) print(maps_gap_hatch[[p]])

# Hemisphere-wide gap trend ---------------------------------------------------#
# ann_draws (years x nsim) are land averages over each model's own grid, so
# the two averages cover slightly different areas if the grids differ.

ann_gap <- res$bloom$ann_draws - res$leaf$ann_draws

realized_slope <- function(per, draws) {
  i <- match(per, years)
  x <- (years[i] - mean(years[i])) / 10
  w <- (x - mean(x)) / sum((x - mean(x))^2)
  as.vector(crossprod(w, draws[i, , drop = FALSE]))
}

hemi_gap <- do.call(rbind, lapply(names(periods), function(p) {
  r <- realized_slope(periods[[p]], ann_gap)
  data.frame(period = period_lab[[p]],
             est = mean(r),
             lwr = unname(quantile(r, q / 2)),
             upr = unname(quantile(r, 1 - q / 2)),
             p_lengthening = mean(r > 0))
}))
hemi_gap   # days/decade

# Check how much the grid differences matter. Each model's land average is an
# equal-weight mean over its own cells, so its realized slope equals the mean
# of its cell slopes. Compare the hemisphere gap trend above with the mean of
# the gap trend over the shared cells only (as mapped).
grid_check <- data.frame(
  period         = period_lab,
  hemi_own_grids = hemi_gap$est,
  shared_cells   = sapply(names(periods), function(p) mean(gap[[p]]$est)))
grid_check$difference <- grid_check$hemi_own_grids - grid_check$shared_cells
grid_check   # days/decade

# Compare with the direct gap model -------------------------------------------#
# Point estimates should be close; intervals from the direct model should be
# narrower, because it carries the bloom-leaf correlation that differencing
# two separate models ignores.

direct_file <- file.path(results_dir,
                         sprintf("si-gap-%d-%d-northhemis-noSVC-results.rds",
                                 start_yr, end_yr))
if (file.exists(direct_file)) {
  dir_res <- readRDS(direct_file)
  stopifnot(identical(dir_res$years, years),
            identical(names(dir_res$periods), names(periods)))

  # Hemisphere realized trends: direct vs derived
  hemi_cmp <- do.call(rbind, lapply(names(periods), function(p) {
    r_dir <- dir_res$realized_by_period[[p]]
    r_der <- realized_slope(periods[[p]], ann_gap)
    data.frame(period = period_lab[[p]],
               model  = c("direct", "derived"),
               est = c(mean(r_dir), mean(r_der)),
               lwr = c(quantile(r_dir, q / 2), quantile(r_der, q / 2)),
               upr = c(quantile(r_dir, 1 - q / 2), quantile(r_der, 1 - q / 2)),
               sd  = c(sd(r_dir), sd(r_der)))
  }))
  print(hemi_cmp)   # days/decade

  # Per-cell realized trends on cells shared by all three grids
  grid_d <- dir_res$lg %>%
    transmute(x = round(x, 6), y = round(y, 6), id = row_number())
  cmp_cells <- inner_join(mutate(cells, ic = row_number()), grid_d,
                          by = c("x", "y"))
  cat("Cells compared:", nrow(cmp_cells), "of", nrow(cells), "derived-gap cells\n")

  cell_cmp <- do.call(rbind, lapply(names(periods), function(p) {
    s_dir <- summarize_trend_draws(
      dir_res$tr_real[[p]][cmp_cells$id, , drop = FALSE], q)
    s_der <- gap[[p]][cmp_cells$ic, ]
    data.frame(period            = period_lab[[p]],
               cor_est           = cor(s_dir$est, s_der$est),
               mean_diff_est     = mean(s_dir$est - s_der$est),
               median_sd_ratio   = median(s_dir$sd / s_der$sd),   # direct / derived
               sig_direct        = mean(s_dir$sig_simul),
               sig_derived       = mean(s_der$sig_simul))
  }))
  print(cell_cmp)
} else {
  cat("No direct gap results yet (", direct_file, "): comparison skipped\n")
}

# Plot: annual gap with realized trends ---------------------------------------#

# Annual gap, land-averaged (points and 95% intervals)
ann_gap_sum <- data.frame(year = years,
                          est  = rowMeans(ann_gap),
                          lwr  = apply(ann_gap, 1, quantile, q / 2),
                          upr  = apply(ann_gap, 1, quantile, 1 - q / 2))

# Fitted line + band for each period, from the same draws
line_df <- do.call(rbind, lapply(names(periods), function(p) {
  i  <- match(periods[[p]], years)
  x  <- (years[i] - mean(years[i])) / 10
  ld <- sweep(outer(x, realized_slope(periods[[p]], ann_gap)), 2,
              colMeans(ann_gap[i, , drop = FALSE]), "+")
  data.frame(period = period_lab[[p]], year = years[i],
             fit = rowMeans(ld),
             fit_lwr = apply(ld, 1, quantile, q / 2),
             fit_upr = apply(ld, 1, quantile, 1 - q / 2))
}))

trend_labels <- with(hemi_gap, setNames(
  sprintf("%s: %.2f days/decade (%.2f to %.2f)", period, est, lwr, upr),
  period))

# Same layout and colors as the hemisphere plots in visualizing-results.R
hemi_colors <- RColorBrewer::brewer.pal(3, "Dark2")[1:2]

hemi_plot <- function(pers) {
  labs_p <- unname(period_lab[pers])
  ld     <- line_df[line_df$period %in% labs_p, ]
  ld$period <- factor(ld$period, levels = labs_p)
  cols   <- setNames(hemi_colors[seq_along(labs_p)], labs_p)
  ggplot() +
    geom_ribbon(data = ld,
                aes(x = year, ymin = fit_lwr, ymax = fit_upr, fill = period),
                alpha = 0.2) +
    geom_line(data = ld, aes(x = year, y = fit, color = period),
              linetype = 2) +
    geom_linerange(data = ann_gap_sum, aes(x = year, ymin = lwr, ymax = upr),
                   color = "gray") +
    geom_point(data = ann_gap_sum, aes(x = year, y = est), size = 0.8) +
    scale_color_manual(values = cols, labels = trend_labels[labs_p],
                       name = "Realized trend") +
    scale_fill_manual(values = cols, labels = trend_labels[labs_p],
                      name = "Realized trend") +
    labs(y = "Mean bloom-leaf gap (days)", x = NULL,
         title = paste("Land-averaged bloom-leaf gap,", region)) +
    theme_bw() +
    theme(legend.position = "bottom", legend.direction = "vertical")
}

# One plot per sub-period (shown with the full period), or the full period
# alone if there are no sub-periods
subs <- setdiff(names(periods), "full")
hemi_sets <- if (length(subs)) lapply(subs, function(s) c("full", s)) else list("full")
names(hemi_sets) <- if (length(subs)) subs else "full"
hemiplots <- lapply(hemi_sets, hemi_plot)
for (h in names(hemiplots)) print(hemiplots[[h]])

# Save rasters ----------------------------------------------------------------#

# gap_layers <- c("est", "sd", "lwr", "upr", "sig_simul")
# idx_layers <- c("est", "sig_simul")
#
# for (p in names(periods)) {
#   g <- gap[[p]]
#   g$sig_simul <- as.integer(g$sig_simul)
#   writeRaster(cells_to_rast(g, gap_layers),
#               file.path(out_dir, paste0("bloom-leaf-gap-trend-", period_lab[[p]], ".tif")),
#               overwrite = TRUE)
#   for (ix in indices) {
#     r <- real_idx[[ix]][[p]]
#     r$sig_simul <- as.integer(r$sig_simul)
#     writeRaster(cells_to_rast(r, idx_layers),
#                 file.path(out_dir, paste0(ix, "-trend-realized-", period_lab[[p]],
#                                           ".tif")),
#                 overwrite = TRUE)
#   }
# }

# Save figures and table ------------------------------------------------------#

for (p in names(periods)) {
  ggsave(file.path(out_dir, paste0("bloom-leaf-gap-trendmap-", period_lab[[p]], ".png")),
         maps_gap[[p]], width = 6.5, height = 6.5, units = "in", dpi = 600)
  ggsave(file.path(out_dir, paste0("bloom-leaf-gap-trendmap-", period_lab[[p]], "-hatch.png")),
         maps_gap_hatch[[p]], width = 6.5, height = 6.5, units = "in", dpi = 600)
}
for (h in names(hemi_sets)) {
  ggsave(file.path(out_dir, paste0("bloom-leaf-gap-hemi-trends-",
                                   paste(period_lab[hemi_sets[[h]]], collapse = "-vs-"),
                                   ".png")),
         hemiplots[[h]], width = 6.5, height = 5, units = "in", dpi = 600)
}

write.csv(hemi_gap, file.path(out_dir, paste0("bloom-leaf-gap-hemi-trends-",
                                              period_lab[["full"]], ".csv")),
          row.names = FALSE)
