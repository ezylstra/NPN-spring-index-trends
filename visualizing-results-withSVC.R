# SI-x indices, Northern Hemisphere 1955-<end year>: VISUALIZE RESULTS
#
# Reads the results list saved by si-3-run-1955.R (on the HPC) and
# makes maps of local trends and plots of hemisphere-wide annual values and
# realized trends, for the full period and for any sub-periods saved in
# `periods` (full = 1955-<end year>, recent = 1991-<end year>). The end year
# comes from the name of the data file the models were run with (data_file,
# below). The results file also
# holds recent30 (1991-2020), which is dropped below (see keep_periods).
# Each sub-period gets its own realized-minus-underlying map and its own
# hemisphere plot (shown alongside the full-period trend).
#
# Two kinds of trend appear below:
#   UNDERLYING local trend (tr, lg$trend_pt): the model's straight-line trend
#     at each location, b + zeta(s). The model fits ONE line per location for
#     1955-<end year>, so this map is the same for any sub-period.
#   REALIZED trend (tr_real, realized_by_period): the OLS slope through the
#     modeled annual values over a period, INCLUDING each year's anomaly
#     field. This is the trend that actually happened over that period
#     according to the model, and it can differ between periods.
#
# Note: the yearly anomaly fields are estimated with shrinkage toward 0
# (more so where stations are sparse), so realized local trends for short
# periods are pulled toward the long-term trend. A model fitted only to
# 1991-<end year> lets that period's trend vary freely; the two approaches answer
# slightly different questions.

library(dplyr)
library(tidyr)
library(sf)
library(rnaturalearth)
library(ggplot2)

# Settings --------------------------------------------------------------------#

index_name <- "leaf"   # leaf, bloom, frz or damage

# Data file the models were run with (SI-x_NH_1950_<end year>.csv); only its
# name is used, to find the end year and the results file
data_file  <- "SI-x_NH_1950_2026.csv"
yr_pattern <- "^SI-x_NH_1950_([0-9]{4})\\.csv$"
stopifnot(grepl(yr_pattern, basename(data_file)))
end_yr     <- as.integer(sub(yr_pattern, "\\1", basename(data_file)))

run_name   <- paste0("si-", index_name, "-1955-", end_yr, "-northhemis")
region     <- "Northern Hemisphere"
q          <- 0.05   # error rate for significance (sign) calls

# Color scales for maps of different periods (realized trends; realized
# minus underlying). TRUE: one scale shared by all periods, so colors can be
# compared between maps. FALSE: each period gets a scale fitted to its own
# values (more detail, but the same color means different trends on
# different maps). Maps of the same period (all cells vs. faded) always share
# a scale.
shared_color_ramp <- FALSE

# Save the realized-minus-underlying maps to file? (They are always made and
# shown on screen; this only controls the PNG files.)
save_trend_diff_maps <- FALSE

# Periods to examine (names in `periods`). The results file also holds
# recent30 (1991-2020), which is no longer used.
keep_periods <- c("full", "recent")

# Read in results -------------------------------------------------------------#

# The fit itself is not needed here (all products are in the results file)
results <- readRDS(paste0("model-fits-results/", run_name, "-results.rds"))
list2env(results, envir = .GlobalEnv)
rm(results)
stopifnot(max(years) == end_yr)   # results match the data file

# Keep only the periods of interest
stopifnot(all(keep_periods %in% names(periods)))
periods <- periods[keep_periods]
tr_real <- tr_real[keep_periods]

period_lab <- sapply(periods, function(p) paste0(min(p), "-", max(p)))

# The full period is the one named "full"; every other period is a sub-period
stopifnot("full" %in% names(periods))
subs <- setdiff(names(periods), "full")

# Run information -------------------------------------------------------------#

session      # session info from the HPC run
years        # years in the data
yr_mean      # mean year (centering for yrc)
n_by_year    # stations with data each year
head(stations)

laea_km      # projection
n_vertices   # mesh vertices
cellsize_km  # prediction cell size (km)
n_land       # land prediction cells
nsim; batch; seed   # simulation settings

fit_sanity
all(unlist(fit_sanity))   # TRUE if every check passed

fit_fixed
fit_ranpar

# Combine all estimates
fit_fixed_df <- fit_fixed %>%
  mutate(type = "fixed", .before = term) %>%
  mutate(group_name = NA, .after = type) %>%
  data.frame()
fit_ranpar_df <- fit_ranpar %>%
  mutate(type = "random", .before = group_name) %>%
  data.frame()
fit_est <- rbind(fit_fixed_df, fit_ranpar_df)

# Helpers ---------------------------------------------------------------------#

# Per-cell summaries of a cells x draws matrix of trend draws
#   sig_simul: simultaneous band excludes 0. This is the significance call
#     used for all maps and tables below. Each cell's interval is
#     est +/- c95 * sd, with c95 chosen so that (1 - q) of draws fall inside
#     the intervals of ALL cells at once (c95 is ~4.3 here vs 1.96 for a
#     single cell). This controls the chance of any false call across the
#     ~19,000 cells, not just at one cell.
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

# Significance summary table for one set of cell summaries (simultaneous band)
sig_table <- function(s) {
  s %>%
    mutate(direction = if_else(est > 0, "later", "earlier")) %>%
    group_by(direction, sig_simul) %>%
    summarize(n_cells   = n(),
              area_prop = n() / nrow(s),
              trend_min = min(est), trend_mean = mean(est),
              trend_max = max(est),
              .groups = "drop") %>%
    data.frame()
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

# Limits for a named list of value vectors (one per period): shared or own,
# depending on shared_color_ramp. Returns a named vector of limits.
period_lims <- function(vals) {
  lims <- sapply(vals, scale_lim)
  if (shared_color_ramp) lims[] <- max(lims)
  lims
}

# Map of a trend surface; optional `sig` fades non-significant cells
trend_map <- function(cells, fill, sig = NULL, lim = NULL, title = NULL) {
  cells$fill <- fill
  if (is.null(lim)) lim <- scale_lim(fill)
  cells$sig <- if (is.null(sig)) TRUE else sig
  ggplot() +
    geom_sf(data = land, fill = "gray", color = "grey30", linewidth = 0.25) +
    geom_tile(data = cells, aes(x, y, fill = fill, alpha = sig),
              width = cellsize_km, height = cellsize_km) +
    geom_sf(data = north, fill = NA, color = "grey30", linewidth = 0.25) +
    scale_alpha_manual(values = c("FALSE" = 0.15, "TRUE" = 1), guide = "none") +
    scale_fill_distiller(palette = "RdBu", limits = c(-lim, lim),
                         oob = scales::squish, direction = 1,
                         name = "Trend\n(days/decade)") +
    coord_sf(crs = laea_km, xlim = range(cells$x), ylim = range(cells$y),
             expand = FALSE) +
    labs(title = title) +
    theme(axis.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          panel.grid = element_blank(),
          panel.background = element_rect(fill = "white"),
          legend.position = "bottom")
}

# Underlying local trends (whole model, 1955-<end year>) ----------------------#
# Each draw is b + zeta(s); the intercept and yearly fields cancel in a
# per-decade difference. Same map for any sub-period.

und <- summarize_trend_draws(tr, q)
lg  <- bind_cols(lg[, c("x", "y", "trend_pt")], und)

cor(lg$trend_pt, lg$est)      # point estimate vs mean of draws (should be ~1)

# Significance (simultaneous band)
mean(lg$sig_simul)                   # land area where the band excludes 0
und$c95[1]                           # band multiplier (vs 1.96 pointwise)
mean(lg$sig_cell)                    # per-cell lfsr <= q, for comparison only
sig_table(lg)

map_und     <- trend_map(lg, lg$trend_pt,
                         title = paste("Underlying local trend,",
                                       min(years), "-", max(years)))
map_und_sig <- trend_map(lg, lg$trend_pt, sig = lg$sig_simul,
                         title = paste("Underlying local trend,",
                                       min(years), "-", max(years),
                                       "(faded: not significant)"))
map_und
map_und_sig

# Realized local trends by period ---------------------------------------------#

real <- lapply(names(periods), function(p) {
  s <- summarize_trend_draws(tr_real[[p]], q)
  bind_cols(lg[, c("x", "y")], s)
})
names(real) <- names(periods)

for (p in names(periods)) {
  cat("\n== Realized local trend,", period_lab[[p]], "==\n")
  s <- real[[p]]
  cat("Area significant (simultaneous band):", round(mean(s$sig_simul), 3),
      "  band multiplier:", round(s$c95[1], 2), "\n")
  cat("Per-cell lfsr <= q, for comparison:", round(mean(s$sig_cell), 3), "\n")
  print(sig_table(s))
}

# Color scale per period: shared across periods or fitted to each (see
# shared_color_ramp in Settings)
lim_real <- period_lims(lapply(real, function(s) s$est))

maps_real <- lapply(names(periods), function(p) {
  trend_map(real[[p]], real[[p]]$est, sig = real[[p]]$sig_simul,
            lim = lim_real[[p]],
            title = paste("Realized local trend,", period_lab[[p]],
                          "(faded: not significant)"))
})
names(maps_real) <- names(periods)
for (p in names(periods)) print(maps_real[[p]])   # print() needed inside a loop

# Same maps without fading (each uses its period's faded-map color scale)
maps_real_all <- lapply(names(periods), function(p) {
  trend_map(real[[p]], real[[p]]$est, lim = lim_real[[p]],
            title = paste("Realized local trend,", period_lab[[p]]))
})
names(maps_real_all) <- names(periods)
for (p in names(periods)) print(maps_real_all[[p]])

# How different is each sub-period from the long-term (underlying) trend?
# Per draw: realized trend over the sub-period minus b + zeta(s). Cells are
# faded where the difference is not significant (simultaneous band).
diff_sum <- lapply(subs, function(p) {
  dd <- tr_real[[p]] - tr                 # per draw, days/decade
  s  <- summarize_trend_draws(dd, q)
  data.frame(x = lg$x, y = lg$y, est = s$est, sig = s$sig_simul)
})
names(diff_sum) <- subs

# Color scale per sub-period: shared or fitted to each (shared_color_ramp)
lim_diff <- period_lims(lapply(diff_sum, function(s) s$est))

maps_diff <- lapply(subs, function(p) {
  trend_map(diff_sum[[p]], diff_sum[[p]]$est, sig = diff_sum[[p]]$sig,
            lim = lim_diff[[p]],
            title = paste("Realized", period_lab[[p]],
                          "minus underlying trend"))
})
names(maps_diff) <- subs
for (p in subs) print(maps_diff[[p]])

for (p in subs) {
  cat("\n== Realized", period_lab[[p]], "minus underlying ==\n")
  cat("Area where the difference is significant (simultaneous band):",
      round(mean(diff_sum[[p]]$sig), 3), "\n")
  cat("  ...and the recent trend is earlier than the underlying trend:",
      round(mean(diff_sum[[p]]$sig & diff_sum[[p]]$est < 0), 3), "\n")
}

# Hemisphere-wide annual values and realized trends ---------------------------#
# ann_draws: years x nsim, each value the land-average of one draw's annual
# surface (includes the yearly anomaly fields).
# Realized trend: OLS slope through the land-averaged annual values within
# each draw, over each period. The underlying trend ignores the anomalies.

summary(underlying_trend)               # per draw, days/decade

realized_slope <- function(per) {
  i <- match(per, years)
  x <- (years[i] - mean(years[i])) / 10
  w <- (x - mean(x)) / sum((x - mean(x))^2)
  as.vector(crossprod(w, ann_draws[i, , drop = FALSE]))
}
real_hemi <- lapply(periods, realized_slope)

hemi_tab <- do.call(rbind, lapply(names(periods), function(p) {
  r <- real_hemi[[p]]
  data.frame(period = period_lab[[p]],
             est = mean(r),
             lwr = unname(quantile(r, q / 2)),
             upr = unname(quantile(r, 1 - q / 2)),
             p_later = mean(r > 0))      # probability the trend is positive
}))
hemi_tab   # days/decade

# Fitted line + band for each period, from the same draws
line_df <- do.call(rbind, lapply(names(periods), function(p) {
  i  <- match(periods[[p]], years)
  x  <- (years[i] - mean(years[i])) / 10
  ld <- sweep(outer(x, real_hemi[[p]]), 2,
              colMeans(ann_draws[i, , drop = FALSE]), "+")
  data.frame(period = period_lab[[p]], year = years[i],
             fit = rowMeans(ld),
             fit_lwr = apply(ld, 1, quantile, q / 2),
             fit_upr = apply(ld, 1, quantile, 1 - q / 2))
}))

trend_labels <- with(hemi_tab, setNames(
  sprintf("%s: %.2f days/decade (%.2f to %.2f)", period, est, lwr, upr),
  period))

# One plot per sub-period: annual values, full-period trend, sub-period trend.
# Colors are fixed (full = first color, sub-period = second) so every plot
# reads the same way.
hemi_colors <- RColorBrewer::brewer.pal(3, "Dark2")[1:2]

hemi_plot <- function(sub) {
  labs_p <- period_lab[c("full", sub)]
  ld     <- line_df[line_df$period %in% labs_p, ]
  ld$period <- factor(ld$period, levels = labs_p)
  cols   <- setNames(hemi_colors, labs_p)
  ggplot() +
    geom_ribbon(data = ld,
                aes(x = year, ymin = fit_lwr, ymax = fit_upr, fill = period),
                alpha = 0.2) +
    geom_line(data = ld, aes(x = year, y = fit, color = period),
              linetype = 2) +
    geom_linerange(data = ann_sum, aes(x = year, ymin = lwr, ymax = upr),
                   color = "gray") +
    geom_point(data = ann_sum, aes(x = year, y = est), size = 0.8) +
    scale_color_manual(values = cols, labels = trend_labels[labs_p],
                       name = "Realized trend") +
    scale_fill_manual(values = cols, labels = trend_labels[labs_p],
                      name = "Realized trend") +
    labs(y = paste("Mean", index_name, "index (DOY)"), x = NULL,
         title = paste("Land-averaged", index_name, "index,", region)) +
    theme_bw() +
    theme(legend.position = "bottom", legend.direction = "vertical")
}

hemiplots <- lapply(subs, hemi_plot)
names(hemiplots) <- subs
for (p in subs) print(hemiplots[[p]])

# Save figures ----------------------------------------------------------------#

ggsave(paste0("output/", index_name, "-trendmap-underlying.png"), map_und,
       width = 6.5, height = 6.5, units = "in", dpi = 600)
ggsave(paste0("output/", index_name, "-trendmap-underlying-sig.png"), map_und_sig,
       width = 6.5, height = 6.5, units = "in", dpi = 600)
for (p in names(periods)) {
  ggsave(paste0("output/", index_name, "-trendmap-realized-",
                period_lab[[p]], ".png"),
         maps_real_all[[p]], width = 6.5, height = 6.5, units = "in", dpi = 600)
  ggsave(paste0("output/", index_name, "-trendmap-realized-",
                period_lab[[p]], "-sig.png"),
         maps_real[[p]], width = 6.5, height = 6.5, units = "in", dpi = 600)
}
if (save_trend_diff_maps) {
  for (p in subs) {
    ggsave(paste0("output/", index_name, "-trendmap-realized-",
                  period_lab[[p]], "-minus-underlying.png"),
           maps_diff[[p]], width = 6.5, height = 6.5, units = "in", dpi = 600)
  }
}
for (p in subs) {
  ggsave(paste0("output/", index_name, "-hemi-trends-",
                period_lab[["full"]], "-vs-", period_lab[[p]], ".png"),
         hemiplots[[p]], width = 6.5, height = 5, units = "in", dpi = 600)
}

# Save estimates --------------------------------------------------------------#

write.csv(fit_est,
          file = paste0("output/", index_name, "-model-ests-",
                        period_lab[[1]], ".csv"),
          row.names = FALSE)
