# SI-x indices, Northern Hemisphere <start year>-<end year>: VISUALIZE RESULTS
# Model WITHOUT a spatially varying trend (no SVC)
#
# Reads the results list saved by hpc-R-scripts/si-3-run.R (on the HPC) and
# makes maps of realized local trends, plots of hemisphere-wide annual values
# and realized trends, and a table of model estimates. Periods (set in
# si-3-run.R):
#   full   = <start year>-<end year>
#   recent = 1991-<end year>, only when the model starts before 1991
#
# Two kinds of trend:
#   UNDERLYING trend (underlying_trend): the model's straight-line trend, b1.
#     With no spatially varying trend it is the same everywhere, so it is
#     reported as a single number (no map).
#   REALIZED local trend (tr_real, realized_by_period): the OLS slope through
#     each cell's modeled annual values over a period, INCLUDING each year's
#     anomaly field. This is the trend that actually happened over that
#     period according to the model; it varies across space and between
#     periods.
#
# Significance: a cell is significant when its SIMULTANEOUS band excludes 0
# (see summarize_trend_draws). Each period gets two maps that share a color
# scale: (1) all cells, no indication of significance; (2) the same colors
# with diagonal hatching over areas that are not significant.
#
# Levels: two separate settings, and plots and tables are labeled with them.
#   q:        simultaneous bands (map hatching), level 100 * (1 - q)%
#   ci_alpha: confidence intervals on estimates (model parameters, hemisphere-
#             wide trends and annual values), level 100 * (1 - ci_alpha)%
#
# Recent minus full: per draw, the realized recent trend minus the realized
# full-period trend at each cell, i.e. where the recent trend has differed
# from the long-term trend at that location. Always made and shown; saved to
# file only if save_trend_diff_maps = TRUE.
#
# Scale: Gaussian indices (leaf, bloom, frz, damage, gap) are modeled on the
# data scale. Binomial (frzocc, dmgevt) and Gamma (dmgsev) indices are modeled
# on a link scale (log-odds, log days); with plot_scale = "response" their
# maps and plots use the response-scale draws from si-3-run.R instead
# (percent of years, or days). The underlying trend b1 is on the link scale
# only: on the response scale there is no single straight-line trend.
#
# Note: the yearly anomaly fields are estimated with shrinkage toward 0
# (more so where stations are sparse), so realized local trends for short
# periods are pulled toward the long-term trend. A model fitted only to
# 1991-<end year> lets that period's trend vary freely; the two approaches
# answer slightly different questions.

library(dplyr)
library(tidyr)
library(sf)
library(rnaturalearth)
library(ggplot2)

# Settings --------------------------------------------------------------------#

index_name <- "dmgexp"   # leaf, bloom, frz, damage, gap, frzocc, dmgevt, dmgsev
                         # or a hurdle combination from si-4-hurdle.R: dmgexp
                         # (dmgevt x dmgsev) or frzexp (frzocc x frz)
start_yr   <- 1955     # first year in the model

# Data file the models were run with (SI-x_NH_1950_<end year>.csv); only its
# name is used, to find the end year and the results file
data_file  <- "SI-x_NH_1950_2026.csv"

results_dir <- "model-fits-results"   # where the results .rds files are
out_dir     <- "output"               # where figures and tables are saved

region <- "Northern Hemisphere"

# Error rates (0.05 gives 95%, 0.10 gives 90%)
q        <- 0.10   # simultaneous bands: which map cells are significant
ci_alpha <- 0.05   # confidence intervals: model parameters, hemisphere-wide
                   # trends and annual values

# Color scales for maps of different periods. TRUE: one scale shared by all
# periods, so colors can be compared between maps. FALSE: each period gets a
# scale fitted to its own values (more detail, but the same color means
# different trends on different maps). The two maps of the same period (all
# cells and hatched) always share a scale.
shared_color_ramp <- FALSE

# Save the recent-minus-full maps to file? (They are always made and shown on
# screen; this only controls the PNG files.)
save_trend_diff_maps <- FALSE

# For binomial and Gamma indices: "response" (percent of years, or days) or
# "link" (log-odds, or log days). Ignored for Gaussian indices.
plot_scale <- "response"

# Hatching over areas that are not significant
hatch_spacing_km <- 150      # distance between hatch lines
hatch_linewidth  <- 0.25
hatch_color      <- "grey15"

# Label, units and words for the direction of a trend, by index. leaf, bloom
# and frz are dates (DOY), so a positive trend is "later"; the others are
# numbers of days or percentages. unit_link is used for nonlinear models when
# plot_scale = "link" (and always for the underlying trend b1).
index_info <- list(
  leaf   = list(label = "first leaf index", unit = "DOY", pos = "later", neg = "earlier"),
  bloom  = list(label = "first bloom index", unit = "DOY", pos = "later", neg = "earlier"),
  frz    = list(label = "last hard freeze, given a freeze after Jan 1", unit = "DOY",
                pos = "later", neg = "earlier"),
  damage = list(label = "damage index (leaf minus freeze)", unit = "days",
                pos = "increasing", neg = "decreasing"),
  gap    = list(label = "bloom-leaf gap", unit = "days",
                pos = "lengthening", neg = "shortening"),
  frzocc = list(label = "hard freeze on or after Jan 1", unit = "% of land area",
                unit_link = "log-odds", pos = "increasing", neg = "decreasing"),
  dmgevt = list(label = "hard freeze after leaf-out", unit = "% of land area",
                unit_link = "log-odds", pos = "increasing", neg = "decreasing"),
  dmgsev = list(label = "days frost follows leaf-out, given damage", unit = "days",
                unit_link = "log days", pos = "increasing", neg = "decreasing"),
  dmgexp = list(label = "expected days frost follows leaf-out (0 if no damage)",
                unit = "days", pos = "increasing", neg = "decreasing"),
  frzexp = list(label = "last hard freeze, freeze-free years at DOY 0",
                unit = "DOY", pos = "later", neg = "earlier")
)
info <- index_info[[index_name]]
stopifnot(!is.null(info))
pos_word  <- info$pos
neg_word  <- info$neg
p_pos_col <- paste0("p_", pos_word)   # column: probability the trend is positive

# Levels implied by q and ci_alpha, for plot labels and table column names
stopifnot(q > 0, q < 1, ci_alpha > 0, ci_alpha < 1)
band_level <- format(100 * (1 - q))   # simultaneous bands, e.g., "95"
ci_level <- format(100 * (1 - ci_alpha))   # confidence intervals, e.g., "95"
ci_lab   <- paste0(ci_level, "% CI")  # e.g., "95% CI"
lwr_col  <- paste0("lwr_", ci_level)  # e.g., "lwr_95"
upr_col  <- paste0("upr_", ci_level)  # e.g., "upr_95"

# Read in results -------------------------------------------------------------#

yr_pattern <- "^SI-x_NH_1950_([0-9]{4})\\.csv$"
stopifnot(grepl(yr_pattern, basename(data_file)))
end_yr <- as.integer(sub(yr_pattern, "\\1", basename(data_file)))

run_name <- sprintf("si-%s-%d-%d-northhemis-noSVC", index_name, start_yr, end_yr)

# The fit itself is not needed here (all products are in the results file)
results <- readRDS(file.path(results_dir, paste0(run_name, "-results.rds")))
# Results from before nonlinear models were added have no `link` element:
# those are identity-link (Gaussian) models
link <- if (is.null(results$link)) "identity" else results$link
results$link <- NULL
list2env(results, envir = .GlobalEnv)
rm(results)
stopifnot(model == "noSVC",                       # no spatially varying trend
          min(years) == start_yr, max(years) == end_yr)

# Scale of the maps and plots
nonlinear <- link != "identity"
use_resp  <- nonlinear && plot_scale == "response"
stopifnot(plot_scale %in% c("response", "link"))

# Units: percentages for binomial on the response scale
unit_link  <- if (nonlinear) info$unit_link else info$unit
index_unit <- if (nonlinear && !use_resp) unit_link else info$unit
trend_unit <- paste0(if (index_unit == "% of land area") "percentage points" else index_unit,
                     "/decade")
if (index_unit == "DOY") trend_unit <- "days/decade"
und_unit   <- paste0(if (unit_link == "DOY") "days" else unit_link, "/decade")

if (use_resp) {
  # Swap in the response-scale draws so everything below uses them.
  # Binomial: probability -> percent. Averaged over the equal-area land grid,
  # the mean probability is the expected % of land area with the event.
  mult <- if (index_unit == "% of land area") 100 else 1
  ann_draws <- ann_resp * mult
  ann_sum   <- transform(ann_sum_resp, est = est * mult, lwr = lwr * mult,
                         upr = upr * mult)
  tr_real   <- lapply(tr_real_resp, function(m) m * mult)
}

# Intervals in the results file are always 95% (set in si-3-run.R and
# si-4-hurdle.R), so recompute them here at the level set by ci_alpha.
# Annual values: quantiles of the draws
ann_sum$lwr <- apply(ann_draws, 1, quantile, ci_alpha / 2)
ann_sum$upr <- apply(ann_draws, 1, quantile, 1 - ci_alpha / 2)
# Model estimates: Wald intervals, so the distance from the estimate to each
# limit scales with the normal quantile. Fixed effects are symmetric on their
# own scale; variance parameters and range are symmetric on the log scale.
z_ratio <- qnorm(1 - ci_alpha / 2) / qnorm(0.975)
rescale_ci <- function(d, log_scale) {
  f   <- if (log_scale) log else identity
  inv <- if (log_scale) exp else identity
  for (col in c("conf.low", "conf.high")) {
    d[[col]] <- inv(f(d$estimate) + (f(d[[col]]) - f(d$estimate)) * z_ratio)
  }
  names(d)[match(c("conf.low", "conf.high"), names(d))] <- c(lwr_col, upr_col)
  d
}
fit_fixed  <- rescale_ci(fit_fixed, log_scale = FALSE)
fit_ranpar <- rescale_ci(fit_ranpar, log_scale = TRUE)

cat("Index:", index_name, "| link:", link, "| maps and plots in", index_unit,
    "| trends in", trend_unit, "\n")

period_lab <- sapply(periods, function(p) paste0(min(p), "-", max(p)))

# The full period is the one named "full"; every other period is a sub-period
stopifnot("full" %in% names(periods))
subs <- setdiff(names(periods), "full")
has_recent <- "recent" %in% names(periods)

dir.create(out_dir, showWarnings = FALSE)

# Run information -------------------------------------------------------------#

session      # session info from the HPC run
data_file    # data file used on the HPC
years        # years in the model
period_lab   # periods for realized trends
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
# Binomial models have no station intercepts, so no group_name column
if (!"group_name" %in% names(fit_ranpar)) {
  fit_ranpar <- fit_ranpar %>% mutate(group_name = NA, .before = 1)
}
fit_ranpar_df <- fit_ranpar %>%
  mutate(type = "random", .before = group_name) %>%
  data.frame()
fit_est <- rbind(fit_fixed_df, fit_ranpar_df)

# Scale of each estimate. Fixed effects, sigma_O, sigma_E and the station SD
# are on the link scale: log-odds (binomial), log (Gamma) or the index's own
# units (Gaussian). range is in km. phi is the residual SD for Gaussian models
# and the shape for Gamma (CV = 1/sqrt(phi)). Hurdle results hold two models,
# labeled by the `component` column (the index each was fit to), each with its
# own link.
index_link <- c(frzocc = "logit", dmgevt = "logit", dmgsev = "log")
est_scale <- function(term, comp) {
  lk <- if (is.na(comp)) link else
    if (comp %in% names(index_link)) index_link[[comp]] else "identity"
  u  <- if (is.na(comp)) info$unit else index_info[[comp]]$unit
  base <- switch(lk, logit = "log-odds", log = "log", identity = u)
  sd_u <- if (lk == "identity") "days" else base
  if (term == "range") return("km")
  if (term == "phi") return(if (lk == "log") "Gamma shape (CV = 1/sqrt(phi))"
                            else "days (residual SD)")
  if (term == "yrc") return(paste0(sd_u, "/decade"))
  if (term == "(Intercept)") return(paste0(base, " (at mean year)"))
  sd_u   # sigma_O, sigma_E, sd__(Intercept)
}
comp <- if ("component" %in% names(fit_est)) fit_est$component else
  rep(NA_character_, nrow(fit_est))
fit_est$scale <- mapply(est_scale, fit_est$term, comp, USE.NAMES = FALSE)

# Helpers ---------------------------------------------------------------------#

# Per-cell summaries of a cells x draws matrix of trend draws
#   sig_simul: simultaneous band excludes 0. This is the significance call
#     used for all maps and tables below. Each cell's interval is
#     est +/- c_mult * sd, with c_mult chosen so that (1 - q) of draws fall
#     inside the intervals of ALL cells at once (with q = 0.05, c_mult is ~4.3
#     here vs 1.96 for a single cell). This controls the chance of any false
#     call across the ~19,000 cells, not just at one cell.
#   lfsr: local false sign rate = share of draws with the less likely sign
#   lwr_<level>, upr_<level>: the cell's own (not simultaneous) confidence
#     interval, at the level set by ci_alpha
#   sig_cell: cell's own lfsr <= q (per-cell test; kept for comparison only)
summarize_trend_draws <- function(m, q, ci_alpha) {
  est   <- rowMeans(m)
  sd    <- apply(m, 1, sd)
  p_pos <- rowMeans(m > 0)
  lfsr  <- pmin(p_pos, 1 - p_pos)
  zmax  <- apply(abs((m - est) / sd), 2, max)
  c_mult <- unname(quantile(zmax, 1 - q))
  out <- data.frame(
    est = est, sd = sd,
    lwr = apply(m, 1, quantile, ci_alpha / 2),
    upr = apply(m, 1, quantile, 1 - ci_alpha / 2),
    p_pos = p_pos, lfsr = lfsr,
    sig_cell  = lfsr <= q,
    sig_simul = (est - c_mult * sd > 0) | (est + c_mult * sd < 0),
    c_mult = c_mult
  )
  names(out)[match(c("lwr", "upr"), names(out))] <- c(lwr_col, upr_col)
  out
}

# Significance summary table for one set of cell summaries (simultaneous band)
sig_table <- function(s) {
  s %>%
    mutate(direction = if_else(est > 0, pos_word, neg_word)) %>%
    group_by(direction, sig_simul) %>%
    summarize(n_cells   = n(),
              area_prop = n() / nrow(s),
              trend_min = min(est), trend_mean = mean(est),
              trend_max = max(est),
              .groups = "drop") %>%
    data.frame()
}

# Caption for a hatched map: share of land significant and band multiplier
sig_caption <- function(s) {
  sprintf("Hatched: not significant (simultaneous %s%% band). Significant: %.0f%% of land cells; band multiplier = %.2f",
          band_level, 100 * mean(s$sig_simul), s$c_mult[1])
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
trend_map <- function(cells, fill, hatch = NULL, lim = NULL, title = NULL,
                      caption = NULL,
                      legend_name = paste0("Trend\n(", trend_unit, ")")) {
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

save_map <- function(p, name) {
  ggsave(file.path(out_dir, name), p,
         width = 6.5, height = 6.5, units = "in", dpi = 600)
}

# Underlying trend (b1, the same everywhere) ----------------------------------#
# No map: it would be one solid color.

# Hurdle combinations (dmgexp, frzexp) have no underlying trend
has_und <- !is.null(underlying_trend)
if (has_und) {
  und_tab <- data.frame(est = mean(underlying_trend),
                        lwr = unname(quantile(underlying_trend, ci_alpha / 2)),
                        upr = unname(quantile(underlying_trend, 1 - ci_alpha / 2)))
  names(und_tab) <- c("est", lwr_col, upr_col)
  und_tab[[p_pos_col]] <- mean(underlying_trend > 0)
} else {
  und_tab <- NULL
}
und_tab   # und_unit (link scale), from the draws
und_unit
fit_fixed %>% filter(term == "yrc")   # same, from the fit (estimate and CI)

# Realized local trends by period ---------------------------------------------#

real <- lapply(names(periods), function(p) {
  s <- summarize_trend_draws(tr_real[[p]], q, ci_alpha)
  bind_cols(lg[, c("x", "y")], s)
})
names(real) <- names(periods)

for (p in names(periods)) {
  cat("\n== Realized local trend,", period_lab[[p]], "==\n")
  s <- real[[p]]
  cat("Area significant (simultaneous ", band_level, "% band): ", sep = "")
  cat(round(mean(s$sig_simul), 3),
      "  band multiplier:", round(s$c_mult[1], 2), "\n")
  cat("Per-cell lfsr <= q (q = ", q, "), for comparison: ", sep = "")
  cat(round(mean(s$sig_cell), 3), "\n")
  print(sig_table(s))
}

# Color scale per period: shared across periods or fitted to each (see
# shared_color_ramp in Settings)
lim_real <- period_lims(lapply(real, function(s) s$est))

# Map 1: all cells, no indication of significance
maps_real <- lapply(names(periods), function(p) {
  trend_map(real[[p]], real[[p]]$est, lim = lim_real[[p]],
            title = paste("Realized local trend,", period_lab[[p]]))
})
names(maps_real) <- names(periods)
for (p in names(periods)) print(maps_real[[p]])   # print() needed inside a loop

# Map 2: same colors, hatching where not significant
maps_real_hatch <- lapply(names(periods), function(p) {
  trend_map(real[[p]], real[[p]]$est, hatch = !real[[p]]$sig_simul,
            lim = lim_real[[p]],
            title = paste("Realized local trend,", period_lab[[p]]),
            caption = sig_caption(real[[p]]))
})
names(maps_real_hatch) <- names(periods)
for (p in names(periods)) print(maps_real_hatch[[p]])

# Recent minus full ------------------------------------------------------------#
# Per draw: realized recent trend minus realized full-period trend at each
# cell. Positive = the recent trend is later (or less early) than the
# long-term trend at that location; for indices that are not dates, the
# recent trend is more increasing (or less decreasing).

if (has_recent) {
  diff_lab <- paste(period_lab[["recent"]], "minus", period_lab[["full"]])
  dd <- summarize_trend_draws(tr_real$recent - tr_real$full, q, ci_alpha)
  dd <- bind_cols(lg[, c("x", "y")], dd)

  cat("\n== Realized", diff_lab, "==\n")
  cat("Area where the difference is significant (simultaneous ", band_level,
      "% band): ", sep = "")
  cat(round(mean(dd$sig_simul), 3), "  band multiplier:",
      round(dd$c_mult[1], 2), "\n")
  is_date <- info$unit == "DOY"
  cmp_neg <- if (!is_date) paste0("less ", pos_word, " (or more ", neg_word, ")") else "earlier"
  cmp_pos <- if (!is_date) paste0("more ", pos_word, " (or less ", neg_word, ")") else "later"
  cat("  ...and the recent trend is", cmp_neg, "than the full-period trend:",
      round(mean(dd$sig_simul & dd$est < 0), 3), "\n")
  cat("  ...and the recent trend is", cmp_pos, "than the full-period trend:",
      round(mean(dd$sig_simul & dd$est > 0), 3), "\n")

  lim_diff <- scale_lim(dd$est)
  diff_legend <- paste0("Difference\n(", trend_unit, ")")
  map_diff <- trend_map(dd, dd$est, lim = lim_diff, legend_name = diff_legend,
                        title = paste("Realized trend,", diff_lab))
  map_diff_hatch <- trend_map(dd, dd$est, hatch = !dd$sig_simul,
                              lim = lim_diff, legend_name = diff_legend,
                              title = paste("Realized trend,", diff_lab),
                              caption = sig_caption(dd))
  print(map_diff)
  print(map_diff_hatch)
}

# Hemisphere-wide annual values and realized trends ---------------------------#
# ann_draws: years x nsim, each value the land-average of one draw's annual
# surface (includes the yearly anomaly fields).
# Realized trend: OLS slope through the land-averaged annual values within
# each draw, over each period.

realized_slope <- function(per) {
  i <- match(per, years)
  x <- (years[i] - mean(years[i])) / 10
  w <- (x - mean(x)) / sum((x - mean(x))^2)
  as.vector(crossprod(w, ann_draws[i, , drop = FALSE]))
}
real_hemi <- lapply(periods, realized_slope)

hemi_tab <- do.call(rbind, lapply(names(periods), function(p) {
  r <- real_hemi[[p]]
  d <- data.frame(trend = "realized",
                  period = period_lab[[p]],
                  est = mean(r),
                  lwr = unname(quantile(r, ci_alpha / 2)),
                  upr = unname(quantile(r, 1 - ci_alpha / 2)))
  names(d) <- c("trend", "period", "est", lwr_col, upr_col)
  d[[p_pos_col]] <- mean(r > 0)   # probability the trend is positive
  d
}))
hemi_tab$unit <- trend_unit
# The underlying trend is on the link scale; for nonlinear models on the
# response scale it is in different units (see und_unit)
if (has_und) {
  hemi_tab <- rbind(hemi_tab,
                    data.frame(trend = "underlying (b1)",
                               period = period_lab[["full"]], und_tab,
                               unit = und_unit, check.names = FALSE))
}
hemi_tab

# Fitted line + band for each period, from the same draws
line_df <- do.call(rbind, lapply(names(periods), function(p) {
  i  <- match(periods[[p]], years)
  x  <- (years[i] - mean(years[i])) / 10
  ld <- sweep(outer(x, real_hemi[[p]]), 2,
              colMeans(ann_draws[i, , drop = FALSE]), "+")
  data.frame(period = period_lab[[p]], year = years[i],
             fit = rowMeans(ld),
             fit_lwr = apply(ld, 1, quantile, ci_alpha / 2),
             fit_upr = apply(ld, 1, quantile, 1 - ci_alpha / 2))
}))

real_tab <- hemi_tab[hemi_tab$trend == "realized", ]
trend_labels <- setNames(
  sprintf("%s: %.2f %s (%s = %.2f to %.2f)", real_tab$period, real_tab$est,
          trend_unit, ci_lab, real_tab[[lwr_col]], real_tab[[upr_col]]),
  real_tab$period)

# Annual values with the realized trend for each period in `pers`. Colors are
# fixed (full = first color, sub-period = second) so every plot reads the
# same way.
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
    geom_linerange(data = ann_sum, aes(x = year, ymin = lwr, ymax = upr),
                   color = "gray") +
    geom_point(data = ann_sum, aes(x = year, y = est), size = 0.8) +
    scale_color_manual(values = cols, labels = trend_labels[labs_p],
                       name = "Realized trend") +
    scale_fill_manual(values = cols, labels = trend_labels[labs_p],
                      name = "Realized trend") +
    labs(y = paste0("Mean (", index_unit, ")"),
         x = NULL,
         title = paste0(toupper(substr(info$label, 1, 1)), substring(info$label, 2)),
         subtitle = paste("Land-averaged,", region),
         caption = paste0("Shaded bands and gray bars: ", ci_lab)) +
    theme_bw() +
    theme(legend.position = "bottom", legend.direction = "vertical")
}

# One plot per sub-period (shown with the full period), or the full period
# alone if there are no sub-periods
hemi_sets <- if (length(subs)) lapply(subs, function(s) c("full", s)) else list("full")
names(hemi_sets) <- if (length(subs)) subs else "full"
hemiplots <- lapply(hemi_sets, hemi_plot)
for (h in names(hemiplots)) print(hemiplots[[h]])

# Save figures ----------------------------------------------------------------#

for (p in names(periods)) {
  save_map(maps_real[[p]],
           paste0(index_name, "-trendmap-realized-", period_lab[[p]], ".png"))
  save_map(maps_real_hatch[[p]],
           paste0(index_name, "-trendmap-realized-", period_lab[[p]], "-hatch.png"))
}
if (has_recent && save_trend_diff_maps) {
  diff_file <- paste0(index_name, "-trendmap-realized-", period_lab[["recent"]],
                      "-minus-", period_lab[["full"]])
  save_map(map_diff, paste0(diff_file, ".png"))
  save_map(map_diff_hatch, paste0(diff_file, "-hatch.png"))
}
for (h in names(hemi_sets)) {
  ggsave(file.path(out_dir, paste0(index_name, "-hemi-trends-",
                                   paste(period_lab[hemi_sets[[h]]], collapse = "-vs-"),
                                   ".png")),
         hemiplots[[h]], width = 6.5, height = 5, units = "in", dpi = 600)
}

# Save estimates --------------------------------------------------------------#

write.csv(fit_est,
          file = file.path(out_dir, paste0(index_name, "-model-ests-",
                                           period_lab[["full"]], ".csv")),
          row.names = FALSE)
