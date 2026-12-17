# SI-x indices, Northern Hemisphere <start year>-<end year>: STEP 3, PRODUCTION RUN
#
# Usage: Rscript si-3-run.R <index> <start year> <datafile>   (after si-2-validate.R passes)
#
# Loads the saved fit and builds all products from joint parameter draws
# projected with a sparse A matrix. The model has no spatially varying trend,
# so the UNDERLYING trend is the fixed slope b1, the same in every cell; it is
# saved once per draw rather than as a cells x draws map.
#   lg               land prediction cells (x, y); rows match tr_real
#   underlying_trend nsim draws of b1 (days/decade)
#   ann_draws        years x nsim    land-averaged annual index draws
#   ann_sum          annual means and 95% intervals
#   tr_real          list of n_land x nsim matrices, one per period in
#                    `periods`: REALIZED local trend draws (days/decade), i.e.
#                    the OLS slope through each cell's modeled annual values
#                    (including the yearly anomaly fields) over that period.
#                    These vary across space.
#   realized_by_period  list of per-draw land-averaged realized trends
#   realized_trend   realized_by_period$full
# All of the above are on the model's LINK scale: DOY or days for Gaussian
# indices, log-odds for binomial (frzocc, dmgevt) and log days for Gamma
# (dmgsev), so trends are per decade on that scale.
#
# For nonlinear links, response-scale versions are also saved (NULL
# otherwise): probability for binomial, days for Gamma. Annual values are
# linkinv(linear predictor) per cell, so trends are the OLS slope through the
# response-scale annual values (probability or days per decade).
#   ann_resp, ann_sum_resp, tr_real_resp, realized_by_period_resp,
#   realized_trend_resp
# Response-scale values exclude station intercepts (a typical station).
#
# Peak memory during simulation is set by `batch`, not by cells x years x nsim.
#
# Output: output/si-<index>-<start>-<end>-northhemis-noSVC-results.rds

source("si-setup.R")   # dat, years, start_yr, end_yr, yr_mean, mesh, laea_km, file names, helpers

# Settings --------------------------------------------------------------------#

nsim  <- 1000   # consider 2000 for lfsr tails
batch <- 100    # draws held in memory at once; lower if memory is tight
# Each index gets its own seed, so draws of different indices are independent
# (with one shared seed, draw i of two indices with the same number of
# parameters is built from the same random numbers)
seed  <- 1234 + match(index, indices)

# Periods for realized trends (local and land-averaged). Each must be a run of
# years inside `years`. Adding a period does not change the draws themselves.
#   full:   the whole model period, start_yr-end_yr
#   recent: 1991-end_yr, only when the model starts before 1991
recent_start <- 1991
periods <- list(full = start_yr:end_yr)
if (start_yr < recent_start) periods$recent <- recent_start:end_yr

# Load fit --------------------------------------------------------------------#

fit1 <- readRDS(fit_file)
# Guard against a stale fit: mesh and data must match the setup script
stopifnot(fit1$spde$mesh$n == mesh$mesh$n, nrow(fit1$data) == nrow(dat))
fit_sanity <- sanity(fit1)
fit_fixed  <- tidy(fit1, effects = "fixed", conf.int = TRUE)
fit_ranpar <- tidy(fit1, effects = "ran_par", conf.int = TRUE)
stamp("Fit loaded:", fit_file)

# Land prediction grid (same function as validation) --------------------------#

lg <- make_land_grid(dat)
n_land <- nrow(lg)

# Parameters, joint precision, projection -------------------------------------#

par_hat <- fit1$tmb_obj$env$last.par.best
pn      <- names(par_hat)
Q       <- fit1$sd_report$jointPrecision

n_v   <- mesh$mesh$n
n_t   <- length(years)
yrc_t <- (years - yr_mean) / 10

ib <- which(pn == "b_j")         # (Intercept), yrc
io <- which(pn == "omega_s")     # spatial intercept field
iz <- which(pn == "zeta_s")      # spatially varying yrc field: absent here
ie <- which(pn == "epsilon_st")  # yearly anomaly fields (vertex fastest)

# Cheap structural guards (full checks are in the validation script)
stopifnot(!is.null(Q), nrow(Q) == length(par_hat),
          length(ib) == 2, length(io) == n_v, length(iz) == 0,
          length(ie) == n_v * n_t)

A    <- fmesher::fm_basis(mesh$mesh, loc = as.matrix(lg[, c("x", "y")]))
abar <- Matrix::colMeans(A)                                        # n_v
Kt   <- kronecker(Diagonal(n_t), Matrix(abar, nrow = 1, sparse = TRUE))

rm(fit1); gc()   # everything needed below has been extracted

# Joint draws, in batches ------------------------------------------------------#

stamp("Cholesky of joint precision")
L <- Cholesky(Q, super = TRUE)
rm(Q); gc()

draw_batch <- function(n) {
  z <- matrix(rnorm(length(par_hat) * n), ncol = n)
  z <- solve(L, z, system = "Lt")
  z <- solve(L, z, system = "Pt")
  par_hat + as.matrix(z)
}

underlying_trend <- rep(NA_real_, nsim)
ann_draws <- matrix(NA_real_, n_t, nsim, dimnames = list(years, NULL))

# Realized trends per period: OLS weights on decade-scaled time. Because the
# weights sum to 0, the intercept and omega fields drop out, and because
# sum(w * yrc) = 1, a cell's realized slope is
#   b1 + sum_t w_t * epsilon_t(s)  = b1 + A %*% (weighted eps)
stopifnot(all(unlist(periods) %in% years))
per_idx <- lapply(periods, function(p) match(p, years))
per_w   <- lapply(per_idx, function(i) {
  x <- yrc_t[i] - mean(yrc_t[i])
  x / sum(x^2)
})
tr_real <- lapply(periods, function(p) matrix(NA_real_, n_land, nsim))

# Response scale (nonlinear links only). The response is not linear in the
# parameters, so annual cell values are built year by year and the OLS
# weights applied as they go (no cells x years x draws array is stored).
if (nonlinear) {
  ann_resp     <- matrix(NA_real_, n_t, nsim, dimnames = list(years, NULL))
  tr_real_resp <- lapply(periods, function(p) matrix(NA_real_, n_land, nsim))
  # weight of year t in each period's OLS slope (0 if t is not in the period)
  w_full <- lapply(names(periods), function(p) {
    w <- numeric(n_t); w[per_idx[[p]]] <- per_w[[p]]; w
  })
  names(w_full) <- names(periods)
}

set.seed(seed)
for (k in seq(1, nsim, by = batch)) {
  j <- k:min(k + batch - 1, nsim)
  d <- draw_batch(length(j))

  b0 <- d[ib[1], ]
  b1 <- d[ib[2], ]

  # Underlying trend: b1, the same in every cell
  underlying_trend[j] <- b1

  # Realized local trends: b1 plus the trend in the yearly anomaly fields
  for (p in names(periods)) {
    ew <- matrix(0, n_v, length(j))
    for (m in seq_along(per_idx[[p]])) {
      t  <- per_idx[[p]][m]
      ew <- ew + per_w[[p]][m] * d[ie[(t - 1) * n_v + seq_len(n_v)], , drop = FALSE]
    }
    tr_real[[p]][, j] <- sweep(as.matrix(A %*% ew), 2, b1, "+")
  }

  # Land-averaged annual values
  om_bar  <- as.vector(abar %*% d[io, , drop = FALSE])
  eps_bar <- as.matrix(Kt %*% d[ie, , drop = FALSE])   # n_t x batch

  ann_draws[, j] <- outer(rep(1, n_t), b0 + om_bar) +
    outer(yrc_t, b1) + eps_bar

  # Response-scale annual values and realized trends
  if (nonlinear) {
    om_cell <- as.matrix(A %*% d[io, , drop = FALSE])   # n_land x batch
    acc <- lapply(periods, function(p) matrix(0, n_land, length(j)))
    for (t in seq_len(n_t)) {
      eta <- om_cell +
        as.matrix(A %*% d[ie[(t - 1) * n_v + seq_len(n_v)], , drop = FALSE])
      r_t <- linkinv(sweep(eta, 2, b0 + b1 * yrc_t[t], "+"))
      ann_resp[t, j] <- colMeans(r_t)
      for (p in names(periods)) {
        if (w_full[[p]][t] != 0) acc[[p]] <- acc[[p]] + w_full[[p]][t] * r_t
      }
    }
    for (p in names(periods)) tr_real_resp[[p]][, j] <- acc[[p]]
    rm(om_cell, acc, eta, r_t)
  }

  rm(d, ew, eps_bar); gc()
  stamp("Draws", max(j), "of", nsim, "| peak mem",
        round(mem_gb()[["peak"]], 1), "GB")
}
rm(L); gc()

# Hemisphere-wide summaries ---------------------------------------------------#

ann_sum <- data.frame(
  year = years,
  est  = rowMeans(ann_draws),
  lwr  = apply(ann_draws, 1, quantile, 0.025),
  upr  = apply(ann_draws, 1, quantile, 0.975)
)

realized_by_period <- lapply(names(periods), function(p) {
  as.vector(crossprod(per_w[[p]], ann_draws[per_idx[[p]], , drop = FALSE]))
})
names(realized_by_period) <- names(periods)
realized_trend <- realized_by_period$full   # per draw, days/decade

# Consistency check: the land average of the realized local trends must equal
# the realized trend of the land-averaged annual values (same draws)
for (p in names(periods)) {
  dev <- max(abs(colMeans(tr_real[[p]]) - realized_by_period[[p]]))
  stamp("Check realized trend,", p, "| max abs diff:", signif(dev, 3))
  stopifnot(dev < 1e-6)
}

# Response scale: same summaries and the same consistency check
ann_sum_resp <- realized_by_period_resp <- realized_trend_resp <- NULL
if (nonlinear) {
  ann_sum_resp <- data.frame(
    year = years,
    est  = rowMeans(ann_resp),
    lwr  = apply(ann_resp, 1, quantile, 0.025),
    upr  = apply(ann_resp, 1, quantile, 0.975)
  )
  realized_by_period_resp <- lapply(names(periods), function(p) {
    as.vector(crossprod(per_w[[p]], ann_resp[per_idx[[p]], , drop = FALSE]))
  })
  names(realized_by_period_resp) <- names(periods)
  realized_trend_resp <- realized_by_period_resp$full
  for (p in names(periods)) {
    dev <- max(abs(colMeans(tr_real_resp[[p]]) - realized_by_period_resp[[p]]))
    stamp("Check realized trend (response scale),", p, "| max abs diff:",
          signif(dev, 3))
    stopifnot(dev < 1e-6)
  }
} else {
  ann_resp <- tr_real_resp <- NULL
}

# Station info for maps and methods --------------------------------------------#

stations  <- dat %>% distinct(station, lat, lon, x, y)
n_by_year <- dat %>% count(year, name = "n_stations")

# Save -------------------------------------------------------------------------#

saveRDS(list(index = index,
             model = "noSVC",   # no spatially varying trend
             family = fam$family, link = fam$link,
             scale = if (nonlinear) fam$link else "identity",   # of ann_draws, tr_real, ...
             data_file = data_file,
             start_yr = start_yr, end_yr = end_yr,
             lg = lg,   # cell coords; rows match tr_real
             underlying_trend = underlying_trend,   # per draw (= b1)
             ann_draws = ann_draws,
             ann_sum = ann_sum,
             realized_trend = realized_trend,
             periods = periods,
             tr_real = tr_real,   # list by period; rows match lg
             realized_by_period = realized_by_period,
             # response scale (NULL for identity links)
             ann_resp = ann_resp,
             ann_sum_resp = ann_sum_resp,
             tr_real_resp = tr_real_resp,
             realized_by_period_resp = realized_by_period_resp,
             realized_trend_resp = realized_trend_resp,
             stations = stations,
             n_by_year = n_by_year,
             fit_sanity = fit_sanity,
             fit_fixed = fit_fixed,
             fit_ranpar = fit_ranpar,
             years = years, yr_mean = yr_mean, laea_km = laea_km,
             n_land = n_land, cellsize_km = 50, n_vertices = n_v,
             nsim = nsim, batch = batch, seed = seed,
             session = sessionInfo()),
        results_file)
stamp("Results saved:", results_file,
      sprintf("(%.0f MB)", file.size(results_file) / 1024^2))
