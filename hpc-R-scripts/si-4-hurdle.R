# SI-x indices, Northern Hemisphere <start year>-<end year>: STEP 4, HURDLE
#
# Usage: Rscript si-4-hurdle.R <hurdle> <start year> <datafile>
#   hurdle: dmgexp or frzexp
#   (after si-2-validate.R has passed for BOTH of the hurdle's models)
#
# Combines the two parts of a hurdle (an occurrence model and a model
# conditional on occurrence) into one UNCONDITIONAL quantity per cell and year:
#
#   value = p * c + (1 - p) * floor
#
#   dmgexp  p = P(hard freeze after leaf-out)                dmgevt (binomial)
#           c = days the freeze follows leaf-out, given one  dmgsev (Gamma, log)
#           floor = 0 days
#           -> expected days a hard freeze follows leaf-out, counting years
#              with no damaging freeze as 0
#   frzexp  p = P(hard freeze on or after Jan 1)             frzocc (binomial)
#           c = last hard freeze DOY, given one              frz (Gaussian)
#           floor = DOY 0 (the last freeze was Dec 31 or earlier)
#           -> expected last hard freeze date, with freeze-free years set to
#              DOY 0: the date after which no hard freeze happens that year
#
# Why: the conditional models (dmgsev, frz) use only years in which the event
# happened, so their trends partly reflect which years qualify (as freeze-free
# years become more common, the remaining years are a shifting sample). The
# combined value is defined for every year, so its trend has no such
# selection. The floor for frzexp is a convention (state it when reporting).
#
# The two models have separate likelihoods (a delta model with no shared
# components factorizes the same way), so their posteriors are independent:
# draws from each fit are paired at random (each gets its own random stream)
# and combined cell by cell, year by year. Combining must happen per cell and
# year, BEFORE averaging or taking trends; the land averages saved by
# si-3-run.R cannot simply be combined.
#
# Grid: the occurrence model's land grid (all stations), limited to cells
# within 300 km of a station used by the conditional model (the area its own
# grid covers). Station intercepts are excluded (values for a typical
# station).
#
# Output: output/si-<hurdle>-<start>-<end>-northhemis-noSVC-results.rds, in the
# same layout as si-3-run.R results (identity scale, days or DOY), so
# visualizing-results.R can plot it with index_name <- "<hurdle>". There is no
# underlying (straight-line) trend for the combination, so underlying_trend is
# NULL. Also saved: ann_p, ann_cond (land-averaged p and c, same cells).

# Hurdle definitions ----------------------------------------------------------#

hurdles <- list(
  dmgexp = list(occ = "dmgevt", cond = "dmgsev", cond_link = "log",
                floor = 0, unit = "days"),
  frzexp = list(occ = "frzocc", cond = "frz", cond_link = "identity",
                floor = 0, unit = "DOY")
)

cl <- commandArgs(trailingOnly = TRUE)
if (length(cl) < 3 || !cl[1] %in% names(hurdles)) {
  stop("Usage: Rscript si-4-hurdle.R <hurdle> <start year> <datafile>  ",
       "(hurdle: ", paste(names(hurdles), collapse = " or "),
       "; e.g. frzexp 1955 SI-x_NH_1950_2026.csv)")
}
out_index <- cl[1]
hd <- hurdles[[out_index]]
setup_args <- c(hd$occ, cl[2], cl[3])
source("si-setup.R")   # dat (occurrence index), years, start_yr, end_yr, helpers

cond_inv <- switch(hd$cond_link, log = exp, identity = identity)

# Settings --------------------------------------------------------------------#

nsim  <- 1000
batch <- 50     # draws held in memory at once (two models); lower if needed
seed  <- 1234 + 100 + match(out_index, names(hurdles))   # differs from si-3-run.R seeds

recent_start <- 1991
periods <- list(full = start_yr:end_yr)
if (start_yr < recent_start) periods$recent <- recent_start:end_yr

run_name_out <- sprintf("si-%s-%d-%d-northhemis-noSVC", out_index, start_yr, end_yr)
results_file <- file.path("output", paste0(run_name_out, "-results.rds"))

stamp("Hurdle", out_index, "=", hd$occ, "x", hd$cond, "| floor", hd$floor, hd$unit)

# Fits and their validation ---------------------------------------------------#

parts <- c(occ = hd$occ, cond = hd$cond)
part_run <- sprintf("si-%s-%d-%d-northhemis-noSVC", parts, start_yr, end_yr)
names(part_run) <- names(parts)

for (k in names(parts)) {
  vf <- file.path("output", paste0(part_run[[k]], "-validation.txt"))
  if (!file.exists(vf) || !any(grepl("ALL CHECKS PASS: TRUE", readLines(vf)))) {
    stop("Validation has not passed for ", parts[[k]], " (", vf, ")")
  }
}

fits <- lapply(names(parts), function(k) {
  readRDS(file.path("output", paste0(part_run[[k]], "-fit.rds")))
})
names(fits) <- names(parts)
stopifnot(fits$occ$family$link == "logit",
          fits$cond$family$link == hd$cond_link)
stamp("Fits loaded:", paste(part_run, collapse = ", "))

fit_sanity <- lapply(fits, sanity)
names(fit_sanity) <- parts
fit_fixed  <- dplyr::bind_rows(lapply(names(parts), function(k) {
  dplyr::mutate(tidy(fits[[k]], effects = "fixed", conf.int = TRUE),
                component = parts[[k]], .before = 1)
}))
fit_ranpar <- dplyr::bind_rows(lapply(names(parts), function(k) {
  dplyr::mutate(tidy(fits[[k]], effects = "ran_par", conf.int = TRUE),
                component = parts[[k]], .before = 1)
}))

# Shared land grid ------------------------------------------------------------#
# make_land_grid() anchors its grid on the bounding box of the stations it is
# given, so grids built from different station sets do not line up. Use the
# occurrence model's grid (all stations) and keep its cells that are also
# within the grid buffer of a station in the conditional model, i.e. the area
# the conditional model's own grid would cover.

buffer_km <- 300   # same as make_land_grid()'s default
lg_occ  <- make_land_grid(fits$occ$data)
cond_st <- fits$cond$data[!duplicated(fits$cond$data$station), c("x", "y")]
near    <- st_is_within_distance(
  st_as_sf(lg_occ, coords = c("x", "y"), crs = laea_km),
  st_as_sf(cond_st, coords = c("x", "y"), crs = laea_km),
  dist = buffer_km)
lg <- lg_occ[lengths(near) > 0, c("x", "y")]
rownames(lg) <- NULL
n_land <- nrow(lg)
stamp("Cells:", hd$occ, "grid", nrow(lg_occ), "| within", buffer_km, "km of a",
      hd$cond, "station:", n_land)
stopifnot(n_land > 0)

# Per-model draw machinery ----------------------------------------------------#
# yrc was centered on each model's own data, so each model has its own yr_mean

n_t <- length(years)

prep_model <- function(fit) {
  par <- fit$tmb_obj$env$last.par.best
  pn  <- names(par)
  Q   <- fit$sd_report$jointPrecision
  m   <- fit$spde$mesh
  n_v <- m$n
  yrs <- as.numeric(fit$time_lu$time_from_data)
  ib <- which(pn == "b_j")
  io <- which(pn == "omega_s")
  ie <- which(pn == "epsilon_st")
  stopifnot(!is.null(Q), nrow(Q) == length(par),
            isTRUE(all.equal(yrs, as.numeric(years))),
            length(ib) == 2, length(io) == n_v, length(ie) == n_v * n_t,
            !any(pn == "zeta_s"))
  yr_mean_m <- mean(fit$data$year)
  list(par = par, ib = ib, io = io, ie = ie, n_v = n_v,
       A = fmesher::fm_basis(m, loc = as.matrix(lg[, c("x", "y")])),
       yr_mean = yr_mean_m, yrc_t = (years - yr_mean_m) / 10,
       L = Cholesky(Q, super = TRUE))
}

# Linear predictor (link scale) at the shared cells for year index t, for a
# matrix of parameter vectors d (one column per draw), given the omega part
eta_year <- function(mm, d, om, t) {
  eps <- as.matrix(mm$A %*% d[mm$ie[(t - 1) * mm$n_v + seq_len(mm$n_v)], , drop = FALSE])
  sweep(om + eps, 2, d[mm$ib[1], ] + d[mm$ib[2], ] * mm$yrc_t[t], "+")
}

draw_model <- function(mm, n) {
  z <- matrix(rnorm(length(mm$par) * n), ncol = n)
  z <- solve(mm$L, z, system = "Lt")
  z <- solve(mm$L, z, system = "Pt")
  mm$par + as.matrix(z)
}

stamp("Cholesky of joint precision, both models")
mods <- lapply(fits, prep_model)
n_vertices <- setNames(sapply(mods, function(mm) mm$n_v), parts)

# Check: manual point estimates match predict() (link scale) ------------------#

for (k in names(parts)) {
  mm <- mods[[k]]
  for (t in c(1, n_t)) {
    nd <- transform(lg, year = years[t], yrc = mm$yrc_t[t])
    nd$station <- fits[[k]]$data$station[1]   # ignored (re_form_iid = NA)
    p  <- predict(fits[[k]], newdata = nd, re_form_iid = NA)
    d1 <- matrix(mm$par, ncol = 1)
    om <- as.matrix(mm$A %*% d1[mm$io, , drop = FALSE])
    dev <- max(abs(p$est - as.vector(eta_year(mm, d1, om, t))))
    stamp("Check point estimates,", parts[[k]], years[t], "| max abs diff:",
          signif(dev, 3))
    stopifnot(dev < 1e-6)
  }
}

rm(fits); gc()

# Draws, in batches -----------------------------------------------------------#

stopifnot(all(unlist(periods) %in% years))
yrc_c   <- (years - mean(years)) / 10   # any linear time scale; only slopes used
per_idx <- lapply(periods, function(p) match(p, years))
per_w   <- lapply(per_idx, function(i) {
  x <- yrc_c[i] - mean(yrc_c[i])
  x / sum(x^2)
})
w_full <- lapply(names(periods), function(p) {
  w <- numeric(n_t); w[per_idx[[p]]] <- per_w[[p]]; w
})
names(w_full) <- names(periods)

ann_val <- ann_p <- ann_cond <- matrix(NA_real_, n_t, nsim, dimnames = list(years, NULL))
tr_real <- lapply(periods, function(p) matrix(NA_real_, n_land, nsim))

set.seed(seed)
for (k in seq(1, nsim, by = batch)) {
  j <- k:min(k + batch - 1, nsim)
  d_o  <- draw_model(mods$occ, length(j))
  d_c  <- draw_model(mods$cond, length(j))
  om_o <- as.matrix(mods$occ$A %*% d_o[mods$occ$io, , drop = FALSE])
  om_c <- as.matrix(mods$cond$A %*% d_c[mods$cond$io, , drop = FALSE])

  acc <- lapply(periods, function(p) matrix(0, n_land, length(j)))
  for (t in seq_len(n_t)) {
    p_t <- plogis(eta_year(mods$occ, d_o, om_o, t))
    c_t <- cond_inv(eta_year(mods$cond, d_c, om_c, t))
    v_t <- p_t * c_t + (1 - p_t) * hd$floor
    ann_p[t, j]    <- colMeans(p_t)
    ann_cond[t, j] <- colMeans(c_t)
    ann_val[t, j]  <- colMeans(v_t)
    for (p in names(periods)) {
      if (w_full[[p]][t] != 0) acc[[p]] <- acc[[p]] + w_full[[p]][t] * v_t
    }
  }
  for (p in names(periods)) tr_real[[p]][, j] <- acc[[p]]

  rm(d_o, d_c, om_o, om_c, acc, p_t, c_t, v_t); gc()
  stamp("Draws", max(j), "of", nsim, "| peak mem",
        round(mem_gb()[["peak"]], 1), "GB")
}
rm(mods); gc()

# Hemisphere-wide summaries ---------------------------------------------------#

ann_sum <- data.frame(
  year = years,
  est  = rowMeans(ann_val),
  lwr  = apply(ann_val, 1, quantile, 0.025),
  upr  = apply(ann_val, 1, quantile, 0.975)
)

realized_by_period <- lapply(names(periods), function(p) {
  as.vector(crossprod(per_w[[p]], ann_val[per_idx[[p]], , drop = FALSE]))
})
names(realized_by_period) <- names(periods)
realized_trend <- realized_by_period$full   # per draw, days/decade

for (p in names(periods)) {
  dev <- max(abs(colMeans(tr_real[[p]]) - realized_by_period[[p]]))
  stamp("Check realized trend,", p, "| max abs diff:", signif(dev, 3))
  stopifnot(dev < 1e-6)
}

# Save (same layout as si-3-run.R results) ------------------------------------#

stations  <- dat %>% distinct(station, lat, lon, x, y)
n_by_year <- dat %>% count(year, name = "n_stations")

saveRDS(list(index = out_index,
             model = "noSVC",
             family = paste("hurdle:", hd$occ, "x", hd$cond),
             link = "identity",
             scale = "identity",   # days or DOY
             components = parts,
             floor = hd$floor,
             data_file = data_file,
             start_yr = start_yr, end_yr = end_yr,
             lg = lg,
             underlying_trend = NULL,   # no straight-line trend for the combination
             ann_draws = ann_val,
             ann_sum = ann_sum,
             ann_p = ann_p,         # land-averaged occurrence probability
             ann_cond = ann_cond,   # land-averaged conditional value (days or DOY)
             realized_trend = realized_trend,
             periods = periods,
             tr_real = tr_real,
             realized_by_period = realized_by_period,
             stations = stations,
             n_by_year = n_by_year,
             fit_sanity = fit_sanity,
             fit_fixed = fit_fixed,
             fit_ranpar = fit_ranpar,
             years = years, yr_mean = NA, laea_km = laea_km,
             n_land = n_land, cellsize_km = 50,
             n_vertices = n_vertices,
             nsim = nsim, batch = batch, seed = seed,
             session = sessionInfo()),
        results_file)
stamp("Results saved:", results_file,
      sprintf("(%.0f MB)", file.size(results_file) / 1024^2))
