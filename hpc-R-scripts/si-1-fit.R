# SI-x indices, Northern Hemisphere <start year>-<end year>: STEP 1, FIT
#
# Usage: Rscript si-1-fit.R <index> <start year> <datafile>
#   index: leaf, bloom, frz, damage, gap, frzocc, dmgevt or dmgsev
#   start year: first year in the model, e.g. 1955
#   datafile: SI-x_NH_1950_<end year>.csv
# Output: output/si-<index>-<start>-<end>-northhemis-noSVC-fit.rds
#
# Model: fixed linear trend, station intercepts, a spatial field and iid
# yearly anomaly fields. Family by index (see si-setup.R): Gaussian, binomial
# (frzocc, dmgevt) or Gamma with log link (dmgsev). Binary indices have NO
# station intercepts: at stations where the outcome is always 1 (88% of
# stations for frzocc) a station intercept on the logit scale is barely
# identified, and the spatial field already captures station differences. There is NO spatially varying trend
# (spatial_varying = ~ 0 + yrc), so the underlying trend is the same
# everywhere (the fixed slope); spatial variation in trends comes only from
# the realized trends (yearly anomaly fields).
#
# Exits with an error if the Hessian is not positive definite or any
# standard error is NA, so the dependent validation job will not start.
#
# To watch optimizer progress in the log (e.g. if a fit seems stuck), add
# silent = FALSE to sdmTMB(); each "outer mgc" line is one evaluation.

source("si-setup.R")

form <- if (is_binary) {
  as.formula(paste(index, "~ yrc"))
} else {
  as.formula(paste(index, "~ yrc + (1 | station)"))
}

stamp("Fitting started (no SVC):", deparse(form), "| family:",
      fam$family, "/", fam$link)
t_fit <- system.time(
  fit1 <- sdmTMB(
    form,
    data = dat,
    mesh = mesh,
    time = "year",
    spatial = "on",
    spatiotemporal = "iid",
    family = fam
  )
)
stamp(sprintf("Fitting done in %.1f hours | peak mem %.1f GB",
              t_fit[["elapsed"]] / 3600, mem_gb()[["peak"]]))

# Save immediately, before anything else can fail
saveRDS(fit1, fit_file)
stamp("Fit saved:", fit_file)

s <- sanity(fit1)
print(s)
print(fit1)

# Stop the chain here if the fit can't support joint draws
if (!isTRUE(s$hessian_ok) || !isTRUE(s$se_na_ok)) {
  stamp("Hessian not positive definite or NA standard errors: stopping")
  quit(save = "no", status = 1)
}
stamp("Done")
