# SI-x indices, Northern Hemisphere 1955-2024: IS A BROKEN-STICK TREND WARRANTED?
#
# Stage 0 of the broken-stick evaluation: cheap checks that need no refit of the
# spatiotemporal model. Compares a single linear trend with a continuous
# two-segment ("hinge") trend:
#   index ~ yrc + h,   h = pmax(0, year - bp) / 10   (decades since the break)
#   slope before bp = b1, slope after bp = b1 + b2, change = b2 (days/decade)
#
# 1. Hemisphere-wide annual values from the 1955-2024 model (ann_draws): grid
#    search over bp for every posterior draw; residual structure of a line.
#    The yearly anomaly fields are shrunk toward 0 (toward the linear trend), so
#    this test is conservative.
# 2. Station data directly: GAM smooth of year, and a profile likelihood over
#    bp from lmer(index ~ yrc + h + (1 | station)), hemisphere-wide and by region.
# 3. Station coverage by year, and the 1991-2024 model, for context.
#
# Outputs go to output/broken-stick/

library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(patchwork)
library(lme4)
library(mgcv)

# Settings --------------------------------------------------------------------#

index_name <- "leaf"   # leaf, bloom, frz or damage
years      <- 1955:2024
bp_grid    <- 1965:2014   # candidate breakpoints (>= 10 years on each side)

out_dir    <- "output/broken-stick"
out_prefix <- file.path(out_dir, paste0(index_name, "-"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

hinge <- function(year, bp) pmax(0, year - bp) / 10

# Helpers for OLS fits to annual series ----------------------------------------#
# Y is a years x draws matrix; returns RSS for each column (all draws at once)

rss_cols <- function(X, Y) {
  qx <- qr(X)
  colSums(qr.resid(qx, Y)^2)
}

# Gaussian AIC from RSS, with k mean parameters (+1 for sigma)
aic_rss <- function(rss, n, k) n * log(rss / n) + 2 * (k + 1)

# Grid search over bp for every column of Y. Returns best bp, the slope change
# at the best bp, and RSS profiles (bp x draws).
hinge_grid <- function(Y, yrs, bps) {
  yrc <- (yrs - mean(yrs)) / 10
  prof <- sapply(bps, function(bp) rss_cols(cbind(1, yrc, hinge(yrs, bp)), Y))
  prof <- matrix(prof, ncol = length(bps))   # draws x bp
  best <- apply(prof, 1, which.min)
  b2 <- vapply(seq_along(best), function(i) {
    X <- cbind(1, yrc, hinge(yrs, bps[best[i]]))
    qr.coef(qr(X), Y[, i])[3]
  }, numeric(1))
  list(bp = bps[best], b2 = b2, prof = prof,
       rss_lin = rss_cols(cbind(1, yrc), Y))
}

# 1. Hemisphere-wide annual values from the 1955-2024 model -------------------#

res <- readRDS(paste0("model-fits-results/si-", index_name,
                      "-1955-2024-northhemis-results.rds"))
ann_draws <- res$ann_draws    # years x draws
ann_sum   <- res$ann_sum
n_by_year <- res$n_by_year
stopifnot(identical(as.integer(rownames(ann_draws)), years))
rm(res); gc()

n_yr <- length(years)
yrc  <- (years - mean(years)) / 10

# 1a. Posterior mean series: profile over bp, AIC vs linear
g_mean <- hinge_grid(matrix(ann_sum$est), years, bp_grid)
prof_mean <- data.frame(bp = bp_grid, rss = g_mean$prof[1, ]) %>%
  mutate(daic = aic_rss(rss, n_yr, 3 + 1) -        # +1 for the profiled bp
           aic_rss(g_mean$rss_lin, n_yr, 2))
bp_mean <- g_mean$bp
fit_lin <- lm(ann_sum$est ~ yrc)
fit_hng <- lm(ann_sum$est ~ yrc + hinge(years, bp_mean))
summary(fit_hng)$coefficients   # OLS SE of the change (conditional on bp)

hemi_summary <- data.frame(
  series      = "posterior mean of land-averaged annual values",
  best_bp     = bp_mean,
  slope_pre   = coef(fit_hng)[2],
  slope_post  = coef(fit_hng)[2] + coef(fit_hng)[3],
  change      = coef(fit_hng)[3],
  slope_lin   = coef(fit_lin)[2],
  dAIC        = min(prof_mean$daic),   # < 0 favors the hinge
  dBIC        = n_yr * log(g_mean$prof[1, which.min(g_mean$prof[1, ])] /
                             g_mean$rss_lin) + 2 * log(n_yr)
)
hemi_summary

# 1b. Every draw: posterior of the best bp and of the slope change
g_draws <- hinge_grid(ann_draws, years, bp_grid)
draws_summary <- data.frame(bp = g_draws$bp, b2 = g_draws$b2) %>%
  mutate(daic = aic_rss(apply(g_draws$prof, 1, min), n_yr, 4) -
           aic_rss(g_draws$rss_lin, n_yr, 2))
quantile(draws_summary$bp, c(0.025, 0.25, 0.5, 0.75, 0.975))
quantile(draws_summary$b2, c(0.025, 0.5, 0.975))
mean(draws_summary$daic < -2)    # share of draws where the hinge is favored

# Slope change at a FIXED bp (the posterior-mean best), across draws. Note:
# this is only the model's estimation uncertainty in the annual values; the
# draws share nearly the same year-to-year anomalies, so it is much narrower
# than the OLS standard error above (sampling variation among 70 years).
X_fix  <- cbind(1, yrc, hinge(years, bp_mean))
b_fix  <- qr.coef(qr(X_fix), ann_draws)   # 3 x draws
b2_fix <- quantile(b_fix[3, ], c(0.025, 0.5, 0.975))
b2_fix

# 1c. Residual structure around a single line (posterior mean series)
r_lin <- resid(fit_lin)
dw    <- sum(diff(r_lin)^2) / sum(r_lin^2)       # ~2 if no autocorrelation
acf1  <- acf(r_lin, plot = FALSE)$acf[2]
runs_test <- function(r) {
  s  <- sign(r[r != 0])
  n1 <- sum(s > 0); n2 <- sum(s < 0); n <- n1 + n2
  runs <- 1 + sum(diff(s) != 0)
  mu <- 2 * n1 * n2 / n + 1
  v  <- 2 * n1 * n2 * (2 * n1 * n2 - n) / (n^2 * (n - 1))
  z  <- (runs - mu) / sqrt(v)
  c(runs = runs, expected = mu, z = z, p = 2 * pnorm(-abs(z)))
}
resid_checks <- c(durbin_watson = dw, acf1 = acf1, runs_test(r_lin))
resid_checks

# 1d. Verification: a straight line + a known hinge + noise of the same size as
# the real residuals; the grid search should recover bp and the change
# (200 replicate series; also shows how well a change of this size can be
# detected with 70 years of this much year-to-year noise)
set.seed(42)
sim_bp <- 1985; sim_b2 <- -2
sim_Y  <- fitted(fit_lin) + sim_b2 * hinge(years, sim_bp) +
  matrix(rnorm(n_yr * 200, 0, sd(resid(fit_lin))), n_yr)
g_sim  <- hinge_grid(sim_Y, years, bp_grid)
sim_daic <- aic_rss(apply(g_sim$prof, 1, min), n_yr, 4) -
  aic_rss(g_sim$rss_lin, n_yr, 2)
sim_check <- c(true_bp = sim_bp, found_bp_median = median(g_sim$bp),
               true_change = sim_b2, found_change_median = median(g_sim$b2),
               power_dAIC_lt_minus2 = mean(sim_daic < -2))
sim_check
sd(resid(fit_lin))   # year-to-year noise around the line (days)

# 2. Station data directly ----------------------------------------------------#
# Same loading and filtering as hpc-R-scripts/si-setup-1955.R (no projection)

dfload <- read.csv("SI-x_NH_1950_2024_25.csv", na.strings = c("", 999, "999"))
colnames(dfload) <- str_to_lower(colnames(dfload))

dat <- dfload %>%
  mutate(station = paste0(ghcn, "-", sprintf("%07d", stat))) %>%
  rename(leaf = six_fleaf, bloom = six_fbloom, frz = lstfrz28,
         lat = latitude, lon = longitude) %>%
  select(station, lat, lon, year, leaf, bloom, frz, damage) %>%
  filter(year %in% years, !is.na(.data[[index_name]])) %>%
  mutate(y = .data[[index_name]],
         yrc = (year - mean(year)) / 10,
         station = factor(station),
         fyear = factor(year),
         region = cut(lon, c(-180, -30, 60, 180),
                      labels = c("North America", "Europe", "Asia"),
                      include.lowest = TRUE))
rm(dfload)
c(rows = nrow(dat), stations = nlevels(dat$station))

# All stations share each year's weather, so year-to-year anomalies must be
# modeled (iid year effects, the analogue of the anomaly fields); otherwise
# 240k rows are treated as independent evidence about ~70 annual values and any
# wiggle looks hugely significant.

# 2a. GAM: is the hemisphere-wide year effect close to a line, once iid year
# anomalies are allowed for?
gam1 <- bam(y ~ s(year, k = 20) + s(fyear, bs = "re") + s(station, bs = "re"),
            data = dat, method = "fREML", discrete = TRUE)
gam_edf <- summary(gam1)$s.table["s(year)", "edf"]   # ~1 means linear
gam_edf
gam_pred <- data.frame(year = years, station = dat$station[1],
                       fyear = dat$fyear[1])
pg <- predict(gam1, gam_pred, exclude = c("s(station)", "s(fyear)"),
              se.fit = TRUE)
gam_pred <- gam_pred %>%
  mutate(est = pg$fit, lwr = pg$fit - 1.96 * pg$se.fit,
         upr = pg$fit + 1.96 * pg$se.fit)

# 2b. Profile likelihood over bp with station and year random intercepts (ML)
bp_grid_st <- seq(min(bp_grid), max(bp_grid), by = 2)   # crossed REs are slower
profile_bp <- function(d, bps) {
  d <- droplevels(d)
  lin <- lmer(y ~ yrc + (1 | station) + (1 | fyear), data = d, REML = FALSE)
  ll_lin <- as.numeric(logLik(lin))
  prof <- lapply(bps, function(bp) {
    d$h <- hinge(d$year, bp)
    m <- lmer(y ~ yrc + h + (1 | station) + (1 | fyear), data = d,
              REML = FALSE)
    b <- fixef(m); se <- sqrt(diag(vcov(m)))
    data.frame(bp = bp, ll = as.numeric(logLik(m)),
               slope_pre = b[["yrc"]], change = b[["h"]], change_se = se[["h"]])
  })
  prof <- bind_rows(prof) %>%
    mutate(ll_lin = ll_lin,
           slope_lin = fixef(lin)[["yrc"]],
           daic = -2 * (ll - ll_lin) + 2 * 2)   # +1 for h, +1 for profiled bp
  prof
}

regions <- c("All", levels(dat$region))
prof_st <- lapply(regions, function(r) {
  d <- if (r == "All") dat else filter(dat, region == r)
  message("Profiling bp: ", r)
  profile_bp(d, bp_grid_st) %>% mutate(region = r)
})
prof_st <- bind_rows(prof_st) %>%
  mutate(region = factor(region, levels = regions))

# Best bp, approximate 95% CI (log-lik within 1.92 of max), and estimates
st_summary <- prof_st %>%
  group_by(region) %>%
  summarize(best_bp   = bp[which.max(ll)],
            bp_lwr    = min(bp[ll >= max(ll) - 1.92]),
            bp_upr    = max(bp[ll >= max(ll) - 1.92]),
            slope_lin = first(slope_lin),
            slope_pre = slope_pre[which.max(ll)],
            change    = change[which.max(ll)],
            change_se = change_se[which.max(ll)],
            slope_post = slope_pre + change,
            dAIC      = min(daic),     # < 0 favors the hinge
            .groups = "drop") %>%
  data.frame()
st_summary

# 3. Context: station coverage and the 1991-2024 model -------------------------#

ann91 <- readRDS(paste0("model-fits-results/si-", index_name,
                        "-1991-2024-northhemis-results.rds"))$ann_sum
gc()
fit91 <- lm(est ~ year, data = ann91)

# Figures ---------------------------------------------------------------------#

# Hemisphere-wide annual values with linear, hinge and 1991-model lines
lines_df <- bind_rows(
  data.frame(year = years, est = fitted(fit_lin), fit = "Linear, 1955-2024"),
  data.frame(year = years, est = fitted(fit_hng),
             fit = paste0("Broken stick, break ", bp_mean)),
  data.frame(year = ann91$year, est = fitted(fit91), fit = "1991-2024 model")
)
p_hemi <- ggplot(ann_sum, aes(year, est)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), fill = "grey85") +
  geom_point(size = 1, color = "grey30") +
  geom_line(data = lines_df, aes(color = fit), linewidth = 0.9) +
  labs(x = NULL, y = paste(index_name, "(day of year)"), color = NULL,
       title = "Land-averaged annual values, 1955-2024 model") +
  theme_bw() + theme(legend.position = "bottom")

p_prof_hemi <- ggplot(prof_mean, aes(bp, daic)) +
  geom_line() + geom_hline(yintercept = c(0, -10), linetype = c(1, 2),
                           color = "grey50") +
  labs(x = "Breakpoint year", y = "AIC(hinge) - AIC(linear)",
       title = "Profile over breakpoint, land-averaged series") +
  theme_bw()

p_bp_draws <- ggplot(draws_summary, aes(bp)) +
  geom_histogram(binwidth = 1, fill = "steelblue") +
  labs(x = "Best breakpoint (per draw)", y = "Draws") +
  theme_bw()

p_resid <- ggplot(data.frame(year = years, r = r_lin), aes(year, r)) +
  geom_hline(yintercept = 0, color = "grey50") +
  geom_line() + geom_point(size = 1) +
  labs(x = NULL, y = "Residual from linear fit (days)",
       title = sprintf("DW = %.2f, lag-1 r = %.2f, runs p = %.3f",
                       dw, acf1, resid_checks[["p"]])) +
  theme_bw()

p_gam <- ggplot(gam_pred, aes(year, est)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), fill = "grey85") +
  geom_line() +
  labs(x = NULL, y = paste(index_name, "(partial effect + intercept)"),
       title = sprintf("Station-level GAM, s(year) edf = %.1f", gam_edf)) +
  theme_bw()

p_prof_st <- ggplot(prof_st, aes(bp, daic, color = region)) +
  geom_line() +
  geom_hline(yintercept = c(0, -10), linetype = c(1, 2), color = "grey50") +
  labs(x = "Breakpoint year", y = "AIC(hinge) - AIC(linear)", color = NULL,
       title = "Profile over breakpoint, station-level lmer") +
  theme_bw() + theme(legend.position = "bottom")

p_cov <- ggplot(n_by_year, aes(year, n_stations)) +
  geom_col(fill = "grey60") +
  labs(x = NULL, y = "Stations with data") +
  theme_bw()

ggsave(paste0(out_prefix, "hemi-fits.png"), p_hemi / p_resid,
       width = 7, height = 7, dpi = 300)
ggsave(paste0(out_prefix, "profile-hemi.png"), p_prof_hemi / p_bp_draws,
       width = 6, height = 6, dpi = 300)
ggsave(paste0(out_prefix, "station-gam-profile.png"),
       (p_gam / p_cov) | p_prof_st, width = 11, height = 6, dpi = 300)

# Save tables -----------------------------------------------------------------#

write.csv(hemi_summary, paste0(out_prefix, "hemi-summary.csv"), row.names = FALSE)
write.csv(st_summary, paste0(out_prefix, "station-summary.csv"), row.names = FALSE)
write.csv(prof_st, paste0(out_prefix, "station-profile.csv"), row.names = FALSE)
write.csv(
  data.frame(stat = c(names(resid_checks), "gam_edf",
                      "b2_ols_se",
                      "b2_fixed_bp_lwr", "b2_fixed_bp_med", "b2_fixed_bp_upr",
                      "bp_draws_lwr", "bp_draws_med", "bp_draws_upr",
                      "share_draws_hinge_favored",
                      paste0("sim_", names(sim_check))),
             value = c(resid_checks, gam_edf,
                       summary(fit_hng)$coefficients[3, 2], b2_fix,
                       quantile(draws_summary$bp, c(0.025, 0.5, 0.975)),
                       mean(draws_summary$daic < -2), sim_check)),
  paste0(out_prefix, "diagnostics.csv"), row.names = FALSE)
