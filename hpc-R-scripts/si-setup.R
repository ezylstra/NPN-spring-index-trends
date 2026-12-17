# SI-x indices, Northern Hemisphere <start year>-<end year>: SHARED SETUP
# Model WITHOUT a spatially varying trend (no SVC)
#
# Sourced by si-1-fit.R, si-2-validate.R and si-3-run.R so all three use the
# same data, mesh, land grid and file names. Command-line arguments:
#   1. index: leaf, bloom, frz, damage, gap, frzocc, dmgevt or dmgsev
#        leaf, bloom    SI-x first leaf / first bloom (DOY), Gaussian
#        frz            last hard freeze (DOY), Gaussian; years with no freeze
#                       on or after Jan 1 are dropped, so this is freeze
#                       timing GIVEN that a freeze happens
#        damage         leaf minus frz (days), Gaussian; superseded by the
#                       dmgevt + dmgsev hurdle (drops no-freeze years)
#        gap            bloom minus leaf (days), Gaussian
#        frzocc         1 if a hard freeze happens on or after Jan 1, else 0;
#                       binomial, all station-years
#        dmgevt         1 if a hard freeze happens after leaf-out (frz > leaf),
#                       else 0 (no freeze = 0); binomial, all station-years
#        dmgsev         frz minus leaf (days) in years with frz > leaf;
#                       Gamma (log link). Severity GIVEN a damaging freeze
#   2. start year, e.g. 1955
#   3. data file, named SI-x_NH_1950_<end year>.csv
# e.g.  Rscript si-1-fit.R leaf 1955 SI-x_NH_1950_2026.csv
# The end year is taken from the data file name and must equal the last year
# in the data. The model covers <start year>-<end year>.
#
# Output files are tagged "-noSVC" so they never overwrite results from the
# model with the spatially varying trend, e.g.
#   output/si-leaf-1955-2026-northhemis-noSVC-fit.rds
#
# Creates: index, indices, fam, linkinv, nonlinear, is_binary, start_yr,
#          data_file, end_yr, years, yr_mean, dat, mesh, laea_km, run_name, fit_file, validation_file, results_file,
#          stamp(), mem_gb(), make_land_grid()

library(dplyr)
library(stringr)
library(tidyr)
library(sf)
library(sdmTMB)
library(fmesher)
library(Matrix)
library(rnaturalearth)

dir.create("output", showWarnings = FALSE)

# Helpers ---------------------------------------------------------------------#

# Timestamped progress line for the Slurm log
stamp <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")
  flush.console()
}

# Current and peak memory of this R process (GB), read from Linux
mem_gb <- function() {
  s <- readLines("/proc/self/status")
  get <- function(key) {
    v <- grep(paste0("^", key, ":"), s, value = TRUE)
    as.numeric(gsub("[^0-9]", "", v)) / 1024^2   # kB -> GB
  }
  c(current = get("VmRSS"), peak = get("VmHWM"))
}

# Index, years, file names ----------------------------------------------------#

# A script that sources this file may set setup_args (same three values) in
# place of command-line arguments (used by si-4-hurdle.R)
args <- if (exists("setup_args")) setup_args else commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript <script> <index> <start year> <datafile>  ",
       "(e.g. leaf 1955 SI-x_NH_1950_2026.csv)")
}

index   <- args[1]
indices <- c("leaf", "bloom", "frz", "damage", "gap", "frzocc", "dmgevt", "dmgsev")
if (!index %in% indices) {
  stop("Index must be one of: ", paste(indices, collapse = ", "))
}

# Family by index. For nonlinear links, model quantities (trends etc.) are on
# the link scale; si-3-run.R also builds response-scale versions with linkinv
is_binary <- index %in% c("frzocc", "dmgevt")
fam <- if (is_binary) {
  binomial(link = "logit")
} else if (index == "dmgsev") {
  Gamma(link = "log")
} else {
  gaussian(link = "identity")
}
linkinv   <- fam$linkinv
nonlinear <- fam$link != "identity"

if (!grepl("^[0-9]{4}$", args[2])) {
  stop("Start year must be a 4-digit year: ", args[2])
}
start_yr <- as.integer(args[2])

data_file <- args[3]
if (!file.exists(data_file)) stop("Data file not found: ", data_file)
yr_pattern <- "^SI-x_NH_1950_([0-9]{4})\\.csv$"
if (!grepl(yr_pattern, basename(data_file))) {
  stop("Data file name must look like SI-x_NH_1950_<end year>.csv: ", data_file)
}
end_yr <- as.integer(sub(yr_pattern, "\\1", basename(data_file)))

min_span <- 10   # fewest years a model may cover
if (end_yr - start_yr + 1 < min_span) {
  stop("Start year ", start_yr, " leaves fewer than ", min_span,
       " years before the end year (", end_yr, ")")
}
years <- start_yr:end_yr

run_name        <- sprintf("si-%s-%d-%d-northhemis-noSVC", index, min(years), max(years))
fit_file        <- file.path("output", paste0(run_name, "-fit.rds"))
validation_file <- file.path("output", paste0(run_name, "-validation.txt"))
results_file    <- file.path("output", paste0(run_name, "-results.rds"))

stamp("Setup started:", run_name, "| data:", data_file,
      "| node:", Sys.info()[["nodename"]])

# OpenBLAS check: a 2000 x 2000 cross-product takes ~0.2 s with OpenBLAS and
# ~4-5 s with R's reference BLAS. Uses fixed values so the RNG is not touched.
blas_sec <- system.time(
  crossprod(matrix(seq_len(4e6) / 4e6, 2000))
)[["elapsed"]]
stamp(sprintf("BLAS speed test: %.2f s", blas_sec))
if (blas_sec > 1.5) {
  warning("BLAS looks slow; OpenBLAS may not be active (check LD_PRELOAD). ",
          "The fit will run, but ~14x slower.", immediate. = TRUE)
}

# Load, format data -----------------------------------------------------------#

# "NA" is needed: files saved by write.csv() mark missing values that way
dfload <- read.csv(data_file, na.strings = c("", "NA", 999, "999"))
colnames(dfload) <- str_to_lower(colnames(dfload))

# The end year in the file name must match the data
if (max(dfload$year) != end_yr) {
  stop("Last year in ", data_file, " is ", max(dfload$year),
       ", but the file name says ", end_yr)
}
# The start year must be in the data
if (start_yr < min(dfload$year)) {
  stop("Start year ", start_yr, " is before the first year in ", data_file,
       " (", min(dfload$year), ")")
}

df <- dfload %>%
  mutate(station = paste0(ghcn, "-", sprintf("%07d", stat))) %>%
  rename(leaf = six_fleaf,
         leaf_norm = six_fleaf_norm,
         bloom = six_fbloom,
         bloom_norm = six_fbloom_norm,
         frz = lstfrz28,
         frz_norm = lstfrz28_norm,
         lat = latitude,
         lon = longitude,
         elev = elevation) %>%
  select(ghcn, station, lat, lon, elev, year, leaf, bloom, frz, damage,
         leaf_norm, bloom_norm, frz_norm, damage_norm) %>%
  # Derived indices (see header). A missing frz means no hard freeze on or
  # after Jan 1, so it counts as "no freeze" (frzocc) and "no damage" (dmgevt)
  mutate(gap    = bloom - leaf,
         frzocc = as.integer(!is.na(frz)),
         dmgevt = as.integer(!is.na(frz) & frz > leaf),
         dmgsev = ifelse(!is.na(frz) & frz > leaf, frz - leaf, NA_real_))

# Project site coordinates (km) -----------------------------------------------#

laea_km <- "+proj=laea +lat_0=90 +lon_0=0 +units=km"

sites_sf   <- st_as_sf(df, coords = c("lon", "lat"), crs = 4326)
sites_proj <- st_transform(sites_sf, laea_km)
df <- df %>%
  mutate(x = st_coordinates(sites_proj)[, 1],
         y = st_coordinates(sites_proj)[, 2])

# Analysis data ---------------------------------------------------------------#
# Rows with a missing index value are dropped (none for bloom, leaf, gap,
# frzocc or dmgevt; for dmgsev this keeps only years with a damaging freeze)

dat <- df %>%
  filter(year %in% years, !is.na(.data[[index]])) %>%
  mutate(yrc = (year - mean(year)) / 10) %>%   # centered, per decade
  mutate(station = factor(station)) %>%
  select(ghcn, station, lat, lon, x, y, year, yrc, contains(index)) %>%
  arrange(station, year)

yr_mean <- mean(dat$year)

# Mesh ------------------------------------------------------------------------#

inner    <- 500
cut_frac <- 0.3
loc <- as.matrix(dat[, c("x", "y")])

inla_mesh <- fm_mesh_2d_inla(
  loc      = loc,
  max.edge = c(inner, inner * 4),
  offset   = c(inner, inner * 3),
  cutoff   = inner * cut_frac
)
mesh <- make_mesh(dat, c("x", "y"), mesh = inla_mesh)

stamp("Setup done | rows:", nrow(dat),
      "| stations:", nlevels(dat$station),
      "| mesh vertices:", mesh$mesh$n,
      "| random effects (approx):", mesh$mesh$n * (1 + length(years)) +
        nlevels(dat$station))

# Land prediction grid --------------------------------------------------------#
# Cell centers on a regular grid within buffer_km of a station, kept if they
# fall on land. Used by both validation and the production run.

make_land_grid <- function(dat, buffer_km = 300, cellsize_km = 50) {
  sites  <- st_as_sf(dat[!duplicated(dat$station), c("x", "y")],
                     coords = c("x", "y"))
  domain <- st_union(st_buffer(sites, buffer_km))
  g  <- st_make_grid(domain, cellsize = cellsize_km, what = "centers")
  g  <- g[lengths(st_intersects(g, domain)) > 0]
  xy <- st_coordinates(g)
  pred_grid <- data.frame(x = xy[, 1], y = xy[, 2])

  world <- ne_countries(scale = "medium", returnclass = "sf")
  sf_use_s2(FALSE)
  north <- st_crop(world, xmin = -180, xmax = 180, ymin = 20, ymax = 90)
  north <- st_transform(north, laea_km)
  land  <- st_union(st_make_valid(north))
  sf_use_s2(TRUE)

  pg_sf <- st_as_sf(pred_grid, coords = c("x", "y"), crs = laea_km,
                    remove = FALSE)
  lg <- pred_grid[lengths(st_intersects(pg_sf, land)) > 0, c("x", "y")]
  rownames(lg) <- NULL
  stamp("Land cells:", nrow(lg))
  lg
}
