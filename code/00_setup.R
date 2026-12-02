##### 00_setup.R: shared setup for the analysis scripts #####
#
# Research question: Did the clandestine detention centres (CCDs) in Greater Buenos
# Aires simply follow where people lived, or do they also track 1973 political
# ideology (Peronist vote share) or something else?
#
# Hypothesis (first-order): CCD intensity is proportional to population density.
#   H0:  lambda(u) = c * popdens(u)
#   H1:  lambda(u) also depends on Peronist vote share (or other covariates).
# Second-order: after removing population, do CCDs still cluster
# (inhomogeneous pair correlation function g_inhom(r) > 1)?
#
# This file is not run on its own: every analysis script starts with source() of it.
# It loads packages, sets paths and settings, loads the processed data and builds the
# spatstat objects (X, W, te, covs) and the functions shared by several scripts.
#
# Run order (data-cleaning.R first; eda.R any time after it):
#   01_initial_evidence.R   Moran's I, LISA, observed kernel intensity     (seconds)
#   02_models.R             point process models, LRTs, AIC   -> models.rds (seconds)
#   03_monte_carlo.R        999-simulation tests (needs models.rds) -> mc_results.rds (slow)
#   04_cluster_model.R      Thomas cluster process            -> thomas.rds (a few minutes)
#   05_sensitivity.R        robustness checks, incl. spatial regression (needs models.rds)
# If you change a setting here (e.g. use_corroborated_only), rerun 02-05 so the saved
# .rds files don't go out of date.
#
# Note on the design: population and votes are only known for 21 units, so every
# covariate is constant within a unit. That means the first-order models are, in
# effect, models of how many CCDs fall in each unit, and anything happening inside
# a unit (e.g. clustering along an avenue) shows up in the pair correlation function.

### Load Libraries
library(tidyverse)
library(sf)
library(spdep)
library(spatstat)   # loads spatstat.geom, .random, .explore, .model

dir       <- "/home/jupyter-ag2635/final_project/"
raw_data  <- paste0(dir, "data/raw-data/")
proc_data <- paste0(dir, "data/processed-data/")
outputs   <- paste0(dir, "outputs/")
fig_dir   <- paste0(outputs, "figures/")
tab_dir   <- paste0(outputs, "tables/")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)   # in case eda.R hasn't been run yet
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(6750)
mc_sims   <- 999        # Monte Carlo simulations
sigma_km  <- 2          # kernel bandwidth (km) for smoothed intensity maps
r_max     <- 10         # max distance (km) for the pair correlation function
pix       <- 256        # pixel resolution for density maps
nd_quad   <- 128        # dummy-point grid for ppm quadrature (finer = more exact integrals)
use_corroborated_only <- TRUE   # main analysis uses corroborated sites (estado == 1)

save_fig <- function(p, name, w = 8, h = 6) {
  ggsave(paste0(fig_dir, name, ".png"), p, width = w, height = h, dpi = 300, bg = "white")
}

########################
##### Load data #####
########################

### Load data (prepared in data-cleaning.R; maps and plots are in eda.R)
units_sf <- st_read(paste0(proc_data, "units_gba_1973.gpkg"), quiet = TRUE)   # EPSG:5347, metres
ccd_sf   <- st_read(paste0(proc_data, "ccd_gba.gpkg"),        quiet = TRUE) |>
  mutate(corroborado = as.logical(corroborado))

units_sf <- units_sf |>
  mutate(
    n_ccd     = if (use_corroborated_only) n_ccd_corr else n_ccd_all,
    ccd_rate  = n_ccd / pop_1973 * 1e5,      # CCDs per 100,000 people
    vict_rate = vict_per_100k
  )

ccd_use <- if (use_corroborated_only) filter(ccd_sf, corroborado) else ccd_sf
cat("CCDs in the analysis:", nrow(ccd_use), "\n")

##############################################
##### Neighbours (used in 01 and 05) #####
##############################################
# Neighbours = units whose polygons touch (queen contiguity), computed with sf.
# poly2nb() was not used: it matches polygon vertices within a snap distance, and missed
# La Plata, whose border vertices don't line up with Berazategui's / Florencio Varela's
# even though the polygons touch (st_distance = 0).
touch <- st_intersects(units_sf)
nb <- lapply(seq_along(touch), \(i) {
  j <- setdiff(touch[[i]], i)
  if (length(j) == 0) 0L else as.integer(j)            # 0L is spdep's code for "no neighbours"
})
class(nb) <- "nb"
attr(nb, "region.id") <- units_sf$partido_1973
attr(nb, "type") <- "queen"
attr(nb, "sym") <- TRUE
if (any(card(nb) == 0)) warning("Some units have no neighbours: ", paste(units_sf$partido_1973[card(nb) == 0], collapse = ", "))
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)    # row-standardised spatial weights


##############################
##### spatstat objects #####
##############################
# Work in kilometres so intensities read as CCDs per km2.

to_km <- function(x) {
  g <- st_set_crs(st_geometry(x), NA)
  st_geometry(x) <- g / 1000
  x
}

# (Coastal points were already moved inside the units in data-cleaning.R.)
units_km <- to_km(units_sf)

W     <- as.owin(st_union(st_geometry(units_km)))
unitname(W) <- c("km", "km")
tiles <- lapply(seq_len(nrow(units_km)), \(i) as.owin(st_geometry(units_km)[i]))
names(tiles) <- units_km$partido_1973
te    <- tess(tiles = tiles, window = W, check = FALSE)
tile_area <- sapply(tiles, area.owin)     # km2

make_ppp <- function(pts_sf) {
  xy <- st_coordinates(to_km(pts_sf))
  ppp(xy[, 1], xy[, 2], window = W, unitname = c("km", "km"))
}
X <- make_ppp(ccd_use)
cat("Points in ppp:", npoints(X), " | duplicated locations:", sum(duplicated(X)), "\n")

# A piecewise-constant covariate as a function(x, y): value of the unit containing (x, y).
# Functions avoid pixel edge effects (a point near a border always gets its own unit's value).
unit_fun <- function(values) {
  force(values)
  function(x, y) values[as.integer(tileindex(x, y, te))]
}
covs <- list(
  pop  = unit_fun(units_sf$pop_dens),
  pj   = unit_fun(units_sf$pj10),
  cap  = unit_fun(units_sf$capital),
  vict = unit_fun(units_sf$vict_rate)
)

# One interior point per unit, used to read fitted intensities per unit
up  <- st_coordinates(st_point_on_surface(st_geometry(units_km)))
U_pts <- ppp(up[, 1], up[, 2], window = W)
stopifnot(all(as.integer(tileindex(U_pts$x, U_pts$y, te)) == seq_along(tiles)))

unit_counts <- function(P) as.vector(quadratcount(P, tess = te))

# CCD counts per unit by location (used in 02 and 05)
units_df <- units_sf |>
  st_drop_geometry() |>
  mutate(n_spatial = unit_counts(X))   # counts by location (can differ slightly from the code-based n_ccd)

#################################################
##### Model functions (used in 02 and 05) #####
#################################################
fit_models <- function(P) {
  list(
    M0_pop_proportional = ppm(P ~ offset(log(pop)),                     data = covs, nd = nd_quad),
    M1_pop              = ppm(P ~ log(pop),                             data = covs, nd = nd_quad),
    M2_pop_pj           = ppm(P ~ log(pop) + pj,                        data = covs, nd = nd_quad),
    M3_pop_pj_capital   = ppm(P ~ log(pop) + pj + cap,                  data = covs, nd = nd_quad),
    M4_pop_victims      = ppm(P ~ log(pop) + log(vict),                 data = covs, nd = nd_quad),
    M5_full             = ppm(P ~ log(pop) + pj + cap + log(vict),      data = covs, nd = nd_quad)
  )
}

model_table <- function(models) {
  imap_dfr(models, \(m, nm) {
    s <- as.data.frame(coef(summary(m)))
    tibble(model = nm, term = rownames(s),
           estimate = s$Estimate, se = s$S.E., ci_lo = s$CI95.lo, ci_hi = s$CI95.hi,
           exp_est = exp(s$Estimate),
           AIC = AIC(m), logLik = as.numeric(logLik(m)), k = length(coef(m)))
  })
}

