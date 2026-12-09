##### 00_setup.R: shared setup for the analysis scripts #####
#
# Research question: Did the clandestine detention centres (CCDs) simply follow where
# people lived, or do they also track 1973 political ideology (Peronist vote share)
# or something else?
#
# Hypothesis (first-order): CCD intensity is proportional to population density.
#   H0:  lambda(u) = c * popdens(u)
#   H1:  lambda(u) also depends on Peronist vote share (or other covariates).
# Second-order: after removing population, do CCDs still cluster
# (inhomogeneous pair correlation function g_inhom(r) > 1)?
#
# STUDY REGION: the same scripts run for two regions.
#   "gba"     Greater Buenos Aires, 21 units (the main analysis; the default)
#   "tucuman" Tucumán province, 11 departamentos of 1973
# Choose it with options(ccd_region = "tucuman") before sourcing a script (main.R does
# this). Tucumán outputs go to outputs/tucuman/, so the GBA results are not overwritten.
#
# This file is not run on its own: every analysis script starts with source() of it.
# It loads packages, sets paths and settings, loads the processed data and builds the
# spatstat objects (X, W, te, covs) and the functions shared by several scripts.
#
# Run order (data-cleaning.R / data-cleaning-tucuman.R first; eda.R any time after it):
#   01_initial_evidence.R   Moran's I, LISA, observed kernel intensity     (seconds)
#   02_models.R             point process models, LRTs, AIC   -> models.rds (seconds)
#   03_monte_carlo.R        999-simulation tests (needs models.rds) -> mc_results.rds (slow)
#   04_cluster_model.R      Thomas cluster process            -> thomas.rds (a few minutes)
#   05_sensitivity.R        robustness checks, incl. spatial regression (needs models.rds)
# If you change a setting here (e.g. use_corroborated_only), rerun 02-05 so the saved
# .rds files don't go out of date.
#
# Note on the design: population and votes are only known per unit, so every
# covariate except distance to Famaillá (Tucumán only) is constant within a unit. That
# means those first-order models are, in effect, models of how many CCDs fall in each
# unit, and anything happening inside a unit shows up in the pair correlation function.

### Load Libraries
library(tidyverse)
library(sf)
library(spdep)
library(spatstat)   # loads spatstat.geom, .random, .explore, .model

### Study region
region <- getOption("ccd_region", "gba")
stopifnot(region %in% c("gba", "tucuman"))
cat("Study region:", region, "\n")

dir       <- "/home/jupyter-ag2635/final_project/"
raw_data  <- paste0(dir, "data/raw-data/")
proc_data <- paste0(dir, "data/processed-data/")
outputs   <- if (region == "gba") paste0(dir, "outputs/") else paste0(dir, "outputs/", region, "/")
fig_dir   <- paste0(outputs, "figures/")
tab_dir   <- paste0(outputs, "tables/")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)   # in case eda.R hasn't been run yet
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(6750)
mc_sims   <- 999        # Monte Carlo simulations
# Distance scales. Tucumán is ~22,500 km2 (GBA ~3,800 km2) and its CCDs are spread
# along a ~100 km corridor, so the kernel bandwidth and PCF range are larger.
sigma_km  <- if (region == "gba") 2  else 4    # kernel bandwidth (km) for smoothed intensity maps
r_max     <- if (region == "gba") 10 else 30   # max distance (km) for the pair correlation function
pix       <- 256        # pixel resolution for density maps
nd_quad   <- 128        # dummy-point grid for ppm quadrature (finer = more exact integrals)
use_corroborated_only <- TRUE   # main analysis uses corroborated sites (estado == 1)

# Labels used in the tests and plots
region_name <- c(gba = "Greater Buenos Aires", tucuman = "Tucumán")[[region]]
cap_label   <- c(gba = "the city + La Plata", tucuman = "Capital (San Miguel de Tucumán)")[[region]]

save_fig <- function(p, name, w = 8, h = 6) {
  ggsave(paste0(fig_dir, name, ".png"), p, width = w, height = h, dpi = 300, bg = "white")
}

########################
##### Load data #####
########################

### Load data (prepared in data-cleaning.R / data-cleaning-tucuman.R)
data_files <- list(gba     = c(units = "units_gba_1973.gpkg", ccd = "ccd_gba.gpkg"),
                   tucuman = c(units = "units_tuc_1973.gpkg", ccd = "ccd_tuc.gpkg"))[[region]]
units_sf <- st_read(paste0(proc_data, data_files[["units"]]), quiet = TRUE)   # projected CRS, metres
ccd_sf   <- st_read(paste0(proc_data, data_files[["ccd"]]),   quiet = TRUE) |>
  mutate(corroborado = as.logical(corroborado))

units_sf <- units_sf |>
  mutate(
    n_ccd     = if (use_corroborated_only) n_ccd_corr else n_ccd_all,
    ccd_rate  = n_ccd / pop_1973 * 1e5,      # CCDs per 100,000 people
    vict_rate = vict_per_100k
  )

ccd_use <- if (use_corroborated_only) filter(ccd_sf, corroborado) else ccd_sf
cat("CCDs in the analysis:", nrow(ccd_use), " | units:", nrow(units_sf), "\n")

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

# (Points outside the units were already moved inside in the data-cleaning script.)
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

# Victims per 100k enter the models as log(vict). A unit with no recorded victims
# (Trancas, in Tucumán) would give log(0) = -Inf, so zeros are set to half the smallest
# positive rate. This changes nothing for GBA, where every unit has victims.
vict_pos <- units_sf$vict_rate
vict_pos[vict_pos <= 0] <- min(vict_pos[vict_pos > 0]) / 2

covs <- list(
  pop  = unit_fun(units_sf$pop_dens),
  pj   = unit_fun(units_sf$pj10),
  cap  = unit_fun(units_sf$capital),
  vict = unit_fun(vict_pos)
)

# Tucumán only: distance (km) to Famaillá, the tactical command post of Operativo
# Independencia (February 1975) and site of the first CCD, "La Escuelita". Unlike the
# other covariates it varies inside units. Its coefficient is per km, so
# exp(10 * coef) = change in CCD intensity per 10 km further from Famaillá.
# Caution: Famaillá was chosen from the history of the repression, but it also sits in
# the middle of the densest group of rural CCDs, so this covariate partly describes the
# pattern it is meant to explain; read it as "how concentrated around the Operativo's
# base", not as an independent test.
if (region == "tucuman") {
  fam_xy <- st_coordinates(st_transform(st_sfc(st_point(c(-65.4025, -27.0533)), crs = 4326),
                                        st_crs(units_sf))) / 1000
  covs$dfam <- function(x, y) sqrt((x - fam_xy[1, 1])^2 + (y - fam_xy[1, 2])^2)
}

# Models whose intensity is constant within each unit can be simulated unit by unit
# (03_monte_carlo.R); models with dfam need the full intensity surface.
is_unit_constant <- function(model) !("dfam" %in% names(coef(model)))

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
  m <- list(
    M0_pop_proportional = ppm(P ~ offset(log(pop)),                     data = covs, nd = nd_quad),
    M1_pop              = ppm(P ~ log(pop),                             data = covs, nd = nd_quad),
    M2_pop_pj           = ppm(P ~ log(pop) + pj,                        data = covs, nd = nd_quad),
    M3_pop_pj_capital   = ppm(P ~ log(pop) + pj + cap,                  data = covs, nd = nd_quad),
    M4_pop_victims      = ppm(P ~ log(pop) + log(vict),                 data = covs, nd = nd_quad),
    M5_full             = ppm(P ~ log(pop) + pj + cap + log(vict),      data = covs, nd = nd_quad)
  )
  if (region == "tucuman") {
    # "Something else" for Tucumán: closeness to the Operativo Independencia base
    m$M6_pop_famailla    <- ppm(P ~ log(pop) + dfam,      data = covs, nd = nd_quad)
    m$M7_pop_pj_famailla <- ppm(P ~ log(pop) + pj + dfam, data = covs, nd = nd_quad)
  }
  m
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
