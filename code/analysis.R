##### Main Analysis file #####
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
# Sections
#   0. Setup
#   1. Load data (prepared in data-cleaning.R)
#   2. (Exploratory maps and plots: see eda.R)
#   3. Global and local Moran's I (unit level)
#   4. spatstat objects (window, tessellation, covariates)
#   5. Point process models (first-order)
#   6. Monte Carlo simulations (999 sims), following the practice-midterm recipe
#   7. Cluster process for remaining second-order structure
#   8. Sensitivity checks
#   9. Save
#
# Inputs : data/processed-data/ccd_gba.gpkg, data/processed-data/units_gba_1973.gpkg
#          (run data-cleaning.R first)
# Outputs: outputs/figures/*.png, outputs/tables/*.csv, outputs/mc_results.rds
#
# Note on the design: population and votes are only known for 21 units, so every
# covariate is constant within a unit. That means the first-order models are, in
# effect, models of how many CCDs fall in each unit, and anything happening inside
# a unit (e.g. clustering along an avenue) shows up in the pair correlation function.

####################
##### 0. Setup #####
####################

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
##### 1. Load data #####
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

#####################################
##### 3. Global and local Moran's I #####
#####################################
# Variable: CCDs per 100k. Under H0 the expected count in unit i is N * pop_i / sum(pop),
# so the per-capita rate is proportional to observed / expected: Moran's I on the rate
# is Moran's I on the departures from the population-only model.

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
summary(nb)   # check: every unit should have at least one neighbour, 1 sub-graph
if (any(card(nb) == 0)) warning("Some units have no neighbours: ", paste(units_sf$partido_1973[card(nb) == 0], collapse = ", "))
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

moran_vars <- c(ccd_rate = "CCDs per 100k", pj_share = "Peronist share", vict_rate = "Victims per 100k")
moran_tab <- imap_dfr(moran_vars, \(lab, v) {
  # two-sided: tests for clustering (I > E[I]) OR dispersion (I < E[I])
  mc <- moran.mc(units_sf[[v]], lw, nsim = mc_sims, zero.policy = TRUE, alternative = "two.sided")
  an <- moran.test(units_sf[[v]], lw, zero.policy = TRUE, alternative = "two.sided")
  tibble(variable = lab, moran_I = unname(mc$statistic),
         p_mc = mc$p.value, p_analytic = an$p.value)
})
print(moran_tab)
# With only 21 units, power is low: a non-significant I is weak evidence of no pattern.

# Local Moran's I (permutation inference)
lisa <- localmoran_perm(units_sf$ccd_rate, lw, nsim = mc_sims, zero.policy = TRUE)
units_sf <- units_sf |>
  mutate(lisa_I    = lisa[, "Ii"],
         lisa_p    = lisa[, "Pr(z != E(Ii)) Sim"],
         lisa_quad = as.character(attr(lisa, "quadr")$mean),
         lisa_cat  = if_else(lisa_p < 0.05, lisa_quad, "Not significant"))

p_lisa <- ggplot(units_sf) +
  geom_sf(aes(fill = lisa_cat), colour = "white", linewidth = 0.2) +
  scale_fill_manual("LISA (p < 0.05)",
                    values = c("High-High" = "#b2182b", "Low-Low" = "#2166ac",
                               "High-Low" = "#ef8a62", "Low-High" = "#67a9cf",
                               "Not significant" = "grey85")) +
  labs(title = "Local Moran's I: CCDs per 100,000 people") +
  theme_void()
save_fig(p_lisa, "08_lisa_ccd_rate")

units_sf |> st_drop_geometry() |>
  dplyr::select(partido_1973, ccd_rate, lisa_I, lisa_p, lisa_cat) |>
  arrange(lisa_p) |> print()

########################################
##### 4. spatstat objects #####
########################################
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

# Observed kernel intensity vs a homogeneous view, for the report
dens_obs <- density(X, sigma = sigma_km, dimyx = pix, edge = TRUE)
p_dens <- as.data.frame(dens_obs) |>
  ggplot() +
  geom_raster(aes(x, y, fill = value)) +
  geom_sf(data = units_km, fill = NA, colour = "white", linewidth = 0.2) +
  geom_point(data = as.data.frame(X), aes(x, y), size = 0.4, colour = "white") +
  scale_fill_viridis_c("CCDs per km2", option = "magma") +
  labs(title = paste0("Kernel intensity of CCDs (sigma = ", sigma_km, " km)")) +
  theme_void()
save_fig(p_dens, "09_kernel_intensity_observed")

#############################################
##### 5. Point process models (first order) #####
#############################################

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

lrt <- function(small, big) {
  stat <- 2 * (as.numeric(logLik(big)) - as.numeric(logLik(small)))
  df   <- length(coef(big)) - length(coef(small))
  tibble(LR = stat, df = df, p = pchisq(stat, df, lower.tail = FALSE))
}

models <- fit_models(X)
coef_tab <- model_table(models)
print(coef_tab, n = Inf)
# How to read it:
#   log(pop): 1 = CCDs exactly proportional to population; > 1 = concentrated in denser units.
#   pj:       exp(estimate) = multiplicative change in CCD intensity per +10 points of Peronist share.
#   cap:      exp(estimate) = how many times more CCDs per person in the two capitals.

lrt_tab <- bind_rows(
  `M0 vs M1 (is the population elasticity 1?)` = lrt(models$M0_pop_proportional, models$M1_pop),
  `M1 vs M2 (add Peronist share)`              = lrt(models$M1_pop, models$M2_pop_pj),
  `M2 vs M3 (add capital dummy)`               = lrt(models$M2_pop_pj, models$M3_pop_pj_capital),
  `M1 vs M4 (add victim rate)`                 = lrt(models$M1_pop, models$M4_pop_victims),
  `M1 vs M5 (all covariates)`                  = lrt(models$M1_pop, models$M5_full),
  .id = "comparison")
print(lrt_tab)

aic_tab <- coef_tab |> distinct(model, AIC, k) |> arrange(AIC)
print(aic_tab)

# Unit-level cross-check. With piecewise-constant covariates, the ppm is a Poisson GLM
# on unit counts with offset log(area); the quasi-Poisson version shows whether the
# ppm standard errors are too small because of overdispersion.
units_df <- units_sf |>
  st_drop_geometry() |>
  mutate(n_spatial = unit_counts(X))   # counts by location (can differ slightly from the code-based n_ccd)

glm_pois  <- glm(n_spatial ~ log(pop_dens) + pj10 + offset(log(area_km2)), family = poisson,      data = units_df)
glm_quasi <- glm(n_spatial ~ log(pop_dens) + pj10 + offset(log(area_km2)), family = quasipoisson, data = units_df)
cat("\nUnit-level GLM, quasi-Poisson dispersion:", round(summary(glm_quasi)$dispersion, 2), "\n")
print(summary(glm_quasi)$coefficients)

##################################################
##### 6. Monte Carlo simulations (999 sims) #####
##################################################
# Same recipe as the practice midterm:
#   1. Intensity under the null hypothesis: CCDs appear in proportion to population density
#   2. Simulate mc_sims point patterns with the same number of CCDs as observed
#   3. Compute a test statistic for the observed CCDs and for every simulation
#   4. Plot the simulated values (geom_density) with the observed value as a dashed line
#   5. p-value = proportion of simulations at least as extreme as the observed value
#      (the observed value is counted too, just like adding the observed row to mc_df)
# Steps 2-5 are then repeated under the political model (M2) and the best-AIC model:
# "population only" is replaced by that model's fitted intensity.

cb_palette <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")
ccd_n <- npoints(X)   # number of observed CCDs; every simulation has this many points

### 6.1 Regions for the quadrat counts ----------------------------------------------
# Like pop_areas in the practice midterm: split the study area into Low / Medium / High
# population-density regions. Population is only known per unit, so each region is
# 7 of the 21 units, grouped by population density.
region_labels <- c("Low", "Medium", "High")
pop_group <- factor(dplyr::ntile(units_sf$pop_dens, 3), labels = region_labels)
pop_area_tiles <- lapply(region_labels, \(g) do.call(union.owin, unname(tiles[pop_group == g])))
names(pop_area_tiles) <- region_labels
pop_areas <- tess(tiles = pop_area_tiles, window = W, check = FALSE)
plot(pop_areas, main = "Population-density regions (7 units each)")
split(units_sf$partido_1973, pop_group)   # which units are in each region

# The 21 units themselves are a second set of regions (te, from section 4)
unit_labels <- names(tiles)

### 6.2 Helper functions --------------------------------------------------------------

# Same as in the practice midterm: count points in each region, return a named vector
compute_quadrat_counts <- function(sim_ppp, regions = pop_areas, labels = region_labels) {
  sim_counts <- quadratcount(sim_ppp, tess = regions) |> as.vector()
  names(sim_counts) <- labels
  return(sim_counts)
}

# Probability that a single CCD lands in each unit under a fitted model:
# intensity in the unit (CCDs per km2) x unit area, scaled to add up to 1.
# Under the null (M0) this is simply each unit's share of the total population.
unit_probs <- function(model) {
  lam <- predict(model, locations = U_pts)
  lam * tile_area / sum(lam * tile_area)
}

# Generate num_sims point patterns with ccd_n points each.
# This does the same thing as rpoint(n = ccd_n, f = pop_int, nsim = num_sims) in the
# practice midterm, for an intensity that is constant within each unit: first draw how
# many of the ccd_n points land in each unit, then scatter them uniformly inside it.
# (Doing it this way keeps every simulated point inside its own unit, even at a border.)
gen_sims_ppp <- function(num_sims, probs) {
  lapply(seq_len(num_sims), \(i) {
    k   <- as.vector(rmultinom(1, ccd_n, probs))                 # CCDs per unit
    pts <- map2(tiles, k, \(t, ki) runifpoint(ki, win = t))      # random spots inside each unit
    ppp(unlist(map(pts, "x")), unlist(map(pts, "y")), window = W, check = FALSE)
  })
}

# Test statistic for all 21 units at once: how far the counts are from the expected counts
# (0 = a perfect match; bigger = worse)
compute_deviance <- function(obs_counts, exp_counts) {
  2 * sum(ifelse(obs_counts > 0, obs_counts * log(obs_counts / exp_counts), 0) - (obs_counts - exp_counts))
}

# Proportion of simulations as or more extreme than the observed value (observed counted too)
prop_more_extreme <- function(sim_vals, obs_val) (sum(sim_vals >= obs_val) + 1) / (length(sim_vals) + 1)
prop_less_extreme <- function(sim_vals, obs_val) (sum(sim_vals <= obs_val) + 1) / (length(sim_vals) + 1)

# Same plot as the practice midterm: simulated values + observed value as a dashed line
plot_mc_stat <- function(sim_vals, obs_val, x_label, title, file) {
  p <- tibble(value = sim_vals) |>
    ggplot(aes(x = value)) +
    geom_density(fill = cb_palette[2], alpha = 0.5) +
    geom_vline(xintercept = obs_val, linetype = "dashed", color = cb_palette[1], linewidth = 1) +
    labs(x = x_label, y = "Density", title = title,
         subtitle = paste0("Blue = ", mc_sims, " simulations, dashed line = observed")) +
    theme_classic()
  save_fig(p, file, w = 7, h = 4.5)
  print(p)
}

### 6.3 The full Monte Carlo test for one model ----------------------------------------
mc_test_model <- function(model, label, tag) {
  cat("\n=====", label, "=====\n")

  ## Steps 1-2: intensity under the model, then mc_sims simulated patterns
  probs <- unit_probs(model)
  full_sims_list <- gen_sims_ppp(num_sims = mc_sims, probs = probs)

  ## Test A (as in the midterm): CCDs in the High-population-density region
  obs_ccd_counts <- compute_quadrat_counts(X)
  full_count_df  <- lapply(full_sims_list, compute_quadrat_counts) |>
    do.call(what = rbind) |> as_tibble()
  high_more <- prop_more_extreme(full_count_df$High, obs_ccd_counts["High"])
  high_less <- prop_less_extreme(full_count_df$High, obs_ccd_counts["High"])
  plot_mc_stat(full_count_df$High, obs_ccd_counts["High"], "CCDs in the High-density units",
               paste0("Test A: High-density region | ", label), paste0(tag, "_a_high_density"))

  ## Test B: all 21 units at once (deviance of observed vs expected counts)
  obs_unit_counts <- compute_quadrat_counts(X, regions = te, labels = unit_labels)
  sim_unit_counts <- sapply(full_sims_list, compute_quadrat_counts,
                            regions = te, labels = unit_labels)          # 21 rows x mc_sims columns
  exp_unit_counts <- ccd_n * probs
  obs_dev  <- compute_deviance(obs_unit_counts, exp_unit_counts)
  sim_devs <- apply(sim_unit_counts, 2, compute_deviance, exp_counts = exp_unit_counts)
  dev_more <- prop_more_extreme(sim_devs, obs_dev)
  plot_mc_stat(sim_devs, obs_dev, "Deviance (distance between observed and expected counts)",
               paste0("Test B: all 21 units | ", label), paste0(tag, "_b_deviance"))

  ## Test C: CCDs in the two capitals (city + La Plata)
  is_cap  <- units_sf$capital == 1
  obs_cap <- sum(obs_unit_counts[is_cap])
  sim_cap <- colSums(sim_unit_counts[is_cap, ])
  cap_more <- prop_more_extreme(sim_cap, obs_cap)
  plot_mc_stat(sim_cap, obs_cap, "CCDs in the city + La Plata",
               paste0("Test C: the two capitals | ", label), paste0(tag, "_c_capitals"))

  ## Test D: do the units with more CCDs than expected have lower Peronist share
  ## (or higher UCR share, or more victims)? Statistic = Spearman correlation between
  ## observed/expected and the covariate; two-sided, so compare absolute values.
  ## (ucr_share is missing for the 4 imputed units, so it uses 17 units)
  covariate_list <- list(pj_share = units_sf$pj_share, ucr_share = units_sf$ucr_share,
                         vict_rate = units_sf$vict_rate)
  cor_tab <- imap_dfr(covariate_list, \(z, nm) {
    obs_cor  <- cor(obs_unit_counts / exp_unit_counts, z, method = "spearman", use = "complete.obs")
    sim_cors <- apply(sim_unit_counts, 2, \(s) cor(s / exp_unit_counts, z, method = "spearman", use = "complete.obs"))
    tibble(covariate = nm, obs_cor = obs_cor, sim_mean = mean(sim_cors, na.rm = TRUE),
           prop_more_extreme = prop_more_extreme(abs(sim_cors), abs(obs_cor)))
  })

  ## Per-unit comparison: observed count vs the middle 95% of simulated counts
  unit_tab <- tibble(
    partido_1973 = unit_labels,
    observed = obs_unit_counts, expected = exp_unit_counts, ratio_OE = obs_unit_counts / exp_unit_counts,
    sim_lo = apply(sim_unit_counts, 1, quantile, 0.025),
    sim_hi = apply(sim_unit_counts, 1, quantile, 0.975),
    prop_more = (rowSums(sim_unit_counts >= obs_unit_counts) + 1) / (mc_sims + 1),   # more CCDs than expected
    prop_less = (rowSums(sim_unit_counts <= obs_unit_counts) + 1) / (mc_sims + 1)    # fewer
  )

  ## Intensity functions: observed kernel intensity vs the simulated ones, pixel by pixel
  obs_int  <- density(X, sigma = sigma_km, dimyx = pix, edge = TRUE)
  n_higher <- matrix(0, nrow(obs_int$v), ncol(obs_int$v))   # sims with intensity >= observed
  int_sum  <- n_higher
  for (sim_ppp in full_sims_list) {
    sim_int  <- density(sim_ppp, sigma = sigma_km, dimyx = pix, edge = TRUE)$v
    n_higher <- n_higher + (sim_int >= obs_int$v)
    int_sum  <- int_sum + sim_int
  }
  mean_sim_int <- obs_int; mean_sim_int$v <- int_sum / mc_sims
  int_more     <- obs_int; int_more$v     <- (n_higher + 1) / (mc_sims + 1)             # small = more CCDs than expected here
  int_less     <- obs_int; int_less$v     <- (mc_sims - n_higher + 1) / (mc_sims + 1)   # small = fewer

  ## Pair correlation function: observed vs the same simulations
  ## (lambda = the model's intensity, so the PCF measures clustering beyond it)
  unit_lambda <- ccd_n * probs / tile_area      # CCDs per km2 in each unit
  pcf_env <- envelope(X, pcfinhom, nsim = mc_sims, simulate = full_sims_list, nrank = 25,
                      lambda = unit_fun(unit_lambda), renormalise = FALSE,
                      correction = "translate", divisor = "d",
                      r = seq(0, r_max, by = 0.05), savefuns = TRUE, verbose = FALSE)
  pcf_dclf <- dclf.test(pcf_env, rinterval = c(0.25, r_max))
  pcf_mad  <- mad.test(pcf_env,  rinterval = c(0.25, r_max))

  ## Summary of all tests for this model
  test_tab <- tibble(
    model = label,
    test  = c("A: High-density region, more CCDs than expected",
              "A: High-density region, fewer CCDs than expected",
              "B: All 21 units (deviance)",
              "C: Capitals, more CCDs than expected",
              paste0("D: Correlation with ", cor_tab$covariate),
              "PCF: DCLF test", "PCF: MAD test"),
    observed = c(obs_ccd_counts["High"], obs_ccd_counts["High"], obs_dev, obs_cap,
                 cor_tab$obs_cor, NA, NA),
    sim_mean = c(mean(full_count_df$High), mean(full_count_df$High), mean(sim_devs), mean(sim_cap),
                 cor_tab$sim_mean, NA, NA),
    p_value  = c(high_more, high_less, dev_more, cap_more, cor_tab$prop_more_extreme,
                 pcf_dclf$p.value, pcf_mad$p.value)
  )
  print(test_tab)

  list(label = label, test_tab = test_tab, unit_tab = unit_tab, cor_tab = cor_tab,
       obs_int = obs_int, mean_sim_int = mean_sim_int, int_more = int_more, int_less = int_less,
       pcf_env = pcf_env, p_dclf = pcf_dclf$p.value, p_mad = pcf_mad$p.value, p_dev = dev_more)
}

### 6.4 Maps and PCF plot for one model ------------------------------------------------
plot_mc_maps <- function(mc, tag) {
  # Observed vs simulated counts per unit
  p1 <- mc$unit_tab |>
    mutate(partido_1973 = fct_reorder(partido_1973, ratio_OE)) |>
    ggplot(aes(y = partido_1973)) +
    geom_errorbar(aes(xmin = sim_lo, xmax = sim_hi), width = 0.3, colour = "grey50", orientation = "y") +
    geom_point(aes(x = expected), shape = 3, colour = "grey30") +
    geom_point(aes(x = observed, colour = prop_more < 0.025 | prop_less < 0.025), size = 2) +
    scale_colour_manual("Outside 95%\nof simulations", values = c(`FALSE` = "black", `TRUE` = "red")) +
    labs(x = "Number of CCDs", y = NULL,
         title = paste0("Observed CCDs per unit vs ", mc_sims, " simulations: ", mc$label),
         subtitle = "Grey bar = middle 95% of simulations, + = expected count") +
    theme_minimal()
  save_fig(p1, paste0(tag, "_e_unit_counts"), h = 7)

  # Observed vs mean simulated intensity
  int_df <- bind_rows(
    as.data.frame(mc$obs_int)      |> mutate(panel = "Observed"),
    as.data.frame(mc$mean_sim_int) |> mutate(panel = "Expected (mean of simulations)"))
  p2 <- ggplot(int_df) +
    geom_raster(aes(x, y, fill = value)) +
    geom_sf(data = units_km, fill = NA, colour = "white", linewidth = 0.15) +
    facet_wrap(~ panel) +
    scale_fill_viridis_c("CCDs per km2", option = "magma") +
    labs(title = paste0("Kernel intensity, sigma = ", sigma_km, " km: ", mc$label)) +
    theme_void()
  save_fig(p2, paste0(tag, "_f_intensity_obs_vs_sim"), w = 11, h = 6)

  # Where is the observed intensity outside the simulations?
  flag_df <- as.data.frame(mc$int_more) |>
    left_join(as.data.frame(mc$int_less), by = c("x", "y"), suffix = c("_more", "_less")) |>
    mutate(flag = case_when(value_more < 0.025 ~ "More CCDs than expected",
                            value_less < 0.025 ~ "Fewer CCDs than expected",
                            TRUE ~ "Within simulations"))
  p3 <- ggplot(flag_df) +
    geom_raster(aes(x, y, fill = flag)) +
    geom_sf(data = units_km, fill = NA, colour = "grey40", linewidth = 0.15) +
    geom_point(data = as.data.frame(X), aes(x, y), size = 0.3) +
    scale_fill_manual(NULL, values = c("More CCDs than expected" = "#b2182b",
                                       "Fewer CCDs than expected" = "#2166ac",
                                       "Within simulations" = "grey92")) +
    labs(title = paste0("Observed intensity vs simulations: ", mc$label),
         subtitle = "Pixels where the observed intensity is outside the middle 95% of simulations") +
    theme_void()
  save_fig(p3, paste0(tag, "_g_intensity_mc_map"))

  # Pair correlation function with the simulation envelope
  p4 <- as.data.frame(mc$pcf_env) |>
    filter(r >= 0.25) |>
    ggplot(aes(r)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80") +
    geom_hline(yintercept = 1, linetype = 2) +                      # g = 1: no clustering beyond the model
    geom_line(aes(y = mmean), linetype = 3, colour = "grey30") +    # mean of the simulations
    geom_line(aes(y = obs), colour = "red") +
    labs(x = "Distance r (km)", y = expression(g[inhom](r)),
         title = paste0("Inhomogeneous pair correlation function: ", mc$label),
         subtitle = sprintf("Red = observed, grey = middle 95%% of %d simulations, dashed = 1. DCLF p = %.3f, MAD p = %.3f",
                            mc_sims, mc$p_dclf, mc$p_mad)) +
    theme_minimal()
  save_fig(p4, paste0(tag, "_h_pcf_envelope"))
}

### 6.5 Run it: null model, political model, best-AIC model ----------------------------

# Null hypothesis: CCDs proportional to population density
mc_null <- mc_test_model(models$M0_pop_proportional, "H0: proportional to population density", "10_null")
plot_mc_maps(mc_null, "10_null")
print(mc_null$unit_tab |> arrange(desc(ratio_OE)), n = Inf)

# Political model: population density + Peronist share
mc_pol <- mc_test_model(models$M2_pop_pj, "H1: population density + Peronist share", "11_political")
plot_mc_maps(mc_pol, "11_political")

# Best model by AIC, if it isn't one of the two above (the "something else" check)
best_name <- aic_tab$model[1]
mc_best <- NULL
if (!best_name %in% c("M0_pop_proportional", "M2_pop_pj")) {
  mc_best <- mc_test_model(models[[best_name]], paste0("Best AIC: ", best_name), "12_best_aic")
  plot_mc_maps(mc_best, "12_best_aic")
}

# Note: g_inhom(r) above 1 at short distances means CCDs sit closer together than the
# model's intensity explains. Every model is constant within units, so changing the
# covariates barely changes this curve: clustering inside units needs a finer covariate
# (e.g. census-tract population, police stations) or a cluster process (section 7).

mc_summary <- bind_rows(compact(list(mc_null$test_tab, mc_pol$test_tab, mc_best$test_tab)))
print(mc_summary, n = Inf)

####################################################
##### 7. Cluster process for second-order structure #####
####################################################
# If g_inhom(r) > 1, an inhomogeneous Thomas process gives a cluster scale:
# roughly how far apart CCDs in the same "cluster" tend to be.
fit_thomas <- tryCatch(
  kppm(X ~ log(pop) + pj, clusters = "Thomas", data = covs),
  error = function(e) { message("kppm failed: ", conditionMessage(e)); NULL })
if (!is.null(fit_thomas)) {
  print(fit_thomas)
  cat("Cluster scale (sigma, km):", round(fit_thomas$modelpar["sigma"], 2),
      " | parent intensity (per km2):", signif(fit_thomas$modelpar["kappa"], 3), "\n")

  # Coefficients with standard errors that allow for clustering. ppm() assumes CCDs are
  # independent, so its intervals are too narrow if they cluster; compare pj here with M2.
  thomas_coef <- as.data.frame(coef(summary(fit_thomas))) |> rownames_to_column("term") |> as_tibble()
  print(thomas_coef)

  # Does the fitted cluster model reproduce the observed clustering?
  # Simulate from the Thomas model and compare the inhomogeneous L-function.
  # lambda = the model's first-order part, refitted to each simulated pattern
  set.seed(6750)
  thomas_env <- envelope(fit_thomas, Linhom, nsim = mc_sims, nrank = 25,
                         lambda = as.ppm(fit_thomas), correction = "translate",
                         r = seq(0, r_max, by = 0.05), savefuns = TRUE, verbose = FALSE)
  thomas_dclf <- dclf.test(thomas_env, rinterval = c(0.25, r_max))
  cat(sprintf("Thomas model goodness of fit (DCLF on L_inhom): p = %.3f\n", thomas_dclf$p.value))

  p_thomas <- as.data.frame(thomas_env) |>
    filter(r >= 0.25) |>
    ggplot(aes(r)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80") +
    geom_line(aes(y = mmean), linetype = 2) +                   # mean of the simulations
    geom_line(aes(y = obs), colour = "red") +
    labs(x = "Distance r (km)", y = expression(L[inhom](r)),
         title = "Inhomogeneous Thomas cluster model: observed vs simulated",
         subtitle = sprintf("Red = observed, grey = middle 95%% of %d simulations from the fitted model. DCLF p = %.3f",
                            mc_sims, thomas_dclf$p.value)) +
    theme_minimal()
  save_fig(p_thomas, "13_thomas_envelope")
}

################################
##### 8. Sensitivity checks #####
################################

# (a) All CCDs, including non-corroborated sites
X_all     <- make_ppp(ccd_sf)
coef_all  <- model_table(fit_models(X_all)) |> mutate(sample = "All CCDs")
# (b) Drop the duplicated coordinates (two pairs share a location)
X_unique  <- unique(X)
coef_uniq <- model_table(fit_models(X_unique)) |> mutate(sample = "Corroborated, unique locations")

sens_tab <- bind_rows(coef_tab |> mutate(sample = "Corroborated (main)"), coef_all, coef_uniq) |>
  filter(term %in% c("log(pop)", "pj", "cap", "log(vict)")) |>
  dplyr::select(sample, model, term, estimate, ci_lo, ci_hi, AIC)
print(sens_tab, n = Inf)

# (c) Unit-level quasi-Poisson: without the city (47 CCDs, one vote share) and
#     without the four units with imputed Peronist share
glm_sens <- function(d, lab) {
  g <- glm(n_spatial ~ log(pop_dens) + pj10 + offset(log(area_km2)), family = quasipoisson, data = d)
  s <- summary(g)$coefficients
  tibble(sample = lab, term = rownames(s), estimate = s[, 1], se = s[, 2], p = s[, 4],
         dispersion = summary(g)$dispersion, n_units = nrow(d))
}
glm_sens_tab <- bind_rows(
  glm_sens(units_df, "All 21 units"),
  glm_sens(filter(units_df, partido_1973 != "Ciudad de Buenos Aires"), "Without the city"),
  glm_sens(filter(units_df, partido_1973 != "La Plata"), "Without La Plata"),
  glm_sens(filter(units_df, pj_imputed == 0), "Without imputed PJ share")
)
print(glm_sens_tab, n = Inf)

# (d) UCR share as an alternative ideology measure. UCR is missing for the four
#     imputed partidos, so this uses the 17 units with full Lupu & Stokes data.
#     It is a unit-level GLM, not a ppm: a covariate that is NA inside four units
#     would make ppm silently drop the CCDs located there.
units_ucr <- filter(units_df, !is.na(ucr_share)) |> mutate(ucr10 = ucr_share * 10)
glm_ucr_tab <- bind_rows(
  `PJ only`      = glm(n_spatial ~ log(pop_dens) + pj10          + offset(log(area_km2)), family = quasipoisson, data = units_ucr) |>
                     summary() |> coef() |> as.data.frame() |> rownames_to_column("term"),
  `UCR only`     = glm(n_spatial ~ log(pop_dens) + ucr10         + offset(log(area_km2)), family = quasipoisson, data = units_ucr) |>
                     summary() |> coef() |> as.data.frame() |> rownames_to_column("term"),
  `PJ and UCR`   = glm(n_spatial ~ log(pop_dens) + pj10 + ucr10  + offset(log(area_km2)), family = quasipoisson, data = units_ucr) |>
                     summary() |> coef() |> as.data.frame() |> rownames_to_column("term"),
  # The UCR effect, like the Peronist one, depends on La Plata (16 units)
  `UCR only, without La Plata` = glm(n_spatial ~ log(pop_dens) + ucr10 + offset(log(area_km2)), family = quasipoisson,
                                     data = filter(units_ucr, partido_1973 != "La Plata")) |>
                     summary() |> coef() |> as.data.frame() |> rownames_to_column("term"),
  .id = "model") |>
  as_tibble() |>
  rename(estimate = Estimate, se = `Std. Error`, t = `t value`, p = `Pr(>|t|)`)
print(glm_ucr_tab, n = Inf)
# pj10 and ucr10 are per 10 percentage points. With only 17 units and PJ and UCR
# strongly (negatively) related, the "PJ and UCR" model will have wide intervals.

##################
##### 9. Save #####
##################

graphics.off()

write_csv(st_drop_geometry(units_sf), paste0(tab_dir, "units_analysis.csv"))
write_csv(moran_tab,    paste0(tab_dir, "moran_global.csv"))
write_csv(coef_tab,     paste0(tab_dir, "ppm_coefficients.csv"))
write_csv(lrt_tab,      paste0(tab_dir, "ppm_lrt.csv"))
write_csv(aic_tab,      paste0(tab_dir, "ppm_aic.csv"))
write_csv(mc_null$unit_tab,  paste0(tab_dir, "mc_null_unit_counts.csv"))
write_csv(mc_null$cor_tab,  paste0(tab_dir, "mc_null_covariate_correlations.csv"))
write_csv(mc_pol$unit_tab,   paste0(tab_dir, "mc_political_unit_counts.csv"))
write_csv(mc_summary,   paste0(tab_dir, "mc_summary.csv"))
write_csv(sens_tab,     paste0(tab_dir, "sensitivity_ppm.csv"))
write_csv(glm_sens_tab, paste0(tab_dir, "sensitivity_glm.csv"))
write_csv(glm_ucr_tab,  paste0(tab_dir, "sensitivity_glm_ucr.csv"))
saveRDS(list(models = models, mc_null = mc_null, mc_pol = mc_pol, mc_best = mc_best,
             thomas = fit_thomas, X = X, W = W, te = te),
        paste0(outputs, "mc_results.rds"))