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
#   6. Monte Carlo tests (999 simulations): intensity + inhomogeneous PCF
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

set.seed(6750)
n_sim     <- 999        # Monte Carlo simulations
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

nb <- poly2nb(units_sf, queen = TRUE, snap = 50)   # snap = 50 m closes small slivers between polygons
if (any(card(nb) == 0)) warning("Some units have no neighbours: ", paste(units_sf$partido_1973[card(nb) == 0], collapse = ", "))
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

moran_vars <- c(ccd_rate = "CCDs per 100k", pj_share = "Peronist share", vict_rate = "Victims per 100k")
moran_tab <- imap_dfr(moran_vars, \(lab, v) {
  mc <- moran.mc(units_sf[[v]], lw, nsim = n_sim, zero.policy = TRUE)
  an <- moran.test(units_sf[[v]], lw, zero.policy = TRUE)
  tibble(variable = lab, moran_I = unname(mc$statistic),
         p_mc = mc$p.value, p_analytic = an$p.value)
})
print(moran_tab)
# With only 21 units, power is low: a non-significant I is weak evidence of no pattern.

# Local Moran's I (permutation inference)
lisa <- localmoran_perm(units_sf$ccd_rate, lw, nsim = n_sim, zero.policy = TRUE)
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
##### 6. Monte Carlo tests (999 simulations) #####
##################################################
# Simulate under a fitted model, conditional on the observed number of CCDs.
# Because the intensity is constant within each unit, an exact simulation is:
# counts ~ Multinomial(n, p_i), with p_i proportional to lambda_i * area_i, then points
# uniform inside each unit.

sim_units <- function(n, p) {
  k   <- as.vector(rmultinom(1, n, p))
  pts <- map2(tiles, k, \(t, ki) runifpoint(ki, win = t))
  ppp(unlist(map(pts, "x")), unlist(map(pts, "y")), window = W, check = FALSE)
}

deviance_stat <- function(O, E) 2 * sum(ifelse(O > 0, O * log(O / E), 0) - (O - E))

run_mc <- function(model, label, P = X) {
  n     <- npoints(P)
  lam_u <- predict(model, locations = U_pts)                 # fitted intensity in each unit
  p_u   <- lam_u * tile_area / sum(lam_u * tile_area)
  lam_u <- n * lam_u / sum(lam_u * tile_area)               # rescaled so it integrates to n
  lam_fun <- unit_fun(lam_u)

  sims <- replicate(n_sim, sim_units(n, p_u), simplify = FALSE)

  ## (a) First order, unit level: observed vs simulated counts
  O <- unit_counts(P)
  E <- n * p_u
  sim_counts <- sapply(sims, unit_counts)                    # 21 x n_sim
  dev_obs <- deviance_stat(O, E)
  dev_sim <- apply(sim_counts, 2, deviance_stat, E = E)
  p_dev   <- (1 + sum(dev_sim >= dev_obs)) / (n_sim + 1)

  unit_tab <- tibble(
    partido_1973 = names(tiles), observed = O, expected = E, ratio_OE = O / E,
    sim_lo = apply(sim_counts, 1, quantile, 0.025),
    sim_hi = apply(sim_counts, 1, quantile, 0.975),
    p_more = (1 + rowSums(sim_counts >= O)) / (n_sim + 1),  # more CCDs than the model expects
    p_less = (1 + rowSums(sim_counts <= O)) / (n_sim + 1)   # fewer
  )

  ## Do the model's residuals (O/E) still line up with a covariate?
  z_list <- list(pj_share = units_sf$pj_share, capital = units_sf$capital,
                 vict_rate = units_sf$vict_rate, pop_dens = units_sf$pop_dens)
  resid_tab <- imap_dfr(z_list, \(z, nm) {
    obs <- cor(O / E, z, method = "spearman")
    sim <- apply(sim_counts, 2, \(s) cor(s / E, z, method = "spearman"))
    tibble(covariate = nm, spearman_obs = obs,
           p_two_sided = (1 + sum(abs(sim) >= abs(obs), na.rm = TRUE)) / (n_sim + 1))
  })

  ## (b) First order, pixel level: kernel intensity vs simulations
  d_obs <- density(P, sigma = sigma_km, dimyx = pix, edge = TRUE)
  n_ge  <- matrix(0, nrow(d_obs$v), ncol(d_obs$v))
  d_sum <- n_ge
  for (s in sims) {
    d <- density(s, sigma = sigma_km, dimyx = pix, edge = TRUE)$v
    n_ge  <- n_ge + (d >= d_obs$v)
    d_sum <- d_sum + d
  }
  d_exp <- d_obs; d_exp$v <- d_sum / n_sim
  p_hi  <- d_obs; p_hi$v  <- (1 + n_ge) / (n_sim + 1)       # small = more CCDs here than the model expects
  p_lo  <- d_obs; p_lo$v  <- (1 + n_sim - n_ge) / (n_sim + 1)

  ## (c) Second order: inhomogeneous pair correlation function
  env <- envelope(P, pcfinhom, nsim = n_sim, simulate = sims, nrank = 25,
                  lambda = lam_fun, renormalise = FALSE,
                  correction = "translate", divisor = "d",
                  r = seq(0, r_max, by = 0.05),
                  savefuns = TRUE, verbose = FALSE)
  dclf <- dclf.test(env, rinterval = c(0.25, r_max))
  mad  <- mad.test(env,  rinterval = c(0.25, r_max))

  list(label = label, unit_tab = unit_tab, dev_obs = dev_obs, p_dev = p_dev,
       resid_tab = resid_tab, d_obs = d_obs, d_exp = d_exp, p_hi = p_hi, p_lo = p_lo,
       env = env, p_dclf = dclf$p.value, p_mad = mad$p.value)
}

plot_mc <- function(mc, tag) {
  # Observed vs simulated counts per unit
  p1 <- mc$unit_tab |>
    mutate(partido_1973 = fct_reorder(partido_1973, ratio_OE)) |>
    ggplot(aes(y = partido_1973)) +
    geom_errorbar(aes(xmin = sim_lo, xmax = sim_hi), width = 0.3, colour = "grey50", orientation = "y") +
    geom_point(aes(x = expected), shape = 3, colour = "grey30") +
    geom_point(aes(x = observed, colour = p_more < 0.025 | p_less < 0.025), size = 2) +
    scale_colour_manual("Outside 95%\nsimulation band", values = c(`FALSE` = "black", `TRUE` = "red")) +
    labs(x = "Number of CCDs", y = NULL,
         title = paste0("Observed CCDs per unit vs ", n_sim, " simulations: ", mc$label),
         subtitle = sprintf("Grey bar = 95%% of simulations, + = expected. Deviance MC p = %.3f", mc$p_dev)) +
    theme_minimal()
  save_fig(p1, paste0(tag, "_a_unit_counts"), h = 7)

  # Observed vs expected smoothed intensity
  dd <- bind_rows(
    as.data.frame(mc$d_obs) |> mutate(panel = "Observed"),
    as.data.frame(mc$d_exp) |> mutate(panel = "Expected under model (mean of simulations)"))
  p2 <- ggplot(dd) +
    geom_raster(aes(x, y, fill = value)) +
    geom_sf(data = units_km, fill = NA, colour = "white", linewidth = 0.15) +
    facet_wrap(~ panel) +
    scale_fill_viridis_c("CCDs per km2", option = "magma") +
    labs(title = paste0("Kernel intensity, sigma = ", sigma_km, " km: ", mc$label)) +
    theme_void()
  save_fig(p2, paste0(tag, "_b_intensity_obs_vs_expected"), w = 11, h = 6)

  # Where is the observed intensity outside the simulations?
  pd <- as.data.frame(mc$p_hi) |>
    left_join(as.data.frame(mc$p_lo), by = c("x", "y"), suffix = c("_hi", "_lo")) |>
    mutate(flag = case_when(value_hi < 0.025 ~ "More CCDs than expected",
                            value_lo < 0.025 ~ "Fewer CCDs than expected",
                            TRUE ~ "Within simulations"))
  p3 <- ggplot(pd) +
    geom_raster(aes(x, y, fill = flag)) +
    geom_sf(data = units_km, fill = NA, colour = "grey40", linewidth = 0.15) +
    geom_point(data = as.data.frame(X), aes(x, y), size = 0.3) +
    scale_fill_manual(NULL, values = c("More CCDs than expected" = "#b2182b",
                                       "Fewer CCDs than expected" = "#2166ac",
                                       "Within simulations" = "grey92")) +
    labs(title = paste0("Pointwise Monte Carlo test of the intensity: ", mc$label),
         subtitle = "Pixels where the observed smoothed intensity is outside the central 95% of simulations") +
    theme_void()
  save_fig(p3, paste0(tag, "_c_intensity_mc_map"))

  # Inhomogeneous PCF envelope
  p4 <- as.data.frame(mc$env) |>
    filter(r >= 0.25) |>
    ggplot(aes(r)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80") +
    geom_line(aes(y = theo), linetype = 2) +
    geom_line(aes(y = obs), colour = "red") +
    labs(x = "Distance r (km)", y = expression(g[inhom](r)),
         title = paste0("Inhomogeneous pair correlation function: ", mc$label),
         subtitle = sprintf("Grey = pointwise 95%% band from %d simulations. DCLF p = %.3f, MAD p = %.3f",
                            n_sim, mc$p_dclf, mc$p_mad)) +
    theme_minimal()
  save_fig(p4, paste0(tag, "_d_pcf_envelope"))
}

### 6.1 Null model: CCDs proportional to population density
mc_null <- run_mc(models$M0_pop_proportional, "H0: intensity proportional to population density")
plot_mc(mc_null, "10_null")
cat(sprintf("\nH0 unit-count deviance test: p = %.3f\n", mc_null$p_dev))
print(mc_null$unit_tab |> arrange(desc(ratio_OE)))
cat("\nDo departures from H0 line up with other covariates? (Monte Carlo p-values)\n")
print(mc_null$resid_tab)
cat(sprintf("Inhomogeneous PCF under H0: DCLF p = %.3f, MAD p = %.3f\n", mc_null$p_dclf, mc_null$p_mad))

### 6.2 Political model: population + Peronist share
mc_pol <- run_mc(models$M2_pop_pj, "H1: population density + Peronist share")
plot_mc(mc_pol, "11_political")
cat(sprintf("\nH1 unit-count deviance test: p = %.3f\n", mc_pol$p_dev))
cat(sprintf("Inhomogeneous PCF under H1: DCLF p = %.3f, MAD p = %.3f\n", mc_pol$p_dclf, mc_pol$p_mad))

### 6.3 Best model by AIC (if different from M0 / M2): the "something else" check
best_name <- aic_tab$model[1]
mc_best <- NULL
if (!best_name %in% c("M0_pop_proportional", "M2_pop_pj")) {
  mc_best <- run_mc(models[[best_name]], paste0("Best AIC model: ", best_name))
  plot_mc(mc_best, "12_best_aic")
  cat(sprintf("\n%s unit-count deviance test: p = %.3f\n", best_name, mc_best$p_dev))
  cat(sprintf("Inhomogeneous PCF: DCLF p = %.3f, MAD p = %.3f\n", mc_best$p_dclf, mc_best$p_mad))
}

# Note: g_inhom(r) above 1 at short distances means CCDs sit closer together than the
# fitted intensity explains. Since every model is constant within units, changing the
# first-order covariates will barely change this curve: within-unit clustering needs a
# finer covariate (e.g. census-tract population, police stations) or a cluster process.

mc_summary <- map_dfr(compact(list(mc_null, mc_pol, mc_best)), \(m)
  tibble(model = m$label, deviance = m$dev_obs, p_unit_counts = m$p_dev,
         p_pcf_dclf = m$p_dclf, p_pcf_mad = m$p_mad))
print(mc_summary)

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

##################
##### 9. Save #####
##################

write_csv(st_drop_geometry(units_sf), paste0(tab_dir, "units_analysis.csv"))
write_csv(cor_tab,      paste0(tab_dir, "unit_correlations.csv"))
write_csv(moran_tab,    paste0(tab_dir, "moran_global.csv"))
write_csv(coef_tab,     paste0(tab_dir, "ppm_coefficients.csv"))
write_csv(lrt_tab,      paste0(tab_dir, "ppm_lrt.csv"))
write_csv(aic_tab,      paste0(tab_dir, "ppm_aic.csv"))
write_csv(mc_null$unit_tab,  paste0(tab_dir, "mc_null_unit_counts.csv"))
write_csv(mc_null$resid_tab, paste0(tab_dir, "mc_null_residual_covariates.csv"))
write_csv(mc_pol$unit_tab,   paste0(tab_dir, "mc_political_unit_counts.csv"))
write_csv(mc_summary,   paste0(tab_dir, "mc_summary.csv"))
write_csv(sens_tab,     paste0(tab_dir, "sensitivity_ppm.csv"))
write_csv(glm_sens_tab, paste0(tab_dir, "sensitivity_glm.csv"))
saveRDS(list(models = models, mc_null = mc_null, mc_pol = mc_pol, mc_best = mc_best,
             thomas = fit_thomas, X = X, W = W, te = te),
        paste0(outputs, "mc_results.rds"))