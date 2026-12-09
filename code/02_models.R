##### 02_models.R: point process models (first order) #####
#
# Fits the inhomogeneous Poisson models (M0-M5, plus M6-M7 for Tucumán),
# likelihood-ratio tests, AIC, and the unit-level quasi-Poisson cross-check.
# Outputs: outputs/models.rds (used by 03 and 05),
#          tables/ppm_coefficients.csv, ppm_lrt.csv, ppm_aic.csv
# (outputs/ = outputs/tucuman/ when options(ccd_region = "tucuman"))

source("/home/jupyter-ag2635/final_project/code/00_setup.R")
set.seed(6750)

#############################################
##### Point process models (first order) #####
#############################################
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
#   cap:      exp(estimate) = how many times more CCDs per person in the capital unit(s).
#   dfam:     (Tucumán) exp(10 * estimate) = change in intensity per 10 km further from Famaillá.

lrt_tab <- bind_rows(
  `M0 vs M1 (is the population elasticity 1?)` = lrt(models$M0_pop_proportional, models$M1_pop),
  `M1 vs M2 (add Peronist share)`              = lrt(models$M1_pop, models$M2_pop_pj),
  `M2 vs M3 (add capital dummy)`               = lrt(models$M2_pop_pj, models$M3_pop_pj_capital),
  `M1 vs M4 (add victim rate)`                 = lrt(models$M1_pop, models$M4_pop_victims),
  `M1 vs M5 (all covariates)`                  = lrt(models$M1_pop, models$M5_full),
  .id = "comparison")
if (region == "tucuman") {
  lrt_tab <- bind_rows(lrt_tab, bind_rows(
    `M1 vs M6 (add distance to Famailla)`               = lrt(models$M1_pop, models$M6_pop_famailla),
    `M2 vs M7 (add distance to Famailla, given PJ)`     = lrt(models$M2_pop_pj, models$M7_pop_pj_famailla),
    `M6 vs M7 (add Peronist share, given Famailla)`     = lrt(models$M6_pop_famailla, models$M7_pop_pj_famailla),
    .id = "comparison"))
}
print(lrt_tab)

aic_tab <- coef_tab |> distinct(model, AIC, k) |> arrange(AIC)
print(aic_tab)

# Unit-level cross-check. With piecewise-constant covariates, the ppm is a Poisson GLM
# on unit counts with offset log(area); the quasi-Poisson version shows whether the
# ppm standard errors are too small because of overdispersion.
# (Tucumán: 11 units, so 8 residual degrees of freedom; treat as a rough check.)
glm_pois  <- glm(n_spatial ~ log(pop_dens) + pj10 + offset(log(area_km2)), family = poisson,      data = units_df)
glm_quasi <- glm(n_spatial ~ log(pop_dens) + pj10 + offset(log(area_km2)), family = quasipoisson, data = units_df)
cat("\nUnit-level GLM, quasi-Poisson dispersion:", round(summary(glm_quasi)$dispersion, 2), "\n")
print(summary(glm_quasi)$coefficients)

##### Save #####
write_csv(coef_tab, paste0(tab_dir, "ppm_coefficients.csv"))
write_csv(lrt_tab,  paste0(tab_dir, "ppm_lrt.csv"))
write_csv(aic_tab,  paste0(tab_dir, "ppm_aic.csv"))
saveRDS(list(models = models, coef_tab = coef_tab, lrt_tab = lrt_tab, aic_tab = aic_tab),
        paste0(outputs, "models.rds"))
