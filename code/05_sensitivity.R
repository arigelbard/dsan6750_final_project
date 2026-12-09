##### 05_sensitivity.R: robustness checks #####
#
# (a) all CCDs, (b) unique locations, (c) dropping single units / imputed shares,
# (d) UCR share as an alternative vote measure, (e) unit-level spatial regression.
# Needs:   outputs/models.rds (run 02_models.R first)
# Outputs: tables/sensitivity_ppm.csv, sensitivity_glm.csv, sensitivity_glm_ucr.csv,
#          sensitivity_spatial_regression.csv
# (outputs/ = outputs/tucuman/ when options(ccd_region = "tucuman"))

source("/home/jupyter-ag2635/final_project/code/00_setup.R")

coef_tab <- readRDS(paste0(outputs, "models.rds"))$coef_tab

set.seed(6750)

################################
##### Sensitivity checks #####
################################

# (a) All CCDs, including non-corroborated sites
X_all     <- make_ppp(ccd_sf)
coef_all  <- model_table(fit_models(X_all)) |> mutate(sample = "All CCDs")
# (b) Drop the duplicated coordinates (two pairs share a location, in both regions)
X_unique  <- unique(X)
coef_uniq <- model_table(fit_models(X_unique)) |> mutate(sample = "Corroborated, unique locations")

sens_tab <- bind_rows(coef_tab |> mutate(sample = "Corroborated (main)"), coef_all, coef_uniq) |>
  filter(term %in% c("log(pop)", "pj", "cap", "log(vict)", "dfam")) |>
  dplyr::select(sample, model, term, estimate, ci_lo, ci_hi, AIC)
print(sens_tab, n = Inf)

# (c) Unit-level quasi-Poisson without single influential units
#     GBA: without the city (47 CCDs, one vote share), without La Plata, and without
#          the four units with imputed Peronist share
#     Tucumán: without Capital (the city), and without Famailla (the Operativo
#          Independencia base, with Lules: 16 CCDs for 7% of the population)
glm_sens <- function(d, lab) {
  g <- glm(n_spatial ~ log(pop_dens) + pj10 + offset(log(area_km2)), family = quasipoisson, data = d)
  s <- summary(g)$coefficients
  tibble(sample = lab, term = rownames(s), estimate = s[, 1], se = s[, 2], p = s[, 4],
         dispersion = summary(g)$dispersion, n_units = nrow(d))
}
glm_sens_tab <- if (region == "gba") {
  bind_rows(
    glm_sens(units_df, "All 21 units"),
    glm_sens(filter(units_df, partido_1973 != "Ciudad de Buenos Aires"), "Without the city"),
    glm_sens(filter(units_df, partido_1973 != "La Plata"), "Without La Plata"),
    glm_sens(filter(units_df, pj_imputed == 0), "Without imputed PJ share")
  )
} else {
  bind_rows(
    glm_sens(units_df, paste("All", nrow(units_df), "units")),
    glm_sens(filter(units_df, partido_1973 != "Capital"),  "Without Capital"),
    glm_sens(filter(units_df, partido_1973 != "Famailla"), "Without Famailla")
  )
}
print(glm_sens_tab, n = Inf)

# (d) UCR share as an alternative ideology measure. In GBA, UCR is missing for the four
#     imputed partidos, so this uses the 17 units with full Lupu & Stokes data (Tucumán:
#     all 11). It is a unit-level GLM, not a ppm: a covariate that is NA inside some
#     units would make ppm silently drop the CCDs located there.
units_ucr <- filter(units_df, !is.na(ucr_share)) |> mutate(ucr10 = ucr_share * 10)
drop_unit <- if (region == "gba") "La Plata" else "Famailla"   # the most influential unit
quasi_coef <- function(f, d) {
  glm(f, family = quasipoisson, data = d) |> summary() |> coef() |> as.data.frame() |> rownames_to_column("term")
}
ucr_models <- list(
  `PJ only`    = quasi_coef(n_spatial ~ log(pop_dens) + pj10         + offset(log(area_km2)), units_ucr),
  `UCR only`   = quasi_coef(n_spatial ~ log(pop_dens) + ucr10        + offset(log(area_km2)), units_ucr),
  `PJ and UCR` = quasi_coef(n_spatial ~ log(pop_dens) + pj10 + ucr10 + offset(log(area_km2)), units_ucr)
)
# The UCR effect, like the Peronist one, may depend on one unit
ucr_models[[paste0("UCR only, without ", drop_unit)]] <-
  quasi_coef(n_spatial ~ log(pop_dens) + ucr10 + offset(log(area_km2)), filter(units_ucr, partido_1973 != drop_unit))
glm_ucr_tab <- bind_rows(ucr_models, .id = "model") |>
  as_tibble() |>
  rename(estimate = Estimate, se = `Std. Error`, t = `t value`, p = `Pr(>|t|)`)
print(glm_ucr_tab, n = Inf)
# pj10 and ucr10 are per 10 percentage points. With few units and PJ and UCR
# strongly (negatively) related, the "PJ and UCR" model will have wide intervals.

# (e) Spatial regression at the unit level (Ward & Gleditsch; Week 12 / HW4)
#     Question: once population and Peronist share are accounted for, do neighbouring
#     units still share unexplained patterns? If so, the models above (which treat the
#     units as independent) need a spatial term.
#
#     Step 1: Moran's I on the residuals of the quasi-Poisson count model.
#     Step 2: the same specification as a linear model of log(CCDs per 100k):
#               OLS   y = Xb + e
#               SAR   y = rho*Wy + Xb + e        (spatial lag: neighbours' outcomes)
#               SEM   y = Xb + u, u = lambda*Wu + e   (spatial error: shared unexplained part)
#               SLX   y = Xb + WXt + e           (neighbours' covariates)
#             plus Lagrange multiplier (Rao score) tests for lag vs error dependence.
#     Note: in log(rate) = log(n/pop), the log(pop_dens) coefficient equals the ppm
#     population coefficient minus 1 (rate instead of count). pj10 is comparable to the
#     ppm Peronist coefficient, but OLS weights every unit equally (the Poisson models
#     weight units by their CCD counts), so expect a weaker Peronist effect here.
#     With 21 units (11 in Tucumán), rho and lambda are estimated imprecisely: this is a
#     robustness check. Every Tucumán unit has at least one CCD, so log(rate) is finite.
library(spatialreg)

glm_main <- glm(n_spatial ~ log(pop_dens) + pj10 + offset(log(area_km2)),
                family = quasipoisson, data = units_df)
resid_moran <- moran.mc(residuals(glm_main, type = "pearson"), lw, nsim = mc_sims,
                        zero.policy = TRUE, alternative = "two.sided")
cat(sprintf("\nMoran's I of count-model residuals: I = %.3f, p = %.3f (two-sided, %d permutations)\n",
            resid_moran$statistic, resid_moran$p.value, mc_sims))

units_reg <- units_df |>
  mutate(log_rate   = log(ccd_rate),
         log_dens   = log(pop_dens),
         W_log_dens = lag.listw(lw, log_dens, zero.policy = TRUE),   # neighbours' average
         W_pj10     = lag.listw(lw, pj10,     zero.policy = TRUE))
f_reg <- log_rate ~ log_dens + pj10

ols <- lm(f_reg, data = units_reg)
sar <- lagsarlm(f_reg,   data = units_reg, listw = lw, zero.policy = TRUE)
sem <- errorsarlm(f_reg, data = units_reg, listw = lw, zero.policy = TRUE)
slx <- lm(log_rate ~ log_dens + pj10 + W_log_dens + W_pj10, data = units_reg)

# Moran's I on OLS residuals and the Lagrange multiplier tests
print(lm.morantest(ols, lw, zero.policy = TRUE, alternative = "two.sided"))
lm_tests <- if (exists("lm.RStests", envir = asNamespace("spdep"))) {
  spdep::lm.RStests(ols, lw, test = "all", zero.policy = TRUE)
} else {
  spdep::lm.LMtests(ols, lw, test = "all", zero.policy = TRUE)
}
print(lm_tests)

tidy_reg <- function(m, name) {
  s <- if (inherits(m, "Sarlm")) summary(m)$Coef else coef(summary(m))
  tibble(model = name, term = rownames(s), estimate = s[, 1], se = s[, 2], p = s[, 4])
}
spatial_tab <- bind_rows(
  tidy_reg(ols, "OLS"),
  tidy_reg(sar, "Spatial lag (SAR)"),
  tibble(model = "Spatial lag (SAR)", term = "rho", estimate = unname(sar$rho), se = unname(sar$rho.se),
         p = as.numeric(summary(sar)$LR1$p.value)),   # as.numeric: p.value comes back with class "logLik"
  tidy_reg(sem, "Spatial error (SEM)"),
  tibble(model = "Spatial error (SEM)", term = "lambda", estimate = unname(sem$lambda), se = unname(sem$lambda.se),
         p = as.numeric(summary(sem)$LR1$p.value)),
  tidy_reg(slx, "SLX (neighbours' covariates)")
) |>
  left_join(tibble(model = c("OLS", "Spatial lag (SAR)", "Spatial error (SEM)", "SLX (neighbours' covariates)"),
                   AIC   = c(AIC(ols), AIC(sar), AIC(sem), AIC(slx))),
            by = "model")
print(spatial_tab, n = Inf)
# How to read it:
#   rho / lambda: p from a likelihood-ratio test against OLS. Not significant = no
#   evidence that a spatial term is needed. Compare pj10 across models: if it barely
#   changes, the Peronist result doesn't depend on ignoring spatial dependence.

##### Save #####
write_csv(sens_tab,     paste0(tab_dir, "sensitivity_ppm.csv"))
write_csv(glm_sens_tab, paste0(tab_dir, "sensitivity_glm.csv"))
write_csv(glm_ucr_tab,  paste0(tab_dir, "sensitivity_glm_ucr.csv"))
write_csv(spatial_tab,  paste0(tab_dir, "sensitivity_spatial_regression.csv"))
