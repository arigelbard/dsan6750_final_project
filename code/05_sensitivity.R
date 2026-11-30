##### 05_sensitivity.R: robustness checks #####
#
# (a) all CCDs, (b) unique locations, (c) dropping single units / imputed shares,
# (d) UCR share as an alternative vote measure.
# Needs:   outputs/models.rds (run 02_models.R first)
# Outputs: tables/sensitivity_ppm.csv, sensitivity_glm.csv, sensitivity_glm_ucr.csv

source("/home/jupyter-ag2635/final_project/code/00_setup.R")

coef_tab <- readRDS(paste0(outputs, "models.rds"))$coef_tab

set.seed(6750)

################################
##### Sensitivity checks #####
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

##### Save #####
write_csv(sens_tab,     paste0(tab_dir, "sensitivity_ppm.csv"))
write_csv(glm_sens_tab, paste0(tab_dir, "sensitivity_glm.csv"))
write_csv(glm_ucr_tab,  paste0(tab_dir, "sensitivity_glm_ucr.csv"))
