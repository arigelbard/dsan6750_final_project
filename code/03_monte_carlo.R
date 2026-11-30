##### 03_monte_carlo.R: Monte Carlo simulations (999 sims) #####
#
# Tests A-D, intensity comparison and inhomogeneous PCF envelopes under the null
# model (M0), the political model (M2) and the best-AIC model.
# This is the slow script. Its results are saved, so it only needs rerunning if the
# data, the settings in 00_setup.R or the models change.
# Needs:   outputs/models.rds (run 02_models.R first)
# Outputs: outputs/mc_results.rds, tables/mc_*.csv, figures/10_*, 11_*, 12_*

source("/home/jupyter-ag2635/final_project/code/00_setup.R")

models_saved <- readRDS(paste0(outputs, "models.rds"))
models  <- models_saved$models
aic_tab <- models_saved$aic_tab

set.seed(6750)

##################################################
##### Monte Carlo simulations (999 sims) #####
##################################################
# Steps:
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

### 1. Regions for the quadrat counts ----------------------------------------------
# Split the study area into Low / Medium / High
# population-density regions. Population is only known per unit, so each region is
# 7 of the 21 units, grouped by population density.
region_labels <- c("Low", "Medium", "High")
pop_group <- factor(dplyr::ntile(units_sf$pop_dens, 3), labels = region_labels)
pop_area_tiles <- lapply(region_labels, \(g) do.call(union.owin, unname(tiles[pop_group == g])))
names(pop_area_tiles) <- region_labels
pop_areas <- tess(tiles = pop_area_tiles, window = W, check = FALSE)
# plot(pop_areas, main = "Population-density regions (7 units each)")   # uncomment to view
split(units_sf$partido_1973, pop_group)   # which units are in each region

# The 21 units themselves are a second set of regions (te, from 00_setup.R)
unit_labels <- names(tiles)

### 2. Helper functions --------------------------------------------------------------

# Count points in each region, return a named vector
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
# This does the same thing as rpoint(n = ccd_n, f = pop_int, nsim = num_sims),
# for an intensity that is constant within each unit: first draw how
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

# Simulated values + observed value as a dashed line
plot_mc_stat <- function(sim_vals, obs_val, x_label, title, file) {
  p <- tibble(value = sim_vals) |>
    ggplot(aes(x = value)) +
    geom_density(fill = cb_palette[2], alpha = 0.5) +
    geom_vline(xintercept = obs_val, linetype = "dashed", color = cb_palette[1], linewidth = 1) +
    labs(x = x_label, y = "Density", title = title,
         subtitle = paste0("Blue = ", mc_sims, " simulations, dashed line = observed")) +
    theme_classic()
  save_fig(p, file, w = 7, h = 4.5)   # saved to outputs/figures/, not drawn on screen
  invisible(p)                         # (printing it made the IDE plot pane time out)
}

### 3. The full Monte Carlo test for one model ----------------------------------------
mc_test_model <- function(model, label, tag) {
  cat("\n=====", label, "=====\n")

  ## Steps 1-2: intensity under the model, then mc_sims simulated patterns
  probs <- unit_probs(model)
  full_sims_list <- gen_sims_ppp(num_sims = mc_sims, probs = probs)

  ## Test A: CCDs in the High-population-density region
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

### 4. Maps and PCF plot for one model ------------------------------------------------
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

### 5. Run it: null model, political model, best-AIC model ----------------------------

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
# (e.g. census-tract population, police stations) or a cluster process (04_cluster_model.R).

mc_summary <- bind_rows(compact(list(mc_null$test_tab, mc_pol$test_tab, mc_best$test_tab)))
print(mc_summary, n = Inf)

##### Save #####
write_csv(mc_null$unit_tab, paste0(tab_dir, "mc_null_unit_counts.csv"))
write_csv(mc_null$cor_tab,  paste0(tab_dir, "mc_null_covariate_correlations.csv"))
write_csv(mc_pol$unit_tab,  paste0(tab_dir, "mc_political_unit_counts.csv"))
write_csv(mc_summary,       paste0(tab_dir, "mc_summary.csv"))
saveRDS(list(mc_null = mc_null, mc_pol = mc_pol, mc_best = mc_best, mc_summary = mc_summary),
        paste0(outputs, "mc_results.rds"))
