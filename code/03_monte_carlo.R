##### 03_monte_carlo.R: Monte Carlo simulations (999 sims) #####
#
# Tests A-D, intensity comparison and inhomogeneous PCF envelopes under the null
# model (M0), the political model (M2) and the best-AIC model; for Tucumán also the
# Operativo Independencia model (M7: population + Peronist share + distance to Famaillá).
# This is the slow script. Its results are saved, so it only needs rerunning if the
# data, the settings in 00_setup.R or the models change.
# Needs:   outputs/models.rds (run 02_models.R first)
# Outputs: outputs/mc_results.rds, tables/mc_*.csv, figures/10_*, 11_*, 12_*, 14_* (Tucumán)
# (outputs/ = outputs/tucuman/ when options(ccd_region = "tucuman"))
#
# Hypothesis names follow the report: H1 = CCDs proportional to population density
# (the null, model M0), H2 = Peronist share matters (model M2), H3 = capitals /
# distance to Famaillá, H4 = clustering beyond the fitted intensity (the PCF tests).

source("/home/jupyter-ag2635/final_project/code/00_setup.R")

# Redraw only: set options(ccd_replot_only = TRUE) before sourcing this script to redraw
# the figures from the saved outputs/mc_results.rds without rerunning the simulations
# (seconds instead of ~30 minutes). Leave it FALSE (the default) for a full run.
replot_only <- getOption("ccd_replot_only", FALSE)

models_saved <- readRDS(paste0(outputs, "models.rds"))
models  <- models_saved$models
aic_tab <- models_saved$aic_tab

set.seed(6750)

##################################################
##### Monte Carlo simulations (999 sims) #####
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
ccd_n   <- npoints(X)      # number of observed CCDs; every simulation has this many points
n_units <- length(tiles)   # 21 (GBA) or 11 (Tucumán)

### 1. Regions for the quadrat counts ----------------------------------------------
# Like pop_areas in the practice midterm: split the study area into Low / Medium / High
# population-density regions. Population is only known per unit, so each region is a
# third of the units (7 each in GBA; 4, 4 and 3 in Tucumán), grouped by population density.
region_labels <- c("Low", "Medium", "High")
pop_group <- factor(dplyr::ntile(units_sf$pop_dens, 3), labels = region_labels)
pop_area_tiles <- lapply(region_labels, \(g) do.call(union.owin, unname(tiles[pop_group == g])))
names(pop_area_tiles) <- region_labels
pop_areas <- tess(tiles = pop_area_tiles, window = W, check = FALSE)
# plot(pop_areas, main = "Population-density regions")   # uncomment to view
split(units_sf$partido_1973, pop_group)   # which units are in each region

# The units themselves are a second set of regions (te, from 00_setup.R)
unit_labels <- names(tiles)

### 2. Helper functions --------------------------------------------------------------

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

# Models with distance to Famaillá (Tucumán) are not constant within units. Inside unit i
# the fitted intensity is
#   lambda(x, y) = lam_u[i] * exp(b * (dfam(x, y) - d_u[i]))
# where lam_u[i] is the fitted intensity at the unit's reference point U_pts[i], d_u[i]
# its distance to Famaillá and b the dfam coefficient (dfam is the only covariate that
# varies inside a unit; is_unit_constant() in 00_setup.R checks for it).
# The simulation keeps the same two steps: draw the number of CCDs per unit from the
# model's expected counts, then place them inside each unit in proportion to
# exp(b * dfam) (rejection sampling with rpoint) instead of uniformly.
surface_setup <- function(model) {
  b     <- coef(model)[["dfam"]]
  lam_u <- as.vector(predict(model, locations = U_pts))
  d_u   <- covs$dfam(U_pts$x, U_pts$y)
  shape <- function(x, y) exp(b * covs$dfam(x, y))                       # relative intensity inside a unit
  shape_im <- lapply(tiles, \(t) as.im(shape, W = t, dimyx = pix))
  shape_int <- sapply(shape_im, integral)                                # integral of the shape over each unit
  exp_units <- lam_u * exp(-b * d_u) * shape_int                         # expected CCDs per unit under the fit
  fmax <- sapply(shape_im, \(z) 1.1 * max(z, na.rm = TRUE))              # bound for rejection sampling
  scale <- ccd_n / sum(exp_units)                                        # so the expected total is ccd_n
  list(probs = exp_units / sum(exp_units), shape = shape, fmax = fmax,
       lambda = function(x, y) {                                         # intensity, for pcfinhom
         i <- as.integer(tileindex(x, y, te))
         scale * lam_u[i] * exp(b * (covs$dfam(x, y) - d_u[i]))
       })
}

gen_sims_ppp_surface <- function(num_sims, setup) {
  lapply(seq_len(num_sims), \(i) {
    k   <- as.vector(rmultinom(1, ccd_n, setup$probs))
    pts <- pmap(list(tiles, k, setup$fmax), \(t, ki, fm) {
      if (ki == 0) return(list(x = numeric(0), y = numeric(0)))
      rpoint(ki, setup$shape, fmax = fm, win = t)
    })
    ppp(unlist(map(pts, "x")), unlist(map(pts, "y")), window = W, check = FALSE)
  })
}

# Test statistic for all units at once: how far the counts are from the expected counts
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
    labs(x = x_label, y = "Density", title = str_wrap(title, 70),   # wrap long model labels
         subtitle = paste0("Blue = ", mc_sims, " simulations, dashed line = observed")) +
    theme_classic()
  save_fig(p, file, w = 7, h = 4.5)   # saved to outputs/figures/, not drawn on screen
  invisible(p)                         # (printing it made the IDE plot pane time out)
}

### 3. The full Monte Carlo test for one model ----------------------------------------
mc_test_model <- function(model, label, tag, unit_constant = is_unit_constant(model)) {
  cat("\n=====", label, "=====\n")

  ## Steps 1-2: intensity under the model, then mc_sims simulated patterns
  if (unit_constant) {
    probs <- unit_probs(model)
    full_sims_list <- gen_sims_ppp(num_sims = mc_sims, probs = probs)
    pcf_lambda <- unit_fun(ccd_n * probs / tile_area)      # CCDs per km2 in each unit
  } else {
    setup <- surface_setup(model)
    probs <- setup$probs
    full_sims_list <- gen_sims_ppp_surface(num_sims = mc_sims, setup = setup)
    pcf_lambda <- setup$lambda
  }

  ## Test A (as in the midterm): CCDs in the High-population-density region
  obs_ccd_counts <- compute_quadrat_counts(X)
  full_count_df  <- lapply(full_sims_list, compute_quadrat_counts) |>
    do.call(what = rbind) |> as_tibble()
  high_more <- prop_more_extreme(full_count_df$High, obs_ccd_counts["High"])
  high_less <- prop_less_extreme(full_count_df$High, obs_ccd_counts["High"])
  plot_mc_stat(full_count_df$High, obs_ccd_counts["High"], "CCDs in the High-density units",
               paste0("Test A: High-density region | ", label), paste0(tag, "_a_high_density"))

  ## Test B: all units at once (deviance of observed vs expected counts)
  obs_unit_counts <- compute_quadrat_counts(X, regions = te, labels = unit_labels)
  sim_unit_counts <- sapply(full_sims_list, compute_quadrat_counts,
                            regions = te, labels = unit_labels)          # n_units rows x mc_sims columns
  exp_unit_counts <- ccd_n * probs
  obs_dev  <- compute_deviance(obs_unit_counts, exp_unit_counts)
  sim_devs <- apply(sim_unit_counts, 2, compute_deviance, exp_counts = exp_unit_counts)
  dev_more <- prop_more_extreme(sim_devs, obs_dev)
  plot_mc_stat(sim_devs, obs_dev, "Deviance (distance between observed and expected counts)",
               paste0("Test B: all ", n_units, " units | ", label), paste0(tag, "_b_deviance"))

  ## Test C: CCDs in the capital unit(s): city + La Plata (GBA) or Capital (Tucumán)
  is_cap  <- units_sf$capital == 1
  obs_cap <- sum(obs_unit_counts[is_cap])
  sim_cap <- colSums(sim_unit_counts[is_cap, , drop = FALSE])   # drop = FALSE: Tucumán has one capital unit
  cap_more <- prop_more_extreme(sim_cap, obs_cap)
  cap_less <- prop_less_extreme(sim_cap, obs_cap)
  cap_word <- if (sum(is_cap) > 1) "Capitals" else "Capital"
  plot_mc_stat(sim_cap, obs_cap, paste("CCDs in", cap_label),
               paste0("Test C: capital | ", label), paste0(tag, "_c_capitals"))

  ## Test D: do the units with more CCDs than expected have lower Peronist share
  ## (or higher UCR share, or more victims)? Statistic = Spearman correlation between
  ## observed/expected and the covariate; two-sided, so compare absolute values.
  ## (GBA: ucr_share is missing for the 4 imputed units, so it uses 17 units)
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
  pcf_env <- envelope(X, pcfinhom, nsim = mc_sims, simulate = full_sims_list, nrank = 25,
                      lambda = pcf_lambda, renormalise = FALSE,
                      correction = "translate", divisor = "d",
                      r = seq(0, r_max, by = 0.05), savefuns = TRUE, verbose = FALSE)
  pcf_dclf <- dclf.test(pcf_env, rinterval = c(0.25, r_max))
  pcf_mad  <- mad.test(pcf_env,  rinterval = c(0.25, r_max))

  ## Summary of all tests for this model
  test_tab <- tibble(
    model = label,
    test  = c("A: High-density region, more CCDs than expected",
              "A: High-density region, fewer CCDs than expected",
              paste0("B: All ", n_units, " units (deviance)"),
              paste0("C: ", cap_word, ", more CCDs than expected"),
              paste0("C: ", cap_word, ", below expectation (lower tail)"),   # not "fewer": showcase.qmd matches that word
              paste0("D: Correlation with ", cor_tab$covariate),
              "PCF: DCLF test", "PCF: MAD test"),
    observed = c(obs_ccd_counts["High"], obs_ccd_counts["High"], obs_dev, obs_cap, obs_cap,
                 cor_tab$obs_cor, NA, NA),
    sim_mean = c(mean(full_count_df$High), mean(full_count_df$High), mean(sim_devs), mean(sim_cap), mean(sim_cap),
                 cor_tab$sim_mean, NA, NA),
    p_value  = c(high_more, high_less, dev_more, cap_more, cap_less, cor_tab$prop_more_extreme,
                 pcf_dclf$p.value, pcf_mad$p.value)
  )
  print(test_tab)

  list(label = label, test_tab = test_tab, unit_tab = unit_tab, cor_tab = cor_tab,
       obs_int = obs_int, mean_sim_int = mean_sim_int, int_more = int_more, int_less = int_less,
       pcf_env = pcf_env, p_dclf = pcf_dclf$p.value, p_mad = pcf_mad$p.value, p_dev = dev_more)
}

### 4. Maps and PCF plot for one model ------------------------------------------------
# No titles: these figures go in the report, where the captions name the model.
# (The model label is long and was cut off at the plot width.)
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
         subtitle = paste0("Grey bar = middle 95% of ", mc_sims, " simulations, + = expected count")) +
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
    labs(subtitle = paste0("Kernel intensity, sigma = ", sigma_km, " km")) +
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
    labs(subtitle = "Pixels where the observed intensity is outside the middle 95% of simulations") +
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
         subtitle = sprintf("Red = observed, grey = middle 95%% of %d simulations, dashed = 1\nDCLF p = %.3f, MAD p = %.3f",
                            mc_sims, mc$p_dclf, mc$p_mad)) +
    theme_minimal()
  save_fig(p4, paste0(tag, "_h_pcf_envelope"))
}

### 5. Run it: null model, political model, best-AIC model ----------------------------

# Labels for figure titles and the model column of mc_summary.csv, named as in the
# report: "M0 (H1, null): ...", "M2 (H2): ...", "M4 (best AIC): ...".
model_desc <- c(
  M0_pop_proportional = "CCDs proportional to population density",
  M1_pop              = "population density",
  M2_pop_pj           = "population density + Peronist share",
  M3_pop_pj_capital   = "population density + Peronist share + capital",
  M4_pop_victims      = "population density + victim rate",
  M5_full             = "all covariates",
  M6_pop_famailla     = "population density + distance to Famaillá",
  M7_pop_pj_famailla  = "population density + Peronist share + distance to Famaillá"
)
model_label <- function(name, note = NULL) {
  id <- sub("_.*", "", name)                                  # "M2_pop_pj" -> "M2"
  paste0(id, if (!is.null(note)) paste0(" (", note, ")"), ": ", model_desc[[name]])
}

if (replot_only) {

# Redraw the maps and PCF plots from the saved results (the Test A-C density plots
# need the simulations themselves, so they are only drawn in a full run)
saved <- readRDS(paste0(outputs, "mc_results.rds"))
tags  <- c(mc_null = "10_null", mc_pol = "11_political", mc_best = "12_best_aic", mc_oi = "14_famailla")
for (nm in names(tags)) if (!is.null(saved[[nm]])) plot_mc_maps(saved[[nm]], tags[[nm]])
cat("Redrew the figures from", paste0(outputs, "mc_results.rds"), "\n")

} else {

# Null hypothesis (H1): CCDs proportional to population density
mc_null <- mc_test_model(models$M0_pop_proportional, model_label("M0_pop_proportional", "H1, null"), "10_null")
plot_mc_maps(mc_null, "10_null")
print(mc_null$unit_tab |> arrange(desc(ratio_OE)), n = Inf)

# Political model (H2): population density + Peronist share
mc_pol <- mc_test_model(models$M2_pop_pj, model_label("M2_pop_pj", "H2"), "11_political")
plot_mc_maps(mc_pol, "11_political")

# Best model by AIC, if it isn't one of the two above (the "something else" check)
best_name <- aic_tab$model[1]
mc_best <- NULL
if (!best_name %in% c("M0_pop_proportional", "M2_pop_pj")) {
  mc_best <- mc_test_model(models[[best_name]], model_label(best_name, "best AIC"), "12_best_aic")
  plot_mc_maps(mc_best, "12_best_aic")
}

# Tucumán: the Operativo Independencia model (population + Peronist share + distance to
# Famaillá), unless it was already run as the best-AIC model
mc_oi <- NULL
if (region == "tucuman" && best_name != "M7_pop_pj_famailla") {
  mc_oi <- mc_test_model(models$M7_pop_pj_famailla, model_label("M7_pop_pj_famailla"), "14_famailla")
  plot_mc_maps(mc_oi, "14_famailla")
}

# Note: g_inhom(r) above 1 at short distances means CCDs sit closer together than the
# model's intensity explains. The unit-level models are constant within units, so changing
# those covariates barely changes this curve: clustering inside units needs a finer
# covariate (e.g. census-tract population, police stations, distance to Famaillá in
# Tucumán) or a cluster process (04_cluster_model.R).

mc_summary <- bind_rows(compact(list(mc_null$test_tab, mc_pol$test_tab, mc_best$test_tab, mc_oi$test_tab)))
print(mc_summary, n = Inf)

##### Save #####
write_csv(mc_null$unit_tab, paste0(tab_dir, "mc_null_unit_counts.csv"))
write_csv(mc_null$cor_tab,  paste0(tab_dir, "mc_null_covariate_correlations.csv"))
write_csv(mc_pol$unit_tab,  paste0(tab_dir, "mc_political_unit_counts.csv"))
if (!is.null(mc_oi)) write_csv(mc_oi$unit_tab, paste0(tab_dir, "mc_famailla_unit_counts.csv"))
write_csv(mc_summary,       paste0(tab_dir, "mc_summary.csv"))
saveRDS(list(mc_null = mc_null, mc_pol = mc_pol, mc_best = mc_best, mc_oi = mc_oi, mc_summary = mc_summary),
        paste0(outputs, "mc_results.rds"))

}   # end of full run