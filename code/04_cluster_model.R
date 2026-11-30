##### 04_cluster_model.R: inhomogeneous Thomas cluster process #####
#
# Describes the clustering found by the PCF tests: cluster size and scale,
# coefficients with clustering-adjusted standard errors, and a goodness-of-fit envelope.
# Outputs: outputs/thomas.rds, tables/thomas_coefficients.csv, figures/13_thomas_envelope.png

source("/home/jupyter-ag2635/final_project/code/00_setup.R")
set.seed(6750)

####################################################
##### Cluster process for second-order structure #####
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


##### Save #####
if (!is.null(fit_thomas)) {
  write_csv(thomas_coef, paste0(tab_dir, "thomas_coefficients.csv"))
  saveRDS(list(fit_thomas = fit_thomas, thomas_coef = thomas_coef, thomas_env = thomas_env,
               p_gof = thomas_dclf$p.value),
          paste0(outputs, "thomas.rds"))
}
