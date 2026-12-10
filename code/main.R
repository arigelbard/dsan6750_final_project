##### main.R: run the whole project from start to finish #####
#
# Runs every script in order. Switch steps off with the flags below, e.g. set
# run_monte_carlo <- FALSE to reuse the saved outputs/mc_results.rds instead of
# rerunning the slow simulations.
#
# REGION: set region below to "gba" (Greater Buenos Aires, the main analysis) or
# "tucuman". The analysis scripts read it through options(ccd_region = ...).
# Tucumán results are written to outputs/tucuman/, so both can sit side by side.
#
# Order:
#   impute_frejuli_1973.R    imputed 1973 Peronist share for 4 partidos   (GBA, optional)
#   data-cleaning.R          raw data -> data/processed-data/            (GBA)
#   data-cleaning-tucuman.R  raw data -> data/processed-data/            (Tucumán)
#   build_comisarias_1976.R  1976 PFA comisarías of Capital Federal + CCD flag (GBA)
#                            -> data/processed-data/comisarias_pfa_1976.csv
#   eda.R                    exploratory maps and plots
#   01_initial_evidence.R    Moran's I, LISA, observed intensity
#   02_models.R              point process models          -> outputs/models.rds
#   03_monte_carlo.R         999-simulation tests (slow)   -> outputs/mc_results.rds
#   04_cluster_model.R       Thomas cluster process        -> outputs/thomas.rds
#   05_sensitivity.R         robustness checks
#   06_comisarias.R          which 1976 police stations became CCDs (Capital Federal, GBA only)
# (00_setup.R is sourced by each of the 01-05 scripts, so it isn't listed here.)

code_dir <- "/home/jupyter-ag2635/final_project/code/"

### Which region ---------------------------------------------------------------------
region <- "tucuman"          # "gba" or "tucuman"
options(ccd_region = region)

### Which steps to run ---------------------------------------------------------------
# run_imputation  <- FALSE   # only needed if junta_electoral_1973_transcribed.csv changes
# run_cleaning    <- TRUE
# run_comisarias  <- TRUE    # reads raw-data/decreto_6580_art5bis_transcribed.csv (no internet needed)
# run_eda         <- TRUE
# run_initial     <- TRUE
# run_models      <- TRUE    # 03 and 05 read the saved models.rds, so rerun this if the data change
# run_monte_carlo <- TRUE    # slow
# run_cluster     <- TRUE    # a few minutes
# run_sensitivity <- TRUE
# run_comisarias_analysis <- TRUE   # about a minute (Monte Carlo tests)

run_imputation  <- FALSE
run_cleaning    <- FALSE
run_comisarias  <- FALSE
run_eda         <- TRUE
run_initial     <- FALSE
run_models      <- FALSE
run_monte_carlo <- TRUE
run_cluster     <- FALSE
run_sensitivity <- FALSE
run_comisarias_analysis <- FALSE

is_gba <- region == "gba"
steps <- c(
  "impute_frejuli_1973.R"   = run_imputation && is_gba,
  "data-cleaning.R"         = run_cleaning   && is_gba,
  "data-cleaning-tucuman.R" = run_cleaning   && !is_gba,
  "build_comisarias_1976.R" = run_comisarias && is_gba,
  "eda.R"                   = run_eda,
  "01_initial_evidence.R"   = run_initial,
  "02_models.R"             = run_models,
  "03_monte_carlo.R"        = run_monte_carlo,
  "04_cluster_model.R"      = run_cluster,
  "05_sensitivity.R"        = run_sensitivity,
  "06_comisarias.R"         = run_comisarias_analysis && is_gba
)

### Run ------------------------------------------------------------------------------
# Send on-screen plots to a "null" device: every figure is saved to outputs/figures/
# by ggsave() anyway, and this stops the IDE's plot pane from freezing on heavy maps.
pdf(NULL)

cat("Region:", region, "\n")
start_all <- Sys.time()
for (script in names(steps)[steps]) {
  cat("\n==========", script, "==========\n")
  start <- Sys.time()
  # Each script runs in its own environment so leftover objects from one script
  # can't silently affect the next; scripts share results only through saved files.
  source(paste0(code_dir, script), local = new.env())
  cat(sprintf("---------- %s finished in %.1f minutes\n", script,
              as.numeric(difftime(Sys.time(), start, units = "mins"))))
}

dev.off()
cat(sprintf("\nAll done in %.1f minutes.\n", as.numeric(difftime(Sys.time(), start_all, units = "mins"))))
