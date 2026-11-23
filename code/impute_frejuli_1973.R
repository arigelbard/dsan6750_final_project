# =============================================================================
# Estimate the March 1973 presidential Peronist (FREJULI) vote share for four
# Buenos Aires partidos that have no 1973 data in Lupu & Stokes (2009):
#   Morón, Esteban Echeverría, General Sarmiento, Florencio Varela
#
# Inputs
#   1. argentina_ecological_data.dta  (Lupu & Stokes 2009 ecological dataset,
#      https://noamlupu.com/data)
#   2. junta_electoral_1973_transcribed.csv  (local-election figures copied by
#      hand from: Junta Electoral de la Provincia de Buenos Aires, "Elecciones
#      11 de marzo de 1973", https://www.juntaelectoral.gba.gov.ar/resultados/poranio/1973.pdf
#      Page numbers are in the CSV's pdf_page column.)
#
# Output
#   frejuli_1973_imputed.csv
# =============================================================================

library(haven)
library(dplyr)
library(readr)

dir <- "/home/jupyter-ag2635/final_project/"
raw_data <- paste0(dir,"data/raw-data/")
proc_data <- paste0(dir,"data/processed-data/")

# ---- 1. Load the data ----------------------------------------------------------
ls_raw <- read_dta(paste0(raw_data,"argentina_ecological_data.dta"))
junta  <- read_csv(paste0(raw_data,"junta_electoral_1973_transcribed.csv"), show_col_types = FALSE)

# ---- 2. Check the transcription ------------------------------------------------
# For every partido, valid + blank + null should equal the printed total.
# Two rows fail, both because of errors in the source report:
#   * Quilmes: the printed total (165,546) is exactly 1,000 higher than the sum of
#     its parts (164,546). Lupu & Stokes use 164,546, so the printed total is a typo.
#   * Florencio Varela: the parts add up to 40,983, but the printed total is 40,625.
#     Nothing settles which number is wrong, so this is tested in step 6.
# Rule used throughout: denominator = valid + blank + null (the sum of the parts).
junta <- junta |>
  mutate(total_calc = valid_votes + blank_votes + null_votes,
         total_ok   = total_calc == total_votes)
print(junta |> select(partido_1973, pdf_page, total_votes, total_calc, total_ok))

junta <- junta |>
  mutate(muni_frejuli_share = frejuli_votes / total_calc,  # NA where FREJULI did not run
         muni_blank_share   = blank_votes   / total_calc)

# ---- 3. Lupu & Stokes: March 1973 presidential election, Buenos Aires province --
# There are three 1973 rows per department. month == 3 & pres == 1 is the
# March 11 presidential race (Cámpora).
ls73 <- ls_raw |>
  mutate(across(c(province, department), as.character)) |>
  filter(province == "Buenos Aires", year == 1973, month == 3, pres == 1) |>
  mutate(ls_pj_share = pj / total) |>
  select(department, ls_pj_share, ls_total = total)

# ---- 4. Calibration: local Peronist share vs. presidential Peronist share --------
# Uses the 9 Conurbano partidos where FREJULI ran local candidates AND that
# appear in Lupu & Stokes.
calib <- junta |>
  filter(role == "calibration") |>
  left_join(ls73, by = c("ls_department" = "department")) |>
  mutate(gap = ls_pj_share - muni_frejuli_share)

print(calib |> select(partido_1973, total_calc, ls_total, muni_frejuli_share, ls_pj_share, gap))
adj <- mean(calib$gap)
cat(sprintf("Mean gap (presidential minus local): %.4f  (sd %.4f, min %.4f, max %.4f)\n",
            adj, sd(calib$gap), min(calib$gap), max(calib$gap)))

# ---- 5. Check the blank-ballot proxy where FREJULI skipped the local race --------
blank_check <- junta |>
  filter(role == "blank-proxy check") |>
  left_join(ls73, by = c("ls_department" = "department")) |>
  mutate(gap = ls_pj_share - muni_blank_share)
print(blank_check |> select(partido_1973, muni_blank_share, ls_pj_share, gap))

# ---- 6. Estimates for the four target partidos ----------------------------------
est <- junta |>
  filter(role == "target") |>
  mutate(
    method = if_else(frejuli_ran_locally,
                     "local FREJULI share + mean calibration gap",
                     "local blank-ballot share (FREJULI did not run locally)"),
    pj_share_est = if_else(frejuli_ran_locally,
                           muni_frejuli_share + adj,
                           muni_blank_share),
    pj_votes_est = round(pj_share_est * total_calc),
    pj_imputed   = 1L
  ) |>
  select(partido_1973, pdf_page, total_calc, pj_share_est, pj_votes_est, method, pj_imputed)
print(est)

# Florencio Varela: how much does the source error matter?
fv <- junta |> filter(partido_1973 == "Florencio Varela")
cat(sprintf("Florencio Varela blank share: %.4f using sum of parts (%d); %.4f using printed total (%d); %.4f if the blank count is what's wrong\n",
            fv$blank_votes / fv$total_calc, fv$total_calc,
            fv$blank_votes / fv$total_votes, fv$total_votes,
            (fv$total_votes - fv$valid_votes - fv$null_votes) / fv$total_votes))

write_csv(est, paste0(proc_data,"frejuli_1973_imputed.csv"))
