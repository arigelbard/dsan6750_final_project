##### This Script cleans the data in the raw-data folder. 
library(tidyverse)
library(readxl)
library(haven)

dir       <- "/home/jupyter-ag2635/final_project/"
code      <- paste0(dir,"code/")
raw_data  <- paste0(dir,"data/raw-data/")
proc_data <- paste0(dir,"data/processed-data/")
outputs   <- paste0(dir,"outputs/")

### Importing raw data
ccd_raw <- read_xlsx(paste0(raw_data,"Centros clandestinos de detención - Argentina.xlsx")) |>
  rename(
    cod_ccd    = `Código`,
    nombre     = `Nombre`,
    localidad  = `Localidad`,
    otra_denom = `Otra denominación`,
    direccion  = `Dirección`,
    estado     = `Estado`,
    lat        = `Latitud`,
    lon        = `Longitud`,
    cod_prov   = `Código de provincia`,
    prov       = `Nombre de provincia`,
    cod_depto  = `Código de departamento`,
    depto      = `Nombre de departamento`,
    cod_radio  = `Código de radio`
  )

elec_raw <- read_dta(paste0(raw_data,"argentina_ecological_data.dta"))

####################
##### CCD Data #####
####################

# Filter the dataset to be just Buenos Aires and the area around it. Also include La Plata since it's an important part of the area and had a lot of CCDs.
gba_partidos <- c("06028", "06035", "06091", "06260", "06270", "06274", "06371", "06408", "06410", "06412",
                  "06427", "06434", "06490", "06515", "06539", "06560", "06568", "06658", "06749", "06756",
                  "06760", "06805", "06840", "06861", "06441")

ccd_gba <- ccd_raw |>
  filter(cod_prov == "02" | cod_depto %in% gba_partidos) |>
  mutate(corroborado = estado == 1)

# nrow(ccd_gba)
# sum(ccd_gba$corroborado)
# count(ccd_gba, prov)
# summary(ccd_gba[, c("lat", "lon")])

#########################
##### Election Data #####
#########################

## The election data from Lupu & Stokes (2009) is missing some important areas so instead, I took local election resutls and extrapolated it to the presidential election to merge with Lupu & Stokes. 

# source(paste0(code,"impute_frejuli_1973.R"))
imp_elec <- read_csv(paste0(proc_data,"frejuli_1973_imputed.csv"))

# Lupu & Stokes has three 1973 rows per department; month 3 + pres 1 is this one.
elec73 <- elec_raw |>
  mutate(across(c(province, department), as.character)) |>
  filter(year == 1973, month == 3, pres == 1)

# Left: name as spelled in Lupu & Stokes. Right: name used in this project
# (plain ASCII, matching frejuli_1973_imputed.csv).
study_partidos <- tribble(
  ~department,          ~partido_1973,
  "Almirante Brown",    "Almirante Brown",
  "Avellaneda",         "Avellaneda",
  "Berazategui",        "Berazategui",
  "General San Martin", "General San Martin",
  "La Plata",           "La Plata",
  "Lanus",              "Lanus",
  "Lomas de Zamora",    "Lomas de Zamora",
  "Matanza",            "La Matanza",
  "Merlo",              "Merlo",
  "Moreno",             "Moreno",
  "Quilmes",            "Quilmes",
  "San Fernando",       "San Fernando",
  "San Isidro",         "San Isidro",
  "3 de Febrero",       "Tres de Febrero",
  "Tigre",              "Tigre",
  "Vicente Lopez",      "Vicente Lopez"
)

ba73 <- elec73 |>
  filter(province == "Buenos Aires") |>          # province first: other provinces reuse names like San Martin
  inner_join(study_partidos, by = "department") |>
  transmute(partido_1973,
            pj_votes    = pj,
            total_votes = total,
            pj_imputed  = 0L,
            source      = "Lupu & Stokes")

# Lupu & Stokes splits the city into 27 electoral districts with no matching boundaries, so add up the votes (not the shares) to get one citywide figure.
caba73 <- elec73 |>
  filter(province == "Capital Federal") |>
  summarise(partido_1973 = "Ciudad de Buenos Aires",
            pj_votes     = sum(pj),
            total_votes  = sum(total)) |>
  mutate(pj_imputed = 0L,
         source     = "Lupu & Stokes (27 circunscripciones summed)")

# The imputed partidos
imp73 <- imp_elec |>
  transmute(partido_1973,
            pj_votes    = pj_votes_est,
            total_votes = total_calc,
            pj_imputed  = 1L,
            source      = "Imputed from Junta Electoral 1973 local results")

# Final merge. Should have 21 rows
elec_gba73 <- bind_rows(caba73, ba73, imp73) |>
  mutate(pj_share = pj_votes / total_votes) |>
  arrange(partido_1973)

# Saving
write_csv(elec_gba73, paste0(proc_data, "elec_gba_1973.csv"))