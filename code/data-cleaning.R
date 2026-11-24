##### This script cleans the data in the raw-data folder.
library(tidyverse)
library(readxl)
library(haven)
library(sf)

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

#####################
##### Crosswalk #####
#####################

# Today's partidos (INDEC codes) -> the 1973 partido they belonged to.
# Six partidos were created in 1994-95 from older ones; they map back to their parent.
# The city (cod_prov "02") is handled separately as one unit.
crosswalk <- tribble(
  ~cod_depto, ~partido_1973,
  "06028", "Almirante Brown",
  "06035", "Avellaneda",
  "06091", "Berazategui",
  "06260", "Esteban Echeverria",
  "06270", "Esteban Echeverria",   # Ezeiza, split off 1994
  "06274", "Florencio Varela",
  "06371", "General San Martin",
  "06408", "Moron",                # Hurlingham, split off 1994
  "06410", "Moron",                # Ituzaingo, split off 1994
  "06412", "General Sarmiento",    # Jose C. Paz, split off 1994
  "06427", "La Matanza",
  "06434", "Lanus",
  "06441", "La Plata",
  "06490", "Lomas de Zamora",
  "06515", "General Sarmiento",    # Malvinas Argentinas, split off 1994
  "06539", "Merlo",
  "06560", "Moreno",
  "06568", "Moron",
  "06658", "Quilmes",
  "06749", "San Fernando",
  "06756", "San Isidro",
  "06760", "General Sarmiento",    # San Miguel, split off 1994
  "06805", "Tigre",
  "06840", "Tres de Febrero",
  "06861", "Vicente Lopez"
)

####################
##### CCD Data #####
####################

# Greater Buenos Aires: the city, the 24 Conurbano partidos, and La Plata
# (included because it is part of the metro area and had many CCDs).
ccd_gba <- ccd_raw |>
  filter(cod_prov == "02" | cod_depto %in% crosswalk$cod_depto) |>
  left_join(crosswalk, by = "cod_depto") |>
  mutate(corroborado  = estado == 1,
         partido_1973 = if_else(cod_prov == "02", "Ciudad de Buenos Aires", partido_1973))

# Note: two pairs of sites share identical coordinates (Unidad Regional / Prefectura
# de Quilmes; Hospital de Campo de Mayo / casa-quinta near Campo de Mayo). Kept as is.

#########################
##### Election Data #####
#########################

## Lupu & Stokes (2009) has no 1973 results for Moron, Esteban Echeverria, General
## Sarmiento or Florencio Varela. Their Peronist share is imputed from the same-day
## local election results (see impute_frejuli_1973.R and the methods doc).

# source(paste0(code,"impute_frejuli_1973.R"))
imp_elec <- read_csv(paste0(proc_data,"frejuli_1973_imputed.csv"), show_col_types = FALSE)

# Lupu & Stokes has three 1973 rows per department; month 3 + pres 1 is the
# March 11 presidential election (Campora).
elec73 <- elec_raw |>
  mutate(across(c(province, department), as.character)) |>
  filter(year == 1973, month == 3, pres == 1)

# Left: name as spelled in Lupu & Stokes. Right: name used in this project
# (plain ASCII, matching frejuli_1973_imputed.csv and the crosswalk).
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
            pop_1973    = pop,
            pj_imputed  = 0L,
            source      = "Lupu & Stokes")

# Lupu & Stokes splits the city into 27 electoral districts with no matching
# boundaries, so add up the votes (not the shares) to get one citywide figure.
# Population is NOT summed here: 7 of the 27 rows have missing pop. It comes from
# the census below instead.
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

##############################
##### Manual population ######
##############################

# Population for the units Lupu & Stokes doesn't cover.
# 1973 = 1970 + 0.3 * (1980 - 1970), the same interpolation Lupu & Stokes use
# (checked: Avellaneda, La Matanza and Merlo reproduce their 1973 values exactly).
# Sources:
#   Moron, E. Echeverria, F. Varela: Observatorio del Conurbano (UNGS), "Poblacion de
#     los Partidos de la RMBA por partido segun sexo, 1869-2022" (INDEC censuses).
#   General Sarmiento 1970: INDEC, "Localidades con mil y mas habitantes"
#     (urbanized portion only, so slightly low; effect on 1973 estimate ~1%).
#   General Sarmiento 1980: INDEC 1980 census, as reported on Wikipedia.
#   City: INDEC 1970 and 1980 censuses.
pop_manual <- tribble(
  ~partido_1973,            ~pop_1970, ~pop_1980,
  "Moron",                     485983,    598420,
  "Esteban Echeverria",        111150,    188923,
  "Florencio Varela",           98446,    173452,
  "General Sarmiento",         314344,    502926,
  "Ciudad de Buenos Aires",   2972453,   2922829
) |>
  mutate(pop_manual = pop_1970 + 0.3 * (pop_1980 - pop_1970))

#######################
##### Final merge #####
#######################

elec_gba73 <- bind_rows(caba73, ba73, imp73) |>
  left_join(select(pop_manual, partido_1973, pop_manual), by = "partido_1973") |>
  mutate(pop_1973 = coalesce(pop_1973, pop_manual),
         pj_share = pj_votes / total_votes) |>
  select(-pop_manual) |>
  arrange(partido_1973)

# CCD counts per 1973 unit (all 21 units have at least one CCD, but keep zeros just in case)
ccd_counts <- ccd_gba |>
  group_by(partido_1973) |>
  summarise(n_ccd_all  = n(),
            n_ccd_corr = sum(corroborado))

units_gba73 <- elec_gba73 |>
  left_join(ccd_counts, by = "partido_1973") |>
  mutate(across(c(n_ccd_all, n_ccd_corr), ~ replace_na(.x, 0L)),
         ccd_per_100k = n_ccd_corr / pop_1973 * 1e5)

#######################
##### Spatial data ####
#######################

# Projected CRS in metres, needed for spatstat and distance-based statistics.
# EPSG:5347 = POSGAR 2007 / Argentina 5 (official national system; the zone 5/6
# boundary at 58.5 W runs through the metro area, but distortion at this scale is negligible).
crs_ar <- 5347

# CCD points
ccd_sf <- ccd_gba |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE) |>   # keep lat/lon columns too
  st_transform(crs_ar)

# Departamento boundaries: Georef (Argentine government, based on IGN/INDEC).
# Download once into raw-data:
#   https://apis.datos.gob.ar/georef/api/v2.0/departamentos.geojson
# Its id field is the same 5-digit INDEC code as cod_depto (e.g. "06028").
# Run names(deptos_raw) once to confirm the field names.
deptos_raw <- st_read(paste0(raw_data, "departamentos.geojson"), quiet = TRUE)

# Today's comunas and partidos merged into the 21 units of 1973
units_sf <- deptos_raw |>
  mutate(cod_depto = id) |>
  filter(str_starts(cod_depto, "02") | cod_depto %in% crosswalk$cod_depto) |>
  left_join(crosswalk, by = "cod_depto") |>
  mutate(partido_1973 = if_else(str_starts(cod_depto, "02"), "Ciudad de Buenos Aires", partido_1973)) |>
  st_transform(crs_ar) |>
  st_make_valid() |>
  group_by(partido_1973) |>
  summarise(.groups = "drop") |>                       # dissolves comunas / 1994 splits into one polygon
  left_join(units_gba73, by = "partido_1973")          # attach votes, population, CCD counts

# nrow(units_sf)   # should be 21

# Check: does each CCD fall inside the unit its code says?
ccd_check <- ccd_sf |>
  st_join(select(units_sf, unit_from_map = partido_1973), join = st_within) |>
  filter(is.na(unit_from_map) | unit_from_map != partido_1973)
# nrow(ccd_check)  # 0 is ideal; inspect any rows (points on the coast can fall just outside)

# Study window for spatstat later: the outline of all 21 units
study_area <- st_union(units_sf)

##################
##### Saving #####
##################

write_csv(ccd_gba,     paste0(proc_data, "ccd_gba.csv"))
write_csv(elec_gba73,  paste0(proc_data, "elec_gba_1973.csv"))
write_csv(units_gba73, paste0(proc_data, "units_gba_1973.csv"))

# Spatial versions (GeoPackage keeps geometry and CRS; CSV can't)
st_write(ccd_sf,   paste0(proc_data, "ccd_gba.gpkg"),         delete_dsn = TRUE, quiet = TRUE)
st_write(units_sf, paste0(proc_data, "units_gba_1973.gpkg"),  delete_dsn = TRUE, quiet = TRUE)