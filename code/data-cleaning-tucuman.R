##### data-cleaning-tucuman.R: raw data -> processed data for Tucumán #####
#
# Same steps as data-cleaning.R (Greater Buenos Aires), for the province of Tucumán.
# The outputs use the same column names as the GBA files, so 00_setup.R and the
# analysis scripts 01-05 run unchanged with options(ccd_region = "tucuman").
# The unit name column is still called partido_1973 for that reason; for Tucumán it
# holds the 1973 departamento.
#
# What is different from GBA:
#   * Units: Tucumán had 11 departamentos in 1973. Ley 4518 (1976) created 6 more from
#     them, so today's 17 departamentos are mapped back to their 1973 parent (crosswalk).
#   * Votes: Lupu & Stokes has all 11 departamentos for 1973, so nothing is imputed.
#   * Victims: the repression in Tucumán started with Operativo Independencia (decree
#     261/75, February 1975), a year before the coup, so victims from 1975 are kept.
#   * CRS: POSGAR 2007 / Argentina 3 (EPSG:5345, central meridian 66 W) instead of zone 5.
#   * CCD types: one more class, sugar_mill (ingenios), and rules for names that only
#     appear in Tucumán (BASE MILITAR, GENDARMERIA, schools, ...).
#
# Outputs (data/processed-data/): ccd_tuc.csv / .gpkg, units_tuc_1973.csv / .gpkg,
#   elec_tuc_1973.csv, vict_tuc.csv, ccd_type_review_tuc.csv

library(tidyverse)
library(readxl)
library(haven)
library(sf)

dir       <- "/home/jupyter-ag2635/final_project/"
raw_data  <- paste0(dir, "data/raw-data/")
proc_data <- paste0(dir, "data/processed-data/")

### Importing raw data (same files and renaming as data-cleaning.R)
ccd_raw <- read_xlsx(paste0(raw_data, "Centros clandestinos de detención - Argentina.xlsx")) |>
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

elec_raw <- read_dta(paste0(raw_data, "argentina_ecological_data.dta"))

vict_raw <- read_csv(paste0(raw_data, "victimas-accionar-represivo-ilegal.csv"),
                     show_col_types = FALSE, locale = locale(encoding = "UTF-8"))

#####################
##### Crosswalk #####
#####################

# Today's 17 departamentos (INDEC codes) -> the 1973 departamento they belonged to.
# Unit names are spelled as in Lupu & Stokes (plain ASCII), so the votes join directly.
# The six departamentos created by Ley 4518 (1976):
#   Juan Bautista Alberdi  from Rio Chico
#   La Cocha               from Graneros
#   Lules                  from Famailla
#   Tafi del Valle         from Tafi (the old department, "Tafi II" in the 1895 census)
#   Yerba Buena            from Capital, Famailla and Tafi; the town itself was a comuna
#                          of Tafi, so it is assigned to Tafi
#   Simoca                 from Chicligasta, Monteros and Rio Chico; assigned to Monteros.
#                          Check: Monteros + Simoca grew 30% from 1973 to 1983, the same
#                          as the province (29%); Chicligasta + Simoca would be +46%.
#                          Simoca has no CCDs, so this only moves its area and 8 victims.
# Tafi Viejo is today's name for what was left of the old Tafi department.
crosswalk_tuc <- tribble(
  ~cod_depto, ~partido_1973,
  "90007", "Burruyacu",
  "90014", "Cruz Alta",
  "90021", "Chicligasta",
  "90028", "Famailla",
  "90035", "Graneros",
  "90042", "Rio Chico",     # Juan Bautista Alberdi, created 1976
  "90049", "Graneros",      # La Cocha, created 1976
  "90056", "Leales",
  "90063", "Famailla",      # Lules, created 1976
  "90070", "Monteros",
  "90077", "Rio Chico",
  "90084", "Capital",
  "90091", "Monteros",      # Simoca, created 1976 (approximate, see above)
  "90098", "Tafi",          # Tafi del Valle, created 1976
  "90105", "Tafi",          # Tafi Viejo
  "90112", "Trancas",
  "90119", "Tafi"           # Yerba Buena, created 1976
)

####################
##### CCD Data #####
####################

ccd_tuc <- ccd_raw |>
  filter(cod_prov == "90") |>
  left_join(crosswalk_tuc, by = "cod_depto") |>
  mutate(corroborado = estado == 1)
stopifnot(!anyNA(ccd_tuc$partido_1973))   # every CCD has a 1973 unit
# nrow(ccd_tuc); sum(ccd_tuc$corroborado)   # 81 sites, 77 corroborated

# Notes on the coordinates:
#   * Two pairs of sites share identical coordinates: Base Militar de Santa Lucia /
#     Comisaria de Santa Lucia, and Base Militar de Lules / Villa Nougues. The second
#     looks like a placeholder location for Villa Nougues (a village up the mountain from
#     Lules). Kept as is, as in GBA; 05_sensitivity.R drops duplicates as a check.
#   * Comisaria de Ingenio San Juan is coded Cruz Alta but its point falls just inside
#     Capital on the (simplified) Georef boundary. n_spatial in 00_setup.R counts it in
#     Capital; n_ccd_corr below counts it in Cruz Alta.

### CCD type, read from the name ------------------------------------------------------
# Same idea as data-cleaning.R; rules applied in order, first match wins.
#   1. other_site      near a facility (CERCANA A / FRENTE A / CONTIGUO A ...)
#   2. prison          UNIDAD PENAL, CARCEL
#   3. police_station  COMISARIA, DESTACAMENTO (incl. "Comisaria de Ingenio San Juan")
#   4. military        BASE MILITAR, BRIGADA DE INFANTERIA (checked before police, because
#                      the police rule looks for "BRIGADA DE INVESTIGACIONES"; and before
#                      sugar mills: "Base Militar Ingenio La Corona" was an army base)
#   5. police_other    POLICIA, BRIGADA DE INVESTIGACIONES, COMANDO RADIOELECTRICO,
#                      BOMBEROS (the fire brigade was part of the provincial police)
#   6. military        REGIMIENTO, BATALLON, ARSENAL, COMANDO, GENDARMERIA, ...
#   7. sugar_mill      INGENIO (working or closed sugar mills; new for Tucumán)
#   8. civilian_public schools, the university, the dispensary, the reformatory and
#                      children's home, the dam, the power and gas plants. Many schools
#                      were used as army bases during Operativo Independencia.
#   9. other_site      houses, fincas, the motel, the hosteria, rural places
ccd_tuc <- ccd_tuc |>
  mutate(
    name_ascii = paste(nombre, coalesce(otra_denom, "")) |>
      stringi::stri_trans_general("Latin-ASCII") |>
      toupper(),
    ccd_type = case_when(
      str_detect(name_ascii, "CERCANA A|FRENTE A|CERCA DE|CONTIGUO A") ~ "other_site",
      str_detect(name_ascii, "UNIDAD PENAL|CARCEL|PENITENCIAR") ~ "prison",
      str_detect(name_ascii, "COMISARIA|DESTACAMENTO") ~ "police_station",
      str_detect(name_ascii, "BASE MILITAR|BRIGADA DE INFANTERIA") ~ "military",
      str_detect(name_ascii, "POLICIA|BRIGADA DE INVESTIGACIONES|COMANDO RADIOELECTRICO|BOMBEROS") ~ "police_other",
      str_detect(name_ascii, "REGIMIENTO|BATALLON|ARSENAL|COMANDO|EJERCITO|MILITAR|GENDARMERIA|AERONAUTICA") ~ "military",
      str_detect(name_ascii, "INGENIO") ~ "sugar_mill",
      str_detect(name_ascii, paste0("ESCUELA|ESCUELITA|COLEGIO|UNIVERSI|HOSPITAL|DISPENSARIO|",
                                    "HOGAR DE MENORES|REFORMATORIO|DIQUE|USINA|PLANTA DE GAS")) ~ "civilian_public",
      TRUE ~ "other_site"
    )
  ) |>
  select(-name_ascii)

# count(filter(ccd_tuc, corroborado), ccd_type)
# Expected (corroborated): police_station 27, civilian_public 16, military 11,
# other_site 10, police_other 6, sugar_mill 5, prison 2

#########################
##### Election Data #####
#########################

# March 11 1973 presidential election (month 3, pres 1), as for GBA.
# All 11 Tucumán departamentos are in Lupu & Stokes, with pj, ucr, enp and pop.
tuc73 <- elec_raw |>
  mutate(across(c(province, department), as.character)) |>
  filter(year == 1973, month == 3, pres == 1, province == "Tucuman") |>
  transmute(partido_1973 = department,
            pj_votes     = pj,
            ucr_votes    = ucr,
            enp          = enp,
            total_votes  = total,
            pop_1973     = pop,
            pj_imputed   = 0L,
            source       = "Lupu & Stokes")
stopifnot(nrow(tuc73) == 11, setequal(tuc73$partido_1973, crosswalk_tuc$partido_1973))

elec_tuc73 <- tuc73 |>
  mutate(pj_share    = pj_votes / total_votes,
         ucr_share   = ucr_votes / total_votes,
         other_share = 1 - pj_share - ucr_share) |>
  arrange(partido_1973)

#######################
##### Victim Data #####
#######################

# Same parsing as data-cleaning.R: "date   locality  departamento  province".
# Years kept: 1975-1983 (Operativo Independencia from February 1975, then the
# dictatorship), plus undated records. 22 Tucumán records name no departamento and
# can't be placed; 1970-74 records (17) are dropped by the year filter.
vict_years_tuc <- 1975:1983

vict_lookup_tuc <- c(
  "BURRUYACU"             = "Burruyacu",
  "CAPITAL"               = "Capital",
  "CHICLIGASTA"           = "Chicligasta",
  "CRUZ ALTA"             = "Cruz Alta",
  "FAMAILLA"              = "Famailla",
  "GRANEROS"              = "Graneros",
  "LEALES"                = "Leales",
  "MONTEROS"              = "Monteros",
  "RIO CHICO"             = "Rio Chico",
  "TRANCAS"               = "Trancas",
  # departamentos created in 1976 -> 1973 parent (same as the crosswalk)
  "JUAN BAUTISTA ALBERDI" = "Rio Chico",
  "LA COCHA"              = "Graneros",
  "LULES"                 = "Famailla",
  "SIMOCA"                = "Monteros",
  "TAFI DEL VALLE"        = "Tafi",
  "TAFI VIEJO"            = "Tafi",
  "YERBA BUENA"           = "Tafi"
)

vict_tuc <- vict_raw |>
  mutate(
    lugar      = stringi::stri_trans_general(fecha_lugar_detencion_secuestro, "Latin-ASCII"),
    parts      = str_split(str_trim(lugar), "\\s{2,}"),
    prov_txt   = map_chr(parts, \(p) p[length(p)]),
    part_txt   = map_chr(parts, \(p) if (length(p) >= 3) p[length(p) - 1] else NA_character_),
    year       = as.integer(str_extract(map_chr(parts, 1), "19\\d{2}")),
    part_clean = str_squish(part_txt),
    partido_1973 = if_else(prov_txt == "TUCUMAN", unname(vict_lookup_tuc[part_clean]), NA_character_)
  ) |>
  filter(is.na(year) | year %in% vict_years_tuc)

# Checks
# vict_tuc |> filter(prov_txt == "TUCUMAN", is.na(partido_1973)) |> count(part_clean)  # should be only NA
# sum(!is.na(vict_tuc$partido_1973))   # 638

vict_counts_tuc <- vict_tuc |>
  filter(!is.na(partido_1973)) |>
  count(partido_1973, name = "n_vict")

vict_tuc <- vict_tuc |>
  filter(!is.na(partido_1973)) |>
  select(id_unico_ruvte, tipificacion_ruvte, year, lugar, partido_1973)

#######################
##### Final merge #####
#######################

ccd_counts_tuc <- ccd_tuc |>
  group_by(partido_1973) |>
  summarise(n_ccd_all  = n(),
            n_ccd_corr = sum(corroborado))

units_tuc73 <- elec_tuc73 |>
  left_join(ccd_counts_tuc,  by = "partido_1973") |>
  left_join(vict_counts_tuc, by = "partido_1973") |>
  mutate(across(c(n_ccd_all, n_ccd_corr, n_vict), ~ replace_na(.x, 0L)),   # Trancas: 0 victims
         ccd_per_100k  = n_ccd_corr / pop_1973 * 1e5,
         vict_per_100k = n_vict     / pop_1973 * 1e5,
         pj10          = pj_share * 10,
         capital       = as.integer(partido_1973 == "Capital"))   # provincial seat of government

#######################
##### Spatial data ####
#######################

# POSGAR 2007 / Argentina 3 (central meridian 66 W): Tucumán lies between 64.5 and 66.2 W.
crs_tuc <- 5345

ccd_sf <- ccd_tuc |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE) |>
  st_transform(crs_tuc)

deptos_raw <- st_read(paste0(raw_data, "departamentos.geojson"), quiet = TRUE)

# Today's 17 departamentos dissolved into the 11 units of 1973, with the same clean-up
# as GBA (close slits between separately simplified polygons, then drop holes).
units_sf <- deptos_raw |>
  mutate(cod_depto = id) |>
  filter(cod_depto %in% crosswalk_tuc$cod_depto) |>
  left_join(crosswalk_tuc, by = "cod_depto") |>
  st_transform(crs_tuc) |>
  st_make_valid() |>
  group_by(partido_1973) |>
  summarise(.groups = "drop") |>
  st_buffer(200) |>
  st_buffer(-200) |>
  st_make_valid() |>
  st_collection_extract("POLYGON") |>
  left_join(units_tuc73, by = "partido_1973")

drop_holes <- function(geom) {
  st_sfc(lapply(geom, \(g) {
    if (inherits(g, "POLYGON")) st_polygon(g[1]) else st_multipolygon(lapply(g, \(p) p[1]))
  }), crs = st_crs(geom))
}
st_geometry(units_sf) <- drop_holes(st_geometry(units_sf))

units_sf$area_km2 <- as.numeric(st_area(units_sf)) / 1e6
units_sf <- units_sf |> mutate(pop_dens = pop_1973 / area_km2)
stopifnot(nrow(units_sf) == 11)
# sum(units_sf$area_km2)   # about 22,500 km2

# Move any point that falls outside the units (e.g. at the provincial border) inside
snap_inside <- function(pts, polys, inset = 25) {
  out <- lengths(st_intersects(pts, polys)) == 0
  pts$snapped <- out
  if (!any(out)) return(pts)
  message(sum(out), " point(s) outside the units moved inside: ",
          paste(pts$nombre[out], collapse = "; "))
  idx    <- st_nearest_feature(pts[out, ], polys)
  shrunk <- st_buffer(st_geometry(polys)[idx], -inset)
  lines  <- st_nearest_points(st_geometry(pts)[out], shrunk, pairwise = TRUE)
  new    <- st_cast(lines, "POINT")[c(FALSE, TRUE)]
  g      <- st_geometry(pts)
  g[out] <- new
  st_geometry(pts) <- g
  pts
}
ccd_sf <- snap_inside(ccd_sf, units_sf)

### Distance to Famailla --------------------------------------------------------------
# Famailla was the tactical command post of Operativo Independencia from February 1975
# and the site of the first CCD ("La Escuelita"). Its distance is the "something else"
# covariate for Tucumán (see 00_setup.R). Point = town centre, approximate.
famailla <- st_sfc(st_point(c(-65.4025, -27.0533)), crs = 4326) |> st_transform(crs_tuc)
ccd_sf$dist_famailla_km   <- as.numeric(st_distance(ccd_sf, famailla)) / 1000
units_sf$dist_famailla_km <- as.numeric(st_distance(st_point_on_surface(st_geometry(units_sf)), famailla)) / 1000

# Check: does each CCD fall inside the unit its code says?
ccd_check <- ccd_sf |>
  st_join(select(units_sf, unit_from_map = partido_1973), join = st_within) |>
  filter(is.na(unit_from_map) | unit_from_map != partido_1973)
# ccd_check |> select(nombre, partido_1973, unit_from_map)   # expect 1: Comisaria de Ingenio San Juan

##################
##### Saving #####
##################

write_csv(ccd_tuc,     paste0(proc_data, "ccd_tuc.csv"))
write_csv(elec_tuc73,  paste0(proc_data, "elec_tuc_1973.csv"))
write_csv(st_drop_geometry(units_sf), paste0(proc_data, "units_tuc_1973.csv"))
write_csv(vict_tuc,    paste0(proc_data, "vict_tuc.csv"))

ccd_tuc |>
  select(cod_ccd, nombre, otra_denom, direccion, partido_1973, corroborado, ccd_type) |>
  arrange(ccd_type != "other_site", ccd_type, nombre) |>
  write_csv(paste0(proc_data, "ccd_type_review_tuc.csv"))

st_write(ccd_sf,   paste0(proc_data, "ccd_tuc.gpkg"),        delete_dsn = TRUE, quiet = TRUE)
st_write(units_sf, paste0(proc_data, "units_tuc_1973.gpkg"), delete_dsn = TRUE, quiet = TRUE)
