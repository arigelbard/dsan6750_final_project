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

vict_raw <- read_csv(paste0(raw_data, "victimas-accionar-represivo-ilegal.csv"),
                     show_col_types = FALSE, locale = locale(encoding = "UTF-8"))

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

### CCD type, read from the name ------------------------------------------------------
# The registry has no field for the kind of site, so ccd_type comes from keywords in the
# name and the alternative name. Rules are applied in order; the first match wins:
#   1. other_site     houses NEAR a facility (CERCANA A / FRENTE A / CERCA DE),
#                     e.g. the casa-quintas next to Campo de Mayo
#   2. prison         UNIDAD PENAL, CARCEL, PENITENCIARIO
#   3. police_station COMISARIA, SUBCOMISARIA, DESTACAMENTO
#   4. police_other   POLICIA, BRIGADA DE (investigaciones), UNIDAD REGIONAL, ...
#                     (checked before military: "Cuerpo de Infanteria de la Policia"
#                     lists a REGIMIENTO in its alternative name)
#   5. military       REGIMIENTO, BATALLON, ARMADA, AERONAUTICA, BRIGADA AEREA, CAMPO DE MAYO,
#                     PREFECTURA (the coast guard, then under the Navy), ...
#   6. civilian_public civilian state buildings: HOSPITAL, UNIVERSIDAD (e.g. Hospital Posadas,
#                     the University of La Plata shed). Military hospitals are caught by rule 5
#                     and Hospital Borda (Unidad Penal 20) by rule 2.
#   7. other_site     everything else: houses, quintas, abandoned buildings, the ship, AND
#                     police/military buildings whose name doesn't say so (e.g. nicknames).
#                     Not necessarily state-owned: some houses were rented, borrowed or seized.
# The other_site names were checked by hand against their records; four police buildings
# with uninformative names are reclassified manually below.
ccd_gba <- ccd_gba |>
  mutate(
    name_ascii = paste(nombre, coalesce(otra_denom, "")) |>
      stringi::stri_trans_general("Latin-ASCII") |>
      toupper(),
    ccd_type = case_when(
      str_detect(name_ascii, "CERCANA A|FRENTE A|CERCA DE") ~ "other_site",
      str_detect(name_ascii, "UNIDAD PENAL|CARCEL|PENITENCIAR") ~ "prison",
      str_detect(name_ascii, "COMISARIA|DESTACAMENTO") ~ "police_station",
      str_detect(name_ascii, paste0("POLICIA|BRIGADA DE|BRIGADA GUEMES|BRIGADA FEMENINA|CUATRER|",
                                    "UNIDAD REGIONAL|COORDINACION FEDERAL|SEGURIDAD FEDERAL|",
                                    "COMANDO RADIOELECTRICO|INTELIGENCIA DE BUENOS AIRES")) ~ "police_other",
      str_detect(name_ascii, paste0("REGIMIENTO|BATALLON|COMPANIA DE|CAMPO DE MAYO|ESCUELA DE MECANICA|",
                                    "ARMADA|NAVAL|AERONAUTICA|BRIGADA AEREA|VIGILANCIA AEREA|ARTILLERIA|",
                                    "EJERCITO|ARSENAL|COMANDO DE|MILITAR|PREFECTURA")) ~ "military",
      # civilian state buildings (after military, so military hospitals are already caught)
      str_detect(name_ascii, "HOSPITAL|UNIVERSIDAD") ~ "civilian_public",
      TRUE ~ "other_site"
    ),
    # Manual fixes: sites run inside police buildings whose names don't say so
    # (Olimpo = 1, Pozo de Banfield = 42, Pozo de Quilmes = 44, Club Atletico = 50)
    ccd_type = if_else(cod_ccd %in% c(1, 42, 44, 50), "police_other", ccd_type)
  ) |>
  select(-name_ascii)

# count(ccd_gba |> filter(corroborado), ccd_type)   # check the totals

#########################
##### Election Data #####
#########################

## Lupu & Stokes (2009) has no 1973 results for Moron, Esteban Echeverria, General
## Sarmiento or Florencio Varela. Their Peronist share is imputed from the same-day
## local election results (see impute_frejuli_1973.R and the methods doc).
##
## For 1973 Lupu & Stokes records only Peronist (pj) and Radical (ucr) votes, the total,
## and the effective number of parties (enp). Everything else (Manrique, Alende, Nueva
## Fuerza, small left parties, blank and null ballots) is only the remainder.
## pj is the main covariate; ucr and enp are kept for robustness checks. They are
## missing for the four imputed partidos, and enp is also missing for the city.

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
            ucr_votes   = ucr,
            enp         = enp,
            total_votes = total,
            pop_1973    = pop,
            pj_imputed  = 0L,
            source      = "Lupu & Stokes")

# Lupu & Stokes splits the city into 27 electoral districts with no matching
# boundaries, so add up the votes (not the shares) to get one citywide figure.
# Population is NOT summed here: 7 of the 27 rows have missing pop. It comes from
# the census below instead. enp can't be summed either (it needs every party's share,
# not just pj and ucr), so it stays missing for the city.
caba73 <- elec73 |>
  filter(province == "Capital Federal") |>
  summarise(partido_1973 = "Ciudad de Buenos Aires",
            pj_votes     = sum(pj),
            ucr_votes    = sum(ucr),
            total_votes  = sum(total)) |>
  mutate(pj_imputed = 0L,
         source     = "Lupu & Stokes (27 circunscripciones summed)")

# The imputed partidos (Peronist votes only; ucr_votes and enp become NA in bind_rows)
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
##### Victim Data #####
#######################

# RUVTE victims. The abduction place is free text, "date   locality  partido  province",
# with fields separated by 2+ spaces. Exact locations are unknown, so victims are
# counted by 1973 unit. Only the 1976-83 dictatorship years are kept; undated records
# are kept too.
vict_years <- 1976:1983

# Upper-case names in the victims file -> project unit names.
# Partidos created in 1994-95 map back to their 1973 parent (same as the crosswalk).
unit_names  <- c(unique(crosswalk$partido_1973))
vict_lookup <- c(
  setNames(unit_names, toupper(unit_names)),   # e.g. "LA PLATA" -> "La Plata"
  "MALVINAS ARGENTINAS" = "General Sarmiento",
  "SAN MIGUEL"          = "General Sarmiento",
  "JOSE C. PAZ"         = "General Sarmiento",
  "HURLINGHAM"          = "Moron",
  "ITUZAINGO"           = "Moron",
  "EZEIZA"              = "Esteban Echeverria"
)

vict_gba <- vict_raw |>
  mutate(
    lugar      = stringi::stri_trans_general(fecha_lugar_detencion_secuestro, "Latin-ASCII"),
    parts      = str_split(str_trim(lugar), "\\s{2,}"),
    prov_txt   = map_chr(parts, \(p) p[length(p)]),
    part_txt   = map_chr(parts, \(p) if (length(p) >= 3) p[length(p) - 1] else NA_character_),
    year       = as.integer(str_extract(map_chr(parts, 1), "19\\d{2}")),
    part_clean = part_txt |>
      str_remove("\\s*\\(ex .*\\)$") |>             # "HURLINGHAM (ex partido de MORON)" -> "HURLINGHAM"
      str_replace("^GRAL\\. ", "GENERAL ") |>
      str_replace("^ALMTE\\. ", "ALMIRANTE ") |>
      str_squish(),
    partido_1973 = case_when(
      prov_txt == "CAPITAL FEDERAL" ~ "Ciudad de Buenos Aires",
      prov_txt == "BUENOS AIRES"    ~ unname(vict_lookup[part_clean]),
      TRUE                          ~ NA_character_
    )
  ) |>
  filter(is.na(year) | year %in% vict_years)

# Checks
# sum(!is.na(vict_gba$partido_1973))      # victims matched to a study unit
# vict_gba |> filter(prov_txt == "BUENOS AIRES", is.na(partido_1973)) |>
#   count(part_clean, sort = TRUE)        # unmatched: mostly partidos outside the study area

vict_counts <- vict_gba |>
  filter(!is.na(partido_1973)) |>
  count(partido_1973, name = "n_vict")

vict_gba <- vict_gba |>
  filter(!is.na(partido_1973)) |>
  select(id_unico_ruvte, tipificacion_ruvte, year, lugar, partido_1973)

#######################
##### Final merge #####
#######################

elec_gba73 <- bind_rows(caba73, ba73, imp73) |>
  left_join(select(pop_manual, partido_1973, pop_manual), by = "partido_1973") |>
  mutate(pop_1973    = coalesce(pop_1973, pop_manual),
         pj_share    = pj_votes / total_votes,
         ucr_share   = ucr_votes / total_votes,
         other_share = 1 - pj_share - ucr_share) |>   # all other parties + blank + null
  select(-pop_manual) |>
  arrange(partido_1973)

# CCD counts per 1973 unit (all 21 units have at least one CCD, but keep zeros just in case)
ccd_counts <- ccd_gba |>
  group_by(partido_1973) |>
  summarise(n_ccd_all  = n(),
            n_ccd_corr = sum(corroborado))

units_gba73 <- elec_gba73 |>
  left_join(ccd_counts,  by = "partido_1973") |>
  left_join(vict_counts, by = "partido_1973") |>
  mutate(across(c(n_ccd_all, n_ccd_corr, n_vict), ~ replace_na(.x, 0L)),
         ccd_per_100k  = n_ccd_corr / pop_1973 * 1e5,
         vict_per_100k = n_vict     / pop_1973 * 1e5,
         pj10          = pj_share * 10,   # Peronist share in units of 10 percentage points
         capital       = as.integer(partido_1973 %in% c("Ciudad de Buenos Aires", "La Plata")))  # national / provincial seats of government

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
  # The Georef boundaries are heavily simplified (5-49 vertices per unit), and each polygon
  # was simplified separately, so the borders of neighbouring comunas / 1994 splits don't
  # meet exactly. The dissolve above leaves those gaps as holes and slits inside a unit.
  #   1. Grow each unit by 200 m and shrink it back: closes slits narrower than ~400 m.
  #   2. Drop every hole (keep only outer rings): none of the 21 units has a real enclave.
  # Gaps BETWEEN neighbouring units are not affected.
  # (Proper fix for later: full-resolution 1970/1980 census boundaries.)
  st_buffer(200) |>
  st_buffer(-200) |>
  st_make_valid() |>
  st_collection_extract("POLYGON") |>
  left_join(units_gba73, by = "partido_1973")          # attach votes, population, CCD and victim counts

# Keep only the outer ring of each polygon, i.e. remove all holes
drop_holes <- function(geom) {
  st_sfc(lapply(geom, \(g) {
    if (inherits(g, "POLYGON")) st_polygon(g[1]) else st_multipolygon(lapply(g, \(p) p[1]))
  }), crs = st_crs(geom))
}
st_geometry(units_sf) <- drop_holes(st_geometry(units_sf))
# table(lengths(st_cast(st_geometry(units_sf), "POLYGON")))   # all 1s = no holes left

# Area and population density
units_sf$area_km2 <- as.numeric(st_area(units_sf)) / 1e6
units_sf <- units_sf |> mutate(pop_dens = pop_1973 / area_km2)   # people per km2

# nrow(units_sf)   # should be 21

# Points on the coast can fall just outside the polygons. Move any such point to the
# nearest spot 25 m inside its nearest unit, and flag it.
snap_inside <- function(pts, polys, inset = 25) {
  out <- lengths(st_intersects(pts, polys)) == 0
  pts$snapped <- out
  if (!any(out)) return(pts)
  message(sum(out), " point(s) outside the units moved inside: ",
          paste(pts$nombre[out], collapse = "; "))
  idx    <- st_nearest_feature(pts[out, ], polys)
  shrunk <- st_buffer(st_geometry(polys)[idx], -inset)
  lines  <- st_nearest_points(st_geometry(pts)[out], shrunk, pairwise = TRUE)
  new    <- st_cast(lines, "POINT")[c(FALSE, TRUE)]   # second end of each line = point on the shrunk polygon
  g      <- st_geometry(pts)
  g[out] <- new
  st_geometry(pts) <- g
  pts
}
ccd_sf <- snap_inside(ccd_sf, units_sf)   # lat/lon columns keep the original coordinates

# Check: does each CCD fall inside the unit its code says?
ccd_check <- ccd_sf |>
  st_join(select(units_sf, unit_from_map = partido_1973), join = st_within) |>
  filter(is.na(unit_from_map) | unit_from_map != partido_1973)
# nrow(ccd_check)  # 0 is ideal; inspect any rows

##################
##### Saving #####
##################

write_csv(ccd_gba,     paste0(proc_data, "ccd_gba.csv"))
write_csv(elec_gba73,  paste0(proc_data, "elec_gba_1973.csv"))
write_csv(st_drop_geometry(units_sf), paste0(proc_data, "units_gba_1973.csv"))   # includes area and density
write_csv(vict_gba,    paste0(proc_data, "vict_gba.csv"))

# List for checking the CCD types by hand (other_site first)
ccd_gba |>
  select(cod_ccd, nombre, otra_denom, direccion, partido_1973, corroborado, ccd_type) |>
  arrange(ccd_type != "other_site", ccd_type, nombre) |>
  write_csv(paste0(proc_data, "ccd_type_review.csv"))

# Spatial versions (GeoPackage keeps geometry and CRS; CSV can't)
st_write(ccd_sf,   paste0(proc_data, "ccd_gba.gpkg"),         delete_dsn = TRUE, quiet = TRUE)
st_write(units_sf, paste0(proc_data, "units_gba_1973.gpkg"),  delete_dsn = TRUE, quiet = TRUE)