##### build_comisarias_1976.R: the 1976 Federal Police comisarías of Capital Federal #####
#
# Builds the "infrastructure denominator" for Capital Federal: every Policía Federal
# comisaría seccional that existed in 1976, and whether each one was used as a CCD.
#
# Source for the list of comisarías and their jurisdictions:
#   Decreto 6580/1958 (reglamentación de la Ley Orgánica de la PFA), Artículo 5 bis,
#   which was added by Decreto 428/1976 (B.O. 12/03/1976). It lists 52 comisarías with
#   the streets that bound each jurisdiction. Comisarías 2, 14 and 26 were later redrawn
#   by Decreto 1068/1977 (B.O. 05/05/1977); the published consolidated text shows the
#   1977 version for those three.
#   https://www.argentina.gob.ar/normativa/nacional/decreto-6580-1958-183747/actualizacion
#
# Steps:
#   1. Read Art. 5 bis, one row per comisaría, from
#      raw-data/decreto_6580_art5bis_transcribed.csv (transcribed from the page above on
#      2026-12-04; streets separated by ";"). This is the default because the analysis
#      server can't reach argentina.gob.ar.
#      Optional check against the source: set refresh_decree <- TRUE. The script then
#      parses a copy of the page saved from a browser (raw-data/decreto_6580_1958.html,
#      File > Save Page As), or downloads it if no saved copy exists, and writes
#      raw-data/decreto_6580_art5bis_parsed.csv, which it uses instead.
#   2. Match the comisarías to the CCD registry (processed-data/ccd_gba.csv, written by
#      data-cleaning.R) by name ("COMISARIA 11° DE CAPITAL FEDERAL", etc.).
#   3. Addresses for the comisarías that were NOT CCDs. There is no official 1976 list of
#      station addresses, so this uses the closest available source and measures how
#      reliable it is:
#        - raw-data/pfa_comisarias_directorio_2009_transcribed.csv: a 2009 directory of
#          the PFA comisarías 1-53 (unofficial; https://lascomisarias.blogspot.com/p/policia-federal.html,
#          page dated "Copyright 2009"), transcribed on 2026-12-04.
#        - Validation: for the comisarías that WERE CCDs we have the registry address
#          (RUVTE), i.e. where the station was during the dictatorship. The script compares
#          it with the 2009 directory address. The share that agree estimates how often a
#          station was still in the same building in 2009, i.e. how far the 2009 addresses
#          can be trusted as 1976 addresses for the non-CCD stations.
#        - Corrections: raw-data/comisarias_pfa_1976_direcciones.csv (optional; columns
#          comisaria, direccion_1976, fuente) overrides the directory for any station
#          where you find a better (e.g. 1970s) source.
#   4. Coordinates for the non-CCD stations (optional): if you download the official City
#      dataset "Comisarías Policía de la Ciudad" (CSV) from
#      https://data.buenosaires.gob.ar/dataset/comisarias-policia-ciudad and save it as
#      raw-data/comisarias_policia_ciudad.csv, the script takes coordinates from it for
#      every station whose address matches one of today's stations (many still use the
#      old PFA buildings). Stations not matched are listed.
#   4b. Geocode the rest with Nominatim (tidygeocoder); results cached in
#      raw-data/comisarias_geocoded.csv. Stations that still have no coordinates are kept
#      but flagged en_analisis_espacial = 0.
#   5. Write processed-data/comisarias_pfa_1976.csv.
#
# Run after data-cleaning.R.

library(tidyverse)
library(rvest)

dir       <- "/home/jupyter-ag2635/final_project/"
raw_data  <- paste0(dir, "data/raw-data/")
proc_data <- paste0(dir, "data/processed-data/")

decree_url <- "https://www.argentina.gob.ar/normativa/nacional/decreto-6580-1958-183747/actualizacion"
decree_transcribed <- paste0(raw_data, "decreto_6580_art5bis_transcribed.csv")   # default input
decree_html        <- paste0(raw_data, "decreto_6580_1958.html")   # optional: page saved from a browser
decree_parsed      <- paste0(raw_data, "decreto_6580_art5bis_parsed.csv")      # written if refresh_decree
directory_csv <- paste0(raw_data, "pfa_comisarias_directorio_2009_transcribed.csv")
addr_csv      <- paste0(raw_data, "comisarias_pfa_1976_direcciones.csv")   # optional corrections, by hand
city_csv      <- paste0(raw_data, "comisarias_policia_ciudad.csv")         # optional, BA Data download
out_csv       <- paste0(proc_data, "comisarias_pfa_1976.csv")

addr_tol <- 50   # two addresses on the same street within this many door numbers = same building

refresh_decree <- FALSE   # TRUE = re-parse the decree from the saved HTML page or the website

n_expected <- 52          # Decreto 1068/77 confirms the Capital had 52 comisarías seccionales


##############################################
##### 1. Parse Art. 5 bis of the decree #####
##############################################

parse_art5bis <- function(src) {
  # src: a saved HTML file or the URL. For the URL, send a browser-like user agent,
  # since some government sites refuse R's default one.
  page <- if (file.exists(src)) {
    read_html(src)
  } else {
    con <- url(src, headers = c("User-Agent" = "Mozilla/5.0 (research script)"))
    on.exit(close(con))
    read_html(con)
  }
  txt  <- page |> html_element("body") |> html_text2() |> str_squish()

  # Keep only Artículo 5 bis: from its heading to the next article heading.
  start <- str_locate(txt, regex("Art[ií]culo\\s*5\\s*bis", ignore_case = TRUE))[1, "start"]
  if (is.na(start)) stop("Could not find 'Artículo 5 bis' on the page: the page layout may have changed.")
  rest <- str_sub(txt, start)
  end  <- str_locate(str_sub(rest, 20), regex("Art[ií]culo\\s*\\d+\\s*(bis|ter)?\\s*[\\.\\-–]", ignore_case = TRUE))[1, "start"]
  art  <- if (is.na(end)) rest else str_sub(rest, 1, end + 18)

  # Split before every "Comisaría Nº límites" (º, °, ª and spacing vary in the text).
  head_re <- "Comisar[ií]a\\s*(\\d+)\\s*[º°ª]?\\s*[\\.\\-–:]?\\s*(?:l[ií]mites)?\\s*:"
  pieces  <- str_split(art, regex(paste0("(?=", head_re, ")"), ignore_case = TRUE))[[1]]
  pieces  <- pieces[str_detect(pieces, regex(paste0("^", head_re), ignore_case = TRUE))]

  tibble(piece = pieces) |>
    mutate(
      comisaria = as.integer(str_match(piece, regex(head_re, ignore_case = TRUE))[, 2]),
      body      = str_remove(piece, regex(paste0("^", head_re), ignore_case = TRUE)),
      # Amendment notes are printed in brackets/parentheses after the streets,
      # e.g. "(Límites sustituidos por art. 2° del Decreto N° 1068/1977 B.O. 05/05/1977)".
      nota_texto     = str_extract(body, "[\\(\\[][^\\)\\]]*(?:Decreto|B\\.O\\.)[^\\)\\]]*[\\)\\]]"),
      limites_decreto = body |>
        str_remove_all("[\\(\\[][^\\)\\]]*(?:Decreto|B\\.O\\.)[^\\)\\]]*[\\)\\]]") |>
        str_squish() |>
        str_remove("[\\.;,\\s]+$")
    ) |>
    select(comisaria, limites_decreto, nota_texto) |>
    distinct(comisaria, .keep_all = TRUE) |>
    arrange(comisaria)
}

if (refresh_decree) {
  src <- if (file.exists(decree_html)) decree_html else decree_url
  cat("Parsing the decree from", src, "\n")
  parsed <- tryCatch(parse_art5bis(src), error = \(e) {
    warning("Could not read the decree from ", src, " (", conditionMessage(e), "). ",
            "Save the page from a browser as ", decree_html, " and try again.")
    NULL
  })
  if (!is.null(parsed)) {
    parsed |>
      mutate(fuente = decree_url, descargado = as.character(Sys.Date())) |>
      write_csv(decree_parsed)
    cat("Saved parsed decree to", decree_parsed, "\n")
  }
}

decree_file <- if (file.exists(decree_parsed)) decree_parsed else decree_transcribed
if (!file.exists(decree_file)) stop("Decree table not found: ", decree_file)
cat("Decree table used:", decree_file, "\n")
decree <- read_csv(decree_file, show_col_types = FALSE, col_types = cols(comisaria = "i", .default = "c"))

# Checks: exactly comisarías 1..52, each with some boundary text.
missing_ids <- setdiff(seq_len(n_expected), decree$comisaria)
extra_ids   <- setdiff(decree$comisaria, seq_len(n_expected))
if (length(missing_ids) || length(extra_ids)) {
  stop("Decree table doesn't have comisarías 1-", n_expected,
       ". Missing: ", paste(missing_ids, collapse = ", "),
       " | Unexpected: ", paste(extra_ids, collapse = ", "),
       ". Check the page text and the regular expressions in parse_art5bis().")
}
stopifnot(all(nchar(decree$limites_decreto) > 5))

# Which boundary version each row shows
decree <- decree |>
  mutate(version_limites = if_else(
    comisaria %in% c(2, 14, 26) | str_detect(coalesce(nota_texto, ""), "1068"),
    "Dto 1068/77 (abr 1977): differs from the March 1976 boundaries",
    "Dto 428/76 (mar 1976)"
  ))


##################################################
##### 2. Match to the CCD registry by name #####
##################################################

ccd <- read_csv(paste0(proc_data, "ccd_gba.csv"), show_col_types = FALSE)

# Comisarías of the Capital appear as "COMISARIA 11° DE CAPITAL FEDERAL"; one is listed
# just as "COMISARIA 46°". Restrict to the city so province comisarías with the same
# number (e.g. "COMISARIA 1° DE MORON") are not picked up.
ccd_com <- ccd |>
  filter(prov == "Ciudad Autónoma de Buenos Aires",
         str_detect(nombre, "^COMISARIA\\s*\\d+")) |>
  mutate(comisaria = as.integer(str_extract(nombre, "(?<=COMISARIA\\s{0,3})\\d+"))) |>
  select(comisaria, cod_ccd, ccd_nombre = nombre, ccd_direccion = direccion,
         ccd_estado = estado, ccd_corroborado = corroborado, lat, lon, comuna = depto)

if (any(duplicated(ccd_com$comisaria))) {
  stop("More than one CCD matched the same comisaría: ",
       paste(ccd_com$comisaria[duplicated(ccd_com$comisaria)], collapse = ", "))
}
unmatched <- setdiff(ccd_com$comisaria, decree$comisaria)
if (length(unmatched)) warning("CCD comisarías not in the decree list: ", paste(unmatched, collapse = ", "))

# Other CCDs registered inside or beside a comisaría without being named after it.
# El Caño (cod_ccd 74) has address "Comisaría 46ª de la PFA ...".
related <- ccd |>
  filter(prov == "Ciudad Autónoma de Buenos Aires",
         !str_detect(nombre, "^COMISARIA"),
         str_detect(coalesce(direccion, ""), regex("comisar[ií]a\\s*\\d+", ignore_case = TRUE))) |>
  mutate(comisaria = as.integer(str_extract(direccion, regex("(?<=comisar[ií]a\\s{0,3})\\d+", ignore_case = TRUE)))) |>
  group_by(comisaria) |>
  summarise(ccd_relacionado = paste0(nombre, " (cod ", cod_ccd, ")", collapse = "; "), .groups = "drop")


#########################################################
##### 3. Addresses: 2009 directory, checked against RUVTE #####
#########################################################

# Address comparison. Addresses are written differently in each source
# ("Av INGENIERO HUERGO 640" vs "Av. Ing. Huergo 650", "M. PORCEL DE PERALTA" vs
# "P. De Peralta"), so compare (a) the street-name words, ignoring accents, case and
# words like AV / GRAL / DE, and (b) the door numbers.
# Same building = at least half of the street-name words shared (Jaccard >= 0.5)
# and a door number within addr_tol of the other address's.
stop_words <- c("AV", "AVENIDA", "GRAL", "GENERAL", "ING", "INGENIERO", "CNEL", "CORONEL",
                "TTE", "TENIENTE", "DR", "DOCTOR", "PTE", "PRESIDENTE", "REP", "REPUBLICA",
                "DE", "DEL", "LA", "LAS", "LOS", "EL", "Y", "O", "E")

addr_parts <- function(x) {
  s <- toupper(stringi::stri_trans_general(coalesce(x, ""), "Latin-ASCII"))
  words <- str_extract_all(s, "[A-Z]+")[[1]]
  list(words = setdiff(words[nchar(words) >= 2], stop_words),
       nums  = as.integer(str_extract_all(s, "\\d+")[[1]]))
}

same_building <- function(a, b, tol = addr_tol) {
  map2_lgl(a, b, \(x, y) {
    if (is.na(x) || is.na(y)) return(NA)
    px <- addr_parts(x); py <- addr_parts(y)
    if (!length(px$words) || !length(py$words) || !length(px$nums) || !length(py$nums)) return(FALSE)
    jac <- length(intersect(px$words, py$words)) / length(union(px$words, py$words))
    jac >= 0.5 && any(abs(outer(px$nums, py$nums, "-")) <= tol)
  })
}

directory <- read_csv(directory_csv, show_col_types = FALSE,
                      col_types = cols(comisaria = "i", .default = "c")) |>
  select(comisaria, direccion_directorio_2009 = direccion_directorio)

comisarias <- decree |>
  left_join(ccd_com, by = "comisaria") |>
  left_join(related, by = "comisaria") |>
  left_join(directory, by = "comisaria") |>
  mutate(es_ccd = as.integer(!is.na(cod_ccd)),
         # Validation: does the 2009 address match the registry (dictatorship-era) address?
         directorio_igual_ruvte = same_building(ccd_direccion, direccion_directorio_2009))

### Validation result ------------------------------------------------------------------
val <- comisarias |> filter(es_ccd == 1, !is.na(directorio_igual_ruvte))
cat(sprintf("\nValidation: the 2009 directory matches the RUVTE address for %d of %d CCD comisarías (%.0f%%).\n",
            sum(val$directorio_igual_ruvte), nrow(val), 100 * mean(val$directorio_igual_ruvte)))
val |>
  filter(!directorio_igual_ruvte) |>
  select(comisaria, ruvte = ccd_direccion, directorio_2009 = direccion_directorio_2009) |>
  print()

### Address used for each station -------------------------------------------------------
# CCD stations: the registry address (where the CCD was).
# Others: the 2009 directory address, unless corrected in addr_csv.
comisarias <- comisarias |>
  mutate(
    direccion_1976 = coalesce(ccd_direccion, if_else(es_ccd == 0, direccion_directorio_2009, NA_character_)),
    fuente_direccion = case_when(
      !is.na(ccd_direccion) ~ "RUVTE (registro CCD 2014)",
      es_ccd == 0 & !is.na(direccion_directorio_2009) ~ "Directorio PFA 2009 (no oficial; no verificado para 1976)",
      TRUE ~ NA_character_
    )
  )

if (file.exists(addr_csv)) {
  addr <- read_csv(addr_csv, show_col_types = FALSE, col_types = cols(comisaria = "i", .default = "c")) |>
    select(comisaria, direccion_manual = direccion_1976, fuente_manual = fuente)
  comisarias <- comisarias |>
    left_join(addr, by = "comisaria") |>
    mutate(direccion_1976   = coalesce(direccion_manual, direccion_1976),
           fuente_direccion = if_else(!is.na(direccion_manual), fuente_manual, fuente_direccion)) |>
    select(-direccion_manual, -fuente_manual)
  cat("Applied", nrow(addr), "hand corrections from", addr_csv, "\n")
}


####################################################################
##### 4. Coordinates for non-CCD stations from the City dataset #####
####################################################################
# CCD stations keep the registry coordinates. For the others, take the point of a
# current Policía de la Ciudad station at the same address, if the dataset is present.

comisarias <- comisarias |>
  mutate(fuente_coord = if_else(!is.na(lat), "RUVTE (registro CCD 2014)", NA_character_))

if (file.exists(city_csv)) {
  city <- read_csv(city_csv, show_col_types = FALSE)
  names(city) <- tolower(names(city))
  # The City files have come with either lon/lat columns or a WKT "geometry" column.
  if (all(c("long", "lat") %in% names(city))) {
    city <- city |> rename(city_lon = long, city_lat = lat)
  } else if (all(c("lon", "lat") %in% names(city))) {
    city <- city |> rename(city_lon = lon, city_lat = lat)
  } else if ("geometry" %in% names(city) || "wkt" %in% names(city)) {
    wkt_col <- intersect(c("geometry", "wkt"), names(city))[1]
    xy <- sf::st_coordinates(sf::st_as_sfc(city[[wkt_col]], crs = 4326))
    city <- city |> mutate(city_lon = xy[, 1], city_lat = xy[, 2])
  } else stop("Can't find coordinates in ", city_csv, ". Columns: ", paste(names(city), collapse = ", "))
  city_dir <- if ("direccion" %in% names(city)) city$direccion else paste(city$calle, city$altura)
  city <- city |> mutate(city_direccion = city_dir, city_nombre = nombre)

  # For each station without coordinates, find the City station(s) at the same address.
  # Several City rows can share one building (e.g. a comisaría vecinal and a comunal in
  # the same station). Accept them if all the matched points are within 150 m of each
  # other (the same place); otherwise leave the station for geocoding.
  dist_m <- function(lon1, lat1, lon2, lat2) {   # equirectangular approximation, fine at this scale
    x <- (lon2 - lon1) * cos((lat1 + lat2) / 2 * pi / 180)
    sqrt(x^2 + (lat2 - lat1)^2) * 111320
  }
  city_hits <- map(comisarias$direccion_1976, \(a) {
    if (is.na(a)) return(integer(0))
    which(same_building(rep(a, nrow(city)), city$city_direccion))
  })
  pick_hit <- function(hit) {
    if (length(hit) == 0) return(NA_integer_)
    if (length(hit) == 1) return(hit)
    spread <- max(outer(seq_along(hit), seq_along(hit), \(i, j)
      dist_m(city$city_lon[hit[i]], city$city_lat[hit[i]], city$city_lon[hit[j]], city$city_lat[hit[j]])))
    if (spread <= 150) hit[1] else NA_integer_
  }
  idx <- map_int(city_hits, pick_hit)

  # Diagnostics for the non-CCD stations: how many City rows matched each address
  comisarias |>
    mutate(n_city_matches = lengths(city_hits),
           city_rows = map_chr(city_hits, \(h) paste(city$city_nombre[h], city$city_direccion[h], sep = " @ ", collapse = " | "))) |>
    filter(es_ccd == 0) |>
    select(comisaria, direccion_1976, n_city_matches, city_rows) |>
    arrange(n_city_matches != 1, comisaria) |>
    print(n = Inf, width = Inf)
  comisarias <- comisarias |>
    mutate(city_match = if_else(is.na(lat), city$city_nombre[idx], NA_character_),
           fuente_coord = if_else(is.na(lat) & !is.na(idx),
                                  paste0("BA Data, Comisarías Policía de la Ciudad (", city$city_direccion[idx], ")"),
                                  fuente_coord),
           lon = if_else(is.na(lat) & !is.na(idx), city$city_lon[idx], lon),
           lat = if_else(is.na(lat) & !is.na(idx), city$city_lat[idx], lat))
} else {
  cat("\n(No", basename(city_csv), "in raw-data: skipping coordinates for the non-CCD stations.)\n")
  comisarias <- comisarias |> mutate(city_match = NA_character_)
}


##########################################################################
##### 4b. Geocode the stations still without coordinates (cached) #####
##########################################################################
# Stations whose building is no longer a City police station have no coordinates yet.
# They are geocoded with OpenStreetMap's Nominatim (via tidygeocoder) and the results are
# saved to raw-data/comisarias_geocoded.csv. Later runs read that file, so the pipeline
# runs offline and gives the same answer every time.
#   - Set geocode_missing <- TRUE to geocode (needs internet); leave it FALSE otherwise.
#     Earlier automatic attempts that found nothing are retried each time it is TRUE.
#   - Street corners with no door number (comisaría 52, "Av. Cruz y Cafayate") can't be
#     geocoded by Nominatim, so they are skipped.
#   - Stations that end up without coordinates stay in the table but are flagged
#     en_analisis_espacial = 0 (section 5) and left out of the spatial analysis.
#     (Result on 2026-12-04: 30 and 52.)
#   - Every result is checked to fall inside the City of Buenos Aires.
geocode_missing <- FALSE
geocode_csv <- paste0(raw_data, "comisarias_geocoded.csv")

caba_bbox <- list(lon = c(-58.54, -58.33), lat = c(-34.71, -34.52))   # generous CABA box
in_caba <- function(lon, lat) {
  !is.na(lon) & !is.na(lat) &
    between(lon, caba_bbox$lon[1], caba_bbox$lon[2]) &
    between(lat, caba_bbox$lat[1], caba_bbox$lat[2])
}

# OpenStreetMap spells street names out ("Avenida General Hornos"), so expand abbreviations.
expand_abbrev <- function(x) {
  x |>
    str_replace_all(regex("\\bAv\\.?(?=\\s)", ignore_case = TRUE),   "Avenida") |>
    str_replace_all(regex("\\bGral\\.?(?=\\s)", ignore_case = TRUE), "General") |>
    str_replace_all(regex("\\bIng\\.?(?=\\s)", ignore_case = TRUE),  "Ingeniero") |>
    str_replace_all(regex("\\bCnel\\.?(?=\\s)", ignore_case = TRUE), "Coronel") |>
    str_replace_all(regex("\\bDr\\.?(?=\\s)", ignore_case = TRUE),   "Doctor") |>
    str_replace_all(regex("\\bTte\\.?(?=\\s)", ignore_case = TRUE),  "Teniente") |>
    str_squish()
}

# A street corner: no door number, two streets joined by "y".
is_corner <- function(x) !str_detect(x, "\\d") & str_detect(x, regex("\\s+y\\s+", ignore_case = TRUE))

to_geocode <- comisarias |>
  filter(is.na(lat), !is.na(direccion_1976), !is_corner(direccion_1976)) |>
  transmute(comisaria,
            query = paste0(expand_abbrev(direccion_1976), ", Ciudad Autónoma de Buenos Aires, Argentina"))

corners <- comisarias |> filter(is.na(lat), !is.na(direccion_1976), is_corner(direccion_1976))
if (nrow(corners)) {
  cat("Street corner(s) not geocoded (no door number):",
      paste0(corners$comisaria, " (", corners$direccion_1976, ")", collapse = ", "), "\n")
}

cache <- if (file.exists(geocode_csv)) {
  read_csv(geocode_csv, show_col_types = FALSE,
           col_types = cols(comisaria = "i", geo_lat = "d", geo_lon = "d", .default = "c"))
} else {
  tibble(comisaria = integer(), query = character(), geo_lat = double(), geo_lon = double(),
         geocoder = character(), fecha = character(), nota = character())
}

if (geocode_missing) {
  cache <- cache |> filter(!is.na(geo_lat))                  # retry earlier failures
  new   <- to_geocode |> filter(!comisaria %in% cache$comisaria)
  if (nrow(new)) {
    cat("Geocoding", nrow(new), "addresses with Nominatim (1 per second)...\n")
    res <- tidygeocoder::geo(address = new$query, method = "osm", limit = 1,
                             custom_query = list(countrycodes = "ar"))
    new <- new |>
      mutate(geo_lat = res$lat, geo_lon = res$long,
             geocoder = "tidygeocoder/osm (Nominatim)", fecha = as.character(Sys.Date()),
             nota = if_else(is.na(geo_lat), "no result", NA_character_))
    print(new)
    cache <- bind_rows(cache, new) |> arrange(comisaria)
    write_csv(cache, geocode_csv, na = "")
    cat("Saved geocoding results to", geocode_csv, "\n")
  }
}

if (nrow(cache)) {
  bad <- cache |> filter(!is.na(geo_lat), !in_caba(geo_lon, geo_lat))
  if (nrow(bad)) {
    warning("Geocoded points outside the City were dropped: ", paste(bad$comisaria, collapse = ", "))
  }
  ok <- cache |> filter(in_caba(geo_lon, geo_lat)) |> distinct(comisaria, .keep_all = TRUE)
  comisarias <- comisarias |>
    left_join(ok |> select(comisaria, geo_lat, geo_lon, geocoder), by = "comisaria") |>
    mutate(fuente_coord = if_else(is.na(lat) & !is.na(geo_lat), paste0("Geocoded: ", geocoder), fuente_coord),
           lon = if_else(is.na(lat) & !is.na(geo_lat), geo_lon, lon),
           lat = if_else(is.na(lat) & !is.na(geo_lat), geo_lat, lat)) |>
    select(-geo_lat, -geo_lon, -geocoder)
}


############################
##### 5. Write output #####
############################

# Stations without coordinates stay in the table (they count in the 1976 total) but are
# flagged so the spatial analysis can leave them out.
comisarias <- comisarias |>
  mutate(en_analisis_espacial = as.integer(!is.na(lat) & !is.na(lon)))

comisarias <- comisarias |>
  select(comisaria, es_ccd, en_analisis_espacial, limites_decreto, version_limites, nota_texto,
         direccion_1976, fuente_direccion, direccion_directorio_2009, directorio_igual_ruvte,
         lat, lon, fuente_coord, city_match,
         cod_ccd, ccd_nombre, ccd_estado, ccd_corroborado, comuna, ccd_relacionado)

write_csv(comisarias, out_csv, na = "")

no_address <- comisarias$comisaria[is.na(comisarias$lat) & is.na(comisarias$direccion_1976)]
no_coords  <- comisarias$comisaria[is.na(comisarias$lat)]

cat(sprintf("\nComisarías in 1976: %d | used as CCDs: %d (%.0f%%)\n",
            nrow(comisarias), sum(comisarias$es_ccd), 100 * mean(comisarias$es_ccd)))
cat("Not used as CCDs:", paste(comisarias$comisaria[comisarias$es_ccd == 0], collapse = ", "), "\n")
cat("Address sources:\n"); print(count(comisarias, fuente_direccion))
if (length(no_address)) cat("No address at all:", paste(no_address, collapse = ", "), "\n")
if (length(no_coords)) {
  cat("No coordinates (kept in the table, left out of the spatial analysis):",
      paste(no_coords, collapse = ", "), "\n")
}
sp <- filter(comisarias, en_analisis_espacial == 1)
cat(sprintf("Spatial analysis: %d stations (%d CCDs, %d not CCDs)\n",
            nrow(sp), sum(sp$es_ccd), sum(sp$es_ccd == 0)))
cat("Wrote", out_csv, "\n")