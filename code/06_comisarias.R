##### 06_comisarias.R: which 1976 police stations in Capital Federal became CCDs? #####
#
# Infrastructure check suggested at the showcase: many CCDs were set up inside existing
# police and military buildings, so their locations may just reflect where those
# buildings already were. In Capital Federal we know the full set of police stations
# that existed in 1976 (52 comisarías, Decreto 6580/58 Art. 5 bis), so we can ask:
#
#   Given where the stations were, were the ones turned into CCDs chosen at random,
#   or are they concentrated in particular parts of the city?
#
# The city is one unit in the 1973 electoral and population data (data-cleaning.R sums
# its 27 electoral districts), so population and Peronist share are the same for every
# station and cannot explain which ones were converted. The tests here are therefore
# about space, conditional on the infrastructure:
#   (a) Random labelling: keep the 50 station locations fixed, shuffle the CCD labels
#       999 times, and compare K_CCD(r) - K_notCCD(r) with the shuffles. Above the
#       envelope = converted stations are more clustered than the stations as a whole.
#   (b) Spatially varying conversion probability: kernel estimate of P(CCD | station)
#       across the city; Monte Carlo test of "the same probability everywhere".
#   (c) Neighbours: Moran's I of the CCD indicator on 5-nearest-neighbour weights.
#   (d) Logistic regressions with what does vary inside the city: distance to Plaza de
#       Mayo (seat of government), size of each station's area (Voronoi tile), and a
#       linear east-west / north-south trend.
#   (e) Sensitivity: the same tests without the 4 stations placed by a geocoder.
#
# Needs:   processed-data/comisarias_pfa_1976.csv (build_comisarias_1976.R)
# Outputs: figures/comisarias_map.png, comisarias_kdiff.png, comisarias_relrisk.png
#          tables/comisarias_summary.csv, comisarias_glm.csv, comisarias_tests.csv
#          outputs/comisarias.rds

source("/home/jupyter-ag2635/final_project/code/00_setup.R")

set.seed(6750)

r_max_city <- 3      # km: max distance for the K functions (city is ~15 x 18 km)
sigma_rr   <- 1.5    # km: kernel bandwidth for the conversion-probability surface
sigma_alt  <- c(1, 2.5)   # bandwidths for the sensitivity check
plaza_mayo <- c(lon = -58.3712, lat = -34.6083)   # Plaza de Mayo (Casa Rosada)


########################
##### Load data #####
########################

comisarias <- read_csv(paste0(proc_data, "comisarias_pfa_1976.csv"), show_col_types = FALSE)

cat(sprintf("Comisarías in 1976: %d | CCDs: %d (%.0f%%) | with coordinates: %d\n",
            nrow(comisarias), sum(comisarias$es_ccd), 100 * mean(comisarias$es_ccd),
            sum(comisarias$en_analisis_espacial)))

stations <- comisarias |>
  filter(en_analisis_espacial == 1) |>
  mutate(ccd = factor(if_else(es_ccd == 1, "ccd", "no_ccd"), levels = c("ccd", "no_ccd")),
         geocoded = str_detect(coalesce(fuente_coord, ""), "^Geocoded")) |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE) |>
  st_transform(st_crs(units_sf))

city    <- units_sf |> filter(partido_1973 == "Ciudad de Buenos Aires")
city_km <- to_km(city)
Wc      <- as.owin(st_geometry(city_km))
unitname(Wc) <- c("km", "km")

# Points can fall just outside the simplified city boundary (river edge). Move any such
# point to the nearest spot 25 m inside, as in data-cleaning.R.
outside <- lengths(st_intersects(stations, city)) == 0
if (any(outside)) {
  message(sum(outside), " station(s) outside the city polygon moved inside: ",
          paste(stations$comisaria[outside], collapse = ", "))
  shrunk <- st_buffer(st_geometry(city), -25)
  lines  <- st_nearest_points(st_geometry(stations)[outside], shrunk)
  g <- st_geometry(stations)
  g[outside] <- st_cast(lines, "POINT")[c(FALSE, TRUE)]
  st_geometry(stations) <- g
}

xy <- st_coordinates(to_km(stations))
Xc <- ppp(xy[, 1], xy[, 2], window = Wc, marks = stations$ccd, unitname = c("km", "km"))
if (any(duplicated(unmark(Xc)))) warning("Two stations share a location: ", paste(stations$comisaria[duplicated(unmark(Xc))], collapse = ", "))

# Covariates that vary inside the city
pm_sf <- st_sf(geometry = st_transform(st_sfc(st_point(unname(plaza_mayo)), crs = 4326), st_crs(units_sf)))
pm_km <- st_coordinates(to_km(pm_sf))
stations <- stations |>
  mutate(x_km        = xy[, 1] - mean(xy[, 1]),           # centred so the intercept is the city average
         y_km        = xy[, 2] - mean(xy[, 2]),
         d_center_km = sqrt((xy[, 1] - pm_km[1])^2 + (xy[, 2] - pm_km[2])^2),
         tile_km2    = tile.areas(dirichlet(unmark(Xc))))  # area closer to this station than any other

summary_tab <- stations |>
  st_drop_geometry() |>
  group_by(ccd) |>
  summarise(n = n(),
            mean_d_center_km = mean(d_center_km),
            median_tile_km2  = median(tile_km2),
            n_geocoded       = sum(geocoded))
print(summary_tab)


#########################################
##### Test functions (main + sens) #####
#########################################

r_vec <- seq(0, r_max_city, length.out = 128)

# K of converted stations minus K of the others
Kdif <- function(X, ...) {
  s  <- split(X)
  K1 <- Kest(s[["ccd"]],    r = r_vec, correction = "translate")
  K0 <- Kest(s[["no_ccd"]], r = r_vec, correction = "translate")
  eval.fv(K1 - K0)   # eval.fv needs plain fv objects, not expressions like s$ccd
}

# Deviation of the conversion-probability surface from a constant
rr_stat <- function(X, sigma, p0) {
  rr <- relrisk(X, sigma = sigma, casecontrol = TRUE, case = "ccd", dimyx = 64)
  mean((as.matrix(rr) - p0)^2, na.rm = TRUE)
}
rr_test <- function(X, sigma) {
  p0    <- mean(marks(X) == "ccd")
  t_obs <- rr_stat(X, sigma, p0)
  t_sim <- replicate(mc_sims, rr_stat(rlabel(X), sigma, p0))
  (1 + sum(t_sim >= t_obs)) / (mc_sims + 1)
}

run_tests <- function(st, X, label) {
  # (a) random labelling, global DCLF test on [0, r_max_city]
  E <- envelope(X, Kdif, nsim = mc_sims, simulate = expression(rlabel(X)),
                savefuns = TRUE, verbose = FALSE)
  p_dclf <- dclf.test(E, rinterval = c(0, r_max_city))$p.value

  # (b) conversion probability surface
  p_rr <- rr_test(X, sigma_rr)

  # (c) Moran's I of the 0/1 CCD indicator, 5 nearest neighbours
  coords <- cbind(X$x, X$y)
  lw_k <- nb2listw(knn2nb(knearneigh(coords, k = 5)), style = "W")
  mor  <- moran.mc(st$es_ccd, lw_k, nsim = mc_sims, alternative = "greater")

  # (d) logistic regressions, likelihood-ratio tests against the null model
  m0 <- glm(es_ccd ~ 1, family = binomial, data = st)
  lrt <- function(m) anova(m0, m, test = "LRT")$`Pr(>Chi)`[2]
  m_center <- glm(es_ccd ~ d_center_km,    family = binomial, data = st)
  m_tile   <- glm(es_ccd ~ log(tile_km2),  family = binomial, data = st)
  m_trend  <- glm(es_ccd ~ x_km + y_km,    family = binomial, data = st)

  list(
    E = E,
    models = list(center = m_center, tile = m_tile, trend = m_trend),
    lw = lw_k,
    tests = tibble(
      sample = label, n_stations = npoints(X), n_ccd = sum(marks(X) == "ccd"),
      test = c("Random labelling, K_CCD - K_other (DCLF, 0-3 km)",
               sprintf("Conversion probability varies across the city (sigma = %.1f km)", sigma_rr),
               "Moran's I of CCD indicator (5 nearest neighbours)",
               "Logistic: distance to Plaza de Mayo (LRT)",
               "Logistic: log station area (LRT)",
               "Logistic: east-west + north-south trend (LRT, 2 df)"),
      statistic = c(NA, NA, unname(mor$statistic), NA, NA, NA),
      p_value = c(p_dclf, p_rr, mor$p.value, lrt(m_center), lrt(m_tile), lrt(m_trend))
    )
  )
}


#####################
##### Main run #####
#####################

main <- run_tests(st_drop_geometry(stations), Xc, "Main: 50 stations")
print(main$tests, width = Inf)

# Logistic coefficients as odds ratios
glm_tab <- imap_dfr(main$models, \(m, nm) {
  s  <- coef(summary(m))
  ci <- confint.default(m)                      # Wald intervals (profile CIs can fail with n = 50)
  tibble(model = nm, term = rownames(s), estimate = s[, 1], se = s[, 2], p = s[, 4],
         odds_ratio = exp(s[, 1]), or_lo = exp(ci[, 1]), or_hi = exp(ci[, 2]), AIC = AIC(m))
})
print(glm_tab, n = Inf, width = Inf)

# Residual check: is anything spatial left after the distance-to-centre model?
mor_resid <- moran.mc(residuals(main$models$center, type = "pearson"), main$lw,
                      nsim = mc_sims, alternative = "two.sided")
cat(sprintf("Moran's I of residuals (distance model): I = %.3f, p = %.3f\n",
            mor_resid$statistic, mor_resid$p.value))

# Bandwidth sensitivity for the probability surface
cat("bw.relrisk() suggests sigma =", round(as.numeric(bw.relrisk(Xc)), 2), "km\n")
rr_sens <- tibble(sigma_km = sigma_alt,
                  p_value  = map_dbl(sigma_alt, \(s) rr_test(Xc, s)))
print(rr_sens)


###########################################
##### Sensitivity: drop geocoded ones #####
###########################################
# The 4 stations placed by Nominatim (3, 14, 15, 28) are the least certain locations.

keep <- !stations$geocoded
sens <- run_tests(st_drop_geometry(stations)[keep, ], Xc[keep], "Without geocoded stations")
tests_tab <- bind_rows(main$tests, sens$tests,
                       tibble(sample = "Main: 50 stations", n_stations = npoints(Xc),
                              n_ccd = sum(marks(Xc) == "ccd"),
                              test = paste0("Conversion probability, sigma = ", rr_sens$sigma_km, " km"),
                              statistic = NA_real_, p_value = rr_sens$p_value))
print(tests_tab, n = Inf, width = Inf)


#################
##### Plots #####
#################

ccd_col <- c(ccd = "#b2182b", no_ccd = "grey45")
ccd_lab <- c(ccd = "Became a CCD", no_ccd = "Not a CCD")

# 1. Map of the stations, with the city's other CCDs for context
other_ccd <- ccd_use |>
  filter(partido_1973 == "Ciudad de Buenos Aires", ccd_type != "police_station")
p_map <- ggplot() +
  geom_sf(data = city, fill = "grey96", colour = "grey60") +
  geom_sf(data = other_ccd, shape = 4, size = 1.8, colour = "grey20", alpha = 0.6) +
  geom_sf(data = stations, aes(colour = ccd, shape = geocoded), size = 2.6) +
  geom_sf_text(data = stations, aes(label = comisaria), size = 2.3, nudge_y = 350, colour = "grey15") +
  scale_colour_manual(values = ccd_col, labels = ccd_lab, name = NULL) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17),
                     labels = c(`FALSE` = "Location from registry / City data", `TRUE` = "Geocoded"), name = NULL) +
  labs(title = "Federal Police comisarías of Capital Federal, 1976",
       subtitle = sprintf("%d of %d mapped stations became CCDs; x = other CCDs in the city",
                          sum(stations$es_ccd), nrow(stations)),
       caption = "Stations: Decreto 6580/58 Art. 5 bis; CCDs: RUVTE 2014. Stations 30 and 52 (not CCDs) could not be located.") +
  theme_void() +
  theme(legend.position = "bottom", plot.caption = element_text(size = 7))
save_fig(p_map, "comisarias_map", w = 7, h = 7.5)

# 2. Random-labelling envelope
E_df <- as.data.frame(main$E)
p_k <- ggplot(E_df, aes(r)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey85") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_line(aes(y = obs), colour = "#b2182b", linewidth = 0.8) +
  labs(x = "Distance r (km)", y = expression(K[CCD](r) - K[other](r)),
       title = "Are converted stations more clustered than the stations overall?",
       subtitle = sprintf("Red: observed. Grey: %d random relabellings (pointwise). DCLF p = %.3f",
                          mc_sims, main$tests$p_value[1])) +
  theme_minimal()
save_fig(p_k, "comisarias_kdiff", w = 7, h = 4.5)

# 3. Conversion-probability surface
rr_im <- relrisk(Xc, sigma = sigma_rr, casecontrol = TRUE, case = "ccd", dimyx = 128)
rr_df <- as.data.frame(rr_im)
st_df <- tibble(x = Xc$x, y = Xc$y, ccd = marks(Xc))
p_rr <- ggplot() +
  geom_raster(data = rr_df, aes(x, y, fill = value)) +
  geom_point(data = st_df, aes(x, y, shape = ccd), size = 2) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                       midpoint = mean(marks(Xc) == "ccd"), limits = c(0, 1),
                       name = "P(CCD | station)") +
  scale_shape_manual(values = c(ccd = 16, no_ccd = 1), labels = ccd_lab, name = NULL) +
  coord_equal() +
  labs(title = "Where were stations more likely to become CCDs?",
       subtitle = sprintf("Kernel estimate, sigma = %.1f km; white = city-wide share (%.0f%%). Test of constant probability: p = %.3f",
                          sigma_rr, 100 * mean(marks(Xc) == "ccd"), main$tests$p_value[2]),
       x = "km", y = "km") +
  theme_minimal() +
  theme(plot.subtitle = element_text(size = 8))
save_fig(p_rr, "comisarias_relrisk", w = 7, h = 6.5)


################
##### Save #####
################

write_csv(summary_tab, paste0(tab_dir, "comisarias_summary.csv"))
write_csv(glm_tab,     paste0(tab_dir, "comisarias_glm.csv"))
write_csv(tests_tab,   paste0(tab_dir, "comisarias_tests.csv"))
saveRDS(list(main = main, sens = sens, rr_sens = rr_sens, mor_resid = mor_resid),
        paste0(outputs, "comisarias.rds"))

# How to read the results:
#   - Large p-values everywhere: the converted stations look like a random draw from the
#     stations that existed. Then the CCD locations in the city are explained by the
#     infrastructure, and any "pattern" in the city's CCDs is the pattern of the stations.
#   - Small DCLF / surface / Moran p: conversion was spatially selective; the surface map
#     shows where. The logistic models say whether distance to the centre or station
#     area captures it.
#   - Compare the main and "without geocoded" rows: conclusions shouldn't hinge on the
#     4 least certain locations.