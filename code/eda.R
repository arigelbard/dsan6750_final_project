##### Exploratory data analysis #####
#
# Maps and plots that give initial evidence on the research question:
# do CCDs follow population, or do they also track 1973 Peronist vote share,
# the seats of government, where victims were taken, or existing police and
# military buildings (ccd_type)?
# (Moran's I and the formal tests are in 01_initial_evidence.R to 05_sensitivity.R.)
#
# Region: options(ccd_region = "gba") (default) or "tucuman", as in 00_setup.R.
# Inputs : data/processed-data/ccd_gba.gpkg + units_gba_1973.gpkg (data-cleaning.R), or
#          data/processed-data/ccd_tuc.gpkg + units_tuc_1973.gpkg (data-cleaning-tucuman.R)
# Outputs: outputs/figures/eda_*.png, outputs/tables/eda_*.csv
#          (outputs/tucuman/... for Tucumán)

library(tidyverse)
library(sf)

region <- getOption("ccd_region", "gba")
stopifnot(region %in% c("gba", "tucuman"))
region_name <- c(gba = "Greater Buenos Aires", tucuman = "Tucumán")[[region]]

dir       <- "/home/jupyter-ag2635/final_project/"
proc_data <- paste0(dir, "data/processed-data/")
outputs   <- if (region == "gba") paste0(dir, "outputs/") else paste0(dir, "outputs/", region, "/")
fig_dir   <- paste0(outputs, "figures/")
tab_dir   <- paste0(outputs, "tables/")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

save_fig <- function(p, name, w = 8, h = 6) {
  ggsave(paste0(fig_dir, name, ".png"), p, width = w, height = h, dpi = 300, bg = "white")
}

#####################
##### Load data #####
#####################

# Readable labels and colours for ccd_type (set in the data-cleaning scripts).
# sugar_mill exists only in Tucumán.
type_labels <- c(police_station  = "Police station",
                 police_other    = "Other police building",
                 military        = "Military",
                 prison          = "Prison",
                 civilian_public = "Civilian public building",
                 sugar_mill      = "Sugar mill (ingenio)",
                 other_site      = "Other site (houses, etc.)")
type_colours <- c("Police station"            = "#1f4e9c",
                  "Other police building"     = "#6fa3dc",
                  "Military"                  = "#4d7a3a",
                  "Prison"                    = "#7b4fa0",
                  "Civilian public building"  = "#e08a2c",
                  "Sugar mill (ingenio)"      = "#a0522d",
                  "Other site (houses, etc.)" = "grey55")
if (region == "gba") {
  type_labels  <- type_labels[names(type_labels) != "sugar_mill"]
  type_colours <- type_colours[names(type_colours) != "Sugar mill (ingenio)"]
}

data_files <- list(gba     = c(units = "units_gba_1973.gpkg", ccd = "ccd_gba.gpkg"),
                   tucuman = c(units = "units_tuc_1973.gpkg", ccd = "ccd_tuc.gpkg"))[[region]]
units_sf <- st_read(paste0(proc_data, data_files[["units"]]), quiet = TRUE)
ccd_sf   <- st_read(paste0(proc_data, data_files[["ccd"]]),   quiet = TRUE) |>
  mutate(corroborado  = as.logical(corroborado),
         ccd_type_lab = factor(type_labels[ccd_type], levels = type_labels))
ccd_corr <- filter(ccd_sf, corroborado)

units_df <- st_drop_geometry(units_sf) |> as_tibble()   # tibble so print(n = Inf) works

###########################
##### Summary numbers #####
###########################

cat("CCDs:", nrow(ccd_sf), "| corroborated:", nrow(ccd_corr), "\n")
cat("Victims matched to a unit:", sum(units_df$n_vict), "\n")

summary_tab <- units_df |>
  transmute(partido_1973, pop_1973 = round(pop_1973), area_km2 = round(area_km2, 1),
            pop_dens = round(pop_dens), pj_share = round(pj_share, 3), pj_imputed,
            n_ccd_all, n_ccd_corr, ccd_per_100k = round(ccd_per_100k, 2),
            n_vict, vict_per_100k = round(vict_per_100k, 1)) |>
  arrange(desc(ccd_per_100k))
print(summary_tab, n = Inf)
write_csv(summary_tab, paste0(tab_dir, "eda_unit_summary.csv"))

# Share of CCDs vs share of population: a first look at "do CCDs just follow people?"
share_tab <- units_df |>
  mutate(share_pop = pop_1973 / sum(pop_1973),
         share_ccd = n_ccd_corr / sum(n_ccd_corr),
         ratio     = share_ccd / share_pop) |>      # > 1 = more CCDs than its population suggests
  select(partido_1973, share_pop, share_ccd, ratio) |>
  arrange(desc(ratio))
print(share_tab, n = Inf)

cor_tab <- units_df |>
  summarise(
    spearman_ccd_rate_pj   = cor(ccd_per_100k, pj_share,      method = "spearman"),
    spearman_ccd_rate_vict = cor(ccd_per_100k, vict_per_100k, method = "spearman"),
    spearman_ccd_rate_dens = cor(ccd_per_100k, pop_dens,      method = "spearman"),
    spearman_pj_vict       = cor(pj_share,     vict_per_100k, method = "spearman"),
    # GBA: UCR share is missing for the four imputed partidos, so these use 17 units
    spearman_ccd_rate_ucr  = cor(ccd_per_100k, ucr_share, method = "spearman", use = "complete.obs"),
    spearman_ucr_vict      = cor(ucr_share,    vict_per_100k, method = "spearman", use = "complete.obs")
  )
print(cor_tab)
write_csv(cor_tab, paste0(tab_dir, "eda_unit_correlations.csv"))

################
##### Maps #####
################

map_units <- function(var, title, fill_lab, pts = NULL, trans = "identity") {
  p <- ggplot(units_sf) +
    geom_sf(aes(fill = .data[[var]]), colour = "white", linewidth = 0.2) +
    scale_fill_viridis_c(fill_lab, trans = trans) +
    labs(title = title) +
    theme_void()
  if (!is.null(pts)) p <- p + geom_sf(data = pts, size = 0.9, colour = "red", alpha = 0.8)
  p
}

# All CCDs, by whether they are corroborated.
# No title: this is the study-region figure in the report, where the caption describes it.
p_pts <- ggplot() +
  geom_sf(data = units_sf, fill = "grey95", colour = "grey60", linewidth = 0.2) +
  geom_sf(data = ccd_sf, aes(colour = corroborado), size = 1, alpha = 0.8) +
  scale_colour_manual(NULL, values = c(`TRUE` = "black", `FALSE` = "darkorange"),
                      labels = c(`TRUE` = "Corroborated", `FALSE` = "Not corroborated")) +
  theme_void()
save_fig(p_pts, "eda_01_ccd_points")

save_fig(map_units("pop_dens", "Corroborated CCDs and 1973 population density", "People per km2",
                   pts = ccd_corr, trans = "log10"), "eda_02_ccd_popdens")
save_fig(map_units("ccd_per_100k", "Corroborated CCDs per 100,000 people (1973)", "CCDs / 100k"),
         "eda_03_ccd_rate")
save_fig(map_units("pj_share", "Peronist (FREJULI) vote share, March 1973", "PJ share",
                   pts = ccd_corr), "eda_04_pj_share")
save_fig(map_units("vict_per_100k", "Victims per 100,000 people (RUVTE, place of abduction)",
                   "Victims / 100k"), "eda_05_victim_rate")

#################
##### Plots #####
#################

# CCDs vs population on log scales: a slope of 1 means CCDs are proportional to population
p_loglog <- ggplot(units_df, aes(pop_1973, n_ccd_corr)) +
  geom_point() +
  geom_text(aes(label = partido_1973), size = 2.5, vjust = -1.1) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linetype = 2) +
  scale_x_log10(labels = scales::comma) + scale_y_log10() +
  labs(x = "Population 1973 (log)", y = "Corroborated CCDs (log)",
       subtitle = "A slope of 1 means CCDs are proportional to population") +
  theme_minimal()
save_fig(p_loglog, "eda_06_loglog_ccd_vs_pop")

p_scatter <- ggplot(units_df, aes(pj_share, ccd_per_100k)) +
  geom_point(aes(size = pop_1973, colour = factor(pj_imputed)), alpha = 0.7) +
  geom_text(aes(label = partido_1973), size = 2.5, vjust = -1.1) +
  scale_colour_manual("PJ share", values = c("0" = "grey30", "1" = "darkorange"),
                      labels = c("0" = "Observed", "1" = "Imputed")) +
  scale_size_continuous("Population", labels = scales::comma) +
  labs(x = "Peronist vote share, 1973", y = "CCDs per 100,000 people") +
  theme_minimal()
save_fig(p_scatter, "eda_07_rate_vs_pj")

# 1973 vote composition per unit, ordered by CCD rate.
# Lupu & Stokes has only PJ and UCR for 1973; "Other" is the remainder (other parties,
# blank and null). For the four imputed GBA partidos only the PJ share is known, so the
# rest of their bar is shown as "Not available".
vote_long <- units_df |>
  transmute(partido_1973, ccd_per_100k,
            `Peronist (FREJULI)` = pj_share,
            `Radical (UCR)`      = ucr_share,
            `Other / blank / null` = other_share,
            `Not available (imputed unit)` = if_else(is.na(ucr_share), 1 - pj_share, NA_real_)) |>
  pivot_longer(-c(partido_1973, ccd_per_100k), names_to = "party", values_to = "share") |>
  filter(!is.na(share)) |>
  mutate(party = factor(party, levels = c("Not available (imputed unit)", "Other / blank / null",
                                          "Radical (UCR)", "Peronist (FREJULI)")),
         partido_1973 = fct_reorder(partido_1973, ccd_per_100k))

rate_labels <- units_df |>
  mutate(partido_1973 = factor(partido_1973, levels = levels(vote_long$partido_1973)))

p_votes <- ggplot(vote_long, aes(share, partido_1973, fill = party)) +
  geom_col(width = 0.75) +
  geom_text(data = rate_labels, aes(x = 1.02, y = partido_1973, label = sprintf("%.1f", ccd_per_100k)),
            inherit.aes = FALSE, hjust = 0, size = 3) +
  annotate("text", x = 1.02, y = nrow(units_df) + 0.9, label = "CCDs /\n100k",
           hjust = 0, size = 3, fontface = "bold", lineheight = 0.9) +
  scale_fill_manual(NULL,
                    values = c("Peronist (FREJULI)"           = "#4a90c8",
                               "Radical (UCR)"                = "#c8323c",
                               "Other / blank / null"         = "grey65",
                               "Not available (imputed unit)" = "grey90"),
                    breaks = c("Peronist (FREJULI)", "Radical (UCR)",
                               "Other / blank / null", "Not available (imputed unit)")) +
  scale_x_continuous(labels = scales::percent, breaks = seq(0, 1, 0.25),
                     expand = expansion(mult = c(0, 0.12))) +
  coord_cartesian(clip = "off") +
  labs(x = "Share of votes cast, March 1973 presidential election", y = NULL,
       title = "1973 vote by unit, ordered by CCDs per 100,000 people",
       subtitle = "Units with the most CCDs per person at the top") +
  theme_minimal() +
  theme(legend.position = "bottom", panel.grid.major.y = element_blank(),
        plot.margin = margin(10, 30, 10, 10))
save_fig(p_votes, "eda_07b_vote_composition", w = 9, h = 7)

p_vict <- ggplot(units_df, aes(vict_per_100k, ccd_per_100k)) +
  geom_point() +
  geom_text(aes(label = partido_1973), size = 2.5, vjust = -1.1) +
  labs(x = "Victims per 100,000 people", y = "CCDs per 100,000 people") +
  theme_minimal()
save_fig(p_vict, "eda_08_rate_vs_victims")

# Share of CCDs vs share of population, per unit
p_share <- share_tab |>
  mutate(partido_1973 = fct_reorder(partido_1973, ratio)) |>
  ggplot(aes(ratio, partido_1973)) +
  geom_col(fill = "grey40") +
  geom_vline(xintercept = 1, linetype = 2, colour = "red") +
  labs(x = "Share of CCDs / share of population", y = NULL,
       subtitle = "Above 1 = more CCDs than the unit's population would suggest") +
  theme_minimal()
save_fig(p_share, "eda_09_ccd_vs_pop_share", h = 7)

##########################
##### CCD site types #####
##########################
# What kind of building each CCD was (ccd_type, from the names; see the data-cleaning scripts).
# A first look at "something else": were CCDs mostly existing police / military buildings?

type_tab <- ccd_sf |>
  st_drop_geometry() |>
  group_by(ccd_type = ccd_type_lab) |>
  summarise(n_corroborated = sum(corroborado), n_all = n(), .groups = "drop") |>
  mutate(pct_corroborated = round(100 * n_corroborated / sum(n_corroborated), 1))
print(type_tab)
write_csv(type_tab, paste0(tab_dir, "eda_ccd_types.csv"))

institutional <- c("police_station", "police_other", "military", "prison")
cat(sprintf("Corroborated CCDs in police, military or prison buildings: %d of %d (%.0f%%)\n",
            sum(ccd_corr$ccd_type %in% institutional), nrow(ccd_corr),
            100 * mean(ccd_corr$ccd_type %in% institutional)))

# Map: corroborated CCDs coloured by type
p_types <- ggplot() +
  geom_sf(data = units_sf, fill = "grey95", colour = "grey60", linewidth = 0.2) +
  geom_sf(data = ccd_corr, aes(colour = ccd_type_lab), size = 1.4, alpha = 0.85) +
  scale_colour_manual(NULL, values = type_colours, drop = FALSE) +
  labs(title = "Corroborated CCDs by type of site") +
  theme_void() +
  theme(legend.position = "right")
save_fig(p_types, "eda_10_ccd_types_map", w = 9, h = 6)

# Same map split by type, so overlapping points in the city don't hide each other
p_types_facet <- ggplot() +
  geom_sf(data = units_sf, fill = "grey95", colour = "grey70", linewidth = 0.15) +
  geom_sf(data = ccd_corr, aes(colour = ccd_type_lab), size = 1, show.legend = FALSE) +
  scale_colour_manual(NULL, values = type_colours) +
  facet_wrap(~ ccd_type_lab, ncol = 3) +
  labs(title = "Corroborated CCDs by type of site") +
  theme_void() +
  theme(strip.text = element_text(face = "bold", margin = margin(b = 4)))
save_fig(p_types_facet, "eda_11_ccd_types_facet", w = 11, h = 7)

# Per unit: how many CCDs of each type (units with the most CCDs at the top)
type_by_unit <- ccd_corr |>
  st_drop_geometry() |>
  count(partido_1973, ccd_type_lab)

p_type_units <- type_by_unit |>
  mutate(partido_1973 = fct_reorder(partido_1973, n, .fun = sum)) |>
  ggplot(aes(n, partido_1973, fill = ccd_type_lab)) +
  geom_col(width = 0.75) +
  scale_fill_manual(NULL, values = type_colours) +
  labs(x = "Corroborated CCDs", y = NULL,
       title = "Corroborated CCDs per unit, by type of site") +
  theme_minimal() +
  theme(legend.position = "bottom", panel.grid.major.y = element_blank()) +
  guides(fill = guide_legend(nrow = 2))
save_fig(p_type_units, "eda_12_ccd_types_by_unit", w = 9, h = 7)

type_by_unit |>
  pivot_wider(names_from = ccd_type_lab, values_from = n, values_fill = 0) |>
  write_csv(paste0(tab_dir, "eda_ccd_types_by_unit.csv"))

###########################################
##### Tucumán: distance to Famaillá #####
###########################################
# Operativo Independencia (from February 1975) was run from Famaillá. How far are the
# CCDs from it, compared with where people lived?
if (region == "tucuman") {
  p_fam <- ggplot(st_drop_geometry(ccd_corr), aes(dist_famailla_km, fill = ccd_type_lab)) +
    geom_histogram(binwidth = 5, boundary = 0, colour = "white") +
    scale_fill_manual(NULL, values = type_colours) +
    labs(x = "Distance to Famaillá (km)", y = "Corroborated CCDs",
         title = "How far each CCD was from the Operativo Independencia base",
         subtitle = "The peak at about 30 km is San Miguel de Tucumán") +
    theme_minimal() +
    theme(legend.position = "bottom")
  save_fig(p_fam, "eda_13_distance_famailla", w = 9, h = 6)
}
