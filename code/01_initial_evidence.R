##### 01_initial_evidence.R: Moran's I, LISA and the observed intensity #####
#
# Initial evidence: is the CCD rate per capita spatially autocorrelated across the
# 21 units, and what does the observed CCD intensity look like?
# Outputs: tables/moran_global.csv, tables/units_analysis.csv,
#          figures/08_lisa_ccd_rate.png, figures/09_kernel_intensity_observed.png

source("/home/jupyter-ag2635/final_project/code/00_setup.R")
set.seed(6750)

#####################################
##### Global and local Moran's I #####
#####################################
# Variable: CCDs per 100k. Under H0 the expected count in unit i is N * pop_i / sum(pop),
# so the per-capita rate is proportional to observed / expected: Moran's I on the rate
# is Moran's I on the departures from the population-only model.

# Neighbours = units whose polygons touch (queen contiguity), computed with sf.
# poly2nb() was not used: it matches polygon vertices within a snap distance, and missed
# La Plata, whose border vertices don't line up with Berazategui's / Florencio Varela's
# even though the polygons touch (st_distance = 0).
touch <- st_intersects(units_sf)
nb <- lapply(seq_along(touch), \(i) {
  j <- setdiff(touch[[i]], i)
  if (length(j) == 0) 0L else as.integer(j)            # 0L is spdep's code for "no neighbours"
})
class(nb) <- "nb"
attr(nb, "region.id") <- units_sf$partido_1973
attr(nb, "type") <- "queen"
attr(nb, "sym") <- TRUE
summary(nb)   # check: every unit should have at least one neighbour, 1 sub-graph
if (any(card(nb) == 0)) warning("Some units have no neighbours: ", paste(units_sf$partido_1973[card(nb) == 0], collapse = ", "))
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

moran_vars <- c(ccd_rate = "CCDs per 100k", pj_share = "Peronist share", vict_rate = "Victims per 100k")
moran_tab <- imap_dfr(moran_vars, \(lab, v) {
  # two-sided: tests for clustering (I > E[I]) OR dispersion (I < E[I])
  mc <- moran.mc(units_sf[[v]], lw, nsim = mc_sims, zero.policy = TRUE, alternative = "two.sided")
  an <- moran.test(units_sf[[v]], lw, zero.policy = TRUE, alternative = "two.sided")
  tibble(variable = lab, moran_I = unname(mc$statistic),
         p_mc = mc$p.value, p_analytic = an$p.value)
})
print(moran_tab)
# With only 21 units, power is low: a non-significant I is weak evidence of no pattern.

# Local Moran's I (permutation inference)
lisa <- localmoran_perm(units_sf$ccd_rate, lw, nsim = mc_sims, zero.policy = TRUE)
units_sf <- units_sf |>
  mutate(lisa_I    = lisa[, "Ii"],
         lisa_p    = lisa[, "Pr(z != E(Ii)) Sim"],
         lisa_quad = as.character(attr(lisa, "quadr")$mean),
         lisa_cat  = if_else(lisa_p < 0.05, lisa_quad, "Not significant"))

p_lisa <- ggplot(units_sf) +
  geom_sf(aes(fill = lisa_cat), colour = "white", linewidth = 0.2) +
  scale_fill_manual("LISA (p < 0.05)",
                    values = c("High-High" = "#b2182b", "Low-Low" = "#2166ac",
                               "High-Low" = "#ef8a62", "Low-High" = "#67a9cf",
                               "Not significant" = "grey85")) +
  labs(title = "Local Moran's I: CCDs per 100,000 people") +
  theme_void()
save_fig(p_lisa, "08_lisa_ccd_rate")

units_sf |> st_drop_geometry() |>
  dplyr::select(partido_1973, ccd_rate, lisa_I, lisa_p, lisa_cat) |>
  arrange(lisa_p) |> print()

###########################################
##### Observed kernel intensity #####
###########################################
# Observed kernel intensity vs a homogeneous view, for the report
dens_obs <- density(X, sigma = sigma_km, dimyx = pix, edge = TRUE)
p_dens <- as.data.frame(dens_obs) |>
  ggplot() +
  geom_raster(aes(x, y, fill = value)) +
  geom_sf(data = units_km, fill = NA, colour = "white", linewidth = 0.2) +
  geom_point(data = as.data.frame(X), aes(x, y), size = 0.4, colour = "white") +
  scale_fill_viridis_c("CCDs per km2", option = "magma") +
  labs(title = paste0("Kernel intensity of CCDs (sigma = ", sigma_km, " km)")) +
  theme_void()
save_fig(p_dens, "09_kernel_intensity_observed")

##### Save #####
write_csv(moran_tab, paste0(tab_dir, "moran_global.csv"))
write_csv(st_drop_geometry(units_sf), paste0(tab_dir, "units_analysis.csv"))   # includes the LISA columns
