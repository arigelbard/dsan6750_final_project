# Point Pattern Analysis of Clandestine Detention Centers in Buenos Aires and Tucumán

**DSAN 6750: GIS for Spatial Data Science, Final Project**
Ari Gelbard, Georgetown University

## Overview

During Argentina's 1976-83 military dictatorship, thousands of people were held in clandestine detention centers (*centros clandestinos de detención*, CCDs). This project uses spatial point pattern analysis to ask what shaped where those centers were.

**Research question:** Did the CCDs simply cluster around population centers, did they respond to the political ideology of an area, or did something else shape their locations?

The analysis covers two regions:

- **Greater Buenos Aires (GBA)**, the main analysis: the City of Buenos Aires, the 24 partidos of the Conurbano and La Plata, merged into the **21 units that existed in 1973**, with **164 corroborated CCDs**.
- **Tucumán province**: the **11 departamentos of 1973**, with **77 corroborated CCDs**. Repression began here in February 1975 with Operativo Independencia.

## Hypotheses

Let λ(u) be the intensity of CCDs (expected centers per km²) at location u.

| | Hypothesis | Order | Test |
|---|---|---|---|
| **H1 (null)** | CCD intensity is proportional to 1973 population density: λ(u) = c · pop(u) | First | M0 vs. M1 (is the population elasticity 1?), 999 Monte Carlo simulations of M0 |
| **H2** | Peronist vote share (March 1973) explains CCD intensity beyond population | First | M2, with Radical (UCR) share and victim rate as checks |
| **H3** | The organization of the repressive apparatus explains intensity beyond population and politics | First | Capital indicator (city + La Plata in GBA, San Miguel de Tucumán in Tucumán); distance to Famaillá (Tucumán); 1976 police stations (City of Buenos Aires) |
| **H4** | CCDs cluster more than their intensity alone predicts | Second | Inhomogeneous pair correlation function g_inhom(r) vs. simulation envelopes; Thomas cluster process |


## Repository structure

```
final_project/
├── README.md
├── index.qmd                 Full report (renders to the project website)
├── showcase.qmd              Short poster-style summary of the GBA results
├── sources.bib               Bibliography
├── code/
│   ├── main.R                   Runs the all code for one region
│   ├── impute_frejuli_1973.R    Imputes 1973 Peronist share for 4 GBA partidos
│   ├── data-cleaning.R          Raw data -> processed data (GBA)
│   ├── data-cleaning-tucuman.R  Raw data -> processed data (Tucumán)
│   ├── build_comisarias_1976.R  1976 Federal Police stations of the City + CCD flag
│   ├── eda.R                    Exploratory maps, tables and correlations
│   ├── 00_setup.R               Shared setup, sourced by 01-06 (not run on its own)
│   ├── 01_initial_evidence.R    Global/local Moran's I, observed kernel intensity
│   ├── 02_models.R              Inhomogeneous Poisson models M0-M7, LRTs, AIC
│   ├── 03_monte_carlo.R         999-simulation tests of M0, M2 and the best-AIC model
│   ├── 04_cluster_model.R       Inhomogeneous Thomas cluster process
│   ├── 05_sensitivity.R         Robustness checks and spatial regression
│   └── 06_comisarias.R          Which 1976 police stations became CCDs (GBA only)
├── data/                     Ignored due to size
│   ├── raw-data/             Original and hand-transcribed source files
│   └── processed-data/       Outputs of the cleaning scripts
└── outputs/
    ├── figures/, tables/     GBA results (+ models.rds, mc_results.rds, thomas.rds)
    └── tucuman/              Same structure for Tucumán
```

## Data sources

| Data | Source | File(s) in `data/raw-data/` |
|---|---|---|
| CCD locations (676 sites, 624 corroborated) | RUVTE 2014 registry, Ministry of Justice and Human Rights, distributed with coordinates by [Poblaciones](https://poblaciones.org/2019/06/28/centros-clandestinos-de-detencion/). Metadata in `documentation/metadatos.pdf` | `Centros clandestinos de detención - Argentina.xlsx` |
| Victims of state terrorism | [RUVTE victims dataset](https://datos.jus.gob.ar/dataset/registro-unificado-de-victimas-del-terrorismo-de-estado-ruvte), aggregated by place of abduction | `victimas-accionar-represivo-ilegal.csv` |
| 1973 election results and population | Lupu & Stokes (2009), [ecological data](https://noamlupu.com/data) | `argentina_ecological_data.dta` |
| 1973 local election results (for imputation) | Junta Electoral de la Provincia de Buenos Aires (1973), transcribed by hand | `junta_electoral_1973_transcribed.csv` |
| Population for units not in Lupu & Stokes | Observatorio del Conurbano (UNGS) and INDEC 1970/1980 censuses, interpolated to 1973 | Entered in `data-cleaning.R` |
| Unit boundaries | [Georef API](https://apis.datos.gob.ar/georef/api/v2.0/departamentos.geojson) (IGN/INDEC) | `departamentos.geojson` |
| 1976 Federal Police stations | Decreto 6580/1958, Art. 5 bis (as amended by Decreto 428/1976) | `decreto_6580_art5bis_transcribed.csv` |
| Addresses of non-CCD stations | Unofficial 2009 PFA directory ([lascomisarias.blogspot.com](https://lascomisarias.blogspot.com/p/policia-federal.html)) | `pfa_comisarias_directorio_2009_transcribed.csv` |
| Coordinates of non-CCD stations | BA Data, current Policía de la Ciudad stations (optional), otherwise Nominatim geocoding (cached) | `comisarias_policia_ciudad.csv`, `comisarias_geocoded.csv` |

### Processed data (`data/processed-data/`)

| File | Contents |
|---|---|
| `ccd_gba.csv` / `.gpkg`, `ccd_tuc.csv` / `.gpkg` | CCD points with 1973 unit, corroboration flag and site type (EPSG:5347 for GBA, EPSG:5345 for Tucumán) |
| `units_gba_1973.csv` / `.gpkg`, `units_tuc_1973.csv` / `.gpkg` | 1973 units with population, area, density, vote shares, CCD and victim counts and rates |
| `elec_gba_1973.csv`, `elec_tuc_1973.csv` | March 1973 presidential results by unit |
| `vict_gba.csv`, `vict_tuc.csv` | Victims matched to a 1973 unit |
| `frejuli_1973_imputed.csv` | Imputed Peronist votes for Morón, Esteban Echeverría, General Sarmiento and Florencio Varela |
| `comisarias_pfa_1976.csv` | 52 Federal Police stations of 1976, CCD flag, address and coordinate sources |
| `ccd_type_review*.csv` | Site-type classifications, for checking by hand |

## How to reproduce

### Requirements

R (≥ 4.3) with:

- Data and spatial: `tidyverse`, `readxl`, `haven`, `sf`, `stringi`
- Spatial statistics: `spatstat`, `spdep`, `spatialreg`
- Police stations: `rvest`; `tidygeocoder` only if re-geocoding
- Report: `quarto`, `mapview`, `leaflet`, `leafpop`, `htmlwidgets`, `RColorBrewer`

### Paths

The scripts use an absolute project path, `/home/jupyter-ag2635/final_project/`. To run elsewhere, change `dir` at the top of `00_setup.R`, `data-cleaning.R`, `data-cleaning-tucuman.R`, `build_comisarias_1976.R`, `index.qmd` and `showcase.qmd`, and `code_dir` in `main.R`.

### Running the analysis

1. Put the raw files listed above in `data/raw-data/`.
2. Open `code/main.R`, set `region <- "gba"` or `region <- "tucuman"`, and choose which steps to run with the flags.
3. Source `main.R`. Figures and tables are written to `outputs/` (GBA) or `outputs/tucuman/`.
4. Render the report with `quarto render index.qmd`. It needs the outputs of both regions.

To run both regions in one go:

```r
for (r in c("gba", "tucuman")) {
  options(ccd_region = r)
  source("code/main.R")   # comment out the region <- line in main.R first
}
```

**Runtime:** about 65-70 minutes per region, almost all in `03_monte_carlo.R` and `04_cluster_model.R`. Set `run_monte_carlo <- FALSE` or `run_cluster <- FALSE` to reuse the saved `.rds` files. `run_imputation` is off by default and only needs to be turned on if `junta_electoral_1973_transcribed.csv` changes. The random seed is fixed (`set.seed(6750)`).

## Methodological notes

### Matching units to 1973

The CCD registry and boundaries use today's divisions. Units created after 1973 are merged back into their parent: six GBA partidos split off in 1994-95 (e.g., Hurlingham and Ituzaingó from Morón; San Miguel, José C. Paz and Malvinas Argentinas from General Sarmiento; Ezeiza from Esteban Echeverría), and six Tucumán departamentos created by Ley 4518 (1976). Simoca, formed from parts of three departamentos, is assigned to Monteros; it contains no CCDs, so this affects only its area and eight victims. The merged polygons are cleaned by buffering out and back by 200 m and dropping holes.

### Imputing the 1973 Peronist share

Lupu and Stokes (2009) report no 1973 results for four GBA partidos: Morón, Esteban Echeverría, General Sarmiento and Florencio Varela. I imputed their March 1973 presidential Peronist (FREJULI) share from the provincial electoral board's official results for the local elections held the same day (Junta Electoral de la Provincia de Buenos Aires 1973).

- In nine Conurbano partidos with both local and presidential results, the presidential Peronist share exceeded the local one by 1.9 points on average (SD 1.2). I added this gap to the local FREJULI share in **Morón** and **Esteban Echeverría**.
- FREJULI fielded no local candidates in **General Sarmiento** or **Florencio Varela**, so I used the local blank-ballot share as a proxy. This proxy came within 3 points of the presidential Peronist share in the two partidos where it could be checked (Merlo and Moreno).

Imputed values are flagged (`pj_imputed = 1`), and the main results are re-estimated without them in `05_sensitivity.R`. The four partidos contain 27 of the 186 GBA CCDs. The estimates are probably accurate to within about 3 percentage points, small relative to the spread across partidos (36-70%). The UCR share is not imputed, so UCR analyses in GBA use 17 units.

### Other data decisions

- **Corroborated sites only** in the main analysis (`use_corroborated_only <- TRUE` in `00_setup.R`); all sites and unique locations are robustness checks.
- **Site type** is classified from keywords in each CCD's name (rules documented in the cleaning scripts), with a few police buildings reclassified by hand.
- **Victims:** 1976-83 plus undated records in GBA (4,163 matched); 1975-83 in Tucumán (638 matched) to include Operativo Independencia. Trancas has no recorded victims, so its rate is set to half the smallest positive rate before logging.
- **Coastal points:** one GBA CCD outside the simplified coastline was moved 25 m inside the nearest unit.
- **Registry vs. location counts:** Monte Carlo tests count CCDs by where their coordinates fall, so the city has 48 CCDs by location vs. 47 by registry, and San Miguel de Tucumán 24 vs. 23.
- **Police stations:** 50 of 52 stations could be located (27 CCDs, 23 not). The 2009 directory matched the registry address for 25 of 26 CCD stations.

## Limitations

- The RUVTE registry is incomplete, and documentation is likely weaker in rural and marginalized areas, especially relevant for Tucumán.
- Only 21 and 11 units, so unit-level tests have little power and several results depend on a single unit.
- Population and vote share are constant within units, so within-unit clustering may partly reflect where people actually lived.
- Famaillá lies at the center of the main Tucumán cluster, so the distance model describes the concentration rather than testing it independently.
- The political data predate the coup (1973), Peronist share is an imperfect proxy for the groups the regime targeted, and four GBA values are imputed.
- Every CCD counts equally regardless of size or how long it operated; the police station analysis covers only the Federal Police in the city.

## AI disclosure

Claude Opus 5.5 was used to help write and debug the R code and to outline and draft parts of the report. The research design, data collection and transcription, and review of all outputs are my own.