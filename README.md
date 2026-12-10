# DSAN 6750 Final Project

Research question: Did the Clandestine Detention Centers (CCDs) simply cluster around population centers or did they react to political ideology or something else?

Hypothesis: The CCDs were set up in locations with a higher concentration of individuals who opposed the military junta.

## Data sources
- [Centros clandestinos de detención - Argentina.xlsx](https://poblaciones.org/2019/06/28/centros-clandestinos-de-detencion/): 
    - Metadata in ./documentation/metadatos.pdf
- Victim data: https://datos.jus.gob.ar/dataset/registro-unificado-de-victimas-del-terrorismo-de-estado-ruvte 
- Election data: https://noamlupu.com/data 

## To do
- Make sure to cite IPUMS for the population data. 


## Notes

This is for the imputation of the 4 departamentos that didn't have data for Lupu and Stokes(2009)
**Methods**. Lupu and Stokes (2009) report no 1973 results for four Buenos Aires partidos in the study area: Morón, Esteban Echeverría, General Sarmiento and Florencio Varela. I imputed their March 1973 presidential Peronist (FREJULI) share from the provincial electoral board's official results for the local elections held the same day (Junta Electoral de la Provincia de Buenos Aires 1973). In nine Conurbano partidos with both local and presidential results, the presidential Peronist share exceeded the local one by 1.9 points on average (SD 1.2). I added this gap to the local FREJULI share in Morón and Esteban Echeverría. FREJULI fielded no local candidates in General Sarmiento or Florencio Varela, so I used the local blank-ballot share as a proxy. This proxy came within 3 points of the presidential Peronist share in two partidos where it could be checked (Merlo and Moreno). Imputed values are flagged, and the main results are re-estimated without them.

**Limitations**. Four of the 1973 partidos, containing 27 of the 186 CCDs, have imputed rather than observed vote shares. The estimates are probably accurate to within about ±3 percentage points, which is small relative to the spread across partidos (39–64%).
<!-- 
for (r in c("gba", "tucuman")) {
  options(ccd_region = r)
  source("/home/jupyter-ag2635/final_project/code/eda.R", local = new.env())
  source("/home/jupyter-ag2635/final_project/code/03_monte_carlo.R", local = new.env())
} -->