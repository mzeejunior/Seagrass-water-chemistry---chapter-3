# Seagrass effects on pH and dissolved oxygen under tidal exchange in Kenya

R code and results for a study comparing pH, dissolved oxygen (DO) and temperature in seagrass and adjacent bare habitats at three sites on the Kenyan coast (Gazi Bay, Lamu and Shimoni), and in seagrass and bare enclosures in Gazi Bay.

This work is Chapter 3 of the PhD thesis of Ahmed H. Mohamed (Edinburgh Napier University). A manuscript based on the chapter is under review.

## Data

**The data are not included in this version.** The logger and enclosure data will be added in a new release when the paper is accepted. Until then the scripts show how the analysis was done, but they cannot be run.

The map layers used for Figure 1 belong to other providers and are not included. Seagrass distribution from World Conservation Monitoring Centre (WCMC - 2016 Sentinel-2 map); marine protected area boundaries from the World Database on Protected Areas (UNEP-WCMC and IUCN). Sea boundaries from the IHO Sea Areas, version 3 (Flanders Marine Institute, marineregions.org).

## Folder layout

```
R/
  helpers.R         shared settings and functions
00_clean_data.R ... 09_daily_pH_differences.R
figure1_study_sites.R
run_all.R
prepare_public_outputs.R
Output_public/      summary tables and figures

Not included in this version:
data/
  data.txt          15-minute logger records (pH, DO, temperature), three sites
  Mesocosm.txt      enclosure experiment, Gazi 2022
  shapefiles/       layers for Figure 1
```

With the data in place, run everything from the project folder with `source("run_all.R")`. Results are written to `Output/`. That folder also holds copies of the data, so `prepare_public_outputs.R` copies only the summary tables and selected figures to `Output_public/`.

## Scripts

| Script | What it does | Paper or thesis |
|---|---|---|
| 00_clean_data.R | Quality control, sensor-fault exclusions, complete days | Methods |
| 00b_sensor_diagnostics.R | Checks used to identify sensor-fault periods | Supplement |
| 01_summary_statistics.R | Monitoring periods, summary table, daily values | Table 1 |
| 02_paired_habitat_tests.R | Paired daily seagrass and bare comparisons | Figure 3, Table S2 |
| 03_day_night_and_low_oxygen.R | Day and night differences, low-oxygen exposure | Figure 4, Table S3 |
| 04_diel_cycles.R | Hourly means and timing of daily extremes | Figure 2 |
| 05_hydrogen_ion.R | Hydrogen ion activity | Supplement |
| 06_pH_DO_coupling.R | Overnight and morning pH and DO changes | Figure 6, Table S4 |
| 07_enclosures.R | Enclosure experiment | Figure 7 |
| 08_daily_and_tidal_cycles.R | Daily and tidal shares of within-day variation | Figure 5 |
| 09_daily_pH_differences.R | Seagrass minus bare difference in mean pH on each day, by month, and near the sensor faults | Daily pH difference figure |
| figure1_study_sites.R | Study site map | Figure 1 |
| run_all.R | Runs all of the above | |
| prepare_public_outputs.R | Copies the results that can be shared to `Output_public/` | |

`00b_sensor_diagnostics.R` needs the run without exclusions (`apply_exclusions <- FALSE; source("00_clean_data.R")`), which `run_all.R` does automatically.

pH is on the NBS scale, DO is in mg/L, temperature is in degrees Celsius, and times are East Africa Time (UTC+3).

## Software

R 4.6.1 with tidyverse, lubridate, janitor, nlme, seacarb, splines, gtable, sf, ggspatial, patchwork and rnaturalearth.

## Versions

- v1.0.0: scripts, summary tables and figures, without data
- Next release: data added when the paper is accepted

## Licence

Code: MIT License. Tables and figures: CC BY 4.0.

## How to cite

> Mohamed, A. H., Diele, K., Fusi, M., Huxham, M. (2026). Seagrass effects on pH and dissolved oxygen under tidal exchange in Kenya: The R scripts and supplementary materials for this chapter are available on GitHub https://github.com/mzeejunior/Seagrass-water-chemistry---chapter-3. Zenodo. https://doi.org/10.5281/zenodo.25791626

## Contact

Ahmed H. Mohamed, ahmed.mohamed@napier.ac.uk
