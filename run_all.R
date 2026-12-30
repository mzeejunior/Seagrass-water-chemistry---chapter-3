# Runs the full analysis from the project folder.
#
# The in situ scripts run twice: with the sensor-fault periods excluded
# (Output/main, used in the paper) and without (Output/no_exclusions,
# sensitivity check). The two runs are then compared.
#
# Output/ contains copies of the data. To share results, run
# prepare_public_outputs.R afterwards and share Output_public/ only.

library(tidyverse)

insitu <- c("01_summary_statistics.R", "02_paired_habitat_tests.R",
            "03_day_night_and_low_oxygen.R", "04_diel_cycles.R",
            "05_hydrogen_ion.R", "06_pH_DO_coupling.R",
            "08_daily_and_tidal_cycles.R", "09_daily_pH_differences.R")

for (apply_exclusions in c(TRUE, FALSE)) {
  base <- if (apply_exclusions) "Output/main" else "Output/no_exclusions"
  message("Running ", base)
  source("00_clean_data.R", local = new.env())
  for (s in insitu) source(s, local = new.env())
}
rm(base, apply_exclusions)

source("00b_sensor_diagnostics.R", local = new.env())
source("07_enclosures.R", local = new.env())
source("figure1_study_sites.R", local = new.env())

# Main run against the run without exclusions -------------------------------

read_run <- function(b, f) {
  read_csv(file.path(b, f), show_col_types = FALSE) %>% mutate(run = basename(b))
}
runs <- c("Output/main", "Output/no_exclusions")

paired_cmp <- map_dfr(runs, read_run, f = "02_paired/site_paired_results.csv") %>%
  select(run, variable, metric, location, n_days, est, lo, hi, p) %>%
  pivot_wider(names_from = run, values_from = c(n_days, est, lo, hi, p))
write_csv(paired_cmp, "Output/sensitivity_paired.csv")

daynight_cmp <- map_dfr(runs, read_run, f = "03_day_night_low_oxygen/day_night_difference.csv") %>%
  select(run, variable, metric, location, n_days, est, lo, hi, p) %>%
  pivot_wider(names_from = run, values_from = c(n_days, est, lo, hi, p))
write_csv(daynight_cmp, "Output/sensitivity_day_night.csv")

exposure_cmp <- map_dfr(runs, read_run, f = "03_day_night_low_oxygen/DO_hours_below4_paired.csv") %>%
  select(run, location, n_days, mean_seagrass, mean_bare, est, lo, hi, p)
write_csv(exposure_cmp, "Output/sensitivity_DO_exposure.csv")

classes_cmp <- map_dfr(runs, read_run, f = "03_day_night_low_oxygen/table_S3_DO_classes.csv")
write_csv(classes_cmp, "Output/sensitivity_DO_classes.csv")
