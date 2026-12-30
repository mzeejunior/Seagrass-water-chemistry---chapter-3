# Copies the outputs that can be made public into Output_public/
#
# Output/ also holds copies of the data: the 15-minute records
# (insitu_clean_15min.csv and .rds) and daily or run values. Only the files
# listed below are copied, so upload Output_public/ and not Output/.
#
# Run after run_all.R.

include_main_figures <- TRUE   # TRUE adds Figures 1 to 7 and the daily pH figure

from <- "Output"
to   <- "Output_public"
if (dir.exists(to)) stop("Delete the old ", to, " folder first, then run this script again.")

files <- c(
  file.path("main/00_clean", c("qc_flag_summary.csv", "qc_deployments.csv", "qc_pairing_overlap.csv",
                               "coverage_summary.csv", "exclusion_periods.csv", "exclusion_rule_days.csv")),
  file.path("main/01_summary", c("monitoring_periods.csv", "table1.csv", "table1_long.csv", "sessionInfo.txt")),
  file.path("main/02_paired", c("site_paired_results.csv", "pooled_paired_results.csv", "table_S2.csv",
                                "fig_residual_qq.png")),
  file.path("main/03_day_night_low_oxygen", c("table_S3_DO_classes.csv", "DO_low_days.csv",
                                              "DO_hours_below4_paired.csv", "day_night_difference.csv",
                                              "hourly_profile_of_difference.csv",
                                              "fig_day_night_residual_qq.png")),
  file.path("main/04_diel_cycles", c("hourly_means.csv", "mean_cycle_timing_amplitude.csv",
                                     "daily_extremes_timing.csv", "FigureS_distributions.png")),
  file.path("main/05_hydrogen", c("H_summary.csv", "H_paired_results.csv", "fig_H_ratio_residual_qq.png",
                                  "FigureS_H_daily_change.png")),
  file.path("main/06_coupling", c("table_S4_coupling.csv", "respiration_benchmark.csv",
                                  "coupling_paired_habitat.csv")),
  file.path("main/08_daily_tidal", c("harmonic_full_record.csv", "harmonic_15day_blocks.csv",
                                     "harmonic_block_summary.csv",
                                     "FigureS_periodogram.png")),
  file.path("main/09_daily_pH_differences", c("daily_pH_difference_summary.csv",
                                              "daily_pH_difference_by_month.csv",
                                              "daily_pH_difference_fault_check.csv")),
  file.path("no_exclusions/00b_diagnostics", c("fig_daily_envelopes.png", "fig_overnight_pH_DO.png",
                                               "overnight_slopes_retained.csv")),
  file.path("enclosures", c("enclosure_results.csv", "campaign_differences.csv",
                            "FigureS_enclosure_water_level.png", "FigureS_enclosure_time_series.png")),
  c("sensitivity_paired.csv", "sensitivity_day_night.csv", "sensitivity_DO_exposure.csv",
    "sensitivity_DO_classes.csv"))

if (include_main_figures) {
  files <- c(files, list.files(from, pattern = "^Figure[1-7]_.*\\.png$", recursive = TRUE),
             "main/09_daily_pH_differences/Figure_daily_pH_differences.png")
  files <- files[!grepl("^no_exclusions/.*Figure[1-7]_", files)]
}

found <- file.exists(file.path(from, files))
if (any(!found)) message("Not found, so not copied:\n  ", paste(files[!found], collapse = "\n  "))

for (f in files[found]) {
  dir.create(file.path(to, dirname(f)), recursive = TRUE, showWarnings = FALSE)
  file.copy(file.path(from, f), file.path(to, f))
}
message(sum(found), " files copied to ", to, "/")
