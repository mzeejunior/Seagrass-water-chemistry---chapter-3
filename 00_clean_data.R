# 00 Data cleaning and quality control
#
# Reads the 15-minute logger data, flags suspect readings and writes one
# quality-controlled dataset used by all later scripts. Flagged values
# are set to NA in the analysis columns; raw values are kept.
#
# Input : data/data.txt
# Output: Output/main/00_clean/ (sensor-fault periods excluded)
#         Output/no_exclusions/00_clean/ (if apply_exclusions = FALSE)

library(tidyverse)
library(lubridate)
library(janitor)

if (!exists("apply_exclusions")) apply_exclusions <- TRUE
base <- if (apply_exclusions) "Output/main" else "Output/no_exclusions"
out_dir <- file.path(base, "00_clean")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Settings ---------------------------------------------------------------

tz_local <- "Africa/Nairobi"

# Plausible ranges for tropical coastal seawater
qc_range <- list(ph = c(7.0, 9.0), do = c(0, 20), temperature = c(20, 38))

# Spike test: deviation from a 5-point running median (75 min)
spike_k   <- 5
spike_thr <- list(ph = 0.2, do = 3, temperature = 2)

# A gap longer than this starts a new deployment segment (h)
deploy_gap_hours <- 6

# Readings flagged at the start and end of each deployment (h).
# The pH electrodes took about a day to settle after deployment.
trim_start_hours <- 24
trim_end_hours   <- 2

# Share of the 96 daily readings needed for a complete day
min_day_coverage <- 0.80

# Import -----------------------------------------------------------------

dat <- read.delim("data/data.txt", header = TRUE, stringsAsFactors = FALSE) %>%
  clean_names() %>%
  rename(ph = p_h, habitat = ecosystem) %>%
  mutate(date_time = mdy_hm(date_time, tz = tz_local),
         location  = str_to_lower(str_trim(location)),
         habitat   = str_to_lower(str_trim(habitat)),
         tide      = str_to_lower(str_trim(tide)))

stopifnot(all(dat$location %in% c("gazi", "shimoni", "lamu")),
          all(dat$habitat  %in% c("bare", "seagrass")),
          all(dat$tide     %in% c("neap", "spring")),
          !any(is.na(dat$date_time)))

dat <- dat %>%
  mutate(location = factor(location, levels = c("gazi", "shimoni", "lamu")),
         habitat  = factor(habitat,  levels = c("bare", "seagrass")),
         tide     = factor(tide,     levels = c("neap", "spring")),
         series   = interaction(location, habitat, sep = "_", drop = TRUE))

n_raw <- nrow(dat)

# Duplicates -------------------------------------------------------------
# Exact duplicate rows are removed. For duplicate timestamps with
# different values, the first record is kept and the case is listed.

dup_exact <- sum(duplicated(dat))
dat <- distinct(dat)

dup_conflict <- dat %>% count(series, date_time) %>% filter(n > 1)
write_csv(dup_conflict, file.path(out_dir, "qc_duplicate_timestamps.csv"))

dat <- dat %>%
  arrange(series, date_time) %>%
  distinct(series, date_time, .keep_all = TRUE)

# Gaps and deployment segments ---------------------------------------------

dat <- dat %>%
  group_by(series) %>%
  mutate(gap_min   = as.numeric(difftime(date_time, lag(date_time), units = "mins")),
         deploy_id = cumsum(is.na(gap_min) | gap_min > deploy_gap_hours * 60)) %>%
  ungroup()

gaps <- dat %>%
  filter(gap_min > 15) %>%
  transmute(series, gap_end = date_time,
            gap_start = date_time - minutes(gap_min),
            gap_hours = round(gap_min / 60, 2))
write_csv(gaps, file.path(out_dir, "qc_gaps.csv"))

deployments <- dat %>%
  group_by(series, deploy_id) %>%
  summarise(start = min(date_time), end = max(date_time),
            days = round(as.numeric(difftime(end, start, units = "days")), 1),
            n = n(), .groups = "drop")
write_csv(deployments, file.path(out_dir, "qc_deployments.csv"))

# Range, spike and edge flags ------------------------------------------------

spike_flag <- function(x, k, thr) {
  out <- rep(FALSE, length(x))
  ok  <- !is.na(x)
  if (sum(ok) >= k) {
    med <- runmed(x[ok], k, endrule = "median")
    out[ok] <- abs(x[ok] - med) > thr
  }
  out
}

dat <- dat %>%
  group_by(series, deploy_id) %>%
  mutate(edge = date_time < min(date_time) + hours(trim_start_hours) |
                date_time > max(date_time) - hours(trim_end_hours),
         spike_ph   = spike_flag(ph, spike_k, spike_thr$ph),
         spike_do   = spike_flag(do, spike_k, spike_thr$do),
         spike_temp = spike_flag(temperature, spike_k, spike_thr$temperature)) %>%
  ungroup() %>%
  mutate(range_ph   = !is.na(ph) & (ph < qc_range$ph[1] | ph > qc_range$ph[2]),
         range_do   = !is.na(do) & (do < qc_range$do[1] | do > qc_range$do[2]),
         range_temp = !is.na(temperature) &
           (temperature < qc_range$temperature[1] | temperature > qc_range$temperature[2]),
         ph_qc   = if_else(edge | range_ph   | spike_ph,   NA_real_, ph),
         do_qc   = if_else(edge | range_do   | spike_do,   NA_real_, do),
         temp_qc = if_else(edge | range_temp | spike_temp, NA_real_, temperature))

# Sensor-fault exclusions ---------------------------------------------------
# Periods identified with 00b_sensor_diagnostics.R.

exclusions <- tribble(
  ~location, ~habitat, ~variable, ~start, ~end, ~reason,
  "gazi", "bare", "do", "2023-07-15 00:00", "2023-09-01 00:00",
  "Progressive DO sensor drift (suspected biofouling): daily minimum fell from about 3 to 0.06 mg/L and the daily DO range rose to 2.6 times that of the seagrass sensor, with no matching change in pH",
  "gazi", "seagrass", "do", "2023-07-15 00:00", "2023-09-01 00:00",
  "Same period as the bare DO fault; seagrass DO range also increased (daily maxima up to 14.6 mg/L). Excluded so both habitats cover the same days",
  "shimoni", "seagrass", "ph", "2023-04-03 00:00", "2023-05-01 00:00",
  "Sustained pH decline (minimum 7.36) not matched by DO; overnight pH and DO changes decoupled; suspected electrode fouling or partial burial",
  "shimoni", "seagrass", "do", "2023-04-03 00:00", "2023-05-01 00:00",
  "Same logger and period as the pH fault; DO minima near zero on 22 and 26 April"
) %>%
  mutate(start = ymd_hm(start, tz = tz_local), end = ymd_hm(end, tz = tz_local))

# DO below 0.5 mg/L in one habitat while the paired logger reads above
# 4 mg/L at the same time: the whole day of DO for that logger is excluded.
rule_days <- dat %>%
  select(location, habitat, date_time, do) %>%
  pivot_wider(names_from = habitat, values_from = do) %>%
  mutate(date = as_date(date_time),
         bare_bad     = !is.na(bare) & !is.na(seagrass) & bare < 0.5 & seagrass > 4,
         seagrass_bad = !is.na(bare) & !is.na(seagrass) & seagrass < 0.5 & bare > 4) %>%
  select(location, date, bare = bare_bad, seagrass = seagrass_bad) %>%
  pivot_longer(c(bare, seagrass), names_to = "habitat", values_to = "bad") %>%
  filter(bad) %>%
  count(location, habitat, date, name = "readings_triggering")

dat <- dat %>% mutate(excl_ph = FALSE, excl_do = FALSE)

if (apply_exclusions) {
  for (i in seq_len(nrow(exclusions))) {
    ex  <- exclusions[i, ]
    idx <- dat$location == ex$location & dat$habitat == ex$habitat &
      dat$date_time >= ex$start & dat$date_time < ex$end
    if (ex$variable == "ph") dat$excl_ph[idx] <- TRUE
    if (ex$variable == "do") dat$excl_do[idx] <- TRUE
  }
  key_rule <- paste(rule_days$location, rule_days$habitat, rule_days$date)
  key_dat  <- paste(dat$location, dat$habitat, as_date(dat$date_time))
  dat$excl_do[key_dat %in% key_rule] <- TRUE

  dat <- dat %>%
    mutate(ph_qc = if_else(excl_ph, NA_real_, ph_qc),
           do_qc = if_else(excl_do, NA_real_, do_qc))
}

write_csv(exclusions, file.path(out_dir, "exclusion_periods.csv"))
write_csv(rule_days, file.path(out_dir, "exclusion_rule_days.csv"))

qc_summary <- dat %>%
  group_by(series) %>%
  summarise(n_rows = n(),
            ph_missing = sum(is.na(ph)), ph_edge = sum(edge & !is.na(ph)),
            ph_range = sum(range_ph), ph_spike = sum(spike_ph),
            ph_excluded = sum(excl_ph & !is.na(ph)), ph_kept = sum(!is.na(ph_qc)),
            do_missing = sum(is.na(do)), do_edge = sum(edge & !is.na(do)),
            do_range = sum(range_do), do_spike = sum(spike_do),
            do_excluded = sum(excl_do & !is.na(do)), do_kept = sum(!is.na(do_qc)),
            temp_missing = sum(is.na(temperature)),
            temp_edge = sum(edge & !is.na(temperature)),
            temp_range = sum(range_temp), temp_spike = sum(spike_temp),
            temp_kept = sum(!is.na(temp_qc)),
            .groups = "drop")
write_csv(qc_summary, file.path(out_dir, "qc_flag_summary.csv"))
print(qc_summary, width = Inf)

# Pairing check: share of timestamps with pH from both loggers -------------

overlap <- dat %>%
  filter(!is.na(ph_qc)) %>%
  distinct(location, habitat, date_time) %>%
  count(location, date_time) %>%
  group_by(location) %>%
  summarise(timestamps = n(), both_loggers = sum(n == 2),
            pct_paired = round(100 * both_loggers / timestamps, 1), .groups = "drop")
write_csv(overlap, file.path(out_dir, "qc_pairing_overlap.csv"))

# Daily coverage -------------------------------------------------------------

daily_coverage <- dat %>%
  mutate(date = as_date(date_time)) %>%
  group_by(location, habitat, date) %>%
  summarise(tide   = names(which.max(table(tide))),
            n_ph   = sum(!is.na(ph_qc)),
            n_do   = sum(!is.na(do_qc)),
            n_temp = sum(!is.na(temp_qc)),
            .groups = "drop") %>%
  mutate(complete_ph   = n_ph   >= min_day_coverage * 96,
         complete_do   = n_do   >= min_day_coverage * 96,
         complete_temp = n_temp >= min_day_coverage * 96)
write_csv(daily_coverage, file.path(out_dir, "daily_coverage.csv"))

coverage_summary <- daily_coverage %>%
  group_by(location, habitat) %>%
  summarise(first_day = min(date), last_day = max(date), days = n(),
            complete_days_ph = sum(complete_ph),
            complete_days_do = sum(complete_do),
            complete_days_temp = sum(complete_temp), .groups = "drop")
write_csv(coverage_summary, file.path(out_dir, "coverage_summary.csv"))
print(coverage_summary, width = Inf)

# Time series with flagged readings in red -----------------------------------

qc_long <- dat %>%
  transmute(series, date_time, pH = ph, DO = do, Temperature = temperature,
            f_pH = edge | range_ph | spike_ph | excl_ph,
            f_DO = edge | range_do | spike_do | excl_do,
            f_Temperature = edge | range_temp | spike_temp) %>%
  pivot_longer(c(pH, DO, Temperature), names_to = "variable", values_to = "value") %>%
  mutate(flag = case_when(variable == "pH" ~ f_pH,
                          variable == "DO" ~ f_DO,
                          TRUE ~ f_Temperature)) %>%
  filter(!is.na(value))

pdf(file.path(out_dir, "qc_timeseries.pdf"), width = 11, height = 7)
for (v in c("pH", "DO", "Temperature")) {
  print(ggplot(filter(qc_long, variable == v), aes(date_time, value)) +
          geom_line(linewidth = 0.2, colour = "grey40") +
          geom_point(data = filter(qc_long, variable == v, flag),
                     colour = "red", size = 0.6) +
          facet_wrap(~ series, scales = "free_x", ncol = 2) +
          labs(title = paste(v, "(flagged readings in red)"), x = NULL, y = v) +
          theme_bw())
}
dev.off()

# Save -----------------------------------------------------------------------

clean <- dat %>%
  mutate(date = as_date(date_time), hour = hour(date_time)) %>%
  select(location, habitat, series, tide, date_time, date, hour, deploy_id,
         ph_raw = ph, do_raw = do, temp_raw = temperature,
         ph = ph_qc, do = do_qc, temperature = temp_qc,
         edge, range_ph, spike_ph, range_do, spike_do, range_temp, spike_temp,
         excl_ph, excl_do)

saveRDS(clean, file.path(out_dir, "insitu_clean_15min.rds"))
write_csv(clean, file.path(out_dir, "insitu_clean_15min.csv"))

cat("Rows in raw file:", n_raw,
    "\nExact duplicates removed:", dup_exact,
    "\nConflicting duplicate timestamps:", nrow(dup_conflict),
    "\nRows in clean file:", nrow(clean), "\n")

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
