# 00b Sensor diagnostics
#
# Checks the data before sensor-fault exclusions, to identify periods in
# which a sensor, rather than the water, drove the readings. Run after
# 00_clean_data.R with apply_exclusions = FALSE.
#
# Three checks
#   1. Runs of low DO (< 2 mg/L) and low pH (< 7.9) lasting at least 1 h,
#      with conditions in both habitats during each run.
#   2. Daily DO and pH envelopes (minimum and maximum) through time.
#      Fouling of an optical DO sensor widens the daily range over time.
#   3. Overnight change in pH against overnight change in DO. Respiration
#      lowers both; nights far from this relationship are suspect.
#
# Input : Output/no_exclusions/00_clean/insitu_clean_15min.rds
# Output: Output/no_exclusions/00b_diagnostics/

library(tidyverse)
library(lubridate)
source("R/helpers.R")

base <- "Output/no_exclusions"
out_dir <- file.path(base, "00b_diagnostics")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

clean <- readRDS(file.path(base, "00_clean/insitu_clean_15min.rds"))

# Periods later excluded (see 00_clean_data.R)
suspect_label <- function(location, habitat, date) {
  case_when(
    location == "gazi" & date >= as.Date("2023-07-15") ~ "Gazi DO, from 15 Jul",
    location == "shimoni" & habitat == "seagrass" & date >= as.Date("2023-04-03") ~
      "Shimoni seagrass, from 3 Apr",
    TRUE ~ "Retained")
}
suspect_col <- c("Retained" = "grey50", "Gazi DO, from 15 Jul" = "red",
                 "Shimoni seagrass, from 3 Apr" = "blue")

# 1. Low-DO and low-pH runs -------------------------------------------------

find_runs <- function(df, var, thr, min_readings = 4) {
  df   <- arrange(df, date_time)
  x    <- df[[var]]
  cond <- !is.na(x) & x < thr
  r    <- rle(cond)
  ends <- cumsum(r$lengths)
  starts <- ends - r$lengths + 1
  keep <- r$values & r$lengths >= min_readings
  if (!any(keep)) return(tibble())
  s <- starts[keep]; e <- ends[keep]
  tibble(start = df$date_time[s], end = df$date_time[e],
         duration_h = r$lengths[keep] * 0.25,
         lowest = map2_dbl(s, e, ~ min(x[.x:.y])),
         pct_daytime = map2_dbl(s, e, ~ 100 * mean(df$hour[.x:.y] >= 6 & df$hour[.x:.y] < 18)))
}

both_habitats <- function(loc, start, end) {
  clean %>%
    filter(location == loc, date_time >= start, date_time <= end) %>%
    group_by(habitat) %>%
    summarise(do = mean(do, na.rm = TRUE), ph = mean(ph, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = habitat, values_from = c(do, ph))
}

runs_do <- clean %>%
  filter(!(location == "lamu" & habitat == "bare")) %>%
  group_by(location, habitat) %>%
  group_modify(~ find_runs(.x, "do", 2)) %>%
  ungroup()
if (nrow(runs_do) > 0) {
  runs_do <- runs_do %>%
    mutate(w = pmap(list(as.character(location), start, end), both_habitats)) %>%
    unnest(w)
}
write_csv(runs_do, file.path(out_dir, "low_DO_runs.csv"))

runs_ph <- clean %>%
  filter(location == "shimoni") %>%
  group_by(location, habitat) %>%
  group_modify(~ find_runs(.x, "ph", 7.9)) %>%
  ungroup()
write_csv(runs_ph, file.path(out_dir, "low_pH_runs_shimoni.csv"))

# Plot each run with 24 h either side (runs less than 12 h apart merged)
merge_runs <- function(rn) {
  if (nrow(rn) == 0) return(rn)
  rn %>%
    arrange(location, habitat, start) %>%
    group_by(location, habitat) %>%
    mutate(gap = as.numeric(difftime(start, lag(end), units = "hours")),
           event = cumsum(is.na(gap) | gap > 12)) %>%
    group_by(location, habitat, event) %>%
    summarise(start = min(start), end = max(end), hours = sum(duration_h), .groups = "drop")
}

plot_event <- function(ev, what) {
  clean %>%
    filter(location == ev$location,
           date_time >= ev$start - hours(24), date_time <= ev$end + hours(24)) %>%
    select(habitat, date_time, DO = do, pH = ph, Temperature = temperature) %>%
    pivot_longer(c(DO, pH, Temperature), names_to = "variable") %>%
    ggplot(aes(date_time, value, colour = habitat)) +
    annotate("rect", xmin = ev$start, xmax = ev$end, ymin = -Inf, ymax = Inf,
             fill = "orange", alpha = 0.15) +
    geom_line(linewidth = 0.4, na.rm = TRUE) +
    facet_wrap(~ variable, ncol = 1, scales = "free_y") +
    labs(title = sprintf("%s: %s %s, %s to %s", what, ev$location, ev$habitat,
                         format(ev$start, "%d %b %H:%M"), format(ev$end, "%d %b %H:%M")),
         x = NULL, y = NULL, colour = NULL) +
    theme_bw()
}

ev_do <- merge_runs(runs_do)
ev_ph <- merge_runs(runs_ph)
pdf(file.path(out_dir, "low_DO_pH_runs.pdf"), width = 10, height = 7)
for (i in seq_len(nrow(ev_do))) print(plot_event(ev_do[i, ], "DO < 2 mg/L"))
for (i in seq_len(nrow(ev_ph))) print(plot_event(ev_ph[i, ], "pH < 7.9"))
dev.off()

# 2. Daily envelopes ----------------------------------------------------------

env <- clean %>%
  group_by(location, habitat, date) %>%
  summarise(n_do = sum(!is.na(do)), n_ph = sum(!is.na(ph)),
            do_min = if (n_do > 0) min(do, na.rm = TRUE) else NA_real_,
            do_max = if (n_do > 0) max(do, na.rm = TRUE) else NA_real_,
            ph_min = if (n_ph > 0) min(ph, na.rm = TRUE) else NA_real_,
            ph_max = if (n_ph > 0) max(ph, na.rm = TRUE) else NA_real_,
            .groups = "drop") %>%
  filter(n_do >= 77 | n_ph >= 77) %>%
  mutate(do_range = do_max - do_min, ph_range = ph_max - ph_min)
write_csv(env, file.path(out_dir, "daily_envelopes.csv"))

range_ratio <- env %>%
  filter(location != "lamu") %>%
  select(location, habitat, date, do_range) %>%
  pivot_wider(names_from = habitat, values_from = do_range) %>%
  mutate(do_range_ratio = bare / seagrass)
write_csv(range_ratio, file.path(out_dir, "daily_DO_range_ratio.csv"))

p_env <- env %>%
  filter(location != "lamu") %>%
  select(location, habitat, date, `DO min (mg/L)` = do_min, `DO max (mg/L)` = do_max,
         `pH min` = ph_min, `pH max` = ph_max) %>%
  pivot_longer(-c(location, habitat, date)) %>%
  mutate(site = site_factor(location), Habitat = str_to_title(habitat)) %>%
  ggplot(aes(date, value, colour = Habitat)) +
  geom_line(linewidth = 0.4, na.rm = TRUE) +
  facet_grid(name ~ site, scales = "free") +
  scale_colour_manual(values = hab_col) +
  labs(x = NULL, y = NULL, colour = NULL) +
  theme_bw() + theme(legend.position = "top")
ggsave(file.path(out_dir, "fig_daily_envelopes.png"), add_panel_letters(p_env),
       width = 9, height = 8, dpi = 600)

# 3. Overnight change in pH against overnight change in DO --------------------
# Dusk = 18:00 to 18:59, dawn = 05:00 to 05:59 the next morning.

dusk <- clean %>% filter(hour == 18) %>%
  group_by(location, habitat, night = date) %>%
  summarise(do_dusk = mean(do, na.rm = TRUE), ph_dusk = mean(ph, na.rm = TRUE),
            .groups = "drop")
dawn <- clean %>% filter(hour == 5) %>%
  group_by(location, habitat, night = date - 1) %>%
  summarise(do_dawn = mean(do, na.rm = TRUE), ph_dawn = mean(ph, na.rm = TRUE),
            .groups = "drop")

nights <- inner_join(dusk, dawn, by = c("location", "habitat", "night")) %>%
  mutate(d_do = do_dawn - do_dusk, d_ph = ph_dawn - ph_dusk,
         period = suspect_label(location, habitat, night)) %>%
  filter(is.finite(d_do), is.finite(d_ph))
write_csv(nights, file.path(out_dir, "overnight_changes.csv"))

night_slopes <- nights %>%
  filter(period == "Retained") %>%
  group_by(location, habitat) %>%
  summarise(n_nights = n(), slope_ph_per_mgL = coef(lm(d_ph ~ d_do))[2],
            r = cor(d_ph, d_do), .groups = "drop")
write_csv(night_slopes, file.path(out_dir, "overnight_slopes_retained.csv"))
print(night_slopes)

p_night <- nights %>%
  mutate(site = site_factor(location), Habitat = str_to_title(habitat)) %>%
  ggplot(aes(d_do, d_ph, colour = period)) +
  geom_hline(yintercept = 0, colour = "grey85") +
  geom_vline(xintercept = 0, colour = "grey85") +
  geom_point(alpha = 0.7, size = 1.2) +
  facet_grid(Habitat ~ site, scales = "free") +
  scale_colour_manual(values = suspect_col) +
  labs(x = "Overnight change in DO (mg/L)", y = "Overnight change in pH", colour = NULL) +
  theme_bw() + theme(legend.position = "top")
ggsave(file.path(out_dir, "fig_overnight_pH_DO.png"), add_panel_letters(p_night, data_layer = 3),
       width = 9, height = 6, dpi = 600)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
