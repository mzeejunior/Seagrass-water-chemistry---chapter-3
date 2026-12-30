# 03 Day and night habitat differences, and exposure to low oxygen
#
# Day and night: for each day, the mean seagrass minus bare difference by
# day (06:00 to 17:59) and by night (the other hours of the same date),
# and their contrast (day minus night). A constant offset between two
# loggers gives the same difference at all hours; a metabolic effect
# should change between day and night.
#
# Low oxygen: share of readings below 2 mg/L, 2 to 4 mg/L and 4 mg/L or
# above (Table S3), and a paired comparison of the daily time below
# 4 mg/L. Gazi and Shimoni use days complete in both habitats; Lamu uses
# seagrass days only.
#
# Also checks the spring and neap labels against the lunar cycle.
#
# Input : <base>/00_clean/
# Output: <base>/03_day_night_low_oxygen/ (Figure 4, Table S3)

library(tidyverse)
library(lubridate)
library(nlme)
source("R/helpers.R")

if (!exists("base")) base <- "Output/main"
out_dir <- file.path(base, "03_day_night_low_oxygen")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

clean <- readRDS(file.path(base, "00_clean/insitu_clean_15min.rds"))
coverage <- read_csv(file.path(base, "00_clean/daily_coverage.csv"), show_col_types = FALSE) %>%
  mutate(location = factor(location, levels = levels(clean$location)),
         habitat  = factor(habitat,  levels = levels(clean$habitat)))

# Spring and neap labels against the lunar cycle ---------------------------------
# Labels come from tide tables (predicted daily range > 2 m = spring).
# Spring tides are expected from about one day before to four days after
# new and full moon. New and full moon dates in East Africa Time, from the
# US Naval Observatory phases of the Moon.

syzygy <- as.Date(c(
  "2022-11-08", "2022-11-24", "2022-12-08", "2022-12-23", "2023-01-07",
  "2023-01-21", "2023-02-05", "2023-02-20", "2023-03-07", "2023-03-21",
  "2023-04-06", "2023-04-20", "2023-05-05", "2023-05-19", "2023-06-04",
  "2023-06-18", "2023-07-03", "2023-07-17", "2023-08-01", "2023-08-16",
  "2023-08-31"))

tide_days <- coverage %>%
  distinct(location, date, tide) %>%
  rowwise() %>%
  mutate(days_after_syzygy = {
    dd <- as.numeric(date - syzygy)
    min(dd[dd >= 0])
  }) %>%
  ungroup() %>%
  mutate(expected = if_else(days_after_syzygy <= 4 | days_after_syzygy >= 14,
                            "spring", "neap"),
         agree = tide == expected)
write_csv(tide_days, file.path(out_dir, "tide_labels_vs_lunar_cycle.csv"))

print(tide_days %>%
        group_by(location) %>%
        summarise(days = n(), agree_pct = round(100 * mean(agree), 1), .groups = "drop"))

# Low oxygen ---------------------------------------------------------------------

do_complete <- coverage %>% filter(complete_do) %>% select(location, habitat, date)

do_days <- bind_rows(
  do_complete %>%
    filter(location != "lamu") %>%
    group_by(location, date) %>% filter(n() == 2) %>% ungroup(),
  do_complete %>% filter(location == "lamu", habitat == "seagrass"))

do_used <- clean %>%
  filter(!is.na(do)) %>%
  semi_join(do_days, by = c("location", "habitat", "date"))

# Table S3
do_classes <- do_used %>%
  mutate(class = cut(do, c(-Inf, 2, 4, Inf), right = FALSE,
                     labels = c("< 2 mg/L", "2 to 4 mg/L", "4 mg/L or above"))) %>%
  count(location, habitat, class, .drop = FALSE) %>%
  group_by(location, habitat) %>%
  filter(sum(n) > 0) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>%
  ungroup()
write_csv(do_classes, file.path(out_dir, "table_S3_DO_classes.csv"))
print(do_classes, n = Inf)

do_daily <- do_used %>%
  group_by(location, habitat, date) %>%
  summarise(pct_below2 = 100 * mean(do < 2),
            hours_below4 = 24 * mean(do < 4),
            .groups = "drop")

days_low <- do_daily %>%
  group_by(location, habitat) %>%
  summarise(days = n(),
            days_any_below2 = sum(pct_below2 > 0),
            days_any_below4 = sum(hours_below4 > 0),
            mean_hours_below4 = mean(hours_below4),
            median_hours_below4 = median(hours_below4),
            .groups = "drop")
write_csv(days_low, file.path(out_dir, "DO_low_days.csv"))
print(days_low)

do_paired <- do_daily %>%
  filter(location != "lamu") %>%
  select(location, habitat, date, hours_below4) %>%
  pivot_wider(names_from = habitat, values_from = hours_below4) %>%
  filter(!is.na(bare), !is.na(seagrass)) %>%
  group_by(location) %>%
  mutate(d = seagrass - bare, day = as.integer(date - min(date)) + 1L) %>%
  ungroup()

do_exposure <- do_paired %>%
  group_by(location) %>%
  group_modify(~ fit_paired(.x)) %>%
  ungroup() %>%
  select(-resid)
write_csv(do_exposure, file.path(out_dir, "DO_hours_below4_paired.csv"))
print(do_exposure, width = Inf)

# Day and night differences --------------------------------------------------------

complete_both <- coverage %>%
  select(location, habitat, date,
         ph = complete_ph, do = complete_do, temperature = complete_temp) %>%
  pivot_longer(c(ph, do, temperature), names_to = "variable", values_to = "complete") %>%
  filter(complete) %>%
  count(location, date, variable) %>%
  filter(n == 2) %>%
  select(-n)

d15 <- clean %>%
  select(location, habitat, date_time, date, hour, ph, do, temperature) %>%
  pivot_longer(c(ph, do, temperature), names_to = "variable", values_to = "value") %>%
  pivot_wider(names_from = habitat, values_from = value) %>%
  filter(!is.na(seagrass), !is.na(bare)) %>%
  semi_join(complete_both, by = c("location", "date", "variable")) %>%
  mutate(d = seagrass - bare,
         period = if_else(hour >= 6 & hour < 18, "day", "night"))

daynight <- d15 %>%
  group_by(location, variable, date, period) %>%
  summarise(d = mean(d), .groups = "drop") %>%
  pivot_wider(names_from = period, values_from = d) %>%
  filter(!is.na(day), !is.na(night)) %>%
  mutate(contrast = day - night) %>%
  pivot_longer(c(day, night, contrast), names_to = "metric", values_to = "d") %>%
  group_by(location, variable, metric) %>%
  mutate(day = as.integer(date - min(date)) + 1L) %>%
  ungroup()

daynight_fit <- daynight %>%
  group_by(variable, metric, location) %>%
  group_modify(~ fit_paired(.x)) %>%
  ungroup()

daynight_results <- daynight_fit %>% select(-mean_seagrass, -mean_bare, -resid)
write_csv(daynight_results, file.path(out_dir, "day_night_difference.csv"))
print(daynight_results, n = Inf, width = Inf)

p_qq <- daynight_fit %>%
  filter(metric == "contrast") %>%
  select(variable, location, resid) %>%
  unnest(resid) %>%
  mutate(variable = factor(var_lab[variable], levels = var_lab),
         site = site_factor(location)) %>%
  ggplot(aes(sample = resid)) +
  stat_qq(size = 0.8) + stat_qq_line(colour = "grey40") +
  facet_grid(variable ~ site) +
  labs(x = "Theoretical quantiles", y = "Normalised residuals") +
  theme_bw()
ggsave(file.path(out_dir, "fig_day_night_residual_qq.png"), p_qq, width = 8, height = 7, dpi = 300)

# Figure 4: hourly profile of the difference ---------------------------------------
# Bands are 1.96 standard errors across days (descriptive).

hourly <- d15 %>%
  group_by(location, variable, date, hour) %>%
  summarise(d = mean(d), .groups = "drop") %>%
  group_by(location, variable, hour) %>%
  summarise(n_days = n(), mean_d = mean(d), se = sd(d) / sqrt(n()), .groups = "drop") %>%
  mutate(lo = mean_d - 1.96 * se, hi = mean_d + 1.96 * se)
write_csv(hourly, file.path(out_dir, "hourly_profile_of_difference.csv"))

p_diel <- hourly %>%
  mutate(variable = factor(var_lab[variable], levels = var_lab),
         site = site_factor(location)) %>%
  ggplot(aes(hour, mean_d)) +
  annotate("rect", xmin = -0.5, xmax = 5.5, ymin = -Inf, ymax = Inf, fill = "grey90") +
  annotate("rect", xmin = 17.5, xmax = 23.5, ymin = -Inf, ymax = Inf, fill = "grey90") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.3) +
  geom_line() +
  facet_grid(variable ~ site, scales = "free_y", drop = FALSE) +
  scale_x_continuous(breaks = seq(0, 24, 6), limits = c(-0.5, 23.5), expand = c(0, 0)) +
  labs(x = "Hour of day (EAT)", y = "Seagrass minus bare") +
  theme_bw()

fig4 <- add_panel_letters(p_diel, data_layer = 5)
ggsave(file.path(out_dir, "Figure4_diel_profile_of_difference.png"), fig4,
       width = 9, height = 7, dpi = 600)
ggsave(file.path(out_dir, "Figure4_diel_profile_of_difference.pdf"), fig4, width = 9, height = 7)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
