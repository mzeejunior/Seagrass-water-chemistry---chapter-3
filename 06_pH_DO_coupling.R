# 06 Coupling between pH and DO
#
# Respiration lowers pH and DO together at night; photosynthesis raises
# both in the morning. For each logger, the change in pH and DO over each
# night (19:00 to 05:59) and each morning (07:00 to 12:59) is calculated as
# the mean of the last hour minus the mean of the first hour. A window
# needs about 75% of its readings.
#
# Night slopes use nights on which DO fell (a rise in DO overnight cannot
# come from respiration and indicates water exchange). Morning slopes use
# all mornings. Confidence intervals: moving-block bootstrap (blocks of 7
# consecutive windows, 2000 resamples; Kunsch 1989).
#
# Respiration benchmark: pH change for 1 mg/L of O2 respired, assuming a
# respiratory quotient of 1, a closed system, salinity 35 and total
# alkalinity 2000, 2300 and 2500 umol/kg (seacarb).
#
# pH scale: the sensors were calibrated with NBS buffers, whereas seacarb
# uses the total scale. NBS pH in seawater is about 0.13 units higher than
# total-scale pH (Lewis and Wallace 1998), but the exact offset depends on
# the electrode and was not measured. The starting pH is therefore lowered
# by 0.10 and 0.15 units for the main benchmark. The unadjusted benchmark
# (offset 0) is kept in Table S4 as a sensitivity check. The offset does
# not affect the observed slopes, only the predicted ones.
#
# Input : <base>/00_clean/
# Output: <base>/06_coupling/ (Figure 6, Table S4)

library(tidyverse)
library(lubridate)
library(seacarb)
source("R/helpers.R")

if (!exists("base")) base <- "Output/main"
out_dir <- file.path(base, "06_coupling")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

clean <- readRDS(file.path(base, "00_clean/insitu_clean_15min.rds"))
set.seed(2026)

min_readings <- c(night = 32, morning = 18)
lab_w <- c(night = "Night (19:00 to 06:00)", morning = "Morning (07:00 to 13:00)")

# Windows ---------------------------------------------------------------------

w <- clean %>%
  filter(!is.na(ph), !is.na(do)) %>%
  mutate(location = as.character(location), habitat = as.character(habitat),
         window = case_when(hour >= 19 | hour <= 5 ~ "night",
                            hour >= 7 & hour <= 12 ~ "morning",
                            TRUE ~ NA_character_),
         window_date = if_else(window == "night" & hour <= 5, date - 1, date)) %>%
  filter(!is.na(window))

summarise_window <- function(df, type) {
  if (nrow(df) < min_readings[[type]] || sd(df$do) == 0) return(tibble())
  df <- arrange(df, date_time)
  f  <- lm(ph ~ do, data = df)
  tibble(n = nrow(df),
         slope = unname(coef(f)[2]),
         r2 = summary(f)$r.squared,
         d_do = mean(tail(df$do, 4)) - mean(head(df$do, 4)),
         d_ph = mean(tail(df$ph, 4)) - mean(head(df$ph, 4)))
}

windows <- w %>%
  group_by(location, habitat, window, window_date) %>%
  group_modify(~ summarise_window(.x, .y$window)) %>%
  ungroup()
write_csv(windows, file.path(out_dir, "windows.csv"))

# Respiration benchmark -----------------------------------------------------------

ref <- clean %>%
  filter(!is.na(ph)) %>%
  mutate(location = as.character(location)) %>%
  group_by(location) %>%
  summarise(pH0 = mean(ph), T0 = mean(temperature, na.rm = TRUE), .groups = "drop")

d_dic <- 31.25 / 1.0225 * 1e-6   # mol/kg of CO2 per mg/L of O2 respired (RQ = 1)
scale_offset <- c(0, 0.10, 0.15) # NBS minus total scale; 0 = unadjusted

bench <- expand_grid(ref, TA = c(2000, 2300, 2500), offset = scale_offset) %>%
  rowwise() %>%
  mutate(pH_total = pH0 - offset,
         DIC0 = carb(flag = 8, var1 = pH_total, var2 = TA * 1e-6, S = 35, T = T0)$DIC,
         pH1  = carb(flag = 15, var1 = TA * 1e-6, var2 = DIC0 + d_dic, S = 35, T = T0)$pH,
         expected_slope = pH_total - pH1) %>%
  ungroup()
write_csv(bench, file.path(out_dir, "respiration_benchmark.csv"))

# Main range: adjusted to the total scale (offset 0.10 to 0.15)
# Sensitivity: unadjusted (offset 0)
bench_range <- bench %>%
  group_by(location) %>%
  summarise(respiration_slope_min = min(expected_slope[offset > 0]),
            respiration_slope_max = max(expected_slope[offset > 0]),
            unadjusted_slope_min  = min(expected_slope[offset == 0]),
            unadjusted_slope_max  = max(expected_slope[offset == 0]),
            .groups = "drop")
print(bench_range)

# Table S4 ---------------------------------------------------------------------------

nights <- windows %>%
  filter(window == "night") %>%
  group_by(location, habitat) %>%
  summarise(nights = n(), nights_do_fell = sum(d_do < 0),
            pct_nights_do_rose = 100 * mean(d_do >= 0),
            median_dph_do_rose = if (any(d_do >= 0)) median(d_ph[d_do >= 0]) else NA_real_,
            .groups = "drop")

night_slope <- windows %>%
  filter(window == "night", d_do < 0) %>%
  group_by(location, habitat) %>%
  group_modify(~ block_boot_slope(.x)) %>%
  ungroup() %>%
  rename_with(~ paste0("night_", .x), -c(location, habitat))

morning_slope <- windows %>%
  filter(window == "morning") %>%
  group_by(location, habitat) %>%
  group_modify(~ block_boot_slope(.x)) %>%
  ungroup() %>%
  rename_with(~ paste0("morning_", .x), -c(location, habitat))

table_s4 <- nights %>%
  left_join(night_slope, by = c("location", "habitat")) %>%
  left_join(morning_slope, by = c("location", "habitat")) %>%
  left_join(bench_range, by = "location") %>%
  mutate(across(where(is.double), ~ round(.x, 3)),
         site = site_factor(location)) %>%
  arrange(site, habitat) %>%
  select(-site)
write_csv(table_s4, file.path(out_dir, "table_S4_coupling.csv"))
print(table_s4, width = Inf)

# Habitat comparison of coupling (Gazi, Shimoni) ---------------------------------------
# Paired windows; mean seagrass minus bare difference in the within-window
# slope and R2, with a moving-block bootstrap CI.

paired_cpl <- windows %>%
  select(location, habitat, window, window_date, slope, r2) %>%
  pivot_longer(c(slope, r2), names_to = "metric", values_to = "value") %>%
  pivot_wider(names_from = habitat, values_from = value) %>%
  filter(!is.na(seagrass), !is.na(bare)) %>%
  arrange(location, window, metric, window_date) %>%
  mutate(d = seagrass - bare) %>%
  group_by(location, window, metric) %>%
  summarise(n_windows = n(), median_seagrass = median(seagrass),
            median_bare = median(bare), mean_d = mean(d),
            ci = list(block_boot_mean(d)), .groups = "drop") %>%
  mutate(lo = map_dbl(ci, 1), hi = map_dbl(ci, 2)) %>%
  select(-ci)
write_csv(paired_cpl, file.path(out_dir, "coupling_paired_habitat.csv"))
print(paired_cpl, width = Inf)

# Figure 6 -------------------------------------------------------------------------------
# The grey wedge shows the adjusted respiration range (offset 0.10 to 0.15).

dat <- windows %>%
  mutate(site = site_factor(location),
         Habitat = str_to_title(habitat),
         panel_row = factor(lab_w[window], levels = lab_w),
         point_type = if_else(window == "night" & d_do >= 0,
                              "Night with DO rise", "Other windows"))

fit_lines <- dat %>%
  filter(!(window == "night" & d_do >= 0)) %>%
  group_by(site, Habitat, panel_row) %>%
  summarise(b0 = coef(lm(d_ph ~ d_do))[1], b1 = coef(lm(d_ph ~ d_do))[2],
            xmin = min(d_do), xmax = max(d_do), .groups = "drop") %>%
  mutate(ymin = b0 + b1 * xmin, ymax = b0 + b1 * xmax)

wedge <- bench_range %>%
  inner_join(dat %>% filter(window == "night") %>%
               group_by(location) %>% summarise(x0 = min(d_do), .groups = "drop"),
             by = "location") %>%
  rowwise() %>%
  mutate(poly = list(tibble(x = c(x0, 0, x0),
                            y = c(respiration_slope_min * x0, 0,
                                  respiration_slope_max * x0)))) %>%
  ungroup() %>%
  unnest(poly) %>%
  mutate(site = site_factor(location),
         panel_row = factor(lab_w["night"], levels = lab_w))

p_cpl <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_vline(xintercept = 0, colour = "grey80") +
  geom_polygon(data = wedge, aes(x, y), fill = "grey60", alpha = 0.35) +
  geom_point(data = dat, aes(d_do, d_ph, colour = Habitat, shape = point_type),
             size = 1.3, alpha = 0.7) +
  geom_segment(data = fit_lines,
               aes(x = xmin, xend = xmax, y = ymin, yend = ymax, colour = Habitat),
               linewidth = 0.9) +
  facet_grid(panel_row ~ site, scales = "free") +
  scale_colour_manual(values = hab_col) +
  scale_shape_manual(values = c(`Other windows` = 16, `Night with DO rise` = 1),
                     breaks = "Night with DO rise") +
  labs(x = "Change in DO over the window (mg/L)", y = "Change in pH over the window",
       colour = NULL, shape = NULL) +
  theme_bw() + theme(legend.position = "top")

fig6 <- add_panel_letters(p_cpl)
ggsave(file.path(out_dir, "Figure6_pH_DO_coupling.png"), fig6, width = 9, height = 6, dpi = 600)
ggsave(file.path(out_dir, "Figure6_pH_DO_coupling.pdf"), fig6, width = 9, height = 6)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))