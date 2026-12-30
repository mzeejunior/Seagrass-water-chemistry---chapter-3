# 04 Daily cycles of pH, DO and temperature
#
# Hourly means (± SD across days) by site and habitat, the timing and
# size of the mean daily cycle, and the timing of daily extremes on
# individual days. Complete days only (at least 80% of readings).
#
# Input : <base>/00_clean/
# Output: <base>/04_diel_cycles/ (Figure 2)

library(tidyverse)
library(lubridate)
source("R/helpers.R")

if (!exists("base")) base <- "Output/main"
out_dir <- file.path(base, "04_diel_cycles")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

clean <- readRDS(file.path(base, "00_clean/insitu_clean_15min.rds"))
coverage <- read_csv(file.path(base, "00_clean/daily_coverage.csv"), show_col_types = FALSE)

complete_long <- coverage %>%
  select(location, habitat, date,
         ph = complete_ph, do = complete_do, temperature = complete_temp) %>%
  pivot_longer(c(ph, do, temperature), names_to = "variable", values_to = "complete") %>%
  filter(complete) %>%
  mutate(location = as.character(location), habitat = as.character(habitat))

long <- clean %>%
  select(location, habitat, date, hour, ph, do, temperature) %>%
  pivot_longer(c(ph, do, temperature), names_to = "variable", values_to = "value") %>%
  filter(!is.na(value)) %>%
  mutate(location = as.character(location), habitat = as.character(habitat)) %>%
  semi_join(complete_long, by = c("location", "habitat", "date", "variable"))

# Hourly means: within each day first, then across days -------------------------

hourly <- long %>%
  group_by(location, habitat, variable, date, hour) %>%
  summarise(value = mean(value), .groups = "drop") %>%
  group_by(location, habitat, variable, hour) %>%
  summarise(n_days = n(), mean = mean(value), sd = sd(value), .groups = "drop")
write_csv(hourly, file.path(out_dir, "hourly_means.csv"))

cycle_summary <- hourly %>%
  group_by(location, habitat, variable) %>%
  summarise(hour_of_max = hour[which.max(mean)], max_hourly_mean = max(mean),
            hour_of_min = hour[which.min(mean)], min_hourly_mean = min(mean),
            amplitude = max(mean) - min(mean), n_days = max(n_days),
            .groups = "drop") %>%
  arrange(variable, location, habitat)
write_csv(cycle_summary, file.path(out_dir, "mean_cycle_timing_amplitude.csv"))
print(cycle_summary, n = Inf, width = Inf)

# Timing of the daily minimum and maximum on individual days ----------------------

timing <- long %>%
  filter(variable != "temperature") %>%
  group_by(location, habitat, variable, date) %>%
  summarise(hour_min = hour[which.min(value)], hour_max = hour[which.max(value)],
            .groups = "drop") %>%
  group_by(location, habitat, variable) %>%
  summarise(n_days = n(),
            median_hour_min = median(hour_min), iqr_hour_min = IQR(hour_min),
            median_hour_max = median(hour_max), iqr_hour_max = IQR(hour_max),
            .groups = "drop")
write_csv(timing, file.path(out_dir, "daily_extremes_timing.csv"))
print(timing, width = Inf)

# Figure 2 -------------------------------------------------------------------------

night   <- tibble(xmin = c(-0.5, 17.5), xmax = c(5.5, 23.5))
hypoxia <- tibble(variable = factor(var_lab["do"], levels = var_lab), y = 2)

plot_hourly <- hourly %>%
  mutate(site = site_factor(location),
         Habitat = str_to_title(habitat),
         variable = factor(var_lab[variable], levels = var_lab))

p_cycle <- ggplot(plot_hourly, aes(hour, mean, colour = Habitat, fill = Habitat)) +
  geom_rect(data = night, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = "grey92") +
  geom_hline(data = hypoxia, aes(yintercept = y), linetype = "dashed",
             colour = "grey40", linewidth = 0.4) +
  geom_ribbon(aes(ymin = mean - sd, ymax = mean + sd), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 0.8) +
  facet_grid(variable ~ site, scales = "free_y", switch = "y") +
  scale_colour_manual(values = hab_col) +
  scale_fill_manual(values = hab_col) +
  scale_x_continuous(breaks = seq(0, 24, 6), limits = c(-0.5, 23.5), expand = c(0, 0)) +
  labs(x = "Hour of day", y = NULL, colour = NULL, fill = NULL) +
  theme_bw() +
  theme(strip.placement = "outside", strip.background.y = element_blank(),
        legend.position = "top", panel.grid.minor = element_blank())

fig2 <- add_panel_letters(p_cycle)
ggsave(file.path(out_dir, "Figure2_diel_cycles.png"), fig2, width = 9, height = 7.5, dpi = 600)
ggsave(file.path(out_dir, "Figure2_diel_cycles.pdf"), fig2, width = 9, height = 7.5)

# Supplementary figure: distribution of 15-minute readings ---------------------------

p_dens <- long %>%
  mutate(site = site_factor(location),
         Habitat = str_to_title(habitat),
         variable = factor(var_lab[variable], levels = var_lab)) %>%
  ggplot(aes(value, colour = Habitat, fill = Habitat)) +
  geom_density(alpha = 0.25) +
  facet_grid(site ~ variable, scales = "free") +
  scale_colour_manual(values = hab_col) +
  scale_fill_manual(values = hab_col) +
  labs(x = NULL, y = "Density", colour = NULL, fill = NULL) +
  theme_bw() + theme(legend.position = "top")
ggsave(file.path(out_dir, "FigureS_distributions.png"), add_panel_letters(p_dens),
       width = 9, height = 7, dpi = 600)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
