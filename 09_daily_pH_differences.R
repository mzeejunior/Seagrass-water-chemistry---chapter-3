# 09 Daily differences in mean pH between habitats
#
# Shows the seagrass minus bare difference in daily mean pH on every
# complete day, and its distribution, for each site. Script 02 gives the
# mean differences and confidence intervals; this figure shows the days
# behind them. Dotted lines mark the stated accuracy of the pH loggers
# (0.10 units).
#
# Two checks follow the figure. The first gives the difference for each
# month, by day and by night, with the mean pH of each logger. A change
# over months that is equal by day and night may be sensor drift. The
# second repeats the site estimates without days close to the sensor
# faults found in script 00.
#
# Input : <base>/02_paired/paired_daily_differences.csv
#         <base>/00_clean/insitu_clean_15min.rds
# Output: <base>/09_daily_pH_differences/

library(tidyverse)
library(patchwork)
library(nlme)
source("R/helpers.R")

if (!exists("base")) base <- "Output/main"
out_dir <- file.path(base, "09_daily_pH_differences")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

logger_accuracy <- 0.10

ph_days <- read_csv(file.path(base, "02_paired/paired_daily_differences.csv"),
                    show_col_types = FALSE) %>%
  filter(variable == "ph", metric == "mean") %>%
  mutate(site   = site_factor(location),
         higher = factor(if_else(d > 0, "Seagrass", "Bare"), levels = c("Bare", "Seagrass")))

# Days with higher pH in seagrass ------------------------------------------------

day_counts <- ph_days %>%
  group_by(site) %>%
  summarise(n_days = n(), days_seagrass_higher = sum(d > 0), days_bare_higher = sum(d < 0),
            mean_d = mean(d), median_d = median(d), sd_d = sd(d),
            min_d = min(d), max_d = max(d),
            days_beyond_accuracy = sum(abs(d) > logger_accuracy), .groups = "drop")
write_csv(day_counts, file.path(out_dir, "daily_pH_difference_summary.csv"))
print(day_counts, width = Inf)

# Figure: one row per site, days on the left and distribution on the right ---------

lim   <- 1.05 * max(abs(ph_days$d), logger_accuracy)
sites <- levels(droplevels(ph_days$site))

theme_days <- theme_bw() +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 11))

site_row <- function(i) {
  x    <- filter(ph_days, site == sites[i])
  k    <- filter(day_counts, site == sites[i])
  last <- i == length(sites)

  p_days <- ggplot(x, aes(date, d, fill = higher)) +
    geom_hline(yintercept = c(-1, 1) * logger_accuracy, linetype = "dotted", colour = "grey40") +
    geom_col(width = 0.8, show.legend = TRUE) +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    scale_fill_manual(values = hab_col, limits = c("Bare", "Seagrass"), drop = FALSE,
                      name = "Higher pH in") +
    scale_x_date(date_labels = "%d %b") +
    coord_cartesian(ylim = c(-lim, lim)) +
    labs(title = sprintf("(%s) %s: seagrass higher on %d of %d days", letters[2 * i - 1],
                         sites[i], k$days_seagrass_higher, k$n_days),
         x = if (last) "Date" else NULL, y = "Difference in daily mean pH") +
    theme_days

  p_hist <- ggplot(x, aes(d)) +
    geom_histogram(binwidth = 0.01, boundary = 0, fill = "grey65", colour = "white") +
    geom_vline(xintercept = 0, linewidth = 0.3) +
    geom_vline(xintercept = k$mean_d, linetype = "dashed") +
    coord_cartesian(xlim = c(-lim, lim)) +
    labs(title = sprintf("(%s)", letters[2 * i]),
         x = if (last) "Seagrass minus bare" else NULL, y = "Number of days") +
    theme_days

  list(p_days, p_hist)
}

fig_days <- wrap_plots(unlist(lapply(seq_along(sites), site_row), recursive = FALSE),
                       ncol = 2, widths = c(2, 1), guides = "collect") &
  theme(legend.position = "bottom")

ggsave(file.path(out_dir, "Figure_daily_pH_differences.png"), fig_days,
       width = 9, height = 8, dpi = 600)
ggsave(file.path(out_dir, "Figure_daily_pH_differences.pdf"), fig_days, width = 9, height = 8)

# Check 1: difference by month, by day and by night -------------------------------

day_night <- readRDS(file.path(base, "00_clean/insitu_clean_15min.rds")) %>%
  filter(!is.na(ph)) %>%
  transmute(location = as.character(location), habitat = as.character(habitat),
            date_time, date, ph,
            period = if_else(hour >= 6 & hour < 18, "day", "night")) %>%
  pivot_wider(names_from = habitat, values_from = ph) %>%
  filter(!is.na(bare), !is.na(seagrass)) %>%
  semi_join(ph_days, by = c("location", "date")) %>%
  group_by(location, date, period) %>%
  summarise(d = mean(seagrass - bare), .groups = "drop") %>%
  pivot_wider(names_from = period, values_from = d, names_prefix = "mean_")

by_month <- ph_days %>%
  left_join(day_night, by = c("location", "date")) %>%
  group_by(site, month = format(date, "%Y-%m")) %>%
  summarise(n_days = n(), pH_bare = mean(bare), pH_seagrass = mean(seagrass),
            mean_d = mean(d), min_d = min(d), max_d = max(d),
            d_day = mean(mean_day, na.rm = TRUE), d_night = mean(mean_night, na.rm = TRUE),
            day_minus_night = mean(mean_day - mean_night, na.rm = TRUE), .groups = "drop")
write_csv(by_month, file.path(out_dir, "daily_pH_difference_by_month.csv"))
print(by_month, n = Inf, width = Inf)

# Check 2: site estimates without days close to the sensor faults -------------------
# Gazi: DO sensors drifted from 15 July 2023. Shimoni: the seagrass logger
# failed from 3 April 2023, and the difference changed sign on 31 March.

subsets <- list(
  "Gazi, all days"                = filter(ph_days, location == "gazi"),
  "Gazi, before 15 July 2023"     = filter(ph_days, location == "gazi", date < as.Date("2023-07-15")),
  "Shimoni, all days"             = filter(ph_days, location == "shimoni"),
  "Shimoni, before 31 March 2023" = filter(ph_days, location == "shimoni", date < as.Date("2023-03-31")))

fault_check <- map_dfr(subsets, fit_paired, .id = "days_used") %>% select(-resid)
write_csv(fault_check, file.path(out_dir, "daily_pH_difference_fault_check.csv"))
print(fault_check, width = Inf)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
