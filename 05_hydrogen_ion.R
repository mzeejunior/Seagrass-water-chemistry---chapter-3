# 05 Hydrogen ion concentration
#
# pH is logarithmic, so the same pH change means a larger change in
# hydrogen ion concentration at lower pH (Fassbender et al. 2021).
# [aH+] = 10^(9 - pH) ; on the NBS scale this estimates hydrogen
# ion activity. Absolute changes in [H+] are used to compare sites. The
# ratio of the daily maximum to the daily minimum [H+] (= 10^daily pH range)
# is used to compare habitats, because a constant offset between two pH
# sensors changes both values by the same factor.
#
# Daily metrics (complete pH days only)
#   H_mean        mean [aH+] 
#   H_range       daily maximum minus minimum 
#   H_fold        daily maximum divided by minimum
#   H_day_fall    morning maximum (00:00 to 10:59) minus afternoon
#                 minimum (11:00 to 20:59) of the same day
#   H_night_rise  afternoon minimum of day d to morning maximum of day d + 1
#
# Input : <base>/00_clean/
# Output: <base>/05_hydrogen/

library(tidyverse)
library(lubridate)
library(nlme)
source("R/helpers.R")

if (!exists("base")) base <- "Output/main"
out_dir <- file.path(base, "05_hydrogen")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

clean <- readRDS(file.path(base, "00_clean/insitu_clean_15min.rds"))
coverage <- read_csv(file.path(base, "00_clean/daily_coverage.csv"), show_col_types = FALSE) %>%
  mutate(location = as.character(location), habitat = as.character(habitat))

# Daily [H+] metrics ------------------------------------------------------------

h <- clean %>%
  filter(!is.na(ph)) %>%
  mutate(location = as.character(location), habitat = as.character(habitat),
         H = 10^(9 - ph)) %>%
  semi_join(coverage %>% filter(complete_ph), by = c("location", "habitat", "date"))

daily_h <- h %>%
  group_by(location, habitat, date) %>%
  summarise(H_mean = mean(H), H_max = max(H), H_min = min(H),
            H_morning_max = if (any(hour <= 10)) max(H[hour <= 10]) else NA_real_,
            H_afternoon_min = if (any(hour >= 11 & hour <= 20))
              min(H[hour >= 11 & hour <= 20]) else NA_real_,
            .groups = "drop") %>%
  mutate(H_range = H_max - H_min,
         H_fold = H_max / H_min,
         H_day_fall = H_morning_max - H_afternoon_min)

night <- daily_h %>%
  select(location, habitat, date, H_afternoon_min) %>%
  left_join(daily_h %>% transmute(location, habitat, date = date - 1,
                                  H_morning_next = H_morning_max),
            by = c("location", "habitat", "date")) %>%
  transmute(location, habitat, date, H_night_rise = H_morning_next - H_afternoon_min)

daily_h <- left_join(daily_h, night, by = c("location", "habitat", "date"))
write_csv(daily_h, file.path(out_dir, "daily_H_metrics.csv"))

# Site and habitat summary ---------------------------------------------------------

metrics <- c("H_mean", "H_range", "H_fold", "H_day_fall", "H_night_rise")

summary_h <- daily_h %>%
  pivot_longer(all_of(metrics), names_to = "metric", values_to = "value") %>%
  filter(is.finite(value)) %>%
  group_by(location, habitat, metric) %>%
  summarise(n_days = n(), mean = mean(value), sd = sd(value),
            median = median(value), .groups = "drop")
write_csv(summary_h, file.path(out_dir, "H_summary.csv"))
print(summary_h %>% arrange(metric, location, habitat), n = Inf, width = Inf)

# Paired habitat comparison --------------------------------------------------------

paired_h <- daily_h %>%
  select(location, habitat, date, all_of(metrics)) %>%
  pivot_longer(all_of(metrics), names_to = "metric", values_to = "value") %>%
  pivot_wider(names_from = habitat, values_from = value) %>%
  filter(is.finite(seagrass), is.finite(bare)) %>%
  group_by(location, metric) %>%
  mutate(d = seagrass - bare, day = as.integer(date - min(date)) + 1L) %>%
  ungroup()

paired_fit <- paired_h %>%
  group_by(metric, location) %>%
  group_modify(~ fit_paired(.x)) %>%
  ungroup()

write_csv(select(paired_fit, -resid), file.path(out_dir, "H_paired_results.csv"))
print(select(paired_fit, -resid) %>% filter(metric == "H_fold"), width = Inf)

p_qq <- paired_fit %>%
  filter(metric == "H_fold") %>%
  select(location, resid) %>%
  unnest(resid) %>%
  ggplot(aes(sample = resid)) +
  stat_qq(size = 0.8) + stat_qq_line(colour = "grey40") +
  facet_wrap(~ site_factor(location), nrow = 1) +
  labs(x = "Theoretical quantiles", y = "Normalised residuals") +
  theme_bw()
ggsave(file.path(out_dir, "fig_H_ratio_residual_qq.png"), p_qq, width = 8, height = 3, dpi = 300)

# Supplementary figure: daily change in [H+] -----------------------------------------

p_h <- daily_h %>%
  select(location, habitat, date,
         `Diel range of aH+ (x 10^9)` = H_range,
         `Daytime fall in aH+ (x 10^9)` = H_day_fall,
         `Overnight rise in aH+ (x 10^9)` = H_night_rise) %>%
  pivot_longer(-c(location, habitat, date)) %>%
  filter(is.finite(value)) %>%
  mutate(site = site_factor(location), Habitat = str_to_title(habitat)) %>%
  ggplot(aes(site, value, fill = Habitat)) +
  geom_boxplot(outlier.size = 0.6, alpha = 0.7, width = 0.7,
               position = position_dodge(0.8)) +
  facet_wrap(~ name, scales = "free_y") +
  scale_fill_manual(values = hab_col) +
  labs(x = NULL, y = NULL, fill = NULL) +
  theme_bw() + theme(legend.position = "top")
ggsave(file.path(out_dir, "FigureS_H_daily_change.png"), add_panel_letters(p_h),
       width = 10, height = 4, dpi = 600)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
