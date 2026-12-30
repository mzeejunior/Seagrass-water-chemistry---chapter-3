# 01 Monitoring periods, summary statistics (Table 1) and daily values
#
# Each variable uses its own available readings. Daily values are
# calculated on complete days only (at least 80% of the 96 readings).
#
# Input : <base>/00_clean/
# Output: <base>/01_summary/

library(tidyverse)
library(lubridate)

if (!exists("base")) base <- "Output/main"
out_dir <- file.path(base, "01_summary")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

clean <- readRDS(file.path(base, "00_clean/insitu_clean_15min.rds"))
coverage <- read_csv(file.path(base, "00_clean/daily_coverage.csv"), show_col_types = FALSE) %>%
  mutate(location = factor(location, levels = levels(clean$location)),
         habitat  = factor(habitat,  levels = levels(clean$habitat)))

# Monitoring periods ----------------------------------------------------------

periods <- clean %>%
  group_by(location, habitat) %>%
  summarise(start = min(date_time), end = max(date_time),
            days = round(as.numeric(difftime(end, start, units = "days")), 1),
            n_readings = n(), .groups = "drop") %>%
  left_join(coverage %>%
              group_by(location, habitat) %>%
              summarise(complete_days_ph = sum(complete_ph),
                        complete_days_do = sum(complete_do), .groups = "drop"),
            by = c("location", "habitat"))
write_csv(periods, file.path(out_dir, "monitoring_periods.csv"))
print(periods, width = Inf)

# Table 1: mean and SD by site, tidal phase and habitat ------------------------

long <- clean %>%
  select(location, habitat, tide, date, ph, do, temperature) %>%
  pivot_longer(c(ph, do, temperature), names_to = "variable", values_to = "value") %>%
  filter(!is.na(value))

table1_long <- long %>%
  group_by(location, tide, habitat, variable) %>%
  summarise(n = n(), mean = mean(value), sd = sd(value),
            min = min(value), max = max(value), .groups = "drop")
write_csv(table1_long, file.path(out_dir, "table1_long.csv"))

table1 <- table1_long %>%
  mutate(value = sprintf("%.2f ± %.2f", mean, sd)) %>%
  select(location, tide, habitat, variable, n, value) %>%
  pivot_wider(names_from = variable, values_from = c(n, value)) %>%
  select(location, tide, habitat,
         `n (pH)` = n_ph, `pH (NBS)` = value_ph,
         `n (DO)` = n_do, `DO (mg/L)` = value_do,
         `n (Temp)` = n_temperature, `Temp (°C)` = value_temperature) %>%
  arrange(location, tide, habitat)
write_csv(table1, file.path(out_dir, "table1.csv"))
print(table1, width = Inf)

# Daily values on complete days -------------------------------------------------

complete_long <- coverage %>%
  select(location, habitat, date,
         ph = complete_ph, do = complete_do, temperature = complete_temp) %>%
  pivot_longer(c(ph, do, temperature), names_to = "variable", values_to = "complete")

daily <- long %>%
  group_by(location, habitat, date, variable) %>%
  summarise(mean = mean(value), min = min(value), max = max(value),
            n = n(), .groups = "drop") %>%
  mutate(range = max - min) %>%
  left_join(complete_long, by = c("location", "habitat", "date", "variable")) %>%
  filter(complete) %>%
  select(-complete)

saveRDS(daily, file.path(out_dir, "daily_values.rds"))
write_csv(daily, file.path(out_dir, "daily_values.csv"))

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
