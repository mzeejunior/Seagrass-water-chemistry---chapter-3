# 07 Enclosure experiment, Gazi 2022
#
# Six monthly campaigns (April to September 2022). New plots were used in
# each campaign. On each day, one seagrass and one bare (seagrass removed)
# enclosure were closed at the same time (one run each). The campaign is
# the unit of replication. Main analysis: May to September (n = 5; n = 4
# for pH, as August pH failed quality control). April, when the
# enclosures were submerged at high water, is a sensitivity check.
#
# Rates of change in DO and pH: Theil-Sen slopes (Theil 1950; Sen 1968)
# on readings after the first of the run and before the water level rose
# by more than 5 cm above its lowest value so far (inflow of outside
# water). Net O2 change per unit of sediment area = DO rate x mean water
# level in the enclosure, converted to mmol O2 m-2 h-1.
#
# Input : data/Mesocosm.txt
# Output: Output/enclosures/ (Figure 7)

library(tidyverse)
library(lubridate)
library(nlme)
source("R/helpers.R")

out_dir <- "Output/enclosures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ph_plausible  <- c(7.0, 9.0)   # pH outside this range = meter fault
ph_run_maxbad <- 0.10          # run excluded for pH if more than 10% of readings fail
refill_cm     <- 5             # rise in water level that marks inflow

# Import -----------------------------------------------------------------------
# The Depth column is the water level inside the enclosure. Values below 3
# are in metres (early April); larger values are in centimetres.

m <- read.delim("data/Mesocosm.txt", header = TRUE, stringsAsFactors = FALSE) %>%
  mutate(DateTime  = dmy_hms(paste(Date, Time), tz = "Africa/Nairobi"),
         date      = as_date(DateTime),
         campaign  = droplevels(factor(format(date, "%b"), levels = month.abb)),
         treatment = str_to_lower(str_trim(Treatment)),
         depth_m   = if_else(Depth.cm. < 3, Depth.cm., Depth.cm. / 100),
         ph_bad    = !is.na(pH) & (pH < ph_plausible[1] | pH > ph_plausible[2])) %>%
  group_by(date, treatment) %>%
  arrange(DateTime, .by_group = TRUE) %>%
  mutate(elapsed_h = as.numeric(difftime(DateTime, min(DateTime), units = "hours"))) %>%
  ungroup()

stopifnot(!any(is.na(m$DateTime)))

# pH quality control -------------------------------------------------------------

ph_qc <- m %>%
  group_by(campaign, date, treatment) %>%
  summarise(n = n(), n_bad = sum(ph_bad), pct_bad = 100 * n_bad / n,
            ph_min = min(pH, na.rm = TRUE), ph_max = max(pH, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(ph_run_ok = pct_bad <= 100 * ph_run_maxbad)
write_csv(ph_qc, file.path(out_dir, "pH_qc_by_run.csv"))

# A day is used for pH only if both enclosures pass
m <- m %>%
  left_join(ph_qc %>% group_by(date) %>% summarise(ph_day_ok = all(ph_run_ok)),
            by = "date") %>%
  mutate(pH_qc = if_else(ph_day_ok & !ph_bad, pH, NA_real_))

# Readings used for rates ------------------------------------------------------------

m <- m %>%
  group_by(date, treatment) %>%
  arrange(DateTime, .by_group = TRUE) %>%
  mutate(after_refill = cumany(100 * (depth_m - cummin(depth_m)) > refill_cm),
         use_rate = row_number() > 1 & !after_refill) %>%
  ungroup()

ts_slope <- function(y, x) {
  ok <- !is.na(y) & !is.na(x)
  y <- y[ok]; x <- x[ok]
  if (length(y) < 4) return(NA_real_)
  ij <- combn(length(y), 2)
  dx <- x[ij[2, ]] - x[ij[1, ]]
  dy <- y[ij[2, ]] - y[ij[1, ]]
  median(dy[dx != 0] / dx[dx != 0])
}

runs <- m %>%
  group_by(campaign, date, treatment) %>%
  summarise(n_used = sum(use_rate),
            depth_m = mean(depth_m[use_rate], na.rm = TRUE),
            DO_start = first(DO),
            DO_rate = ts_slope(DO[use_rate], elapsed_h[use_rate]),
            pH_rate = ts_slope(pH_qc[use_rate], elapsed_h[use_rate]),
            .groups = "drop") %>%
  # mg/L per h x water level (m) = g O2 m-2 h-1; / 32 x 1000 = mmol O2 m-2 h-1
  mutate(O2_areal = DO_rate * depth_m / 32 * 1000)
write_csv(runs, file.path(out_dir, "run_rates.csv"))

# Seagrass minus bare, by day and by campaign ------------------------------------------

vars <- c("O2_areal", "DO_rate", "pH_rate", "DO_start", "depth_m")

daily_d <- runs %>%
  select(campaign, date, treatment, all_of(vars)) %>%
  pivot_longer(all_of(vars), names_to = "variable", values_to = "value") %>%
  pivot_wider(names_from = treatment, values_from = value) %>%
  filter(!is.na(seagrass), !is.na(bare)) %>%
  mutate(d = seagrass - bare)
write_csv(daily_d, file.path(out_dir, "daily_differences.csv"))

lme_check <- function(df) {
  if (n_distinct(df$campaign) < 3) return(tibble())
  f <- tryCatch(lme(d ~ 1, random = ~ 1 | campaign, data = df), error = function(e) NULL)
  if (is.null(f)) return(tibble())
  ci <- intervals(f, which = "fixed")$fixed
  tibble(lme_est = ci[1, 2], lme_lo = ci[1, 1], lme_hi = ci[1, 3],
         lme_p = summary(f)$tTable[1, "p-value"])
}

analyse <- function(dd, label) {
  cd <- dd %>%
    group_by(variable, campaign) %>%
    summarise(n_days = n(), seagrass = mean(seagrass), bare = mean(bare),
              d = mean(d), .groups = "drop")
  tt <- cd %>%
    group_by(variable) %>%
    summarise(n_campaigns = n(),
              mean_seagrass = mean(seagrass), mean_bare = mean(bare), mean_d = mean(d),
              lo  = if (n() >= 3) t.test(d)$conf.int[1] else NA_real_,
              hi  = if (n() >= 3) t.test(d)$conf.int[2] else NA_real_,
              p_t = if (n() >= 3) t.test(d)$p.value else NA_real_,
              campaigns_seagrass_higher = sum(d > 0), .groups = "drop")
  lm_res <- dd %>% group_by(variable) %>% group_modify(~ lme_check(.x)) %>% ungroup()
  list(campaign = mutate(cd, analysis = label),
       results = left_join(tt, lm_res, by = "variable") %>% mutate(analysis = label))
}

main <- analyse(filter(daily_d, campaign != "Apr"), "May to September")
all_months <- analyse(daily_d, "April to September")

campaign_d <- bind_rows(main$campaign, all_months$campaign)
results <- bind_rows(main$results, all_months$results) %>% relocate(analysis)
write_csv(campaign_d, file.path(out_dir, "campaign_differences.csv"))
write_csv(results, file.path(out_dir, "enclosure_results.csv"))
print(results, n = Inf, width = Inf)

# Figure 7 ----------------------------------------------------------------------------

lab7 <- c(O2_areal = "Net O2 change (mmol m-2 h-1)", pH_rate = "pH change (units h-1)")

p7 <- main$campaign %>%
  filter(variable %in% names(lab7)) %>%
  mutate(panel = factor(lab7[variable], levels = lab7),
         campaign = droplevels(campaign)) %>%
  pivot_longer(c(bare, seagrass), names_to = "treatment", values_to = "value") %>%
  mutate(Treatment = str_to_title(treatment)) %>%
  ggplot(aes(Treatment, value)) +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_line(aes(group = campaign), colour = "grey60") +
  geom_point(aes(colour = Treatment, shape = campaign), size = 2.5) +
  facet_wrap(~ panel, scales = "free_y") +
  scale_colour_manual(values = hab_col, guide = "none") +
  labs(x = NULL, y = NULL, shape = "Campaign") +
  theme_bw()

fig7 <- add_panel_letters(p7)
ggsave(file.path(out_dir, "Figure7_enclosure_rates.png"), fig7, width = 7, height = 3.8, dpi = 600)
ggsave(file.path(out_dir, "Figure7_enclosure_rates.pdf"), fig7, width = 7, height = 3.8)

# Supplementary figures ------------------------------------------------------------------

p_level <- m %>%
  ggplot(aes(elapsed_h, 100 * depth_m, colour = str_to_title(treatment),
             group = interaction(date, treatment))) +
  geom_line() + geom_point(size = 0.7) +
  facet_wrap(~ campaign, nrow = 1) +
  scale_colour_manual(values = hab_col) +
  labs(x = "Time since enclosure closed (h)", y = "Water level in enclosure (cm)",
       colour = NULL) +
  theme_bw() + theme(legend.position = "bottom")
ggsave(file.path(out_dir, "FigureS_enclosure_water_level.png"), add_panel_letters(p_level),
       width = 12, height = 4, dpi = 600)

p_runs <- m %>%
  filter(use_rate) %>%
  select(campaign, date, treatment, elapsed_h, `DO (mg/L)` = DO, pH = pH_qc,
         `Temperature (°C)` = Temperature) %>%
  pivot_longer(c(`DO (mg/L)`, pH, `Temperature (°C)`), names_to = "variable") %>%
  filter(!is.na(value)) %>%
  ggplot(aes(elapsed_h, value, colour = str_to_title(treatment),
             group = interaction(date, treatment))) +
  geom_line(alpha = 0.7) +
  facet_grid(variable ~ campaign, scales = "free_y") +
  scale_colour_manual(values = hab_col) +
  labs(x = "Time since enclosure closed (h)", y = NULL, colour = NULL) +
  theme_bw() + theme(legend.position = "bottom")
ggsave(file.path(out_dir, "FigureS_enclosure_time_series.png"), add_panel_letters(p_runs, data_layer = 1),
       width = 12, height = 7, dpi = 600)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
