# 02 Paired seagrass and bare comparisons on daily values
#
# Each day at a site gives one paired difference, d = seagrass - bare, in
# the daily mean, minimum, maximum and range of each variable. Only days
# complete in both habitats are used. Mean differences and 95% confidence
# intervals come from GLS models with AR(1) errors between days. DO is
# compared at Gazi and Shimoni only (no bare DO at Lamu).
#
# Input : <base>/01_summary/daily_values.rds
# Output: <base>/02_paired/ (Table S2, Figure 3)

library(tidyverse)
library(nlme)
source("R/helpers.R")

if (!exists("base")) base <- "Output/main"
out_dir <- file.path(base, "02_paired")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

daily <- readRDS(file.path(base, "01_summary/daily_values.rds"))

# Paired daily differences -----------------------------------------------------

paired <- daily %>%
  select(location, habitat, date, variable, mean, min, max, range) %>%
  pivot_longer(c(mean, min, max, range), names_to = "metric", values_to = "value") %>%
  pivot_wider(names_from = habitat, values_from = value) %>%
  filter(!is.na(bare), !is.na(seagrass)) %>%
  group_by(variable, metric, location) %>%
  mutate(d = seagrass - bare, day = as.integer(date - min(date)) + 1L) %>%
  ungroup() %>%
  arrange(variable, metric, location, date)
write_csv(paired, file.path(out_dir, "paired_daily_differences.csv"))

# Site estimates --------------------------------------------------------------

site_fit <- paired %>%
  group_by(variable, metric, location) %>%
  group_modify(~ fit_paired(.x)) %>%
  ungroup()

site_results <- select(site_fit, -resid)
write_csv(site_results, file.path(out_dir, "site_paired_results.csv"))
print(site_results, n = Inf, width = Inf)

# Q-Q plots of normalised residuals (daily mean and range)
p_qq <- site_fit %>%
  filter(metric %in% c("mean", "range")) %>%
  select(variable, metric, location, resid) %>%
  unnest(resid) %>%
  ggplot(aes(sample = resid)) +
  stat_qq(size = 0.6) + stat_qq_line(colour = "grey50") +
  facet_grid(paste(variable, metric) ~ site_factor(location), scales = "free") +
  labs(x = "Theoretical quantiles", y = "Normalised residuals") +
  theme_bw()
ggsave(file.path(out_dir, "fig_residual_qq.png"), p_qq, width = 8, height = 9, dpi = 300)

# Pooled estimate across sites (AR(1) within each site) -----------------------

fit_pooled <- function(df) {
  g <- tryCatch(gls(d ~ 1, correlation = corAR1(form = ~ day | location), data = df),
                error = function(e) NULL)
  if (is.null(g)) return(tibble())
  ci <- intervals(g, which = "coef")$coef
  tibble(n_days = nrow(df), est = ci[1, 2], lo = ci[1, 1], hi = ci[1, 3],
         p = summary(g)$tTable[1, "p-value"])
}

pooled_results <- paired %>%
  group_by(variable, metric) %>%
  group_modify(~ fit_pooled(.x)) %>%
  ungroup()
write_csv(pooled_results, file.path(out_dir, "pooled_paired_results.csv"))
print(pooled_results, width = Inf)

# Table S2 ----------------------------------------------------------------------
# "a" marks an unstable GLS estimate; its observed mean difference (obs_mean)
# goes in the table footnote.

fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "< 0.001", sprintf("%.2f", p)))
fmt_n <- function(x, k) formatC(x, format = "f", digits = k)

table_s2 <- site_results %>%
  mutate(k = if_else(variable == "ph", 3, 2),
         Variable = factor(c(ph = "pH", do = "DO", temperature = "Temp")[variable],
                           levels = c("pH", "DO", "Temp")),
         Metric = factor(c(mean = "Daily mean", min = "Daily min", max = "Daily max",
                           range = "Daily range")[metric],
                         levels = c("Daily mean", "Daily min", "Daily max", "Daily range")),
         Site = site_factor(location)) %>%
  rowwise() %>%
  mutate(Seagrass = fmt_n(mean_seagrass, k),
         Bare = fmt_n(mean_bare, k),
         `Difference [95% CI]` = paste0(fmt_n(est, k), " (", fmt_n(lo, k), ", ",
                                        fmt_n(hi, k), ")", if (gls_unstable) " a" else ""),
         `p (GLS AR1)` = fmt_p(p),
         `Days seagrass higher (%)` = sprintf("%d of %d (%.0f%%)", n_pos, n_pos + n_neg,
                                              100 * n_pos / (n_pos + n_neg))) %>%
  ungroup() %>%
  arrange(Variable, Metric, Site) %>%
  select(Variable, Metric, Site, `Days (n)` = n_days, Seagrass, Bare,
         `Difference [95% CI]`, `p (GLS AR1)`, `Days seagrass higher (%)`)
write_csv(table_s2, file.path(out_dir, "table_S2.csv"))
print(table_s2, n = Inf, width = Inf)

# Figure 3: site estimates with 95% CI -------------------------------------------

met_lab <- c(mean = "Daily mean", min = "Daily minimum", max = "Daily maximum",
             range = "Diel range")

p_forest <- site_results %>%
  mutate(variable = factor(var_lab[variable], levels = var_lab),
         metric = factor(met_lab[metric], levels = met_lab),
         site = factor(site_factor(location), levels = rev(site_names))) %>%
  ggplot(aes(x = est, y = site)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.2, orientation = "y") +
  geom_point(size = 2) +
  facet_grid(metric ~ variable, scales = "free_x") +
  labs(x = "Seagrass minus bare (mean daily difference, 95% CI)", y = NULL) +
  theme_bw()

fig3 <- add_panel_letters(p_forest)
ggsave(file.path(out_dir, "Figure3_paired_differences.png"), fig3, width = 9, height = 8, dpi = 600)
ggsave(file.path(out_dir, "Figure3_paired_differences.pdf"), fig3, width = 9, height = 8)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
