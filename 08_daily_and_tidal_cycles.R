# 08 Daily and tidal variation
#
# Harmonic regression on the 15-minute data (gaps allowed, no
# interpolation), fitted by least squares. Daily set: 24, 12 and 8 h
# (S1, S2, S3). Tidal set: O1 (25.82 h), M2 (12.42 h), N2 (12.66 h). A
# natural spline of time (one degree of freedom per 3 days) removes slow
# changes over several days. The share of the remaining (within-day)
# variation explained by each set is the drop in R2 when that set is
# removed from the full model.
#
# S2 has the same 12 h period as the second harmonic of the daily cycle,
# so it is counted in the daily set. K1 (23.93 h) cannot be separated from
# S1 with records shorter than about a year and is not fitted. 15-day
# blocks need at least 70% of readings and omit N2, which needs about
# 28 days to be separated from M2.
#
# Input : <base>/00_clean/
# Output: <base>/08_daily_tidal/ (Figure 5, periodogram)

library(tidyverse)
library(lubridate)
library(splines)
source("R/helpers.R")

if (!exists("base")) base <- "Output/main"
out_dir <- file.path(base, "08_daily_tidal")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

clean <- readRDS(file.path(base, "00_clean/insitu_clean_15min.rds"))

periods_all <- c(S1 = 24, S2 = 12, S3 = 8, O1 = 25.8193, M2 = 12.4206, N2 = 12.6583)
daily_set <- c("S1", "S2", "S3")
tidal_set <- c("O1", "M2", "N2")

long <- clean %>%
  mutate(location = as.character(location), habitat = as.character(habitat),
         t_h = as.numeric(date_time) / 3600) %>%
  select(location, habitat, t_h, ph, do, temperature) %>%
  pivot_longer(c(ph, do, temperature), names_to = "variable", values_to = "value") %>%
  filter(!is.na(value))

# Functions -----------------------------------------------------------------------

harmonics <- function(t, P) {
  X <- do.call(cbind, lapply(names(P), function(k)
    cbind(cos(2 * pi * t / P[[k]]), sin(2 * pi * t / P[[k]]))))
  colnames(X) <- as.vector(t(outer(names(P), c("_c", "_s"), paste0)))
  X
}

r2_of <- function(y, M) {
  res <- .lm.fit(cbind(1, M), y)$residuals
  1 - sum(res^2) / sum((y - mean(y))^2)
}

slow_basis <- function(t) ns(t, df = max(2, round(diff(range(t)) / 24 / 3)))

fit_harmonics <- function(df, P) {
  y  <- df$value
  t  <- df$t_h - min(df$t_h)
  LF <- slow_basis(t)
  X  <- harmonics(t, P)
  comp <- sub("_[cs]$", "", colnames(X))

  r2_slow    <- r2_of(y, LF)
  r2_full    <- r2_of(y, cbind(LF, X))
  r2_nodaily <- r2_of(y, cbind(LF, X[, !comp %in% daily_set, drop = FALSE]))
  r2_notidal <- r2_of(y, cbind(LF, X[, !comp %in% tidal_set, drop = FALSE]))

  b <- tail(.lm.fit(cbind(1, LF, X), y)$coefficients, ncol(X))
  names(b) <- colnames(X)
  amp <- vapply(names(P), function(k)
    sqrt(b[[paste0(k, "_c")]]^2 + b[[paste0(k, "_s")]]^2), numeric(1))
  names(amp) <- paste0("amp_", names(P))

  within_day <- 1 - r2_slow
  bind_cols(
    tibble(n = length(y), days = round(diff(range(t)) / 24, 1),
           daily_share = (r2_full - r2_nodaily) / within_day,
           tidal_share = (r2_full - r2_notidal) / within_day,
           Unexplained_share = (1 - r2_full) / within_day),
    as_tibble(as.list(amp)))
}

# Full records ------------------------------------------------------------------------

full <- long %>%
  group_by(location, habitat, variable) %>%
  group_modify(~ fit_harmonics(.x, periods_all)) %>%
  ungroup() %>%
  arrange(variable, location, habitat)
write_csv(full, file.path(out_dir, "harmonic_full_record.csv"))
print(full %>% select(location, habitat, variable, days, daily_share, tidal_share,
                      Unexplained_share, amp_S1, amp_M2), n = Inf, width = Inf)

# 15-day blocks -------------------------------------------------------------------------

blocks <- long %>%
  group_by(location) %>%
  mutate(block = floor((t_h - min(t_h)) / (15 * 24))) %>%
  group_by(location, habitat, variable, block) %>%
  filter(n() >= 0.7 * 15 * 96) %>%
  group_modify(~ fit_harmonics(.x, periods_all[c("S1", "S2", "S3", "O1", "M2")])) %>%
  ungroup()
write_csv(blocks, file.path(out_dir, "harmonic_15day_blocks.csv"))

block_summary <- blocks %>%
  group_by(location, habitat, variable) %>%
  summarise(n_blocks = n(),
            daily_share_median = median(daily_share),
            daily_share_min = min(daily_share), daily_share_max = max(daily_share),
            tidal_share_median = median(tidal_share),
            tidal_share_min = min(tidal_share), tidal_share_max = max(tidal_share),
            .groups = "drop") %>%
  arrange(variable, location, habitat)
write_csv(block_summary, file.path(out_dir, "harmonic_block_summary.csv"))
print(block_summary, n = Inf, width = Inf)

# Figure 5: daily, tidal and Unexplained shares ---------------------------------------------

share_lab <- c(ph = "pH", do = "DO", temperature = "Temperature")

p5 <- full %>%
  transmute(site = site_factor(location), Habitat = str_to_title(habitat),
            variable = factor(share_lab[variable], levels = share_lab),
            Diel = daily_share, Tidal = tidal_share,
            Unexplained = 1 - daily_share - tidal_share) %>%
  pivot_longer(c(Diel, Tidal, Unexplained), names_to = "component", values_to = "share") %>%
  mutate(component = factor(component, levels = c("Unexplained", "Tidal", "Diel"))) %>%
  ggplot(aes(Habitat, share, fill = component)) +
  geom_col(width = 0.7) +
  facet_grid(variable ~ site) +
  scale_fill_manual(values = c(Diel = "#E69F00", Tidal = "#0072B2", Unexplained = "grey80"),
                    breaks = c("Diel", "Tidal", "Unexplained")) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(x = NULL, y = "Share of within-day variation", fill = NULL) +
  theme_bw() + theme(legend.position = "top")

fig5 <- add_panel_letters(p5)
ggsave(file.path(out_dir, "Figure5_daily_tidal_shares.png"), fig5, width = 7, height = 6.5, dpi = 600)
ggsave(file.path(out_dir, "Figure5_daily_tidal_shares.pdf"), fig5, width = 7, height = 6.5)

# Supplementary figure: periodogram, 6 to 30 h ----------------------------------------------
# Share of variance explained by a single sinusoid at each period, after
# removing slow changes.

period_grid <- exp(seq(log(6), log(30), length.out = 1500))

periodogram <- function(df) {
  t <- df$t_h - min(df$t_h)
  y <- .lm.fit(cbind(1, slow_basis(t)), df$value)$residuals
  tibble(period_h = period_grid,
         power = vapply(period_grid, function(P)
           r2_of(y, cbind(cos(2 * pi * t / P), sin(2 * pi * t / P))), numeric(1)))
}

spec <- long %>%
  group_by(location, habitat, variable) %>%
  group_modify(~ periodogram(.x)) %>%
  ungroup()
write_csv(spec, file.path(out_dir, "periodogram.csv"))

p_spec <- spec %>%
  mutate(site = site_factor(location), Habitat = str_to_title(habitat),
         variable = factor(var_lab[variable], levels = var_lab)) %>%
  ggplot(aes(period_h, power, colour = Habitat)) +
  geom_vline(xintercept = c(12, 24), linetype = "dashed", colour = "grey60") +
  geom_vline(xintercept = 12.42, linetype = "dotted", colour = "grey30") +
  geom_line(linewidth = 0.4) +
  facet_grid(variable ~ site, scales = "free_y") +
  scale_colour_manual(values = hab_col) +
  scale_x_continuous(breaks = c(6, 8, 12, 24, 30)) +
  labs(x = "Period (h)", y = "Share of variance explained by one sinusoid", colour = NULL) +
  theme_bw() + theme(legend.position = "top")
ggsave(file.path(out_dir, "FigureS_periodogram.png"), add_panel_letters(p_spec, data_layer = 3),
       width = 9, height = 7, dpi = 600)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
