# Shared settings and functions, sourced by the analysis scripts.

site_levels <- c("gazi", "shimoni", "lamu")
site_names  <- c("Gazi", "Shimoni", "Lamu")
hab_col     <- c(Bare = "#D55E00", Seagrass = "#009E73")
var_lab     <- c(ph = "pH", do = "DO (mg/L)", temperature = "Temperature (°C)")

site_factor <- function(x) factor(tools::toTitleCase(as.character(x)), levels = site_names)

# Mean paired difference (seagrass minus bare) with a GLS model and AR(1)
# errors between consecutive days, plus residual checks.
# df needs columns: d (daily difference), day (integer day index),
# and optionally seagrass and bare (daily values).
fit_paired <- function(df) {
  df  <- df[order(df$day), ]
  n   <- nrow(df)
  obs <- mean(df$d)
  res <- list(est = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_,
              phi = NA_real_, acf1 = NA_real_, sw = NA_real_, r = numeric(0))
  if (n >= 5 && sd(df$d) > 0) {
    res <- tryCatch({
      g  <- nlme::gls(d ~ 1, correlation = nlme::corAR1(form = ~ day), data = df)
      ci <- nlme::intervals(g, which = "coef")$coef
      r  <- as.numeric(residuals(g, type = "normalized"))
      list(est = ci[1, 2], lo = ci[1, 1], hi = ci[1, 3],
           p    = summary(g)$tTable[1, "p-value"],
           phi  = unname(coef(g$modelStruct$corStruct, unconstrained = FALSE)),
           acf1 = acf(r, lag.max = 1, plot = FALSE)$acf[2],
           sw   = tryCatch(shapiro.test(r)$p.value, error = function(e) NA_real_),
           r    = r)
    }, error = function(e) res)
  }
  tibble::tibble(
    n_days = n,
    mean_seagrass = if ("seagrass" %in% names(df)) mean(df$seagrass) else NA_real_,
    mean_bare     = if ("bare" %in% names(df)) mean(df$bare) else NA_real_,
    obs_mean = obs,
    est = res$est, lo = res$lo, hi = res$hi, p = res$p, phi = res$phi,
    resid_lag1_acf = res$acf1, resid_shapiro_p = res$sw,
    # GLS estimate differs from the observed mean by more than the mean itself
    gls_unstable = !is.na(res$est) & abs(res$est - obs) > abs(obs),
    n_pos = sum(df$d > 0), n_neg = sum(df$d < 0), n_tie = sum(df$d == 0),
    resid = list(res$r))
}

# Slope of d_ph on d_do with a moving-block bootstrap CI.
# Blocks of L consecutive windows, B resamples.
block_boot_slope <- function(df, L = 7, B = 2000) {
  df <- df[order(df$window_date), ]
  n  <- nrow(df)
  if (n < 2 * L) return(tibble::tibble(n = n))
  est <- coef(lm(d_ph ~ d_do, data = df))[2]
  nb  <- ceiling(n / L)
  bs  <- replicate(B, {
    starts <- sample.int(n - L + 1, nb, replace = TRUE)
    idx <- unlist(lapply(starts, function(s) s:(s + L - 1)))[1:n]
    coef(lm(d_ph ~ d_do, data = df[idx, ]))[2]
  })
  tibble::tibble(n = n, slope = unname(est),
                 lo = unname(quantile(bs, 0.025, na.rm = TRUE)),
                 hi = unname(quantile(bs, 0.975, na.rm = TRUE)),
                 r = cor(df$d_ph, df$d_do))
}

# Moving-block bootstrap CI for a mean.
block_boot_mean <- function(d, L = 7, B = 2000) {
  n <- length(d)
  if (n < 2 * L) return(c(NA_real_, NA_real_))
  nb <- ceiling(n / L)
  m  <- replicate(B, {
    starts <- sample.int(n - L + 1, nb, replace = TRUE)
    mean(unlist(lapply(starts, function(s) d[s:(s + L - 1)]))[1:n])
  })
  unname(quantile(m, c(0.025, 0.975)))
}

# Adds panel letters, (a), (b), ..., to the top-left corner of each panel
# of a faceted ggplot, in reading order. Returns a gtable; save it with
# ggsave() or draw it with grid::grid.draw().
# data_layer: index of a layer; panels with no data in that layer get no
# letter (for example, a missing sensor).
add_panel_letters <- function(p, data_layer = NULL, fmt = "(%s)", size = 10) {
  b   <- ggplot2::ggplot_build(p)
  lay <- b$layout$layout
  lay <- lay[order(lay$ROW, lay$COL), ]
  keep <- rep(TRUE, nrow(lay))
  if (!is.null(data_layer)) {
    has  <- unique(as.integer(b$data[[data_layer]]$PANEL))
    keep <- as.integer(lay$PANEL) %in% has
  }
  g  <- ggplot2::ggplot_gtable(b)
  pn <- g$layout[grepl("^panel", g$layout$name), ]
  pn <- pn[order(pn$t, pn$l), ]
  if (nrow(pn) != nrow(lay)) {
    warning("Panel count mismatch; letters not added")
    return(g)
  }
  k <- 0
  for (i in seq_len(nrow(pn))) {
    if (!keep[i]) next
    k <- k + 1
    g <- gtable::gtable_add_grob(
      g,
      grid::textGrob(sprintf(fmt, letters[k]),
                     x = grid::unit(1.5, "mm"),
                     y = grid::unit(1, "npc") - grid::unit(1.5, "mm"),
                     hjust = 0, vjust = 1,
                     gp = grid::gpar(fontsize = size, fontface = "bold")),
      t = pn$t[i], l = pn$l[i], z = Inf, clip = "off",
      name = paste0("panel-letter-", k))
  }
  g
}
