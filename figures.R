# Posterior contrasts and exposure–response figures.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) stop("Usage: Rscript figures.R [results-directory [figure]]")
out <- if (length(args)) args[1] else "results"
figure <- if (length(args) == 2L) match.arg(args[2], c("3","S6","S7","S8","S9")) else "all"

# Write the figure as a PDF at its publication dimensions in inches.
save_figure <- function(fig, number, width, height) {
  ggplot2::ggsave(file.path(out, paste0("figure-", number, ".pdf")), fig, width = width,
                  height = height, device = grDevices::cairo_pdf)
}

# Load the draw-level results saved by fit.R for the requested model.
read_draws <- function(name) readRDS(file.path(out, paste0(name, "-draws.rds")))

# Apply the common grid, type sizes, and panel styling used across the statistical figures.
theme_pub <- function(base_size = 10) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(linewidth = 0.3, color = "grey90"),
      strip.background = ggplot2::element_rect(fill = "grey95", color = NA),
      plot.title       = ggplot2::element_text(size = base_size + 1, face = "bold"),
      axis.title       = ggplot2::element_text(size = base_size - 1),
      legend.position  = "none")
}

# Center the hypothesis number above its panel.
hyp_title <- function(h) list(
  ggplot2::labs(title = sprintf("Hypothesis %d", h)),
  ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, size = 10, face = "plain",
                                                    margin = ggplot2::margin(b = 4))))

# Layer the simultaneous bands from widest to narrowest so that the inner bands appear
# darker.
nested_simul_ribbons <- function() {
  alph <- c("0.95" = 0.10, "0.75" = 0.12, "0.5" = 0.14, "0.25" = 0.15, "0.05" = 0.15)
  lapply(names(alph), function(l)
    ggplot2::geom_ribbon(data = function(d) d[abs(d$level - as.numeric(l)) < 1e-9, , drop = FALSE],
                         ggplot2::aes(ymin = lo, ymax = hi), fill = "grey20",
                         alpha = alph[[l]]))
}

PROJ_RED <- "#C44E52"

# Hide the upper panel's x-axis when two stacked panels share an exposure scale.
drop_x_axis <- function(p) p + ggplot2::theme(axis.title.x = ggplot2::element_blank(),
                                              axis.text.x = ggplot2::element_blank(),
                                              axis.ticks.x = ggplot2::element_blank())

PDIR_DIGITS <- 2L

# Print the posterior probability of an increase to two decimal places.
fmt_pdir <- function(p) formatC(p, format = "f", digits = PDIR_DIGITS)
HPDI_DIGITS <- 2L

# Format the HPDI endpoints in brackets on the difference or ratio scale.
fmt_hpdi <- function(lo, hi, scale = "difference", digits = HPDI_DIGITS) {
  # Suppress negative zero after rounding and add a plus sign to positive endpoints when a
  # difference interval crosses zero.
  f <- function(v) {
    s <- formatC(v, format = "f", digits = digits)
    if (as.numeric(s) == 0) return(formatC(0, format = "f", digits = digits))
    if (!identical(scale, "ratio") && round(lo, digits) < 0 && v > 0) paste0("+", s) else s
  }
  sprintf("[%s, %s]", f(lo), f(hi))
}
EDGE <- c(h1 = "Industrialization → knee OA", h2 = "Industrialization → adiposity",
          h3 = "Adiposity → knee OA", h4 = "Adiposity → leptin", h5 = "Leptin → knee OA")
UNIT <- c(h1 = "Change in probability per 10 index units",
          h2 = "Change in fat mass (kg) per 10 index units",
          h3 = "Change in probability per 5 kg fat mass",
          h4 = "Multiplicative change in leptin per 5 kg fat mass",
          h5 = "Change in probability per doubling of leptin")

# Build Figure 3 from the posterior contrast draws for the five primary and three
# symptomatic OA models.
summary_figure <- function() {
  DECISION_PDIR <- 0.95
  MEETS     <- sprintf("Meets P ≥ %.2f threshold", DECISION_PDIR)
  NOT_MEETS <- sprintf("Does not meet P ≥ %.2f threshold", DECISION_PDIR)
  MARK <- stats::setNames(c(PROJ_RED, "grey35"), c(MEETS, NOT_MEETS))
  models <- c("H1", "H1-symptomatic", "H2", "H3", "H3-symptomatic", "H4", "H5", "H5-symptomatic")
  # Compute the directional probability and 95% HPDI using all draws, then trim extreme
  # tails for the density and inner interval.
  rows <- lapply(models, function(model) {
    h <- tolower(sub("-.*", "", model))
    outcome <- if (endsWith(model, "-symptomatic")) "Symptomatic" else "Radiographic"
    effects <- read_draws(model)
    d <- effects$reported
    p <- mean(effects$contrast > 0)
    displayed_p <- floor(100 * p + 0.5 + 1e-9) / 100
    interval <- ggdist::hdci(d, .width = 0.95)
    limits <- quantile(d, c(0.001, 0.999))
    d <- d[d >= limits[1] & d <= limits[2]]
    middle <- ggdist::hdci(d, .width = 0.50)
    list(draws = data.frame(h = h, outcome = outcome, value = d),
         summ = data.frame(h = h, outcome = outcome, lo = round(interval[1], 4),
                           hi = round(interval[2], 4), lo50 = middle[1], hi50 = middle[2],
                           null = as.integer(h == "h4"), p = round(p, 4),
                           mark = if (displayed_p >= DECISION_PDIR) MEETS else NOT_MEETS))
  })
  dr <- do.call(rbind, lapply(rows, `[[`, "draws")); sm <- do.call(rbind, lapply(rows, `[[`, "summ"))
  sm$txt <- sprintf("95%% HPDI %s   P(increase) = %s",
                    mapply(function(lo, hi, null) fmt_hpdi(lo, hi, if (null == 1) "ratio" else "difference"),
                           sm$lo, sm$hi, sm$null),
                    fmt_pdir(sm$p))

  ROW_H <- 0.85; TOP <- 1.4
  # Scale each density to the same height above its outcome row.
  dens <- function(z, base) {
    k <- stats::density(z$value, adjust = 1.1, n = 512)
    data.frame(x = k$x, y = base + ROW_H * k$y / max(k$y), base = base)
  }
  # Build the panel title from the hypothesis number and exposure–outcome pair.
  lab <- function(h) sprintf("Hypothesis %d: %s", as.integer(sub("^h", "", h)), EDGE[h])

  # Draw the posterior densities and interval bars for one hypothesis, with separate rows
  # for the two OA outcomes where applicable.
  panel_plot <- function(h, legend = FALSE) {
    z <- sm[sm$h == h, ]; two <- nrow(z) == 2
    z$base <- if (two) ifelse(z$outcome == "Radiographic", TOP, 0) else 0
    dd <- do.call(rbind, lapply(seq_len(nrow(z)), function(i)
      cbind(dens(dr[dr$h == h & dr$outcome == z$outcome[i], ], z$base[i]), outcome = z$outcome[i])))
    z$panel <- lab(h); dd$panel <- lab(h)
    ggplot2::ggplot() +
      ggplot2::geom_ribbon(data = dd, ggplot2::aes(x = x, ymin = base, ymax = y, group = outcome),
                           fill = "grey20", colour = NA, alpha = 0.16) +
      ggplot2::geom_vline(data = z[1, ], ggplot2::aes(xintercept = null), colour = "grey35",
                          linewidth = 0.35, linetype = "dashed") +
      ggplot2::geom_segment(data = z, ggplot2::aes(x = lo, xend = hi, y = base, yend = base, colour = mark),
                            linewidth = 1.1, lineend = "round", show.legend = TRUE) +
      ggplot2::geom_segment(data = z, ggplot2::aes(x = lo50, xend = hi50, y = base, yend = base, colour = mark),
                            linewidth = 2.6, lineend = "round", show.legend = TRUE) +
      ggplot2::geom_text(data = z, ggplot2::aes(x = Inf, y = base + ROW_H + 0.1, label = txt), hjust = 1.03,
                         vjust = 0, size = 2.5) +
      { if (two)
          ggplot2::geom_text(data = z, ggplot2::aes(x = -Inf, y = base + 0.12, label = outcome), hjust = -0.08,
                             vjust = 0, size = 2.6, colour = "grey30") } +
      ggplot2::scale_colour_manual(values = MARK, breaks = names(MARK), limits = names(MARK), name = NULL,
                                   guide = ggplot2::guide_legend(override.aes = list(
                                     colour = unname(MARK), linewidth = c(2.6, 2.6)))) +
      ggplot2::facet_wrap(~ panel, ncol = 1, strip.position = "top") +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(if (two) 0.14 else 0.05, 0.05))) +
      ggplot2::scale_y_continuous(breaks = NULL, limits = c(-0.12, (if (two) TOP else 0) + ROW_H + 0.4),
                                  expand = c(0, 0)) +
      ggplot2::labs(x = UNIT[[h]], y = NULL) +
      theme_pub() +
      ggplot2::theme(strip.background = ggplot2::element_rect(fill = "grey92", colour = NA),
                     strip.text = ggplot2::element_text(hjust = 0, size = 8.5, colour = "grey10",
                                                        margin = ggplot2::margin(3, 5, 3, 5)),
                     plot.margin = ggplot2::margin(t = 8, r = 5.5, b = 2, l = 5.5),
                     axis.ticks.y = ggplot2::element_blank(),
                     axis.title.x = ggplot2::element_text(size = 8, margin = ggplot2::margin(t = 2)),
                     panel.grid.major.y = ggplot2::element_blank(),
                     legend.position = if (legend) "bottom" else "none",
                     legend.justification = "right", legend.margin = ggplot2::margin(0, 0, 0, 0),
                     legend.text = ggplot2::element_text(size = 8))
  }
  hs <- names(EDGE)
  fig <- patchwork::wrap_plots(lapply(seq_along(hs), function(i) panel_plot(hs[i], legend = i == length(hs))),
                               ncol = 1, heights = c(2.65, 1.25, 2.65, 1.25, 2.65))
  save_figure(fig, "3", 4.0, 7.5)
}
if (figure %in% c("3", "all")) summary_figure()

# Find a pointwise interval level wide enough to enclose the requested fraction of complete
# posterior curves.
.simul_hpd_level <- function(Y, Ys, level, tol = 1e-4) {
  n  <- nrow(Y)
  ng <- ncol(Y)
  # Count a draw as inside the band only if it stays inside at every exposure value.
  frac_inside <- function(q) {
    b <- .hpd_bounds(Ys, q)
    inside <- Y >= rep(b[1, ], each = n) & Y <= rep(b[2, ], each = n)
    mean(rowSums(inside) == ng)
  }
  lo <- level
  hi <- 1
  if (frac_inside(lo) >= level) return(lo)
  while (hi - lo > tol) {
    mid <- (lo + hi) / 2
    if (frac_inside(mid) >= level) hi <- mid else lo <- mid
  }
  hi
}

# At each grid point, find the narrowest interval spanning the requested proportion of
# sorted draws.
.hpd_bounds <- function(Ys, q) {
  n <- nrow(Ys)
  m <- min(n, floor(n * q) + 1L)
  lo_i  <- seq_len(n - m + 1L)
  width <- Ys[lo_i + m - 1L, , drop = FALSE] - Ys[lo_i, , drop = FALSE]
  best  <- apply(width, 2L, which.min)
  cols  <- seq_len(ncol(Ys))
  rbind(Ys[cbind(best, cols)], Ys[cbind(best + m - 1L, cols)])
}

# Calculate the simultaneous band for each requested coverage level and pair its limits
# with the exposure grid.
bands <- function(x, y, levels = c(0.05, 0.25, 0.50, 0.75, 0.95)) {
  sorted <- apply(y, 2, sort)
  do.call(rbind, lapply(levels, function(level) {
    interval <- .hpd_bounds(sorted, .simul_hpd_level(y, sorted, level))
    data.frame(x = x, lo = interval[1, ], hi = interval[2, ], level = level)
  }))
}

# Summarize the response curves, their local slopes, and their straight-line projections
# for Figures S7–S9.
panel_data <- function(h) {
  e <- read_draws(paste0("H", h))
  unit <- if (h <= 2L) 10 else 5
  x <- sort(unique(e$grid))
  slope <- e$contrast / unit
  projection <- outer(rowMeans(e$curve) - slope * mean(e$grid), rep(1, length(x))) + outer(slope, x)
  interval <- as.numeric(round(ggdist::hdci(e$reported, .width = 0.95), 4))
  contrast <- c("Per 10 index units", "Per 10 index units", "Per 5 kg fat mass", "Ratio per 5 kg fat mass")[h]
  list(display = e$display,
       simul_bands_aerf = bands(e$display$grid, e$display$curve),
       simul_bands_amef = if (h >= 3) bands(e$display$slope_grid, e$display$slope),
       lin_proj = list(band = bands(x, projection, levels = 0.95)),
       interval = interval,
       label = sprintf("%s:\n95%% HPDI %s\nP(increase) = %s", contrast,
                       fmt_hpdi(interval[1], interval[2], if (h == 4) "ratio" else "difference"),
                       fmt_pdir(mean(e$contrast > 0))))
}

# Draw the bands for the mean response curve and overlay the 95% band for its straight-line
# projection.
make_aerf_panel <- function(simul_bands_aerf, lin_proj, y_label, x_label = NULL) {
  bands <- dplyr::arrange(simul_bands_aerf, dplyr::desc(level))
  ggplot2::ggplot(bands, ggplot2::aes(x = x)) +
    nested_simul_ribbons() +
    ggplot2::geom_ribbon(data = lin_proj$band, ggplot2::aes(x = x, ymin = lo, ymax = hi),
                         fill = PROJ_RED, alpha = 0.10, inherit.aes = FALSE) +
    ggplot2::geom_line(data = lin_proj$band, ggplot2::aes(x = x, y = lo), colour = PROJ_RED,
                       linewidth = 0.45, linetype = "dashed", inherit.aes = FALSE) +
    ggplot2::geom_line(data = lin_proj$band, ggplot2::aes(x = x, y = hi), colour = PROJ_RED,
                       linewidth = 0.45, linetype = "dashed", inherit.aes = FALSE) +
    ggplot2::labs(x = x_label, y = y_label) +
    theme_pub()
}

# Plot local slopes on the reported exposure increment, with the overall contrast interval
# for comparison and ticks for observed exposures.
make_amef_panel <- function(simul_bands_amef, headline_hpdi, rug_data, y_label, x_label) {
  bands <- simul_bands_amef |> dplyr::arrange(dplyr::desc(level)) |>
    dplyr::mutate(dplyr::across(c(lo, hi), function(v) v * 5))
  g <- range(bands$x, na.rm = TRUE)
  rug <- rug_data[rug_data$x >= g[1] & rug_data$x <= g[2], , drop = FALSE]
  ggplot2::ggplot(bands, ggplot2::aes(x = x)) +
    nested_simul_ribbons() +
    ggplot2::annotate("rect", xmin = g[1], xmax = g[2], ymin = headline_hpdi[1],
                      ymax = headline_hpdi[2], fill = PROJ_RED, alpha = 0.10) +
    ggplot2::annotate("segment", x = g[1], xend = g[2], y = headline_hpdi, yend = headline_hpdi,
                      colour = PROJ_RED, linewidth = 0.45, linetype = "dashed") +
    ggplot2::geom_hline(yintercept = 0, colour = "grey45", linewidth = 0.3) +
    ggplot2::geom_rug(data = rug, ggplot2::aes(x = x), sides = "b", alpha = 0.3,
                      length = ggplot2::unit(0.025, "npc"), inherit.aes = FALSE) +
    ggplot2::labs(x = x_label,
                  y = y_label) +
    theme_pub()
}

# Overlay community estimates at their observed index values, sizing each point by the
# number of participants.
industrialization_panel <- function(h, tag, y_label) {
  S <- panel_data(h)
  pts <- S$display$communities
  ytop <- max(pts$hi, S$simul_bands_aerf$hi)
  make_aerf_panel(S$simul_bands_aerf, S$lin_proj, y_label = y_label,
                  x_label = "Industrialization index") +
    ggplot2::geom_linerange(data = pts, ggplot2::aes(x = x, ymin = lo, ymax = hi),
                            colour = "grey25", linewidth = 0.25, alpha = 0.55, inherit.aes = FALSE) +
    ggplot2::geom_point(data = pts, ggplot2::aes(x = x, y = med, size = n), shape = 21,
                        fill = "white", colour = "grey15", stroke = 0.4, inherit.aes = FALSE) +

    ggplot2::scale_size_area(max_size = 3.2, breaks = c(5, 15, 30), name = "People in the community") +
    ggplot2::annotate("text", x = min(S$display$grid), y = ytop * 1.24, hjust = 0, vjust = 1, size = 2.7,
                      lineheight = 0.95, label = S$label) +
    ggplot2::coord_cartesian(ylim = c(0, ytop * 1.25)) + ggplot2::labs(tag = tag) + hyp_title(h)
}

# Figure S7 pairs the radiographic OA and fat-mass curves across the industrialization
# index.
if (figure %in% c("all", "S7")) {
  pA <- industrialization_panel(1, "A", "Probability of\nradiographic knee OA")
  pB <- industrialization_panel(2, "B", "Mean fat mass (kg)")
fig <- patchwork::wrap_plots(pA, pB, ncol = 2, guides = "collect") &
    ggplot2::theme(plot.tag = ggplot2::element_text(face = "plain", size = 11),
                   legend.position = "bottom", legend.title = ggplot2::element_text(size = 8),
                   legend.text = ggplot2::element_text(size = 8), legend.margin = ggplot2::margin(0, 0, 0, 0))

  save_figure(fig, "S7", 7.4, 3.6)
}

# Figure S6 has one row per hypothesis, with panels showing what the joint model priors
# imply.
if (figure %in% c("all", "S6")) {
  XLAB <- c(h1 = "Industrialization index", h2 = "Industrialization index", h3 = "Fat mass (kg)",
            h4 = "Fat mass (kg)", h5 = "Leptin (ng/mL, log scale)")
  YLAB <- c(h1 = "P(knee OA)", h2 = "Fat mass (kg)", h3 = "P(knee OA)",
            h4 = "Leptin (ng/mL, log scale)", h5 = "P(knee OA)")
  UNIT <- c(h1 = "Change in probability\nper 10 index units", h2 = "Change in fat mass (kg)\nper 10 index units",
            h3 = "Change in probability\nper 5 kg fat mass", h4 = "Leptin ratio\nper 5 kg fat mass",
            h5 = "Change in probability\nper doubling of leptin")
  MARG <- c(h1 = "Prevalence of knee OA", h2 = "Mean fat mass (kg)", h3 = "Prevalence of knee OA",
            h4 = "Mean ln leptin", h5 = "Prevalence of knee OA")
  rows <- lapply(1:5, function(h) readRDS(file.path(out, paste0("H", h, "-prior.rds"))))
  # Label each row with its hypothesis number and exposure–outcome pair.
  strip_lab <- function(h) sprintf("Hypothesis %d\n%s", as.integer(sub("^h", "", h)), EDGE[[h]])

  # Panel A shows exposure–response curves drawn from the joint prior.
  panel_a <- function(r) {
    p <- ggplot2::ggplot(r$curves, ggplot2::aes(x = x, y = draw, group = drawid)) +
      ggplot2::geom_line(alpha = 0.35, linewidth = 0.3, colour = "grey30") +
      ggplot2::labs(x = XLAB[[r$h]], y = YLAB[[r$h]]) + theme_pub()
    if (r$logx) p <- p + ggplot2::scale_x_continuous(trans = "log2", breaks = c(0.25, 1, 4, 16, 64),
                                                     labels = c("0.25", "1", "4", "16", "64"))
    if (r$logy) p <- p + ggplot2::scale_y_continuous(trans = "log2", breaks = c(0.25, 1, 4, 16, 64),
                                                     labels = c("0.25", "1", "4", "16", "64"))
    p
  }
  # Panel B overlays the posterior 95% HPDI on the prior density of the reported contrast.
  panel_b <- function(r) {
    q  <- stats::quantile(r$induced, c(0.01, 0.99), names = FALSE)
    d  <- data.frame(value = r$induced[r$induced >= q[1] & r$induced <= q[2]])
    z  <- data.frame(lo = r$post_lo, hi = r$post_hi, null = r$null)
    p <- ggplot2::ggplot(d, ggplot2::aes(x = value)) +
      ggplot2::geom_density(fill = "grey20", colour = NA, alpha = 0.16, adjust = 1.2) +
      ggplot2::geom_vline(data = z, ggplot2::aes(xintercept = null), colour = "grey35", linewidth = 0.35,
                          linetype = "dashed") +
      ggplot2::geom_segment(data = z, ggplot2::aes(x = lo, xend = hi, y = 0, yend = 0), colour = PROJ_RED,
                            linewidth = 2.2, lineend = "round") +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.1, 0.1))) +
      ggplot2::labs(x = UNIT[[r$h]], y = "Prior density") + theme_pub() +
      ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
                     panel.grid.major.y = ggplot2::element_blank())
    p <- p + (if (r$ratio) ggplot2::scale_x_continuous(trans = "log2", breaks = c(0.5, 1, 2))
              else ggplot2::scale_x_continuous(n.breaks = 4))
    p
  }
  # Panel C compares the observed outcome mean with the distribution of means in prior
  # predictive datasets.
  panel_c <- function(r) {
    d <- data.frame(value = r$ppd); z <- data.frame(obs = r$obs)
    ggplot2::ggplot(d, ggplot2::aes(x = value)) +
      ggplot2::geom_density(fill = "grey20", colour = NA, alpha = 0.16, adjust = 1.2) +
      ggplot2::geom_vline(data = z, ggplot2::aes(xintercept = obs), colour = PROJ_RED, linewidth = 0.7) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.1, 0.1))) +
      ggplot2::labs(x = MARG[[r$h]], y = "Prior predictive\ndensity") + theme_pub() +
      ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
                     panel.grid.major.y = ggplot2::element_blank())
  }

  # Place the hypothesis label in the leftmost column alongside its three panels.
  row_label <- function(h) patchwork::wrap_elements(
    grid::textGrob(strip_lab(h), x = grid::unit(1, "npc"), just = "right",
                   gp = grid::gpar(fontsize = 10.5, lineheight = 0.95)))
  plots <- unlist(lapply(rows, function(r) list(row_label(r$h), panel_a(r), panel_b(r), panel_c(r))),
                  recursive = FALSE)
  plots[[2]] <- plots[[2]] + ggplot2::labs(tag = "A")
  plots[[3]] <- plots[[3]] + ggplot2::labs(tag = "B")
  plots[[4]] <- plots[[4]] + ggplot2::labs(tag = "C")
  fig <- patchwork::wrap_plots(plots, ncol = 4, widths = c(1.3, 1.05, 1, 1)) &
    ggplot2::theme(axis.title = ggplot2::element_text(size = 9.5, lineheight = 0.9),
                   axis.text = ggplot2::element_text(size = 8.5), plot.tag = ggplot2::element_text(size = 13))
  save_figure(fig,"S6",8.4,10.0)
}

# Figure S8 pairs the average probability of radiographic OA with the local change in
# probability per 5 kg of fat mass.
if (figure %in% c("all", "S8")) {
  S <- panel_data(3)
  dl <- data.frame(x = S$display$exposure)
  YLAB <- "Probability of\nradiographic knee OA"
  XR   <- range(S$simul_bands_aerf$x)
  XPAD <- ggplot2::expansion(mult = 0.02)

  pA <- make_aerf_panel(S$simul_bands_aerf, S$lin_proj, y_label = YLAB) +
    ggplot2::annotate("text", x = XR[1], y = 0.985, hjust = 0, vjust = 1, size = 2.7,
                      lineheight = 0.95, label = S$label) +
    ggplot2::scale_x_continuous(expand = XPAD) +
    ggplot2::coord_cartesian(xlim = XR, ylim = c(0, 1)) + ggplot2::labs(tag = "A") + hyp_title(3)
  pB <- make_amef_panel(S$simul_bands_amef, S$interval, rug_data = dl,
                        y_label = "Change in probability\nper 5 kg fat mass",
                        x_label = "Fat mass (kg)") +
    ggplot2::scale_x_continuous(expand = XPAD) + ggplot2::coord_cartesian(xlim = XR) +
    ggplot2::labs(tag = "B")

  TAGS <- ggplot2::theme(plot.tag = ggplot2::element_text(face = "plain", size = 11))
  fig <- patchwork::wrap_plots(drop_x_axis(pA), pB, ncol = 1, heights = c(1.15, 1)) & TAGS
  save_figure(fig, "S8", 3.8, 5.0)
}

# Figure S9 shows the geometric mean leptin concentration and the local leptin ratio per 5
# kg of fat mass.
if (figure %in% c("all", "S9")) {
  S4 <- panel_data(4)
  d4 <- data.frame(x = S4$display$exposure)
  # Exponentiate the band limits to express predictions for log leptin as concentrations.
  expb <- function(b) dplyr::mutate(b, dplyr::across(c(lo, hi), exp))
  lp4 <- S4$lin_proj; lp4$band <- expb(lp4$band)
  brk <- c(0.25, 0.5, 1, 2, 4, 8, 16, 32)
  pA <- make_aerf_panel(expb(S4$simul_bands_aerf), lp4, y_label = "Geometric-mean leptin\n(ng/mL, log scale)",
                        x_label = "Fat mass (kg)") +
    ggplot2::scale_y_log10(breaks = brk, labels = brk) +
    ggplot2::annotate("text", x = Inf, y = I(-Inf), hjust = 1.04, vjust = -0.4,
                      size = 2.7, lineheight = 0.95, label = S4$label) +
    ggplot2::labs(tag = "A") + hyp_title(4)


  # Scale the local log-leptin slopes to 5 kg before exponentiation so the lower panel
  # shows ratios.
  bB  <- S4$simul_bands_amef |> dplyr::arrange(dplyr::desc(level)) |>
    dplyr::mutate(dplyr::across(c(lo, hi), function(v) exp(v * 5)))
  g4 <- range(bB$x)
  pA4b <- ggplot2::ggplot(bB, ggplot2::aes(x = x)) + nested_simul_ribbons() +
    ggplot2::annotate("rect", xmin = g4[1], xmax = g4[2], ymin = S4$interval[1], ymax = S4$interval[2],
                      fill = PROJ_RED, alpha = 0.10) +
    ggplot2::annotate("segment", x = g4[1], xend = g4[2], y = c(S4$interval[1], S4$interval[2]),
                      yend = c(S4$interval[1], S4$interval[2]), colour = PROJ_RED, linewidth = 0.45,
                      linetype = "dashed") +
    ggplot2::geom_hline(yintercept = 1, colour = "grey45", linewidth = 0.3) +
    ggplot2::geom_rug(data = d4[d4$x >= g4[1] & d4$x <= g4[2], , drop = FALSE],
                      ggplot2::aes(x = x), sides = "b", alpha = 0.35,
                      length = ggplot2::unit(0.03, "npc"), inherit.aes = FALSE) +
    ggplot2::labs(x = "Fat mass (kg)", y = "Multiplicative change in leptin\nper 5 kg fat mass", tag = "B") + theme_pub()

  TAGS <- ggplot2::theme(plot.tag = ggplot2::element_text(face = "plain", size = 11))
  fig <- patchwork::wrap_plots(drop_x_axis(pA), pA4b, ncol = 1, heights = c(1.15, 1)) & TAGS
  save_figure(fig, "S9", 3.8, 5.0)
}
