library(ggplot2)
library(patchwork)
library(scales)

for (path in c("figures", "evidence/figures")) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

figure_theme <- theme_gray(base_family = "sans", base_size = 11) +
  theme(legend.position = "bottom")
reference <- "grey50"

estimator_levels <- c("IVW", "dIVW", "MR-RAPS", "RIVW", "MRCS", "3-sample")
estimator_colours <- function(shown) {
  scale_colour_discrete(limits = estimator_levels, breaks = shown)
}

save_pdf <- function(p, path, width, height) {
  ggsave(
    path,
    p,
    width = width,
    height = height,
    device = "pdf",
    useDingbats = FALSE,
    bg = "white"
  )
}

save_figure <- function(p, name, width, height) {
  base <- file.path("evidence/figures", name)
  save_pdf(p, paste0(base, ".pdf"), width, height)
  ggsave(
    paste0(base, ".png"),
    p,
    width = width,
    height = height,
    dpi = 360,
    bg = "white"
  )
}

v <- read.csv("evidence/data/precision_swap_variance.csv")
swap <- read.csv("evidence/data/precision_swap_coverage.csv")
ratio_levels <- c(.25, 1, 4)
v$sample_ratio <- factor(v$ratio, ratio_levels)

method_labels <- c(
  common = "Common",
  squared = "Squared",
  moment = "Moment",
  empirical = "RIVW Wald"
)
coverage <- swap[swap$method %in% names(method_labels), ]
coverage$r <- factor(coverage$ratio, ratio_levels)
coverage$interval <- factor(
  coverage$method,
  names(method_labels),
  unname(method_labels)
)

width_columns <- c("contrast", "ratio", "mean_width")
widths <- merge(
  swap[swap$method == "moment", width_columns],
  swap[swap$method == "empirical", width_columns],
  by = c("contrast", "ratio"),
  suffixes = c("_moment", "_wald")
)
widths$width_ratio <- widths$mean_width_moment / widths$mean_width_wald
widths$sample_ratio <- factor(widths$ratio, ratio_levels)
stopifnot(nrow(widths) == nrow(v), all(is.finite(widths$width_ratio)))

standalone_theme <- theme_gray(base_family = "sans", base_size = 10.5) +
  theme(
    plot.title = element_text(size = 10.5, margin = margin(b = 3)),
    axis.text = element_text(size = 9.1),
    axis.title.x = element_text(size = 9.5, margin = margin(t = 3)),
    panel.grid.minor = element_blank(),
    panel.spacing.x = grid::unit(9, "pt"),
    strip.text = element_text(size = 9.1, margin = margin(2, 0, 2, 0)),
    legend.position = "bottom",
    legend.title = element_text(size = 9.4),
    legend.text = element_text(size = 9.1),
    legend.key.width = grid::unit(12, "pt"),
    legend.key.height = grid::unit(9, "pt"),
    legend.key.spacing.x = grid::unit(4, "pt"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = grid::unit(2, "pt"),
    plot.margin = margin(4, 3, 2, 3)
  )

het <- read.csv("data/identifiability.csv")
het_methods <- c("IVW", "RIVW", "MRCS")
bias <- data.frame(
  s = rep(het$het_s, times = length(het_methods)),
  relative_bias = c(het$relbias_ivw, het$relbias_rivw, het$relbias_mrcs),
  method = factor(rep(het_methods, each = nrow(het)), levels = het_methods)
)
dispersion_axis <- scale_x_continuous(
  breaks = het$het_s,
  labels = label_number(accuracy = .1)
)
p_bias_base <- ggplot(
  bias,
  aes(s, relative_bias, colour = method, shape = method)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = reference,
    linewidth = .3
  ) +
  geom_line(linewidth = .58) +
  geom_point(size = 1.85) +
  dispersion_axis +
  scale_y_continuous(
    breaks = c(-15, -10, -5, 0),
    labels = label_number(suffix = "%")
  ) +
  estimator_colours(het_methods) +
  scale_shape_manual(values = c(15, 17, 1)) +
  labs(
    title = "(a) Relative bias",
    x = "Effect dispersion",
    y = NULL,
    colour = NULL,
    shape = NULL
  ) +
  standalone_theme

p_activation_base <- ggplot(het, aes(het_s, activation, colour = "MRCS")) +
  geom_errorbar(
    aes(
      ymin = activation - 1.96 * activation_mcse,
      ymax = activation + 1.96 * activation_mcse
    ),
    width = .012,
    linewidth = .38
  ) +
  geom_line(linewidth = .58) +
  geom_point(size = 1.85, shape = 1) +
  estimator_colours("MRCS") +
  dispersion_axis +
  scale_y_continuous(breaks = c(0, .5, 1), labels = label_percent()) +
  coord_cartesian(ylim = c(0, 1.03)) +
  labs(title = "(b) MRCS activation", x = "Effect dispersion", y = NULL) +
  standalone_theme +
  theme(legend.position = "none")

p_bias_standalone <- p_bias_base +
  figure_theme +
  labs(x = "Per-instrument log-effect dispersion", y = "Relative bias")
p_activation_standalone <- p_activation_base +
  figure_theme +
  labs(x = "Per-instrument log-effect dispersion", y = "Activation rate") +
  theme(legend.position = "none")
save_pdf(
  p_bias_standalone | p_activation_standalone,
  "figures/heterogeneity.pdf",
  9,
  302 / 72
)

paired <- read.csv("evidence/data/bounded_matched_worlds.csv")
sizes <- sort(unique(paired$nx))
size_labels <- format(sizes, big.mark = ",", trim = TRUE, scientific = FALSE)
methods <- c(rivw = "RIVW", filtered_rivw = "Filtered RIVW", mrcs = "MRCS")
projected <- do.call(
  rbind,
  lapply(sizes, function(n) {
    x <- paired[paired$nx == n, ]
    do.call(
      rbind,
      lapply(names(methods), function(m) {
        endpoints <- unname(quantile(x[[m]], c(.05, .95)))
        data.frame(
          nx = n,
          method = methods[[m]],
          mean = mean(x[[m]]),
          lo = endpoints[1],
          hi = endpoints[2]
        )
      })
    )
  })
)
projected$size <- factor(projected$nx, sizes, size_labels)
projected$method <- factor(projected$method, unname(methods))
truth <- aggregate(target_valid ~ nx, paired, mean)
truth$size <- factor(truth$nx, sizes, size_labels)

pair_cover <- aggregate(
  cbind(coverage_observed_slope, coverage_direct_world_causal) ~ nx,
  paired,
  mean
)
cov_long <- rbind(
  data.frame(
    nx = pair_cover$nx,
    cover = pair_cover$coverage_observed_slope,
    target = "Valid-world projection"
  ),
  data.frame(
    nx = pair_cover$nx,
    cover = pair_cover$coverage_direct_world_causal,
    target = "Pleiotropy-world causal effect"
  )
)
cov_long$size <- factor(cov_long$nx, sizes, size_labels)
cov_long$target <- factor(cov_long$target, unique(cov_long$target))

stopifnot(
  nrow(bias) == 18L,
  nrow(het) == 6L,
  nrow(v) == 15L,
  all(abs(sort(unique(v$contrast)) - seq(-.48, .48, .24)) < 1e-10),
  nrow(coverage) == 60L,
  all(coverage$n_rep == 5000L),
  all(table(coverage$contrast, coverage$ratio, coverage$method) == 1L),
  all(table(paired$nx) == 2000L)
)
main_theme <- theme_gray(base_family = "sans", base_size = 11) +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(size = 12, face = "bold", margin = margin(b = 4)),
    axis.text = element_text(size = 11, colour = "grey12"),
    axis.title = element_text(size = 11),
    axis.title.x = element_text(margin = margin(t = 1)),
    axis.ticks = element_blank(),
    axis.ticks.length = grid::unit(0, "pt"),
    axis.text.x = element_text(margin = margin(t = 3)),
    axis.text.y = element_text(margin = margin(r = 4)),
    panel.grid.minor = element_blank(),
    panel.spacing.x = grid::unit(8, "pt"),
    strip.text = element_text(
      size = 11,
      colour = "grey10",
      margin = margin(2, 0, 2, 0)
    ),
    legend.position = "none",
    legend.title = element_blank(),
    legend.text = element_text(size = 11, margin = margin(l = 3)),
    legend.key.width = grid::unit(18, "pt"),
    legend.key.height = grid::unit(11, "pt"),
    legend.key.spacing.x = grid::unit(7, "pt"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = grid::unit(3, "pt"),
    plot.margin = margin(1, 2, 1, 1)
  )
line_at <- function(y) {
  geom_hline(
    yintercept = y,
    colour = "grey35",
    linewidth = .4,
    linetype = "dashed"
  )
}
p_a <- ggplot(bias, aes(s, relative_bias, shape = method, colour = method)) +
  geom_line(linewidth = .8) +
  geom_point(aes(fill = method), size = 2.1, stroke = .3, colour = "grey20") +
  geom_text(
    data = subset(bias, s == max(s)),
    aes(label = method),
    colour = "black",
    hjust = 0,
    nudge_x = .022,
    size = 3.85,
    family = "sans"
  ) +
  estimator_colours(het_methods) +
  scale_shape_manual(values = c(22, 24, 21)) +
  scale_fill_discrete(limits = estimator_levels, breaks = het_methods) +
  scale_x_continuous(
    breaks = het$het_s,
    labels = label_number(accuracy = .1),
    expand = expansion(add = c(.04, .17))
  ) +
  scale_y_continuous(
    breaks = c(-15, -10, -5, 0),
    labels = label_number(suffix = "%"),
    limits = c(-19, 2),
    expand = expansion(mult = 0)
  ) +
  labs(title = "(a) Relative bias", x = "Log-effect dispersion", y = NULL) +
  main_theme

p_b <- ggplot(het, aes(het_s, activation, colour = "MRCS")) +
  geom_line(linewidth = .82) +
  geom_point(
    aes(fill = "MRCS"),
    colour = "grey20",
    size = 2.45,
    shape = 21,
    stroke = .32
  ) +
  scale_fill_discrete(limits = estimator_levels, breaks = "MRCS") +
  geom_errorbar(
    aes(
      ymin = activation - 1.96 * activation_mcse,
      ymax = activation + 1.96 * activation_mcse
    ),
    width = .022,
    linewidth = .32,
    colour = "grey20"
  ) +
  estimator_colours("MRCS") +
  scale_x_continuous(
    breaks = het$het_s,
    labels = label_number(accuracy = .1),
    expand = expansion(add = .04)
  ) +
  scale_y_continuous(
    breaks = c(0, .5, 1),
    labels = label_percent(),
    limits = c(0, 1),
    expand = expansion(mult = .09)
  ) +
  labs(title = "(b) MRCS activation", x = "Log-effect dispersion", y = NULL) +
  main_theme

ratio_labels <- paste("r =", ratio_levels)
ratio_shapes <- c(22, 21, 24)
ratio_lines <- c("21", "52", "solid")
p_c <- ggplot(
  v,
  aes(
    contrast,
    mean_variance_ratio,
    colour = sample_ratio,
    linetype = sample_ratio,
    shape = sample_ratio,
    fill = sample_ratio
  )
) +
  line_at(1) +
  geom_line(linewidth = .8) +
  geom_point(colour = "grey20", stroke = .33, size = 2.35) +
  scale_shape_manual(values = ratio_shapes, labels = ratio_labels) +
  scale_fill_discrete(labels = ratio_labels) +
  scale_linetype_manual(values = ratio_lines, labels = ratio_labels) +
  scale_colour_discrete(labels = ratio_labels) +
  scale_x_continuous(
    breaks = sort(unique(v$contrast)),
    labels = c("-0.48", "-0.24", "0", "0.24", "0.48"),
    expand = expansion(mult = .05)
  ) +
  scale_y_continuous(
    breaks = seq(.8, 1.6, .2),
    labels = label_number(accuracy = .1),
    limits = c(.8, 1.6),
    expand = expansion(mult = .08)
  ) +
  labs(
    title = "(c) Mean variance ratio by effect contrast",
    x = NULL,
    y = NULL
  ) +
  main_theme +
  theme(
    legend.position = "inside",
    legend.position.inside = c(.98, .94),
    legend.justification.inside = c(1, 1),
    legend.direction = "horizontal",
    legend.background = element_blank(),
    legend.key = element_blank()
  )

shift <- position_dodge(width = .18)
p_d <- ggplot(
  coverage,
  aes(
    contrast,
    coverage,
    colour = r,
    shape = r,
    linetype = r,
    fill = r,
    group = r
  )
) +
  line_at(.95) +
  geom_line(linewidth = .58, position = shift) +
  geom_errorbar(
    aes(
      ymin = pmax(0, coverage - 1.96 * mcse),
      ymax = pmin(1, coverage + 1.96 * mcse)
    ),
    width = .124,
    linewidth = .4,
    linetype = "solid",
    position = shift
  ) +
  geom_point(colour = "grey20", size = 1.5, stroke = .27, position = shift) +
  facet_wrap(~interval, nrow = 1) +
  scale_x_continuous(
    breaks = sort(unique(v$contrast)),
    labels = c("-0.48", "", "0", "", "0.48"),
    expand = expansion(add = .125)
  ) +
  scale_y_continuous(
    breaks = c(.85, .90, .95, 1),
    labels = label_percent(accuracy = 1),
    limits = c(.85, 1),
    expand = expansion(mult = .055)
  ) +
  scale_shape_manual(values = ratio_shapes) +
  scale_linetype_manual(values = ratio_lines) +
  labs(
    title = "(d) Coverage by effect contrast (nominal 95%)",
    x = NULL,
    y = NULL
  ) +
  main_theme +
  theme(panel.spacing.x = grid::unit(10, "pt"))

p_e <- ggplot(cov_long, aes(cover, size, colour = target, shape = target)) +
  geom_vline(
    xintercept = .95,
    colour = "grey35",
    linetype = "dashed",
    linewidth = .4
  ) +
  geom_col(aes(fill = target), width = .72, colour = NA, alpha = .38) +
  geom_point(aes(fill = target), colour = "grey20", stroke = .35, size = 2.35) +
  geom_text(
    aes(
      label = label_percent(accuracy = .1)(cover),
      x = ifelse(cover > .5, cover - .05, cover + .05),
      hjust = ifelse(cover > .5, 1, 0)
    ),
    colour = "black",
    size = 3.85
  ) +
  facet_wrap(
    ~target,
    nrow = 1,
    labeller = as_labeller(
      setNames(
        c("(A) Valid instruments", "(B) Direct effects"),
        levels(cov_long$target)
      )
    )
  ) +
  scale_shape_manual(values = c(21, 24)) +
  scale_y_discrete(limits = rev(size_labels), expand = expansion(add = .55)) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = c(0, .5, 1),
    labels = label_percent(accuracy = 1),
    expand = expansion(add = .135)
  ) +
  labs(
    title = "(e) Coverage of the same interval for two causal targets",
    x = NULL,
    y = expression(N[X])
  ) +
  main_theme +
  theme(
    axis.title.y = element_text(margin = margin(r = 5, l = 4)),
    panel.spacing.x = grid::unit(10, "pt")
  )

draw_figure1 <- function(path) {
  w <- 418
  h <- 466
  pdf(path, width = w / 72, height = h / 72, useDingbats = FALSE, bg = "white")
  on.exit(dev.off())
  grid::grid.newpage()
  place <- function(plot, left, top, width, height) {
    print(
      plot,
      newpage = FALSE,
      vp = grid::viewport(
        x = left / w,
        y = 1 - top / h,
        width = width / w,
        height = height / h,
        just = c("left", "top")
      )
    )
  }
  place(p_a, 0, 4, 225, 108)
  place(p_b, 233, 4, 185, 108)
  place(p_c, 0, 118, w, 97)
  place(p_d, 0, 222, w, 134)
  place(p_e, 0, 363, w, 101)
}
draw_figure1("figures/heterogeneity_precision.pdf")

supp_theme <- main_theme +
  theme(
    plot.margin = margin(5, 3, 4, 3),
    axis.title.y = element_text(margin = margin(r = 6, l = 2)),
    axis.title.x = element_text(margin = margin(t = 4)),
    legend.key.width = grid::unit(18, "pt"),
    legend.key = element_blank(),
    legend.key.spacing.x = grid::unit(15, "pt"),
    legend.box.spacing = grid::unit(6, "pt")
  )
supp_width <- 418 / 72

end_labels <- subset(widths, contrast == max(contrast))
end_labels$tag <- ratio_labels[as.integer(end_labels$sample_ratio)]
p_widths <- ggplot(
  widths,
  aes(
    contrast,
    width_ratio,
    colour = sample_ratio,
    fill = sample_ratio,
    shape = sample_ratio,
    linetype = sample_ratio
  )
) +
  line_at(1) +
  geom_line(linewidth = .84) +
  geom_point(colour = "grey20", size = 2.6, stroke = .4) +
  geom_text(
    data = end_labels,
    aes(label = tag),
    colour = "black",
    nudge_x = .035,
    hjust = 0,
    size = 3.85,
    family = "sans"
  ) +
  scale_shape_manual(values = ratio_shapes) +
  scale_linetype_manual(values = ratio_lines) +
  scale_x_continuous(
    breaks = sort(unique(v$contrast)),
    labels = c("-0.48", "-0.24", "0", "0.24", "0.48"),
    expand = expansion(add = c(.06, .19))
  ) +
  scale_y_continuous(
    breaks = seq(.6, 1, .1),
    labels = label_number(accuracy = .1),
    limits = c(.6, 1.04),
    expand = expansion(mult = c(.035, 0))
  ) +
  labs(
    title = "Mean width ratio by effect contrast",
    x = "Effect contrast (more precise minus less precise)",
    y = "Moment / RIVW Wald"
  ) +
  supp_theme
save_figure(p_widths, "precision_swap", supp_width, 232 / 72)

truth$target_direct <- aggregate(target_direct ~ nx, paired, mean)$target_direct
truth$pos <- match(truth$nx, sizes)
projected$pos <- match(projected$nx, sizes)

method_hues <- setNames(hue_pal()(length(estimator_levels)), estimator_levels)
slope_hues <- setNames(
  c(method_hues["RIVW"], method_hues[2], method_hues["MRCS"]),
  unname(methods)
)
slope_shapes <- setNames(c(24, 22, 21), unname(methods))
targets <- data.frame(
  x = max(truth$pos) + .44,
  y = c(tail(truth$target_valid, 1), tail(truth$target_direct, 1)),
  tag = c("Mean target (A)", "Target (B)")
)
dodge_slope <- position_dodge(width = .57)
effects <- ggplot(
  projected,
  aes(pos, mean, colour = method, shape = method, fill = method, group = method)
) +
  geom_segment(
    data = truth,
    aes(x = pos - .5, xend = pos + .5, y = target_valid, yend = target_valid),
    inherit.aes = FALSE,
    colour = "grey35",
    linetype = "dashed",
    linewidth = .47
  ) +
  geom_segment(
    data = truth,
    aes(x = pos - .5, xend = pos + .5, y = target_direct, yend = target_direct),
    inherit.aes = FALSE,
    colour = "grey35",
    linetype = "dashed",
    linewidth = .47
  ) +
  geom_errorbar(
    aes(ymin = lo, ymax = hi),
    width = .24,
    position = dodge_slope,
    linewidth = .8
  ) +
  geom_point(
    size = 2.85,
    colour = "grey18",
    stroke = .4,
    position = dodge_slope
  ) +
  geom_text(
    data = targets,
    aes(x, y, label = tag),
    inherit.aes = FALSE,
    nudge_x = .10,
    hjust = 0,
    size = 3.85,
    family = "sans"
  ) +
  scale_shape_manual(values = slope_shapes) +
  scale_colour_manual(values = slope_hues) +
  scale_fill_manual(values = slope_hues) +
  scale_x_continuous(
    breaks = seq_along(sizes),
    labels = size_labels,
    limits = c(.5, 4.55),
    expand = expansion(mult = 0)
  ) +
  scale_y_continuous(
    breaks = seq(.1, .4, .1),
    labels = label_number(accuracy = .1),
    expand = expansion(mult = .07)
  ) +
  labs(
    title = "Fitted slopes and causal targets for the same data",
    x = "Exposure GWAS sample size",
    y = "Fitted slope"
  ) +
  supp_theme +
  theme(legend.position = "bottom")
save_figure(effects, "bounded_matched_worlds", supp_width, 230 / 72)

if (!("--simulations-only" %in% commandArgs(trailingOnly = TRUE))) {
  app <- read.csv("evidence/data/european/application_summary.csv")
  panel_order <- c("bmi_t2d", "tg_chd", "ldl_chd", "hdl_chd", "sbp_stroke")
  app <- app[match(panel_order, app$case), ]
  app$position <- rev(seq_len(nrow(app)))
  app$pair <- c(
    "BMI and T2D",
    "Triglycerides and CHD",
    "LDL-C and CHD",
    "HDL-C and CHD",
    "SBP and stroke"
  )
  parts <- rbind(
    data.frame(
      position = app$position + .17,
      lo = app$q05_filter,
      point = app$median_filter,
      hi = app$q95_filter,
      step = "Strength filter"
    ),
    data.frame(
      position = app$position - .17,
      lo = app$q05_mixture,
      point = app$median_mixture,
      hi = app$q95_mixture,
      step = "Mixture on filtered set"
    )
  )
  parts$step <- factor(parts$step, unique(parts$step))
  step_hues <- setNames(
    slope_hues[c("Filtered RIVW", "MRCS")],
    levels(parts$step)
  )
  pair_axis <- scale_y_continuous(
    breaks = app$position,
    labels = app$pair,
    limits = c(.45, 5.55),
    expand = expansion(mult = 0)
  )
  change_axis <- scale_x_continuous(
    breaks = seq(-.6, 0, .1),
    labels = label_number(accuracy = .1),
    limits = c(-.64, .06),
    expand = expansion(mult = 0)
  )
  zero_change <- geom_vline(
    xintercept = 0,
    colour = "grey35",
    linetype = "dashed",
    linewidth = .4
  )
  p_parts <- ggplot(parts, aes(y = position, shape = step, fill = step)) +
    zero_change +
    geom_segment(
      aes(x = lo, xend = hi, yend = position, colour = step),
      linewidth = 1.04
    ) +
    geom_point(aes(x = point), size = 2.4, colour = "grey18", stroke = .35) +
    scale_colour_manual(values = step_hues) +
    scale_fill_manual(values = step_hues) +
    scale_shape_manual(values = c(22, 21)) +
    pair_axis +
    change_axis +
    labs(
      title = "(a) Changes in slope across 250 rerandomization seeds",
      x = NULL,
      y = NULL
    ) +
    supp_theme +
    theme(legend.position = "bottom")

  influence <- read.csv("evidence/data/european/application_leave_one_out.csv")
  influence$position <- app$position[match(influence$case, app$case)]
  sbp_omissions <- influence[influence$case == "sbp_stroke", ]
  sbp_change <- app$mixture_difference[app$case == "sbp_stroke"]
  most_influential <- sbp_omissions$omitted_SNP[
    which.max(abs(sbp_omissions$mixture_difference - sbp_change))
  ]
  sbp <- read.csv("evidence/data/european/sbp_stroke_seed1_variants.csv")
  sbp <- sbp[sbp$mixture_eligible, ]
  key_variant <- sbp[sbp$SNP == most_influential, ]
  stopifnot(
    nrow(app) == 5L,
    all(app$n_seeds == 250L),
    all(app$n_fits == 250L),
    all(table(factor(influence$case, levels = panel_order)) == app$selected_n),
    nrow(sbp) == app$filtered_n[app$case == "sbp_stroke"],
    nrow(key_variant) == 1L,
    most_influential == "rs6804370",
    sum(influence$case == "ldl_chd" & influence$omitted_SNP == "rs10455872") ==
      1L
  )
  p_residual <- ggplot(
    sbp,
    aes(abs(exposure_z), oriented_residual / outcome_se)
  ) +
    line_at(0) +
    geom_point(
      aes(fill = posterior_shift),
      shape = 21,
      colour = "grey20",
      stroke = .24,
      size = 2.05
    ) +
    geom_point(
      data = key_variant,
      shape = 1,
      colour = "black",
      size = 3.8,
      stroke = .68
    ) +
    geom_segment(
      data = key_variant,
      aes(
        x = abs(exposure_z) + .24,
        y = oriented_residual / outcome_se + .31,
        xend = 8,
        yend = 3.5
      ),
      colour = "grey25",
      linewidth = .4
    ) +
    geom_text(
      data = key_variant,
      aes(x = 8.16, y = 3.5, label = SNP),
      hjust = 0,
      size = 3.85,
      family = "sans"
    ) +
    scale_x_continuous(breaks = seq(4, 16, 2), limits = c(4, 17)) +
    scale_y_continuous(
      breaks = seq(-3, 3, 1.5),
      labels = c("-3", "-1.5", "0", "1.5", "3"),
      limits = c(-3.5, 4.1)
    ) +
    scale_fill_gradient(
      limits = c(0, 1),
      breaks = c(0, .5, 1),
      labels = label_number(accuracy = .1),
      guide = guide_colourbar(
        display = "gradient",
        barheight = grid::unit(54, "pt"),
        barwidth = grid::unit(12, "pt")
      )
    ) +
    labs(
      title = "(b) Systolic blood pressure and stroke at seed 1",
      x = "Absolute exposure Z",
      y = "Residual / SE",
      fill = "Fitted shift\nprobability"
    ) +
    supp_theme +
    theme(
      legend.position = "right",
      legend.title = element_text(size = 11, lineheight = .95),
      legend.box.spacing = grid::unit(9, "pt"),
      legend.text = element_text(size = 11, margin = margin(l = 4))
    )

  influence$offset <- withr::with_seed(90, runif(nrow(influence), -.28, .13))
  highlight_sbp <- influence$case == "sbp_stroke" &
    influence$omitted_SNP == most_influential
  highlight_ldl <- influence$case == "ldl_chd" &
    influence$omitted_SNP == "rs10455872"
  influence$offset[highlight_sbp | highlight_ldl] <- 0
  omitted_key <- influence[highlight_sbp, ]
  p_omission <- ggplot(influence, aes(mixture_difference, position + offset)) +
    zero_change +
    geom_point(size = 1.35, colour = "grey15", alpha = .42) +
    geom_point(
      data = app,
      aes(y = position + .22),
      shape = 23,
      size = 2.65,
      fill = "white",
      colour = "black",
      stroke = .7
    ) +
    geom_point(
      data = omitted_key,
      shape = 1,
      size = 3.55,
      stroke = .7,
      colour = "black"
    ) +
    geom_text(
      data = omitted_key,
      aes(y = position, label = omitted_SNP),
      hjust = 0,
      nudge_x = .026,
      size = 3.85,
      family = "sans"
    ) +
    geom_point(
      data = influence[highlight_ldl, ],
      size = 1.55,
      colour = "grey15"
    ) +
    geom_text(
      data = influence[highlight_ldl, ],
      aes(y = position, label = omitted_SNP),
      hjust = 1,
      nudge_x = -.018,
      size = 3.85,
      family = "sans"
    ) +
    pair_axis +
    change_axis +
    labs(
      title = "(c) Mixture change with one variant omitted at seed 1",
      x = "Change in log-odds slope per GWAS exposure unit",
      y = NULL
    ) +
    supp_theme
  app_figure <- wrap_elements(full = p_parts) /
    wrap_elements(full = p_residual) /
    wrap_elements(full = p_omission) +
    plot_layout(heights = c(136, 149, 132)) &
    theme(plot.margin = margin(0, 0, 0, 0))
  save_figure(app_figure, "independent_discovery", supp_width, 417 / 72)
}

supplement_theme <- theme_gray(base_family = "sans", base_size = 10) +
  theme(
    legend.position = "bottom",
    axis.text = element_text(size = 9),
    legend.text = element_text(size = 9)
  )
estimator_shapes <- setNames(c(15, 5, 6, 16, 17, 18), estimator_levels)
estimator_linetypes <- setNames(
  c("dotted", "longdash", "dashed", "solid", "dotdash", "twodash"),
  estimator_levels
)
directional_methods <- estimator_levels[1:5]

directional <- read.csv("data/directional.csv")
directional$scenario <- factor(directional$scenario, c("S0", paste0("P", 1:8)))
directional$method <- factor(directional$method, directional_methods)

p_rmse <- ggplot(
  directional,
  aes(scenario, rmse, colour = method, shape = method, group = method)
) +
  geom_point(size = 2.05, position = position_dodge(width = .86)) +
  estimator_colours(directional_methods) +
  scale_shape_manual(values = estimator_shapes[directional_methods]) +
  scale_y_continuous(
    breaks = seq(0, .30, .05),
    labels = label_number(accuracy = .01)
  ) +
  expand_limits(y = 0) +
  labs(x = "Scenario", y = "RMSE", colour = NULL, shape = NULL) +
  supplement_theme
save_pdf(p_rmse, "figures/supplementary_1.pdf", 448 / 72, 275 / 72)

power <- read.csv("data/power.csv")
power$method <- factor(power$method, directional_methods)
power$scenario <- factor(power$scenario, c("S0", "P2", "P7"))
scenario_titles <- c(
  "S0" = "(a) S0: No pleiotropy",
  "P2" = "(b) P2: Directional",
  "P7" = "(c) P7: Strong directional"
)
p_rejection <- ggplot(
  power,
  aes(beta0, reject, colour = method, linetype = method)
) +
  geom_hline(
    yintercept = .05,
    colour = reference,
    linetype = "dotted",
    linewidth = .4
  ) +
  geom_line(linewidth = .6) +
  facet_wrap(~scenario, nrow = 1, labeller = as_labeller(scenario_titles)) +
  estimator_colours(directional_methods) +
  scale_linetype_manual(values = estimator_linetypes[directional_methods]) +
  scale_x_continuous(
    breaks = seq(-.1, .1, .05),
    labels = label_number(accuracy = .01)
  ) +
  scale_y_continuous(
    breaks = seq(0, 1, .2),
    labels = label_number(accuracy = .1)
  ) +
  labs(
    x = expression("Effect scale " * beta[0]),
    y = "Rejection rate",
    colour = NULL,
    linetype = NULL
  ) +
  supplement_theme +
  theme(
    legend.position = "top",
    legend.key.width = grid::unit(14, "pt"),
    panel.spacing.x = grid::unit(10, "pt"),
    strip.text = element_text(size = 9)
  )

null <- power[power$beta0 == 0, ]
dodge <- position_dodge(width = .86)
p_null <- ggplot(null, aes(scenario, reject, group = method)) +
  geom_hline(
    yintercept = .05,
    colour = reference,
    linetype = "dotted",
    linewidth = .4
  ) +
  geom_col(aes(fill = method), position = dodge, width = .8) +
  geom_text(
    aes(label = sprintf("%.2f", reject)),
    position = dodge,
    vjust = -.45,
    size = 3.0
  ) +
  scale_fill_discrete(limits = estimator_levels, guide = "none") +
  scale_y_continuous(
    breaks = seq(0, 1, .2),
    labels = label_number(accuracy = .1),
    limits = c(0, 1.11),
    expand = expansion(mult = c(0, .015))
  ) +
  labs(
    title = expression("(d) Rejection at " * beta[0] == 0),
    x = "Scenario",
    y = "Rejection rate"
  ) +
  supplement_theme
save_pdf(
  p_rejection / p_null + plot_layout(heights = c(1.13, 1)),
  "figures/supplementary_2.pdf",
  468 / 72,
  390 / 72
)

winners <- read.csv("data/winners.csv")
winners$method <- factor(winners$method, estimator_levels)
p_winners <- ggplot(
  winners,
  aes(h2_per, relbias_pct, colour = method, linetype = method, shape = method)
) +
  geom_hline(
    yintercept = 0,
    colour = reference,
    linetype = "dashed",
    linewidth = .4
  ) +
  geom_line(linewidth = .65) +
  geom_point(size = 2) +
  scale_colour_discrete(
    limits = estimator_levels,
    labels = c(estimator_levels[1:5], "Three-sample (oracle)")
  ) +
  scale_linetype_manual(
    values = estimator_linetypes,
    breaks = estimator_levels,
    labels = c(estimator_levels[1:5], "Three-sample (oracle)")
  ) +
  scale_shape_manual(
    values = estimator_shapes,
    breaks = estimator_levels,
    labels = c(estimator_levels[1:5], "Three-sample (oracle)")
  ) +
  scale_x_log10(
    breaks = sort(unique(winners$h2_per)),
    labels = label_scientific(digits = 2)
  ) +
  scale_y_continuous(breaks = seq(-80, 0, 20)) +
  guides(colour = guide_legend(nrow = 2)) +
  labs(
    x = expression("Instrument strength " * h^2 * " (per variant)"),
    y = "Relative bias (%)",
    colour = NULL,
    linetype = NULL,
    shape = NULL
  ) +
  supplement_theme
save_pdf(p_winners, "figures/supplementary_3.pdf", 410 / 72, 285 / 72)

weak <- read.csv("data/app_weak_sweep.csv")
weak_fits <- rbind(
  data.frame(
    mean_F = weak$mean_F,
    method = "IVW",
    slope = weak$IVW,
    se = weak$IVW_se
  ),
  data.frame(
    mean_F = weak$mean_F,
    method = "RIVW",
    slope = weak$RIVW,
    se = weak$RIVW_se_0
  )
)
weak_fits$method <- factor(weak_fits$method, c("IVW", "RIVW"))
weak$label_y <- pmin(
  weak$IVW - 1.96 * weak$IVW_se,
  weak$RIVW - 1.96 * weak$RIVW_se_0
) -
  .04
p_weak <- ggplot(
  weak_fits,
  aes(mean_F, slope, colour = method, shape = method, linetype = method)
) +
  geom_errorbar(
    aes(ymin = slope - 1.96 * se, ymax = slope + 1.96 * se),
    width = .35,
    linewidth = .55,
    linetype = "solid"
  ) +
  geom_line(linewidth = .7) +
  geom_point(size = 2.3) +
  geom_text(
    data = weak,
    aes(mean_F, label_y, label = paste0("K = ", K)),
    inherit.aes = FALSE,
    size = 3.0
  ) +
  estimator_colours(c("IVW", "RIVW")) +
  scale_shape_manual(values = estimator_shapes[c("IVW", "RIVW")]) +
  scale_linetype_manual(values = estimator_linetypes[c("IVW", "RIVW")]) +
  scale_x_continuous(breaks = seq(25, 45, 5)) +
  scale_y_continuous(
    breaks = seq(.2, 1.2, .2),
    labels = label_number(accuracy = .1)
  ) +
  expand_limits(y = c(.2, 1.2)) +
  labs(
    x = "Mean instrument strength (F)",
    y = "Fitted slope (log-odds)",
    colour = NULL,
    shape = NULL,
    linetype = NULL
  ) +
  supplement_theme
save_pdf(p_weak, "figures/supplementary_4.pdf", 354 / 72, 253 / 72)
