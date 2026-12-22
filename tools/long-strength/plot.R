# Rscript --vanilla tools/long-strength/plot.R RESULTS
library("ggplot2")
out <- commandArgs(TRUE)[1]
i <- read.csv(file.path(out, "intervals.csv"))
d <- read.csv(file.path(out, "paired.csv"))
z <- subset(i, target == "log_ba" & type == "model_sp")
v <- subset(
  d,
  target == "log_ba" & type == "model_sp" & comparison == "estimated - known"
)
z$mode <- factor(z$mode, c("known", "estimated"), c("Known", "Estimated"))
v$method <- factor(v$method, c("REML", "NCV", "QNCV"))
z$method <- factor(z$method, c("REML", "NCV", "QNCV"))
dodge <- position_dodge(.055)
base <- theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "#e1e9ec", linewidth = .4),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "#e9f2f3", colour = NA),
    strip.text = element_text(face = "bold", colour = "#173747"),
    panel.spacing = unit(18, "pt"),
    plot.title = element_text(face = "bold", size = 15, colour = "#173747"),
    plot.subtitle = element_text(margin = margin(b = 10), colour = "#465f69"),
    plot.margin = margin(10, 18, 8, 15),
    legend.position = "bottom"
  )
x_axis <- scale_x_continuous(
  "Amplitude of the weaker smooth",
  breaks = c(.1, .2, .4, .6),
  limits = c(.04, .66)
)
a <- ggplot(z, aes(amplitude, 100 * coverage, colour = mode, shape = mode)) +
  geom_hline(
    yintercept = 95,
    linewidth = .55,
    linetype = "dashed",
    colour = "#465f69"
  ) +
  geom_errorbar(
    aes(
      ymin = 100 * (coverage - 1.96 * mcse),
      ymax = 100 * (coverage + 1.96 * mcse)
    ),
    width = .014,
    position = dodge,
    linewidth = .6
  ) +
  geom_point(position = dodge, size = 2.65) +
  facet_wrap(~method, nrow = 1) +
  x_axis +
  scale_colour_manual(values = c("#007770", "#ab410e")) +
  scale_shape_manual(values = c(16, 17)) +
  scale_y_continuous(labels = function(v) paste0(v, "%")) +
  labs(
    title = "How often did the interval cover log(b/a)?",
    subtitle = "Mean pointwise coverage at 241 groups, including smoothing uncertainty. The dashed line marks 95%.",
    y = "Coverage",
    colour = "Concentration",
    shape = "Concentration"
  ) +
  base
b <- ggplot(v, aes(amplitude, 100 * change)) +
  geom_hline(
    yintercept = 0,
    linewidth = .55,
    linetype = "dashed",
    colour = "#465f69"
  ) +
  geom_errorbar(
    aes(
      ymin = 100 * (change - 1.96 * mcse),
      ymax = 100 * (change + 1.96 * mcse)
    ),
    width = .022,
    linewidth = .7,
    colour = "#395879"
  ) +
  geom_point(colour = "#173747", size = 2.6) +
  facet_wrap(~method, nrow = 1) +
  x_axis +
  labs(
    title = "How much did estimating concentration change coverage?",
    subtitle = "Estimated minus known on the same counts. Bars in both panels show ±1.96 Monte Carlo standard errors.",
    y = "Percentage points"
  ) +
  base
draw <- function() {
  ragg::agg_png(
    file.path(out, "strength.png"),
    width = 10,
    height = 8,
    units = "in",
    res = 165,
    bg = "white"
  )
  on.exit(dev.off())
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(
    layout = grid::grid.layout(2, 1, heights = grid::unit(c(.54, .46), "npc"))
  ))
  print(a, vp = grid::viewport(layout.pos.row = 1))
  print(b, vp = grid::viewport(layout.pos.row = 2))
}
draw()
