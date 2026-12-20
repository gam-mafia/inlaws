# Figure for the selection study. Use the same data sets for each curve.
library("ggplot2")
library("patchwork")
out <- commandArgs(TRUE)[1L]
dat <- read.csv(file.path(out, "site-estimates.csv"))
s <- read.csv(file.path(out, "selection.csv"))
blue <- "#153954"
green <- "#00776D"
red <- "#BD4A24"
light <- "#DBE5E8"
base <- theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = light),
    plot.title = element_text(face = "bold", size = 14, colour = blue),
    plot.title.position = "plot",
    plot.subtitle = element_text(
      size = 11,
      colour = "#416076",
      margin = margin(t = 2, b = 14)
    ),
    axis.title = element_text(colour = blue, size = 11),
    axis.text = element_text(colour = blue, size = 10),
    legend.title = element_blank(),
    legend.position = "bottom",
    plot.margin = margin(10, 18, 8, 12)
  )
p <- ggplot(dat, aes(x = x)) +
  geom_hline(yintercept = 0, colour = "#768D96", linewidth = .4) +
  geom_line(aes(y = truth, colour = "True mean"), linewidth = 1.2) +
  geom_line(
    aes(y = fixed, colour = "Fixed penalty"),
    linewidth = 1.1,
    linetype = "22"
  ) +
  geom_line(aes(y = NCV, colour = "NCV"), linewidth = 1.1) +
  scale_colour_manual(
    values = c("True mean" = blue, "NCV" = red, "Fixed penalty" = green),
    breaks = c("True mean", "NCV", "Fixed penalty")
  ) +
  scale_x_continuous(breaks = seq(0, 1, .25), expand = expansion(mult = .02)) +
  labs(
    title = "How much curvature was lost?",
    subtitle = sprintf(
      "Average fits on the %d data sets where NCV chose a line",
      dat$n[1]
    ),
    x = "Covariate x",
    y = "Mean probability difference, c minus a"
  ) +
  base +
  theme(panel.grid.major.x = element_blank())
m <- data.frame(
  label = c(
    "Native NCV",
    "Profiled NCV",
    "Exact refits",
    "Expected test score",
    "Full-data oracle"
  ),
  n = colSums(s[c(
    "linear_native",
    "linear_search",
    "linear_loo",
    "linear_expected",
    "linear_oracle"
  )]),
  type = c("Observed", "Observed", "Observed", "Known mean", "Known mean")
)
m$label <- factor(m$label, levels = rev(m$label))
q <- ggplot(m, aes(x = n, y = label, fill = type)) +
  geom_col(width = .62) +
  geom_text(
    aes(label = n),
    hjust = -.28,
    colour = blue,
    fontface = "bold",
    size = 3.7
  ) +
  scale_fill_manual(
    values = c(Observed = red, "Known mean" = green),
    breaks = c("Observed", "Known mean"),
    labels = c("Observed counts", "Uses true mean")
  ) +
  scale_x_continuous(expand = expansion(mult = c(0, .15))) +
  labs(
    title = "When did CV choose a line?",
    subtitle = sprintf(
      "Near-linear fits across all %d simulated data sets",
      nrow(s)
    ),
    x = "Number of near-linear fits",
    y = NULL
  ) +
  base +
  theme(panel.grid.major.y = element_blank())
fig <- (p + q) + plot_layout(widths = c(1.25, 1))
ggsave(
  file.path(out, "selection.png"),
  fig,
  device = ragg::agg_png,
  width = 11.6,
  height = 4.5,
  dpi = 170,
  bg = "white"
)
