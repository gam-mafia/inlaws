# Sitewise log-odds coverage. The complete comparison with QNCV and each
# jackknife scale is in points.csv.
library("ggplot2")
out <- commandArgs(TRUE)[1]
p <- read.csv(file.path(out, "points.csv"))
z <- subset(
  p,
  target %in%
    c("log_ca", "log_ba") &
    type %in% c("model", "model_sp") &
    method %in% c("REML", "NCV")
)
z$family <- factor(
  substr(z$id, 1, 2),
  c("mn", "dm"),
  c("Multinomial", "Dirichlet–multinomial")
)
z$selector <- factor(z$method, c("REML", "NCV"))
z$uncertainty <- factor(
  z$type,
  c("model", "model_sp"),
  c("Fixed at estimate", "With smoothing uncertainty")
)
z$design <- factor(
  paste(sub("^...", "", z$id), z$target),
  c("curve61 log_ca", "curve241 log_ca", "two61 log_ca", "two61 log_ba"),
  c(
    "One smooth, 61 groups  ·  c/a",
    "One smooth, 241 groups  ·  c/a",
    "Two smooths, 61 groups  ·  c/a",
    "Two smooths, 61 groups  ·  b/a"
  )
)
plot <- ggplot(z, aes(x, coverage, colour = selector, linetype = uncertainty)) +
  geom_hline(
    yintercept = .95,
    linewidth = .55,
    colour = "#515a61",
    linetype = "dotted"
  ) +
  geom_line(linewidth = .77) +
  facet_grid(design ~ family, switch = "y") +
  scale_colour_manual(values = c("#007770", "#AD410E")) +
  scale_linetype_manual(values = c("32", "solid")) +
  scale_y_continuous(
    labels = function(v) paste0(round(100 * v), "%"),
    breaks = seq(0, 1, .05)
  ) +
  scale_x_continuous(
    breaks = c(0, .25, .5, .75, 1),
    labels = c("0", "0.25", "0.5", "0.75", "1"),
    expand = expansion(mult = .015)
  ) +
  labs(
    title = "Where do the log-odds intervals cover the generating curve?",
    subtitle = "Pointwise coverage across simulations. The dotted line marks 95%.",
    x = "Covariate x",
    y = NULL,
    colour = NULL,
    linetype = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "#e5ebef", linewidth = .4),
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(colour = "#3a5262", margin = margin(b = 12)),
    strip.text = element_text(size = 11, face = "bold", colour = "#133448"),
    strip.text.y.left = element_text(angle = 0, hjust = 0, size = 9),
    strip.background = element_rect(fill = "#edf4f6", colour = NA),
    panel.spacing = unit(11, "pt")
  )
ggsave(
  file.path(out, "coverage.png"),
  plot,
  width = 11,
  height = 8.6,
  dpi = 160,
  device = ragg::agg_png,
  bg = "white"
)
