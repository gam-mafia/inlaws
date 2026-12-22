# Plot the true and penalised curves, then the coverage of the same
# pointwise intervals assessed against each of those two targets.
library("ggplot2")
library("patchwork")
out <- commandArgs(TRUE)[1]
select <- function(file) {
  z <- read.csv(file.path(out, file))
  z <- subset(
    z,
    target == "log_ca" & grepl("curve_61_", id) & !grepl("_zero", id)
  )
  z$model <- factor(
    substr(z$id, 1, 2),
    c("mn", "dm"),
    c("Multinomial", "Dirichlet–multinomial")
  )
  z$penalty <- factor(
    sub(".*_", "", z$id),
    c("light", "strong"),
    c("Light penalty", "Strong penalty")
  )
  z
}
p <- select("points.csv")
v <- subset(select("coverage.csv"), type == "Vp")
compare <- function(d, a, b) {
  t <- rbind(
    transform(d, y = d[[a]], line = "Generating curve"),
    transform(d, y = d[[b]], line = "Penalised target")
  )
  ggplot(t, aes(x, y, colour = line, linetype = line)) +
    facet_grid(penalty ~ model) +
    scale_colour_manual(values = c("#B7411C", "#006961")) +
    scale_linetype_manual(values = c("solid", "22")) +
    scale_x_continuous(
      breaks = c(0, .25, .5, .75, 1),
      labels = c("0", "0.25", "0.5", "0.75", "1"),
      expand = expansion(mult = .015)
    ) +
    labs(x = NULL, colour = NULL, linetype = NULL) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "bottom",
      panel.grid.minor = element_blank(),
      axis.title.y = element_text(size = 11),
      plot.title = element_text(face = "bold", size = 14),
      strip.text = element_text(size = 11, colour = "#113348", face = "bold"),
      strip.background = element_rect(fill = "#EAF2F3", colour = NA),
      panel.spacing = unit(14, "pt")
    )
}
curves <- compare(p, "truth", "population") +
  geom_line(linewidth = .85) +
  labs(title = "Mean log odds of c versus a", y = "Log odds")
coverage <- compare(v, "coverage", "population_coverage") +
  geom_hline(
    yintercept = .95,
    linewidth = .45,
    colour = "grey45",
    linetype = 3
  ) +
  geom_line(linewidth = .85) +
  scale_y_continuous(
    labels = function(y) paste0(round(100 * y), "%"),
    breaks = c(0, .25, .50, .75, .95),
    limits = c(0, 1)
  ) +
  labs(
    title = "Pointwise coverage of 95% intervals using Vp",
    x = "Covariate x",
    y = "Coverage"
  )
figure <- (curves / coverage) +
  plot_layout(guides = "collect", heights = c(1, 1.15)) &
  theme(legend.position = "bottom")
ggsave(
  file.path(out, "fixed.png"),
  figure,
  width = 10,
  height = 8.8,
  dpi = 170,
  device = ragg::agg_png,
  bg = "white"
)
