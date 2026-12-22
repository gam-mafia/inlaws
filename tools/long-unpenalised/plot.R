library("ggplot2")
library("patchwork")
out <- commandArgs(TRUE)[1]
est <- read.csv(file.path(out, "targets.csv"))
settings <- read.csv(file.path(out, "design.csv"))
settings$groups <- settings$n
settings$n <- NULL
df <- merge(subset(est, subset == "finite"), settings, by = "id")
df$groups <- factor(df$groups, levels = c(31, 121, 481))
navy <- "#17384E"
teal <- "#007A71"
rust <- "#B54A1C"
blue <- "#435FBA"
base <- theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    plot.title = element_text(face = "bold", size = 14, colour = navy),
    plot.subtitle = element_text(
      size = 10.5,
      colour = "#416076",
      margin = margin(t = 3, b = 12)
    ),
    plot.title.position = "plot",
    axis.title = element_text(colour = navy, size = 11),
    axis.text = element_text(colour = navy, size = 10),
    legend.title = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(size = 10),
    plot.margin = margin(10, 14, 6, 12)
  )
panel <- function(d, title, subtitle, labels, palette, lower) {
  d$key <- factor(d$key, levels = names(labels))
  dodge <- position_dodge(width = .46)
  ggplot(d, aes(x = groups, y = 100 * coverage95, colour = key, group = key)) +
    geom_hline(yintercept = 95, linewidth = .45, linetype = 2, colour = navy) +
    geom_line(linewidth = .65, position = dodge) +
    geom_errorbar(
      aes(
        ymin = 100 * (coverage95 - 1.96 * mcse95),
        ymax = 100 * (coverage95 + 1.96 * mcse95)
      ),
      position = dodge,
      width = .09,
      linewidth = .55
    ) +
    geom_point(size = 2.6, position = dodge) +
    scale_colour_manual(values = palette, labels = labels) +
    scale_y_continuous(labels = function(x) paste0(x, "%")) +
    coord_cartesian(
      ylim = c(min(lower, 100 * min(d$coverage95 - 2 * d$mcse95)), 100)
    ) +
    labs(
      x = "Independent compositions",
      y = "Coverage",
      title = title,
      subtitle = subtitle
    ) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE)) +
    base
}
left <- subset(df, location == "coefficient" & parameter == "log_phi")
left$key <- left$design
p <- panel(
  left,
  "Log concentration in the Dirichlet–multinomial",
  "Coverage of the intercept as the number of samples increases",
  c(
    intercept = "Intercept only",
    linear = "Linear log odds",
    multi = "Two covariates",
    rare = "Rare category"
  ),
  c(teal, navy, blue, rust),
  88
)
right <- subset(
  df,
  location == "x=1" & design == "rare" & parameter %in% c("p_c", "logit_c")
)
right$key <- paste(right$model, right$parameter)
q <- panel(
  right,
  "The rare category at the right endpoint",
  "The true probability is 0.00373 in both families",
  c(
    "mn p_c" = "MN probability",
    "mn logit_c" = "MN logit",
    "dm p_c" = "DM probability",
    "dm logit_c" = "DM logit"
  ),
  c(blue, navy, rust, teal),
  65
)
ggsave(
  file.path(out, "coverage.png"),
  p + q,
  device = ragg::agg_png,
  width = 12.4,
  height = 4.8,
  dpi = 155,
  bg = "white"
)
