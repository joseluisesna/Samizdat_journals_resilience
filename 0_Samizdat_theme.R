################################################################################
## SAMIZDAT PROJECT
## (0) THEME FOR CHARTS
## R script written by Jose Luis Estevez (University of Helsinki)
## Date: Jan 10th, 2025
################################################################################

# Set theme for plots
theme_paper <- theme_classic() +
  theme(
    text = element_text(family = "serif"),
    axis.title.x = element_text(family = "serif"),
    axis.title.y = element_text(family = "serif"),
    axis.text.x = element_text(family = "serif"),
    axis.text.y = element_text(family = "serif"),
    legend.text = element_text(family = "serif"),
    plot.subtitle = element_text(hjust = 0.5, family = "serif"),
    plot.title = element_text(family = "serif"),
    plot.caption = element_text(family = "serif"),  # Annotations (e.g., footnotes)
    plot.tag = element_text(family = "serif")      # Annotations (e.g., plot tags)
  )

################################################################################