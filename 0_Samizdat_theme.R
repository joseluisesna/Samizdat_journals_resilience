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
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(face = "bold.italic", hjust = 0.5)
  )

################################################################################