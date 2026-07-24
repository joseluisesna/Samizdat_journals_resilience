# Survival and mobility of self-published _samizdat_ periodicals in the Soviet Union between 1956 and 1990

[![R language](https://img.shields.io/badge/language-R-blue)](https://www.r-project.org/)
[![Research Council of Finland funding](https://img.shields.io/badge/funding-Research_Council_of_Finland-green)](https://research.fi/en/results/funding/81442)

This repository contains the data and code to replicate the results of the article:
- Estévez, J. L., & Sgourev, S. V. (in prep) 'Relational Strategies, Tensions, and Resilience: Underground Journals in the Soviet Union (1956-1990)'.

## Purpose of the repository

This repository ensures transparency and reproducibility for research conducted on samizdat periodicals. 
It contains the complete dataset and the R code used for all analyses presented in the article.

## Software requirements

The R code in this repository reproduces the data scraping, descriptive statistics, and final analyses (specifically the Exponential Random Graph Models (ERGMs), Cox survival models, and discrete-choice models).
The analysis was conducted using R version 4.5.2 in RStudio 2026.05.0. 
The following R packages (with their respective versions) were used:
- [rvest]() (1.0.5)
- [readxl]() (1.5.0)
- [tidyverse]() (2.0.0)
- [data.table](https://rdatatable.gitlab.io/data.table/) (1.18.4)
- [dplyr](https://dplyr.tidyverse.org/) (1.2.1)
- [ggpubr](https://rpkgs.datanovia.com/ggpubr/) (0.6.3)
- [RColorBrewer]() (1.1-3)
- [scales](https://scales.r-lib.org/) (1.4.0)
- [stringr]() (1.6.0)
- [maps]() (3.4.3)
- [survival](https://github.com/therneau/survival) (3.8-6)
- [bshazard](https://cran.r-project.org/web/packages/bshazard/index.html) (1.2)
- [igraph](https://r.igraph.org/) (2.3.1)
- [netseg](https://mbojan.github.io/netseg/) (1.0-3)
- [broom](https://broom.tidymodels.org/articles/broom.html) (1.0.13)
- [modelsummary](https://modelsummary.com/) (2.6.0)
- [ggstatsplot](https://indrajeetpatil.github.io/ggstatsplot/) (1.0.0)
- [sjPlot](https://strengejacke.github.io/sjPlot/) (2.9.0)
- [patchwork]() (1.3.2)
- [coxme](https://cran.r-project.org/web/packages/coxme/index.html) (2.2-22)
- [splines](https://www.rdocumentation.org/packages/splines/versions/3.6.2) (4.5.2)
- [lattice]() (0.22-9)
- [gtsummary]() (2.5.1)
- [performance](https://easystats.github.io/performance/) (0.17.0)
- [rstanarm](https://github.com/stan-dev/rstanarm/tree/feature/survival) (2.36.0.9000)
- [brms](https://paulbuerkner.com/brms/index.html) (2.23.0)
- [bayesplot](https://mc-stan.org/bayesplot/index.html) (1.15.0)
- [parallel](https://stat.ethz.ch/R-manual/R-devel/library/parallel/doc/parallel.pdf) (4.5.2)
- [posterior](https://cran.r-project.org/web/packages/posterior/index.html) (1.7.0)
- [mice](https://amices.org/mice/) (3.19.0)
- [geosphere]() (1.6-8)
- [intergraph]() (2.0-4)
- [statnet]() (2019.6)
- [ergMargins]() (1.6.1)
- [mclogit]() (0.9.15)
- [lme4]() (2.0-1)
- [MASS]() (7.3-65)

## File list

The repository includes seven R scripts and a data folder:
- [0_Samizdat_theme.R](https://github.com/joseluisesna/Samizdat_journals_resilience/blob/main/0_Samizdat_theme.R)
- [1_Data_retrieval.R](https://github.com/joseluisesna/Samizdat_journals_resilience/blob/main/1_Data_retrieval.R)
- [2_Data_tidying_and_descriptives.R](https://github.com/joseluisesna/Samizdat_journals_resilience/blob/main/2_Data_tidying_and_descriptives.R)
- [3_ERGM_analyses.R](https://github.com/joseluisesna/Samizdat_journals_resilience/blob/main/3_ERGM_analyses.R)
- [4_Cox_regression_analyses.R](https://github.com/joseluisesna/Samizdat_journals_resilience/blob/main/4_Cox_regression_analyses.R)
- [5_Conditional_logit_analyses.R](https://github.com/joseluisesna/Samizdat_journals_resilience/blob/main/5_Conditional_logit_analyses.R)
- [6_Cox_with_ecological_controls.R](https://github.com/joseluisesna/Samizdat_journals_resilience/blob/main/6_Cox_with_ecological_controls.R)

## Instructions for use

- Ensure you have the required version of R and RStudio installed.
- Install the necessary packages using the specified versions.
- Run the R scripts in the order listed to replicate the analysis and results.

## Source

The original data was extracted from two main sources:
- Information on journals, including their lifespans and participants, was sourced from the [_Soviet Samizdat Periodicals Database_](https://samizdat.library.utoronto.ca/samizdat-periodicals). Data scraping was performed using the script [1_Data_retrieval.R](https://github.com/joseluisesna/Samizdat_journals_resilience/blob/main/1_Data_retrieval.R).
- [_Istochnik_, No. 6, 1995, p. 151.](https://imwerden.de/publ-9478) provides annual counts of convictions from 1956 to 1987 under Articles 70 and 190 of the RSFSR Criminal Code, which sanctioned anti-Soviet activity.

## Funding

This research received support from the Research Council of Finland (AKA) (grant number [360022](https://research.fi/en/results/funding/81442)).

## Citation

- Estévez, J. L., & Sgourev, S. V. (in prep) 'Relational Strategies, Tensions, and Resilience: Underground Journals in the Soviet Union (1956-1990)'.

## Contact information

For any questions, please contact:
- José Luis Estévez (joseluisesna@gmail.com)
