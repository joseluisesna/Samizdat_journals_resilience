# Survival and mobility of self-published _samizdat_ periodicals in the Soviet Union between 1956 and 1990

[![R language](https://img.shields.io/badge/language-R-blue)](https://www.r-project.org/)
[![Research Council of Finland funding](https://img.shields.io/badge/funding-Research_Council_of_Finland-green)](https://research.fi/en/results/funding/81442)

This repository contains the data and code to replicate the results of the article:
- Estévez, J. L., & Sgourev, S. V. (in prep) 'Relational Strategies of Resilience: Underground Journals in the Soviet Union (1956-1990)'.

## Purpose of the repository

This repository ensures transparency and reproducibility for research conducted on samizdat periodicals. 
It contains the complete dataset and the R code used for all analyses presented in the article.

## Software requirements

The R code in this repository reproduces the data scraping, descriptive statistics, and final analyses (specifically the Cox regression models, ERGMs, and discrete-choice models).
The analysis was conducted using R version 4.5.0 in RStudio 2025.09.2. 
The following R packages (with their respective versions) were used:


- [rvest]() (1.0.5)
- [readxl]() (1.4.5)
- [tidyverse]() (2.0.0)
- [data.table](https://rdatatable.gitlab.io/data.table/) (1.18.0)
- [dplyr](https://dplyr.tidyverse.org/) (1.1.4)
- [ggpubr](https://rpkgs.datanovia.com/ggpubr/) (0.6.2)
- [RColorBrewer]() (1.1-3)
- [scales]() (1.4.0)
- [stringr]() (1.6.0)
- [maps]() (3.4.3)
- [survival](https://github.com/therneau/survival) (3.8-3)
- [bshazard](https://cran.r-project.org/web/packages/bshazard/index.html) (1.2)
- [igraph](https://r.igraph.org/) (2.2.1)
- [netseg](https://mbojan.github.io/netseg/) (1.0-3)
- [broom](https://broom.tidymodels.org/articles/broom.html) (1.0.11)





- [tidyr](https://tidyr.tidyverse.org/) (1.3.1)
- [scales](https://scales.r-lib.org/) (1.4.0)
- [ggplot2](https://ggplot2.tidyverse.org/) (3.5.2)
- [ggstatsplot](https://indrajeetpatil.github.io/ggstatsplot/) (0.13.0)

- [MatchIt](https://kosukeimai.github.io/MatchIt) (4.7.1)
- [cobalt](https://ngreifer.github.io/cobalt/) (4.6.0)
- [pracma](https://cran.r-project.org/web/packages/pracma/index.html) (2.4.4)
- [WRS2](https://cran.r-project.org/web/packages/WRS2/index.html) (1.1-6)
- [survey](http://cran.fhcrc.org/web/packages/survey/index.html) (4.4-2)
- [modelsummary](https://modelsummary.com/) (2.3.0)
- [coxme](https://cran.r-project.org/web/packages/coxme/index.html) (2.2-22)
- [splines](https://www.rdocumentation.org/packages/splines/versions/3.6.2) (4.5.0)
- [performance](https://easystats.github.io/performance/) (0.13.0)
- [sjPlot](https://strengejacke.github.io/sjPlot/) (2.8.17)
- [rstanarm](https://github.com/stan-dev/rstanarm/tree/feature/survival) (2.36.0.9000)
- [brms](https://paulbuerkner.com/brms/index.html) (2.22.0)
- [bayesplot](https://mc-stan.org/bayesplot/index.html) (1.12.0)
- [parallel](https://stat.ethz.ch/R-manual/R-devel/library/parallel/doc/parallel.pdf) (4.4.1)
- [posterior](https://cran.r-project.org/web/packages/posterior/index.html) (1.6.1)

## File list

The repository includes four R scripts, one Stata script, and a data folder:
- [0_Samizdat_theme.R](https://github.com/joseluisesna/Samizdat_journals_resilience/blob/main/0_Samizdat_theme.R)
- [1_Data_retrieval.R](https://github.com/joseluisesna/Samizdat_journals_resilience/blob/main/1_Data_retrieval.R)
- [2_Data_tidying_and_descriptives.R](https://github.com/joseluisesna/Samizdat_journals_resilience/blob/main/2_Data_tidying_and_descriptives.R)
- [3_Cox_regression_analyses.R](https://github.com/joseluisesna/Samizdat_journals_resilience/blob/main/3_Cox_regression_analyses.R)
- [4_ERGM_analyses.R](https://github.com/joseluisesna/Samizdat_journals_resilience/blob/main/4_ERGM_analyses.R)
- [5_Conditional_logit_analyses.R](https://github.com/joseluisesna/Samizdat_journals_resilience/blob/main/5_Conditional_logit_analyses.R)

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

- Estévez, J. L., & Sgourev, S. V. (in prep) 'Relational Strategies of Resilience: Underground Journals in the Soviet Union (1956-1990)'.

## Contact information

For any questions, please contact:
- José Luis Estévez (joseluisesna@gmail.com)
