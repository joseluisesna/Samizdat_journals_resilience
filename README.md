# Survival and mobility of self-published _samizdat_ periodicals in the Soviet Union between 1956 and 1990

[![R language](https://img.shields.io/badge/language-R-blue)](https://www.r-project.org/)
[![Research Council of Finland funding](https://img.shields.io/badge/funding-Research_Council_of_Finland-green)](https://research.fi/en/results/funding/81442)

This repository contains the data and code to replicate the results of the article:
- Estévez, J. L., & Sgourev, S. V. (in prep) 'Political Liberalization Turned Longevity into Vulnerability in Soviet Underground Publishing'.

## Purpose of the repository

This repository ensures transparency and reproducibility for research conducted on samizdat periodicals. 
It contains the complete dataset and the R code used for all analyses presented in the article.

## Software requirements

The R code in this repository reproduces the data scraping, descriptive statistics, and final analyses (specifically the Exponential Random Graph Models (ERGMs), Cox survival models, and discrete-choice models).
The analysis was conducted using R version 4.5.2 in RStudio 2026.05.0. 
The following R packages (with their respective versions) were used:
- rvest (1.0.5)
- readxl (1.5.0)
- tidyverse (2.0.0)
- data.table (1.18.4)
- dplyr (1.2.1)
- stringr (1.6.0)
- ggpubr (0.6.3)
- RColorBrewer (1.1-3)
- scales (1.4.0)
- patchwork (1.3.2)
- maps (3.4.3)
- igraph (2.3.1)
- netseg (1.0-3)
- broom (1.0.13)
- survival (3.8-6)
- coxme (2.2-22)
- splines (4.5.2)
- modelsummary (2.6.0)
- ggstatsplot (1.0.0)
- sjPlot (2.9.0)
- performance (0.17.0)
- see (0.14.1)
- datawizard (1.3.1)
- mice (3.19.0)

## File list

The repository includes seven R scripts and a data folder:
- [0_Samizdat_theme.R](https://github.com/joseluisesna/Samizdat_journals_resilience/blob/main/0_Samizdat_theme.R)
- [1_Data_retrieval.R](https://github.com/joseluisesna/Samizdat_journals_resilience/blob/main/1_Data_retrieval.R)
- [2_Data_tidying_and_descriptives.R](https://github.com/joseluisesna/Samizdat_journals_resilience/blob/main/2_Data_tidying_and_descriptives.R)
- [3_Cox_regression_analyses.R](https://github.com/joseluisesna/Samizdat_journals_resilience/blob/main/3_Cox_regression_analyse.R)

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

- Estévez, J. L., & Sgourev, S. V. (in prep) 'Political Liberalization Turned Longevity into Vulnerability in Soviet Underground Publishing'.

## Contact information

For any questions, please contact:
- José Luis Estévez (joseluisesna@gmail.com)
