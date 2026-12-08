################################################################################
## SAMIZDAT PROJECT
## (3) COX REGRESSION ANALYSES
## R script written by Jose Luis Estevez (University of Helsinki)
## Date: Nov 25th, 2026
################################################################################

# R PACKAGES REQUIRED
library(data.table);library(tidyverse) # for data wrangling
library(modelsummary);library(ggstatsplot);library(scales);library(sjPlot) # for summarizing data
library(ggpubr);library(RColorBrewer);library(patchwork);library(gridExtra) # for visualization purposes
library(stringr) # for detection of text patterns
library(survival) # for event-history analyses
library(coxme) # for mixed-effects event-history analyses
library(splines) # for splines
library(lattice) # for checking random effects
library(performance) # for checking models' assumptions
library(mice) # for multiple imputation

# Clean the environment
rm(list = ls())

# Load data
load('data/data5_samizdat_periodicals.RData')

# Set theme for plots 
source('0_Samizdat_theme.R')
theme_set(theme_paper)

# Close any graphics device left open (e.g. by an earlier run that stopped
# half-way), so that figures do not end up in the wrong file
graphics.off()

# Export a figure to TIFF: opens the file, prints the plot explicitly (so it
# also works when the script is run with source()), and always closes the
# file, even if drawing the plot fails
save_tiff <- function(file, plot, width, height) {
  tiff(filename = file, width = width, height = height, units = "cm",
       compression = "lzw", bg = "white", res = 1000)
  on.exit(dev.off(), add = TRUE)
  print(plot)
  invisible(file)
}

# Journal age is always expressed on the log2 scale: log2(age + 1). Every
# coefficient involving journal age (main effects and interactions, on both
# time scales) is therefore the effect of a DOUBLING of (age + 1); no rescaling
# by log(2) is needed afterwards.

# periodical_year is the 1986-truncated dataset (used by default)
periodical_year <- periodical_year_1986

################################################################################

# SAMPLE EXCLUSIONS ----

# We have missing data on 2 dimensions: end date and participants 
data.table(periodicals[,table(is.na(end))]) # 43 cases
data.table(periodicals[,table(is.na(participants))]) # 51 cases
data.table(periodicals[,table(is.na(end),is.na(participants))]) 
# this reduces the eventual sample to 230 journals (75.7%)

###############################################################################

# VARIABLES ----

# Adjust time ranges and create binary/factor variables
periodical_year <- periodical_year %>%
  mutate(
    # Time adjustments
    onset_eha = as.numeric(onset_eha) + 1,
    last_eha = as.numeric(last_eha) + 1,
    closing = as.integer(as.logical(closing)),
    cessation = as.factor(closing),
    participants_log   = log(participants),
    # Separate categories
    participants_34 = if_else(participants_cat == '3-4 participants', 1, 0),
    participants_5  = if_else(participants_cat == '5+ participants',  1, 0),
    participants_unk = if_else(participants_cat == 'Unknown', 1, 0)
  )

# This is only for visualization purposes
periodicals <- periodicals %>%
  mutate(
    yearsactive_sqrt := datawizard::standardize(sqrt(yearsactive)), # the square root (there are zeroes in this variable)
    yearsactive_log := datawizard::standardize(log(yearsactive + 1)),
    participants_log   = log(participants),
    # Separate categories
    participants_34 = if_else(participants_cat == '3-4 participants', 1, 0),
    participants_5 = if_else(participants_cat == '5+ participants', 1, 0),
    participants_unk = if_else(participants_cat == 'Unknown', 1, 0)
  )

# Add repression data 
repression[,repression := article_70 + article_190]
repression <- repression %>%
  mutate(repression_log = datawizard::standardize(log(repression)))
repression

# Some variables need interactions with time
periodical_year <- periodical_year %>%
  left_join(repression, by = c('last_86' = 'year')) %>% # Join by year (not start year!)
  mutate(
    # Logarithm of time (log2: effects per doubling of age + 1)
    last_eha_log = log2(last_eha), # log2 transformation
    # Time interaction terms
    participants_5_t = participants_5 * last_eha_log,
    participants_unk_t = participants_unk * last_eha_log
  )

# Soviet republic: first segment of the country field (e.g. "Russia|Moscow" → "Russia")
periodical_year[, republic := sub("\\|.*", "", country)]

################################################################################

# UNI AND BIVARIATE DESCRIPTIVES ----

# Variables in the order they enter the models: subjects, location,
# participants, team composition, prior samizdat, repression, journal age last

# 1) JOURNAL-LEVEL (N = 304)
datasummary_skim(periodicals[,.(politics,minorities,culture,religion,music,
                                leningrad,moscow,multicity,
                                participants,participants_log,participants_cat,
                                women,jews,nonrussians,prev_samizdat,
                                yearsactive,yearsactive_sqrt,yearsactive_log)])

# Bivariate descriptive
p1 <- ggstatsplot::ggcorrmat(
  data = periodicals %>% 
    dplyr::select(politics,minorities,culture,religion,music,
                  leningrad,moscow,multicity,
                  participants_log,
                  women,jews,nonrussians,prev_samizdat,
                  yearsactive_log) %>%
    mutate(across(everything(), as.numeric)) %>%
    as.data.table(.),
  type='parametric',
  matrix.type = "lower",
  colors = c("red","white","royalblue"),
  ggtheme = theme_paper
)

# Add labels
lbs <- c('Rights/Politics','Minorities','National culture/History','Religion/Philosophy','Music',
         'Leningrad','Moscow','Several locations',
         'Number of participants (ln)',
         'Female participants','Jewish participants','Non-Russian participants',
         'Prior samizdat participant',
         'Journal age (in years) (ln)')

# Customization
p1 <- p1 + theme(legend.position = c(0.15,0.75),
                 axis.text.y = element_text(size = 10),
                 axis.text.x = element_text(size = 10)) +
  scale_x_discrete(labels = lbs[-1]) +
  scale_y_discrete(labels = lbs[-length(lbs)])

# 2) JOURNAL-YEAR LEVEL (N = 834)
# Univariate descriptive
datasummary_skim(periodical_year[,.(onset_eha,cessation,
                                    politics,minorities,culture,religion,music,
                                    leningrad,moscow,multicity,
                                    participants,participants_log,participants_cat,
                                    women,jews,nonrussians,prev_samizdat,
                                    repression,repression_log)])

# Bivariate descriptive
p2 <- ggstatsplot::ggcorrmat(
  data = periodical_year %>% 
    dplyr::select(closing,
                  politics,minorities,culture,religion,music,
                  leningrad,moscow,multicity,
                  participants_log,
                  women,jews,nonrussians,prev_samizdat,
                  repression_log) %>%
    mutate(across(everything(), as.numeric)) %>%
    as.data.table(.),
  type='parametric',
  matrix.type = "lower",
  colors = c("red","white","royalblue"),
  ggtheme = theme_paper
)

# Add labels
lbs <- c('Journal discontinuation',
         'Rights/Politics','Minorities','National culture/History','Religion/Philosophy','Music',
         'Leningrad','Moscow','Several locations',
         'Number of participants (ln)',
         'Female participants','Jewish participants','Non-Russian participants',
         'Prior samizdat participant',
         'Number of convictions (ln)')

# Customization
p2 <- p2 + theme(legend.position = c(0.15,0.75),
                 axis.text.y = element_text(size = 10),
                 axis.text.x = element_text(size = 10)) +
  scale_x_discrete(labels = lbs[-1]) +
  scale_y_discrete(labels = lbs[-length(lbs)])

# Visualization
save_tiff("figures/Fig_bivariate_table_cox.tiff", width = 40, height = 20,
          ggarrange(p1,p2,ncol = 2))

# Do we have enough cases per variable (adequate sample size)?
# The threshold is usually 10-20 cases.
periodical_year[closing == 1,table(politics)]
periodical_year[closing == 1,table(minorities)]
periodical_year[closing == 1,table(culture)]
periodical_year[closing == 1,table(religion)]
periodical_year[closing == 1,table(music)]
periodical_year[closing == 1,table(leningrad)]
periodical_year[closing == 1,table(moscow)]
periodical_year[closing == 1,table(multicity)]
periodical_year[closing == 1,table(participants)]
periodical_year[closing == 1,table(participants_cat)]
periodical_year[closing == 1,table(women)]
periodical_year[closing == 1,table(jews)]
periodical_year[closing == 1,table(nonrussians)]
periodical_year[closing == 1,table(prev_samizdat)]
periodical_year[closing == 1,table(repression)] # We are good!

################################################################################

# COX REGRESSION (SIMPLE MODELS) ----

# Model building function
build_cox_formula <- function(...) {
  vars <- list(...) %>% compact() %>% unlist()
  formula(str_glue("Surv(onset_eha, last_eha, closing) ~ {paste(vars, collapse = ' + ')}")) 
}

repression_vars <- c("repression_log")
location_vars <- c("leningrad",'moscow','multicity')
subject_vars <- c("politics", "minorities", "culture", "religion", "music")
participants_vars <- c("participants_34", "participants_5", "participants_5_t", "participants_unk", "participants_unk_t")
composition_vars <- c("women", "jews", "nonrussians","prev_samizdat")

# Fit models ----
# (no cohort dummies: the founding cohort only enters later, as the 'old guard')
# Order of entry: subjects, location, participants (first as log, then in
# categories), team composition (women, Jews, non-Russians), prior samizdat, and
# repression last
models <- list(
  cox1 = coxme(
    build_cox_formula(1,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  cox2 = coxme(
    build_cox_formula(subject_vars,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  cox3 = coxme(
    build_cox_formula(subject_vars, location_vars,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  cox4 = coxme(
    build_cox_formula(subject_vars, location_vars, 'log(participants)',
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  cox5 = coxme(
    build_cox_formula(subject_vars, location_vars, participants_vars,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  cox6 = coxme(
    build_cox_formula(subject_vars, location_vars, participants_vars,
                      setdiff(composition_vars, 'prev_samizdat'),
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  cox7 = coxme(
    build_cox_formula(subject_vars, location_vars, participants_vars,
                      composition_vars,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  cox8 = coxme(
    build_cox_formula(subject_vars, location_vars, participants_vars,
                      composition_vars, repression_vars,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron')
)

# Visualize results
sjPlot::tab_model(models[2:8],show.se=TRUE,show.ci=FALSE,digits=2,
                  title = 'Journal closure, 1956-1986 (age scale)',
                  dv.labels = c('M2: Subjects', 'M3: + Location', 'M4: + Participants (ln)',
                                'M5: Participants (categories) instead of ln',
                                'M6: + Women, Jews, non-Russians', 'M7: + Prior samizdat',
                                'M8: + Repression'))
models$cox1 # the empty model cannot be plotted with sjPlot

# GOF indicators
lapply(models,performance)

# Model assumptions
# Proportionality  
transform <- c("identity", "km", "rank")
for (i in (transform)) { print(cox.zph(models$cox8, transform = i)) }
# Multi-collinearity
check_collinearity(models$cox8) # low correlation
check_model(models$cox8,residual_type = 'normal')

# The last two values do not show... let's do this manually
frm <- as.formula(models$cox8$formulaList[[1]])  
mf  <- model.frame(frm, data = periodical_year)
mm  <- model.matrix(frm, data = mf)
qr(mm)$rank
ncol(mm)

mm_df <- as.data.frame(mm)
mm_df <- mm_df[, colnames(mm_df) != "(Intercept)", drop = FALSE]

proxy_fit <- lm(rnorm(nrow(mm_df)) ~ ., data = mm_df)
check_collinearity(proxy_fit)

###############################################################################

# ALTERNATIVE SPECIFICATIONS FOR NUMBER OF participantS ----

# A lagged version of the time varying version of participant count
setorder(periodical_year, id, last_86)
# Flag each journal's first observed year -- no earlier year exists to lag from
periodical_year[, first_year := last_86 == min(last_86), by = id]
# Lag participants_time_varying by one year within each journal
periodical_year[, participants_time_varying_lag1 :=
                  shift(participants_time_varying, n = 1L, type = "lag"), by = id]
# For the first observation, we use participants at start
periodical_year[first_year == TRUE & !is.na(participants),
                participants_time_varying_lag1 := participants_at_start]

# Create categorical versions 
periodical_year[,participants_at_start_cat := cut(participants_at_start,c(0,2,4,periodical_year[,max(participants_at_start,na.rm=TRUE)]),right=TRUE)]
periodical_year[is.na(participants_at_start_cat), participants_at_start_cat := 'Unknown']
periodical_year[,participants_at_start_cat := factor(participants_at_start_cat,labels=c('1-2 participants','3-4 participants',
                                                                                        '5+ participants','Unknown'))]

periodical_year[,participants_time_varying_cat := cut(participants_time_varying,c(0,2,4,periodical_year[,max(participants_time_varying,na.rm=TRUE)]),right=TRUE)]
periodical_year[is.na(participants_time_varying_cat), participants_time_varying_cat := 'Unknown']
periodical_year[,participants_time_varying_cat := factor(participants_time_varying_cat,labels=c('1-2 participants','3-4 participants',
                                                                                                '5+ participants','Unknown'))]

periodical_year[,participants_time_varying_lag1_cat := cut(participants_time_varying_lag1,c(0,2,4,periodical_year[,max(participants_time_varying_lag1,na.rm=TRUE)]),right=TRUE)]
periodical_year[is.na(participants_time_varying_lag1_cat), participants_time_varying_lag1_cat := 'Unknown']
periodical_year[,participants_time_varying_lag1_cat := factor(participants_time_varying_lag1_cat,labels=c('1-2 participants','3-4 participants',
                                                                                                          '5+ participants','Unknown'))]

# Create binary/factor variables and time interactions
periodical_year <- periodical_year %>%
  mutate(
    participants_at_start_34 = if_else(participants_at_start_cat == '3-4 participants', 1, 0),
    participants_at_start_5  = if_else(participants_at_start_cat == '5+ participants',  1, 0),
    participants_time_varying_34 = if_else(participants_time_varying_cat == '3-4 participants', 1, 0),
    participants_time_varying_5  = if_else(participants_time_varying_cat == '5+ participants',  1, 0),
    participants_time_varying_lag1_34 = if_else(participants_time_varying_lag1_cat == '3-4 participants', 1, 0),
    participants_time_varying_lag1_5  = if_else(participants_time_varying_lag1_cat == '5+ participants',  1, 0),
    participants_at_start_5_t = participants_at_start_5 * last_eha_log,
    participants_time_varying_5_t = participants_time_varying_5 * last_eha_log,
    participants_time_varying_lag1_5_t = participants_time_varying_lag1_5 * last_eha_log,
  )

participants_at_start_vars <- c("participants_at_start_34", "participants_at_start_5", "participants_at_start_5_t", 
                                "participants_unk", "participants_unk_t")
participants_time_varying_vars <- c("participants_time_varying_34", "participants_time_varying_5", "participants_time_varying_5_t", 
                                    "participants_unk", "participants_unk_t")
participants_time_varying_lag1_vars <- c("participants_time_varying_lag1_34", "participants_time_varying_lag1_5", "participants_time_varying_lag1_5_t", 
                                         "participants_unk", "participants_unk_t")

# Fit models ----
# Participant count in categories (1-2, 3-4, 5+, unknown), measured in four ways
models_eds <- list(
  # Total participants
  cox1 = coxme(
    build_cox_formula(subject_vars, location_vars, participants_vars, composition_vars,
                      repression_vars, '(1|id)', '(1|last_86)', '(1|republic)'),
    data = periodical_year,ties = 'efron'),
  # Participants at start
  cox2 = coxme(
    build_cox_formula(subject_vars, location_vars, participants_at_start_vars, composition_vars,
                      repression_vars, '(1|id)', '(1|last_86)', '(1|republic)'),
    data = periodical_year,ties = 'efron'),
  # Participants in each year (time-varying)
  cox3 = coxme(
    build_cox_formula(subject_vars, location_vars, participants_time_varying_vars,
                      composition_vars, repression_vars, '(1|id)', '(1|last_86)', '(1|republic)'),
    data = periodical_year,ties = 'efron'),
  # Participants in the previous year (time-varying, lagged one year)
  cox4 = coxme(
    build_cox_formula(subject_vars, location_vars, participants_time_varying_lag1_vars,
                      composition_vars, repression_vars, '(1|id)', '(1|last_86)', '(1|republic)'),
    data = periodical_year,ties = 'efron')
)

# Visualize results
sjPlot::tab_model(models_eds,show.se=TRUE,show.ci=FALSE,digits=2,
                  title = 'Alternative measures of team size, 1956-1986 (age scale)',
                  dv.labels = c('M1: Total participants', 'M2: Participants at start',
                                'M3: Participants each year', 'M4: Participants previous year'))

# GOF indicators
lapply(models_eds,performance)

###############################################################################

# COX REGRESSION (CALENDAR TIME, UP TO 1986) ----

# Onset and last by calendar year
periodical_year[, onset_cal       := onset - 1955]
periodical_year[, last_cal        := last_86 - 1955]
# Age of the journal
periodical_year[, journal_age     := last_86 - start] # time-varying: age of journal in each year
periodical_year[, journal_age_log := log2(journal_age + 1)]  # log2(age + 1): per doubling; +1 handles zeros
# Interaction with Journal age (in years) (for calendar-time models)
periodical_year <- periodical_year %>%
  mutate(
    participants_5_age_log = participants_5 * journal_age_log,
    participants_unk_age_log = participants_unk * journal_age_log
  )

build_cox_cal_formula <- function(...) {
  vars <- list(...) %>% compact() %>% unlist()
  formula(str_glue("Surv(onset_cal, last_cal, closing) ~ {paste(vars, collapse = ' + ')}"))
}

# Some variables need (or not) time interactions
age_vars_cal <- c("journal_age_log")
# repression_log cannot go in the model as it is collinear with the hazard function
participants_vars_cal <- c("participants_34", "participants_5", "participants_unk")
participants_vars_int_cal <- c("participants_34", "participants_5", "participants_5_age_log",
                               "participants_unk", "participants_unk_age_log")

# Models (same order of entry as the age-scale sequence, with journal age always
# listed last; no repression, which is collinear with the calendar-time baseline hazard)
models_cal <- list(
  cox1 = coxme(build_cox_cal_formula(1,
                                     '(1|id)','(1|republic)'),
               data = periodical_year, ties = 'efron'),
  cox2 = coxme(build_cox_cal_formula(age_vars_cal,
                                     '(1|id)','(1|republic)'),
               data = periodical_year, ties = 'efron'),
  cox3 = coxme(build_cox_cal_formula(subject_vars, age_vars_cal,
                                     '(1|id)','(1|republic)'),
               data = periodical_year, ties = 'efron'),
  cox4 = coxme(build_cox_cal_formula(subject_vars, location_vars, age_vars_cal,
                                     '(1|id)','(1|republic)'),
               data = periodical_year, ties = 'efron'),
  cox5 = coxme(build_cox_cal_formula(subject_vars, location_vars, participants_vars_cal, age_vars_cal,
                                     '(1|id)','(1|republic)'),
               data = periodical_year, ties = 'efron'),
  # Participants x journal age right after the categories: they capture the
  # non-proportional hazards of the participant categories
  cox6 = coxme(build_cox_cal_formula(subject_vars, location_vars, participants_vars_int_cal, age_vars_cal,
                                     '(1|id)','(1|republic)'),
               data = periodical_year, ties = 'efron'),
  cox7 = coxme(build_cox_cal_formula(subject_vars, location_vars, participants_vars_int_cal,
                                     setdiff(composition_vars, 'prev_samizdat'), age_vars_cal,
                                     '(1|id)','(1|republic)'),
               data = periodical_year, ties = 'efron'),
  cox8 = coxme(build_cox_cal_formula(subject_vars, location_vars, participants_vars_int_cal,
                                     composition_vars, age_vars_cal,
                                     '(1|id)','(1|republic)'),
               data = periodical_year, ties = 'efron')
)

# Visualize results
sjPlot::tab_model(models_cal[2:8], show.se = TRUE, show.ci = FALSE, digits = 2,
                  title = 'Journal closure, 1956-1986 (calendar time, late entry)',
                  dv.labels = c('M2: Journal age', 'M3: + Subjects', 'M4: + Location',
                                'M5: + Participants', 'M6: + Participants x journal age',
                                'M7: + Women, Jews, non-Russians', 'M8: + Prior samizdat'))
models_cal$cox1

# GOF indicators
lapply(models_cal, performance)

# Model assumptions
for (i in transform) { print(cox.zph(models_cal$cox8, transform = i)) }
check_collinearity(models_cal$cox8)

# The last predictors do not show... let's do this manually (as for the age-scale model)
frm_cal <- as.formula(models_cal$cox8$formulaList[[1]])
mf_cal  <- model.frame(frm_cal, data = periodical_year)
mm_cal  <- model.matrix(frm_cal, data = mf_cal)
qr(mm_cal)$rank
ncol(mm_cal)

mm_cal_df <- as.data.frame(mm_cal)
mm_cal_df <- mm_cal_df[, colnames(mm_cal_df) != "(Intercept)", drop = FALSE]

proxy_fit_cal <- lm(rnorm(nrow(mm_cal_df)) ~ ., data = mm_cal_df)
check_collinearity(proxy_fit_cal)

################################################################################

# CLOSING RATE PER CALENDAR YEAR ----

# (events / at-risk), with 95% Wilson confidence intervals
haz_year <- periodical_year_whole[, .(
  at_risk = .N,
  events  = sum(closing)
), by = end][order(end)]
haz_year[, hazard := events / at_risk]
# Wilson CI: more accurate than normal approx near 0
haz_year[, ci_lo := (hazard + qnorm(0.975)^2 / (2 * at_risk) -
                       qnorm(0.975) * sqrt(hazard * (1 - hazard) / at_risk +
                                             qnorm(0.975)^2 / (4 * at_risk^2))) /
           (1 + qnorm(0.975)^2 / at_risk)]
haz_year[, ci_hi := (hazard + qnorm(0.975)^2 / (2 * at_risk) +
                       qnorm(0.975) * sqrt(hazard * (1 - hazard) / at_risk +
                                             qnorm(0.975)^2 / (4 * at_risk^2))) /
           (1 + qnorm(0.975)^2 / at_risk)]

# Events (dashed lines, drawn on the event years) and the periods between them.
# 1966-1979 and 1986-1990 include both end years; the other periods fit around them
event_lines  <- c(1966, 1979, 1986, 1990)
period_breaks <- c(-Inf, 1965, 1979, 1985, 1990, Inf)
period_edges <- c(1955.5, event_lines, 1995.5)   # where the labels are centred: between the lines
period_labels <- c("1956-1965", "1966-1979", "1980-1985", "1986-1990", "1991-1995")

# Pooled closing rate per period (sum of closures / sum of journal-years at risk)
haz_year[, period := cut(end, breaks = period_breaks, labels = period_labels, right = TRUE)]
period_avg <- haz_year[end <= 1995, .(avg_hazard = sum(events) / sum(at_risk)), by = period]
period_avg[, xmid  := (head(period_edges, -1) + tail(period_edges, -1))[as.integer(period)] / 2]
period_avg[, label := sprintf("%s\n%.1f%%", period, avg_hazard * 100)]

p_haz_year <- ggplot(haz_year[end <= 1995], aes(x = end, y = hazard)) +
  # Events
  geom_vline(xintercept = event_lines, linetype = 'dashed', color = 'red3') +
  annotate("text", x = event_lines - .5, y = .95, srt = 90, size = 3, color = "red3", family = "serif",
           label = c("Sinyavsky–Daniel trial (February 1966)",
                     "Soviet–Afghan War commences (December 1979)",
                     "27th Congress of the CPSU (February-March 1986)",
                     "Press Law (June 1990)")) +
  # Pooled closing rate per period, centred between the event lines
  geom_text(data = period_avg, aes(x = xmid, y = 1.12, label = label), inherit.aes = FALSE,
            color = "grey10", size = 3, family = "serif", fontface = "bold.italic", lineheight = 0.9) +
  # Main plot
  geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi), color = 'grey30', linetype = 'dashed', alpha = 1/4) +
  geom_line(color = 'grey30') + geom_point(aes(size = at_risk)) +
  scale_size_continuous(range = c(1, 5), guide = "none") +
  geom_text(aes(label = at_risk), vjust = -2, size = 3, color = "grey10", family = "serif") +
  scale_x_continuous(breaks = seq(1955, 1995, 5), limits = c(1955.5, 1995.5), expand = c(0, 0)) +
  # Room above 100% for the period labels; the axis itself stops at 100%
  scale_y_continuous(labels = percent_format(scale = 100), breaks = seq(0, 1, .25),
                     limits = c(0, 1.2)) +
  labs(x = 'Calendar time', y = '(Wilson CI) hazard probability')

save_tiff("figures/Fig_closing_rate_by_calendar_year.tiff", width = 24, height = 16,
          p_haz_year)

################################################################################

# PERESTROIKA EFFECT ----

# For this effect, we need the journal-year dataset up to 1990: periodical_year_1990
# And extend repression values up to 1990...
repression_ext <- data.table(year = 1988:1990,
                             article_70 = repression[year == 1987,article_70],
                             article_190 = repression[year == 1987,article_190],
                             repression = repression[year == 1987,repression])
repression <- rbind(repression[,-'repression_log'],repression_ext)
# Logged and standardized the variable
repression <- repression %>%
  mutate(repression_log = datawizard::standardize(log(repression)))
repression

# Add all variables needed by the model
periodical_year_1990 <- periodical_year_1990 %>%
  mutate(
    # Entry and exit points for standard model
    onset_eha        = as.numeric(onset - start) + 1,
    last_eha         = as.numeric(last_90  - start) + 1,
    # Entry and exit points when using calendar years
    onset_cal        = onset - 1955,
    last_cal         = last_90 - 1955, 
    closing          = as.integer(as.logical(closing)),
    # Covariates
    participants_34       = if_else(participants_cat == '3-4 participants', 1, 0),
    participants_5        = if_else(participants_cat == '5+ participants',  1, 0),
    participants_unk      = if_else(participants_cat == 'Unknown',     1, 0),
    # Age of the journal
    journal_age      = last_90 - start,
    # Perestroika effect
    perestroika      = factor(ifelse(last_90 >= 1986, 1, 0))
  ) %>%
  left_join(repression, by = c('last_90' = 'year')) %>%
  mutate(
    # Interactions for standard model
    last_eha_log     = log2(last_eha),
    participants_5_t      = participants_5 * last_eha_log,
    participants_unk_t    = participants_unk * last_eha_log,
    perestroika_t    = as.numeric(perestroika == '1') * last_eha_log,
    # Interaction for model with late-entry
    journal_age_log  = log2(journal_age + 1),
    participants_5_age_log = participants_5 * journal_age_log,
    participants_unk_age_log = participants_unk * journal_age_log,
    perestroika_journal_age = as.numeric(perestroika == '1') * journal_age_log
  )

# Soviet republic: first segment of the country field (e.g. "Russia|Moscow" → "Russia")
periodical_year_1990[, republic := sub("\\|.*", "", country)]

# With manual split (age effect before and after perestroika)
periodical_year_1990[, `:=`(
  age_log_pre = journal_age_log * as.numeric(perestroika == '0'),  # age effect before 1986
  age_log_per = journal_age_log * as.numeric(perestroika == '1')   # age effect in 1986-1990
)]

# Perestroika models: first perestroika alone and then its interaction with
# journal age on the age scale, and then the same interaction with late entry
# (calendar time), where perestroika alone is absorbed by the baseline hazard
models_extra <- list(
  # M1: perestroika (age scale)
  cox1 = coxme(build_cox_formula(subject_vars, location_vars, participants_vars, composition_vars,
                                 repression_vars, 'perestroika', '(1|id)',
                                 '(1|last_90)', '(1|republic)'),
               data = periodical_year_1990 ,ties = 'efron'),
  # M2: + perestroika x journal age (age scale)
  cox2 = coxme(build_cox_formula(subject_vars, location_vars, participants_vars, composition_vars,
                                 repression_vars, 'perestroika', 'perestroika_t', '(1|id)',
                                 '(1|last_90)', '(1|republic)'),
               data = periodical_year_1990 ,ties = 'efron'),
  # M3: perestroika x journal age (late entry)
  cox3 = coxme(build_cox_cal_formula(subject_vars, location_vars, participants_vars_int_cal,
                                     composition_vars, age_vars_cal, 'perestroika_journal_age',
                                     '(1|id)', '(1|republic)'),
               data = periodical_year_1990, ties = 'efron'),
  # M3b: the same, written as the age effect before and after 1986 (late entry)
  cox3b = coxme(build_cox_cal_formula(subject_vars, location_vars, participants_vars_int_cal,
                                      composition_vars, 'age_log_pre', 'age_log_per',
                                      '(1|id)', '(1|republic)'),
                data = periodical_year_1990, ties = 'efron')
)

# Visualize results
sjPlot::tab_model(models_extra, show.se = TRUE, show.ci = FALSE, digits = 2,
                  title = 'Perestroika effect on journal closure, 1956-1990',
                  dv.labels = c('M1: Perestroika (age scale)',
                                'M2: + Perestroika x age (age scale)',
                                'M3: Perestroika x age (late entry)',
                                'M3b: Age effect before/after 1986 (late entry)'))

# GOF indicators
lapply(models_extra, performance)

# Model assumptions
for (i in transform) { print(cox.zph(models_extra$cox1, transform = i)) }
for (i in transform) { print(cox.zph(models_extra$cox2, transform = i)) }
for (i in transform) { print(cox.zph(models_extra$cox3, transform = i)) }
for (i in transform) { print(cox.zph(models_extra$cox3b, transform = i)) }
check_collinearity(models_extra$cox1)
check_collinearity(models_extra$cox2)
check_collinearity(models_extra$cox3)
check_collinearity(models_extra$cox3b)

################################################################################

# DIAGNOSTICS FOR THE PERESTROIKA MODEL (models_extra$cox2, age scale) ----
# (PH tests and VIF from check_collinearity() for all four models are above)

# Multi-collinearity: the last predictors do not show... let's do this manually
frm_per <- as.formula(models_extra$cox2$formulaList[[1]])
mf_per  <- model.frame(frm_per, data = periodical_year_1990)
mm_per  <- model.matrix(frm_per, data = mf_per)
qr(mm_per)$rank
ncol(mm_per)

mm_per_df <- as.data.frame(mm_per)
mm_per_df <- mm_per_df[, colnames(mm_per_df) != "(Intercept)", drop = FALSE]

proxy_fit_per <- lm(rnorm(nrow(mm_per_df)) ~ ., data = mm_per_df)
check_collinearity(proxy_fit_per)

# Inspect random effects
# Function to check random effects
check_coxme_random <- function(model_obj, model_name = "Model") {
  # 1. Extract Random Effects
  re <- ranef(model_obj)
  re_journ    <- re$id       # journal ID
  re_year     <- re$last     # year
  re_republic <- re$republic # Soviet republic
  
  # 2. Sort from most negative (left) to most positive (right)
  re_journ_sorted    <- sort(re_journ)
  re_year_sorted     <- sort(re_year)
  re_republic_sorted <- sort(re_republic)
  
  # 3. Q-Q Plots exported as TIFF (1 row x 3 columns)
  # (base graphics: the file is closed even if drawing fails)
  tiff(filename = "figures/Fig_diagnostic_QQ.tiff",
       width = 33, height = 12, units = "cm",
       compression = "lzw", bg = "white", res = 1000)
  tryCatch({
    par(mfrow = c(1, 3))
    qqnorm(re_journ,    main = "Random Effects: Journal");  qqline(re_journ,    col = "red")
    qqnorm(re_year,     main = "Random Effects: Year");     qqline(re_year,     col = "red")
    qqnorm(re_republic, main = "Random Effects: Country"); qqline(re_republic, col = "red")
  }, finally = dev.off())
  
  # 4. Build data frames for ggplot2 dotplots
  # Journal titles instead of IDs on the axis (every 6th journal, to keep it legible)
  n_journ  <- length(re_journ_sorted)
  id_title <- setNames(periodicals$title, periodicals$id)
  titles   <- coalesce(unname(id_title[names(re_journ_sorted)]), names(re_journ_sorted))
  df_journ <- data.frame(
    id    = factor(names(re_journ_sorted), levels = names(re_journ_sorted)),
    value = as.numeric(re_journ_sorted),
    label = ifelse(seq_len(n_journ) %% 6 == 0, titles, "")
  )
  
  df_year <- data.frame(
    id    = factor(names(re_year_sorted), levels = names(re_year_sorted)),
    value = as.numeric(re_year_sorted)
  )
  
  df_republic <- data.frame(
    id    = factor(names(re_republic_sorted), levels = names(re_republic_sorted)),
    value = as.numeric(re_republic_sorted)
  )
  
  # 5. Build main journal dotplot
  p1 <- ggplot(df_journ, aes(x = value, y = id)) +
    geom_point(size = 1) +
    geom_vline(xintercept = 0, col = "red", lty = 2, lwd = 0.5) +
    scale_y_discrete(labels = df_journ$label) +
    labs(title = "Journal Effects", x = "Random Effect", y = NULL) +
    theme_paper
  
  # 8. Build year dotplot
  p2 <- ggplot(df_year, aes(x = value, y = id)) +
    geom_point(size = 1) +
    geom_vline(xintercept = 0, col = "red", lty = 2, lwd = 0.5) +
    labs(title = "Year Effects", x = "Random Effect", y = NULL) +
    theme_paper
  
  # 9. Build republic dotplot (few levels — no zoom needed)
  p3 <- ggplot(df_republic, aes(x = value, y = id)) +
    geom_point(size = 2) +
    geom_vline(xintercept = 0, col = "red", lty = 2, lwd = 0.5) +
    labs(title = "Country Effects", x = "Random Effect", y = NULL) +
    theme_paper
  
  # 10. Combine all three panels and export
  combined <- p1 | p2 | p3
  
  save_tiff("figures/Fig_diagnostic_dotplot.tiff", combined, width = 38, height = 15)
  
  # 11. Also print to screen
  print(combined)
}

# Run function
check_coxme_random(models_extra$cox2, model_name = "cox2")

# SEE RESIDUALS FOR EFFECTS THAT NEED TIME-INTERACTIONS ----

# Function to create plot
create_time_interaction_plot <- function(data = fit_ident, raw = raw, ref_lines = ref_lines, title = 'Plot title') {
  plot <- ggplot(data, aes(x = t, y = fit)) +
    geom_jitter(data = raw, aes(x = time, y = y), shape = 'O', alpha = 0.75, width = .05) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), fill = "grey", alpha = .5, col = "grey40", lty = 2) +
    geom_line(alpha = 0.5) +
    geom_hline(data = ref_lines, aes(yintercept = yintercept, linetype = label, color = label)) +
    scale_linetype_manual(values = c("Null effect" = "dashed", "Estimated effect" = "solid")) +
    scale_color_manual(values = c("Null effect" = "red","Estimated effect" = "blue")) +
    labs(x="Journal age (in years)", y="Smoothed scaled Schoenfeld residuals", 
         title = title, linetype = NULL, color = NULL)
  return(plot)
}

# Schoenfeld residuals for the three non-proportional effects. Each panel comes
# from models_extra$cox2 without that effect's time interaction (the other two
# interactions stay in)
cox2_vars <- c(subject_vars, location_vars, participants_vars, composition_vars,
               repression_vars, 'perestroika', 'perestroika_t')

schoenfeld_panel <- function(drop_term, zph_term, coef_name, title) {
  model <- coxme(build_cox_formula(setdiff(cox2_vars, drop_term),
                                   '(1|id)', '(1|last_90)', '(1|republic)'),
                 data = periodical_year_1990, ties = 'efron')
  zph <- cox.zph(model, transform = "identity")
  ph  <- zph[which(rownames(zph$table) %in% zph_term)]  # behaviour across time
  raw <- data.table(time = ph$time, y = as.vector(ph$y)) # raw points
  fit <- lm(ph$y ~ ns(ph$x, df = 2))                     # natural splines to smooth the residuals
  fit <- as.data.frame(predict.lm(fit, interval = "confidence")) %>% mutate(t = ph$x)
  ref <- data.table(yintercept = c(0, fixef(model)[coef_name]),
                    label = c("Null effect", "Estimated effect"))
  create_time_interaction_plot(fit, raw, ref, title = title)
}

time_int <- list(
  schoenfeld_panel('participants_5_t',   'participants_5',   'participants_5',
                   '5+ participants'),
  schoenfeld_panel('participants_unk_t', 'participants_unk', 'participants_unk',
                   'Unknown number of participants'),
  # perestroika is a factor: cox.zph names the term 'perestroika', the coefficient is 'perestroika1'
  schoenfeld_panel('perestroika_t', c('perestroika', 'perestroika1'), 'perestroika1',
                   'Liberalization (1986-1990)')
)
time_int[[2]] <- time_int[[2]] + labs(y = "")
time_int[[3]] <- time_int[[3]] + labs(y = "")

save_tiff("figures/Fig_schoenfeld_residuals_participants_liberalization.tiff", width = 24, height = 14,
          ggarrange(plotlist = time_int, nrow = 1, ncol = 3, common.legend = TRUE))

################################################################################

# MARGINAL EFFECTS OF JOURNAL AGE (cox2) ----

# Marginal effect plot: Perestroika × process-time interaction (cox2)
# Combined log-HR of perestroika at years-of-activity t: β1 + β2·log2(t)
b_per <- coef(models_extra$cox2)['perestroika1']
b_t   <- coef(models_extra$cox2)['perestroika_t']
V_per <- vcov(models_extra$cox2)[c('perestroika1','perestroika_t'),
                                 c('perestroika1','perestroika_t')]

observed <- periodical_year_1990[last_90 %in% 1986:1990]$last_eha

# smooth curve
t_seq  <- seq(1, max(observed), length.out = 1000)
log_t  <- log2(t_seq)
lc     <- b_per + b_t * log_t
grad   <- cbind(1, log_t)
se_lc  <- sqrt(rowSums((grad %*% V_per) * grad))
df_per <- data.table(t = t_seq, hr = exp(lc),
                     lo = exp(lc - 1.96 * se_lc),
                     hi = exp(lc + 1.96 * se_lc))
df_per[, sig := lo > 1 | hi < 1]   # significant in either direction

# integer years only, for the points
t_int  <- 1:max(observed)
log_ti <- log2(t_int)
lc_i   <- b_per + b_t * log_ti
grad_i <- cbind(1, log_ti)
se_i   <- sqrt(rowSums((grad_i %*% V_per) * grad_i))
df_int <- data.table(t = t_int, hr = exp(lc_i),
                     lo = exp(lc_i - 1.96 * se_i),
                     hi = exp(lc_i + 1.96 * se_i))
df_int[, sig := lo > 1 | hi < 1]   # significant in either direction

p_perestroika <- ggplot(df_per, aes(x = t, y = hr, fill = sig, color = sig)) +
  geom_hline(yintercept = 1, linetype = 'dashed', color = 'red3') +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.4, linetype = 'dashed') +
  geom_line() +
  geom_point(data = df_int, aes(x = t, y = hr, color = sig),
             inherit.aes = FALSE, size = 1.8) +
  scale_y_log10() +
  scale_color_manual(values = c(`TRUE` = 'darkgreen', `FALSE` = 'chocolate4'),
                     labels = c(`TRUE` = 'Significant', `FALSE` = 'Not significant'),
                     name = NULL) +
  scale_fill_manual(values = c(`TRUE` = 'forestgreen', `FALSE` = 'chocolate'),
                    labels = c(`TRUE` = 'Significant', `FALSE` = 'Not significant'),
                    name = NULL) +
  labs(title = 'Liberalization effect by journal age',
       subtitle = 'Age scale (Model 2): liberalization + liberalization x log2(age + 1)',
       x = 'Journal age (in years)', y = 'Hazard ratio (1986-1990 vs. Before 1986)',
       caption = 'Log scale. Shaded band: 95% CI (delta method)') +
  theme(legend.position = c(0.15, 0.85))

# (exported together with the next figure, side by side)

################################################################################

# MARGINAL EFFECT OF JOURNAL AGE BY PERIOD (cox3b) ----

# Age effect within each period, taken directly from the split coefficients,
# plus a test of whether they differ (= perestroika_journal_age in cox3)
get_age_by_period <- function(model, model_label,
                              nm_pre = "age_log_pre", nm_per = "age_log_per",
                              scale  = 1,        # age is already log2(age + 1): HR per doubling
                              per_labels = c("Before 1986", "1986-1990")) {
  b <- fixef(model)
  V <- as.matrix(vcov(model))
  dimnames(V) <- list(names(b), names(b))
  
  # Period-specific estimates
  est_df <- purrr::map_dfr(c(nm_pre, nm_per), function(nm) {
    lp <- b[nm] * scale
    se <- sqrt(V[nm, nm]) * scale
    tibble(term      = nm,
           HR        = exp(lp),
           conf.low  = exp(lp - 1.96 * se),
           conf.high = exp(lp + 1.96 * se),
           p         = 2 * pnorm(-abs(lp / se)))
  }) %>%
    mutate(period = factor(term, levels = c(nm_pre, nm_per), labels = per_labels),
           model  = model_label)
  
  # Test of the difference between periods (uses the covariance between the two slopes)
  L <- setNames(numeric(length(b)), names(b))
  L[nm_per] <- 1; L[nm_pre] <- -1
  d    <- sum(L * b) * scale
  se_d <- sqrt(drop(t(L) %*% V %*% L)) * scale
  p_d  <- 2 * pnorm(-abs(d / se_d))
  
  test <- tibble(model     = model_label,
                 ratio_HR  = exp(d),
                 conf.low  = exp(d - 1.96 * se_d),
                 conf.high = exp(d + 1.96 * se_d),
                 p         = p_d,
                 label = sprintf("Ratio of HRs = %.2f [%.2f, %.2f]\n%s",
                                 exp(d), exp(d - 1.96 * se_d), exp(d + 1.96 * se_d),
                                 ifelse(p_d < .001, "p < .001", sprintf("p = %.3f", p_d))))
  
  list(est = est_df, test = test)
}

age_res <- list(
  get_age_by_period(models_extra$cox3b, "Calendar-time scale (late-entry)")
  # To add the discrete-time age-scale check as a second panel:
  # , get_age_by_period(dt1c, "Age scale (discrete time)", nm_pre = "eha_log_pre", nm_per = "eha_log_per")
)

age_df  <- bind_rows(lapply(age_res, `[[`, "est"))
age_tst <- bind_rows(lapply(age_res, `[[`, "test"))
age_df
age_tst

# Bracket position: just above the highest upper CI in each facet
bracket_age <- age_df %>%
  group_by(model) %>%
  summarise(y = max(conf.high, na.rm = TRUE) * 1.15, .groups = "drop") %>%
  left_join(age_tst %>% select(model, label), by = "model")

p_age_period <- ggplot(age_df, aes(x = period, y = HR)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
  geom_errorbar(aes(ymin = conf.low, ymax = conf.high), width = 0.12) +
  geom_point(size = 3, shape = 21, fill = "grey30", color = "grey10") +
  # comparison bracket
  geom_segment(data = bracket_age, aes(x = 1, xend = 2, y = y, yend = y),
               inherit.aes = FALSE, linewidth = 0.4) +
  geom_segment(data = bracket_age, aes(x = 1, xend = 1, y = y, yend = y / 1.05),
               inherit.aes = FALSE, linewidth = 0.4) +
  geom_segment(data = bracket_age, aes(x = 2, xend = 2, y = y, yend = y / 1.05),
               inherit.aes = FALSE, linewidth = 0.4) +
  geom_text(data = bracket_age, aes(x = 1.5, y = y * 1.08, label = label),
            inherit.aes = FALSE, size = 3.25, vjust = 0, lineheight = 0.9, family = 'serif') +
  scale_y_log10(expand = expansion(mult = c(0.05, 0.25))) +
  labs(title = 'Journal age effect before and after 1986',
       subtitle = 'Calendar time with late entry (Model 3b)',
       x = NULL, y = "HR per doubling of journal age (95% CI)")

# Both figures side by side: (A) the perestroika effect at each journal age,
# age scale; (B) the age effect in each period, calendar time with late entry
save_tiff("figures/Fig_perestroika_and_journal_age.tiff", width = 26, height = 11,
          ggarrange(p_perestroika, p_age_period, labels = c('A', 'B'),
                    ncol = 2, widths = c(1.5, 1)))

################################################################################

# IS THE PERESTROIKA CHANGE IN THE AGE EFFECT REAL? ----
# Two checks on the calendar-time models (as models_extra$cox3 / cox3b):
#   (A) Age or cohort? Under perestroika the risk set only contains journals
#       founded up to 1986, so within each year an older journal is also an
#       earlier-founded one. We compare the perestroika x age interaction with a
#       perestroika x cohort interaction, and with both together.
#   (B) Is 1986 special? The age effect estimated period by period, and placebo
#       breakpoints (the same model with the break moved to other years).
# Uses periodical_year_1990 as prepared in the PERESTROIKA EFFECT section.

# Same controls as models_extra$cox3 / cox3b
cal_controls <- c(subject_vars, location_vars, participants_vars_int_cal, composition_vars)
cal_re       <- c('(1|id)', '(1|republic)')

# Coefficient and HR with 95% CI (age terms are already per doubling: log2 scale)
hr_row <- function(model, term, scale = 1) {
  b <- fixef(model); V <- as.matrix(vcov(model)); dimnames(V) <- list(names(b), names(b))
  est <- b[term] * scale; se <- sqrt(V[term, term]) * scale
  data.table(term = term, HR = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se),
             p = 2 * pnorm(-abs(est / se)))
}

# ------------------------------------------------------------------------------
# (A) AGE OR COHORT? ----
# ------------------------------------------------------------------------------

# Where is there variation to separate them? Journal-years and closures in
# 1986-1990 by cohort and age. Age and cohort can only be told apart where a
# cohort row spreads over several age columns.
periodical_year_1990[, age_band := cut(journal_age, c(-Inf, 2, 5, 9, Inf),
                                       labels = c('0-2', '3-5', '6-9', '10+'))]
periodical_year_1990[last_90 >= 1986, table(cohort, age_band)]                 # journal-years
periodical_year_1990[last_90 >= 1986 & closing == 1, table(cohort, age_band)]  # closures

# Cohort variables: founded up to 1980 ('old guard', up to and during the 1979-80
# crackdown on the unofficial intelligentsia) vs 1981-1986, and founding year
# in decades as a continuous alternative (centered at 1980; the centering year
# does not change the A4 results, only the meaning of the founding_dec main effect)
periodical_year_1990[, old_guard := as.numeric(start <= 1980)]
periodical_year_1990[last_90 >= 1986, table(old_guard, age_band)]                 # journal-years
periodical_year_1990[last_90 >= 1986 & closing == 1, table(old_guard, age_band)]  # closures
periodical_year_1990[, founding_dec := (start - 1980) / 10]
periodical_year_1990[, perestroika_old_guard    := as.numeric(perestroika == '1') * old_guard]
periodical_year_1990[, perestroika_founding_dec := as.numeric(perestroika == '1') * founding_dec]

models_apc <- list(
  # A1: perestroika x age (= models_extra$cox3)
  age          = coxme(build_cox_cal_formula(cal_controls, 'journal_age_log',
                                             'perestroika_journal_age', cal_re),
                       data = periodical_year_1990, ties = 'efron'),
  # A2: perestroika x cohort (old guard), instead of x age
  cohort       = coxme(build_cox_cal_formula(cal_controls, 'old_guard', 'perestroika_old_guard',
                                             'journal_age_log', cal_re),
                       data = periodical_year_1990, ties = 'efron'),
  # A3: both interactions together
  age_cohort   = coxme(build_cox_cal_formula(cal_controls, 'old_guard', 'perestroika_old_guard',
                                             'journal_age_log', 'perestroika_journal_age', cal_re),
                       data = periodical_year_1990, ties = 'efron'),
  # A4: as A3, with founding year as a continuous variable
  age_founding = coxme(build_cox_cal_formula(cal_controls, 'founding_dec', 'perestroika_founding_dec',
                                             'journal_age_log', 'perestroika_journal_age', cal_re),
                       data = periodical_year_1990, ties = 'efron')
)

# View models
sjPlot::tab_model(models_apc, show.se = TRUE, show.ci = FALSE, digits = 2,
                  title = 'Age or cohort? Perestroika interactions, 1956-1990 (late entry)',
                  dv.labels = c('A1: Perestroika x age', 'A2: Perestroika x old guard',
                                'A3: Both interactions', 'A4: Age + founding year (continuous)'))

# Key coefficients side by side. Age terms are per doubling of journal age
# (log2 scale); the other terms per unit
apc_terms <- c('journal_age_log', 'perestroika_journal_age', 'old_guard', 'perestroika_old_guard',
               'founding_dec', 'perestroika_founding_dec')
age_terms <- c('journal_age_log', 'perestroika_journal_age')
apc_table <- rbindlist(lapply(names(models_apc), function(m) {
  terms <- intersect(apc_terms, names(fixef(models_apc[[m]])))
  cbind(model = m, rbindlist(lapply(terms, function(tm)
    hr_row(models_apc[[m]], tm))))
}))
apc_table[, `:=`(HR = round(HR, 2), lo = round(lo, 2), hi = round(hi, 2), p = round(p, 3))]
apc_table

# Fit: which interaction describes the data better? (integrated log-likelihood;
# higher is better. A2 has one parameter more than A1, the cohort main effect)
sapply(models_apc, function(m) m$loglik['Integrated'])
# Does each interaction add anything once the other is in the model?
anova(models_apc$cohort, models_apc$age_cohort) # adding perestroika x age to the cohort model
anova(models_apc$age,    models_apc$age_cohort) # adding perestroika x cohort to the age model
# Reading: if perestroika x age stays clear in A3/A4 while perestroika x cohort
# does not, the change is about age. If it is the other way round, it is about
# the older cohorts (the 'old guard'). If both shrink, the data cannot tell
# them apart and the result should be reported as an age/cohort change.

# Did the old guard became more vulnerable under Perestroika
b <- fixef(models_apc$cohort); V <- as.matrix(vcov(models_apc$cohort)); dimnames(V) <- list(names(b), names(b))
nm  <- c('old_guard', 'perestroika_old_guard')
est <- sum(b[nm]); se <- sqrt(sum(V[nm, nm]))
round(c(HR = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se), p = 2 * pnorm(-abs(est / se))), 3)

# ------------------------------------------------------------------------------
# (B1) AGE EFFECT PERIOD BY PERIOD (EVENT-STUDY STYLE) ----
# ------------------------------------------------------------------------------

# One age slope per calendar period instead of a single before/after split. If
# perestroika changed things, the slopes should be stable up to 1985 and change
# from approx 1986 on; a gradual drift from earlier years would point to a
# trend instead.
period_breaks <- c(-Inf, 1965, 1969, 1974, 1979, 1982, 1985, 1987, 1990)
period_labels <- c('Up to 1965', '1966-1969', '1970-1974', '1975-1979', '1980-1982', '1983-1985',
                   '1986-1987', '1988-1990')
periodical_year_1990[, cal_period := cut(last_90, period_breaks, labels = period_labels)]
# Closures and journal-years per period (periods with few closures give wide CIs)
periodical_year_1990[, .(journal_years = .N, closures = sum(closing)), by = cal_period][order(cal_period)]

age_period_terms <- paste0('age_log_p', seq_along(period_labels))
for (k in seq_along(period_labels)) {
  set(periodical_year_1990, j = age_period_terms[k],
      value = periodical_year_1990$journal_age_log * (as.integer(periodical_year_1990$cal_period) == k))
}
model_age_periods <- coxme(build_cox_cal_formula(cal_controls, age_period_terms, cal_re),
                           data = periodical_year_1990, ties = 'efron')

age_by_period <- rbindlist(lapply(age_period_terms, function(tm) hr_row(model_age_periods, tm)))
age_by_period[, period := factor(period_labels, levels = period_labels)]
age_by_period

p_age_periods <- ggplot(age_by_period, aes(x = period, y = HR)) +
  geom_hline(yintercept = 1, linetype = 'dashed', color = 'red3') +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, color = 'grey30') +
  geom_point(shape = 21, size = 3, fill = 'grey30') +
  geom_vline(xintercept = 6.5, linetype = 'dotted', color = 'grey40') + # between 1983-85 and 1986-87
  scale_y_log10() +
  labs(x = 'Calendar period', y = 'HR per doubling of journal age (95% CI)')

# ------------------------------------------------------------------------------
# (B2) PLACEBO BREAKPOINTS ----
# ------------------------------------------------------------------------------

# The same split of the age effect as cox3b (before / after a break), with the
# break moved from 1970 to 1990. If 1986 marks a real change, the difference
# between the two age slopes should peak at (or near) 1986, and be small for
# breaks well before it.
break_years <- 1970:1990
placebo <- rbindlist(lapply(break_years, function(by) {
  d <- copy(periodical_year_1990)
  d[, post := as.numeric(last_90 >= by)]
  d[, `:=`(age_log_before = journal_age_log * (1 - post),
           age_log_after  = journal_age_log * post)]
  # (no main effect of 'post': in calendar time it is absorbed by the baseline hazard)
  fit <- coxme(build_cox_cal_formula(cal_controls, 'age_log_before', 'age_log_after', cal_re),
               data = d, ties = 'efron')
  # Age slopes before and after the break (HR per doubling of age), and the
  # ratio after/before with its 95% and 99% CIs (uses the covariance of the two slopes)
  b <- fixef(fit); V <- as.matrix(vcov(fit)); dimnames(V) <- list(names(b), names(b))
  nm <- c('age_log_before', 'age_log_after')
  d_est <- (b[nm[2]] - b[nm[1]])
  d_se  <- sqrt(V[nm[2], nm[2]] + V[nm[1], nm[1]] - 2 * V[nm[1], nm[2]])
  data.table(break_year   = by,
             events_after = d[post == 1, sum(closing)],
             hr_before    = exp(b[nm[1]]), hr_after = exp(b[nm[2]]),
             ratio        = exp(d_est),
             lo           = exp(d_est - qnorm(0.975) * d_se), hi   = exp(d_est + qnorm(0.975) * d_se),
             lo99         = exp(d_est - qnorm(0.995) * d_se), hi99 = exp(d_est + qnorm(0.995) * d_se),
             p            = 2 * pnorm(-abs(d_est / d_se)),
             loglik       = fit$loglik['Integrated'])
}))
placebo[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)]

p_placebo <- ggplot(placebo, aes(x = break_year, y = ratio)) +
  geom_hline(yintercept = 1, linetype = 'dashed', color = 'red3') +
  geom_vline(xintercept = 1986 - .5, linetype = 'dotted', color = 'grey40') +
  geom_linerange(aes(ymin = lo99, ymax = hi99), linewidth = 0.4, color = 'grey30') +  # 99% CI
  geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 1.6, color = 'grey30') +      # 95% CI
  geom_point(aes(fill = break_year == 1986), shape = 21, size = 3) +
  scale_fill_manual(values = c(`TRUE` = 'grey10', `FALSE` = 'white'), guide = 'none') +
  geom_text(aes(y = hi99, label = events_after), vjust = -0.6, size = 3, family = 'serif') +
  scale_y_log10() +
  scale_x_continuous(breaks = break_years) +
  labs(x = 'Year of the break', y = 'Ratio of age effects, after vs. before',
       caption = paste('Thick bars: 95% CI; thin lines: 99% CI. Numbers: closures after the break.',
                       'Filled point: the actual break (1986).')) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

# Both checks in one figure: (A) age effect period by period, (B) placebo breakpoints
save_tiff("figures/Fig_age_effect_periods_and_placebo.tiff", width = 18, height = 25,
          ggarrange(p_age_periods, p_placebo, labels = c('A', 'B'), nrow = 2))

# Clean up the helper columns
periodical_year_1990[, c('age_band', 'old_guard', 'founding_dec', 'perestroika_old_guard',
                         'perestroika_founding_dec', 'cal_period', age_period_terms) := NULL]

################################################################################

# ROBUSTNESS: ENTITIES (JOURNALS MERGED WITH THEIR SUCCESSORS) ----
# The key perestroika models refitted on the entity-year data from script (2),
# Part 7b: a journal and the journals it continued as count as one unit, with
# random effects by entity. Same specifications as:
#   - models_extra$cox2  : perestroika x journal age, age scale
#   - models_extra$cox3  : perestroika x journal age, calendar time (late entry)
#   - models_extra$cox3b : age effect before and after 1986, calendar time
#   - models_apc$cohort  : perestroika x old guard (founded up to 1980), calendar time
# plus Model 3 with the successor stage added (has the entity already been
# transformed in that year?), only to see its effect.
# Prior samizdat in these data counts experience from OTHER entities only.
stopifnot('Entity data not found: re-run script (2) with Part 7b' =
            exists('periodical_year_1990_entities'))

# Same variables as periodical_year_1990 (PERESTROIKA EFFECT section)
py90_ent <- as.data.table(periodical_year_1990_entities) %>%
  mutate(
    onset_eha        = as.numeric(onset - start) + 1,
    last_eha         = as.numeric(last_90  - start) + 1,
    onset_cal        = onset - 1955,
    last_cal         = last_90 - 1955,
    closing          = as.integer(as.logical(closing)),
    participants_34  = if_else(participants_cat == '3-4 participants', 1, 0),
    participants_5   = if_else(participants_cat == '5+ participants',  1, 0),
    participants_unk = if_else(participants_cat == 'Unknown',          1, 0),
    journal_age      = last_90 - start,
    perestroika      = factor(ifelse(last_90 >= 1986, 1, 0))
  ) %>%
  left_join(repression, by = c('last_90' = 'year')) %>%
  mutate(
    last_eha_log             = log2(last_eha),
    participants_5_t         = participants_5 * last_eha_log,
    participants_unk_t       = participants_unk * last_eha_log,
    perestroika_t            = as.numeric(perestroika == '1') * last_eha_log,
    journal_age_log          = log2(journal_age + 1),
    participants_5_age_log   = participants_5 * journal_age_log,
    participants_unk_age_log = participants_unk * journal_age_log,
    perestroika_journal_age  = as.numeric(perestroika == '1') * journal_age_log
  ) %>%
  as.data.table()
py90_ent[, republic := sub("\\|.*", "", country)]
py90_ent[, `:=`(age_log_pre = journal_age_log * as.numeric(perestroika == '0'),
                age_log_per = journal_age_log * as.numeric(perestroika == '1'))]
py90_ent[, old_guard := as.numeric(start <= 1980)]
py90_ent[, perestroika_old_guard := as.numeric(perestroika == '1') * old_guard]

# Units and closures: journals vs entities
c(journals = uniqueN(periodical_year_1990$id), entities = uniqueN(py90_ent$id))
c(journal_closures = sum(periodical_year_1990$closing), entity_closures = sum(py90_ent$closing))

ent_re_age <- c('(1|entity_id)', '(1|last_90)', '(1|republic)')
ent_re_cal <- c('(1|entity_id)', '(1|republic)')

models_ent <- list(
  cox1      = coxme(build_cox_formula(subject_vars, location_vars, participants_vars,
                                      composition_vars, repression_vars, 'perestroika',
                                      ent_re_age),
                    data = py90_ent, ties = 'efron'),
  cox2      = coxme(build_cox_formula(subject_vars, location_vars, participants_vars,
                                      composition_vars, repression_vars, 'perestroika',
                                      'perestroika_t', ent_re_age),
                    data = py90_ent, ties = 'efron'),
  cox3      = coxme(build_cox_cal_formula(subject_vars, location_vars, participants_vars_int_cal,
                                          composition_vars, age_vars_cal,
                                          'perestroika_journal_age', ent_re_cal),
                    data = py90_ent, ties = 'efron'),
  cox3b     = coxme(build_cox_cal_formula(subject_vars, location_vars, participants_vars_int_cal,
                                          composition_vars, 'age_log_pre', 'age_log_per',
                                          ent_re_cal),
                    data = py90_ent, ties = 'efron'),
  old_guard = coxme(build_cox_cal_formula(cal_controls, 'old_guard', 'perestroika_old_guard',
                                          'journal_age_log', ent_re_cal),
                    data = py90_ent, ties = 'efron'),
  # Model 3 + successor stage (time-varying: original form vs. after a transformation)
  cox3_succ = coxme(build_cox_cal_formula(subject_vars, location_vars, participants_vars_int_cal,
                                          composition_vars, 'successor_phase', age_vars_cal,
                                          'perestroika_journal_age', ent_re_cal),
                    data = py90_ent, ties = 'efron')
)

# Visualize results
sjPlot::tab_model(models_ent, show.se = TRUE, show.ci = FALSE, digits = 2,
                  title = 'Robustness: entities (journals merged with their successors), 1956-1990',
                  dv.labels = c('M1: Perestroika',
                                'M2: Perestroika x age (age scale)',
                                'M3: Perestroika x age (late entry)',
                                'M3b: Age effect before/after 1986 (late entry)',
                                'Perestroika x old guard (late entry)',
                                'M3 + successor stage (late entry)'))

# Effect of the successor stage, and whether adding it changes the
# perestroika x age interaction (compare with Model 3 above)
py90_ent[, table(successor_phase, closing)] # entity-years and closures by stage
rbind(hr_row(models_ent$cox3_succ, 'successor_phaseSuccessor'),
      hr_row(models_ent$cox3,      'perestroika_journal_age'),
      hr_row(models_ent$cox3_succ, 'perestroika_journal_age'))

# Journals vs entities, key terms side by side. Age terms per doubling of
# journal age (log2 scale); perestroika and old guard terms per unit
combined_hr <- function(model, terms) {   # sum of coefficients, e.g. the old guard after 1986
  b <- fixef(model); V <- as.matrix(vcov(model)); dimnames(V) <- list(names(b), names(b))
  est <- sum(b[terms]); se <- sqrt(sum(V[terms, terms]))
  data.table(term = paste(terms, collapse = ' + '), HR = exp(est),
             lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se), p = 2 * pnorm(-abs(est / se)))
}
age_scaled <- c('perestroika_t', 'journal_age_log', 'perestroika_journal_age', 'age_log_pre', 'age_log_per')
comparison <- list(
  'Age scale (Model 2)'        = list(journal = models_extra$cox2, entity = models_ent$cox2,
                                      terms = c('perestroika1', 'perestroika_t')),
  'Late entry (Model 3)'       = list(journal = models_extra$cox3, entity = models_ent$cox3,
                                      terms = c('journal_age_log', 'perestroika_journal_age')),
  'Late entry, split (3b)'     = list(journal = models_extra$cox3b, entity = models_ent$cox3b,
                                      terms = c('age_log_pre', 'age_log_per')),
  'Old guard (late entry)'     = list(journal = models_apc$cohort, entity = models_ent$old_guard,
                                      terms = c('old_guard', 'perestroika_old_guard'))
)
journal_vs_entity <- rbindlist(lapply(names(comparison), function(spec) {
  cmp <- comparison[[spec]]
  rbindlist(lapply(c('journal', 'entity'), function(unit) {
    rows <- rbindlist(lapply(cmp$terms, function(tm)
      hr_row(cmp[[unit]], tm)))
    # For the old guard, also its effect after 1986 (main effect + interaction)
    if (spec == 'Old guard (late entry)') rows <- rbind(rows, combined_hr(cmp[[unit]], cmp$terms))
    cbind(spec = spec, unit = unit, rows)
  }))
}))
journal_vs_entity[, `:=`(HR = round(HR, 2), lo = round(lo, 2), hi = round(hi, 2), p = round(p, 3))]
journal_vs_entity[order(spec, term, unit)]

################################################################################

# SUBJECTS OF ACTIVE JOURNALS OVER TIME ----
# Did the composition of samizdat change over time? Share of the journals
# active each year that cover each subject (a journal can cover several).
# Uses periodical_year_whole: one row per journal and active year (known end years).

# Art & Literature flag (the other subjects already exist)
periodical_year_whole[, literature := factor(str_detect(subject, 'Art|Literature'),
                                             levels = c(FALSE, TRUE), labels = c('Else', 'Art/Literature'))]

# Active journals (N) and journals per subject, by year
topics <- c('politics', 'religion', 'minorities', 'culture', 'music', 'literature')
topics_wide <- periodical_year_whole[, c(.(N = .N), lapply(.SD, function(x) sum(x != 'Else'))),
                                     by = end, .SDcols = topics]
topics_long <- melt(topics_wide, id.vars = c('end', 'N'),
                    variable.name = 'topics', value.name = 'N_topic')
topics_long[, topics := factor(topics,
                               levels = c('politics', 'religion', 'minorities', 'culture', 'music', 'literature'),
                               labels = c('Rights/Politics', 'Religion/Philosophy', 'Minorities',
                                          'National culture/History', 'Music', 'Art/Literature'))]

topic_colors <- c(
  'Rights/Politics'          = brewer.pal(3, 'Reds')[3],
  'Religion/Philosophy'      = brewer.pal(3, 'Oranges')[2],
  'Minorities'               = brewer.pal(3, 'Purples')[3],
  'National culture/History' = 'grey40',
  'Music'                    = brewer.pal(3, 'Greens')[3],
  'Art/Literature'           = brewer.pal(3, 'Blues')[3]
)

# Same events as the closing-rate figure, with the lines on the event years
event_lines <- c(1966, 1979, 1986, 1990)
p_topics <- ggplot(topics_long[end %in% 1956:1992],
                   aes(x = end, y = N_topic / N * 100, color = topics)) +
  geom_vline(xintercept = event_lines, linetype = 'dashed', color = 'red3') +
  annotate("text", x = event_lines - .5, y = 90, srt = 90, size = 3, color = "red3", family = "serif",
           label = c("Sinyavsky–Daniel trial (February 1966)",
                     "Soviet–Afghan War commences (December 1979)",
                     "27th Congress of the CPSU (February-March 1986)",
                     "Press Law (June 1990)")) +
  geom_line(alpha = .75) + geom_point(aes(size = N_topic), alpha = 2/3) +
  geom_text(aes(label = N_topic), vjust = -2, size = 3, family = "serif", show.legend = FALSE) +
  scale_size_continuous(range = c(1, 5), guide = "none") +
  # Room above 100% for the counts over the points; the axis itself stops at 100%
  scale_y_continuous(limits = c(0, 110), breaks = seq(0, 100, 25),
                     labels = scales::label_percent(scale = 1)) +
  scale_x_continuous(breaks = seq(1955, 1990, 5)) +
  scale_color_manual(values = topic_colors) +
  labs(x = 'Calendar time', y = 'Share of all active journals', color = NULL) +
  theme(legend.position = 'top')

save_tiff("figures/Fig_subjects_of_active_journals.tiff", p_topics, width = 24, height = 20)

################################################################################

# SOURCES OF THE MISSINGNESS ----

# participantial information missing
periodicals[,table(is.na(participants))]
miss_model1 <- glm(is.na(participants) ~ cohort + politics + minorities + culture + religion + music +
                     leningrad + moscow + multicity,
                   data = periodicals, 
                   family = binomial(link = "logit"))
summary(miss_model1)
performance((miss_model1))

# End date of the journal missing missing
periodicals[,table(is.na(end))]
miss_model2 <- glm(is.na(end) ~ cohort + politics + minorities + culture + religion + music +
                     participants_cat + leningrad + moscow + multicity,
                   data = periodicals, 
                   family = binomial(link = "logit"))
summary(miss_model2)
performance((miss_model2))

################################################################################

# SENSITIVITY CHECKS FOR THE PERESTROIKA MODEL (models_extra$cox3, late-entry) ----
# Two checks on the 1990 data:
#   (1) multiple imputation of participant counts vs. complete case
#   (2) alternative assumptions for journals with missing end dates
# The plots show the fixed effects exactly as estimated by each model.

z95 <- qnorm(0.975); z90 <- qnorm(0.950)

# Formula builder: identical to models_extra$cox3 (calendar-time scale with
# late entry; perestroika x journal age), with the participant block as an
# argument (the participants_unk terms drop out after imputation)
f_per_cal <- function(eds) {
  build_cox_cal_formula(subject_vars, location_vars, eds, composition_vars,
                        age_vars_cal, 'perestroika_journal_age', '(1|id)', '(1|republic)')
}

per_specs <- list(
  "Calendar-time scale (late-entry)" = list(
    formula  = f_per_cal,
    eds_full = participants_vars_int_cal,
    eds_mi   = c("participants_34", "participants_5", "participants_5_age_log"))
)

# Helpers ----

# Fixed effects and a named vcov from a coxme fit
get_bv <- function(fit) {
  b <- fixef(fit)
  V <- as.matrix(vcov(fit))
  dimnames(V) <- list(names(b), names(b))
  list(b = b, V = V)
}

# Rubin's rules: pooled estimates and total variance (within + between imputations)
pool_rubin <- function(fits) {
  m  <- length(fits)
  Q  <- do.call(rbind, lapply(fits, fixef))
  U  <- Reduce(`+`, lapply(fits, function(f) as.matrix(vcov(f)))) / m
  Qb <- colMeans(Q)
  Tm <- U + (1 + 1/m) * cov(Q)   # within + (1 + 1/m) * between
  dimnames(Tm) <- list(names(Qb), names(Qb))
  list(b = Qb, V = Tm)
}

# HRs and CIs for every fixed effect in the model
tidy_per <- function(bv, scenario) {
  est <- bv$b
  se  <- sqrt(diag(bv$V))
  
  data.frame(term  = names(est),
             hr    = exp(est),
             lo    = exp(est - z95 * se), hi   = exp(est + z95 * se),
             lo90  = exp(est - z90 * se), hi90 = exp(est + z90 * se),
             model = scenario,
             row.names = NULL, stringsAsFactors = FALSE)
}

# Map R coefficient names -> human-readable labels.
# The order of this vector is the top-to-bottom order of the forest plots.
term_map_per <- c(
  "politicsRights/Politics"          = "Rights/Politics",
  "minoritiesMinorities"             = "Minorities",
  "cultureNational culture/History"  = "National culture/History",
  "religionReligion/Philosophy"      = "Religion/Philosophy",
  "musicMusic"                       = "Music",
  "leningradLeningrad"               = "Leningrad",
  "moscowMoscow"                     = "Moscow",
  "multicitySeveral locations"       = "Several locations",
  "participants_34"                  = "3-4 participants",
  "participants_5"                   = "5+ participants",
  "participants_5_t"                 = "5+ participants x Journal age (log2)",
  "participants_5_age_log"           = "5+ participants x Journal age (log2)",
  "participants_unk"                 = "Unknown number of participants",
  "participants_unk_t"               = "Unknown number of participants x Journal age (log2)",
  "participants_unk_age_log"         = "Unknown number of participants x Journal age (log2)",
  "womenWomen"                       = "Female participants",
  "jewsJews"                         = "Jewish participants",
  "nonrussiansNon-russians"          = "Non-Russian participants",
  "prev_samizdatPrior samizdat"      = "Prior samizdat",
  "repression_log"                   = "Number of convictions (ln, standardized)",
  "perestroika1"                     = "Liberalization (1986-1990)",
  "journal_age_log"                  = "Journal age (log2)",
  "perestroika_t"                    = "Liberalization (1986-1990) x Journal age (log2)",
  "perestroika_journal_age"          = "Liberalization (1986-1990) x Journal age (log2)")

label_order_per <- unique(unname(term_map_per))

label_per <- function(est) {
  est %>%
    mutate(label = coalesce(unname(term_map_per[term]), term),  # unmapped terms keep raw name
           label = factor(label, levels = rev(unique(c(label_order_per,
                                                       setdiff(label, label_order_per))))))
}

# Forest plot in the same style as Fig_sensitivity
forest_per <- function(est, cols, shapes, title, subtitle) {
  ggplot(est, aes(x = hr, y = label, color = model, shape = model)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = 'red') +
    geom_linerange(aes(xmin = lo, xmax = hi),
                   position = position_dodge(width = 0.5), linewidth = 0.5) +
    geom_pointrange(aes(xmin = lo90, xmax = hi90),
                    position = position_dodge(width = 0.5),
                    linewidth = 2, alpha = 3/4) +
    scale_x_log10() +
    scale_color_manual(values = cols) +
    scale_shape_manual(values = shapes) +
    labs(title = title, subtitle = subtitle,
         x = "Hazard ratio (90% and 95% CI)", y = NULL, color = NULL, shape = NULL) +
    theme_paper +
    theme(legend.position = "top")
}

# (1) MULTIPLE IMPUTATION OF participant COUNTS ----

py90_df <- as.data.frame(periodical_year_1990)

init90 <- mice(py90_df, maxit = 0, printFlag = FALSE)
meth90 <- init90$method
meth90[] <- ""
meth90["participants"]             <- "pmm"
meth90["participants_34"]          <- "~I(as.numeric(participants > 2 & participants <= 4))"
meth90["participants_5"]           <- "~I(as.numeric(participants > 4))"
meth90["participants_5_t"]         <- "~I(as.numeric(participants > 4) * last_eha_log)"
meth90["participants_5_age_log"]   <- "~I(as.numeric(participants > 4) * journal_age_log)"
meth90["participants_unk"]         <- "~I(as.numeric(0))"
meth90["participants_unk_t"]       <- "~I(as.numeric(0) * last_eha_log)"
meth90["participants_unk_age_log"] <- "~I(as.numeric(0) * journal_age_log)"

# Do not predict the participant count from its own derivatives (dummies, logs, categories):
# for missing rows these start at 0/'Unknown' and would pull imputations towards 1-2 participants
pred90 <- init90$predictorMatrix
eds_derived <- setdiff(grep("^participants", colnames(pred90), value = TRUE), "participants")
pred90["participants", eds_derived] <- 0

set.seed(0708)
imp90 <- mice(py90_df, m = 100, method = meth90,
              predictorMatrix = pred90,
              maxit = 10, printFlag = FALSE)

# Fit the model on each imputed dataset and pool (this takes a while: 100 fits)
mi_per <- lapply(per_specs, function(s) {
  fits <- lapply(seq_len(imp90$m), function(i) {
    coxme(s$formula(s$eds_mi), data = complete(imp90, i), ties = 'efron')
  })
  pool_rubin(fits)
})

# Complete-case versions (same formula, journals with known participant count)
cc_per <- lapply(per_specs, function(s) {
  get_bv(coxme(s$formula(s$eds_mi),
               data = periodical_year_1990[!is.na(participants)], ties = 'efron'))
})

mi_est_per <- lapply(names(per_specs), function(nm) {
  bind_rows(tidy_per(mi_per[[nm]], "Multiple imputation"),
            tidy_per(cc_per[[nm]], "Complete case")) %>%
    label_per()
}) %>% setNames(names(per_specs))

# (2) JOURNALS WITH MISSING END DATES ----

# Event indicator in `periodicals` that was used to build periodical_year_1990.
# CHECK THIS: if periodicals$closing codes closure up to 1986 only, put the 1990 indicator here.
event_var_90 <- "closing"

# Rebuild a 1990 journal-year dataset from a (modified) copy of `periodicals`,
# with exactly the same variables as periodical_year_1990
build_py_1990 <- function(per) {
  py <- as.data.table(
    survSplit(data  = per,
              cut   = 1955:1990,
              start = 'onset', end = 'last_90', event = event_var_90)
  )
  if (event_var_90 != "closing") {
    if ("closing" %in% names(py)) py[, closing := NULL]
    setnames(py, event_var_90, "closing")
  }
  py <- py %>%
    mutate(
      onset_eha        = as.numeric(onset - start) + 1,
      last_eha         = as.numeric(last_90 - start) + 1,
      onset_cal        = onset - 1955,
      last_cal         = last_90 - 1955,
      closing          = as.integer(as.logical(closing)),
      participants_34       = if_else(participants_cat == '3-4 participants', 1, 0),
      participants_5        = if_else(participants_cat == '5+ participants',  1, 0),
      participants_unk      = if_else(participants_cat == 'Unknown',     1, 0),
      journal_age      = last_90 - start,
      perestroika      = factor(ifelse(last_90 >= 1986, 1, 0))
    ) %>%
    left_join(repression, by = c('last_90' = 'year')) %>%
    mutate(
      last_eha_log        = log2(last_eha),
      participants_5_t         = participants_5 * last_eha_log,
      participants_unk_t       = participants_unk * last_eha_log,
      perestroika_t       = as.numeric(perestroika == '1') * last_eha_log,
      journal_age_log     = log2(journal_age + 1),
      participants_5_age_log   = participants_5 * journal_age_log,
      participants_unk_age_log = participants_unk * journal_age_log,
      perestroika_journal_age   = as.numeric(perestroika == '1') * journal_age_log
    )
  py[, republic := sub("\\|.*", "", country)]
  py
}

# Sanity check: rebuilding the original sample must reproduce periodical_year_1990
chk90 <- build_py_1990(copy(periodicals)[!is.na(end)])
cat(sprintf("Rebuilt: %d rows, %d events | periodical_year_1990: %d rows, %d events\n",
            nrow(chk90), sum(chk90$closing),
            nrow(periodical_year_1990), sum(periodical_year_1990$closing)))
if (nrow(chk90) != nrow(periodical_year_1990) ||
    sum(chk90$closing) != sum(periodical_year_1990$closing)) {
  warning("Rebuilt data do not match periodical_year_1990: check event_var_90 ",
          "and sample filters before trusting the censoring check.")
}

# Scenario A: journals with missing end date survived to 1990 (censored)
periodicals_full90 <- copy(periodicals)
periodicals_full90[is.na(end), last_90 := 1990L]
periodicals_full90[is.na(end), (event_var_90) := 0L]

# Scenario B: journals with missing end date closed after 1 year (pessimistic extreme)
periodicals_short90 <- copy(periodicals)
periodicals_short90[is.na(end), last_90 := pmin(start + 1L, 1990L)]
periodicals_short90[is.na(end), (event_var_90) := 1L]

cens_data90 <- list(
  "Excluded (original)" = periodical_year_1990,
  "Closed after 1 year" = build_py_1990(periodicals_short90),
  "Survived to 1990"    = build_py_1990(periodicals_full90)
)

cens_est_per <- lapply(names(per_specs), function(nm) {
  s <- per_specs[[nm]]
  bind_rows(lapply(names(cens_data90), function(sc) {
    fit <- coxme(s$formula(s$eds_full), data = cens_data90[[sc]], ties = 'efron')
    tidy_per(get_bv(fit), sc)
  })) %>%
    label_per()
}) %>% setNames(names(per_specs))

# Key results at a glance ----
key_labels <- c("Journal age (log2)", "Liberalization (1986-1990) x Journal age (log2)")
bind_rows(bind_rows(lapply(mi_est_per,   function(d) mutate(d, label = as.character(label))), .id = "spec"),
          bind_rows(lapply(cens_est_per, function(d) mutate(d, label = as.character(label))), .id = "spec")) %>%
  filter(label %in% key_labels) %>%
  transmute(spec, scenario = model, label,
            HR = round(hr, 2), lo = round(lo, 2), hi = round(hi, 2)) %>%
  arrange(spec, label, scenario)

# Figure ----
cols_mi    <- c("Multiple imputation" = "grey10", "Complete case" = "grey60")
shapes_mi  <- c("Multiple imputation" = 16,       "Complete case" = 1)
cols_cens  <- c("Excluded (original)" = "grey10", "Closed after 1 year" = "grey50",
                "Survived to 1990" = "grey80")
shapes_cens <- c("Excluded (original)" = 16, "Closed after 1 year" = 17,
                 "Survived to 1990" = 15)

p_sens_per <- list()
for (nm in names(per_specs)) {
  p_sens_per[[paste(nm, "MI")]] <- forest_per(
    mi_est_per[[nm]], cols_mi, shapes_mi,
    title = nm, subtitle = "Multiple imputation vs. complete case (participant count)")
  p_sens_per[[paste(nm, "cens")]] <- forest_per(
    cens_est_per[[nm]], cols_cens, shapes_cens,
    title = nm, subtitle = "Alternative assumptions for missing end dates")
}

save_tiff("figures/Fig_sensitivity_perestroika.tiff", width = 35, height = 18,
          ggarrange(plotlist = p_sens_per, nrow = 1, ncol = 2))  # multiple imputation | missing end dates

################################################################################