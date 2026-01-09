################################################################################
## SAMIZDAT PROJECT
## (3) COX REGRESSION ANALYSES
## R script written by Jose Luis Estevez (University of Helsinki)
## Date: Sep 18th, 2025
################################################################################

# R PACKAGES REQUIRED
library(data.table);library(tidyverse);library(dplyr) # for data wrangling
library(modelsummary);library(ggstatsplot);library(scales);library(sjPlot) # for summarizing data
library(ggpubr);library(RColorBrewer);library(patchwork) # for visualization purposes
library(stringr) # for detection of text patterns
library(survival) # for event-history analyses
library(coxme) # for mixed-effects event-history analyses
library(splines) # for splines
library(lattice) # for checking random effects
library(sjPlot);#library(gtsummary) # for model visualization
library(performance) # for checking models' assumptions
library(rstanarm);library(brms);library(bayesplot) # for Bayesian models
library(parallel) # to use several cores
library(posterior) # to extract posteriors

# Clean the environment
rm(list = ls())

# Load data
load('data/data5_samizdat_periodicals.RData')

# Set theme for plots 
source('0_Samizdat_theme.R')
theme_set(theme_paper)

################################################################################

# SAMPLE EXCLUSIONS ----

# We have missing data on 3 dimensions: end date, participants/editors and location
data.table(periodicals[,table(is.na(end))]) # 43 cases
data.table(periodicals[,table(is.na(participants))]) # 48 cases
data.table(periodicals[,table(is.na(editors))]) # 51 cases
data.table(periodicals[,table(is.na(city))]) # 9 cases
data.table(periodicals[,table(is.na(end),is.na(editors),is.na(city))]) 
# this reduces the eventual sample to 227 journals (74.7%)

# Activate this code to use complete-cases only
#periodicals <- periodicals[complete.cases(periodicals[,.(end,editors,city)])]
#periodical_year <- periodical_year[complete.cases(periodical_year[,.(end,editors,city)])]

# Activate code to exclude the Chronicle of Current Events (27 participants!)
#periodicals <- periodicals[title != 'Khronika Tekushchikh Sobytii']
#periodical_year <- periodical_year[title != 'Khronika Tekushchikh Sobytii']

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
    # Time periods as factors (one cohort needs interaction with time)
    earlyjournals = if_else(start %in% 1956:1968, 1, 0),
    midjournals = if_else(start %in% 1969:1979, 1, 0),
    latejournals = if_else(start %in% 1980:1986, 1, 0),
    # Separeate categories
    editors_34 = if_else(editors_cat == '3-4 editors', 1, 0),
    editors_5 = if_else(editors_cat == '5+ editors', 1, 0),
    editors_unk = if_else(editors_cat == 'Unknown', 1, 0)
  )

# This is only for visualization purposes
periodicals <- periodicals %>%
  mutate(
    yearsactive_sqrt := datawizard::standardize(sqrt(yearsactive)), # the square root (there are zeroes in this variable)
    yearsactive_log := datawizard::standardize(log(yearsactive + 1)),
    earlyjournals = if_else(start %in% 1956:1968, 1, 0),
    midjournals = if_else(start %in% 1969:1979, 1, 0),
    latejournals = if_else(start %in% 1980:1986, 1, 0),
    # Separeate categories
    editors_34 = if_else(editors_cat == '3-4 editors', 1, 0),
    editors_5 = if_else(editors_cat == '5+ editors', 1, 0),
    editors_unk = if_else(editors_cat == 'Unknown', 1, 0)
  )

# Numeric covariates (participants/editors): standardized based on person-level dataset
periodicals <- periodicals %>%
  # logged and standardized
  mutate(participants_log = datawizard::standardize(log(participants)),
         editors_log = datawizard::standardize(log(editors))) 
periodical_year <- left_join(periodical_year,
                             periodicals[,.(id,participants_log,editors_log)],by='id')

# Add repression data 
repression[,repression := article_70 + article_190]
repression_ext <- data.table(year = 1988:1990,
                             article_70 = repression[year == 1987,article_70],
                             article_190 = repression[year == 1987,article_190],
                             repression = repression[year == 1987,repression])
repression <- rbind(repression,repression_ext)
# Logged and standardized the variable
repression <- repression %>%
  mutate(repression_log = datawizard::standardize(log(repression)))
repression

# Some variables need interactions with time
periodical_year <- periodical_year %>%
  left_join(repression, by = c('last' = 'year')) %>% # Join by year (not start year!)
  mutate(
    # Logarithm of time (centered using the journal-time dataset)
    last_eha_log = datawizard::center(log(last_eha)), # centered, not scaled
    # Time interaction terms for early journals, repression, and previous samizdat participant
    earlyjournals_t = earlyjournals * last_eha_log,
    repression_log_t = repression_log * last_eha_log,
    editors_5_t = editors_5 * last_eha_log,
    prev_samizdat_t = as.numeric(periodical_year$prev_samizdat == 'Prior samizdat') * last_eha_log
  )

################################################################################

# SOURCES OF THE MISSINGNESS ----

# Editorial information missing
periodicals[,table(is.na(editors))]
miss_model1 <- glm(is.na(end) ~ cohort + leningrad + moscow + multicity +
                     politics + minorities + religion + music,
                   data = periodicals, 
                   family = binomial(link = "logit"))
summary(miss_model1)

# End date of the journal missing missing
periodicals[,table(is.na(end))]
miss_model2 <- glm(is.na(end) ~ cohort + leningrad + moscow + multicity +
                     politics + minorities + religion + music + editors_cat,
                   data = periodicals, 
                   family = binomial(link = "logit"))
summary(miss_model2)

################################################################################

# UNI AND BIVARIATE DESCRIPTIVES ----

# 1) JOURNAL-LEVEL (N = 304)
datasummary_skim(periodicals[,.(yearsactive,yearsactive_sqrt,yearsactive_log,
                                cohort,
                                leningrad,moscow,multicity,
                                politics,minorities,religion,music,
                                editors,editors_log,editors_cat,
                                women,jews,nonrussians,prev_samizdat)])

# Bivariate descriptive
p1 <- ggcorrmat(
  data = periodicals %>% 
    dplyr::select(yearsactive_log,
                  earlyjournals,midjournals,latejournals,
                  leningrad,moscow,multicity,
                  politics,minorities,religion,music,
                  editors_34,editors_5, editors_unk,
                  women,jews,nonrussians,prev_samizdat) %>%
    mutate(across(everything(), as.numeric)) %>%
    as.data.table(.),
  type='parametric',
  matrix.type = "lower",
  colors = c("red","white","royalblue"),
  ggtheme = theme_paper
)

# Add labels
lbs <- c('Years of activity (ln)',
         'Created in 1956-1968','Created in 1969-1979','Created in 1980-1986',
         'Leningrad','Moscow','Several locations',
         'Rights/Politics','Minorities','Religion/Philosophy','Music',
         '3-4 editors','5+ editors','Unknown number of editors', 
         'Women editors','Jewish editors','Other minority editors',
         'Previous samizdat participant')

# Customization
p1 <- p1 + theme(legend.position = c(0.15,0.75),
                 axis.text.y = element_text(size = 10),
                 axis.text.x = element_text(size = 10)) +
  scale_x_discrete(labels = lbs[-1]) +
  scale_y_discrete(labels = lbs[-length(lbs)])

# 2) JOURNAL-YEAR LEVEL (N = 1024)
# Univariate descriptive
datasummary_skim(periodical_year[,.(onset_eha,cessation,
                                    cohort,repression,repression_log,
                                    leningrad,moscow,multicity,
                                    politics,minorities,religion,music,
                                    editors,editors_log,editors_cat,
                                    women,jews,nonrussians,prev_samizdat)])

# Bivariate descriptive
p2 <- ggcorrmat(
  data = periodical_year %>% 
    dplyr::select(closing,
                  earlyjournals,midjournals,latejournals,
                  leningrad,moscow,multicity,
                  politics,minorities,religion,music,
                  editors_34,editors_5, editors_unk,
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
         'Created in 1956-1968','Created in 1969-1979','Created in 1980-1986',
         'Leningrad','Moscow','Several locations',
         'Rights/Politics','Minorities','Religion/Philosophy','Music',
         '3-4 editors','5+ editors','Unknown number of editors', 
         'Women editors','Jewish editors','Other minority editors',
         'Previous samizdat participant',
         'Number of convictions (ln)')

# Customization
p2 <- p2 + theme(legend.position = c(0.15,0.75),
                 axis.text.y = element_text(size = 10),
                 axis.text.x = element_text(size = 10)) +
  scale_x_discrete(labels = lbs[-1]) +
  scale_y_discrete(labels = lbs[-length(lbs)])

# Visualization
tiff(filename="figures/Fig6.tiff",
     width=40, height=20,units="cm", 
     compression="lzw",bg="white",res=1000)
ggarrange(p1,p2,ncol = 2,
          labels=LETTERS[1:2])
dev.off()

# Do we have enough cases per variable (adequate sample size)?
# The threshold is usually 10-20 cases.
periodical_year[closing == 1,table(cohort)]
periodical_year[closing == 1,table(repression)]
periodical_year[closing == 1,table(leningrad)]
periodical_year[closing == 1,table(moscow)]
periodical_year[closing == 1,table(multicity)]
periodical_year[closing == 1,table(politics)]
periodical_year[closing == 1,table(minorities)]
periodical_year[closing == 1,table(religion)]
periodical_year[closing == 1,table(music)]
periodical_year[closing == 1,table(editors)]
periodical_year[closing == 1,table(editors_cat)]
periodical_year[closing == 1,table(women)]
periodical_year[closing == 1,table(jews)]
periodical_year[closing == 1,table(nonrussians)]
periodical_year[closing == 1,table(prev_samizdat)] # We are good!

################################################################################

# COX REGRESSION (SIMPLE MODELS) ----

# Model building function
build_cox_formula <- function(...) {
  vars <- list(...) %>% compact() %>% unlist()
  formula(str_glue("Surv(onset_eha, last_eha, closing) ~ {paste(vars, collapse = ' + ')}")) 
}

time_vars <- c("earlyjournals", "earlyjournals_t", "latejournals")
repression_vars <- c("repression_log", "repression_log_t")
location_vars <- c("leningrad",'moscow','multicity')
subject_vars <- c("politics", "minorities", "religion", "music")
editors_var <- c("editors_34","editors_5","editors_5_t","editors_unk")
composition_vars <- c("women", "jews", "nonrussians","prev_samizdat","prev_samizdat_t")

# Fit models ----
models <- list(
  cox1 = coxme(
    build_cox_formula(time_vars,
                      '(1|id)','(1|last)'),
    data = periodical_year,ties = 'efron'),
  cox2 = coxme(
    build_cox_formula(time_vars, repression_vars,
                      '(1|id)','(1|last)'),
    data = periodical_year,ties = 'efron'),  
  cox3 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars,
                      '(1|id)','(1|last)'),
    data = periodical_year,ties = 'efron'),
  cox4 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                      '(1|id)','(1|last)'),
    data = periodical_year,ties = 'efron'),
  cox5 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                      'splines::ns(editors_log,df=2)',
                      '(1|id)','(1|last)'),
    data = periodical_year,ties = 'efron'),
  cox6 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                      editors_var,
                      '(1|id)','(1|last)'),
    data = periodical_year,ties = 'efron'),
  cox7 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                      'splines::ns(editors_log,df=2)', composition_vars,
                      '(1|id)','(1|last)'),
    data = periodical_year,ties = 'efron'),
  cox8 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                      editors_var, composition_vars,
                      '(1|id)','(1|last)'),
    data = periodical_year,ties = 'efron')
)

# Visualize results
sjPlot::tab_model(models,show.se=TRUE,show.ci=FALSE,digits=2,
                  dv.labels=paste('Model',c(1:8),sep=' '))

# GOF indicators
lapply(models,performance)

# Model assumptions
# Proportionality  
transform <- c("identity", "km", "rank")
for (i in (transform)) { print(cox.zph(models$cox8, transform = i)) }
# Multi-collinearity
check_collinearity(models$cox8) # low correlation
check_model(models$cox8,residual_type = 'normal')

# Inspect random effects
# Function to check random effects
check_coxme_random <- function(model_obj, model_name = "Model") {
  # 1. Extract Random Effects
  re <- ranef(model_obj)
  re_journ <- re$id # journal ID
  re_year  <- re$last # year
  
  # 2. Set up Q-Q Plots side-by-side
  par(mfrow = c(1, 2))
  # Journal Q-Q
  qqnorm(re_journ, main = paste(model_name, "\nRE: Journal"))
  qqline(re_journ, col = "red")
  # Year Q-Q
  qqnorm(re_year, main = paste(model_name, "\nRE: Year"))
  qqline(re_year, col = "red")
  
  # 3. Generate Dotplots (printed manually since they are lattice objects)
  # Reset layout for dotplots (lattice handles its own layout)
  par(mfrow = c(1, 1))
  p1 <- dotplot(re_journ, main = paste(model_name, ": Journal Effects"))
  p2 <- dotplot(re_year, main = paste(model_name, ": Year Effects"))
  print(p1)
  print(p2)
}

# To run on specific models from your list:
selected_models <- c("cox8")
for (m_name in selected_models) {
  check_coxme_random(models[[m_name]], model_name = m_name)
}

################################################################################

# SEE RESIDUALS FOR EFFECT THAT NEEDS TIME-INTERACTIONS ----

# Function to create plot
create_time_interaction_plot <- function(data = fit_ident, raw = raw, ref_lines = ref_lines, title = expression(bold('Title'))) {
  plot <- ggplot(fit_ident, aes(x = t, y = fit)) +
    geom_jitter(data = raw, aes(x = time, y = y), shape = 'O', alpha = 0.75, width = .05) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), fill = "grey", alpha = .5, col = "grey40", lty = 2) +
    geom_line(alpha = 0.5) +
    geom_hline(data = ref_lines, aes(yintercept = yintercept, linetype = label, color = label)) +
    scale_linetype_manual(values = c("Null effect" = "dashed", "Estimated effect" = "solid")) +
    scale_color_manual(values = c("Null effect" = "black","Estimated effect" = "red")) +
    labs(subtitle= title, x="Years of activity", y="Smoothed scaled Schoenfeld residuals", 
         linetype = NULL, color = NULL)
  return(plot)
}

# (1) Journals created in 1956-68
model <- coxme(
  build_cox_formula(time_vars[-2], repression_vars, location_vars, subject_vars,
                    editors_var, composition_vars,
                    '(1|id)','(1|last)'),
  data = periodical_year,ties = 'efron')

ph_ident <- cox.zph(model, transform = "identity")[1] # behaviour across time      
(raw <- data.table(time = ph_ident$time, y = as.vector(ph_ident$y))) # raw points

fit_ident <- lm(ph_ident$y ~ ns(ph_ident$x, df = 3)) # use natural splines to smooth out the residuals
fit_ident <- predict.lm(fit_ident, interval = "confidence")
fit_ident <- as.data.frame(fit_ident) %>% mutate(t = ph_ident$x)

ref_lines <- data.table(
  yintercept = c(0, coef(model)['earlyjournals']),
  label = c("Null effect", "Estimated effect")
)
# Visualization
time_int <- list()
time_int[[1]] <- create_time_interaction_plot(fit_ident,raw,ref_lines, 
                                              title = expression(bold('Created in 1956-68')))

# (2) Number of convictions (ln)
model <- coxme(
  build_cox_formula(time_vars, repression_vars[1], location_vars, subject_vars,
                    editors_var, composition_vars,
                    '(1|id)','(1|last)'),
  data = periodical_year,ties = 'efron')

ph_ident <- cox.zph(model, transform = "identity")[4] # behaviour across time      
(raw <- data.table(time = ph_ident$time, y = as.vector(ph_ident$y))) # raw points

fit_ident <- lm(ph_ident$y ~ ns(ph_ident$x, df = 3)) # use natural splines to smooth out the residuals
fit_ident <- predict.lm(fit_ident, interval = "confidence")
fit_ident <- as.data.frame(fit_ident) %>% mutate(t = ph_ident$x)

ref_lines <- data.table(
  yintercept = c(0, coef(model)['repression_log']),
  label = c("Null effect", "Estimated effect")
)
# Visualization
time_int[[2]] <- create_time_interaction_plot(fit_ident,raw,ref_lines, 
                                              title = expression(bold('Number of convictions (ln)')))

# (3) 5+ editors
model <- coxme(
  build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                    editors_var[-3], composition_vars,
                    '(1|id)','(1|last)'),
  data = periodical_year,ties = 'efron')

ph_ident <- cox.zph(model, transform = "identity")[14] # behaviour across time      
(raw <- data.table(time = ph_ident$time, y = as.vector(ph_ident$y))) # raw points

fit_ident <- lm(ph_ident$y ~ ns(ph_ident$x, df = 3)) # use natural splines to smooth out the residuals
fit_ident <- predict.lm(fit_ident, interval = "confidence")
fit_ident <- as.data.frame(fit_ident) %>% mutate(t = ph_ident$x)

ref_lines <- data.table(
  yintercept = c(0, coef(model)['repression_log']),
  label = c("Null effect", "Estimated effect")
)
# Visualization
time_int[[3]] <- create_time_interaction_plot(fit_ident,raw,ref_lines, 
                                              title = expression(bold('5+ editors')))

# (4) Previous samizdat participant
model <- coxme(
  build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                    editors_var, composition_vars[-5],
                    '(1|id)','(1|last)'),
  data = periodical_year,ties = 'efron')

ph_ident <- cox.zph(model, transform = "identity")[17] # behaviour across time      
(raw <- data.table(time = ph_ident$time, y = as.vector(ph_ident$y))) # raw points

fit_ident <- lm(ph_ident$y ~ ns(ph_ident$x, df = 3)) # use natural splines to smooth out the residuals
fit_ident <- predict.lm(fit_ident, interval = "confidence")
fit_ident <- as.data.frame(fit_ident) %>% mutate(t = ph_ident$x)

ref_lines <- data.table(
  yintercept = c(0, coef(model)['prev_samizdatPrior samizdat']),
  label = c("Null effect", "Estimated effect")
)
# Visualization
time_int[[4]] <- create_time_interaction_plot(fit_ident,raw,ref_lines, 
                                              title = expression(bold('Previous samizdat participant')))

# Customize plots
time_int[[1]] <- time_int[[1]] + labs(x = "") 
time_int[[2]] <- time_int[[2]] + labs(x = "", y = "") 
time_int[[4]] <- time_int[[4]] + labs(y = "") 

tiff(filename="figures/Fig7.tiff",
     width=18, height=18,units="cm", 
     compression="lzw",bg="white",res=1000)
ggarrange(plotlist = time_int, nrow = 2, ncol = 2,
          labels=LETTERS[1:4],common.legend = TRUE)
dev.off()

################################################################################

# BREAK ANALYSES BY WHETHER A JOURNAL ADDRESSED RIGHTS/POLITICS OR NOT ----

models <- list(
  # All journals (interaction editors x politics)
  cox1 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                      'splines::ns(editors_log,df=2)', composition_vars,
                      'politics:splines::ns(editors_log,df=2)',
                      '(1|id)','(1|last)'),
    data = periodical_year,ties = 'efron'),
  cox2 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                      editors_var, composition_vars,
                      'politics:editors_34','politics:editors_5',
                      '(1|id)','(1|last)'),
    data = periodical_year,ties = 'efron'),
  # Sample split
  cox3 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars[c(2,3,4)],
                      'splines::ns(editors_log,df=2)', composition_vars,
                      '(1|id)','(1|last)'),
    data = periodical_year[politics == 'Else'],ties = 'efron'),
  cox4 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars[c(2,3,4)],
                      editors_var, composition_vars,
                      '(1|id)','(1|last)'),
    data = periodical_year[politics == 'Else'],ties = 'efron'),
  cox5 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars[c(2,3)],
                      'splines::ns(editors_log,df=2)', composition_vars,
                      '(1|id)','(1|last)'),
    data = periodical_year[politics == 'Rights/Politics'],ties = 'efron'),
  cox6 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars[c(2,3)],
                      editors_var, composition_vars,
                      '(1|id)','(1|last)'),
    data = periodical_year[politics == 'Rights/Politics'],ties = 'efron')
)

sjPlot::tab_model(models,show.se=TRUE,show.ci=FALSE,digits=2,
                  dv.labels=c(rep('All journals',2),
                              rep('No Rights/Politics',2),
                              rep('Rights/Politics',2)))

# GOF indicators
lapply(models,performance)

# Model assumptions
# Proportionality  
for (i in (transform)) { print(cox.zph(models$cox2, transform = i)) }
for (i in (transform)) { print(cox.zph(models$cox4, transform = i)) }
for (i in (transform)) { print(cox.zph(models$cox6, transform = i)) }
# Multi-collinearity
check_collinearity(models$cox2) # low correlation
check_collinearity(models$cox4) # low correlation
check_collinearity(models$cox6) # low correlation

# Inspect random effects
selected_models <- c("cox2", "cox4", "cox6")
for (m_name in selected_models) {
  check_coxme_random(models[[m_name]], model_name = m_name)
}

################################################################################

# BREAK ANALYSES BY LOCATION: LENINGRAD AND MOSCOW ----

models <- list(
  cox1 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars[3], subject_vars,
                      'splines::ns(editors_log,df=2)', composition_vars,
                      '(1|id)','(1|last)'),
    data = periodical_year[str_detect(city,'Leningrad')],ties = 'efron'),
  cox2 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars[3], subject_vars,
                      editors_var[-4], composition_vars, # No unknown editor effect in Leningrad
                      '(1|id)','(1|last)'),
    data = periodical_year[str_detect(city,'Leningrad')],ties = 'efron'),
  cox3 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars[3], subject_vars,
                      'splines::ns(editors_log,df=2)', composition_vars,
                      '(1|id)','(1|last)'),
    data = periodical_year[str_detect(city,'Moscow')],ties = 'efron'),
  cox4 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars[3], subject_vars,
                      editors_var, composition_vars,
                      '(1|id)','(1|last)'),
    data = periodical_year[str_detect(city,'Moscow')],ties = 'efron')
)

sjPlot::tab_model(models,show.se=TRUE,show.ci=FALSE,digits=2,
                  dv.labels=c(rep('Leningrad',2),rep('Moscow',2)))

# GOF indicators
lapply(models,performance)

# Model assumptions
# Proportionality  
for (i in (transform)) { print(cox.zph(models$cox2, transform = i)) }
for (i in (transform)) { print(cox.zph(models$cox4, transform = i)) }
# Multi-collinearity
check_collinearity(models$cox2) # low correlation
check_collinearity(models$cox4) # low correlation

# Inspect random effects
selected_models <- c("cox2", "cox4")
for (m_name in selected_models) {
  check_coxme_random(models[[m_name]], model_name = m_name)
}

################################################################################

# DIFFERENCES IN THE EFFECT OF EDITORS ACROSS SPACE FOR POLITCAL AND NON-POLITICAL JOURNALS ----

# Fit models ----
models <- list(
  # Non-political journals
  cox1 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars[c(2,3,4)],
                      'splines::ns(editors_log,df=2)', composition_vars,
                      'leningrad:splines::ns(editors_log,df=2)',
                      'moscow:splines::ns(editors_log,df=2)',
                      '(1|id)','(1|last)'),
    data = periodical_year[politics == 'Else'],ties = 'efron'),
  cox2 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars[c(2,3,4)],
                      editors_var, composition_vars,
                      'leningrad:editors_34','leningrad:editors_5',
                      'moscow:editors_34','moscow:editors_5', # no interaction 'moscow:editors_unk'
                      '(1|id)','(1|last)'),
    data = periodical_year[politics == 'Else'],ties = 'efron'),
  # Rights/Politics journals
  cox3 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars[c(2,3)],
                      'splines::ns(editors_log,df=2)', composition_vars,
                      'leningrad:splines::ns(editors_log,df=2)',
                      'moscow:splines::ns(editors_log,df=2)',
                      '(1|id)','(1|last)'),
    data = periodical_year[politics == 'Rights/Politics'],ties = 'efron'),
  cox4 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars[c(2,3)],
                      editors_var, composition_vars,
                      'leningrad:editors_34','leningrad:editors_5',
                      'moscow:editors_34','moscow:editors_5',
                      '(1|id)','(1|last)'),
    data = periodical_year[politics == 'Rights/Politics'],ties = 'efron')
)

# Visualize results
sjPlot::tab_model(models,show.se=TRUE,show.ci=FALSE,digits=2,
                  dv.labels=c(rep('No Rights/Politics',2),
                              rep('Rights/Politics',2)))

# GOF indicators
lapply(models,performance)

# Model assumptions
# Proportionality  
for (i in (transform)) { print(cox.zph(models$cox2, transform = i)) }
for (i in (transform)) { print(cox.zph(models$cox4, transform = i)) }
# Multi-collinearity
check_collinearity(models$cox2) # moderate correlation
check_collinearity(models$cox4) # moderate correlation

# Inspect random effects
selected_models <- c("cox2", "cox4")
for (m_name in selected_models) {
  check_coxme_random(models[[m_name]], model_name = m_name)
}

################################################################################

# BAYESIAN COX REGRESSION MODELS ----

# Function to fit models with varying predictors
fit_stan_surv <- function(..., data) {
  stan_surv(
    formula = build_cox_formula(..., '(1|id)','(1|last)'),
    basehaz = "ms", # use a spline for the hazards
    cores = parallel::detectCores(),
    chains = 8,
    prior = normal(0, 2),
    prior_intercept = normal(0, 10),
    prior_covariance = decov(regularization = 1, concentration = 1, shape = 1, scale = 1),
    iter = 5000, # 5000 iterations
    warmup = 2000, # 2000 iterations to warmup
    data = data,
    seed = 0708
  )
}

# Function to plot posteriors
plot_colored_intervals <- function(fixef, new_names) {
  # First, compute the 89% intervals and determine colors
  intervals_data <- bayesplot::mcmc_intervals_data(
    fixef,
    prob = 0.89, prob_outer = 0.95,
    point_est = "mean"
  )
  # Determine colors based on 89% interval position
  intervals_data$color <- ifelse(intervals_data$l < 1 & intervals_data$h < 1, "red",
                                 ifelse(intervals_data$l > 1 & intervals_data$h > 1, "blue", "darkgray"))
  # Create the plot with custom colors
  plot <- ggplot(intervals_data) +
    # Outer interval (95%)
    geom_segment(
      aes(x = ll, xend = hh, y = parameter, yend = parameter, color = color),
      linewidth = 0.5
    ) +
    # Inner interval (89%)
    geom_segment(
      aes(x = l, xend = h, y = parameter, yend = parameter, color = color),
      linewidth = 2, alpha = 3/4
    ) +
    geom_vline(xintercept = 1, linetype = "dashed") + # line at one instead of 0
    geom_point(
      aes(x = m, y = parameter, color = color), 
      size = 3
    ) +
    # Label with background box
    geom_label(
      aes(x = m, y = parameter, label = round(m, 2), 
          color = ifelse(intervals_data$l < 1 & intervals_data$h < 1, "red",
                         ifelse(intervals_data$l > 1 & intervals_data$h > 1, "blue", "grey10"))),
      size = 2.5,
      family = 'serif',
      fill = "white",
      label.padding = unit(0.15, "lines"),
      label.size = 0.2,
      alpha = 0.8
    ) +
    scale_color_identity() +  # Use colors directly from the data
    scale_y_discrete(
      limits = rev(new_names$comp_names),
      labels = rev(new_names$names)
    ) +
    labs(x = NULL, y = NULL) +
    scale_x_log10() + # exponentiate coeff
    theme_paper
  
  return(plot)
}

# Fit models
m1 <- fit_stan_surv(time_vars, repression_vars, location_vars, subject_vars,
                    'splines::ns(editors_log,df=2)', composition_vars, 
                    data = periodical_year)
m2 <- fit_stan_surv(time_vars, repression_vars, location_vars, subject_vars,
                    editors_var, composition_vars, 
                    data = periodical_year)
m3 <- fit_stan_surv(time_vars, repression_vars, location_vars, subject_vars[c(2,3,4)],
                    editors_var, composition_vars, 
                    data =  periodical_year[politics == 'Else'])
m4 <- fit_stan_surv(time_vars, repression_vars, location_vars, subject_vars[c(2,3)],
                    editors_var, composition_vars, 
                    data =  periodical_year[politics == 'Rights/Politics'])
m5 <- fit_stan_surv(time_vars, repression_vars, location_vars[3], subject_vars[c(1,3,4)],
                    editors_var[-4], composition_vars, 
                    data =  periodical_year[str_detect(city,'Leningrad')])
m6 <- fit_stan_surv(time_vars, repression_vars, location_vars[3], subject_vars,
                    editors_var, composition_vars, 
                    data =  periodical_year[str_detect(city,'Moscow')])

# Save results
models <- list(m1, m2, m3, m4, m5, m6)
saveRDS(models, "bayes_cox_models.rds") # save the models

# Visualize the results
# Names of the coefficients to be displayed
coeff_names <- c('Created in 1956-1968','Created in 1956-1968 x ln(t)','Created in 1980-1986', 
                 'Number of convictions (ln)','Number of convictions (ln) x ln(t)',
                 'Leningrad','Moscow','Several locations',
                 'Rights/Politics','Minorities','Religion/Philosophy','Music',
                 '3-4 editors','5+ editors','5+ editors x ln(t)','Unknown number of editors',
                 'Women editors','Jewish editors','Other minority editors',
                 'Previous samizdat participant','Previous samizdat participant x ln(t)')

model_params <- list(
  list(cols = 2:20, names = c(coeff_names[1:12],
                              'Number of editors (ln) [1st degree]',
                              'Number of editors (ln) [2nd degree]',
                              coeff_names[17:21])),  
  list(cols = 2:22, names = coeff_names),
  list(cols = 2:21, names = coeff_names[-c(9)]), # Right/Politics journals
  list(cols = 2:20, names = coeff_names[-c(9,12)]), # Right/Politics and Music journals
  list(cols = 2:18, names = coeff_names[-c(6,7,10,16)]), # Leningrad
  list(cols = 2:20, names = coeff_names[-c(6,7)])) # Moscow

# Create plots using a loop
plots <- list()
for (i in seq_along(models)) {
  # Select fixed effects
  fixef <- as.data.table(models[[i]])[, model_params[[i]]$cols, with = FALSE]
  fixef <- exp(fixef) # exponentiate coeff
  # Create label names
  new_names <- data.table(
    comp_names = names(fixef),
    names = model_params[[i]]$names
  )
  # Create plot
  plots[[i]] <- plot_colored_intervals(fixef, new_names) 
  plots[[i]] <- plots [[i]] 
}

# Add subtitles and x-labels to the bottom-most panels
plots[[1]] <- plots[[1]] + labs(subtitle = expression(bold('All journals')),
                                x = "")
plots[[2]] <- plots[[2]] + labs(subtitle = expression(bold('All journals')),
                                x = "")
plots[[3]] <- plots[[3]] + labs(subtitle = expression(bold('Non-political journals')),
                                x = "")
plots[[4]] <- plots[[4]] + labs(subtitle = expression(bold('Right/Politics journals')),
                                x = "")
plots[[5]] <- plots[[5]] + labs(subtitle = expression(bold('Leningrad-based journals')),
                                x = "Posteriors (89% and 95% CI)")
plots[[6]] <- plots[[6]] + labs(subtitle = expression(bold('Moscow-based journals')),
                                x = "Posteriors (89% and 95% CI)")

# Export visualizations
tiff(filename="figures/Fig8.tiff",
     width=20, height=25,units="cm", 
     compression="lzw",bg="white",res=1000)
ggarrange(plotlist = plots,
          nrow=3,ncol=2,
          labels=LETTERS[1:6],common.legend = TRUE)
dev.off()

################################################################################