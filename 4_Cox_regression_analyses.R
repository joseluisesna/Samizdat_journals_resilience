################################################################################
## SAMIZDAT PROJECT
## (4) COX REGRESSION ANALYSES
## R script written by Jose Luis Estevez (University of Helsinki)
## Date: Jul 30th, 2026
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

# periodical_year is the 1986-truncated dataset (used by default)
periodical_year <- periodical_year_1986

################################################################################

# SAMPLE EXCLUSIONS ----

# We have missing data on 2 dimensions: end date and editors 
data.table(periodicals[,table(is.na(end))]) # 43 cases
data.table(periodicals[,table(is.na(editors))]) # 51 cases
data.table(periodicals[,table(is.na(end),is.na(editors))]) 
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
    # Time periods as factors (one cohort needs interaction with time)
    earlyjournals = if_else(start %in% 1956:1966, 1, 0),
    midjournals   = if_else(start %in% 1967:1976, 1, 0),
    latejournals  = if_else(start %in% 1977:1986, 1, 0),
    editors_log_z = datawizard::standardize(log(editors)),
    # Separate categories
    editors_34 = if_else(editors_cat == '3-4 editors', 1, 0),
    editors_5  = if_else(editors_cat == '5+ editors',  1, 0),
    editors_unk = if_else(editors_cat == 'Unknown', 1, 0)
  )

# This is only for visualization purposes
periodicals <- periodicals %>%
  mutate(
    yearsactive_sqrt := datawizard::standardize(sqrt(yearsactive)), # the square root (there are zeroes in this variable)
    yearsactive_log := datawizard::standardize(log(yearsactive + 1)),
    earlyjournals = if_else(start %in% 1956:1966, 1, 0),
    midjournals = if_else(start %in% 1967:1976, 1, 0),
    latejournals = if_else(start %in% 1977:1986, 1, 0),
    editors_log   = log(editors),
    # Separate categories
    editors_34 = if_else(editors_cat == '3-4 editors', 1, 0),
    editors_5 = if_else(editors_cat == '5+ editors', 1, 0),
    editors_unk = if_else(editors_cat == 'Unknown', 1, 0)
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
    # Logarithm of time
    last_eha_log = log(last_eha), # log transformation
    # Time interaction terms
    editors_5_t = editors_5 * last_eha_log,
    editors_unk_t = editors_unk * last_eha_log
  )

# Soviet republic: first segment of the country field (e.g. "Russia|Moscow" → "Russia")
periodical_year[, republic := sub("\\|.*", "", country)]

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
p1 <- ggstatsplot::ggcorrmat(
  data = periodicals %>% 
    dplyr::select(yearsactive_log,
                  earlyjournals,midjournals,latejournals,
                  leningrad,moscow,multicity,
                  politics,minorities,religion,music,
                  editors_log,
                  women,jews,nonrussians,prev_samizdat) %>%
    mutate(across(everything(), as.numeric)) %>%
    as.data.table(.),
  type='parametric',
  matrix.type = "lower",
  colors = c("red","white","royalblue"),
  ggtheme = theme_paper
)

# Add labels
lbs <- c('Journal age (in years) (ln)',
         'Created in 1956-1966','Created in 1967-1976','Created in 1977-1986',
         'Leningrad','Moscow','Several locations',
         'Rights/Politics','Minorities','Religion/Philosophy','Music',
         'Number of editors (ln)',
         'Female editors','Jewish editors','Non-Russian editors',
         'Prior samizdat participant')

# Customization
p1 <- p1 + theme(legend.position = c(0.15,0.75),
                 axis.text.y = element_text(size = 10),
                 axis.text.x = element_text(size = 10)) +
  scale_x_discrete(labels = lbs[-1]) +
  scale_y_discrete(labels = lbs[-length(lbs)])

# 2) JOURNAL-YEAR LEVEL (N = 834)
# Univariate descriptive
datasummary_skim(periodical_year[,.(onset_eha,cessation,
                                    cohort,repression,repression_log,
                                    leningrad,moscow,multicity,
                                    politics,minorities,religion,music,
                                    editors,editors_log_z,editors_cat,
                                    women,jews,nonrussians,prev_samizdat)])

# Bivariate descriptive
p2 <- ggstatsplot::ggcorrmat(
  data = periodical_year %>% 
    dplyr::select(closing,
                  earlyjournals,midjournals,latejournals,
                  leningrad,moscow,multicity,
                  politics,minorities,religion,music,
                  editors_log_z,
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
         'Created in 1956-1966','Created in 1967-1976','Created in 1977-1986',
         'Leningrad','Moscow','Several locations',
         'Rights/Politics','Minorities','Religion/Philosophy','Music',
         'Number of editors (ln)', 
         'Female editors','Jewish editors','Non-Russian editors',
         'Prior samizdat participant',
         'Number of convictions (ln)')

# Customization
p2 <- p2 + theme(legend.position = c(0.15,0.75),
                 axis.text.y = element_text(size = 10),
                 axis.text.x = element_text(size = 10)) +
  scale_x_discrete(labels = lbs[-1]) +
  scale_y_discrete(labels = lbs[-length(lbs)])

# Visualization
tiff(filename="figures/Fig_bivariate_table_cox.tiff",
     width=40, height=20,units="cm", 
     compression="lzw",bg="white",res=1000)
ggarrange(p1,p2,ncol = 2)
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

time_vars <- c("midjournals", "latejournals")
repression_vars <- c("repression_log")
location_vars <- c("leningrad",'moscow','multicity')
subject_vars <- c("politics", "minorities", "religion", "music")
editors_vars <- c("editors_34", "editors_5", "editors_5_t", "editors_unk", "editors_unk_t")
composition_vars <- c("women", "jews", "nonrussians","prev_samizdat")

# Fit models ----
models <- list(
  cox1 = coxme(
    build_cox_formula(1,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  cox2 = coxme(
    build_cox_formula(time_vars,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  cox3 = coxme(
    build_cox_formula(time_vars, repression_vars,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),  
  cox4 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  cox5 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  cox6 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                      'editors_log_z',
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  cox7 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                      editors_vars,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  cox8 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                      editors_vars, composition_vars,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron')
)

# Visualize results
sjPlot::tab_model(models[2:8],show.se=TRUE,show.ci=FALSE,digits=2,
                  dv.labels=paste('Model',c(2:8),sep=' '))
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
  tiff(filename = "figures/Fig_diagnostic_QQ.tiff",
       width = 33, height = 12, units = "cm",
       compression = "lzw", bg = "white", res = 1000)
  par(mfrow = c(1, 3))
  qqnorm(re_journ,    main = "Random Effects: Journal");  qqline(re_journ,    col = "red")
  qqnorm(re_year,     main = "Random Effects: Year");     qqline(re_year,     col = "red")
  qqnorm(re_republic, main = "Random Effects: Country"); qqline(re_republic, col = "red")
  dev.off()
  
  # 4. Build data frames for ggplot2 dotplots
  n_journ <- length(re_journ_sorted)
  df_journ <- data.frame(
    id    = factor(names(re_journ_sorted), levels = names(re_journ_sorted)),
    value = as.numeric(re_journ_sorted),
    label = ifelse(seq_len(n_journ) %% 6 == 0, names(re_journ_sorted), "")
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
  
  tiff(filename = "figures/Fig_diagnostic_dotplot.tiff",
       width = 38, height = 15, units = "cm",
       compression = "lzw", bg = "white", res = 1000)
  print(combined)
  dev.off()
  
  # 11. Also print to screen
  print(combined)
}

# Run function
selected_models <- c("cox8")
for (m_name in selected_models) {
  check_coxme_random(models[[m_name]], model_name = m_name)
}

################################################################################

# SEE RESIDUALS FOR EFFECT THAT NEEDS TIME-INTERACTIONS ----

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

# (1) Journals with 5+ editors
model <- coxme(
  build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                    editors_vars[-3], composition_vars,
                    '(1|id)','(1|last_86)','(1|republic)'),
  data = periodical_year,ties = 'efron')

ph_ident <- cox.zph(model, transform = "identity")[12] # behaviour across time      
(raw <- data.table(time = ph_ident$time, y = as.vector(ph_ident$y))) # raw points

fit_ident <- lm(ph_ident$y ~ ns(ph_ident$x, df = 2)) # use natural splines to smooth out the residuals
fit_ident <- predict.lm(fit_ident, interval = "confidence")
fit_ident <- as.data.frame(fit_ident) %>% mutate(t = ph_ident$x)

ref_lines <- data.table(
  yintercept = c(0, coef(model)['editors_5']),
  label = c("Null effect", "Estimated effect")
)
# Visualization
time_int <- list()
time_int[[1]] <- create_time_interaction_plot(fit_ident,raw,ref_lines, 
                                              title = '5+ editors')

# (2) Journals with unknown number of editors
model <- coxme(
  build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                    editors_vars[-5], composition_vars,
                    '(1|id)','(1|last_86)','(1|republic)'),
  data = periodical_year,ties = 'efron')

ph_ident <- cox.zph(model, transform = "identity")[14] # behaviour across time      
(raw <- data.table(time = ph_ident$time, y = as.vector(ph_ident$y))) # raw points

fit_ident <- lm(ph_ident$y ~ ns(ph_ident$x, df = 2)) # use natural splines to smooth out the residuals
fit_ident <- predict.lm(fit_ident, interval = "confidence")
fit_ident <- as.data.frame(fit_ident) %>% mutate(t = ph_ident$x)

ref_lines <- data.table(
  yintercept = c(0, coef(model)['editors_unk']),
  label = c("Null effect", "Estimated effect")
)
# Visualization
time_int[[2]] <- create_time_interaction_plot(fit_ident,raw,ref_lines, 
                                              title = 'Unknown number of editors')

# Customize plots
time_int[[2]] <- time_int[[2]] + labs(y = "") 

tiff(filename="figures/Fig6.tiff",
     width=16, height=14,units="cm",
     compression="lzw",bg="white",res=1000)
ggarrange(plotlist = time_int, nrow = 1, ncol = 2,
          common.legend = TRUE)
dev.off()

###############################################################################

# ALTERNATIVE SPECIFICATIONS FOR NUMBER OF EDITORS ----

# A lagged version of the time varying version of editor count
setorder(periodical_year, id, last_86)
# Flag each journal's first observed year -- no earlier year exists to lag from
periodical_year[, first_year := last_86 == min(last_86), by = id]
# Lag editors_time_varying by one year within each journal
periodical_year[, editors_time_varying_lag1 :=
                  shift(editors_time_varying, n = 1L, type = "lag"), by = id]
# For the first observation, we use editors at start
periodical_year[first_year == TRUE & !is.na(editors),
                editors_time_varying_lag1 := editors_at_start]

# Create categorical versions 
periodical_year[,editors_at_start_cat := cut(editors_at_start,c(0,2,4,periodical_year[,max(editors_at_start,na.rm=TRUE)]),right=TRUE)]
periodical_year[is.na(editors_at_start_cat), editors_at_start_cat := 'Unknown']
periodical_year[,editors_at_start_cat := factor(editors_at_start_cat,labels=c('1-2 editors','3-4 editors',
                                                                                                '5+ editors','Unknown'))]

periodical_year[,editors_time_varying_cat := cut(editors_time_varying,c(0,2,4,periodical_year[,max(editors_time_varying,na.rm=TRUE)]),right=TRUE)]
periodical_year[is.na(editors_time_varying_cat), editors_time_varying_cat := 'Unknown']
periodical_year[,editors_time_varying_cat := factor(editors_time_varying_cat,labels=c('1-2 editors','3-4 editors',
                                                                                                '5+ editors','Unknown'))]

periodical_year[,editors_time_varying_lag1_cat := cut(editors_time_varying_lag1,c(0,2,4,periodical_year[,max(editors_time_varying_lag1,na.rm=TRUE)]),right=TRUE)]
periodical_year[is.na(editors_time_varying_lag1_cat), editors_time_varying_lag1_cat := 'Unknown']
periodical_year[,editors_time_varying_lag1_cat := factor(editors_time_varying_lag1_cat,labels=c('1-2 editors','3-4 editors',
                                                                                         '5+ editors','Unknown'))]

# Create binary/factor variables and time interactions
periodical_year <- periodical_year %>%
  mutate(
    editors_at_start_34 = if_else(editors_at_start_cat == '3-4 editors', 1, 0),
    editors_at_start_5  = if_else(editors_at_start_cat == '5+ editors',  1, 0),
    editors_time_varying_34 = if_else(editors_time_varying_cat == '3-4 editors', 1, 0),
    editors_time_varying_5  = if_else(editors_time_varying_cat == '5+ editors',  1, 0),
    editors_time_varying_lag1_34 = if_else(editors_time_varying_lag1_cat == '3-4 editors', 1, 0),
    editors_time_varying_lag1_5  = if_else(editors_time_varying_lag1_cat == '5+ editors',  1, 0),
    editors_at_start_5_t = editors_at_start_5 * last_eha_log,
    editors_time_varying_5_t = editors_time_varying_5 * last_eha_log,
    editors_time_varying_lag1_5_t = editors_time_varying_lag1_5 * last_eha_log,
  )

editors_at_start_vars <- c("editors_at_start_34", "editors_at_start_5", "editors_at_start_5_t", 
                           "editors_unk", "editors_unk_t")
editors_time_varying_vars <- c("editors_time_varying_34", "editors_time_varying_5", "editors_time_varying_5_t", 
                           "editors_unk", "editors_unk_t")
editors_time_varying_lag1_vars <- c("editors_time_varying_lag1_34", "editors_time_varying_lag1_5", "editors_time_varying_lag1_5_t", 
                           "editors_unk", "editors_unk_t")

# Fit models ----
models_eds <- list(
  cox1 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                      'log(editors)', composition_vars,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  # Alternatives
  cox2 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                      'log(editors_at_start)', composition_vars,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  cox3 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                      'log(editors_time_varying)', composition_vars,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  cox4 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                      'log(editors_time_varying_lag1)', composition_vars,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  # Total editors
  cox5 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                      editors_vars, composition_vars,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  # Alternatives
  cox6 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                      editors_at_start_vars, composition_vars,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  cox7 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                      editors_time_varying_vars, composition_vars,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  cox8 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                      editors_time_varying_lag1_vars, composition_vars,
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron')
)

# Visualize results
sjPlot::tab_model(models_eds,show.se=TRUE,show.ci=FALSE,digits=2,
                  dv.labels=paste('Model',c(1:8),sep=' '))

# GOF indicators
lapply(models_eds,performance)

###############################################################################

# SOURCES OF THE MISSINGNESS ----

# Editorial information missing
periodicals[,table(is.na(editors))]
miss_model1 <- glm(is.na(editors) ~ cohort + leningrad + moscow + multicity +
                     politics + minorities + religion + music,
                   data = periodicals, 
                   family = binomial(link = "logit"))
summary(miss_model1)
performance((miss_model1))

# End date of the journal missing missing
periodicals[,table(is.na(end))]
miss_model2 <- glm(is.na(end) ~ cohort + leningrad + moscow + multicity +
                     politics + minorities + religion + music + editors_cat,
                   data = periodicals, 
                   family = binomial(link = "logit"))
summary(miss_model2)
performance((miss_model2))

################################################################################

# Coefficient labels shared across all sensitivity and Bayesian sections
coeff_names <- c('Created in 1966-1976','Created in 1977-1986',
                 'Number of convictions (ln)',
                 'Leningrad','Moscow','Several locations',
                 'Rights/Politics','Minorities','Religion/Philosophy','Music',
                 '3-4 editors','5+ editors','5+ editors x Journal age (ln)', 
                 'Unknown number of editors', 'Unknown number of editors x Journal age (ln)',
                 'Female editors','Jewish editors','Non-Russian editors',
                 'Prior samizdat participant')

################################################################################

# SENSITIVITY: MULTIPLE IMPUTATION ----

# Convert to data.frame (mice requires this)
py_df <- as.data.frame(periodical_year)

# Impute editors (raw count), then derive categorical dummies from it.
# editors_unk becomes all-zero after imputation (no longer unknown), so is dropped from formula.
init <- mice(py_df, maxit = 0, printFlag = FALSE)
meth <- init$method
meth[] <- ""
meth["editors"] <- "pmm"  # impute the raw count
meth["editors_34"] <- "~I(as.numeric(editors > 2 & editors <= 4))"  # passive: 3-4 editors
meth["editors_5"] <- "~I(as.numeric(editors > 4))"                 # passive: 5+ editors
meth["editors_5_t"] <- "~I(as.numeric(editors > 4) * last_eha_log)"
meth["editors_unk"] <- "~I(as.numeric(0))"                           # passive: always 0 after imputation
meth["editors_unk_t"] <- "~I(as.numeric(0) * last_eha_log)"

set.seed(0708)
imp <- mice(py_df, m = 50, method = meth,
            predictorMatrix = init$predictorMatrix,
            maxit = 10, printFlag = FALSE)

# editors_unk excluded — zero variance after imputation.
# mice::pool() does not support coxme, so Rubin's rules are applied manually.
mi_models_re <- lapply(1:imp$m, function(i) {
  coxme(
    Surv(onset_eha, last_eha, closing) ~
      midjournals + latejournals +
      repression_log +
      leningrad + moscow + multicity +
      politics + minorities + religion + music +
      editors_34 + editors_5 + editors_5_t +
      women + jews + nonrussians + prev_samizdat +
      (1|id) + (1|last_86) + (1|republic),
    data = complete(imp, i), ties = 'efron'
  )
})

# Manual Rubin's rules pooling
m_imp  <- imp$m
coefs  <- lapply(mi_models_re, coef)
vcovs  <- lapply(mi_models_re, vcov)

Q_bar  <- Reduce('+', coefs) / m_imp          # pooled estimate
U_bar  <- Reduce('+', vcovs) / m_imp          # within-imputation variance
B_diag <- Reduce('+', lapply(coefs, function(q) (q - Q_bar)^2)) / (m_imp - 1) # between
T_diag <- diag(U_bar) + (1 + 1/m_imp) * B_diag  # total variance per coefficient
se_pool <- sqrt(T_diag)

z95 <- qnorm(0.975); z90 <- qnorm(0.950)

summary_mi_re <- data.frame(
  term = names(Q_bar),
  hr   = exp(Q_bar),
  lo   = exp(Q_bar - z95 * se_pool),  hi   = exp(Q_bar + z95 * se_pool),
  lo90 = exp(Q_bar - z90 * se_pool),  hi90 = exp(Q_bar + z90 * se_pool)
)
print(summary_mi_re)

# Complete-case coxme for comparison (same random effects specification)
cc_model <- coxme(
  Surv(onset_eha, last_eha, closing) ~
    midjournals + latejournals +
    repression_log +
    leningrad + moscow + multicity +
    politics + minorities + religion + music +
    editors_34 + editors_5 + editors_5_t +
    women + jews + nonrussians + prev_samizdat +
    (1|id) + (1|last_86) + (1|republic),
  data = periodical_year[!is.na(periodical_year$editors)],
  ties = 'efron'
)
cc_coefs <- coef(cc_model); cc_se <- sqrt(diag(vcov(cc_model)))

# Map R coefficient names → human-readable labels (same as coeff_names, excluding editors_unk)
term_map <- c(
  "midjournals"                 = coeff_names[1],
  "latejournals"                = coeff_names[2],
  "repression_log"              = coeff_names[3],
  "leningradLeningrad"          = coeff_names[4],
  "moscowMoscow"                = coeff_names[5],
  "multicitySeveral locations"  = coeff_names[6],
  "politicsRights/Politics"     = coeff_names[7],
  "minoritiesMinorities"        = coeff_names[8],
  "religionReligion/Philosophy" = coeff_names[9],
  "musicMusic"                  = coeff_names[10],
  "editors_34"                  = coeff_names[11],
  "editors_5"                   = coeff_names[12],
  "editors_5_t"                 = coeff_names[13],
  # coeff_names[14] = 'Unknown number of editors' excluded (zero variance after MI)
  # coeff_names[15] = 'Unknown number of editors x ln(t)' excluded (zero variance after MI)
  "womenWomen"                  = coeff_names[16],
  "jewsJews"                    = coeff_names[17],
  "nonrussiansNon-russians"     = coeff_names[18],
  "prev_samizdatPrior samizdat" = coeff_names[19]
)

label_order <- coeff_names[c(1:13,16:19)]  # same order as main model, without editors_unk

# Build comparison data (both 95% outer and 90% inner CIs)
mi_est <- summary_mi_re %>%
  transmute(term, hr, lo, hi, lo90, hi90,
            model = "Multiple imputation")

cc_est <- data.frame(
  term  = names(cc_coefs),
  hr    = exp(cc_coefs),
  lo    = exp(cc_coefs - z95 * cc_se),
  hi    = exp(cc_coefs + z95 * cc_se),
  lo90  = exp(cc_coefs - z90 * cc_se),
  hi90  = exp(cc_coefs + z90 * cc_se),
  model = "Complete case"
)

compare_est <- bind_rows(mi_est, cc_est) %>%
  mutate(
    label = term_map[term],
    label = factor(label, levels = rev(label_order))  # rev for top-to-bottom ordering
  )

p_mi <- ggplot(compare_est, aes(x = hr, y = label, color = model, shape = model)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = 'red') +
  # Outer interval: 95% CI — thin line
  geom_linerange(aes(xmin = lo, xmax = hi),
                 position = position_dodge(width = 0.5),
                 linewidth = 0.5) +
  # Inner interval: 90% CI — thicker line with point estimate
  geom_pointrange(aes(xmin = lo90, xmax = hi90),
                  position = position_dodge(width = 0.5),
                  linewidth = 2, alpha = 3/4) +
  scale_x_log10() +
  scale_color_manual(values = c("Multiple imputation" = "grey10",
                                "Complete case"       = "grey60")) +
  scale_shape_manual(values  = c("Multiple imputation" = 16,   # filled circle
                                 "Complete case"       = 1)) +  # empty circle
  labs(
    title = "Hazard ratios: multiple imputation vs. complete-case analysis",
    subtitle = "Sensitivity check for missing editor-count data",
    x = "Hazard ratio (90% and 95% CI)", y = NULL, color = NULL, shape = NULL) +
  theme_paper +
  theme(legend.position = "top")

################################################################################

# SENSITIVITY: RIGHT-CENSORING JOURNALS WITH MISSING END DATE AT 1986 ----

# Step 1: copy periodicals and fill in missing end-date journals
periodicals_full <- copy(periodicals)
periodicals_full[is.na(end), `:=`(
  last_86     = 1986L,
  closing     = 0L,
  closingdate_86 = 'after 1986'
)]

# Step 2: recreate person-period dataset with the expanded sample
periodical_year_full <- as.data.table(
  survSplit(data  = periodicals_full,
            cut   = 1955:1986,
            start = 'onset', end = 'last_86', event = 'closing')
)

# Step 3: add all variables needed by the model
periodical_year_full <- periodical_year_full %>%
  mutate(
    onset_eha        = as.numeric(onset - start) + 1,
    last_eha         = as.numeric(last_86  - start) + 1,
    closing          = as.integer(as.logical(closing)),
    midjournals      = if_else(start %in% 1967:1976, 1, 0),
    latejournals     = if_else(start %in% 1977:1986, 1, 0),
    editors_log_z    = datawizard::standardize(log(editors)),
    editors_34       = if_else(editors_cat == '3-4 editors', 1, 0),
    editors_5        = if_else(editors_cat == '5+ editors',  1, 0),
    editors_unk      = if_else(editors_cat == 'Unknown',     1, 0)
  ) %>%
  left_join(repression, by = c('last_86' = 'year')) %>%
  mutate(
    last_eha_log     = log(last_eha),
    editors_5_t      = editors_5 * last_eha_log,
    editors_unk_t    = editors_unk * last_eha_log
  )

# Soviet republic: first segment of the country field (e.g. "Russia|Moscow" → "Russia")
periodical_year_full[, republic := sub("\\|.*", "", country)]

# Step 4: also create a "closed after 1 year" scenario — the pessimistic extreme
periodicals_short <- copy(periodicals)
periodicals_short[is.na(end), `:=`(
  last_86     = start + 1L,
  closing     = 1L,
  closingdate_90 = '1956-1986'
)]

periodical_year_short <- as.data.table(
  survSplit(data  = periodicals_short,
            cut   = 1955:1986,
            start = 'onset', end = 'last_86', event = 'closing')
)

periodical_year_short <- periodical_year_short %>%
  mutate(
    onset_eha        = as.numeric(onset - start) + 1,
    last_eha         = as.numeric(last_86 - start) + 1,
    closing          = as.integer(as.logical(closing)),
    midjournals      = if_else(start %in% 1967:1976, 1, 0),
    latejournals     = if_else(start %in% 1977:1986, 1, 0),
    editors_log_z    = datawizard::standardize(log(editors)),
    editors_34       = if_else(editors_cat == '3-4 editors', 1, 0),
    editors_5        = if_else(editors_cat == '5+ editors',  1, 0),
    editors_unk      = if_else(editors_cat == 'Unknown',     1, 0)
  ) %>%
  left_join(repression, by = c('last_86' = 'year')) %>%
  mutate(
    last_eha_log     = log(last_eha),
    editors_5_t      = editors_5 * last_eha_log,
    editors_unk_t    = editors_unk * last_eha_log
  )

# Soviet republic: first segment of the country field (e.g. "Russia|Moscow" → "Russia")
periodical_year_short[, republic := sub("\\|.*", "", country)]

# Step 5: fit coxme on all three datasets
cens_datasets <- list(
  "Excluded (original)" = periodical_year,
  "Closed after 1 year" = periodical_year_short,
  "Survived to 1986"    = periodical_year_full
)

cens_models <- lapply(cens_datasets, function(d) {
  coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                      editors_vars, composition_vars,
                      '(1|id)', '(1|last_86)', '(1|republic)'),
    data = d, ties = 'efron')
})

# Step 6: compare coefficients — forest plot (same style as MI sensitivity)
z95 <- qnorm(0.975); z90 <- qnorm(0.950)

cens_est <- mapply(function(mod, lbl) {
  b  <- coef(mod)
  se <- sqrt(diag(vcov(mod)))
  data.frame(
    term  = names(b),
    hr    = exp(b),
    lo    = exp(b - z95 * se),
    hi    = exp(b + z95 * se),
    lo90  = exp(b - z90 * se),
    hi90  = exp(b + z90 * se),
    model = lbl,
    stringsAsFactors = FALSE
  )
}, cens_models, names(cens_datasets), SIMPLIFY = FALSE)

# term_map used above excludes editors_unk (zero variance after MI);
# coxme models include it, so extend the map and label order here
term_map_full  <- c(term_map,
                    "editors_unk" = coeff_names[14],
                    'editors_unk_t' = coeff_names[15])
label_order_full <- coeff_names  # all 19 labels, editors_unk included

cens_est <- bind_rows(cens_est) %>%
  mutate(
    label = term_map_full[term],
    label = factor(label, levels = rev(label_order_full))
  )

p_cens <- ggplot(cens_est, aes(x = hr, y = label, color = model, shape = model)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = 'red') +
  geom_linerange(aes(xmin = lo, xmax = hi),
                 position = position_dodge(width = 0.5),
                 linewidth = 0.5) +
  geom_pointrange(aes(xmin = lo90, xmax = hi90),
                  position = position_dodge(width = 0.5),
                  linewidth = 2, alpha = 3/4) +
  scale_x_log10() +
  scale_color_manual(values = c("Excluded (original)" = "grey10",
                                "Closed after 1 year" = "grey50",
                                "Survived to 1986" = "grey80")) +
  scale_shape_manual(values  = c("Excluded (original)" = 16,
                                 "Closed after 1 year" = 17,
                                 "Survived to 1986" = 15)) +
  labs(
    title = "Hazard ratios under alternative censoring assumptions",
    subtitle = "Sensitivity check for journals with missing end dates",
    x = "Hazard ratio (90% and 95% CI)", y = NULL, color = NULL, shape = NULL) +
  theme_paper +
  theme(legend.position = "top")

tiff(filename = "figures/Fig_sensitivity.tiff",
     width = 35, height = 18, units = "cm",
     compression = "lzw", bg = "white", res = 1000)
ggarrange(p_mi,p_cens, nrow = 1, ncol = 2,
          common.legend = FALSE)
dev.off()

################################################################################

# COX REGRESSION (CALENDAR TIME, UP TO 1986) ----

# Onset and last by calendar year
periodical_year[, onset_cal       := onset - 1955]
periodical_year[, last_cal        := last_86 - 1955]
# Age of the journal
periodical_year[, journal_age     := last_86 - start] # time-varying: age of journal in each year
periodical_year[, journal_age_log := log(journal_age + 1)]  # log(age + 1) to handle zeros
# Interaction with Journal age (in years) (for calendar-time models)
periodical_year <- periodical_year %>%
  mutate(
    editors_5_age_log = editors_5 * journal_age_log,
    editors_unk_age_log = editors_unk * journal_age_log
  )

build_cox_cal_formula <- function(...) {
  vars <- list(...) %>% compact() %>% unlist()
  formula(str_glue("Surv(onset_cal, last_cal, closing) ~ {paste(vars, collapse = ' + ')}"))
}

# Some variables need (or not) time interactions
age_vars_cal <- c("journal_age_log")
# repression_log cannot go in the model as it is collinear with the hazard function
editors_vars_cal <- c("editors_34", "editors_5", "editors_unk")
editors_vars_int_cal <- c("editors_34", "editors_5", "editors_5_age_log",
                         "editors_unk", "editors_unk_age_log")

# Models
models_cal <- list(
  cox1 = coxme(build_cox_cal_formula(1,                                                                                    
                                     '(1|id)','(1|republic)'),
               data = periodical_year, ties = 'efron'),
  cox2 = coxme(build_cox_cal_formula(age_vars_cal,                                                            
                                     '(1|id)','(1|republic)'),
               data = periodical_year, ties = 'efron'),
  cox3 = coxme(build_cox_cal_formula(age_vars_cal, location_vars,                                
                                     '(1|id)','(1|republic)'),
               data = periodical_year, ties = 'efron'),
  cox4 = coxme(build_cox_cal_formula(age_vars_cal, location_vars, subject_vars,              
                                     '(1|id)','(1|republic)'),
               data = periodical_year, ties = 'efron'),
  cox5 = coxme(build_cox_cal_formula(age_vars_cal, location_vars, subject_vars, 'editors_log_z',
                                     '(1|id)','(1|republic)'),
               data = periodical_year, ties = 'efron'),
  cox6 = coxme(build_cox_cal_formula(age_vars_cal, location_vars, subject_vars, editors_vars_cal,  
                                     '(1|id)','(1|republic)'),
               data = periodical_year, ties = 'efron'),
  cox7 = coxme(build_cox_cal_formula(age_vars_cal, location_vars, subject_vars, editors_vars_cal, composition_vars,
                                     '(1|id)','(1|republic)'),
               data = periodical_year, ties = 'efron'),
  cox8 = coxme(build_cox_cal_formula(age_vars_cal, location_vars, subject_vars, editors_vars_int_cal, composition_vars,
                                     '(1|id)','(1|republic)'),
               data = periodical_year, ties = 'efron')
)

# Visualize results
sjPlot::tab_model(models_cal[2:8], show.se = TRUE, show.ci = FALSE, digits = 2,
                  dv.labels = paste('Model', 2:8, sep = ' '))
models_cal$cox1

# GOF indicators
lapply(models_cal, performance)

# Model assumptions
for (i in transform) { print(cox.zph(models_cal$cox8, transform = i)) }
check_collinearity(models_cal$cox8)

################################################################################

# INTERACTION PRIOR SAMIZDAT EXPERIENCE X LOCATION (MOSCOW AND LENINGRAD) ----

# Extra models
models_interact <- list(
  cox1 = coxme(build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                                 editors_vars, composition_vars,
                                 'prev_samizdat:leningrad','prev_samizdat:moscow',
                                 '(1|id)','(1|last_86)','(1|republic)'),
               data = periodical_year ,ties = 'efron'),
  cox2 = coxme(build_cox_cal_formula(age_vars_cal, location_vars, subject_vars,
                                     editors_vars_int_cal, composition_vars,
                                     'prev_samizdat:leningrad','prev_samizdat:moscow',
                                     '(1|id)','(1|republic)'),
               data = periodical_year, ties = 'efron')
)

# Visualize results
sjPlot::tab_model(models_interact, show.se = TRUE, show.ci = FALSE, digits = 2,
                  dv.labels = paste('Model', 1:2, sep = ' '))

# GOF indicators
lapply(models_interact, performance)

# Model assumptions
for (i in transform) { print(cox.zph(models_interact$cox1, transform = i)) }
for (i in transform) { print(cox.zph(models_interact$cox2, transform = i)) }
check_collinearity(models_interact$cox1)
check_collinearity(models_interact$cox2)

# Visualization
find_coef_name <- function(coef_names, pattern1, pattern2 = NULL, interaction = FALSE) {
  if (!interaction) {
    hits <- coef_names[grepl(pattern1, coef_names, ignore.case = TRUE) &
                         !grepl(":", coef_names, fixed = TRUE)]
  } else {
    hits <- coef_names[grepl(":", coef_names, fixed = TRUE) &
                         grepl(pattern1, coef_names, ignore.case = TRUE) &
                         grepl(pattern2, coef_names, ignore.case = TRUE)]
  }
  if (length(hits) == 0) {
    stop(sprintf(
      "Could not find a coefficient matching pattern(s): %s%s. Run print(coef_names) to inspect the actual names.",
      pattern1, if (!is.null(pattern2)) paste0(" / ", pattern2) else ""
    ))
  }
  if (length(hits) > 1) {
    warning(sprintf("Multiple coefficients matched '%s' / '%s' -- using the first: %s",
                    pattern1, pattern2, hits[1]))
  }
  hits[1]
}

# Build the 2x2 (prev_samizdat x location) predicted hazard-ratio grid 
get_hr_grid <- function(model,
                        ps_pattern  = "prev_samizdat",
                        loc_pattern = "leningrad",
                        loc_label   = "Leningrad",
                        ps_labels   = c("No prior samizdat", "Prior samizdat")) {
  
  b <- fixef(model) 
  V <- as.matrix(vcov(model)) 
  dimnames(V) <- list(names(b), names(b))
  
  nm_ps  <- find_coef_name(names(b), ps_pattern)
  nm_loc <- find_coef_name(names(b), loc_pattern)
  nm_int <- find_coef_name(names(b), ps_pattern, loc_pattern, interaction = TRUE)
  
  grid <- expand.grid(prev_samizdat = c(0, 1), location = c(0, 1))
  
  results <- purrr::pmap_dfr(grid, function(prev_samizdat, location) {
    ps  <- prev_samizdat
    loc <- location
    lp  <- ps * b[nm_ps] + loc * b[nm_loc] + ps * loc * b[nm_int]
    
    if (ps == 0 && loc == 0) {
      # reference cell: HR = 1 by definition, no CI to compute
      tibble(prev_samizdat = ps, location = loc,
             HR = 1, conf.low = NA_real_, conf.high = NA_real_)
    } else {
      var_lp <- ps^2 * V[nm_ps, nm_ps] +
        loc^2 * V[nm_loc, nm_loc] +
        (ps * loc)^2 * V[nm_int, nm_int] +
        2 * ps * loc * V[nm_ps, nm_loc] +
        2 * ps * (ps * loc) * V[nm_ps, nm_int] +
        2 * loc * (ps * loc) * V[nm_loc, nm_int]
      se_lp <- sqrt(var_lp)
      tibble(prev_samizdat = ps, location = loc,
             HR = exp(lp),
             conf.low  = exp(lp - 1.96 * se_lp),
             conf.high = exp(lp + 1.96 * se_lp))
    }
  })
  
  results %>%
    mutate(
      city          = loc_label,
      prev_samizdat = factor(prev_samizdat, levels = c(0, 1), labels = ps_labels)
    )
}

# Build one merged data frame per model: 
# the "Other locations" reference rows appear once (not once per city)
build_model_df <- function(model, model_label) {
  len_grid <- get_hr_grid(model, loc_pattern = "leningrad", loc_label = "Leningrad")
  mos_grid <- get_hr_grid(model, loc_pattern = "moscow",   loc_label = "Moscow")
  
  ref_rows <- len_grid %>% filter(location == 0) %>% mutate(city = "Other locations")
  len_rows <- len_grid %>% filter(location == 1)
  mos_rows <- mos_grid %>% filter(location == 1)
  
  bind_rows(ref_rows, len_rows, mos_rows) %>%
    mutate(
      model = model_label,
      city  = factor(city, levels = c("Other locations", "Leningrad", "Moscow"))
    ) %>%
    select(-location)
}

model_labels <- c(
  cox1 = "Age scale",
  cox2 = "Calendar-time scale (late-entry)"
)

plot_df <- bind_rows(
  build_model_df(models_interact$cox1, model_labels["cox1"]),
  build_model_df(models_interact$cox2, model_labels["cox2"])
)

ggplot(plot_df, aes(x = city, y = HR, fill = prev_samizdat)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.65, color = 'grey10') +
  geom_errorbar(aes(ymin = conf.low, ymax = conf.high),
                position = position_dodge(width = 0.75), width = 0.15, na.rm = TRUE) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
  facet_wrap(~ model, ncol = 2) +
  scale_fill_manual(values = c("grey90", "grey50"), name = NULL) +
  labs(x = NULL, y = "Hazard ratio (95% CI)") +
  theme(legend.position = "top")

# Both models yield same results, so we can display only one
plot_df <- as.data.table(plot_df)

p_interaction <- ggplot(plot_df[model == 'Age scale'], aes(x = city, y = HR, fill = prev_samizdat)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.65, color = 'grey10') +
  geom_errorbar(aes(ymin = conf.low, ymax = conf.high),
                position = position_dodge(width = 0.75), width = 0.15, na.rm = TRUE) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
  scale_fill_manual(values = c("grey90", "grey50"), name = NULL) +
  labs(x = NULL, y = "Hazard ratio (95% CI)") +
  theme(legend.position = "top")

tiff(filename = "figures/Fig7.tiff",
     width = 14, height = 10, units = "cm",
     compression = "lzw", bg = "white", res = 1000)
p_interaction
dev.off()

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

p_haz_year <- ggplot(haz_year[end <= 1995], aes(x = end, y = hazard)) +
  # Events
  geom_vline(xintercept = c(1968.5,1979.5,1985.5,1990.5),linetype='dashed',color='red3') +  
  annotate(
    "text", x = 1968.5 - .5, y = .75,  # Adjusted x-position
    label = "Prague Spring",
    hjust = 0.5,  # Right-justify
    vjust = 0.5, # Center vertically
    srt = 90, size = 3, color = "red3", family = "serif") +
  annotate(
    "text", x = 1979.5 - .5, y = .75,
    label = "Crackdown on unofficial intellectuals",
    hjust = 0.5, srt = 90, size = 3, color = "red3", family = "serif") +
  annotate(
    "text", x = 1985.5 - .5, y = .75,
    label = '"Glasnot" and "Perestroika"',
    hjust = 0.5, srt = 90, size = 3, color = "red3", family = "serif" ) +
  annotate(
    "text", x = 1990.5 - .5, y = .75,
    label = "Law on Print",
    hjust = 0.5, srt = 90, size = 3, color = "red3", family = "serif" ) +
  # Main plot
  geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi), color = 'grey30', linetype = 'dashed', alpha = 1/4) +
  geom_line(color = 'grey30') + geom_point(aes(size = at_risk)) +
  scale_size_continuous(range = c(1, 5), guide = "none") +
  geom_text(aes(label = at_risk), vjust = -2, size = 3, color = "grey10", family = "serif") +
  scale_x_continuous(breaks = seq(1955, 1990, 5)) +
  scale_y_continuous(labels = percent_format(scale = 100), limits = c(0, 1)) +
  labs(x = 'Calendar time', y = '(Wilson CI) hazard probability')

# Define periods and compute pooled hazard (sum events / sum at-risk) per period
haz_year[, period := cut(
  end,
  breaks = c(-Inf, 1968, 1979, 1985, 1990, Inf),
  labels = c("1956-1968", "1969-1979", "1980-1985", "1986-1990", "1991-2013")
)]

period_avg <- haz_year[end <= 1999, .( # cut at 2000
  avg_hazard = sum(events) / sum(at_risk),
  xmin = min(end),
  xmax = max(end)
), by = period]
period_avg[period == '1991-2013', period := "1991-1999"] # show only until 1995 for visual reasons
period_avg[period == '1991-1999', xmax := 1995] # show only until 1995 for visual reasons

period_avg[, label := sprintf("%s: %.1f%%", period, avg_hazard * 100)]
period_avg[, xmid := (xmin + xmax) / 2]

p_haz_year <- p_haz_year +
  geom_text(
    data = period_avg,
    aes(x = xmid, y = 0.99, label = label),
    inherit.aes = FALSE,
    color = "grey10", size = 3, family = "serif", fontface = "bold.italic"
  )

tiff(filename = "figures/Fig8.tiff",
     width = 24, height = 12, units = "cm",
     compression = "lzw", bg = "white", res = 1000)
print(p_haz_year)
dev.off()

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
    midjournals    = if_else(start %in% 1967:1976, 1, 0),
    latejournals     = if_else(start %in% 1977:1986, 1, 0),
    editors_log_z    = datawizard::standardize(log(editors)),
    editors_34       = if_else(editors_cat == '3-4 editors', 1, 0),
    editors_5        = if_else(editors_cat == '5+ editors',  1, 0),
    editors_unk      = if_else(editors_cat == 'Unknown',     1, 0),
    # Age of the journal
    journal_age      = last_90 - start,
    # Perestroika effect
    perestroika      = factor(ifelse(last_90 >= 1986, 1, 0))
  ) %>%
  left_join(repression, by = c('last_90' = 'year')) %>%
  mutate(
    # Interactions for standard model
    last_eha_log     = log(last_eha),
    editors_5_t      = editors_5 * last_eha_log,
    editors_unk_t    = editors_unk * last_eha_log,
    perestroika_t    = as.numeric(perestroika == '1') * last_eha_log,
    # Interaction for model with late-entry
    journal_age_log  = log(journal_age + 1),
    editors_5_age_log = editors_5 * journal_age_log,
    editors_unk_age_log = editors_unk * journal_age_log,
    perestroika_journal_age = as.numeric(perestroika == '1') * journal_age_log
  )

# Soviet republic: first segment of the country field (e.g. "Russia|Moscow" → "Russia")
periodical_year_1990[, republic := sub("\\|.*", "", country)]

# Extra models
models_extra <- list(
  cox1 = coxme(build_cox_formula(time_vars, repression_vars, location_vars, subject_vars,
                                 editors_vars, composition_vars,
                                 'perestroika','perestroika_t',
                                 '(1|id)','(1|last_90)','(1|republic)'),
               data = periodical_year_1990 ,ties = 'efron'),
  cox2 = coxme(build_cox_cal_formula(age_vars_cal, location_vars, subject_vars,
                                     editors_vars_int_cal, composition_vars,
                                     'perestroika_journal_age',
                                     '(1|id)','(1|republic)'),
               data = periodical_year_1990, ties = 'efron')
)

# Visualize results
sjPlot::tab_model(models_extra, show.se = TRUE, show.ci = FALSE, digits = 2,
                  dv.labels = paste('Model', 1:2, sep = ' '))

# GOF indicators
lapply(models_extra, performance)

# Model assumptions
for (i in transform) { print(cox.zph(models_extra$cox1, transform = i)) }
for (i in transform) { print(cox.zph(models_extra$cox2, transform = i)) }
check_collinearity(models_extra$cox1)
check_collinearity(models_extra$cox2)

################################################################################

# MARGINAL EFFECTS ----

# Marginal effect plot: Perestroika × process-time interaction (cox1)
# Combined log-HR of perestroika at years-of-activity t: β1 + β2·log(t)
b_per <- coef(models_extra$cox1)['perestroika1']
b_t   <- coef(models_extra$cox1)['perestroika_t']
V_per <- vcov(models_extra$cox1)[c('perestroika1','perestroika_t'),
                                 c('perestroika1','perestroika_t')]

observed <- periodical_year_1990[last_90 %in% 1986:1990]$last_eha

# smooth curve
t_seq  <- seq(1, max(observed), length.out = 1000)
log_t  <- log(t_seq)
lc     <- b_per + b_t * log_t
grad   <- cbind(1, log_t)
se_lc  <- sqrt(rowSums((grad %*% V_per) * grad))
df_per <- data.table(t = t_seq, hr = exp(lc),
                     lo = exp(lc - 1.96 * se_lc),
                     hi = exp(lc + 1.96 * se_lc))
df_per[, sig := lo > 1]

# integer years only, for the points
t_int  <- 1:max(observed)
log_ti <- log(t_int)
lc_i   <- b_per + b_t * log_ti
grad_i <- cbind(1, log_ti)
se_i   <- sqrt(rowSums((grad_i %*% V_per) * grad_i))
df_int <- data.table(t = t_int, hr = exp(lc_i),
                     lo = exp(lc_i - 1.96 * se_i),
                     hi = exp(lc_i + 1.96 * se_i))
df_int[, sig := lo > 1]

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
  labs(x = 'Journal age (in years)', y = 'Hazard ratio (Perestroika vs. pre-1986)',
       caption = 'Log scale. Shaded band: 95% CI (delta method)') +
  theme(legend.position = c(0.15, 0.85))

tiff(filename = "figures/Fig9.tiff",
     width = 14, height = 10, units = "cm",
     compression = "lzw", bg = "white", res = 1000)
p_perestroika
dev.off()

################################################################################