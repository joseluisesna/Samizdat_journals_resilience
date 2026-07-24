################################################################################
## SAMIZDAT PROJECT
## (6) EXTRA: COX MODELS WITH CITY-LEVEL ECOLOGICAL CONTROLS
## R script written by Jose Luis Estevez (University of Helsinki)
## Date: Jul 24th, 2026
################################################################################

# R PACKAGES REQUIRED
library(data.table);library(tidyverse) # for data wrangling
library(modelsummary);library(ggstatsplot);library(scales);library(sjPlot) # for summarizing data
library(ggpubr);library(RColorBrewer);library(patchwork);library(gridExtra) # for visualization purposes
library(stringr) # for detection of text patterns
library(MASS) # for Box-Cox transformation
library(survival) # for event-history analyses
library(coxme) # for mixed-effects event-history analyses
library(lattice) # for checking random effects
library(performance) # for checking models' assumptions

# Clean the environment
rm(list = ls())

# Load data
load('data/data5_samizdat_periodicals.RData')

# Set theme for plots 
source('0_Samizdat_theme.R')
theme_set(theme_paper)

################################################################################

# Build binary factors for Art & Literature
flag_patterns <- c(literature = 'Art|Literature')
flag_labels   <- c(literature = 'Art/Literature')
for (nm in names(flag_patterns)) {
  periodical_year_whole[, (nm) := factor(str_detect(subject, flag_patterns[[nm]]),
                                         levels = c(FALSE, TRUE),
                                         labels = c('Else', flag_labels[[nm]]))]
}

# Number of journals per topics  and year
topics <- c('politics','minorities','religion','music','literature')
topics_wide <- periodical_year_whole[, c(.(N = .N), lapply(.SD, function(x) sum(x != 'Else'))),
                                     by = end, .SDcols = topics]

# Entropy
binom_entropy <- function(p) {
  p <- p / 100
  fifelse(p %in% c(0, 1), 0, -p*log2(p) - (1-p)*log2(1-p))
}
topics_wide[, pluralism := rowMeans(sapply(.SD, binom_entropy)), .SDcols = topics]
topics_wide[, pluralism_norm := {
  p <- unlist(.SD) / sum(unlist(.SD))
  -sum(p * log2(p), na.rm = TRUE)
}, by = end, .SDcols = topics]

# Long format 
topics_long <- melt(topics_wide, id.vars = c('end','N','pluralism','pluralism_norm'),
                    variable.name = 'topics', value.name = 'N_topic')

topics_long[, topics := factor(topics,
                               levels = c('politics','religion','minorities','music','literature'),
                               labels = c('Rights/Politics','Religion/Philosophy', 'Minorities','Music','Art/Literature'))]

# How about pluralism per year and main city?
# Number of journals per topics, year, and city
topics_wide_city <- periodical_year_whole[, c(.(N_city = .N), 
                                              lapply(.SD, function(x) sum(x != 'Else'))),
                                          by = .(end, main_city), 
                                          .SDcols = topics]

# Entropy
topics_wide_city[, pluralism_city := rowMeans(sapply(.SD, binom_entropy)), .SDcols = topics]
topics_wide_city[, pluralism_norm_city := {
  p <- unlist(.SD) / sum(unlist(.SD))
  -sum(p * log2(p), na.rm = TRUE)
}, by = end, .SDcols = topics]

###############################

# Figures

# Shares (%) by year
# For colors
topic_colors <- c(
  'Rights/Politics'      = brewer.pal(3,'Reds')[3],
  'Religion/Philosophy'  = brewer.pal(3,'Oranges')[2],
  'Minorities'           = brewer.pal(3,'Purples')[2],
  'Music'                = brewer.pal(3,'Greens')[3],
  'Art/Literature'       = brewer.pal(3,'Blues')[3]
)

p1 <- ggplot(topics_long[end %in% 1956:1990],
             aes(x = end, y = (N_topic/N * 100), color = topics)) +
  geom_vline(xintercept = c(1968.5,1979.5,1985.5,1990.5),linetype='dashed',color='red3') +  
  annotate(
    "text", x = 1968.5 - 1, y = 90,  # Adjusted x-position
    label = "Prague Spring",
    hjust = 0.5, srt = 90, size = 3, color = "red3", family = "serif") +
  annotate(
    "text", x = 1979.5 - 1, y = 90,
    label = "Crackdown on unofficial intellectuals",
    hjust = 0.5, srt = 90, size = 3, color = "red3", family = "serif") +
  annotate(
    "text", x = 1985.5 - 1, y = 90,
    label = '"Glasnot" and "Perestroika"',
    hjust = 0.5, srt = 90, size = 3, color = "red3", family = "serif" ) +
  annotate(
    "text", x = 1990.5 - 1, y = 90,
    label = "Law on Print",
    hjust = 0.5, srt = 90, size = 3, color = "red3", family = "serif" ) +
  geom_line(alpha = .75) + geom_point(aes(size = N_topic), alpha = 2/3) +
  scale_size_continuous(range = c(1, 5), guide = "none") +
  scale_y_continuous(limits = c(0, 100), labels = scales::label_percent(scale = 1)) +
  scale_color_manual(values = topic_colors) +
  geom_text(aes(label = N_topic), vjust = -2, size = 2, family = "serif", show.legend = FALSE) +
  labs(x = 'calendar time', y = 'Share of all active journals', color = NULL) +
  theme(legend.position = 'top')

# Pluralism norm
ggplot(topics_wide[end %in% 1956:1990],
             aes(x = end, y = pluralism_norm)) +
  geom_line(color = 'grey30') + geom_point(aes(size = N), alpha = 2/3) + 
  scale_size_continuous(range = c(1, 5), guide = "none") +
  geom_text(aes(label = N), vjust = -2, size = 2, color = "grey10", family = "serif") +
  scale_y_continuous(limits = c(0, 2.5)) +
  labs(x = NULL, y = 'Pluralism index score')

# Pluralism norm in main cities
p2 <- ggplot(topics_wide_city[end %in% 1956:1990 & main_city %in% c('Leningrad','Moscow','Novosibirsk')],
             aes(x = end, y = pluralism_norm_city)) +
  geom_vline(xintercept = c(1968.5,1979.5,1985.5,1990.5),linetype='dashed',color='red3') +  
  annotate(
    "text", x = 1968.5 - 1, y = 0,
    label = "Prague Spring",
    hjust = 0, srt = 90, size = 2.25, color = "red3", family = "serif") +
  annotate(
    "text", x = 1979.5 - 1, y = 0,
    label = "Crackdown on unofficial intellectuals",
    hjust = 0, srt = 90, size = 2.25, color = "red3", family = "serif") +
  annotate(
    "text", x = 1985.5 - 1, y = 0,
    label = '"Glasnot" and "Perestroika"',
    hjust = 0, srt = 90, size = 2.25, color = "red3", family = "serif" ) +
  annotate(
    "text", x = 1990.5 - 1, y = 0,
    label = "Law on Print",
    hjust = 0, srt = 90, size = 2.25, color = "red3", family = "serif" ) +
  
  geom_line(color = 'grey30') + geom_point(aes(size = N_city), alpha = 2/3) + 
  scale_size_continuous(range = c(1, 5), guide = "none") +
  geom_text(aes(label = N_city), vjust = -3, size = 1.5, color = "grey10", family = "serif") +
  facet_wrap(~main_city, nrow = 3) +
  scale_y_continuous(limits = c(0, 5.5)) +
  labs(x = 'Calendar time', y = 'Pluralism index score')

# Export plots
tiff(filename="figures/Fig_pluralism.tiff",
     width=28, height=20,units="cm",
     compression="lzw",bg="white",res=1000)
ggarrange(p1,p2, nrow = 1, ncol = 2, widths = c(1.25,1))
dev.off()

################################################################################

# VARIABLES (1956-86) ----

periodical_year <- periodical_year_1986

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
    # Separate categories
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
repression <- repression %>%
  mutate(repression_log = datawizard::standardize(log(repression)))
repression

# Some variables need interactions with time
periodical_year <- periodical_year %>%
  left_join(repression, by = c('last_86' = 'year')) %>% # Join by year (not start year!)
  mutate(
    editors_5_t = editors_5 * log(last_eha),
    editors_unk_t = editors_unk * log(last_eha),
  )

# Soviet republic: first segment of the country field (e.g. "Russia|Moscow" → "Russia")
periodical_year[, republic := sub("\\|.*", "", country)]

###############################

# Ecological factors: active journals and pluralism in the city
periodical_year <- periodical_year %>% 
  left_join(topics_wide_city[,.(end,main_city,N_city,pluralism_norm_city)], 
            by = c('end','main_city'))

#  pluralism_norm_city need to be transformed (i.e, Box-Cox)
range(periodical_year$pluralism_norm_city, na.rm = TRUE) # check range first: always > 0
shift <- if (min(periodical_year$pluralism_norm_city, na.rm = TRUE) <= 0) 1e-4 else 0
bc <- boxcox(lm(I(pluralism_norm_city + shift) ~ 1, data = periodical_year))
lambda <- bc$x[which.max(bc$y)]
periodical_year[, pluralism_norm_city_bc := ((pluralism_norm_city + shift)^lambda - 1) / lambda]

# Add transformations and interation terms
periodical_year <- periodical_year %>%
  mutate(
    active_journals_city = N_city, 
    active_journals_city_log = log(N_city),
    pluralism_norm_city_bc_t = pluralism_norm_city_bc * log(last_eha)
  )

# If location is unknown, these variables must be missing
periodical_year[country == '(Location unknown)' | sineloco == 'Sine loco', active_journals_city := NA]
periodical_year[country == '(Location unknown)' | sineloco == 'Sine loco', active_journals_city_log := NA]
periodical_year[country == '(Location unknown)' | sineloco == 'Sine loco', pluralism_norm_city_bc := NA]

###############################

# VARIABLES (1956-90) ----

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
    editors_34       = if_else(editors_cat == '3-4 editors', 1, 0),
    editors_5        = if_else(editors_cat == '5+ editors',  1, 0),
    editors_unk      = if_else(editors_cat == 'Unknown',     1, 0),
    # Age of the journal
    journal_age      = last_90 - start,
    # Perestroika effect
    perestroika      = factor(ifelse(last_90 >= 1986, 1, 0))
  ) %>%
  left_join(periodicals[, .(id, editors_log, participants_log)], by = 'id') %>%
  left_join(repression, by = c('last_90' = 'year')) %>%
  mutate(
    # Interactions for standard model
    editors_5_t      = editors_5 * log(last_eha),
    editors_unk_t    = editors_unk * log(last_eha),
    perestroika_t    = as.numeric(perestroika == '1') * log(last_eha),
    # Interaction for model with late-entry
    editors_5_age_log = editors_5 * log(journal_age + 1),
    editors_unk_age_log = editors_unk * log(journal_age + 1),
    perestroika_journal_age = as.numeric(perestroika == '1') * log(journal_age + 1)
  )

# Soviet republic: first segment of the country field (e.g. "Russia|Moscow" → "Russia")
periodical_year_1990[, republic := sub("\\|.*", "", country)]

###############################

# Ecological factors: active journals and pluralism in the city
periodical_year_1990 <- periodical_year_1990 %>% 
  left_join(topics_wide_city[,.(end,main_city,N_city,pluralism_norm_city)], 
            by = c('end','main_city'))

#  pluralism_norm_city need to be transformed (i.e, Box-Cox)
range(periodical_year_1990$pluralism_norm_city, na.rm = TRUE) # check range first: always > 0
shift <- if (min(periodical_year_1990$pluralism_norm_city, na.rm = TRUE) <= 0) 1e-4 else 0
bc <- boxcox(lm(I(pluralism_norm_city + shift) ~ 1, data = periodical_year))
lambda <- bc$x[which.max(bc$y)]
periodical_year_1990[, pluralism_norm_city_bc := ((pluralism_norm_city + shift)^lambda - 1) / lambda]

# Add transformations and interation terms
periodical_year_1990 <- periodical_year_1990 %>%
  mutate(
    active_journals_city = N_city, 
    active_journals_city_log = log(N_city),
    pluralism_norm_city_bc_t = pluralism_norm_city_bc * log(last_eha)
  )

# If location is unknown, these variables must be missing
periodical_year_1990[country == '(Location unknown)' | sineloco == 'Sine loco', active_journals_city := NA]
periodical_year_1990[country == '(Location unknown)' | sineloco == 'Sine loco', active_journals_city_log := NA]
periodical_year_1990[country == '(Location unknown)' | sineloco == 'Sine loco', pluralism_norm_city_bc := NA]

################################################################################

# UNI AND BIVARIATE DESCRIPTIVES (1956-1986) ----

datasummary_skim(periodical_year[,.(onset_eha,cessation,
                                    cohort,repression,repression_log,
                                    leningrad,moscow,multicity,
                                    politics,minorities,religion,music,
                                    editors,editors_cat,
                                    women,jews,nonrussians,prev_samizdat,
                                    # Ecology
                                    active_journals_city, active_journals_city_log,
                                    pluralism_norm_city, pluralism_norm_city_bc)])

# Bivariate descriptive
bi_plot <- ggstatsplot::ggcorrmat(
  data = periodical_year %>% 
    dplyr::select(closing,
                  earlyjournals,midjournals,latejournals,
                  leningrad,moscow,multicity,
                  politics,minorities,religion,music,
                  editors_log,
                  women,jews,nonrussians,prev_samizdat,
                  repression_log,
                  active_journals_city_log,
                  pluralism_norm_city_bc) %>%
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
         'Number of convictions (ln)',
         'Number of active journals in the city (ln)',
         'City-level pluralism norm (Box-Cox)')

# Customization
bi_plot + theme(legend.position = c(0.15,0.75),
                axis.text.y = element_text(size = 10),
                axis.text.x = element_text(size = 10)) +
  scale_x_discrete(labels = lbs[-1]) +
  scale_y_discrete(labels = lbs[-length(lbs)])

################################################################################

# COX REGRESSION ----

# Model building function
build_cox_formula <- function(...) {
  vars <- list(...) %>% compact() %>% unlist()
  formula(str_glue("Surv(onset_eha, last_eha, closing) ~ {paste(vars, collapse = ' + ')}")) 
}

time_vars <- c("midjournals", "latejournals")
repression_vars <- c("repression_log")
location_vars <- c("leningrad",'moscow','multicity')
topics_vars <- c("politics", "minorities", "religion", "music")
editors_var <- c("editors_34", "editors_5", "editors_5_t", "editors_unk", "editors_unk_t")
composition_vars <- c("women", "jews", "nonrussians","prev_samizdat")

# Fit models ----
models <- list(
  cox1 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, topics_vars,
                      editors_var, composition_vars, 
                      'active_journals_city_log',
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  cox2 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, topics_vars,
                      editors_var, composition_vars, 
                      'active_journals_city_log','pluralism_norm_city_bc', 'pluralism_norm_city_bc_t',
                      '(1|id)','(1|last_86)','(1|republic)'),
    data = periodical_year,ties = 'efron'),
  cox3 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, topics_vars,
                      editors_var, composition_vars, 
                      'perestroika','perestroika_t',
                      'active_journals_city_log',
                      '(1|id)','(1|last_90)','(1|republic)'),
    data = periodical_year_1990,ties = 'efron'),
  cox4 = coxme(
    build_cox_formula(time_vars, repression_vars, location_vars, topics_vars,
                      editors_var, composition_vars,
                      'perestroika','perestroika_t',
                      'active_journals_city_log','pluralism_norm_city_bc', 'pluralism_norm_city_bc_t',
                      '(1|id)','(1|last_90)','(1|republic)'),
    data = periodical_year_1990,ties = 'efron')
)

# Visualize results
sjPlot::tab_model(models,show.se=TRUE,show.ci=FALSE,digits=2,
                  dv.labels=paste('Model',1:4,sep=' '))

# GOF indicators
lapply(models,performance)

# Model assumptions
# Proportionality  
transform <- c("identity", "km", "rank")
for (i in (transform)) { print(cox.zph(models$cox4, transform = i)) }
# Multi-collinearity
check_collinearity(models$cox4) # moderate correlations
check_model(models$cox4,residual_type = 'normal')

# The last two values do not show... let's do this manually
frm <- as.formula(models$cox4$formulaList[[1]])  
mf  <- model.frame(frm, data = periodical_year_1990)
mm  <- model.matrix(frm, data = mf)
qr(mm)$rank
ncol(mm)

mm_df <- as.data.frame(mm)
mm_df <- mm_df[, colnames(mm_df) != "(Intercept)", drop = FALSE]

proxy_fit <- lm(rnorm(nrow(mm_df)) ~ ., data = mm_df)
check_collinearity(proxy_fit)

################################################################################

# MARGINAL EFFECTS ----

# Marginal effect plot: Pluralism × process-time interaction
b_per <- coef(models$cox4)['pluralism_norm_city_bc']
b_t   <- coef(models$cox4)['pluralism_norm_city_bc_t']
V_per <- vcov(models$cox4)[c('pluralism_norm_city_bc','pluralism_norm_city_bc_t'),
                           c('pluralism_norm_city_bc','pluralism_norm_city_bc_t')]

observed <- periodical_year[last_90 %in% 1986:1990]$last_eha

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

ggplot(df_per, aes(x = t, y = hr, fill = sig, color = sig)) +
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
  scale_y_continuous(limits = c(0.75, 2)) +
  labs(x = 'Journal age (in years)', y = 'Hazard ratio',
       caption = 'Log scale. Shaded band: 95% CI (delta method)') +
  theme(legend.position = c(0.15, 0.85))

################################################################################