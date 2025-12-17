################################################################################
## SAMIZDAT PROJECT
## (5) CONDITIONAL LOGIT MODELS
## R script written by Jose Luis Estevez (University of Helsinki)
## Date: Dec 16th, 2025
################################################################################

# R PACKAGES REQUIRED
library(data.table);library(tidyverse);library(dplyr) # for data wrangling
library(modelsummary);library(ggstatsplot);library(sjPlot) # for summarizing data
library(igraph)
library(geosphere) # for geographic distances
library(survival) # for conditional logit models
library(mclogit) # for random-effects conditional logit models
library(lme4) # for multi-level version
library(brms) # for Bayesian estimation
library(sjPlot) # for model visualization
library(ggpubr) # for plotting reasons

# Clean the environment
rm(list = ls())

# Load data
load('data/data5_samizdat_periodicals.RData')

# Set theme for plots 
source('0_Samizdat_theme.R')
theme_set(theme_paper)

################################################################################

# ============================================
# 1. CREATE EDGELIST FROM BIPARTITE GRAPH ----
# ============================================

# Extract editor-journal connections
mtx <- as.matrix(as_adjacency_matrix(bip_graph))
mtx <- mtx[rownames(mtx) %in% participants$Participant,
           colnames(mtx) %in% periodicals$id]
mtx <- mtx[rowSums(mtx) > 1, ]  # Keep only  connecting multiple journals

# Create editor-journal pairs
editor_journal <- mtx %>%
  as.data.frame() %>%
  mutate(editor = rownames(.)) %>%
  pivot_longer(cols = -editor, names_to = "journal", values_to = "member") %>%
  filter(member == 1) %>%
  select(editor, journal)

# Create pairwise combinations of journals per editor
edgelist <- editor_journal %>%
  group_by(editor) %>%
  summarise(combinations = list(combn(journal, 2, simplify = FALSE))) %>%
  unnest(combinations) %>%
  mutate(
    journal1 = sapply(combinations, `[`, 1),
    journal2 = sapply(combinations, `[`, 2)
  ) %>%
  select(editor, journal1, journal2) %>%
  as.data.table()

# ============================================
# 2. DETERMINE MOVE DIRECTION USING TIME ----
# ============================================

# Add temporal information
edgelist <- periodicals[, .(id, start, end)] %>%
  {left_join(edgelist, ., by = c('journal1' = 'id'))} %>%
  {left_join(., periodicals[, .(id, start, end)], by = c('journal2' = 'id'))}

# If end date missing, use start date
edgelist[is.na(end.x), end.x := start.x]
edgelist[is.na(end.y), end.y := start.y]

# Expand memberships to person-year-journal timeline
memberships <- rbind(
  edgelist[, .(editor, journal = journal1, start = start.x, end = end.x)],
  edgelist[, .(editor, journal = journal2, start = start.y, end = end.y)]
) %>% unique()

timeline <- memberships[, .(year = start:end), by = .(editor, journal, start)]

# Handle overlaps - keep journal with latest start date
setorder(timeline, editor, year, -start)
timeline_clean <- timeline[, .SD[1], by = .(editor, year)]

# Create moves (consecutive journal changes)
setorder(timeline_clean, editor, year)

moves <- timeline_clean[, {
  if (.N > 1) {
    changed <- journal[-1] != journal[-.N]
    if (any(changed)) {
      from_j <- journal[-.N][changed]
      to_j <- journal[-1][changed]
      years <- year[-1][changed]
      
      # Track and remove reversals
      keep <- rep(TRUE, length(from_j))
      previous_moves <- character(0)
      
      for (i in seq_along(from_j)) {
        current_move <- paste(from_j[i], to_j[i], sep = "->")
        reverse_move <- paste(to_j[i], from_j[i], sep = "->")
        
        if (reverse_move %in% previous_moves) {
          keep[i] <- FALSE
        } else {
          previous_moves <- c(previous_moves, current_move)
        }
      }
      
      data.table(
        sender = from_j[keep],
        receiver = to_j[keep],
        move_year = years[keep]
      )
    }
  }
}, by = editor]

moves <- moves[, .(editor, sender, receiver, move_year)]

# Add ID to moves
moves[,id := 1:nrow(moves)]

# Some descriptives
nrow(moves) # 133 moves
moves[,table(table(editor))] # Mostly one move per editor

# ============================================
# 3. CREATE CHOICE SET ----
# ============================================

# Prepare active journals per year
periodical_year <- periodical_year[, .(id, start, last)]
periodical_year[is.na(last), last := start] # when end missing, consider they lasted one year
periodical_year[,start := NULL]
setnames(periodical_year, c("journal", "year"))

# Generate choice set: all journals active during ANY year the receiver was active (excluding sender)
choice_set <- moves[, {
  # Get the years when the receiver journal was active
  receiver_years <- periodical_year[journal == receiver, year]
  
  # Get all journals active in any of those years
  available_journals <- periodical_year[year %in% receiver_years, unique(journal)]
  available_journals <- setdiff(available_journals, sender)
  
  data.table(
    receiver_option = available_journals,
    chosen = as.integer(available_journals == receiver)
  )
}, by = .(id, editor, sender, receiver, move_year)]

# ============================================
# 4. ADD JOURNAL CHARACTERISTICS ----
# ============================================

# Select relevant variables
journal_vars <- periodicals[, .(
  id, moscow, leningrad, country, start,
  politics, minorities, religion, music, editors
)]

# Turn into 0-1 factor form
journal_vars[,politics := factor(as.numeric(politics == "Rights/Politics"))]
journal_vars[,minorities := factor(as.numeric(minorities == "Minorities"))]
journal_vars[,religion := factor(as.numeric(religion == "Religion/Philosophy"))]
journal_vars[,music := factor(as.numeric(music == "Music"))]

# Helper function to join and rename (PRESERVING DATA.TABLE)
add_journal_vars <- function(dt, journal_col, suffix) {
  n_rows_before <- nrow(dt)
  vars_temp <- copy(journal_vars)
  
  old_names <- names(vars_temp)
  new_names <- c(journal_col, paste0(old_names[-1], suffix))
  setnames(vars_temp, old_names, new_names)
  
  result <- merge(dt, vars_temp, by = journal_col, all.x = TRUE, sort = FALSE)
  
  if (nrow(result) != n_rows_before) {
    warning(sprintf("Row count changed from %d to %d", n_rows_before, nrow(result)))
  }
  
  return(result)
}

# Add sender, receiver, and receiver_option characteristics
choice_set <- add_journal_vars(choice_set, 'sender', '_sender')
choice_set <- add_journal_vars(choice_set, 'receiver', '_receiver')
choice_set <- add_journal_vars(choice_set, 'receiver_option', '')

# ============================================
# 5. ADJUST EDITOR COUNTS ----
# ============================================

# Subtract the moving editor from receiver_option only when chosen
choice_set[, editors := ifelse(chosen == 1, editors - 1, editors)]

# Use logarithm (adding 1 to handle zeros)
choice_set[, `:=`(
  editors_sender_log = log(editors_sender), # editors_sender cannot be zero
  editors_log = log(editors + 1) # after substracting 1, this can be zero
)]

# ============================================
# 6. ADD GEOGRAPHICAL DISTANCES ----
# ============================================

# Add city coordinates to periodicals (if not already done)
periodicals <- left_join(periodicals,cities[,.(city,long,lat)],
                         by=c('main_city' = 'city'))

# Calculate distance matrix
dist_matrix <- distm(periodicals[, .(long, lat)], fun = distHaversine) / 1000
#dist_matrix[is.na(dist_matrix)] <- median(dist_matrix[upper.tri(dist_matrix)], na.rm = TRUE)

# Convert to data.table format
rownames(dist_matrix) <- colnames(dist_matrix) <- periodicals$id
dist_data <- as.data.table(dist_matrix, keep.rownames = "sender")
dist_data <- melt(dist_data, id.vars = "sender", 
                  variable.name = "receiver_option", 
                  value.name = "distance")

# Join distance to choice set (using data.table syntax)
choice_set <- dist_data[choice_set, on = .(sender, receiver_option)]

# Log transform distance
choice_set[, distance_log := log(distance + 1)]
# Categorical version
choice_set[,distance_cat := factor(cut(distance,c(-Inf,100,250,Inf), left=TRUE),
                                   levels = c('(250, Inf]','(-Inf,100]','(100,250]'),
                                   labels = c('>250 km','<=100 km', '101-250 km'))]
choice_set[,table(distance_cat)]

# ============================================
# 7. INTERACTION TERMS ----
# ============================================

# Do we have movements from all themes to all themes?
choice_set[chosen == 1,table(politics_sender, politics_receiver)]
choice_set[chosen == 1,table(minorities_sender, minorities_receiver)]
choice_set[chosen == 1,table(religion_sender, religion_receiver)]
choice_set[chosen == 1,table(music_sender, music_receiver)]

# Homophily indicators (same category in sender and receiver)
choice_set[, `:=`(
  btw_politics = as.integer(politics_sender == '1' & politics == '1'),
  btw_minorities = as.integer(minorities_sender == '1' & minorities == '1'),
  btw_religion = as.integer(religion_sender == '1' & religion == '1'),
  btw_music = as.integer(music_sender == '1' & music == '1')
)]

# In Moscow and Leningrad
choice_set[, `:=`(
  in_leningrad = as.integer(leningrad_sender == 'Leningrad' & leningrad == 'Leningrad'),
  in_moscow = as.integer(moscow_sender == 'Moscow' & moscow_sender == 'Moscow')
)]

# Politics Moscow and Leningrad
choice_set[, `:=`(
  politics_leningrad = as.integer(in_leningrad == 1 & politics == '1'),
  politics_moscow = as.integer(in_moscow == 1 & politics == '1'),
  # Between politics in Moscow and Leningrad
  btw_politics_leningrad = as.integer(in_leningrad == 1 & btw_politics == 1),
  btw_politics_moscow = as.integer(in_moscow == 1 & btw_politics == 1)
)]

# ============================================
# 8. STANDARDIZE NUMERIC VARIABLES ----
# ============================================

# Standardize across entire dataset (NOT per editor!)
choice_set[, `:=`(
  distance_log_z = as.numeric(scale(distance_log)),
  editors_log_z = as.numeric(scale(editors_log)),
  editors_sender_log_z = as.numeric(scale(editors_sender_log)),
  start_sender_z = as.numeric(scale(start_sender)),
  start_z = as.numeric(scale(start))
)]

# ============================================
# 9. DATA CHECKS ----
# ============================================

cat("\n=== DATA QUALITY CHECKS ===\n")

# Check for missing values
cat("\nMissing values:\n")
print(colSums(is.na(choice_set[, .(distance_cat, start,
                                   editors_log, editors_sender_log,
                                   btw_politics, btw_minorities,
                                   btw_religion, btw_music)])))

# Check that each choice set has exactly one chosen
cat("\nChoices per move:\n")
print(table(choice_set[, sum(chosen), by = id]$V1))

# Check variance of key variables within choice sets
cat("\nWithin-choice-set variance (should be > 0):\n")
variance_check <- choice_set[, .(
  var_distance = var(distance_log, na.rm = TRUE),
  var_start = var(start, na.rm = TRUE),
  var_editors = var(editors_log, na.rm = TRUE),
  var_btw_pol = var(btw_politics, na.rm = TRUE),
  var_btw_min = var(btw_minorities, na.rm = TRUE), # 126 out of 133
  var_btw_rel = var(btw_religion, na.rm = TRUE), # 118 out of 133
  var_btw_mus = var(btw_music, na.rm = TRUE) # 105 out of 133
), by = id]

cat("Variables with zero variance in ANY choice set:\n")
print(colSums(variance_check[, -1] == 0, na.rm = TRUE))

# Summary statistics
cat("\nSummary of standardized variables:\n")
print(summary(choice_set[, .(distance_log_z, 
                             start_z,
                             editors_log_z, 
                             editors_sender_log_z)]))

cat("\nHomophily variable distributions:\n")
print(choice_set[, .(
  btw_politics = mean(btw_politics),
  btw_minorities = mean(btw_minorities),
  btw_religion = mean(btw_religion),
  btw_music = mean(btw_music)
)])

################################################################################

# UNI AND BIVARIATE DESCRIPTIVES ----

# Turn variables into factors
choice_set <- choice_set %>%
  mutate(chosen_cat = as.factor(chosen),
         btw_politics_cat = as.factor(btw_politics),
         btw_minorities_cat = as.factor(btw_minorities),
         btw_religion_cat = as.factor(btw_religion),
         btw_music_cat = as.factor(btw_music),
         in_leningrad_cat = as.factor(in_leningrad),
         in_moscow_cat = as.factor(in_moscow),
         politics_leningrad_cat = as.factor(politics_leningrad),
         politics_moscow_cat = as.factor(politics_moscow),
         btw_politics_leningrad_cat = as.factor(btw_politics_leningrad),
         btw_politics_moscow_cat = as.factor(btw_politics_moscow),
         start_int = start_z * start_sender_z,
         editors_log_int = editors_log_z * editors_sender_log_z)

# Summary statistic of actual movements
datasummary_skim(choice_set[chosen == '1',.(distance, start, start_int,
                                            editors, editors_log_int,
                                            politics, minorities, religion, music,
                                            btw_politics_cat, btw_minorities_cat, 
                                            btw_religion_cat, btw_music_cat,
                                            in_leningrad_cat, in_moscow_cat,
                                            politics_leningrad_cat,politics_moscow_cat,
                                            btw_politics_leningrad_cat,btw_politics_moscow_cat)])

# Summary statistic of whole choice set
datasummary_skim(choice_set[,.(chosen_cat, distance, start, start_int,
                               editors, editors_log_int,
                               politics, minorities, religion, music,
                               btw_politics_cat, btw_minorities_cat, 
                               btw_religion_cat, btw_music_cat,
                               in_leningrad_cat, in_moscow_cat,
                               politics_leningrad_cat,politics_moscow_cat,
                               btw_politics_leningrad_cat,btw_politics_moscow_cat)])

# Bivariate descriptive
p1 <- ggcorrmat(
  data = choice_set %>% 
    dplyr::select(chosen, distance_log_z, start_z, start_int,
                  editors_log_z, editors_log_int,
                  politics, minorities, religion, music,
                  btw_politics, 
                  in_leningrad,in_moscow,
                  politics_leningrad,politics_moscow,
                  btw_politics_leningrad, btw_politics_moscow) %>%
    mutate(across(everything(), as.numeric)) %>%
    as.data.table(.),
  type='parametric',
  matrix.type = "lower",
  colors = c("red","white","royalblue"),
  ggtheme = theme_paper
)

# Add labels
lbs <- c("Journal choice","Distance in km (ln)", 
         "Start year", "Start year x Start year (previous journal)",
         "Editors (ln)", "Editors (ln) x Editors (previous journal) (ln)",
         "Rights/Politics", "Minorities", "Religion/Philosophy", "Music",
         "Between Rights/Politics",
         "In Leningrad","In Moscow",
         "Rights/Politics in Leningrad","Rights/Politics in Moscow",
         "Between Rights/Politics in Leningrad","Between Rights/Politics in Moscow")

tiff(filename="figures/Fig12.tiff",
     width=20, height=20,units="cm", 
     compression="lzw",bg="white",res=1000)
p1 + theme(legend.position = c(0.15,0.75),
           axis.text.y = element_text(size = 10),
           axis.text.x = element_text(size = 10)) +
  scale_x_discrete(labels = lbs[-1]) +
  scale_y_discrete(labels = lbs[-length(lbs)])
dev.off()

################################################################################

# CONDITIONAL LOGIT MODELS ----

# Object
models <- list()

# ============================================
# 1. BASIC MODELS ----
# ============================================

models[[1]] <- clogit(
  chosen ~ distance_log_z + start_z + start_int +
    strata(id),
  data = choice_set
)

# Editors
models[[2]] <- clogit(
  chosen ~ distance_log_z + start_z + start_int +
    editors_log_z + editors_log_int + 
    strata(id),
  data = choice_set
)

# Thematic focus
models[[3]] <- clogit(
  chosen ~ distance_log_z + start_z + start_int +
    editors_log_z + editors_log_int +
    politics + minorities + religion + music +
    strata(id),
  data = choice_set
)

# Thematic homophily
models[[4]] <- clogit(
  chosen ~ distance_log_z + start_z + start_int +
    editors_log_z + editors_log_int +
    politics + minorities + religion + music +
    btw_politics +
    strata(id),
  data = choice_set
)

# Differences in Moscow/Leningrad
models[[5]] <- clogit(
  chosen ~ distance_log_z + start_z + start_int +
    editors_log_z + editors_log_int +
    politics + minorities + religion + music +
    btw_politics +
    #in_lenigrad + in_moscow + this cannot be estimated with stratification
    politics_leningrad + politics_moscow +
    strata(id),
  data = choice_set
)

# Differences in homophily Moscow/Leningrad
models[[6]] <- clogit(
  chosen ~ distance_log_z + start_z + start_int +
    editors_log_z + editors_log_int +
    politics + minorities + religion + music +
    btw_politics + 
    politics_leningrad + politics_moscow +
    btw_politics_leningrad + btw_politics_moscow +
    strata(id),
  data = choice_set
)

# Models' labels
lbs <- c(
  '(1) Distance & novelty', 
  '(2) Editorial size',
  '(3) Themes', 
  '(4) Thematic homophily',
  '(5) Politics x Moscow/Leningrad',
  '(6) Between Politics x Moscow/Leningrad')

# View models
sjPlot::tab_model(models,
                  show.se=TRUE,show.ci=FALSE,digits=2,
                  dv.labels=lbs)

# ============================================
# 2. ALTERNATIVE CHOICE SET CONDITIONED ON DISTANCE ----
# ============================================

# Makes sense to eliminate options far away
choice_set_500 <- choice_set %>% 
  filter(id %in% choice_set[chosen == 1 & (in_leningrad | in_moscow | distance <= 500), id]) %>% # remove moves beyond 500 km
  filter(in_leningrad | in_moscow | distance <= 500) %>% # journals in a radius of 500 km
  as.data.table(.)

choice_set_100 <- choice_set %>% 
  filter(id %in% choice_set[chosen == 1 & (in_leningrad | in_moscow | distance <= 100), id]) %>% # remove moves beyond 100 km
  filter(in_leningrad | in_moscow | distance <= 100) %>% # journals in a radius of 100 km
  as.data.table(.)

# How many options per journal we have??
large_cs <- choice_set %>% group_by(id) %>% summarise(N = n())
cs_500 <- choice_set_500 %>% group_by(id) %>% summarise(N = n())
setnames(cs_500, c('id', 'N_500'))
cs_100 <- choice_set_100 %>% group_by(id) %>% summarise(N = n())
setnames(cs_100, c('id', 'N_100'))

list_of_dfs <- list(large_cs, cs_500, cs_100)
final_df <- Reduce(function(x, y) left_join(x, y, by = 'id'), list_of_dfs)
head(final_df,20) # see result

# ============================================
# 3. FORMULAS ----
# ============================================

# Without random effects
full_formula <- chosen ~ distance_log_z + start_z + start_int +
  editors_log_z + editors_log_int +
  politics + minorities + religion + music +
  btw_politics + 
  politics_leningrad + politics_moscow +
  strata(id)

# With random effects
formula_re <- cbind(chosen, id) ~ distance_log_z + start_z + start_int +
  editors_log_z + editors_log_int +
  politics + minorities + religion + music +
  btw_politics +
  politics_leningrad + politics_moscow

# ============================================
# 4. MODELS WITH REDUCED CHOICE SET AND RANDOM EFFECTS ----
# ============================================

# 2.1) <= 500 KM radius
models[[6]] <- clogit(
  formula = full_formula,
  data = choice_set_500
)

# Random intercept per receiving journal 
# (random effects per editor do not work: insufficient within-choice variance)
models[[7]] <- mclogit(
  formula = formula_re,
  data = choice_set_500,
  random = list(~ 1 | receiver_option)
)

# 2.2) <= 100 KM radius
models[[8]] <- clogit(
  formula = full_formula,
  data = choice_set_100
)

models[[9]] <- mclogit(
  formula = formula_re,
  data = choice_set_500,
  random = list(~ 1 | receiver_option)
)

# Models' labels
lbs <- c(lbs[-6],
         '(6) Choice set <= 500km',
         '(7) Choise set <= 500km (RE)',
         '(8) Choise set <= 100km',
         '(9) Choise set <= 100km (RE)')

# View models
sjPlot::tab_model(models,
                  show.se=TRUE,show.ci=FALSE,digits=2,
                  dv.labels=lbs)

################################################################################

# MULTILEVEL MODELS ----

# Define choice sets
choice_sets <- list(
  full = choice_set,
  cs_500 = choice_set_500,
  cs_100 = choice_set_100
)

# Define model formulas
model_formulas <- list(
  m1 = chosen ~ distance_log_z + 
    start_z + start_int +
    editors_log_z + editors_log_int + 
    politics + minorities + religion + music +
    btw_politics + 
    (1 | id) + (1 | editor),
  
  m2 = chosen ~ distance_log_z + 
    start_z + start_int +
    editors_log_z + editors_log_int + 
    politics + minorities + religion + music +
    btw_politics + 
    in_leningrad + in_moscow +
    (1 | id) + (1 | editor),
  
  m3 = chosen ~ distance_log_z + 
    start_z + start_int +
    editors_log_z + editors_log_int + 
    politics + minorities + religion + music +
    btw_politics + 
    in_leningrad + in_moscow +
    politics_leningrad + politics_moscow +
    (1 | id) + (1 | editor),
  
  m4 = chosen ~ distance_log_z + 
    start_z + start_int +
    editors_log_z + editors_log_int + 
    politics + minorities + religion + music +
    btw_politics + 
    in_leningrad + in_moscow +
    politics_leningrad + politics_moscow +
    btw_politics_leningrad + btw_politics_moscow +
    (1 | id) + (1 | editor)
)

# Fit all models on all choice sets
ml_models <- list()

for (cs_name in names(choice_sets)) {
  for (model_name in names(model_formulas)) {
    
    cat(sprintf("Fitting %s on %s...\n", model_name, cs_name))
    
    ml_models[[paste(cs_name, model_name, sep = "_")]] <- 
      glmer(model_formulas[[model_name]], 
            data = choice_sets[[cs_name]], 
            family = binomial(link = 'logit'))
  }
}

# Define lables
lbs <- rep(c("Choice set: All active journals",
             "Choice set <= 500km",
             "Choice set <= 100km"),
           each = 4)

# View models
sjPlot::tab_model(ml_models,
                  show.se=TRUE,show.ci=FALSE,digits=2,
                  dv.labels=lbs)

################################################################################

# BAYESIAN MULTILEVEL LOGIT MODELS ----

# ============================================
# 1. FIT THE MODELS ----
# ============================================

# Priors
fixed_effects_prior <- set_prior("normal(0, 2)", class = "b")
random_effects_prior <- set_prior("student_t(3, 0, 1)", class = "sd")
my_priors <- c(fixed_effects_prior, random_effects_prior)

# Define model formulas for Bayesian estimation
bayes_formulas <- list(
  m1 = bf(chosen ~ distance_log_z + 
            start_z + start_int +
            editors_log_z + editors_log_int + 
            politics + minorities + religion + music +
            btw_politics + 
            (1 | id) + (1 | editor)),
  
  m2 = bf(chosen ~ distance_log_z + 
            start_z + start_int +
            editors_log_z + editors_log_int + 
            politics + minorities + religion + music +
            btw_politics + 
            in_leningrad + in_moscow +
            (1 | id) + (1 | editor)),
  
  m3 = bf(chosen ~ distance_log_z + 
            start_z + start_int +
            editors_log_z + editors_log_int + 
            politics + minorities + religion + music +
            btw_politics + 
            in_leningrad + in_moscow +
            politics_leningrad + politics_moscow +
            (1 | id) + (1 | editor)),
  
  m4 = bf(chosen ~ distance_log_z + 
            start_z + start_int +
            editors_log_z + editors_log_int + 
            politics + minorities + religion + music +
            btw_politics + 
            in_leningrad + in_moscow +
            politics_leningrad + politics_moscow +
            btw_politics_leningrad + btw_politics_moscow +
            (1 | id) + (1 | editor))
)

# Fit all Bayesian models only on small choice set
bayes_models <- list()

for(model_name in names(bayes_formulas)) {
  cat(sprintf("Fitting Bayesian %s on %s...\n", model_name, cs_name))
  
  bayes_models[[paste(cs_name, model_name, sep = "_")]] <- 
    brm(
      formula = bayes_formulas[[model_name]],
      family = bernoulli(link = "logit"),
      prior = my_priors,
      cores = parallel::detectCores(),
      chains = 8, 
      iter = 2000,
      warmup = 1000,
      data = choice_set_100,
      seed = 0708
    )
}

# Save results
saveRDS(bayes_models, "bayes_logit_models.rds") # save the models

# ============================================
# 2. VISUALIZE THE RESULTS ----
# ============================================

# Plot results
sjPlot::tab_model(bayes_models,
                  show.se=TRUE,show.ci=FALSE,digits=2)

# Function to visualize results
plot_colored_intervals <- function(fixef, new_names, exclude_intercept = TRUE) {
  # Compute intervals on the log-odds scale (no transformation)
  intervals_data <- bayesplot::mcmc_intervals_data(
    fixef,
    prob = 0.89, prob_outer = 0.95,
    point_est = "mean"
  )
  
  # Exponentiate to odds ratios for plotting and color determination
  intervals_data$ll <- exp(intervals_data$ll)
  intervals_data$l <- exp(intervals_data$l)
  intervals_data$m <- exp(intervals_data$m)
  intervals_data$h <- exp(intervals_data$h)
  intervals_data$hh <- exp(intervals_data$hh)
  
  # Optionally exclude intercept
  if (exclude_intercept) {
    intervals_data <- intervals_data[!grepl("Intercept", intervals_data$parameter), ]
    new_names <- new_names[!grepl("Intercept", new_names$comp_names), ]
  }
  
  # Determine colors based on 89% interval position (around 1 for odds ratios)
  intervals_data$color <- ifelse(intervals_data$l < 1 & intervals_data$h < 1, "red",
                                 ifelse(intervals_data$l > 1 & intervals_data$h > 1, "blue", "darkgray"))
  
  # Create the plot
  plot <- ggplot(intervals_data) +
    geom_segment(
      aes(x = ll, xend = hh, y = parameter, yend = parameter, color = color),
      linewidth = 0.5
    ) +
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
    scale_color_identity() +
    scale_y_discrete(
      limits = rev(new_names$comp_names),
      labels = rev(new_names$names)
    ) +
    labs(x = "Posteriors (89% and 95% CI)", y = NULL) +
    scale_x_log10() +
    theme_paper
  
  return(plot)
}

# Visualize the results
# Names of the coefficients to be displayed
coeff_names <- c("Intercept",
                 "Distance in km (ln)", 
                 "Start year",
                 "Start year × Start year (previous journal)",
                 "Editors (ln)",
                 "Editors (ln) x Editors (previous journal) (ln)",
                 "Rights/Politics",
                 "Minorities",
                 "Religion/Philosophy",
                 "Music",
                 "Between Rights/Politics",
                 "In Leningrad",
                 "In Moscow",
                 "Rights/Politics in Leningrad",
                 "Rights/Politics in Moscow",
                 "Between Rights/Politics in Leningrad",
                 "Between Rights/Politics in Moscow")

model_params <- list(
  model1 = coeff_names[1:11],
  model2 = coeff_names[1:13],
  model3 = coeff_names[1:15],
  model4 = coeff_names[1:17]
)

# Loop through all three models
plots <- list()
for(i in seq_along(bayes_models)) {
  # Extract variables
  all_vars <- variables(bayes_models[[i]])
  b_vars <- grep("^b_", all_vars, value = TRUE)
  fixef_samples <- as.matrix(bayes_models[[i]], variable = b_vars)
  
  # Create labels
  new_names <- data.frame(
    comp_names = colnames(fixef_samples),
    names = model_params[[i]])
  
  # Create plot
  plots[[i]] <- plot_colored_intervals(fixef_samples, new_names = new_names)
}

# Add subtitles and axis labels
plots[[1]] <- plots[[1]] + labs(subtitle = expression(bold('Basic')),
                                x = "")
plots[[2]] <- plots[[2]] + labs(subtitle = expression(bold('Location')),
                                x = "")
plots[[3]] <- plots[[3]] + labs(subtitle = expression(bold('Right/Politics x Location')))
plots[[4]] <- plots[[4]] + labs(subtitle = expression(bold('Between Right/Politics x Location')))

# Export visualization
tiff(filename="figures/Fig13.tiff",
     width=24, height=16,units="cm", 
     compression="lzw",bg="white",res=1000)
ggarrange(plotlist = plots,
          nrow = 2, ncol = 2,
          labels=LETTERS[1:6],
          heights = c(0.8, 1)) 
dev.off()

################################################################################