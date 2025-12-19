################################################################################
## SAMIZDAT PROJECT
## (5) CONDITIONAL LOGIT MODELS
## R script written by Jose Luis Estevez (University of Helsinki)
## Date: Dec 18th, 2025
################################################################################

# R PACKAGES REQUIRED
library(data.table);library(tidyverse);library(dplyr) # for data wrangling
library(modelsummary);library(ggstatsplot);library(sjPlot) # for summarizing data
library(igraph)
library(geosphere) # for geographic distances
library(survival) # for conditional logit models
library(mclogit)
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
# Sort memberships by editor, then by start year, then by end year
setorder(memberships, editor, start, end)
# Create moves by looking at all membership pairs
# Create moves by looking at consecutive memberships
moves <- memberships[, {
  if (.N > 1) {
    potential_moves <- list()
    
    for (i in 1:(.N-1)) {
      journal_i <- journal[i]
      journal_j <- journal[i+1]
      start_i <- start[i]
      start_j <- start[i+1]
      end_i <- end[i]
      end_j <- end[i+1]
      
      # Skip if same journal
      if (journal_i == journal_j) next
      
      # Determine direction based on start year, then end year
      if (start_i < start_j) {
        # Older → newer
        sender <- journal_i
        receiver <- journal_j
        move_year <- start_j
      } else if (start_i > start_j) {
        # Older → newer (shouldn't happen given sorting, but just in case)
        sender <- journal_j
        receiver <- journal_i
        move_year <- start_i
      } else {
        # Same start year - check end years
        if (end_i < end_j) {
          # Earlier end → later end
          sender <- journal_i
          receiver <- journal_j
          move_year <- start_j
        } else if (end_i > end_j) {
          # Earlier end → later end (shouldn't happen given sorting, but just in case)
          sender <- journal_j
          receiver <- journal_i
          move_year <- start_i
        } else {
          # Same start AND same end - choose randomly
          if (runif(1) < 0.5) {
            sender <- journal_i
            receiver <- journal_j
            move_year <- start_j
          } else {
            sender <- journal_j
            receiver <- journal_i
            move_year <- start_i
          }
        }
      }
      potential_moves[[length(potential_moves) + 1]] <- data.table(
        sender = sender,
        receiver = receiver,
        move_year = move_year
      )
    }
    
    if (length(potential_moves) > 0) {
      rbindlist(potential_moves)
    }
  }
}, by = editor]

# Remove duplicate moves (same sender-receiver pairs)
moves <- unique(moves, by = c("editor", "sender", "receiver"))
# Remove reversals
moves[, keep := TRUE]
setorder(moves, editor, move_year)
for (ed in unique(moves$editor)) {
  editor_moves <- moves[editor == ed]
  previous_moves <- character(0)
  
  for (i in seq_len(nrow(editor_moves))) {
    current_move <- paste(editor_moves$sender[i], editor_moves$receiver[i], sep = "->")
    reverse_move <- paste(editor_moves$receiver[i], editor_moves$sender[i], sep = "->")
    
    if (reverse_move %in% previous_moves) {
      moves[editor == ed][i, keep := FALSE]
    } else {
      previous_moves <- c(previous_moves, current_move)
    }
  }
}
moves <- moves[keep == TRUE]
# Final clean dataset
moves <- moves[, .(editor, sender, receiver, move_year)]
moves[, id := 1:.N]

# Some descriptives
nrow(moves) # 150  moves
moves[,length(unique(editor))] # 110 editors
moves[,table(table(editor))] # Mostly one move per editor

# ============================================
# 3. ALL POTENTIAL ALTERNATIVES ----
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
}, by = .(id, editor, sender, receiver)]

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

# First, expand periodicals to include all cities
# Split the 'city' variable which contains up to 3 cities separated by '|'
periodicals_expanded <- periodicals[, {
  cities_split <- strsplit(city, "\\|")[[1]]
  .(city_expanded = cities_split)
}, by = .(id, main_city, city)]

# Add coordinates for each city
periodicals_expanded <- left_join(
  periodicals_expanded,
  cities[, .(city, long, lat)],
  by = c('city_expanded' = 'city')
)

# Remove rows with missing coordinates
periodicals_expanded <- periodicals_expanded[!is.na(long) & !is.na(lat)]

# Calculate minimum distance ONLY for pairs in choice_set
choice_set[, distance := {
  # Get coordinates for sender
  sender_coords <- periodicals_expanded[id == sender, .(long, lat)]
  # Get coordinates for receiver
  receiver_coords <- periodicals_expanded[id == receiver_option, .(long, lat)]
  
  if (nrow(sender_coords) == 0 || nrow(receiver_coords) == 0) {
    NA_real_
  } else if (sender == receiver_option) {
    0
  } else {
    # Calculate all pairwise distances and return minimum
    min(distm(sender_coords, receiver_coords, fun = distHaversine)) / 1000
  }
}, by = .(sender, receiver_option)]

# Log transform distance
choice_set[, distance_log := log(distance + 1)]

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
# 8. DATA CHECKS ----
# ============================================

cat("\n=== DATA QUALITY CHECKS ===\n")

# Check for missing values
cat("\nMissing values:\n")
print(colSums(is.na(choice_set[, .(distance_log, start,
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
  var_btw_min = var(btw_minorities, na.rm = TRUE), 
  var_btw_rel = var(btw_religion, na.rm = TRUE), 
  var_btw_mus = var(btw_music, na.rm = TRUE) 
), by = id]

cat("Variables with zero variance in ANY choice set:\n")
print(colSums(variance_check[, -1] == 0, na.rm = TRUE))

# Summary statistics
cat("\nSummary of standardized variables:\n")
print(summary(choice_set[, .(distance_log, 
                             start,
                             editors_log, 
                             editors_sender_log)]))

cat("\nHomophily variable distributions:\n")
print(choice_set[, .(
  btw_politics = mean(btw_politics),
  btw_minorities = mean(btw_minorities),
  btw_religion = mean(btw_religion),
  btw_music = mean(btw_music)
)])

################################################################################

# ============================================
# SAMPLE ALTERNATIVES IN THE CHOICE SETS ----
# ============================================

# Function to apply distance filter
filter_distance <- function(data, max_distance) {
  data %>% 
    filter(distance <= max_distance) %>%
    group_by(id) %>%
    filter(n() > 1) %>%  # Exclude choice sets with only 1 alternative
    ungroup() %>%
    as.data.table(.)
}

# Function to reduce choice sets
reduce_choice_set <- function(data, max_alternatives = 4, seed = 0708) {
  set.seed(seed)
  
  data %>%
    group_by(id) %>%
    mutate(n_choices = n()) %>%
    ungroup() %>%
    group_by(id) %>%
    filter(chosen == 1 | 
             (chosen == 0 & n_choices <= max_alternatives + 1) |
             (chosen == 0 & n_choices > max_alternatives + 1 & 
                row_number() %in% sample(which(chosen == 0), min(max_alternatives, sum(chosen == 0))))) %>%
    select(-n_choices) %>%
    ungroup() %>%
    group_by(id) %>%
    filter(n() > 1) %>%  # Exclude choice sets with only 1 alternative after reduction
    ungroup() %>%
    as.data.table(.)
}

# Use only complete cases
comp_cases <- complete.cases(choice_set[,.(distance,start,start_sender,editors_sender,editors)])
choice_set <- choice_set[comp_cases,]

# Apply filters
choice_set_500 <- filter_distance(choice_set, max_distance = 500)
choice_set_100 <- filter_distance(choice_set, max_distance = 100)

# Apply reduction to all datasets
choice_set_reduced <- reduce_choice_set(choice_set)
choice_set_500_reduced <- reduce_choice_set(choice_set_500)
choice_set_100_reduced <- reduce_choice_set(choice_set_100)

# Verify the reduction for all datasets
summarize_choice_set <- function(data, name) {
  data %>% 
    group_by(id) %>% 
    summarise(!!name := n()) %>%
    ungroup()
}

# Create summaries
summaries <- list(
  full = summarize_choice_set(choice_set, "N_full"),
  full_reduced = summarize_choice_set(choice_set_reduced, "N_full_reduced"),
  cs_500 = summarize_choice_set(choice_set_500, "N_500"),
  cs_500_reduced = summarize_choice_set(choice_set_500_reduced, "N_500_reduced"),
  cs_100 = summarize_choice_set(choice_set_100, "N_100"),
  cs_100_reduced = summarize_choice_set(choice_set_100_reduced, "N_100_reduced")
)

# Merge all summaries
final_df <- Reduce(function(x, y) left_join(x, y, by = 'id'), summaries)

# View results
head(final_df, 12)

# View options per journal
table(final_df$N_full_reduced, useNA = 'always')
table(final_df$N_500_reduced, useNA = 'always')
table(final_df$N_100_reduced, useNA = 'always')

# ============================================
# STANDARDIZE NUMERIC VARIABLES ----
# ============================================

# Define choice sets
choice_sets <- list(
  full = choice_set_reduced,
  cs_500 = choice_set_500_reduced,
  cs_100 = choice_set_100_reduced
)

# Apply standardization to each dataset
for (dataset_name in names(choice_sets)) {
  
  # Get the current dataset
  dt <- choice_sets[[dataset_name]]
  
  # Standardize across entire dataset (NOT per editor!)
  dt[, `:=`(
    distance_log_z = as.numeric(scale(distance_log)),
    editors_log_z = as.numeric(scale(editors_log)),
    editors_sender_log_z = as.numeric(scale(editors_sender_log)),
    start_sender_z = as.numeric(scale(start_sender)),
    start_z = as.numeric(scale(start))
  )]
  
  # Create interaction terms between start years and between editors
  dt[, `:=`(
    start_int = start_z * start_sender_z,
    editors_log_int = editors_log_z * editors_sender_log_z
  )]
  
  # Update the list (in case you're working with copies)
  choice_sets[[dataset_name]] <- dt
}

# Use always thre reduced versions
choice_set <- choice_sets$full
choice_set_500 <- choice_sets$cs_500
choice_set_100 <- choice_sets$cs_100

rm(choice_set_reduced);rm(choice_set_500_reduced);rm(choice_set_100_reduced)

################################################################################

# ============================================
# UNI AND BIVARIATE DESCRIPTIVES ----
# ============================================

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
         btw_politics_moscow_cat = as.factor(btw_politics_moscow))

# Summary statistic of actual movements
datasummary_skim(choice_set[chosen == '1',.(distance_log, start, start_int,
                                            editors_log, editors_log_int,
                                            politics, minorities, religion, music,
                                            btw_politics_cat, btw_minorities_cat, 
                                            btw_religion_cat, btw_music_cat,
                                            in_leningrad_cat, in_moscow_cat,
                                            politics_leningrad_cat,politics_moscow_cat,
                                            btw_politics_leningrad_cat,btw_politics_moscow_cat)])

# Summary statistic of whole choice set
datasummary_skim(choice_set[,.(chosen_cat, distance_log, start, start_int,
                               editors_log, editors_log_int,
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

# ============================================
# CONDITIONAL LOGIT MODELS ----
# ============================================

# Define model formulas
formulas <- list(
  m1 = chosen ~ distance_log_z + start_z + start_int +
    editors_log_z + editors_log_int +
    politics + minorities + religion + music + 
    strata(id),
  m2 = chosen ~ distance_log_z + start_z + start_int +
    editors_log_z + editors_log_int +
    politics + minorities + religion + music +
    btw_politics +  
    strata(id),
  m3 = chosen ~ distance_log_z + start_z + start_int +
    editors_log_z + editors_log_int +
    politics + minorities + religion + music +
    btw_politics + 
    politics_leningrad + politics_moscow + 
    strata(id)
)

# Models' labels
lbs <- c('Basic', 'Thematic homophily', 'Politics x Moscow/Leningrad')

# Run all models across all datasets
models <- list()

for (dataset_name in names(choice_sets)) {
  cat(sprintf("\n=== Running models on %s ===\n", dataset_name))
  models[[dataset_name]] <- list()
  
  for (i in 1:length(formulas)) {
    model_name <- paste0("m", i)
    cat(sprintf("  %s: %s\n", model_name, lbs[i]))
    
    models[[dataset_name]][[model_name]] <- clogit(
      formula = formulas[[i]],
      data = choice_sets[[dataset_name]],
      method = "exact"
    )
  }
}

lbs <- c("Choice set: All active journals",
         "Choice set <= 500km",
         "Choice set <= 100km")

# Plot results
sjPlot::tab_model(c(models$full, models$cs_500, models$cs_100),
                  show.se=TRUE,show.ci=FALSE,digits=2,
                  dv.labels=rep(lbs, each = 3))

################################################################################

# ============================================
# CONDITIONAL LOGIT MODELS WITH RANDOM EFFECT ----
# ============================================

# Define model formulas for mclogit with random effects
formulas_mclogit <- list(
  m1 = cbind(chosen, id) ~ distance_log_z + start_z + start_int +
    editors_log_z + editors_log_int +
    politics + minorities + religion + music,
  
  m2 = cbind(chosen, id) ~ distance_log_z + start_z + start_int +
    editors_log_z + editors_log_int +
    politics + minorities + religion + music +
    btw_politics,
  
  m3 = cbind(chosen, id) ~ distance_log_z + start_z + start_int +
    editors_log_z + editors_log_int +
    politics + minorities + religion + music +
    btw_politics + 
    politics_leningrad + politics_moscow
)

# Run models with random effects for editor
models_mclogit <- list()

for (dataset_name in names(choice_sets)) {
  cat(sprintf("\n=== Running mclogit models on %s ===\n", dataset_name))
  models_mclogit[[dataset_name]] <- list()
  
  for (i in 1:length(formulas_mclogit)) {
    model_name <- paste0("m", i)
    cat(sprintf("  %s: %s\n", model_name, lbs[i]))
    
    models_mclogit[[dataset_name]][[model_name]] <- mclogit(
      formula = formulas_mclogit[[i]],
      data = choice_sets[[dataset_name]],
      random = ~ 1 | receiver_option  # Random intercept by editor
    )
  }
}

lbs <- c("Choice set: All active journals",
         "Choice set <= 500km",
         "Choice set <= 100km")

# Plot results
sjPlot::tab_model(c(models_mclogit$full, models_mclogit$cs_500, models_mclogit$cs_100),
                  show.se=TRUE,show.ci=FALSE,digits=2,
                  dv.labels=rep(lbs, each = 3))

################################################################################

# ============================================
# MULTILEVEL MODELS ----
# ============================================

# Define model formulas
model_formulas <- list(
  m1 = chosen ~ distance_log_z + 
    start_z + start_int +
    editors_log_z + editors_log_int + 
    politics + minorities + religion + music +
    (1 | id) + (1 | editor) + (1 | sender) + (1 | receiver),
  m2 = chosen ~ distance_log_z + 
    start_z + start_int +
    editors_log_z + editors_log_int + 
    politics + minorities + religion + music +
    btw_politics +
    (1 | id) + (1 | editor) + (1 | sender) + (1 | receiver),
  m3 = chosen ~ distance_log_z + 
    start_z + start_int +
    editors_log_z + editors_log_int + 
    politics + minorities + religion + music +
    btw_politics +
    politics_leningrad + politics_moscow +
    (1 | id) + (1 | editor) + (1 | sender) + (1 | receiver),
  m4 = chosen ~ distance_log_z + 
    start_z + start_int +
    editors_log_z + editors_log_int + 
    politics + minorities + religion + music +
    btw_politics +
    politics_leningrad + politics_moscow +
    btw_politics_leningrad + btw_politics_moscow +
    (1 | id) + (1 | editor) + (1 | sender) + (1 | receiver)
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

# View models
sjPlot::tab_model(ml_models,
                  show.se=TRUE,show.ci=FALSE,digits=2,
                  dv.labels=rep(lbs, each = 4))

################################################################################

# ============================================
# BAYESIAN MULTILEVEL LOGIT MODELS ----
# ============================================

# Priors
fixed_effects_prior <- set_prior("normal(0, 2)", class = "b")
random_effects_prior <- set_prior("student_t(3, 0, 1)", class = "sd")
my_priors <- c(fixed_effects_prior, random_effects_prior)

# Define model formulas for Bayesian estimation
bayes_formulas <- list(
  full_model = bf(chosen ~ distance_log_z + 
                    start_z + start_int +
                    editors_log_z + editors_log_int + 
                    politics + minorities + religion + music +
                    btw_politics +
                    politics_leningrad + politics_moscow +
                    btw_politics_leningrad + btw_politics_moscow +
                    (1 | id) + (1 | editor) + (1 | sender) + (1 | receiver))
)

# Fit all Bayesian models on all choice sets
bayes_models <- list()
model_name <- "full_model"  # Define model_name before using it

for(cs_name in names(choice_sets)) {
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
      data = choice_sets[[cs_name]],
      seed = 0708
    )
}

# Save results
saveRDS(bayes_models, "bayes_logit_models.rds") # save the models

# ============================================
# VISUALIZE THE RESULTS ----
# ============================================

# Plot results
sjPlot::tab_model(bayes_models,
                  show.se=TRUE,show.ci=FALSE,digits=2)

# Function to visualize results
plot_colored_intervals <- function(fixef, new_names, exclude_intercept = TRUE, show_y_axis = TRUE) {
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
    geom_vline(xintercept = 1, linetype = "dashed") +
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
      labels = if(show_y_axis) rev(new_names$names) else NULL
    ) +
    labs(x = "Posteriors (89% and 95% CI)", y = NULL) +
    scale_x_log10() +
    theme_paper
  
  # Conditionally remove y-axis elements
  if (!show_y_axis) {
    plot <- plot + theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank()
    )
  }
  
  return(plot)
}

# Visualize the results
# Names of the coefficients to be displayed
model_params <- c("Intercept",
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
                  "Rights/Politics in Leningrad",
                  "Rights/Politics in Moscow",
                  "Between Rights/Politics in Leningrad",
                  "Between Rights/Politics in Moscow")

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
    names = model_params)
  
  # Create plot - only show y-axis for first plot
  plots[[i]] <- plot_colored_intervals(fixef_samples, new_names = new_names, show_y_axis = (i == 1))
}

# Add subtitles 
plots[[1]] <- plots[[1]] + labs(subtitle = expression(bold('Active journals')))
plots[[2]] <- plots[[2]] + labs(subtitle = expression(bold('Active journals within 500km')))
plots[[3]] <- plots[[3]] + labs(subtitle = expression(bold('Active journals within 100km')))

# Export visualization
tiff(filename="figures/Fig13.tiff",
     width=24, height=10,units="cm", 
     compression="lzw",bg="white",res=1000)
ggarrange(plotlist = plots,
          nrow = 1, ncol = 3,
          widths = c(2, 1, 1)) 
dev.off()

################################################################################