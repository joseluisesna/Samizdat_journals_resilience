################################################################################
## SAMIZDAT PROJECT
## (5) CONDITIONAL LOGIT MODELS
## R script written by Jose Luis Estevez (University of Helsinki)
## Date: Jul 21st, 2026
################################################################################

# R PACKAGES REQUIRED
library(data.table);library(tidyverse);library(dplyr) # for data wrangling
library(modelsummary);library(ggstatsplot);library(sjPlot) # for summarizing data
library(igraph)
library(geosphere) # for geographic distances
library(survival) # for conditional logit models
library(mclogit)
library(lme4) # for multi-level version
library(sjPlot) # for model visualization
library(ggpubr) # for plotting reasons
library(MuMIn) # for marginal R-squares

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

# Extract participant-journal connections
mtx <- as.matrix(as_adjacency_matrix(bip_graph))
mtx <- mtx[rownames(mtx) %in% participants$Participant,
           colnames(mtx) %in% periodicals$id]
mtx <- mtx[rowSums(mtx) > 1, ]  # Keep only  connecting multiple journals

# Create participant-journal pairs
participant_journal <- mtx %>%
  as.data.frame() %>%
  mutate(participant = rownames(.)) %>%
  pivot_longer(cols = -participant, names_to = "journal", values_to = "member") %>%
  filter(member == 1) %>%
  select(participant, journal)

# Create pairwise combinations of journals per participant
edgelist <- participant_journal %>%
  group_by(participant) %>%
  summarise(combinations = list(combn(journal, 2, simplify = FALSE))) %>%
  unnest(combinations) %>%
  mutate(
    journal1 = sapply(combinations, `[`, 1),
    journal2 = sapply(combinations, `[`, 2)
  ) %>%
  select(participant, journal1, journal2) %>%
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
  edgelist[, .(participant, journal = journal1, start = start.x, end = end.x)],
  edgelist[, .(participant, journal = journal2, start = start.y, end = end.y)]
) %>% unique()
# Sort memberships by participant, then by start year, then by end year
setorder(memberships, participant, start, end)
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
}, by = participant]

# Remove duplicate moves (same sender-receiver pairs)
moves <- unique(moves, by = c("participant", "sender", "receiver"))
# Remove reversals
moves[, keep := TRUE]
setorder(moves, participant, move_year)
for (ed in unique(moves$participant)) {
  participant_moves <- moves[participant == ed]
  previous_moves <- character(0)
  
  for (i in seq_len(nrow(participant_moves))) {
    current_move <- paste(participant_moves$sender[i], participant_moves$receiver[i], sep = "->")
    reverse_move <- paste(participant_moves$receiver[i], participant_moves$sender[i], sep = "->")
    
    if (reverse_move %in% previous_moves) {
      moves[participant == ed][i, keep := FALSE]
    } else {
      previous_moves <- c(previous_moves, current_move)
    }
  }
}
moves <- moves[keep == TRUE]
# Final clean dataset
moves <- moves[, .(participant, sender, receiver, move_year)]
moves[, id := 1:.N]

# Some descriptives
nrow(moves) # 150  moves
moves[,length(unique(participant))] # 110 participants
moves[,table(table(participant))] # Mostly one move per participant

# ============================================
# 3. ALL POTENTIAL ALTERNATIVES ----
# ============================================

# Prepare active journals per year
periodicals_all <- copy(periodicals)
periodicals_all[is.na(end), `:=`(
  end     = start + 1L, # wehn end missing, consider they lasted 1 year
  closing     = 1L
)]

periodical_year <- as.data.table(
  survSplit(data  = periodicals_all,
            cut   = 1955:periodicals_all[, max(end, na.rm = TRUE)],
            start = 'onset', end = 'end', event = 'closing')
)

periodical_year <- periodical_year[, .(id, start, end)]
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
}, by = .(id, participant, sender, receiver)]

# ============================================
# 4. ADD JOURNAL CHARACTERISTICS ----
# ============================================

# Select relevant variables
journal_vars <- periodicals[, .(
  id, moscow, leningrad, country, start,
  politics, minorities, religion, music, participants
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
# 5. ADJUST PARTICIPANT COUNTS ----
# ============================================

# Subtract the moving participant from receiver_option only when chosen
choice_set[, participants := ifelse(chosen == 1, participants - 1, participants)]

# Use logarithm (adding 1 to handle zeros)
choice_set[, `:=`(
  participants_sender_log = log(participants_sender), # participants_sender cannot be zero
  participants_log = log(participants + 1) # after substracting 1, this can be zero
)]

# Absolute difference in journal size (mirrors ERGM's journ_size_diff_log)
choice_set[, participants_diff_log := log(abs(participants_sender - participants) + 1)]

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

# Temporal gap between journals (mirrors ERGM's log_year_diff)
choice_set[, year_diff_log := log(abs(start_sender - start) + 1)]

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
  in_moscow = as.integer(moscow_sender == 'Moscow' & moscow == 'Moscow')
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
                                   participants_log, participants_sender_log,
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
  var_participants = var(participants_log, na.rm = TRUE),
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
                             participants_log, 
                             participants_sender_log)]))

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
reduce_choice_set <- function(data, max_alternatives = 5, seed = 0708) {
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
comp_cases <- complete.cases(choice_set[,.(distance,start,start_sender,participants_sender,participants)])
choice_set <- choice_set[comp_cases,]

# Apply 160km filter (~100 miles, matching ERGM spatial constraint)
choice_set_160 <- filter_distance(choice_set, max_distance = 160)

# Apply reduction to all datasets
choice_set_reduced <- reduce_choice_set(choice_set)
choice_set_160_reduced <- reduce_choice_set(choice_set_160)

# Verify the reduction
summarize_choice_set <- function(data, name) {
  data %>%
    group_by(id) %>%
    summarise(!!name := n()) %>%
    ungroup()
}

summaries <- list(
  full = summarize_choice_set(choice_set, "N_full"),
  full_reduced = summarize_choice_set(choice_set_reduced, "N_full_reduced"),
  cs_160 = summarize_choice_set(choice_set_160, "N_160"),
  cs_160_reduced = summarize_choice_set(choice_set_160_reduced, "N_160_reduced")
)

final_df <- Reduce(function(x, y) left_join(x, y, by = 'id'), summaries)

head(final_df, 12)
table(final_df$N_full_reduced, useNA = 'always')
table(final_df$N_160_reduced, useNA = 'always')

# ============================================
# STANDARDIZE NUMERIC VARIABLES ----
# ============================================

# Define choice sets
choice_sets <- list(
  full = choice_set_reduced,
  cs_160 = choice_set_160_reduced
)

# Apply standardization
for (dataset_name in names(choice_sets)) {
  dt <- choice_sets[[dataset_name]]

  # Standardize across entire dataset (NOT per participant!)
  dt[, `:=`(
    distance_log_z = as.numeric(scale(distance_log)),
    start_z = as.numeric(scale(start)),
    year_diff_log_z = as.numeric(scale(year_diff_log)),
    participants_log_z = as.numeric(scale(participants_log)),
    participants_diff_log_z = as.numeric(scale(participants_diff_log))
  )]

  choice_sets[[dataset_name]] <- dt
}

choice_set <- choice_sets$full
choice_set_160 <- choice_sets$cs_160

rm(choice_set_reduced);rm(choice_set_160_reduced)

# City subsets (mirrors ERGM approach of running separate models per city)
# Filter by sender city; re-standardize within each subset
standardize_vars <- function(dt) {
  dt[, `:=`(
    distance_log_z = as.numeric(scale(distance_log)),
    start_z = as.numeric(scale(start)),
    year_diff_log_z = as.numeric(scale(year_diff_log)),
    participants_log_z = as.numeric(scale(participants_log)),
    participants_diff_log_z = as.numeric(scale(participants_diff_log))
  )]
  dt
}

choice_set_leningrad <- standardize_vars(choice_set[leningrad_sender == 'Leningrad'])
choice_set_moscow <- standardize_vars(choice_set[moscow_sender == 'Moscow'])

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
datasummary_skim(choice_set[chosen == '1',.(distance_log, start, year_diff_log,
                                            participants_log, participants_diff_log,
                                            politics, minorities, religion, music,
                                            btw_politics_cat, btw_minorities_cat,
                                            btw_religion_cat, btw_music_cat)])

# Summary statistic of whole choice set
datasummary_skim(choice_set[,.(chosen_cat, distance_log, start, year_diff_log,
                               participants_log, participants_diff_log,
                               politics, minorities, religion, music,
                               btw_politics_cat, btw_minorities_cat,
                               btw_religion_cat, btw_music_cat)])

# Bivariate descriptive
p1 <- ggcorrmat(
  data = choice_set %>%
    dplyr::select(chosen, distance_log_z, start_z, year_diff_log_z,
                  participants_log_z, participants_diff_log_z,
                  politics, minorities, religion, music,
                  btw_politics, btw_religion, btw_music) %>%
    mutate(across(everything(), as.numeric)) %>%
    as.data.table(.),
  type='parametric',
  matrix.type = "lower",
  colors = c("red","white","royalblue"),
  ggtheme = theme_paper
)

# Add labels
lbs <- c("Journal choice", "Distance in km (ln)",
         "Start year", "Temporal gap (ln)",
         "Participants (ln)", "Difference in participants (ln)",
         "Rights/Politics", "Minorities", "Religion/Philosophy", "Music",
         "Between Rights/Politics", "Between Religion/Philosophy", "Between Music")

tiff(filename="figures/Fig_bivariate_table_discrete_choice.tiff",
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

# Base formula (mirrors the final ERGM model)
formula_base <- chosen ~ distance_log_z + start_z + year_diff_log_z +
  politics + minorities + religion + music + # no within-choice-set variance
  btw_politics + btw_religion + #btw_music +
  participants_log_z + participants_diff_log_z +
  strata(id)

# Leningrad: no minorities, no distance (always zero within city)
formula_leningrad <- chosen ~ start_z + year_diff_log_z +
  politics + religion + music + # no within-choice-set variance
  btw_politics + btw_religion + #btw_music +
  participants_log_z + participants_diff_log_z +
  strata(id)

# Moscow: no btw_religion, no distance (always zero within city)
formula_moscow <- chosen ~ start_z + year_diff_log_z +
  politics + minorities + religion + music + # no within-choice-set variance
  btw_politics + #btw_music +
  participants_log_z + participants_diff_log_z +
  strata(id)

formulas_by_dataset <- list(
  full = formula_base,
  cs_160 = formula_base,
  leningrad = formula_leningrad,
  moscow = formula_moscow
)

lbs_datasets <- c("All journals", "<=160km", "Leningrad", "Moscow")
all_choice_sets <- list(
  full = choice_set,
  cs_160 = choice_set_160,
  leningrad = choice_set_leningrad,
  moscow = choice_set_moscow
)

# Run model across all four datasets
models <- list()
for (dataset_name in names(all_choice_sets)) {
  cat(sprintf("  Running clogit on %s\n", dataset_name))
  models[[dataset_name]] <- clogit(
    formula = formulas_by_dataset[[dataset_name]],
    data = all_choice_sets[[dataset_name]],
    method = "exact"
  )
}

# Plot results
sjPlot::tab_model(models,
                  show.se=TRUE,show.ci=FALSE,digits=2,
                  dv.labels=lbs_datasets)

################################################################################

# ============================================
# CONDITIONAL LOGIT MODELS WITH RANDOM EFFECT ----
# ============================================

formulas_mclogit_by_dataset <- list(
  full      = cbind(chosen, id) ~ distance_log_z + start_z + year_diff_log_z +
    politics + minorities + religion + music + # no within-choice-set variance
    btw_politics + btw_religion + #btw_music +
    participants_log_z + participants_diff_log_z,
  cs_160    = cbind(chosen, id) ~ distance_log_z + start_z + year_diff_log_z +
    politics + minorities + religion + music + # no within-choice-set variance
    btw_politics + btw_religion + #btw_music +
    participants_log_z + participants_diff_log_z,
  leningrad = cbind(chosen, id) ~ start_z + year_diff_log_z +
    politics + religion + music + # no within-choice-set variance
    btw_politics + btw_religion + #btw_music +
    participants_log_z + participants_diff_log_z,
  moscow    = cbind(chosen, id) ~ start_z + year_diff_log_z +
    politics + minorities + religion + music + # no within-choice-set variance
    btw_politics + #btw_music +
    participants_log_z + participants_diff_log_z
)

# Run models with random effects for receiver journal, across all four datasets
models_mclogit <- list()

for (dataset_name in names(all_choice_sets)) {
  cat(sprintf("  Running mclogit on %s\n", dataset_name))
  models_mclogit[[dataset_name]] <- mclogit(
    formula = formulas_mclogit_by_dataset[[dataset_name]],
    data = all_choice_sets[[dataset_name]],
    random = ~ 1 | receiver_option
  )
}

# Plot results
sjPlot::tab_model(models_mclogit,
                  show.se=TRUE,show.ci=FALSE,digits=2,
                  dv.labels=lbs_datasets)

# Information for the table of results
lapply(models_mclogit, summary)
sapply(models_mclogit, AIC)
sapply(models_mclogit, BIC)

################################################################################

# ============================================
# MULTILEVEL MODELS ----
# ============================================

formulas_glmer_by_dataset <- list(
  full      = chosen ~ distance_log_z + start_z + year_diff_log_z +
    politics + minorities + religion + music + # no within-choice-set variance
    btw_politics + btw_religion + #btw_music +
    participants_log_z + participants_diff_log_z +
    (1 | id) + (1 | participant) + (1 | sender) + (1 | receiver),
  cs_160    = chosen ~ distance_log_z + start_z + year_diff_log_z +
    politics + minorities + religion + music + # no within-choice-set variance
    btw_politics + btw_religion + #btw_music +
    participants_log_z + participants_diff_log_z +
    (1 | id) + (1 | participant) + (1 | sender) + (1 | receiver),
  leningrad = chosen ~ start_z + year_diff_log_z +
    politics + religion + music + # no within-choice-set variance
    btw_politics + btw_religion + #btw_music +
    participants_log_z + participants_diff_log_z +
    (1 | id) + (1 | participant) + (1 | sender) + (1 | receiver),
  moscow    = chosen ~ start_z + year_diff_log_z +
    politics + minorities + religion + music + # no within-choice-set variance
    btw_politics + #btw_music +
    participants_log_z + participants_diff_log_z +
    (1 | id) + (1 | participant) + (1 | sender) + (1 | receiver)
)

# Fit model across all four datasets
ml_models <- list()

for (cs_name in names(all_choice_sets)) {
  cat(sprintf("Fitting glmer on %s...\n", cs_name))
  ml_models[[cs_name]] <- glmer(
    formulas_glmer_by_dataset[[cs_name]],
    data = all_choice_sets[[cs_name]],
    family = binomial(link = 'logit')
  )
}

# View models
sjPlot::tab_model(ml_models,
                  show.se=TRUE,show.ci=FALSE,digits=2,
                  dv.labels=lbs_datasets)

# Information for the table of results
lapply(ml_models, summary)
lapply(ml_models, MuMIn::r.squaredGLMM) # marginal R-square

################################################################################