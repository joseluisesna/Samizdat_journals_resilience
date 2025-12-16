################################################################################
## SAMIZDAT PROJECT
## (5) CONDITIONAL LOGIT MODELS
## R script written by Jose Luis Estevez (University of Helsinki)
## Date: Dec 14th, 2025
################################################################################

# R PACKAGES REQUIRED
library(data.table);library(tidyverse);library(dplyr) # for data wrangling
library(igraph)
library(geosphere) # for geographic distances
library(survival) # for conditional logit models
library(mclogit) # for random-effects conditional logit models

# Clean the environment
rm(list = ls())

# Load data
load('data/data5_samizdat_periodicals.RData')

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
  btw_music = as.integer(music_sender == '1' & music == '1'),
  # Politics in Moscow and Leningrad
  politics_moscow = as.integer(moscow_sender == 'Moscow' & politics == '1'),
  politics_leningrad = as.integer(leningrad_sender == 'Leningrad' & politics == '1'),
  # Between politics in Moscow and Leningrad
  btw_politics_moscow = as.integer(moscow_sender == 'Moscow' & politics_sender == '1' & politics == '1'),
  btw_politics_leningrad = as.integer(leningrad_sender == 'Leningrad' & politics_sender == '1' & politics == '1')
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

# CONDITIONAL LOGIT MODELS ----

# Object
models <- list()

# ============================================
# 1. BASIC MODELS ----
# ============================================

models[[1]] <- clogit(
  chosen ~ distance_log_z + start_z + start_z:start_sender_z +
    strata(id),
  data = choice_set
)

# Editors
models[[2]] <- clogit(
  chosen ~ distance_log_z + start_z + start_z:start_sender_z +
    editors_log_z + editors_log_z:editors_sender_log_z + 
    strata(id),
  data = choice_set
)

# Thematic focus
models[[3]] <- clogit(
  chosen ~ distance_log_z + start_z + start_z:start_sender_z + 
    editors_log_z + editors_log_z:editors_sender_log_z + 
    politics + minorities + religion + music +
    strata(id),
  data = choice_set
)

# Differences in Moscow/Leningrad
models[[4]] <- clogit(
  chosen ~ distance_log_z + start_z + start_z:start_sender_z + 
    editors_log_z + editors_log_z:editors_sender_log_z + 
    politics + minorities + religion + music +
    politics_leningrad + politics_moscow +
    strata(id),
  data = choice_set
)

# Thematic homophily
models[[5]] <- clogit(
  chosen ~ distance_log_z + start_z + start_z:start_sender_z + 
    editors_log_z + editors_log_z:editors_sender_log_z + 
    politics + minorities + religion + music +
    politics_leningrad + politics_moscow +
    btw_politics + btw_religion + # btw_minorites or btw_music cannot be estimated
    strata(id),
  data = choice_set
)
# Differences in homophily Moscow/Leningrad
models[[6]] <- clogit(
  chosen ~ distance_log_z + start_z + start_z:start_sender_z + 
    editors_log_z + editors_log_z:editors_sender_log_z + 
    politics + minorities + religion + music +
    politics_leningrad + politics_moscow +
    btw_politics + btw_religion +
    btw_politics_leningrad + btw_politics_moscow +
    strata(id),
  data = choice_set
)

# Models' labels
lbs <- c(
  '(1) Distance & novelty', 
  '(2) Editorial size',
  '(3) Themes', 
  '(4) Politics x Moscow/Leningrad',
  '(5) Thematic homophily',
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
  filter(id %in% choice_set[chosen == 1 & distance <= 500, id]) %>% # remove moves beyond 500 km
  filter(distance <= 500) %>% # journals in a radius of 500 km
  as.data.table(.)
choice_set_100 <- choice_set %>%
  filter(id %in% choice_set[chosen == 1 & distance <= 100, id]) %>% # remove moves beyond 100 km
  filter(distance <= 100) %>% # journals in a radius of 100 km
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
# 3. RANDOM EFFECT INDICATOR PER JOURNAL PAIR ----
# ============================================

# Using random terms
# Random intercepts per editor (~ 1 | editor) do not work!!
# Create undirected pair identifier (alphabetically sorted)
choice_set_500[, journal_pair := paste(pmin(sender, receiver_option), 
                                       pmax(sender, receiver_option))]
choice_set_100[, journal_pair := paste(pmin(sender, receiver_option), 
                                       pmax(sender, receiver_option))]

# Formulas
full_formula <- chosen ~ distance_log_z + start_z + start_z:start_sender_z + 
  editors_log_z + editors_log_z:editors_sender_log_z + 
  politics + minorities + religion + music +
  politics_leningrad + politics_moscow +
  btw_politics + btw_religion +
  strata(id)

# With random effects
formula_re <- cbind(chosen, id) ~ distance_log_z + start_z + start_z:start_sender_z + 
  editors_log_z + editors_log_z:editors_sender_log_z + 
  politics + minorities + religion + music +
  politics_leningrad + politics_moscow +
  btw_politics + btw_religion

# ============================================
# 4. MODELS WITH REDUCED CHOICE SET AND RANDOM EFFECTS ----
# ============================================

# 2.1) <= 500 KM radius
models[[6]] <- clogit(
  formula = full_formula,
  data = choice_set_500
)

models[[7]] <- mclogit(
  formula = formula_re,
  data = choice_set_500,
  random = list(~ 1 | journal_pair)  # Random intercepts per journal pair
)

# 2.2) <= 100 KM radius
models[[8]] <- clogit(
  formula = full_formula,
  data = choice_set_100
)

models[[9]] <- mclogit(
  formula = formula_re,
  data = choice_set_500,
  random = list(~ 1 | journal_pair)  # Random intercepts per journal pair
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

# (MOBILITY) TIES FOR NETWORK ANALYSIS ----

# Now turn this into a new network and repeat ERGMs
mtx <-  matrix(0, 
               nrow = nrow(periodicals), 
               ncol = nrow(periodicals), 
               dimnames = list(periodicals$id, periodicals$id))

for(i in 1:nrow(moves)){
  j <- moves[i, sender]
  k <- moves[i, receiver]
  #mtx[j,k] <- mtx[j,k] + 1 # activate if weighted version instead
  mtx[j,k] <- 1
}

move_graph <- graph_from_adjacency_matrix(mtx)


# Add location data and dates
all(V(move_graph)$name == periodicals$id) # check it matches
V(move_graph)$locs <- periodicals$geogr
V(move_graph)$start <- gsub("^\\d{2}", "", as.character(periodicals$start))
V(move_graph)$coverage <- paste(gsub("^\\d{2}", "", as.character(periodicals$start)),
                                ifelse(is.na(periodicals$end),'',gsub("^\\d{2}", "", as.character(periodicals$end))),
                                sep='-')
V(move_graph)$size <- periodicals$editors # size (number of editors)
V(move_graph)$pols <- ifelse(periodicals$politics == 'Rights/Politics','Yes','No') 
V(move_graph)$mino <- ifelse(periodicals$minorities == 'Minorities','Yes','No') 
V(move_graph)$reli <- ifelse(periodicals$religion == 'Religion/Philosophy','Yes','No') 
V(move_graph)$music <- ifelse(periodicals$music == 'Music','Yes','No') 
move_graph

################################################################################