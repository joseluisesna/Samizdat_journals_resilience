################################################################################
## SAMIZDAT PROJECT
## (5) CONDITIONAL LOGIT MODELS
## R script written by Jose Luis Estevez (University of Helsinki)
## Date: Dec 14Th, 2025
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

# categorical version
choice_set[, editors_cat := factor(cut(editors,c(-Inf,2,4,Inf),right=TRUE),
                                   levels = c('(-Inf,2]','(2,4]','(4, Inf]'),
                                   labels = c('0-2 editors','3-4 editors','5+ editors'))]
choice_set[,table(editors_cat)]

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
choice_set[,distance_cat := factor(cut(distance,c(-Inf,100,500,Inf), left=TRUE),
                                   levels = c('(-Inf,100]','(100,500]','(500, Inf]'),
                                   labels = c('<=100 km', '101-500 km', '>500 km'))]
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
  btw_politics = as.integer(politics_sender == 'Rights/Politics' & 
                              politics == 'Rights/Politics'),
  btw_minorities = as.integer(minorities_sender == 'Minorities' & 
                                minorities == 'Minorities'),
  btw_religion = as.integer(religion_sender == 'Religion/Philosophy' & 
                              religion == 'Religion/Philosophy'),
  btw_music = as.integer(music_sender == 'Music' & 
                           music == 'Music')
)]

# Interaction between editor sender and receiver (BEFORE standardization)
choice_set[, editors_int := editors_sender_log * editors_log]

# ============================================
# 8. STANDARDIZE NUMERIC VARIABLES ----
# ============================================

# Standardize across entire dataset (NOT per editor!)
choice_set[, `:=`(
  distance_log = as.numeric(scale(distance_log)),
  editors_log = as.numeric(scale(editors_log)),
  editors_sender_log = as.numeric(scale(editors_sender_log)),
  editors_int = as.numeric(scale(editors_int))
)]

# ============================================
# 9. DATA CHECKS ----
# ============================================

cat("\n=== DATA QUALITY CHECKS ===\n")

# Check for missing values
cat("\nMissing values:\n")
print(colSums(is.na(choice_set[, .(distance_cat, distance_log, 
                                   editors_cat, editors_log, 
                                   editors_sender_log, editors_int,
                                   btw_politics, btw_minorities, 
                                   btw_religion, btw_music)])))

# Check that each choice set has exactly one chosen
cat("\nChoices per move:\n")
print(table(choice_set[, sum(chosen), by = id]$V1))

# Check variance of key variables within choice sets
cat("\nWithin-choice-set variance (should be > 0):\n")
variance_check <- choice_set[, .(
  var_distance = var(distance_log, na.rm = TRUE),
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
print(summary(choice_set[, .(distance_log, editors_log, 
                             editors_sender_log, editors_int)]))

cat("\nHomophily variable distributions:\n")
print(choice_set[, .(
  btw_politics = mean(btw_politics),
  btw_minorities = mean(btw_minorities),
  btw_religion = mean(btw_religion),
  btw_music = mean(btw_music)
)])

# ============================================
# 9. ALTERNATIVE CHOICE SET CONDITIONED ON DISTANCE ----
# ============================================

# Makes sense to eliminate options far away
choice_set[chosen == 1, table(country_sender == country_receiver)] # almost all ties in the same country
choice_set[chosen == 1 & country_sender != country_receiver,
           .(id,country_sender,country_receiver)]

choice_set_500 <- choice_set %>%
  filter(chosen == 1 | distance <= 500) %>% # journals in a radius of 500 km
  as.data.table(.)

choice_set_250 <- choice_set %>%
  filter(chosen == 1 | distance <= 250) %>% # journals in a radius of 250 km 
  as.data.table(.)

choice_set_100 <- choice_set %>%
  filter(chosen == 1 | distance <= 100) %>% # journals in a radius of 100 km
  as.data.table(.)

# How many options per journal we have??
large_cs <- choice_set %>% group_by(id) %>% summarise(N = n())
cs_500 <- choice_set_500 %>% group_by(id) %>% summarise(N = n())
setnames(cs_500, c('id', 'N_500'))
cs_250 <- choice_set_250 %>% group_by(id) %>% summarise(N = n())
setnames(cs_250, c('id', 'N_250'))
cs_100 <- choice_set_100 %>% group_by(id) %>% summarise(N = n())
setnames(cs_100, c('id', 'N_100'))

list_of_dfs <- list(large_cs, cs_500, cs_250, cs_100)
final_df <- Reduce(function(x, y) inner_join(x, y, by = 'id'), list_of_dfs)
head(final_df,20) # see result

################################################################################

# CONDITIONAL LOGIT MODELS ----

# Object
models <- list()

# ============================================
# 1. BASIC MODELS ----
# ============================================

models[[1]] <- clogit(
  chosen ~ distance_cat + editors_cat +
    strata(id),
  data = choice_set
)

# Interaction terms for editors
models[[2]] <- clogit(
  chosen ~ distance_cat + editors_log + editors_int + 
    strata(id),
  data = choice_set
)

# Thematic focus
models[[3]] <- clogit(
  chosen ~ distance_cat + editors_cat +
    politics + minorities + religion + music +
    strata(id),
  data = choice_set
)

# Thematic homophily
models[[4]] <- clogit(
  chosen ~ distance_cat + editors_cat +
    politics + minorities + religion + music +
    btw_politics + btw_religion + # btw_minorites or btw_music cannot be estimated
    strata(id),
  data = choice_set
)

# ============================================
# 2. REDUCED CHOICE SET ----
# ============================================

# The base formula for Reduced Choice Set Models (6, 7, 8)
formula_reduced <- chosen ~ editors_cat +
  politics + minorities + religion + music +
  btw_politics + + btw_religion

# Collect data frames into a list for iteration
reduced_sets <- list(choice_set_500, choice_set_250, choice_set_100)

# Loop to estimate models and append to the list
for (i in 1:length(reduced_sets)) {
  models[[4 + i]] <- clogit(
    formula_reduced,
    data = reduced_sets[[i]]
  )
}

# ============================================
# 3. RANDOM EFFECT ----
# ============================================

# Using random terms
# Random intercepts per editor (~ 1 | editor) do not work!!
# Create undirected pair identifier (alphabetically sorted)
choice_set[, journal_pair := paste(pmin(sender, receiver_option), 
                                   pmax(sender, receiver_option), 
                                   sep='-')]
choice_set_500[, journal_pair := paste(pmin(sender, receiver_option), 
                                       pmax(sender, receiver_option), 
                                       sep='-')]
choice_set_250[, journal_pair := paste(pmin(sender, receiver_option), 
                                       pmax(sender, receiver_option), 
                                       sep='-')]
choice_set_100[, journal_pair := paste(pmin(sender, receiver_option), 
                                       pmax(sender, receiver_option), 
                                       sep='-')]
models[[8]] <- mclogit(
  cbind(chosen, id) ~ editors_cat + 
    politics + minorities + religion + music +
    btw_politics + btw_religion,
  data = choice_set_100,
  random = list(~ 1 | journal_pair)  # Random intercepts per journal pair
)

# Models' labels
lbs <- c(
  '(1) Basic', '(2) Editors interaction',
  '(3) Themes', '(4) Thematic homophily',
  '(5) Choice set <= 500km', '(6) Choice set <= 250km', '(7) Choise set <= 100km',
  '(8) Choise set <= 100km (REs by journal pair)')

# View models
sjPlot::tab_model(models[1:8],
                  show.se=TRUE,show.ci=FALSE,digits=2,
                  dv.labels=lbs)

# ============================================
# 4. IN MOSCOW AND LENINGRAD ----
# ============================================

# The base formula for Moscow
formula_moscow <- chosen ~ editors_cat +
  politics + minorities + religion + music +
  btw_politics

# Loop to estimate models and append to the list
for (i in 1:length(reduced_sets)) {
  models[[8 + i]] <- clogit(
    formula_moscow,
    data = reduced_sets[[i]][moscow_sender == 'Moscow'])
}

models[[12]] <- mclogit(cbind(chosen, id) ~ editors_cat +
                          politics + minorities + religion + music +
                          btw_politics,
                        data = choice_set_100[moscow_sender == 'Moscow'],
                        random = list(~ 1 | journal_pair))

# The base formula for Leningrad (no minorities)
formula_leningrad <- chosen ~ editors_cat +
  politics + religion + music +
  btw_politics + btw_religion

# Loop to estimate models and append to the list
for (i in 1:length(reduced_sets)) {
  models[[12 + i]] <- clogit(
    formula_leningrad,
    data = reduced_sets[[i]][leningrad_sender == 'Leningrad'])
}

models[[16]] <- mclogit(cbind(chosen, id) ~ editors_cat +
                          politics + religion + music +
                          btw_politics + btw_religion,
                        data = choice_set_100[leningrad_sender == 'Leningrad'],
                        random = list(~ 1 | journal_pair))

# Models' labels
lbs <- c(
  'Choice set <= 500km', 'Choice set <= 250km', 
  'Choise set <= 100km', 'Choise set <= 100km (REs per journal pair)')

# Moscow
sjPlot::tab_model(models[9:12],
                  show.se=TRUE,show.ci=FALSE,digits=2,
                  dv.labels=lbs)
# Leningrad
sjPlot::tab_model(models[13:16],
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