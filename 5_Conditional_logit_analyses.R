################################################################################
## SAMIZDAT PROJECT
## (5) CONDITIONAL LOGIT MODELS
## R script written by Jose Luis Estevez (University of Helsinki)
## Date: Dec 16th, 2025
################################################################################

# R PACKAGES REQUIRED
library(data.table);library(tidyverse);library(dplyr) # for data wrangling
library(igraph)
library(geosphere) # for geographic distances
library(survival) # for conditional logit models
library(mclogit) # for random-effects conditional logit models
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
choice_set[, journal_pair := paste(pmin(sender, receiver_option), 
                                       pmax(sender, receiver_option))]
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

# BAYESIAN MULTILEVEL LOGIT MODELS ----

# ============================================
# 1. FIT THE MODELS ----
# ============================================

# Priors
fixed_effects_prior <- set_prior("normal(0, 2)", class = "b")
random_effects_prior <- set_prior("student_t(3, 0, 1)", class = "sd")
my_priors <- c(fixed_effects_prior, random_effects_prior)

# The three choice sets (all, <=500km, <=100km)
choice_sets <- list(choice_set, choice_set_500, choice_set_100)

# Fit the model
bayes_models <- list()
for(i in seq_along(choice_sets)){  # Changed from choice_set to choice_sets
  bayes_models[[i]] <- brm(
    bf(chosen ~ distance_log_z + start_z + start_z:start_sender_z + 
         editors_log_z + editors_log_z:editors_sender_log_z + 
         politics + minorities + religion + music +
         politics_leningrad + politics_moscow +
         btw_politics + btw_religion +
         (1 | id) + (1 | editor) + (1 | journal_pair)),
    family = bernoulli(link = "logit"),
    prior = my_priors,
    cores = parallel::detectCores(),
    chains = 8, # increase later to 8
    iter = 5000, # increase to 5000
    warmup = 2000, # increase to 2000
    data = choice_sets[[i]],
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
    labs(x = "Odds Ratio", y = NULL) +
    scale_x_log10() +
    theme_paper
  
  return(plot)
}

# Loop through all three models
plots <- list()
for(i in 1:3) {
  # Extract variables
  all_vars <- variables(bayes_models[[i]])
  b_vars <- grep("^b_", all_vars, value = TRUE)
  fixef_samples <- as.matrix(bayes_models[[i]], variable = b_vars)
  
  # Reorder columns
  fixef_samples <- fixef_samples[, c(1, 2, 3, 13, 4, 14, 5:12)]
  
  # Create labels
  new_names <- data.frame(
    comp_names = colnames(fixef_samples),
    names = c("Intercept",
              "Distance in km (log)", 
              "Start year",
              "Start year × Start year (sending journal)",
              "Editors (log)",
              "Editors (log) x Editors (log) (sending journal)",
              "Rights/Politics",
              "Minorities",
              "Religion/Philosophy",
              "Music",
              "Rights/Politics x Leningrad (sending journal)",
              "Rights/Politics x Moscow (sending journal)",
              "Between Rights/Politics",
              "Between Religion/Philosophy")
  )
  
  # Create plot
  plots[[i]] <- plot_colored_intervals(fixef_samples, new_names = new_names)
  
  # Remove y-axis labels for plots 2 and 3
  if(i > 1) {
    plots[[i]] <- plots[[i]] + 
      theme(axis.text.y = element_blank(),
            axis.ticks.y = element_blank())
  }
}

# Add subtitles and axis labels
plots[[1]] <- plots[[1]] + labs(subtitle = expression(bold('Active journals (all)')),
                                x = "Posteriors (89% and 95% CI)")
plots[[2]] <- plots[[2]] + labs(subtitle = expression(bold('Active journals (500km radius)')),
                                x = "Posteriors (89% and 95% CI)")
plots[[3]] <- plots[[3]] + labs(subtitle = expression(bold('Active journals (100km radius)')),
                                x = "Posteriors (89% and 95% CI)")

# Export visualization
tiff(filename="figures/Fig12.tiff",
     width=24, height=12,units="cm", 
     compression="lzw",bg="white",res=1000)
ggarrange(plotlist = plots,
          nrow = 1, ncol = 3,
          common.legend = TRUE,
          widths = c(2.15, 1, 1))  # First plot wider to accommodate labels
dev.off()

################################################################################