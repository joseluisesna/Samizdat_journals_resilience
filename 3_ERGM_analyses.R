################################################################################
## SAMIZDAT PROJECT
## (3) ERGM (EXPONENTIAL RANDOM GRAPH MODEL) ANALYSES
## R script written by Jose Luis Estevez (University of Helsinki)
## Date: Jul 13th, 2026
################################################################################

# R PACKAGES REQUIRED
library(data.table);library(tidyverse);library(dplyr) # for data wrangling
library(geosphere) # for geographic distances
library(igraph);library(intergraph) # for network descriptives and transformation
library(statnet) # for network analyses
library(ergMargins) # to check for multicollinearity
library(parallel) # for parallel processing

# Clean the environment
rm(list = ls())

# Load data
load('data/data5_samizdat_periodicals.RData')

################################################################################

# DATA PREPARATION ----

# This is our network
print(journal_graph)
all(V(journal_graph)$name == periodicals$id) # Can we match?

# GEOGRAPHY DATA

# First, expand periodicals to include all cities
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

# Get unique journal IDs
journal_ids <- unique(periodicals$id)
n_journals <- length(journal_ids)

# Initialize distance matrix
distance_matrix <- matrix(NA_real_, nrow = n_journals, ncol = n_journals)
rownames(distance_matrix) <- journal_ids
colnames(distance_matrix) <- journal_ids

# Calculate minimum distance for all pairs
for (i in 1:n_journals) {
  for (j in 1:n_journals) {
    sender_id <- journal_ids[i]
    receiver_id <- journal_ids[j]
    
    if (sender_id == receiver_id) {
      distance_matrix[i, j] <- 0
    } else {
      # Get coordinates for sender
      sender_coords <- periodicals_expanded[id == sender_id, .(long, lat)]
      # Get coordinates for receiver
      receiver_coords <- periodicals_expanded[id == receiver_id, .(long, lat)]
      
      if (nrow(sender_coords) > 0 && nrow(receiver_coords) > 0) {
        # Calculate all pairwise distances and return minimum
        distance_matrix[i, j] <- min(distm(sender_coords, receiver_coords, fun = distHaversine)) / 1000
      }
    }
  }
}

# Some journals still lack geographic data
any(is.na(distance_matrix))
all_distances <- distance_matrix[upper.tri(distance_matrix)] # this takes the upper triangle value (without the diagonal)
median(all_distances, na.rm = TRUE) # 708.1864
distance_matrix[is.na(distance_matrix)] <- median(all_distances, na.rm = TRUE) # let's input the median distance

# The distribution is right-skewed
hist(distance_matrix)
log_distance_matrix <- log(distance_matrix + 1)
hist(log_distance_matrix)

# Given the two-modality, we can also in the same vs. another city
same_city <- outer(periodicals$main_city,periodicals$main_city,FUN = '==')
# Let's consider missing as FALSE
same_city[is.na(same_city)] <- FALSE
diag(same_city) <- TRUE # Diagonal is always true

# NUMBER OF PARTICIPANTS
# Add number of all participants (not only editors)
N_node <- participants %>% 
  filter(!is.na(Participant)) %>% # remove journals with no participants
  #filter(str_detect(Role,regex("intitiator|initiator|editor", ignore_case = TRUE))) %>%
  group_by(journal_id) %>% 
  summarize(node_size = n())
periodicals <- left_join(periodicals,N_node,by=c("id" = "journal_id")) 
# Remember that journals with unknown participants cannot form ties!!! 
V(journal_graph)$can_tie <- ifelse(!is.na(periodicals$node_size),'Yes','No')

# TOPICS COVERED
V(journal_graph)$pols
V(journal_graph)$mino
V(journal_graph)$reli
V(journal_graph)$music

# TIME VARIABLES
# Add year of creation and differences in years (log transformed)
hist(periodicals$start,breaks = 30)
V(journal_graph)$start <- scale(periodicals$start, center = TRUE, scale = TRUE)

# Define a function to calculate the gap between two intervals
calc_gap <- function(s1, e1, s2, e2) {
  # Gap is the distance between intervals; 0 if they overlap
  # Logic: max(0, start_of_later - end_of_earlier)
  gap <- max(0, s1 - e2, s2 - e1)
  return(gap)
}

# Some journals miss the end date
periodicals[is.na(end), end := start] # then, used the start

# Apply this across your dataset
# We use Vectorize so it works within the 'outer' logic
year_diff <- outer(
  1:nrow(periodicals), 
  1:nrow(periodicals), 
  Vectorize(function(i, j) {
    calc_gap(periodicals$start[i], periodicals$end[i], 
             periodicals$start[j], periodicals$end[j])
  })
)

log_year_diff <- log(1 + year_diff)
std_year_diff <- scale(year_diff, center = TRUE, scale = TRUE)

# JOURNAL SIZE (PARTICIPANTS)
V(journal_graph)$size
# Logged version
V(journal_graph)$size_log <- log(periodicals$participants)
# Absolute differences in size
journ_size_diff <- abs(outer(periodicals$participants, periodicals$participants, FUN = '-'))
# log version (+ 1)
journ_size_diff_log <- log(journ_size_diff + 1)

####################################

# To focus on Leningrad's and Moscow's scenes only
network1 <- delete_vertices(journal_graph, periodicals[is.na(city) | !str_detect(city,'Leningrad')]$id)
network2 <- delete_vertices(journal_graph, periodicals[is.na(city) | !str_detect(city,'Moscow')]$id)

# Transform igraph object into network format (for running ERGMs)
journal_ntw <- intergraph::asNetwork(journal_graph)
ntw1 <- intergraph::asNetwork(network1)
ntw2 <- intergraph::asNetwork(network2)

####################################

# Differences in the connectivity of political journals across space?
periodicals[,degree := igraph::degree(journal_graph)]
periodicals %>%
  filter(!is.na(geogr) & !is.na(participants)) %>%
  group_by(geogr, politics) %>%
  summarise(N = n(), connected = sum(degree > 0), prop = connected/N)
# Political journals tend to be more connected in Leningrad and elsewhere, not in Moscow

# What proportion of the sample do political journals represent?
periodicals[,table(politics)]
periodicals[,prop.table(table(politics))*100][2] # 43.1%

# And, of all edges, how many involve at least one political journal?
(N <- ecount(journal_graph))
summary(journal_ntw ~ nodematch('pols',diff=TRUE))
(N_pols <- N - summary(journal_ntw ~ nodematch('pols',diff=TRUE))[1])
N_pols / N * 100 # 57.0% of ties involve a political journal
# And, of these, how many are to other political journals?
(N_polstopols <- summary(journal_ntw ~ nodematch('pols',diff=TRUE))[2])
N_polstopols / N_pols * 100 # 58.4% of ties involving a political journal linked to another political journal

# Does this change in Leningrad?
periodicals[str_detect(city,'Leningrad'),table(politics)]
periodicals[str_detect(city,'Leningrad'),prop.table(table(politics))*100][2] # 15.6%

(N <- ecount(network1))
summary(ntw1 ~ nodematch('pols',diff=TRUE))
(N_pols <- N - summary(ntw1 ~ nodematch('pols',diff=TRUE))[1])
N_pols / N * 100 # 40.0% of ties involve a political journal
# And, of these, how many are to other political journals?
(N_polstopols <- summary(ntw1 ~ nodematch('pols',diff=TRUE))[2])
N_polstopols / N_pols * 100 # 14.3% of ties involving a political journal linked to another political journal

# And in Moscow?
periodicals[str_detect(city,'Moscow'),table(politics)]
periodicals[str_detect(city,'Moscow'),prop.table(table(politics))*100][2] # 49.5%

(N <- ecount(network2))
summary(ntw2 ~ nodematch('pols',diff=TRUE))
(N_pols <- N - summary(ntw2 ~ nodematch('pols',diff=TRUE))[1])
N_pols / N * 100 # 54.2% of ties involve a political journal
# And, of these, how many are to other political journals?
(N_polstopols <- summary(ntw2 ~ nodematch('pols',diff=TRUE))[2])
N_polstopols / N_pols * 100 # 73.1% of ties involving a political journal linked to another political journal

####################################

# Visualization
tiff(filename="figures/Fig5.tiff",
     width=30, height=15,units="cm", 
     compression="lzw",bg="white",res=1000)

par(family = "serif", mfrow=c(1,3))
set.seed(123) # for the layout algorithms
plot.network(journal_ntw, 
             main = paste('USSR \n (',
                          vcount(journal_graph),' journals, ',
                          ecount(journal_graph),' ties)', sep = ''),
             vertex.cex = 1.25,
             vertex.border = ifelse(journal_ntw %v% "can_tie" == "Yes", 'black', 'grey25'),
             vertex.lty = ifelse(journal_ntw %v% "can_tie" == "Yes", 'solid', 'dotted'),
             coord = network.layout.fruchtermanreingold(journal_ntw, layout.par = NULL),
             vertex.col = ifelse(journal_ntw %v% "pols" == "Yes", "red", "cornsilk2"),
             edge.col = 'grey40')
# Add legend
legend("top", legend = c('43.1% (131/304) Journals address Rights/Politics',
                         '57.0% (77/135) Ties include a Rights/Politics journal',
                         '58.4% (45/77) Both journals are Rights/Politics'),
       bty='n',pch=20)

plot.network(ntw1, 
             main = paste('Leningrad \n (',
                          vcount(network1),' journals, ',
                          ecount(network1),' ties)', sep = ''),             
             vertex.cex = 1.5,
             vertex.border = ifelse(ntw1 %v% "can_tie" == "Yes", 'black', 'grey25'),
             vertex.lty = ifelse(ntw1 %v% "can_tie" == "Yes", 'solid', 'dotted'),
             coord = network.layout.fruchtermanreingold(ntw1, layout.par = NULL),
             vertex.col = ifelse(ntw1 %v% "pols" == "Yes", "red", "cornsilk2"),
             edge.col = 'grey40')
# Add legends
legend("top", legend = c('15.6% (10/64) Journals address Rights/Politics',
                         '40.0% (14/35) Ties include a Rights/Politics journal',
                         '14.3% (2/14) Both journals are Rights/Politics'),
       bty='n',pch=20)
legend("bottom", legend = c('Rights/Politics',
                            'Non-Political Focus'),
       bty='n',col='grey0',pt.cex=1.5,
       pch=c(21,21), pt.bg=c('red','cornsilk2'), ncol=1)

plot.network(ntw2, 
             main = paste('Moscow \n (',
                          vcount(network2),' journals, ',
                          ecount(network2),' ties)', sep = ''),             
             vertex.cex = 1.25,
             vertex.border = ifelse(ntw2 %v% "can_tie" == "Yes", 'black', 'grey25'),
             vertex.lty = ifelse(ntw2 %v% "can_tie" == "Yes", 'solid', 'dotted'),
             coord = network.layout.fruchtermanreingold(ntw2, layout.par = NULL),
             vertex.col = ifelse(ntw2 %v% "pols" == "Yes", "red", "cornsilk2"),
             edge.col = 'grey40')
# Add legend
legend("top", legend = c('49.5% (53/107) Journals address Rights/Politics',
                         '54.2% (26/48) Ties include a Rights/Politics journal',
                         '73.1% (19/26) Both journals are Rights/Politics'),
       bty='n',pch=20)
dev.off()

################################################################################

# NETWORK DESCRIPTIVES

# The whole networks plus the two sub-networks for Moscow and Leningrad
three_ntws <- list(journal_ntw, ntw1, ntw2)

descp <- sapply(three_ntws,
                function(x) {
                  output <- summary(x ~ edges +
                                      nodematch('pols', diff = TRUE) +  
                                      nodematch('mino', diff = TRUE) +  
                                      nodematch('reli', diff = TRUE) + 
                                      nodematch('music', diff = TRUE) +          
                                      degree(d=0))
                  return(output)
                }
)

descp <- rbind(nsize = sapply(three_ntws,network.size), # network size
               den = sapply(three_ntws,gden), # density
               trans = sapply(three_ntws,gtrans, measure = "weak"), # transitivity
               pols_journ = sapply(three_ntws,function(x){sum(x %v% 'pols' == 'Yes')}), # number of politics journals
               mino_journ = sapply(three_ntws,function(x){sum(x %v% 'mino' == 'Yes')}),
               reli_journ = sapply(three_ntws,function(x){sum(x %v% 'reli' == 'Yes')}),
               music_journ = sapply(three_ntws,function(x){sum(x %v% 'music' == 'Yes')}),
               descp)
descp

# This is to calculate the amount of ties involving each theme
for(i in c(9,11,13,15)){
  descp[i,] <- descp[8,] - descp[i,] # edges minus ...
}

# Add number of ties within the same city
sum(as.matrix(journal_ntw) * same_city)/2 # 102 of the 135

row.names(descp) <- c('Nodes',
                      'Density',
                      'Transitivity',
                      'Right/Politics journals',
                      'Minorities journals',
                      'Religion/Philosophy journals',
                      'Music journals',
                      'Edges',
                      'Ties involving a Right/Politics journal','Ties between Right/Politics journals',
                      'Ties involving a Minorities journal','Ties between Minorities journals',
                      'Ties involving a Religion/Philosophy journal','Ties between Religion/Philosophy journals',
                      'Ties involving a Music journal','Ties between Music journals',
                      'Isolates')
round(descp,3)

write.csv(descp,'figures/ergm.descriptives.csv')

################################################################################

# EXPONENTIAL RANDOM GRAPH MODELS ----

# Setting CONSTRAINTS to the sampling space

# Let's forbid ties from/to journal with missing participants
forbidden <- matrix(FALSE, nrow = 304, ncol = 304)
(cannottie <- which(journal_ntw %v% "can_tie" == "No"))
forbidden[cannottie,] <- TRUE
forbidden[,cannottie] <- TRUE
constraint_ergm <- ~ Dyads(fix = ~ edgecov(forbidden))

# Disable the warnings
options(ergm.loglik.warn_dyads = FALSE)

# Setting controls 
# Controls for preliminary models 
control_ergm <- control.ergm(
  MCMC.burnin = 2000,   # Increased 
  MCMC.interval = 1000,  
  MCMC.samplesize = 1024, # Increased
  parallel = parallel::detectCores(), parallel.type="PSOCK",
  seed = 123)

################################

# MODELS ----

# MODEL 0 (Intercept only)
formula0 <- "journal_ntw ~ edges"
summary(as.formula(formula0))

m0 <- ergm(formula = as.formula(formula0),
           constraints = constraint_ergm, control = control_ergm, verbose = TRUE)
summary(m0)

# Baseline model
value <- m0$coefficients[1]
1 / (1 + exp(-value)) # probability of an existing tie

# Let's find out if the sample constraint worked as sought
sim_networks <- simulate(m0, nsim = 100) # extract 100 simulated networks
# Get the degrees of nodes and put the info into a table (each column is a simulation)
sim_table <- data.table(do.call(cbind,lapply(sim_networks,degree)))
sim_table
# Which journals were constrained to degree zero?
cannottie
# These values need to be all zeroes
sim_table[cannottie]
all(unlist(sim_table[cannottie]) == 0) # this worked perfectly

# MODELS 1-2 (Geographic and temporal propinquity)
formula1 <- paste(formula0, "+
             edgecov(log_distance_matrix) +
             nodecov('start') +
             edgecov(log_year_diff)") 
summary(as.formula(formula1))

m1 <- ergm(formula = as.formula(formula1),
           constraints = constraint_ergm, control = control_ergm, verbose = TRUE)
summary(m1)

# Alternatively, we can use log of the distances
formula2 <- paste(formula0, "+  
             edgecov(same_city) +  
             nodecov('start') +
             edgecov(log_year_diff)")
summary(as.formula(formula2))

m2 <- ergm(formula = as.formula(formula2),
           constraints = constraint_ergm, control = control_ergm, verbose = TRUE)
summary(m2)

# MODEL 3 (Topics covered)
formula3 <- paste(formula1, "+  
                 nodefactor('pols') +
                 nodefactor('mino') +
                 nodefactor('reli') +
                 nodefactor('music')")
summary(as.formula(formula3))

m3 <- ergm(formula = as.formula(formula3),
           constraints = constraint_ergm, control = control_ergm, verbose = TRUE)
summary(m3)
vif.ergm(m3) # VIFs

# MODEL 4 (Homophily on topics)
formula4 <- paste(formula1, "+
                 nodematch('pols', diff = FALSE) +
                 nodematch('reli', diff = FALSE) + 
                 nodematch('music', diff = FALSE)")
summary(as.formula(formula4)) # <-- homophily among minorities excluded for high VIFs

m4 <- ergm(formula = as.formula(formula4),
           constraints = constraint_ergm, control = control_ergm, verbose = TRUE)
summary(m4)
vif.ergm(m4) # VIFs

# MODEL 5 (Activity differences by topic after accounting for homophily)
formula5 <- paste(formula1, "+
                 nodefactor('pols') +
                 nodefactor('mino') +
                 nodefactor('reli') +
                 nodematch('pols', levels='Yes') +
                 nodematch('reli', levels='Yes') +
                 nodematch('music', levels='Yes')")
summary(as.formula(formula5))  # <-- music excluded excluded for high VIFs

m5 <- ergm(formula = as.formula(formula5),
           constraints = constraint_ergm, control = control_ergm, verbose = TRUE)
summary(m5)
vif.ergm(m5) # VIFs

# MODEL 6 (Plus journal size)
# To add this factor, it is necessary to exclude journals with missing participant data
miss_cases <- is.na(periodicals$participants)
journal_ntw <- delete.vertices(journal_ntw, which(miss_cases))

formula6 <- "journal_ntw ~ edges +
             edgecov(log_distance_matrix[!miss_cases,!miss_cases]) +
             nodecov('start') +
             edgecov(log_year_diff[!miss_cases,!miss_cases]) +
             nodefactor('pols') +
             nodefactor('mino') +
             nodefactor('reli')  +
             nodematch('pols', levels='Yes') +
             nodematch('reli', levels='Yes') +
             nodematch('music', levels='Yes') +
             nodecov('size_log') +
             edgecov(journ_size_diff_log[!miss_cases,!miss_cases])"
summary(as.formula(formula6))

m6 <- ergm(formula = as.formula(formula6),
           control = control_ergm, verbose = TRUE) # constraints removed
summary(m6)
vif.ergm(m6) # VIFs

#########################

# MODELS 7-9 (Model 6, but with additional sample constraints)
# 1) Based on long time differences
journal_ntw <- intergraph::asNetwork(journal_graph)
x <- as.matrix(journal_ntw) 
sum(x)/2 # ties observed
# Ties between journal with less than X years of difference in their launch time
sum(x*(year_diff <= 20))/2 # all 135
sum(x*(year_diff <= 15))/2 # 133
sum(x*(year_diff <= 10))/2 # 129
sum(x*(year_diff <= 5))/2 # 118
# Let's forbid ties beyond 10 years
forbidden_time <- year_diff > 10
sum(forbidden_time) # 23,742 cells fixed

journal_ntw <- delete.vertices(journal_ntw, which(miss_cases))
constraint_ergm_extra <- ~ Dyads(fix = ~ edgecov(forbidden_time[!miss_cases,!miss_cases]))

m7 <- ergm(formula = as.formula(formula6),
           constraints = constraint_ergm_extra, control = control_ergm, verbose = TRUE) # constraints added
summary(m7)
vif.ergm(m7) # VIFs

# 2) Based on long distance differences
# Ties between journal with less than X km difference 
sum(x*(distance_matrix <= 1500))/2 # 131
sum(x*(distance_matrix <= 1000))/2 # 131
sum(x*(distance_matrix <= 750))/2 # 130
sum(x*(distance_matrix <= 500))/2 # 118
sum(x*(distance_matrix <= 250))/2 # 118
sum(x*(distance_matrix <= 160))/2 # 114 (~100 miles)

# Let's forbid ties beyond 160 km (~100 miles)
forbidden_space <- distance_matrix > 160
sum(forbidden_space) # 74,794 cells fixed

constraint_ergm_extra2 <- ~ Dyads(fix = ~ edgecov(forbidden_space[!miss_cases,!miss_cases]))

m8 <- ergm(formula = as.formula(formula6),
           constraints = constraint_ergm_extra2, control = control_ergm, verbose = TRUE) # constraints added
summary(m8)
vif.ergm(m8) # VIFs

# 3) Based on both time and space diff
forbidden_both <- forbidden_space + forbidden_time > 0
sum(forbidden_both) # 78,908 cells fixed
sum(x*(!forbidden_both))/2 # 109 of the 135 ties fixed

constraint_ergm_extra3 <- ~ Dyads(fix = ~ edgecov(forbidden_both[!miss_cases,!miss_cases]))

m9 <- ergm(formula = as.formula(formula6),
           constraints = constraint_ergm_extra3, control = control_ergm, verbose = TRUE) # constraints added
summary(m9)
vif.ergm(m9) # VIFs

#########################

# SAMPLE SPACE

# How was the sample space was reduced with all these constraints?
# In principle, the number of ties is...
total_cells <- dim(x)[1] * (dim(x)[1] - 1) # total number of cells with no constraints
total_cells / 2 # Remember this network is undirected: 46,056 dyads
# When excluding journal without participants...
total_cell_participants <- dim(x[!miss_cases,!miss_cases])[1] * (dim(x[!miss_cases,!miss_cases])[1] - 1)
total_cell_participants / 2 # Only journals with participants: 32,640 dyads
# When considering all constraints?
mat <- forbidden_both[!miss_cases, !miss_cases]
diag(mat) <- NA  # set diagional to missing
sum(mat == FALSE, na.rm = TRUE) / 2 # Only 4,996 dyads eventually modelled

#########################

# MODEL 10 (Plus endogenous factors)
formula10 <- paste(formula6, "+
                   gwdegree(decay = 0.5, fixed = TRUE) +
                   gwesp(decay = 0.35, fixed = TRUE)") # decay = 0.35
summary(as.formula(formula10))  

m10 <- ergm(formula = as.formula(formula10),
            constraints = constraint_ergm_extra3, control = control_ergm, verbose = TRUE)
summary(m10)
vif.ergm(m10) # VIFs

# MCMC diagnostics and Goodness of fit
mcmc.diagnostics(m10)
par(mfrow=c(2,2))
plot(gof(m10), normalize.reachability = TRUE) 

################################################################################

# SEPARATE MODELS FOR LENINGRAD AND MOSCOW ----

# LENINGRAD
periodicals_leningrad <- periodicals[!is.na(city) & str_detect(city,'Leningrad')]
miss_cases <- is.na(periodicals_leningrad$participants)
ntw1 <- delete.vertices(ntw1, which(miss_cases))

# Necessary for dyadic factors 
leningrad_sample <- which(periodicals[,!is.na(city) & str_detect(city,'Leningrad') & !is.na(participants)])

formula11 <- "ntw1 ~ edges + 
              nodecov('start') +
              edgecov(log_year_diff[leningrad_sample,leningrad_sample]) +
              nodefactor('pols') +
              nodefactor('reli') +
              nodematch('pols', levels = 'Yes') +
              nodematch('reli', levels = 'Yes') +
              nodematch('music', levels = 'Yes') +
              nodecov('size_log') +
              edgecov(journ_size_diff_log[leningrad_sample,leningrad_sample]) +
              gwdegree(decay = 0.5, fixed = TRUE) +
              gwesp(decay = 0.05, fixed = TRUE)"  # decay = 0.05
summary(as.formula(formula11))

m11 <- ergm(formula = as.formula(formula11),
            control = control_ergm, verbose = TRUE)
summary(m11)
vif.ergm(m11) # VIFs

# MCMC diagnostics and Goodness of fit
mcmc.diagnostics(m11)
par(mfrow=c(2,2))
plot(gof(m11), normalize.reachability = TRUE)

# Additional constraints (by geogpraphy and time)
constraint_ergm_lening <- ~ Dyads(fix = ~ edgecov(forbidden_both[leningrad_sample,leningrad_sample]))

# Number of ties 
x <- as.matrix(ntw1) 
sum(x)/2 # ties observed
# Ties between journal with less than X years of difference in their launch time
sum(x*(year_diff[leningrad_sample,leningrad_sample] <= 10))/2 # 34

m12 <- ergm(formula = as.formula(formula11),
            constraints = constraint_ergm_lening, control = control_ergm, verbose = TRUE)
summary(m12)
vif.ergm(m12) # VIFs

# MCMC diagnostics and Goodness of fit
mcmc.diagnostics(m12)
par(mfrow=c(2,2))
plot(gof(m12), normalize.reachability = TRUE)

#########################

# MOSCOW
periodicals_moscow <- periodicals[!is.na(city) & str_detect(city,'Moscow')]
miss_cases <- is.na(periodicals_moscow$participants)
ntw2 <- delete.vertices(ntw2, which(miss_cases))

# Necessary for dyadic factors 
moscow_sample <- which(periodicals[,!is.na(city) & str_detect(city,'Moscow') & !is.na(participants)])

formula13 <- "ntw2 ~ edges + 
              nodecov('start') +
              edgecov(log_year_diff[moscow_sample,moscow_sample]) +
              nodefactor('pols') +
              nodefactor('mino') +
              nodefactor('reli') +
              nodematch('pols', levels = 'Yes') +
              nodematch('music', levels = 'Yes')  +
              nodecov('size_log') +
              edgecov(journ_size_diff_log[moscow_sample,moscow_sample]) +
              gwdegree(decay = 0.5, fixed = TRUE) +
              gwesp(decay = 0.25, fixed = TRUE)" # decay = 0.25
summary(as.formula(formula13))

m13 <- ergm(formula = as.formula(formula13),
            control = control_ergm, verbose = TRUE)
summary(m13)
vif.ergm(m13) # VIFs

# MCMC diagnostics and Goodness of fit
mcmc.diagnostics(m13)
par(mfrow=c(2,2))
plot(gof(m13), normalize.reachability = TRUE)

# Additional constraints (by geogpraphy and time)
constraint_ergm_moscow <- ~ Dyads(fix = ~ edgecov(forbidden_both[moscow_sample,moscow_sample]))

# Number of ties 
x <- as.matrix(ntw2) 
sum(x)/2 # ties observed
# Ties between journal with less than X years of difference in their launch time
sum(x*(year_diff[moscow_sample,moscow_sample] <= 10))/2 # 47

m14 <- ergm(formula = as.formula(formula13),
            constraints = constraint_ergm_moscow, control = control_ergm, verbose = TRUE)
summary(m14)
vif.ergm(m14) # VIFs

# MCMC diagnostics and Goodness of fit
mcmc.diagnostics(m14)
par(mfrow=c(2,2))
plot(gof(m14), normalize.reachability = TRUE)

################################################################################

# Save results
models <- list(m0,m1,m2,m3,m4,m5,m6,m7,m8,m9,m10,m11,m12,m13,m14)
saveRDS(models, "erg_models.rds")

################################################################################

# ERGM RESULTS AS A TABLE ----

tab_models <- models

coeff_names <- c('Edges', # 1
                 'Distance in km (ln)', # 2
                 'Launch year', # 3
                 'Difference in launch years (ln)',
                 'Rights/Politics', # 5
                 'Minorities',
                 'Religion/Philosophy',
                 'Music',
                 'Rights/Politics homophily', # 9
                 'Religion/Philosophy homophily',
                 'Music homophily',
                 'Between Rights/Politics journals', # 12
                 'Between Religion/Philosophy journals', 
                 'Between Music journals', 
                 'Number of participants (ln)', # 15
                 'Absolute difference in number of participants (ln)',
                 'Geometrically weighted degree', # 17
                 'Geometrically weighted edgewise shared partners') # 18

# Coefficient names per model
coeff_names <- list(m0 = coeff_names[1],
                    m1 = coeff_names[1:4],
                    m2 = c(coeff_names[1],'Same city',coeff_names[3:4]),
                    m3 = coeff_names[1:8],
                    m4 = coeff_names[c(1:4,9:11)],
                    m5 = coeff_names[c(1:7,12:14)],
                    m6 = coeff_names[c(1:7,12:14,15:16)],
                    m7 = coeff_names[c(1:7,12:14,15:16)],
                    m8 = coeff_names[c(1:7,12:14,15:16)],
                    m9 = coeff_names[c(1:7,12:14,15:16)],
                    m10 = coeff_names[c(1:7,12:14,15:16,17:18)],
                    # Leningrad sub-network
                    m11 = coeff_names[c(1,3:4,5,7,12:14,15:16,17:18)], 
                    m12 = coeff_names[c(1,3:4,5,7,12:14,15:16,17:18)], 
                    # Moscow sub-network
                    m13 = coeff_names[c(1,3:4,5:7,12,14,15:16,17:18)],
                    m14 = coeff_names[c(1,3:4,5:7,12,14,15:16,17:18)])
coeff_names

for(i in seq_along(tab_models)){
  tab_models[[i]] <- coefficients(summary(tab_models[[i]])) # get coefficients
  # Customize results
  tab_models[[i]] <- as.data.table(tab_models[[i]])
  tab_models[[i]][,effect := coeff_names[[i]]] # add coeff names
  tab_models[[i]] <- tab_models[[i]][,c(6,1,2,5)] # estimate, SE, and p-val
  # Round values and add stars
  tab_models[[i]][,`Estimate` := round(`Estimate`,2)]
  tab_models[[i]][,`Std. Error` := round(`Std. Error`,2)]
  tab_models[[i]][,sign := ifelse(`Pr(>|z|)` < 0.001,'***',
                                  ifelse(`Pr(>|z|)` < 0.01,'**',
                                         ifelse(`Pr(>|z|)` < 0.05,'*',
                                                ifelse(`Pr(>|z|)` < 0.10,'✝',''))))]
  tab_models[[i]][,`Pr(>|z|)` := round(`Pr(>|z|)`,3)]
  tab_models[[i]][,model := paste('Model',i-1,sep=' ')] # Add model
}

tab_models <- do.call(rbind,tab_models)
tab_models[,altogether := paste(Estimate, sign,'(',`Std. Error`,')', sep = '')]
tab_models <- tab_models[,c('effect','model','altogether')]
tab_models

tab_models <- pivot_wider(
  data = tab_models,
  names_from = model,
  values_from = altogether
) %>% 
  as.data.table(.)
tab_models

# Add AIC and BIC
tab_models <- rbind(tab_models,
                    t(c('AIC',round(unlist(lapply(models,AIC)),2))),
                    t(c('BIC',round(unlist(lapply(models,BIC)),2))),
                    use.names=FALSE)
tab_models
tab_models[effect != 'Same city', -c(3:4)] # remove unnecessary models and variable

write.csv(tab_models[effect != 'Same city', -c(3:4)],'figures/ergm.results.csv')

################################################################################

# GOODNESS-OF-FIT STATISTICS ---

miss_cases <- is.na(periodicals$participants) # this object was masked

tiff(filename="figures/Fig_ergm_gof.tiff",
     width=28, height=18,units="cm", 
     compression="lzw",bg="white",res=1000)
par(family = "serif")
layout(matrix(1:12, nrow = 3, ncol = 4, byrow = TRUE))
for(i in c(11,13,15)){ plot(gof(models[[i]]), normalize.reachability = TRUE) }
dev.off()

################################################################################

# CHECK VIF FOR COLLINEARITY ----

tab_vif <- lapply(models[-1], vif.ergm) # apply function

for(i in seq_along(tab_vif)){
  tab_vif[[i]] <- data.table(t(round(tab_vif[[i]],2)))
  tab_vif[[i]][,model := paste('Model',i,sep=' ')] # Add model
  tab_vif[[i]][,effect := coeff_names[[i+1]][-1]] # add names
  tab_vif[[i]] <- tab_vif[[i]][,c(3,1,2)] 
}

tab_vif <- do.call(rbind,tab_vif)
names(tab_vif) <- c('effect','VIF','model')
tab_vif

tab_vif <- pivot_wider(
  data = tab_vif,
  names_from = model,
  values_from = VIF
) %>% 
  as.data.table(.)
tab_vif

write.csv(tab_vif,'figures/ergm.results_vif.csv')

################################################################################