################################################################################
## SAMIZDAT PROJECT
## (4) ERGM (EXPONENTIAL RANDOM GRAPH MODEL) ANALYSES
## R script written by Jose Luis Estevez (University of Helsinki)
## Date: Oct 10th, 2025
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
# Location is already added
V(journal_graph)$geogr 
# Due to overlaps, let's have binary indicators
V(journal_graph)$leningrad <- periodicals[,!is.na(leningrad) & leningrad == "Leningrad"]
V(journal_graph)$moscow <- periodicals[,!is.na(moscow) & moscow == "Moscow"]
V(journal_graph)$unknown <- periodicals[,is.na(city)]

# Other alternative measures or space can be distances and whether or not in the same city
# Distances between first cities
periodicals$main_city
# Remember same places do not have a city... but we can use the centroids (alteranatively, the capitals)
#periodicals[main_city == "s.l. (Lithuania)", main_city := "Vilnius"]
#periodicals[main_city == "s.l. (Ukraine)", main_city := "Kiev"]
periodicals$main_city
# Add the geo-locations of those cities
periodicals <- left_join(periodicals,cities[,.(city,long,lat)],
                         by=c('main_city' = 'city'))
# Calculate distances 
dist_matrix <- distm(periodicals[, c("long", "lat")], 
                     fun = distHaversine) / 1000 # for Earth curvature

# Some journals still lack geographic data
any(is.na(dist_matrix))
all_distances <- dist_matrix[upper.tri(dist_matrix)] # this takes the upper triangle value (without the diagonal)
median(all_distances, na.rm = TRUE) # 756.6 km
dist_matrix[is.na(dist_matrix)] <- median(all_distances, na.rm = TRUE) # let's input the median distance

# The distribution is right-skewed
hist(dist_matrix)
log_dist_matrix <- log(dist_matrix + 1)
hist(log_dist_matrix)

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

year_diff <- outer(periodicals$start, periodicals$start, FUN = function(x, y) abs(x - y))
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
tiff(filename="figures/Fig10.tiff",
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
                         '55.2% (26/48) Ties include a Rights/Politics journal',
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

descp <- rbind(sapply(three_ntws,network.size), # network size
               sapply(three_ntws,gden), # density
               sapply(three_ntws,gtrans, measure = "weak"), # transitivity
               sapply(three_ntws,function(x){sum(x %v% 'pols' == 'Yes')}), # number of politics journals
               sapply(three_ntws,function(x){sum(x %v% 'mino' == 'Yes')}),
               sapply(three_ntws,function(x){sum(x %v% 'reli' == 'Yes')}),
               sapply(three_ntws,function(x){sum(x %v% 'music' == 'Yes')}),
               descp)
descp

# This is to calculate the amount of ties involving each theme
for(i in c(9,11,13,15)){
  descp[i,] <- descp[8,] - descp[i,] # edges minus ...
}

# Add number of ties within the same city
sum(as.matrix(journal_ntw) * same_city)/2 # 104 of the 135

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
             edgecov(log_dist_matrix) +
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
                 nodematch('pols', level='Yes') +
                 nodematch('reli', level='Yes') +
                 nodematch('music', level='Yes')")
summary(as.formula(formula5))  # <-- music excluded excluded for high VIFs

m5 <- ergm(formula = as.formula(formula5),
           constraints = constraint_ergm, control = control_ergm, verbose = TRUE)
summary(m5)
vif.ergm(m5) # VIFs

# MODEL 6 (Plus journal size)
# To add this factor, it is necessary to exclude journals with missing participant data
miss_cases <- is.na(periodicals$participants)
delete.vertices(journal_ntw, which(miss_cases))

formula6 <- "journal_ntw ~ edges +
             edgecov(log_dist_matrix[!miss_cases,!miss_cases]) +
             nodecov('start') +
             edgecov(log_year_diff[!miss_cases,!miss_cases]) +
             nodefactor('pols') +
             nodefactor('mino') +
             nodefactor('reli')  +
             nodematch('pols', level='Yes') +
             nodematch('reli', level='Yes') +
             nodematch('music', level='Yes') +
             nodecov('size_log') +
             edgecov(journ_size_diff_log[!miss_cases,!miss_cases])"
summary(as.formula(formula6))

m6 <- ergm(formula = as.formula(formula6),
           control = control_ergm, verbose = TRUE) # constraints removed
summary(m6)
vif.ergm(m6) # VIFs

# MCMC diagnostics and Goodness of fit
par(mfrow=c(2,2))
plot(gof(m6), normalize.reachability = TRUE) # We need endogenous factors

# MODEL 7 (Plus endogenous factors)
formula7 <- paste(formula6, "+
                 gwesp(decay = 0.2, fixed = TRUE)") 
summary(as.formula(formula7))  

m7 <- ergm(formula = as.formula(formula7),
           control = control_ergm, verbose = TRUE)
summary(m7)
vif.ergm(m7) # VIFs

# MCMC diagnostics and Goodness of fit
mcmc.diagnostics(m7)
par(mfrow=c(2,2))
plot(gof(m7), normalize.reachability = TRUE) # we need endogenous effects!!

################################################################################

# ADDITIONAL MODELS (SAMPLE SPACE CONSTRAINTS) ----

# 1) Based on long time differences
journal_ntw <- intergraph::asNetwork(journal_graph)
x <- as.matrix(journal_ntw) 
sum(x)/2 # ties observed
# Ties between journal with less than X years of difference in their launch time
sum(x*(year_diff <= 20))/2 # all 135
sum(x*(year_diff <= 15))/2 # 133
sum(x*(year_diff <= 10))/2 # 121
sum(x*(year_diff <= 5))/2 # 99
# Let's forbid ties beyond 10 years
forbidden_time <- year_diff > 10
sum(forbidden_time) # 29,554 cells fixed

delete.vertices(journal_ntw, which(miss_cases))
constraint_ergm_extra <- ~ Dyads(fix = ~ edgecov(forbidden_time[!miss_cases,!miss_cases]))

m8 <- ergm(formula = as.formula(formula7),
           constraints = constraint_ergm_extra, control = control_ergm, verbose = TRUE) # constraints removed
summary(m8)
vif.ergm(m8) # VIFs

# MCMC diagnostics and Goodness of fit
mcmc.diagnostics(m8)
par(mfrow=c(2,2))
plot(gof(m8), normalize.reachability = TRUE) 

##########################

# 2) Based on long distance differences
# Ties between journal with less than X km difference 
sum(x*(dist_matrix <= 2000))/2 # all but one
sum(x*(dist_matrix <= 1500))/2 # 131
sum(x*(dist_matrix <= 1000))/2 # 130
sum(x*(dist_matrix <= 500))/2 # 111
sum(x*(dist_matrix <= 100))/2 # 105

# Let's forbid ties beyond 500 km
forbidden_space <- dist_matrix > 500
sum(forbidden_space) # 70,068 cells fixed

constraint_ergm_extra2 <- ~ Dyads(fix = ~ edgecov(forbidden_space[!miss_cases,!miss_cases]))

m9 <- ergm(formula = as.formula(formula7),
           constraints = constraint_ergm_extra2, control = control_ergm, verbose = TRUE) # constraints removed
summary(m9)
vif.ergm(m9) # VIFs

# MCMC diagnostics and Goodness of fit
mcmc.diagnostics(m9)
par(mfrow=c(2,2))
plot(gof(m9), normalize.reachability = TRUE) 

##########################

# 3) Based on both time and space diff
forbidden_both <- forbidden_space + forbidden_time > 0
sum(forbidden_both) # 76,738 cells fixed

constraint_ergm_extra3 <- ~ Dyads(fix = ~ edgecov(forbidden_both[!miss_cases,!miss_cases]))

m10 <- ergm(formula = as.formula(formula7),
            constraints = constraint_ergm_extra3, control = control_ergm, verbose = TRUE) # constraints removed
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
delete.vertices(ntw1, which(miss_cases))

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
              gwdsp(decay = 0.25, fixed = TRUE) + 
              gwesp(decay = 0.1, fixed = TRUE)"
summary(as.formula(formula11))

m11 <- ergm(formula = as.formula(formula11),
            control = control_ergm, verbose = TRUE)
summary(m11)
vif.ergm(m11) # VIFs

# MCMC diagnostics and Goodness of fit
mcmc.diagnostics(m11)
par(mfrow=c(2,2))
plot(gof(m11), normalize.reachability = TRUE)

# MOSCOW
periodicals_moscow <- periodicals[!is.na(city) & str_detect(city,'Moscow')]
miss_cases <- is.na(periodicals_moscow$participants)
delete.vertices(ntw2, which(miss_cases))

# Necessary for dyadic factors 
moscow_sample <- which(periodicals[,!is.na(city) & str_detect(city,'Moscow') & !is.na(participants)])

formula12 <- "ntw2 ~ edges + 
              nodecov('start') +
              edgecov(log_year_diff[moscow_sample,moscow_sample]) +
              nodefactor('pols') +
              nodefactor('mino') +
              nodefactor('reli') +
              nodematch('pols', levels = 'Yes') +
              nodematch('music', levels = 'Yes')  +
              nodecov('size_log') +
              edgecov(journ_size_diff_log[moscow_sample,moscow_sample]) +
              gwdsp(decay = 0.25, fixed = TRUE) + 
              gwesp(decay = 0.25, fixed = TRUE)"
summary(as.formula(formula12))

m12 <- ergm(formula = as.formula(formula12),
            control = control_ergm, verbose = TRUE)
summary(m12)
vif.ergm(m12) # VIFs

# MCMC diagnostics and Goodness of fit
mcmc.diagnostics(m12)
par(mfrow=c(2,2))
plot(gof(m12), normalize.reachability = TRUE)

##########################

# Additional constraints by time in Leningrad and Moscow
# Leningrad
constraint_ergm_lening <- ~ Dyads(fix = ~ edgecov(forbidden_time[leningrad_sample,leningrad_sample]))

m13 <- ergm(formula = as.formula(formula11),
            constraints = constraint_ergm_lening, control = control_ergm, verbose = TRUE)
summary(m13)
vif.ergm(m13) # VIFs

# MCMC diagnostics and Goodness of fit
mcmc.diagnostics(m13)
par(mfrow=c(2,2))
plot(gof(m13), normalize.reachability = TRUE)

# In Moscow
constraint_ergm_moscow <- ~ Dyads(fix = ~ edgecov(forbidden_time[moscow_sample,moscow_sample]))

m14 <- ergm(formula = as.formula(formula12),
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
                 'Geometrically weighted dyadwise shared partners', # 17
                 'Geometrically weighted edgewise shared partners') # 18

# Coefficient names per model
coeff_names <- list(m0 = coeff_names[1],
                    m1 = coeff_names[1:4],
                    m2 = c(coeff_names[1],'Same city x Can tie',coeff_names[3:4]),
                    m3 = coeff_names[1:8],
                    m4 = coeff_names[c(1:4,9:11)],
                    m5 = coeff_names[c(1:7,12:14)],
                    m6 = coeff_names[c(1:7,12:14,15:16)],
                    m7 = coeff_names[c(1:7,12:14,15:16,18)],
                    m8 = coeff_names[c(1:7,12:14,15:16,18)],
                    m9 = coeff_names[c(1:7,12:14,15:16,18)],
                    m10 = coeff_names[c(1:7,12:14,15:16,18)],
                    # Sub-networks
                    m11 = coeff_names[c(1,3:4,5,7,12:14,15:16,17:18)], # Leningrad
                    m13 = coeff_names[c(1,3:4,5:7,12,14,15:16,17:18)], # Moscow
                    m12 = coeff_names[c(1,3:4,5,7,12:14,15:16,17:18)],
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
tab_models[-5,-c(3:4)] # remove unnecesary models and variable

write.csv(tab_models[-5,-c(3:4)],'figures/ergm.resuls.csv')

################################################################################

# GOODNESS-OF-FIT STATISTICS ---

miss_cases <- is.na(periodicals$participants) # this object was masked

tiff(filename="figures/Fig11.tiff",
     width=28, height=18,units="cm", 
     compression="lzw",bg="white",res=1000)
par(family = "serif")
layout(matrix(1:12, nrow = 3, ncol = 4, byrow = TRUE))
for(i in c(8,12,13)){ plot(gof(models[[i]]), normalize.reachability = TRUE) }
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

write.csv(tab_vif,'figures/ergm.resuls_vif.csv')

################################################################################