################################################################################
## SAMIZDAT PROJECT
## (4) ERGM (EXPONENTIAL RANDOM GRAPH MODEL) ANALYSES
## R script written by Jose Luis Estevez (University of Helsinki)
## Date: Oct 10th, 2025
################################################################################

# R PACKAGES REQUIRED
library(data.table);library(tidyverse);library(dplyr) # for data wrangling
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

# Location is already added
V(journal_graph)$geogr 
# Due to overlaps, let's have binary indicators
V(journal_graph)$leningrad <- periodicals[,!is.na(leningrad) & leningrad == "Leningrad"]
V(journal_graph)$moscow <- periodicals[,!is.na(moscow) & moscow == "Moscow"]
V(journal_graph)$unknown <- periodicals[,is.na(city)]

# Add number of all participants (not only editors)
N_node <- participants %>% 
  filter(!is.na(Participant)) %>% # remove journals with no participants
  #filter(str_detect(Role,regex("intitiator|initiator|editor", ignore_case = TRUE))) %>%
  group_by(journal_id) %>% 
  summarize(node_size = n())
periodicals <- left_join(periodicals,N_node,by=c("id" = "journal_id")) 
# Remember that journals with unknown participants cannot form ties!!! 
V(journal_graph)$can_tie <- ifelse(!is.na(periodicals$node_size),'Yes','No')

# Add subject addressed
V(journal_graph)$pols <- ifelse(periodicals$politics == 'Rights/Politics','Yes','No') 
V(journal_graph)$mino <- ifelse(periodicals$minorities == 'Minorities','Yes','No') 
V(journal_graph)$reli <- ifelse(periodicals$religion == 'Religion/Philosophy','Yes','No') 
V(journal_graph)$music <- ifelse(periodicals$music == 'Music','Yes','No') 

# Add year of creation and differences in years (log transformed)
hist(periodicals$start,breaks = 30)
V(journal_graph)$start <- scale(periodicals$start, center = TRUE, scale = TRUE)

year_diff <- outer(periodicals$start, periodicals$start, FUN = function(x, y) abs(x - y))
log_year_diff <- log(1 + year_diff)
std_year_diff <- scale(year_diff, center = TRUE, scale = TRUE)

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

# EXPONENTIAL RANDOM GRAPH MODELS ----

# Setting constraints to the sampling space
# Nodes without participants are set to have zero ties, the rest - the max degree possible
maxdeg <- network.size(journal_ntw) - 1 # maxdeg
(degree_limits <- ifelse(journal_ntw %v% "can_tie" == "Yes", maxdeg, 0))
constraint_ergm <- ~ bd(maxout = degree_limits)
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

# FORMULA 0 (STRUCTURAL EFFECTS ONLY)
formula0 <- "journal_ntw ~ edges"
summary(as.formula(formula0))

# MODEL 1 (Geography)
formula1 <- paste(formula0, "+
             (nodefactor('leningrad') : nodefactor('can_tie')) +
             (nodefactor('moscow') : nodefactor('can_tie')) +
             (nodefactor('unknown') : nodefactor('can_tie')) +
             (nodematch('leningrad', levels = 'TRUE') : nodefactor('can_tie')) +
             (nodematch('moscow', levels = 'TRUE') : nodefactor('can_tie'))") # remember only journals with participants can have ties
summary(as.formula(formula1))

m1 <- ergm(formula = as.formula(formula1),
           constraints = constraint_ergm, control = control_ergm, verbose = TRUE)
summary(m1)

# Let's find out if the sample constraint worked as sought
sim_networks <- simulate(m1, nsim = 100) # extract 100 simulated networks
# Get the degrees of nodes and put the info into a table (each column is a simulation)
sim_table <- data.table(do.call(cbind,lapply(sim_networks,degree)))
sim_table
# Which journalls were constrained to degree zero?
which(degree_limits == 0)
# These values need to be all zeroes
sim_table[which(degree_limits == 0)]
all(unlist(sim_table[which(degree_limits == 0)]) == 0) # this worked perfectly

# MODEL 2 (Temporal factors: launch year and (log) difference in launch years)
formula2 <- paste(formula0, "+  
             (nodecov('start') : nodefactor('can_tie')) +
             (edgecov(log_year_diff) : nodefactor('can_tie'))")
summary(as.formula(formula2))

m2 <- ergm(formula = as.formula(formula2),
           constraints = constraint_ergm, control = control_ergm, verbose = TRUE)
summary(m2)

# MODEL 3 (Subjects)
formula3 <- paste(formula0, "+  
                 (nodefactor('pols') : nodefactor('can_tie')) +
                 (nodefactor('mino') : nodefactor('can_tie')) +
                 (nodefactor('reli') : nodefactor('can_tie')) +
                 (nodefactor('music') : nodefactor('can_tie'))")
summary(as.formula(formula3))

m3 <- ergm(formula = as.formula(formula3),
           constraints = constraint_ergm, control = control_ergm, verbose = TRUE)
summary(m3)

# MODEL 4 (All three dimensions together)
formula4 <- paste(formula1, "+ 
                 (nodecov('start') : nodefactor('can_tie')) +
                 (edgecov(log_year_diff) : nodefactor('can_tie')) +
                 (nodefactor('pols') : nodefactor('can_tie')) +
                 (nodefactor('mino') : nodefactor('can_tie')) +
                 (nodefactor('reli') : nodefactor('can_tie')) +
                 (nodefactor('music') : nodefactor('can_tie'))")
summary(as.formula(formula4))

m4 <- ergm(formula = as.formula(formula4),
           constraints = constraint_ergm, control = control_ergm, verbose = TRUE)
summary(m4)

# MODEL 5 (Homophily on Right/Politics)
formula5 <- paste(formula4, "+ 
                 (nodematch('pols', levels = 'Yes') : nodefactor('can_tie'))")
summary(as.formula(formula5))

m5 <- ergm(formula = as.formula(formula5),
           constraints = constraint_ergm, control = control_ergm, verbose = TRUE)
summary(m5)

# MCMC diagnostics and Goodness of fit
mcmc.diagnostics(m5)
par(mfrow=c(2,2))
plot(gof(m5), normalize.reachability = TRUE) 

# MODEL 6 (Structural efffects)
formula6 <- paste(formula5, "+ 
             gwdegree(decay=log(2),fixed=TRUE) +
             gwesp(decay = log(2), fixed = TRUE) +
             twopath")
summary(as.formula(formula6))

m6 <- ergm(formula = as.formula(formula6),
           constraints = constraint_ergm, control = control_ergm, verbose = TRUE)
summary(m6)

# MCMC diagnostics and Goodness of fit
mcmc.diagnostics(m6)
par(mfrow=c(2,2))
plot(gof(m6), normalize.reachability = TRUE) 

################################################################################

# SEPARATE MODELS FOR LENINGRAD AND MOSCOW ----

# If we wanted to use interaction terms, but these models would cause high VIFs
#formula6 <- paste(formula6, "+ 
#                 F(~(nodefactor('pols') : nodefactor('can_tie')), ~nodematch('leningrad', levels = 'TRUE')) +
#                 F(~(nodefactor('pols') : nodefactor('can_tie')), ~nodematch('moscow', levels = 'TRUE')) +
#                 F(~(nodematch('pols', level='Yes') : nodefactor('can_tie')), ~nodematch('leningrad', levels = 'TRUE')) +
#                 F(~(nodematch('pols', level='Yes') : nodefactor('can_tie')), ~nodematch('moscow', levels = 'TRUE'))")

# LENINGRAD
ntw1_log_year_diff <- log_year_diff[periodicals[,!is.na(city) & str_detect(city,'Leningrad')],
                                    periodicals[,!is.na(city) & str_detect(city,'Leningrad')]]
# Nodes without participants are set to have zero ties, the rest - the max degree possible
maxdeg_leningrad <- network.size(ntw1) - 1 # maxdeg
(degree_limits_leningrad <- ifelse(ntw1 %v% "can_tie" == "Yes", maxdeg_leningrad, 0))
constraint_ergm_ntw1 <- ~ bd(maxout = degree_limits_leningrad)

summary(ntw1 ~ edges + 
          gwdegree(decay=log(2),fixed=TRUE) +
          gwesp(decay = log(2), fixed = TRUE) +
          degree(d=0) + 
          (nodecov('start') : nodefactor('can_tie')) +
          (edgecov(ntw1_log_year_diff) : nodefactor('can_tie')) +
          (nodefactor('pols') : nodefactor('can_tie')) +
          (nodefactor('mino') : nodefactor('can_tie')) +
          (nodefactor('reli') : nodefactor('can_tie')) +
          (nodefactor('music') : nodefactor('can_tie')) +
          (nodematch('pols', levels = 'Yes') : nodefactor('can_tie')))

m7 <- ergm(ntw1 ~ edges + 
             gwdegree(decay=log(2),fixed=TRUE) +
             gwesp(decay = log(2), fixed = TRUE) +
             #degree(d=0) + 
             (nodecov('start') : nodefactor('can_tie')) +
             (edgecov(ntw1_log_year_diff) : nodefactor('can_tie')) +
             (nodefactor('pols') : nodefactor('can_tie')) +
             #(nodefactor('mino') : nodefactor('can_tie')) + # there were no minority journals in Leningrad
             (nodefactor('reli') : nodefactor('can_tie')) +
             (nodefactor('music') : nodefactor('can_tie')) +
             (nodematch('pols', levels = 'Yes') : nodefactor('can_tie')),
           constraints = constraint_ergm_ntw1, control = control_ergm, verbose = TRUE)
summary(m7)

# MCMC diagnostics and Goodness of fit
mcmc.diagnostics(m7)
par(mfrow=c(2,2))
plot(gof(m7), normalize.reachability = TRUE)

# MOSCOW
ntw2_log_year_diff <- log_year_diff[periodicals[,!is.na(city) & str_detect(city,'Moscow')],
                                    periodicals[,!is.na(city) & str_detect(city,'Moscow')]]
# Nodes without participants are set to have zero ties, the rest - the max degree possible
maxdeg_moscow <- network.size(ntw2) - 1 # maxdeg
(degree_limits_moscow <- ifelse(ntw2 %v% "can_tie" == "Yes", maxdeg_moscow, 0))
constraint_ergm_ntw2 <- ~ bd(maxout = degree_limits_moscow)

summary(ntw2 ~ edges +  +
          gwdegree(decay=log(2),fixed=TRUE) +
          gwesp(decay = log(2), fixed = TRUE) +
          degree(d=0) + 
          (nodecov('start') : nodefactor('can_tie')) +
          (edgecov(ntw2_log_year_diff) : nodefactor('can_tie')) +
          (nodefactor('pols') : nodefactor('can_tie')) +
          (nodefactor('mino') : nodefactor('can_tie')) +
          (nodefactor('reli') : nodefactor('can_tie')) +
          (nodefactor('music') : nodefactor('can_tie')) +
          (nodematch('pols', levels = 'Yes') : nodefactor('can_tie')))

m8 <- ergm(ntw2 ~ edges +
             gwdegree(decay=log(2),fixed=TRUE) +
             gwesp(decay = log(2), fixed = TRUE) + 
             degree(d=0) + 
             (nodecov('start') : nodefactor('can_tie')) +
             (edgecov(ntw2_log_year_diff) : nodefactor('can_tie')) +
             (nodefactor('pols') : nodefactor('can_tie')) +
             (nodefactor('mino') : nodefactor('can_tie')) +
             (nodefactor('reli') : nodefactor('can_tie')) +
             (nodefactor('music') : nodefactor('can_tie')) +
             (nodematch('pols', levels = 'Yes') : nodefactor('can_tie')),
           constraints = constraint_ergm_ntw2, control = control_ergm, verbose = TRUE)
summary(m8)

# MCMC diagnostics and Goodness of fit
mcmc.diagnostics(m8)
par(mfrow=c(2,2))
plot(gof(m8), normalize.reachability = TRUE)

################################################################################

# Save results
models <- list(m1,m2,m3,m4,m5,m6,m7,m8)
saveRDS(models, "erg_models.rds")

################################################################################

# ERGM RESULTS AS A TABLE ----

tab_models <- models

coeff_names <- c('Edges', # 1
                 'Geometrically weighted degree (decay = ln(2))',
                 'Geometrically weighted edgewise shared partners (decay = ln(2))',
                 'Leningrad x Can tie', # 4
                 'Moscow x Can tie',
                 'Unknown location x Can tie',
                 'Within Leningrad x Can tie',
                 'Within Moscow x Can tie',
                 'Launch year x Can tie', # 9
                 'Difference in launch years (ln) x Can tie',
                 'Rights/Politics x Can tie', # 11
                 'Minorities x Can tie',
                 'Religion/Philosophy x Can tie',
                 'Music x Can tie',
                 'Between Rights/Politics journals x Can tie', # 15
                 'Rights/Politics journals x Within Leningrad x Can tie',
                 'Rights/Politics journals x Within Moscow x Can tie',
                 'Between Rights/Politics journals x Within Leningrad x Can tie',
                 'Between Rights/Politics journals x Within Moscow x Can tie')
coeff_names

for(i in seq_along(tab_models)){
  tab_models[[i]] <- coefficients(summary(tab_models[[i]])) # get coefficients
  # Customize results
  tab_models[[i]] <- as.data.table(tab_models[[i]])
  if(i %in% c(1,4:6)){
    tab_models[[i]][,effect := coeff_names[c(1,4:(nrow(tab_models[[i]])+2))]] # add names
  }else if(i == 2){
    tab_models[[i]][,effect := coeff_names[c(1,9:10)]]
  }else if(i == 3){
    tab_models[[i]][,effect := coeff_names[c(1,11:14)]]
  }else if(i == 7){
    tab_models[[i]][,effect := coeff_names[c(1:3,9:10,11,13:14,15)]]
  }else if(i == 8){
    tab_models[[i]][,effect := c(coeff_names[1:3],
                                 'Isolates',
                                 coeff_names[c(9:10,11:14,15)])]
  }
  tab_models[[i]] <- tab_models[[i]][,c(6,1,2,5)] # estimate, SE, and p-val
  # Round values and add stars
  tab_models[[i]][,`Estimate` := round(`Estimate`,2)]
  tab_models[[i]][,`Std. Error` := round(`Std. Error`,2)]
  tab_models[[i]][,sign := ifelse(`Pr(>|z|)` < 0.001,'***',
                                  ifelse(`Pr(>|z|)` < 0.01,'**',
                                         ifelse(`Pr(>|z|)` < 0.05,'*','')))]
  tab_models[[i]][,`Pr(>|z|)` := round(`Pr(>|z|)`,3)]
  tab_models[[i]][,model := paste('Model',i,sep=' ')] # Add model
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

write.csv(tab_models,'figures/ergm.resuls.csv')

################################################################################

# GOODNESS-OF-FIT STATISTICS ---

tiff(filename="figures/Fig11.tiff",
     width=28, height=18,units="cm", 
     compression="lzw",bg="white",res=1000)
par(family = "serif")
layout(matrix(1:12, nrow = 3, ncol = 4, byrow = TRUE))
plot(gof(models[[5]]), normalize.reachability = TRUE)
plot(gof(models[[7]]), normalize.reachability = TRUE)
plot(gof(models[[8]]), normalize.reachability = TRUE)
dev.off()

################################################################################

# CHECK VIF FOR COLLINEARITY ----

tab_vif <- lapply(models, vif.ergm) # apply function

for(i in seq_along(tab_vif)){
  tab_vif[[i]] <- data.table(t(round(tab_vif[[i]],2)))
  tab_vif[[i]][,model := paste('Model',i,sep=' ')] # Add model
  
  if(i %in% c(1,4:6)){
    tab_vif[[i]][,effect := coeff_names[c(4:(nrow(tab_vif[[i]])+3))]] # add names
  }else if(i == 2){
    tab_vif[[i]][,effect := coeff_names[c(9:10)]] 
  }else if(i == 3){
    tab_vif[[i]][,effect := coeff_names[c(11:14)]] 
  }else if(i == 7){
    tab_vif[[i]][,effect := coeff_names[c(2:3,9:10,11,13:14,15)]]
  }else if(i == 8){
    tab_vif[[i]][,effect := c(coeff_names[2:3],
                              'Isolates',
                              coeff_names[c(9:10,11:14,15)])]
  }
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