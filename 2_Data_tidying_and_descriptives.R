################################################################################
## SAMIZDAT PROJECT
## (2) DATA TIDYING AND DESCRIPTIVES
## R script written by Jose Luis Estevez (University of Helsinki)
## Date: Jul 30th, 2026
################################################################################

# R PACKAGES REQUIRED
library(readxl) # for loading the xlsx file
library(data.table);library(tidyverse) # for data wrangling
library(ggpubr);library(RColorBrewer);library(scales) # for visualization purposes
library(stringr) # for detection of text patterns
library(maps) # for geopgraphic data
library(survival) # for expanding data to event-history format
library(igraph);library(netseg) # for network descriptives and visualizations
library(broom) # for model's presentation

# Clean the environment
rm(list = ls())

# Load data
load('data/data1_samizdat_periodicals.RData')
cities <- as.data.table(read_excel("data/data2_cities.xlsx"))
journal_participants <- as.data.table(read_excel("data/data3_journal_participants_enriched.xlsx"))
repression <- as.data.table(read.csv('data/data4_istochnik_repression.csv'))

# Set theme for plots 
source('0_Samizdat_theme.R')
theme_set(theme_paper)

################################################################################

# TURN INTO DATAFRAME ----

periodicals <- do.call(rbind, lapply(periodicals_details, function(x) {
  # Split city, country, language, and subject by newline and trim spaces
  city_split <- str_split(x$city, "\n") %>% sapply(str_trim)  
  country_split <- str_split(x$country, "\n") %>% sapply(function(c) str_trim(gsub("\\(.*?\\)", "", c)))
  language_split <- str_split(x$language, "\n") %>% sapply(str_trim)
  subject_split <- str_split(x$subject, "\n") %>% sapply(str_trim)
  # Create data frame
  data.frame(
    title = paste(x$title, collapse = " "),
    title_cyrillic = paste(x$title_cyrillic, collapse = " "),
    start = paste(x$start, collapse = " "),
    end = paste(x$end, collapse = " "),
    city = paste(city_split, collapse = "|"),
    country = paste(country_split, collapse = "|"),
    language = paste(language_split, collapse = "|"),
    subject = paste(subject_split, collapse = "|"),
    stringsAsFactors = FALSE
  )
}))

# Turn into data table and refine some variables
periodicals <- as.data.table(periodicals)

# Add an ID to all periodicals
periodicals$id <- paste('journ',sprintf("%03d",1:length(periodicals_details)),sep='_')
periodicals <- periodicals[,c(9,1:8)]

# Titles in lower case
periodicals[,title := tools::toTitleCase(tolower(title))]
periodicals[,title_cyrillic := tools::toTitleCase(tolower(title_cyrillic))]
# If end is '', use NA instead
periodicals[end == '',end := NA]
# Define years as numbers
periodicals[,start := as.integer(start)]
periodicals[,end := as.integer(end)]

# For country and city, if 'unknown' or '', use "Missing" instead
periodicals[country %in% c('','unknown'),.(id,title,country,city)]
periodicals[country %in% c('','unknown'),country := '(Location unknown)']
periodicals[city %in% c('','s.l.','unknown'),.(id,title,country,city)]
periodicals[city %in% c('','s.l.','unknown'),city := '(Location unknown)']
# There are an additional 29 cases that read s.l. "sine loco"
periodicals[str_detect(city,'s.l.'),.(id,title,country,city)]
periodicals[,sineloco := ifelse(str_detect(city,'s.l.'),'Sine loco','Known city')]
periodicals[, table(city, useNA = 'always')]
# Missing location is especially prevalent in Lithuania
periodicals[str_detect(city,'s.l.|unknown'),table(country)] 

# 24 journals with known multiple places
periodicals[str_detect(city,'\\|'),.(id,title,country,city)]
# Let's mark these as multi-location
periodicals[,multicity := ifelse(str_detect(city,"\\|"),'Several locations','One location')]
# How many of these in Moscow or Leningrad?
periodicals[multicity == 'Several locations',sum(str_detect(city,'Moscow|Leningrad'))] # 17
periodicals[multicity == 'Several locations',sum(str_detect(city,'Moscow'))] # 14

################################################################################

# SOME DESCRIPTIVES ----

# When where these journals created?
periodicals[,range(start)] # 1956-1986
hist(periodicals[,start], breaks = 31)

periodicals[,table(cut(start, c(min(periodicals$start, na.rm = TRUE) - 1, 1966, 1976),
                       right = TRUE), useNA = 'always')]
# 43 journals created between 1956-66, 83 between 1967-76, and 178 between 1977-86

# When where these journals closed?
nrow(periodicals[is.na(end)]) # 43 is not stated when they finished
periodicals[,range(end,na.rm=TRUE)] # 1956-2013
hist(periodicals[,end], breaks = 31)
# More details
periodicals[,table(cut(end, c(min(periodicals$end, na.rm = TRUE) - 1, 1986, 1990,
                              max(periodicals$end, na.rm = TRUE)),
                       right = TRUE), useNA = 'always')]
# 209 closed up to 1986, 38 journals closed between 1987-90, and 14 after 1990
# 43 journals are missing the end date

# Journals by country
# To look at this better, let's split, so we can have journal-country information
periodical_country <- periodicals %>%
  separate_rows(country, sep = "\\|")
periodical_country <- as.data.table(periodical_country)
# How many journals found in X country? 
periodical_country %>%
  group_by(country) %>%
  summarize(journals = n()) %>%
  arrange(desc(journals)) # More than 2/3 in Russia

# Journals by city 
# To look at this better, let's split, so we can have journal-city information
periodical_city <- periodicals %>%
  separate_rows(city, sep = "\\|")
periodical_city <- as.data.table(periodical_city)
# How many journals in X city?
periodical_city %>%
  group_by(city) %>%
  summarize(journals = n()) %>%
  arrange(desc(journals)) # Large presence in Moscow (107) and Leningrad (64)

# Journals by subject
# To look at this better, let's split, so we can have journal-subject information
periodical_subject <- periodicals %>%
  separate_rows(subject, sep = "\\|")
periodical_subject <- as.data.table(periodical_subject)
# How many journals include X subject
periodical_subject %>%
  group_by(subject) %>%
  summarize(journals = n()) %>%
  arrange(desc(journals)) 

################################################################################

# CONVICTIONS PER YEAR ---- 

# Repression data
repression_plot <- pivot_longer(repression, -year, 
                                names_to = 'article', values_to = 'count')
repression_plot$article <- factor(repression_plot$article, 
                                  labels = c('Article 190','Article 70'))

tiff(filename = "figures/Fig1.tiff", width = 20, height = 12, units = "cm", 
     compression = "lzw", bg = "white", res = 1000)
ggplot(data = repression_plot) +
  geom_vline(xintercept = c(1968.5,1979.5,1985.5),linetype='dashed',color='red3') +  
  annotate(
    "text", x = 1968.5 - .5, y = 1250,  # Adjusted x-position
    label = "Prague Spring",
    hjust = 0.5,  # Right-justify
    vjust = 0.5, # Center vertically
    srt = 90, size = 3, color = "red3", family = "serif") +
  annotate(
    "text", x = 1979.5 - .5, y = 1250,
    label = "Crackdown on unofficial intellectuals",
    hjust = 0.5, srt = 90, size = 3, color = "red3", family = "serif") +
  annotate(
    "text", x = 1985.5 - .5, y = 1250,
    label = '"Glasnot" and "Perestroika"',
    hjust = 0.5, srt = 90, size = 3, color = "red3", family = "serif" ) +
  geom_area(aes(x = year, y = count, fill = article), color = 'grey15', alpha = .5) +
  geom_text(data = repression_plot %>% 
              group_by(year) %>% 
              summarise(count = sum(count, na.rm = TRUE)),
            aes(x = year, y = count + 75, label = count), 
            srt = 45, size=3, family = "serif") +  
  scale_fill_manual(values = brewer.pal(5,"Greys")[c(5,3)]) +
  labs(x='Calendar time',y='Count',fill=NULL) +
  theme(legend.position = c(0.825,0.85))
dev.off()

################################################################################

# MAP ---- 

worldmap <- as.data.table(map_data('world')) # Soviet Union's map
# Highlight the former Soviet Union
worldmap[,ussr := ifelse(region %in% c('Russia','Ukraine','Belarus','Moldova',
                                       'Lithuania','Latvia','Estonia','Georgia','Armenia','Azerbaijan',
                                       'Kazakhstan','Kyrgyzstan','Tajikistan','Turkmenistan','Uzbekistan'),
                         'USSR','Abroad')]

# Coordinates of the cities in the data
print(cities)
# Merge this data
periodical_city <- merge(periodical_city,cities,by='city',all.x=TRUE)
# Information missing?
periodical_city[is.na(lat),table(city,country,useNA='always')]

# One observation per city-journal only
static <- periodical_city %>%
  group_by(city,lat,long) %>%
  summarize(N = n())
static <- as.data.table(static)

# Visualization
tiff(filename="figures/Fig2.tiff",
     width=18, height=12,units="cm", 
     compression="lzw",bg="white",res=1000)
ggplot() + 
  geom_polygon(data = worldmap,
               aes(x=long,y=lat,group=group,fill=ussr),color='grey40') +
  coord_fixed(ratio = 1.75,xlim = c(24,145),ylim = c(36,75)) + 
  scale_fill_manual(values = c('grey95','antiquewhite3')) +
  geom_point(data = static,aes(x=long,y=lat,size=N),color='red3',alpha=1/2) + 
  labs(x='Longitude',y='Latitude',size='Periodicals') +
  guides(fill = "none") + # Exclude fill from the legend
  theme(legend.position = 'top') 
dev.off()

################################################################################

# VARIABLE CREATION: LIFESPAN COHORT, LOCATION, SUBJECT AND TEAM SIZE ----

# 1) Lifespan: How many years did journals lasted?
periodicals[,yearsactive := end - start]
# Mean duration
periodicals[,mean(yearsactive, na.rm=TRUE)] # 3.18 years on average
periodicals[,median(yearsactive, na.rm=TRUE)] # median 1 year

# 2) Cohort by year of creation 1956-1968, 1969-1979, 1980-1986
periodicals[,cohort := cut(start,c(1955,1966,1976,1986), right=TRUE)]
periodicals[,cohort := factor(cohort, labels=c('1956-1966','1967-1976','1977-1986'))]
periodicals[,table(cohort, useNA='always')]

# 3) Indicators for Leningrad and Moscow (the main epicenters of dissidence), plus multicity
periodicals[,leningrad := ifelse(str_detect(city,'Leningrad'),1,0)]
periodicals[,leningrad := factor(leningrad, levels = c(0,1), labels = c('Elsewhere','Leningrad'))]
periodicals[,moscow := ifelse(str_detect(city,'Moscow'),1,0)]
periodicals[,moscow := factor(moscow, levels = c(0,1), labels = c('Elsewhere','Moscow'))]
periodicals[,multicity := factor(multicity)]
periodicals[,table(moscow,leningrad,multicity,useNA = 'always')] # there is an small overlap of 5 journals

# 4) Indicator of subjects covered: Human rights/politics, Minorities, Religion, Music)
unique(unlist(strsplit(periodicals$subject, "\\|"))) # all topics
politics <- 'Defense of Rights|Economy|Socio-political'
minorities <- 'Tatar|German|Jewish' # only these three
# Proxies as some categories overlap
periodicals[,politics := ifelse(str_detect(subject,politics),1,0)]
periodicals[,politics := factor(politics, levels = c(0,1), labels = c('Else','Rights/Politics'))]
periodicals[,minorities := ifelse(str_detect(subject,minorities),1,0)]
periodicals[,minorities := factor(minorities, levels = c(0,1), labels = c('Else','Minorities'))]
periodicals[,religion := ifelse(str_detect(subject,'Religion/Philosophy'),1,0)]
periodicals[,religion := factor(religion, levels = c(0,1), labels = c('Else','Religion/Philosophy'))]
periodicals[,music := ifelse(str_detect(subject,'Music'),1,0)]
periodicals[,music := factor(music, levels = c(0,1), labels = c('Else','Music'))]

# 5) Number of participants/editors
participants <- list() # Create list where allocate all the information
# Extract information 
for(i in seq_along(periodicals_details)){
  participants[[i]] <- data.table(periodicals_details[[i]]$editors)
  participants[[i]][,id := periodicals$id[i]] # add ID of the journal
}
# Remove those cases with no information on participants
participants <- participants[sapply(participants,ncol) == 5] # need 5 columns
# Turn into a data table
participants <- do.call(rbind,participants)

# Check the roles
participants[,editor := 1*(str_detect(Role, regex("intitiator|initiator|editor", ignore_case = TRUE)))] 
participants[,table(editor)] # almost all participants are editors
# Total unique participants: 662
length(participants[,unique(Participant)]) 
# Participants who were not editors: 16
length(participants[,unique(Participant)]) - length(participants[editor == 1,unique(Participant)])
participants[editor == 0,table(Role)] # otherwise, compiler, distributor, etc.

# How many periodicals have editors-in-chief
participants[str_detect(Role,'chief'),unique(id)] # 11

# Number of editors/participant per journal
editors <- participants %>% 
  filter(str_detect(Role,regex("intitiator|initiator|editor", ignore_case = TRUE))) %>%
  group_by(id) %>% 
  summarize(editors = n())
participants <- participants %>% 
  group_by(id) %>% 
  summarize(participants = n())

# Merge data
periodicals <- merge(periodicals,editors,by='id',all.x=TRUE)
periodicals[,table(editors,useNA = 'always')] # 51 cases unknown
periodicals <- merge(periodicals,participants,by='id',all.x=TRUE)
periodicals[,table(participants,useNA = 'always')] # 48 cases unknown
plot(periodicals[,.(editors,participants)]) # very similar dimensions

# Simplify to categorical form: 1-2, 3-4, and 5+ editors/participants
periodicals[,editors_cat := cut(editors,c(0,2,4,periodicals[,max(editors,na.rm=TRUE)]),right=TRUE)]
periodicals[,participants_cat := cut(participants,c(0,2,4,periodicals[,max(participants,na.rm=TRUE)]),right=TRUE)]
periodicals[,table(editors_cat,useNA = 'always')]
periodicals[,table(participants_cat,useNA = 'always')]
periodicals[is.na(editors_cat), editors_cat := 'Unknown']
periodicals[is.na(participants_cat), participants_cat := 'Unknown']
periodicals[,editors_cat := factor(editors_cat,labels=c('1-2 editors','3-4 editors',
                                                        '5+ editors','Unknown'))]
periodicals[,participants_cat := factor(participants_cat,labels=c('1-2 participants','3-4 participants',
                                                                  '5+ participants','Unknown'))]
periodicals[,table(editors_cat,participants_cat)] # Very similar dimensions again

# Do we observe differences in lifespan based on these factors?
periodicals %>% group_by(cohort) %>% summarize(mean(yearsactive,na.rm=TRUE))
periodicals %>% group_by(leningrad) %>% summarize(mean(yearsactive,na.rm=TRUE))
periodicals %>% group_by(moscow) %>% summarize(mean(yearsactive,na.rm=TRUE))
periodicals %>% group_by(multicity) %>% summarize(mean(yearsactive,na.rm=TRUE))
periodicals %>% group_by(politics) %>% summarize(mean(yearsactive,na.rm=TRUE))
periodicals %>% group_by(minorities) %>% summarize(mean(yearsactive,na.rm=TRUE))
periodicals %>% group_by(religion) %>% summarize(mean(yearsactive,na.rm=TRUE))
periodicals %>% group_by(music) %>% summarize(mean(yearsactive,na.rm=TRUE))
periodicals %>% group_by(editors_cat) %>% summarize(mean(yearsactive,na.rm=TRUE))
periodicals %>% group_by(participants_cat) %>% summarize(mean(yearsactive,na.rm=TRUE))
# Multicity, religion, and having a large number of participants/editors relate to longer lifespans

################################################################################

# PARTICIPANTS/EDITORS ----

# Extract all participants' data and combine into one data.table
participants <- rbindlist(
  lapply(seq_along(periodicals_details), function(i) {
    dt <- as.data.table(periodicals_details[[i]]$editors)
    dt[, journal_id := periodicals$id[i]]  # add journal ID
    dt
  }), 
  fill = TRUE
)
# Filter to only keep records with actual names

# Clean participant names (strange characters or first name after surname)
participants[, Participant := str_remove_all(Participant, '\\\\"')]  # Remove all quotes (Russian hard signs)
participants[str_detect(Participant, regex("Luk.*ianenko", ignore_case = TRUE)),
             Participant := "Luk''ianenko, Levko"]
participants[str_detect(Participant, regex("Pod.*iapol", ignore_case = TRUE)),
             Participant := "Pod''iapol'skii, Grigorii"]
participants[str_detect(Participant, regex("Kriuchkov", ignore_case = TRUE)),
             Participant := "Kriuchkov, G. K."]

# Identify editors (more robust pattern matching)
participants[, editor := fifelse(
  str_detect(Role, regex("intitiator|initiator|editor", ignore_case = TRUE)),
  1L, 0L
)]

# Keep only key variables
participants <- participants[, .(Participant, journal_id, Role, editor)]

# Count participants
uniqueN(participants[!is.na(Participant)]$Participant) # 662 unique participants
# Count only editors
uniqueN(participants[editor == 1][!is.na(Participant)]$Participant) # 646

# Extract surnames
participants[, surname := str_trim(str_extract(Participant, "^[^,]+"))]
# Count unique surnames
uniqueN(participants[!is.na(Participant)]$surname) # 628 unique surnames

# Add location based on journals
# Let's use the journal location
participants <- merge(participants,periodicals[,.(id,country,city,start,end)],by.x='journal_id',by.y='id',all.x=TRUE)
# Some corrections
participants[c(276,278,280,281),]
participants[c(276,278,280,281),city := c('Leningrad','Leningrad','Moscow','Riga')] 
participants[c(276,278,280,281),country := c('Russia','Russia','Russia','Latvia')] 
participants[c(276,278,280,281),]

################################################################################

# ADD GENDER AND ETHNIC BACKGROUND ----

# Check gender 
journal_participants[,table(gender,useNA = 'always')]
journal_participants[gender == '?',gender := NA] # ? to NA
journal_participants[,table(gender,useNA = 'always')]
journal_participants[,prop.table(table(gender))*100] # percentage

# Check ethnicity
journal_participants[,table(ethnicity,useNA = 'always')] # too many categories!
# Activate this line to reduce to first ethnic classification only
journal_participants[,ethnicity := str_split(ethnicity, "\\|", simplify = TRUE)[,1]]
# let's merge some groups
journal_participants[,ethnicity2 := case_when(
  str_detect(ethnicity,'Jewish') ~ 'Jewish',
  str_detect(ethnicity,'Lithuanian|Latvian|Estonian') ~ 'Baltic',
  str_detect(ethnicity,'Polish') ~ 'Polish',
  str_detect(ethnicity,'Ukrainian|Belarussian') ~ 'Ukrainian/Belarussian',
  str_detect(ethnicity,'Russian') ~ 'Russian',
  str_detect(ethnicity,'Armenian|Georgian|German|Muslim|Tatar|Finnish|Romanian|English|Korean') ~ 'Other',
  TRUE ~ NA 
)]
journal_participants[,table(ethnicity2,useNA = 'always')]
journal_participants[,prop.table(table(ethnicity2))*100] 

# Add the additional information
participants <- merge(participants,
                      journal_participants[,.(participant,surname,gender,ethnicity_suesse,ethnicity,ethnicity2)],
                      by.x=c('Participant','surname'),
                      by.y=c('participant','surname'),
                      all.x=TRUE)
participants <- participants[order(journal_id)]

################################################################################

# EDITORS AT START AND TIME-VARYING NUMBER OF EDITORS ----

(role_audit <- participants[, .N, by = Role][order(-N)])
# 115 unique values were observed, falling into three buckets: 
# 1) plain role words with no digits ("editor", "initiator", "technical editor"); 
# 2) issue-number-only mentions in many formats ("No. 3", "No. 1 - No. 4", "No. 1 (19) - No. 6 (24)", "No. 3-", etc.); 
# 3) and year-bearing mentions, including some that mix a year range with a detailed issue list ("1975-1982, No. 35-53, 54-55, ...") 
# and multiple non-contiguous year mentions ("1970, 1972-1973, No. 12, 28-30").

# ------------------------------------------------------------------
# STEP 1 -- PARSE Role INTO (start_year, end_year, tenure_type)
# ------------------------------------------------------------------

# All journals fall in 1956-1990, so any bare 2-digit year is unambiguously 19xx
expand_2digit_year <- function(y) {
  y <- as.integer(y)
  ifelse(!is.na(y) & y < 100L, 1900L + y, y)
}

extract_min_issue <- function(role) {
  hits <- str_extract_all(role, regex("No\\.?\\s*\\d+", ignore_case = TRUE))[[1]]
  if (length(hits) == 0) return(NA_integer_)
  nums <- as.integer(str_extract(hits, "\\d+"))
  min(nums)
}

parse_role <- function(role) {
  if (is.na(role)) {
    return(data.table(role_start_year = NA_integer_, role_end_year = NA_integer_,
                      role_tenure_type = "undated", role_min_issue = NA_integer_))
  }
  
  ym <- str_match_all(role, "(\\d{4})(?:\\s*[-–—]\\s*(\\d{2,4}))?")[[1]]
  
  if (nrow(ym) > 0) {
    starts <- as.integer(ym[, 2])
    ends   <- ifelse(is.na(ym[, 3]), starts, expand_2digit_year(ym[, 3]))
    return(data.table(role_start_year = min(starts), role_end_year = max(ends),
                      role_tenure_type = "dated_range", role_min_issue = NA_integer_))
  }
  
  if (str_detect(role, regex("No\\.?\\s*\\d+", ignore_case = TRUE))) {
    return(data.table(role_start_year = NA_integer_, role_end_year = NA_integer_,
                      role_tenure_type = "issue_based", role_min_issue = extract_min_issue(role)))
  }
  
  data.table(role_start_year = NA_integer_, role_end_year = NA_integer_,
             role_tenure_type = "undated", role_min_issue = NA_integer_)
}

parsed <- rbindlist(lapply(participants$Role, parse_role))
participants[, `:=`(
  role_start_year  = parsed$role_start_year,
  role_end_year    = parsed$role_end_year,
  role_tenure_type = parsed$role_tenure_type,
  role_min_issue   = parsed$role_min_issue
)]

# Check for how many editors/journals, date or issue info is available 
participants[, table(role_tenure_type, useNA = "always")]
participants[role_tenure_type == 'dated_range',length(unique(journal_id))]
participants[role_tenure_type == 'issue_based',length(unique(journal_id))]

# Sanity check: dated ranges with end < start (none observed as of the last
# audit, but re-check after any data refresh)
participants[role_tenure_type == "dated_range" & role_end_year < role_start_year,
             .(Participant, journal_id, Role, role_start_year, role_end_year)]

# ------------------------------------------------------------------
# STEP 2 -- FLAG tenures that fall outside the journal's own recorded start/end
# ------------------------------------------------------------------
participants[role_tenure_type == "dated_range",
             out_of_bounds := (role_start_year < start) |
               (!is.na(end) & role_end_year > end)]
unresolved <- participants[out_of_bounds == TRUE,
                           .(Participant, journal_id, Role, start, end,
                             role_start_year, role_end_year)]
unresolved  # inspect by hand before proceeding

# These two cases corresponds to the journal Menestrel', operating between 1979-84
# We can assume that Krylov was the single editor during the whole period, 
# while Zhukov took over the journal for preservation...

# ------------------------------------------------------------------
# STEP 3 -- POLICY: how to treat editors with NO usable date OR issue
#           info (the "undated" bucket, 82.4% of editor-role rows).#
#   "assume_full_run" : treat as active journal-start to journal-end.
#   "unknown"         : leave as NA/excluded rather than assumed present.
# ------------------------------------------------------------------
policy_undated <- "assume_full_run"   # <- change to "unknown" to compare

eds_only <- participants[editor == 1]

# ------------------------------------------------------------------
# STEP 4 -- AT-START determination (per editor-role row), using the
#           strongest available evidence type per row
# ------------------------------------------------------------------
eds_only[, at_start := NA]
eds_only[, at_start_basis := NA_character_]

# (a) Year evidence
eds_only[role_tenure_type == "dated_range",
         `:=`(at_start = (role_start_year <= start & role_end_year >= start),
              at_start_basis = "year_evidence")]

# (b) Issue-position evidence: present at start iff tied to issue No. 1.
#     No year/cadence assumption involved.
eds_only[role_tenure_type == "issue_based",
         `:=`(at_start = (role_min_issue == 1),
              at_start_basis = "issue_evidence")]

# (c) No evidence at all -- policy call
eds_only[role_tenure_type == "undated",
         `:=`(at_start = (policy_undated == "assume_full_run"),
              at_start_basis = "no_evidence_assumed")]
if (policy_undated == "unknown") {
  eds_only[role_tenure_type == "undated", `:=`(at_start = NA, at_start_basis = "no_evidence_unknown")]
}

eds_only[, table(at_start_basis, at_start, useNA = "always")]
#  Under "assume_full_run": year_evidence rows are ~all TRUE by construction of the data available; 
# issue_evidence splits 45 TRUE / 58 FALSE; no_evidence_assumed is all TRUE.

# ------------------------------------------------------------------
# STEP 5 -- editors_at_start (journal level)
# ------------------------------------------------------------------
editors_at_start <- eds_only[at_start == TRUE, 
                             .(editors_at_start = uniqueN(Participant)), by = journal_id]

periodicals <- merge(periodicals, editors_at_start,
                     by.x = "id", by.y = "journal_id", all.x = TRUE)

periodicals[, table(editors_at_start, useNA = "always")]
# Compare to all editors
periodicals[, table(editors, editors_at_start, useNA = "always")]

# Sanity check: should never exceed the existing static count
periodicals[editors_at_start > editors,
            .(id, title, editors, editors_at_start)]  # should be empty

# Create categorical version of editors at start 
periodicals[,editors_at_start_cat := cut(editors_at_start,c(0,2,4,periodicals[,max(editors_at_start,na.rm=TRUE)]),right=TRUE)]
periodicals[is.na(editors_at_start_cat), editors_at_start_cat := 'Unknown']
periodicals[,editors_at_start_cat := factor(editors_at_start_cat,labels=c('1-2 editors','3-4 editors',
                                                                          '5+ editors','Unknown'))]
# Compare again to all editors
periodicals[,table(editors_cat, editors_at_start_cat, useNA = 'always')]

# ------------------------------------------------------------------
# STEP 6 -- editors_time_varying (journal-year level)
#           Merges onto the survSplit panel(s) built later
# ------------------------------------------------------------------
eds_only[, resolved_start := NA_integer_]
eds_only[, resolved_end   := NA_integer_]

eds_only[role_tenure_type == "dated_range",
         `:=`(resolved_start = role_start_year, resolved_end = role_end_year)]

# issue_based & at_start == TRUE: confirmed present at founding; we still
# don't know when they LEFT, so absent other evidence, assume they stayed
# through the journal's end 
eds_only[role_tenure_type == "issue_based" & at_start == TRUE,
         `:=`(resolved_start = start, resolved_end = end)]

# issue_based & at_start == FALSE: confirmed NOT present at founding, but
# we don't know which later year they joined -- resolved_start stays NA,
# which excludes them from the time-varying spell table entirely

if (policy_undated == "assume_full_run") {
  eds_only[role_tenure_type == "undated",
           `:=`(resolved_start = start, resolved_end = end)]
}

build_editor_spells <- function(eds_only) {
  eds_only[!is.na(resolved_start) & !is.na(resolved_end),
           .(spell_start = min(resolved_start), spell_end = max(resolved_end)),
           by = .(id = journal_id, Participant)]
}

add_editors_time_varying <- function(panel, year_col, eds_spells) {
  panel <- copy(panel)
  panel[, y1 := get(year_col)]
  panel[, y2 := get(year_col)]
  setkey(panel, id, y1, y2)
  
  spells <- copy(eds_spells)
  setkey(spells, id, spell_start, spell_end)
  
  ov <- foverlaps(panel, spells,
                  by.x = c("id", "y1", "y2"),
                  by.y = c("id", "spell_start", "spell_end"),
                  type = "any", nomatch = NA)
  
  tv <- ov[, .(editors_time_varying = uniqueN(Participant[!is.na(Participant)])),
           by = .(id, year = get(year_col))]
  setnames(tv, "year", year_col)
  
  merge(panel[, !c("y1", "y2")], tv, by = c("id", year_col), all.x = TRUE)
}

eds_spells <- build_editor_spells(eds_only)

###############################################################################

# AFFILIATION NETWORK (BIPARTITE): JOURNAL-EDITOR ----

# Check participants in multiple journals
cat("Participants in multiple journals:", 
    participants[!is.na(Participant), sum(duplicated(Participant))], "\n")

# If we wanted to include non editors
participants[editor == 0] # only 19 cases
#participants[editor == 0,Participant := NA] 

# Create affiliation matrix (more efficient approach)
mtx <- with(participants,
            table(factor(Participant, levels = unique(Participant)),
                  factor(journal_id, levels = unique(journal_id))))
mtx <- (mtx > 0) * 1  # Convert to binary

# Verify counts match
stopifnot(participants[!is.na(Participant), .N] == sum(mtx))

# Create bipartite network
bip_graph <- graph_from_biadjacency_matrix(mtx,directed = FALSE)
# Define types
V(bip_graph)$type <- ifelse(V(bip_graph)$type == TRUE,'Journal','Participant')

# Visualize bipartite network

# Check the data matches (for coloring)
V(bip_graph)$name
all(V(bip_graph)$name == c(participants[!is.na(Participant) & !duplicated(Participant)]$Participant,periodicals$id))

# Add location, gender, ethnicity, launch year, and years of activity
# This a variable capturing the main location (remember there is overlap)
periodicals[,main_city := str_split(city, "\\|", simplify = TRUE)[,1]]
periodicals[,geogr := ifelse(main_city == 'Leningrad','Leningrad',
                             ifelse(main_city == 'Moscow','Moscow','Elsewhere'))]
periodicals[,table(geogr)]
V(bip_graph)$locs <- c(rep(NA,nrow(journal_participants)),periodicals$geogr)
V(bip_graph)$gender <- c(participants[!is.na(Participant) & !duplicated(Participant)]$gender,
                         rep(NA,nrow(periodicals)))
V(bip_graph)$ethn <- c(as.character(participants[!is.na(Participant) & !duplicated(Participant)]$ethnicity2),
                       rep(NA,nrow(periodicals)))
V(bip_graph)$start <- c(rep(NA,nrow(journal_participants)),
                        gsub("^\\d{2}", "", as.character(periodicals$start)))
V(bip_graph)$coverage <- c(rep(NA,nrow(journal_participants)),
                           paste(gsub("^\\d{2}", "", as.character(periodicals$start)),
                                 ifelse(is.na(periodicals$end),'',gsub("^\\d{2}", "", as.character(periodicals$end))),
                                 sep='-')) # only last two digits
# Add subject addressed
V(bip_graph)$pols <- c(rep(NA,nrow(journal_participants)), 
                       ifelse(periodicals$politics == 'Rights/Politics','Yes','No'))
V(bip_graph)$mino <- c(rep(NA,nrow(journal_participants)), 
                       ifelse(periodicals$minorities == 'Minorities','Yes','No'))
V(bip_graph)$reli <- c(rep(NA,nrow(journal_participants)), 
                       ifelse(periodicals$religion == 'Religion/Philosophy','Yes','No'))
V(bip_graph)$music <- c(rep(NA,nrow(journal_participants)), 
                        ifelse(periodicals$music == 'Music','Yes','No'))

tiff(filename="figures/Fig3.tiff",
     width=24, height=18,units="cm", 
     compression="lzw",bg="white",res=1000)

# Three plots in three colums
par(family = "serif", mfrow=c(1,2))

set.seed(0708) # set layout pattern
lyout1 <- layout_with_fr(bip_graph)

# Colours for gender
cls1 <- c('dodgerblue','brown3')
# Colours for ethnic background
cls2 <- c('firebrick2','deepskyblue','gold2','darkorchid','limegreen','#B15928')

# By geneder
plot(bip_graph,
     vertex.label = NA,
     vertex.size = ifelse(V(bip_graph)$type == 'Journal',3,4), 
     vertex.shape = ifelse(V(bip_graph)$type == 'Journal','square','circle'),
     vertex.color = ifelse(V(bip_graph)$type == 'Journal','cornsilk2',
                           ifelse(V(bip_graph)$gender == 'm',cls1[1],cls1[2])),
     vertex.frame.color='grey25',edge.color='grey25',
     edge.width = 1.5,
     layout = lyout1,
     main = "Gender")
# Add legend
legend("bottom", legend = c('Journal','Man','Woman','Unknown gender'),
       bty='n',col='grey25',
       pch=c(22,rep(21,3)), pt.bg=c('cornsilk2',cls1,'white'),ncol=2)

# By ethnic/national background
plot(bip_graph,
     vertex.label = NA,
     vertex.size = ifelse(V(bip_graph)$type == 'Journal',3,4), 
     vertex.shape = ifelse(V(bip_graph)$type == 'Journal','square','circle'),
     vertex.color = ifelse(V(bip_graph)$type == 'Journal','cornsilk2',
                           ifelse(V(bip_graph)$ethn == 'Russian',cls2[1],
                                  ifelse(V(bip_graph)$ethn == 'Jewish',cls2[2],
                                         ifelse(V(bip_graph)$ethn == 'Ukrainian/Belarussian',cls2[3],
                                                ifelse(V(bip_graph)$ethn == 'Polish',cls2[4],
                                                       ifelse(V(bip_graph)$ethn == 'Baltic',cls2[5],cls2[6])))))),
     vertex.frame.color='grey25',edge.color='grey25',
     edge.width = 1.5,
     layout = lyout1,
     main = "Ethnic/national background")
# Add legend
legend("bottom", legend = c('Journal','Russian','Jewish','Ukrainian/Belarussian',
                            'Polish','Baltic','Others','Unknown ethnicity'),       
       bty='n',col='grey25',
       pch=c(22,rep(21,7)), pt.bg=c('cornsilk2',cls2,'white'),ncol=2)

dev.off()

################################################################################

# BRIDGING DIFFERENCES? ----

# How many editors connect journals by gender and ethnicity?
deg_desc <- data.table(name = V(bip_graph)$name,
                       type = V(bip_graph)$type,
                       gender = V(bip_graph)$gender,
                       ethnicity = V(bip_graph)$ethn,
                       degree = degree(bip_graph))
deg_desc <- deg_desc[type == 'Participant'] # Leave only participants
# Exclude non-editors
eds <- participants[str_detect(Role,regex("intitiator|initiator|editor",ignore_case = TRUE))][!duplicated(Participant)]$Participant
deg_desc <- deg_desc[name %in% eds]

# Gender
deg_desc[,table(gender,degree)]
deg_desc[,table(gender,degree >= 2,useNA='always')] # 17 women connects journals

# Ethnicity
deg_desc[,table(ethnicity,degree,useNA = 'always')]
deg_desc[,table(ethnicity,degree >= 2,useNA = 'always')]

# Try chi-square test to see if these values are too far from what expected (based the corresponding prevalence in the population)
# Observed sample counts
(observed <- deg_desc[,table(gender,degree >= 2)][,'TRUE'])
# Population proportions
(population_props <- deg_desc[,table(gender)] / sum(deg_desc[,table(gender)]))
# Expected counts under h_0
(expected <- population_props * sum(observed))
# Chi-square test
chisq.test(x = observed, p = population_props) # we cannot say women are overrepresented

# Try chi-square test...
# Observed sample counts
(observed <- deg_desc[,table(ethnicity,degree >= 2)][,'TRUE'])
# Population proportions
(population_props <- deg_desc[,table(ethnicity)] / sum(deg_desc[,table(ethnicity)]))
# Expected counts under h_0
(expected <- population_props * sum(observed))
# Chi-square test
chisq.test(x = observed, p = population_props) # within what expected

################################################################################

# FOCUS ON LENINGRAD'S AND MOSCOW'S SCENCES ----

tiff(filename="figures/Fig_leningrad_moscow.tiff",
     width=24, height=18, units="cm",
     compression="lzw", bg="white", res=1000)

# Layout with three columns
par(mfrow=c(1,2))

allIDs <- V(bip_graph)$name

# Leningrad 
leningrad_jour <- periodicals[str_detect(city,'Leningrad')]$id
leningrad_part <- participants[str_detect(city,'Leningrad')]$Participant # participants in Leningrad
leningrad <- c(leningrad_jour,leningrad_part)

nodes_to_remove <- allIDs[!(allIDs %in% leningrad)] # to remove
bip_graph_leningrad <- delete_vertices(bip_graph, nodes_to_remove)

set.seed(123) # set layout pattern
lyout2 <- layout_with_fr(bip_graph_leningrad)

plot(bip_graph_leningrad,
     vertex.label = NA,
     vertex.size = 4, 
     vertex.shape = ifelse(V(bip_graph_leningrad)$type == 'Journal','square','circle'),
     vertex.color = ifelse(V(bip_graph_leningrad)$type == 'Journal','cornsilk2',
                           ifelse(V(bip_graph_leningrad)$ethn == 'Russian',cls2[1],
                                  ifelse(V(bip_graph_leningrad)$ethn == 'Jewish',cls2[2],
                                         ifelse(V(bip_graph_leningrad)$ethn == 'Ukrainian/Belarussian',cls2[3],
                                                ifelse(V(bip_graph_leningrad)$ethn == 'Polish',cls2[4],
                                                       ifelse(V(bip_graph_leningrad)$ethn == 'Baltic',cls2[5],cls2[6])))))),  
     vertex.frame.color='grey25',edge.color='grey25',
     edge.width = 1.5,
     layout = lyout2,
     main = "Leningrad")
# Add legend
legend("bottom", legend = c('Journal','Russian','Jewish','Ukrainian/Belarussian',
                            'Polish','Baltic','Others'),
       bty='n',col='grey25',
       pch=c(22,rep(21,6)), pt.bg=c('cornsilk2',cls2),ncol=2)

# Moscow 
moscow_jour <- periodicals[str_detect(city,'Moscow')]$id
moscow_part <- participants[str_detect(city,'Moscow')]$Participant # participants in Moscow
moscow <- c(moscow_jour,moscow_part)

nodes_to_remove <- allIDs[!(allIDs %in% moscow)] # to remove
bip_graph_moscow <- delete_vertices(bip_graph, nodes_to_remove)

set.seed(123) # set layout pattern
lyout3 <- layout_with_fr(bip_graph_moscow)

# Visualize participant network
plot(bip_graph_moscow,
     vertex.label = NA, 
     vertex.size = 4, 
     vertex.shape = ifelse(V(bip_graph_moscow)$type == 'Journal','square','circle'),
     vertex.color = ifelse(V(bip_graph_moscow)$type == 'Journal','cornsilk2',
                           ifelse(V(bip_graph_moscow)$ethn == 'Russian',cls2[1],
                                  ifelse(V(bip_graph_moscow)$ethn == 'Jewish',cls2[2],
                                         ifelse(V(bip_graph_moscow)$ethn == 'Ukrainian/Belarussian',cls2[3],
                                                ifelse(V(bip_graph_moscow)$ethn == 'Polish',cls2[4],
                                                       ifelse(V(bip_graph_moscow)$ethn == 'Baltic',cls2[5],cls2[6])))))),     
     vertex.frame.color='grey25',edge.color='grey25',
     edge.width = 1.5,
     layout = lyout3,
     main = "Moscow")
# Add legend
legend("bottom", legend = c('Journal','Russian','Jewish','Ukrainian/Belarussian',
                            'Polish','Baltic','Others','Unknown ethnicity'),
       bty='n',col='grey25',
       pch=c(22,rep(21,7)), pt.bg=c('cornsilk2',cls2,'white'),ncol=2)

dev.off()

################################################################################

# JOURNAL-TO-JOURNAL NETWORK PROJECTION ----

mtx2 <- crossprod(mtx)  
#mtx2 <- tcrossprod(mtx)  # editor-editor network instead
mtx2[upper.tri(mtx2, diag = TRUE)] <- NA  # Remove upper triangle

# Analyze ties
cat("Total shared participants connections:", sum(mtx2, na.rm = TRUE), "\n")
cat("Connections with >1 shared participants:", sum(mtx2 > 1, na.rm = TRUE), "\n")
cat("Unique journal connections:", sum(mtx2 != 0, na.rm = TRUE), "\n")

# Create and simplify journal network
mtx2 <- crossprod(mtx)  
journal_graph <- graph_from_adjacency_matrix(mtx2, mode = "undirected", 
                                             weighted = TRUE, diag = FALSE) 
journal_graph

# Add location data and dates
all(V(journal_graph)$name == periodicals$id) # check it matches
V(journal_graph)$locs <- periodicals$geogr
V(journal_graph)$start <- gsub("^\\d{2}", "", as.character(periodicals$start))
V(journal_graph)$coverage <- paste(gsub("^\\d{2}", "", as.character(periodicals$start)),
                                   ifelse(is.na(periodicals$end),'',gsub("^\\d{2}", "", as.character(periodicals$end))),
                                   sep='-')
V(journal_graph)$size <- diag(mtx2) # size (number of participants)
V(journal_graph)$pols <- ifelse(periodicals$politics == 'Rights/Politics','Yes','No') 
V(journal_graph)$mino <- ifelse(periodicals$minorities == 'Minorities','Yes','No') 
V(journal_graph)$reli <- ifelse(periodicals$religion == 'Religion/Philosophy','Yes','No') 
V(journal_graph)$music <- ifelse(periodicals$music == 'Music','Yes','No') 
journal_graph

# Only Leningrad's and Moscow's journal-to-journals projections 
network1 <- delete_vertices(journal_graph, periodicals[!str_detect(city,'Leningrad')]$id)
network2 <- delete_vertices(journal_graph, periodicals[!str_detect(city,'Moscow')]$id)

####################

# Some SNA analyses of these projections ----

# Functions to calculate connectedness and compactness (see Borgatti et al., 2022, pp. 201-204)
calculate_connectedness <- function(g) {
  # Create adjacency matrix where 1 = reachable, 0 = not reachable
  reachability_matrix <- 1*!is.infinite(distances(g))
  # Convert to undirected network (assuming undirected ties)
  reachability_graph <- graph_from_adjacency_matrix(reachability_matrix, 
                                                    mode = 'undirected', 
                                                    diag = FALSE)
  # Connectedness is the density of this reachability graph
  edge_density(reachability_graph)
}

calculate_compactness <- function(g) {
  dist_matrix <- distances(g)
  # Take reciprocal of distances (1/distance)
  reciprocal_dist <- 1/dist_matrix
  # Remove diagonal (self-distances)
  diag(reciprocal_dist) <- NA
  # Calculate numerator (sum of reciprocal distances)
  num <- sum(reciprocal_dist, na.rm = TRUE)
  # Calculate denominator (possible dyads)
  den <- vcount(g) * (vcount(g) - 1)
  # Return compactness
  num/den
}

# Table of results
compare_cohesiveness <- function(g1, g2) {
  metrics <- data.frame(
    Metric = c("Journals","Journal-to-journal Ties",
               "Density","Largest Component", "Component Ratio","Avg Path Distance",
               "Connectedness", "Fragmentation","Compactness","Breadth",
               "Avg Clustering"),
    Leningrad = c(
      vcount(g1),
      ecount(g1),
      edge_density(g1),
      max(components(g1)$csize),
      (components(g1)$no - 1) / (vcount(g1) - 1), 
      mean_distance(g1),
      calculate_connectedness(g1),
      1 - calculate_connectedness(g1),
      calculate_compactness(g1),
      1 - calculate_compactness(g1),
      transitivity(g1, type = "average")
    ),
    Moscow = c(
      vcount(g2),
      ecount(g2),
      edge_density(g2),
      max(components(g2)$csize),
      (components(g2)$no - 1) / (vcount(g2) - 1),
      mean_distance(g2),
      calculate_connectedness(g2),
      1 - calculate_connectedness(g2), 
      calculate_compactness(g2),
      1 - calculate_compactness(g2),
      transitivity(g2, type = "average")
    )
  )
  metrics$Difference <- metrics$Moscow - metrics$Leningrad
  return(metrics)
}
results <- compare_cohesiveness(network1, network2)
# round to 2 decimal values
results[,2:4] <- round(results[,2:4],3)
print(results) # print table

# Permutation test for clustering coefficients
n_permutations <- 1000
set.seed(0708)
diff_clustering <- replicate(n_permutations, {
  g1_sample <- sample_degseq(degree(network1))
  g2_sample <- sample_degseq(degree(network2))
  transitivity(g1_sample, "average") - transitivity(g2_sample, "average")
})
(actual_diff <- transitivity(network1, "average") - transitivity(network2, "average"))
(p_value <- mean(abs(diff_clustering) >= abs(actual_diff)))

# See amount of ties across locations
V(journal_graph)$geogr <- periodicals$geogr
is.na(V(journal_graph)$geogr)
V(journal_graph)$geogr[is.na(V(journal_graph)$geogr)] <- 'Unknown'
mixingm(journal_graph,"geogr",full=TRUE) # ties by location

####################

# Do these ties capture mobility or overlap at the same time? ----

# Let's get the edgelist with all ties, and enrich it with start/end years
edgelist <- as.data.table(as_edgelist(journal_graph))
weights <- E(journal_graph)$weight
# Repeat each row according to its weight 
journal_pairs <- edgelist[rep(1:nrow(edgelist), times = weights), ] # 198 ties

# Start and end years
periodicals[,.(id,start,end)]
journal_pairs <- left_join(journal_pairs, periodicals[,.(id,start,end)], by = c('V1' = 'id'))
journal_pairs <- left_join(journal_pairs, periodicals[,.(id,start,end)], by = c('V2' = 'id'))

# If end missing, use start date
journal_pairs[is.na(end.x), end.x := start.x]
journal_pairs[is.na(end.y), end.y := start.y]

# Calculate overlap
journal_pairs$overlap_start <- pmax(journal_pairs$start.x, journal_pairs$start.y)
journal_pairs$overlap_end <- pmin(journal_pairs$end.x, journal_pairs$end.y)

# Calculate overlap duration (0 if no overlap)
journal_pairs$overlap_duration <- pmax(0, journal_pairs$overlap_end - journal_pairs$overlap_start)

# See overlaps
journal_pairs[,table(overlap_duration, useNA = 'always')] # In 143 cases (+25), no overlap
journal_pairs[,prop.table(table(overlap_duration, useNA = 'always'))] # Around 85%

################################################################################

# ADD INFORMATION ON TEAM COMPOSITION (GENDER, MINORITIES, PARTICIPANT WITH PRIOR EXPERIENCE) ----

# Let's find whether journals have women or ethnic minorities
gend_ethn <- participants %>%
  #filter(str_detect(Role,regex("intitiator|initiator|editor", ignore_case = TRUE))) %>% # consider only editors??
  group_by(journal_id) %>%  # Group by journal
  summarize(
    female_count = sum(gender == 'f', na.rm = TRUE),  # Count females
    jewish_count = sum(ethnicity == 'Jewish', na.rm = TRUE), # Count Jews
    nonrussian_count = sum(!(ethnicity %in% c('Russian','Jewish')), na.rm = TRUE), # Count non-Russians
  ) %>%
  as.data.table(.)

# Merge data
periodicals <- merge(periodicals,gend_ethn,by.x='id',by.y='journal_id',all.x = TRUE)

# We consider the presence or not of women, Jews and other minorities (non-Russians
periodicals[,women := ifelse(female_count > 0,1,0)]
periodicals[,women := factor(women, levels = c(0,1), labels = c('Else','Women'))]
periodicals[,table(women,useNA = 'always')]

periodicals[,jews := ifelse(jewish_count > 0,1,0)]
periodicals[,jews := factor(jews, levels = c(0,1), labels = c('Else','Jews'))]
periodicals[,table(jews,useNA = 'always')]

periodicals[,nonrussians := ifelse(nonrussian_count > 0,1,0)]
periodicals[,nonrussians := factor(nonrussians, levels = c(0,1), labels = c('Else','Non-russians'))]
periodicals[,table(nonrussians,useNA = 'always')]

##################

# Let's find out participants with ties to more than one journal
parts_multi_ties <- data.table(Participant = V(bip_graph)$name, degree = degree(bip_graph))
parts_multi_ties <- parts_multi_ties %>% 
  filter(!str_detect(Participant,'journ_')) %>% # remove journals
  filter(degree > 1) # those connected to more than one journal
parts_multi_ties # 110 of such individuals

# When did individuals appear for the first time (based on participations in samizdats)
part_start_year <- participants %>%
  filter(!is.na(Participant)) %>% # exclude NAs
  #filter(str_detect(Role,regex("intitiator|initiator|editor", ignore_case = TRUE))) %>%
  group_by(Participant) %>%
  summarise(part_start_year = min(start))
part_start_year
participants <- left_join(participants,part_start_year,by='Participant')

prev_act <- participants %>%
  filter(start > part_start_year) %>% # Journals with experienced participants
  distinct(journal_id) # extract IDs
prev_act

# Add this information
periodicals[,prev_samizdat := ifelse(id %in% prev_act$journal_id,1,0)]
periodicals[,prev_samizdat := factor(prev_samizdat, levels = c(0,1), 
                                     labels = c('No prior samizdat','Prior samizdat'))]
periodicals[,table(prev_samizdat)]

################################################################################

# PERIODICAL-YEAR FORMAT (1956-1990) ----

# Let's turn the data into periodical-year format, covering from 1956 to 1990
periodicals[,table(is.na(end))] # Remember we miss the end dates of 43 journals
periodicals[is.na(end),table(start)] # most of them appear in late years

# Truncate observation in 1986...
# Classify journals based on whether they closed between 1956-86, after this
periodicals[,closingdate_86 := ifelse(end <= 1986,'1956-1986','after 1986')]
periodicals[,table(closingdate_86, useNA='always')] # checked (52 cases of right truncation)
periodicals[,last_86 := ifelse(closingdate_86 == '1956-1986', end, 1986)] 
periodicals[,table(last_86,closingdate_86)] # checked
# Mark non-censored as having a closing date (the event of interest)
periodicals[,closing := ifelse(closingdate_86 != 'after 1986',1,0)]
periodicals[,table(closing,closingdate_86)] # 209 closings and 52 truncations

# Truncate observation in 1990...
# Classify journals based on whether they closed between 1956-90, after this
periodicals[,closingdate_90 := ifelse(end <= 1990,'1956-1990','after 1990')]
periodicals[,table(closingdate_90, useNA='always')] # checked (14 cases of right truncation)
periodicals[,last_90 := ifelse(closingdate_90 == '1956-1990', end, 1990)] 
periodicals[,table(last_90,closingdate_90)] # checked
# Mark non-censored as having a closing date (the event of interest)
periodicals[,closing := ifelse(closingdate_90 != 'after 1990',1,0)]
periodicals[,table(closing,closingdate_90)] # 247 closings and 14 truncations

# Let's check again the number of years active after adding these changes
periodicals[,mean(yearsactive,na.rm=TRUE)] # 3.18 years on average
periodicals[,median(yearsactive,na.rm=TRUE)] # 1 year is the median
periodicals[,table(yearsactive)] # Most journals were active barely a 0 to 5 year

# How many journals live for say 5 years or more?
periodicals[yearsactive >= 5,length(id)] # 56
periodicals[,mean(yearsactive >= 5,na.rm=TRUE)] # 21.5% of the journals

##############

# Expand the data
# Since many periodicals were closed the year of the creation, lets use the start year minus 1
periodicals[, onset := start - 1]

# Whole data (from 1955 to 2013, known end dates only; all are events)
periodicals[, closing := 1L]
periodical_year_whole <- as.data.table(
  survSplit(data = periodicals[!is.na(end)],
            cut = 1955:periodicals[, max(end, na.rm = TRUE)],
            start = 'onset', end = 'end', event = 'closing'))

# With truncation in 1986 (known end dates only)
periodicals[, closing_1986 := ifelse(closingdate_86 == '1956-1986',1L,0L)]
periodical_year_1986 <- as.data.table(
  survSplit(data = periodicals[!is.na(end)], 
            cut = 1955:1986,
            start = 'onset', end = 'last_86', event = 'closing_1986'))
periodical_year_1986[, onset_eha := onset - start]
periodical_year_1986[, last_eha  := last_86  - start]
periodical_year_1986[, closing := closing_1986]

# With truncation in 1990 (known end dates only)
periodicals[, closing_1990 := ifelse(closingdate_90 == '1956-1990',1L,0L)]
periodical_year_1990 <- as.data.table(
  survSplit(data = periodicals[!is.na(end)], 
            cut = 1955:1990,
            start = 'onset', end = 'last_90', event = 'closing_1990'))
periodical_year_1990[, onset_eha := onset - start]
periodical_year_1990[, last_eha  := last_90  - start]
periodical_year_1990[, closing := closing_1990]

##############

# Add time-varying information on number of editors
periodical_year_1986 <- add_editors_time_varying(periodical_year_1986, "last_86", eds_spells)
periodical_year_1990 <- add_editors_time_varying(periodical_year_1990, "last_90", eds_spells)

periodical_year_1986[, table(editors_time_varying, useNA = "always")]
# Send zero editors to NAs
periodical_year_1986[editors_time_varying == 0, editors_time_varying := NA] 
periodical_year_1990[editors_time_varying == 0, editors_time_varying := NA] 

# Manual correction: in 1971, S. Kovalev was not active at the Chronicle
periodical_year_1986[id == 'journ_121' & last_86 == 1971, editors_time_varying := editors_time_varying - 1]
periodical_year_1990[id == 'journ_121' & last_90 == 1971, editors_time_varying := editors_time_varying - 1]

# Sanity check: for a journal where every editor is fully resolved, the max of
# editors_time_varying across its active years should equal the static
# `editors` count; mismatches below are exactly the journals affected by
# the "issue-based, not at start, timing unknown" exclusion -- expected,
# not a bug, but worth knowing the scope of
check <- periodical_year_1986[, .(max_tv = max(editors_time_varying, na.rm = TRUE)), by = id]
check <- merge(check, periodicals[, .(id, editors)], by = "id")
check[max_tv != editors]

# And create categorical version of the time-varying dimension

# Create categorical version of editors at start 
periodical_year_1986[,editors_time_varying_cat := cut(editors_time_varying,c(0,2,4,periodical_year_1986[,max(editors_time_varying,na.rm=TRUE)]),right=TRUE)]
periodical_year_1986[is.na(editors_time_varying_cat), editors_time_varying_cat := 'Unknown']
periodical_year_1986[,editors_time_varying_cat := factor(editors_time_varying_cat,labels=c('1-2 editors','3-4 editors',
                                                                          '5+ editors','Unknown'))]
# Compare again to all editors
periodical_year_1986[,table(editors_cat, editors_time_varying_cat, useNA = 'always')]
periodical_year_1986[,table(editors_at_start_cat, editors_time_varying_cat, useNA = 'always')]

# The same for the time window 1956-1990
periodical_year_1990[,editors_time_varying_cat := cut(editors_time_varying,c(0,2,4,periodical_year_1990[,max(editors_time_varying,na.rm=TRUE)]),right=TRUE)]
periodical_year_1990[is.na(editors_time_varying_cat), editors_time_varying_cat := 'Unknown']
periodical_year_1990[,editors_time_varying_cat := factor(editors_time_varying_cat,labels=c('1-2 editors','3-4 editors',
                                                                                           '5+ editors','Unknown'))]
# Compare again to all editors
periodical_year_1990[,table(editors_cat, editors_time_varying_cat, useNA = 'always')]
periodical_year_1990[,table(editors_at_start_cat, editors_time_varying_cat, useNA = 'always')]

# Visualize the evolution for journals with time-varying editors (vs total)
journ_dated <- eds_only[role_tenure_type == 'dated_range', unique(journal_id)]
ref_lines <- periodical_year_1990[id %in% journ_dated][!duplicated(id)]

tiff(filename = "figures/Fig_editors_time_varying.tiff",
     width = 18, height = 12, units = "cm",
     compression = "lzw", bg = "white", res = 1000)
ggplot(data = periodical_year_1990[id %in% journ_dated],
       aes(x = last_90, y = editors_time_varying, color = title_cyrillic)) +
  geom_hline(data = ref_lines,
             aes(yintercept = editors, color = title_cyrillic),
             linetype = 'dashed') +
  geom_line(alpha = 0.5) + geom_point() +
  facet_wrap(~title_cyrillic) +
  labs(x = 'Year', y = 'Number of editors', color = 'Journal') +
  theme_paper + theme(legend.position = 'none')
dev.off()

################################################################################

# KAPLAN-MEIER CURVERS ---- 

# Fit the survival model
fit1 <- survfit(Surv(onset_eha,last_eha,closing)~1,data=periodical_year_1986,
                conf.type='log',conf.int=.95,type="kaplan-meier",error='greenwood')
(hazarddata <- as.data.table(tidy(fit1)))

# (events / at-risk) with 95% Wilson confidence intervals
haz_year <- periodical_year_1986[, .(
  at_risk = .N,
  events  = sum(closing)
), by = last_eha][order(last_eha)]
haz_year[, hazard := events / at_risk]
haz_year[, ci_lo := (hazard + qnorm(0.975)^2 / (2 * at_risk) -
                       qnorm(0.975) * sqrt(hazard * (1 - hazard) / at_risk +
                                             qnorm(0.975)^2 / (4 * at_risk^2))) /
           (1 + qnorm(0.975)^2 / at_risk)]
haz_year[ci_lo < 0, ci_lo := 0]
haz_year[, ci_hi := (hazard + qnorm(0.975)^2 / (2 * at_risk) +
                       qnorm(0.975) * sqrt(hazard * (1 - hazard) / at_risk +
                                             qnorm(0.975)^2 / (4 * at_risk^2))) /
           (1 + qnorm(0.975)^2 / at_risk)]
haz_year

# Visualization
# Start year
p1 <- ggplot(data=periodicals %>% group_by(start) %>% summarise(n = n()),
             aes(x=start,y=n)) +
  geom_line(alpha=.5) + geom_point() +
  xlim(periodicals[,range(end,na.rm=TRUE)]) +
  labs(x=NULL,y='Periodicals launched') 
# Cessation year
plotdata <- data.table(end =  periodicals[,min(end,na.rm = TRUE)]: periodicals[,max(end,na.rm = TRUE)])
plotdata2 <- periodicals %>% group_by(end) %>% summarise(n = n())
plotdata <- data.table(merge(plotdata,plotdata2,by='end',all.x=TRUE))
plotdata[is.na(n),n := 0] # fill dates with no journal ending
p2 <- ggplot(data=plotdata,
             aes(x=end,y=n)) +
  geom_line(alpha=.5) + geom_point(aes(size = ifelse(n == 0,NA,1.5))) +
  ylim(c(0,30)) +
  labs(x=NULL,y='Periodicals ceasing activity') +
  scale_size_identity(guide = "none") # Critical for removing size legend
# Active periodicals
p3 <- ggplot(data=periodical_year_whole,
             aes(x=end, fill=factor(closing,levels=0:1,labels=c('Not closing','Closing')))) +
  geom_histogram(binwidth = 1,color='black') +
  scale_fill_manual(values = brewer.pal(3,"Greys")[c(1,3)]) +
  labs(x='Calendar time',y='Active periodicals',fill=NULL) +
  theme(legend.position = c(0.8,0.8))
# Risk set evolution
p4 <- ggplot(data=hazarddata,aes(time,n.risk)) +
  geom_col(color='grey20',fill='grey75') +
  labs(x=NULL,y='Periodicals (risk set)') 
# Hazards
p5 <- ggplot(data=haz_year, aes(x=last_eha, y=hazard)) +
  geom_ribbon(aes(ymin=ci_lo, ymax=ci_hi), color='grey30', linetype='dashed', alpha=1/4) +
  geom_line(color='grey30') +
  geom_point(aes(size=at_risk)) +
  scale_size_continuous(range=c(1,5), guide="none") +
  geom_text(aes(label=at_risk), vjust=-2, size=3, color="grey10", family="serif") +
  scale_y_continuous(labels=percent_format(scale=100), limits=c(0,1)) +
  labs(x=NULL, y='(Wilson CI) hazard probability')
# Survivals
p6 <- ggplot(data=hazarddata,aes(time,estimate)) +
  geom_ribbon(aes(ymin=conf.low,ymax=conf.high),color='grey30',linetype='dashed',alpha=1/4) +
  geom_line(color = 'grey30') + 
  geom_point(aes(size = n.risk)) + 
  scale_size_continuous(range = c(1, 5), guide = "none") +
  geom_text(aes(label = n.risk), vjust=-3, size=3, color = "grey20", family = "serif") +
  scale_y_continuous(labels = percent_format(scale = 100),limits = c(0,1)) +
  labs(x='Journal age (in years)',y='Survival probability') 

left <- ggarrange(p1,p2,p3,labels=LETTERS[1:3],nrow=3,ncol=1)
right <- ggarrange(p4,p5,p6,labels=LETTERS[4:6],nrow=3,ncol=1)

tiff(filename = "figures/Fig4.tiff", width=24, height=26, units = "cm", 
     compression = "lzw", bg = "white", res = 1000)
ggarrange(left,right,ncol=2)
dev.off()

################################################################################

# SURVIVAL CURVES BY GEOGRAPHY, COHORT, SUBJECT, PARTICIPANTS ----

# Function to fit survival model and prepare data
fit_survival_model <- function(group_var, data) {
  fit <- survfit(Surv(onset_eha, last_eha, closing) ~ get(group_var),
                 data = data,
                 conf.type = 'log', conf.int = .95, 
                 type = "kaplan-meier", error = 'greenwood')
  # Extract output
  hazarddata <- as.data.table(tidy(fit))
  hazarddata$strata <- str_split(hazarddata$strata, '=', simplify = TRUE)[, 2] # clear labels
  return(hazarddata)
}

# Function to generate plot
generate_plot <- function(hazarddata, group_levels, color_palette, xlabel = "", ylabel = "", draw_se = FALSE) {
  # Convert 'strata' to a factor with specified levels
  hazarddata[, strata := factor(strata, levels = group_levels)]
  
  # Create the base ggplot object
  plot <- ggplot(data = hazarddata, aes(time, estimate, color = strata, linetype = strata)) +
    geom_line() +
    scale_y_continuous(labels = percent_format(scale = 100),limits = c(0,1)) +
    scale_linetype_manual(values = c(rep('solid',3),'dashed')) +
    geom_point(aes(size=n.risk)) +
    scale_size_continuous(range=c(1,5), guide="none") +
    scale_color_manual(values = rev(RColorBrewer::brewer.pal(length(group_levels) + 1, color_palette)[-1])) +
    labs(x = xlabel, y = ylabel, color = '', linetype = '') +
    theme(legend.position = c(0.65, 0.8))
  # Conditionally add the geom_ribbon layer
  if (draw_se) {
    plot <- plot + geom_ribbon(aes(ymin = conf.low, ymax = conf.high, fill = strata), linetype = 'dashed', alpha = 1/4)
  }
  return(plot)
}

# Survival analysis parameters
# Variables of interest
group_vars <- c("cohort",
                "leningrad","moscow","multicity",
                "politics","minorities","religion","music",
                "editors_cat", "women","jews","nonrussians", "prev_samizdat")

group_levels_list <- list(
  rev(levels(periodical_year_1986$cohort)),
  rev(levels(periodical_year_1986$leningrad)), rev(levels(periodical_year_1986$moscow)),
  rev(levels(periodical_year_1986$multicity)),
  rev(levels(periodical_year_1986$politics)), rev(levels(periodical_year_1986$minorities)),
  rev(levels(periodical_year_1986$religion)), rev(levels(periodical_year_1986$music)),
  rev(levels(periodical_year_1986$editors_cat))[c(2:4,1)],
  rev(levels(periodical_year_1986$women)), rev(levels(periodical_year_1986$jews)),
  rev(levels(periodical_year_1986$nonrussians)), rev(levels(periodical_year_1986$prev_samizdat))
)
color_palettes <- rep('Blues',13)

# Loop through group variables to fit models and generate plots
plots <- list()
for (i in seq_along(group_vars)) {
  hazarddata <- fit_survival_model(group_vars[i],periodical_year_1986)
  plots[[i]] <- generate_plot(hazarddata, group_levels_list[[i]], color_palettes[i],
                              xlabel = ifelse(i %in% 9:13, 'Journal age (in years)', ''),
                              ylabel = ifelse(i %in% c(1,6,11), 'Survival probability', ''))
}

# Visualize
tiff(filename = "figures/Fig_kaplan_meier_curves.tiff", width = 30, height = 20, units = "cm", 
     compression = "lzw", bg = "white", res = 1000)
ggarrange(plotlist = plots, labels = LETTERS[1:length(plots)],nrow=3,ncol=5)
dev.off()

################################################################################

# Remove unnecessary objects
rm(list=setdiff(ls(), c("periodicals_details","periodicals",
                        "periodical_year_whole","periodical_year_1986","periodical_year_1990",
                        "cities","journal_participants","repression",
                        "participants","bip_graph","journal_graph")))

# Save image
save.image('data/data5_samizdat_periodicals.RData')

################################################################################