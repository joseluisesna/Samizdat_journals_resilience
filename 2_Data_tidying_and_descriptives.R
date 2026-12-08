################################################################################
## SAMIZDAT PROJECT
## (2) DATA TIDYING AND DESCRIPTIVES
## R script written by Jose Luis Estevez (University of Helsinki)
## Date: Nov 23rd 2026
##
## STRUCTURE
##   0. Setup and data loading
##   1. Build and correct the data: journals, issue list and end-year
##      corrections, locations, participants (names, roles, sex, ethnicity)
##   2. Descriptives and figures (years, places, subjects, repression, map)
##   3. Journal variables (lifespan, cohort, location, subjects, team size)
##   4. Participants' tenure (role years, issue dating, at start, spells)
##   5. Team composition and type of ending
##   6. Networks (journal-participant, journal-journal)
##   7. Event history data (journal-year format)
##   7b. Robustness: transformed journals merged into single entities
##   8. Survival curves (Kaplan-Meier, competing risks)
## All corrections to the data are made in Part 1, so every later part uses the
## corrected data.
################################################################################

################################################################################
# PART 0: SETUP AND DATA LOADING ----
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
# Script (1) saves tidy tables called 'periodicals' and 'participants'. They are
# renamed here because this script builds its own objects with those names.
periodicals_scraped  <- as.data.table(periodicals)
participants_scraped <- as.data.table(participants)
rm(periodicals, participants)
if (length(failed_urls) > 0) {
  warning(length(failed_urls), ' pages failed to download in script (1) ',
          '(see data/failed_urls.txt). Re-run script (1) to retry them before continuing.')
}
cities <- as.data.table(read_excel("data/data2_cities.xlsx"))
journal_participants <- as.data.table(read_excel("data/data3_journal_participants_enriched.xlsx"))
repression <- as.data.table(read.csv('data/data4_istochnik_repression.csv'))

# Set theme for plots 
source('0_Samizdat_theme.R')
theme_set(theme_paper)


################################################################################
# PART 1: BUILD AND CORRECT THE DATA ----
################################################################################

#  1.0 Sample definition ----

# Direct evidence from the catalogue: Creation Notes that describe a journal as a
# supplement (or appendix, insert) of another journal. These are candidates for
# exclusion: read each note and decide below.
supplement_pattern <- regex('supplement|appendix|annex', ignore_case = TRUE)
notes_supplement <- periodicals_scraped[!is.na(creation_notes) & str_detect(creation_notes, supplement_pattern),
                                        .(id    = paste0('journ_', basename(url)),
                                          title = tools::toTitleCase(tolower(title)),
                                          start = start_year, end = end_year, creation_notes,
                                          keywords = map_chr(str_extract_all(creation_notes, supplement_pattern),
                                                             function(k) paste(unique(tolower(k)), collapse = ', ')))]
setorder(notes_supplement, title)
# One block per journal: title, years and ID (to copy into supplementals
# below), the words that matched, and the note itself, wrapped to fit the console
for (i in seq_len(nrow(notes_supplement))) {
  r <- notes_supplement[i]
  cat('\n', r$title, ' (', ifelse(is.na(r$start), '?', r$start), '-', ifelse(is.na(r$end), '?', r$end), ') | ', r$id,
      '\n   [matched: ', r$keywords, ']\n',
      paste0('   ', strwrap(r$creation_notes, width = 90), collapse = '\n'), '\n', sep = '')
}
nrow(notes_supplement) # journals whose notes mention a supplement

# From the notes, we learn 4 journals were, in fact, supplements of other journals
# Starover (1966-1966) was a supplement of Al'manakh (1965-1966)
# Arkhiv Khroniki (1974-?) was a supplement of Khronika Tekushchikh Sobytii (1968-1982)
# Gostinitsa (1983-1983) was a supplement of Molchanie: Literaturno - Khudozhestvennyi Zhurnal (1982-1983)
# Tarbut. Kul'tura (1975-1979) was a supplement of Evrei v Sssr (1972-1979)

# We can legitimately exclude these four journals. They are removed from the
# scraped tables here, so they leave no trace in any later part: not as
# journals, not in the participants' records (e.g. prior samizdat experience,
# networks), and not in the issue list.
supplementals <- c('journ_starover', 'journ_arkhiv-khroniki',
                   'journ_gostinitsa', 'journ_tarbut-kultura')
stopifnot('Some supplement IDs do not match any journal' =
            all(supplementals %in% paste0('journ_', basename(periodicals_scraped$url))))
periodicals_scraped  <- periodicals_scraped[!paste0('journ_', basename(url)) %in% supplementals]
participants_scraped <- participants_scraped[!paste0('journ_', basename(periodical_url)) %in% supplementals]
issues <- as.data.table(issues)
if ('periodical_url' %in% names(issues)) {
  issues <- issues[!paste0('journ_', basename(periodical_url)) %in% supplementals]
}
nrow(periodicals_scraped) # journals in the sample
rm(notes_supplement, supplement_pattern)

# 1.1 Journals ----

# Script (1) already separates multiple values with "|" (e.g. "Moscow|Leningrad")
# and leaves missing fields as NA. Here missing text fields become '' (as
# expected by the rest of this script) and, for country, the notes in
# parentheses are removed from each value.
to_pipes <- function(x, drop_parentheses = FALSE) {
  map_chr(x, function(v) {
    if (is.na(v)) return('')
    parts <- str_trim(str_split(v, '\\|')[[1]])
    if (drop_parentheses) parts <- str_trim(gsub('\\(.*?\\)', '', parts))
    paste(parts, collapse = '|')
  })
}

periodicals <- periodicals_scraped[, .(
  # Stable ID built from the page URL (e.g. journ_khronika-tekushchikh-sobytii).
  # The old IDs (journ_001, journ_002...) depended on the order of the scrape
  # and could point to a different journal after a re-scrape.
  id                   = paste0('journ_', basename(url)),
  title                = coalesce(title, ''),
  title_cyrillic       = coalesce(title_cyrillic, ''),
  start                = start_year,   # first 4-digit year of the field, NA if none
  end                  = end_year,
  city                 = to_pipes(city),
  country              = to_pipes(country, drop_parentheses = TRUE),
  language             = to_pipes(language),
  subject              = to_pipes(subject),
  physical_description = physical_description, # run of issues, e.g. "No. 1 (1965) - No. 7 (1966)"
  creation_notes       = creation_notes,       # catalogue notes (genre, continuations, sources)
  url                  = url
)]
stopifnot(!anyDuplicated(periodicals$id))

# Participants: one row per journal x participant, with a link to the
# person's page (person_url), which identifies people better than their name
participants_raw <- participants_scraped[, .(
  journal_id  = paste0('journ_', basename(periodical_url)),
  Participant = participant,
  Role        = coalesce(role, ''),
  role_second_language,
  person_url
)]
# Journals without participant information get one row with an empty
# participant (as in the previous version), so every journal is still a node
# in the networks below
no_participants <- setdiff(periodicals$id, participants_raw$journal_id)
participants_raw <- rbind(participants_raw, data.table(journal_id = no_participants), fill = TRUE)
stopifnot(all(participants_raw$journal_id %in% periodicals$id))

# Titles in lower case
periodicals[,title := tools::toTitleCase(tolower(title))]
periodicals[,title_cyrillic := tools::toTitleCase(tolower(title_cyrillic))]
# Years are already numbers (NA when missing), extracted in script (1)


# 1.2 Issue list and corrections to the years of the journals ----

stopifnot('Object issues not found: run script (1) with scrape_issues = TRUE' = exists('issues'))
issues_dt <- as.data.table(issues)
if (nrow(issues_dt) == 0) {
  warning('The issue list is empty: issue-based roles are left undated')
  issue_years <- data.table(journal_id = character(), issue_no = integer(),
                            issue_no_cum = integer(), issue_year = integer())
} else {
  stopifnot(all(c('periodical_url','issue_label','number','year_num') %in% names(issues_dt)))
  issue_years <- issues_dt[, .(
    journal_id   = paste0('journ_', basename(periodical_url)),
    # issue number from the '#' field, or else from the label ("... 1969 no. 6")
    issue_no     = coalesce(suppressWarnings(as.integer(str_extract(number, '\\d+'))),
                            suppressWarnings(as.integer(str_match(issue_label,
                                                                  regex('no\\.?\\s*(\\d+)', ignore_case = TRUE))[, 2]))),
    # cumulative number, when given in brackets, e.g. "1 (19)"
    issue_no_cum = suppressWarnings(as.integer(str_match(number, '\\((\\d+)\\)')[, 2])),
    issue_year   = as.integer(year_num)
  )][!is.na(issue_year)]
}
rm(issues_dt)

# Journals whose numbering restarts (the same number appears in different years)
numbering <- issue_years[!is.na(issue_no), .(n_years = uniqueN(issue_year)), by = .(journal_id, issue_no)][
  , .(numbering_restarts = any(n_years > 1)), by = journal_id]
numbering[, table(numbering_restarts)]

# Journal-level activity from the issues: first and last issue year
journal_issue_years <- issue_years[, .(first_issue_year = min(issue_year),
                                       last_issue_year  = max(issue_year),
                                       n_issues         = .N,
                                       n_issue_years    = uniqueN(issue_year)), by = journal_id]
periodicals <- merge(periodicals, journal_issue_years, by.x = 'id', by.y = 'journal_id', all.x = TRUE)
periodicals[, table(has_issue_list = !is.na(n_issues))]
# How do the catalogue's start/end years compare with the first/last issue?
# (-1: issue earlier than catalogue year, 0: same year, 1: issue later)
periodicals[, table(first_issue_vs_start = sign(first_issue_year - start), useNA = 'always')]
periodicals[start != first_issue_year, .(title,start,first_issue_year)]
periodicals[, table(last_issue_vs_end    = sign(last_issue_year  - end),   useNA = 'always')]
periodicals[end != last_issue_year, .(title,end,last_issue_year)]
# The journal Dokumenty has an issue in 1981, despite its end year figures as 1980
periodicals[end < last_issue_year, .(title, end, last_issue_year)]
# Let's correct the end date accordingly
periodicals[id == 'journ_dokumenty', end := last_issue_year]

# Journals with no end year in the catalogue but with a last issue year
periodicals[is.na(end) & !is.na(last_issue_year), .(title, start, last_issue_year)] # 11 cases

# We will assume the end date was the year of the last issue.
# end_inferred flags these cases (TRUE = end year taken from the last issue)
periodicals[, end_inferred := is.na(end) & !is.na(last_issue_year)]
periodicals[end_inferred == TRUE, end := last_issue_year]
periodicals[, table(end_inferred)]

# Check the creation notes for additional information suggesting end years
periodicals[id == 'journ_dokumenty', .(title, start, end, creation_notes)]
periodicals[end_inferred == TRUE, .(title, start, end, creation_notes)]
# The journal k"Asevet probably ended in 1994 according to creation notes; thought
# it somewhat changed nature around 1988
stopifnot(periodicals[title == 'k"Asevet', .N] == 1) # the title must match exactly one journal
periodicals[title == 'k"Asevet', end := 1994L]


# 1.3 Locations ----

# For country and city, if 'unknown' or '', use "Missing" instead
periodicals[country %in% c('','unknown'),.(id,title,country,city)]
periodicals[country %in% c('','unknown'),country := '(Location unknown)']
periodicals[city %in% c('','s.l.','unknown'),.(id,title,country,city)]
periodicals[city %in% c('','s.l.','unknown'),city := '(Location unknown)']
# There are an additional 24 cases that read s.l. "sine loco"
periodicals[str_detect(city,'s\\.l\\.'),.(id,title,country,city)] # dots escaped: match the literal 's.l.'
periodicals[,sineloco := ifelse(str_detect(city,'s\\.l\\.|unknown'),'Sine loco','Known city')]
periodicals[, table(city, useNA = 'always')]
# Missing location is especially prevalent in Lithuania
periodicals[str_detect(city,'s\\.l\\.|unknown'),table(country)] 

# 24 journals with known multiple places
periodicals[str_detect(city,'\\|'),.(id,title,country,city)]
# Let's mark these as multi-location
periodicals[,multicity := ifelse(str_detect(city,"\\|"),'Several locations','One location')]
# How many of these in Moscow or Leningrad?
periodicals[multicity == 'Several locations',sum(str_detect(city,'Moscow|Leningrad'))] # 17
periodicals[multicity == 'Several locations',sum(str_detect(city,'Moscow'))] # 14


# 1.4 Participants: names, roles and location ----

# All participants' data (built from script (1) output at the top of the script)
participants <- copy(participants_raw)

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
participants <- participants[, .(Participant, journal_id, Role, editor, person_url)]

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
# Some corrections: four participants whose location differs from their journal's.
participants[journal_id == 'journ_iton', .(Participant, Role, country, city)]

location_fixes <- data.table(
  Participant = c('Boguslavskii, Viktor', 'Korenblit, Lev', 'Malkin, Karl', 'Mendelevich, Iosif'),
  title       = rep('Iton', 4),
  city_fix    = c('Leningrad', 'Leningrad', 'Moscow', 'Riga'),
  country_fix = c('Russia', 'Russia', 'Russia', 'Latvia')
)
if (anyNA(location_fixes[, .(Participant, title)])) {
  warning('location_fixes is not filled in: four participant locations left uncorrected')
} else {
  location_fixes <- merge(location_fixes, periodicals[, .(journal_id = id, title)], by = 'title')
  stopifnot(nrow(location_fixes) == 4) # every title must match one journal
  participants[location_fixes, on = .(Participant, journal_id),
               `:=`(city = i.city_fix, country = i.country_fix)]
  print(participants[location_fixes, on = .(Participant, journal_id)])
}


# 1.5 Participants: sex and ethnic background ----

# Check sex discrepancies: manual coding vs Claude
journal_participants[, table(sex_manual, sex_guess, useNA = 'always')]
# No discrepancies with the manual coding. Claude also guessed the sex of the
# 70 individuals coded '?' (mostly known only by initials):
journal_participants[sex_manual == '?', participant]

# Who is the only woman?
journal_participants[sex_manual == '?' & sex_guess == 'f', 
                     .(participant, sex_guess_prob)] # S. Khensgen, with 75% probability

# Check ethnicity discrepancies: Suesse's algorithm vs Claude
journal_participants[, table(ethnicity_suesse, ethnicity_guess, useNA = 'always')]

# The categories do not match (the algorithm lumps the Baltic and other small
# groups into 'Others'), so harmonise them before comparing
others <- c('Lithuanian','Latvian','Estonian','Finnish','Korean','English','Romanian or Moldovan','Tatar')
jp <- copy(journal_participants)
jp[, guess_h := fifelse(ethnicity_guess %in% others, 'Others', ethnicity_guess)]

# Coverage of the algorithm
jp[, mean(!is.na(ethnicity_suesse))]

# Cohen's kappa on cases both classified
cohen_kappa <- function(a, b) {
  lv  <- union(a, b)
  tab <- table(factor(a, lv), factor(b, lv))
  n   <- sum(tab)
  po  <- sum(diag(tab)) / n                       # observed agreement
  pe  <- sum(rowSums(tab) * colSums(tab)) / n^2   # chance agreement
  c(n = n, agreement = po, chance = pe, kappa = (po - pe) / (1 - pe))
}
both <- jp[!is.na(ethnicity_suesse)]
round(cohen_kappa(both$ethnicity_suesse, both$guess_h), 3)
# The algorithm classified 547 of the 662 participants (82.6%). On those 547,
# the categories agree on 80.8%, and Cohen's kappa is 0.71 ("substantial"
# agreement, 0.61-0.80). Chance agreement alone would be 33%.

# Agreement by category
both[, .(n = .N, agree = round(mean(ethnicity_suesse == guess_h), 2)), by = ethnicity_suesse][order(-n)]
# Agreement varies a lot by category: most disagreement comes from Polish and German.
rm(jp, both, others)

# FINAL VARIABLES: from here on, Claude's guesses are used as sex and ethnicity
journal_participants[sex_manual == '?', sex_manual := NA_character_] # '?' to NA (kept for reference)
journal_participants[, `:=`(sex            = sex_guess,
                            sex_prob       = sex_guess_prob,
                            ethnicity      = ethnicity_guess,
                            ethnicity_prob = ethnicity_guess_prob)]
journal_participants[, c('sex_guess','sex_guess_prob','ethnicity_guess','ethnicity_guess_prob') := NULL]
stopifnot(journal_participants[, all(sex %in% c('m','f'))])

# Sex
journal_participants[, table(sex, useNA = 'always')]
journal_participants[, prop.table(table(sex)) * 100] # percentage

# Ethnicity (one category per person, so no need to split on '|')
journal_participants[, table(ethnicity, useNA = 'always')]
# Merge some groups
journal_participants[, ethnicity2 := case_when(
  ethnicity == 'Russian'                                     ~ 'Russian',
  ethnicity == 'Jewish'                                      ~ 'Jewish',
  ethnicity == 'Lithuanian'                                  ~ 'Lithuanian',
  ethnicity == 'Belarussian or Ukrainian'                    ~ 'Ukrainian/Belarussian',
  ethnicity == 'Armenian or Georgian'                        ~ 'Armenian/Georgian',
  ethnicity %in% c('Polish',  'German','Muslim','Tatar','Latvian','Estonian',
                   'Finnish','Romanian or Moldovan', 'English','Korean') ~ 'Other',
  TRUE ~ NA_character_
)]
journal_participants[, table(ethnicity, ethnicity2, useNA = 'always')] # every category mapped?
journal_participants[, prop.table(table(ethnicity2)) * 100]

# Add the additional information
participants <- merge(participants,
                      journal_participants[, .(participant, surname, sex, sex_prob, sex_manual,
                                               ethnicity_suesse, ethnicity, ethnicity_prob, ethnicity2)],
                      by.x = c('Participant','surname'),
                      by.y = c('participant','surname'),
                      all.x = TRUE)
participants <- participants[order(journal_id)]
# Participants with no match in data3 (e.g. names corrected by hand above)
participants[!is.na(Participant) & is.na(sex), unique(Participant)]


################################################################################
# PART 2: DESCRIPTIVES AND FIGURES ----
################################################################################

# 2.1 Years, places and subjects ----

# When where these journals created?
periodicals[,range(start, na.rm = TRUE)] # 1956-1986
hist(periodicals[,start], breaks = 31)

periodicals[,table(cut(start, c(min(periodicals$start, na.rm = TRUE) - 1, 1966, 1976,
                                max(periodicals$start, na.rm = TRUE)),
                       right = TRUE), useNA = 'always')]
# 43 journals created between 1956-66, 83 between 1967-76, and 178 between 1977-86

# When where these journals closed?
nrow(periodicals[is.na(end)]) # 32 is not stated when they finished
periodicals[,range(end,na.rm=TRUE)] # 1956-2013
hist(periodicals[,end], breaks = 31)
# More details
periodicals[,table(cut(end, c(min(periodicals$end, na.rm = TRUE) - 1, 1986, 1990,
                              max(periodicals$end, na.rm = TRUE)),
                       right = TRUE), useNA = 'always')]
# 220 closed up to 1986, 38 journals closed between 1987-90, and 14 after 1990
# 32 journals are missing the end date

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

# 2.2 Convictions per year ----

# Repression data
repression_plot <- pivot_longer(repression, -year, 
                                names_to = 'article', values_to = 'count')
# Name each article by the number in its column name (not by alphabetical order)
stopifnot(all(str_detect(unique(repression_plot$article), '190|70')))
repression_plot$article <- factor(ifelse(str_detect(repression_plot$article, '190'),
                                         'Article 190', 'Article 70'),
                                  levels = c('Article 190','Article 70'))

event_lines  <- c(1966, 1979, 1986)
event_labels <- c("Sinyavsky–Daniel trial (February 1966)",
                  "Soviet–Afghan War commences (December 1979)",
                  "27th Congress of the CPSU (February-March 1986)")

tiff(filename = "figures/Fig_convictions_per_year.tiff", width = 20, height = 12, units = "cm", 
     compression = "lzw", bg = "white", res = 1000)
ggplot(data = repression_plot) +
  geom_vline(xintercept = event_lines, linetype = 'dashed', color = 'red3') +  
  annotate("text", x = event_lines - .5, y = 1250, label = event_labels,
           hjust = 0.5, vjust = 0.5, angle = 90, size = 3, color = "red3", family = "serif") +
  geom_area(aes(x = year, y = count, fill = article), color = 'grey15', alpha = .5) +
  geom_text(data = repression_plot %>% 
              group_by(year) %>% 
              summarise(count = sum(count, na.rm = TRUE)),
            aes(x = year, y = count + 75, label = count), 
            angle = 45, size = 3, family = "serif") +  
  scale_fill_manual(values = brewer.pal(5,"Greys")[c(5,3)]) +
  labs(x = 'Calendar time', y = 'Count', fill = NULL) +
  theme(legend.position = c(0.8,0.85))
dev.off()

# 2.3 Map ----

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
tiff(filename="figures/Fig_map_periodicals.tiff",
     width=18, height=12,units="cm", 
     compression="lzw",bg="white",res=1000)
ggplot() + 
  geom_polygon(data = worldmap,
               aes(x=long,y=lat,group=group,fill=ussr),color='grey40') +
  coord_fixed(ratio = 1.75,xlim = c(24,145),ylim = c(36,75)) + 
  scale_fill_manual(values = c('grey95','antiquewhite3')) +
  geom_point(data = static,aes(x=long,y=lat,size=N),color='red3',alpha=1/2) + 
  labs(x='Longitude',y='Latitude',size='Journals') +
  guides(fill = "none") + # Exclude fill from the legend
  theme(legend.position = 'top') 
dev.off()

################################################################################
# PART 3: JOURNAL VARIABLES (LIFESPAN, COHORT, LOCATION, SUBJECT, TEAM SIZE) ----
################################################################################

# 1) Lifespan: How many years did journals last? (end years already corrected in Part 1)
periodicals[,yearsactive := end - start]
# Mean duration
periodicals[,mean(yearsactive, na.rm=TRUE)] # 3.17 years on average
periodicals[,median(yearsactive, na.rm=TRUE)] # median 1 year

# 2) Cohort by year of creation: 1956-1966, 1967-1976, 1977-1986
# The cuts broadly correspond with Sinyavski and Daniel's trial (1966) and 
# with the post-Helsinki wave (mid-1970s)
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
# Main location: the first city listed (Moscow, Leningrad or Elsewhere); unlike
# the two indicators above, each journal gets exactly one value
periodicals[,main_city := str_split(city, "\\|", simplify = TRUE)[,1]]
periodicals[,geogr := ifelse(main_city == 'Leningrad','Leningrad',
                             ifelse(main_city == 'Moscow','Moscow','Elsewhere'))]
periodicals[,table(geogr)]

# 4) Indicator of subjects covered: Human rights/politics, Minorities, Religion, Music, National culture/History
unique(unlist(strsplit(periodicals$subject, "\\|"))) # all topics
# Search patterns (named *_pattern so they are not confused with the columns of the same name)
politics_pattern <- 'Defense of Rights|Economy|Socio-political'
minorities_pattern <- 'Tatar|German|Jewish' # only these three
culture_pattern <- 'National culture|History'
# Proxies as some categories overlap
periodicals[,politics := ifelse(str_detect(subject,politics_pattern),1,0)]
periodicals[,politics := factor(politics, levels = c(0,1), labels = c('Else','Rights/Politics'))]
periodicals[,minorities := ifelse(str_detect(subject,minorities_pattern),1,0)]
periodicals[,minorities := factor(minorities, levels = c(0,1), labels = c('Else','Minorities'))]
periodicals[,culture := ifelse(str_detect(subject,culture_pattern),1,0)]
periodicals[,culture := factor(culture, levels = c(0,1), labels = c('Else','National culture/History'))]
periodicals[,religion := ifelse(str_detect(subject,'Religion/Philosophy'),1,0)]
periodicals[,religion := factor(religion, levels = c(0,1), labels = c('Else','Religion/Philosophy'))]
periodicals[,music := ifelse(str_detect(subject,'Music'),1,0)]
periodicals[,music := factor(music, levels = c(0,1), labels = c('Else','Music'))]

# 5) Team size: number of editors and of participants per journal (distinct
# people, so someone listed twice for the same journal is counted once)
participants[, table(editor)] # almost all participants are editors
participants[editor == 0, table(Role)] # otherwise, compiler, distributor, etc.
participants[str_detect(Role, 'chief'), unique(journal_id)] # periodicals with editors-in-chief
team_size <- participants[!is.na(Participant),
                          .(editors      = uniqueN(Participant[editor == 1]),
                            participants = uniqueN(Participant)), by = .(id = journal_id)]
team_size[editors == 0, editors := NA_integer_] # no editor listed: unknown
periodicals <- merge(periodicals, team_size, by = 'id', all.x = TRUE)
rm(team_size)
periodicals[,table(editors,useNA = 'always')] # unknown: journals without editors listed
periodicals[,table(participants,useNA = 'always')] # unknown: journals without participants listed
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
periodicals %>% group_by(culture) %>% summarize(mean(yearsactive,na.rm=TRUE))
periodicals %>% group_by(religion) %>% summarize(mean(yearsactive,na.rm=TRUE))
periodicals %>% group_by(music) %>% summarize(mean(yearsactive,na.rm=TRUE))
periodicals %>% group_by(editors_cat) %>% summarize(mean(yearsactive,na.rm=TRUE))
periodicals %>% group_by(participants_cat) %>% summarize(mean(yearsactive,na.rm=TRUE))
# Multicity, religion, and having a large number of participants/editors relate to longer lifespans


################################################################################
# PART 4: PARTICIPANTS' TENURE (WHO WAS ACTIVE WHEN) ----
################################################################################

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
participants[role_tenure_type == 'dated_range',length(unique(journal_id))] # 6 journals provide date ranges
participants[role_tenure_type == 'issue_based',length(unique(journal_id))] # 23 journals are issued based

# ------------------------------------------------------------------
# STEP 1b -- DATE ISSUE-BASED ROLES WITH THE ISSUE LIST (built in Part 1.2)
# ------------------------------------------------------------------
# Script (1) scraped every issue listed in the catalogue, with its year. For
# roles given only as issue numbers ("No. 3 - No. 7"), we look up the years of
# those issues. Roles that can be matched become 'issue_dated' and are treated
# like dated ranges from here on; the rest stay 'issue_based'.
#
# Numbering differs across journals:
#  - cumulative (the Chronicle runs 1-65 over 1968-82): a number identifies one issue
#  - restarting every year: "No. 3" could be the 3rd issue of any year, so it
#    is only used if the role also gives a cumulative number in brackets
#  - double ("No. 1 (19)"): the number in brackets is the cumulative one and
#    is tried first
# Read the issue numbers of a role: lowest and highest number, the same for the
# cumulative numbers in brackets, and whether the range is open ("No. 3-")
parse_role_issues <- function(role) {
  out <- list(iss_lo = NA_integer_, iss_hi = NA_integer_,
              cum_lo = NA_integer_, cum_hi = NA_integer_, iss_open = FALSE)
  if (is.na(role)) return(out)
  pos <- str_locate(role, regex('No\\.?\\s*\\d', ignore_case = TRUE))[1, 1]
  if (is.na(pos)) return(out)
  txt  <- str_sub(role, pos)                           # from the first "No." onwards
  cum  <- as.integer(str_match_all(txt, '\\((\\d+)\\)')[[1]][, 2])
  txt  <- str_remove_all(txt, '\\(\\d+\\)')
  nums <- as.integer(str_extract_all(txt, '\\d+')[[1]])
  out$iss_lo <- min(nums); out$iss_hi <- max(nums)
  if (length(cum) > 0) { out$cum_lo <- min(cum); out$cum_hi <- max(cum) }
  out$iss_open <- str_detect(txt, '[-–—]\\s*$')
  out
}

# Find the years of those issues in the journal's issue list
resolve_issue_years <- function(j, p) {
  iss <- issue_years[journal_id == j]
  if (nrow(iss) == 0) return(list(y0 = NA_integer_, y1 = NA_integer_, status = 'no_issue_list'))
  restarts <- isTRUE(numbering[journal_id == j, numbering_restarts])
  pick <- function(nums, a, b) {
    if (p$iss_open) b <- Inf
    which(!is.na(nums) & nums >= a & nums <= b)
  }
  hit <- integer(0)
  if (!is.na(p$cum_lo)) {                                  # 1st: cumulative numbers
    hit <- pick(iss$issue_no_cum, p$cum_lo, p$cum_hi)
    if (!length(hit) && !restarts) hit <- pick(iss$issue_no, p$cum_lo, p$cum_hi)
  }
  if (!length(hit) && !restarts) hit <- pick(iss$issue_no, p$iss_lo, p$iss_hi)  # 2nd: plain numbers
  if (length(hit)) return(list(y0 = min(iss$issue_year[hit]), y1 = max(iss$issue_year[hit]), status = 'matched'))
  list(y0 = NA_integer_, y1 = NA_integer_,
       status = if (restarts) 'numbering_restarts_each_year' else 'issue_not_in_list')
}

participants[, `:=`(issue_status = NA_character_, role_min_issue_cum = NA_integer_)]
ib_rows <- which(participants$role_tenure_type == 'issue_based')
if (length(ib_rows) > 0) {
  res <- rbindlist(lapply(ib_rows, function(r) {
    p <- parse_role_issues(participants$Role[r])
    y <- resolve_issue_years(participants$journal_id[r], p)
    data.table(row = r, cum_lo = p$cum_lo, status = y$status,
               y0 = as.integer(y$y0), y1 = as.integer(y$y1))
  }))
  participants[res$row, `:=`(issue_status = res$status, role_min_issue_cum = res$cum_lo)]
  m <- res[status == 'matched']
  participants[m$row, `:=`(role_start_year = m$y0, role_end_year = m$y1,
                           role_tenure_type = 'issue_dated')]
  rm(res, m)
}
rm(ib_rows)

# REPORT: how many issue-based roles could be dated, and why the others could not
participants[!is.na(issue_status), table(issue_status)]
participants[!is.na(issue_status) & issue_status != 'matched',
             .(Participant, journal_id, Role, issue_status)]
# Matched roles, to check by eye
participants[issue_status == 'matched', .(Participant, journal_id, Role, role_start_year, role_end_year)]
participants[, table(role_tenure_type, useNA = "always")]

# Sanity check: dated ranges with end < start (none observed as of the last
# audit, but re-check after any data refresh)
participants[role_tenure_type %in% c("dated_range","issue_dated") & role_end_year < role_start_year,
             .(Participant, journal_id, Role, role_start_year, role_end_year)]

# ------------------------------------------------------------------
# STEP 2 -- FLAG tenures that fall outside the journal's own recorded start/end
# ------------------------------------------------------------------
participants[role_tenure_type %in% c("dated_range","issue_dated"),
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
# STEP 3 -- POLICY: how to treat participants with NO usable date OR issue
#           info (the "undated" bucket, the large majority of rows).
#   "assume_full_run" : treat as active journal-start to journal-end.
#   "unknown"         : leave as NA/excluded rather than assumed present.
# ------------------------------------------------------------------
policy_undated <- "assume_full_run"   # <- change to "unknown" to compare

# All participants (editors and other roles alike); empty rows of journals
# without participants are left out
parts_only <- participants[!is.na(Participant)]

# ------------------------------------------------------------------
# STEP 4 -- AT-START determination (per participant-role row), using the
#           strongest available evidence type per row
# ------------------------------------------------------------------
parts_only[, at_start := NA]
parts_only[, at_start_basis := NA_character_]

# (a) Year evidence
parts_only[role_tenure_type == "dated_range",
           `:=`(at_start = (role_start_year <= start & role_end_year >= start),
                at_start_basis = "year_evidence")]

# (b) Issue-position evidence: present at start iff tied to issue No. 1.
#     No year/cadence assumption involved. When a cumulative number is given
#     ("No. 1 (19)"), it must also be 1: otherwise it is the 1st issue of a
#     later year, not of the journal.
parts_only[role_tenure_type %in% c("issue_based","issue_dated"),
           `:=`(at_start = (role_min_issue == 1 & (is.na(role_min_issue_cum) | role_min_issue_cum == 1)),
                at_start_basis = "issue_evidence")]

# (c) No evidence at all -- policy call
parts_only[role_tenure_type == "undated",
           `:=`(at_start = (policy_undated == "assume_full_run"),
                at_start_basis = "no_evidence_assumed")]
if (policy_undated == "unknown") {
  parts_only[role_tenure_type == "undated", `:=`(at_start = NA, at_start_basis = "no_evidence_unknown")]
}

parts_only[, table(at_start_basis, at_start, useNA = "always")]
#  Under "assume_full_run": year_evidence rows are ~all TRUE by construction of the data available; 
# issue_evidence splits 45 TRUE / 58 FALSE; no_evidence_assumed is all TRUE.

# ------------------------------------------------------------------
# STEP 5 -- participants_at_start (journal level)
# ------------------------------------------------------------------
participants_at_start <- parts_only[at_start == TRUE, 
                                    .(participants_at_start = uniqueN(Participant)), by = journal_id]

periodicals <- merge(periodicals, participants_at_start,
                     by.x = "id", by.y = "journal_id", all.x = TRUE)

periodicals[, table(participants_at_start, useNA = "always")]
# Compare to all participants
periodicals[, table(participants, participants_at_start, useNA = "always")]

# Sanity check: should never exceed the existing static count
periodicals[participants_at_start > participants,
            .(id, title, participants, participants_at_start)]  # should be empty

# Create categorical version of participants at start 
periodicals[,participants_at_start_cat := cut(participants_at_start,c(0,2,4,periodicals[,max(participants_at_start,na.rm=TRUE)]),right=TRUE)]
periodicals[is.na(participants_at_start_cat), participants_at_start_cat := 'Unknown']
periodicals[,participants_at_start_cat := factor(participants_at_start_cat,labels=c('1-2 participants','3-4 participants',
                                                                                    '5+ participants','Unknown'))]
# Compare again to all participants
periodicals[,table(participants_cat, participants_at_start_cat, useNA = 'always')]

# ------------------------------------------------------------------
# STEP 6 -- participants_time_varying (journal-year level)
#           Merges onto the survSplit panel(s) built later
# ------------------------------------------------------------------
parts_only[, resolved_start := NA_integer_]
parts_only[, resolved_end   := NA_integer_]

# Dated ranges, and issue numbers dated with the issue list (STEP 1b)
parts_only[role_tenure_type %in% c("dated_range","issue_dated"),
           `:=`(resolved_start = role_start_year, resolved_end = role_end_year)]

# The remaining issue_based rows are those that could not be matched to the
# issue list.
# issue_based & at_start == TRUE: confirmed present at founding; we still
# don't know when they LEFT, so absent other evidence, assume they stayed
# through the journal's end 
parts_only[role_tenure_type == "issue_based" & at_start == TRUE,
           `:=`(resolved_start = start, resolved_end = end)]

# issue_based & at_start == FALSE: confirmed NOT present at founding, but
# we don't know which later year they joined -- resolved_start stays NA,
# which excludes them from the time-varying spell table entirely

if (policy_undated == "assume_full_run") {
  parts_only[role_tenure_type == "undated",
             `:=`(resolved_start = start, resolved_end = end)]
}

build_participant_spells <- function(parts_only) {
  parts_only[!is.na(resolved_start) & !is.na(resolved_end),
             .(spell_start = min(resolved_start), spell_end = max(resolved_end)),
             by = .(id = journal_id, Participant)]
}

add_participants_time_varying <- function(panel, year_col, part_spells) {
  panel <- copy(panel)
  panel[, y1 := get(year_col)]
  panel[, y2 := get(year_col)]
  setkey(panel, id, y1, y2)
  
  spells <- copy(part_spells)
  setkey(spells, id, spell_start, spell_end)
  
  ov <- foverlaps(panel, spells,
                  by.x = c("id", "y1", "y2"),
                  by.y = c("id", "spell_start", "spell_end"),
                  type = "any", nomatch = NA)
  
  tv <- ov[, .(participants_time_varying = uniqueN(Participant[!is.na(Participant)])),
           by = .(id, year = get(year_col))]
  setnames(tv, "year", year_col)
  
  merge(panel[, !c("y1", "y2")], tv, by = c("id", year_col), all.x = TRUE)
}

part_spells <- build_participant_spells(parts_only)


################################################################################
# PART 5: TEAM COMPOSITION AND TYPE OF ENDING ----
################################################################################

# Let's find whether journals have women or ethnic minorities.
# Only named participants are counted (the empty rows of journals without
# participants are left out), each person once per journal, and people with
# unknown ethnicity are not counted as non-Russians.
gend_ethn <- unique(participants[!is.na(Participant)], by = c('journal_id', 'Participant'))[, .(
  female_count     = sum(sex == 'f', na.rm = TRUE),                           # women
  jewish_count     = sum(ethnicity == 'Jewish', na.rm = TRUE),                # Jews
  nonrussian_count = sum(!is.na(ethnicity) & !(ethnicity %in% c('Russian','Jewish')))  # neither Russian nor Jewish
), by = journal_id]

# Merge data (journals with no named participants get no counts, i.e. 'Else' below)
periodicals <- merge(periodicals,gend_ethn,by.x='id',by.y='journal_id',all.x = TRUE)

# We consider the presence or not of women, Jews and other minorities (non-Russians)
periodicals[,women := ifelse(!is.na(female_count) & female_count > 0,1,0)]
periodicals[,women := factor(women, levels = c(0,1), labels = c('Else','Women'))]
periodicals[,table(women,useNA = 'always')]

periodicals[,jews := ifelse(!is.na(jewish_count) & jewish_count > 0,1,0)]
periodicals[,jews := factor(jews, levels = c(0,1), labels = c('Else','Jews'))]
periodicals[,table(jews,useNA = 'always')]

periodicals[,nonrussians := ifelse(!is.na(nonrussian_count) & nonrussian_count > 0,1,0)]
periodicals[,nonrussians := factor(nonrussians, levels = c(0,1), labels = c('Else','Non-russians'))]
periodicals[,table(nonrussians,useNA = 'always')]

##################

# When did each person join each journal? Their own start year when the role
# gives one (dated, or dated through the issue list), otherwise the journal's start
own_start <- participants[!is.na(Participant),
                          .(own_start = suppressWarnings(min(coalesce(role_start_year, start), na.rm = TRUE))),
                          by = .(Participant, journal_id)]
own_start[is.infinite(own_start), own_start := NA_integer_]

# When did individuals appear for the first time (based on participations in samizdats)
part_start_year <- own_start[, .(part_start_year = suppressWarnings(min(own_start, na.rm = TRUE))), by = Participant]
part_start_year[is.infinite(part_start_year), part_start_year := NA_integer_]
part_start_year
participants <- merge(participants, part_start_year, by = 'Participant', all.x = TRUE)[order(journal_id)]

# Every pair of journals shared by the same person, with the year the person
# joined each of them
pairs <- merge(own_start, own_start, by = 'Participant', suffixes = c('', '_other'),
               allow.cartesian = TRUE)[journal_id != journal_id_other]

# Journals with experienced participants: someone who had joined ANOTHER journal
# in an earlier year than the year they joined this one
prev_act <- pairs[own_start_other < own_start, .(journal_id = unique(journal_id))]
prev_act

rm(pairs)

# Add this information
periodicals[,prev_samizdat := ifelse(id %in% prev_act$journal_id,1,0)]
periodicals[,prev_samizdat := factor(prev_samizdat, levels = c(0,1), 
                                     labels = c('No prior samizdat','Prior samizdat'))]
periodicals[,table(prev_samizdat)]

##################

# TYPE OF ENDING: CLOSED OR TRANSFORMED? ----
# A journal may not simply die: it may carry on as a new journal (renamed,
# continued, merged). Links between journals are taken exclusively from the
# catalogue's Creation Notes: (1) search the notes for text patterns, (2) read
# them and write down the links by hand (from -> to), and (3) build the
# variables from those links.

# 1) Search the Creation Notes for continuations, renamings or successors
continuation_pattern <- regex(paste('continu', 'succee', 'preced', 
                                    'connect', 'relation', 'change',
                                    sep = '|'), ignore_case = TRUE)
notes_continuation <- periodicals[!is.na(creation_notes) & str_detect(creation_notes, continuation_pattern),
                                  .(id, title, start, end, creation_notes,
                                    keywords = map_chr(str_extract_all(creation_notes, continuation_pattern),
                                                       function(k) paste(unique(tolower(k)), collapse = ', ')))]
setorder(notes_continuation, title)
# One block per journal: title, years and ID (to copy into journal_links below),
# the words that matched, and the note itself, wrapped to fit the console
for (i in seq_len(nrow(notes_continuation))) {
  r <- notes_continuation[i]
  cat('\n', r$title, ' (', ifelse(is.na(r$start), '?', r$start), '-', ifelse(is.na(r$end), '?', r$end),
      ') | ', r$id, '\n   [matched: ', r$keywords, ']\n',
      paste0('   ', strwrap(r$creation_notes, width = 90), collapse = '\n'), '\n', sep = '')
}
nrow(notes_continuation) # journals whose notes mention a continuation

# 2) Links found in the notes, written by hand: one row per link, from the old
# journal to the new one (journal IDs as printed above)
journal_links <- data.table(
  from = c('journ_amegob',
           'journ_v', 
           'journ_ivrit', 
           'journ_mani',
           'journ_molchanie-literaturno-khudozhestvennyi-zhurnal',
           'journ_dialog-zhurnal-polemiki-i-kritiki', 
           'journ_graal', 
           'journ_arkhivarius', 
           'journ_svezhie-golosa', 
           'journ_vestnik-spaseniia-dukhovno-nazidatelnyi-zhurnal-evangelskih-khristian-baptistov', 
           'journ_stavartsit', 
           'journ_sovetskii-karas',
           'journ_sovetskii-karas', # related to STAVARTSIT
           'journ_din-u-metsiut-zakon-i-deistvitelnost', # connected to
           'journ_golosok', # relationship to
           'journ_padsnezhnik', # relationship to
           'journ_levyi-povorot', # in 1981, name changed to SOTSIALIZM I BUDUSHCHEE
           'journ_levyi-povorot', 
           'journ_paros', # relationship to
           'journ_lea' # relationship to 
  ),
  to   = c('journ_lob',
           'journ_8907', 
           'journ_magid', 
           'journ_mani-sborniki',
           'journ_mitin-zhurnal',
           'journ_obvodnyi-kanal-literaturno-kriticheskii-zhurnal', 
           'journ_opyty', 
           'journ_svecha', 
           'journ_golosok', 
           'journ_vestnik-istiny-dukhovno-nadziratelnyi-zhurnal-soiuza-tserkvei-evangelskikh-khristian', 
           'journ_korabl', 
           'journ_korabl',
           'journ_stavartsit',
           'journ_blizhnii-vostok-po-stranitsam-sovetskoi-pechiati',
           'journ_sborniki',
           'journ_gutarka',
           'journ_sotsializm-i-budushchee',
           'journ_varianty',
           'journ_erkunk',
           'journ_sovremennyi-evreiskii-folklor')
)
print(journal_links)

# 3) Build the variables from the links
#  - successors   : the journal(s) a journal continued as ('|'-separated IDs)
#  - predecessors : the journal(s) a journal continued ('|'-separated IDs)
#  - end_type     : 'transformed' (has a successor), 'closed', or 'no end year'
#  - successor    : 'Successor' if the journal continued another one, else 'Original'
add_journal_links <- function(periodicals, links) {
  links <- unique(as.data.table(links)[, .(from, to)])
  unknown <- setdiff(c(links$from, links$to), periodicals$id)
  if (length(unknown) > 0) stop('IDs not found in periodicals: ', paste(unknown, collapse = ', '))
  if (any(links$from == links$to)) stop('A journal cannot be its own successor')
  out <- copy(periodicals)
  # Remove the columns if they exist already, so the function can be re-run
  old_cols <- intersect(c('successors', 'predecessors', 'end_type', 'successor'), names(out))
  if (length(old_cols) > 0) out[, (old_cols) := NULL]
  out <- merge(out, links[, .(successors = paste(sort(to), collapse = '|')), by = .(id = from)],
               by = 'id', all.x = TRUE)
  out <- merge(out, links[, .(predecessors = paste(sort(from), collapse = '|')), by = .(id = to)],
               by = 'id', all.x = TRUE)
  out[, end_type := fcase(is.na(end), 'no end year',
                          !is.na(successors), 'transformed',
                          default = 'closed')]
  out[, successor := factor(fifelse(!is.na(predecessors), 'Successor', 'Original'),
                            levels = c('Original', 'Successor'))]
  out[]
}
periodicals <- add_journal_links(periodicals, journal_links)

# Check the result
periodicals[, table(end_type, useNA = 'always')]
periodicals[, table(successor)]
# Each link with both titles and years (check by eye: the new journal should
# start around the year the old one ended)
merge(merge(journal_links, periodicals[, .(from = id, from_title = title, from_start = start, from_end = end)], by = 'from'),
      periodicals[, .(to = id, to_title = title, to_start = start, to_end = end)], by = 'to')[
        , .(from_title, from_start, from_end, to_title, to_start, to_end)]
# Note: a journal without an end year stays 'no end year' even if it has a successor
periodicals[is.na(end) & !is.na(successors), .(title, successors)]


################################################################################
# PART 6: NETWORKS ----
################################################################################

# 6.1 Affiliation network (bipartite): journal-participant ----

# Check participants in multiple journals (people, each counted once,
# who appear in two or more different journals)
cat("Participants in multiple journals:", 
    participants[!is.na(Participant), .(n_journals = uniqueN(journal_id)), by = Participant][n_journals > 1, .N], "\n")

# Participants who are not editors (they are included in the network); to
# exclude them, activate the line below
participants[editor == 0] # only 19 cases
#participants[editor == 0,Participant := NA] 

# Create affiliation matrix (more efficient approach)
mtx <- with(participants,
            table(factor(Participant, levels = unique(Participant)),
                  factor(journal_id, levels = unique(journal_id))))
mtx <- (mtx > 0) * 1  # Convert to binary

# Verify counts match (one tie per person and journal, even if the person is
# listed twice for the same journal)
stopifnot(uniqueN(participants[!is.na(Participant), .(Participant, journal_id)]) == sum(mtx))

# Create bipartite network
bip_graph <- graph_from_biadjacency_matrix(mtx,directed = FALSE)
# Define types
V(bip_graph)$type <- ifelse(V(bip_graph)$type == TRUE,'Journal','Participant')

# Let's find out participants with ties to more than one journal
parts_multi_ties <- data.table(Participant = V(bip_graph)$name, degree = degree(bip_graph))
parts_multi_ties <- parts_multi_ties %>% 
  filter(!str_detect(Participant,'journ_')) %>% # remove journals
  filter(degree > 1) # those connected to more than one journal
parts_multi_ties # 110 of such individuals

# Visualize bipartite network

# Check the data matches (for coloring)
V(bip_graph)$name
stopifnot(all(V(bip_graph)$name == c(participants[!is.na(Participant) & !duplicated(Participant)]$Participant,periodicals$id)))

# Add location, sex, ethnicity, launch year, and years of activity
# Number of participant vertices (journals come after them in the vertex list)
n_part <- sum(V(bip_graph)$type == 'Participant')
V(bip_graph)$locs <- c(rep(NA,n_part),periodicals$geogr)
V(bip_graph)$sex <- c(participants[!is.na(Participant) & !duplicated(Participant)]$sex,
                      rep(NA,nrow(periodicals)))
V(bip_graph)$ethn <- c(as.character(participants[!is.na(Participant) & !duplicated(Participant)]$ethnicity2),
                       rep(NA,nrow(periodicals)))
V(bip_graph)$start <- c(rep(NA,n_part),
                        gsub("^\\d{2}", "", as.character(periodicals$start)))
V(bip_graph)$coverage <- c(rep(NA,n_part),
                           paste(gsub("^\\d{2}", "", as.character(periodicals$start)),
                                 ifelse(is.na(periodicals$end),'',gsub("^\\d{2}", "", as.character(periodicals$end))),
                                 sep='-')) # only last two digits
# Add subject addressed
V(bip_graph)$pols <- c(rep(NA,n_part), 
                       ifelse(periodicals$politics == 'Rights/Politics','Yes','No'))
V(bip_graph)$mino <- c(rep(NA,n_part), 
                       ifelse(periodicals$minorities == 'Minorities','Yes','No'))
V(bip_graph)$reli <- c(rep(NA,n_part), 
                       ifelse(periodicals$religion == 'Religion/Philosophy','Yes','No'))
V(bip_graph)$music <- c(rep(NA,n_part), 
                        ifelse(periodicals$music == 'Music','Yes','No'))
V(bip_graph)$cult <- c(rep(NA,n_part), 
                       ifelse(periodicals$culture == 'National culture/History','Yes','No'))

tiff(filename="figures/Fig_network_sex_ethnicity.tiff",
     width=24, height=18,units="cm", 
     compression="lzw",bg="white",res=1000)

# Three plots in three colums
par(family = "serif", mfrow=c(1,2))

set.seed(0708) # set layout pattern
lyout1 <- layout_with_fr(bip_graph)

# Colours for sex
cls1 <- c('dodgerblue','brown3')
# Colours for ethnic background: Russian, Jewish, Ukrainian/Belarussian,
# Lithuanian, Armenian/Georgian, Others
cls2 <- c('firebrick2','deepskyblue','gold2','limegreen','purple','grey50')

# By sex
plot(bip_graph,
     vertex.label = NA,
     vertex.size = ifelse(V(bip_graph)$type == 'Journal',3,4), 
     vertex.shape = ifelse(V(bip_graph)$type == 'Journal','square','circle'),
     vertex.color = ifelse(V(bip_graph)$type == 'Journal','cornsilk2',
                           ifelse(is.na(V(bip_graph)$sex),'white',
                                  ifelse(V(bip_graph)$sex == 'm',cls1[1],cls1[2]))),
     vertex.frame.color='grey25',edge.color='grey25',
     edge.width = 1.5,
     layout = lyout1,
     main = "Sex")
# Add legend
legend("bottom", legend = c('Journal','Man','Woman'),
       bty='n',col='grey25',
       pch=c(22,rep(21,2)), pt.bg=c('cornsilk2',cls1),ncol=2)

# By ethnic/national background
plot(bip_graph,
     vertex.label = NA,
     vertex.size = ifelse(V(bip_graph)$type == 'Journal',3,4), 
     vertex.shape = ifelse(V(bip_graph)$type == 'Journal','square','circle'),
     vertex.color = ifelse(V(bip_graph)$type == 'Journal','cornsilk2',
                           ifelse(is.na(V(bip_graph)$ethn),'white',
                                  ifelse(V(bip_graph)$ethn == 'Russian',cls2[1],
                                         ifelse(V(bip_graph)$ethn == 'Jewish',cls2[2],
                                                ifelse(V(bip_graph)$ethn == 'Ukrainian/Belarussian',cls2[3],
                                                       ifelse(V(bip_graph)$ethn == 'Lithuanian',cls2[4],
                                                              ifelse(V(bip_graph)$ethn == 'Armenian/Georgian',cls2[5],cls2[6]))))))),
     vertex.frame.color='grey25',edge.color='grey25',
     edge.width = 1.5,
     layout = lyout1,
     main = "Ethnic/national background")
# Add legend
legend("bottom", legend = c('Journal','Russian','Jewish','Ukrainian/Belarussian',
                            'Lithuanian','Armenian/Georgian','Others'),
       bty='n',col='grey25',
       pch=c(22,rep(21,6)), pt.bg=c('cornsilk2',cls2),ncol=2)

dev.off()

# 6.2 Bridging differences? ----

# How many participants connect journals by sex and ethnicity?
deg_desc <- data.table(name = V(bip_graph)$name,
                       type = V(bip_graph)$type,
                       sex = V(bip_graph)$sex,
                       ethnicity = V(bip_graph)$ethn,
                       degree = degree(bip_graph))
deg_desc <- deg_desc[type == 'Participant'] # Leave only participants
# All participants are kept (editors and other roles alike)

# Sex
deg_desc[,table(sex,degree)]
deg_desc[,table(sex,degree >= 2,useNA='always')] # 17 women connects journals

# Ethnicity
deg_desc[,table(ethnicity,degree,useNA = 'always')]
deg_desc[,table(ethnicity,degree >= 2,useNA = 'always')]

# Try chi-square test to see if these values are too far from what expected (based the corresponding prevalence in the population)
# Observed sample counts
(observed <- deg_desc[,table(sex,degree >= 2)][,'TRUE'])
# Population proportions
(population_props <- deg_desc[,table(sex)] / sum(deg_desc[,table(sex)]))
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

# 6.3 Leningrad's and Moscow's scenes ----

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
                           ifelse(is.na(V(bip_graph_leningrad)$ethn),'white',
                                  ifelse(V(bip_graph_leningrad)$ethn == 'Russian',cls2[1],
                                         ifelse(V(bip_graph_leningrad)$ethn == 'Jewish',cls2[2],
                                                ifelse(V(bip_graph_leningrad)$ethn == 'Ukrainian/Belarussian',cls2[3],
                                                       ifelse(V(bip_graph_leningrad)$ethn == 'Lithuanian',cls2[4],
                                                              ifelse(V(bip_graph_leningrad)$ethn == 'Armenian/Georgian',cls2[5],cls2[6]))))))),  
     vertex.frame.color='grey25',edge.color='grey25',
     edge.width = 1.5,
     layout = lyout2,
     main = "Leningrad")
# Add legend
legend("bottom", legend = c('Journal','Russian','Jewish','Ukrainian/Belarussian',
                            'Lithuanian','Armenian/Georgian','Others'),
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
                           ifelse(is.na(V(bip_graph_moscow)$ethn),'white',
                                  ifelse(V(bip_graph_moscow)$ethn == 'Russian',cls2[1],
                                         ifelse(V(bip_graph_moscow)$ethn == 'Jewish',cls2[2],
                                                ifelse(V(bip_graph_moscow)$ethn == 'Ukrainian/Belarussian',cls2[3],
                                                       ifelse(V(bip_graph_moscow)$ethn == 'Lithuanian',cls2[4],
                                                              ifelse(V(bip_graph_moscow)$ethn == 'Armenian/Georgian',cls2[5],cls2[6]))))))),     
     vertex.frame.color='grey25',edge.color='grey25',
     edge.width = 1.5,
     layout = lyout3,
     main = "Moscow")
# Add legend
legend("bottom", legend = c('Journal','Russian','Jewish','Ukrainian/Belarussian',
                            'Lithuanian','Armenian/Georgian','Others'),
       bty='n',col='grey25',
       pch=c(22,rep(21,6)), pt.bg=c('cornsilk2',cls2),ncol=2)

dev.off()

# 6.4 Journal-to-journal network projection ----

mtx2 <- crossprod(mtx)  
#mtx2 <- tcrossprod(mtx)  # participant-participant network instead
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
stopifnot(all(V(journal_graph)$name == periodicals$id)) # check it matches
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
V(journal_graph)$cult <- ifelse(periodicals$culture == 'National culture/History','Yes','No') 
journal_graph

# Only Leningrad's and Moscow's journal-to-journals projections 
network1 <- delete_vertices(journal_graph, periodicals[!str_detect(city,'Leningrad')]$id)
network2 <- delete_vertices(journal_graph, periodicals[!str_detect(city,'Moscow')]$id)

####################

# Some SNA analyses of these projections ----

# Functions to calculate connectedness and compactness (see Borgatti et al., 2022, pp. 201-204)
# NOTE: the journal network is weighted (weight = number of shared participants).
# igraph would read those weights as lengths (5 shared people = 5 steps apart),
# so all distances below are computed on the unweighted network (weights = NA).
calculate_connectedness <- function(g) {
  # Create adjacency matrix where 1 = reachable, 0 = not reachable
  reachability_matrix <- 1*!is.infinite(distances(g, weights = NA))
  # Convert to undirected network (assuming undirected ties)
  reachability_graph <- graph_from_adjacency_matrix(reachability_matrix, 
                                                    mode = 'undirected', 
                                                    diag = FALSE)
  # Connectedness is the density of this reachability graph
  edge_density(reachability_graph)
}

calculate_compactness <- function(g) {
  dist_matrix <- distances(g, weights = NA)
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
      mean_distance(g1, weights = NA),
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
      mean_distance(g2, weights = NA),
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
# Random networks keep each journal's number of ties. They must be simple
# networks (no duplicate ties or self-loops), which the default method does not
# guarantee; 'vl' is not used because it fails with isolated journals. Method
# names differ across igraph versions, so take the first one available.
# Note: transitivity(type = "average") leaves out journals with fewer than 2 ties.
degseq_method <- intersect(c('edge.switching.simple', 'fast.heur.simple', 'simple.no.multiple'),
                           eval(formals(sample_degseq)$method))[1]
stopifnot(!is.na(degseq_method))
diff_clustering <- replicate(n_permutations, {
  g1_sample <- sample_degseq(degree(network1), method = degseq_method)
  g2_sample <- sample_degseq(degree(network2), method = degseq_method)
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

# Start and end years. If the catalogue gives no end year, use the year of the
# last known issue, and only if there is none, the start year
journal_years <- periodicals[, .(id, start, end = coalesce(end, last_issue_year, start))]
journal_pairs <- as.data.table(left_join(journal_pairs, journal_years, by = c('V1' = 'id')))
journal_pairs <- as.data.table(left_join(journal_pairs, journal_years, by = c('V2' = 'id')))

# Overlap: the later of the two starts to the earlier of the two ends
journal_pairs[, overlap_start := pmax(start.x, start.y)]
journal_pairs[, overlap_end   := pmin(end.x, end.y)]
# Did the two journals coexist at all? (both active in at least one same year;
# two journals active only in 1975 did coexist)
journal_pairs[, coexisted := overlap_end >= overlap_start]
# Number of years both were active (inclusive: 1975-1975 = 1 year; 0 = never coexisted)
journal_pairs[, overlap_years := pmax(0, overlap_end - overlap_start + 1)]

# See overlaps (one row per shared participant). Numbers to be re-checked with
# the new data: the previous version undercounted overlap (same-year overlap was 0)
journal_pairs[, table(coexisted, useNA = 'always')]
journal_pairs[, prop.table(table(coexisted, useNA = 'always'))]
journal_pairs[, table(overlap_years, useNA = 'always')]

# Person-level check: for each person shared by two journals, did the person's
# OWN active years (spells from STEP 6) in the two journals overlap? This tells
# "worked on both at once" apart from "moved from one to the other". People
# without dated roles have spells equal to the journal's years (assume_full_run),
# so the difference with the journal-level result comes from dated participants.
person_pairs <- merge(part_spells, part_spells, by = 'Participant',
                      suffixes = c('.x', '.y'), allow.cartesian = TRUE)[id.x < id.y]
person_pairs[, coexisted := pmin(spell_end.x, spell_end.y) >= pmax(spell_start.x, spell_start.y)]
person_pairs[, table(coexisted, useNA = 'always')]
person_pairs[, prop.table(table(coexisted, useNA = 'always'))]
# Note: people in journals with no end year have no spell, so they are not included here

################################################################################
# PART 7: EVENT HISTORY DATA (JOURNAL-YEAR FORMAT) ----
################################################################################

# Let's turn the data into periodical-year format, covering from 1956 to 1990
periodicals[,table(is.na(end))] # journals still without an end year (no end and no issue list)
periodicals[is.na(end),table(start)] # when they started
periodicals[,table(end_inferred)] # end years inferred from the last issue (Part 1)

# Observation windows: up to 1986 (main analysis) and up to 1990. A journal that
# ends after the window is right-censored at the window's last year.
periodicals[, last_86 := pmin(end, 1986L)]
periodicals[, closing_1986 := as.integer(end <= 1986)]
periodicals[, last_90 := pmin(end, 1990L)]
periodicals[, closing_1990 := as.integer(end <= 1990)]
periodicals[!is.na(end), table(closing_1986)] # 1 = closing up to 1986, 0 = right-censored
periodicals[!is.na(end), table(closing_1990)] # 1 = closing up to 1990, 0 = right-censored

# Journals whose end year was inferred from the last issue: the last known issue
# is the last surviving evidence, not a recorded closure. Set to TRUE to treat
# them as still active (censored) in that year instead of closing.
censor_inferred_ends <- FALSE
if (censor_inferred_ends) periodicals[end_inferred == TRUE, `:=`(closing_1986 = 0L, closing_1990 = 0L)]

# How many journals lasted 5 years or more?
periodicals[,table(yearsactive)] # most journals were active barely 0 to 5 years
periodicals[yearsactive >= 5, .N]
periodicals[,mean(yearsactive >= 5,na.rm=TRUE)]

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
periodical_year_1986 <- as.data.table(
  survSplit(data = periodicals[!is.na(end)], 
            cut = 1955:1986,
            start = 'onset', end = 'last_86', event = 'closing_1986'))
periodical_year_1986[, onset_eha := onset - start]
periodical_year_1986[, last_eha  := last_86  - start]
periodical_year_1986[, closing := closing_1986]

# With truncation in 1990 (known end dates only)
periodical_year_1990 <- as.data.table(
  survSplit(data = periodicals[!is.na(end)], 
            cut = 1955:1990,
            start = 'onset', end = 'last_90', event = 'closing_1990'))
periodical_year_1990[, onset_eha := onset - start]
periodical_year_1990[, last_eha  := last_90  - start]
periodical_year_1990[, closing := closing_1990]

# Type of event, for competing-risks analysis: in the year a journal ends within
# the observation window, the event is 'closed' or 'transformed' (end_type);
# all other journal-years are 'censored'.
#  - event        : censored / closed / transformed (competing risks)
#  - closing_only : 1 only for closures; transformation counts as censoring
#                   (hazard of closing without successor)
#  - closing      : 1 for any ending, as before
periodical_year_1986[, event := factor(fifelse(closing == 1, end_type, 'censored'),
                                       levels = c('censored', 'closed', 'transformed'))]
periodical_year_1986[, closing_only := as.integer(event == 'closed')]
periodical_year_1990[, event := factor(fifelse(closing == 1, end_type, 'censored'),
                                       levels = c('censored', 'closed', 'transformed'))]
periodical_year_1990[, closing_only := as.integer(event == 'closed')]
periodical_year_1986[, table(event)]
periodical_year_1990[, table(event)]

##############

# Add time-varying information on number of participants
periodical_year_1986 <- add_participants_time_varying(periodical_year_1986, "last_86", part_spells)
periodical_year_1990 <- add_participants_time_varying(periodical_year_1990, "last_90", part_spells)

periodical_year_1986[, table(participants_time_varying, useNA = "always")]
# Send zero participants to NAs
periodical_year_1986[participants_time_varying == 0, participants_time_varying := NA] 
periodical_year_1990[participants_time_varying == 0, participants_time_varying := NA] 

# Manual correction: in 1971, S. Kovalev was not active at the Chronicle
chronicle_id <- 'journ_khronika-tekushchikh-sobytii'
stopifnot(chronicle_id %in% periodicals$id)
periodical_year_1986[id == chronicle_id & last_86 == 1971, participants_time_varying := participants_time_varying - 1]
periodical_year_1990[id == chronicle_id & last_90 == 1971, participants_time_varying := participants_time_varying - 1]

# Sanity check: for a journal where every participant is fully resolved, the max of
# participants_time_varying across its active years should equal the static
# `participants` count; mismatches below are exactly the journals affected by
# the "issue-based, not at start, timing unknown" exclusion -- expected,
# not a bug, but worth knowing the scope of
check <- periodical_year_1986[, .(max_tv = max(participants_time_varying, na.rm = TRUE)), by = id]
check <- merge(check, periodicals[, .(id, participants)], by = "id")
check[max_tv != participants]

# And create categorical version of the time-varying dimension

# Create categorical version of participants at start 
periodical_year_1986[,participants_time_varying_cat := cut(participants_time_varying,c(0,2,4,periodical_year_1986[,max(participants_time_varying,na.rm=TRUE)]),right=TRUE)]
periodical_year_1986[is.na(participants_time_varying_cat), participants_time_varying_cat := 'Unknown']
periodical_year_1986[,participants_time_varying_cat := factor(participants_time_varying_cat,labels=c('1-2 participants','3-4 participants',
                                                                                                     '5+ participants','Unknown'))]
# Compare again to all participants
periodical_year_1986[,table(participants_cat, participants_time_varying_cat, useNA = 'always')]
periodical_year_1986[,table(participants_at_start_cat, participants_time_varying_cat, useNA = 'always')]

# The same for the time window 1956-1990
periodical_year_1990[,participants_time_varying_cat := cut(participants_time_varying,c(0,2,4,periodical_year_1990[,max(participants_time_varying,na.rm=TRUE)]),right=TRUE)]
periodical_year_1990[is.na(participants_time_varying_cat), participants_time_varying_cat := 'Unknown']
periodical_year_1990[,participants_time_varying_cat := factor(participants_time_varying_cat,labels=c('1-2 participants','3-4 participants',
                                                                                                     '5+ participants','Unknown'))]
# Compare again to all participants
periodical_year_1990[,table(participants_cat, participants_time_varying_cat, useNA = 'always')]
periodical_year_1990[,table(participants_at_start_cat, participants_time_varying_cat, useNA = 'always')]

# Visualize the evolution for journals with time-varying participants (vs total)
journ_dated <- parts_only[role_tenure_type %in% c('dated_range','issue_dated'), unique(journal_id)]
ref_lines <- periodical_year_1990[id %in% journ_dated][!duplicated(id)]

tiff(filename = "figures/Fig_participants_time_varying.tiff",
     width = 32, height = 20, units = "cm",
     compression = "lzw", bg = "white", res = 1000)
ggplot(data = periodical_year_1990[id %in% journ_dated],
       aes(x = last_90, y = participants_time_varying, color = title)) +
  geom_hline(data = ref_lines,
             aes(yintercept = participants, color = title),
             linetype = 'dashed') +
  geom_line(alpha = 0.5) + geom_point() +
  facet_wrap(~title, ncol = 6, scales = 'fixed') +
  labs(x = 'Year', y = 'Number of participants', color = 'Journal') +
  theme_paper + theme(legend.position = 'none')
dev.off()

################################################################################
# PART 7b: ROBUSTNESS CHECK -- TRANSFORMED JOURNALS MERGED INTO SINGLE ENTITIES ----
################################################################################

# A journal and its successors (Part 5) are treated as ONE entity. Entities are
# the connected components of the predecessor -> successor links, so chains
# (A -> B -> C), splits (A -> B and C) and mergers (A and B -> C) each become a
# single entity. Journals that were not transformed and are nobody's successor
# are entities of one journal, unchanged.
# Rules for building the entity:
#  - Identity and descriptors (id, title, city, geography, subjects): those of
#    the NEWEST member (latest start; ties broken by latest end).
#  - Timing: the entity is born when its OLDEST member starts (start, onset,
#    cohort) and ends when its LAST member ends (end, end_inferred). If a member
#    has no end year, the entity's end is unknown too (NA), as for any journal
#    without an end year.
#  - Ending: the internal transformations disappear, so an entity can only be
#    'closed' (or have 'no end year').
#  - Team (participants, editors, women, Jews, non-Russians, prior samizdat,
#    participants at start, time-varying participants): recomputed over the
#    people of ALL members, each person counted once. A person who moved from A
#    to B is one member of the entity, and moving from A to B is no longer
#    'prior samizdat experience'.

# 1) Build the entities ----
succ_links <- periodicals[end_type == 'transformed',
                          .(to = unlist(str_split(successors, '\\|'))), by = .(from = id)]
succ_graph <- graph_from_data_frame(succ_links, directed = FALSE)
entity_map <- data.table(id = V(succ_graph)$name, comp = components(succ_graph)$membership)
entity_map <- merge(entity_map, periodicals[, .(id, title, start, end)], by = 'id')
setorder(entity_map, comp, -start, -end, id, na.last = TRUE) # newest member first
entity_map[, `:=`(entity_id = first(id), entity_size = .N), by = comp]
entity_map <- rbind(entity_map[, .(id, entity_id, entity_size)],
                    periodicals[!id %in% entity_map$id, .(id, entity_id = id, entity_size = 1L)])
stopifnot(uniqueN(entity_map$id) == nrow(periodicals))
rm(succ_links, succ_graph)

# How many entities, and how big? Large clusters would mean the chain links
# journals that have little to do with each other: check them by eye
entity_map[, .(journals = .N), by = entity_size][order(entity_size)]
merge(entity_map[entity_size > 1], periodicals[, .(id, title, start, end, end_type, successors)],
      by = 'id')[order(entity_id, start), .(entity_id, title, start, end, end_type, successors)]

# 2) Journal-level data, one row per entity ----
member_data <- merge(periodicals, entity_map, by = 'id')
entity_timing <- member_data[, .(
  start        = min(start),
  end          = if (anyNA(end)) NA_integer_ else max(end),
  end_inferred = if (anyNA(end)) FALSE else any(end_inferred[end == max(end)]),
  members      = paste(id[order(start)], collapse = '|'),
  member_titles = paste(title[order(start)], collapse = ' -> ')
), by = entity_id]

# Start from the newest member's row (all descriptors), then replace timing and team
team_cols <- c('female_count','jewish_count','nonrussian_count','women','jews','nonrussians',
               'prev_samizdat','editors','participants','editors_cat','participants_cat',
               'participants_at_start','participants_at_start_cat')
periodicals_entities <- member_data[id == entity_id]
periodicals_entities[, c('start','end','end_inferred', intersect(team_cols, names(periodicals_entities))) := NULL]
periodicals_entities <- merge(periodicals_entities, entity_timing, by = 'entity_id')
periodicals_entities[, id := entity_id]
rm(entity_timing)

# Timing variables (as in Part 3)
periodicals_entities[, yearsactive := end - start]
periodicals_entities[, cohort := cut(start, c(1955,1966,1976,1986), right = TRUE)]
periodicals_entities[, cohort := factor(cohort, labels = c('1956-1966','1967-1976','1977-1986'))]
periodicals_entities[, end_type := fifelse(is.na(end), 'no end year', 'closed')]
periodicals_entities[, c('successors', 'predecessors', 'successor') := NULL]

# First year in which the entity carries on as a successor: the start of its
# earliest member that is the successor of another member (NA if none)
successor_since <- member_data[successor == 'Successor', .(successor_since = min(start)), by = .(id = entity_id)]
periodicals_entities <- merge(periodicals_entities, successor_since, by = 'id', all.x = TRUE)
rm(successor_since)

# Size categories (1-2, 3-4, 5+, Unknown), as in Parts 3 and 4
size_cat <- function(x, unit) {
  lev <- c(paste(c('1-2','3-4','5+'), unit), 'Unknown')
  factor(fcase(is.na(x) | x == 0, 'Unknown', x <= 2, lev[1], x <= 4, lev[2], default = lev[3]), levels = lev)
}

# Team variables over all members' people (as in Parts 3 and 5)
people_ent <- merge(participants[!is.na(Participant)], entity_map[, .(id, entity_id)],
                    by.x = 'journal_id', by.y = 'id')
team_ent <- unique(people_ent, by = c('entity_id', 'Participant'))[, .(
  editors          = uniqueN(Participant[editor == 1]),
  participants     = uniqueN(Participant),
  female_count     = sum(sex == 'f', na.rm = TRUE),
  jewish_count     = sum(ethnicity == 'Jewish', na.rm = TRUE),
  nonrussian_count = sum(!is.na(ethnicity) & !(ethnicity %in% c('Russian','Jewish')))
), by = .(id = entity_id)]
team_ent[editors == 0, editors := NA_integer_]
periodicals_entities <- merge(periodicals_entities, team_ent, by = 'id', all.x = TRUE)
periodicals_entities[, women := factor(fifelse(!is.na(female_count) & female_count > 0, 'Women', 'Else'),
                                       levels = c('Else','Women'))]
periodicals_entities[, jews := factor(fifelse(!is.na(jewish_count) & jewish_count > 0, 'Jews', 'Else'),
                                      levels = c('Else','Jews'))]
periodicals_entities[, nonrussians := factor(fifelse(!is.na(nonrussian_count) & nonrussian_count > 0,
                                                     'Non-russians', 'Else'), levels = c('Else','Non-russians'))]
periodicals_entities[, editors_cat := size_cat(editors, 'editors')]
periodicals_entities[, participants_cat := size_cat(participants, 'participants')]
rm(people_ent, team_ent)

# Prior samizdat (as in Part 5): someone who had joined ANOTHER entity before
# joining this one. Each person joins an entity when they first join any member.
own_start_ent <- merge(own_start, entity_map[, .(id, entity_id)], by.x = 'journal_id', by.y = 'id')
own_start_ent <- own_start_ent[, .(own_start = suppressWarnings(min(own_start, na.rm = TRUE))),
                               by = .(Participant, entity_id)]
own_start_ent[is.infinite(own_start), own_start := NA_integer_]
pairs_ent <- merge(own_start_ent, own_start_ent, by = 'Participant', suffixes = c('', '_other'),
                   allow.cartesian = TRUE)[entity_id != entity_id_other]
prev_ent <- pairs_ent[own_start_other < own_start, unique(entity_id)]
periodicals_entities[, prev_samizdat := factor(fifelse(id %in% prev_ent, 'Prior samizdat', 'No prior samizdat'),
                                               levels = c('No prior samizdat','Prior samizdat'))]
rm(own_start_ent, pairs_ent, prev_ent)

# Participants at start (as in Part 4): people present at the founding of the
# member(s) that started in the entity's start year
start_ent <- merge(parts_only[at_start == TRUE], entity_map[, .(id, entity_id)],
                   by.x = 'journal_id', by.y = 'id')
start_ent <- merge(start_ent, periodicals_entities[, .(entity_id = id, entity_start = start)], by = 'entity_id')
start_ent <- start_ent[start == entity_start, .(participants_at_start = uniqueN(Participant)), by = .(id = entity_id)]
periodicals_entities <- merge(periodicals_entities, start_ent, by = 'id', all.x = TRUE)
periodicals_entities[, participants_at_start_cat := size_cat(participants_at_start, 'participants')]
rm(start_ent)

# Compare with the journal-level data
periodicals[, table(end_type, useNA = 'always')]
periodicals_entities[, table(end_type, useNA = 'always')]
periodicals_entities[entity_size > 1, .(id, member_titles, start, end, yearsactive, participants, prev_samizdat)]

# 3) Entity-year data (as in Part 7) ----
periodicals_entities[, last_86 := pmin(end, 1986L)]
periodicals_entities[, closing_1986 := as.integer(end <= 1986)]
periodicals_entities[, last_90 := pmin(end, 1990L)]
periodicals_entities[, closing_1990 := as.integer(end <= 1990)]
if (censor_inferred_ends) periodicals_entities[end_inferred == TRUE, `:=`(closing_1986 = 0L, closing_1990 = 0L)]
periodicals_entities[, onset := start - 1]

# Each member's spells now belong to the entity. They are kept separate (not
# joined into one), so a person who left A in 1975 and joined B in 1977 is not
# counted in 1976; someone active in two members in the same year counts once.
part_spells_ent <- merge(part_spells, entity_map[, .(id, entity_id)], by = 'id')
part_spells_ent[, id := entity_id][, entity_id := NULL]

# Years in which at least one member of the entity was active (from each
# member's start to its end year). When a successor started some years after
# its predecessor ended, the years in between are gaps: no member was active,
# so the entity is not at risk and those entity-years are dropped below.
entity_active <- merge(periodicals[!is.na(start) & !is.na(end), .(id, start, end)],
                       entity_map[, .(id, entity_id)], by = 'id')[
                         , .(year = start:end), by = .(entity_id, id)]
entity_active <- unique(entity_active[, .(id = entity_id, year)])
# Entities with gaps, and how many years without any active member
entity_gaps <- periodicals_entities[!is.na(end), .(id, member_titles, start, end)][
  entity_active[, .(active_years = .N), by = id], on = 'id', nomatch = NULL][
    , gap_years := (end - start + 1) - active_years][gap_years > 0]
entity_gaps

make_entity_panel <- function(last_col, event_col, last_year) {
  panel <- as.data.table(survSplit(data = periodicals_entities[!is.na(end)], cut = 1955:last_year,
                                   start = 'onset', end = last_col, event = event_col))
  # Drop the gap years (no member active). The event is never lost: the year an
  # entity ends is the end year of one of its members
  panel <- panel[paste(id, get(last_col)) %in% entity_active[, paste(id, year)]]
  panel[, onset_eha := onset - start]
  panel[, last_eha  := get(last_col) - start]
  panel[, closing := get(event_col)]
  panel[, event := factor(fifelse(closing == 1, end_type, 'censored'),
                          levels = c('censored', 'closed', 'transformed'))] # no transformations left
  panel[, closing_only := as.integer(event == 'closed')]
  # Time-varying: has the entity already been transformed by this year?
  panel[, successor_phase := factor(fifelse(!is.na(successor_since) & get(last_col) >= successor_since,
                                            'Successor', 'Original'), levels = c('Original', 'Successor'))]
  panel <- add_participants_time_varying(panel, last_col, part_spells_ent)
  panel[participants_time_varying == 0, participants_time_varying := NA]
  # Manual correction (Part 7): S. Kovalev was not active at the Chronicle in 1971
  chronicle_entity <- entity_map[id == chronicle_id, entity_id]
  panel[id == chronicle_entity & get(last_col) == 1971, participants_time_varying := participants_time_varying - 1]
  panel[, participants_time_varying_cat := size_cat(participants_time_varying, 'participants')]
  panel[]
}
periodical_year_1986_entities <- make_entity_panel('last_86', 'closing_1986', 1986)
periodical_year_1990_entities <- make_entity_panel('last_90', 'closing_1990', 1990)
rm(part_spells_ent, member_data, entity_active)

# Entity-years in the original form and after a transformation, and how the
# successor phase relates to prior samizdat experience from OTHER entities
periodical_year_1986_entities[, table(successor_phase, prev_samizdat)]

# Compare events: the 'transformed' endings disappear, each into its entity
periodical_year_1986[, table(event)]
periodical_year_1986_entities[, table(event)]
periodical_year_1990[, table(event)]
periodical_year_1990_entities[, table(event)]
# Number of units and of unit-years
c(journals = uniqueN(periodical_year_1986$id), entities = uniqueN(periodical_year_1986_entities$id))
c(journal_years = nrow(periodical_year_1986), entity_years = nrow(periodical_year_1986_entities))


################################################################################
# PART 8: SURVIVAL CURVES ----
################################################################################

# 8.1 Kaplan-Meier curves ----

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

tiff(filename = "figures/Fig_survival_overview.tiff", width=24, height=26, units = "cm", 
     compression = "lzw", bg = "white", res = 1000)
ggarrange(left,right,ncol=2)
dev.off()

# 8.2 Cumulative incidence of closure and transformation (competing risks) ----

# With two kinds of ending, 1 - Kaplan-Meier overstates the probability of
# closing. The Aalen-Johansen estimator gives, for each journal age, the
# probability of having closed and of having been transformed.
fit_cr <- survfit(Surv(onset_eha, last_eha, event) ~ 1, data = periodical_year_1986, id = id)
summary(fit_cr, times = 0:10)
cif <- data.table(time        = fit_cr$time,
                  Closed      = fit_cr$pstate[, which(fit_cr$states == 'closed')],
                  Transformed = fit_cr$pstate[, which(fit_cr$states == 'transformed')])
cif <- melt(cif, id.vars = 'time', variable.name = 'ending', value.name = 'probability')

tiff(filename = "figures/Fig_cumulative_incidence.tiff", width = 16, height = 11, units = "cm",
     compression = "lzw", bg = "white", res = 1000)
ggplot(cif, aes(time, probability, linetype = ending)) +
  geom_step() +
  scale_y_continuous(labels = percent_format(scale = 100), limits = c(0, 1)) +
  labs(x = 'Journal age (in years)', y = 'Cumulative probability', linetype = NULL) +
  theme(legend.position = 'top')
dev.off()

# 8.3 Survival curves by geography, cohort, subject, participants ----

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
    scale_linetype_manual(values = setNames(ifelse(group_levels == 'Unknown', 'dashed', 'solid'), group_levels)) +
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
# Variables in the order they enter the Cox models in script (4): subjects,
# participants, location, team composition, prior samizdat. Each variable with
# the order of its curves in the legend
pyd <- periodical_year_1986
km_vars <- list(
  politics         = rev(levels(pyd$politics)),
  minorities       = rev(levels(pyd$minorities)),
  culture          = rev(levels(pyd$culture)),
  religion         = rev(levels(pyd$religion)),
  music            = rev(levels(pyd$music)),
  participants_cat = rev(levels(pyd$participants_cat))[c(2:4,1)],
  leningrad        = rev(levels(pyd$leningrad)),
  moscow           = rev(levels(pyd$moscow)),
  multicity        = rev(levels(pyd$multicity)),
  women            = rev(levels(pyd$women)),
  jews             = rev(levels(pyd$jews)),
  nonrussians      = rev(levels(pyd$nonrussians)),
  prev_samizdat    = rev(levels(pyd$prev_samizdat))
)
rm(pyd)
group_vars        <- names(km_vars)
group_levels_list <- unname(km_vars)
color_palettes <- rep('Blues',length(group_vars))

# Grid of 3 rows x 5 columns, one row per block of variables: subjects (A-E);
# participants and location (F-I); women, Jews, non-Russians and prior samizdat
# (J-M). The last slot of rows 2 and 3 is left empty
layout_pos <- c(1:5, 6:9, NA, 10:13, NA)   # panel shown in each of the 15 slots
first_col  <- c(1, 6, 10)                  # panels in the first column (y label)
bottom     <- c(5, 10:13)                  # lowest panel of each column (x label)

# Loop through group variables to fit models and generate plots
plots <- list()
for (i in seq_along(group_vars)) {
  hazarddata <- fit_survival_model(group_vars[i],periodical_year_1986)
  plots[[i]] <- generate_plot(hazarddata, group_levels_list[[i]], color_palettes[i],
                              xlabel = ifelse(i %in% bottom, 'Journal age (in years)', ''),
                              ylabel = ifelse(i %in% first_col, 'Survival probability', ''))
}

# Visualize (NULL = empty slot)
slots       <- lapply(layout_pos, function(k) if (is.na(k)) NULL else plots[[k]])
slot_labels <- ifelse(is.na(layout_pos), '', LETTERS[layout_pos])
tiff(filename = "figures/Fig_kaplan_meier_curves.tiff", width = 32, height = 20, units = "cm", 
     compression = "lzw", bg = "white", res = 1000)
ggarrange(plotlist = slots, labels = slot_labels, nrow = 3, ncol = 5)
dev.off()

################################################################################

# Remove unnecessary objects
rm(list=setdiff(ls(), c("periodicals_details","periodicals",
                        "periodical_year_whole","periodical_year_1986","periodical_year_1990",
                        "periodicals_entities","periodical_year_1986_entities","periodical_year_1990_entities","entity_map",
                        "cities","journal_participants","repression",
                        "participants","bip_graph","journal_graph",
                        "issues","copies")))

# Save image
save.image('data/data5_samizdat_periodicals.RData')

################################################################################