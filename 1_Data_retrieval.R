################################################################################
## SAMIZDAT PROJECT
## (1) DATA RETRIEVAL
## R script written by Jose Luis Estevez (University of Helsinki)
## Date: Nov 21st, 2026
################################################################################

# R PACKAGES REQUIRED
library(tidyverse) # for data wrangling
library(rvest)     # for web scraping

# Clean the environment
rm(list = ls())

################################################################################

# SETTINGS ----

base_url      <- 'https://samizdat.library.utoronto.ca'
data_dir      <- 'data'
cache_dir     <- file.path(data_dir, 'raw_html')
pause_seconds <- 1      # pause between requests
max_tries     <- 3      # attempts per page before giving up
scrape_issues <- TRUE   # set to FALSE to skip the (long) issue-level step

dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

# Identify the scraper to the server
options(HTTPUserAgent = 'Samizdat research project, University of Helsinki (contact: jose.estevez@helsinki.fi)')

################################################################################

# HELPER FUNCTIONS ----

# File in the cache that corresponds to a URL
url_to_file <- function(url) {
  name <- sub(paste0('^', base_url, '/?'), '', url)
  name <- gsub('[^A-Za-z0-9_-]+', '_', name)
  file.path(cache_dir, paste0(name, '.html'))
}

# Download a page (or read it from the cache) and parse it.
# Returns NULL if the page could not be retrieved.
fetch_page <- function(url) {
  file <- url_to_file(url)
  if (!file.exists(file) || file.size(file) == 0) {
    ok <- FALSE
    for (i in seq_len(max_tries)) {
      Sys.sleep(pause_seconds * i) # wait longer after each failed attempt
      ok <- tryCatch({
        download.file(url, file, quiet = TRUE, mode = 'wb')
        TRUE
      },
      error   = function(e) FALSE,
      warning = function(w) FALSE)  # e.g. HTTP 404 / 500
      if (ok) break
    }
    if (!ok) {
      if (file.exists(file)) file.remove(file)
      message('  FAILED: ', url)
      return(NULL)
    }
  }
  read_html(file, encoding = 'UTF-8')
}

# Date on which the cached copy of a page was downloaded
download_date <- function(url) as.Date(file.mtime(url_to_file(url)))

# Clean a vector of values: squish spaces, drop empties and duplicates,
# join multiple values with "|", and return NA when nothing is left
collapse_values <- function(x) {
  x <- str_squish(x)
  x <- unique(x[!is.na(x) & x != ''])
  if (length(x) == 0) NA_character_ else paste(x, collapse = '|')
}

# Split the text of a field into its separate values. The values of a field
# are separated by line breaks, so split on those BEFORE squishing spaces
# (otherwise "Moscow\nLeningrad" would become "Moscow Leningrad")
split_values <- function(node) {
  parts <- str_split(html_text2(node), '\n')[[1]]
  if (sum(str_squish(parts) != '') <= 1) {
    # Fallback: line breaks in the raw HTML source (the original method)
    parts <- str_split(html_text(node), '\n')[[1]]
  }
  parts
}

# Extract the value of a labelled field, e.g. get_field(page, 'Start Year:').
# - Matches labels that START with the text, so 'Year:' does not pick up
#   'Start Year:', and words inside the notes are not mistaken for labels.
# - Takes only the element right after the label (not all following siblings).
# - Keeps every value of multi-valued fields (e.g. several subjects or
#   cities), separated by "|" (e.g. "Moscow|Leningrad").
# - Returns NA (not character(0)) when the field does not exist.
get_field <- function(page, label) {
  xp  <- sprintf("//*[starts-with(normalize-space(text()), '%s')]", label)
  lab <- html_element(page, xpath = xp)
  if (inherits(lab, 'xml_missing')) return(NA_character_)
  val <- html_element(lab, xpath = 'following-sibling::*[1]')
  if (inherits(val, 'xml_missing')) {
    # Fallback for markup like <strong>Label:</strong> value
    val <- html_element(lab, xpath = 'following-sibling::text()[1]')
    if (inherits(val, 'xml_missing')) return(NA_character_)
    return(collapse_values(str_split(html_text(val), '\n')[[1]]))
  }
  # Drupal usually wraps each value in its own element
  items <- html_elements(val, '.field-item, .field__item')
  if (length(items) > 0) collapse_values(unlist(map(items, split_values)))
  else collapse_values(split_values(val))
}

# First 4-digit year in a string, as an integer
first_year <- function(x) as.integer(str_extract(x, '\\b(1[89]|20)\\d{2}\\b'))

################################################################################

# STEP 1: LIST OF PERIODICAL URLS ----
# Walk through the listing pages until one comes back empty, instead of
# hard-coding the number of pages (it was 31 in Nov 2026: page=0 to page=30).

scrape_hyperlinks <- function(page_url) {
  page <- fetch_page(page_url)
  if (is.null(page)) return(NA_character_)  # NA = download failed
  page %>%
    html_element('main') %>%
    html_elements('a') %>%
    html_attr('href') %>%
    url_absolute(base_url) %>%             # handles relative and absolute links
    str_subset(paste0('^', base_url, '/(content|periodicals|node)/')) %>%
    str_remove('[?#].*$') %>%
    unique()
}

urls_periodicals <- character()
failed_listing   <- character()
page_n <- 0
repeat {
  listing_url <- paste0(base_url, '/samizdat-periodicals?page=', page_n)
  message('Listing page ', page_n)
  links <- scrape_hyperlinks(listing_url)
  if (length(links) == 1 && is.na(links)) {
    failed_listing <- c(failed_listing, listing_url)
    # Several failures in a row: the site is probably down or blocking us
    if (length(failed_listing) >= 3 &&
        all(paste0(base_url, '/samizdat-periodicals?page=', page_n - 0:2) %in% failed_listing))
      stop('Three listing pages in a row could not be downloaded. ',
           'Check your connection or whether the site is up, then re-run.')
  } else if (length(links) == 0) {
    break # empty page: we have gone past the last one
  } else {
    urls_periodicals <- c(urls_periodicals, links)
  }
  page_n <- page_n + 1
  if (page_n > 200) break # safety stop
}
if (length(urls_periodicals) == 0) stop('No periodical links found: the site layout may have changed.')
urls_periodicals <- unique(urls_periodicals)
message(length(urls_periodicals), ' periodicals found on ', page_n, ' listing pages')

################################################################################

# STEP 2: DETAILS OF EACH PERIODICAL ----

# Participants table, keeping the link to each person's page
# (useful later for building co-participation networks)
scrape_participants <- function(page, periodical_url) {
  tbl <- html_element(page, xpath = "//table[.//th[contains(normalize-space(.), 'Participant')]]")
  if (inherits(tbl, 'xml_missing')) return(NULL)
  rows <- html_elements(tbl, 'tbody tr')
  if (length(rows) == 0) return(NULL)
  map_dfr(rows, function(row) {
    cells <- html_elements(row, 'td')
    cell_text <- function(i) if (length(cells) >= i) collapse_values(html_text2(cells[[i]])) else NA_character_
    person_link <- if (length(cells) >= 1) html_element(cells[[1]], 'a') else NULL
    tibble(
      periodical_url = periodical_url,
      participant    = cell_text(1),
      person_url     = if (is.null(person_link) || inherits(person_link, 'xml_missing')) NA_character_
      else url_absolute(html_attr(person_link, 'href'), base_url),
      role           = cell_text(2),
      role_second_language = cell_text(3)
    )
  }) %>%
    filter(!is.na(participant))
}

# Links to the individual issues of a periodical. Issue pages have URLs of
# the form /content/<periodical-slug>-<year>-no-<n>, and link text like
# "KHRONIKA TEKUSHCHIKH SOBYTII 1969 no. 6".
scrape_issue_links <- function(page, periodical_url) {
  slug  <- basename(periodical_url)
  links <- html_elements(page, 'a')
  tibble(
    issue_url   = url_absolute(html_attr(links, 'href'), base_url),
    issue_label = str_squish(html_text2(links))
  ) %>%
    filter(!is.na(issue_url),
           startsWith(issue_url, paste0(base_url, '/content/', slug, '-')),
           !str_detect(issue_url, '[?#]'),
           str_detect(issue_label, '\\b(1[89]|20)\\d{2}\\b|no\\.')) %>%
    distinct(issue_url, .keep_all = TRUE) %>%
    mutate(periodical_url = periodical_url, .before = 1)
}

scrape_periodical_details <- function(periodical_url) {
  page <- fetch_page(periodical_url)
  if (is.null(page)) return(list(url = periodical_url, failed = TRUE))
  
  participants <- scrape_participants(page, periodical_url)
  
  list(
    url                = periodical_url,
    failed             = FALSE,
    downloaded_on      = download_date(periodical_url),
    title              = page %>% html_element('h1') %>% html_text(trim = TRUE),
    title_cyrillic     = get_field(page, 'Title Cyrillic:'),
    alt_title          = get_field(page, 'Alt. Title'),
    start              = get_field(page, 'Start Year:'),
    end                = get_field(page, 'End Year:'),
    city               = get_field(page, 'City(s):'),
    country            = get_field(page, 'Country:'),
    language           = get_field(page, 'Language(s):'),
    subject            = get_field(page, 'Subject:'),
    physical_description = get_field(page, 'Physical Description:'),
    creation_notes     = get_field(page, 'Creation Notes:'),
    holding_notes      = get_field(page, 'Institutional Holding Notes:'),
    sources            = get_field(page, 'Sources:'),
    notes              = page %>% html_element('fieldset.group-notes') %>% html_text2(),
    # 'editors' kept with the same name and shape as before (a data frame or NULL)
    editors            = if (is.null(participants)) NULL else
      select(participants, participant, role, role_second_language),
    participants       = participants,
    issue_links        = scrape_issue_links(page, periodical_url)
  )
}

message('Scraping ', length(urls_periodicals), ' periodical pages...')
periodicals_details <- map(urls_periodicals, scrape_periodical_details, .progress = TRUE)

# One row per periodical
periodicals <- periodicals_details %>%
  keep(~ !isTRUE(.x$failed)) %>%
  map_dfr(~ as_tibble(discard(.x, ~ is.null(.x) || is.data.frame(.x)))) %>%
  select(-failed) %>%
  mutate(
    # Notes: 'notes' still contains the raw text of the notes block, as before
    start_year   = first_year(start),
    end_year     = first_year(end),
    # A missing end year does NOT mean the periodical ended in its start year:
    # it is open-ended or unknown, i.e. right-censored in survival terms.
    end_recorded = !is.na(end_year),
    n_issues_listed = map_int(url, function(u) {
      d <- periodicals_details[[match(u, urls_periodicals)]]
      if (is.null(d$issue_links)) 0L else nrow(d$issue_links)
    })
  )

participants <- periodicals_details %>% map('participants') %>% compact() %>% bind_rows()
issue_links  <- periodicals_details %>% map('issue_links')  %>% compact() %>% bind_rows()

################################################################################

# STEP 3: ISSUE-LEVEL DATA ----
# Each issue page has: Periodical, Designation Statement (the original wording,
# usually with the exact date), Year, # (number), Pages, Month, and a table of
# surviving copies (archive, local ID, generation, medium, pages).
# Note: Month and the date in the Designation Statement can disagree; both are kept.

scrape_issue <- function(issue_url) {
  page <- fetch_page(issue_url)
  if (is.null(page)) return(NULL)
  
  issue <- tibble(
    issue_url     = issue_url,
    downloaded_on = download_date(issue_url),
    issue_title   = page %>% html_element('h1') %>% html_text(trim = TRUE),
    designation   = get_field(page, 'Designation Statement:'),
    year          = get_field(page, 'Year:'),
    number        = get_field(page, '#:'),
    volume        = get_field(page, 'Volume:'),
    month         = get_field(page, 'Month:'),
    day           = get_field(page, 'Day:'),
    pages         = get_field(page, 'Pages:')
  )
  
  copies_tbl <- html_element(page, xpath = "//table[.//th[contains(normalize-space(.), 'Copies located')]]")
  copies <- if (inherits(copies_tbl, 'xml_missing')) NULL else {
    ct <- html_table(copies_tbl, convert = FALSE)
    names(ct) <- names(ct) %>% str_to_lower() %>% str_replace_all('[^a-z0-9]+', '_') %>% str_remove_all('^_|_$')
    ct %>%
      rename(any_of(c(archive = 'copies_located_at_archive_s'))) %>%
      mutate(across(everything(), ~ na_if(str_squish(.x), ''))) %>%
      mutate(issue_url = issue_url, .before = 1)
  }
  
  list(issue = issue, copies = copies)
}

if (scrape_issues && nrow(issue_links) > 0) {
  message('Scraping ', nrow(issue_links), ' issue pages (about ',
          round(nrow(issue_links) * (pause_seconds + 0.5) / 3600, 1),
          ' hours on the first run; cached pages are instant)...')
  issue_results <- map(issue_links$issue_url, scrape_issue, .progress = TRUE)
  
  issues <- issue_results %>% map('issue') %>% compact() %>% bind_rows() %>%
    left_join(issue_links, by = 'issue_url') %>%
    relocate(periodical_url, issue_url, issue_label) %>%
    mutate(year_num   = first_year(year),
           number_num = suppressWarnings(as.integer(str_extract(number, '\\d+'))),
           pages_num  = suppressWarnings(as.integer(str_extract(pages, '\\d+'))))
  copies <- issue_results %>% map('copies') %>% compact() %>% bind_rows()
} else {
  issues <- tibble()
  copies <- tibble()
}

################################################################################

# CHECKS ----

failed_urls <- c(
  failed_listing,
  urls_periodicals[map_lgl(periodicals_details, ~ isTRUE(.x$failed))],
  if (scrape_issues) setdiff(issue_links$issue_url, issues$issue_url) else character()
)

message('\n---- SUMMARY ----')
message('Periodicals scraped:      ', nrow(periodicals), ' of ', length(urls_periodicals))
message('  without start year:     ', sum(is.na(periodicals$start_year)))
message('  without end year:       ', sum(!periodicals$end_recorded), ' (treat as open-ended/censored)')
message('  with participants:      ', n_distinct(participants$periodical_url))
message('  with issues listed:     ', sum(periodicals$n_issues_listed > 0))
message('Participants (rows):      ', nrow(participants), ' / distinct persons: ', n_distinct(participants$person_url, na.rm = TRUE))
message('Issues scraped:           ', nrow(issues), ' of ', nrow(issue_links))
message('Copies of issues:         ', nrow(copies))
message('Failed URLs:              ', length(failed_urls))
if (length(failed_urls) > 0) message('  Re-run the script to retry them (successful pages are cached).')

# Same title appearing under two URLs would indicate duplicate pages
dups <- periodicals %>% count(title) %>% filter(n > 1)
if (nrow(dups) > 0) message('Titles appearing more than once: ', paste(dups$title, collapse = ', '))

################################################################################

# SAVE ----

# Remove unnecessary objects
rm(list = setdiff(ls(), c('periodicals_details', 'periodicals', 'participants',
                          'issues', 'copies', 'failed_urls')))

# Save image (same file name as before, so script (2) keeps working)
save.image('data/data1_samizdat_periodicals.RData')

# Plain-text copies for inspection in Excel/LibreOffice (UTF-8, Cyrillic safe)
write_excel_csv(periodicals, 'data/periodicals.csv')
write_excel_csv(participants, 'data/participants.csv')
if (nrow(issues) > 0) write_excel_csv(issues, 'data/issues.csv')
if (nrow(copies) > 0) write_excel_csv(copies, 'data/copies.csv')
writeLines(failed_urls, 'data/failed_urls.txt')

################################################################################