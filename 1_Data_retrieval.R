################################################################################
## SAMIZDAT PROJECT
## (1) DATA RETRIEVAL
## R script written by Jose Luis Estevez (University of Helsinki)
## Date: Jan 10th, 2025
################################################################################

# R PACKAGES REQUIRED
library(tidyverse) # for data wrangling
library(rvest) # for web data scrapping

# Clean the environment
rm(list = ls())

################################################################################

# DATA SCRAPING ----

# Step 1: List of the URL sites where all periodicals listed
urls <- list()
for(i in 0:30){
  urls[[i+1]] <- paste('https://samizdat.library.utoronto.ca/samizdat-periodicals?page=',i,sep='')
}

# Step 2: Extract URLs of the titles within each page
# Define a function to scrape hyperlinks from a single page
scrape_hyperlinks <- function(page_url) {
  # Read the HTML of the page
  page <- read_html(page_url)
  # Extract hyperlinks
  links <- page %>%
    html_element("main") %>%       # Target the <main> element or equivalent container
    html_elements("a") %>%         # Select all <a> tags
    html_attr("href") %>%          # Get the 'href' attribute
    # Filter links starting with "/content/" or "/periodicals/" or "/node/"
    grep("^/(content|periodicals|node)/", ., value = TRUE) %>%  
    paste0("https://samizdat.library.utoronto.ca", .)  # Convert to full URL
  return(links)
}

# Apply function to all URL sites to get the URLs of the periodicals
urls_periodicals <- lapply(urls,scrape_hyperlinks)
urls_periodicals <- unlist(urls_periodicals)
urls_periodicals <- unique(urls_periodicals)

# Step 3: Scrape details of each periodical (title, years, etc)
# Define a function to scrape details from a periodical page
scrape_periodical_details <- function(periodical_url) {
  # Read the HTML of the page
  page <- read_html(periodical_url)
  
  # Extract the title (adjust selector if needed)
  title <- page %>%
    html_element("h1") %>%  # Assume the title is in an <h1> tag
    html_text(trim = TRUE)
  # Extract Title Cyrillic
  title_cyrillic <- page %>%
    html_elements(xpath = "//*[contains(text(), 'Title Cyrillic:')]/following-sibling::*") %>%
    .[1] %>%  # Select the first match (only the first Title Cyrillic)
    html_text(trim = TRUE)
  # Extract Start Year
  start_year <- page %>%
    html_elements(xpath = "//*[contains(text(), 'Start Year:')]/following-sibling::*") %>%
    html_text(trim = TRUE)
  # Extract End Year
  end_year <- page %>%
    html_elements(xpath = "//*[contains(text(), 'End Year:')]/following-sibling::*") %>%
    html_text(trim = TRUE)
  # Extract City(s)
  city <- page %>%
    html_elements(xpath = "//*[contains(text(), 'City(s):')]/following-sibling::*") %>%
    html_text(trim = TRUE)
  # Extract Country
  country <- page %>%
    html_elements(xpath = "//*[contains(text(), 'Country:')]/following-sibling::*") %>%
    html_text(trim = TRUE)
  # Extract Language(s)
  language <- page %>%
    html_elements(xpath = "//*[contains(text(), 'Language(s):')]/following-sibling::*") %>%
    html_text(trim = TRUE)
  # Extract Subject
  subject <- page %>%
    html_elements(xpath = "//*[contains(text(), 'Subject:')]/following-sibling::*") %>%
    html_text(trim = TRUE)
  # Extract Notes (inside fieldset with class 'group-notes')
  notes <- page %>%
    html_element("fieldset.group-notes") %>%  # Target the fieldset with class 'group-notes'
    html_text2()  # Extract and trim the text content
  # Try to extract the table of editors if it exists
  editors_table <- tryCatch({
    page %>%
      html_element("table") %>%  # Locate the first table (adjust selector if necessary)
      html_table()               # Convert the table to a data frame
  }, error = function(e) {
    # Return NULL if no table is found or an error occurs
    return(NULL)
  })
  
  # Return the extracted information as a list
  return(list(
    title = title,
    title_cyrillic = title_cyrillic,
    start = start_year,
    end = end_year,
    city = city,
    country = country,
    language = language,
    subject = subject,
    notes = notes,
    editors = editors_table
    ))
}

# Apply to all periodicals URLs
periodicals_details <- lapply(urls_periodicals,scrape_periodical_details)

################################################################################

# Remove unnecesary objects
rm(list=setdiff(ls(), c("periodicals_details"))) # remove unnecessary objects

# Save image
save.image('data/data1_samizdat_periodicals.RData')

################################################################################