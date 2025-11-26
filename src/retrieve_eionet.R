## -----------------------------------------------------------
## retrieve_eionet.R
##
## Crawls the Eionet CDR “Search by obligation” interface to
## discover and download Bathing Water Directive Excel + XML
## files (including location/coord files) for all countries.
##
## Output:
##   - metadata_envelopes.csv
##   - metadata_files.csv
##   - downloaded files under DOWNLOAD_DIR
##
## -----------------------------------------------------------

library(rvest)
library(httr2)
library(xml2)
library(dplyr)
library(purrr)
library(stringr)
library(readr)
library(fs)

source('src/helpers.R')

paths <- read.csv('cfg/paths.csv')

## config ####

BASE_URL       <- "https://cdr.eionet.europa.eu"
SEARCH_URL     <- paste0(BASE_URL, "/ReportekEngine/searchdataflow")
DOWNLOAD_DIR   <- file.path(filter(paths, name == 'rawdir')$path, 'eionet')
# DOWNLOAD_DIR   <- file.path(filter(paths, name == 'rawdir')$path, 'eionet')
REQUEST_DELAY  <- 0.25                # polite pause between HTTP requests

# For initial testing, you can limit by country or year:
COUNTRY_FILTER <- NULL   # e.g. c("Lithuania", "France"); NULL = no filter
YEAR_MIN       <- NULL   # e.g. 2015
YEAR_MAX       <- NULL   # e.g. 2022

# Which Bathing Water obligations to include (by label pattern).
# These are matched against the visible <option> text.
BATHING_PATTERNS <- c(
    "Bathing Water Directive - Identification of Bathing Waters",
    "Bathing Water Directive - Identification of Bathing Waters \\(until 2019\\)",
    "Bathing Water Directive - Monitoring and Classification of Bathing Waters",
    "Bathing Water Directive - Monitoring and Classification of Bathing Waters \\(until 2019\\)",
    "Bathing Water Directive - Report"
)


## run ####

dir_create(DOWNLOAD_DIR, recurse = TRUE)

# 1) Discover obligations + form info
form_info <- get_bathing_obligations()
obligations <- form_info$obligations


# 2) For each obligation, pull all envelopes
envelope_dir <- file.path(DOWNLOAD_DIR, "metadata_envelopes.csv")

envelope_list <- list()
for(i in seq_len(nrow(obligations))){
    resp <- request(paste0(obligations$value[i], "/deliveries")) %>%
        req_perform()
    bod <- resp_body_html(resp)
    envelope_list[[i]] <- parse_deliveries_page(bod, obligations$label[i], obligations$value[i])
}

envelopes <- bind_rows(envelope_list)
envelopes <- distinct(envelopes, envelope_url, `Delivery Title`, `Period covered`,
                      .keep_all = TRUE)

if (nrow(envelopes) == 0) {
    stop("No envelopes discovered")
}

# # Normalize obvious column names a bit (they’re whatever the HTML table header uses)
# # We'll assume typical headers like "Country", "Coverage", "Period", "Status" etc.
# # Add a simple 'year' column from 'Period' if present.
# if ("Period" %in% names(envelopes)) {
#     envelopes <- envelopes %>%
#         mutate(
#             year = str_extract(Period, "\\d{4}") %>% as.integer()
#         )
# } else if ("Reporting year" %in% names(envelopes)) {
#     envelopes <- envelopes %>%
#         mutate(
#             year = str_extract(`Reporting year`, "\\d{4}") %>% as.integer()
#         )
# } else {
#     envelopes$year <- NA_integer_
# }

# Apply optional filters
if (!is.null(COUNTRY_FILTER)) {
    country_col <- intersect(c("Country", "Coverage"), names(envelopes))[1]
    if (!is.na(country_col)) {
        envelopes <- envelopes %>%
            filter(.data[[country_col]] %in% COUNTRY_FILTER)
    } else {
        warning("COUNTRY_FILTER set but no Country/Coverage column found")
    }
}

# envelopes$year <- as.numeric(substr(envelopes$`Period covered`, 1, 4))
# if (!is.null(YEAR_MIN) || !is.null(YEAR_MAX)) {
#     envelopes <- envelopes %>%
#         filter(
#             (is.null(YEAR_MIN) | is.na(year) | year >= YEAR_MIN),
#             (is.null(YEAR_MAX) | is.na(year) | year <= YEAR_MAX)
#         )
# }

message("Total envelopes after filtering: ", nrow(envelopes))

# 3) For each envelope, discover files
file_list <- purrr::map(
    seq_len(nrow(envelopes)),
    ~ parse_envelope_files(envelopes[.x, ])
)

files <- bind_rows(file_list)

# write_csv(files, file.path(DOWNLOAD_DIR, "retrieve_list.csv"))
# files <- read_csv(file.path(DOWNLOAD_DIR, "retrieve_list.csv"))

message("Total files discovered (xls/xlsx/xml/gml/GEN/GEO/PAR): ", nrow(files))
# str_extract(files$file_name, '(.{3})$', group = 1) %>% table %>% sort(decreasing = TRUE)

# 4) Download all files
# files_with_paths <- download_all_files(files[1000:3000, ], envelopes, DOWNLOAD_DIR)
# files_with_paths <- download_all_files(files[c(1:999, 3000:nrow(files)), ], envelopes, DOWNLOAD_DIR)
files_with_paths <- download_all_files(files, envelopes, DOWNLOAD_DIR)
# download_all_files(files[387, ], envelopes, DOWNLOAD_DIR)

# 5) Save metadata
write_csv(files_with_paths, file.path(DOWNLOAD_DIR, "metadata_files.csv"))
write_csv(envelopes, file.path(DOWNLOAD_DIR, "metadata_envelopes.csv"))

message("Done. Metadata and files saved under: ", DOWNLOAD_DIR)
