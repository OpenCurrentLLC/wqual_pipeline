library(dplyr)
library(readr)
library(httr2)
library(jsonlite)
library(stringr)

source('src/helpers.R')

paths <- read.csv('cfg/paths.csv')
rawdir <- file.path(filter(paths, name == 'rawdir')$path, 'datastream')
dir.create(rawdir, recursive = TRUE, showWarnings = FALSE)

# ---- Configuration ----

# DataStream OData API
BASE_URL <- "https://api.datastream.org/v1/odata/v4"

# You must register for a free API key at https://datastream.org
# Store it in cfg/datastream_api_key.txt (one line, just the key)
key_file <- "cfg/datastream_api_key.txt"
if (!file.exists(key_file)) {
    stop("API key file not found: ", key_file,
         "\n  Register at https://datastream.org and save your key to this file.")
}
API_KEY <- trimws(readLines(key_file, n = 1))

PAGE_SIZE <- 10000L  # max allowed by DataStream

# Parameters to retrieve
params <- c(
    "Escherichia coli",
    "Escherichia Coli",
    "Fecal Coliform",
    "Total Coliform",
    "Enterococcus"
)

# ---- Helper: paginated fetch ----

fetch_observations <- function(characteristic, outfile) {
    if (file.exists(outfile)) {
        message("Already downloaded: ", outfile, " — skipping.")
        return(invisible(NULL))
    }

    message("Fetching: ", characteristic, " ...")

    all_rows <- list()
    skip <- 0
    repeat {
        url <- paste0(
            BASE_URL, "/Observations",
            "?$filter=CharacteristicName eq '", URLencode(characteristic, reserved = TRUE), "'",
            "&$top=", PAGE_SIZE,
            "&$skip=", skip
        )

        resp <- tryCatch({
            request(url) |>
                req_headers(`x-api-key` = API_KEY) |>
                req_user_agent("ecoli-harmonization (R/httr2)") |>
                req_timeout(300) |>
                req_perform()
        }, error = function(e) {
            message("  Request error at skip=", skip, ": ", conditionMessage(e))
            return(NULL)
        })

        if (is.null(resp)) break

        body <- resp_body_string(resp)
        parsed <- fromJSON(body, flatten = TRUE)
        rows <- parsed$value

        if (is.null(rows) || length(rows) == 0 || nrow(rows) == 0) {
            message("  No more rows at skip=", skip, ".")
            break
        }

        message("  skip=", skip, ": ", nrow(rows), " rows.")
        all_rows[[length(all_rows) + 1]] <- as_tibble(rows)
        skip <- skip + PAGE_SIZE

        Sys.sleep(0.5)  # be polite
    }

    if (length(all_rows) == 0) {
        message("  No data for ", characteristic, ".")
        return(invisible(NULL))
    }

    combined <- bind_rows(all_rows)
    message("  Total: ", nrow(combined), " rows for ", characteristic, ".")
    write_csv(combined, outfile)
    message("  Saved to ", outfile)
}

# ---- Fetch each parameter ----

for (param in params) {
    label <- tolower(gsub("\\s+", "_", param))
    outfile <- file.path(rawdir, paste0("datastream_", label, ".csv"))
    fetch_observations(param, outfile)
}

# ---- Fetch monitoring locations for coordinates ----

loc_file <- file.path(rawdir, "datastream_locations.csv")
if (!file.exists(loc_file)) {
    message("Fetching monitoring locations ...")
    all_locs <- list()
    skip <- 0
    repeat {
        url <- paste0(
            BASE_URL, "/Locations",
            "?$top=", PAGE_SIZE,
            "&$skip=", skip
        )

        resp <- tryCatch({
            request(url) |>
                req_headers(`x-api-key` = API_KEY) |>
                req_user_agent("ecoli-harmonization (R/httr2)") |>
                req_timeout(300) |>
                req_perform()
        }, error = function(e) {
            message("  Location request error at skip=", skip, ": ", conditionMessage(e))
            return(NULL)
        })

        if (is.null(resp)) break

        body <- resp_body_string(resp)
        parsed <- fromJSON(body, flatten = TRUE)
        rows <- parsed$value

        if (is.null(rows) || length(rows) == 0 || nrow(rows) == 0) break

        message("  Locations skip=", skip, ": ", nrow(rows), " rows.")
        all_locs[[length(all_locs) + 1]] <- as_tibble(rows)
        skip <- skip + PAGE_SIZE
        Sys.sleep(0.5)
    }

    if (length(all_locs) > 0) {
        locs <- bind_rows(all_locs)
        message("  Total: ", nrow(locs), " locations.")
        write_csv(locs, loc_file)
        message("  Saved to ", loc_file)
    } else {
        warning("No location data retrieved!")
    }
} else {
    message("Already downloaded: ", loc_file, " — skipping.")
}

message("Done. Raw DataStream data saved to ", rawdir)
