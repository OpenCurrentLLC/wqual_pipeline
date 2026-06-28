library(dplyr)
library(readr)
library(purrr)
library(stringr)
library(datastreamr)

source('src/helpers.R')

paths <- read.csv('cfg/paths.csv')
rawdir <- file.path(filter(paths, name == 'rawdir')$path, 'datastream')
dir.create(rawdir, recursive = TRUE, showWarnings = FALSE)

# ---- Configuration ----

# You must register for a free API key at https://datastream.org
# Store it in cfg/datastream_api_key.txt (one line, just the key)
key_file <- "cfg/datastream_api_key.txt"
if (!file.exists(key_file)) {
    stop("API key file not found: ", key_file,
         "\n  Register at https://datastream.org and save your key to this file.")
}
API_KEY <- trimws(readLines(key_file, n = 1))
setAPIKey(API_KEY)

# Parameters to retrieve
# NOTE: DataStream uses a controlled CharacteristicName vocabulary. Probing the
# API (2026-06) confirmed enterococci appear ONLY as "Enterococcus" (~17,900
# records); "Enterococci", "Enterococcus spp.", plural coliform spellings, "E.
# coli", etc. all return 0 rows. So these five names cover everything DataStream
# has — no enterococci/coliform variants are missed.
params <- c(
    "Escherichia coli",
    "Escherichia Coli",
    "Fecal Coliform",
    "Total Coliform",
    "Enterococcus"
)

# Year range for temporal chunking
YEAR_MIN <- 1970L
YEAR_MAX <- as.integer(format(Sys.Date(), "%Y"))

# ---- Region chunks to keep response sizes manageable ----

REGION_IDS <- c(
    "hub.atlantic",
    "hub.lakewinnipeg",
    "hub.mackenzie",
    "hub.greatlakes",
    "hub.pacific",
    "admin.4.ca.ab",
    "admin.4.ca.bc",
    "admin.4.ca.mb",
    "admin.4.ca.nb",
    "admin.4.ca.nl",
    "admin.4.ca.ns",
    "admin.4.ca.nt",
    "admin.4.ca.nu",
    "admin.4.ca.on",
    "admin.4.ca.pe",
    "admin.4.ca.qc",
    "admin.4.ca.sk",
    "admin.4.ca.yt"
)

# ---- Helper: fetch via datastreamr, chunked by region + year ----

fetch_observations <- function(characteristic, outfile) {
    if (file.exists(outfile)) {
        message("Already downloaded: ", outfile, " — skipping.")
        return(invisible(NULL))
    }

    label <- tolower(gsub("\\s+", "_", characteristic))
    chunk_dir <- file.path(rawdir, "chunks", label)
    dir.create(chunk_dir, recursive = TRUE, showWarnings = FALSE)

    message("Fetching: ", characteristic, " ...")

    chunk_files <- c()

    for (region in REGION_IDS) {
        for (year in YEAR_MIN:YEAR_MAX) {
            chunk_file <- file.path(
                chunk_dir,
                paste0(label, "_", gsub("\\.", "_", region), "_", year, ".csv")
            )

            if (file.exists(chunk_file)) {
                chunk_files <- c(chunk_files, chunk_file)
                next
            }

            filter_expr <- paste0(
                "CharacteristicName eq '", characteristic, "'",
                " and RegionId eq '", region, "'",
                " and ActivityStartYear eq '", year, "'"
            )

            result <- tryCatch({
                observations(list(
                    `$filter` = filter_expr,
                    `$top`    = 10000
                ))
            }, error = function(e) {
                message("  Error for ", region, "/", year, ": ",
                        conditionMessage(e))
                return(NULL)
            })

            if (!is.null(result) && nrow(result) > 0) {
                message("  ", region, " / ", year, ": ", nrow(result), " rows.")
                write_csv(as_tibble(result), chunk_file)
                chunk_files <- c(chunk_files, chunk_file)
            } else {
                # Write empty sentinel so we don't re-query next run
                writeLines(character(0), chunk_file)
            }

            Sys.sleep(0.25)
        }
    }

    # Filter to non-empty chunk files only
    chunk_files <- chunk_files[file.size(chunk_files) > 0]

    if (length(chunk_files) == 0) {
        message("  No data for ", characteristic, ".")
        return(invisible(NULL))
    }

    combined <- map_dfr(chunk_files, ~read_csv(.x, show_col_types = FALSE, col_types = cols(.default = "c"))) |> distinct()
    message("  Total: ", nrow(combined), " rows for ", characteristic,
            " (after dedup).")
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

    loc_chunk_dir <- file.path(rawdir, "chunks", "locations")
    dir.create(loc_chunk_dir, recursive = TRUE, showWarnings = FALSE)

    loc_chunk_files <- c()
    for (region in REGION_IDS) {
        loc_chunk_file <- file.path(
            loc_chunk_dir,
            paste0("locations_", gsub("\\.", "_", region), ".csv")
        )

        if (file.exists(loc_chunk_file)) {
            loc_chunk_files <- c(loc_chunk_files, loc_chunk_file)
            next
        }

        chunk <- tryCatch({
            locations(list(
                `$filter` = paste0("RegionId eq '", region, "'"),
                `$top`    = 10000
            ))
        }, error = function(e) {
            message("  Location error for ", region, ": ", conditionMessage(e))
            return(NULL)
        })
        if (!is.null(chunk) && nrow(chunk) > 0) {
            message("  Locations ", region, ": ", nrow(chunk), " rows.")
            write_csv(as_tibble(chunk), loc_chunk_file)
            loc_chunk_files <- c(loc_chunk_files, loc_chunk_file)
        } else {
            writeLines(character(0), loc_chunk_file)
        }
        Sys.sleep(0.25)
    }
    loc_chunk_files <- loc_chunk_files[file.size(loc_chunk_files) > 0]
    locs <- if (length(loc_chunk_files) > 0) {
        map_dfr(loc_chunk_files, ~read_csv(.x, show_col_types = FALSE, col_types = cols(.default = "c"))) |> distinct()
    } else {
        NULL
    }

    if (!is.null(locs) && nrow(locs) > 0) {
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
