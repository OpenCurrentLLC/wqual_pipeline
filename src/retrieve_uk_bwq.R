library(dplyr)
library(readr)
library(httr2)
library(jsonlite)
library(stringr)

source('src/helpers.R')

paths <- read.csv('cfg/paths.csv')
rawdir <- file.path(filter(paths, name == 'rawdir')$path, 'uk_bwq')
dir.create(rawdir, recursive = TRUE, showWarnings = FALSE)

# ---- UK Environment Agency Water Quality Archive ----
# API docs: https://environment.data.gov.uk/water-quality/api-docs
# Swagger:  https://environment.data.gov.uk/water-quality/api/swagger
#
# Working base URL (requires /v1/ prefix):
#   https://environment.data.gov.uk/water-quality/v1
#
# Key endpoints:
#   GET  /sampling-point                              — list/filter sampling points
#   POST /data/observation                            — bulk filter observations
#   GET  /sampling-point/{id}/observation             — observations for one point
#   GET  /codelist/determinand                        — determinand reference
#
# Determinand notations (from EA codelist):
#   0085 = Escherichia coli (confirmed)
#   0086 = Coliform bacteria (total)
#   6421 = Intestinal enterococci
#   0087 = Faecal coliforms

WIMS_BASE <- "https://environment.data.gov.uk/water-quality"

samples_file <- file.path(rawdir, "uk_bwq_samples.csv")
yr_dir <- file.path(rawdir, "years")
dir.create(yr_dir, recursive = TRUE, showWarnings = FALSE)

# Determinand codes (from EA codelist at /codelist/determinand):
# E. coli variants:
#   0936 = Escherichia coli : Colonies
#   0938 = Escherichia coli : Presumptive : MPN
#   0939 = Escherichia coli : Confirmed : MPN
#   2344 = Escherichia coli : Confirmed : MPN
#   2345 = Escherichia coli : Presumptive : MF
#   2346 = Escherichia coli : Presumptive : MF
#   2347 = Escherichia coli : Confirmed : MF
#   2348 = Escherichia coli : Confirmed : MF
# Faecal coliforms:
#   0937 = Coliforms, Faecal
# Total coliforms:
#   1503 = Coliforms, Total
#   0940 = Coliforms : Presumptive : MPN
#   0941 = Coliforms, Total : Confirmed : MPN
#   2328 = Coliforms, Total : Presumptive : MF
#   2329 = Coliforms, Total : Presumptive : MF
#   2330 = Coliforms, Total : Confirmed : MF
#   2331 = Coliforms, Total : Confirmed : MF
# Enterococci:
#   3722 = Enterococci: Intestinal: Presumptive: MF
#   3723 = Enterococci: Intestinal: Confirmed: MF
#
# We group related codes and fetch each group per year.
det_groups <- list(
    ecoli = c("0936", "0938", "0939", "2344", "2345", "2346", "2347", "2348"),
    fecal_coliforms = c("0937"),
    total_coliforms = c("1503", "0940", "0941", "2328", "2329", "2330", "2331"),
    enterococci = c("3722", "3723")
)

# ---- Helper: paginated CSV fetch via POST /data/observation ----
# Per swagger: POST /data/observation accepts filters as QUERY params,
# body is only for optional GeoJSON polygon. Max limit = 2500 for CSV.
# Supports text/csv, application/x-jsonlines, application/ld+json.
# Date filters: dateFrom, dateTo (ISO YYYY-MM-DD).

fetch_observations_csv <- function(query_params, page_size = 2500L, label = "") {
    all_pages <- list()
    skip <- 0

    repeat {
        qparams <- c(query_params, list(limit = page_size, skip = skip))

        resp <- tryCatch({
            request(paste0(WIMS_BASE, "/data/observation")) |>
                req_url_query(!!!qparams) |>
                req_method("POST") |>
                req_headers(
                    Accept = "text/csv",
                    `Content-Type` = "application/json",
                    `API-Version` = "1",
                    `Accept-Crs` = "http://www.opengis.net/def/crs/EPSG/0/4326"
                ) |>
                req_body_raw("null", type = "application/json") |>
                req_user_agent("ecoli-harmonization (R/httr2)") |>
                req_timeout(300) |>
                req_perform()
        }, error = function(e) {
            message("    ", label, " ERROR at skip=", skip, ": ", conditionMessage(e))
            NULL
        })

        if (is.null(resp)) break

        status <- resp_status(resp)

        # Check for empty body before trying to read it
        has_body <- tryCatch(
            { resp_body_raw(resp); TRUE },
            error = function(e) FALSE
        )

        if (status >= 400) {
            body_preview <- if (has_body) {
                tryCatch(
                    substr(rawToChar(head(resp_body_raw(resp), 500)), 1, 300),
                    error = function(e) "(empty body)"
                )
            } else "(empty body)"
            message("    ", label, " HTTP ", status, " at skip=", skip)
            message("    Response: ", body_preview)
            break
        }

        if (!has_body) {
            message("    ", label, " Empty response at skip=", skip, " — no more data.")
            break
        }

        body_raw <- resp_body_raw(resp)
        body_str <- rawToChar(body_raw)

        # Check for HTML error page
        if (grepl("<!DOCTYPE|<html", body_str, ignore.case = TRUE)) {
            message("    ", label, " Got HTML instead of CSV at skip=", skip)
            break
        }

        page <- tryCatch(
            read_csv(I(body_str), show_col_types = FALSE,
                     col_types = cols(.default = col_character())),
            error = function(e) {
                message("    ", label, " CSV parse error at skip=", skip)
                NULL
            }
        )

        if (is.null(page) || nrow(page) == 0) break

        message("    ", label, " skip=", skip, ": ", nrow(page), " rows")
        all_pages[[length(all_pages) + 1]] <- page

        if (nrow(page) < page_size) break
        skip <- skip + page_size
        Sys.sleep(0.5)
    }

    if (length(all_pages) == 0) return(NULL)
    bind_rows(all_pages)
}

# ---- Step 1: Download observations by determinand and year ----

if (!file.exists(samples_file)) {
    message("=== Downloading UK water quality observations via POST /data/observation ===")

    for (grp_name in names(det_groups)) {
        det_codes <- det_groups[[grp_name]]
        # API accepts comma-separated determinand codes
        det_str <- paste(det_codes, collapse = ",")

        for (yr in 2000:as.integer(format(Sys.Date(), "%Y"))) {
            yr_file <- file.path(yr_dir, paste0(grp_name, "_", yr, ".csv"))
            if (file.exists(yr_file)) {
                next
            }

            message("  ", grp_name, " (", det_str, ") ", yr, ": fetching ...")

            obs <- fetch_observations_csv(
                query_params = list(
                    determinand = det_str,
                    dateFrom = paste0(yr, "-01-01"),
                    dateTo = paste0(yr, "-12-31")
                ),
                label = paste0(grp_name, "/", yr)
            )

            if (is.null(obs) || nrow(obs) == 0) {
                message("    ", grp_name, " ", yr, ": no data.")
                next
            }

            message("    ", grp_name, " ", yr, ": ", nrow(obs), " observations.")
            write_csv(obs, yr_file)
            Sys.sleep(1)
        }
    }

    # Combine all files
    all_files <- list.files(yr_dir, pattern = "\\.csv$", full.names = TRUE)
    if (length(all_files) > 0) {
        message("Combining ", length(all_files), " files ...")
        all_data <- purrr::map_dfr(all_files, read_csv, show_col_types = FALSE,
                                    col_types = cols(.default = col_character()))
        message("  Total: ", nrow(all_data), " rows.")
        write_csv(all_data, samples_file)
        message("  Saved to ", samples_file)
    } else {
        stop("Could not retrieve any UK water quality observation data.")
    }
} else {
    message("Already downloaded: ", samples_file)
}

# ---- Step 2: Download sampling point metadata ----
# GET /sampling-point with pagination (max limit=250 per page).
# Request WGS84 coordinates.

sites_file <- file.path(rawdir, "uk_bwq_sites.csv")

if (!file.exists(sites_file)) {
    message("Downloading UK sampling point metadata ...")

    all_sites <- list()
    skip <- 0
    page_size <- 250L

    repeat {
        resp <- tryCatch({
            request(paste0(WIMS_BASE, "/sampling-point")) |>
                req_url_query(limit = page_size, skip = skip) |>
                req_headers(
                    Accept = "application/ld+json",
                    `API-Version` = "1",
                    `Accept-Crs` = "http://www.opengis.net/def/crs/EPSG/0/4326"
                ) |>
                req_user_agent("ecoli-harmonization (R/httr2)") |>
                req_timeout(300) |>
                req_perform()
        }, error = function(e) {
            message("  ERROR at skip=", skip, ": ", conditionMessage(e))
            NULL
        })

        if (is.null(resp) || resp_status(resp) >= 400) {
            if (!is.null(resp)) message("  HTTP ", resp_status(resp), " at skip=", skip)
            break
        }

        parsed <- tryCatch(
            jsonlite::fromJSON(resp_body_string(resp), flatten = TRUE),
            error = function(e) {
                message("  JSON parse error at skip=", skip)
                NULL
            }
        )

        if (is.null(parsed)) break

        items <- parsed$member
        if (is.null(items) || length(items) == 0 ||
            (is.data.frame(items) && nrow(items) == 0)) break

        if (!is.data.frame(items)) {
            items <- tryCatch(as_tibble(items), error = function(e) NULL)
            if (is.null(items)) break
        }

        message("  skip=", skip, ": ", nrow(items), " sampling points")
        all_sites[[length(all_sites) + 1]] <- items

        if (nrow(items) < page_size) break
        skip <- skip + page_size
        Sys.sleep(0.5)
    }

    if (length(all_sites) > 0) {
        sites_data <- bind_rows(all_sites)

        # Flatten list columns for CSV storage
        sites_data <- sites_data %>%
            mutate(across(where(is.list), ~ sapply(., function(x) {
                if (is.null(x) || length(x) == 0) NA_character_
                else paste(x, collapse = "; ")
            })))

        message("  Total: ", nrow(sites_data), " sampling points.")
        write_csv(sites_data, sites_file)
        message("  Saved to ", sites_file)
    } else {
        warning("Could not download sampling point metadata. ",
                "Will rely on coordinates in observation data.")
    }
} else {
    message("Already downloaded: ", sites_file)
}

message("Done. Raw UK BWQ data saved to ", rawdir)
