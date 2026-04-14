library(dplyr)
library(readr)
library(httr2)
library(jsonlite)
library(stringr)

source('src/helpers.R')

paths <- read.csv('cfg/paths.csv')
rawdir <- file.path(filter(paths, name == 'rawdir')$path, 'aus_qld')
dir.create(rawdir, recursive = TRUE, showWarnings = FALSE)

# ---- Queensland Water Monitoring Information Portal (WMIP) ----
# The QLD WMIP uses a Kisters KiWIS (WISKI) web service API.
# Base URL: https://water-monitoring.information.qld.gov.au/cgi/KiWIS/KiWIS
#
# Key API calls:
#   getStationList       — list monitoring stations
#   getParameterList     — list parameters at a station
#   getTimeseriesList    — list time series at a station
#   getTimeseriesValues  — get actual observation values
#
# E. coli parameter names in QLD system (varies):
#   "E. coli", "Escherichia coli", "E.coli"
#   Also: "Enterococci", "Faecal Coliforms"

KIWIS_BASE <- "https://water-monitoring.information.qld.gov.au/cgi/KiWIS/KiWIS"

# ---- Helper: KiWIS API request ----

kiwis_request <- function(params, label = "") {
    all_params <- c(
        list(
            service = "kisters",
            type = "queryServices",
            datasource = 0,
            format = "json"
        ),
        params
    )

    resp <- tryCatch({
        request(KIWIS_BASE) |>
            req_url_query(!!!all_params) |>
            req_user_agent("ecoli-harmonization (R/httr2)") |>
            req_timeout(300) |>
            req_perform()
    }, error = function(e) {
        message("  ", label, " ERROR: ", conditionMessage(e))
        NULL
    })

    if (is.null(resp)) return(NULL)

    status <- resp_status(resp)
    if (status >= 400) {
        message("  ", label, " HTTP ", status)
        return(NULL)
    }

    has_body <- tryCatch({ resp_body_raw(resp); TRUE }, error = function(e) FALSE)
    if (!has_body) return(NULL)

    body_str <- resp_body_string(resp)

    # KiWIS sometimes returns error messages as plain text
    if (grepl("^ERROR|^No data", body_str, ignore.case = TRUE)) {
        message("  ", label, " API error: ", substr(body_str, 1, 200))
        return(NULL)
    }

    tryCatch(
        fromJSON(body_str, flatten = TRUE),
        error = function(e) {
            message("  ", label, " JSON parse error")
            NULL
        }
    )
}

# ---- Step 1: Get station list ----

stn_file <- file.path(rawdir, "qld_stations.csv")

if (!file.exists(stn_file)) {
    message("Fetching QLD water quality station list ...")

    result <- kiwis_request(
        list(request = "getStationList",
             returnfields = "station_no,station_name,station_latitude,station_longitude,station_carteasting,station_cartnorthing,site_no,site_name,catchment_name,object_type"),
        label = "stations"
    )

    if (is.null(result)) stop("Could not fetch station list.")

    # KiWIS returns a list: first element is column names, rest are data rows
    if (is.list(result) && !is.data.frame(result)) {
        col_names <- result[[1]]
        data_rows <- result[-1]
        stns <- as_tibble(do.call(rbind, data_rows), .name_repair = "minimal")
        names(stns) <- col_names
    } else {
        stns <- as_tibble(result)
    }

    message("  Retrieved ", nrow(stns), " stations.")
    write_csv(stns, stn_file)
    message("  Saved to ", stn_file)
} else {
    message("Already have station list: ", stn_file)
    stns <- read_csv(stn_file, show_col_types = FALSE,
                     col_types = cols(.default = col_character()))
}

# ---- Step 2: Find time series for microbial parameters ----

ts_file <- file.path(rawdir, "qld_timeseries_micro.csv")

if (!file.exists(ts_file)) {
    message("Fetching time series list for microbial parameters ...")

    # Search for E. coli and related parameters across all stations
    micro_patterns <- c("E. coli", "E.coli", "Escherichia",
                        "Enterococci", "Faecal Coliform",
                        "Fecal Coliform", "Total Coliform")

    all_ts <- list()

    for (pat in micro_patterns) {
        message("  Searching for: ", pat, " ...")

        result <- kiwis_request(
            list(request = "getTimeseriesList",
                 parametertype_name = pat,
                 returnfields = "station_no,station_name,ts_id,ts_name,parametertype_name,stationparameter_name,ts_unitname,ts_unitsymbol,coverage"),
            label = paste0("ts/", pat)
        )

        if (is.null(result)) next

        if (is.list(result) && !is.data.frame(result) && length(result) > 1) {
            col_names <- result[[1]]
            data_rows <- result[-1]
            if (length(data_rows) == 0) next
            ts_df <- as_tibble(do.call(rbind, data_rows), .name_repair = "minimal")
            names(ts_df) <- col_names
            ts_df$search_pattern <- pat
            message("    Found ", nrow(ts_df), " time series.")
            all_ts[[length(all_ts) + 1]] <- ts_df
        }

        Sys.sleep(1)
    }

    if (length(all_ts) > 0) {
        ts_all <- bind_rows(all_ts) %>% distinct()
        message("  Total: ", nrow(ts_all), " microbial time series.")
        write_csv(ts_all, ts_file)
        message("  Saved to ", ts_file)
    } else {
        stop("No microbial time series found!")
    }
} else {
    message("Already have time series list: ", ts_file)
    ts_all <- read_csv(ts_file, show_col_types = FALSE,
                       col_types = cols(.default = col_character()))
}

# ---- Step 3: Fetch observations for each time series ----

obs_dir <- file.path(rawdir, "observations")
dir.create(obs_dir, recursive = TRUE, showWarnings = FALSE)
combined_file <- file.path(rawdir, "qld_observations_micro.csv")

if (!file.exists(combined_file)) {
    message("Fetching observations for ", nrow(ts_all), " time series ...")

    ts_ids <- unique(ts_all$ts_id)

    for (idx in seq_along(ts_ids)) {
        tsid <- ts_ids[idx]
        obs_file <- file.path(obs_dir, paste0("ts_", tsid, ".csv"))

        if (file.exists(obs_file)) next

        if (idx %% 50 == 0) {
            message("  Progress: ", idx, "/", length(ts_ids), " time series ...")
        }

        result <- kiwis_request(
            list(request = "getTimeseriesValues",
                 ts_id = tsid,
                 from = "1970-01-01",
                 to = format(Sys.Date(), "%Y-%m-%d"),
                 returnfields = "Timestamp,Value,Quality Code"),
            label = paste0("obs/", tsid)
        )

        if (is.null(result)) next

        # Parse the response — KiWIS returns nested structure
        # The data is typically in result[[1]]$data or result$data
        obs_data <- NULL

        if (is.list(result) && "data" %in% names(result[[1]])) {
            raw_data <- result[[1]]$data
            if (!is.null(raw_data) && length(raw_data) > 0) {
                if (is.data.frame(raw_data)) {
                    obs_data <- raw_data
                } else if (is.list(raw_data)) {
                    obs_data <- tryCatch(
                        as_tibble(do.call(rbind, raw_data), .name_repair = "minimal"),
                        error = function(e) NULL
                    )
                    if (!is.null(obs_data) && ncol(obs_data) >= 2) {
                        names(obs_data) <- c("Timestamp", "Value",
                                             if (ncol(obs_data) >= 3) "Quality" else NULL)[1:ncol(obs_data)]
                    }
                }
            }
        } else if (is.list(result) && length(result) > 0) {
            # Try alternative structure
            for (elem in result) {
                if (is.list(elem) && "data" %in% names(elem)) {
                    raw_data <- elem$data
                    if (!is.null(raw_data) && length(raw_data) > 0) {
                        if (is.data.frame(raw_data)) {
                            obs_data <- raw_data
                        } else if (is.matrix(raw_data)) {
                            obs_data <- as_tibble(raw_data, .name_repair = "minimal")
                            if (ncol(obs_data) >= 2) {
                                names(obs_data) <- c("Timestamp", "Value",
                                                     if (ncol(obs_data) >= 3) "Quality" else NULL)[1:ncol(obs_data)]
                            }
                        }
                    }
                    break
                }
            }
        }

        if (is.null(obs_data) || nrow(obs_data) == 0) next

        obs_data$ts_id <- tsid
        write_csv(obs_data, obs_file)

        Sys.sleep(0.3)
    }

    # Combine all observation files
    obs_files <- list.files(obs_dir, pattern = "^ts_.*\\.csv$", full.names = TRUE)
    if (length(obs_files) > 0) {
        message("Combining ", length(obs_files), " observation files ...")
        all_obs <- purrr::map_dfr(obs_files, read_csv, show_col_types = FALSE,
                                   col_types = cols(.default = col_character()))
        message("  Total: ", nrow(all_obs), " observations.")
        write_csv(all_obs, combined_file)
        message("  Saved to ", combined_file)
    } else {
        stop("No observation data retrieved!")
    }
} else {
    message("Already have combined observations: ", combined_file)
}

message("Done. Raw QLD water quality data saved to ", rawdir)
