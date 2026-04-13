library(dplyr)
library(readr)
library(hubeau)
library(lubridate)
library(stringr)

source('src/helpers.R')

paths <- read.csv('cfg/paths.csv')
rawdir <- file.path(filter(paths, name == 'rawdir')$path, 'hubeau')

dir.create(rawdir, recursive = TRUE, showWarnings = FALSE)

# Sandre parameter codes of interest
# (looked up via https://www.sandre.eaufrance.fr/urn.php):
#   1449 = Escherichia coli
#   2251 = Escherichia coli (alternate enumeration)
#   1447 = Coliformes totaux (Total coliforms)
#   1448 = Coliformes thermotolérants (Fecal coliforms)
#   6455 = Entérocoques intestinaux (Intestinal enterococci)
#   5479 = Streptocoques fécaux (Fecal streptococci)
# NOTE: 1149 and 1150 are METHOD codes (ISO 9308-1 / ISO 9308-2), not parameters.
param_codes <- c("1449", "2251",
                 "1447", "1448")
                 # "6455",
                 # "5479"
param_labels <- c(
    "1449" = "ecoli",
    "2251" = "ecoli_alt",
    "1447" = "total_coliforms",
    "1448" = "fecal_coliforms"
    # "6455" = "enterococci",
    # "5479" = "fecal_streptococci"
)

# Hub'Eau API hard-caps at 20 000 rows per request.
# Strategy: chunk by year, and if a year still exceeds the limit, chunk by month.
YEAR_MIN <- 1971
YEAR_MAX <- as.integer(format(Sys.Date(), "%Y"))

fetch_chunk <- function(code, date_min, date_max) {
    tryCatch(
        hubeau::get_qualite_rivieres_analyse(
            code_parametre = code,
            date_debut_prelevement = date_min,
            date_fin_prelevement   = date_max,
            size = 5000
        ),
        error = function(e) {
            msg <- conditionMessage(e)
            if (grepl("20000|limitation", msg, ignore.case = TRUE)) {
                return("LIMIT_HIT")
            }
            message("    ERROR: ", msg)
            return(NULL)
        }
    )
}

for (code in param_codes) {
    label <- param_labels[[code]]
    chunk_dir <- file.path(rawdir, "chunks", label)
    combined_file <- file.path(rawdir, paste0("hubeau_analyses_", label, "_", code, ".csv"))

    if (file.exists(combined_file)) {
        message("Already have combined file: ", combined_file, " — skipping.")
        next
    }

    dir.create(chunk_dir, recursive = TRUE, showWarnings = FALSE)
    message("=== Fetching parameter ", code, " (", label, ") ===")

    for (yr in YEAR_MIN:YEAR_MAX) {
        yr_file <- file.path(chunk_dir, paste0(yr, ".csv"))
        if (file.exists(yr_file)) {
            message("  ", yr, ": already downloaded — skipping.")
            next
        }

        date_min_yr <- paste0(yr, "-01-01")
        date_max_yr <- paste0(yr, "-12-31")

        message("  ", yr, ": fetching ...")
        res <- fetch_chunk(code, date_min_yr, date_max_yr)

        if (identical(res, "LIMIT_HIT")) {
            # Fall back to month-by-month
            message("  ", yr, ": year exceeds 20k limit — splitting by month.")
            month_parts <- list()
            for (mo in 1:12) {
                mo_start <- sprintf("%04d-%02d-01", yr, mo)
                mo_end   <- as.character(ceiling_date(ymd(mo_start), "month") - days(1))
                mo_file  <- file.path(chunk_dir, sprintf("%04d_%02d.csv", yr, mo))

                if (file.exists(mo_file)) {
                    message("    ", yr, "-", sprintf("%02d", mo), ": already downloaded.")
                    month_parts[[length(month_parts) + 1]] <- read_csv(mo_file, show_col_types = FALSE,
                                                                       col_types = cols(.default = col_character()))
                    next
                }

                message("    ", yr, "-", sprintf("%02d", mo), ": fetching ...")
                res_mo <- fetch_chunk(code, mo_start, mo_end)

                if (identical(res_mo, "LIMIT_HIT")) {
                    warning("    ", yr, "-", sprintf("%02d", mo),
                            " STILL exceeds 20k! Data may be incomplete.")
                    next
                }
                if (is.null(res_mo) || nrow(res_mo) == 0) {
                    message("    ", yr, "-", sprintf("%02d", mo), ": 0 rows.")
                    next
                }
                message("    ", yr, "-", sprintf("%02d", mo), ": ", nrow(res_mo), " rows.")
                write_csv(res_mo, mo_file)
                month_parts[[length(month_parts) + 1]] <- res_mo
            }

            if (length(month_parts) > 0) {
                yr_combined <- bind_rows(month_parts)
                message("  ", yr, ": combined ", nrow(yr_combined), " rows from monthly chunks.")
                write_csv(yr_combined, yr_file)
            } else {
                message("  ", yr, ": no data from monthly chunks.")
            }
            next
        }

        if (is.null(res) || nrow(res) == 0) {
            message("  ", yr, ": 0 rows.")
            next
        }

        # Quick diagnostic: check if parameter code is actually in the response
        if ("code_parametre" %in% names(res)) {
            actual_codes <- unique(res$code_parametre)
            if (!all(actual_codes %in% as.integer(code))) {
                message("  WARNING: response contains parameter codes beyond ",
                        code, ": ", paste(setdiff(actual_codes, as.integer(code)), collapse = ", "))
            }
        }
        message("  ", yr, ": ", nrow(res), " rows.")
        write_csv(res, yr_file)
    }

    # Combine all year chunks into one file
    yr_files <- list.files(chunk_dir, pattern = "^\\d{4}\\.csv$", full.names = TRUE)
    if (length(yr_files) > 0) {
        message("Combining ", length(yr_files), " year files for ", label, " ...")
        all_data <- purrr::map_dfr(yr_files, read_csv, show_col_types = FALSE,
                                   col_types = cols(.default = col_character()))
        message("  Total: ", nrow(all_data), " rows.")
        write_csv(all_data, combined_file)
        message("  Saved to ", combined_file)
    } else {
        message("No data retrieved for ", label, ".")
    }
}

# ---- Retrieve station metadata ----
# The station endpoint can also exceed 20k, so we paginate by département.
stn_file <- file.path(rawdir, "hubeau_stations.csv")
if (!file.exists(stn_file)) {
    message("Fetching station metadata by département ...")
    stn_chunk_dir <- file.path(rawdir, "chunks", "stations")
    dir.create(stn_chunk_dir, recursive = TRUE, showWarnings = FALSE)

    # Metropolitan departments 01-95 (skip 20 = Corsica uses 2A/2B)
    # plus overseas 971-976, plus Corsica 2A, 2B
    dept_codes <- c(sprintf("%02d", setdiff(1:95, 20)), "2A", "2B",
                    as.character(971:976))

    for (dept in dept_codes) {
        dept_file <- file.path(stn_chunk_dir, paste0("dept_", dept, ".csv"))
        if (file.exists(dept_file)) next

        res <- tryCatch(
            hubeau::get_qualite_rivieres_station(
                code_departement = dept,
                size = 5000
            ),
            error = function(e) {
                message("  Station fetch error for dept ", dept, ": ", conditionMessage(e))
                return(NULL)
            }
        )

        if (is.null(res) || nrow(res) == 0) next
        write_csv(res, dept_file)
        message("  Dept ", dept, ": ", nrow(res), " stations.")
    }

    dept_files <- list.files(stn_chunk_dir, pattern = "\\.csv$", full.names = TRUE)
    if (length(dept_files) > 0) {
        stns <- purrr::map_dfr(dept_files, read_csv, show_col_types = FALSE,
                                col_types = cols(.default = col_character()))
        stns <- distinct(stns)
        message("  Total: ", nrow(stns), " unique stations.")
        write_csv(stns, stn_file)
        message("  Saved to ", stn_file)
    } else {
        warning("No station data retrieved!")
    }
} else {
    message("Already downloaded: ", stn_file, " — skipping.")
}

message("Done. Raw Hub'Eau data saved to ", rawdir)
