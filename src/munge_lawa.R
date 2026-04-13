library(dplyr)
library(readr)
library(feather)
library(stringr)
library(lubridate)
library(tidyr)

source('src/helpers.R')

paths <- read.csv('cfg/paths.csv')
rawdir   <- file.path(filter(paths, name == 'rawdir')$path, 'lawa')
mungedir <- filter(paths, name == 'mungedir')$path
dir.create(mungedir, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Read raw council files ----

council_files <- list.files(rawdir, pattern = '^lawa_.*\\.csv$', full.names = TRUE)
if (length(council_files) == 0) stop("No raw council CSVs found in ", rawdir)

d_raw <- purrr::map_dfr(council_files, read_csv, show_col_types = FALSE,
                          col_types = cols(.default = col_character()))
message("Read ", nrow(d_raw), " raw rows from ", length(council_files), " council files.")

# ---- 2. Map measurement names to harmonized variable names ----

d <- d_raw %>%
    mutate(var = case_when(
        str_detect(measurement, regex("e\\.?\\s*coli|escherichia", ignore_case = TRUE)) ~ "Escherichia coli",
        str_detect(measurement, regex("enterococc", ignore_case = TRUE)) ~ "Intestinal enterococci",
        str_detect(measurement, regex("fa?ecal coliform", ignore_case = TRUE)) ~ "Fecal coliforms",
        str_detect(measurement, regex("total coliform", ignore_case = TRUE)) ~ "Total coliforms",
        TRUE ~ NA_character_
    )) %>%
    filter(!is.na(var))

# ---- 3. Parse values and censoring ----

d <- d %>%
    mutate(
        censor_side = case_when(
            str_detect(value_raw, "^\\s*<") ~ "left",
            str_detect(value_raw, "^\\s*>") ~ "right",
            TRUE ~ NA_character_
        ),
        val = as.numeric(str_replace_all(value_raw, "[<>,]", ""))
    )

# ---- 4. Parse timestamps ----
# Hilltop timestamps are typically "YYYY-MM-DDTHH:MM:SS" or "YYYY-MM-DD HH:MM:SS"

d <- d %>%
    mutate(
        datetime_parsed = parse_date_time(timestamp,
                                           orders = c("ymd HMS", "ymd HM", "ymd"),
                                           quiet = TRUE),
        date = as.Date(datetime_parsed),
        time_local = if_else(
            !is.na(datetime_parsed) & !is.na(hms::as_hms(datetime_parsed)),
            format(datetime_parsed, "%H:%M:%S"),
            NA_character_
        )
    ) %>%
    filter(!is.na(date))

# ---- 5. Parse coordinates ----

d <- d %>%
    mutate(
        lat = as.numeric(lat),
        lon = as.numeric(lon)
    ) %>%
    filter(!is.na(lat), !is.na(lon))

# ---- 6. Assemble final columns ----

out <- d %>%
    mutate(
        site_id   = paste0("lawa_", council, "_",
                           str_replace_all(site_name, "[^A-Za-z0-9]", "_")),
        state     = council,
        loc_type  = NA_character_,
        BWCat     = NA_character_,
        unit      = "CFU/100mL",
        orig_unit = "CFU/100mL",
        org       = council,
        method    = NA_character_,
        source    = "LAWA",
        USGSpcode = NA_character_
    ) %>%
    filter(!is.na(val), val >= 0) %>%
    select(date, time_local, var, val, site_id, lat, lon, state, loc_type,
           BWCat, unit, orig_unit, org, method, censor_side, source, USGSpcode) %>%
    distinct()

message("Final munged dataset: ", nrow(out), " rows, ",
        n_distinct(out$site_id), " sites, ",
        n_distinct(out$var), " variables.")

write_feather(out, file.path(mungedir, 'lawa.feather'))
message("Done. Output written to ", file.path(mungedir, 'lawa.feather'))
