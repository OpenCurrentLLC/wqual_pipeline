library(dplyr)
library(readr)
library(feather)
library(stringr)
library(lubridate)

source('src/helpers.R')

paths <- read.csv('cfg/paths.csv')
rawdir   <- file.path(filter(paths, name == 'rawdir')$path, 'aus_qld')
mungedir <- filter(paths, name == 'mungedir')$path
dir.create(mungedir, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Read combined observations ----

obs_file <- file.path(rawdir, "qld_observations_micro.csv")
if (!file.exists(obs_file)) stop("Combined observations file not found: ", obs_file)

d_obs <- read_csv(obs_file, show_col_types = FALSE,
                   col_types = cols(.default = col_character()))
message("Read ", nrow(d_obs), " observation rows.")

# ---- 2. Read time series metadata (maps ts_id to parameter + station) ----

ts_file <- file.path(rawdir, "qld_timeseries_micro.csv")
if (!file.exists(ts_file)) stop("Time series metadata not found: ", ts_file)

ts_meta <- read_csv(ts_file, show_col_types = FALSE,
                     col_types = cols(.default = col_character()))
message("  ", nrow(ts_meta), " time series metadata rows.")

# ---- 3. Read station metadata for coordinates ----

stn_file <- file.path(rawdir, "qld_stations.csv")
if (!file.exists(stn_file)) stop("Station file not found: ", stn_file)

stns <- read_csv(stn_file, show_col_types = FALSE,
                  col_types = cols(.default = col_character()))
message("  ", nrow(stns), " stations.")

# Identify coordinate columns
find_col <- function(df, candidates) {
    hit <- intersect(names(df), candidates)
    if (length(hit) == 0) return(NA_character_)
    hit[1]
}

col_stn_no  <- find_col(stns, c("station_no"))
col_lat     <- find_col(stns, c("station_latitude"))
col_lon     <- find_col(stns, c("station_longitude"))
col_catchment <- find_col(stns, c("catchment_name"))

stns_clean <- stns %>%
    transmute(
        station_no = as.character(.data[[col_stn_no]]),
        lat = as.numeric(.data[[col_lat]]),
        lon = as.numeric(.data[[col_lon]]),
        catchment = if (!is.na(col_catchment)) as.character(.data[[col_catchment]]) else NA_character_
    ) %>%
    filter(!is.na(lat), !is.na(lon)) %>%
    distinct(station_no, .keep_all = TRUE)

message("  ", nrow(stns_clean), " stations with coordinates.")

# ---- 4. Join observations with time series metadata ----

d <- d_obs %>%
    left_join(ts_meta %>%
                  select(ts_id, station_no, parametertype_name,
                         stationparameter_name, ts_unitname, ts_unitsymbol) %>%
                  distinct(ts_id, .keep_all = TRUE),
              by = "ts_id")

message("  ", nrow(d), " rows after joining time series metadata.")

# ---- 5. Map parameter names to harmonized variable names ----

# Use both parametertype_name and stationparameter_name for matching
d <- d %>%
    mutate(
        param_combined = coalesce(parametertype_name, stationparameter_name),
        var = case_when(
            str_detect(param_combined, regex("e\\.?\\s*coli|escherichia", ignore_case = TRUE)) ~ "Escherichia coli",
            str_detect(param_combined, regex("enterococc", ignore_case = TRUE)) ~ "Intestinal enterococci",
            str_detect(param_combined, regex("fa?ecal coliform|thermotolerant", ignore_case = TRUE)) ~ "Fecal coliforms",
            str_detect(param_combined, regex("total coliform", ignore_case = TRUE)) ~ "Total coliforms",
            TRUE ~ NA_character_
        )
    ) %>%
    filter(!is.na(var))

message("  ", nrow(d), " rows after variable mapping.")
message("  Variable breakdown:")
print(table(d$var, useNA = "ifany"))

# ---- 6. Parse values and censoring ----

d <- d %>%
    mutate(
        censor_side = case_when(
            str_detect(Value, "^\\s*<") ~ "left",
            str_detect(Value, "^\\s*>") ~ "right",
            TRUE ~ NA_character_
        ),
        val = as.numeric(str_replace_all(Value, "[<>,]", ""))
    )

# ---- 7. Parse dates ----

d <- d %>%
    mutate(
        datetime_parsed = parse_date_time(Timestamp,
                                           orders = c("ymd HMS", "ymd HM", "ymd",
                                                      "dmy HMS", "dmy"),
                                           quiet = TRUE),
        date = as.Date(datetime_parsed),
        time_local = if_else(
            !is.na(datetime_parsed),
            format(datetime_parsed, "%H:%M:%S"),
            NA_character_
        ),
        time_local = if_else(time_local == "00:00:00", NA_character_, time_local)
    ) %>%
    filter(!is.na(date))

# ---- 8. Join station coordinates ----

d <- d %>%
    left_join(stns_clean, by = "station_no")

n_no_coords <- sum(is.na(d$lat) | is.na(d$lon))
if (n_no_coords > 0) {
    warning(n_no_coords, " rows have no station coordinates — dropping them.")
    d <- d %>% filter(!is.na(lat), !is.na(lon))
}

# ---- 9. Assemble final columns ----

out <- d %>%
    mutate(
        site_id   = paste0("qld_", station_no),
        state     = "Queensland",
        loc_type  = "river/stream",  # QLD WMIP is primarily river/stream monitoring
        BWCat     = NA_character_,
        unit      = "CFU/100mL",
        orig_unit = coalesce(ts_unitsymbol, ts_unitname, "CFU/100mL"),
        org       = "QLD WMIP",
        method    = NA_character_,
        source    = "QLD WMIP",
        USGSpcode = NA_character_
    ) %>%
    filter(!is.na(val), val >= 0) %>%
    select(date, time_local, var, val, site_id, lat, lon, state, loc_type,
           BWCat, unit, orig_unit, org, method, censor_side, source, USGSpcode) %>%
    distinct()

message("Final munged dataset: ", nrow(out), " rows, ",
        n_distinct(out$site_id), " sites, ",
        n_distinct(out$var), " variables.")

write_feather(out, file.path(mungedir, 'aus_qld.feather'))
message("Done. Output written to ", file.path(mungedir, 'aus_qld.feather'))
