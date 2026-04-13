library(dplyr)
library(readr)
library(feather)
library(stringr)
library(lubridate)
library(tidyr)

source('src/helpers.R')

paths <- read.csv('cfg/paths.csv')
rawdir   <- file.path(filter(paths, name == 'rawdir')$path, 'datastream')
mungedir <- filter(paths, name == 'mungedir')$path
dir.create(mungedir, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Read raw observation files ----

obs_files <- list.files(rawdir, pattern = '^datastream_.*\\.csv$', full.names = TRUE)
obs_files <- obs_files[!grepl('locations', obs_files)]
if (length(obs_files) == 0) stop("No raw observation CSVs found in ", rawdir)

d_raw <- purrr::map_dfr(obs_files, read_csv, show_col_types = FALSE,
                         col_types = cols(.default = col_character()))
message("Read ", nrow(d_raw), " raw observation rows from ", length(obs_files), " files.")

# ---- 2. Identify columns ----
# DataStream OData uses WQX-style column names. Common names:
#   CharacteristicName, ResultValue, ResultUnit,
#   ActivityStartDate, ActivityStartTime,
#   MonitoringLocationID, MonitoringLocationName,
#   MonitoringLocationLatitude, MonitoringLocationLongitude,
#   MonitoringLocationType,
#   ResultDetectionCondition, MethodSpeciation,
#   ResultAnalyticalMethodName, ResultStatusID,
#   DatasetName

find_col <- function(df, candidates) {
    hit <- intersect(names(df), candidates)
    if (length(hit) == 0) return(NA_character_)
    hit[1]
}

col_char   <- find_col(d_raw, c("CharacteristicName"))
col_val    <- find_col(d_raw, c("ResultValue"))
col_unit   <- find_col(d_raw, c("ResultUnit"))
col_date   <- find_col(d_raw, c("ActivityStartDate"))
col_time   <- find_col(d_raw, c("ActivityStartTime"))
col_loc_id <- find_col(d_raw, c("MonitoringLocationID"))
col_lat    <- find_col(d_raw, c("MonitoringLocationLatitude"))
col_lon    <- find_col(d_raw, c("MonitoringLocationLongitude"))
col_loc_type <- find_col(d_raw, c("MonitoringLocationType"))
col_detect <- find_col(d_raw, c("ResultDetectionCondition"))
col_method <- find_col(d_raw, c("ResultAnalyticalMethodName",
                                 "ResultAnalyticalMethod.MethodName"))
col_dataset <- find_col(d_raw, c("DatasetName"))

essential <- c(col_char, col_val, col_date)
if (any(is.na(essential))) {
    stop("Could not identify essential columns.\n",
         "  Available: ", paste(names(d_raw), collapse = ", "))
}

# ---- 3. If lat/lon not in observations, join from locations file ----

has_coords <- !is.na(col_lat) && !is.na(col_lon)

if (!has_coords) {
    loc_file <- file.path(rawdir, "datastream_locations.csv")
    if (!file.exists(loc_file)) stop("No coords in observations and no locations file found.")

    locs <- read_csv(loc_file, show_col_types = FALSE,
                     col_types = cols(.default = col_character()))

    loc_lat <- find_col(locs, c("Latitude", "MonitoringLocationLatitude"))
    loc_lon <- find_col(locs, c("Longitude", "MonitoringLocationLongitude"))
    loc_id  <- find_col(locs, c("Id", "MonitoringLocationID"))

    if (is.na(loc_lat) || is.na(loc_lon) || is.na(loc_id)) {
        stop("Cannot find lat/lon/id in locations file.\n",
             "  Available: ", paste(names(locs), collapse = ", "))
    }

    locs_clean <- locs %>%
        transmute(
            loc_join_id = as.character(!!sym(loc_id)),
            lat = as.numeric(!!sym(loc_lat)),
            lon = as.numeric(!!sym(loc_lon))
        ) %>%
        filter(!is.na(lat), !is.na(lon)) %>%
        distinct(loc_join_id, .keep_all = TRUE)

    d_raw$loc_join_id <- as.character(d_raw[[col_loc_id]])
    d_raw <- left_join(d_raw, locs_clean, by = "loc_join_id")
    col_lat <- "lat"
    col_lon <- "lon"
    message("  Joined coordinates from locations file.")
}

# ---- 4. Build tidy data frame ----

d <- d_raw %>%
    transmute(
        var_raw    = !!sym(col_char),
        val_raw    = !!sym(col_val),
        unit_raw   = if (!is.na(col_unit)) as.character(!!sym(col_unit)) else NA_character_,
        date_raw   = !!sym(col_date),
        time_raw   = if (!is.na(col_time)) as.character(!!sym(col_time)) else NA_character_,
        loc_id     = if (!is.na(col_loc_id)) as.character(!!sym(col_loc_id)) else NA_character_,
        lat        = as.numeric(!!sym(col_lat)),
        lon        = as.numeric(!!sym(col_lon)),
        loc_type_raw = if (!is.na(col_loc_type)) as.character(!!sym(col_loc_type)) else NA_character_,
        detect_cond  = if (!is.na(col_detect)) as.character(!!sym(col_detect)) else NA_character_,
        method_raw   = if (!is.na(col_method)) as.character(!!sym(col_method)) else NA_character_,
        dataset_raw  = if (!is.na(col_dataset)) as.character(!!sym(col_dataset)) else NA_character_
    )

# ---- 5. Map variable names ----

d <- d %>%
    mutate(var = case_when(
        str_detect(var_raw, regex("e\\.?\\s*coli", ignore_case = TRUE)) ~ "Escherichia coli",
        str_detect(var_raw, regex("fecal coliform|faecal coliform", ignore_case = TRUE)) ~ "Fecal coliforms",
        str_detect(var_raw, regex("total coliform", ignore_case = TRUE)) ~ "Total coliforms",
        str_detect(var_raw, regex("enterococc", ignore_case = TRUE)) ~ "Intestinal enterococci",
        TRUE ~ var_raw
    )) %>%
    filter(var %in% c("Escherichia coli", "Fecal coliforms",
                       "Total coliforms", "Intestinal enterococci"))

# ---- 6. Parse values and censoring ----

d <- d %>%
    mutate(
        censor_side = case_when(
            str_detect(detect_cond, regex("not detect|below|present.*below", ignore_case = TRUE)) ~ "left",
            str_detect(detect_cond, regex("above|exceed|greater", ignore_case = TRUE)) ~ "right",
            str_detect(val_raw, "^\\s*<") ~ "left",
            str_detect(val_raw, "^\\s*>") ~ "right",
            TRUE ~ NA_character_
        ),
        val = as.numeric(str_replace_all(val_raw, "[<>,]", ""))
    )

# ---- 7. Parse dates ----

d <- d %>%
    mutate(
        date = as.Date(parse_date_time(date_raw,
                                        orders = c("ymd", "ymd HMS", "dmy"),
                                        quiet = TRUE)),
        time_local = if_else(
            !is.na(time_raw) & nchar(trimws(time_raw)) > 0,
            trimws(time_raw),
            NA_character_
        )
    ) %>%
    filter(!is.na(date))

# ---- 8. Parse location type ----

d <- d %>%
    mutate(loc_type = case_when(
        str_detect(loc_type_raw, regex("river|stream|creek", ignore_case = TRUE)) ~ "river/stream",
        str_detect(loc_type_raw, regex("lake", ignore_case = TRUE)) ~ "lake",
        str_detect(loc_type_raw, regex("ocean|coast|marine", ignore_case = TRUE)) ~ "ocean",
        str_detect(loc_type_raw, regex("estuar|tidal", ignore_case = TRUE)) ~ "estuary",
        str_detect(loc_type_raw, regex("wetland", ignore_case = TRUE)) ~ "wetland",
        str_detect(loc_type_raw, regex("spring", ignore_case = TRUE)) ~ "spring",
        str_detect(loc_type_raw, regex("well|groundwater", ignore_case = TRUE)) ~ "groundwater/well",
        TRUE ~ NA_character_
    ))

# ---- 9. Determine province/territory from coordinates ----
# DataStream datasets are organized by watershed hub, but individual
# province info isn't always in the data. We leave state as the dataset name
# or NA for now.

d <- d %>%
    mutate(state = dataset_raw)

# ---- 10. Assemble final columns ----

out <- d %>%
    mutate(
        site_id   = paste0("datastream_", coalesce(loc_id,
                           paste0(round(lat, 5), "_", round(lon, 5)))),
        BWCat     = NA_character_,
        unit      = "CFU/100mL",
        orig_unit = coalesce(unit_raw, NA_character_),
        org       = "DataStream",
        method    = method_raw,
        source    = "DataStream",
        USGSpcode = NA_character_
    ) %>%
    filter(!is.na(val), val >= 0, !is.na(lat), !is.na(lon)) %>%
    select(date, time_local, var, val, site_id, lat, lon, state, loc_type,
           BWCat, unit, orig_unit, org, method, censor_side, source, USGSpcode) %>%
    distinct()

message("Final munged dataset: ", nrow(out), " rows, ",
        n_distinct(out$site_id), " sites, ",
        n_distinct(out$var), " variables.")

write_feather(out, file.path(mungedir, 'datastream.feather'))
message("Done. Output written to ", file.path(mungedir, 'datastream.feather'))
