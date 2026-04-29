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
# DataStream OData observations endpoint returns:
#   Id, DOI, LocationId, ActivityType, ActivityMediaName,
#   ActivityStartDate, ActivityStartTime, ActivityStartTimeZone,
#   ActivityEndDate, ActivityEndTime, ActivityEndTimeZone,
#   ActivityDepthHeightMeasure, ActivityDepthHeightUnit,
#   SampleCollectionEquipmentName, CharacteristicName,
#   MethodSpeciation, ResultSampleFraction,
#   ResultValue, ResultUnit, ResultValueType,
#   ResultDetectionCondition,
#   ResultDetectionQuantitationLimitUnit,
#   ResultDetectionQuantitationLimitMeasure,
#   ResultDetectionQuantitationLimitType,
#   ResultStatusID, ResultComment,
#   ResultAnalyticalMethodID, ResultAnalyticalMethodContext,
#   ResultAnalyticalMethodName,
#   AnalysisStartDate, AnalysisStartTime, AnalysisStartTimeZone,
#   LaboratoryName, LaboratorySampleID

col_char     <- "CharacteristicName"
col_val      <- "ResultValue"
col_unit     <- "ResultUnit"
col_date     <- "ActivityStartDate"
col_time     <- "ActivityStartTime"
col_tz       <- "ActivityStartTimeZone"
col_loc_id   <- "LocationId"
col_detect   <- "ResultDetectionCondition"
col_dl_val   <- "ResultDetectionQuantitationLimitMeasure"
col_dl_unit  <- "ResultDetectionQuantitationLimitUnit"
col_dl_type  <- "ResultDetectionQuantitationLimitType"
col_method   <- "ResultAnalyticalMethodName"
col_status   <- "ResultStatusID"
col_comment  <- "ResultComment"
col_doi      <- "DOI"
col_media    <- "ActivityMediaName"
col_fraction <- "ResultSampleFraction"

essential <- c(col_char, col_val, col_date)
missing <- essential[!essential %in% names(d_raw)]
if (length(missing) > 0) {
    stop("Could not find essential columns: ", paste(missing, collapse = ", "),
         "\n  Available: ", paste(names(d_raw), collapse = ", "))
}

# ---- 3. Join coordinates from locations file ----
# Observations endpoint does not include lat/lon; these come from locations.

loc_file <- file.path(rawdir, "datastream_locations.csv")
if (!file.exists(loc_file)) stop("No locations file found at: ", loc_file)

locs <- read_csv(loc_file, show_col_types = FALSE,
                 col_types = cols(.default = col_character()))

# Locations endpoint columns: Id, Name, Latitude, Longitude, HorizontalCoordinateReferenceSystem, ...
locs_clean <- locs %>%
    transmute(
        loc_join_id = as.character(Id),
        lat = as.numeric(Latitude),
        lon = as.numeric(Longitude),
        loc_name = Name,
        loc_type_raw = if ("MonitoringLocationType" %in% names(locs))
            as.character(MonitoringLocationType) else NA_character_
    ) %>%
    filter(!is.na(lat), !is.na(lon)) %>%
    distinct(loc_join_id, .keep_all = TRUE)

d_raw$loc_join_id <- as.character(d_raw[[col_loc_id]])
d_raw <- left_join(d_raw, locs_clean, by = "loc_join_id")
col_lat <- "lat"
col_lon <- "lon"
message("  Joined coordinates from locations file (",
        sum(!is.na(d_raw$lat)), "/", nrow(d_raw), " rows matched).")

# ---- 4. Build tidy data frame ----

d <- d_raw %>%
    transmute(
        var_raw      = CharacteristicName,
        val_raw      = ResultValue,
        unit_raw     = ResultUnit,
        date_raw     = ActivityStartDate,
        time_raw     = ActivityStartTime,
        tz_raw       = ActivityStartTimeZone,
        loc_id       = loc_join_id,
        lat          = as.numeric(lat),
        lon          = as.numeric(lon),
        loc_name     = loc_name,
        loc_type_raw = loc_type_raw,
        detect_cond  = ResultDetectionCondition,
        dl_val       = ResultDetectionQuantitationLimitMeasure,
        dl_unit      = ResultDetectionQuantitationLimitUnit,
        dl_type      = ResultDetectionQuantitationLimitType,
        method_raw   = ResultAnalyticalMethodName,
        status_raw   = ResultStatusID,
        comment_raw  = ResultComment,
        doi          = DOI,
        media_raw    = ActivityMediaName,
        fraction_raw = ResultSampleFraction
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

# Classify detection limit types
dl_is_lower <- function(x) {
    !is.na(x) & str_detect(x, regex(
        "lower reporting|method detection|reporting limit|sample detection",
        ignore_case = TRUE
    ))
}
dl_is_upper <- function(x) {
    !is.na(x) & str_detect(x, regex(
        "upper reporting",
        ignore_case = TRUE
    ))
}

d <- d %>%
    mutate(
        val    = as.numeric(str_replace_all(val_raw, "[<>,]", "")),
        dl_val = as.numeric(dl_val),

        # Step 1: explicit censoring from ResultDetectionCondition or </>
        censor_explicit = case_when(
            str_detect(detect_cond, regex("not detect|below|present.*below", ignore_case = TRUE)) ~ "left",
            str_detect(detect_cond, regex("above|exceed|greater", ignore_case = TRUE)) ~ "right",
            str_detect(val_raw, "^\\s*<") ~ "left",
            str_detect(val_raw, "^\\s*>") ~ "right",
            TRUE ~ NA_character_
        ),

        # Step 2: infer censoring from detection limit type + value comparison
        censor_from_dl = case_when(
            # If val is missing but we have a lower DL, it's left-censored
            is.na(val) & !is.na(dl_val) & dl_is_lower(dl_type) ~ "left",
            # val at or below a lower-type limit → left-censored
            !is.na(val) & !is.na(dl_val) & dl_is_lower(dl_type) & val <= dl_val ~ "left",
            # val at or above an upper-type limit → right-censored
            !is.na(val) & !is.na(dl_val) & dl_is_upper(dl_type) & val >= dl_val ~ "right",
            TRUE ~ NA_character_
        ),

        # Combine: explicit takes priority, then inferred from DL
        censor_side = coalesce(censor_explicit, censor_from_dl),

        # For censored rows with missing val, fill with the detection limit
        val = case_when(
            censor_side == "left"  & is.na(val) & !is.na(dl_val) ~ dl_val,
            censor_side == "right" & is.na(val) & !is.na(dl_val) ~ dl_val,
            TRUE ~ val
        )
    ) %>%
    select(-censor_explicit, -censor_from_dl)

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
        ),
        tz = trimws(tz_raw)
    ) %>%
    filter(!is.na(date))

# ---- 8. Parse location type ----

d <- d %>%
    mutate(loc_type = case_when(
        str_detect(loc_type_raw, regex("river|stream|creek|canal", ignore_case = TRUE)) ~ "river/stream",
        str_detect(loc_type_raw, regex("lake|pond|reserv", ignore_case = TRUE)) ~ "lake",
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
    mutate(state = NA_character_)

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
    select(date, time_local, tz, var, val, dl_val, site_id, loc_name,
           lat, lon, state, loc_type,
           BWCat, unit, orig_unit, org, method, censor_side, source,
           doi, USGSpcode) %>%
    distinct()

message("Final munged dataset: ", nrow(out), " rows, ",
        n_distinct(out$site_id), " sites, ",
        n_distinct(out$var), " variables.")

out <- select(out, -any_of(c('tz', 'dl_val', 'loc_name', 'doi')))
write_feather(out, file.path(mungedir, 'datastream.feather'))
message("Done. Output written to ", file.path(mungedir, 'datastream.feather'))
