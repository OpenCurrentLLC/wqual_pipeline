library(dplyr)
library(readr)
library(feather)
library(stringr)
library(lubridate)
library(tidyr)

source('src/helpers.R')

paths <- read.csv('cfg/paths.csv')
rawdir  <- file.path(filter(paths, name == 'rawdir')$path, 'hubeau')
mungedir <- filter(paths, name == 'mungedir')$path
dir.create(mungedir, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Read raw analysis files ----

analysis_files <- list.files(rawdir, pattern = '^hubeau_analyses_.*\\.csv$',
                             full.names = TRUE)
if (length(analysis_files) == 0) stop("No raw analysis CSVs found in ", rawdir)

d_raw <- purrr::map_dfr(analysis_files, read_csv, show_col_types = FALSE,
                         col_types = cols(.default = col_character()))
message("Read ", nrow(d_raw), " raw analysis rows from ", length(analysis_files), " files.")

# ---- 2. Read station metadata for coordinates ----

stn_file <- file.path(rawdir, 'hubeau_stations.csv')
if (!file.exists(stn_file)) stop("Station file not found: ", stn_file)

stns <- read_csv(stn_file, show_col_types = FALSE,
                  col_types = cols(.default = col_character()))

# Identify coordinate columns (Hub'Eau names vary slightly across versions)
lat_col <- intersect(names(stns), c("latitude", "latitude_station",
                                     "coordonnee_y"))[1]
lon_col <- intersect(names(stns), c("longitude", "longitude_station",
                                     "coordonnee_x"))[1]
stn_code_col <- intersect(names(stns), c("code_station",
                                          "code_station_analyse"))[1]

if (is.na(lat_col) || is.na(lon_col) || is.na(stn_code_col)) {
    stop("Could not identify lat/lon/station-code columns in station file.\n",
         "  Available columns: ", paste(names(stns), collapse = ", "))
}

# Identify station type / water body columns for loc_type
# "nom_cours_eau" = river name (populated for river stations)
# "nom_masse_deau" = water body name (may contain "lac", "étang", etc.)
stn_waterbody_col <- intersect(names(stns), c("nom_masse_deau", "nom_cours_eau"))[1]
stn_river_col     <- intersect(names(stns), c("nom_cours_eau"))[1]
stn_region_col    <- intersect(names(stns), c("libelle_region", "libelle_departement"))[1]

stns_clean <- stns %>%
    transmute(code_station = as.character(.data[[stn_code_col]]),
              lat = as.numeric(.data[[lat_col]]),
              lon = as.numeric(.data[[lon_col]]),
              waterbody_name = if (!is.na(stn_waterbody_col)) as.character(.data[[stn_waterbody_col]]) else NA_character_,
              river_name = if (!is.na(stn_river_col)) as.character(.data[[stn_river_col]]) else NA_character_,
              region = if (!is.na(stn_region_col)) as.character(.data[[stn_region_col]]) else NA_character_) %>%
    filter(!is.na(lat), !is.na(lon)) %>%
    distinct(code_station, .keep_all = TRUE)

message("  ", nrow(stns_clean), " stations with coordinates.")
message("  Sample waterbody names: ", paste(head(unique(stns_clean$waterbody_name), 10), collapse = ", "))

# ---- 3. Map Sandre parameter codes to harmonized variable names ----

param_map <- tribble(
    ~code_parametre, ~var,
    1449L,           "Escherichia coli",
    2251L,           "Escherichia coli",
    1447L,           "Total coliforms",
    1448L,           "Fecal coliforms"
    # 6455L,           "Intestinal enterococci",
    # 5479L,           "Fecal streptococci"
)

# ---- 4. Identify key columns in the analysis data ----

# Hub'Eau column names can vary; find the ones we need
find_col <- function(df, candidates) {
    hit <- intersect(names(df), candidates)
    if (length(hit) == 0) return(NA_character_)
    hit[1]
}

col_station   <- find_col(d_raw, c("code_station", "code_station_analyse"))
col_param     <- find_col(d_raw, c("code_parametre", "cdParametre"))
col_result    <- find_col(d_raw, c("resultat", "resultat_analyse", "RsAna"))
col_date      <- find_col(d_raw, c("date_prelevement", "date_debut_operation",
                                    "DatePrel"))
col_time      <- find_col(d_raw, c("heure_prelevement", "heure_debut_operation",
                                    "HeurePrel"))
col_unit      <- find_col(d_raw, c("symbole_unite", "libelle_unite",
                                    "unite", "LbUnite"))
col_method    <- find_col(d_raw, c("libelle_methode", "code_methode",
                                    "LbMethode"))
col_qual      <- find_col(d_raw, c("code_remarque_analyse",
                                    "code_remarque", "CdRqAna"))
col_commune   <- find_col(d_raw, c("libelle_commune", "libelle_commune_station",
                                    "LbCommune"))
col_dept      <- find_col(d_raw, c("libelle_departement", "code_departement",
                                    "LbDepartement"))

if (is.na(col_station) || is.na(col_param) || is.na(col_result) || is.na(col_date)) {
    stop("Could not identify essential columns in analysis data.\n",
         "  Available: ", paste(names(d_raw), collapse = ", "))
}

# ---- 4b. Diagnostic: check parameter codes actually present ----

message("  Unique code_parametre values in raw data:")
param_vals <- sort(unique(as.integer(d_raw[[col_param]])))
message("    ", paste(head(param_vals, 50), collapse = ", "),
        if (length(param_vals) > 50) paste0(" ... (", length(param_vals), " total)") else "")

# Filter to ONLY our target microbial parameter codes BEFORE building the tidy frame.
# The API may have returned other parameters from the same sampling operations.
target_codes <- c("1449", "2251", "1447", "1448")
d_raw <- d_raw %>%
    filter(as.character(.data[[col_param]]) %in% target_codes)
message("  ", nrow(d_raw), " rows after filtering to microbial parameter codes.")

if (nrow(d_raw) == 0) {
    stop("No rows match microbial parameter codes (1449, 2251, 1447, 1448).\n",
         "  The API may not be filtering by code_parametre. Check raw data.")
}

# ---- 4c. Identify additional metadata columns ----

col_loc_type <- find_col(d_raw, c("libelle_support", "mnemo_support",
                                    "code_support"))
col_param_name <- find_col(d_raw, c("libelle_parametre", "nom_parametre"))

# ---- 5. Build tidy data frame ----

d <- d_raw %>%
    transmute(
        code_station = as.character(.data[[col_station]]),
        code_parametre = as.integer(.data[[col_param]]),
        param_name = if (!is.na(col_param_name)) as.character(.data[[col_param_name]]) else NA_character_,
        result_raw = as.character(.data[[col_result]]),
        date_raw = .data[[col_date]],
        time_raw = if (!is.na(col_time)) as.character(.data[[col_time]]) else NA_character_,
        unit_raw = if (!is.na(col_unit)) as.character(.data[[col_unit]]) else NA_character_,
        method_raw = if (!is.na(col_method)) as.character(.data[[col_method]]) else NA_character_,
        qual_code = if (!is.na(col_qual)) as.character(.data[[col_qual]]) else NA_character_,
        commune = if (!is.na(col_commune)) as.character(.data[[col_commune]]) else NA_character_,
        dept = if (!is.na(col_dept)) as.character(.data[[col_dept]]) else NA_character_,
        support_raw = if (!is.na(col_loc_type)) as.character(.data[[col_loc_type]]) else NA_character_
    )

# Diagnostic: check units after filtering
message("  Unit breakdown after microbial filter:")
print(table(d$unit_raw, useNA = "ifany"))

# ---- 5b. Unit conversion ----
# All target units are per 100mL. Convert where possible, drop unusable.
#   n/(100mL), NPP/100mL, UFC/100mL -> already per 100mL (multiplier = 1)
#   UFC/L                            -> per litre (multiplier = 0.1)
#   n/(10L)                          -> per 10L (multiplier = 0.001)
#   n/(250mL)                        -> per 250mL (multiplier = 100/250 = 0.4)
#   n/g                              -> solid matrix, not water -> DROP
#   Unité inconnue                   -> unknown -> DROP

d <- d %>%
    mutate(unit_multiplier = case_when(
        unit_raw %in% c("n/(100mL)", "NPP/100mL", "UFC/100mL") ~ 1,
        unit_raw == "UFC/L"      ~ 0.1,
        unit_raw == "n/(10L)"    ~ 0.001,
        unit_raw == "n/(250mL)"  ~ 100 / 250,
        TRUE ~ NA_real_  # n/g, Unité inconnue, NA, etc.
    ))

n_drop_unit <- sum(is.na(d$unit_multiplier))
if (n_drop_unit > 0) {
    dropped_units <- d %>% filter(is.na(unit_multiplier)) %>% pull(unit_raw) %>% table()
    message("  Dropping ", n_drop_unit, " rows with unusable units:")
    print(dropped_units)
}

d <- d %>%
    filter(!is.na(unit_multiplier))

# ---- 6. Parse values and censor codes ----

# Naïades / Hub'Eau code_remarque_analyse:
#   1 = "résultat correct"
#   2 = "résultat inférieur au seuil de quantification" (left-censored)
#   3 = "résultat supérieur au seuil de quantification" (right-censored)
#  10 = "résultat inférieur au seuil de détection" (left-censored)
#   0 = absence of remark

d <- d %>%
    mutate(
        censor_side = case_when(
            qual_code %in% c("2", "10") ~ "left",
            qual_code == "3"            ~ "right",
            str_detect(result_raw, "^\\s*<") ~ "left",
            str_detect(result_raw, "^\\s*>") ~ "right",
            TRUE ~ NA_character_
        ),
        val = as.numeric(str_replace_all(result_raw, "[<>]", "")) * unit_multiplier
    )

# ---- 7. Parse dates ----

d <- d %>%
    mutate(
        date = as.Date(parse_date_time(date_raw,
                                        orders = c("ymd", "ymd HMS", "dmy", "dmy HMS"),
                                        quiet = TRUE)),
        time_local = if_else(
            !is.na(time_raw) & nchar(trimws(as.character(time_raw))) > 0,
            as.character(time_raw),
            NA_character_
        )
    ) %>%
    filter(!is.na(date))

# ---- 8. Map parameters ----

d <- d %>%
    inner_join(param_map, by = "code_parametre")

message("  ", nrow(d), " rows after parameter mapping.")

# ---- 9. Join station coordinates ----

d <- d %>%
    left_join(stns_clean %>% select(code_station, lat, lon, waterbody_name, river_name, region),
              by = "code_station")

n_no_coords <- sum(is.na(d$lat) | is.na(d$lon))
if (n_no_coords > 0) {
    warning(n_no_coords, " rows have no station coordinates — dropping them.")
    d <- d %>% filter(!is.na(lat), !is.na(lon))
}

# ---- 10. Assemble final columns ----

# Hub'Eau is exclusively French data (metropolitan + overseas territories).
# Derive loc_type from the "support" field (sampling matrix) or station type.
# Naïades support codes:
#   "3" or containing "eau" -> water (river/stream by default for this API)
#   The qualite_rivieres API is specifically for rivers/streams.

out <- d %>%
    mutate(
        site_id = paste0("hubeau_", code_station),
        state   = "France",
        # state   = coalesce(region, "France"),
        loc_type = case_when(
            str_detect(support_raw, regex("lac|lake|plan d'eau", ignore_case = TRUE)) ~ "lake",
            str_detect(support_raw, regex("estuai|lagune|transitoire", ignore_case = TRUE)) ~ "estuary",
            str_detect(waterbody_name, regex("lac\\b|\\bétang\\b|\\bplan d'eau", ignore_case = TRUE)) ~ "lake",
            str_detect(waterbody_name, regex("estuai|lagune", ignore_case = TRUE)) ~ "estuary",
            str_detect(waterbody_name, regex("canal\\b", ignore_case = TRUE)) ~ "canal",
            !is.na(river_name) & nchar(trimws(river_name)) > 0 ~ "river/stream",
            # Default: this API is "qualite_rivieres" — river/stream monitoring
            TRUE ~ "river/stream"
        ),
        BWCat    = NA_character_,
        unit     = "CFU/100mL",
        orig_unit = coalesce(unit_raw, "n/100mL"),
        org      = "Naïades",
        method   = method_raw,
        source   = "Hub'Eau",
        USGSpcode = NA_character_
    ) %>%
    filter(!is.na(val), val >= 0) %>%
    select(date, time_local, var, val, site_id, lat, lon, state, loc_type,
           BWCat, unit, orig_unit, org, method, censor_side, source, USGSpcode) %>%
    distinct()

message("Final munged dataset: ", nrow(out), " rows, ",
        n_distinct(out$site_id), " sites, ",
        n_distinct(out$var), " variables.")

write_feather(out, file.path(mungedir, 'hubeau.feather'))
message("Done. Output written to ", file.path(mungedir, 'hubeau.feather'))
