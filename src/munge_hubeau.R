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

d_raw <- purrr::map_dfr(analysis_files, read_csv, show_col_types = FALSE)
message("Read ", nrow(d_raw), " raw analysis rows from ", length(analysis_files), " files.")

# ---- 2. Read station metadata for coordinates ----

stn_file <- file.path(rawdir, 'hubeau_stations.csv')
if (!file.exists(stn_file)) stop("Station file not found: ", stn_file)

stns <- read_csv(stn_file, show_col_types = FALSE)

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

stns_clean <- stns %>%
    select(code_station = !!sym(stn_code_col),
           lat = !!sym(lat_col),
           lon = !!sym(lon_col)) %>%
    filter(!is.na(lat), !is.na(lon)) %>%
    distinct(code_station, .keep_all = TRUE)

message("  ", nrow(stns_clean), " stations with coordinates.")

# ---- 3. Map Sandre parameter codes to harmonized variable names ----

param_map <- tribble(
    ~code_parametre, ~var,
    1338L,           "Escherichia coli",
    1339L,           "Intestinal enterococci",
    1951L,           "Total coliforms",
    1952L,           "Fecal coliforms"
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

# ---- 5. Build tidy data frame ----

d <- d_raw %>%
    transmute(
        code_station = as.character(!!sym(col_station)),
        code_parametre = as.integer(!!sym(col_param)),
        result_raw = as.character(!!sym(col_result)),
        date_raw = !!sym(col_date),
        time_raw = if (!is.na(col_time)) !!sym(col_time) else NA_character_,
        unit_raw = if (!is.na(col_unit)) as.character(!!sym(col_unit)) else NA_character_,
        method_raw = if (!is.na(col_method)) as.character(!!sym(col_method)) else NA_character_,
        qual_code = if (!is.na(col_qual)) as.character(!!sym(col_qual)) else NA_character_,
        commune = if (!is.na(col_commune)) as.character(!!sym(col_commune)) else NA_character_,
        dept = if (!is.na(col_dept)) as.character(!!sym(col_dept)) else NA_character_
    )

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
        val = as.numeric(str_replace_all(result_raw, "[<>]", ""))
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
    left_join(stns_clean, by = "code_station")

n_no_coords <- sum(is.na(d$lat) | is.na(d$lon))
if (n_no_coords > 0) {
    warning(n_no_coords, " rows have no station coordinates — dropping them.")
    d <- d %>% filter(!is.na(lat), !is.na(lon))
}

# ---- 10. Assemble final columns ----

out <- d %>%
    mutate(
        site_id = paste0("hubeau_", code_station),
        state   = coalesce(dept, commune, NA_character_),
        loc_type = NA_character_,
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
