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

# The stations file has TWO coordinate representations:
#   coordonnee_x / coordonnee_y -> Lambert-93 (EPSG:2154), in metres
#   longitude   / latitude      -> WGS 84 (EPSG:4326), decimal degrees
# We want WGS 84 decimal degrees, so use longitude/latitude directly.
stns_clean <- stns %>%
    transmute(code_station   = as.character(code_station),
              lat            = as.numeric(latitude),
              lon            = as.numeric(longitude),
              waterbody_name = as.character(nom_masse_deau),
              river_name     = as.character(nom_cours_eau),
              region         = as.character(libelle_region)) %>%
    filter(!is.na(lat), !is.na(lon),
           lat >= -90, lat <= 90, lon >= -180, lon <= 180) %>%
    distinct(code_station, .keep_all = TRUE)

message("  ", nrow(stns_clean), " stations with coordinates.")
message("  Sample waterbody names: ", paste(head(unique(stns_clean$waterbody_name), 10), collapse = ", "))

# ---- 3. Map Sandre parameter codes to harmonized variable names ----

param_map <- tribble(
    ~code_parametre, ~var,
    1449L,           "Escherichia coli",
    2251L,           "Escherichia coli",
    1447L,           "Total coliforms",
    1448L,           "Fecal coliforms",
    6455L,           "Intestinal enterococci",
    5479L,           "Fecal Streptococcus Group Bacteria"
)

# ---- 4. Diagnostic: check parameter codes actually present ----

message("  Unique code_parametre values in raw data:")
param_vals <- sort(unique(as.integer(d_raw$code_parametre)))
message("    ", paste(head(param_vals, 50), collapse = ", "),
        if (length(param_vals) > 50) paste0(" ... (", length(param_vals), " total)") else "")

# Filter to ONLY our target microbial parameter codes BEFORE building the tidy frame.
# The API may have returned other parameters from the same sampling operations.
target_codes <- c("1449", "2251", "1447", "1448", "6455", "5479")
d_raw <- d_raw %>%
    filter(as.character(code_parametre) %in% target_codes)
message("  ", nrow(d_raw), " rows after filtering to microbial parameter codes.")

if (nrow(d_raw) == 0) {
    stop("No rows match microbial parameter codes (1449, 2251, 1447, 1448, 6455, 5479).\n",
         "  The API may not be filtering by code_parametre. Check raw data.")
}

# ---- 5. Build tidy data frame ----
# Method information: Hub'Eau exposes three method columns. We concatenate the
# non-empty ones into a single string so the analytical, fractionation, and
# extraction methods all survive harmonization.

d <- d_raw %>%
    transmute(
        code_station   = as.character(code_station),
        code_parametre = as.integer(code_parametre),
        param_name     = as.character(libelle_parametre),
        result_raw     = as.character(resultat),
        date_raw       = date_prelevement,
        time_raw       = as.character(heure_prelevement),
        unit_raw       = as.character(symbole_unite),
        qual_code      = as.character(code_remarque),
        method_analyse       = as.character(nom_methode_analyse),
        method_fractionnement = as.character(nom_methode_fractionnement),
        method_extraction    = as.character(nom_methode_extraction),
        method_code    = as.character(code_methode_analyse),
        support_raw    = as.character(code_support),
        support_label  = as.character(libelle_support)
    ) %>%
    mutate(method_raw = {
        parts <- list(
            ifelse(!is.na(method_analyse) & nzchar(method_analyse),
                   paste0("analyse: ", method_analyse), NA_character_),
            ifelse(!is.na(method_fractionnement) & nzchar(method_fractionnement),
                   paste0("fractionnement: ", method_fractionnement), NA_character_),
            ifelse(!is.na(method_extraction) & nzchar(method_extraction),
                   paste0("extraction: ", method_extraction), NA_character_)
        )
        apply(do.call(cbind, parts), 1, function(x) {
            x <- x[!is.na(x)]
            if (length(x) == 0) NA_character_ else paste(x, collapse = "; ")
        })
    })

# ---- 5b. Filter to water samples ----
# Sandre support codes (nomenclature 3) seen in this dataset:
#   0 = Support inconnu, 2 = Air, 3 = Eau (water), 4 = Bryophytes,
#   6 = Sédiments, 7 = Matières en suspension, 13 = Macroinvertébrés aquatiques.
# We want water-column FIB measurements only, so keep code 3. (Sample matrix
# is the right signal for this — units like n/g would catch sediment but miss
# biota samples reported in n/(100mL).)

support_breakdown <- d %>% count(support_raw, support_label)
message("  Support code breakdown:")
print(support_breakdown)

n_before_support <- nrow(d)
d <- d %>% filter(support_raw == "3")
message("  Dropped ", n_before_support - nrow(d),
        " non-water rows (support != 3); ", nrow(d), " remain.")

# ---- 5c. Unit conversion ----
# All target units are per 100mL. Convert where possible, drop unusable.
#   n/(100mL), NPP/100mL, UFC/100mL -> already per 100mL (multiplier = 1)
#   UFC/L                            -> per litre (multiplier = 0.1)
#   n/(10L)                          -> per 10L (multiplier = 0.001)
#   n/(250mL)                        -> per 250mL (multiplier = 100/250 = 0.4)
#   Unité inconnue                   -> unknown -> DROP

message("  Unit breakdown after support filter:")
print(table(d$unit_raw, useNA = "ifany"))

d <- d %>%
    mutate(unit_multiplier = case_when(
        unit_raw %in% c("n/(100mL)", "NPP/100mL", "UFC/100mL") ~ 1,
        unit_raw == "UFC/L"      ~ 0.1,
        unit_raw == "n/(10L)"    ~ 0.001,
        unit_raw == "n/(250mL)"  ~ 100 / 250,
        TRUE ~ NA_real_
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

# Naïades / Hub'Eau code_remarque:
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
# code_support tells us the sample matrix (water/sediment/biota), not the
# waterbody type — and it's an integer code, not text — so loc_type comes
# from station metadata (waterbody_name / river_name). The qualite_rivieres
# API is river/stream monitoring, so that's the fallback.

out <- d %>%
    mutate(
        site_id = paste0("hubeau_", code_station),
        state   = "France",
        loc_type = case_when(
            str_detect(waterbody_name, regex("\\blac\\b|\\bétang\\b|plan d'eau|réservoir|retenue",
                                              ignore_case = TRUE)) ~ "lake",
            str_detect(waterbody_name, regex("estuai|lagune|transition",
                                              ignore_case = TRUE)) ~ "estuary",
            str_detect(waterbody_name, regex("\\bcanal\\b", ignore_case = TRUE)) ~ "canal",
            !is.na(river_name) & nchar(trimws(river_name)) > 0 ~ "river/stream",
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
