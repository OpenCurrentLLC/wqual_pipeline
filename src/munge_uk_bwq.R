library(dplyr)
library(readr)
library(feather)
library(stringr)
library(lubridate)
library(tidyr)

source('src/helpers.R')

paths <- read.csv('cfg/paths.csv')
rawdir   <- file.path(filter(paths, name == 'rawdir')$path, 'uk_bwq')
mungedir <- filter(paths, name == 'mungedir')$path
dir.create(mungedir, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Read raw sample data ----

samples_file <- file.path(rawdir, "uk_bwq_samples.csv")
if (!file.exists(samples_file)) stop("Samples file not found: ", samples_file)

d_raw <- read_csv(samples_file, show_col_types = FALSE,
                   col_types = cols(.default = col_character()))
message("Read ", nrow(d_raw), " raw sample rows.")
message("  Columns: ", paste(names(d_raw), collapse = ", "))

# ---- 2. Identify columns ----
# Open WIMS data is in LONG format: each row is one determinand result.
# Key columns (typical names):
#   sample.samplingPoint.notation — site ID
#   sample.samplingPoint.label — site name
#   sample.sampleDateTime — date/time
#   determinand.notation — determinand code (0085, 0086, 6421, 0087)
#   determinand.label — determinand name
#   result — numeric value
#   determinand.unit.label — unit
#   sample.samplingPoint.lat — latitude
#   sample.samplingPoint.long — longitude
#   sample.samplingPoint.easting — BNG easting
#   sample.samplingPoint.northing — BNG northing
#   sample.purpose.label — purpose (e.g. "Bathing Water Compliance")
#   sample.samplingPoint.area.label — area name

find_col <- function(df, candidates) {
    # Case-insensitive, partial match
    nms <- names(df)
    for (cand in candidates) {
        hit <- nms[str_detect(nms, regex(cand, ignore_case = TRUE))]
        if (length(hit) > 0) return(hit[1])
    }
    NA_character_
}

# Check if data is in Open WIMS long format (has determinand column)
col_det_code  <- find_col(d_raw, c("determinand\\.notation", "determinand\\.definition"))
col_det_label <- find_col(d_raw, c("determinand\\.prefLabel", "determinand\\.label"))
col_result    <- find_col(d_raw, c("^result$"))
col_unit_label <- find_col(d_raw, c("^unit$", "determinand\\.unit\\.label", "unit\\.label"))
col_datetime  <- find_col(d_raw, c("^phenomenonTime$", "sampleDateTime",
                                     "sample\\.sampleDateTime", "dateTime"))
col_date      <- find_col(d_raw, c("^date$", "sampleDate"))
col_sp_id     <- find_col(d_raw, c("^samplingPoint$", "samplingPoint\\.notation",
                                     "samplingPoint_id"))
col_sp_label  <- find_col(d_raw, c("samplingPoint\\.prefLabel", "samplingPoint\\.label",
                                     "samplingPoint_label"))
col_lat       <- find_col(d_raw, c("samplingPoint\\.lat", "^lat"))
col_lon       <- find_col(d_raw, c("samplingPoint\\.long", "^long", "^lon"))
col_easting   <- find_col(d_raw, c("samplingPoint\\.easting", "easting"))
col_northing  <- find_col(d_raw, c("samplingPoint\\.northing", "northing"))
col_purpose   <- find_col(d_raw, c("^samplingPurpose$", "purpose\\.label", "purpose"))
col_area      <- find_col(d_raw, c("samplingPoint\\.area$", "area\\.label", "area\\.notation"))
col_region    <- find_col(d_raw, c("samplingPoint\\.region$", "region"))
col_qualifier <- find_col(d_raw, c("resultQualifier\\.notation", "qualifier"))
col_material  <- find_col(d_raw, c("^sampleMaterialType$", "sampleMaterial"))
col_sp_type   <- find_col(d_raw, c("samplingPoint\\.samplingPointType", "samplingPointType"))

is_long_format <- !is.na(col_det_code) || !is.na(col_det_label)

message("  Data format: ", if (is_long_format) "LONG (Open WIMS)" else "WIDE (BWQ profiles)")
message("  Determinand code column: ", col_det_code)
message("  Determinand label column: ", col_det_label)
message("  Result column: ", col_result)
message("  DateTime column: ", col_datetime)
message("  Lat column: ", col_lat)
message("  Lon column: ", col_lon)
message("  Easting column: ", col_easting)
message("  Northing column: ", col_northing)
message("  Purpose column: ", col_purpose)
message("  Material type column: ", col_material)
message("  SP type column: ", col_sp_type)
message("  Region column: ", col_region)

# ---- 3. Read site metadata if available ----

sites_file <- file.path(rawdir, "uk_bwq_sites.csv")
has_sites <- file.exists(sites_file)

if (has_sites) {
    sites <- read_csv(sites_file, show_col_types = FALSE,
                       col_types = cols(.default = col_character()))
    message("  Read ", nrow(sites), " site metadata rows.")
    message("  Site columns: ", paste(names(sites), collapse = ", "))
}

# ---- 4. Process data (long vs wide format) ----

date_col_to_use <- if (!is.na(col_datetime)) col_datetime else col_date

if (is.na(date_col_to_use)) {
    stop("Could not find a date/datetime column.\n",
         "  Available: ", paste(names(d_raw), collapse = ", "))
}

if (is_long_format) {
    # ---- Open WIMS long format ----
    message("  Processing Open WIMS long-format data ...")

    # Map determinand codes/labels to harmonized variable names
    det_col <- if (!is.na(col_det_code)) col_det_code else col_det_label

    d <- d_raw %>%
        mutate(
            det_id = if (!is.na(col_det_code)) as.character(.data[[col_det_code]]) else NA_character_,
            det_name = if (!is.na(col_det_label)) as.character(.data[[col_det_label]]) else NA_character_,
            var = case_when(
                # E. coli variants
                det_id %in% c("0936", "0938", "0939", "2344", "2345",
                              "2346", "2347", "2348") ~ "Escherichia coli",
                # Faecal coliforms
                det_id == "0937" ~ "Fecal coliforms",
                # Total coliforms
                det_id %in% c("1503", "0940", "0941", "2328", "2329",
                              "2330", "2331") ~ "Total coliforms",
                # Enterococci
                det_id %in% c("3722", "3723") ~ "Intestinal enterococci",
                # Fallback: match by name
                str_detect(det_name, regex("e\\.?\\s*coli|escherichia", ignore_case = TRUE)) ~ "Escherichia coli",
                str_detect(det_name, regex("faecal coliform|fecal coliform", ignore_case = TRUE)) ~ "Fecal coliforms",
                str_detect(det_name, regex("total coliform|coliforms.*total", ignore_case = TRUE)) ~ "Total coliforms",
                str_detect(det_name, regex("enterococc", ignore_case = TRUE)) ~ "Intestinal enterococci",
                TRUE ~ NA_character_
            )
        ) %>%
        filter(!is.na(var))

    message("  ", nrow(d), " rows after variable mapping.")
    message("  Variable breakdown:")
    print(table(d$var, useNA = "ifany"))

    # Parse result value — strip <> before converting to numeric
    result_col <- if (!is.na(col_result)) col_result else find_col(d, c("^result$", "value"))
    d <- d %>%
        mutate(
            result_raw = as.character(.data[[result_col]]),
            val = as.numeric(str_replace_all(result_raw, "[<>]", ""))
        )

    # Parse dates
    d <- d %>%
        mutate(
            datetime_parsed = parse_date_time(.data[[date_col_to_use]],
                                               orders = c("ymd HMS", "ymd HM", "ymd T",
                                                          "ymd", "dmy HMS", "dmy"),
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

    # Filter out sewage/effluent/trade samples — not environmental water quality
    n_before <- nrow(d)
    d <- d %>%
        filter(
            is.na(.data[[col_material]]) |
            !str_detect(.data[[col_material]], regex("sewage|effluent|trade|sludge|crude", ignore_case = TRUE))
        )
    message("  Dropped ", n_before - nrow(d), " sewage/effluent/trade rows.")

    # Extract site info
    d <- d %>%
        mutate(
            sp_id = if (!is.na(col_sp_id)) as.character(.data[[col_sp_id]]) else NA_character_,
            sp_label = if (!is.na(col_sp_label)) as.character(.data[[col_sp_label]]) else NA_character_,
            lat = if (!is.na(col_lat)) as.numeric(.data[[col_lat]]) else NA_real_,
            lon = if (!is.na(col_lon)) as.numeric(.data[[col_lon]]) else NA_real_,
            easting = if (!is.na(col_easting)) as.numeric(.data[[col_easting]]) else NA_real_,
            northing = if (!is.na(col_northing)) as.numeric(.data[[col_northing]]) else NA_real_,
            area_label = if (!is.na(col_area)) as.character(.data[[col_area]]) else NA_character_,
            region_label = if (!is.na(col_region)) as.character(.data[[col_region]]) else NA_character_,
            purpose_label = if (!is.na(col_purpose)) as.character(.data[[col_purpose]]) else NA_character_,
            material_type = if (!is.na(col_material)) as.character(.data[[col_material]]) else NA_character_,
            sp_type_label = if (!is.na(col_sp_type)) as.character(.data[[col_sp_type]]) else NA_character_,
            orig_unit = if (!is.na(col_unit_label)) as.character(.data[[col_unit_label]]) else "CFU/100mL"
        )

    # Censoring from qualifier and/or result string
    d <- d %>%
        mutate(
            qualifier_raw = if (!is.na(col_qualifier)) as.character(.data[[col_qualifier]]) else NA_character_,
            censor_side = case_when(
                qualifier_raw == "<" ~ "left",
                qualifier_raw == ">" ~ "right",
                str_detect(result_raw, "^\\s*<") ~ "left",
                str_detect(result_raw, "^\\s*>") ~ "right",
                !is.na(val) & val == 0 ~ "left",
                TRUE ~ NA_character_
            )
        )

    d_long <- d

} else {
    # ---- BWQ profiles wide format (fallback) ----
    message("  Processing BWQ profiles wide-format data ...")

    col_ecoli  <- find_col(d_raw, c("escherichiaColi", "escherichiaColiCount",
                                      "e\\.?coli", "EC_count"))
    col_entero <- find_col(d_raw, c("intestinalEnterococci", "intestinalEnterococciCount",
                                      "IE_count", "enterococci"))
    col_bw_id  <- find_col(d_raw, c("bathingWater$", "bathingWater\\.notation"))
    col_country <- find_col(d_raw, c("country", "countryProfile"))

    d <- d_raw %>%
        mutate(
            datetime_parsed = parse_date_time(.data[[date_col_to_use]],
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

    val_cols <- c()
    var_map <- c()
    if (!is.na(col_ecoli)) {
        d <- d %>% mutate(val_ecoli = as.numeric(.data[[col_ecoli]]))
        val_cols <- c(val_cols, "val_ecoli")
        var_map <- c(var_map, val_ecoli = "Escherichia coli")
    }
    if (!is.na(col_entero)) {
        d <- d %>% mutate(val_entero = as.numeric(.data[[col_entero]]))
        val_cols <- c(val_cols, "val_entero")
        var_map <- c(var_map, val_entero = "Intestinal enterococci")
    }

    if (length(val_cols) == 0) {
        stop("Could not find E. coli or Enterococci columns.\n",
             "  Available: ", paste(names(d_raw), collapse = ", "))
    }

    d <- d %>%
        mutate(
            sp_id = if (!is.na(col_sp_id)) as.character(.data[[col_sp_id]]) else
                    if (!is.na(col_bw_id)) as.character(.data[[col_bw_id]]) else NA_character_,
            sp_label = if (!is.na(col_sp_label)) as.character(.data[[col_sp_label]]) else NA_character_,
            lat = if (!is.na(col_lat)) as.numeric(.data[[col_lat]]) else NA_real_,
            lon = if (!is.na(col_lon)) as.numeric(.data[[col_lon]]) else NA_real_,
            easting = if (!is.na(col_easting)) as.numeric(.data[[col_easting]]) else NA_real_,
            northing = if (!is.na(col_northing)) as.numeric(.data[[col_northing]]) else NA_real_,
            area_label = if (!is.na(col_country)) as.character(.data[[col_country]]) else NA_character_,
            orig_unit = "CFU/100mL"
        )

    d_long <- d %>%
        pivot_longer(
            cols = all_of(names(var_map)),
            names_to = "var_key",
            values_to = "val"
        ) %>%
        mutate(var = recode(var_key, !!!var_map)) %>%
        filter(!is.na(val)) %>%
        select(-var_key) %>%
        mutate(censor_side = case_when(
            val == 0 ~ "left",
            TRUE ~ NA_character_
        ))
}

# ---- 5. Resolve coordinates ----

# Convert BNG easting/northing to WGS84 where lat/lon missing
needs_conversion <- !is.na(d_long$easting) & !is.na(d_long$northing) &
                    (is.na(d_long$lat) | is.na(d_long$lon))

if (any(needs_conversion)) {
    message("  Converting ", sum(needs_conversion), " BNG easting/northing to WGS84 ...")
    bng_pts <- d_long[needs_conversion, ] %>%
        sf::st_as_sf(coords = c("easting", "northing"), crs = 27700, remove = FALSE) %>%
        sf::st_transform(4326)
    crds <- sf::st_coordinates(bng_pts)
    d_long$lon[needs_conversion] <- crds[, 1]
    d_long$lat[needs_conversion] <- crds[, 2]
}

d_long <- d_long %>%
    filter(!is.na(lat), !is.na(lon))

# ---- 6. Derive state (country within UK) ----

# Diagnostic: check material types and SP types for loc_type derivation
message("  Sample material types: ", paste(head(unique(d_long$material_type), 15), collapse = ", "))
message("  SP types: ", paste(head(unique(d_long$sp_type_label), 15), collapse = ", "))
message("  Regions: ", paste(head(unique(d_long$region_label), 15), collapse = ", "))

d_long <- d_long %>%
    mutate(state = case_when(
        str_detect(region_label, regex("wales|cymru", ignore_case = TRUE)) ~ "Wales",
        str_detect(region_label, regex("scotland|alba|sepa", ignore_case = TRUE)) ~ "Scotland",
        str_detect(region_label, regex("northern.ireland|ulster|niea", ignore_case = TRUE)) ~ "Northern Ireland",
        str_detect(area_label, regex("wales|cymru", ignore_case = TRUE)) ~ "Wales",
        str_detect(area_label, regex("scotland|alba", ignore_case = TRUE)) ~ "Scotland",
        str_detect(area_label, regex("northern.ireland|ulster", ignore_case = TRUE)) ~ "Northern Ireland",
        str_detect(sp_id, regex("^ukl", ignore_case = TRUE)) ~ "Wales",
        str_detect(sp_id, regex("^ukm", ignore_case = TRUE)) ~ "Scotland",
        str_detect(sp_id, regex("^ukn", ignore_case = TRUE)) ~ "Northern Ireland",
        # All EA regions (Anglian, Midlands, South West, etc.) are England
        !is.na(region_label) ~ "England",
        TRUE ~ "England"
    ))

# ---- 7. Assemble final columns ----

out <- d_long %>%
    mutate(
        site_id   = paste0("uk_bwq_", coalesce(sp_id,
                           paste0(round(lat, 5), "_", round(lon, 5)))),
        loc_type  = case_when(
            # Material type is the most reliable indicator
            str_detect(material_type, regex("river|running|stream", ignore_case = TRUE)) ~ "river/stream",
            str_detect(material_type, regex("pond|lake|reservoir|standing|loch", ignore_case = TRUE)) ~ "lake",
            str_detect(material_type, regex("sea|coast|marine|saline|tidal", ignore_case = TRUE)) ~ "ocean",
            str_detect(material_type, regex("estuar|transitional", ignore_case = TRUE)) ~ "estuary",
            str_detect(material_type, regex("canal", ignore_case = TRUE)) ~ "canal",
            str_detect(material_type, regex("ground", ignore_case = TRUE)) ~ "groundwater/well",
            str_detect(material_type, regex("storm|drain|surface drain", ignore_case = TRUE)) ~ "ditch",
            # Fall back to sampling point type
            str_detect(sp_type_label, regex("freshwater.*river|river", ignore_case = TRUE)) ~ "river/stream",
            str_detect(sp_type_label, regex("freshwater.*lake|lake|pond|reservoir", ignore_case = TRUE)) ~ "lake",
            str_detect(sp_type_label, regex("freshwater.*bathing", ignore_case = TRUE)) ~ "lake",
            str_detect(sp_type_label, regex("saline.*bathing|designated bathing", ignore_case = TRUE)) ~ "ocean",
            str_detect(sp_type_label, regex("saline|sea|coast|marine|shellfish", ignore_case = TRUE)) ~ "ocean",
            str_detect(sp_type_label, regex("estuar|transitional", ignore_case = TRUE)) ~ "estuary",
            str_detect(sp_type_label, regex("canal", ignore_case = TRUE)) ~ "canal",
            str_detect(sp_type_label, regex("ground|borehole|spring", ignore_case = TRUE)) ~ "groundwater/well",
            str_detect(sp_type_label, regex("sewage|effluent|discharge", ignore_case = TRUE)) ~ "other",
            # Fall back to site label
            str_detect(sp_label, regex("lake|loch|llyn|reservoir", ignore_case = TRUE)) ~ "lake",
            str_detect(sp_label, regex("river|stream|brook|beck|burn", ignore_case = TRUE)) ~ "river/stream",
            TRUE ~ NA_character_
        ),
        BWCat     = NA_character_,
        unit      = "CFU/100mL",
        orig_unit = coalesce(orig_unit, "CFU/100mL"),
        org       = "Environment Agency",
        method    = NA_character_,
        source    = "UK Open WIMS",
        USGSpcode = NA_character_
    ) %>%
    filter(!is.na(val), val >= 0) %>%
    select(date, time_local, var, val, site_id, lat, lon, state, loc_type,
           BWCat, unit, orig_unit, org, method, censor_side, source, USGSpcode) %>%
    distinct()

message("Final munged dataset: ", nrow(out), " rows, ",
        n_distinct(out$site_id), " sites, ",
        n_distinct(out$var), " variables.")

# Breakdown by country
out %>% count(state) %>% print()

write_feather(out, file.path(mungedir, 'uk_bwq.feather'))
message("Done. Output written to ", file.path(mungedir, 'uk_bwq.feather'))
