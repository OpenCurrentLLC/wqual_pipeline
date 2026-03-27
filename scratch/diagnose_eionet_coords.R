## -----------------------------------------------------------
## diagnose_eionet_coords.R
##
## Scans downloaded Eionet XML and GML files to catalog:
##   - CRS / srsName declarations
##   - Coordinate field names and value ranges
##   - Likely axis-order issues (lat/lon swap)
##   - Per-country summaries of coordinate anomalies
##
## Run interactively or via: Rscript scratch/diagnose_eionet_coords.R
## -----------------------------------------------------------

library(xml2)
library(dplyr)
library(purrr)
library(stringr)
library(readr)
library(tidyr)

source("src/helpers.R")

paths <- read.csv("cfg/paths.csv")
rawdir <- file.path(filter(paths, name == "rawdir")$path, "eionet")

ff <- list.files(rawdir, full.names = TRUE, recursive = TRUE)

# ============================================================
# PART A: Scan XML "identified" files for coordinate metadata
# ============================================================

xml_files <- str_subset(ff, regex("\\.xml$", ignore_case = TRUE))
message("Total XML files: ", length(xml_files))

scan_xml_coords <- function(file) {
  tryCatch({
    doc <- read_xml(file)

    # Check if this is an "identified" file (has coordinate fields)
    has_coords <- has_any_local(doc, COORD_KEYS)
    if (!has_coords) return(NULL)

    coord_nodes <- xml_find_all(doc, xpath_for_local_names(COORD_KEYS))
    if (length(coord_nodes) == 0) return(NULL)

    row_nodes <- unique(xml_parent(coord_nodes))

    rows <- map_dfr(row_nodes, function(row) {
      lon_raw <- get_text_local(row, LONGITUDE_KEYS)
      lat_raw <- get_text_local(row, LATITUDE_KEYS)
      coordsys <- get_text_local(row, COORDSYS_KEYS)
      bwid <- get_text_local(row, BWID_KEYS)

      # Also check what specific element names are present
      lon_elem <- NA_character_
      lat_elem <- NA_character_
      for (k in LONGITUDE_KEYS) {
        nd <- xml_find_first(row, sprintf(".//*[local-name()='%s']", k))
        if (!inherits(nd, "xml_missing")) { lon_elem <- k; break }
      }
      for (k in LATITUDE_KEYS) {
        nd <- xml_find_first(row, sprintf(".//*[local-name()='%s']", k))
        if (!inherits(nd, "xml_missing")) { lat_elem <- k; break }
      }

      tibble(
        BWID = bwid,
        lon_raw = lon_raw,
        lat_raw = lat_raw,
        coordsys = coordsys,
        lon_element = lon_elem,
        lat_element = lat_elem
      )
    })

    rows$file <- file
    rows
  }, error = function(e) {
    tibble(file = file, error = conditionMessage(e))
  })
}

message("Scanning XML files for coordinate metadata...")
xml_coord_data <- map(xml_files, scan_xml_coords, .progress = TRUE)
xml_coords <- bind_rows(compact(xml_coord_data))

message("XML files with coordinates: ", n_distinct(xml_coords$file))

# Parse to numeric for analysis
xml_coords <- xml_coords %>%
  filter(!is.na(lon_raw), !is.na(lat_raw),
         nchar(lon_raw) > 1, nchar(lat_raw) > 1) %>%
  mutate(
    lon_dd = tryCatch(coord_to_dd(lon_raw, type = "lon"), warning = function(w) NA_real_),
    lat_dd = tryCatch(coord_to_dd(lat_raw, type = "lat"), warning = function(w) NA_real_)
  )

# Suppress warnings for batch conversion
xml_coords$lon_dd <- suppressWarnings(coord_to_dd(xml_coords$lon_raw, type = "lon"))
xml_coords$lat_dd <- suppressWarnings(coord_to_dd(xml_coords$lat_raw, type = "lat"))

xml_coords <- xml_coords %>%
  mutate(
    country = str_extract(file, paste0(rawdir, "/([^/]+)"), group = 1),
    # Flag potential issues
    epsg = purrr::map_int(coordsys, function(cs) {
      if (is.na(cs) || cs == "") return(NA_integer_)
      if (grepl("^\\d{4,5}$", cs)) return(as.integer(cs))
      code <- extract_epsg(cs)
      if (!is.na(code)) return(code)
      cs_lower <- tolower(trimws(cs))
      if (cs_lower %in% c("wgs84", "wgs 84", "wgs-84")) return(4326L)
      if (cs_lower %in% c("etrs89", "etrs-89", "etrs 89")) return(4258L)
      NA_integer_
    }),
    is_geographic = is.na(epsg) | epsg %in% c(4326L, 4258L),
    # For geographic CRS, check if coords look swapped
    # European bbox: lat ~35-72, lon ~-25-45
    lat_in_europe = lat_dd >= 25 & lat_dd <= 75,
    lon_in_europe = lon_dd >= -30 & lon_dd <= 50,
    # Would swapping fix it?
    swap_lat_in_europe = lon_dd >= 25 & lon_dd <= 75,
    swap_lon_in_europe = lat_dd >= -30 & lat_dd <= 50,
    looks_swapped = is_geographic & !lat_in_europe & !lon_in_europe &
                    swap_lat_in_europe & swap_lon_in_europe,
    # Coords outside any reasonable range
    looks_projected = is_geographic & (abs(lat_dd) > 90 | abs(lon_dd) > 180)
  )

# ============================================================
# PART B: Scan GML files for srsName and axis order clues
# ============================================================

gml_files <- str_subset(ff, regex("\\.gml$", ignore_case = TRUE))
message("\nTotal GML files: ", length(gml_files))

scan_gml_crs <- function(file) {
  tryCatch({
    doc <- read_xml(file)

    # Collect all srsName attributes
    srs_nodes <- xml_find_all(doc, "//*[@srsName]")
    srs_values <- unique(xml_attr(srs_nodes, "srsName"))

    # Collect a sample of <gml:pos> values
    pos_nodes <- xml_find_all(doc, ".//*[local-name()='pos']")
    pos_sample <- head(xml_text(pos_nodes), 20)

    # Also check for <gml:coordinates>
    coord_nodes_gml <- xml_find_all(doc, ".//*[local-name()='coordinates']")
    coord_sample <- head(xml_text(coord_nodes_gml), 20)

    # Parse first few pos values to check ranges
    pos_parsed <- map(pos_sample, function(p) {
      p <- str_replace_all(p, ",", " ")
      vals <- as.numeric(str_split(str_squish(p), "\\s+")[[1]])
      if (length(vals) >= 2) tibble(v1 = vals[1], v2 = vals[2])
      else NULL
    })
    pos_df <- bind_rows(compact(pos_parsed))

    if (nrow(pos_df) > 0) {
      pos_df$file <- file
      pos_df$srs <- paste(srs_values, collapse = "; ")
      pos_df$epsg <- extract_epsg(srs_values[1])
    } else {
      pos_df <- tibble(
        file = file,
        srs = paste(srs_values, collapse = "; "),
        epsg = extract_epsg(srs_values[1]),
        v1 = NA_real_, v2 = NA_real_
      )
    }

    pos_df
  }, error = function(e) {
    tibble(file = file, error = conditionMessage(e))
  })
}

message("Scanning GML files for CRS and axis order...")
gml_crs_data <- map(gml_files, scan_gml_crs, .progress = TRUE)
gml_crs <- bind_rows(gml_crs_data)

gml_crs <- gml_crs %>%
  mutate(
    country = str_extract(file, paste0(rawdir, "/([^/]+)"), group = 1),
    is_geographic = is.na(epsg) | epsg %in% c(4326L, 4258L),
    # For geographic CRS in GML, spec says axis order is lat,lon
    # So v1 should be lat (25-75 for Europe), v2 should be lon (-30-50)
    v1_is_lat_range = v1 >= 25 & v1 <= 75,
    v2_is_lon_range = v2 >= -30 & v2 <= 50,
    v1_is_lon_range = v1 >= -30 & v1 <= 50,
    v2_is_lat_range = v2 >= 25 & v2 <= 75,
    # Standard GML axis order: v1=lat, v2=lon
    standard_order_ok = is_geographic & v1_is_lat_range & v2_is_lon_range,
    # Reversed: v1=lon, v2=lat (producer violated spec)
    reversed_order_ok = is_geographic & v1_is_lon_range & v2_is_lat_range,
    # Neither works (projected or garbage)
    neither_works = is_geographic & !standard_order_ok & !reversed_order_ok
  )

# ============================================================
# PART C: Summary reports
# ============================================================

message("\n========================================")
message("XML COORDINATE DIAGNOSTICS")
message("========================================\n")

# CRS values encountered
message("--- Unique CRS / Coordsys values ---")
xml_coords %>%
  count(coordsys, epsg, sort = TRUE) %>%
  print(n = 50)

# Element names used
message("\n--- Coordinate element names used ---")
xml_coords %>%
  count(lon_element, lat_element, sort = TRUE) %>%
  print(n = 30)

# Per-country coordinate ranges (geographic CRS only)
message("\n--- Per-country coordinate ranges (geographic CRS) ---")
xml_country_ranges <- xml_coords %>%
  filter(is_geographic, !is.na(lon_dd), !is.na(lat_dd)) %>%
  group_by(country) %>%
  summarize(
    n = n(),
    lat_min = min(lat_dd, na.rm = TRUE),
    lat_max = max(lat_dd, na.rm = TRUE),
    lon_min = min(lon_dd, na.rm = TRUE),
    lon_max = max(lon_dd, na.rm = TRUE),
    n_outside_europe = sum(!lat_in_europe | !lon_in_europe, na.rm = TRUE),
    n_looks_swapped = sum(looks_swapped, na.rm = TRUE),
    n_looks_projected = sum(looks_projected, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(n_looks_swapped + n_looks_projected + n_outside_europe))

print(xml_country_ranges, n = 60)

# Show specific examples of suspicious coordinates
message("\n--- Sample of potentially swapped coordinates ---")
xml_coords %>%
  filter(looks_swapped) %>%
  select(country, BWID, lat_raw, lon_raw, lat_dd, lon_dd, coordsys, file) %>%
  slice_head(n = 20) %>%
  print(n = 20)

message("\n--- Sample of coordinates that look projected but CRS is geographic ---")
xml_coords %>%
  filter(looks_projected) %>%
  select(country, BWID, lat_raw, lon_raw, lat_dd, lon_dd, coordsys, epsg, file) %>%
  slice_head(n = 20) %>%
  print(n = 20)

message("\n========================================")
message("GML AXIS ORDER DIAGNOSTICS")
message("========================================\n")

message("--- srsName values encountered ---")
gml_crs %>%
  distinct(file, srs, epsg) %>%
  count(srs, epsg, sort = TRUE) %>%
  print(n = 30)

message("\n--- Per-country GML axis order analysis (geographic CRS) ---")
gml_country_axis <- gml_crs %>%
  filter(is_geographic, !is.na(v1), !is.na(v2)) %>%
  group_by(country) %>%
  summarize(
    n = n(),
    n_standard_order = sum(standard_order_ok, na.rm = TRUE),
    n_reversed_order = sum(reversed_order_ok, na.rm = TRUE),
    n_neither = sum(neither_works, na.rm = TRUE),
    pct_reversed = round(100 * n_reversed_order / n, 1),
    v1_min = min(v1), v1_max = max(v1),
    v2_min = min(v2), v2_max = max(v2),
    .groups = "drop"
  ) %>%
  arrange(desc(n_reversed_order))

print(gml_country_axis, n = 60)

message("\n--- Sample GML points with REVERSED axis order ---")
gml_crs %>%
  filter(reversed_order_ok & !standard_order_ok) %>%
  select(country, file, srs, epsg, v1, v2) %>%
  slice_head(n = 20) %>%
  print(n = 20)

message("\n--- Sample GML points where BOTH orders seem valid (ambiguous) ---")
gml_crs %>%
  filter(standard_order_ok & reversed_order_ok) %>%
  select(country, file, srs, epsg, v1, v2) %>%
  slice_head(n = 20) %>%
  print(n = 20)

# ============================================================
# PART D: Save full diagnostic tables for further analysis
# ============================================================

diag_dir <- "data/recon/eionet"
dir.create(diag_dir, recursive = TRUE, showWarnings = FALSE)

write_csv(xml_coords %>%
            select(file, country, BWID, lon_raw, lat_raw, lon_dd, lat_dd,
                   coordsys, epsg, lon_element, lat_element,
                   is_geographic, looks_swapped, looks_projected),
          file.path(diag_dir, "xml_coord_diagnostics_full.csv"))

write_csv(xml_country_ranges,
          file.path(diag_dir, "xml_coord_country_summary.csv"))

write_csv(gml_crs %>%
            select(file, country, srs, epsg, v1, v2,
                   is_geographic, standard_order_ok, reversed_order_ok, neither_works),
          file.path(diag_dir, "gml_axis_order_diagnostics.csv"))

write_csv(gml_country_axis,
          file.path(diag_dir, "gml_axis_order_country_summary.csv"))

message("\nDiagnostic CSVs written to: ", diag_dir)
message("Done.")
