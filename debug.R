# zzz <- purrr::map(french_xml_files, parse_bwq_xml)
# zzz <- purrr::map(zz[2], parse_bwq_xml)

french_gml_files <- grep('france', gml_files, value=T)
zzz <- purrr::map(french_gml_files[1], parse_gml)

# debug.R — investigate French GML coordinate issues
library(xml2)
library(dplyr)
library(stringr)
library(purrr)
library(sf)

source("src/helpers.R")

paths <- read.csv("cfg/paths.csv")
rawdir <- file.path(filter(paths, name == "rawdir")$path, "eionet")
ff <- list.files(rawdir, full.names = TRUE, recursive = TRUE)
gml_files <- str_subset(ff, regex("\\.gml$", ignore_case = TRUE))
french_gml_files <- grep("france", gml_files, value = TRUE)

# --- 1. What srsName values appear in French GML files? ---
cat("=== Checking srsName in French GML files ===\n")
for (f in french_gml_files) {
  gml <- read_xml(f)
  srs_nodes <- xml_find_all(gml, "//*[@srsName]")
  srs_vals <- unique(xml_attr(srs_nodes, "srsName"))
  cat(basename(f), ":", paste(srs_vals, collapse = ", "), "\n")
}

# --- 2. Look at raw coordinate values for one file ---
cat("\n=== Raw pos values from first French GML ===\n")
gml <- read_xml(french_gml_files[1])
features <- xml_find_all(gml, "//*[local-name()='ProtectedAreaPoint']")

sample_features <- head(features, 5)
for (feat in sample_features) {
  pos_node <- xml_find_first(feat, ".//*[local-name()='MultiPoint']//*[local-name()='pos']")
  srs_node <- xml_find_first(feat, ".//*[local-name()='MultiPoint']//*[@srsName]")
  srs <- if (!inherits(srs_node, "xml_missing")) xml_attr(srs_node, "srsName") else NA
  pos <- xml_text(pos_node)
  name_text <- xml_text(xml_find_first(feat, ".//*[local-name()='nameText']"))
  cat(sprintf("  %s | srs=%s | pos=%s\n", name_text, srs, pos))
}

# --- 3. Parse with the updated parser and check ---
cat("\n=== Parsing with updated parse_gml ===\n")
zzz <- purrr::map(french_gml_files[4], parse_gml)
cat("lat range:", paste(range(zzz[[1]]$lat, na.rm = TRUE), collapse = " to "), "\n")
cat("lon range:", paste(range(zzz[[1]]$lon, na.rm = TRUE), collapse = " to "), "\n")

# All French sites should have lat in roughly [-22, 52] and lon in [-64, 56]
# (covering overseas territories), but NO values in the hundreds of thousands
suspicious <- zzz[[1]] %>%
  filter(abs(lat) > 90 | abs(lon) > 180)
cat("Suspicious rows (|lat|>90 or |lon|>180):", nrow(suspicious), "\n")
if (nrow(suspicious) > 0) print(head(suspicious))


library(mapview)
zzz_sf <- zzz[[1]] %>%
    st_as_sf(coords = c('lon', 'lat'), crs = 4326)
mapview(zzz_sf)
