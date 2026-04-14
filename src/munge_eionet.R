library(dplyr)
library(readr)
library(feather)
library(xml2)
library(purrr)
library(furrr)
library(lubridate)
library(stringr)
library(tidyr)
library(sf)

# Set up parallel backend (reserve cores for other work)
plan(multisession, workers = 20)

# setup ####

source('src/helpers.R')

paths <- read.csv('cfg/paths.csv')
rawdir <- file.path(filter(paths, name == 'rawdir')$path, 'eionet')
mungedir <- file.path(filter(paths, name == 'mungedir')$path)
dir.create(mungedir, recursive = TRUE, showWarnings = FALSE)

ff <- list.files(rawdir, full.names = TRUE, recursive = TRUE)
# unique(tolower(str_extract(ff, '.{3}$')))


# deal with regular XML files ####

xml_files <- str_subset(ff, regex("\\.xml$", ignore_case = TRUE))

mon_keys_known <- names(parse_bwq_monitoring_xml(file.path(rawdir, 'albania/bathing_water_bathing_water_directive_monitoring_and_classification_of_bathing_waters_until_2019/2015/bwd2016.corrected_BWQD_2006_MonitoringResults.xml')))
id_keys_known <- names(parse_bwq_identified_xml(file.path(rawdir, 'albania/bathing_water_bathing_water_directive_monitoring_and_classification_of_bathing_waters_until_2019/2015/bwd2016.corrected_BWQD_2006_IdentifiedBW.xml')))

mon_keys_seen <- character(0) #populated with keys encountered in monitoring files
id_keys_seen <- character(0) #populated with keys encountered in site ID files
unk_keys_seen <- character(0) #populated with keys encountered in unknown-type files

message("Parsing ", length(xml_files), " XML files across ", nbrOfWorkers(), " workers...")
results_list <- future_map(xml_files, parse_bwq_xml, .progress = TRUE)
# results_list <- future_map(xml_files[grep('spain', xml_files, ignore.case = T)], parse_bwq_xml, .progress = TRUE)
# results_list <- future_map(xml_files[grep('united_kingdom', xml_files, ignore.case = T)], parse_bwq_xml, .progress = TRUE)
saveRDS(results_list, 'data/munged/eionet/results_list.rds')

# Collect element keys from parallel results (since <<- doesn't cross workers)
for (res in results_list) {
    ki <- attr(res, "xml_keys")
    if (!is.null(ki)) {
        if (ki$type == "mon") mon_keys_seen <- union(mon_keys_seen, ki$keys)
        else if (ki$type == "id") id_keys_seen <- union(id_keys_seen, ki$keys)
        else unk_keys_seen <- union(unk_keys_seen, ki$keys)
    }
}

setdiff(mon_keys_seen, mon_keys_known) %>% #not so relevant now that we have synonym lists
    write_lines('data/recon/eionet/mon_keys_encountered.txt')
setdiff(id_keys_seen, id_keys_known) %>% #not so relevant now that we have synonym lists
    write_lines('data/recon/eionet/id_keys_encountered.txt')

d <- bind_rows(purrr::keep(results_list, \(x) x$doc_type[1] == "monitoring"))
sited <- bind_rows(purrr::keep(results_list, \(x) x$doc_type[1] == "identified"))

# Extract file context (country + year) for context-aware joining.
# The same BWID can map to different coordinates in different years/submissions,
# so we need to pair monitoring records with the identified-BW file from the
# same country and year.
extract_file_context <- function(filepath, raw_dir) {
    # country slug is the first path component after rawdir
    country <- str_extract(filepath, paste0(raw_dir, '/([^/]+)/'), group = 1)
    # year is any 4-digit number in the path (take the last one, closest to filename)
    years <- str_extract_all(filepath, "\\b(19|20)\\d{2}\\b")
    year <- map_chr(years, ~ if (length(.x) > 0) tail(.x, 1) else NA_character_)
    tibble(file_country = tolower(country), file_year = year)
}

d <- bind_cols(d, extract_file_context(d$file, rawdir))
sited <- bind_cols(sited, extract_file_context(sited$file, rawdir))

unk <- bind_rows(purrr::keep(results_list, \(x) x$doc_type[1] == "unknown"))
err <- bind_rows(purrr::keep(results_list, \(x) x$doc_type[1] == "error"))

# pull(unk, file) %>% unique() %>% basename
investigate1 <- try(pull(unk, file) %>% basename() %>% str_which(regex('monitoring', ignore_case = TRUE)), silent = TRUE)
investigate2 <- pull(err, file) %>% basename() %>% str_which(regex('monitoring', ignore_case = TRUE))
investigate3 <- try(pull(unk, file) %>% basename() %>% str_which(regex('identified', ignore_case = TRUE)), silent = TRUE)
investigate4 <- pull(err, file) %>% basename() %>% str_which(regex('identified', ignore_case = TRUE))
unk$file[investigate1]
err$file[investigate2] %>% basename %>% unique
unk$file[investigate3]
err$file[investigate4]

str_extract(d$file, file.path(rawdir, '([^/]+)/'), group = 1) %>% table %>% sort(decreasing = TRUE)
basename(err$file) %>% unique


# combine after mishap ####

# d0 <- d
# sited0 <- sited
# results_list_1_999 <- readRDS('data/munged/eionet/results_list_1-999_3001-end.rds')
#
# d1 <- bind_rows(purrr::keep(results_list_1_999, \(x) x$doc_type[1] == "monitoring"))
# sited1 <- bind_rows(purrr::keep(results_list_1_999, \(x) x$doc_type[1] == "identified"))
#
# d <- bind_rows(d0, d1)
# sited <- bind_rows(sited0, sited1)


# deal with GML files ####

plan(multisession, workers = 10)
gml_files <- str_subset(ff, regex("\\.gml$", ignore_case = TRUE))
message("Parsing ", length(gml_files), " GML files across ", nbrOfWorkers(), " workers...")
gml_list <- future_map(gml_files, parse_gml, .progress = TRUE)
saveRDS(gml_list, 'data/munged/eionet/gml_list.rds')

siteg <- bind_rows(gml_list)


# other file types (ignore; just a few) ####

# par_files <- str_subset(ff, regex("\\.par$", ignore_case = TRUE))


# process location data ####

# lon_formats <- sited %>%
#     mutate(lon_lengths = nchar(sited$Longitude_BW)) %>%
#     group_by(lon_lengths) %>%
#     summarize(lon = first(Longitude_BW),
#               lat = first(Latitude_BW)) %>%
#     print(n=100)
# coord_to_dd(c('E 19.583366', 'E 019.50 456', 'E 019.41 002⁰', 'E 019. 43 430⁰', 'E 019. 82 430 0', '16.0612678480632'),
#             type = 'lon')
# coord_to_dd(c('N 41.704790', 'N 41.22.019', 'N 41.85 898⁰', 'N 41.31 145⁰', 'N 40.05 276 0', '50.3645537357527'),
#             type = 'lat')

site_deets1 <- sited %>%
    filter(nchar(Longitude_BW) > 2,
           nchar(Latitude_BW) > 2) %>%
    mutate(
        # Normalize the CRS field to an EPSG code where possible
        epsg_raw = purrr::map_int(Coordsys_BW, function(cs) {
            if (is.na(cs) || cs == "") return(NA_integer_)
            # Try numeric-only (bare EPSG code)
            if (grepl("^\\d{4,5}$", cs)) return(as.integer(cs))
            # extract_epsg handles URN/URL patterns AND alias/typo lookup
            code <- extract_epsg(cs)
            if (!is.na(code)) return(code)
            NA_integer_
        }),
        lat_raw = coord_to_dd(Latitude_BW, type = 'lat'),
        lon_raw = coord_to_dd(Longitude_BW, type = 'lon')
    ) %>%
    mutate(
        # Flag rows that look projected (coords in hundreds/thousands, not degrees)
        is_projected = !is.na(epsg_raw) & !(epsg_raw %in% c(4326L, 4258L)),
        # Also flag rows where coords are clearly not degrees even if CRS is missing
        looks_projected = is.na(epsg_raw) & (abs(lat_raw) > 90 | abs(lon_raw) > 180)
    )

# Reproject known projected CRS
if (any(site_deets1$is_projected, na.rm = TRUE)) {
    proj_rows <- site_deets1 %>% filter(is_projected)
    geo_rows  <- site_deets1 %>% filter(!is_projected)

    proj_rows <- proj_rows %>%
        group_by(epsg_raw) %>%
        group_modify(function(grp, key) {
            pts <- sf::st_as_sf(grp,
                                coords = c("lon_raw", "lat_raw"),
                                crs = key$epsg_raw,
                                remove = FALSE)
            pts_wgs <- sf::st_transform(pts, 4326)
            crds <- sf::st_coordinates(pts_wgs)
            grp$lon_raw <- crds[, 1]
            grp$lat_raw <- crds[, 2]
            grp
        }) %>%
        ungroup()

    site_deets1 <- bind_rows(geo_rows, proj_rows)
}

# Warn about rows that look projected but have no recognized CRS
if (any(site_deets1$looks_projected, na.rm = TRUE)) {
    n_suspect <- sum(site_deets1$looks_projected, na.rm = TRUE)
    suspect_crs <- site_deets1 %>%
        filter(looks_projected) %>%
        pull(Coordsys_BW) %>%
        unique()
    warning(n_suspect, " identified-BW rows have |lat|>90 or |lon|>180 with ",
            "unrecognized CRS: ", paste(suspect_crs, collapse = ", "))
}

# Rescue rows that look projected but had no recognized CRS
site_deets1 <- site_deets1 %>%
    rename(lat = lat_raw, lon = lon_raw)

site_deets1 <- rescue_projected_coords(site_deets1)

# Fix mirror-flipped longitudes (western Europe sites missing negative sign)
# Pass raw longitude strings so the function can detect "W" prefixes
site_deets1$lon <- fix_longitude_sign(site_deets1$lon, site_deets1$BWID,
                                       lon_raw_str = site_deets1$Longitude_BW)

site_deets1 <- site_deets1 %>%
    mutate(loc_type = NA_character_) %>%
    select(BWID, lat, lon, loc_type, BWCat, file_country, file_year)

# GML results don't carry a `file` column, so we need to attach context
# by re-parsing the file list. Each gml_list element came from gml_files[i].
siteg_file <- rep(gml_files, times = map_int(gml_list, nrow))
siteg$file <- siteg_file
siteg <- bind_cols(siteg, extract_file_context(siteg$file, rawdir))

site_deets2 <- siteg %>%
    mutate(loc_type = case_match(specialized_type,
                                 'coastalBathingWater' ~ 'marine',
                                 'lakeBathingWater' ~ 'lake',
                                 'riverBathingWater' ~ 'river',
                                 'transitionalBathingWater' ~ 'estuary')) %>%
    select(BWID = inspire_local_id, loc_type, lat, lon, BWCat, file_country, file_year)

# Fix mirror-flipped longitudes in GML-sourced sites too
# (GML files generally don't have this issue, but apply for safety)
site_deets2$lon <- fix_longitude_sign(site_deets2$lon, site_deets2$BWID)

# site_deets retains file_country + file_year so we can do context-aware joins.
# The same BWID may legitimately have different coords in different years.
site_deets <- bind_rows(site_deets1, site_deets2) %>%
    filter(! is.na(lat),
           ! is.na(lon),
           abs(lat) <= 90,
           abs(lon) <= 180) %>%
    mutate(BWID = na_if(trimws(BWID), ""),
           BWCat = na_if(BWCat, "")) %>%
    distinct() %>%
    # Deduplicate within each (BWID, country, year) group — keep most precise coords
    group_by(BWID, file_country, file_year) %>%
    arrange(desc(nchar(as.character(lat))), desc(nchar(as.character(lon)))) %>%
    slice(1) %>%
    ungroup()

# Also build a BWID-only fallback table (for monitoring records whose
# country+year combo has no matching identified file). Pick the most
# recent / most precise entry per BWID.
site_deets_fallback <- site_deets %>%
    filter(!is.na(BWID)) %>%
    group_by(BWID) %>%
    arrange(desc(file_year), desc(nchar(as.character(lat)))) %>%
    slice(1) %>%
    ungroup() %>%
    select(BWID, lat_fb = lat, lon_fb = lon, loc_type_fb = loc_type, BWCat_fb = BWCat)


# per-country coordinate diagnostics ####

coord_diag <- site_deets %>%
    mutate(country = coalesce(str_extract(BWID, "^[A-Z]{2}"),
                              toupper(file_country))) %>%
    group_by(country) %>%
    summarize(
        n = n(),
        lat_min = min(lat, na.rm = TRUE),
        lat_max = max(lat, na.rm = TRUE),
        lon_min = min(lon, na.rm = TRUE),
        lon_max = max(lon, na.rm = TRUE),
        n_suspect = sum(abs(lat) > 75 | abs(lon) > 170, na.rm = TRUE),
        .groups = "drop"
    ) %>%
    arrange(desc(n_suspect))

if (any(coord_diag$n_suspect > 0)) {
    warning("Countries with potentially suspicious coordinates (|lat|>75 or |lon|>170):")
    print(filter(coord_diag, n_suspect > 0))
}

write_csv(coord_diag, file.path(mungedir, 'eionet_coord_diagnostics.csv'))
message("Coordinate diagnostics written to ", file.path(mungedir, 'eionet_coord_diagnostics.csv'))

# recover missing BWIDs ####

# Some XML files have BWID blank but BWKey populated, or vice versa.
# Also ensure blank strings are treated as NA.
d <- d %>%
    mutate(BWID = na_if(trimws(BWID), ""),
           BWKEY = na_if(trimws(BWKEY), "")) %>%
    mutate(BWID = coalesce(BWID, BWKEY))

sited <- sited %>%
    mutate(BWID = na_if(trimws(BWID), ""),
           BWKEY = na_if(trimws(BWKEY), "")) %>%
    mutate(BWID = coalesce(BWID, BWKEY))

# handle comments and detection limits ####

# d %>%
#     # mutate(zz = nchar(str_extract(d$SampleDate, '^([^/]*)', group = 1))) %>%
#     # filter(zz == 10)
#     mutate(zz = as.numeric(str_extract(d$SampleDate, '^[^/]+/([^/]*)', group = 1))) %>%
#     arrange(desc(zz)) #top value should be <= 12

dl_remarks <- classify_condition(d$Remarks)
dl_IE_up <- is_upper_type(d$IEStatus)
dl_IE_lo <- is_lower_type(d$IEStatus)
dl_IE_amb <- is_ambig_type(d$IEStatus)
dl_EC_up <- is_upper_type(d$ECStatus)
dl_EC_lo <- is_lower_type(d$ECStatus)
dl_EC_amb <- is_ambig_type(d$ECStatus)

if(any(dl_IE_up)) stop('address new case')
if(any(dl_EC_up)) stop('address new case')
if(any(dl_IE_amb)) stop('address new case')
if(any(dl_EC_amb)) stop('address new case')
if(any(dl_remarks %in% c('left'))) stop('address new case')
if(any(dl_remarks == 'between')) warning('dropping "between"s')

dl_IE_up[dl_remarks == 'right' & grepl('ConcIE|ntero', d$Remarks)] <- TRUE
dl_EC_up[dl_remarks == 'right' & grepl('ConcEC|coli', d$Remarks)] <- TRUE
dl_IE_lo[dl_remarks == 'left' & grepl('ConcIE|ntero', d$Remarks)] <- TRUE
dl_EC_lo[dl_remarks == 'left' & grepl('ConcEC|coli', d$Remarks)] <- TRUE

if(any(dl_IE_up & dl_IE_lo)) stop('address contradiction')
if(any(dl_EC_up & dl_EC_lo)) stop('address contradiction')


# clean up ####

out <- d %>%
    mutate(dl_EC_up = dl_EC_up,
           dl_EC_lo = dl_EC_lo,
           dl_IE_up = dl_IE_up,
           dl_IE_lo = dl_IE_lo,
           dl_remarks = dl_remarks) %>%
    filter(nchar(SampleDate) != 0,
           dl_remarks != 'between') %>%
    mutate(date = as.Date(parse_date_time(SampleDate, orders = c("dmy", "ymd")))) %>%
    filter(! is.na(date)) %>%
    mutate(state = str_to_title(str_extract(file, paste0(!!rawdir, '/([^/]+)'), group = 1))) %>%
    mutate(censorside_ConcEC = case_when(dl_EC_up == TRUE ~ 'right',
                                         dl_EC_lo == TRUE ~ 'left',
                                         TRUE ~ NA_character_),
           censorside_ConcIE = case_when(dl_IE_up == TRUE ~ 'right',
                                         dl_IE_lo == TRUE ~ 'left',
                                         TRUE ~ NA_character_)) %>%
    rename(val_ConcEC = ConcEC, val_ConcIE = ConcIE) %>%
    pivot_longer(
        cols = c(val_ConcEC, val_ConcIE, censorside_ConcEC, censorside_ConcIE),
        names_to = c(".value", "var"),
        names_sep = "_"
    ) %>%
    mutate(censor_side = case_when(grepl('lod|n/d|<', val, ignore.case = TRUE) ~ 'left',
                                   grepl('>', val) ~ 'right',
                                   TRUE ~ NA_character_),
           val = str_replace(val, '[<>]', ''),
           val = as.numeric(val)) %>%
    filter(val >= 0) %>%
    # Stage 1: context-aware join (BWID + country + year)
    left_join(site_deets %>%
                  filter(!is.na(BWID)) %>%
                  select(BWID, file_country, file_year, lat, lon, loc_type, BWCat),
              by = c('BWID', 'file_country', 'file_year')) %>%
    # Stage 2: fallback join for rows that didn't match on context
    left_join(site_deets_fallback, by = 'BWID') %>%
    mutate(lat = coalesce(lat, lat_fb),
           lon = coalesce(lon, lon_fb),
           loc_type = coalesce(loc_type, loc_type_fb),
           BWCat = coalesce(BWCat, BWCat_fb)) %>%
    select(-lat_fb, -lon_fb, -loc_type_fb, -BWCat_fb) %>%
    drop_na(lat, lon, val, var) %>%
    mutate(var = if_else(var == 'ConcEC', 'Escherichia coli',
                         'Intestinal enterococci')) %>%
    mutate(
           # site_id from lat/lon — the only truly unique site identifier
           site_id = paste0("eionet_", round(lat, 5), "_", round(lon, 5)),
           time_local = NA_character_,
           method = NA_character_,
           unit = 'CFU/100mL',
           orig_unit = 'MPN/100mL',
           org = 'EU',
           source = 'Eionet') %>%
    mutate(USGSpcode = NA_character_) %>%
    select(date, time_local, var, val, site_id, lat, lon, state, loc_type,
           BWCat, unit, orig_unit, org, method, censor_side = censorside, source, USGSpcode) %>%
    distinct()

# out0 <- read_feather(file.path(mungedir, 'eionet.feather'))
# out1 <- out0 %>%
#   filter(state != 'Spain') %>%
#   bind_rows(out)
# write_feather(out1, file.path(mungedir, 'eionet.feather'))
write_feather(out, file.path(mungedir, 'eionet.feather'))

# Shut down parallel workers
plan(sequential)
message("Done. Output written to ", file.path(mungedir, 'eionet.feather'))

##visual check
locs <- out1 %>%
  distinct(lat, lon) %>%
  st_as_sf(coords = c('lon', 'lat'), crs = 4326)
locs1 <- site_deets1 %>%
  drop_na(lat, lon) %>%
  distinct(lat, lon) %>%
  st_as_sf(coords = c('lon', 'lat'), crs = 4326)
locs2 <- site_deets2 %>%
  drop_na(lat, lon) %>%
  distinct(lat, lon) %>%
  st_as_sf(coords = c('lon', 'lat'), crs = 4326)

mv <- mapview::mapview
mv(locs1)
mv(locs2)
mv(locs)
