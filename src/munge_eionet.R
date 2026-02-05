library(dplyr)
library(readr)
library(feather)
library(xml2)
library(purrr)
library(lubridate)
library(stringr)
library(tidyr)

stop('need to rerun retrieval and collect BWaterCat; also look for DMS in GML files')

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

results_list <- purrr::map(xml_files, parse_bwq_xml)
saveRDS(results_list, 'data/munged/eionet/results_list.rds')

setdiff(mon_keys_seen, mon_keys_known) %>% #not so relevant now that we have synonym lists
    write_lines('data/recon/eionet/mon_keys_encountered.txt')
setdiff(id_keys_seen, id_keys_known) %>% #not so relevant now that we have synonym lists
    write_lines('data/recon/eionet/id_keys_encountered.txt')

d <- bind_rows(purrr::keep(results_list, \(x) x$doc_type[1] == "monitoring"))
sited <- bind_rows(purrr::keep(results_list, \(x) x$doc_type[1] == "identified"))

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

gml_files <- str_subset(ff, regex("\\.gml$", ignore_case = TRUE))
gml_list <- purrr::map(gml_files, parse_gml)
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
    mutate(lat = coord_to_dd(Latitude_BW, type = 'lat'),
           lon = coord_to_dd(Latitude_BW, type = 'lon')) %>%
    mutate(loc_type = NA_character_) %>% ###### retrieve this
    select(BWID, lat, lon, loc_type)

site_deets2 <- siteg %>%
    mutate(loc_type = case_match(specialized_type,
                                 'coastalBathingWater' ~ 'marine',
                                 'lakeBathingWater' ~ 'lake',
                                 'riverBathingWater' ~ 'river',
                                 'transitionalBathingWater' ~ 'estuary')) %>%
    select(BWID = inspire_local_id, loc_type, lat, lon)

site_deets <- bind_rows(site_deets1, site_deets2) %>%
    filter(! is.na(lat),
           ! is.na(lon),
           abs(lat) <= 90,
           abs(lon) <= 180) %>%
    distinct() %>%
    group_by(BWID) %>%
    arrange(nchar_lat = desc(nchar(lat))) %>%
    slice(1) %>%
    ungroup()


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
    left_join(site_deets, by = 'BWID') %>%
    drop_na(lat, lon, val, var) %>%
    mutate(var = if_else(var == 'ConcEC', 'Escherichia coli',
                         'Intestinal enterococci')) %>%
    mutate(time_local = NA_character_,
           method = NA_character_,
           unit = 'CFU/100mL',
           orig_unit = 'MPN/100mL',
           org = 'EU',
           source = 'Eionet') %>%
    select(date, time_local, var, val, site_id = BWID, lat, lon, state, loc_type,
           unit, orig_unit, org, method, censor_side = censorside, source) %>%
    distinct()

write_feather(out, file.path(mungedir, 'eionet.feather'))
