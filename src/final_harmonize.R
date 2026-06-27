library(feather)
library(dplyr)
library(purrr)
library(data.table)
library(tidyr)

paths <- read.csv('cfg/paths.csv')
mungedir <- filter(paths, name == 'mungedir')$path
harmonizedir <- filter(paths, name == 'harmonizedir')$path

dir.create(harmonizedir, showWarnings = FALSE)

fs <- list.files(mungedir, pattern = '\\.feather$', full.names = TRUE)
fs_annual <- grep('annual', fs, value = TRUE)
fs <- setdiff(fs, fs_annual)

d <- map_dfr(fs, read_feather)
d_annual <- map_dfr(fs_annual, read_feather)

# unique(d_annual$loc_type)
# unique(d$loc_type)

#order chosen to minimize string collision mislabels, though these have been checked for
d <- d %>%
    mutate(loc_type = tolower(loc_type)) %>%
    filter(is.na(loc_type) | loc_type != 'waste injection well') %>%
    mutate(loc_type = case_when(
        grepl("river|stream|channel|impoundment", loc_type) ~ "river/stream",
        grepl("lake", loc_type) ~ "lake",
        grepl("ocean|coastal|shore", loc_type) ~ "ocean",
        grepl("estuar|lagoon|tidal", loc_type) ~ "estuary",
        grepl("canal|constructed|diversion", loc_type) ~ "canal",
        grepl("ditch|storm sewer", loc_type) ~ "ditch",
        grepl("spring|seep|eye", loc_type) ~ "spring",
        grepl("pond|pan|quarry|stock", loc_type) ~ "pond",
        grepl("wetland|marsh|bog|swamp", loc_type) ~ "wetland",
        grepl("ground|borehole|well|gallery|ranney", loc_type) ~ "groundwater/well",
        grepl("reservoir|impound|dam", loc_type) ~ "reservoir",
        is.na(loc_type) ~ NA_character_,
        TRUE ~ 'other'
    ))

# filter(d, loc_type2 == 'other') %>% pull(loc_type) %>% unique()

d <- d %>%
    drop_na(lat, lon, date, var) %>%
    as.data.table()

dd <- d[, .(val = mean(val, na.rm = TRUE)),
    by = .(var, date, site_id, lat, lon,
       time_local, state, loc_type, unit, orig_unit, org, method, BWCat,
       censor_side, source, USGSpcode)] %>%
    as_tibble() %>%
    filter(! (is.na(val) & is.na(censor_side)))

dd <- dd[, names(d)]

# ---- Cross-source deduplication ----
# The same observation may appear in multiple sources (e.g. a French river
# sample reported to both Naïades/Hub'Eau and Eionet).  Site IDs differ
# across portals, so we build a fuzzy dedup key from the fields that *must*
# agree for a true duplicate: date + variable + rounded value + rounded
# coordinates (~1 km tolerance).  When duplicates are found we keep the row
# with the richest metadata (prefer non-NA loc_type, BWCat, method).

dd <- dd %>%
    mutate(dedup_key = paste(date, var,
                             round(val, 1),
                             round(lat, 2),
                             round(lon, 2),
                             sep = "|")) %>%
    # Score: more non-NA metadata fields = higher score = preferred row
    mutate(dedup_score = (!is.na(loc_type)) +
                         (!is.na(BWCat)) +
                         (!is.na(method)) +
                         (!is.na(time_local)) +
                         (!is.na(state))) %>%
    arrange(dedup_key, desc(dedup_score)) %>%
    distinct(dedup_key, .keep_all = TRUE) %>%
    select(-dedup_key, -dedup_score)

message("After cross-source dedup: ", nrow(dd), " rows.")

dd$state[dd$source == 'WQP' & is.na(dd$state)] <- 'USA'
dd$state[dd$source == 'DataStream' & is.na(dd$state)] <- 'Canada'

##visual check
# locs <- dd %>%
#     # filter(state == 'India') %>%
#     distinct(lat, lon) %>%
#     sf::st_as_sf(coords = c('lon', 'lat'), crs = 4326)
# mapview::mapview(locs)

write_feather(dd, file.path(harmonizedir, 'harmonized.feather'))
write_feather(d_annual, file.path(harmonizedir, 'harmonized_annual.feather'))

# d2 = filter(dd, source == 'GEMStat', var == 'Escherichia coli')
# zz = readr::read_csv2('~/Downloads/gf/Indicator_Organism.csv')
# zz = zz %>% filter(Parameter.Code == 'ECOLI') %>%
#     select(site_id = GEMS.Station.Number, date = Sample.Date)
#
# anti_join(d2, zz, by = c('site_id', 'date'))
# anti_join(zz, d2, by = c('site_id', 'date'))

# dd = read_feather(file.path(harmonizedir, 'harmonized.feather'))
# dd %>%
#     filter(var == 'Escherichia coli') %>%
#     distinct(site_id)
