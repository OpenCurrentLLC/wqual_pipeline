library(dplyr)
library(readr)
library(feather)
library(tidyr)

paths <- read.csv('cfg/paths.csv')
rawdir <- file.path(filter(paths, name == 'rawdir')$path, 'nmmp_south_africa')
mungedir <- filter(paths, name == 'mungedir')$path

## coalesce site metadata
m1 <- read_csv(file.path(rawdir, 'surface_water_sites/Inventory_of_microbial_monitoring_data_for_surface_water.csv'))
m2 <- read_csv(file.path(rawdir, 'hotspots/Inventory_of_National_Microbial_Monitoring_Programme_NMMP_hotspots_.csv'))

m <- bind_rows(anti_join(m1, m2),
               anti_join(m2, m1),
               semi_join(m1, m2))

## coalesce observations
d1 <- read_csv(file.path(rawdir, 'surface_water_sites/Inventory_of_microbial_monitoring_data_for_surface_waterdata.csv'))
d2 <- read_csv(file.path(rawdir, 'hotspots/Inventory_of_National_Microbial_Monitoring_Programme_NMMP_hotspots_data.csv'))

d <- bind_rows(anti_join(d1, d2),
               anti_join(d2, d1),
               semi_join(d1, d2))

## munge and write
d <- d %>%
    mutate(`Escherichia coli` = coalesce(E_COLI_Susp_Water, E_COLI_SuspMPN_Water),
           `Fecal Coliform` = coalesce(FC_Susp_Water, FC_SuspMPN_Water)) %>%
    left_join(select(m, mon_feature_id = PointID, lat = Latitude, lon = Longitude,
                     loc_type = Located_On_Type),
              by = 'mon_feature_id') %>%
    pivot_longer(all_of(c('Escherichia coli', 'Fecal Coliform')),
                 names_to = 'var',
                 values_to = 'val') %>%
    filter(! is.na(val)) %>%
    mutate(site_id = as.character(mon_feature_id)) %>%
    arrange(date_time, site_id) %>%
    mutate(date = as.Date(date_time),
           time_local = substr(date_time, 12, 19),
           state = 'South Africa',
           unit = 'CFU/100mL',
           orig_unit = 'CFU/100mL',
           org = 'NMMP',
           method = NA_character_,
           censor_side = NA_character_,
           source = 'NMMP') %>%
    select(date, time_local, var, val, site_id, lat, lon, state,
           loc_type, unit,
           orig_unit, org, method, censor_side, source)

write_feather(d, file.path(mungedir, 'nmmp_munged.feather'))

# library(ggplot2)
# d %>%
#     filter(var == 'Escherichia coli', loc_type == 'Rivers') %>%
#     ggplot(aes(x = date, y = log(val))) +
#     geom_point(shape = '.', alpha = 0.4)
