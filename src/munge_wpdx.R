# https://data.waterpointdata.org/dataset/Water-Point-Data-Exchange-WPdx-Basic-/jfkt-jmqa/data_preview

library(lubridate)
library(dplyr)
library(readr)
library(feather)
library(tidyr)

paths <- read.csv('cfg/paths.csv')
rawdir <- file.path(filter(paths, name == 'rawdir')$path, 'wpdx')
mungedir <- filter(paths, name == 'mungedir')$path

d <- read_csv(file.path(rawdir, 'Water_Point_Data_Exchange_(WPdx-Basic)_20251114.csv'))

## munge and write
d <- d %>%
    rename_with(\(x) sub('^#', '', x)) %>%
    filter(! is.na(fecal_coliform_value)) %>%
    rename(src = source) %>%
    mutate(date = as_date(report_date),
           var = 'Fecal Coliform',
           unit = 'CFU/100mL',
           orig_unit = 'MPN/100mL',
           source = 'WPdx',
           site_id = NA_character_,
           method = NA_character_,
           censor_side = NA_character_,
           time_local = NA_character_) %>%
    select(date, time_local, var, val = fecal_coliform_value,
           site_id, lat = lat_deg, lon = lon_deg, state = clean_country_name,
           loc_type = water_source_clean, unit, orig_unit, org = src, method,
           censor_side, source)

write_feather(d, file.path(mungedir, 'wpdx_harmonized.feather'))
