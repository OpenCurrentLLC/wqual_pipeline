library(dplyr)
library(readr)
library(feather)
library(readxl)

source('src/helpers.R')

paths <- read.csv('cfg/paths.csv')
rawdir <- file.path(filter(paths, name == 'rawdir')$path, 'gemstat')
mungedir <- filter(paths, name == 'mungedir')$path

zips <- list.files(rawdir, pattern = "\\.zip$", recursive = TRUE, full.names = TRUE)
for (z in zips) {
  unzip(z, exdir = dirname(z))
}

chunks <- list.files(rawdir, full.names = TRUE)
ms <- mv <- mm <- d <- tibble()
for(ch in chunks){
  ms <- read_xlsx(file.path(ch, 'metadata.xlsx'), sheet = 'Station_Metadata') %>%
    bind_rows(ms)
  mv <- read_xlsx(file.path(ch, 'metadata.xlsx'), sheet = 'Parameter_Metadata') %>%
    bind_rows(mv)
  mm <- read_xlsx(file.path(ch, 'metadata.xlsx'), sheet = 'Methods_Metadata') %>%
    bind_rows(mm)
  d <- read_csv2(file.path(ch, 'samples.csv'), progress = FALSE, show_col_types = FALSE) %>%
    mutate(Value = as.numeric(Value),
           `Analysis Method Code` = as.character(`Analysis Method Code`)) %>%
    filter(! is.na(Value)) %>%
    bind_rows(d)
}

ms <- distinct(ms)
mv <- distinct(mv)
mm <- distinct(mm)

dd <- d %>%
  filter(! `Data Quality` %in% c('Poor', 'Suspect')) %>%
  mutate(censor_side = case_when(`Value Flags` == '>' ~ 'right',
                                 `Value Flags` == '<' ~ 'left',
                                 TRUE ~ NA_character_),
         time_local = as.character(`Sample Time`)) %>%
  select(`GEMS Station Number`, `Sample Date`, time_local, `Parameter Code`,
         `Analysis Method Code`, Value, Unit, censor_side) %>%
  left_join(select(ms, `GEMS Station Number`, `Country Name`, `Water Type`,
                   Latitude, Longitude, `Responsible Collection Agency`)) %>%
  # left_join(select(mv, `Parameter Code`, `Parameter Long Name`)) %>%
  left_join(select(mm, `Parameter Code`, `Analysis Method Code`, `Method Type`)) %>%
  select(date = `Sample Date`, time_local,
         var = `Parameter Code`, val = Value,
         site_id = `GEMS Station Number`, lat = Latitude, lon = Longitude,
         state = `Country Name`, loc_type = `Water Type`,
         orig_unit = Unit,
         org = `Responsible Collection Agency`,
         method = `Method Type`,
         censor_side)

if(length(setdiff(unique(dd$var), c('ECOLI', 'TOTCOLI', 'FECALCOLI')))){
  stop('new variable name detected')
}
if(length(setdiff(unique(dd$orig_unit), c('1/100 ml', '1/ml')))){
  stop('new unit detected')
}

dd <- dd %>%
  mutate(var = case_match(var,
                          'ECOLI' ~ 'Escherichia coli',
                          'TOTCOLI' ~ 'Total Coliform',
                          'FECALCOLI' ~ 'Fecal Coliform'),
         loc_type = sub(' station', '', loc_type),
         val = if_else(orig_unit == '1/ml', val * 100, val),
         unit = 'CFU/100mL',
         source = 'GEMStat') %>%
  relocate(unit, .before = orig_unit)

write_feather(dd, file.path(mungedir, 'gemstat_harmonized.feather'))
