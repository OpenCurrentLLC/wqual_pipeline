#https://zenodo.org/records/14230628

library(dplyr)
library(readr)
library(feather)
library(readxl)

source('src/helpers.R')

paths <- read.csv('cfg/paths.csv')
rawdir <- file.path(filter(paths, name == 'rawdir')$path, 'gemstat/method2_zenodo')
mungedir <- filter(paths, name == 'mungedir')$path

known_vars <- c('ECOLI', 'TOTCOLI', 'FECALCOLI', 'FECALSTREP', 'ENTCOCC')

ms <- read_csv2(file.path(rawdir, 'GEMStat_station_metadata.csv'))
mv <- read_csv2(file.path(rawdir, 'GEMStat_parameter_metadata.csv'))
mm <- read_csv2(file.path(rawdir, 'GEMStat_methods_metadata.csv'))
d <- read_csv2(file.path(rawdir, 'Indicator_Organism.csv'))

dd <- d %>%
    filter(! Data.Quality %in% c('Poor', 'Suspect'),
           Parameter.Code != 'TOTMESO') %>%
    mutate(censor_side = case_when(Value.Flags == '>' ~ 'right',
                                   Value.Flags == '<' ~ 'left',
                                   TRUE ~ NA_character_),
           time_local = as.character(Sample.Time)) %>%
    select(GEMS.Station.Number, Sample.Date, time_local, Parameter.Code,
           Analysis.Method.Code, Value, Unit, censor_side) %>%
    left_join(select(ms, GEMS.Station.Number = `GEMS Station Number`,
                     Country.Name = `Country Name`, Water.Type = `Water Type`,
                     Latitude, Longitude,
                     Responsible.Collection.Agency = `Responsible Collection Agency`)) %>%
    # left_join(select(mv, `Parameter Code`, `Parameter Long Name`)) %>%
    left_join(select(mm, Parameter.Code = `Parameter Code`,
                     Analysis.Method.Code = `Analysis Method Code`,
                     Method.Type = `Method Type`)) %>%
    select(date = Sample.Date, time_local,
           var = Parameter.Code, val = Value,
           site_id = GEMS.Station.Number, lat = Latitude, lon = Longitude,
           state = Country.Name, loc_type = Water.Type,
           orig_unit = Unit,
           org = Responsible.Collection.Agency,
           method = Method.Type,
           censor_side)

if(length(setdiff(unique(dd$var), known_vars))){
    stop('new variable name detected')
}
if(length(setdiff(unique(dd$orig_unit), c('1/100 ml', '1/ml')))){
    stop('new unit detected')
}

dd <- dd %>%
    mutate(var = case_match(var,
                            'ECOLI' ~ 'Escherichia coli',
                            'TOTCOLI' ~ 'Total Coliform',
                            'FECALSTREP' ~ 'Fecal Streptococcus Group Bacteria',
                            'ENTCOCC' ~ 'Intestinal enterococci',
                            'FECALCOLI' ~ 'Fecal Coliform'),
           loc_type = sub(' station', '', loc_type),
           val = if_else(orig_unit == '1/ml', val * 100, val),
           unit = 'CFU/100mL',
           source = 'GEMStat') %>%
    relocate(unit, .before = orig_unit)

write_feather(dd, file.path(mungedir, 'gemstat_munged.feather'))
