library(dplyr)
# library(RSQLite)
# library(readxl)
library(readr)
library(feather)

# variable definitions:
#https://dd.eionet.europa.eu/vocabulary?vocabularyFolder.folderName=wise&vocabularyFolder.identifier=ObservedProperty&vocabularyFolder.workingCopy=false&filter.conceptStatusInt=128&filter.text=intest&filter.visibleColumns=Notation&filter.visibleColumns=Status&filter.visibleColumns=Status+Modified&filter.pageSize=20&view=Search&_sourcePage=hLz7Tuf3kbekWW1Hr2YzS9OpSzq8Sg0UiN12lmoX1jvCzIqAzRGiWeTDSajjYy-aimU2O9OWVOQ%3D&__fp=x_n-ifNlTF8iMo7XgtTntbKguFtaJtEsBXNbcnK1mH6DU0fLOGPZh3Ik7uaf4URReBkW0r0Ilm6_YSE7uzkRxouNU6UePGCEmWIUF4wddbvNWLBSal9EQ9WFZJxlWM7U
# data download:
#

source('src/helpers.R')

vars <- read.csv('cfg/waterbase_vars.csv') %>%
    filter(var != 'Intestinal enterococci')

paths <- read.csv('cfg/paths.csv')
rawdir <- file.path(filter(paths, name == 'rawdir')$path, 'waterbase')
mungedir <- filter(paths, name == 'mungedir')$path

dd = read_xlsx('~/Downloads/Rivers 1999-2012 (A-X).xlsx')
dd = read_csv(file.path(rawdir, 'eea_s_eu-sdg-14-40_p_2000-2024_v01_r00.csv'))
dd = read_tsv('data/raw/emodned/EMD_Contaminants_Atlantic_2025_unrestricted/EMD_Contaminants_Atlantic_biota_timeseries_2025_unrestricted_transposed.txt')
as.data.frame(dd)
dd = read_csv('~/Downloads/Waterbase_v2024_1_T_WISE6_DisaggregatedData.csv')
dd = read_csv('~/Downloads/Waterbase_v2024_1_T_WISE6_AggregatedData.csv')
qq2 = unique(dd$observedPropertyDeterminandLabel)
grep('microb', qq2, ignore.case = T, value=T)
grep('coli', qq2, ignore.case = T, value=T)
grep('cocc', qq2, ignore.case = T, value=T)
grep('bact', qq2, ignore.case = T, value=T)
library(readxl)
xx = read_xlsx('~/Downloads/bw_assessment_eea_datahub_1990_2024.xlsx', sheet = 2)
xx

library(RSQLite)
con <- dbConnect(SQLite(), '~/Downloads/Waterbase_v2023_1_WISE2.sqlite')
# con <- dbConnect(SQLite(), file.path(rawdir, 'Waterbase_v2024_1_WISE6_DisaggregatedData.sqlite'))
# con <- dbConnect(SQLite(), file.path(rawdir, 'Waterbase_v2024_1_WISE2.sqlite'))
dbListTables(con)
df <- dbGetQuery(
    con,
    'SELECT * FROM T_WISE2_BiologyEQRData limit 10'
)
df <- dbGetQuery(
    con,
    'SELECT * FROM T_WISE2_BiologyEQRData
    WHERE observedPropertyDeterminandLabel LIKE "%coli%"'
    # WHERE observedPropertyDeterminandBiologyEQRCode LIKE "EEA_15%"'

    # 'SELECT * FROM T_WISE6_DisaggregatedData
    # WHERE observedPropertyDeterminandCode LIKE "EEA%"'
    # WHERE observedPropertyDeterminandCode IN ("EEA_15-01-0","EEA_15-04-3")'
)
dbDisconnect(con)

library(sf)
xx = st_read('~/Downloads/flerp/SHP/2024.shp')


# ms <- read_(file.path(ch, 'metadata.xlsx'), sheet = 'Station_Metadata') %>%
#     bind_rows(ms)
# mv <- read_xlsx(file.path(ch, 'metadata.xlsx'), sheet = 'Parameter_Metadata') %>%
#     bind_rows(mv)
# mm <- read_xlsx(file.path(ch, 'metadata.xlsx'), sheet = 'Methods_Metadata') %>%
#     bind_rows(mm)
# d <- read_csv(file.path(rawdir, 'Waterbase_v2024_1_T_WISE6_DisaggregatedData.csv'))
# d <- read_csv(file.path(rawdir, 'Waterbase_v2018_1_T_WISE4_BiologyEQRData.csv'))
# d <- read_csv(file.path(rawdir, 'Waterbase_v2018_1_T_WISE4_AggregatedData.csv'))
# unique(d$observedPropertyDeterminandCode)

dd <- d %>%
    filter(! is.na(Value))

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
           unit = 'CFU/100mL') %>%
    relocate(unit, .before = orig_unit)

write_feather(dd, file.path(mungedir, 'gemstat_munged.feather'))
