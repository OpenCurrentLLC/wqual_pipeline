#https://dados.gov.br/dados/conjuntos-dados/indicadores-de-qualidade-da-agua-ecoli-serie-historica-ate-20205
#original observations require government access

library(dplyr)
library(readr)
library(feather)
library(tidyr)

paths <- read.csv('cfg/paths.csv')
rawdir <- file.path(filter(paths, name == 'rawdir')$path, 'ana_brazil')
mungedir <- filter(paths, name == 'mungedir')$path

d <- read_csv(file.path(rawdir, 'Indicadores_de_Qualidade_da_Água_-_Ecoli_-_Série_histórica_-_até_2020.csv'))

## munge and write
d <- d %>%
    pivot_longer(matches('[a-z]{3}_[0-9]{4}'),
                 names_to = c('.value', 'year'),,
                 names_sep = '_') %>%
    filter(! is.na(med)) %>%
    mutate(var = 'Escherichia coli', state = 'Brazil', loc_type = 'River?', unit = 'CFU/100mL',
           orig_unit = 'MPN/100mL', org = 'ANA', source = 'ANA',
           method = NA_character_, censor_side = NA_character_) %>%
    select(year, var, min, max, med, site_id = cdestacao, lat = latitude,
           lon = longitude, state, loc_type, unit,
           orig_unit, org, method, censor_side, source)

write_feather(d, file.path(mungedir, 'ana_munged_annual.feather'))
