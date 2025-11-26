library(dplyr)
library(readr)
library(feather)
library(hubeau)

source('src/helpers.R')

paths <- read.csv('cfg/paths.csv')
rawdir <- file.path(filter(paths, name == 'rawdir')$path, 'hubeau')
mungedir <- filter(paths, name == 'mungedir')$path

res <-
    hubeau::get_qualite_rivieres_analyse(
        code_parametre = c("1338", "1339"),
        code_station = c("02115725",
                         "02115650",
                         "02115685",
                         "02115700",
                         "02115715"),
        size = 1  # pagination
    )

head(res$resultat)
