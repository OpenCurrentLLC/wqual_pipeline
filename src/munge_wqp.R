library(dplyr)
library(feather)
library(stringr)
library(tidyr)

paths <- read.csv('cfg/paths.csv')
rawdir <- file.path(filter(paths, name == 'rawdir')$path, 'wqp')
rawdir2 <- file.path(
  filter(paths, name == 'rawdir')$path,
  'wqp_bigstate_counties'
)
chars <- readLines('cfg/wqp_vars.txt')

states_held <- str_extract(
  list.files(rawdir, pattern = 'data_'),
  'data_([A-Z]{2})',
  group = 1
)

ff <- list.files(rawdir, pattern = 'data_', full.names = TRUE)
for(f in ff){
    # if(any(grepl('ERROR', read_feather(f)$Org_Identifier))) print(f)
    if(any(grepl('ERROR', read_feather(f)$Org_Identifier))) stop(f, ' incomplete')
}

ff <- list.files(rawdir2, pattern = 'data_', full.names = TRUE)
for(f in ff){
    # if(any(grepl('ERROR', read_feather(f)$Org_Identifier))) print(f)
    if(any(grepl('ERROR', read_feather(f)$Org_Identifier))) stop(f, ' incomplete')
}

## known, relevant columns:
# Location_Identifier
# unique(d$Result_Measure)
# # unique(d$Activity_Media) #search should return just "water" and "Water"
# Activity_StartDate, Activity_StartTime, Activity_StartTimeZone
# DataQuality_ResultComment
# Location_Latitude, Location_Longitude (now standardized to NAD83? use standardized to be safe (NAD83)

orgs <- tibble()
sizes <- tibble()
fracs <- c()

for (i in seq_along(states_held)) {
  s_ <- states_held[i]
  message("processing: ", s_)

  d <- read_feather(file.path(rawdir, paste0('data_', s_, '.feather')))
  ms <- read_feather(file.path(rawdir, paste0('sitemeta_', s_, '.feather')))
  mv <- read_feather(file.path(rawdir, paste0('varmeta_', s_, '.feather')))

  d <- d %>%
    filter(
      Result_Characteristic %in% chars,
      grepl('Surface water', Activity_MediaSubdivision, ignore.case = TRUE)
    )

  orgs <- d %>%
    filter(
      !grepl('REQUEST', Org_Identifier),
      grepl('coli', Result_Characteristic, ignore.case = TRUE)
    ) %>%
    count(
      Org_Identifier,
      Org_FormalName,
      Org_Type,
      Location_State,
      Result_Characteristic
    ) %>%
    group_by(Org_Identifier, Org_FormalName, Org_Type, Location_State) %>%
    summarize(total_coliform_obs = sum(n, na.rm = TRUE), .groups = 'drop') %>%
    # pivot_wider(
    #   id_cols = Org_Identifier:Location_State,
    #   names_from = Result_Characteristic,
    #   values_from = Result_Characteristic,
    #   values_fn = length,
    #   values_fill = 0
    # ) %>%
    # distinct(Org_FormalName, .keep_all = TRUE) %>%
    bind_rows(orgs)

  sizes <- tibble(state = s_, nrow = nrow(d)) %>%
    bind_rows(sizes)

  fracs <- c(fracs, table(d$Result_SampleFraction))

    d %>%
      filter(
    ! is.na(Activity_StartTimeZone),
    ! is.na(Activity_StartTime),
    ! is.na(Activity_StartDate),
        Result_SampleFraction %in% c()
      ) %>%
      mutate(val = as.numeric(Result_Measure)) %>%
      select(state = Location_State,

    var = Result_Characteristic,
    val = Result_Measure,

  left_join(attr(state_df, "siteInfo") |>
         select(MonitoringLocationIdentifier,
                dec_lat_va, dec_lon_va,
                MonitoringLocationName,
                MonitoringLocationTypeName,
                HUCEightDigitCode),
       by = "MonitoringLocationIdentifier")
}

tapply(fracs, names(fracs), sum)

orgs %>%
  mutate(
    total_obs = rowSums(
      across(
        `Total Coliform`:`Enterohemorrhagic Escherichia coli`
      ),
      na.rm = TRUE
    )
  ) %>%
  arrange(desc(total_obs)) %>%
  write_csv('data/ecoli_orgs.csv')

distinct(orgs, Org_FormalName)
