library(dplyr)
library(feather)
library(stringr)
library(tidyr)
library(lutz)
library(sf)
library(lubridate)

# CONSIDER:
# alternative Activity_MediaSubdivision values, e.g. "effluent", "Groundwater", NA
# any more fracs to filter, now that all states acquired?
#would keep a lot more observations if we standardized lat and long ourselves

source('src/helpers.R')
onames <- OlsonNames()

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

counties_held <- str_extract(
  list.files(rawdir2, pattern = 'data_'),
  'data_([A-Z]{2})_([0-9]{3})',
  group = 1:2
)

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
units <- c()

for (i in seq_along(states_held)) {
  s_ <- states_held[i]
  message("processing: ", s_)

  d <- read_feather(file.path(rawdir, paste0('data_', s_, '.feather')))
  ms <- read_feather(file.path(rawdir, paste0('sitemeta_', s_, '.feather')))
  mv <- read_feather(file.path(rawdir, paste0('varmeta_', s_, '.feather')))

  dd <- d %>%

    # filter by medium, sample fraction, QC comments
    filter(
      grepl(
        "^(Surface Water|Water|Estuary)$",
        Activity_MediaSubdivision,
        ignore.case = TRUE
      ) |
        is.na(Activity_MediaSubdivision),
      !grepl(
        "vapor|volatile",
        Result_SampleFraction,
        ignore.case = TRUE
      ) |
        is.na(Result_SampleFraction),
      !grepl(
        paste(bad_data_tokens, collapse = '|'),
        DataQuality_ResultComment,
        ignore.case = TRUE
      )
    ) %>%

    #drop non-numeric values
    mutate(val = as.numeric(Result_Measure)) %>%
    filter(!is.na(val)) %>%

    #join lat/lon info from site attributes. drop if missing
    left_join(
      select(
        ms,
        Location_Identifier,
        lat = Location_LatitudeStandardized,
        lon = Location_LongitudeStandardized
      ),
      by = 'Location_Identifier'
    ) %>%
    filter(!is.na(lat), !is.na(lon)) %>%

    #conform to UTC. time incomplete, so keep date and time separate.
    mutate(
      tz = if_else(
        Activity_StartTimeZone %in% onames,
        Activity_StartTimeZone,
        NA
      )
    ) %>%
    left_join(gmt_offsets, by = c('Activity_StartTimeZone' = 'tz')) %>%
    mutate(tz = coalesce(gmt, tz)) %>%
    st_as_sf(coords = c('lon', 'lat'), crs = 4326)

  dd$tz[is.na(dd$tz)] <- tz_lookup(dd[is.na(dd$tz), ], method = "accurate")

  ddd <- dd %>%
    rename(date = Activity_StartDate, time = Activity_StartTime) %>%
    mutate(has_time = !is.na(time)) %>%
    rowwise() %>%
    mutate(
      dt_local = if (has_time) {
        ymd_hms(paste(date, time), tz = tz)
      } else {
        as.POSIXct(NA)
      },

      dt_utc = if (has_time) with_tz(dt_local, "UTC") else as.POSIXct(NA),

      date = if (has_time) as.Date(dt_utc) else date,
      time = if (has_time) format(dt_utc, "%H:%M:%S") else time
    ) %>%
    ungroup()

  #drop weird units. convert rest to CFU/100mL

  select(
    state = Location_State,
    var = Result_Characteristic,
    USGSpcode,
    val = Result_Measure,
    lat,
    lon,
    org = Org_Identifier,
    loc_type = Location_Type,
    date,
    time,
    tz_local = tz
  )

  Result_MeasureQualifierCode
  SampleCollectionMethod_Name
  Result_MeasureIdentifier
  Result_MeasureUnit
  Result_MeasureValueType
  ResultAnalyticalMethod_Identifier

  orgs <- dd %>%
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

  sizes <- tibble(state = s_, nrow = nrow(dd)) %>%
    bind_rows(sizes)

  fracs <- c(fracs, table(dd$Result_SampleFraction, useNA = 'ifany'))
  units <- c(units, table(mv$param_units, useNA = 'ifany'))
}

tapply(fracs, names(fracs), sum)
tapply(units, names(units), sum)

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
