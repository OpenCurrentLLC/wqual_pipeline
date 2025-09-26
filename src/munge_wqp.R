library(dplyr)
library(feather)
library(stringr)
library(tidyr)
library(lutz)
library(sf)
library(lubridate)
library(purrr)

# CONSIDER:
# alternative Activity_MediaSubdivision values, e.g. "effluent", "Groundwater", NA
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

if (length(intersect(unique(counties_held[, 1]), states_held))) {
  stop("this shouldn't happen. either downloading by state OR county")
}

states_held <- c(unique(counties_held[, 1]), states_held)

orgs <- tibble()
sizes <- tibble()
fracs <- c()
units <- c()
qc_codes <- c()
subdivision <- c()

for (i in seq_along(states_held)) {
  s_ <- states_held[i]
  message("processing: ", s_)

  dl_by_state <- file.exists(file.path(rawdir, paste0('data_', s_, '.feather')))

  if (dl_by_state) {
    d <- read_feather(file.path(rawdir, paste0('data_', s_, '.feather')))
    ms <- read_feather(file.path(rawdir, paste0('sitemeta_', s_, '.feather')))
    # mv <- read_feather(file.path(rawdir, paste0('varmeta_', s_, '.feather')))
  } else {
    d <- map_dfr(
      list.files(
        rawdir2,
        pattern = paste0('data_', s_, '_', '[0-9]{3}'),
        full.names = TRUE
      ),
      ~ read_feather(.x) %>%
        select(
          Activity_MediaSubdivision,
          Result_SampleFraction,
          DataQuality_ResultComment,
          Result_Measure,
          Result_MeasureUnit,
          Org_Identifier,
          Org_FormalName,
          Org_Type,
          Location_State,
          Result_Characteristic,
          Location_Identifier,
          Activity_StartTimeZone,
          Activity_StartTime,
          Activity_StartDate,
          Result_MeasureQualifierCode,
          ResultAnalyticalMethod_Name
        ) %>%
        mutate(across(Result_Measure, as.numeric))
    )

    ms <- map_dfr(
      list.files(
        rawdir2,
        pattern = paste0('sitemeta_', s_, '_', '[0-9]{3}'),
        full.names = TRUE
      ),
      ~ read_feather(.x) %>%
        select(
          Location_LatitudeStandardized,
          Location_LongitudeStandardized,
          Location_Identifier
        )
    )

    # mv <- map_dfr(
    #   list.files(
    #     rawdir2,
    #     pattern = paste0('varmeta_', s_, '_', '[0-9]{3}'),
    #     full.names = TRUE
    #   ),
    #   ~ read_feather(.x) %>% select(param_units)
    # )
  }

  dd <- d %>%

    # filter by medium, sample fraction, QC codes and comments
    filter(
      grepl(
        "^(Surface Water|Water|Estuary)$",
        Activity_MediaSubdivision,
        ignore.case = TRUE
      ) |
        is.na(Activity_MediaSubdivision),
      grepl(
        "total|suspended|none|^ ?$",
        Result_SampleFraction,
        ignore.case = TRUE
      ) |
        is.na(Result_SampleFraction),
      !grepl(
        paste(bad_data_tokens, collapse = '|'),
        DataQuality_ResultComment,
        ignore.case = TRUE
      ),
      grepl(
        "\\bRNAF\\b|\\bJ|\\bEST\\b",
        Result_MeasureQualifierCode,
        ignore.case = TRUE
      ) |
        is.na(Result_MeasureQualifierCode)
    ) %>%

    #drop non-numeric values
    mutate(val = as.numeric(Result_Measure)) %>%
    # filter(!is.na(val)) %>% #apply DLs later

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
  zzz <- standardize_ecoli_units(
    ddd,
    value_col = 'val',
    unit_col = 'Result_MeasureUnit',
    allow_mpn_as_cfu = TRUE,
    keep_qpcr = FALSE
  ) %>%
    rename(val_std = value_cfu_100mL, orig_unit = unit_std)
  # quantile(zzz$val, probs = seq(0, 1, by = 0.01))

  #standardize detection limits
  zzz$DetectionLimit_MeasureA <- as.numeric(zzz$DetectionLimit_MeasureA)
  zzz <- standardize_ecoli_units(
    zzz,
    value_col = 'DetectionLimit_MeasureA',
    unit_col = 'DetectionLimit_MeasureUnitA',
    allow_mpn_as_cfu = TRUE,
    keep_qpcr = FALSE
  ) %>%
    rename(val_dl = value_cfu_100mL)

  
# zzz$DetectionLimit_MeasureB <- as.numeric(zzz$DetectionLimit_MeasureB)
  # zzz <- standardize_ecoli_units(
  #   zzz,
  #   value_col = 'DetectionLimit_MeasureB',
  #   unit_col = 'DetectionLimit_MeasureUnitB',
  #   allow_mpn_as_cfu = TRUE,
  #   keep_qpcr = FALSE
  # ) %>%
  #   rename(val_dlb_std = value_cfu_100mL)

  #use 1/2 lower DL for BDL, max upper DL for ADL

  zz <- apply_detection_limits(zzz)

  #average duplicates

  #final filter and much-needed column organization
  zzz %>%
    filter(!droppable) %>%
    select(
      date,
      time,
      tz_local = tz,
      var = Result_Characteristic,
      val = val_std,
      state = Location_State,
      loc_type = Location_Type,
      lat,
      lon,
      orig_unit,
      org = Org_Identifier,
      USGSpcode,
      method = SampleCollectionMethod_Name
    )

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
  units <- c(units, table(dd$Result_MeasureUnit, useNA = 'ifany'))
  qc_codes <- c(
    qc_codes,
    table(dd$Result_MeasureQualifierCode, useNA = 'ifany')
  )
  subdivision <- c(
    subdivision,
    table(dd$Activity_MediaSubdivision, useNA = 'ifany')
  )
}

tapply(fracs, names(fracs), sum) %>%
  tibble::enframe('frac', 'count') %>%
  mutate(count = as.integer(count)) %>%
  arrange(desc(count)) %>%
  readr::write_csv('data/sample_fractions.csv')
tapply(units, names(units), sum) %>%
  tibble::enframe('unit', 'count') %>%
  mutate(count = as.integer(count)) %>%
  arrange(desc(count)) %>%
  readr::write_csv('data/units.csv')
tapply(qc_codes, names(qc_codes), sum) %>%
  tibble::enframe('code', 'count') %>%
  mutate(count = as.integer(count)) %>%
  arrange(desc(count)) %>%
  readr::write_csv('data/qc_codes.csv')
tapply(subdivision, names(subdivision), sum) %>%
  tibble::enframe('subdivision', 'count') %>%
  mutate(count = as.integer(count)) %>%
  arrange(desc(count)) %>%
  readr::write_csv('data/subdivisions.csv')

orgs %>%
  group_by(Org_Identifier, Org_FormalName, Org_Type, Location_State) %>%
  summarize(across(
    total_coliform_obs:`Enterohemorrhagic Escherichia coli`,
    ~ sum(., na.rm = TRUE)
  )) %>%
  mutate(
    total_obs = rowSums(
      across(
        `Total Coliform`:`Enterohemorrhagic Escherichia coli`
      ),
      na.rm = TRUE
    )
  ) %>%
  arrange(desc(total_coliform_obs)) %>%
  select(1:5) %>%
  readr::write_csv('data/ecoli_orgs.csv')

# dd %>%
#   select(
#     Org_Identifier,
#     Org_FormalName,
#     Org_Type,
#     Location_State,
#     Result_Characteristic
#   ) %>%
#   filter(
#     !grepl('REQUEST', Org_Identifier),
#     grepl('coli', Result_Characteristic, ignore.case = TRUE)
#   ) %>%
#   count(
#     Org_Identifier,
#     Org_FormalName,
#     Org_Type,
#     Location_State,
#     Result_Characteristic
#   ) %>%
#   group_by(Org_Identifier, Org_FormalName, Org_Type, Location_State) %>%
#   summarize(total_coliform_obs = sum(n, na.rm = TRUE), .groups = 'drop') %>%
#   # pivot_wider(
#   #   id_cols = Org_Identifier:Location_State,
#   #   names_from = Result_Characteristic,
#   #   values_from = Result_Characteristic,
#   #   values_fn = length,
#   #   values_fill = 0
#   # ) %>%
#   # distinct(Org_FormalName, .keep_all = TRUE) %>%

#   mutate(
#     total_obs = rowSums(
#       across(
#         `Total Coliform`:`Enterohemorrhagic Escherichia coli`
#       ),
#       na.rm = TRUE
#     )
#   ) %>%
#   arrange(desc(total_obs)) %>%
#   readr::write_csv('data/ecoli_orgs.csv')

distinct(orgs, Org_FormalName)
