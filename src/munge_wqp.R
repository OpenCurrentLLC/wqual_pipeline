library(data.table)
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
mungedir <- file.path(filter(paths, name == 'mungedir')$path, 'wqp')
chars <- readLines('cfg/wqp_vars.txt')

dir.create(mungedir, recursive = TRUE, showWarnings = FALSE)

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

## initialize: most of these vars store exploratory stats

orgs <- tibble()
sizes <- tibble()
fracs <- c()
units <- c()
qc_codes <- c()
subdivision <- c()
detlims <- tibble()

out <- tibble()

for (i in seq_along(states_held)) {
  s_ <- states_held[i]
  message("processing: ", s_)

  dl_by_state <- file.exists(file.path(rawdir, paste0('data_', s_, '.feather')))

  ## retrieve by state, or by county for big states
  if (dl_by_state) {
    d <- read_feather(file.path(rawdir, paste0('data_', s_, '.feather')))
    ms <- read_feather(file.path(rawdir, paste0('sitemeta_', s_, '.feather')))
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
          Location_Type,
          Location_Identifier,
          Result_Characteristic,
          Location_Identifier,
          Activity_StartTimeZone,
          Activity_StartTime,
          Activity_StartDate,
          Result_MeasureQualifierCode,
          ResultAnalyticalMethod_Name,
          Result_ResultDetectionCondition,
          DetectionLimit_TypeA,
          DetectionLimit_TypeB,
          DetectionLimit_MeasureA,
          DetectionLimit_MeasureB,
          DetectionLimit_MeasureUnitA,
          DetectionLimit_MeasureUnitB,
          USGSpcode
        ) %>%
        mutate(across(
          all_of(c(
            'Result_Measure',
            'DetectionLimit_MeasureA',
            'DetectionLimit_MeasureB'
          )),
          as.numeric
        ))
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
  }

  ## record coverage/availability/specification stats

  # detlims <- d %>%
  #   mutate(
  #     DetectionLimit_MeasureA = as.numeric(DetectionLimit_MeasureA),
  #     DetectionLimit_MeasureB = as.numeric(DetectionLimit_MeasureB),
  #     Result_Measure = as.numeric(Result_Measure),
  #     gotA = !is.na(DetectionLimit_MeasureA),
  #     gotB = !is.na(DetectionLimit_MeasureB),
  #     gotval = !is.na(Result_Measure)
  #   ) %>%
  #   distinct(
  #     Result_ResultDetectionCondition,
  #     DetectionLimit_TypeA,
  #     gotA,
  #     DetectionLimit_TypeB,
  #     gotB,
  #     gotval,
  #     .keep_all = T
  #   ) %>%
  #   select(
  #     Result_ResultDetectionCondition,
  #     DetectionLimit_TypeA,
  #     DetectionLimit_MeasureA,
  #     DetectionLimit_TypeB,
  #     DetectionLimit_MeasureB,
  #     Result_Measure
  #   ) %>%
  #   bind_rows(detlims)

  # orgs <- d %>%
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
  #   bind_rows(orgs)

  # sizes <- tibble(state = s_, nrow = nrow(d)) %>%
  #   bind_rows(sizes)

  # fracs <- c(fracs, table(d$Result_SampleFraction, useNA = 'ifany'))
  # units <- c(units, table(d$Result_MeasureUnit, useNA = 'ifany'))
  # qc_codes <- c(
  #   qc_codes,
  #   table(d$Result_MeasureQualifierCode, useNA = 'ifany')
  # )
  # subdivision <- c(
  #   subdivision,
  #   table(d$Activity_MediaSubdivision, useNA = 'ifany')
  # )

  # next

  d <- d %>%

    ## filter by medium, sample fraction, QC codes and comments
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
    mutate(val = as.numeric(Result_Measure)) %>%

    ## join lat/lon info from site attributes. drop if missing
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
    rename(date = Activity_StartDate, time = Activity_StartTime)

  ## Conform to UTC: time incomplete, so keep date and time separate.
  #
  #   mutate(
  #     tz = if_else(
  #       Activity_StartTimeZone %in% onames,
  #       Activity_StartTimeZone,
  #       NA
  #     )
  #   ) %>%
  #   left_join(gmt_offsets, by = c('Activity_StartTimeZone' = 'tz')) %>%
  #   mutate(tz = coalesce(gmt, tz)) %>%
  #   st_as_sf(coords = c('lon', 'lat'), crs = 4326)
  #
  # d$tz[is.na(d$tz)] <- tz_lookup(d[is.na(d$tz), ], method = "accurate")
  #
  # d <- d %>%
  #   rename(date = Activity_StartDate, time = Activity_StartTime) %>%
  #   mutate(has_time = !is.na(time)) %>%
  #   rowwise() %>%
  #   mutate(
  #     dt_local = if (has_time) {
  #       ymd_hms(paste(date, time), tz = tz)
  #     } else {
  #       as.POSIXct(NA)
  #     },
  #
  #     dt_utc = if (has_time) with_tz(dt_local, "UTC") else as.POSIXct(NA),
  #
  #     date = if (has_time) as.Date(dt_utc) else date,
  #     time = if (has_time) format(dt_utc, "%H:%M:%S") else time
  #   ) %>%
  #   ungroup()

  ## drop weird units. convert rest to CFU/100mL
  d <- standardize_ecoli_units(
    d,
    value_col = 'val',
    unit_col = 'Result_MeasureUnit',
    allow_mpn_as_cfu = TRUE,
    keep_qpcr = FALSE
  ) %>%
    rename(val_std = value_cfu_100mL, orig_unit = unit_std)
  # quantile(d$val, probs = seq(0, 1, by = 0.01))

  ## standardize detection limits

  d$DetectionLimit_MeasureA <- as.numeric(d$DetectionLimit_MeasureA)
  d <- standardize_ecoli_units(
    d,
    value_col = 'DetectionLimit_MeasureA',
    unit_col = 'DetectionLimit_MeasureUnitA',
    allow_mpn_as_cfu = TRUE,
    keep_qpcr = FALSE
  ) %>%
    rename(val_dlA_std = value_cfu_100mL)

  d$DetectionLimit_MeasureB <- as.numeric(d$DetectionLimit_MeasureB)
  d <- standardize_ecoli_units(
    d,
    value_col = 'DetectionLimit_MeasureB',
    unit_col = 'DetectionLimit_MeasureUnitB',
    allow_mpn_as_cfu = TRUE,
    keep_qpcr = FALSE
  ) %>%
    rename(val_dlB_std = value_cfu_100mL)

  #use 1/2 lower DL for low-censor, upper DL for high-censor
  d <- apply_detection_limits(d)

  ## average duplicates

  # d <- d %>%
  #   mutate(
  #     lon = st_coordinates(.)[, 1],
  #     lat = st_coordinates(.)[, 2]
  #   ) %>%
  #   st_set_geometry(NULL)

  setDT(d)

  d <- d[,
    c(.SD[1L], .(val = mean(filled, na.rm = TRUE))),
    by = .(date, time, Result_Characteristic, lat, lon),
    .SDcols = c(
      # "tz",
      "Location_State",
      "Location_Type",
      "Location_Identifier",
      "orig_unit",
      "Org_Identifier",
      "USGSpcode",
      "ResultAnalyticalMethod_Name",
      "censor_side"
    )
  ] %>%
    as_tibble()

  ## final filter and much-needed column organization
  out <- d %>%
    filter(!is.na(val)) %>%
    mutate(unit = 'CFU/100mL',
           source = 'WQP') %>%
    select(
      date,
      time_local = time,
      # time_utc = time,
      # tz_local = tz,
      var = Result_Characteristic,
      val,
      site_id = Location_Identifier,
      lat,
      lon,
      state = Location_State,
      loc_type = Location_Type,
      unit,
      orig_unit,
      org = Org_Identifier,
      USGSpcode,
      method = ResultAnalyticalMethod_Name,
      censor_side,
      source
    ) %>%
    bind_rows(out)

  write_feather(out, file.path(mungedir, paste0(s_, '.feather')))
}

out %>%
  write_feather(file.path(mungedir, '..', 'wqp_munged.feather'))

## stats: uncomment mid-loop section to record them

# tapply(fracs, names(fracs), sum) %>%
#   tibble::enframe('frac', 'count') %>%
#   mutate(count = as.integer(count)) %>%
#   arrange(desc(count)) %>%
#   readr::write_csv('data/sample_fractions.csv')
# tapply(units, names(units), sum) %>%
#   tibble::enframe('unit', 'count') %>%
#   mutate(count = as.integer(count)) %>%
#   arrange(desc(count)) %>%
#   readr::write_csv('data/units.csv')
# tapply(qc_codes, names(qc_codes), sum) %>%
#   tibble::enframe('code', 'count') %>%
#   mutate(count = as.integer(count)) %>%
#   arrange(desc(count)) %>%
#   readr::write_csv('data/qc_codes.csv')
# tapply(subdivision, names(subdivision), sum) %>%
#   tibble::enframe('subdivision', 'count') %>%
#   mutate(count = as.integer(count)) %>%
#   arrange(desc(count)) %>%
#   readr::write_csv('data/subdivisions.csv')

# orgs %>%
#   group_by(Org_Identifier, Org_FormalName, Org_Type, Location_State) %>%
#   summarize(across(
#     total_coliform_obs:`Enterohemorrhagic Escherichia coli`,
#     ~ sum(., na.rm = TRUE)
#   )) %>%
#   mutate(
#     total_obs = rowSums(
#       across(
#         `Total Coliform`:`Enterohemorrhagic Escherichia coli`
#       ),
#       na.rm = TRUE
#     )
#   ) %>%
#   arrange(desc(total_coliform_obs)) %>%
#   select(1:5) %>%
#   readr::write_csv('data/ecoli_orgs.csv')

## exploratory misc

# aa <- detlims %>%
#   mutate(
#     gotA = !is.na(DetectionLimit_MeasureA),
#     gotB = !is.na(DetectionLimit_MeasureB),
#     gotval = !is.na(Result_Measure)
#   )  %>%
#   distinct(
#     Result_ResultDetectionCondition,
#     DetectionLimit_TypeA,
#     gotA,
#     DetectionLimit_TypeB,
#     gotB,
#     gotval,
#     .keep_all = T
#   ) %>%
#     select(
#       Result_ResultDetectionCondition,
#       DetectionLimit_TypeA,
#       val_dlA = DetectionLimit_MeasureA,
#       DetectionLimit_TypeB,
#       val_dlB = DetectionLimit_MeasureB,
#       val_std = Result_Measure
#     )
#   # mutate(val_std = NA, val_dl = 1, val_dlA = 1, val_dlB = 1)
# z2 <- apply_detection_limits(aa)
# View(arrange(z2, val_std))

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
