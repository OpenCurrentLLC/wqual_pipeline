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
# enterococci-only pull (see retrieve_wqp_entero.R) lives in parallel dirs
rawdir_entero <- file.path(filter(paths, name == 'rawdir')$path, 'wqp_entero')
rawdir2_entero <- file.path(
  filter(paths, name == 'rawdir')$path,
  'wqp_entero_bigstate_counties'
)
mungedir <- file.path(filter(paths, name == 'mungedir')$path, 'wqp')
chars <- readLines('cfg/wqp_vars.txt')

dir.create(mungedir, recursive = TRUE, showWarnings = FALSE)

## Munge one (state-dir, county-dir) pair of WQP raw feathers into the
## harmonized schema. Factored into a function so the original FIB pull and the
## separate enterococci-only pull share identical cleaning logic. `statedir` is
## where per-state intermediate feathers are written (debug/resume aids only;
## final_harmonize reads the combined file in mungedir/..).
munge_wqp_dirs <- function(rawdir, rawdir2, statedir) {

  dir.create(statedir, recursive = TRUE, showWarnings = FALSE)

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

    ## Newer dataRetrieval (>= 2.7.x) returns "" for empty fields where older
    ## versions returned NA. The is.na()-based filters below (media subdivision,
    ## qualifier code, comments) silently drop "" rows, so normalize blanks to NA
    ## first. Harmless on the original pull (already NA).
    d <- d %>%
      mutate(across(
        where(is.character),
        ~ if_else(trimws(.x) == "", NA_character_, .x)
      ))

    ## record coverage/availability/specification stats. these accumulators
    ## (detlims/orgs/sizes/fracs/units/qc_codes/subdivision) must be declared
    ## before the call to munge_wqp_dirs() if you re-enable any of this; the
    ## summary writers at the bottom of the script consume them.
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
    #     Result_ResultDetectionCondition, DetectionLimit_TypeA, gotA,
    #     DetectionLimit_TypeB, gotB, gotval, .keep_all = T
    #   ) %>%
    #   select(
    #     Result_ResultDetectionCondition, DetectionLimit_TypeA,
    #     DetectionLimit_MeasureA, DetectionLimit_TypeB,
    #     DetectionLimit_MeasureB, Result_Measure
    #   ) %>%
    #   bind_rows(detlims)
    # orgs <- d %>%
    #   filter(!grepl('REQUEST', Org_Identifier),
    #          grepl('coli', Result_Characteristic, ignore.case = TRUE)) %>%
    #   count(Org_Identifier, Org_FormalName, Org_Type, Location_State,
    #         Result_Characteristic) %>%
    #   group_by(Org_Identifier, Org_FormalName, Org_Type, Location_State) %>%
    #   summarize(total_coliform_obs = sum(n, na.rm = TRUE), .groups = 'drop') %>%
    #   bind_rows(orgs)
    # sizes <- tibble(state = s_, nrow = nrow(d)) %>% bind_rows(sizes)
    # fracs <- c(fracs, table(d$Result_SampleFraction, useNA = 'ifany'))
    # units <- c(units, table(d$Result_MeasureUnit, useNA = 'ifany'))
    # qc_codes <- c(qc_codes, table(d$Result_MeasureQualifierCode, useNA = 'ifany'))
    # subdivision <- c(subdivision, table(d$Activity_MediaSubdivision, useNA = 'ifany'))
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
    ## (Timezone resolution via Activity_StartTimeZone + tz_lookup() was
    ## explored but abandoned — see git history for the full snippet.)

    ## drop weird units. convert rest to CFU/100mL
    d <- standardize_ecoli_units(
      d,
      value_col = 'val',
      unit_col = 'Result_MeasureUnit',
      allow_mpn_as_cfu = TRUE,
      keep_qpcr = FALSE
    ) %>%
      rename(val_std = value_cfu_100mL, orig_unit = unit_std)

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

    setDT(d)

    d <- d[,
      c(.SD[1L], .(val = mean(filled, na.rm = TRUE))),
      by = .(date, time, Result_Characteristic, lat, lon),
      .SDcols = c(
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

    write_feather(out, file.path(statedir, paste0(s_, '.feather')))
  }

  out
}

## original FIB pull. Skip if already munged (the raw FIB data is static — the
## enterococci data lives in a separate pull below). Delete wqp_munged.feather
## to force a full re-munge.
wqp_munged_path <- file.path(mungedir, '..', 'wqp_munged.feather')
if (!file.exists(wqp_munged_path)) {
  out <- munge_wqp_dirs(rawdir, rawdir2, mungedir)
  write_feather(out, wqp_munged_path)
} else {
  message("wqp_munged.feather exists — skipping re-munge of original FIB pull ",
          "(delete it to force).")
}

## separate enterococci-only pull (retrieve_wqp_entero.R), if present
if (dir.exists(rawdir_entero) &&
      length(list.files(rawdir_entero, pattern = 'data_')) +
      length(list.files(rawdir2_entero, pattern = 'data_')) > 0) {
  out_entero <- munge_wqp_dirs(
    rawdir_entero,
    rawdir2_entero,
    file.path(filter(paths, name == 'mungedir')$path, 'wqp_entero')
  )
  write_feather(out_entero, file.path(mungedir, '..', 'wqp_entero_munged.feather'))
} else {
  message("No enterococci pull found (wqp_entero) — run retrieve_wqp_entero.R to add it.")
}

## stats: re-enable the in-loop accumulators (above) then run these writers.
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

## detection-limit sanity check (uses the `detlims` accumulator)
# aa <- detlims %>%
#   mutate(gotA = !is.na(DetectionLimit_MeasureA),
#          gotB = !is.na(DetectionLimit_MeasureB),
#          gotval = !is.na(Result_Measure)) %>%
#   distinct(Result_ResultDetectionCondition, DetectionLimit_TypeA, gotA,
#            DetectionLimit_TypeB, gotB, gotval, .keep_all = T) %>%
#   select(Result_ResultDetectionCondition, DetectionLimit_TypeA,
#          val_dlA = DetectionLimit_MeasureA, DetectionLimit_TypeB,
#          val_dlB = DetectionLimit_MeasureB, val_std = Result_Measure)
# z2 <- apply_detection_limits(aa)
# View(arrange(z2, val_std))
