library(dataRetrieval)
library(dplyr)
library(feather)
library(retry)
library(stringr)


## config

paths <- read.csv('cfg/paths.csv')
rawdir <- file.path(filter(paths, name == 'rawdir')$path, 'wqp')
rawdir2 <- file.path(
    filter(paths, name == 'rawdir')$path,
    'wqp_bigstate_counties'
)
chars <- readLines('cfg/wqp_vars.txt')

large_states <- c("CA", "MN", "MI", "FL", "TX", "WI", "NY", "PA",
                  "WY", "VA", "NJ", "OR", "OK")


## setup

dir.create(rawdir, showWarnings = FALSE, recursive = TRUE)
dir.create(rawdir2, showWarnings = FALSE, recursive = TRUE)

states <- stateCd %>%
    mutate(
        STUSAB = case_when(
            STATE_NAME == 'Palmyra Atoll' ~ 'PM',
            STATE_NAME == 'Unspecified' ~ 'UN',
            TRUE ~ STUSAB
        )
    )

if (any(is.na(states$STUSAB))) {
    stop('new territory added to WQX')
}

states_held <- str_extract(
    list.files(rawdir, pattern = 'data_'),
    'data_([A-Z]{2})',
    group = 1
)
states_to_get <- filter(states, STUSAB %in% setdiff(states$STUSAB, states_held))
# states_to_get = states_to_get[c(6, 8, 9, 12, 14),]

## retrieve

for (i in seq_len(nrow(states_to_get))) {
    state_cd <- states_to_get$STATE[i]
    state_nm <- states_to_get$STUSAB[i]
    message("retrieving: ", state_nm)

    ## large states chunked by county

    if (state_nm %in% large_states) {
        cntys <- countyCd %>%
            filter(STUSAB == state_nm)

        counties_held <- str_extract(
            list.files(rawdir2, pattern = 'data_'),
            paste0('data_', state_nm, '_([0-9]{3})'),
            group = 1
        ) %>%
            na.omit()
        counties_to_get <- cntys %>%
            filter(COUNTY %in% setdiff(cntys$COUNTY, counties_held)) %>%
            pull(COUNTY)

        for (j in seq_along(counties_to_get)) {
            county_code <- counties_to_get[j]
            message("retrieving county: ", state_nm, county_code)

            df_cnty <- try(
                {
                    retry(
                        {
                            readWQPdata(
                                statecode = state_cd,
                                countycode = county_code,
                                characteristicName = chars,
                                sampleMedia = c("Water", "water"),
                                ignore_attributes = FALSE,
                                dataProfile = 'narrow',
                                service = 'ResultWQX3'
                            )
                        },
                        when = "ERROR",
                        max_tries = 4,
                        interval = 1
                    )
                },
                silent = TRUE
            )

            if (
                inherits(df_cnty, 'try-error') ||
                    nrow(df_cnty) == 0
            ) {
                message(paste("No data for:", county_code, "?"))
                next
            }

            write_feather(
                df_cnty,
                paste0(
                    rawdir2,
                    '/data_',
                    state_nm,
                    '_',
                    county_code,
                    '.feather'
                )
            )
            write_feather(
                attr(df_cnty, 'siteInfo'),
                paste0(
                    rawdir2,
                    '/sitemeta_',
                    state_nm,
                    '_',
                    county_code,
                    '.feather'
                )
            )
            write_feather(
                attr(df_cnty, 'variableInfo'),
                paste0(
                    rawdir2,
                    '/varmeta_',
                    state_nm,
                    '_',
                    county_code,
                    '.feather'
                )
            )
        }
    } else {
        ## small states retrieved wholesale
        df_state <- try(
            {
                retry(
                    {
                        readWQPdata(
                            statecode = state_cd,
                            characteristicName = chars,
                            sampleMedia = c("Water", "water"),
                            ignore_attributes = FALSE,
                            dataProfile = 'narrow',
                            service = 'ResultWQX3'
                        )
                    },
                    when = "ERROR",
                    max_tries = 4,
                    interval = 1
                )
            },
            silent = TRUE
        )

        if (
            inherits(df_state, 'try-error') ||
                nrow(df_state) == 0
        ) {
            message(paste("No data for:", state_nm, "?"))
            next
        }

        write_feather(df_state, paste0(rawdir, '/data_', state_nm, '.feather'))
        write_feather(
            attr(df_state, 'siteInfo'),
            paste0(rawdir, '/sitemeta_', state_nm, '.feather')
        )
        write_feather(
            attr(df_state, 'variableInfo'),
            paste0(rawdir, '/varmeta_', state_nm, '.feather')
        )
    }
}

incomplete_states <- c()
incomplete_cntys <- c()
ff <- list.files(rawdir, pattern = 'data_', full.names = TRUE)
for (f in ff) {
    if (any(grepl('ERROR', read_feather(f)$Org_Identifier))) {
        incomplete_states <- c(incomplete_states, f)
    }
}

ff <- list.files(rawdir2, pattern = 'data_', full.names = TRUE)
for (f in ff) {
    if (any(grepl('ERROR', read_feather(f)$Org_Identifier))) {
        incomplete_cntys <- c(incomplete_cntys, f)
    }
}

if(length(incomplete_states)) stop('incomplete state files: ', paste(incomplete_states, collapse = ', '))
if(length(incomplete_cntys)) stop('incomplete county files: ', paste(incomplete_cntys, collapse = ', '))
