library(dataRetrieval)
library(dplyr)
library(feather)
library(retry)
library(stringr)

chars <- c(
    'Escherichia coli',
    'Coliforms',
    'Fecal Coliform',
    'Fecal Bacteroidetes',
    'Total nonfecal coliform',
    'Fecal Streptococcus Group Bacteria',
    'Total Coliform',
    'Escherichia coli O157',
    'Enterohemorrhagic Escherichia coli',
    'Escherichia'
)

## verify that "narrow" data profile includes all relevant information once they
## repair schema links at https://www.waterqualitydata.us/beta/portal_userguide/.
## specifically:
## + are lat/long standardized to NAD83?
## + are comments distilled to one column?

## known, relevant columns:
# Location_Identifier
# unique(d$Result_Measure)
# # unique(d$Activity_Media) #search should return just "water" and "Water"
# Activity_StartDate, Activity_StartTime, Activity_StartTimeZone
# DataQuality_ResultComment
# Location_Latitude, Location_Longitude (now standardized to NAD83?)

# states <- stateCd[1:3, ] %>%
states <- stateCd %>%
    mutate(
        STUSAB = case_when(
            STATE_NAME == 'Palmyra Atoll' ~ 'PM',
            STATE_NAME == 'Unspecified' ~ 'UN',
            TRUE ~ STUSAB
        )
    )
rownames(states) <- seq(length = nrow(states))

if (any(is.na(states$STUSAB))) {
    stop('new territory added to WQX')
}

states_held <- str_extract(
    list.files('raw', pattern = 'data_'),
    'data_([A-Z]{2})',
    group = 1
)
states_to_get <- filter(states, STUSAB %in% setdiff(states$STUSAB, states_held))

for (i in seq_len(nrow(states_to_get))) {
    state_cd <- states_to_get$STATE[i]
    state_nm <- states_to_get$STUSAB[i]
    message("retrieving: ", state_nm)

    # df_summary <- #tryCatch(
    #     #{
    #     readWQPsummary(
    #         statecode = state_cd,
    #         CharacteristicName = chars,
    #         siteType = "Stream"
    #     )
    # #     },
    # #     error = function(cond) {
    # #         message(paste("No data for:", state_nm))
    # #         break()
    # #     }
    # # )

    # # df_summary <- df_summary %>%
    # #     group_by(CountyName) %>%
    # #     summarize(
    # #         start_year = min(YearSummarized, na.rm = TRUE),
    # #         end_year = max(YearSummarized, na.rm = TRUE),
    # #         count_activity = sum(ActivityCount, na.rm = TRUE),
    # #         count_result = sum(ResultCount, na.rm = TRUE)
    # #     ) %>%
    # #     ungroup()
    # # # filter(count_activity >= 40)

    # if (nrow(df_summary) == 0) {
    #     message(paste("No data for:", state_nm, "?"))
    # }

    suppressWarnings(rm(df_state))
    df_state <- try(
        {
            retry(
                {
                    readWQPdata(
                        # siteid = df_summary$MonitoringLocationIdentifier,
                        statecode = state_cd,
                        CharacteristicName = chars,
                        sampleMedia = c("Water", "water"),
                        ignore_attributes = FALSE,
                        dataProfile = 'narrow',
                        service = 'ResultWQX3'
                    )
                },
                when = "ERROR",
                max_tries = 4,
                interval = 1
                # timeout = 7200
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

    write_feather(df_state, paste0('raw/data_', state_nm, '.feather'))
    write_feather(
        attr(df_state, 'siteInfo'),
        paste0('raw/sitemeta_', state_nm, '.feather')
    )
    write_feather(
        attr(df_state, 'variableInfo'),
        paste0('raw/varmeta_', state_nm, '.feather')
    )
}
