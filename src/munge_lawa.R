library(dplyr)
library(readr)
library(readxl)
library(feather)
library(stringr)
library(lubridate)

source('src/helpers.R')

paths <- read.csv('cfg/paths.csv')
rawdir   <- file.path(filter(paths, name == 'rawdir')$path, 'lawa')
mungedir <- filter(paths, name == 'mungedir')$path
dir.create(mungedir, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Read raw Excel file (sheet 2) ----

xlsx_files <- list.files(rawdir, pattern = '\\.xlsx$', full.names = TRUE)
if (length(xlsx_files) == 0) stop("No .xlsx files found in ", rawdir)

xlsx_file <- xlsx_files[1]
message("Reading: ", xlsx_file, " (sheet 2) ...")
d_raw <- read_excel(xlsx_file, sheet = 2, col_types = "text")
message("  Read ", nrow(d_raw), " rows, ", ncol(d_raw), " columns.")
message("  Columns: ", paste(names(d_raw), collapse = ", "))

# ---- 2. Map Indicator to harmonized variable names ----

# Drop rows with unstated licensing
n_before_lic <- nrow(d_raw)
d_raw <- d_raw %>%
    filter(is.na(DataLicensingAttribute) |
           tolower(trimws(DataLicensingAttribute)) != "unstated")
message("  Dropped ", n_before_lic - nrow(d_raw), " rows with unstated licensing.")

d <- d_raw %>%
    mutate(var = case_when(
        str_detect(Indicator, regex("e\\.?\\s*coli|escherichia|^ecoli$", ignore_case = TRUE)) ~ "Escherichia coli",
        str_detect(Indicator, regex("enterococc", ignore_case = TRUE)) ~ "Intestinal enterococci",
        str_detect(Indicator, regex("fa?ecal coliform", ignore_case = TRUE)) ~ "Fecal coliforms",
        str_detect(Indicator, regex("total coliform", ignore_case = TRUE)) ~ "Total coliforms",
        TRUE ~ NA_character_
    )) %>%
    filter(!is.na(var))

message("  ", nrow(d), " rows after variable mapping.")
message("  Variable breakdown:")
print(table(d$var, useNA = "ifany"))

# ---- 3. Parse values and censoring ----

# The dataset has explicit Censored (yes/no) and CensoredType columns,
# plus a Value column that should be numeric.
d <- d %>%
    mutate(
        censor_side = case_when(
            tolower(Censored) == "yes" & trimws(CensoredType) == "<" ~ "left",
            tolower(Censored) == "yes" & trimws(CensoredType) == ">" ~ "right",
            tolower(Censored) == "yes" ~ "left",  # default censored = left (non-detect)
            str_detect(Value, "^\\s*<") ~ "left",
            str_detect(Value, "^\\s*>") ~ "right",
            TRUE ~ NA_character_
        ),
        val = as.numeric(str_replace_all(Value, "[<>,]", ""))
    )

# ---- 4. Parse dates ----
# DateCollected is in M/D/YYYY format (e.g. "10/30/2019")
# But read_excel with col_types="text" may return Excel serial numbers for dates.

d <- d %>%
    mutate(
        date = case_when(
            # If it looks like an Excel serial number (all digits, 4-5 chars)
            str_detect(DateCollected, "^\\d{4,5}(\\.\\d+)?$") ~
                as.Date(as.numeric(DateCollected), origin = "1899-12-30"),
            # Otherwise parse as date string
            TRUE ~ as.Date(parse_date_time(DateCollected,
                                            orders = c("mdy", "ymd", "dmy"),
                                            quiet = TRUE))
        )
    ) %>%
    filter(!is.na(date))

message("  ", nrow(d), " rows after date parsing.")
message("  Date range: ", min(d$date), " to ", max(d$date))

# ---- 5. Parse coordinates ----

d <- d %>%
    mutate(
        lat = as.numeric(Latitude),
        lon = as.numeric(Longitude)
    ) %>%
    filter(!is.na(lat), !is.na(lon))

# ---- 6. Map SiteType to loc_type ----

d <- d %>%
    mutate(loc_type = case_when(
        str_detect(SiteType, regex("river|stream", ignore_case = TRUE)) ~ "river/stream",
        str_detect(SiteType, regex("lake", ignore_case = TRUE)) ~ "lake",
        str_detect(SiteType, regex("coast|beach|marine|sea|ocean", ignore_case = TRUE)) ~ "ocean",
        str_detect(SiteType, regex("estuar|lagoon|tidal", ignore_case = TRUE)) ~ "estuary",
        str_detect(SiteType, regex("ground", ignore_case = TRUE)) ~ "groundwater/well",
        TRUE ~ NA_character_
    ))

message("  SiteType breakdown:")
print(table(d$SiteType, d$loc_type, useNA = "ifany"))

# ---- 7. Assemble final columns ----

out <- d %>%
    mutate(
        site_id   = paste0("lawa_", coalesce(LawaSiteID, SiteID,
                           paste0(round(lat, 5), "_", round(lon, 5)))),
        state     = Region,
        time_local = NA_character_,
        BWCat     = NA_character_,
        unit      = "CFU/100mL",
        orig_unit = "CFU/100mL",
        org       = Agency,
        method    = NA_character_,
        source    = "LAWA",
        USGSpcode = NA_character_
    ) %>%
    filter(!is.na(val), val >= 0) %>%
    select(date, time_local, var, val, site_id, lat, lon, state, loc_type,
           BWCat, unit, orig_unit, org, method, censor_side, source, USGSpcode) %>%
    distinct()

out$state <- 'New Zealand'

message("Final munged dataset: ", nrow(out), " rows, ",
        n_distinct(out$site_id), " sites, ",
        n_distinct(out$var), " variables.")

# Breakdown by loc_type
out %>% count(loc_type) %>% print()

write_feather(out, file.path(mungedir, 'lawa.feather'))
message("Done. Output written to ", file.path(mungedir, 'lawa.feather'))
