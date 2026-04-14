library(dplyr)
library(readr)
library(httr2)
library(stringr)

stop('using xlsx file from here instead: https://www.lawa.org.nz/download-data')

source('src/helpers.R')

paths <- read.csv('cfg/paths.csv')
rawdir <- file.path(filter(paths, name == 'rawdir')$path, 'lawa')
dir.create(rawdir, recursive = TRUE, showWarnings = FALSE)

# ---- LAWA data via council Hilltop servers ----
# NZ regional councils expose raw water quality observations through Hilltop
# web services. We query each council's endpoint for E. coli and Enterococci.
#
# Step 1: Get site lists from each council
# Step 2: For each site, fetch E. coli / Enterococci observations
#
# Hilltop API pattern:
#   ?Service=Hilltop&Request=SiteList                          -> list of sites
#   ?Service=Hilltop&Request=MeasurementList&Site=<site>       -> measurements at site
#   ?Service=Hilltop&Request=GetData&Site=<site>&Measurement=<m>&From=...&To=...

# Council Hilltop endpoints (publicly accessible)
# Not all councils use the same URL pattern; some may be unavailable.
council_endpoints <- tribble(
    ~council,                ~base_url,
    "Northland",             "https://hilltop.nrc.govt.nz/Data.hts",
    "Auckland",              "https://environmentdata.aucklandcouncil.govt.nz/Data.hts",
    "Waikato",               "https://data.waikatoregion.govt.nz/Hilltop/Data.hts",
    "BayOfPlenty",           "https://monitoring.boprc.govt.nz/Data.hts",
    "Gisborne",              "https://hilltop.gdc.govt.nz/Data.hts",
    "HawkesBay",             "https://data.hbrc.govt.nz/Enviro/Data.hts",
    "Taranaki",              "https://hilltop.trc.govt.nz/Data.hts",
    "Horizons",              "https://hilltop.horizons.govt.nz/Data.hts",
    "Wellington",             "https://hilltop.gw.govt.nz/WQData.hts",
    "Tasman",                "https://hilltop.tasman.govt.nz/Data.hts",
    "Nelson",                "https://hilltop.nelson.govt.nz/Data.hts",
    "Marlborough",           "https://hilltop.marlborough.govt.nz/Data.hts",
    "WestCoast",             "https://hilltop.wcrc.govt.nz/Data.hts",
    "Canterbury",            "https://data.ecan.govt.nz/data/hilltop/Data.hts",
    "Otago",                 "https://hilltop.orc.govt.nz/Data.hts",
    "Southland",             "https://hilltop.es.govt.nz/Data.hts"
)

# Measurement names to search for (councils use slightly different names)
target_measurements <- c(
    "E. coli",
    "E.coli",
    "Escherichia coli",
    "Escherichia Coli",
    "Enterococci",
    "Faecal Coliforms",
    "Fecal Coliforms"
)

# ---- Helper: query Hilltop XML endpoint ----

hilltop_request <- function(base_url, params, timeout_sec = 120) {
    resp <- tryCatch({
        req <- request(base_url) |>
            req_url_query(!!!params) |>
            req_user_agent("ecoli-harmonization (R/httr2)") |>
            req_timeout(timeout_sec)
        req_perform(req)
    }, error = function(e) {
        message("    Request failed: ", conditionMessage(e))
        return(NULL)
    })

    if (is.null(resp)) return(NULL)
    if (resp_status(resp) >= 400) {
        message("    HTTP ", resp_status(resp))
        return(NULL)
    }

    tryCatch(
        resp_body_xml(resp),
        error = function(e) {
            message("    XML parse error: ", conditionMessage(e))
            return(NULL)
        }
    )
}

# ---- Step 1: Get site lists ----

sites_file <- file.path(rawdir, "lawa_sites.csv")

if (!file.exists(sites_file)) {
    message("=== Fetching site lists from council Hilltop servers ===")
    all_sites <- list()

    for (i in seq_len(nrow(council_endpoints))) {
        council <- council_endpoints$council[i]
        base_url <- council_endpoints$base_url[i]

        message("  ", council, ": fetching site list ...")
        doc <- hilltop_request(base_url, list(
            Service = "Hilltop",
            Request = "SiteList",
            Location = "Yes"
        ))

        if (is.null(doc)) {
            message("    FAILED — skipping council.")
            next
        }

        site_nodes <- xml2::xml_find_all(doc, ".//Site")
        if (length(site_nodes) == 0) {
            message("    No sites found.")
            next
        }

        site_names <- xml2::xml_attr(site_nodes, "Name")

        # Extract lat/lon from <Latitude> and <Longitude> or <Easting>/<Northing>
        lats <- xml2::xml_text(xml2::xml_find_first(site_nodes, ".//Latitude"))
        lons <- xml2::xml_text(xml2::xml_find_first(site_nodes, ".//Longitude"))

        sites_df <- tibble(
            council = council,
            base_url = base_url,
            site_name = site_names,
            lat = as.numeric(lats),
            lon = as.numeric(lons)
        )

        message("    ", nrow(sites_df), " sites.")
        all_sites[[length(all_sites) + 1]] <- sites_df
    }

    if (length(all_sites) > 0) {
        sites <- bind_rows(all_sites)
        message("Total: ", nrow(sites), " sites across all councils.")
        write_csv(sites, sites_file)
    } else {
        stop("No sites retrieved from any council!")
    }
} else {
    message("Already have site list: ", sites_file)
    sites <- read_csv(sites_file, show_col_types = FALSE)
}

# ---- Step 2: For each council, discover which measurements are available ----
# Then fetch E. coli / Enterococci data site by site.

FROM_DATE <- "1990-01-01"
TO_DATE   <- format(Sys.Date(), "%Y-%m-%d")

for (i in seq_len(nrow(council_endpoints))) {
    council <- council_endpoints$council[i]
    base_url <- council_endpoints$base_url[i]
    council_dir <- file.path(rawdir, "councils", council)
    combined_file <- file.path(rawdir, paste0("lawa_", tolower(council), ".csv"))

    if (file.exists(combined_file)) {
        message(council, ": already have combined file — skipping.")
        next
    }

    dir.create(council_dir, recursive = TRUE, showWarnings = FALSE)

    council_sites <- sites %>% filter(council == !!council)
    if (nrow(council_sites) == 0) {
        message(council, ": no sites — skipping.")
        next
    }

    message("=== ", council, ": fetching data for ", nrow(council_sites), " sites ===")

    all_obs <- list()

    for (j in seq_len(nrow(council_sites))) {
        site_name <- council_sites$site_name[j]
        site_slug <- str_replace_all(site_name, "[^A-Za-z0-9]", "_")
        site_file <- file.path(council_dir, paste0(site_slug, ".csv"))

        if (file.exists(site_file)) {
            next  # already fetched
        }

        # First, get measurement list for this site
        mlist_doc <- hilltop_request(base_url, list(
            Service = "Hilltop",
            Request = "MeasurementList",
            Site = site_name
        ), timeout_sec = 60)

        if (is.null(mlist_doc)) next

        # Extract measurement names
        ds_nodes <- xml2::xml_find_all(mlist_doc, ".//DataSource")
        meas_names <- xml2::xml_attr(ds_nodes, "Name")
        if (length(meas_names) == 0) {
            m_nodes <- xml2::xml_find_all(mlist_doc, ".//Measurement")
            meas_names <- xml2::xml_attr(m_nodes, "Name")
        }

        # Find matching measurements
        matches <- meas_names[tolower(meas_names) %in% tolower(target_measurements)]
        if (length(matches) == 0) next

        site_obs <- list()
        for (meas in matches) {
            data_doc <- hilltop_request(base_url, list(
                Service = "Hilltop",
                Request = "GetData",
                Site = site_name,
                Measurement = meas,
                From = FROM_DATE,
                To = TO_DATE
            ), timeout_sec = 180)

            if (is.null(data_doc)) next

            # Parse <Measurement> -> <Data> -> <E> (event) nodes
            # Each <E> has <T> (timestamp) and <I1> or <Value> (value)
            e_nodes <- xml2::xml_find_all(data_doc, ".//E")
            if (length(e_nodes) == 0) next

            timestamps <- xml2::xml_text(xml2::xml_find_first(e_nodes, ".//T"))
            # Value can be in <I1> or <Value> depending on Hilltop version
            values <- xml2::xml_text(xml2::xml_find_first(e_nodes, ".//I1"))
            if (all(is.na(values) | values == "")) {
                values <- xml2::xml_text(xml2::xml_find_first(e_nodes, ".//Value"))
            }

            obs_df <- tibble(
                council = council,
                site_name = site_name,
                lat = council_sites$lat[j],
                lon = council_sites$lon[j],
                measurement = meas,
                timestamp = timestamps,
                value_raw = values
            )

            site_obs[[length(site_obs) + 1]] <- obs_df
        }

        if (length(site_obs) > 0) {
            site_combined <- bind_rows(site_obs)
            write_csv(site_combined, site_file)
        }

        # Be polite — small delay between sites
        Sys.sleep(0.2)
    }

    # Combine all site files for this council
    site_files <- list.files(council_dir, pattern = "\\.csv$", full.names = TRUE)
    if (length(site_files) > 0) {
        all_council <- purrr::map_dfr(site_files, read_csv, show_col_types = FALSE,
                                       col_types = cols(.default = col_character()))
        message("  ", council, ": ", nrow(all_council), " total observations.")
        write_csv(all_council, combined_file)
    } else {
        message("  ", council, ": no data retrieved.")
    }
}

message("Done. Raw LAWA data saved to ", rawdir)
