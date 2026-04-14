library(dplyr)
library(readr)
library(httr2)
library(jsonlite)
library(stringr)
library(xml2)

source('src/helpers.R')

paths <- read.csv('cfg/paths.csv')
rawdir <- file.path(filter(paths, name == 'rawdir')$path, 'ana')
dir.create(rawdir, recursive = TRUE, showWarnings = FALSE)

# ---- ANA QUALIÁGUA / RNQA ----
# ANA's water quality monitoring network (Rede Nacional de Qualidade de Água)
# exposes individual sample observations through a SNIRH/HIDROWEB-style API.
#
# Two main approaches:
#   1. The SNIRH "Telemetria" / "Dados Convencionais" web service
#   2. The qualiagua.ana.gov.br portal (backed by the same database)
#
# The most reliable bulk access is via the SNIRH web services:
#   - Station list: https://www.snirh.gov.br/hidroweb/rest/api/documento/convencionais?tipo=3
#   - Or via the older XML service at:
#     http://telemetriaws1.ana.gov.br/ServiceANA.asmx
#
# We use the telemetria/SNIRH web service which provides:
#   - HidroInventario: station metadata (coords, river, state, etc.)
#   - DadosHidro: individual observations by station + parameter

# ---- Configuration ----

# ANA ServiceANA SOAP/REST endpoints
INVENTORY_URL <- "http://telemetriaws1.ana.gov.br/ServiceANA.asmx/HidroInventario"
DATA_URL      <- "http://telemetriaws1.ana.gov.br/ServiceANA.asmx/DadosHidro"

# Parameter codes for water quality in ANA's system:
#   TypeData = 3 -> water quality stations
#   Within quality data, parameter filtering is done post-download
#   (the API returns all parameters for a station)

# ---- Step 1: Fetch station inventory (water quality stations) ----

stn_file <- file.path(rawdir, "ana_stations_qualidade.csv")

if (!file.exists(stn_file)) {
    message("Fetching ANA water quality station inventory ...")

    # HidroInventario parameters:
    #   codEstDE = "" (all stations)
    #   codEstATE = ""
    #   tpEst = 3 (quality stations; 1=fluviometric, 2=pluviometric, 3=quality)
    #   nmEst = ""
    #   nmRio = ""
    #   codSubBacia = ""
    #   codBacia = ""
    #   nmMunicipio = ""
    #   nmEstado = ""
    #   sgResp = ""
    #   sgOper = ""
    #   telession = ""

    resp <- tryCatch({
        request(INVENTORY_URL) |>
            req_url_query(
                codEstDE = "",
                codEstATE = "",
                tpEst = "3",
                nmEst = "",
                nmRio = "",
                codSubBacia = "",
                codBacia = "",
                nmMunicipio = "",
                nmEstado = "",
                sgResp = "",
                sgOper = "",
                telession = ""
            ) |>
            req_user_agent("ecoli-harmonization (R/httr2)") |>
            req_timeout(300) |>
            req_perform()
    }, error = function(e) {
        message("  ERROR fetching inventory: ", conditionMessage(e))
        NULL
    })

    if (is.null(resp)) stop("Could not fetch station inventory.")

    doc <- resp_body_xml(resp)

    # The response is XML with <Table> elements inside <DataSet>
    tables <- xml_find_all(doc, ".//Table")
    if (length(tables) == 0) {
        # Try alternative path
        tables <- xml_find_all(doc, ".//*[local-name()='Table']")
    }

    if (length(tables) == 0) stop("No station records found in inventory response.")

    message("  Parsing ", length(tables), " station records ...")

    parse_station <- function(node) {
        kids <- xml_children(node)
        vals <- xml_text(kids)
        nms  <- xml_name(kids)
        tibble(!!!setNames(as.list(vals), nms))
    }

    stns <- purrr::map_dfr(tables, parse_station)
    message("  Retrieved ", nrow(stns), " water quality stations.")
    write_csv(stns, stn_file)
    message("  Saved to ", stn_file)
} else {
    message("Already have station inventory: ", stn_file)
    stns <- read_csv(stn_file, show_col_types = FALSE,
                     col_types = cols(.default = col_character()))
}

# ---- Step 2: Fetch observations station by station ----

# Identify station code column
find_col <- function(df, candidates) {
    hit <- intersect(names(df), candidates)
    if (length(hit) == 0) return(NA_character_)
    hit[1]
}

col_stn_code <- find_col(stns, c("Codigo", "CodEstacao", "codigo",
                                   "codEstacao", "EstacaoCodigo"))
if (is.na(col_stn_code)) {
    message("  Available columns: ", paste(names(stns), collapse = ", "))
    stop("Could not identify station code column in inventory.")
}

station_codes <- unique(trimws(stns[[col_stn_code]]))
station_codes <- station_codes[!is.na(station_codes) & station_codes != ""]
message("Will fetch data for ", length(station_codes), " stations.")

obs_dir <- file.path(rawdir, "stations")
dir.create(obs_dir, recursive = TRUE, showWarnings = FALSE)

for (idx in seq_along(station_codes)) {
    code <- station_codes[idx]
    stn_obs_file <- file.path(obs_dir, paste0("stn_", code, ".csv"))

    if (file.exists(stn_obs_file)) next

    if (idx %% 100 == 0) {
        message("  Progress: ", idx, "/", length(station_codes), " stations ...")
    }

    # DadosHidro parameters:
    #   codEstacao = station code
    #   dataInicio = start date (dd/MM/yyyy)
    #   dataFim = end date
    #   tipoDados = 3 (quality)
    #   nivelConsistencia = "" (all)
    resp <- tryCatch({
        request(DATA_URL) |>
            req_url_query(
                codEstacao = code,
                dataInicio = "01/01/1970",
                dataFim = format(Sys.Date(), "%d/%m/%Y"),
                tipoDados = "3",
                nivelConsistencia = ""
            ) |>
            req_user_agent("ecoli-harmonization (R/httr2)") |>
            req_timeout(180) |>
            req_perform()
    }, error = function(e) {
        message("    Station ", code, " ERROR: ", conditionMessage(e))
        return(NULL)
    })

    if (is.null(resp)) next

    doc <- tryCatch(resp_body_xml(resp), error = function(e) NULL)
    if (is.null(doc)) next

    tables <- xml_find_all(doc, ".//Table")
    if (length(tables) == 0) {
        tables <- xml_find_all(doc, ".//*[local-name()='Table']")
    }

    if (length(tables) == 0) next
    parse_obs <- function(node) {
        kids <- xml_children(node)
        vals <- xml_text(kids)
        nms  <- xml_name(kids)
        tibble(!!!setNames(as.list(vals), nms))
    }

    obs <- tryCatch(
        purrr::map_dfr(tables, parse_obs),
        error = function(e) NULL
    )

    if (is.null(obs) || nrow(obs) == 0) next

    obs$station_code <- code
    write_csv(obs, stn_obs_file)

    Sys.sleep(0.3)  # be polite
}

# ---- Step 3: Combine all station files ----

combined_file <- file.path(rawdir, "ana_qualidade_all_observations.csv")

if (!file.exists(combined_file)) {
    message("Combining station observation files ...")
    stn_files <- list.files(obs_dir, pattern = "^stn_.*\\.csv$", full.names = TRUE)

    if (length(stn_files) == 0) {
        warning("No station observation files found!")
    } else {
        all_obs <- purrr::map_dfr(stn_files, read_csv, show_col_types = FALSE,
                                   col_types = cols(.default = col_character()))
        message("  Total: ", nrow(all_obs), " observation rows from ",
                length(stn_files), " stations.")
        write_csv(all_obs, combined_file)
        message("  Saved to ", combined_file)
    }
} else {
    message("Already have combined file: ", combined_file)
}

message("Done. Raw ANA/QUALIÁGUA data saved to ", rawdir)
