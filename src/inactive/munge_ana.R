library(dplyr)
library(readr)
library(feather)
library(stringr)
library(lubridate)
library(tidyr)

source('src/helpers.R')

paths <- read.csv('cfg/paths.csv')
rawdir   <- file.path(filter(paths, name == 'rawdir')$path, 'ana')
mungedir <- filter(paths, name == 'mungedir')$path
dir.create(mungedir, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Read combined observations ----

obs_file <- file.path(rawdir, "ana_qualidade_all_observations.csv")
if (!file.exists(obs_file)) stop("Combined observations file not found: ", obs_file)

d_raw <- read_csv(obs_file, show_col_types = FALSE,
                   col_types = cols(.default = col_character()))
message("Read ", nrow(d_raw), " raw observation rows.")

# ---- 2. Read station metadata for coordinates ----

stn_file <- file.path(rawdir, "ana_stations_qualidade.csv")
if (!file.exists(stn_file)) stop("Station file not found: ", stn_file)

stns <- read_csv(stn_file, show_col_types = FALSE,
                  col_types = cols(.default = col_character()))

# Identify columns in station metadata
find_col <- function(df, candidates) {
    hit <- intersect(names(df), candidates)
    if (length(hit) == 0) return(NA_character_)
    hit[1]
}

col_stn_code <- find_col(stns, c("Codigo", "CodEstacao", "codigo",
                                   "codEstacao", "EstacaoCodigo"))
col_lat      <- find_col(stns, c("Latitude", "latitude"))
col_lon      <- find_col(stns, c("Longitude", "longitude"))
col_rio      <- find_col(stns, c("RioNome", "NomeRio", "nmRio", "Rio"))
col_estado   <- find_col(stns, c("nmEstado", "Estado", "EstadoNome",
                                   "estado", "UF"))
col_municipio <- find_col(stns, c("nmMunicipio", "Municipio",
                                    "MunicipioNome", "municipio"))

if (is.na(col_stn_code) || is.na(col_lat) || is.na(col_lon)) {
    stop("Could not identify station code/lat/lon columns.\n",
         "  Available: ", paste(names(stns), collapse = ", "))
}

stns_clean <- stns %>%
    transmute(
        station_code = trimws(!!sym(col_stn_code)),
        lat = as.numeric(str_replace(!!sym(col_lat), ",", ".")),
        lon = as.numeric(str_replace(!!sym(col_lon), ",", ".")),
        rio = if (!is.na(col_rio)) as.character(!!sym(col_rio)) else NA_character_,
        estado = if (!is.na(col_estado)) as.character(!!sym(col_estado)) else NA_character_,
        municipio = if (!is.na(col_municipio)) as.character(!!sym(col_municipio)) else NA_character_
    ) %>%
    filter(!is.na(lat), !is.na(lon)) %>%
    distinct(station_code, .keep_all = TRUE)

message("  ", nrow(stns_clean), " stations with coordinates.")

# ---- 3. Identify columns in observation data ----

# ANA's DadosHidro XML returns various column names depending on the
# data type. For quality data (tipoDados=3), common patterns include:
#   DataHora / Data -> date/time of sample
#   <parameter-specific columns> or a long-format with parameter code
#
# The structure can be either:
#   a) Wide: one column per parameter (e.g., "Ecoli", "ColiformesTermotolerantes")
#   b) Long: columns like "NomeParametro"/"CodParametro" + "Valor"/"ValorStr"
#
# We handle both cases.

message("  Observation columns: ", paste(names(d_raw), collapse = ", "))

# Check if data is in long format (has a parameter code/name column)
col_param_code <- find_col(d_raw, c("CodParametro", "codParametro",
                                      "CodigoParametro", "ParametroCodigo"))
col_param_name <- find_col(d_raw, c("NomeParametro", "nmParametro",
                                      "ParametroNome", "Parametro"))
col_valor      <- find_col(d_raw, c("Valor", "ValorStr", "valor",
                                      "ResultadoTexto", "Resultado"))
col_data       <- find_col(d_raw, c("DataHora", "Data", "dataHora",
                                      "DataColeta", "data"))
col_hora       <- find_col(d_raw, c("Hora", "hora", "HoraColeta"))
col_obs_stn    <- find_col(d_raw, c("station_code", "CodEstacao",
                                      "codEstacao", "EstacaoCodigo"))

is_long_format <- !is.na(col_param_code) || !is.na(col_param_name)
if (is_long_format) {
    message("  Data appears to be in LONG format.")

    # ANA Sandre-equivalent parameter codes for microbial indicators:
    # These vary by ANA's internal coding. Common ones:
    #   Escherichia coli -> various codes
    #   Coliformes Termotolerantes (fecal coliforms) -> various codes
    # We filter by name pattern since codes aren't standardized across all ANA systems.

    param_col <- if (!is.na(col_param_name)) col_param_name else col_param_code

    d <- d_raw %>%
        mutate(
            param_raw = as.character(!!sym(param_col)),
            val_raw = as.character(!!sym(col_valor)),
            date_raw = as.character(!!sym(col_data)),
            time_raw = if (!is.na(col_hora)) as.character(!!sym(col_hora)) else NA_character_,
            station_code = as.character(!!sym(col_obs_stn))
        )

    # Map parameters by name pattern
    d <- d %>%
        mutate(var = case_when(
            str_detect(param_raw, regex("e\\.?\\s*coli|escherichia", ignore_case = TRUE)) ~ "Escherichia coli",
            str_detect(param_raw, regex("termotoleran|feca", ignore_case = TRUE)) ~ "Fecal coliforms",
            str_detect(param_raw, regex("coliformes\\s*totai|total\\s*coliform", ignore_case = TRUE)) ~ "Total coliforms",
            str_detect(param_raw, regex("enterococ", ignore_case = TRUE)) ~ "Intestinal enterococci",
            TRUE ~ NA_character_
        )) %>%
        filter(!is.na(var))

} else {
    message("  Data appears to be in WIDE format — searching for microbial columns.")

    # Look for columns that match microbial parameter names
    all_cols <- names(d_raw)
    ecoli_cols <- all_cols[str_detect(all_cols, regex("e\\.?coli|escherichia", ignore_case = TRUE))]
    fecal_cols <- all_cols[str_detect(all_cols, regex("termotoleran|feca", ignore_case = TRUE))]
    total_cols <- all_cols[str_detect(all_cols, regex("coliformes?\\s*totai|total.*coliform", ignore_case = TRUE))]
    entero_cols <- all_cols[str_detect(all_cols, regex("enterococ", ignore_case = TRUE))]

    micro_cols <- c(ecoli_cols, fecal_cols, total_cols, entero_cols)

    if (length(micro_cols) == 0) {
        stop("No microbial parameter columns found in wide-format data.\n",
             "  Available columns: ", paste(all_cols, collapse = ", "))
    }

    message("  Found microbial columns: ", paste(micro_cols, collapse = ", "))

    # Build a mapping
    col_var_map <- tibble(
        col_name = micro_cols,
        var = case_when(
            str_detect(micro_cols, regex("e\\.?coli|escherichia", ignore_case = TRUE)) ~ "Escherichia coli",
            str_detect(micro_cols, regex("termotoleran|feca", ignore_case = TRUE)) ~ "Fecal coliforms",
            str_detect(micro_cols, regex("coliformes?\\s*totai|total.*coliform", ignore_case = TRUE)) ~ "Total coliforms",
            str_detect(micro_cols, regex("enterococ", ignore_case = TRUE)) ~ "Intestinal enterococci"
        )
    )

    if (is.na(col_data)) {
        stop("Could not find date column.\n",
             "  Available: ", paste(all_cols, collapse = ", "))
    }

    d <- d_raw %>%
        mutate(
            date_raw = as.character(!!sym(col_data)),
            time_raw = if (!is.na(col_hora)) as.character(!!sym(col_hora)) else NA_character_,
            station_code = as.character(!!sym(col_obs_stn))
        ) %>%
        pivot_longer(
            cols = all_of(micro_cols),
            names_to = "col_name",
            values_to = "val_raw"
        ) %>%
        left_join(col_var_map, by = "col_name") %>%
        filter(!is.na(var), !is.na(val_raw), val_raw != "")
}

message("  ", nrow(d), " rows after parameter filtering.")

# ---- 4. Parse values and censoring ----

d <- d %>%
    mutate(
        censor_side = case_when(
            str_detect(val_raw, "^\\s*<") ~ "left",
            str_detect(val_raw, "^\\s*>") ~ "right",
            str_detect(val_raw, regex("ausente|n[aã]o\\s*detect|nd|ld",
                                       ignore_case = TRUE)) ~ "left",
            TRUE ~ NA_character_
        ),
        val = as.numeric(str_replace_all(val_raw, "[<>,]", ""))
    )

# ---- 5. Parse dates ----
d <- d %>%
    mutate(
        date = as.Date(parse_date_time(date_raw,
                                        orders = c("ymd", "ymd HMS", "ymd HM",
                                                   "dmy", "dmy HMS", "dmy HM"),
                                        quiet = TRUE)),
        time_local = if_else(
            !is.na(time_raw) & nchar(trimws(as.character(time_raw))) > 0,
            trimws(as.character(time_raw)),
            NA_character_
        )
    ) %>%
    filter(!is.na(date))

# ---- 6. Join station coordinates ----

d <- d %>%
    mutate(station_code = trimws(station_code)) %>%
    left_join(stns_clean, by = "station_code")

n_no_coords <- sum(is.na(d$lat) | is.na(d$lon))
if (n_no_coords > 0) {
    warning(n_no_coords, " rows have no station coordinates — dropping them.")
    d <- d %>% filter(!is.na(lat), !is.na(lon))
}

# ---- 7. Assemble final columns ----

out <- d %>%
    mutate(
        site_id   = paste0("ana_", station_code),
        state     = coalesce(estado, NA_character_),
        loc_type  = "river/stream",
        BWCat     = NA_character_,
        unit      = "CFU/100mL",
        orig_unit = "CFU/100mL",
        org       = "ANA",
        method    = NA_character_,
        source    = "ANA/QUALIÁGUA",
        USGSpcode = NA_character_
    ) %>%
    filter(!is.na(val), val >= 0) %>%
    select(date, time_local, var, val, site_id, lat, lon, state, loc_type,
           BWCat, unit, orig_unit, org, method, censor_side, source, USGSpcode) %>%
    distinct()

message("Final munged dataset: ", nrow(out), " rows, ",
        n_distinct(out$site_id), " sites, ",
        n_distinct(out$var), " variables.")

write_feather(out, file.path(mungedir, 'ana.feather'))
message("Done. Output written to ", file.path(mungedir, 'ana.feather'))
