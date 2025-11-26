# install.packages(c("rvest","httr","xml2","stringr","purrr","dplyr","tidyr","lubridate"))
# library(rvest)
# library(xml2)
# library(httr)
# library(stringr)
# library(purrr)
# library(dplyr)
# library(tidyr)
# library(lubridate)

library(rvest)
library(xml2)
library(stringr)
library(purrr)
library(dplyr)
library(readr)
library(lubridate)

base <- "https://www.dws.gov.za/iwqs/microbio/report/WMA2012"

# --- helpers ---------------------------------------------------------------

# Get the year index page (e.g., NMMPkey_2024.htm) and extract
# (period start, period end, WMA name, absolute URL) for each WMA link.
discover_wma_period_links <- function(year = 2024) {
    idx_url <- sprintf("%s/NMMPkey_%d.htm", base, year)  # base = "https://www.dws.gov.za/iwqs/microbio/report/WMA2012"
    pg <- read_html(idx_url)

    as <- html_elements(pg, "a[href]")
    href <- html_attr(as, "href")
    txt  <- html_text2(as)

    # Keep only coli_*_NMMP_YYYY-MM-DD_YYYY-MM-DD.htm
    pat <- sprintf("coli_[^/]+_NMMP_%d-\\d{2}-\\d{2}_%d-\\d{2}-\\d{2}\\.htm$", year, year)
    keep <- str_detect(href, pat)

    tibble(
        year         = year,
        wma_name     = txt[keep] |> str_squish(),
        href         = href[keep],
        url          = url_absolute(href[keep], idx_url),
        period_start = str_extract(href[keep], sprintf("%d-\\d{2}-\\d{2}", year)) |> as.Date(),
        period_end   = str_match(href[keep], sprintf("%d-\\d{2}-\\d{2}_(%d-\\d{2}-\\d{2})", year, year))[,2] |> as.Date()
    ) |>
        distinct()
}

# Parse a single WMA/month HTML page into tidy rows.
parse_wma_month_page <- function(url) {
    pg <- read_html(url)

    # collect all table rows; most pages have a single big table
    trs <- html_elements(pg, "tr")

    # helper to extract numeric (with "-" => NA)
    # parse_count <- function(x) {
    #     x <- str_squish(x)
    #     if (x %in% c("-", "")) return(NA_integer_)
    #     # if you ever see ">2400", switch to parse_number(x) and store a qualifier
    #     parse_integer(x, na = c("-", ""))
    # }

    # iterate from 3rd row onward (skip two header rows)
    out <- map(seq_along(trs), function(i) {
        if (i <= 2) return(NULL)
        tds <- html_elements(trs[[i]], "td")
        if (length(tds) < 6) return(NULL)  # guard against blank/short rows

        # col 2 = site id; may be inside <a>
        site_cell <- tds[[2]]
        site_a <- html_element(site_cell, "a")
        site_id <- if (!is.na(site_a)) html_text2(site_a) else html_text2(site_cell)
        site_id <- str_squish(site_id)

        # cols 4,5,6
        date_chr <- html_text2(tds[[4]]) |> str_squish()
        # be defensive: extract ISO date if cell has extra text
        date_chr <- str_extract(date_chr, "\\d{4}-\\d{2}-\\d{2}")
        if (is.na(date_chr)) return(NULL)

        e_coli_chr <- html_text2(tds[[5]]) |> str_squish()
        fc_chr     <- html_text2(tds[[6]]) |> str_squish()

        tibble(
            site_id = site_id,
            date = as.Date(date_chr),
            e_coli = e_coli_chr,
            faecal_coliforms = fc_chr
            # e_coli = parse_count(e_coli_chr),
            # faecal_coliforms = parse_count(fc_chr)
        )
    }) |>
        # list_cbind() |>
        bind_rows()

    if (nrow(out) == 0) stop(paste(url, 'not parsing properly'))
    # if (nrow(out) == 0) return(tibble(site_id=character(), date=as.Date(character()),
    #                                   e_coli=integer(), faecal_coliforms=integer(),
    #                                   page_url=character()))
    mutate(out, page_url = url)
}



# --- driver ---------------------------------------------------------------

comp <- list()
for(yr in 1990:2024){

    wma_index <- map_df(yr, discover_wma_period_links)

    nmmp_raw <- wma_index %>%
        mutate(data = map(url, safely(parse_wma_month_page))) %>%
        mutate(
            data_ok = map_lgl(data, ~ is.null(.x$error)),
            data    = map(data, ~ .x$result %||% tibble())
        )

    comp[[as.character(yr)]] <- nmmp_raw %>%
        select(year, period_start, period_end, wma_name, url, data_ok, data) %>%
        unnest(data) %>%
        relocate(site_id, date, e_coli, faecal_coliforms) %>%
        select(site_id, date, e_coli, faecal_coliforms)
}

d <- map_dfr(comp, bind_rows)
# unique(d$e_coli[is.na(as.numeric(d$e_coli))])

d %>%
    mutate(e_coli = as.numeric(if_else(e_coli == '-', NA, e_coli)),
           faecal_coliforms = as.numeric(if_else(faecal_coliforms == '-', NA, faecal_coliforms)))


gg <- read_csv('data/raw/nmmp_south_africa/Inventory_of_microbial_monitoring_data_for_surface_waterdata.csv')
