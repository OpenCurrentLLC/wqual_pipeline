bad_data_tokens <- c(
  "beyond accept",
  "cancelled",
  "contaminat",
  "error",
  "fail",
  "improper",
  "instrument down",
  "interfere",
  "invalid",
  "no result",
  "no test",
  "not accept",
  "outside of accept",
  "problem",
  "qc exceed",
  "questionable",
  "suspect",
  "unable",
  "violat",
  "reject",
  "no data"
)

gmt_offsets <- tribble(
  ~tz,
  ~gmt,

  # First cover those present in WQX Domain Values:
  # https://cdx.epa.gov/wqx/download/DomainValues/TimeZone.csv

  # Atlantic Daylight Time
  "ADT",
  "Etc/GMT+3",
  # Alaska-Hawaii Standard Time (retired)
  "AHST",
  "Etc/GMT+10",
  # Alaska Daylight Time
  "AKDT",
  "Etc/GMT+8",
  # Alaska Standard Time
  "AKST",
  "Etc/GMT+9",
  # Atlantic Standard Time
  "AST",
  "Etc/GMT+4",
  # Bering Daylight Time (retired)
  "BDT",
  "Etc/GMT+10",
  # Bering Standard Time (retired)
  "BST",
  "Etc/GMT+11",
  # Central Daylight Time
  "CDT",
  "Etc/GMT+5",
  # Sweden Daylight Time or Central European Standard Time
  "CEST",
  "Etc/GMT-2",
  # Stockholm Sweden Time or Central European Time
  "CET",
  "Etc/GMT-1",
  # Central Standard Time
  "CST",
  "Etc/GMT+6",
  # Eastern Daylight Time
  "EDT",
  "Etc/GMT+4",
  # Eastern Standard Time
  "EST",
  "Etc/GMT+5",
  # Leave out GMT
  # Guam Standard Time Zone
  "GST",
  "Etc/GMT-10",
  # Hawaii-Aleutian Daylight Time
  "HADT",
  "Etc/GMT+9",
  # Hawaii-Aleutian Standard Time
  "HAST",
  "Etc/GMT+10",
  # Korea Standard Time
  "KST",
  "Etc/GMT-9",
  # Mountain Daylight Time
  "MDT",
  "Etc/GMT+6",
  # Mountain Standard Time
  "MST",
  "Etc/GMT+7",
  # Newfoundland Daylight Time
  "NDT",
  "Etc/GMT+2.5",
  # Newfoundland Standard Time
  "NST",
  "Etc/GMT+3.5",
  # Pacific Daylight Time
  "PDT",
  "Etc/GMT+7",
  # Pacific Standard Time
  "PST",
  "Etc/GMT+8",
  # American Samoa Standard Time
  "SST",
  "Etc/GMT+11",
  # Leave out UTC
  # Yukon Standard Time (retired)
  "YST",
  "Etc/GMT+9",

  # Other tz codes we've encountered:

  # Alaska-Hawaii Daylight Time
  "AHDT",
  "Etc/GMT+9",
  # Chamorro Standard Time
  "ChST",
  "Etc/GMT+10",
  # Hawaii–Aleutian Daylight Time
  "HDT",
  "Etc/GMT+9",
  # Hawaii Standard Time
  "HST",
  "Etc/GMT+10"
)

#' Standardize E. coli units to CFU/100mL (hero GPT function, verified legit)
#'
#' @param df data frame
#' @param value_col bare column name containing numeric values
#' @param unit_col bare column name containing unit strings
#' @param allow_mpn_as_cfu logical; if TRUE, treat MPN as CFU equivalents (approximate)
#' @param keep_qpcr logical; if TRUE, retain CCE/CE rows (tagged as 'qPCR_equivalents'); otherwise drop
#'
#' @return df with added columns:
#'   - value_cfu_100mL (numeric; NA if not convertible)
#'   - unit_cfu_100mL ('CFU/100mL' when converted; otherwise NA)
#'   - conversion_note (character explaining action)
standardize_ecoli_units <- function(
  df,
  value_col,
  unit_col,
  allow_mpn_as_cfu = FALSE,
  keep_qpcr = FALSE,
  clean_up = TRUE
) {
  # value_col <- enquo(value_col)
  # unit_col  <- enquo(unit_col)

  # helpers ---------------------------------------------------------------

  norm_unit <- function(x) {
    x %>%
      # normalize whitespace & case
      str_squish() %>%
      # normalize capitalization variants
      str_replace_all("ML", "mL") %>%
      str_replace_all("Ml", "mL") %>%
      str_replace_all("l", "L") %>% # lowercase 'l' to 'L' (common)
      str_replace_all("cfu", "CFU") %>%
      str_replace_all("mpn", "MPN") %>%
      str_replace_all("ug/", "µg/") %>% # just to disambiguate; still dropped
      # tidy hash/number synonyms
      str_replace_all("^#/", "#/") %>%
      # common typos / spacing
      str_replace_all("\\s*/\\s*", "/") %>%
      str_replace_all("\\s+", " ")
  }

  # classify the measurement basis (CFU, MPN, hash-count, qPCR equivalents, etc.)
  classify_basis <- function(u) {
    case_when(
      str_detect(u, "^CFU(\\/|$)") ~ "CFU",
      str_detect(u, "^MPN(\\/|$)") ~ "MPN",
      str_detect(u, "^#(\\/|$)") ~ "HASH", # "#/100mL" etc.
      str_detect(u, "CCE\\/|^CCE") ~ "QPCR",
      str_detect(u, "CE\\/|^CE") ~ "QPCR",
      TRUE ~ "OTHER"
    )
  }

  # classify the denominator (volume)
  classify_volume <- function(u) {
    case_when(
      str_detect(u, "/100mL$") ~ "per_100mL",
      str_detect(u, "/100ml$") ~ "per_100mL", # already normalized above but just in case
      str_detect(u, "/mL$") ~ "per_mL",
      str_detect(u, "/L$") ~ "per_L",
      str_detect(u, "/100L$") ~ "per_100L",
      TRUE ~ "none"
    )
  }

  # obvious “wacky” (non-convertible) units to drop up front
  drop_patterns <- c(
    "^deg C$",
    "^hours?$",
    "^ft$",
    "^cfs$",
    "^NTU$",
    "^umho/cm$",
    "^mg/L$",
    "^mg/l$",
    "^µg/L$",
    "^ug/L$",
    "^µg/l$",
    "^ug/l$",
    "^ppm$",
    "^mL$",
    "^count$",
    "^CFU$",
    "^MPN$",
    "^None$",
    "^%$",
    "^cfu/gdw$"
  )

  is_droppable <- function(u) {
    purrr::map_lgl(u, ~ any(stringr::str_detect(.x, drop_patterns)))
  }

  # volume multipliers to convert X / {denom} --> X per 100 mL
  # per_mL: multiply by 100
  # per_L:  multiply by 0.1  (since 100 mL = 0.1 L)
  # per_100L: multiply by 1/1000 (since 100 L = 100,000 mL; 100 mL is 1/1000 of that)
  vol_multiplier <- function(vol_flag) {
    case_when(
      vol_flag == "per_100mL" ~ 1,
      vol_flag == "per_mL" ~ 100,
      vol_flag == "per_L" ~ 0.1,
      vol_flag == "per_100L" ~ 1 / 1000,
      TRUE ~ NA_real_
    )
  }

  # pipeline --------------------------------------------------------------

  df <- df %>%
    mutate(
      unit_raw = as.character(!!sym(unit_col)),
      unit_std = norm_unit(unit_raw),

      basis = classify_basis(unit_std),
      volume = classify_volume(unit_std),

      droppable = is_droppable(unit_std),

      # decide fate
      fate = case_when(
        droppable ~ "drop (non-convertible or irrelevant unit)",
        basis == "QPCR" & !keep_qpcr ~ "drop (qPCR equivalents not kept)",
        basis == "OTHER" ~ "drop (unsupported basis)",
        volume == "none" ~ "drop (no volume specified)",
        TRUE ~ "convert"
      ),

      multiplier = vol_multiplier(volume),

      # initial note
      conversion_note = case_when(
        fate != "convert" ~ fate,
        TRUE ~
          paste0(
            "convert ",
            basis,
            " ",
            unit_std,
            " -> CFU/100mL using volume factor ",
            multiplier
          )
      ),

      value_cfu_100mL = case_when(
        fate != "convert" ~ NA_real_,
        basis == "CFU" ~ !!sym(value_col) * multiplier,
        basis == "HASH" ~ !!sym(value_col) * multiplier, # assuming '#' means colony counts
        basis == "MPN" & allow_mpn_as_cfu ~ !!sym(value_col) * multiplier,
        basis == "MPN" & !allow_mpn_as_cfu ~ NA_real_, # keep but not converted unless allowed
        TRUE ~ NA_real_
      ),

      unit_cfu_100mL = case_when(
        fate == "convert" &
          (basis %in% c("CFU", "HASH") | (basis == "MPN" & allow_mpn_as_cfu)) ~
          "CFU/100mL",
        TRUE ~ NA_character_
      ),

      # refine notes for MPN handling
      conversion_note = case_when(
        basis == "MPN" & fate == "convert" & allow_mpn_as_cfu ~
          paste0(conversion_note, " [approximate: MPN treated as CFU]"),
        basis == "MPN" & fate == "convert" & !allow_mpn_as_cfu ~
          "kept (MPN with volume) but not converted; set allow_mpn_as_cfu=TRUE to map",
        TRUE ~ conversion_note
      )
    )

  if (clean_up) {
    df <- df %>%
      select(
        -any_of(c(
          'unit_raw',
          'basis',
          'volume',
          'fate',
          'multiplier',
          'conversion_note',
          'unit_cfu_100mL'
        ))
      )
  }

  return(df)
}

has_kw <- function(x, pat) {
  !is.na(x) & grepl(pat, x, ignore.case = TRUE, perl = TRUE)
}

classify_condition <- function(x) {
  is_left <- has_kw(
    x,
    "\\b(not\\s*detected|below|<\\s*(p?ql|dl)|at\\s*(detection|reporting)\\s*limit)\\b|^\\s*below\\b"
  )
  is_right <- has_kw(
    x,
    "\\b(above|>\\s*(p?ql)|greater\\s*than|exceed(ed|s)?)\\b|present\\s*>\\s*(p?ql)"
  )
  is_between <- has_kw(x, "between|detected\\s*not\\s*quantified|DNQ")
  is_notrep <- has_kw(x, "^\\s*not\\s*reported\\s*$")
  out <- rep(NA_character_, length(x))
  out[is_left & !is_right] <- "left"
  out[is_right & !is_left] <- "right"
  out[is_between] <- "between"
  out[is_notrep] <- "not_reported"
  out[is.na(out)] <- 'unknown'
  out
}

# text-based type parsing
is_upper_type <- function(x) {
  has_kw(
    x,
    "\\bupper(\\b|_)|\\bUL\\b|upper\\s*quantitation|upper\\s*reporting"
  )
}
is_lower_type <- function(x) {
  has_kw(
    x,
    paste(
      c(
        "lower(\\b|_)",
        "minimum(\\b|_)",
        "method\\s*detection",
        "practical\\s*quantitation",
        "limit\\s*of\\s*detection",
        "^\\s*detection\\s*limit\\s*$",
        "instrument\\s*detection",
        "sample(-specific)?(\\s*min)?\\s*detect(ion)?",
        "laboratory\\s*reporting",
        "reporting\\s*level",
        "minimum\\s*reporting\\s*level",
        "estimated(\\s*quantitation)?",
        "long\\s*term\\s*method\\s*detection",
        "water\\s*quality\\s*standard"
      ),
      collapse = "|"
    )
  )
}

is_ambig_type <- function(x) {
  has_kw(x, "\\bcensoring\\s*level\\b|^\\s*(detection\\s*limit)\\s*$")
}

apply_detection_limits <- function(
  df,
  value_col = "val_std",
  dl_col_a = "val_dlA_std",
  dl_col_b = "val_dlB_std",
  condition_col = "Result_ResultDetectionCondition",
  type_col_a = "DetectionLimit_TypeA",
  type_col_b = "DetectionLimit_TypeB",
  left_fill = function(dl) 0.5 * dl,
  right_fill = function(dl) dl,
  # magnitude heuristics (you can tune these)
  LEFT_MAX = 10, # <= plausibly a left-censor DL
  RIGHT_MIN = 100 # >= plausibly a right-censor UL
) {

  v <- df[[value_col]]
  cond_raw <- df[[condition_col]]
  typeA <- df[[type_col_a]]
  typeB <- df[[type_col_b]]
  dlA <- suppressWarnings(as.numeric(df[[dl_col_a]]))
  dlB <- suppressWarnings(as.numeric(df[[dl_col_b]]))

  cond <- classify_condition(cond_raw)

  A_is_upper_txt <- is_upper_type(typeA)
  B_is_upper_txt <- is_upper_type(typeB)
  A_is_lower_txt <- is_lower_type(typeA)
  B_is_lower_txt <- is_lower_type(typeB)
  A_is_ambig <- is_ambig_type(typeA)
  B_is_ambig <- is_ambig_type(typeB)

  # value-based hints (never override clear text; only assist when ambiguous)
  A_is_upper_val <- !is.na(dlA) & dlA >= RIGHT_MIN
  B_is_upper_val <- !is.na(dlB) & dlB >= RIGHT_MIN
  A_is_lower_val <- !is.na(dlA) & dlA <= LEFT_MAX
  B_is_lower_val <- !is.na(dlB) & dlB <= LEFT_MAX

  # final per-column signals (text dominates; value only fills gaps)
  A_is_upper <- A_is_upper_txt |
    (!A_is_lower_txt & !A_is_upper_txt & A_is_upper_val)
  B_is_upper <- B_is_upper_txt |
    (!B_is_lower_txt & !B_is_upper_txt & B_is_upper_val)
  A_is_lower <- A_is_lower_txt |
    (!A_is_lower_txt & !A_is_upper_txt & A_is_lower_val)
  B_is_lower <- B_is_lower_txt |
    (!B_is_lower_txt & !B_is_upper_txt & B_is_lower_val)

  # candidate pickers: never pick a DL that contradicts the condition
  pick_lower <- function(i) {
    # prefer explicit lower; allow ambiguous only if value also looks lower-ish
    cand <- NA_real_
    if (!is.na(dlA[i]) && A_is_lower[i]) {
      cand <- dlA[i]
    }
    if (is.na(cand) && !is.na(dlB[i]) && B_is_lower[i]) {
      cand <- dlB[i]
    }
    if (is.na(cand) && !is.na(dlA[i]) && A_is_ambig[i] && A_is_lower_val[i]) {
      cand <- dlA[i]
    }
    if (is.na(cand) && !is.na(dlB[i]) && B_is_ambig[i] && B_is_lower_val[i]) {
      cand <- dlB[i]
    }
    # reject if candidate magnitude actually looks like right-censor
    if (!is.na(cand) && cand >= RIGHT_MIN) {
      cand <- NA_real_
    }
    cand
  }
  pick_upper <- function(i) {
    cand <- NA_real_
    if (!is.na(dlA[i]) && A_is_upper[i]) {
      cand <- dlA[i]
    }
    if (is.na(cand) && !is.na(dlB[i]) && B_is_upper[i]) {
      cand <- dlB[i]
    }
    if (is.na(cand) && !is.na(dlA[i]) && A_is_ambig[i] && A_is_upper_val[i]) {
      cand <- dlA[i]
    }
    if (is.na(cand) && !is.na(dlB[i]) && B_is_ambig[i] && B_is_upper_val[i]) {
      cand <- dlB[i]
    }
    # reject if candidate magnitude actually looks like left-censor
    if (!is.na(cand) && cand <= LEFT_MAX) {
      cand <- NA_real_
    }
    cand
  }

  n <- nrow(df)
  lower <- upper <- rep(NA_real_, n)

  for (i in seq_len(n)) {
    if (cond[i] == "left") {
      lower[i] <- pick_lower(i)
    }
    if (cond[i] == "right") upper[i] <- pick_upper(i)
  }

  # explicit contradictions (block imputation)
  contradictory <- rep(FALSE, n)
  contradictory[
    cond == "left" &
      (
        # only explicit UPPER types present, or chosen lower is NA
        ((A_is_upper_txt | B_is_upper_txt) & is.na(lower)) |
          # or available DL magnitudes are all high-ish
          ((!is.na(dlA) & dlA >= RIGHT_MIN) | (!is.na(dlB) & dlB >= RIGHT_MIN))
      )
  ] <- TRUE

  contradictory[
    cond == "right" &
      (((A_is_lower_txt | B_is_lower_txt) & is.na(upper)) |
        ((!is.na(dlA) & dlA <= LEFT_MAX) | (!is.na(dlB) & dlB <= LEFT_MAX)))
  ] <- TRUE

  filled_val <- v
  action <- rep(NA_character_, n)
  side <- rep(NA_character_, n)
  dl_used <- rep(NA_real_, n)

  can_left <- is.na(v) & cond == "left" & !is.na(lower) & !contradictory
  can_right <- is.na(v) & cond == "right" & !is.na(upper) & !contradictory

  if (any(can_left)) {
    filled_val[can_left] <- left_fill(lower[can_left])
    action[can_left] <- "imputed_from_DL"
    side[can_left] <- "left"
    dl_used[can_left] <- lower[can_left]
  }
  if (any(can_right)) {
    filled_val[can_right] <- right_fill(upper[can_right])
    action[can_right] <- "imputed_from_DL"
    side[can_right] <- "right"
    dl_used[can_right] <- upper[can_right]
  }

  # label the rest
  action[
    is.na(action) & is.na(v) & cond %in% c("between", "not_reported")
  ] <- "insufficient_for_impute"
  action[is.na(action) & is.na(v) & contradictory] <- "contradictory_info"
  action[is.na(action) & is.na(v) & is.na(cond)] <- "no_condition_info"
  action[is.na(action) & !is.na(v)] <- "kept_measured"

  out <- df
  out[['filled']] <- filled_val
  # out[[paste(value_col, 'filled', sep = '_')]] <- filled_val
  out[["censor_side"]] <- side
  out[["censor_action"]] <- action
  out[["dl_used"]] <- dl_used

  return(out)
}

## eionet helpers ####

## --------------HELPER UTILS --------------------------

slugify <- function(x) {
  x %>%
    tolower() %>%
    str_replace_all("[^a-z0-9]+", "_") %>%
    str_replace_all("^_+|_+$", "")
}

safe_request <- function(url) {
  Sys.sleep(REQUEST_DELAY)
  req <- request(url) |>
    req_user_agent("eionet-bwd-crawler (R/httr2)")

  resp <- tryCatch(
    req_perform(req),
    error = function(e) {
      message("Request failed for URL: ", url, " (", conditionMessage(e), ")")
      return(NULL)
    }
  )
  resp
}

safe_request_form <- function(url, method = "get", body = list()) {
  Sys.sleep(REQUEST_DELAY)
  req <- request(url) |>
    req_user_agent("eionet-bwd-crawler (R/httr2)")
  if (tolower(method) == "post") {
    req <- req_body_form(req, body)
  } else {
    req <- req_url_query(req, !!!body)
  }
  resp <- tryCatch(
    req_perform(req),
    error = function(e) {
      message("Form request failed for URL: ", url, " (", conditionMessage(e), ")")
      return(NULL)
    }
  )
  resp
}

## ------------- STEP 1: FORM DISCOVERY ------------------

get_bathing_obligations <- function() {
  message("Fetching Search by obligation page...")
  resp <- safe_request(SEARCH_URL)
  if (is.null(resp)) stop("Could not fetch search page")

  doc  <- resp %>% resp_body_html()

  # All options
  opts   <- html_elements(doc, "option")
  labels <- html_text2(opts)
  values <- html_attr(opts, "value")

  df <- tibble(
    label = labels,
    value = values
  ) %>%
    filter(str_detect(label, fixed("[Bathing Water]", ignore_case = TRUE)))

  if (nrow(df) == 0) {
    stop("No Bathing Water options found")
  }

  # Optional: restrict to specific obligations using your BATHING_PATTERNS
  if (exists("BATHING_PATTERNS")) {
    pattern_regex <- paste0(BATHING_PATTERNS, collapse = "|")
    df <- df %>% filter(str_detect(label, pattern_regex))
    if (nrow(df) == 0) {
      stop("No Bathing Water obligations matched BATHING_PATTERNS")
    }
  }

  # Take the first Bathing Water option and walk up: option -> optgroup -> select -> form
  bwd_label <- df$label[1]
  opt_node  <- opts[labels == bwd_label][[1]]

  # Parent is <optgroup>, its parent is <select>
  parent1      <- xml_parent(opt_node)
  select_node  <- if (xml_name(parent1) == "select") {
    parent1
  } else {
    xml_parent(parent1)
  }

  if (is.na(select_node) || xml_name(select_node) != "select") {
    stop("Could not find <select> ancestor for Bathing Water option")
  }

  field_name <- xml_attr(select_node, "name")
  if (is.na(field_name) || field_name == "") {
    stop("Bathing Water <select> has no name attribute")
  }

  form_node <- xml_find_first(select_node, "ancestor::form[1]")
  if (is.na(form_node)) {
    stop("Could not find parent <form> for Bathing Water <select>")
  }

  action <- xml_attr(form_node, "action")
  method <- xml_attr(form_node, "method")
  if (is.na(method) || method == "") method <- "get"
  action_url <- xml2::url_absolute(action, SEARCH_URL)

  message("Discovered Bathing Water obligations:")
  print(df)

  list(
    obligations = df,
    field_name  = field_name,
    action_url  = action_url,
    method      = tolower(method)
  )
}


## ------------- STEP 2: ENVELOPE DISCOVERY ------------------

parse_deliveries_page <- function(doc, obligation_label, obligation_value) {
  # Assumes it's the ROD /deliveries page
  tbls <- rvest::html_elements(doc, "table")
  if (length(tbls) == 0L) return(tibble::tibble())

  # Usually there's one main deliveries table – take the first with “Delivery Title”
  deliveries_tbl <- NULL
  for (tbl in tbls) {
    hdr <- rvest::html_table(tbl, header = FALSE, fill = TRUE)[1, ]
    if (any(stringr::str_detect(as.character(unlist(hdr)), "Delivery Title"))) {
      deliveries_tbl <- tbl
      break
    }
  }
  if (is.null(deliveries_tbl)) return(tibble::tibble())

  df <- rvest::html_table(deliveries_tbl, header = TRUE, fill = TRUE)

  # First link in each row is the CDR envelope
  rows <- rvest::html_elements(deliveries_tbl, "tr")[-1]
  envelope_urls <- vapply(
    rows,
    function(tr) {
      l <- rvest::html_elements(tr, "a[href*='cdr.eionet.europa.eu']")
      if (length(l) == 0L) NA_character_ else rvest::html_attr(l[[1]], "href")
    },
    character(1)
  )

  df$envelope_url      <- envelope_urls
  df$obligation_label  <- obligation_label
  df$obligation_value  <- obligation_value

  df
}

parse_envelope_results_page <- function(html_doc, source_obligation_label) {
  # Assume the main results table is the first <table>.
  tbl_node <- html_element(html_doc, "table")
  if (is.na(tbl_node)) {
    message("No <table> found on results page for obligation: ",
            source_obligation_label)
    return(tibble())
  }

  df <- html_table(tbl_node, header = TRUE, fill = TRUE)

  # Add envelope URLs: for each data row, take the first <a> in that row.
  rows <- html_elements(tbl_node, "tr")
  if (length(rows) <= 1) {
    return(tibble())
  }

  data_rows <- rows[-1]  # drop header row

  links <- map_chr(
    data_rows,
    function(tr_node) {
      a <- html_element(tr_node, "a")
      if (is.na(a)) return(NA_character_)
      href <- html_attr(a, "href")
      if (is.na(href)) return(NA_character_)
      url_absolute(href, BASE_URL)
    }
  )

  df$envelope_url <- links
  df$obligation_label <- source_obligation_label

  df
}

find_next_page_url <- function(html_doc) {
  # Very simple pagination: look for an <a> with text containing "Next"
  next_node <- html_elements(html_doc, "a") %>%
    keep(~ str_detect(html_text2(.x), regex("next", ignore_case = TRUE))) %>%
    pluck(1, .default = NA)

  if (is.na(next_node)) return(NULL)

  href <- html_attr(next_node, "href")
  if (is.na(href) || href == "") return(NULL)

  url_absolute(href, BASE_URL)
}

get_envelopes_for_obligation <- function(obligation_row, form_info) {
  label <- obligation_row$label
  value <- obligation_row$value

  message("Retrieving envelopes for obligation: ", label)

  page_num <- 1
  all_rows <- list()
  next_url <- form_info$action_url

  # First request is via form submission with selected dataflow
  base_body <- list()
  base_body[[form_info$field_name]] <- value

  resp <- safe_request_form(next_url, method = form_info$method, body = base_body)
  if (is.null(resp)){
    warning('nothing here (?):', next_url)
    return(tibble())
  }

  doc <- resp %>% resp_body_html()
  all_rows[[page_num]] <- parse_envelope_results_page(doc, label)

  # Try to follow "Next" links, if any
  repeat {
    page_num <- page_num + 1
    next_page_url <- find_next_page_url(doc)
    if (is.null(next_page_url)) break

    message("  Following next page: ", next_page_url)
    resp <- safe_request(next_page_url)
    if (is.null(resp)) break
    doc <- resp %>% resp_body_html()
    all_rows[[page_num]] <- parse_envelope_results_page(doc, label)
  }

  bind_rows(all_rows)
}

## ------------- STEP 3: FILE DISCOVERY IN ENVELOPES ----------

parse_envelope_files <- function(envelope_row) {
  env_url <- envelope_row$envelope_url
  if (is.na(env_url) || env_url == "") return(tibble())

  message("  Parsing envelope: ", env_url)

  resp <- safe_request(env_url)
  if (is.null(resp)) return(tibble())

  doc <- resp %>% resp_body_html()

  # Find all links that end in "/manage_document"
  links <- html_elements(doc, "a")
  hrefs <- html_attr(links, "href")
  texts <- html_text2(links)

  mask_manage <- !is.na(hrefs) & str_detect(hrefs, "/manage_document$")
  manage_links <- links[mask_manage]
  manage_hrefs <- hrefs[mask_manage]
  manage_texts <- texts[mask_manage]

  # Keep only those that look like actual files of interest:
  # - File name text ends with .xls/.xlsx/.xml (case-insensitive)
  mask_files <- str_detect(
    manage_texts,
    regex("\\.(xls|xlsx|xml|gml|PAR|GEN|GEO)$", ignore_case = TRUE)
  )

  manage_links <- manage_links[mask_files]
  manage_hrefs <- manage_hrefs[mask_files]
  manage_texts <- manage_texts[mask_files]

  if (length(manage_hrefs) == 0) {
    message("    No matching files found in envelope.")
    return(tibble())
  }

  tibble(
    envelope_url   = env_url,
    obligation_label = envelope_row$obligation_label %||% NA_character_,
    file_name      = manage_texts,
    manage_url     = url_absolute(manage_hrefs, env_url),
    # Direct URL: drop trailing "/manage_document" if present.
    file_url       = url_absolute(str_replace(manage_hrefs, "/manage_document$", ""),
                                  paste0(env_url, '/'))
    # file_url       = ifelse(
    #   str_detect(manage_hrefs, "/manage_document$"),
    #   url_absolute(str_replace(manage_hrefs, "/manage_document$", ""), env_url),
    #   url_absolute(manage_hrefs, env_url)
  )
}

## ------------- STEP 4: FILE DOWNLOAD ------------------------

download_file_row <- function(row, base_dir) {
  url  <- row$file_url
  name <- row$file_name
  country <- row$Coverage %||% row$Country %||% "unknown_country"
  period  <- row$`Period covered` %||% row$Period    %||% row$`Reporting year` %||% row$Year %||% ""

  # Derive year from Period (first 4-digit number)
  year <- str_extract(period, "^\\d{4}")
  if (is.na(year)) year <- "unknown_year"

  obligation_slug <- slugify(row$obligation_label %||% "unknown_obligation")
  country_slug    <- slugify(country)
  year_slug       <- slugify(year)

  out_dir <- file.path(base_dir, country_slug, obligation_slug, year_slug)
  dir_create(out_dir, recurse = TRUE)

  out_path <- file.path(out_dir, name)

  # Skip if file already exists
  if (file_exists(out_path)) {
    message("    File already exists, skipping: ", out_path)
    return(out_path)
  }

  if (is.na(url)) {
    message("    Missing URL for: ", out_path)
    return(NA_character_)
  }

  message("    Downloading: ", url, " -> ", out_path)

  resp <- safe_request(url)
  if (is.null(resp)) {
    message("    Failed to download: ", url)
    return(NA_character_)
  }

  if (resp_status(resp) >= 400) {
    message("    HTTP error ", resp_status(resp), " for: ", url)
    return(NA_character_)
  }

  if(! length(resp$body)){
    message("    Empty response for: ", url)
    return(NA_character_)
  }

  writeBin(resp_body_raw(resp), out_path)
  out_path
}

download_all_files <- function(files_df, envelopes_df, base_dir = DOWNLOAD_DIR) {
  # Join files with envelope metadata so we have Country/Period/etc
  joined <- files_df %>%
    left_join(envelopes_df,
              by = c("envelope_url", "obligation_label"),
              suffix = c("_file", "_env"))

  joined$local_path <- NA_character_

  for (i in seq_len(nrow(joined))) {
    print(i)
    row <- joined[i, ]
    path <- download_file_row(row, base_dir)
    joined$local_path[i] <- path
  }

  joined
}

## ------------- STEP 5: EXTRACT -------------------------------

# Extract EPSG code from an srsName string.
# Handles patterns like:
#   "urn:ogc:def:crs:EPSG::2154"
#   "http://www.opengis.net/def/crs/EPSG/0/4258"
#   "EPSG:4326"
# Common CRS string aliases / typos -> EPSG code
CRS_ALIASES <- c(
  "wgs84"    = 4326L, "wgs 84"   = 4326L, "wgs-84"   = 4326L,
  "etrs89"   = 4258L, "etrs-89"  = 4258L, "etrs 89"  = 4258L,
  "etsr89"   = 4258L,   # common typo (transposed S/R)
  "etrs90"   = 4258L,   # typo
  "etrs100"  = 4258L,   # typo
  "etrs-laea" = 3035L,
  "laea"     = 3035L
)

extract_epsg <- function(srs) {
  if (is.na(srs) || srs == "") return(NA_integer_)
  # urn:ogc:def:crs:EPSG::NNNNN  or  urn:ogc:def:crs:EPSG:X:NNNNN
  m <- str_match(srs, "EPSG[:/]+(?:\\d+[:/]+)?(\\d{4,6})")
  code <- m[, 2]
  if (!is.na(code)) return(as.integer(code))
  # Try alias lookup (case-insensitive)
  key <- tolower(trimws(srs))
  if (key %in% names(CRS_ALIASES)) return(CRS_ALIASES[[key]])
  NA_integer_
}

parse_gml <- function(f){

  gml <- read_xml(f)

  # Find all ProtectedAreaPoint features
  features <- xml_find_all(gml, "//*[local-name()='ProtectedAreaPoint']")

  # --- Detect CRS from the first srsName attribute in the file ---
  srs_node <- xml_find_first(gml, "//*[@srsName]")
  file_srs <- if (!inherits(srs_node, "xml_missing")) xml_attr(srs_node, "srsName") else NA_character_
  file_epsg <- extract_epsg(file_srs)

  # Determine whether we need to reproject.
  # EPSG 4326 (WGS84) and 4258 (ETRS89) are geographic and essentially
  # identical for our purposes — no transform needed.
  needs_transform <- !is.na(file_epsg) && !(file_epsg %in% c(4326L, 4258L))

  out <- map_df(features, function(feat) {
    local_id   <- xml_text(xml_find_first(feat, ".//*[local-name()='inspireIdLocalId']"))
    thematic   <- xml_text(xml_find_first(feat, ".//*[local-name()='thematicIdIdentifier']"))
    name_text  <- xml_text(xml_find_first(feat, ".//*[local-name()='nameText']"))
    zone_type  <- xml_text(xml_find_first(feat, ".//*[local-name()='zoneType']"))
    spec_type  <- xml_text(xml_find_first(feat, ".//*[local-name()='specialisedZoneType']"))
    bwcat      <- get_text_local(feat, BWCAT_KEYS)

    # Geometry: try several GML encoding patterns
    pos_node <- xml_find_first(feat, ".//*[local-name()='MultiPoint']//*[local-name()='pos']")
    if (inherits(pos_node, "xml_missing")) {
      # Try <gml:posList> (some files use this instead)
      pos_node <- xml_find_first(feat, ".//*[local-name()='MultiPoint']//*[local-name()='posList']")
    }
    if (inherits(pos_node, "xml_missing")) {
      # Try <gml:coordinates> (older GML 2 style)
      pos_node <- xml_find_first(feat, ".//*[local-name()='MultiPoint']//*[local-name()='coordinates']")
    }
    if (inherits(pos_node, "xml_missing")) {
      # Try bare <gml:pos> or <gml:Point> anywhere under the feature
      pos_node <- xml_find_first(feat, ".//*[local-name()='Point']//*[local-name()='pos']")
    }

    pos <- xml_text(pos_node)
    # Handle comma-separated coords (GML 2 <coordinates> uses comma)
    pos <- str_replace_all(pos, ",", " ")
    coords <- as.numeric(str_split(str_squish(pos), "\\s+", simplify = TRUE))

    # Per-feature srsName can override the file-level one
    geom_srs_node <- xml_find_first(feat, ".//*[local-name()='MultiPoint']//*[@srsName]")
    if (!inherits(geom_srs_node, "xml_missing")) {
      feat_srs <- xml_attr(geom_srs_node, "srsName")
      feat_epsg <- extract_epsg(feat_srs)
    } else {
      feat_epsg <- file_epsg
    }

    # GML geographic CRS axis order is lat, lon (northing, easting).
    # Projected CRS (e.g. Lambert-93 EPSG:2154) axis order is easting, northing.
    if (!is.na(feat_epsg) && !(feat_epsg %in% c(4326L, 4258L))) {
      # Projected: coords are (easting, northing) = (x, y)
      raw_x <- coords[1]
      raw_y <- coords[2]
    } else {
      # Geographic GML: coords are (lat, lon)
      raw_x <- coords[2]  # lon
      raw_y <- coords[1]  # lat
    }

    tibble(
      inspire_local_id = local_id,
      thematic_id      = thematic,
      name             = name_text,
      zone_type        = zone_type,
      specialized_type = spec_type,
      BWCat            = bwcat,
      raw_x            = raw_x,
      raw_y            = raw_y,
      epsg             = feat_epsg %||% NA_integer_
    )
  })

  # --- Batch reproject any rows that need it ---
  if (nrow(out) > 0) {
    out_geo <- out %>% filter(is.na(epsg) | epsg %in% c(4326L, 4258L))
    out_proj <- out %>% filter(!is.na(epsg) & !(epsg %in% c(4326L, 4258L)))

    if (nrow(out_geo) > 0) {
      out_geo <- out_geo %>%
        mutate(lat = raw_y, lon = raw_x)
    }

    if (nrow(out_proj) > 0) {
      # Group by EPSG so we can batch-transform each CRS
      out_proj <- out_proj %>%
        group_by(epsg) %>%
        group_modify(function(grp, key) {
          pts <- sf::st_as_sf(grp,
                              coords = c("raw_x", "raw_y"),
                              crs = key$epsg,
                              remove = FALSE)
          pts_wgs <- sf::st_transform(pts, 4326)
          crds <- sf::st_coordinates(pts_wgs)
          grp$lon <- crds[, 1]
          grp$lat <- crds[, 2]
          grp
        }) %>%
        ungroup()
    }

    out <- bind_rows(out_geo, out_proj) %>%
      select(-raw_x, -raw_y, -epsg)
  } else {
    out$lat <- numeric(0)
    out$lon <- numeric(0)
    out <- out %>% select(-raw_x, -raw_y, -epsg)
  }

  out
}

# Get text of first node whose local-name() is `lname` under `ctx`
# get_text_local <- function(ctx, lname) {
#   node <- xml_find_first(ctx, sprintf(".//*[local-name()='%s']", lname))
#   if (inherits(node, "xml_missing")) return(NA_character_)
#   xml_text(node)
# }
get_text_local <- function(ctx, names) {
  # names can be a scalar or vector of possible synonymous keys
  xpath <- xpath_for_local_names(names)
  node  <- xml2::xml_find_first(ctx, xpath)
  if (inherits(node, "xml_missing")) return(NA_character_)
  xml2::xml_text(node)
}


# Get numeric text, with some defensive NA handling
# get_num_local <- function(ctx, lname, na = c("", "NA", "NaN", "-9999", "-9999.0")) {
#   txt <- get_text_local(ctx, lname)
#   if (all(is.na(txt))) return(NA_real_)
#   parse_double(txt, na = na)
# }
get_num_local <- function(ctx, names,
                          na = c("", "NA", "NaN", "-9999", "-9999.0")) {
  txt <- get_text_local(ctx, names)
  if (all(is.na(txt))) return(NA_real_)
  readr::parse_double(txt, na = na)
}

xpath_for_local_names <- function(names) {
  # case-insensitive via translate(..., 'A..Z','a..z')
  lowered <- tolower(names)
  clauses <- sprintf(
    "translate(local-name(), 'ABCDEFGHIJKLMNOPQRSTUVWXYZ', 'abcdefghijklmnopqrstuvwxyz') = '%s'",
    lowered
  )
  paste0(".//*[", paste(clauses, collapse = " or "), "]")
}

# does the document contain *any* of these element names (case-insensitive)?
has_any_local <- function(doc_or_node, names) {
  xpath <- xpath_for_local_names(names)
  !inherits(xml2::xml_find_first(doc_or_node, xpath), "xml_missing")
}

# ------------------------------
# for identifying files:
# ------------------------------

MONITORING_CONC_KEYS <- c(
  "ConcIE",
  "ConcEC",
  "intestinalEnterococciValue",
  "escherichiaColiValue"
)

COORD_KEYS <- c(
  "Longitude_BW",
  "Latitude_BW",
  "Longitude",
  "Latitude"
)

# ------------------------------
# Monitoring synonyms
# ------------------------------

IE_KEYS <- c(
  "ConcIE", "concIE",
  "intestinalEnterococciValue", "intestinalEnterococci",
  "enterococciValue", "enterococci",
  "IEValue", "EnterococciValue",
  "IE", "InEntValue"
)

EC_KEYS <- c(
  "ConcEC", "concEC",
  "escherichiaColiValue", "escherichiaColi",
  "eColiValue", "EColiValue",
  "ECValue", "EcoliValue",
  "EC"
)

EC_STATUS_KEYS <- c(
  "escherichiaColiStatus", "ECStatus", "EColiStatus",
  "EcoliStatus", "StatusEC",
  "MicrobiologicalStatus",
  "ParameterStatus"   # shared status field
)

IE_STATUS_KEYS <- c(
  "IEStatus", "enterococciStatus", "intestinalEnterococciStatus",
  "StatusIE", "ParameterStatus"
)

DATE_KEYS <- c(
  "SampleDate", "sampleDate",
  "MonitoringDate", "SamplingDate",
  "DateOfSample", "SampleDateTime",
  "date", "Date", "datetime"
)

# ------------------------------
# ID fields
# ------------------------------

# BWID_KEYS <- c(
#   "BWID", "bwid",
#   "BathingWaterIdentifier", "bathingWaterIdentifier",
#   "BathingWaterId", "BWKey", "bwKey",
#   "SiteID", "SiteCode"
# )
BWID_KEYS <- c(
  "BWID", "bwid",
  "BathingWaterIdentifier", "bathingWaterIdentifier",
  "BathingWaterId", "BathingWaterID",
  "SiteID", "SiteCode"   # sometimes ambiguous, but belongs here
)
BWKEY_KEYS <- c(
  "BWKey", "bwKey",
  "BWDKey",           # some old templates
  "BathingWaterKey"   # rare but exists
)


GROUP_KEYS <- c(
  "GroupID", "groupId",
  "GroupIdentifier", "GroupCode"
)

REMARKS_KEYS <- c("Rem", "Remarks", "Comment", "Comments")

# ------------------------------
# Location fields
# ------------------------------

LONGITUDE_KEYS <- c(
  "Longitude_BW", "Longitude",
  "lon", "Lon", "Long",
  "xCoord", "X",
  "Easting", "East"
)

LATITUDE_KEYS <- c(
  "Latitude_BW", "Latitude",
  "lat", "Lat",
  "yCoord", "Y",
  "Northing", "North"
)

COORDSYS_KEYS <- c(
  "Coordsys_BW", "CoordinateSystem",
  "CoordSystem", "CRS", "EPSG", "SRS", "SpatialRef"
)

# ------------------------------
# Names
# ------------------------------

BWNAME_KEYS <- c(
  "BWName", "BathingWaterName",
  "bathingWaterName", "Name"
)

SHORTNAME_KEYS <- c(
  "ShortBWName", "ShortName", "BWShortName"
)

# ------------------------------
# Hydrologic context
# ------------------------------

RBDID_KEYS <- c("RBDID", "RbdId", "RiverBasinDistrictID")
RBDNAME_KEYS <- c("RBDName", "RbdName", "RiverBasinDistrictName")

RBDSUID_KEYS <- c("RBDSUID")
RBDSUNAME_KEYS <- c("RBDSUName")

WBID_KEYS <- c("WBID", "WaterBodyID")
WBNAME_KEYS <- c("WBName", "WaterBodyName")

NWUNITID_KEYS <- c("NWUnitID", "NationalWaterUnitID")
NWUNITNAME_KEYS <- c("NWUnitName")

# ------------------------------
# Bathing-water attributes
# ------------------------------

BWTYPE_KEYS <- c("BWType", "BWaterType")
BWYEAR_KEYS <- c("Year_BW", "BathingWaterYear", "SeasonYear")
BWCAT_KEYS <- c(
  "BWaterCat", "BWCat", "bwcat",
  "BathingWaterCategory", "bathingWaterCategory",
  "BWCategory", "Category"
)
CLOSED_KEYS <- c("Closed", "Closure", "BWClosed", "IsClosed")
CHANGE_KEYS <- c("Change", "Changes")
SPECGEOCON_KEYS <- c("SpecGeoCon", "SpecialGeographicalConditions")


# Detect whether a doc "looks like" a monitoring or identified-BW XML
detect_bwq_xml_type <- function(doc) {

  # has_conc <- length(xml_find_first(doc, ".//*[local-name()='ConcIE' or local-name()='ConcEC']")) > 0
  # has_coords <- length(xml_find_first(doc, ".//*[local-name()='Longitude_BW' or local-name()='Latitude_BW']")) > 0
  has_conc   <- has_any_local(doc, MONITORING_CONC_KEYS)
  has_coords <- has_any_local(doc, COORD_KEYS)

  nodes <- xml2::xml_find_all(doc, ".//*")
  keys  <- unique(xml2::xml_name(nodes))

  if(has_conc){
    if (exists("mon_keys_seen", envir = .GlobalEnv))
      mon_keys_seen <<- union(mon_keys_seen, keys)
  } else if(has_coords){
    if (exists("id_keys_seen", envir = .GlobalEnv))
      id_keys_seen <<- union(id_keys_seen, keys)
  } else {
    if (exists("unk_keys_seen", envir = .GlobalEnv))
      unk_keys_seen <<- union(unk_keys_seen, keys)
  }

  case_when(
    has_conc   ~ "monitoring",
    has_coords ~ "identified",
    TRUE       ~ "unknown"
  )
}

# ---- monitoring results parser ---------------------------------------

parse_bwq_monitoring_xml <- function(file) {
  doc <- read_xml(file)

  # conc_nodes <- xml_find_all(doc, ".//*[local-name()='ConcIE' or local-name()='ConcEC']")
  conc_nodes <- xml_find_all(doc, xpath_for_local_names(MONITORING_CONC_KEYS))

  if (length(conc_nodes) == 0) {
    return(tibble(
      file = character(0),
      doc_type = character(0),
      BWID = character(0),
      BWKEY = character(0),
      GroupID = character(0),
      SampleDate = character(0),
      ConcIE = character(0),
      ConcEC = character(0),
      IEStatus = character(0),
      ECStatus = character(0),
      Remarks = character(0)
    ))
  }

  # Heuristic: each ConcIE/ConcEC lives in a "row" whose parent groups the columns
  row_nodes <- unique(xml_parent(conc_nodes))

  df <- map_dfr(row_nodes, function(row) {
    # bwid  <- get_text_local(row, "BWID")
    # gid   <- get_text_local(row, "GroupID")
    # date  <- get_text_local(row, "SampleDate")
    # conc_ie <- get_text_local(row, c("ConcIE", "intestinalEnterococciValue"))
    # conc_ec <- get_text_local(row, c("ConcEC", "escherichiaColiValue"))
    bwid   <- get_text_local(row, BWID_KEYS)
    bwkey   <- get_text_local(row, BWKEY_KEYS)
    gid    <- get_text_local(row, GROUP_KEYS)
    date   <- get_text_local(row, DATE_KEYS)
    conc_ie <- get_text_local(row, IE_KEYS)
    conc_ec <- get_text_local(row, EC_KEYS)
    ec_status <- get_text_local(row, EC_STATUS_KEYS)
    ie_status <- get_text_local(row, IE_STATUS_KEYS)

    # Remarks sometimes called Rem, sometimes Remarks, possibly empty
    rem1 <- get_text_local(row, "Rem")
    rem2 <- get_text_local(row, "Remarks")
    com1 <- get_text_local(row, "Comment")
    com2 <- get_text_local(row, "Comments")
    rem <- dplyr::coalesce(na_if(rem1, ""), na_if(rem2, ""), na_if(com1, ""), na_if(com2, ""))

    tibble(
      BWID = bwid,
      BWKEY = bwkey,
      GroupID = gid,
      SampleDate_raw = date,
      ConcIE = conc_ie,
      ConcEC = conc_ec,
      IEStatus = ie_status,
      ECStatus = ec_status,
      Remarks = rem
    )
  })

  df <- df %>%
    mutate(
      # SampleDate = suppressWarnings(ymd(SampleDate_raw)),
      file = file,
      doc_type = "monitoring",
      .before = 1
    ) %>%
    select(file, doc_type, BWID, BWKEY, GroupID, SampleDate = SampleDate_raw,
           ConcIE, ConcEC, IEStatus, ECStatus, Remarks)

  df
}

# ---- identified bathing waters parser (locations) --------------------

parse_bwq_identified_xml <- function(file) {
  doc <- read_xml(file)

  # coord_nodes <- xml_find_all(doc, ".//*[local-name()='Longitude_BW' or local-name()='Latitude_BW']")
  coord_nodes <- xml_find_all(doc, xpath_for_local_names(COORD_KEYS))

  if (length(coord_nodes) == 0) {
    return(tibble(
      file = character(0),
      doc_type = character(0),
      BWID = character(0),
      BWName = character(0),
      ShortName = character(0),
      ShortBWName = character(0),
      GroupID = character(0),
      Longitude_BW = character(0),
      Latitude_BW = character(0),
      Coordsys_BW = character(0),
      RBDID = character(0),
      RBDSUID = character(0),
      WBID = character(0),
      NWUnitID = character(0),
      BWKEY = character(0),
      Year_BW = character(0),
      BWCat = character(0)
    ))
  }

  row_nodes <- unique(xml_parent(coord_nodes))

  df <- map_dfr(row_nodes, function(row) {
    # bwid   <- get_text_local(row, c("BWID", 'bathingWaterIdentifier'))
    bwid   <- get_text_local(row, BWID_KEYS)
    # bwname <- get_text_local(row, "BWName")
    bwname <- get_text_local(row, BWNAME_KEYS)
    # short <- get_text_local(row, "ShortName")
    # bwshort <- get_text_local(row, "ShortBWName")
    bwshort <- get_text_local(row, SHORTNAME_KEYS)
    # gid    <- get_text_local(row, "GroupID")
    gid    <- get_text_local(row, GROUP_KEYS)
    # lon    <- get_text_local(row, c("Longitude_BW", 'Longitude'))
    # lat    <- get_text_local(row, c("Latitude_BW", 'Latitude'))
    lon     <- get_text_local(row, LONGITUDE_KEYS)
    lat     <- get_text_local(row, LATITUDE_KEYS)
    # coordsys <- get_text_local(row, "Coordsys_BW")
    coordsys <- get_text_local(row, COORDSYS_KEYS)
    # rbdid <- get_text_local(row, "RBDID")
    rbdid <- get_text_local(row, RBDID_KEYS)
    # rbdsuid <- get_text_local(row, "RBDSUID")
    rbdsuid <- get_text_local(row, RBDSUID_KEYS)
    # wbid <- get_text_local(row, "WBID")
    wbid <- get_text_local(row, WBID_KEYS)
    # unitid <- get_text_local(row, "NWUnitID")
    unitid <- get_text_local(row, NWUNITID_KEYS)
    # bwkey <- get_text_local(row, "BWKey")
    bwkey <- get_text_local(row, BWKEY_KEYS)
    # yearbw <- get_text_local(row, "Year_BW")
    yearbw <- get_text_local(row, BWYEAR_KEYS)
    bwcat  <- get_text_local(row, BWCAT_KEYS)

    tibble(
      BWID = bwid,
      BWName = bwname,
      ShortBWName = bwshort,
      GroupID = gid,
      Longitude_BW = lon,
      Latitude_BW = lat,
      Coordsys_BW = coordsys,
      RBDID = rbdid,
      RBDSUID = rbdsuid,
      WBID = wbid,
      NWUnitID = unitid,
      BWKEY = bwkey,
      Year_BW = yearbw,
      BWCat = bwcat
    )
  })

  df <- df %>%
    mutate(
      file = file,
      doc_type = "identified",
      .before = 1
    )

  df
}

# ---- top-level dispatcher for a single XML file ----------------------

parse_bwq_xml <- function(file) {
  out <- tryCatch({
    doc <- read_xml(file)

    # Collect element names for diagnostics
    nodes <- xml2::xml_find_all(doc, ".//*")
    keys  <- unique(xml2::xml_name(nodes))

    has_conc   <- has_any_local(doc, MONITORING_CONC_KEYS)
    has_coords <- has_any_local(doc, COORD_KEYS)

    doc_type <- case_when(
      has_conc   ~ "monitoring",
      has_coords ~ "identified",
      TRUE       ~ "unknown"
    )

    # Store keys by type as attribute (works across parallel workers)
    key_type <- if (has_conc) "mon" else if (has_coords) "id" else "unk"

    # Also do the global assignment if running in main session
    if (has_conc && exists("mon_keys_seen", envir = .GlobalEnv)) {
      mon_keys_seen <<- union(mon_keys_seen, keys)
    } else if (has_coords && exists("id_keys_seen", envir = .GlobalEnv)) {
      id_keys_seen <<- union(id_keys_seen, keys)
    } else if (!has_conc && !has_coords && exists("unk_keys_seen", envir = .GlobalEnv)) {
      unk_keys_seen <<- union(unk_keys_seen, keys)
    }

    result <- if (doc_type == "monitoring") {
      parse_bwq_monitoring_xml(file)
    } else if (doc_type == "identified") {
      parse_bwq_identified_xml(file)
    } else {
      tibble(
        file = file,
        doc_type = "unknown"
      )
    }

    attr(result, "xml_keys") <- list(type = key_type, keys = keys)
    result
  },
  error = function(e) {
    tibble(
      file = file,
      doc_type = "error",
      error_msg = conditionMessage(e)
    )
  })

  out
}

library(stringr)
library(purrr)

# --- European country bounding boxes for sanity checks ---
# Approximate lon ranges (min, max) for 2-letter ISO country codes.
# Used to detect mirror-flipped longitudes (positive when should be negative).
# Only countries with territory west of the prime meridian need explicit entries;
# all others default to (lon >= 0).
EUROPE_COUNTRY_LON <- tribble(
  ~cc, ~lon_min, ~lon_max,
  "ES", -18.2,   4.4,   # Spain (incl. Canaries)
  "PT", -31.3,  -6.2,   # Portugal (incl. Azores)
  "GB",  -8.7,   1.8,   # United Kingdom
  "IE", -10.5,  -5.3,   # Ireland
  "FR",  -5.2,   9.6,   # France (mainland; overseas handled separately)
  "IS", -24.5, -13.5,   # Iceland
  "NL",   3.3,   7.2,   # Netherlands
  "BE",   2.5,   6.4,   # Belgium
  "NO",   4.5,  31.2,   # Norway
  "DK",   8.1,  15.2,   # Denmark
  "SE",  11.1,  24.2,   # Sweden
  "DE",   5.9,  15.0,   # Germany
  "LU",   5.7,   6.5,   # Luxembourg
  "IT",   6.6,  18.5,   # Italy
  "GR",  19.4,  29.7,   # Greece
  "HR",  13.5,  19.5,   # Croatia
  "ME",  18.4,  20.4,   # Montenegro
  "AL",  19.3,  21.1,   # Albania
  "SI",  13.4,  16.6,   # Slovenia
  "FI",  20.6,  31.6,   # Finland
  "EE",  21.8,  28.2,   # Estonia
  "LV",  20.9,  28.2,   # Latvia
  "LT",  20.9,  26.8,   # Lithuania
  "PL",  14.1,  24.2,   # Poland
  "CZ",  12.1,  18.9,   # Czech Republic
  "SK",  16.8,  22.6,   # Slovakia
  "HU",  16.1,  22.9,   # Hungary
  "RO",  20.3,  29.7,   # Romania
  "BG",  22.4,  28.6,   # Bulgaria
  "AT",   9.5,  17.2,   # Austria
  "CH",   5.9,  10.5,   # Switzerland
  "CY",  32.3,  34.6,   # Cyprus
  "MT",  14.2,  14.6,   # Malta
  "TR",  26.0,  44.8,   # Turkey (European + Asian)
)

#' Fix longitude sign for European bathing-water sites.
#'
#' Many Eionet XML files omit the "W" direction indicator, so western-European
#' longitudes are parsed as positive.  This function uses the 2-letter country
#' code (extracted from the BWID) plus optional raw coordinate strings to detect
#' and negate longitudes that are on the wrong side of the prime meridian.
#'
#' Strategy (applied in order):
#'
#' 1. **Raw-string direction**: if `lon_raw_str` is supplied and contains a
#'    leading "W" but `lon` is positive, flip unconditionally.
#'
#' 2. **Entirely-western countries** (e.g. IE, PT, IS where lon_max < 0):
#'    if `lon` is positive and `-lon` falls within the country bbox, flip.
#'
#' 3. **Straddling countries** (e.g. GB, FR, ES where lon_min < 0 < lon_max):
#'    if `lon` is positive and either (a) `lon > lon_max` (clearly out of range)
#'    or (b) the country's western extent is much larger than its eastern extent
#'    (i.e. `|lon_min| > lon_max`), and `-lon` falls within range, flip.
#'    This catches the UK (lon_max=1.8) where a value of 1.2° is ambiguous but
#'    statistically almost certainly should be negative.
#'
#' @param lon numeric vector of longitudes (decimal degrees, already parsed)
#' @param bwid character vector of BWIDs (first 2 chars = country code)
#' @param lon_raw_str optional character vector of raw longitude strings from XML
#'   (used to detect "W" prefix that coord_to_dd already applied — if the sign
#'   was already applied, lon will be negative and this is a no-op)
#' @return numeric vector with corrected longitudes
fix_longitude_sign <- function(lon, bwid, lon_raw_str = NULL) {
  cc <- toupper(substr(bwid, 1, 2))
  lookup <- EUROPE_COUNTRY_LON

  # Pre-detect "W" prefix in raw strings (case-insensitive)
  has_west <- if (!is.null(lon_raw_str)) {
    grepl("^\\s*W\\b", lon_raw_str, ignore.case = TRUE)
  } else {
    rep(FALSE, length(lon))
  }

  for (i in seq_along(lon)) {
    if (is.na(lon[i]) || is.na(cc[i])) next

    # Strategy 1: raw string says "W" but parsed value is positive
    if (has_west[i] && lon[i] > 0) {
      lon[i] <- -lon[i]
      next
    }

    row <- lookup[lookup$cc == cc[i], ]
    if (nrow(row) == 0) next

    lo <- row$lon_min[1]
    hi <- row$lon_max[1]

    # Only act if lon is positive and the country has negative territory
    if (lon[i] > 0 && lo < 0) {
      neg <- -lon[i]

      # Strategy 2: country is entirely west of meridian
      if (hi <= 0 && neg >= lo && neg <= hi) {
        lon[i] <- neg
        next
      }

      # Strategy 3: country straddles meridian
      if (hi > 0 && neg >= lo && neg <= 0) {
        # 3a: value clearly exceeds the eastern extent
        if (lon[i] > hi) {
          lon[i] <- neg
          next
        }
        # 3b: country is predominantly western (|lon_min| > 2 * lon_max)
        #     so a positive value is much more likely to be a missing negative
        #     Examples: GB (lon_min=-8.7, lon_max=1.8), IE, FR
        #     Exception: Spain has significant territory east of the meridian
        #     (Catalonia, Valencia, Balearics up to ~4.4°E), so for ES we only
        #     flip via 3a (lon > lon_max), never via 3b.
        if (abs(lo) > 2 * hi && cc[i] != "ES") {
          lon[i] <- neg
          next
        }
      }
    }
  }
  lon
}

#' Detect rows where coordinates are clearly projected (large absolute values)
#' despite having a geographic or missing CRS, and attempt rescue by guessing
#' the most likely projected CRS from the country code.
#'
#' Common cases:
#'   - Montenegro reporting UTM zone 34N (EPSG:32634) or ETRS-LAEA (EPSG:3035)
#'   - Other countries occasionally reporting in national grids
#'
#' @param df data.frame with columns: lon, lat, BWID, epsg_raw
#' @return df with lon/lat corrected for rescued rows, plus a `coord_rescued`
#'         logical column
rescue_projected_coords <- function(df) {
  # Default guess CRS per country for rows that look projected
  # (values in hundreds of thousands / millions)
  COUNTRY_PROJ_GUESS <- c(
    "ME" = 32634L,  # Montenegro -> UTM 34N
    "RS" = 32634L,  # Serbia -> UTM 34N
    "AL" = 32634L,  # Albania -> UTM 34N
    "MK" = 32634L,  # North Macedonia -> UTM 34N
    "BA" = 32633L,  # Bosnia -> UTM 33N
    "HR" = 32633L,  # Croatia -> UTM 33N
    "SI" = 32633L   # Slovenia -> UTM 33N
  )

  df$coord_rescued <- FALSE

  # Identify rows that look projected but have geographic/missing CRS
  is_geo <- is.na(df$epsg_raw) | df$epsg_raw %in% c(4326L, 4258L)
  looks_proj <- !is.na(df$lat) & !is.na(df$lon) &
                (abs(df$lat) > 90 | abs(df$lon) > 180)
  rescue_mask <- is_geo & looks_proj

  if (!any(rescue_mask)) return(df)

  cc <- toupper(substr(df$BWID, 1, 2))

  # Process each country that has a guess CRS
  for (country_code in names(COUNTRY_PROJ_GUESS)) {
    rows <- which(rescue_mask & cc == country_code)
    if (length(rows) == 0) next

    guess_epsg <- COUNTRY_PROJ_GUESS[[country_code]]
    message("  Rescuing ", length(rows), " projected coords for ", country_code,
            " using EPSG:", guess_epsg)

    # For projected CRS, the convention is (easting=lon_raw, northing=lat_raw)
    # But the values might be stored either way. Try both and pick the one
    # that lands in a plausible range.
    sub <- df[rows, ]

    # Attempt 1: lon=easting, lat=northing (the way they're stored)
    pts1 <- tryCatch({
      p <- sf::st_as_sf(sub, coords = c("lon", "lat"), crs = guess_epsg, remove = FALSE)
      p <- sf::st_transform(p, 4326)
      sf::st_coordinates(p)
    }, error = function(e) NULL)

    # Attempt 2: swapped (lat=easting, lon=northing)
    pts2 <- tryCatch({
      p <- sf::st_as_sf(sub, coords = c("lat", "lon"), crs = guess_epsg, remove = FALSE)
      p <- sf::st_transform(p, 4326)
      sf::st_coordinates(p)
    }, error = function(e) NULL)

    # Pick the attempt where more points land in a reasonable European bbox
    europe_check <- function(crds) {
      if (is.null(crds)) return(0)
      sum(crds[,1] >= -30 & crds[,1] <= 50 & crds[,2] >= 25 & crds[,2] <= 75,
          na.rm = TRUE)
    }

    if (europe_check(pts1) >= europe_check(pts2) && !is.null(pts1)) {
      df$lon[rows] <- pts1[, 1]
      df$lat[rows] <- pts1[, 2]
      df$coord_rescued[rows] <- TRUE
    } else if (!is.null(pts2)) {
      df$lon[rows] <- pts2[, 1]
      df$lat[rows] <- pts2[, 2]
      df$coord_rescued[rows] <- TRUE
    } else {
      warning("Could not rescue projected coords for ", country_code)
    }
  }

  # Warn about remaining unrescued rows
  still_bad <- rescue_mask & !df$coord_rescued
  if (any(still_bad)) {
    n_bad <- sum(still_bad)
    bad_cc <- unique(cc[still_bad])
    warning(n_bad, " rows still have projected-looking coords with no rescue CRS guess: ",
            paste(bad_cc, collapse = ", "))
  }

  df
}

#' Parse coordinate strings to decimal degrees.
#'
#' Handles formats like:
#'   "E 19.583366"          -> 1 token  (plain decimal)
#'   "N 41.22.019"          -> 3 tokens (D.M.S with dot separators)
#'   "E 019.50 456"         -> 2 tokens (D.frac + seconds-ish)
#'   "E 019. 82 430 0"      -> 4 tokens (D M S trailing-zero)
#'   "W 5.123"              -> negative (west)
#'   "-5.123"               -> negative (literal sign)
#'   "16.0612678480632"     -> plain decimal
#'
#' @param x character vector of coordinate strings
#' @param type "lon" or "lat" (used only for warnings)
#' @return numeric vector of decimal degrees
coord_to_dd <- function(x, type = c("lon", "lat")) {
  type <- match.arg(type)
  clean <- x |>
    str_replace_all(",", ".") |>
    str_replace_all("[^0-9NnSsEeWw+\\-\\. ]", " ") |>
    str_squish()

  # Extract direction letter (E/W/N/S) and explicit negative sign
  dir <- str_extract(clean, "[NnSsEeWw]")
  has_neg <- str_detect(clean, "^\\s*-")
  sign_mult <- case_when(
    dir %in% c("S", "s", "W", "w") ~ -1,
    has_neg ~ -1,
    TRUE ~ 1
  )

  nums_chr <- str_extract_all(clean, "[0-9]+(?:\\.[0-9]+)?")
  dd <- map_dbl(nums_chr, function(v) {
    if (length(v) == 0) return(NA_real_)
    v <- as.numeric(v)
    if (length(v) == 1) {
      # Plain decimal degrees (e.g. "19.583366" or "16.0612678480632")
      return(v[1])
    } else if (length(v) == 2) {
      # Two tokens: could be "DD.frac SS" (old Eionet quirk)
      d1 <- v[1]
      d0 <- floor(d1)
      frac <- d1 - d0
      m <- frac * 100
      s <- v[2]
      return(d0 + (m + s / 60) / 60)
    } else if (length(v) == 3) {
      # Three tokens: D M S
      d <- v[1]; m <- v[2]; s <- v[3]
      return(d + m / 60 + s / 3600)
    } else if (length(v) >= 4) {
      # Four+ tokens: D M S plus trailing artifact(s) — treat as D M S
      # e.g. "019. 82 430 0" -> 19° 82' 430" doesn't make sense as DMS.
      # More likely: D MM.MMM split across tokens.
      # Heuristic: if v[3] > 59, it's probably fractional minutes split:
      #   D=v[1], M=v[2], decimal_frac_of_M = v[3]/1000, ignore rest
      d <- v[1]; m <- v[2]
      if (v[3] > 59) {
        # v[3] is fractional part of minutes (e.g. 430 -> 0.430)
        m_frac <- v[3] / 10^nchar(as.character(as.integer(v[3])))
        return(d + (m + m_frac) / 60)
      } else {
        # Genuine D M S + trailing junk
        s <- v[3]
        return(d + m / 60 + s / 3600)
      }
    } else {
      return(NA_real_)
    }
  })

  if (any(is.na(dd) & !is.na(x))) {
    bad <- x[is.na(dd) & !is.na(x)]
    warning('bogus format(s): ', paste(bad, collapse = ', '))
  }

  sign_mult * dd
}
