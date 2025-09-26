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


# fill_ecoli_with_dl <- function(val, cond, dl_type, val_dla_std) {
#   # val: numeric vector of measured values
#   # cond: Result_ResultDetectionCondition (character)
#   # dl_type: DetectionLimit_TypeA (character)
#   # val_dla_std: standardized numeric DL

#   out <- val

#   below_terms <- c(
#     "Not Detected",
#     "Detected Not Quantified",
#     "Present Below Quantification Limit",
#     "Not Detected at Reporting Limit",
#     "Below Detection Limit"
#   )

#   above_terms <- c(
#     "Present Above Quantification Limit"
#   )

#   # normalize text
#   cond <- trimws(cond)
#   dl_type <- trimws(dl_type)

#   # fill missing values
#   out[is.na(out) & (cond %in% below_terms | grepl("Lower|Reporting|Detection", dl_type, ignore.case = TRUE))] <-
#     val_dla_std[is.na(out) & (cond %in% below_terms | grepl("Lower|Reporting|Detection", dl_type, ignore.case = TRUE))]

#   out[is.na(out) & (cond %in% above_terms | grepl("Upper", dl_type, ignore.case = TRUE))] <-
#     val_dla_std[is.na(out) & (cond %in% above_terms | grepl("Upper", dl_type, ignore.case = TRUE))]

#   return(out)
# }

#' Apply detection limits to E. coli results
#'
#' @param df data.frame with at least: value_col, dl_col, condition_col, type_col
#' @param value_col column name (string) of measured values (after unit standardization)
#' @param dl_col column name (string) of standardized detection-limit values (e.g., val_dla_std)
#' @param condition_col column name (string) like Result_ResultDetectionCondition
#' @param type_col column name (string) like DetectionLimit_TypeA
#' @param left_fill function to turn DL into a fill for left-censoring (default: 0.5*DL)
#' @param right_fill function to turn DL into a fill for right-censoring (default: DL)
#' @return df with new cols: value_filled, censor_flag ("none","left","right"), censor_limit_used
apply_detection_limits <- function(
  df,
  value_col = "val_std",
  dl_col = "val_dl",
  condition_col = "Result_ResultDetectionCondition",
  type_col = "DetectionLimit_TypeA",
  left_fill = function(dl) 0.5 * dl,
  right_fill = function(dl) dl
) {
  # pull vectors
  val <- df[[value_col]]
  dl <- df[[dl_col]]
  cond <- tolower(trimws(ifelse(
    is.na(df[[condition_col]]),
    "",
    df[[condition_col]]
  )))
  typ <- tolower(trimws(ifelse(is.na(df[[type_col]]), "", df[[type_col]])))

  # combine text for scanning signal words
  txt <- paste(cond, typ)

  # SIGNAL WORDS
  has_any <- function(pat) grepl(pat, txt, perl = TRUE)

  # left-censoring signals (non-detect / below / lower / MDL/PQL/… treated as "lower")
  is_left <- has_any(
    paste(
      "(^|\\b)(not\\s*detect|non[- ]?detect|below)(\\b|$)",
      "lower",
      "method detection level",
      "instrument detection level",
      "minimum reporting level",
      "practical quantitation limit",
      "estimated detection level",
      "lower reporting limit",
      "lower quantitation limit",
      sep = "|"
    )
  )
  # grepl("detected not quantified", txt, ignore.case = TRUE)

  # right-censoring signals (above / upper / maximum / >QL, UQL/URL, etc.)
  is_right <- has_any(
    paste(
      "(^|\\b)(above|upper|exceed|maximum|>\\s*ql|>ql|>\\s*rl|>\\s*u?ql)(\\b|$)",
      "upper reporting limit",
      "upper quantitation limit",
      "drinking water maximum", # treat as a high cap if used as limit
      sep = "|"
    )
  )

  # rows eligible for fill: value NA and DL present
  eligible <- is.na(val) & is.finite(dl)

  # decide flag
  censor_flag <- rep("none", length(val))
  censor_flag[eligible & is_left & !is_right] <- "left"
  censor_flag[eligible & is_right & !is_left] <- "right"
  censor_flag[eligible & is_left & is_right] <- "both"
  # leave as "none" if we couldn't infer

  # compute filled values
  filled <- val
  # store limit we used (for transparency)
  censor_limit_used <- rep(NA_real_, length(val))

  # left fill
  i_left <- which(censor_flag == "left")
  if (length(i_left)) {
    filled[i_left] <- left_fill(dl[i_left])
    censor_limit_used[i_left] <- dl[i_left]
  }
  # right fill
  i_right <- which(censor_flag == "right")
  if (length(i_right)) {
    filled[i_right] <- right_fill(dl[i_right])
    censor_limit_used[i_right] <- dl[i_right]
  }

  # attach results
  out <- df
  out[["value_dl_applied"]] <- ifelse(is.na(filled), val, filled)
  out$value_dl_applied[censor_flag == "both"] <- NA
  out[["censor_flag"]] <- factor(
    censor_flag,
    levels = c("none", "left", "right")
  )
  out[["censor_limit_used"]] <- censor_limit_used
  out
}
