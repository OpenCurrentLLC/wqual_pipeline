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


apply_detection_limits <- function(
  df,
  value_col = "val_std",
  dl_col_a = "val_dlA",
  dl_col_b = "val_dlB",
  condition_col = "Result_ResultDetectionCondition",
  type_col_a = "DetectionLimit_TypeA",
  type_col_b = "DetectionLimit_TypeB",
  left_fill = function(dl) 0.5 * dl,
  right_fill = function(dl) dl,
  # magnitude heuristics (you can tune these)
  LEFT_MAX = 1e-1, # <= 0.1 → plausibly a left-censor DL
  RIGHT_MIN = 1e2 # >= 100 → plausibly a right-censor UL
) {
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

  # If you want to avoid NA-based subsetting errors downstream,
  # replace NA only in the *annotation* columns, not the whole data frame:
  for (nm in c("censor_side", "censor_action")) {
    out[[nm]][is.na(out[[nm]])] <- "unknown"
  }
  out
}
