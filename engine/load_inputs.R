# load_inputs.R
# Reads inputs/inputs.csv and returns one cancer's parameters as a named list,
# so the model says l_params$p_Loc_D instead of a hard-coded number.
#
# Usage (from the repo root, e.g. after opening the .Rproj):
#   source("engine/load_inputs.R")
#   l_params <- load_inputs(cancer = "CRC")   # "CRC", "PDAC" or "THY"
#   l_params$p_Loc_D        # 0.018
#   life_table <- load_life_table()

load_inputs <- function(cancer = "CRC",
                        path = "inputs/inputs.csv",
                        warn_missing = TRUE) {
  df <- read.csv(path, stringsAsFactors = FALSE, strip.white = TRUE,
                 na.strings = c("", "NA"))

  # 1. The file must have the columns everyone agreed on
  required <- c("parameter", "cancer", "value", "low", "high", "distribution",
                "unit", "module", "owner", "source", "notes")
  missing_cols <- setdiff(required, names(df))
  if (length(missing_cols) > 0) {
    stop("inputs.csv is missing columns: ", paste(missing_cols, collapse = ", "))
  }

  # 2. Keep shared rows ("ALL") plus the chosen cancer's rows
  if (!cancer %in% df$cancer) {
    stop("No rows for cancer '", cancer, "' in inputs.csv")
  }
  df <- df[df$cancer %in% c("ALL", cancer), ]

  # 3. Each parameter must appear once for this cancer
  dupes <- df$parameter[duplicated(df$parameter)]
  if (length(dupes) > 0) {
    stop("Duplicate parameters for ", cancer, ": ", paste(unique(dupes), collapse = ", "))
  }

  # 4. Values must be numbers (NA allowed while the team is filling them in)
  df$value <- suppressWarnings(as.numeric(df$value))

  # 5. Flag gaps: no value, no source, or a placeholder still in use
  if (warn_missing) {
    numeric_rows <- df$unit != "file"
    no_value    <- df$parameter[numeric_rows & is.na(df$value)]
    no_source   <- df$parameter[is.na(df$source) | grepl("^TBD", df$source)]
    placeholder <- df$parameter[grepl("PLACEHOLDER", df$source)]
    if (length(no_value) > 0) {
      message("Still missing a value: ", paste(no_value, collapse = ", "))
    }
    if (length(no_source) > 0) {
      message("Still missing a source: ", paste(no_source, collapse = ", "))
    }
    if (length(placeholder) > 0) {
      message("Using PLACEHOLDER values: ", paste(placeholder, collapse = ", "))
    }
  }

  # 6. Probabilities, proportions and utilities must sit between 0 and 1
  bounded <- df$unit %in% c("prob/year", "proportion", "utility") & !is.na(df$value)
  out_of_range <- df$parameter[bounded & (df$value < 0 | df$value > 1)]
  if (length(out_of_range) > 0) {
    stop("These must be between 0 and 1: ", paste(out_of_range, collapse = ", "))
  }

  # Named list: name = parameter, value = number
  l_params <- setNames(as.list(df$value), df$parameter)
  l_params$cancer <- cancer
  attr(l_params, "table") <- df  # full table kept for sensitivity analysis later
  l_params
}

# Other-cause death probability (qx) by age, U.S. 2023 life table
load_life_table <- function(path = "inputs/life_table_us2023.csv") {
  lt <- read.csv(path)
  if (any(lt$qx < 0 | lt$qx > 1)) stop("Life table qx must be between 0 and 1")
  lt
}

# Running this file directly prints a quick check
if (sys.nframe() == 0 || interactive()) {
  l_params <- load_inputs(cancer = "CRC")
  str(l_params, give.attr = FALSE)
}
