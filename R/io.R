parse_public_timestamp <- function(x, time_format = NULL) {
  if (!is.character(x)) x <- as.character(x)
  if (!length(x)) return(as.POSIXct(character(), tz = "UTC"))

  bad_whitespace <- grepl("^\\s|\\s$", x, perl = TRUE)
  bad_timezone <- grepl("(Z|[+-][0-9]{2}:?[0-9]{2})$", x, perl = TRUE)
  if (any(bad_whitespace | bad_timezone)) {
    bad <- which(bad_whitespace | bad_timezone)[1L]
    stop(sprintf("Invalid timestamp at row %d: '%s'. Use a timezone-free ISO or explicit wall-clock format.",
      bad, x[bad]), call. = FALSE)
  }

  if (is.null(time_format)) {
    formats <- c(
      "%Y-%m-%d %H:%M:%S",
      "%Y-%m-%d %H:%M",
      "%Y-%m-%dT%H:%M:%S",
      "%Y-%m-%dT%H:%M"
    )
  } else {
    # Only numeric date/time fields and separators can appear in a custom format.
    # Literal zone names would otherwise pass the round trip without conversion.
    if (!is.character(time_format) || length(time_format) != 1L || is.na(time_format) ||
        !grepl("^(%[YmdHMS]|[-./:_ T])+$", time_format)) {
      stop("Use numeric date and time fields without a timezone in time_format.", call. = FALSE)
    }
    required_directives <- c("%Y", "%m", "%d", "%H", "%M")
    missing_directives <- required_directives[
      !vapply(required_directives, grepl, logical(1), x = time_format, fixed = TRUE)
    ]
    if (length(missing_directives)) {
      stop(sprintf("time_format must include a complete date and hour/minute: missing %s.",
        paste(missing_directives, collapse = ", ")), call. = FALSE)
    }
    formats <- time_format
  }

  out <- rep(as.POSIXct(NA, origin = "1970-01-01", tz = "UTC"), length(x))
  for (format in formats) {
    parsed <- suppressWarnings(strptime(x, format = format, tz = "UTC"))
    parsed <- as.POSIXct(parsed, tz = "UTC")
    valid <- !is.na(parsed)
    valid <- valid & is.na(out) & format(parsed, format = format, tz = "UTC") == x
    out[valid] <- parsed[valid]
  }

  bad <- which(is.na(out))
  if (length(bad)) {
    i <- bad[1L]
    stop(sprintf("Invalid timestamp at row %d: '%s'.", i, x[i]), call. = FALSE)
  }
  out
}

.read_public_csv <- function(path) {
  if (!is.character(path) || length(path) != 1L || !nzchar(path)) {
    stop("path must be one existing CSV file.", call. = FALSE)
  }
  if (!file.exists(path)) stop(sprintf("CSV file does not exist: %s", path), call. = FALSE)
  lines <- readLines(path, warn = FALSE)
  if (!length(lines)) stop(sprintf("CSV file is empty: %s", path), call. = FALSE)
  while (length(lines) && !nzchar(lines[length(lines)])) lines <- lines[-length(lines)]
  if (!length(lines)) stop(sprintf("CSV file is empty: %s", path), call. = FALSE)
  blank_body <- which(!nzchar(trimws(lines)))
  blank_body <- blank_body[blank_body > 1L]
  if (length(blank_body)) {
    i <- blank_body[1L]
    stop(sprintf("Malformed CSV: blank line at file line %d.", i), call. = FALSE)
  }

  parser_warnings <- character()
  x <- tryCatch(
    withCallingHandlers(
      data.table::fread(file = path, sep = ",", header = TRUE, colClasses = "character",
        check.names = FALSE, blank.lines.skip = FALSE, fill = FALSE, showProgress = FALSE),
      warning = function(w) {
        parser_warnings <<- c(parser_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) stop(sprintf("Malformed CSV or unreadable file '%s': %s", path, conditionMessage(e)),
      call. = FALSE)
  )
  if (length(parser_warnings)) {
    stop(sprintf("Malformed CSV '%s': %s", path,
      paste(unique(parser_warnings), collapse = " ")), call. = FALSE)
  }
  normalized_names <- tolower(trimws(names(x)))
  duplicate_names <- unique(names(x)[duplicated(normalized_names)])
  if (length(duplicate_names)) {
    stop(sprintf("Ambiguous CSV headers: duplicate column name%s: %s",
      if (length(duplicate_names) == 1L) "" else "s",
      paste(duplicate_names, collapse = ", ")), call. = FALSE)
  }
  # Recognize the optional ID even when a spreadsheet changes its capitalization.
  id_col <- which(normalized_names == "participant_id")
  if (length(id_col)) data.table::setnames(x, id_col, "participant_id")
  if (nrow(x) == 0L) stop(sprintf("CSV file is empty: %s", path), call. = FALSE)
  nonblank_lines <- sum(nzchar(trimws(lines)))
  if (nrow(x) + 1L != nonblank_lines) {
    stop(sprintf("Malformed CSV '%s': parsed %d data rows from %d file lines.",
      path, nrow(x), nonblank_lines - 1L), call. = FALSE)
  }
  x
}

.require_public_columns <- function(x, required, context) {
  missing <- required[!required %in% names(x)]
  if (length(missing)) {
    stop(sprintf("%s is missing required column%s: %s",
      context, if (length(missing) == 1L) "" else "s", paste(missing, collapse = ", ")),
      call. = FALSE)
  }
}

.public_participant_id <- function(x, input_row) {
  if (!"participant_id" %in% names(x)) return(NULL)
  value <- trimws(as.character(x$participant_id))
  missing <- is.na(x$participant_id) | !nzchar(value)
  if (any(missing)) {
    i <- input_row[missing][1L]
    stop(sprintf("participant_id is missing at input row %d.", i), call. = FALSE)
  }
  ids <- unique(value)
  if (length(ids) != 1L) {
    stop(sprintf("CSV must contain one participant_id; found %d: %s",
      length(ids), paste(ids, collapse = ", ")), call. = FALSE)
  }
  ids[1L]
}

snap_cgm_to_grid <- function(dt) {
  interval_min <- 5L
  if (!is.data.frame(dt) || !all(c("Timestamp", "GlucoseValue") %in% names(dt))) {
    stop("dt must contain Timestamp and GlucoseValue columns.", call. = FALSE)
  }
  dt <- data.table::copy(data.table::as.data.table(dt))
  data.table::setorder(dt, Timestamp)
  if (nrow(dt) == 0L) {
    return(data.table::data.table(
      Timestamp = as.POSIXct(character(), tz = "UTC"),
      GlucoseValue = numeric()
    ))
  }
  seconds <- interval_min * 60
  start_num <- floor(as.numeric(min(dt$Timestamp, na.rm = TRUE)) / seconds) * seconds
  end_num <- ceiling(as.numeric(max(dt$Timestamp, na.rm = TRUE)) / seconds) * seconds
  start <- as.POSIXct(start_num, origin = "1970-01-01", tz = "UTC")
  end <- as.POSIXct(end_num, origin = "1970-01-01", tz = "UTC")
  grid_times <- seq(from = start, to = end, by = seconds)

  bin_idx <- as.integer(floor(as.numeric(dt$Timestamp) / seconds) -
      floor(as.numeric(start) / seconds)) + 1L
  dt[, .bin := bin_idx]
  dt <- dt[.bin >= 1L & .bin <= length(grid_times)]
  agg <- dt[, .(GlucoseValue = if (all(is.na(GlucoseValue))) NA_real_ else
      mean(GlucoseValue, na.rm = TRUE)), by = .(.bin)]
  values <- rep(NA_real_, length(grid_times))
  values[agg$.bin] <- agg$GlucoseValue
  data.table::data.table(Timestamp = grid_times, GlucoseValue = values)
}

read_cgm_csv <- function(path, time_col = "timestamp", glucose_col = "glucose_mgdl",
                         time_format = NULL, tz = "UTC", snap = TRUE) {
  if (!identical(tz, "UTC")) stop("tz must be 'UTC'; CSV timestamps are parsed as UTC wall clock.",
    call. = FALSE)
  if (!is.logical(snap) || length(snap) != 1L || is.na(snap)) {
    stop("snap must be TRUE or FALSE.", call. = FALSE)
  }
  x <- .read_public_csv(path)
  .require_public_columns(x, c(time_col, glucose_col), "CGM CSV")
  if (identical(time_col, glucose_col)) stop("time_col and glucose_col must name different columns.",
    call. = FALSE)
  input_row <- seq_len(nrow(x))
  participant_id <- .public_participant_id(x, input_row)

  text_time <- as.character(x[[time_col]])
  bad_time <- is.na(text_time) | !nzchar(trimws(text_time))
  if (any(bad_time)) {
    i <- input_row[bad_time][1L]
    stop(sprintf("CGM timestamp is missing at input row %d.", i), call. = FALSE)
  }
  timestamp <- parse_public_timestamp(text_time, time_format)

  raw_glucose <- as.character(x[[glucose_col]])
  trimmed <- trimws(raw_glucose)
  missing_text <- is.na(raw_glucose) | !nzchar(trimmed)
  numeric_glucose <- suppressWarnings(as.numeric(trimmed))
  infinite <- !missing_text & is.infinite(numeric_glucose)
  if (any(infinite)) {
    i <- input_row[first(which(infinite))]
    stop(sprintf("Infinite glucose value at input row %d: '%s'.",
      i, trimmed[i]), call. = FALSE)
  }
  invalid <- missing_text | is.na(numeric_glucose)
  glucose <- numeric_glucose
  glucose[invalid] <- NA_real_

  if (!any(is.finite(glucose))) {
    stop("CGM CSV has no usable finite glucose reading.", call. = FALSE)
  }

  raw <- data.table::data.table(Timestamp = timestamp, GlucoseValue = glucose)
  if (!is.null(participant_id)) {
    pid_value <- participant_id
    raw[, participant_id := rep(pid_value, .N)]
  }

  if (isTRUE(snap)) {
    out <- snap_cgm_to_grid(raw)
  } else {
    data.table::setorder(raw, Timestamp)
    out <- raw
  }

  duplicate_rows <- 0L
  if (isTRUE(snap) && nrow(raw)) {
    seconds <- 300
    start_num <- floor(as.numeric(min(raw$Timestamp)) / seconds) * seconds
    bins <- as.integer(floor(as.numeric(raw$Timestamp) / seconds) -
      floor(start_num / seconds)) + 1L
    duplicate_rows <- sum(table(bins) - 1L)
  }

  report <- list(
    raw_rows = nrow(x),
    duplicate_rows_collapsed = duplicate_rows,
    invalid_or_missing_readings = sum(invalid),
    output_bins = nrow(out),
    missing_bins = sum(is.na(out$GlucoseValue))
  )
  attr(out, "import_report") <- report
  if (!is.null(participant_id)) attr(out, "participant_id") <- participant_id
  out[]
}

read_meals_csv <- function(path, mode = c("nutrients", "times_only"),
                           time_col = "timestamp", carb_col = "carbohydrate_g",
                           fiber_col = "fiber_g", time_format = NULL, tz = "UTC") {
  mode <- match.arg(mode)
  if (!identical(tz, "UTC")) stop("tz must be 'UTC'; CSV timestamps are parsed as UTC wall clock.",
    call. = FALSE)
  x <- .read_public_csv(path)
  required <- time_col
  if (mode == "nutrients") required <- c(required, carb_col, fiber_col)
  .require_public_columns(x, required, "Meal CSV")
  if (mode == "nutrients" && length(unique(c(time_col, carb_col, fiber_col))) != 3L) {
    stop("time_col, carb_col and fiber_col must name different columns.", call. = FALSE)
  }
  input_row <- seq_len(nrow(x))
  participant_id <- .public_participant_id(x, input_row)

  text_time <- as.character(x[[time_col]])
  bad_time <- is.na(text_time) | !nzchar(trimws(text_time))
  if (any(bad_time)) {
    i <- input_row[bad_time][1L]
    stop(sprintf("Meal timestamp is missing at input row %d.", i), call. = FALSE)
  }
  timestamp <- parse_public_timestamp(text_time, time_format)

  participant <- if (is.null(participant_id)) NA_character_ else participant_id
  out <- data.table::data.table(
    input_row = input_row,
    participant_id = participant,
    GlucoseID = participant,
    Timestamp = timestamp,
    datetime = timestamp
  )

  if (mode == "nutrients") {
    carb_text <- trimws(as.character(x[[carb_col]]))
    fiber_text <- trimws(as.character(x[[fiber_col]]))
    carb <- suppressWarnings(as.numeric(carb_text))
    fiber <- suppressWarnings(as.numeric(fiber_text))
    missing_carb <- is.na(carb_text) | !nzchar(carb_text) | is.na(carb)
    missing_fiber <- is.na(fiber_text) | !nzchar(fiber_text) | is.na(fiber)
    bad_carb <- missing_carb | !is.finite(carb) | carb < 0
    bad_fiber <- missing_fiber | !is.finite(fiber) | fiber < 0
    if (any(bad_carb) || any(bad_fiber)) {
      i <- input_row[first(which(bad_carb | bad_fiber))]
      stop(sprintf("Nutrient amounts must be finite and nonnegative; problem at input row %d.",
        i), call. = FALSE)
    }
    if (any(fiber > carb)) {
      i <- input_row[first(which(fiber > carb))]
      stop(sprintf("Fiber exceeds carbohydrate at input row %d.", i), call. = FALSE)
    }
    out[, CARB := carb]
    out[, FIBE := fiber]
    out[, NetCarbs := CARB - FIBE]
  } else {
    out[, CARB := NA_real_]
    out[, FIBE := NA_real_]
    out[, NetCarbs := NA_real_]
    if (carb_col %in% names(x)) out[, supplied_carbohydrate_g := as.character(x[[carb_col]])]
    if (fiber_col %in% names(x)) out[, supplied_fiber_g := as.character(x[[fiber_col]])]
  }

  data.table::setorder(out, Timestamp)
  attr(out, "import_report") <- list(
    raw_rows = nrow(x),
    mode = mode,
    participant_id = participant_id
  )
  if (!is.null(participant_id)) attr(out, "participant_id") <- participant_id
  out[]
}
