# Write a run_participant() result to CSV, text and optional plot files.
# Column names and units are described in docs/OUTPUTS.md.

.export_param_names <- c(
  trigger_rate_mgdl_per_min = "trigger_rate_mgdl_per_min",
  confirm_rise_mgdl = "minimum_rise_mgdl",
  consecutive_increase_n = "consecutive_increases_n",
  blackout_min = "blackout_min",
  confirm_window_min = "must_rise_window_min"
)

# Shortest of 15 or 17 significant digits that reads back as the same double.
.exact_text <- function(x) {
  out <- rep(NA_character_, length(x))
  ok <- !is.na(x)
  out[ok] <- sprintf("%.15g", x[ok])
  loose <- ok & is.finite(x)
  loose[loose] <- as.numeric(out[loose]) != x[loose]
  out[loose] <- sprintf("%.17g", x[loose])
  out
}

.export_text <- function(x) {
  if (inherits(x, "POSIXct")) return(format(x, "%Y-%m-%d %H:%M:%S", tz = "UTC"))
  if (is.list(x)) return(vapply(x, paste, "", collapse = ";"))
  if (is.double(x)) return(.exact_text(x))
  as.character(x)
}

.write_export_csv <- function(x, path) {
  x <- data.table::as.data.table(lapply(x, .export_text))
  data.table::fwrite(x, path, na = "", quote = "auto")
}

.utc_na <- function(n = 1L) as.POSIXct(rep(NA_real_, n), origin = "1970-01-01", tz = "UTC")

.run_type <- function(result) {
  if (!is.null(result$grid_scores)) "optimized" else if (!is.null(result$params)) "fixed" else "not_run"
}

.scored_references <- function(result) {
  # gold_id indexes the aligner's time-sorted references (see assign_tp_fp_fn()).
  result$references[!is.na(Timestamp)][order(Timestamp)]
}

.export_parameters <- function(result) {
  params <- result$params
  setting <- function(name) if (is.null(params[[name]])) NA_real_ else as.numeric(params[[name]])
  settings <- stats::setNames(lapply(names(.export_param_names), setting), .export_param_names)
  counts <- result$counts
  data.table::as.data.table(c(
    list(participant_id = result$participant_id, meal_mode = result$meal_mode,
      run_type = .run_type(result)),
    settings,
    list(true_positives = counts$tp, false_positives = counts$fp, false_negatives = counts$fn,
      score = counts$score, n_reference_meals = counts$n_ref,
      n_excluded_episodes = nrow(result$excluded_references),
      n_settings_evaluated = if (is.null(result$grid_scores)) NA_integer_ else nrow(result$grid_scores),
      reason = if (is.null(result$reason)) NA_character_ else result$reason,
      notice = if (is.null(result$notice)) NA_character_ else result$notice)))
}

.export_grid <- function(grid) {
  data.table::data.table(rank = seq_len(nrow(grid)),
    trigger_rate_mgdl_per_min = grid$trigger_rate_mgdl_per_min,
    minimum_rise_mgdl = grid$confirm_rise_mgdl,
    consecutive_increases_n = grid$consecutive_increase_n,
    blackout_min = grid$blackout_min,
    must_rise_window_min = rep(60, nrow(grid)),
    score = grid$score, true_positives = grid$matches,
    false_positives = grid$falsePositives, false_negatives = grid$missedMeals)
}

.offset_min <- function(detected, reported) {
  as.numeric(difftime(detected, reported, units = "mins"))
}

.export_assignments <- function(result) {
  refs <- .scored_references(result)
  gold <- result$assignments$gold_table
  det <- result$assignments$detected_table
  reference_rows <- data.table::data.table(status = gold$status,
    meal_id = refs$meal_id[gold$gold_id], reference_id = gold$gold_id,
    detection_id = gold$detected_id, reported_time = gold$Timestamp,
    detected_time = gold$detected_Timestamp,
    net_carbohydrate_g = refs$NetCarbs[gold$gold_id],
    in_30_90_g_subset = refs$in_30_90_subset[gold$gold_id])
  fp <- det[status == "FP"]
  fp_rows <- data.table::data.table(status = fp$status, meal_id = rep(NA_integer_, nrow(fp)),
    reference_id = rep(NA_integer_, nrow(fp)), detection_id = fp$detected_id,
    reported_time = .utc_na(nrow(fp)), detected_time = fp$Timestamp,
    net_carbohydrate_g = rep(NA_real_, nrow(fp)), in_30_90_g_subset = rep(NA, nrow(fp)))
  out <- rbind(reference_rows, fp_rows)
  out[, match_offset_min := .offset_min(detected_time, reported_time)]
  data.table::setcolorder(out, c("status", "meal_id", "reference_id", "detection_id",
    "reported_time", "detected_time", "match_offset_min"))
  event <- out$reported_time
  event[is.na(event)] <- out$detected_time[is.na(event)]
  out <- out[order(event, is.na(reference_id), reference_id, detection_id)]

  counts <- result$counts
  tp <- out[status == "TP"]
  m <- result$matches
  if (!identical(c(sum(out$status == "TP"), sum(out$status == "FP"), sum(out$status == "FN")),
      as.integer(c(counts$tp, counts$fp, counts$fn))) ||
      !setequal(paste(tp$reference_id, tp$detection_id, tp$meal_id),
        paste(m$gold_id, m$detected_id, m$meal_id))) {
    stop("Assignments disagree with the returned counts or matches.", call. = FALSE)
  }
  out
}

.export_features <- function(result) {
  f <- data.table::copy(result$meal_features)
  f[, match_offset_min := .offset_min(detected_Timestamp, gold_Timestamp)]
  f[, time_diff_sec := NULL]
  data.table::setnames(f,
    c("GlucoseID", "gold_id", "detected_id", "gold_Timestamp", "detected_Timestamp",
      "NetCarbs", "in_30_90_subset", "g_half", "half_recovery_Timestamp",
      "delta_2h_reading_Timestamp"),
    c("participant_id", "reference_id", "detection_id", "reported_time", "detected_time",
      "net_carbohydrate_g", "in_30_90_g_subset", "half_recovery_threshold_mgdl",
      "half_recovery_time", "nearest_2h_reading_time"))
  data.table::setcolorder(f, c("participant_id", "meal_id", "reference_id", "detection_id",
    "reported_time", "detected_time", "match_offset_min", "net_carbohydrate_g",
    "in_30_90_g_subset", published_outcomes(), "half_recovery_threshold_mgdl",
    "half_recovery_time", "nearest_2h_reading_time", "delta_2h_reading_offset_min"))
  f
}

.export_reference_meals <- function(result) {
  refs <- .scored_references(result)
  e <- rbind(result$references, result$excluded_references)[order(Timestamp, meal_id)]
  reference_id <- match(e$meal_id, refs$meal_id)
  data.table::data.table(participant_id = e$GlucoseID, meal_id = e$meal_id,
    reference_id = reference_id, reported_time = e$Timestamp, input_rows = e$input_rows,
    carbohydrate_g = e$CARB, fiber_g = e$FIBE, net_carbohydrate_g = e$NetCarbs,
    carbohydrate_eligible = e$carbohydrate_eligible, in_30_90_g_subset = e$in_30_90_subset,
    within_cgm_grid = e$within_cgm, scored = e$reference_eligible,
    eligibility_reason = e$eligibility_reason,
    status = result$assignments$gold_table$status[reference_id])
}

.export_import_report <- function(result) {
  window <- result$cgm_window
  bounds <- if (is.null(window) || !nrow(window)) .utc_na(2L) else range(window$Timestamp)
  data.table::as.data.table(c(list(participant_id = result$participant_id),
    result$import_reports$cgm,
    list(first_bin_time = min(result$cgm$Timestamp), last_bin_time = max(result$cgm$Timestamp),
      detection_window_start = bounds[1L], detection_window_end = bounds[2L])))
}

# Records versions without paths, user names or environment variables.
.write_session_info <- function(result, path, files, plots) {
  plot_version <- if ("meal_annotations.pdf" %in% files) {
    getNamespaceVersion("ggplot2")
  } else if (plots == "not requested") "not used" else "not installed"
  writeLines(c(
    "CGM_Heuristic export",
    paste("Created:", format(Sys.time(), "%Y-%m-%d %H:%M:%S", tz = "UTC"), "UTC"),
    paste("Meal mode:", result$meal_mode),
    paste("Run type:", .run_type(result)),
    paste("Plots:", plots),
    paste("R:", R.version.string),
    paste("Platform:", R.version$platform),
    paste("data.table:", getNamespaceVersion("data.table")),
    paste("ggplot2:", plot_version),
    "Files:", paste0("  ", c(files, "session_info.txt"))), path)
}

.flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) stop(name, " must be TRUE or FALSE.", call. = FALSE)
  x
}

export_results <- function(result, out_dir, pdf = TRUE, png = FALSE) {
  pdf <- .flag(pdf, "pdf")
  png <- .flag(png, "png")
  if (png && !pdf) stop("png = TRUE requires pdf = TRUE.", call. = FALSE)
  fields <- c("participant_id", "meal_mode", "import_reports", "cgm", "params", "references",
    "excluded_references", "detections", "assignments", "matches", "counts", "meal_features")
  if (!is.list(result) || !all(fields %in% names(result))) {
    stop("result must be returned by run_participant().", call. = FALSE)
  }
  if (!is.character(out_dir) || length(out_dir) != 1L || is.na(out_dir) || !nzchar(out_dir)) {
    stop("out_dir must be a single directory path.", call. = FALSE)
  }
  # Fresh-directory policy: never overwrite or mix files from an earlier run.
  if (file.exists(out_dir)) {
    if (!dir.exists(out_dir)) stop("out_dir exists and is not a directory: ", out_dir, call. = FALSE)
    if (length(list.files(out_dir, all.files = TRUE, no.. = TRUE))) {
      stop("out_dir is not empty; choose a new directory, for example with new_output_dir(): ",
        out_dir, call. = FALSE)
    }
  } else if (!dir.create(out_dir, recursive = TRUE)) {
    stop("Cannot create out_dir: ", out_dir, call. = FALSE)
  }

  tables <- list(parameters = .export_parameters(result),
    grid_scores = if (!is.null(result$grid_scores)) .export_grid(result$grid_scores),
    meal_assignments = .export_assignments(result),
    meal_features = .export_features(result),
    reference_meals = .export_reference_meals(result),
    cgm_import_report = .export_import_report(result))
  tables <- tables[!vapply(tables, is.null, logical(1))]
  files <- paste0(names(tables), ".csv")
  for (i in seq_along(tables)) .write_export_csv(tables[[i]], file.path(out_dir, files[i]))

  plots <- "not requested"
  if (pdf) {
    written <- write_meal_plots(result, file.path(out_dir, "meal_annotations.pdf"),
      if (png) file.path(out_dir, "png"))
    if (is.null(written)) {
      plots <- "skipped (ggplot2 not installed)"
    } else {
      png_files <- file.path("png", basename(written$png))
      files <- c(files, "meal_annotations.pdf", png_files)
      plots <- sprintf("%d PDF page(s), %d PNG file(s)", max(1L, nrow(result$matches)),
        length(png_files))
    }
  }
  .write_session_info(result, file.path(out_dir, "session_info.txt"), files, plots)
  invisible(list(out_dir = out_dir, files = c(files, "session_info.txt"), plots = plots))
}

# Read parameters.csv and return settings for run_participant(params = ...).
read_parameters_csv <- function(path) {
  x <- .read_public_csv(path)
  if (nrow(x) != 1L || !all(.export_param_names %in% names(x))) {
    stop("Expected one row of exported detector settings in ", path, call. = FALSE)
  }
  if (identical(x$run_type, "not_run")) {
    stop("No detector settings were selected in ", path, " (", x$reason, ").", call. = FALSE)
  }
  params <- lapply(.export_param_names, function(name) suppressWarnings(as.numeric(x[[name]])))
  .validate_fixed_detector_params(params)
}

# Timestamped directory name under root that does not exist yet.
new_output_dir <- function(label, root = "outputs") {
  base <- file.path(root, paste0(label, "-", format(Sys.time(), "%Y%m%d-%H%M%S")))
  path <- base
  i <- 1L
  while (file.exists(path)) {
    i <- i + 1L
    path <- paste0(base, "-", i)
  }
  path
}

print_run_summary <- function(result, exported) {
  params <- .export_parameters(result)
  settings <- vapply(unname(.export_param_names), function(name) {
    paste0(name, " = ", if (is.na(params[[name]])) "not selected" else .exact_text(params[[name]]))
  }, "")
  counts <- result$counts
  cat(sprintf("Participant: %s | meal mode: %s | run: %s\n", result$participant_id,
    result$meal_mode, params$run_type))
  if (!is.null(result$reason)) cat("Reason:", result$reason, "\n")
  cat("Detector settings (exact values):\n", paste0("  ", settings, "\n"), sep = "")
  cat(sprintf("TP %d | FP %d | FN %d | references %d | score %s\n", counts$tp, counts$fp,
    counts$fn, counts$n_ref, if (is.na(counts$score)) "unavailable" else .exact_text(counts$score)))
  cat("Plots:", exported$plots, "\n")
  cat("Output folder:", exported$out_dir, "\n")
  cat(paste0("  ", exported$files, "\n"), sep = "")
  invisible(NULL)
}
