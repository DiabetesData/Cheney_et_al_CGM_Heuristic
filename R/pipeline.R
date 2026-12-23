prepare_reference_meals <- function(meals, mode, cgm) {
  # Carry row links through both aggregation steps using the existing text field.
  items <- meals[, .(
    GlucoseID, datetime, CARB, FIBE,
    Occ_No = NA_character_, Occ_Name = NA_character_,
    Occ_Name_text = NA_character_, Occ_Time = NA_character_,
    KCAL = NA_real_, PROT = NA_real_, TFAT = NA_real_, SFAT = NA_real_, SUGR = NA_real_,
    Food_Description = as.character(input_row)
  )]
  episodes <- prepare_asa24_meals(items, min_carbs = 0)
  references <- episodes[, .(
    GlucoseID, meal_id, Timestamp = meal_time,
    input_rows = lapply(strsplit(Food_Description, ";", fixed = TRUE),
      function(rows) sort(as.integer(rows))),
    CARB, FIBE, NetCarbs
  )]
  if (mode == "times_only") {
    # The preparation sums are not nutrient estimates for times-only inputs.
    references[, c("CARB", "FIBE", "NetCarbs") := NA_real_]
  }
  bounds <- range(cgm$Timestamp)
  references[, `:=`(
    carbohydrate_eligible = NetCarbs >= 15,
    in_30_90_subset = NetCarbs >= 30 & NetCarbs <= 90,
    within_cgm = Timestamp >= bounds[1L] & Timestamp <= bounds[2L]
  )]
  references[, eligibility_reason := if (mode == "nutrients") {
    fifelse(!carbohydrate_eligible, "below_15_g_net_carbohydrate",
      fifelse(within_cgm, "included", "outside_cgm_grid"))
  } else {
    fifelse(within_cgm, "included", "outside_cgm_grid")
  }]
  references[, reference_eligible := eligibility_reason == "included"]
  list(references = references[reference_eligible == TRUE],
    excluded_references = references[reference_eligible == FALSE])
}

.validate_fixed_detector_params <- function(params) {
  required <- c("trigger_rate_mgdl_per_min", "confirm_rise_mgdl",
    "consecutive_increase_n", "blackout_min")
  fields <- c(required, "confirm_window_min")
  if (!is.list(params) || is.data.frame(params) || is.null(names(params)) ||
      anyDuplicated(names(params)) || !all(required %in% names(params))) {
    stop("params must be a named list with exactly one value for each of: ",
      paste(required, collapse = ", "), ".", call. = FALSE)
  }
  unknown <- setdiff(names(params), fields)
  if (length(unknown)) stop("Unknown detector parameter: ", paste(unknown, collapse = ", "),
    call. = FALSE)
  for (field in names(params)) {
    value <- params[[field]]
    if (!is.numeric(value) || is.complex(value) || length(value) != 1L ||
        !is.null(dim(value)) || !is.finite(value)) {
      stop(field, " must be a finite numeric scalar.", call. = FALSE)
    }
  }
  if (params$trigger_rate_mgdl_per_min < 0) {
    stop("trigger_rate_mgdl_per_min must be nonnegative.", call. = FALSE)
  }
  if (params$confirm_rise_mgdl <= 0) stop("confirm_rise_mgdl must be positive.", call. = FALSE)
  if (!params$consecutive_increase_n %in% 1:8) {
    stop("consecutive_increase_n must be a whole number from 1 to 8.", call. = FALSE)
  }
  if (params$blackout_min != 120) stop("blackout_min must be 120.", call. = FALSE)
  if ("confirm_window_min" %in% names(params) && params$confirm_window_min != 60) {
    stop("confirm_window_min must be 60.", call. = FALSE)
  }
  c(params[required], list(confirm_window_min = 60))
}

optimize_detector <- function(cgm, reference_meals) {
  cgm_window <- subset_cgm_to_reference_window(cgm, reference_meals, pad_hours = 6)
  opt <- optimize_params_with_asa24(cgm_window, reference_meals, grid = default_infi_grid(),
    cutoff_hours = 1, parallel = FALSE, return_grid = TRUE)
  if (is.null(opt$best_params)) stop("Detector optimization failed: ", opt$reason, ".", call. = FALSE)
  opt$best_params$confirm_window_min <- 60
  list(best_params = opt$best_params, grid_scores = opt$grid_results, cgm_window = cgm_window)
}

assign_tp_fp_fn <- function(cgm_window, reference_meals, params) {
  detections <- if (is.null(cgm_window)) {
    data.table::data.table(Timestamp = as.POSIXct(character(), tz = "UTC"))
  } else {
    detect_meals(cgm_window, params = params)[, .(Timestamp = t0)]
  }
  # gold_id indexes the aligner's time-sorted references with missing times removed.
  gold <- reference_meals[!is.na(Timestamp), .(meal_id, Timestamp, NetCarbs,
    SFAT = rep(NA_real_, .N), PFAT = rep(NA_real_, .N))][order(Timestamp)]
  aligned <- align_asa24_and_detected_meals(gold, detections, cutoff_hours = 1)
  aligned$gold_table[, detected_Timestamp := as.POSIXct(as.numeric(detected_Timestamp),
    origin = "1970-01-01", tz = "UTC")]
  aligned$detected_table[, gold_Timestamp := as.POSIXct(as.numeric(gold_Timestamp),
    origin = "1970-01-01", tz = "UTC")]

  matches <- aligned$match_pairs
  matches[, `:=`(
    meal_id = gold$meal_id[gold_id],
    gold_Timestamp = aligned$gold_table$Timestamp[gold_id],
    detected_Timestamp = aligned$detected_table$Timestamp[detected_id]
  )]
  aligned$match_pairs <- NULL
  scored <- score_meals(detections, gold, cutoff_hours = 1)
  counts <- data.table::data.table(
    tp = scored$matches, fp = scored$falsePositives, fn = scored$missedMeals,
    score = if (nrow(gold)) scored$score else NA_real_, n_ref = nrow(gold)
  )
  list(detections = detections, assignments = aligned, matches = matches, counts = counts)
}

.matched_meal_features <- function(cgm, matches, references, id) {
  outcomes <- published_outcomes()
  ref_rows <- match(matches$meal_id, references$meal_id)
  stopifnot(!anyNA(ref_rows))
  minutes <- seq(-30, 240, by = 5)
  windows <- list(baseline = minutes <= 0, post_2h = minutes >= 0 & minutes <= 120,
    post_4h = minutes >= 0, full = rep(TRUE, length(minutes)))

  # Adapt mdr_cgm_window_coverage() to the already snapped grid.
  coverage <- function(observed) {
    do.call(c, lapply(names(windows), function(window) {
      bins <- observed[windows[[window]]]
      expected <- length(bins)
      count <- sum(bins)
      values <- stats::setNames(list(expected, count, 100 * count / expected, count == expected),
        paste0("cgm_", c("expected_", "observed_", "coverage_", "complete_"),
          window, c("_n", "_n", "_pct", "")))
      if (window %in% c("post_2h", "post_4h")) {
        values[[paste0("cgm_expected_", window, "_pairs_n")]] <- expected - 1L
        values[[paste0("cgm_observed_", window, "_pairs_n")]] <- sum(bins[-expected] & bins[-1L])
      }
      values
    }))
  }

  utc_na <- cgm$Timestamp[NA_integer_]
  template <- c(stats::setNames(as.list(rep(NA_real_, length(outcomes))), outcomes),
    list(g_half = NA_real_, half_recovery_Timestamp = utc_na,
      delta_2h_reading_Timestamp = utc_na, delta_2h_reading_offset_min = NA_real_),
    coverage(rep(FALSE, length(minutes))))
  n <- nrow(matches)
  features <- cbind(data.table::data.table(GlucoseID = rep(id, n)), matches,
    references[ref_rows, .(NetCarbs, in_30_90_subset)],
    data.table::as.data.table(lapply(template, rep, times = n)))

  for (i in seq_len(n)) {
    onset <- matches$detected_Timestamp[i]
    response <- meal_response(cgm, onset)
    grid <- onset + minutes * 60
    observed <- is.finite(cgm$GlucoseValue[match(grid, cgm$Timestamp)])
    post_observed <- which(windows$post_4h & observed)
    nearest <- post_observed[which.min(abs(minutes[post_observed] - 120))][1L]
    values <- c(as.list(response[, ..outcomes]), list(
      g_half = response$g_baseline + response$delta_peak / 2,
      half_recovery_Timestamp = onset + (response$t_to_peak_min + response$peak_to_half_min) * 60,
      delta_2h_reading_Timestamp = grid[nearest],
      delta_2h_reading_offset_min = minutes[nearest] - 120
    ), coverage(observed))
    data.table::set(features, i = i, j = names(values), value = values)
  }
  for (outcome in outcomes) {
    data.table::set(features, j = paste0(outcome, "_available"),
      value = is.finite(features[[outcome]]))
  }
  features
}

run_participant <- function(cgm_path, meals_path, meal_mode, params = NULL) {
  if (missing(meal_mode) || !is.character(meal_mode) || length(meal_mode) != 1L ||
      !meal_mode %in% c("nutrients", "times_only")) {
    stop("Specify meal_mode as 'nutrients' or 'times_only'.", call. = FALSE)
  }
  if (!is.null(params)) params <- .validate_fixed_detector_params(params)
  cgm <- read_cgm_csv(cgm_path)
  meals <- read_meals_csv(meals_path, mode = meal_mode)
  ids <- unique(c(attr(cgm, "participant_id"), attr(meals, "participant_id")))
  if (length(ids) > 1L) {
    stop("Conflicting participant_id values: CGM '", ids[1L], "', meals '", ids[2L], "'.",
      call. = FALSE)
  }
  id <- if (length(ids)) ids[1L] else "participant"
  meals[, GlucoseID := id]
  prepared <- prepare_reference_meals(meals, meal_mode, cgm)

  notice <- NULL
  if (meal_mode == "times_only") {
    notice <- paste("Times-only meals do not use carbohydrate amounts;",
      "the resulting reference definition differs from the manuscript.")
    message(notice)
  }

  references <- prepared$references
  cgm_window <- grid_scores <- reason <- NULL
  if (!nrow(references)) {
    reason <- "no_eligible_reference_meals"
  } else if (is.null(params)) {
    opt <- optimize_detector(cgm, references)
    params <- opt$best_params
    cgm_window <- opt$cgm_window
    grid_scores <- opt$grid_scores
  } else {
    cgm_window <- subset_cgm_to_reference_window(cgm, references, pad_hours = 6)
  }

  matched <- assign_tp_fp_fn(cgm_window, references, params)
  c(list(
    participant_id = id, meal_mode = meal_mode, notice = notice, reason = reason,
    import_reports = list(cgm = attr(cgm, "import_report"), meals = attr(meals, "import_report")),
    cgm = cgm, cgm_window = cgm_window, meal_items = meals,
    params = params, grid_scores = grid_scores
  ), prepared, matched, list(
    meal_features = .matched_meal_features(cgm, matched$matches, references, id)
  ))
}
