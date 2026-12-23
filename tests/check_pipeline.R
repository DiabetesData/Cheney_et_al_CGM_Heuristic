check_participant_pipeline <- function(t) {
  cgm_path <- tempfile(fileext = ".csv")
  meals_path <- tempfile(fileext = ".csv")
  on.exit(unlink(c(cgm_path, meals_path)))
  clock <- function(seconds) format(t + seconds, "%Y-%m-%d %H:%M:%S", tz = "UTC")
  write_cgm <- function(seconds, glucose, id = NULL) {
    x <- data.frame(timestamp = clock(seconds), glucose_mgdl = glucose)
    if (!is.null(id)) x$participant_id <- id
    write.csv(x, cgm_path, row.names = FALSE)
  }
  write_times <- function(seconds) writeLines(c("timestamp", clock(seconds)), meals_path)
  check <- function(case, input, expected, observed) {
    expect_fixture(case, c(list(start_utc = clock(0)), input), expected, observed)
  }
  check_utc <- function(case, input, result) {
    utc <- function(x) inherits(x, "POSIXct") && identical(attr(x, "tzone"), "UTC")
    tables <- c("cgm", "references", "excluded_references", "detections")
    if (!is.null(result$cgm_window)) tables <- c(tables, "cgm_window")
    a <- result$assignments
    timestamps <- c(setNames(lapply(tables, function(name) utc(result[[name]]$Timestamp)), tables),
      list(match_gold = utc(result$matches$gold_Timestamp),
        match_detected = utc(result$matches$detected_Timestamp),
        gold = utc(a$gold_table$Timestamp), detected = utc(a$detected_table$Timestamp),
        forward = utc(a$gold_table$detected_Timestamp), reverse = utc(a$detected_table$gold_Timestamp),
        combined_gold = utc(a$combined$gold_Timestamp),
        combined_detected = utc(a$combined$detected_Timestamp)))
    check(case, input, lapply(timestamps, function(x) TRUE), timestamps)
  }
  fixed <- list(trigger_rate_mgdl_per_min = 0.55, confirm_rise_mgdl = 25.8,
    consecutive_increase_n = 3L, blackout_min = 120)
  meal_sec <- c(7200, 0, -3601, 0, 3600, 7201, 10802, 18000, 23400, 28800, 32401)
  carb <- c(5, 4, 21, 5, 4, 32, 31, 15, 91, 92, 25)
  fiber <- c(1, 1, 1, 1, 0, 2, 1, 1, 0, 2, 1)
  write_cgm(c(120, 28740), 100, "001")
  items <- data.frame(timestamp = clock(meal_sec), carbohydrate_g = carb,
    fiber_g = fiber, participant_id = "001")
  write.csv(items, meals_path, row.names = FALSE)
  input <- list(meal_seconds = meal_sec, carbohydrate = carb, fiber = fiber,
    cgm_seconds = c(120, 28740), glucose = c(100, 100), id = "001", params = fixed)
  nutrients <- run_participant(cgm_path, meals_path, "nutrients", fixed)
  ref <- nutrients$references
  excluded <- nutrients$excluded_references
  check("Nutrient clustering, input-row links, and eligibility on the snapped grid", input,
    list(time = t + c(0, 7201, 10802, 23400, 28800), carb = c(18, 32, 31, 91, 92),
      fiber = c(3, 2, 1, 0, 2), net = c(15, 30, 30, 91, 90),
      rows = list(c(1L, 2L, 4L, 5L), 6L, 7L, 9L, 10L),
      subset = c(FALSE, TRUE, TRUE, FALSE, TRUE), eligible = rep(TRUE, 5),
      excluded_time = t + c(-3601, 18000, 32401), excluded_rows = list(3L, 8L, 11L),
      excluded_nutrient_eligible = c(TRUE, FALSE, TRUE),
      reasons = c("outside_cgm_grid", "below_15_g_net_carbohydrate", "outside_cgm_grid")),
    list(time = ref$Timestamp, carb = ref$CARB, fiber = ref$FIBE, net = ref$NetCarbs,
      rows = ref$input_rows, subset = ref$in_30_90_subset, eligible = ref$reference_eligible,
      excluded_time = excluded$Timestamp, excluded_rows = excluded$input_rows,
      excluded_nutrient_eligible = excluded$carbohydrate_eligible,
      reasons = excluded$eligibility_reason))
  diet <- data.table(GlucoseID = "001", datetime = t + meal_sec, CARB = carb, FIBE = fiber,
    Occ_No = "", Occ_Name = "", Occ_Name_text = "", Occ_Time = "", Food_Description = "",
    KCAL = NA_real_, PROT = NA_real_, TFAT = NA_real_, SFAT = NA_real_, SUGR = NA_real_)
  study <- prepare_asa24_meals(diet)[meal_time >= t & meal_time <= t + 28800]
  check("Scored nutrient meals agree with direct ASA24 preparation", input,
    as.list(study[, .(Timestamp = meal_time, CARB, FIBE, NetCarbs)]),
    as.list(ref[, .(Timestamp, CARB, FIBE, NetCarbs)]))
  check("No detections keeps every FN, even at the last missing grid bin", input,
    list(id = "001", cgm_report = list(raw_rows = 2L, duplicate_rows_collapsed = 0L,
        invalid_or_missing_readings = 0L, output_bins = 97L, missing_bins = 95L),
      meals_report = list(raw_rows = 11L, mode = "nutrients", participant_id = "001"),
      last_glucose = NA_real_, params = c(fixed, list(confirm_window_min = 60)), grid = NULL,
      counts = list(tp = 0L, fp = 0L, fn = 5L, score = -1, n_ref = 5L),
      status = rep("FN", 5), onset = t[rep(NA_integer_, 5)], detections = t[0]),
    list(id = nutrients$participant_id, cgm_report = nutrients$import_reports$cgm,
      meals_report = nutrients$import_reports$meals, last_glucose = tail(nutrients$cgm$GlucoseValue, 1),
      params = nutrients$params, grid = nutrients$grid_scores, counts = as.list(nutrients$counts),
      status = nutrients$assignments$gold_table$status,
      onset = nutrients$assignments$gold_table$detected_Timestamp,
      detections = nutrients$detections$Timestamp))
  check_utc("No detections keeps typed UTC timestamps", input, nutrients)

  items$participant_id <- "1"
  write.csv(items, meals_path, row.names = FALSE)
  error <- function(expr) tryCatch({ force(expr); "<no error>" }, error = conditionMessage)
  check("IDs are compared as text, not as numbers", list(cgm_id = "001", meals_id = "1"),
    "Conflicting participant_id values: CGM '001', meals '1'.",
    error(run_participant(cgm_path, meals_path, "nutrients", fixed)))

  write_times(meal_sec)
  times <- suppressMessages(run_participant(cgm_path, meals_path, "times_only", fixed))
  both <- rbind(times$references, times$excluded_references)[order(meal_id)]
  check("Times-only uses the same clustering but does not apply carbohydrate thresholds",
    list(meal_seconds = meal_sec, cgm_seconds = c(120, 28740), cgm_id = "001", params = fixed),
    list(id = "001", rows = list(3L, c(1L, 2L, 4L, 5L), 6L, 7L, 8L, 9L, 10L, 11L),
      times = t + sort(c(-3601, 0, 7201, 10802, 18000, 23400, 28800, 32401)),
      included = c(FALSE, rep(TRUE, 6), FALSE),
      carb = rep(NA_real_, 8), fiber = rep(NA_real_, 8), net = rep(NA_real_, 8),
      carb_eligible = rep(NA, 8), subset = rep(NA, 8)),
    list(id = times$participant_id, rows = both$input_rows, times = both$Timestamp,
      included = both$reference_eligible, carb = both$CARB, fiber = both$FIBE, net = both$NetCarbs,
      carb_eligible = both$carbohydrate_eligible, subset = both$in_30_90_subset))

  write.csv(data.frame(timestamp = clock(c(0, 28801)), carbohydrate_g = c(14, 20), fiber_g = 0),
    meals_path, row.names = FALSE)
  none <- run_participant(cgm_path, meals_path, "nutrients")
  input_none <- list(meal_seconds = c(0, 28801), carbohydrate = c(14, 20), fiber = c(0, 0),
    cgm_seconds = c(120, 28740), glucose = c(100, 100))
  check("All meals excluded skips optimization and does not invent a window or assignments",
    input_none, list(reason = "no_eligible_reference_meals", grid = NULL, window = NULL,
      params = NULL, counts = list(tp = 0L, fp = 0L, fn = 0L, score = NA_real_, n_ref = 0L),
      excluded = c("below_15_g_net_carbohydrate", "outside_cgm_grid"), rows = rep(0L, 5)),
    list(reason = none$reason, grid = none$grid_scores, window = none$cgm_window, params = none$params,
      counts = as.list(none$counts), excluded = none$excluded_references$eligibility_reason,
      rows = unname(vapply(c(none[c("detections", "matches")], none$assignments), nrow, integer(1)))))
  check_utc("No eligible reference meals keeps typed UTC timestamps", input_none, none)

  invalid <- list(list(consecutive_increase_n = 1.5), list(consecutive_increase_n = 0),
    list(consecutive_increase_n = 9), list(blackout_min = 115), list(confirm_window_min = 30),
    list(trigger_rate_mgdl_per_min = -0.01), list(trigger_rate_mgdl_per_min = Inf),
    list(confirm_rise_mgdl = 0), list(confirm_rise_mgdl = NULL))
  errors <- c(rep("consecutive_increase_n must be a whole number from 1 to 8.", 3),
    "blackout_min must be 120.", "confirm_window_min must be 60.",
    "trigger_rate_mgdl_per_min must be nonnegative.",
    "trigger_rate_mgdl_per_min must be a finite numeric scalar.",
    "confirm_rise_mgdl must be positive.",
    paste("params must be a named list with exactly one value for each of:",
      "trigger_rate_mgdl_per_min, confirm_rise_mgdl, consecutive_increase_n, blackout_min."))
  for (i in seq_along(invalid)) {
    params <- utils::modifyList(fixed, invalid[[i]])
    check("Invalid fixed settings are rejected even with no eligible references",
      c(input_none, list(params = params)), errors[i],
      error(run_participant(cgm_path, meals_path, "nutrients", params)))
  }

  minute <- seq(-370, 915, by = 5)
  spikes <- c(-360, 65, 305, 575, 905)
  write_cgm(minute * 60, ifelse(minute %in% spikes, 125, 100))
  reference_sec <- c(0, 21601, 32400)
  write_times(reference_sec)
  input_opt <- list(cgm_minutes = c(-370, 915), step_min = 5, glucose = 100,
    spike_minutes_at_125 = spikes, reference_seconds = reference_sec, ids = NULL)
  notice <- NULL
  opt <- withCallingHandlers(run_participant(cgm_path, meals_path, "times_only"),
    message = function(m) {
      notice <<- trimws(conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  replay <- suppressMessages(run_participant(cgm_path, meals_path, "times_only", opt$params))
  check("Default 800-row optimization, tie order, and padded detection range", input_opt,
    list(id = "participant", grid_rows = 800L, first_grid_score = -0.5,
      params = list(trigger_rate_mgdl_per_min = 0, confirm_rise_mgdl = 10,
        consecutive_increase_n = 1L, blackout_min = 120, confirm_window_min = 60),
      full = t + c(-370, 915) * 60, window = t + c(-360, 900) * 60,
      notice = "Times-only meals do not use carbohydrate amounts; the resulting reference definition differs from the manuscript."),
    list(id = opt$participant_id, grid_rows = nrow(opt$grid_scores),
      first_grid_score = opt$grid_scores$score[1], params = opt$params, full = range(opt$cgm$Timestamp),
      window = range(opt$cgm_window$Timestamp), notice = notice))
  check("Padded detection yields TP at 60 minutes and FP at 60 minutes plus a second", input_opt,
    list(counts = list(tp = 2L, fp = 1L, fn = 1L, score = -0.5, n_ref = 3L),
      onsets = t + c(60, 300, 570) * 60, reference_status = c("TP", "FN", "TP"),
      detection_status = c("TP", "FP", "TP"), reference_links = t + c(0, NA, 32400),
      onset_links = t + c(60, NA, 570) * 60,
      matched = list(gold_id = c(1L, 3L), detected_id = c(1L, 3L), time_diff_sec = c(3600, 1800),
        meal_id = c(1L, 3L), gold_Timestamp = t + c(0, 32400),
        detected_Timestamp = t + c(60, 570) * 60)),
    list(counts = as.list(opt$counts), onsets = opt$detections$Timestamp,
      reference_status = opt$assignments$gold_table$status,
      detection_status = opt$assignments$detected_table$status,
      reference_links = opt$assignments$detected_table$gold_Timestamp,
      onset_links = opt$assignments$gold_table$detected_Timestamp,
      matched = as.list(opt$matches)))
  check("Detecting on the full CGM would introduce two false positives", input_opt,
    list(tp = 2L, fp = 3L, fn = 1L, score = (0.5 - 4) / 3, n_ref = 3L),
    as.list(assign_tp_fp_fn(opt$cgm, opt$references, opt$params)$counts))
  reversed <- opt$references[3:1]
  reversed[, meal_id := c(8L, 5L, 3L)]
  rematched <- assign_tp_fp_fn(opt$cgm_window, reversed, opt$params)
  check("Meal IDs follow their reference times even when input order is reversed",
    list(reference_seconds = rev(reference_sec), meal_id = c(8L, 5L, 3L)),
    list(ids = c(3L, 8L), times = t + c(0, 32400), original_ids = c(8L, 5L, 3L)),
    list(ids = rematched$matches$meal_id, times = rematched$matches$gold_Timestamp,
      original_ids = reversed$meal_id))
  columns <- function(x) if (is.data.table(x)) as.list(x) else lapply(x, as.list)
  for (field in c("cgm_window", "detections", "counts", "matches", "assignments")) {
    check(paste("Optimized parameters replay identically:", field), input_opt,
      columns(opt[[field]]), columns(replay[[field]]))
  }
  check_utc("Mixed TP/FP/FN keeps UTC timestamps in both directions", input_opt, opt)

  features <- opt$meal_features
  check("Optimized features retain only the matched times-only episodes", input_opt,
    list(matches = as.list(opt$matches), ids = rep("participant", 2),
      net = rep(NA_real_, 2), subset = rep(NA, 2)),
    list(matches = as.list(features[, names(opt$matches), with = FALSE]), ids = features$GlucoseID,
      net = features$NetCarbs, subset = features$in_30_90_subset))
  check("Fixed replay keeps every feature and diagnostic", input_opt,
    as.list(features), as.list(replay$meal_features))
  complete <- c("cgm_complete_baseline", "cgm_complete_post_2h",
    "cgm_complete_post_4h", "cgm_complete_full")
  check("Full observations fill all four coverage windows", input_opt,
    setNames(rep(list(c(TRUE, TRUE)), 4), complete),
    as.list(features[, ..complete]))
  for (empty in list(nutrients, none)) {
    check("No matches preserves the feature column types and UTC attributes", input_opt,
      as.list(features[0L]), as.list(empty$meal_features))
  }

  nutrient_times <- c(-7200, reference_sec)
  net <- c(14, 30, 14, 95)
  write.csv(data.frame(timestamp = clock(nutrient_times), carbohydrate_g = net, fiber_g = 0,
    participant_id = "001"), meals_path, row.names = FALSE)
  ref_input <- c(input_opt, list(nutrient_seconds = nutrient_times, net_carbs = net,
    meals_id = "001", params = opt$params))
  fixed_nutrients <- run_participant(cgm_path, meals_path, "nutrients", opt$params)
  features <- fixed_nutrients$meal_features
  check("Nutrient features link by episode ID without filtering the analytic subset", ref_input,
    list(score = -0.25, GlucoseID = rep("001", 2), meal_id = c(2L, 4L),
      gold_id = 1:2, detected_id = c(1L, 3L), time_diff_sec = c(3600, 1800),
      gold_Timestamp = t + c(0, 32400), detected_Timestamp = t + c(60, 570) * 60,
      NetCarbs = c(30, 95), in_30_90_subset = c(TRUE, FALSE)),
    c(list(score = fixed_nutrients$counts$score),
      as.list(features[, .(GlucoseID, meal_id, gold_id, detected_id, time_diff_sec,
        gold_Timestamp, detected_Timestamp, NetCarbs, in_30_90_subset)])))

  boundary_seconds <- c(0, 4200, 8400, 8700, 12600, 16800, 21000)
  boundary_carb <- c("16.4", "32.3", "0.3", "89.9", "16", "31", "91")
  boundary_fiber <- c("1.4", "2.3", "0.1", "0.1", "1", "1", "1")
  write_cgm(c(0, 21000), c(100, 100))
  writeLines(c("timestamp,carbohydrate_g,fiber_g",
    paste(clock(boundary_seconds), boundary_carb, boundary_fiber, sep = ",")), meals_path)
  boundary_run <- run_participant(cgm_path, meals_path, "nutrients", fixed)
  boundary_refs <- rbind(boundary_run$references, boundary_run$excluded_references,
    fill = TRUE)[order(meal_id)]
  check("Stored decimal net-carbohydrate boundaries and inclusive integer controls",
    list(seconds = boundary_seconds, carbohydrate = boundary_carb, fiber = boundary_fiber),
    list(rows = list(1L, 2L, c(3L, 4L), 5L, 6L, 7L),
      net = c(14.999999999999998, 29.999999999999996, 90.000000000000014, 15, 30, 90),
      eligible = c(FALSE, TRUE, TRUE, TRUE, TRUE, TRUE),
      subset = c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE),
      reasons = c("below_15_g_net_carbohydrate", rep("included", 5))),
    list(rows = boundary_refs$input_rows, net = boundary_refs$NetCarbs,
      eligible = boundary_refs$carbohydrate_eligible,
      subset = boundary_refs$in_30_90_subset,
      reasons = boundary_refs$eligibility_reason))

  row_cases <- list(
    two_rows = list(seconds = c(0, 300), glucose = c(100, 120), reference = 0,
      detections = numeric(), counts = list(tp = 0L, fp = 0L, fn = 1L, score = -1, n_ref = 1L)),
    third_row_missing = list(seconds = c(0, 300, 600), glucose = c(100, 120, NA_real_),
      reference = 0, detections = 0, counts = list(tp = 1L, fp = 0L, fn = 0L, score = 1, n_ref = 1L)),
    missing_row_before_readings = list(seconds = c(0, 300, 600),
      glucose = c(NA_real_, 100, 120), reference = 300, detections = 300,
      counts = list(tp = 1L, fp = 0L, fn = 0L, score = 1, n_ref = 1L)))
  row_params <- list(trigger_rate_mgdl_per_min = 1, confirm_rise_mgdl = 20,
    consecutive_increase_n = 1L, blackout_min = 120, confirm_window_min = 60)
  for (mode in c("nutrients", "times_only")) {
    for (case_name in names(row_cases)) {
      case <- row_cases[[case_name]]
      write_cgm(case$seconds, case$glucose)
      if (mode == "nutrients") {
        write.csv(data.frame(timestamp = clock(case$reference),
          carbohydrate_g = 30, fiber_g = 0), meals_path, row.names = FALSE)
      } else {
        write_times(case$reference)
      }
      result <- suppressMessages(run_participant(cgm_path, meals_path, mode, row_params))
      flags <- if (mode == "nutrients") list(eligible = TRUE, subset = TRUE) else
        list(eligible = NA, subset = NA)
      check(paste("Three-row window prerequisite:", mode, case_name),
        list(mode = mode, seconds = case$seconds, glucose = case$glucose,
          reference = case$reference, params = row_params),
        c(list(grid_seconds = case$seconds, grid_glucose = case$glucose,
            detections = case$detections, counts = case$counts, params = row_params), flags),
        c(list(grid_seconds = as.numeric(result$cgm_window$Timestamp) - as.numeric(t),
            grid_glucose = result$cgm_window$GlucoseValue,
            detections = as.numeric(result$detections$Timestamp) - as.numeric(t),
            counts = as.list(result$counts), params = result$params,
            eligible = result$references$carbohydrate_eligible,
            subset = result$references$in_30_90_subset)))
    }
  }
}

check_response_features <- function(t) {
  cgm_path <- tempfile(fileext = ".csv")
  meals_path <- tempfile(fileext = ".csv")
  on.exit(unlink(c(cgm_path, meals_path)))
  clock <- function(minutes) format(t + minutes * 60, "%Y-%m-%d %H:%M:%S", tz = "UTC")
  writeLines(c("timestamp", clock(2)), meals_path)
  params <- list(trigger_rate_mgdl_per_min = 1, confirm_rise_mgdl = 20,
    consecutive_increase_n = 1L, blackout_min = 120)
  outcomes <- published_outcomes()
  flags <- paste0(outcomes, "_available")
  windows <- c("baseline", "post_2h", "post_4h", "full")
  expected_bins <- c(7L, 25L, 49L, 55L)
  utc_na <- t[NA_integer_]
  check_trace <- function(case, glucose, expected, nearest, g_half, half,
      observed_bins, pairs, minutes = (seq_along(glucose) - 1) * 5) {
    input <- list(minutes = minutes, glucose = glucose, reference_min = 2, params = params)
    write.csv(data.frame(timestamp = clock(minutes), glucose_mgdl = glucose),
      cgm_path, row.names = FALSE)
    result <- suppressMessages(run_participant(cgm_path, meals_path, "times_only", params))
    x <- result$meal_features
    actual <- unlist(x[, ..outcomes], use.names = FALSE)
    valid <- !is.na(expected)
    expect_fixture(paste(case, "NA pattern"), input, !valid, is.na(actual))
    if (any(abs(actual[valid] - expected[valid]) > 1e-10)) {
      expect_fixture(paste(case, "eleven published values"), input,
        setNames(expected, outcomes), setNames(actual, outcomes))
    }
    expect_fixture(paste(case, "availability"), input, valid, unlist(x[, ..flags], use.names = FALSE))
    expect_fixture(paste(case, "detected onset and reading landmarks"), input,
      list(reference = t + 120, detected = t, match_sec = 120, reading = t + nearest * 60,
        offset = nearest - 120, threshold = g_half,
        half = if (is.na(half)) utc_na else t + half * 60),
      list(reference = x$gold_Timestamp, detected = x$detected_Timestamp, match_sec = x$time_diff_sec,
        reading = x$delta_2h_reading_Timestamp, offset = x$delta_2h_reading_offset_min,
        threshold = x$g_half, half = x$half_recovery_Timestamp))
    cols <- function(prefix, suffix) unlist(x[, paste0(prefix, windows, suffix), with = FALSE],
      use.names = FALSE)
    expect_fixture(paste(case, "coverage and observed adjacent pairs"), input,
      list(expected = expected_bins, observed = observed_bins, pct = 100 * observed_bins / expected_bins,
        complete = observed_bins == expected_bins, expected_pairs = c(24L, 48L), pairs = pairs),
      list(expected = cols("cgm_expected_", "_n"), observed = cols("cgm_observed_", "_n"),
        pct = cols("cgm_coverage_", "_pct"), complete = cols("cgm_complete_", ""),
        expected_pairs = c(x$cgm_expected_post_2h_pairs_n, x$cgm_expected_post_4h_pairs_n),
        pairs = c(x$cgm_observed_post_2h_pairs_n, x$cgm_observed_post_4h_pairs_n)))
  }

  check_trace("15-minute record, no half recovery", c(100, 110, 125, 130),
    c(100, 2.1, 15, 130, 30, 30, NA, NA, NA, 250, 250),
    15, 115, NA, c(1L, 4L, 4L, 4L), c(3L, 3L))
  check_trace("Earliest tied peak and observed half recovery", c(100, 110, 130, 150, 150, 130, 125, 100),
    c(100, 3.4, 15, 150, 50, 0, -1.9, 15, 35, 975, 975),
    35, 125, 30, c(1L, 8L, 8L, 8L), c(7L, 7L))
  check_trace("Internal missing bin is not bridged", c(100, 115, 145, NA, 120, 105, 100, 95),
    c(100, 4.5, 10, 145, 45, -5, -2.5, 10, 30, 262.5, 262.5),
    35, 122.5, 20, c(1L, 7L, 7L, 7L), c(5L, 5L))
  check_trace("Nearest 2-hour reading breaks ties earlier", c(rep(100, 7), 130, 125, 140, 130),
    c(100, 6, 5, 130, 30, 25, NA, NA, NA, 75, 75),
    115, 115, NA, c(7L, 3L, 5L, 11L), c(1L, 1L),
    minutes = c(seq(-30, 5, by = 5), 115, 125, 240))
  check_trace("Negative peak excursion meets thresholds without declining",
    c(rep(150, 6), 100, 121, 121, 120),
    c(1000 / 7, 4.2, 5, 121, -153 / 7, -160 / 7, 0, 5, 10, 0, 0),
    15, 1000 / 7 + (121 - 1000 / 7) / 2, 10,
    c(7L, 4L, 4L, 10L), c(3L, 3L), minutes = seq(-30, 15, by = 5))
  check_trace("Zero peak excursion meets thresholds without declining",
    c(rep(124.5, 6), 100, 121, 121, 120),
    c(121, 4.2, 5, 121, 0, -1, 0, 5, 10, 0, 0),
    15, 121, 10, c(7L, 4L, 4L, 10L), c(3L, 3L),
    minutes = seq(-30, 15, by = 5))

  cases <- c(response_gap_cases(), list(
    single_row = list(glucose = 100, expected = c(100, NA, 0, 100, 0, 0, rep(NA, 5))),
    single_observed_rise = list(glucose = c(100, NA_real_, NA_real_, 130, 110), start = -5,
      expected = c(100, NA, 10, 130, 30, 10, -4, 5, NA, 100, 100))))
  response_values <- function(case) {
    minutes <- (seq_along(case$glucose) - 1L) * 5
    if (!is.null(case$start)) minutes <- minutes + case$start
    cgm <- data.table(Timestamp = t + minutes * 60, GlucoseValue = case$glucose)
    unlist(meal_response(cgm, t))
  }
  defaults <- lapply(cases, function(case) with_response_na_action("na.omit", response_values(case)))
  for (action in response_na_actions) {
    with_response_na_action(action, {
      for (name in names(cases)) {
        case <- cases[[name]]
        input <- list(glucose = case$glucose, na.action = action)
        actual <- response_values(case)
        expect_fixture(paste(name, "all eleven features across session settings"), input,
          defaults[[name]], actual)
        expected <- setNames(case$expected, outcomes)
        expect_fixture(paste(name, "feature missingness"), input, is.na(expected), is.na(actual))
        if (any(abs(actual - expected) > 1e-10, na.rm = TRUE)) {
          expect_fixture(paste(name, "hand-calculated features"), input, expected, actual)
        }
      }
    })
  }
}

response_gap_cases <- function() list(
  rising_gap = list(glucose = c(100, 105, NA_real_, 130, 110),
    expected = c(100, 29 / 14, 15, 130, 30, 10, -4, 5, NA, 112.5, 112.5)),
  falling_gap = list(glucose = c(100, 125, 140, NA_real_, 118, 100),
    expected = c(100, 4, 10, 140, 40, 0, -11 / 5, 10, 25, 270, 270)),
  both_gaps = list(glucose = c(100, 110, NA_real_, 160, NA_real_, 135, 120),
    expected = c(100, 29 / 7, 15, 160, 60, 20, -37 / 14, 15, NA, 162.5, 162.5)),
  no_half_recovery = list(glucose = c(100, 120, 120, 115),
    expected = c(100, 4, 5, 120, 20, 15, NA, NA, NA, 237.5, 237.5)))

response_na_actions <- c("na.omit", "na.exclude", "na.fail", "na.pass")

with_response_na_action <- function(action, expr) {
  old <- options(na.action = action)
  on.exit(options(old))
  value <- force(expr)
  stopifnot(identical(getOption("na.action"), action))
  value
}
