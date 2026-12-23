# Checks for the bundled synthetic example at fixed detector settings.
check_synthetic_example <- function() {
  example_dir <- file.path('data', 'example')
  files <- c('synthetic_cgm.csv', 'synthetic_meals_nutrients.csv', 'synthetic_meals_times_only.csv')
  bundled <- file.path(example_dir, files)
  stopifnot(all(file.exists(bundled)))

  out_dir <- tempfile('synthetic-example-')
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  written <- make_synthetic_example(out_dir)
  for (k in seq_along(files)) {
    expect_fixture(paste('Generator reproduces', files[k]), out_dir,
      readLines(bundled[k]), readLines(written[k]))
  }
  refused <- tryCatch({ make_synthetic_example(out_dir); FALSE }, error = function(e) TRUE)
  expect_fixture('Generator refuses to overwrite', out_dir, TRUE, refused)

  nutrient_lines <- readLines(bundled[2L])
  times_lines <- readLines(bundled[3L])
  expect_fixture('Times-only file has only a timestamp column', bundled[3L],
    'timestamp', times_lines[1L])
  expect_fixture('Both meal files list the same times in the same order', bundled[2:3],
    sub(',.*$', '', nutrient_lines[-1L]), times_lines[-1L])

  scenarios <- data.table::fread(file.path('tests', 'synthetic_example_scenarios.csv'),
    colClasses = 'character', na.strings = NULL)
  plan <- synthetic_example_plan()
  expect_fixture('Scenario response starts follow the generator plan', 'response_start',
    format(plan$responses$start, '%Y-%m-%d %H:%M', tz = 'UTC'),
    scenarios[nzchar(response_start), response_start])

  params <- list(trigger_rate_mgdl_per_min = 0.55, confirm_rise_mgdl = 25.8,
    consecutive_increase_n = 3, blackout_min = 120)
  as_utc <- function(x) as.POSIXct(x, format = '%Y-%m-%d %H:%M', tz = 'UTC')
  runs <- list(
    nutrients = run_participant(bundled[1L], bundled[2L], 'nutrients', params),
    times_only = suppressMessages(run_participant(bundled[1L], bundled[3L], 'times_only', params))
  )

  for (mode in names(runs)) {
    run <- runs[[mode]]
    status_col <- paste0(mode, '_status')
    reported <- scenarios[nzchar(reported_time)]
    episodes <- rbind(run$references, run$excluded_references)[order(Timestamp)]
    expect_fixture(paste(mode, 'reference episodes follow the scenario table'), mode,
      list(as_utc(reported$reported_time), reported$input_rows),
      list(episodes$Timestamp, vapply(episodes$input_rows, paste, '', collapse = ';')))

    status <- ifelse(episodes$reference_eligible,
      ifelse(episodes$meal_id %in% run$matches$meal_id, 'TP', 'FN'), 'excluded')
    expect_fixture(paste(mode, 'reference statuses'), mode, reported[[status_col]], status)

    tp <- reported[[status_col]] == 'TP'
    onset <- run$matches$detected_Timestamp[match(episodes$meal_id[tp], run$matches$meal_id)]
    expect_fixture(paste(mode, 'matched onsets equal planned response starts'), mode,
      as_utc(reported$response_start[tp]), onset)

    unreported <- scenarios[!nzchar(reported_time)]
    false_positive <- run$detections$Timestamp[
      !run$detections$Timestamp %in% run$matches$detected_Timestamp]
    expect_fixture(paste(mode, 'false positives equal planned unreported rises'), mode,
      as_utc(unreported[get(status_col) == 'FP', response_start]), false_positive)

    expected_counts <- as.numeric(c(sum(tp), sum(scenarios[[status_col]] == 'FP'),
      sum(reported[[status_col]] == 'FN'), sum(reported[[status_col]] != 'excluded')))
    expect_fixture(paste(mode, 'TP, FP, FN and reference counts'), mode, expected_counts,
      as.numeric(unlist(run$counts[, .(tp, fp, fn, n_ref)])))

    reasons <- run$excluded_references[order(Timestamp), eligibility_reason]
    expected_reasons <- if (mode == 'nutrients') {
      c('below_15_g_net_carbohydrate', 'outside_cgm_grid')
    } else {
      'outside_cgm_grid'
    }
    expect_fixture(paste(mode, 'exclusion reasons'), mode, expected_reasons, reasons)
  }

  nutrients <- runs$nutrients
  episodes <- rbind(nutrients$references, nutrients$excluded_references)[order(Timestamp)]
  expect_fixture('Nutrient episodes carry the planned net carbohydrate', 'nutrients',
    as.numeric(scenarios[nzchar(reported_time), net_carbohydrate_g]), episodes$NetCarbs)

  times <- runs$times_only
  expect_fixture('Times-only meals carry no nutrient values', 'times_only', TRUE,
    all(is.na(times$meal_items$CARB)) && all(is.na(times$meal_items$FIBE)) &&
      all(is.na(unlist(rbind(times$references, times$excluded_references)[,
        .(NetCarbs, carbohydrate_eligible, in_30_90_subset)]))))

  shared <- setdiff(names(nutrients$meal_features),
    c('gold_id', 'detected_id', 'NetCarbs', 'in_30_90_subset'))
  times_features <- times$meal_features[meal_id %in% nutrients$meal_features$meal_id]
  expect_fixture('Matched features agree across meal modes', 'meal_features',
    nutrients$meal_features[, ..shared], times_features[, ..shared])

  features <- nutrients$meal_features
  at <- function(reported_time) features[gold_Timestamp == as_utc(reported_time)]
  outcomes <- published_outcomes()
  check_feature <- function(case, reported_time, columns, expected) {
    expect_fixture(case, reported_time, expected, unname(as.list(at(reported_time)[, ..columns])))
  }
  check_feature('Baseline gap leaves three baseline readings', '2001-01-02 07:15',
    c('cgm_expected_baseline_n', 'cgm_observed_baseline_n'), list(7L, 3L))
  check_feature('Gap near +120 minutes uses the earlier tied reading', '2001-01-04 13:00',
    c('delta_2h_reading_offset_min', 'cgm_observed_post_4h_n', 'cgm_complete_post_4h'),
    list(-15, 44L, FALSE))
  check_feature('No half-recovery leaves recovery features missing', '2001-01-04 19:15',
    c('peak_to_half_min_available', 'slope_down_mgdl_per_min_available',
      't_back_to_baseline_min_available', 'delta_2h_available'),
    list(FALSE, FALSE, FALSE, TRUE))
  check_feature('Half-recovery without return to baseline', '2001-01-05 13:30',
    c('peak_to_half_min_available', 't_back_to_baseline_min_available'), list(TRUE, FALSE))
  check_feature('Record end truncates follow-up', '2001-01-07 22:30',
    c('cgm_observed_post_4h_n', 'cgm_complete_post_4h'), list(17L, FALSE))

  outside_subset <- as_utc(c('2001-01-02 12:00', '2001-01-02 19:00', '2001-01-05 10:00'))
  expect_fixture('Subset flag excludes 24, 22 and 100 g meals', 'in_30_90_subset',
    !features$gold_Timestamp %in% outside_subset, features$in_30_90_subset)

  partial <- as_utc(c('2001-01-04 19:15', '2001-01-05 13:30', '2001-01-07 22:30'))
  available <- as.matrix(features[!gold_Timestamp %in% partial,
    paste0(outcomes, '_available'), with = FALSE])
  expect_fixture('Other matched meals have all published features', 'available',
    TRUE, all(available))

  scratch <- tempfile('synthetic-missing-path-')
  stopifnot(dir.create(scratch))
  old_wd <- getwd()
  on.exit({
    setwd(old_wd)
    unlink(scratch, recursive = TRUE)
  }, add = TRUE)
  setwd(scratch)

  sentinel_path <- file.path('NA', files[1L])
  sentinel <- charToRaw('keep this file unchanged')
  list_entries <- function() {
    list.files(all.files = TRUE, no.. = TRUE, recursive = TRUE, include.dirs = TRUE)
  }
  for (na_folder_exists in c(FALSE, TRUE)) {
    if (na_folder_exists) {
      stopifnot(dir.create('NA'))
      writeBin(sentinel, sentinel_path)
    }
    before <- list_entries()
    for (overwrite in c(FALSE, TRUE)) {
      case <- list(na_folder_exists = na_folder_exists, overwrite = overwrite)
      result <- tryCatch(make_synthetic_example(NA_character_, overwrite = overwrite),
        error = conditionMessage)
      expect_fixture('Generator rejects a missing output path', case,
        'Supply out_dir, the folder for the three example CSV files.', result)
      expect_fixture('Missing output path leaves directory entries unchanged', case,
        before, list_entries())
      if (na_folder_exists) {
        expect_fixture('Missing output path preserves the sentinel', case, sentinel,
          readBin(sentinel_path, 'raw', n = file.size(sentinel_path)))
      }
    }
  }
  make_synthetic_example('NA', overwrite = TRUE)
  expect_fixture('Literal NA is a valid output folder', 'NA', files, list.files('NA'))
}
