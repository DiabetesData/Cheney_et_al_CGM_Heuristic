# Focused synthetic checks; no files containing study data are read.
source('setup.R', local = TRUE)

expect_fixture <- function(case, input, expected, observed) {
  if (!identical(observed, expected)) {
    details <- capture.output(dput(list(input = input, expected = expected, observed = observed)))
    stop(paste(c(case, details), collapse = '\n'), call. = FALSE)
  }
}

check_study_boundaries <- function(t) {
  check_detection <- function(case, glucose, n, onset, minimum_rise) {
    minutes <- (seq_along(glucose) - 1) * 5
    params <- list(trigger_rate_mgdl_per_min = 1, consecutive_increase_n = n,
      confirm_rise_mgdl = 20, confirm_window_min = 60, blackout_min = 120)
    result <- detect_meals(data.table(Timestamp = t + minutes * 60, GlucoseValue = glucose), params)
    expect_fixture(case,
      list(start_utc = format(t, tz = 'UTC', usetz = TRUE), minutes = minutes,
        glucose_mgdl = glucose, params = params),
      list(onset_min = onset, minimum_rise_min = minimum_rise),
      list(onset_min = as.numeric(difftime(result$t0, t, units = 'mins')),
        minimum_rise_min = as.numeric(difftime(result$t_confirm, t, units = 'mins'))))
  }

  flat <- c(100, 105, 105, 120)
  check_detection('A flat observed second change breaks the sequence',
    flat, 2L, numeric(), numeric())
  check_detection('A missing later change does not break the sequence',
    c(100, 105, NA_real_, 120), 2L, 0, 15)
  check_detection('Minimum rise at 60 minutes after the trigger is included',
    c(100, rep(105, 12), 120), 1L, 0, 65)
  check_detection('Minimum rise 65 minutes after the trigger is excluded',
    c(100, rep(105, 13), 120), 1L, numeric(), numeric())
  check_detection('Blackout can allow a second onset 115 minutes later',
    c(100, 120, rep(100, 22), 120, 100), 1L, c(0, 115), c(5, 120))
  check_detection('Blackout still blocks the interval ending at 115 minutes',
    c(100, 120, rep(100, 21), 120, 100), 1L, 0, 5)
  check_detection('Sequence length one does not test the following flat change',
    flat, 1L, 0, 15)
  check_detection('A missing first change cannot trigger a detection',
    c(100, NA_real_, 120, 120), 1L, numeric(), numeric())

  reference_min <- c(0, 10, 180, 360)
  detected_min <- c(30, 240, 425)
  reference <- data.frame(t0 = t + reference_min * 60)
  detected <- data.frame(t0 = t + detected_min * 60)
  aligned <- align_asa24_and_detected_meals(reference, detected, cutoff_hours = 1)
  score <- score_meals(detected, reference, cutoff_hours = 1)
  expect_fixture('Greedy one-to-one matching with an inclusive 60-minute tolerance',
    list(start_utc = format(t, tz = 'UTC', usetz = TRUE), reference_min = reference_min,
      detected_min = detected_min, cutoff_hours = 1),
    list(pairs = list(gold_id = c(1L, 3L), detected_id = c(1L, 2L),
        time_diff_sec = c(1800, 3600)),
      reference_status = c('TP', 'FN', 'TP', 'FN'),
      detected_status = c('TP', 'TP', 'FP'),
      scoring = list(score = -0.625, matches = 2L, falsePositives = 1L, missedMeals = 2L)),
    list(pairs = as.list(aligned$match_pairs), reference_status = aligned$gold_table$status,
      detected_status = aligned$detected_table$status,
      scoring = score[c('score', 'matches', 'falsePositives', 'missedMeals')]))
}

t <- as.POSIXct('2001-01-01 08:00:00', tz = 'UTC')
check_study_boundaries(t)

cgm <- data.table(Timestamp = t + c(-30, -15, 0, 30, 60, 90, 120, 180, 240) * 60,
  GlucoseValue = c(100, 100, 100, 130, 145, 120, 110, 100, 100))
response <- meal_response(cgm, t)
stopifnot(response$g_baseline == 100, response$g_peak == 145,
  response$t_to_peak_min == 60, response$peak_to_half_min == 30,
  response$delta_2h == 10, response$t_back_to_baseline_min == 180,
  setequal(names(response), published_outcomes()))
expected_slope <- unname(coef(lm(GlucoseValue ~ minutes,
  data = data.frame(minutes = c(60, 90), GlucoseValue = c(145, 120))))[2])
stopifnot(isTRUE(all.equal(response$slope_down_mgdl_per_min, expected_slope)))
unrecovered <- copy(cgm); unrecovered[Timestamp > t + 60 * 60, GlucoseValue := 140]
stopifnot(is.na(meal_response(unrecovered, t)$peak_to_half_min))
stopifnot(nrow(default_infi_grid()) == 800,
  nrow(finer_grid_sensitivity_grid('half')) == 2888,
  nrow(finer_grid_sensitivity_grid('quarter')) == 10952)
score <- score_meals(data.frame(t0 = t + c(0, 3 * 3600)), data.frame(t0 = t + c(0, 3 * 3600)))
stopifnot(score$score == 1, score$matches == 2)
rejected <- try(detect_meals(cgm, list(confirm_window_min = 30), suppress_warnings = TRUE), silent = TRUE)
stopifnot(inherits(rejected, 'try-error'))

set.seed(417)
n <- 60L
s <- analysis_subjects(data.table(GlucoseID = sprintf('SYNTHETIC_%03d', 1:n),
  Diab_status = rep(c('0', '1'), n / 2), n_gold_meals = 4, age4 = runif(n, 35, 80),
  sex = sample(c('1', '2'), n, TRUE), smoking = sample(c('0', '1'), n, TRUE),
  BMI4 = runif(n, 20, 35), PMM_GLUC = rnorm(n, 120, 20), GLUCOSE = rnorm(n, 95, 10)))
m <- data.table(GlucoseID = rep(s$GlucoseID, each = 4), NetCarbs = runif(n * 4, 30, 90))
for (metric in published_outcomes()) set(m, j = metric,
  value = 50 + rep(rnorm(n, 0, 5), each = 4) + .1 * m$NetCarbs + rnorm(n * 4, 0, 2))
result <- primary_models(s, m)
d <- merge(m, s, by = 'GlucoseID'); d[, netcarbs_c := NetCarbs - mean(NetCarbs)]
manual <- lmerTest::lmer(peak_to_half_min ~ dx * netcarbs_c + age4 + sex + smoking + (1 | GlucoseID), data = d)
stopifnot(isTRUE(all.equal(result[metric == 'peak_to_half_min', dx_estimate],
  unname(coef(summary(manual))['dxPrediabetes', 'Estimate']), tolerance = 1e-10)))
for (term in c('dx', 'netcarbs', 'interaction')) stopifnot(isTRUE(all.equal(
  result[[paste0(term, '_p_fdr')]], p.adjust(result[[paste0(term, '_p')]], 'BH'))))
pooled <- mmtt_models(s, m)
stopifnot(nrow(pooled) == 10, all(pooled$n == n),
  isTRUE(all.equal(pooled$p_fdr, p.adjust(pooled$p, 'BH'))))
s[, PMM_GLUC := 140]; s[1L, PMM_GLUC := 141]
stopifnot(reclassify_mmtt(s)$n_reclassified == 1)

expect_error_message <- function(case, expr, pattern) {
  result <- try(eval.parent(substitute(expr)), silent = TRUE)
  stopifnot(inherits(result, "try-error"))
  observed <- paste(result)
  if (!grepl(pattern, observed, fixed = TRUE)) {
    stop(paste0(case, ": expected warning/error containing '", pattern,
      "'; observed: ", observed), call. = FALSE)
  }
}

cgm_file <- tempfile(fileext = ".csv")
write.csv(data.frame(
  participant_id = c("001", "001", "001", "001", "001"),
  timestamp = c("2001-01-01 08:17:00", "2001-01-01 08:02:00",
    "2001-01-01 08:04:10", "2001-01-01 08:07", "2001-01-01 08:02:05"),
  glucose_mgdl = c("130", "100", "110", NA, NA)
), cgm_file, row.names = FALSE)
cgm_read <- read_cgm_csv(cgm_file)
expected_cgm <- c(105, NA_real_, NA_real_, 130, NA_real_)
stopifnot(
  identical(format(cgm_read$Timestamp, "%Y-%m-%d %H:%M:%S", tz = "UTC"),
    c("2001-01-01 08:00:00", "2001-01-01 08:05:00",
      "2001-01-01 08:10:00", "2001-01-01 08:15:00", "2001-01-01 08:20:00")),
  isTRUE(all.equal(cgm_read$GlucoseValue, expected_cgm, tolerance = 1e-10,
    check.attributes = FALSE)),
  identical(attr(cgm_read, "participant_id"), "001"),
  identical(attr(cgm_read, "import_report"),
    list(raw_rows = 5L, duplicate_rows_collapsed = 2L,
      invalid_or_missing_readings = 2L, output_bins = 5L, missing_bins = 3L))
)

text_cgm_file <- tempfile(fileext = ".csv")
write.csv(data.frame(timestamp = c("2001-01-01T08:00:00",
    "2001-01-01T08:05:00", "2001-01-01T08:10:00",
    "2001-01-01T08:15:00"), glucose_mgdl = c("LOW", "120", "HIGH", "")),
  text_cgm_file, row.names = FALSE)
text_cgm <- read_cgm_csv(text_cgm_file)
stopifnot(is.na(text_cgm$GlucoseValue[1]),
  text_cgm$GlucoseValue[2] == 120,
  is.na(text_cgm$GlucoseValue[3]),
  is.na(text_cgm$GlucoseValue[4]),
  attr(text_cgm, "import_report")$invalid_or_missing_readings == 3L)

nutrients_file <- tempfile(fileext = ".csv")
write.csv(data.frame(
  participant_id = c("001", "001"),
  timestamp = c("2001-01-01 08:00", "2001-01-01 08:30"),
  carbohydrate_g = c("20", "40"),
  fiber_g = c("5", "10")
), nutrients_file, row.names = FALSE)
nutrients <- read_meals_csv(nutrients_file, mode = "nutrients")
stopifnot(nrow(nutrients) == 2L, identical(nutrients$GlucoseID, c("001", "001")),
  isTRUE(all.equal(nutrients$NetCarbs, c(15, 30))))

times_file <- tempfile(fileext = ".csv")
write.csv(data.frame(
  participant_id = c("002"),
  timestamp = c("2001-01-01 09:00:30"),
  carbohydrate_g = c("unreported"),
  fiber_g = c("unknown")
), times_file, row.names = FALSE)
times <- read_meals_csv(times_file, mode = "times_only")
stopifnot(nrow(times) == 1L, is.na(times$CARB), is.na(times$FIBE),
  is.na(times$NetCarbs),
  times$supplied_carbohydrate_g == "unreported",
  times$supplied_fiber_g == "unknown")

bad_file <- tempfile(fileext = ".csv")
for (stamp in c("2001-02-30 08:00:00", "2001-01-01 08:00:00Z")) {
  write.csv(data.frame(timestamp = stamp, glucose_mgdl = 100), bad_file, row.names = FALSE)
  expect_error_message(paste("Invalid timestamp", stamp), read_cgm_csv(bad_file), "Invalid timestamp")
}

partial_file <- tempfile(fileext = ".csv")
write.csv(data.frame(timestamp = c("2001-01-01 08:00:00"),
  carbohydrate_g = c("20"), fiber_g = c(NA_real_)),
  partial_file, row.names = FALSE)
expect_error_message("Missing nutrient pairs are rejected",
  read_meals_csv(partial_file, mode = "nutrients"),
  "Nutrient amounts")

fiber_file <- tempfile(fileext = ".csv")
write.csv(data.frame(timestamp = c("2001-01-01 08:00:00"),
  carbohydrate_g = c("20"), fiber_g = c("21")),
  fiber_file, row.names = FALSE)
expect_error_message("Fiber above carbohydrate is rejected",
  read_meals_csv(fiber_file, mode = "nutrients"),
  "Fiber exceeds carbohydrate")

no_glucose_file <- tempfile(fileext = ".csv")
write.csv(data.frame(timestamp = c("2001-01-01 08:00:00"),
  glucose_mgdl = c("LOW")), no_glucose_file, row.names = FALSE)
expect_error_message("No usable glucose is rejected",
  read_cgm_csv(no_glucose_file), "no usable finite glucose")

# Genuine times-only CSV files, including plain and quoted single-column rows.
plain_times_file <- tempfile(fileext = ".csv")
writeLines(c("timestamp",
  "2001-01-01 08:00",
  "2001-01-01T08:05",
  "2001-01-01 08:02:30"), plain_times_file)
plain_times <- read_meals_csv(plain_times_file, mode = "times_only")
stopifnot(nrow(plain_times) == 3L,
  identical(plain_times$input_row, c(1L, 3L, 2L)),
  all(is.na(plain_times$CARB)),
  all(is.na(plain_times$FIBE)),
  all(is.na(plain_times$NetCarbs)))

quoted_times_file <- tempfile(fileext = ".csv")
writeLines(c("timestamp",
  "\"2001-01-01 08:00\"",
  "\"2001-01-01T08:05:30\""), quoted_times_file)
quoted_times <- read_meals_csv(quoted_times_file, mode = "times_only")
stopifnot(nrow(quoted_times) == 2L,
  identical(quoted_times$input_row, c(1L, 2L)))

# Unsorted times are returned in timestamp order while retaining original row numbers.
unsorted_times_file <- tempfile(fileext = ".csv")
writeLines(c("timestamp",
  "2001-01-01 08:10",
  "2001-01-01 08:00",
  "2001-01-01 08:10"), unsorted_times_file)
unsorted_times <- read_meals_csv(unsorted_times_file, mode = "times_only")
stopifnot(nrow(unsorted_times) == 3L,
  identical(unsorted_times$input_row, c(2L, 1L, 3L)))

# Ambiguous and malformed imports are rejected before lookup or partial return.
duplicate_cgm_file <- tempfile(fileext = ".csv")
writeLines(c("timestamp,timestamp,glucose_mgdl",
  "2001-01-01 08:00,2001-01-01 08:05,100"), duplicate_cgm_file)
expect_error_message("Duplicate timestamp headers are rejected",
  read_cgm_csv(duplicate_cgm_file), "Ambiguous CSV headers")

duplicate_meal_file <- tempfile(fileext = ".csv")
writeLines(c("timestamp,carbohydrate_g,carbohydrate_g,fiber_g",
  "2001-01-01 08:00,20,21,5"), duplicate_meal_file)
expect_error_message("Duplicate carbohydrate headers are rejected",
  read_meals_csv(duplicate_meal_file, mode = "nutrients"), "Ambiguous CSV headers")

partial_cgm_file <- tempfile(fileext = ".csv")
writeLines(c("timestamp,glucose_mgdl",
  "2001-01-01 08:00,100",
  "",
  "2001-01-01 08:05,120"), partial_cgm_file)
expect_error_message("Blank-line partial CGM imports are rejected",
  read_cgm_csv(partial_cgm_file), "Malformed CSV")

footer_cgm_file <- tempfile(fileext = ".csv")
writeLines(c("timestamp,glucose_mgdl",
  "2001-01-01 08:00,100",
  "2001-01-01 08:05,120",
  "partial footer"), footer_cgm_file)
expect_error_message("Footer partial imports are rejected",
  read_cgm_csv(footer_cgm_file), "Malformed CSV")

missing_id_file <- tempfile(fileext = ".csv")
writeLines(c("participant_id,timestamp,glucose_mgdl",
  ",2001-01-01 08:00,100"), missing_id_file)
expect_error_message("Missing participant IDs are rejected",
  read_cgm_csv(missing_id_file), "participant_id is missing")

multiple_id_file <- tempfile(fileext = ".csv")
writeLines(c("participant_id,timestamp,glucose_mgdl",
  "001,2001-01-01 08:00,100",
  "002,2001-01-01 08:05,120"), multiple_id_file)
expect_error_message("Multiple participant IDs are rejected",
  read_cgm_csv(multiple_id_file), "one participant_id")
writeLines(c("Participant_ID,timestamp",
  "001,2001-01-01 08:00", "002,2001-01-01 08:05"), multiple_id_file)
expect_error_message("A capitalized ID header still enforces one participant",
  read_meals_csv(multiple_id_file, mode = "times_only"), "one participant_id")

# Infinite and overflow glucose values are import errors, not missing readings.
for (value in c("Inf", "-Inf", "1e999")) {
  infinite_file <- tempfile(fileext = ".csv")
  writeLines(c("timestamp,glucose_mgdl",
    paste("2001-01-01 08:00", value, sep = ",")), infinite_file)
  expect_error_message(paste("Infinite glucose", value, "is rejected"),
    read_cgm_csv(infinite_file), "Infinite glucose value")
}

# Explicit formats must contain the complete date and hour/minute.
hour_only_file <- tempfile(fileext = ".csv")
writeLines(c("timestamp,glucose_mgdl", "08:00,100"), hour_only_file)
expect_error_message("Hour-only explicit formats are rejected",
  read_cgm_csv(hour_only_file, time_format = "%H:%M"),
  "complete date and hour/minute")

date_only_file <- tempfile(fileext = ".csv")
writeLines(c("timestamp,glucose_mgdl", "2001-01-01,100"), date_only_file)
expect_error_message("Date-only explicit formats are rejected",
  read_cgm_csv(date_only_file, time_format = "%Y-%m-%d"),
  "complete date and hour/minute")

timezone_format_file <- tempfile(fileext = ".csv")
writeLines(c("timestamp,glucose_mgdl",
  "2001-01-01 08:00-05:00,100"), timezone_format_file)
expect_error_message("Timezone suffixes with mapped formats are rejected",
  read_cgm_csv(timezone_format_file, time_format = "%Y-%m-%d %H:%M%z"),
  "timezone")
writeLines(c("timestamp,glucose_mgdl", "2001-01-01 08:00 EST,100"), timezone_format_file)
expect_error_message("A custom format cannot hide a timezone label",
  read_cgm_csv(timezone_format_file, time_format = "%Y-%m-%d %H:%M EST"), "timezone")
expect_error_message("Escaped date fields cannot imply today's date",
  parse_public_timestamp("%Y-%m-%d 08:00", "%%Y-%%m-%%d %H:%M"), "time_format")

mapped_format_file <- tempfile(fileext = ".csv")
writeLines(c("recorded_at,reading",
  "01/02/2001 08:05,120"), mapped_format_file)
mapped_format <- read_cgm_csv(mapped_format_file,
  time_col = "recorded_at", glucose_col = "reading",
  time_format = "%m/%d/%Y %H:%M")
stopifnot(mapped_format$GlucoseValue == 120,
  identical(format(mapped_format$Timestamp, "%Y-%m-%d %H:%M:%S", tz = "UTC"),
    "2001-01-02 08:05:00"))

# The grid is fixed at five minutes; unsupported interval options and NA snap
# values cannot silently change or bypass it.
fixed_grid_file <- tempfile(fileext = ".csv")
writeLines(c("timestamp,glucose_mgdl",
  "2001-01-01 08:00,100",
  "2001-01-01 08:05,120"), fixed_grid_file)
fixed_grid <- read_cgm_csv(fixed_grid_file)
stopifnot(nrow(fixed_grid) == 2L,
  isTRUE(all.equal(as.numeric(fixed_grid$Timestamp[2]) -
      as.numeric(fixed_grid$Timestamp[1]), 300,
    tolerance = 1e-10)))
stopifnot(inherits(try(read_cgm_csv(fixed_grid_file, interval_min = 5.5),
  silent = TRUE), "try-error"))
expect_error_message("NA snap values are rejected",
  read_cgm_csv(fixed_grid_file, snap = NA),
  "snap must be TRUE or FALSE")

source(file.path('tests', 'check_pipeline.R'), local = TRUE)
check_participant_pipeline(t)
check_response_features(t)
source(file.path('tests', 'check_synthetic_example.R'), local = TRUE)
check_synthetic_example()

source(file.path('tests', 'check_reference.R'), local = TRUE)
check_reference_edges(t)
example_nutrients <- check_synthetic_references(t)

source(file.path('tests', 'check_meal_plots.R'), local = TRUE)
check_meal_plot_trace(t)
check_meal_plots(t)

source(file.path('tests', 'check_export.R'), local = TRUE)
check_export(t, example_nutrients)

source(file.path('analysis', 'run_manuscript_statistics.R'), local = TRUE)
source(file.path('analysis', 'synthetic_smoke.R'), local = TRUE)
source(file.path('tests', 'check_manuscript_statistics.R'), local = TRUE)
check_manuscript_statistics()

source(file.path('analysis', 'synthetic_prepared.R'), local = TRUE)
source(file.path('tests', 'check_prepared_example.R'), local = TRUE)
check_prepared_example()

message('Focused synthetic checks passed.')
