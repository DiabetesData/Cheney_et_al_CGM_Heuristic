read_synthetic_references <- function(directory = file.path('tests', 'reference')) {
  tables <- c('settings', 'grid', 'episodes', 'assignments', 'features')
  setNames(lapply(tables, function(table) {
    read.csv(file.path(directory, paste0(table, '.csv')), colClasses = 'character')
  }), tables)
}

reference_params <- function(settings) {
  fields <- c('trigger_rate_mgdl_per_min', 'confirm_rise_mgdl', 'consecutive_increase_n',
    'blackout_min', 'confirm_window_min')
  stopifnot(nrow(settings) == 1L)
  lapply(settings[fields], as.numeric)
}

compare_synthetic_run <- function(tables, result, mode, run) {
  label <- paste(mode, run)
  expected_rows <- function(table, by_run = FALSE) {
    x <- tables[[table]]
    keys <- c('mode', if (by_run) 'run')
    x[x$mode == mode & if (by_run) x$run == run else TRUE,
      setdiff(names(x), keys), drop = FALSE]
  }
  compare <- function(table, observed, expected, approximate = character()) {
    if (nrow(observed) != nrow(expected) || !setequal(names(observed), names(expected))) {
      stop(label, ': ', table, ' has unexpected rows or columns (expected ',
        nrow(expected), ', observed ', nrow(observed), ' rows).', call. = FALSE)
    }
    error <- 0
    for (column in names(expected)) {
      x <- observed[[column]]
      y <- expected[[column]]
      raw <- y
      if (inherits(x, 'POSIXct')) {
        stopifnot(identical(attr(x, 'tzone'), 'UTC'))
        x <- as.numeric(x)
        y <- as.numeric(as.POSIXct(y, format = '%Y-%m-%d %H:%M:%S', tz = 'UTC'))
      } else if (is.numeric(x)) {
        y <- as.numeric(y)
      } else if (is.logical(x)) {
        x <- as.character(x)
      }
      same_missing <- is.na(x) == is.na(y)
      same <- same_missing & (is.na(x) | is.na(y))
      present <- !is.na(x) & !is.na(y)
      if (column %in% approximate) {
        stopifnot(is.numeric(x))
        errors <- abs(x[present] - y[present])
        same[present] <- is.finite(errors) & errors <= 1e-10
        error <- max(c(error, errors))
      } else {
        same[present] <- x[present] == y[present]
      }
      bad <- which(!same | (is.na(y) & !is.na(raw)))
      if (length(bad)) {
        i <- bad[1L]
        stop(label, ': ', table, '$', column, ' row ', i, ' expected ', raw[i],
          ', observed ', if (is.numeric(x)) sprintf('%.17g', x[i]) else x[i], '.',
          call. = FALSE)
      }
    }
    error
  }

  settings <- data.table::as.data.table(c(result$params, as.list(result$counts)))
  score_error <- compare('settings', settings, expected_rows('settings', TRUE), 'score')
  grid_error <- if (!is.null(result$grid_scores)) {
    compare('grid', result$grid_scores, expected_rows('grid'), 'score')
  } else {
    NA_real_
  }
  episodes <- rbind(result$references, result$excluded_references)[order(Timestamp)]
  episodes[, input_rows := vapply(input_rows, paste, '', collapse = ';')]
  episodes[, GlucoseID := NULL]
  compare('episodes', episodes, expected_rows('episodes'))

  gold <- result$assignments$gold_table
  det <- result$assignments$detected_table
  assignments <- rbind(
    gold[, .(side = 'reference', id = gold_id, Timestamp, partner_id = detected_id,
      partner_Timestamp = detected_Timestamp, matched, time_diff_sec, status)],
    det[, .(side = 'detection', id = detected_id, Timestamp, partner_id = gold_id,
      partner_Timestamp = gold_Timestamp, matched, time_diff_sec, status)])
  compare('assignments', assignments, expected_rows('assignments', TRUE))
  stopifnot(identical(result$detections$Timestamp, det$Timestamp),
    identical(gold$NetCarbs, result$references$NetCarbs))

  keys <- c('gold_id', 'detected_id', 'time_diff_sec', 'meal_id', 'gold_Timestamp',
    'detected_Timestamp')
  features <- data.table::copy(result$meal_features)
  expected <- expected_rows('features', TRUE)
  compare('matches', result$matches, expected[keys])
  outcomes <- published_outcomes()
  for (column in outcomes) {
    available <- paste0(column, '_available')
    expected[[available]] <- as.character(!is.na(expected[[column]]))
  }
  stopifnot(ncol(expected) + 1L == ncol(features), all(features$GlucoseID == 'participant'))
  features[, GlucoseID := NULL]
  feature_error <- compare('features', features, expected, c(outcomes, 'g_half'))
  c(score = score_error, grid = grid_error, features = feature_error)
}

check_synthetic_references <- function(t) {
  tables <- read_synthetic_references()
  example <- function(name) file.path('data', 'example', paste0('synthetic_', name, '.csv'))
  path <- example('cgm')
  nutrients <- run_participant(path, example('meals_nutrients'), 'nutrients')
  stopifnot(nrow(nutrients$grid_scores) == 800L)
  compare_synthetic_run(tables, nutrients, 'nutrients', 'best')
  for (mode in c('nutrients', 'times_only')) {
    for (run in c(if (mode == 'times_only') 'best', 'fixed')) {
      params <- reference_params(tables$settings[tables$settings$mode == mode &
        tables$settings$run == run, ])
      replay <- suppressMessages(run_participant(path, example(paste0('meals_', mode)),
        mode, params = params))
      stopifnot(is.null(replay$grid_scores))
      compare_synthetic_run(tables, replay, mode, run)
    }
  }

  # The three-unit change in five minutes equals literal 0.6, not the grid double.
  trace <- data.table::data.table(Timestamp = t + (0:3) * 300,
    GlucoseValue = c(100, 103, 107, 113))
  exact <- nutrients$params
  literal <- exact
  literal$trigger_rate_mgdl_per_min <- 0.6
  exact_detection <- detect_meals(trace, exact)
  literal_detection <- detect_meals(trace, literal)
  expect_fixture('Exact grid double rejects the literal 0.6 first interval', trace,
    list(exact = t + 300, literal = t, rise = t + 900),
    list(exact = exact_detection$t0, literal = literal_detection$t0,
      rise = literal_detection$t_confirm))
  invisible(nutrients)
}

check_reference_edges <- function(t) {
  trace <- function(glucose) data.table::data.table(
    Timestamp = t + (seq_along(glucose) - 1L) * 300, GlucoseValue = glucose)
  params <- list(trigger_rate_mgdl_per_min = 1, confirm_rise_mgdl = 20,
    consecutive_increase_n = 1, blackout_min = 120, confirm_window_min = 60)
  stopifnot(identical(detect_meals(trace(c(100, 105, 120)), params)$t0, t),
    nrow(detect_meals(trace(c(100, 105, 119)), params)) == 0L)
  params$trigger_rate_mgdl_per_min <- 0
  stopifnot(nrow(detect_meals(trace(c(100, 100, NA, 120)), params)) == 0L)

  reference <- function(minutes) data.table::data.table(Timestamp = t + minutes * 60,
    NetCarbs = 40)
  score <- score_meals(reference(c(10, 140, 500)), reference(c(0, 120, 240)))
  stopifnot(abs(score$score - (-1 / 6)) <= 1e-10, score$matches == 2L,
    score$falsePositives == 1L, score$missedMeals == 1L)

  optimize <- function(glucose, grid) {
    grid[, blackout_min := 120]
    optimize_params_with_asa24(trace(glucose), reference(0), grid = grid,
      parallel = FALSE, return_grid = TRUE)$grid_results
  }
  grid <- data.table::data.table(trigger_rate_mgdl_per_min = c(0.5, 0.5, 0.7, 0.6),
    confirm_rise_mgdl = c(10, 20, 10, 10), consecutive_increase_n = c(2, 1, 1, 1))
  tied <- optimize(rep(100, 40), grid)
  ranking <- c('trigger_rate_mgdl_per_min', 'confirm_rise_mgdl', 'consecutive_increase_n')
  expect_fixture('Equal outcomes prefer lower sequence length, then rise, then rate',
    as.list(grid), as.list(grid[c(4L, 3L, 2L, 1L), ..ranking]),
    as.list(tied[, ..ranking]))

  grid <- data.table::data.table(trigger_rate_mgdl_per_min = c(2, 4),
    confirm_rise_mgdl = 10, consecutive_increase_n = 1)
  glucose <- rep(100, 38)
  glucose[c(14L, 38L)] <- c(130, 110)
  fp_tie <- glucose
  fp_tie[2L] <- 110
  tied <- optimize(fp_tie, grid)
  expect_fixture('Equal score and match count prefer fewer false positives',
    fp_tie, list(rate = c(4, 2), score = c(0, 0), tp = c(1L, 1L), fp = c(0L, 1L)),
    list(rate = tied$trigger_rate_mgdl_per_min, score = tied$score,
      tp = tied$matches, fp = tied$falsePositives))
  grid$trigger_rate_mgdl_per_min <- c(7, 2)
  tied <- optimize(glucose, grid)
  expect_fixture('Equal scores prefer more matches even with more false positives',
    glucose, list(rate = c(2, 7), score = c(-1, -1), tp = c(1L, 0L), fp = c(1L, 0L)),
    list(rate = tied$trigger_rate_mgdl_per_min, score = tied$score,
      tp = tied$matches, fp = tied$falsePositives))

  isolated <- trace(c(100, NA, 110, NA, 100))
  edge <- meal_response(isolated, t)
  stopifnot(edge$auc_pos_2h == 0, edge$auc_pos_4h == 0,
    nrow(detect_meals(isolated, params)) == 0L)
  missing_peak <- trace(c(100, rep(NA_real_, 25), 110))
  edge <- meal_response(missing_peak, t + 300)
  stopifnot(edge$g_baseline == 100, sum(is.na(edge)) == 10L,
    nrow(detect_meals(missing_peak, params)) == 0L)
}
