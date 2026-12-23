check_statistic_keys <- function(label, actual, expected) {
  if (length(actual) != length(expected) || anyDuplicated(actual) || !setequal(actual, expected)) {
    stop(label, ': expected exactly one row per key.', call. = FALSE)
  }
}

check_manuscript_statistics <- function() {
  x <- synthetic_manuscript_tables()
  y <- do.call(run_manuscript_statistics, x)
  near <- function(a, b) stopifnot(isTRUE(all.equal(a, b, tolerance = 1e-10)))
  stopifnot(identical(names(y), c('table1', 'table2', 'table3', 'figure4', 's1', 's2', 's3', 's4', 's5')))
  groups <- c('Normal', 'Prediabetes')
  cohort_ids <- x$subjects[Diab_status %in% c('0', '1') & n_gold_meals > 0L, GlucoseID]
  age <- y$table1$numeric[variable == 'age4']
  check_statistic_keys('Table 1 cohort groups', y$table1$cohort$dx, groups)
  check_statistic_keys('Table 1 age4 groups', age$dx, groups)
  stopifnot(
    all(y$table1$cohort$N == 20L),
    age[dx == 'Normal', N] == 19L, age[dx == 'Prediabetes', N] == 20L,
    sum(y$table1$categorical[variable == 'smoking' & dx == 'Prediabetes', percent]) == 95,
    '025' %in% y$table1$mmtt_participant_ids, !'004' %in% y$table1$mmtt_participant_ids)
  normal <- x$subjects[Diab_status == '0' & n_gold_meals > 0L, GlucoseID]
  meal_rows <- x$primary_meals[GlucoseID %in% normal & NetCarbs >= 30 & NetCarbs <= 90]
  baseline <- meal_rows[, mean(g_baseline), by = GlucoseID]
  near(y$table1$meals[metric == 'g_baseline' & dx == 'Normal', mean], mean(baseline$V1))
  stopifnot('003' %in% baseline$GlucoseID, !'005' %in% baseline$GlucoseID)

  rates <- y$table2$participant_rates
  blackout <- y$table2$blackout
  parameter_metrics <- c('best_score', 'trigger_rate_mgdl_per_min', 'confirm_rise_mgdl', 'consecutive_increase_n')
  performance_metrics <- c('tp', 'fp', 'fn', 'tp_per_day', 'fp_per_day', 'fn_per_day')
  check_statistic_keys('Table 2 participant rates', rates$GlucoseID, cohort_ids)
  check_statistic_keys('Table 2 blackout groups', blackout$dx, groups)
  check_statistic_keys('Table 2 parameter metrics', y$table2$parameters$metric, parameter_metrics)
  check_statistic_keys('Table 2 performance metrics', y$table2$performance$metric, performance_metrics)
  stopifnot(rates[GlucoseID == '001', n_asa24_days] == 2L,
    rates[GlucoseID == '001', tp_per_day] == 2.5,
    length(unique(x$reference_meals[GlucoseID == '001' & NetCarbs >= 30 & NetCarbs <= 90, meal_date])) == 1L,
    identical(blackout$variable, rep('blackout_min', length(groups))), all(blackout$mean == 120))
  one <- rates[dx == 'Normal', tp_per_day]
  two <- rates[dx == 'Prediabetes', tp_per_day]
  welch <- t.test(two, one)
  compare <- y$table2$performance[metric == 'tp_per_day']
  near(compare$difference, mean(two) - mean(one))
  near(c(compare$ci_low, compare$ci_high), as.numeric(welch$conf.int))
  near(compare$df, as.numeric(welch$parameter))
  for (d in y$table2[c('parameters', 'performance')]) near(d$p_fdr, p.adjust(d$p, 'BH'))

  primary <- y$table3
  eligible <- primary$sample$meals[is.na(exclusion)]
  check_statistic_keys('Table 3 participant ledger', primary$sample$participants$GlucoseID, cohort_ids)
  check_statistic_keys('Table 3 eligible meals for 007', eligible[GlucoseID == '007', meal_id],
    x$primary_meals[GlucoseID == '007' & NetCarbs >= 30 & NetCarbs <= 90, meal_id])
  stopifnot(identical(primary$sample$meals[GlucoseID == '001' & NetCarbs %in% c(30, 90), exclusion],
    rep(NA_character_, 2L)),
    primary$sample$participants[GlucoseID == '003', exclusion] == 'missing_model_covariate',
    primary$sample$participants[GlucoseID == '005', exclusion] == 'no_eligible_matched_meals',
    primary$sample$participants[GlucoseID == '008', exclusion] == 'no_matched_meals',
    all(c('041', '005') %in% primary$sample$meals[!is.na(exclusion), GlucoseID]),
    nrow(eligible) == 127L, data.table::uniqueN(eligible$GlucoseID) == 36L,
    primary$raw[metric == 'peak_to_half_min', n_meals] == 123L,
    primary$raw[metric == 'peak_to_half_min', n_subjects] == 35L,
    !any(eligible[GlucoseID == '007', peak_to_half_min]))
  near(primary$center_g, mean(eligible$NetCarbs))
  stopifnot(primary$center_g != mean(eligible[peak_to_half_min == TRUE, NetCarbs]))
  for (arm in c('half', 'quarter')) {
    check_statistic_keys(paste('S4', arm, 'participant ledger'), y$s4[[arm]]$sample$participants$GlucoseID, cohort_ids)
  }
  stopifnot(identical(primary, y$s4$original),
    y$s4$half$sample$participants[GlucoseID == '013', exclusion] == 'no_matched_meals',
    y$s4$quarter$sample$participants[GlucoseID == '033', exclusion] == 'no_matched_meals',
    is.na(y$s4$half$sample$participants[GlucoseID == '008', exclusion]))

  f4 <- y$figure4$coefficients
  features <- y$figure4$participant_features
  stopifnot('Figure 4 requires one participant row for 001' = sum(features$GlucoseID == '001') == 1L)
  stopifnot(identical(f4$feature, pooled_figure4_features()),
    all(f4$formula == 'PMM_GLUC ~ feature_z + dx + age4 + sex + smoking + GLUCOSE + mean_netcarbs'),
    features$dx[features$GlucoseID == '001'] == 'Normal',
    f4$n[f4$feature == 'g_baseline'] == 34L, f4$n[f4$feature == 'peak_to_half_min'] == 33L,
    f4$n_excluded[f4$feature == 'peak_to_half_min'] == 2L)
  figure4_half <- features[!is.na(features$GLUCOSE) & !is.na(features$peak_to_half_min), ]
  near(f4$feature_mean[f4$feature == 'peak_to_half_min'], mean(figure4_half$peak_to_half_min))
  near(f4$feature_sd[f4$feature == 'peak_to_half_min'], sd(figure4_half$peak_to_half_min))
  near(f4$ci_low, f4$beta - 1.96 * f4$se)
  near(f4$p_fdr, p.adjust(f4$p, 'BH'))

  reclassified <- y$s1$participant_ids[original_status != reclassified_status, GlucoseID]
  check_statistic_keys('S1 reclassification ledger', y$s1$participant_ids$GlucoseID, cohort_ids)
  check_statistic_keys('S1 count groups', y$s1$counts$dx, groups)
  stopifnot(identical(sort(reclassified), c('001', '005')), y$s1$n_reclassified == 2L,
    y$s1$counts[dx == 'Normal', N] == 18L, y$s1$counts[dx == 'Prediabetes', N] == 22L,
    identical(as.data.frame(primary$sample$meals), as.data.frame(y$s2$sample$meals)),
    primary$raw[metric == 'g_baseline', n_normal] - y$s2$raw[metric == 'g_baseline', n_normal] == 1L)
  near(y$s2$center_g, primary$center_g)
  check_s3_contributors(x, y)
  for (name in names(y$s3)) {
    d <- y$s3[[name]]
    n_average <- if (name == 'overall_average') 36L else 17L
    stopifnot(d$n_subjects_for_average == n_average, nrow(d$participant_rates) == 36L,
      d$settings$confirm_window_min == 60, d$settings$consecutive_increase_n == round(d$means$consecutive_increase_n),
      identical(d$settings[c('trigger_rate_mgdl_per_min', 'confirm_rise_mgdl', 'blackout_min')],
        d$means[c('trigger_rate_mgdl_per_min', 'confirm_rise_mgdl', 'blackout_min')]))
    near(d$means$trigger_rate_mgdl_per_min,
      mean(x$subjects[GlucoseID %in% d$participant_ids, trigger_rate_mgdl_per_min]))
    near(d$performance[dx == 'Normal', tp_per_day], mean(d$participant_rates[dx == 'Normal', tp_per_day]))
    stopifnot(d$performance[dx == 'Normal', tp_per_day] !=
      d$participant_rates[dx == 'Normal', sum(tp) / sum(n_asa24_days)])
    stopifnot(identical(d$models$sample$meals$meal_id, x$fixed[[name]]$meals$meal_id),
      sum(d$participant_rates$tp == 0L) == 1L)
  }
  stopifnot(y$s3$overall_average$models$center_g != y$s3$normoglycemia_average$models$center_g)

  bmi <- y$s5$raw
  check_statistic_keys('S5 participant ledger', y$s5$sample$participants$GlucoseID, cohort_ids)
  stopifnot(identical(y$s5$center_g, primary$center_g),
    all(y$s5$sample$participants[GlucoseID %in% c('006', '026'), exclusion] == 'missing_or_invalid_bmi'),
    identical(bmi[model == 'bmi_complete_no_bmi', n_meals], bmi[model == 'bmi_adjusted', n_meals]),
    identical(bmi[model == 'bmi_complete_no_bmi', n_subjects], bmi[model == 'bmi_adjusted', n_subjects]),
    all(is.finite(bmi[model == 'bmi_adjusted', bmi_estimate])))
  mixed <- c(list(primary, y$s2, y$s5), lapply(y$s3, `[[`, 'models'), y$s4[c('half', 'quarter')])
  for (d in mixed) {
    r <- d$raw
    stopifnot(identical(r$metric, rep(published_outcomes(), length(unique(r$model)))),
      all(r$converged), !any(r$singular), !any(nzchar(r$warnings)),
      all(r$n_meals_normal + r$n_meals_prediabetes == r$n_meals))
    for (term in c('dx', 'netcarbs', 'interaction')) {
      cols <- paste0(term, c('_estimate', '_se', '_df', '_p', '_p_fdr', '_ci_low', '_ci_high'))
      a <- r[, cols, with = FALSE]
      half_width <- qt(0.975, a[[3]]) * a[[2]]
      near(a[[6]], a[[1]] - half_width)
      near(a[[7]], a[[1]] + half_width)
      near(a[[4]], 2 * pt(-abs(a[[1]] / a[[2]]), a[[3]]))
      for (arm in unique(r$model)) {
        keep <- r$model == arm
        near(a[[5]][keep], p.adjust(a[[4]][keep], 'BH'))
      }
      scale <- if (term == 'dx') 1 else 15
      for (j in c(1, 6, 7)) near(d$display[[cols[j]]], scale * a[[j]])
      for (j in 2:5) near(d$display[[cols[j]]], a[[j]])
    }
  }

  # A constant detector parameter need not prevent the other analyses.
  unchanged <- data.table::copy(x)
  unchanged$subjects[Diab_status == '0' & PMM_GLUC > 140, PMM_GLUC := 140]
  unchanged$subjects[, consecutive_increase_n := 3L]
  same <- do.call(run_manuscript_statistics, unchanged)
  pars <- same$table2$parameters
  check_statistic_keys('Table 2 constant-setting parameter metrics', pars$metric, parameter_metrics)
  stopifnot(same$s1$n_reclassified == 0L, identical(same$s2$reason, 'no_reclassification'),
    nrow(same$s2$raw) == 0L, nrow(same$s2$display) == 0L,
    identical(names(same$s2$raw), names(primary$raw)),
    pars[metric == 'consecutive_increase_n',
      mean_normal == 3 && mean_prediabetes == 3 && is.na(difference) && is.na(p) && is.na(p_fdr)])
  near(pars[!is.na(p), p_fdr], p.adjust(pars[!is.na(p), p], 'BH'))

  bad <- x
  bad$fixed$overall_average <- NULL
  expect_error_message('Missing fixed-setting input', do.call(run_manuscript_statistics, bad), 'separate inputs named')
  bad <- x
  bad$finer_grids$half <- NULL
  expect_error_message('Missing finer grid input', do.call(run_manuscript_statistics, bad), 'separate inputs named')
  bad <- x
  bad$fixed$overall_average$counts <- bad$fixed$overall_average$counts[-1L]
  expect_error_message('Missing fixed-setting counts', do.call(run_manuscript_statistics, bad), 'cover the cleaned primary cohort')
  bad <- x
  bad$reference_meals <- rbind(bad$reference_meals, bad$reference_meals[1L])
  expect_error_message('Duplicate reference', do.call(run_manuscript_statistics, bad), 'duplicate key')
  bad <- x
  bad$reference_meals <- bad$reference_meals[-1L]
  expect_error_message('Incomplete prepared references', do.call(run_manuscript_statistics, bad), 'prepared reference counts')

  check_primary_match_errors(x)
  check_primary_match_ledger(x, y)
  check_s3_averaging_and_replay(x, y)
  check_prepared_column_safety(x, y, c(36L, 17L))
}

check_prepared_column_safety <- function(x, y, pool_sizes) {
  setup <- new.env(parent = parent.env(globalenv()))
  sys.source('setup.R', envir = setup)
  stopifnot(!exists('run_manuscript_statistics', envir = setup))
  prepare <- function(s, m) setup$fixed_parameters(setup$analysis_subjects(s), m)
  s <- as.data.frame(x$subjects)
  m <- as.data.frame(x$primary_meals)
  cols <- c('trigger_rate_mgdl_per_min', 'confirm_rise_mgdl', 'consecutive_increase_n', 'blackout_min')
  pools <- function(subjects, meals) {
    matched <- with(meals, GlucoseID[which(NetCarbs >= 30 & NetCarbs <= 90)])
    eligible <- subset(subjects, Diab_status %in% c('0', '1') & n_gold_meals > 0 &
      complete.cases(age4, sex, smoking) & GlucoseID %in% matched)
    list(overall_average = eligible, normoglycemia_average = subset(eligible, Diab_status == '0'))
  }
  check <- function(subjects, meals, pool) {
    expected <- lapply(pool, function(p) {
      settings <- lapply(p[cols], function(v) mean(v[!is.na(v)]))
      settings$consecutive_increase_n <- as.integer(round(settings$consecutive_increase_n))
      settings$confirm_window_min <- 60
      settings
    })
    before_s <- data.table::copy(subjects)
    before_m <- data.table::copy(meals)
    actual <- prepare(subjects, meals)
    stopifnot(identical(actual, expected), identical(as.data.frame(subjects), as.data.frame(before_s)),
      identical(as.data.frame(meals), as.data.frame(before_m)))
    actual
  }
  pool <- pools(s, m)
  stopifnot(identical(unname(vapply(pool, nrow, integer(1L))), pool_sizes))
  for (arm in names(pool)) check_parameter_contributors(y$s3[[arm]], pool[[arm]])
  stopifnot(identical(check(s, m, pool), lapply(y$s3, `[[`, 'settings')))

  for (ids in list(s$GlucoseID, '001', 'unrelated')) {
    check(data.table::as.data.table(transform(s, ids = ids)), x$primary_meals, pool)
  }
  check(transform(s, NetCarbs = 'unrelated'), m, pool)
  check(x$subjects, transform(m, s = 'unrelated'), pool)
  extra_s <- transform(s, ids = GlucoseID, NetCarbs = 'unrelated', metric = 'age4',
    subject_cols = 'unrelated', eligible = FALSE, g_baseline = 'unrelated')
  extra_m <- transform(m, s = 'unrelated', meal_cols = 'unrelated', age4 = 'unrelated')
  settings <- check(extra_s, extra_m, pool)
  stopifnot(identical(settings, lapply(y$s3, `[[`, 'settings')))

  # The text ID "1" has no primary rows; it must not share the matches of "001".
  extra_s <- rbind(extra_s, transform(extra_s[extra_s$GlucoseID == '001', ], GlucoseID = '1'))
  extra_s <- extra_s[rev(seq_len(nrow(extra_s))), ]
  extra_m <- extra_m[rev(seq_len(nrow(extra_m))), ]
  for (j in seq_along(cols)) extra_s[extra_s$GlucoseID == sprintf('%03d', j), cols[j]] <- NA
  reversed <- pools(extra_s, extra_m)
  stopifnot(!'1' %in% reversed$overall_average$GlucoseID)
  check(data.table::as.data.table(extra_s), data.table::as.data.table(extra_m), reversed)

  one <- extra_s$GlucoseID == '001'
  bad <- extra_s
  bad$fn[one] <- bad$n_gold_meals[one]
  bad$tp[one] <- 0L
  expect_error_message('Preparation with extra columns and zero TP', prepare(bad, extra_m),
    'GlucoseID 001: supplied primary rows exceed known TP')
  bad$tp[one] <- NA_integer_
  expect_error_message('Preparation with extra columns and unknown TP', prepare(bad, extra_m),
    'GlucoseID 001: supplied primary rows exceed the reference bound for unknown TP')
  bad <- extra_s
  bad$blackout_min[one] <- 60
  expect_error_message('Preparation with extra columns and invalid blackout', prepare(bad, extra_m),
    'blackout_min must be 120 minutes (GlucoseID 001')

  cgm <- tempfile(fileext = '.csv')
  meals <- tempfile(fileext = '.csv')
  on.exit(unlink(c(cgm, meals)), add = TRUE)
  writeLines(c('timestamp,glucose_mgdl', paste0('2001-01-01 08:',
    sprintf('%02d', seq(0, 20, by = 5)), ':00,', c(100, 103, 130, 130, 130))), cgm)
  writeLines(c('timestamp,carbohydrate_g,fiber_g', '2001-01-01 08:00:00,45,5'), meals)
  for (params in settings) {
    replay <- run_participant(cgm, meals, 'nutrients', params = params)
    stopifnot(identical(replay$params, params), params$blackout_min == 120,
      params$confirm_window_min == 60, is.null(replay$grid_scores), is.null(replay$reason),
      replay$counts[, tp == 0L & fp == 0L & fn == 1L & score == -1])
  }
}

check_primary_match_errors <- function(x) {
  prepare <- function(bad) fixed_parameters(analysis_subjects(bad$subjects), bad$primary_meals)
  reject <- function(bad, message, helper = TRUE) {
    expect_error_message('Primary match reconciliation', do.call(run_manuscript_statistics, bad), message)
    if (helper) expect_error_message('Preparation match reconciliation', prepare(bad), message)
  }
  bad <- data.table::copy(x)
  bad$subjects[GlucoseID == '001', `:=`(tp = 0L, fp = 0L, fn = 6L, best_score = -1)]
  reject(bad, 'GlucoseID 001: supplied primary rows exceed known TP (5 supplied primary rows, TP = 0, FN = 6, prepared references = 6)')
  bad$subjects[GlucoseID == '001', `:=`(tp = 4L, fn = 2L, best_score = 0)]
  reject(bad, 'GlucoseID 001: supplied primary rows exceed known TP (5 supplied primary rows, TP = 4')
  bad$primary_meals[GlucoseID == '001', `:=`(NetCarbs = c(15, 92, NA, NA, NA), g_baseline = NA_real_)]
  reject(bad, 'GlucoseID 001: supplied primary rows exceed known TP (5 supplied primary rows, TP = 4')
  for (id in c('003', '041')) {
    bad <- data.table::copy(x)
    bad$subjects[GlucoseID == id, `:=`(tp = 0L, fn = n_gold_meals)]
    reject(bad, paste('GlucoseID', paste0(id, ': supplied primary rows exceed known TP')), helper = id == '003')
    if (id == '041') stopifnot(identical(prepare(bad), prepare(x)))
  }

  bad <- data.table::copy(x)
  bad$subjects[GlucoseID == '001', `:=`(tp = 4L, fn = 1L)]
  reject(bad, 'GlucoseID 001: known TP + FN must agree with prepared reference counts')
  bad$subjects[GlucoseID == '001', `:=`(tp = 7L, fn = NA_integer_)]
  reject(bad, 'TP = 7, FN = NA, prepared references = 6')
  bad$subjects[GlucoseID == '001', `:=`(tp = NA_integer_, fn = 7L)]
  reject(bad, 'TP = NA, FN = 7, prepared references = 6')
  bad$subjects[GlucoseID == '001', fn := 2L]
  reject(bad, 'GlucoseID 001: supplied primary rows exceed the reference bound for unknown TP (5 supplied primary rows, TP = NA, FN = 2')
  bad$subjects[GlucoseID == '001', fn := NA_integer_]
  excess <- data.table::copy(bad$primary_meals[GlucoseID == '001'][1:2])
  excess[, meal_id := c('excess-a', 'excess-b')]
  bad$primary_meals <- rbind(bad$primary_meals, excess)
  reject(bad, 'GlucoseID 001: supplied primary rows exceed the reference bound for unknown TP (7 supplied primary rows, TP = NA, FN = NA')

  for (arm in names(x$fixed)) {
    bad <- data.table::copy(x)
    counts <- bad$fixed[[arm]]$counts
    zero <- counts[tp == 0L, GlucoseID]
    counts[GlucoseID == zero, `:=`(tp = 1L, fn = fn - 1L)]
    expect_error_message('Fixed arm TP versus rows', do.call(run_manuscript_statistics, bad),
      paste0('fixed/', arm, ': TP/FN counts disagree'))
    bad <- data.table::copy(x)
    bad$fixed[[arm]]$counts[1L, fn := fn + 1L]
    expect_error_message('Fixed arm TP + FN versus references', do.call(run_manuscript_statistics, bad),
      paste0('fixed/', arm, ': TP/FN counts disagree'))
  }
}

check_primary_match_ledger <- function(x, y) {
  check_ledger <- function(input, result) {
    ledger <- result$table3$match_reconciliation
    id <- input$subjects$GlucoseID
    tp <- input$subjects$tp
    n <- vapply(id, function(who) sum(input$primary_meals$GlucoseID == who), integer(1L), USE.NAMES = FALSE)
    stopifnot(identical(names(ledger), c('GlucoseID', 'original_tp', 'n_supplied_primary_rows', 'shortfall', 'status')),
      identical(ledger$GlucoseID, id), identical(ledger$original_tp, tp),
      identical(ledger$n_supplied_primary_rows, n), identical(ledger$shortfall, tp - n),
      identical(ledger$status, ifelse(is.na(tp), 'unknown', ifelse(tp > n, 'deficit', 'agreement'))),
      identical(result$table3$sample$meals$GlucoseID, input$primary_meals$GlucoseID),
      identical(result$table3$sample$meals$meal_id, input$primary_meals$meal_id))
    ledger
  }
  ledger <- check_ledger(x, y)
  stopifnot(ledger[GlucoseID == '001', status] == 'agreement',
    ledger[GlucoseID == '008', status == 'deficit' & shortfall == 3L & n_supplied_primary_rows == 0L],
    ledger[GlucoseID == '042', status == 'unknown' & is.na(original_tp) & is.na(shortfall)])

  clean <- data.table::copy(x)
  clean$subjects[GlucoseID == '005', `:=`(tp = 0L, fn = n_gold_meals)]
  clean$subjects[GlucoseID == '021', `:=`(tp = 4L, fn = 2L)]
  clean$subjects[GlucoseID == '002', fn := NA_integer_]
  clean$subjects[GlucoseID %in% c('004', '007'), `:=`(tp = NA_integer_, fp = NA_integer_)]
  clean$subjects[GlucoseID == '004', fn := NA_integer_]
  clean$primary_meals <- clean$primary_meals[GlucoseID != '005' &
    !(GlucoseID == '001' & meal_id == 'primary-4') &
    !(GlucoseID == '021' & meal_id %in% c('primary-4', 'primary-6'))]
  clean$primary_meals <- clean$primary_meals[rev(seq_len(nrow(clean$primary_meals)))]
  before <- data.table::copy(clean)
  result <- do.call(run_manuscript_statistics, clean)
  ledger <- check_ledger(clean, result)
  stopifnot(ledger[GlucoseID == '001', status == 'deficit' & shortfall == 1L & n_supplied_primary_rows == 4L],
    ledger[GlucoseID == '005', status == 'agreement' & shortfall == 0L & original_tp == 0L],
    ledger[GlucoseID == '002', status == 'agreement' & !is.na(original_tp)],
    all(ledger[GlucoseID %in% c('004', '007'), status == 'unknown' & is.na(shortfall)]),
    identical(result$table3$sample$meals[GlucoseID == '001', meal_id],
      clean$primary_meals[GlucoseID == '001', meal_id]))
  rates <- result$table2$participant_rates
  for (col in c('tp', 'fp', 'fn')) {
    original <- clean$subjects[[col]][match(rates$GlucoseID, clean$subjects$GlucoseID)]
    stopifnot(identical(rates[[col]], original),
      identical(is.na(rates[[paste0(col, '_per_day')]]), is.na(original)))
  }
  for (arm in names(result$s3)) {
    fixed <- result$s3[[arm]]
    stopifnot(fixed$participant_rates[GlucoseID == '021', tp] > ledger[GlucoseID == '021', original_tp],
      identical(fixed$models$sample$meals$meal_id, x$fixed[[arm]]$meals$meal_id))
  }
  stopifnot(sum(result$s4$half$sample$meals$GlucoseID == '021') > ledger[GlucoseID == '021', original_tp],
    identical(fixed_parameters(analysis_subjects(clean$subjects), clean$primary_meals),
      lapply(result$s3, `[[`, 'settings')),
    identical(as.data.frame(clean$subjects), as.data.frame(before$subjects)),
    identical(as.data.frame(clean$primary_meals), as.data.frame(before$primary_meals)))
}

check_parameter_contributors <- function(arm, expected) {
  cols <- c('trigger_rate_mgdl_per_min', 'confirm_rise_mgdl', 'consecutive_increase_n', 'blackout_min')
  stopifnot(identical(names(arm$parameter_contributors), cols),
    identical(arm$participant_ids, expected$GlucoseID))
  for (col in cols) {
    used <- !is.na(expected[[col]])
    contributors <- arm$parameter_contributors[[col]]
    stopifnot(identical(contributors$participant_ids, expected$GlucoseID[used]),
      contributors$n_subjects == sum(used), !anyDuplicated(contributors$participant_ids),
      identical(arm$means[[col]], mean(expected[[col]][used])))
  }
}

check_s3_contributors <- function(x, y) {
  s <- x$subjects
  m <- x$primary_meals
  eligible_ids <- unique(m$GlucoseID[!is.na(m$NetCarbs) & m$NetCarbs >= 30 & m$NetCarbs <= 90])
  pool <- s[s$GlucoseID %in% eligible_ids & s$Diab_status %in% c('0', '1') & s$n_gold_meals > 0 &
    complete.cases(s[, .(age4, sex, smoking)])]
  groups <- c('Normal', 'Prediabetes')
  eval_ids <- sort(pool$GlucoseID)
  check_statistic_keys('S3 arms', names(y$s3), names(x$fixed))
  for (name in names(x$fixed)) {
    arm <- y$s3[[name]]
    expected <- if (name == 'overall_average') pool else pool[pool$Diab_status == '0']
    check_parameter_contributors(arm, expected)
    stopifnot(arm$n_subjects_for_average == nrow(expected))
    stopifnot('S3 evaluation IDs' = identical(arm$evaluation_participant_ids, eval_ids),
      'S3 participant-rate IDs' = identical(arm$participant_rates$GlucoseID, eval_ids),
      arm$n_subjects_for_evaluation == 36L, sum(arm$participant_rates$tp == 0L) == 1L)
    check_statistic_keys(paste('S3', name, 'performance groups'), arm$performance$dx, groups)
    days <- vapply(pool$GlucoseID, function(id) {
      length(unique(x$reference_meals$meal_date[x$reference_meals$GlucoseID == id]))
    }, integer(1L))
    for (status in groups) {
      in_group <- pool$Diab_status == if (status == 'Normal') '0' else '1'
      stopifnot(arm$performance[dx == status, n_subjects] == sum(in_group),
        arm$performance[dx == status, total_asa24_subject_days] == sum(days[in_group]))
    }
  }
  invisible(pool)
}

check_s3_averaging_and_replay <- function(x, baseline) {
  modified <- data.table::copy(x)
  modified$subjects[Diab_status == '1' & GlucoseID != '021', confirm_rise_mgdl := NA_real_]
  y <- do.call(run_manuscript_statistics, modified)
  pool <- check_s3_contributors(modified, y)
  overall <- y$s3$overall_average
  normal <- y$s3$normoglycemia_average
  stopifnot(overall$n_subjects_for_average == 36L,
    overall$parameter_contributors$confirm_rise_mgdl$n_subjects == 18L,
    abs(overall$means$confirm_rise_mgdl - 23.988582590168033) < 1e-12,
    normal$n_subjects_for_average == 17L,
    normal$parameter_contributors$confirm_rise_mgdl$n_subjects == 17L,
    abs(normal$means$confirm_rise_mgdl - 23.534478432622137) < 1e-12)
  for (variant in list(list(input = x, output = baseline), list(input = modified, output = y))) {
    params <- fixed_parameters(analysis_subjects(variant$input$subjects), variant$input$primary_meals)
    driver_params <- lapply(variant$output$s3, `[[`, 'settings')
    stopifnot(identical(params, driver_params))
    for (settings in c(params, driver_params)) {
      replay <- run_participant(file.path('data', 'example', 'synthetic_cgm.csv'),
        file.path('data', 'example', 'synthetic_meals_nutrients.csv'), 'nutrients', params = settings)
      stopifnot(identical(replay$params, settings), settings$blackout_min == 120,
        settings$confirm_window_min == 60, is.null(replay$grid_scores), is.null(replay$reason),
        replay$counts[, tp == 22L & fp == 1L & fn == 1L & abs(score - 0.753623188405797) < 1e-12])
    }
  }

  mixed <- analysis_subjects(pool)
  mixed[GlucoseID == '001', trigger_rate_mgdl_per_min := NA_real_]
  mixed[GlucoseID == '002', consecutive_increase_n := NA_integer_]
  mixed[GlucoseID == '004', blackout_min := NA_real_]
  averaged <- fixed_parameter_means(mixed)
  check_parameter_contributors(averaged$overall_average, mixed)
  check_parameter_contributors(averaged$normoglycemia_average, mixed[Diab_status == '0'])

  expect_error_message('Empty overall pool', fixed_parameter_means(mixed[0]),
    'overall_average: empty averaging pool')
  expect_error_message('Empty Normal pool', fixed_parameter_means(mixed[dx != 'Normal']),
    'normoglycemia_average: empty averaging pool')
  bad <- data.table::copy(mixed)
  bad[, trigger_rate_mgdl_per_min := NA_real_]
  expect_error_message('No available overall rate', fixed_parameter_means(bad),
    'overall_average: trigger_rate_mgdl_per_min has no available contributors')
  bad <- data.table::copy(mixed)
  bad[dx == 'Normal', confirm_rise_mgdl := NA_real_]
  expect_error_message('No available Normal rise', fixed_parameter_means(bad),
    'normoglycemia_average: confirm_rise_mgdl has no available contributors')
  bad <- data.table::copy(mixed)
  bad[GlucoseID %in% c('001', '002'), blackout_min := c(60, 180)]
  expect_error_message('Offsetting blackouts', fixed_parameter_means(bad), 'blackout_min must be 120')
  invalid <- list(trigger_rate_mgdl_per_min = c(-0.1, Inf), confirm_rise_mgdl = c(0, -1, Inf),
    consecutive_increase_n = c(0, 2.5, 9), blackout_min = 60)
  for (col in names(invalid)) for (value in invalid[[col]]) {
    bad <- data.table::copy(mixed)
    bad[, (col) := replace(as.numeric(get(col)), 1L, value)]
    expect_error_message('Invalid observed setting', fixed_parameter_means(bad), paste(col, 'must be'))
  }
  bad <- data.table::copy(x)
  bad$subjects[GlucoseID == '001', blackout_min := 60]
  expect_error_message('Invalid blackout via statistics driver', do.call(run_manuscript_statistics, bad),
    'blackout_min must be 120')
  expect_error_message('Invalid blackout via settings preparation',
    fixed_parameters(analysis_subjects(bad$subjects), bad$primary_meals), 'blackout_min must be 120')
}
