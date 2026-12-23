# From the repository root, source setup.R and then this file. No analyses run on source().
manuscript_input <- function(x, label, key, numeric = character(), codes = list(), extra = character()) {
  columns <- c(key, numeric, names(codes), extra)
  if (!is.data.frame(x) || anyDuplicated(names(x))) {
    stop(label, ': expected a table with unique column names.', call. = FALSE)
  }
  absent <- setdiff(columns, names(x))
  if (length(absent)) stop(label, ': missing columns: ', paste(absent, collapse = ', '), call. = FALSE)
  d <- data.table::copy(data.table::as.data.table(x)[, columns, with = FALSE])
  for (col in key) {
    v <- d[[col]]
    if (!is.character(v) || anyNA(v) || any(!nzchar(v) | trimws(v) != v)) {
      stop(label, ': ', col, ' must be nonblank text with no edge whitespace.', call. = FALSE)
    }
  }
  if (anyDuplicated(d, by = key)) stop(label, ': duplicate key.', call. = FALSE)
  for (col in numeric) {
    v <- d[[col]]
    if (!is.numeric(v) || any(is.infinite(v))) {
      stop(label, ': ', col, ' must be numeric (finite or NA).', call. = FALSE)
    }
  }
  for (col in names(codes)) {
    v <- as.character(d[[col]])
    if (any(!is.na(v) & !v %in% codes[[col]])) {
      stop(label, ': invalid ', col, ' code.', call. = FALSE)
    }
    data.table::set(d, j = col, value = v)
  }
  d
}

manuscript_counts <- function(d, columns, label, allow_missing = FALSE) {
  for (col in columns) {
    v <- d[[col]]
    if ((!allow_missing && anyNA(v)) || any(v < 0 | v != floor(v), na.rm = TRUE)) {
      stop(label, ': ', col, ' must contain nonnegative integer counts',
        if (allow_missing) ' or NA' else '', '.', call. = FALSE)
    }
  }
}

manuscript_meals <- function(x, label, ids) {
  m <- manuscript_input(x, label, c('GlucoseID', 'meal_id'), c('NetCarbs', published_outcomes()))
  if (!all(m$GlucoseID %in% ids)) stop(label, ': unmatched participant ID.', call. = FALSE)
  if (any(m$NetCarbs < 15, na.rm = TRUE)) stop(label, ': known net carbohydrate must be at least 15 g.', call. = FALSE)
  if (any(m$peak_to_half_min <= 0, na.rm = TRUE)) stop(label, ': peak-to-half time must be positive or missing.', call. = FALSE)
  m
}

manuscript_named_inputs <- function(x, keys, label) {
  if (!is.list(x) || is.data.frame(x) || length(x) != length(keys) || !setequal(names(x), keys) ||
      any(vapply(x, is.null, logical(1)))) {
    stop(label, ': supply separate inputs named ', paste(keys, collapse = ', '), '.', call. = FALSE)
  }
  x[keys]
}

manuscript_model_sample <- function(s, meals) {
  m <- model_meals(s, meals)
  if (!nrow(m)) stop('No matched meals qualify for this mixed-model sample.', call. = FALSE)
  ledger <- meals[, .(GlucoseID, meal_id, NetCarbs)]
  covariate_ids <- s[!is.na(age4) & !is.na(sex) & !is.na(smoking), GlucoseID]
  ledger[, exclusion := data.table::fcase(
    !GlucoseID %in% s$GlucoseID, 'outside_analysis_cohort',
    !GlucoseID %in% covariate_ids, 'missing_model_covariate',
    is.na(NetCarbs), 'missing_net_carbohydrate',
    NetCarbs < 30 | NetCarbs > 90, 'outside_30_to_90_g',
    default = NA_character_)]
  participant <- s[, .(GlucoseID, dx, n_input_meals = 0L, n_eligible_meals = 0L)]
  participant[ledger[, .N, by = GlucoseID], n_input_meals := i.N, on = 'GlucoseID']
  participant[m[, .N, by = GlucoseID], n_eligible_meals := i.N, on = 'GlucoseID']
  participant[, exclusion := data.table::fcase(
    !GlucoseID %in% covariate_ids, 'missing_model_covariate',
    n_input_meals == 0L, 'no_matched_meals',
    n_eligible_meals == 0L, 'no_eligible_matched_meals',
    default = NA_character_)]
  for (metric in published_outcomes()) {
    ledger[, (metric) := is.na(exclusion) & is.finite(meals[[metric]])]
  }
  list(meals = m, sample = list(participants = participant, meals = ledger),
    center_g = mean(m$NetCarbs))
}

manuscript_model_result <- function(selected, model, bmi = FALSE) {
  raw <- if (bmi) fit_bmi_models(selected$meals) else fit_outcomes(selected$meals, model)
  list(raw = raw, display = display_coefficients(raw),
    center_g = selected$center_g, sample = selected$sample)
}

run_manuscript_statistics <- function(subjects, reference_meals, primary_meals, fixed, finer_grids) {
  count_cols <- c('tp', 'fp', 'fn')
  demographic_num <- c('age4', 'BMI4', 'HbA1c', 'Ven_glucose', 'ndays', 'n_asa24_days', 'n_asa24_meals')
  demographic_cat <- c('sex', 'smoking', 'Race_Eth_sum', 'Fasting')
  s <- manuscript_input(subjects, 'subjects', 'GlucoseID',
    c(setdiff(demographic_num, c('n_asa24_days', 'n_asa24_meals')), 'n_gold_meals', 'PMM_GLUC',
      'GLUCOSE', 'best_score', detector_parameter_columns(), count_cols),
    codes = list(Diab_status = c('0', '1', '2'), sex = c('1', '2'), smoking = c('0', '1'),
      Race_Eth_sum = as.character(1:7), Fasting = c('0', '1')))
  manuscript_counts(s, c('n_gold_meals', count_cols), 'subjects', allow_missing = TRUE)
  ids <- s$GlucoseID
  refs <- manuscript_input(reference_meals, 'reference_meals', c('GlucoseID', 'reference_id'),
    'NetCarbs', extra = 'meal_date')
  date_days <- unclass(refs$meal_date)
  date_storage_ok <- inherits(refs$meal_date, 'Date') &&
    typeof(date_days) %in% c('integer', 'double') && is.null(dim(date_days))
  bad_date <- if (date_storage_ok) which(!is.finite(date_days) | date_days != floor(date_days))[1L] else 1L
  if (!is.na(bad_date)) {
    stop('reference_meals: meal_date must be an R Date with finite whole-day storage',
      if (nrow(refs)) paste0(' (GlucoseID ', refs$GlucoseID[bad_date],
        ', reference_id ', refs$reference_id[bad_date], ')'), '.', call. = FALSE)
  }
  if (!all(refs$GlucoseID %in% ids) || anyNA(refs$NetCarbs) || any(refs$NetCarbs < 15)) {
    stop('reference_meals: supply known participant IDs and net carbohydrate >= 15 g.', call. = FALSE)
  }
  s[, `:=`(n_asa24_days = 0L, n_asa24_meals = 0L)]
  s[refs[, .(days = data.table::uniqueN(meal_date), meals = .N), by = GlucoseID],
    `:=`(n_asa24_days = i.days, n_asa24_meals = i.meals), on = 'GlucoseID']
  bad_refs <- s[n_asa24_meals != data.table::fcoalesce(as.numeric(n_gold_meals), 0)]
  if (nrow(bad_refs)) {
    stop('subjects: prepared reference counts must agree with n_gold_meals (GlucoseID ',
      bad_refs$GlucoseID[1L], ', prepared references = ', bad_refs$n_asa24_meals[1L],
      ', n_gold_meals = ', bad_refs$n_gold_meals[1L], ').', call. = FALSE)
  }
  primary <- manuscript_meals(primary_meals, 'primary_meals', ids)
  reconciliation <- primary_match_reconciliation(s, primary, s$n_asa24_meals)
  s <- analysis_subjects(s)
  if (data.table::uniqueN(s$dx) != 2L) stop('Both manuscript glycemic status groups are required.', call. = FALSE)
  primary_sample <- manuscript_model_sample(s, primary)
  eval_s <- s[GlucoseID %in% primary_sample$meals$GlucoseID]

  fixed <- manuscript_named_inputs(fixed, c('overall_average', 'normoglycemia_average'), 'fixed')
  fixed <- lapply(names(fixed), function(name) {
    label <- paste('fixed', name, sep = '/')
    scenario <- manuscript_named_inputs(fixed[[name]], c('meals', 'counts'), label)
    m <- manuscript_meals(scenario$meals, paste0(label, '/meals'), eval_s$GlucoseID)
    p <- manuscript_input(scenario$counts, paste0(label, '/counts'), 'GlucoseID', count_cols)
    manuscript_counts(p, count_cols, label)
    if (!setequal(p$GlucoseID, eval_s$GlucoseID)) stop(label, ': counts must cover the cleaned primary cohort.', call. = FALSE)
    p <- merge(p, eval_s[, .(GlucoseID, dx, n_asa24_days, n_asa24_meals)], by = 'GlucoseID')
    p[, n_matched_rows := 0L]
    p[m[, .N, by = GlucoseID], n_matched_rows := i.N, on = 'GlucoseID']
    if (any(p$tp + p$fn != p$n_asa24_meals | p$tp != p$n_matched_rows)) {
      stop(label, ': TP/FN counts disagree with the prepared meals.', call. = FALSE)
    }
    list(meals = m, counts = p)
  }) |> stats::setNames(c('overall_average', 'normoglycemia_average'))
  finer_grids <- manuscript_named_inputs(finer_grids, c('half', 'quarter'), 'finer_grids')
  for (name in names(finer_grids)) {
    label <- paste0('finer_grids/', name)
    m <- manuscript_meals(finer_grids[[name]], label, s$GlucoseID)
    matched <- m[, .(supplied = .N), by = GlucoseID]
    available <- s$n_asa24_meals[match(matched$GlucoseID, s$GlucoseID)]
    excess <- which(matched$supplied > available)[1L]
    if (!is.na(excess)) {
      stop(label, ': GlucoseID ', matched$GlucoseID[excess], ' has ', matched$supplied[excess],
        ' supplied matched rows but only ', available[excess], ' prepared references.', call. = FALSE)
    }
    finer_grids[[name]] <- m
  }
  settings <- fixed_parameter_means(eval_s)

  features <- figure4_participant_data(s, primary)
  mmt <- features[!is.na(features$g_baseline), , drop = FALSE]
  demographics <- demographic_descriptives(s, demographic_num, demographic_cat)
  demographics$numeric <- data.table::rbindlist(list(demographics$numeric,
    demographic_descriptives(data.table::as.data.table(mmt), 'PMM_GLUC', character())$numeric))
  table1 <- c(list(cohort = s[, .(N = .N), by = dx],
    meals = meal_descriptives(s, primary), mmtt_participant_ids = mmt$GlucoseID), demographics)
  table2 <- detector_comparisons(s)
  table2$blackout <- demographic_descriptives(s, 'blackout_min', character())$numeric
  table2$participant_rates <- detector_rates(s[, .(GlucoseID, dx, n_asa24_days, n_asa24_meals, tp, fp, fn)])
  figure4 <- list(coefficients = pooled_figure4_fit(features), participant_features = features)

  table3 <- manuscript_model_result(primary_sample, 'primary')
  table3$match_reconciliation <- reconciliation
  reclassified <- reclassify_mmtt(s)
  s1 <- list(counts = reclassified$counts, n_reclassified = reclassified$n_reclassified,
    participant_ids = reclassified$subjects[, .(GlucoseID, original_status = s$dx, reclassified_status = dx)])
  s2 <- if (reclassified$n_reclassified > 0L) {
    manuscript_model_result(manuscript_model_sample(reclassified$subjects, primary), 'reclassified')
  } else {
    list(reason = 'no_reclassification', raw = table3$raw[0], display = table3$display[0])
  }
  s3 <- lapply(names(fixed), function(name) {
    rates <- detector_rates(fixed[[name]]$counts)
    rate_cols <- c('tp_per_day', 'fp_per_day', 'fn_per_day')
    performance <- rates[, c(list(n_subjects = .N, total_asa24_subject_days = sum(n_asa24_days)),
      lapply(.SD, mean), stats::setNames(lapply(.SD, stats::sd), paste0(rate_cols, '_sd'))),
      by = dx, .SDcols = rate_cols]
    c(settings[[name]], list(n_subjects_for_average = length(settings[[name]]$participant_ids),
      n_subjects_for_evaluation = nrow(rates), evaluation_participant_ids = rates$GlucoseID,
      participant_rates = rates, performance = performance,
      models = manuscript_model_result(manuscript_model_sample(eval_s, fixed[[name]]$meals), name)))
  }) |> stats::setNames(names(fixed))
  s4 <- list(original = table3)
  for (name in names(finer_grids)) {
    s4[[name]] <- manuscript_model_result(manuscript_model_sample(s, finer_grids[[name]]), name)
  }
  bmi_sample <- primary_sample
  bmi_sample$meals <- bmi_model_meals(primary_sample$meals)
  bmi_sample$sample$participants <- data.table::copy(bmi_sample$sample$participants)
  bmi_sample$sample$meals <- data.table::copy(bmi_sample$sample$meals)
  invalid <- eval_s[!is.finite(BMI4) | BMI4 <= 0, GlucoseID]
  bmi_sample$sample$participants[GlucoseID %in% invalid,
    `:=`(exclusion = 'missing_or_invalid_bmi', n_eligible_meals = 0L)]
  bmi_sample$sample$meals[GlucoseID %in% invalid & is.na(exclusion),
    c('exclusion', published_outcomes()) := c(list('missing_or_invalid_bmi'), as.list(rep(FALSE, length(published_outcomes()))))]
  s5 <- manuscript_model_result(bmi_sample, 'bmi', bmi = TRUE)
  list(table1 = table1, table2 = table2, table3 = table3, figure4 = figure4,
    s1 = s1, s2 = s2, s3 = s3, s4 = s4, s5 = s5)
}
