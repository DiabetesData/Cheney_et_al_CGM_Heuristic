# Inputs are analysis tables supplied by the caller; these functions read no files.
published_outcomes <- function() c('g_baseline', 'slope_up_mgdl_per_min', 't_to_peak_min',
  'g_peak', 'delta_peak', 'delta_2h', 'slope_down_mgdl_per_min', 'peak_to_half_min',
  't_back_to_baseline_min', 'auc_pos_2h', 'auc_pos_4h')

analysis_subjects <- function(subjects) {
  s <- data.table::copy(data.table::as.data.table(subjects))
  stopifnot(!anyNA(s$GlucoseID), !anyDuplicated(s$GlucoseID))
  s[, GlucoseID := as.character(GlucoseID)]
  s <- s[as.character(Diab_status) %in% c('0', '1') & !is.na(n_gold_meals) & n_gold_meals > 0]
  s[, `:=`(dx = factor(as.character(Diab_status), levels = c('0', '1'), labels = c('Normal', 'Prediabetes')),
    age4 = as.numeric(age4), sex = factor(as.character(sex)),
    smoking = factor(as.character(smoking), levels = c('0', '1')))]
  s
}

model_meals <- function(subjects, meals) {
  s <- subjects[!is.na(age4) & !is.na(sex) & !is.na(smoking)]
  m <- data.table::copy(data.table::as.data.table(meals))
  stopifnot(all(c('GlucoseID', 'NetCarbs', published_outcomes()) %in% names(m)))
  m[, GlucoseID := as.character(GlucoseID)]
  m <- m[GlucoseID %in% s$GlucoseID & !is.na(NetCarbs) & NetCarbs >= 30 & NetCarbs <= 90]
  m <- merge(m, s, by = 'GlucoseID')
  m[, netcarbs_c := NetCarbs - mean(NetCarbs)]
  m
}

fit_outcomes <- function(m, model = 'primary', with_bmi = FALSE) {
  needed <- c('lme4', 'lmerTest')
  missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop('Mixed-effects models require: ', paste(missing, collapse = ', '), call. = FALSE)
  rows <- lapply(published_outcomes(), function(metric) {
    d <- m[is.finite(get(metric))]
    label <- paste(model, metric, sep = '/')
    if (nrow(d) < 5L || data.table::uniqueN(d$GlucoseID) < 2L || data.table::uniqueN(d$dx) < 2L) {
      stop(label, ': insufficient outcome-complete meals, participants or groups.', call. = FALSE)
    }
    formula <- stats::as.formula(paste0(metric,
      ' ~ dx * netcarbs_c + age4 + sex + smoking', if (with_bmi) ' + BMI4' else '', ' + (1 | GlucoseID)'))
    warnings <- character()
    capture_warning <- function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart('muffleWarning')
    }
    fit <- withCallingHandlers(lmerTest::lmer(formula, data = d, na.action = stats::na.fail),
      warning = capture_warning)
    if (length(attr(lme4::getME(fit, 'X'), 'col.dropped'))) {
      stop(label, ': rank-deficient fixed effects.', call. = FALSE)
    }
    co <- withCallingHandlers(summary(fit, ddf = 'Satterthwaite')$coefficients,
      warning = capture_warning)
    terms <- c(dx = 'dxPrediabetes', netcarbs = 'netcarbs_c', interaction = 'dxPrediabetes:netcarbs_c')
    if (!terms[['interaction']] %in% rownames(co)) terms[['interaction']] <- 'netcarbs_c:dxPrediabetes'
    if (with_bmi) terms <- c(terms, bmi = 'BMI4')
    if (!all(terms %in% rownames(co)) || any(!is.finite(co[terms, ])) || any(co[terms, 'df'] <= 0)) {
      stop(label, ': missing or invalid model inference.', call. = FALSE)
    }
    opt <- fit@optinfo$conv
    messages <- as.character(unlist(opt$lme4$messages))
    singular <- lme4::isSingular(fit)
    convergence <- messages[!startsWith(messages, 'boundary (singular) fit:')]
    result <- data.table::data.table(model = model, metric = metric,
      n_meals = nrow(d), n_subjects = data.table::uniqueN(d$GlucoseID),
      n_normal = data.table::uniqueN(d$GlucoseID[d$dx == 'Normal']),
      n_prediabetes = data.table::uniqueN(d$GlucoseID[d$dx == 'Prediabetes']),
      n_meals_normal = sum(d$dx == 'Normal'), n_meals_prediabetes = sum(d$dx == 'Prediabetes'),
      singular = singular, converged = all(opt$opt == 0) && !length(convergence),
      optimizer_code = opt$opt, convergence_messages = paste(messages, collapse = '; '),
      warnings = paste(unique(warnings), collapse = '; '))
    fields <- c(estimate = 'Estimate', se = 'Std. Error', df = 'df', p = 'Pr(>|t|)')
    for (term in names(terms)) {
      value <- co[terms[[term]], ]
      for (field in names(fields)) result[[paste0(term, '_', field)]] <- unname(value[fields[[field]]])
      half_width <- stats::qt(.975, value['df']) * value['Std. Error']
      result[[paste0(term, '_ci_low')]] <- unname(value['Estimate'] - half_width)
      result[[paste0(term, '_ci_high')]] <- unname(value['Estimate'] + half_width)
    }
    result
  })
  out <- data.table::rbindlist(rows)
  for (term in c('dx', 'netcarbs', 'interaction')) out[[paste0(term, '_p_fdr')]] <- stats::p.adjust(out[[paste0(term, '_p')]], 'BH')
  out
}

primary_models <- function(subjects, meals) fit_outcomes(model_meals(subjects, meals))

bmi_model_meals <- function(m) {
  m <- data.table::copy(m)
  m[, BMI4 := suppressWarnings(as.numeric(BMI4))]
  m[is.finite(BMI4) & BMI4 > 0]
}

fit_bmi_models <- function(m) {
  data.table::rbindlist(list(fit_outcomes(m, 'bmi_complete_no_bmi'),
    fit_outcomes(m, 'bmi_adjusted', with_bmi = TRUE)), fill = TRUE)
}

bmi_models <- function(subjects, meals) fit_bmi_models(bmi_model_meals(model_meals(subjects, meals)))

participant_means <- function(subjects, meals) {
  m <- data.table::as.data.table(meals)[GlucoseID %in% subjects$GlucoseID &
    !is.na(NetCarbs) & NetCarbs >= 30 & NetCarbs <= 90]
  avg <- function(v) if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE)
  m[, c(list(mean_netcarbs = avg(NetCarbs), n_eligible_meals = .N),
    lapply(.SD, avg)), by = GlucoseID, .SDcols = published_outcomes()]
}

figure4_participant_data <- function(subjects, meals) {
  s <- subjects[!is.na(age4) & !is.na(sex) & !is.na(smoking) & !is.na(PMM_GLUC)]
  f <- participant_means(s, meals)
  f <- merge(f, s[, .(GlucoseID, dx)], by = 'GlucoseID')
  pooled_figure4_join(f, s)
}

mmtt_models <- function(subjects, meals) pooled_figure4_fit(figure4_participant_data(subjects, meals))

reclassify_mmtt <- function(subjects) {
  s <- data.table::copy(subjects)
  s[, dx := as.character(dx)]
  changed <- s[dx == 'Normal' & !is.na(PMM_GLUC) & PMM_GLUC > 140, .N]
  s[dx == 'Normal' & !is.na(PMM_GLUC) & PMM_GLUC > 140, dx := 'Prediabetes']
  s[, dx := factor(dx, levels = c('Normal', 'Prediabetes'))]
  list(subjects = s, counts = s[, .(N = .N), by = dx], n_reclassified = changed)
}

detector_parameter_columns <- function() c('trigger_rate_mgdl_per_min', 'confirm_rise_mgdl',
  'consecutive_increase_n', 'blackout_min')

primary_match_reconciliation <- function(subjects, primary_meals, reference_counts) {
  ids <- subjects$GlucoseID
  original_count <- function(name) {
    v <- subjects[[name]]
    if (is.null(v)) return(rep(NA_integer_, length(ids)))
    if (!is.numeric(v) || is.complex(v) || any(v < 0 | is.infinite(v) | v != floor(v), na.rm = TRUE)) {
      stop('subjects: ', name, ' must contain nonnegative integer counts or NA.', call. = FALSE)
    }
    v
  }
  tp <- original_count('tp')
  fn <- original_count('fn')
  supplied <- tabulate(match(primary_meals$GlucoseID, ids), nbins = length(ids))
  check <- function(bad, reason) {
    i <- which(bad)[1L]
    if (!is.na(i)) {
      stop('primary_meals: GlucoseID ', ids[i], ': ', reason, ' (', supplied[i],
        ' supplied primary rows, TP = ', tp[i], ', FN = ', fn[i],
        ', prepared references = ', reference_counts[i], ').', call. = FALSE)
    }
  }
  check(tp > reference_counts | fn > reference_counts, 'known TP or FN exceeds prepared references')
  check(as.double(tp) + fn != reference_counts, 'known TP + FN must agree with prepared reference counts')
  check(supplied > tp, 'supplied primary rows exceed known TP')
  check(is.na(tp) & supplied > reference_counts - data.table::fcoalesce(as.double(fn), 0),
    'supplied primary rows exceed the reference bound for unknown TP')
  shortfall <- tp - supplied
  data.table::data.table(GlucoseID = ids, original_tp = tp, n_supplied_primary_rows = supplied,
    shortfall = shortfall, status = data.table::fcase(
      is.na(tp), 'unknown', shortfall > 0, 'deficit', default = 'agreement'))
}

fixed_parameter_means <- function(eligible) {
  if (anyNA(eligible$GlucoseID) || anyDuplicated(eligible$GlucoseID)) {
    stop('S3 averaging requires one row per participant.', call. = FALSE)
  }
  pools <- list(overall_average = eligible, normoglycemia_average = eligible[dx == 'Normal'])
  cols <- detector_parameter_columns()
  lapply(stats::setNames(names(pools), names(pools)), function(arm) {
    s <- pools[[arm]]
    label <- paste0('S3/', arm, ': ')
    if (!nrow(s)) stop(label, 'empty averaging pool.', call. = FALSE)
    contributors <- lapply(stats::setNames(cols, cols), function(col) {
      v <- s[[col]]
      if (!is.numeric(v) || is.complex(v) || !is.null(dim(v))) {
        stop(label, col, ' must be numeric with NA for missing values.', call. = FALSE)
      }
      observed <- which(!is.na(v))
      if (!length(observed)) stop(label, col, ' has no available contributors.', call. = FALSE)
      values <- v[observed]
      valid <- is.finite(values) & switch(col,
        trigger_rate_mgdl_per_min = values >= 0,
        confirm_rise_mgdl = values > 0,
        consecutive_increase_n = values %in% 1:8,
        blackout_min = values == 120)
      if (!all(valid)) {
        i <- observed[which(!valid)[1L]]
        requirement <- switch(col,
          trigger_rate_mgdl_per_min = 'finite and nonnegative',
          confirm_rise_mgdl = 'finite and positive',
          consecutive_increase_n = 'a whole number from 1 to 8',
          blackout_min = '120 minutes')
        stop(label, col, ' must be ', requirement, ' (GlucoseID ', s$GlucoseID[i],
          ', supplied ', v[i], ').', call. = FALSE)
      }
      list(n_subjects = length(observed), participant_ids = s$GlucoseID[observed])
    })
    p <- lapply(as.list(s)[cols], mean, na.rm = TRUE)
    fixed <- p
    fixed$consecutive_increase_n <- as.integer(round(p$consecutive_increase_n))
    fixed$confirm_window_min <- 60
    list(participant_ids = s$GlucoseID, means = p, settings = .validate_fixed_detector_params(fixed),
      parameter_contributors = contributors)
  })
}

fixed_parameters <- function(subjects, primary_meals) {
  primary_match_reconciliation(subjects, primary_meals, subjects$n_gold_meals)
  subject_cols <- c('GlucoseID', 'age4', 'sex', 'smoking')
  meal_cols <- c('GlucoseID', 'NetCarbs', published_outcomes())
  meals <- data.table::as.data.table(primary_meals)
  modeled <- model_meals(subjects[, subject_cols, with = FALSE], meals[, meal_cols, with = FALSE])
  eligible <- subjects$GlucoseID %in% modeled$GlucoseID
  lapply(fixed_parameter_means(subjects[eligible]), `[[`, 'settings')
}

welch_comparisons <- function(data, columns) {
  d <- data.table::as.data.table(data)
  missing <- setdiff(c('dx', columns), names(d))
  if (length(missing)) stop('Welch comparisons: missing columns: ', paste(missing, collapse = ', '), call. = FALSE)
  normal <- which(d$dx == 'Normal')
  prediabetes <- which(d$dx == 'Prediabetes')
  out <- data.table::rbindlist(lapply(columns, function(metric) {
    values <- d[[metric]]
    one <- values[normal]; two <- values[prediabetes]
    one <- one[is.finite(one)]; two <- two[is.finite(two)]
    # Keep the descriptive row when the Welch contrast cannot be estimated.
    test <- tryCatch(stats::t.test(two, one, var.equal = FALSE), error = function(e) NULL)
    difference <- if (is.null(test)) NA_real_ else mean(two) - mean(one)
    if (is.null(test)) test <- list(conf.int = c(NA_real_, NA_real_), parameter = NA_real_, p.value = NA_real_)
    data.table::data.table(metric = metric, mean_normal = mean(one), mean_prediabetes = mean(two),
      n_normal = length(one), n_prediabetes = length(two), sd_normal = stats::sd(one), sd_prediabetes = stats::sd(two),
      difference = difference, ci_low = test$conf.int[1], ci_high = test$conf.int[2],
      df = unname(test$parameter), p = test$p.value)
  }))
  out[, p_fdr := NA_real_]
  out[!is.na(p), p_fdr := stats::p.adjust(p, 'BH')]
  out
}

detector_rates <- function(subjects) {
  p <- data.table::copy(subjects)
  if (any(!is.finite(p$n_asa24_days) | p$n_asa24_days <= 0)) stop('Invalid prepared reference-day counts.', call. = FALSE)
  for (kind in c('tp', 'fp', 'fn')) p[, (paste0(kind, '_per_day')) := get(kind) / n_asa24_days]
  p
}

detector_comparisons <- function(subjects) {
  parameter <- welch_comparisons(subjects, c('best_score',
    setdiff(detector_parameter_columns(), 'blackout_min')))
  p <- detector_rates(subjects)
  performance <- welch_comparisons(p, c('tp', 'fp', 'fn', 'tp_per_day', 'fp_per_day', 'fn_per_day'))
  list(parameters = parameter, performance = performance)
}

display_coefficients <- function(results) {
  out <- data.table::copy(results)
  for (term in c('netcarbs', 'interaction')) for (field in c('estimate', 'ci_low', 'ci_high')) {
    column <- paste0(term, '_', field)
    data.table::set(out, j = column, value = out[[column]] * 15)
  }
  out
}

meal_descriptives <- function(subjects, meals) {
  means <- participant_means(subjects, meals)
  means <- merge(means, subjects[, .(GlucoseID, dx)], by = 'GlucoseID')
  data.table::rbindlist(lapply(c('mean_netcarbs', published_outcomes()), function(metric) {
    means[is.finite(get(metric)), .(N = .N, mean = mean(get(metric)), sd = stats::sd(get(metric))),
      by = dx][, metric := metric][]
  }))
}

demographic_descriptives <- function(subjects, numeric_columns, categorical_columns) {
  numeric <- data.table::rbindlist(lapply(numeric_columns, function(column) {
    subjects[!is.na(get(column)), .(N = .N, mean = mean(as.numeric(get(column)), na.rm = TRUE),
      sd = stats::sd(as.numeric(get(column)), na.rm = TRUE)), by = dx][, variable := column][]
  }))
  categorical <- data.table::rbindlist(lapply(categorical_columns, function(column) {
    counts <- subjects[!is.na(get(column)), .(N = .N), by = .(dx, value = get(column))]
    denominator <- subjects[, .(group_N = .N), by = dx]
    counts <- merge(counts, denominator, by = 'dx')
    counts[, `:=`(percent = 100 * N / group_N, variable = column)]
    counts[, group_N := NULL][]
  }))
  list(numeric = numeric, categorical = categorical)
}
