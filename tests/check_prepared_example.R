prepared_near <- function(actual, expected) {
  stopifnot(isTRUE(all.equal(actual, expected, tolerance = 1e-10, scale = 1)))
}

check_prepared_reconciliation <- function(result, ids) {
  ledger <- result$table3$match_reconciliation
  stopifnot('Prepared primary reconciliation IDs' = identical(ledger$GlucoseID, ids),
    all(ledger$status == 'agreement'))
}

check_prepared_s3_performance <- function(arm, name) {
  performance <- arm$performance
  check_statistic_keys(paste('Prepared S3', name, 'performance groups'), performance$dx,
    c('Normal', 'Prediabetes'))
  stopifnot(performance[dx == 'Normal', total_asa24_subject_days] == 81L,
    performance[dx == 'Prediabetes', total_asa24_subject_days] == 88L)
}

check_prepared_matches <- function(arm, refs, ids) {
  stopifnot(identical(arm$counts$GlucoseID, ids), length(arm$traces) == nrow(arm$meals),
    identical(arm$meals$GlucoseID, arm$matches$GlucoseID),
    identical(arm$meals$meal_id, arm$matches$reference_id),
    identical(arm$meals$NetCarbs, arm$matches$NetCarbs))
  for (id in ids) {
    r <- refs[GlucoseID == id]
    m <- arm$matches[GlucoseID == id]
    detections <- sort(c(m$detected_time, arm$false_positives[GlucoseID == id, detected_time]))
    stopifnot(!anyDuplicated(detections), !is.unsorted(r$reported_time, strictly = TRUE),
      all(diff(as.numeric(detections)) >= 115 * 60))
    offsets <- outer(as.numeric(r$reported_time), as.numeric(detections), function(r, d) (d - r) / 60)
    within <- abs(offsets) <= 60
    stopifnot(all(rowSums(within) <= 1L), all(colSums(within) <= 1L))
    pairs <- which(within, arr.ind = TRUE)
    tp <- nrow(pairs); fn <- nrow(r) - tp; fp <- length(detections) - tp
    stopifnot(identical(r$reference_id[pairs[, 1L]], m$reference_id),
      identical(detections[pairs[, 2L]], m$detected_time),
      identical(r$NetCarbs[pairs[, 1L]], m$NetCarbs))
    credits <- 1 - abs(offsets[pairs]) / 60
    expected <- (sum(credits) - fn - fp) / nrow(r)
    observed <- arm$counts[GlucoseID == id]
    stopifnot(observed$tp == tp, observed$fp == fp, observed$fn == fn,
      observed$n_reference == nrow(r), tp + fn == nrow(r),
      observed$best_score >= (-fn - fp) / nrow(r),
      observed$best_score <= (tp - fn - fp) / nrow(r))
    prepared_near(observed$credit, sum(credits))
    prepared_near(observed$best_score, expected)
    reference <- data.frame(Timestamp = r$reported_time)
    inferred <- data.frame(Timestamp = detections)
    aligned <- align_asa24_and_detected_meals(reference, inferred)
    stopifnot(identical(aligned$match_pairs$gold_id, pairs[, 1L]),
      identical(aligned$match_pairs$detected_id, pairs[, 2L]))
    score <- score_meals(inferred, reference)
    stopifnot(score$matches == tp, score$falsePositives == fp, score$missedMeals == fn)
    prepared_near(score$score, expected)
  }
}

check_prepared_features <- function(arm) {
  m <- arm$meals
  stopifnot(anyNA(m$peak_to_half_min),
    any(is.finite(m$peak_to_half_min) & is.na(m$t_back_to_baseline_min)),
    any(is.finite(m$t_back_to_baseline_min)),
    all(m$delta_peak > 0), all(m$t_to_peak_min %in% seq(0, 120, 5)),
    all(m$auc_pos_2h >= 0 & m$auc_pos_4h >= m$auc_pos_2h))
  slope <- function(t, g) {
    seen <- is.finite(g)
    if (sum(seen) < 2L) return(NA_real_)
    stats::cov(t[seen], g[seen]) / stats::var(t[seen])
  }
  for (j in seq_len(nrow(m))) {
    trace <- arm$traces[[j]]
    t <- (as.numeric(trace$Timestamp) - as.numeric(arm$matches$detected_time[j])) / 60
    g <- trace$GlucoseValue
    stopifnot(identical(t, seq(-30, 240, 5)), all(is.finite(g[t <= 0])))
    baseline <- mean(g[t <= 0])
    peak <- max(g[t >= 0 & t <= 120], na.rm = TRUE)
    peak_t <- t[which(t >= 0 & t <= 120 & g == peak)[1L]]
    half <- t[which(t > peak_t & g <= (baseline + peak) / 2)[1L]]
    back <- t[which(t > peak_t & g <= baseline)[1L]]
    stopifnot(is.na(back) || (!is.na(half) && half <= back))
    nearest <- t[is.finite(g) & t >= 0]
    nearest <- nearest[which.min(abs(nearest - 120))]
    if (is.na(g[t == 120])) stopifnot(nearest == 115)
    area <- function(end) {
      x <- pmax(0, g[t >= 0 & t <= end] - baseline)
      sum((head(x, -1L) + tail(x, -1L)) * 2.5, na.rm = TRUE)
    }
    up <- which(t >= 0 & t <= peak_t)
    down <- which(t >= peak_t & t <= half)
    expected <- c(g_baseline = baseline, slope_up_mgdl_per_min = slope(t[up], g[up]),
      t_to_peak_min = peak_t, g_peak = peak, delta_peak = peak - baseline,
      delta_2h = g[t == nearest] - baseline, slope_down_mgdl_per_min = slope(t[down], g[down]),
      peak_to_half_min = half - peak_t, t_back_to_baseline_min = back,
      auc_pos_2h = area(120), auc_pos_4h = area(240))
    prepared_near(unlist(m[j, names(expected), with = FALSE]), expected)
  }
  stopifnot(any(vapply(arm$traces, function(trace) anyNA(trace$GlucoseValue), logical(1))))
}

check_prepared_model_samples <- function(x, y, days) {
  s <- as.data.frame(x$subjects)
  refs <- as.data.frame(x$reference_meals)
  original <- stats::setNames(s$Diab_status, s$GlucoseID)
  moved <- with(s, GlucoseID[which(Diab_status == '0' & PMM_GLUC > 140)])
  reclassified <- original
  reclassified[moved] <- '1'
  model_ids <- with(s, GlucoseID[stats::complete.cases(age4, sex, smoking)])
  bmi_ids <- with(s, intersect(model_ids, GlucoseID[which(BMI4 > 0)]))
  eligible <- function(m, ids) m$GlucoseID %in% ids & m$NetCarbs >= 30 & m$NetCarbs <= 90
  check_models <- function(result, meals, ids, status = original, center = NULL, n_arms = 1L) {
    ledger <- result$sample$meals
    e <- eligible(meals, ids)
    stopifnot(identical(ledger$GlucoseID, meals$GlucoseID), identical(ledger$meal_id, meals$meal_id),
      identical(is.na(ledger$exclusion), e), identical(result$raw$metric, rep(published_outcomes(), n_arms)),
      all(result$raw$converged), !any(result$raw$singular), all(result$raw$optimizer_code == 0L),
      !any(nzchar(result$raw$warnings)), !any(nzchar(result$raw$convergence_messages)))
    prepared_near(result$center_g, if (is.null(center)) mean(meals$NetCarbs[e]) else center)
    for (metric in published_outcomes()) {
      keep <- e & is.finite(meals[[metric]])
      g <- status[meals$GlucoseID[keep]]
      rows <- which(result$raw$metric == metric)
      r <- result$raw[rows]
      stopifnot(identical(ledger[[metric]], keep),
        all(r$n_meals == sum(keep)), all(r$n_subjects == length(unique(names(g)))),
        all(r$n_meals_normal == sum(g == '0')), all(r$n_meals_prediabetes == sum(g == '1')),
        all(r$n_normal == length(unique(names(g)[g == '0']))),
        all(r$n_prediabetes == length(unique(names(g)[g == '1']))))
    }
  }
  primary <- x$primary_meals
  curves <- primary[eligible(primary, model_ids)]
  eval_ids <- s$GlucoseID[s$GlucoseID %in% curves$GlucoseID]
  stopifnot(length(s$GlucoseID) == 48L, !anyDuplicated(s$GlucoseID))
  check_prepared_reconciliation(y, s$GlucoseID)
  stopifnot(identical(y$table1$cohort$N, c(24L, 24L)),
    identical(y$table2$participant_rates$GlucoseID, s$GlucoseID),
    all(y$table2$participant_rates$n_asa24_days == days[s$GlucoseID]),
    all(y$table2$participant_rates$n_asa24_meals == as.integer(table(refs$GlucoseID))),
    identical(moved, c('001', '005')), y$s1$n_reclassified == length(moved),
    identical(y$s1$participant_ids[original_status != reclassified_status, GlucoseID], moved),
    identical(y$s4$original, y$table3))
  check_models(y$table3, primary, model_ids)
  check_models(y$s2, primary, model_ids, reclassified)
  stopifnot(identical(unique(y$s5$raw$model), c('bmi_complete_no_bmi', 'bmi_adjusted')))
  check_models(y$s5, primary, bmi_ids, center = mean(curves$NetCarbs), n_arms = 2L)
  for (name in names(x$finer_grids)) check_models(y$s4[[name]], x$finer_grids[[name]], model_ids)
  for (name in names(x$fixed)) {
    arm <- y$s3[[name]]
    pool <- if (name == 'overall_average') eval_ids else eval_ids[original[eval_ids] == '0']
    check_prepared_s3_performance(arm, name)
    stopifnot(identical(arm$participant_ids, pool), arm$n_subjects_for_average == length(pool),
      identical(arm$evaluation_participant_ids, eval_ids), arm$n_subjects_for_evaluation == length(eval_ids),
      identical(x$fixed[[name]]$counts$GlucoseID, eval_ids),
      identical(arm$participant_rates$GlucoseID, eval_ids),
      sum(arm$participant_rates$tp == 0L) == 1L,
      all(arm$participant_rates$n_asa24_days == days[eval_ids]), arm$settings$confirm_window_min == 60)
    for (param in detector_parameter_columns()) {
      seen <- pool[is.finite(s[[param]][match(pool, s$GlucoseID)])]
      v <- s[[param]][match(seen, s$GlucoseID)]
      mean_value <- sum(v) / length(v)
      contribution <- arm$parameter_contributors[[param]]
      stopifnot(identical(contribution$participant_ids, seen), contribution$n_subjects == length(seen))
      prepared_near(arm$means[[param]], mean_value)
      prepared_near(arm$settings[[param]], if (param == 'consecutive_increase_n') round(mean_value) else mean_value)
    }
    for (count in c('tp', 'fp', 'fn')) {
      stopifnot(identical(arm$participant_rates[[count]], x$fixed[[name]]$counts[[count]]))
      prepared_near(arm$participant_rates[[paste0(count, '_per_day')]],
        unname(x$fixed[[name]]$counts[[count]] / days[eval_ids]))
    }
    check_models(arm$models, x$fixed[[name]]$meals, eval_ids)
  }
  mmtt_ids <- s$GlucoseID[!is.na(s$PMM_GLUC) & s$GlucoseID %in% curves$GlucoseID]
  stopifnot(setequal(y$table1$mmtt_participant_ids, mmtt_ids),
    setequal(y$figure4$participant_features$GlucoseID, mmtt_ids))
  f4 <- y$figure4$coefficients
  stopifnot(identical(f4$feature, pooled_figure4_features()), all(f4$fit_status == 'ok'))
  for (j in seq_len(nrow(f4))) {
    ids <- intersect(mmtt_ids[!is.na(s$GLUCOSE[match(mmtt_ids, s$GlucoseID)])],
      curves$GlucoseID[is.finite(curves[[f4$feature[j]]])])
    stopifnot(f4$n[j] == length(ids), f4$n_normal[j] == sum(original[ids] == '0'),
      f4$n_prediabetes[j] == sum(original[ids] == '1'), f4$n_excluded[j] == length(mmtt_ids) - length(ids))
  }
}

check_reclassified_parameters <- function(subjects, regression) {
  doc <- readLines(file.path('analysis', 'DATA_DICTIONARY.md'))
  heading <- which(doc == '## Reclassified detector-parameter comparison')
  start <- which(seq_along(doc) > heading & doc == '```r')[1L]
  end <- which(seq_along(doc) > start & doc == '```')[1L]
  example <- parse(text = doc[seq.int(start + 1L, end - 1L)])
  metrics <- c('best_score', 'trigger_rate_mgdl_per_min', 'confirm_rise_mgdl', 'consecutive_increase_n')
  check <- function(s, moved_ids) {
    before <- data.table::copy(s)
    env <- new.env(parent = environment())
    env$prepared <- list(subjects = s)
    messages <- character()
    withCallingHandlers(eval(example, env), message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart('muffleMessage')
    })
    diet <- subset(as.data.frame(s), Diab_status %in% c('0', '1') & n_gold_meals > 0)
    moved <- with(diet, GlucoseID[which(Diab_status == '0' & PMM_GLUC > 140)])
    dx <- ifelse(diet$Diab_status == '1' | diet$GlucoseID %in% moved, 'Prediabetes', 'Normal')
    stopifnot(identical(moved, moved_ids), env$reclassified$n_reclassified == length(moved),
      identical(env$reclassified$subjects$GlucoseID, diet$GlucoseID),
      identical(as.character(env$reclassified$subjects$dx), dx))
    stopifnot(identical(as.data.frame(s), as.data.frame(before)))
    out <- env$reclassified_parameters
    if (!length(moved)) {
      stopifnot(is.null(out), length(messages) == 1L, grepl('no participants changed group', messages))
      return(invisible(NULL))
    }
    stopifnot(identical(out$metric, metrics), !length(messages))
    for (j in seq_along(metrics)) {
      v <- diet[[metrics[j]]]
      a <- v[dx == 'Normal' & is.finite(v)]
      b <- v[dx == 'Prediabetes' & is.finite(v)]
      r <- out[j]
      stopifnot(r$n_normal == length(a), r$n_prediabetes == length(b))
      prepared_near(c(r$mean_normal, r$mean_prediabetes, r$sd_normal, r$sd_prediabetes),
        c(mean(a), mean(b), sd(a), sd(b)))
      if (min(length(a), length(b)) < 2L) {
        stopifnot(all(is.na(c(r$difference, r$ci_low, r$ci_high, r$df, r$p, r$p_fdr))))
        next
      }
      variances <- c(var(a) / length(a), var(b) / length(b))
      se <- sqrt(sum(variances))
      df <- sum(variances)^2 / sum(variances^2 / (c(length(a), length(b)) - 1))
      estimate <- mean(b) - mean(a)
      ci <- estimate + c(-1, 1) * qt(.975, df) * se
      prepared_near(c(r$difference, r$df, r$ci_low, r$ci_high, r$p),
        c(estimate, df, ci, 2 * pt(-abs(estimate / se), df)))
      # The helper exposes the interval, not SE; recover SE from the interval width.
      prepared_near((r$ci_high - r$ci_low) / (2 * qt(.975, r$df)), se)
    }
    ix <- order(out$p, na.last = NA)
    adjusted <- rev(cummin(rev(pmin(1, out$p[ix] * length(ix) / seq_along(ix)))))
    prepared_near(out$p_fdr[ix], adjusted)
    out
  }
  coherent <- check(subjects, c('001', '005'))
  stopifnot(all(coherent$n_normal == 22L & coherent$n_prediabetes == 26L))
  control <- check(regression, c('001', '005'))
  stopifnot(all(control$n_normal == 18L & control$n_prediabetes == 22L))
  prepared_near(control$difference, c(-0.027517725554214945, 0.062258558297727418,
    0.815145516823367444, -0.101010101010100772))
  prepared_near(control$p_fdr, rep(0.78498087472333777, 4L))
  no_move <- data.table::copy(subjects)
  no_move[Diab_status == '0' & PMM_GLUC > 140, PMM_GLUC := 140]
  check(no_move, character())
  missing <- data.table::copy(subjects)
  missing[Diab_status == '0' & GlucoseID != '002', confirm_rise_mgdl := NA_real_]
  incomplete <- check(missing, c('001', '005'))
  stopifnot(sum(is.na(incomplete$p)) == 1L, incomplete[metric == 'confirm_rise_mgdl', n_normal] == 1L)

  for (s in list(subjects, regression)) {
    masked <- data.table::copy(s)
    masked$metric <- 'age4'
    stopifnot(identical(check(masked, c('001', '005')), check(s, c('001', '005'))))

    reversed <- as.data.frame(s)[rev(seq_len(nrow(s))), ]
    extra <- transform(reversed, metric = 'age4', ids = GlucoseID, NetCarbs = 'unrelated')
    stopifnot(identical(check(extra, c('005', '001')), check(reversed, c('005', '001'))))

    skipped <- extra
    move <- with(skipped, which(Diab_status == '0' & PMM_GLUC > 140))
    skipped$PMM_GLUC[move] <- 140
    check(skipped, character())
    sparse <- extra
    sparse$confirm_rise_mgdl[sparse$Diab_status == '0' & sparse$GlucoseID != '002'] <- NA_real_
    adjusted <- check(sparse, c('005', '001'))
    stopifnot(sum(is.na(adjusted$p)) == 1L, adjusted[metric == 'confirm_rise_mgdl', n_normal] == 1L)
  }
}

check_prepared_reference_dates <- function(x, y) {
  refs <- x$reference_meals
  ids <- x$subjects$GlucoseID
  check_prepared_reconciliation(y, ids)
  for (name in names(x$fixed)) check_prepared_s3_performance(y$s3[[name]], name)
  key <- paste0('GlucoseID ', refs$GlucoseID[1L], ', reference_id ', refs$reference_id[1L])
  for (value in c(unclass(refs$meal_date[1L]) + 0.5, -0.5, NA_real_, NaN, Inf, -Inf)) {
    bad <- data.table::copy(x)
    bad$reference_meals$meal_date[1L] <- structure(value, class = 'Date')
    if (is.finite(value) && value > 0) {
      stopifnot(identical(format(bad$reference_meals$meal_date), format(refs$meal_date)))
    }
    expect_error_message(paste('Invalid reference meal_date:', value),
      do.call(run_manuscript_statistics, bad),
      paste0('reference_meals: meal_date must be an R Date with finite whole-day storage (', key, ')'))
  }

  pre_epoch <- structure(as.integer(refs$meal_date - as.Date('2002-01-01')), class = 'Date')
  for (date in list(pre_epoch, data.table::as.IDate(pre_epoch))) {
    valid <- data.table::copy(x)
    valid$reference_meals$meal_date <- date
    result <- do.call(run_manuscript_statistics, valid)
    check_prepared_reconciliation(result, ids)
    stopifnot(identical(result$table1, y$table1), identical(result$table2, y$table2))
    for (name in names(x$fixed)) {
      arm <- result$s3[[name]]
      check_prepared_s3_performance(arm, name)
      stopifnot(identical(arm$participant_rates, y$s3[[name]]$participant_rates),
        identical(arm$performance, y$s3[[name]]$performance))
    }
  }
}

check_prepared_finer_grid_counts <- function(x, y) {
  original <- data.table::copy(x)
  valid <- data.table::copy(x)
  tables <- c(valid[c('subjects', 'reference_meals', 'primary_meals')],
    lapply(valid$fixed, `[[`, 'meals'), lapply(valid$fixed, `[[`, 'counts'), valid$finer_grids)
  for (tab in tables) {
    data.table::set(tab, i = which(tab$GlucoseID == '002'), j = 'GlucoseID', value = '1')
  }
  ids <- c('001', '1')
  count_ids <- function(tab) vapply(ids, function(id) sum(tab$GlucoseID == id), integer(1L), USE.NAMES = FALSE)
  original_tp <- valid$subjects[GlucoseID == '001', tp]
  references <- c(7L, 8L)
  stopifnot('Fixture must contain one subject row each for 001 and 1' =
      identical(count_ids(valid$subjects), c(1L, 1L)),
    identical(count_ids(valid$reference_meals), references),
    !any(vapply(tables, function(tab) '002' %in% tab$GlucoseID, logical(1L))),
    all(vapply(valid$finer_grids, function(tab) identical(count_ids(tab), c(6L, 7L)), logical(1L))),
    length(original_tp) == 1L, original_tp == 5L)

  add_matches <- function(meals, id, keys, carbs) {
    donor <- which(meals$GlucoseID == id & (id != '001' | meals$NetCarbs == 90))
    stopifnot(length(donor) > 0L)
    rbind(meals, meals[rep(donor[1L], length(keys))][, `:=`(meal_id = keys, NetCarbs = carbs)])
  }
  valid$finer_grids$half <- add_matches(valid$finer_grids$half, '001', 'remaining-15g', 15)
  before <- data.table::copy(valid)
  result <- do.call(run_manuscript_statistics, valid)
  modeled <- result$s4$half$raw[metric == 'g_baseline', n_meals]
  stopifnot(identical(valid, before), length(modeled) == 1L, modeled == 193L,
    result$s4$half$center_g == y$s4$half$center_g)

  for (name in names(valid$finer_grids)) {
    sample <- result$s4[[name]]$sample
    participants <- sample$participants[sample$participants$GlucoseID %in% ids]
    omitted <- if (name == 'half') '013' else '033'
    omitted_count <- sample$participants[sample$participants$GlucoseID == omitted, n_input_meals]
    grid <- valid$finer_grids[[name]]
    stopifnot(identical(count_ids(participants), c(1L, 1L)),
      identical(participants$n_input_meals[match(ids, participants$GlucoseID)],
        c(if (name == 'half') 7L else 6L, 7L)),
      length(omitted_count) == 1L, omitted_count == 0L,
      identical(sample$meals$GlucoseID, grid$GlucoseID),
      identical(sample$meals$meal_id, grid$meal_id))

    for (i in seq_along(ids)) {
      id <- ids[i]
      other <- ids[-i]
      stopifnot(any(grid$GlucoseID == other))
      meals <- grid[grid$GlucoseID != other]
      if (id == '001' && name == 'quarter') meals <- add_matches(meals, id, 'remaining-15g', 15)
      supplied <- references[i] + 1L
      keys <- paste0('excess-', seq_len(supplied - sum(meals$GlucoseID == id)))
      bad <- data.table::copy(valid)
      bad$finer_grids[[name]] <- add_matches(meals, id, keys, if (name == 'half') 90 else NA_real_)
      expected <- integer(length(ids))
      expected[i] <- supplied
      stopifnot(identical(count_ids(bad$finer_grids[[name]]), expected),
        identical(count_ids(bad$reference_meals), references))
      expect_error_message(paste('Excess finer-grid matches:', name, id),
        do.call(run_manuscript_statistics, bad),
        paste0('finer_grids/', name, ': GlucoseID ', id, ' has ', supplied,
          ' supplied matched rows but only ', references[i], ' prepared references'))
    }
  }
  stopifnot(identical(x, original))
}

check_prepared_example <- function() {
  rng_before <- get0('.Random.seed', envir = .GlobalEnv, inherits = FALSE)
  d <- synthetic_prepared_example()
  x <- d$inputs
  s <- x$subjects
  stopifnot(identical(x, synthetic_prepared_tables()),
    identical(rng_before, get0('.Random.seed', envir = .GlobalEnv, inherits = FALSE)),
    identical(s$GlucoseID, sprintf('%03d', seq_len(nrow(s)))),
    identical(x$reference_meals$meal_date, as.Date(d$references$reported_time, tz = 'UTC')),
    all(s$n_gold_meals == as.integer(table(x$reference_meals$GlucoseID))),
    min(x$reference_meals$NetCarbs) == 15, any(x$reference_meals$NetCarbs > 90),
    all(c(30, 90) %in% x$primary_meals[GlucoseID == '001', NetCarbs]))
  grid <- default_infi_grid()
  cols <- detector_parameter_columns()
  stopifnot(all(vapply(cols, function(col) length(unique(s[[col]])) > 1L, logical(1)) | cols == 'blackout_min'),
    all(vapply(seq_len(nrow(s)), function(j) {
      any(Reduce(`&`, lapply(cols, function(col) grid[[col]] == s[[col]][j])))
    }, logical(1))))

  for (name in names(d$arms)) {
    a <- d$arms[[name]]
    ids <- if (name %in% names(x$fixed)) x$fixed[[name]]$counts$GlucoseID else
      setdiff(s$GlucoseID, switch(name, half = '013', quarter = '033', character()))
    check_prepared_matches(a, d$references, ids)
    check_prepared_features(a)
  }
  primary <- d$arms$primary
  offsets <- (as.numeric(primary$matches$detected_time) - as.numeric(primary$matches$reported_time)) / 60
  stopifnot(all(c(-60, 0, 60) %in% offsets), identical(s$best_score, primary$counts$best_score),
    all(s$tp == primary$counts$tp), all(s$fp == primary$counts$fp), all(s$fn == primary$counts$fn))
  signatures <- lapply(d$arms, function(a) paste(a$matches$GlucoseID, a$matches$reference_id))
  for (pair in combn(names(signatures), 2L, simplify = FALSE)) {
    stopifnot(!setequal(signatures[[pair[1L]]], signatures[[pair[2L]]]))
  }
  for (a in d$arms[c('half', 'quarter')]) {
    stopifnot(any(a$counts$tp > s$tp[match(a$counts$GlucoseID, s$GlucoseID)]))
  }
  days <- vapply(split(x$reference_meals$meal_date, x$reference_meals$GlucoseID),
    function(v) length(unique(v)), integer(1))
  y <- do.call(run_manuscript_statistics, x)
  check_prepared_model_samples(x, y, days)
  check_prepared_reference_dates(x, y)
  check_prepared_finer_grid_counts(x, y)
  for (name in names(x$fixed)) stopifnot(identical(y$s3[[name]]$settings, d$settings[[name]]$settings))
  check_prepared_column_safety(x, y, c(46L, 22L))

  regression <- synthetic_manuscript_tables()
  control <- regression$subjects[Diab_status %in% c('0', '1') & n_gold_meals > 0]
  stopifnot(sum(control$Diab_status == '0') == 20L, sum(control$Diab_status == '1') == 20L,
    control[GlucoseID == '008', tp] == 3L, !'008' %in% regression$primary_meals$GlucoseID,
    sum(control$best_score > (control$tp - control$fn - control$fp) / control$n_gold_meals) == 32L,
    !any(control$trigger_rate_mgdl_per_min %in% grid$trigger_rate_mgdl_per_min),
    !any(control$confirm_rise_mgdl %in% grid$confirm_rise_mgdl),
    sum(regression$primary_meals$t_to_peak_min %% 5 != 0) == 181L)
  legacy_arms <- c(list(regression$primary_meals), lapply(regression$fixed, `[[`, 'meals'), regression$finer_grids)
  stopifnot(identical(unname(vapply(legacy_arms, function(m) {
    sum(m$delta_peak > 0 & !is.na(m$t_back_to_baseline_min) & is.na(m$peak_to_half_min))
  }, integer(1))), c(5L, 4L, 5L, 5L, 5L)))
  check_reclassified_parameters(s, regression$subjects)
}
