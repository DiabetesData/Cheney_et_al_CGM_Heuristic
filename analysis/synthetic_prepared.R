# Source setup.R first. This example does not run on source().
synthetic_prepared_tables <- function() synthetic_prepared_example()$inputs

synthetic_prepared_example <- function() {
  rng <- RNGkind()
  seed <- get0('.Random.seed', envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(rng))
    if (!is.null(seed)) {
      assign('.Random.seed', seed, envir = .GlobalEnv)
    } else if (exists('.Random.seed', envir = .GlobalEnv, inherits = FALSE)) {
      rm('.Random.seed', envir = .GlobalEnv)
    }
  })
  set.seed(6241L, kind = 'Mersenne-Twister', normal.kind = 'Inversion', sample.kind = 'Rejection')

  i <- seq_len(48L)
  n <- length(i)
  ids <- sprintf('%03d', i)
  grid <- default_infi_grid()
  subjects <- data.table::data.table(
    GlucoseID = ids, Diab_status = rep(c('0', '1'), each = n / 2),
    age4 = runif(n, 42, 75), sex = sample(c('1', '2'), n, TRUE),
    smoking = sample(c('0', '1'), n, TRUE), BMI4 = runif(n, 21, 36),
    HbA1c = runif(n, 4.9, 6.3), Ven_glucose = runif(n, 83, 115), ndays = 7L + i %% 4L,
    Race_Eth_sum = sample(as.character(1:7), n, TRUE), Fasting = '1',
    PMM_GLUC = runif(n, 90, 139), GLUCOSE = runif(n, 82, 114))
  subjects <- cbind(subjects, grid[sample.int(nrow(grid), n), ])
  subjects[GlucoseID %in% ids[c(1, 2, 4, 5, 25)], PMM_GLUC := c(146, 140, NA, 148, 155)]
  subjects[GlucoseID == '003', age4 := NA_real_]
  subjects[GlucoseID == '026', GLUCOSE := NA_real_]
  subjects[GlucoseID %in% c('006', '027'), BMI4 := NA_real_]

  origin <- as.POSIXct('2001-01-01 00:00:00', tz = 'UTC')
  refs <- subjects[, {
    j <- seq_len(6L + .GRP %% 3L)
    list(reference_id = as.character(j), position = j,
      reported_time = origin + 3600 * (24 * ((j - 1L) %/% 2L) + rep(c(8, 16), length.out = length(j))),
      NetCarbs = c(30, 90, 15, 95, runif(length(j) - 4L, 32, 88)))
  }, by = GlucoseID]
  refs[GlucoseID == '005' & position != 4L, NetCarbs := 20]
  refs[, meal_date := as.Date(reported_time, tz = 'UTC')]
  subjects[refs[, .N, by = GlucoseID], n_gold_meals := i.N, on = 'GlucoseID']

  baseline <- runif(n, 88, 112)
  amplitude <- runif(n, 27, 66)
  peak_time <- sample(seq(30, 60, 5), n, TRUE)
  half_duration <- sample(seq(25, 55, 5), n, TRUE)
  tail_duration <- sample(seq(40, 85, 5), n, TRUE)

  make_arm <- function(arm, include, omit = character(), zero = character()) {
    r <- refs[GlucoseID %in% setdiff(include, omit)]
    matches <- r[(as.integer(GlucoseID) + position + arm) %% (4L + arm) != 0L &
      !GlucoseID %in% zero]
    matches[, detected_time := reported_time +
      300 * ((3L * as.integer(GlucoseID) + 7L * position + 5L * arm) %% 25L - 12L)]
    false_positives <- r[position == 1L, {
      fp <- (.GRP + arm) %% 3L
      list(detected_time = reported_time + (4 + 24 * (seq_len(fp) - 1L)) * 3600)
    }, by = GlucoseID]
    counts <- r[, .(n_reference = .N, tp = 0L, fp = 0L, credit = 0), by = GlucoseID]
    counts[matches[, .(tp = .N, credit = sum(1 -
      abs(as.numeric(difftime(detected_time, reported_time, units = 'mins'))) / 60)), by = GlucoseID],
      `:=`(tp = i.tp, credit = i.credit), on = 'GlucoseID']
    counts[false_positives[, .N, by = GlucoseID], fp := i.N, on = 'GlucoseID']
    counts[, fn := n_reference - tp]
    counts[, best_score := (credit - fn - fp) / n_reference]

    # Each matched occasion has its own five-minute window, not a continuous wear record.
    k <- match(matches$GlucoseID, ids)
    m <- nrow(matches)
    base <- baseline[k] + rnorm(m, 0, 1.2)
    rise <- amplitude[k] + 0.15 * (matches$NetCarbs - 60) + rnorm(m, 0, 3)
    peak <- peak_time[k] + 5 * sample(-2:2, m, TRUE)
    half <- peak + half_duration[k] + 5 * sample(-2:2, m, TRUE)
    back <- half + tail_duration[k] + 5 * sample(-2:2, m, TRUE)
    minutes <- seq(-30, 240, 5)
    traces <- lapply(seq_len(m), function(j) {
      knots <- c(-30, 0, peak[j], half[j] - 5, half[j], back[j] - 5, back[j], 240)
      excursion <- c(0, 0, rise[j], .52 * rise[j], .46 * rise[j], 2, -2, -2)
      if ((arm == 0L && k[j] == 7L) || (k[j] + matches$position[j] + arm) %% 19L == 0L) {
        knots <- c(-30, 0, peak[j], 240)
        excursion <- c(0, 0, rise[j], .65 * rise[j])
      } else if ((k[j] + matches$position[j] + arm) %% 13L == 0L) {
        excursion[6:8] <- c(8, 6, 5)
      }
      glucose <- base[j] + stats::approx(knots, excursion, xout = minutes)$y
      if ((k[j] + matches$position[j] + arm) %% 11L == 0L) glucose[minutes == 120] <- NA_real_
      data.table::data.table(Timestamp = matches$detected_time[j] + minutes * 60, GlucoseValue = glucose)
    })
    features <- data.table::rbindlist(lapply(seq_len(m), function(j) {
      meal_response(traces[[j]], matches$detected_time[j])
    }))
    meals <- cbind(matches[, .(GlucoseID, meal_id = reference_id, NetCarbs)], features)
    list(meals = meals, counts = counts, matches = matches, false_positives = false_positives, traces = traces)
  }

  primary <- make_arm(0L, ids)
  subjects[primary$counts, `:=`(tp = i.tp, fp = i.fp, fn = i.fn, best_score = i.best_score), on = 'GlucoseID']
  eligible <- analysis_subjects(subjects)
  evaluation <- eligible[GlucoseID %in% model_meals(eligible, primary$meals)$GlucoseID]
  settings <- fixed_parameter_means(evaluation)
  fixed <- list(
    overall_average = make_arm(1L, evaluation$GlucoseID, zero = '012'),
    normoglycemia_average = make_arm(2L, evaluation$GlucoseID, zero = '031'))
  finer <- list(
    half = make_arm(3L, eligible$GlucoseID, omit = '013'),
    quarter = make_arm(4L, eligible$GlucoseID, omit = '033'))
  inputs <- list(subjects = subjects,
    reference_meals = refs[, .(GlucoseID, reference_id, meal_date, NetCarbs)],
    primary_meals = primary$meals,
    fixed = lapply(fixed, function(a) list(meals = a$meals, counts = a$counts[, .(GlucoseID, tp, fp, fn)])),
    finer_grids = lapply(finer, `[[`, 'meals'))
  list(inputs = inputs, references = refs, arms = c(list(primary = primary), fixed, finer), settings = settings)
}
