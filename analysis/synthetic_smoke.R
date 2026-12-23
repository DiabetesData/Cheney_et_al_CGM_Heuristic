# Model-only numerical regression fixture with independently invented inputs.
# Scores, settings and features do not represent a coherent detector run.
# Calling this function sets the RNG seed for the fixture.
synthetic_manuscript_tables <- function() {
  set.seed(5039)
  i <- seq_len(42L)
  ids <- sprintf('%03d', i)
  n <- length(i)
  subjects <- data.table::data.table(
    GlucoseID = ids, Diab_status = c(rep(c('0', '1'), each = 20), '2', '0'),
    n_gold_meals = ifelse(i == 42L, 0L, 5L + i %% 2L),
    age4 = runif(n, 42, 75), sex = sample(c('1', '2'), n, TRUE),
    smoking = sample(c('0', '1'), n, TRUE), BMI4 = runif(n, 21, 36),
    HbA1c = runif(n, 4.8, 6.3), Ven_glucose = runif(n, 83, 115), ndays = 7L + i %% 4L,
    Race_Eth_sum = as.character(1L + i %% 7L), Fasting = '1',
    PMM_GLUC = runif(n, 85, 137), GLUCOSE = runif(n, 80, 115),
    best_score = runif(n, 0.45, 0.95),
    trigger_rate_mgdl_per_min = runif(n, 0.25, 0.85),
    confirm_rise_mgdl = runif(n, 13, 38), consecutive_increase_n = 1L + i %% 4L,
    blackout_min = 120, fp = i %% 4L, fn = i %% 3L)
  subjects[, tp := n_gold_meals - fn]
  subjects[GlucoseID == '003', age4 := NA_real_]
  subjects[GlucoseID == '023', smoking := NA_character_]
  subjects[GlucoseID == '004', PMM_GLUC := NA_real_]
  subjects[GlucoseID == '025', GLUCOSE := NA_real_]
  subjects[GlucoseID %in% c('001', '002', '005', '021'), PMM_GLUC := c(141, 140, 150, 155)]
  subjects[GlucoseID == '006', BMI4 := NA_real_]
  subjects[GlucoseID == '026', BMI4 := 0]
  subjects[GlucoseID == '042', c('best_score', detector_parameter_columns(), 'tp', 'fp', 'fn') := NA]

  refs <- subjects[n_gold_meals > 0L, {
    j <- seq_len(n_gold_meals)
    list(reference_id = as.character(j), position = j,
      NetCarbs = c(runif(3L, 33, 85), 15, 68, 92)[j],
      meal_date = as.Date('2001-01-01') + c(0, 0, 0, 1, 2, 2)[j])
  }, by = GlucoseID]
  refs[GlucoseID == '001' & position <= 2L, NetCarbs := c(30, 90)]
  refs[GlucoseID == '001' & position >= 5L, meal_date := as.Date('2001-01-01')]
  refs[GlucoseID == '005', NetCarbs := 20]
  refs[GlucoseID == '021' & position == 2L, meal_date := as.Date('2001-01-02')]
  subject_effect <- stats::setNames(rnorm(n, 0, 5), ids)
  meals <- function(label, counts, shift = 0L) {
    m <- refs[counts, on = 'GlucoseID', nomatch = 0L]
    m <- m[, .SD[order((position - 1L + shift) %% .N)[seq_len(tp[1L])]], by = GlucoseID]
    m[, meal_id := paste(label, reference_id, sep = '-')]
    for (metric in published_outcomes()) {
      m[, (metric) := 0.12 * NetCarbs + subject_effect[GlucoseID] + rnorm(.N, 0, 2)]
    }
    m[, `:=`(g_baseline = 94 + g_baseline, delta_2h = 10 + delta_2h, delta_peak = 33 + delta_peak,
      slope_up_mgdl_per_min = 0.7 + slope_up_mgdl_per_min / 18,
      slope_down_mgdl_per_min = -1.1 + slope_down_mgdl_per_min / 30,
      t_to_peak_min = 41 + t_to_peak_min, peak_to_half_min = 24 + peak_to_half_min,
      t_back_to_baseline_min = 106 + t_back_to_baseline_min,
      auc_pos_2h = 2000 + 100 * auc_pos_2h, auc_pos_4h = 4000 + 130 * auc_pos_4h)]
    m[, g_peak := g_baseline + delta_peak]
    m[GlucoseID == '007', `:=`(peak_to_half_min = NA_real_, slope_down_mgdl_per_min = NA_real_)]
    m[GlucoseID == '028' | (GlucoseID == '010' & position == 1L), t_back_to_baseline_min := NA_real_]
    m[, c('GlucoseID', 'meal_id', 'NetCarbs', published_outcomes()), with = FALSE]
  }
  primary_counts <- subjects[n_gold_meals > 0, .(GlucoseID, tp, fp, fn)]
  primary <- meals('primary', primary_counts)[GlucoseID != '008']
  eval_ids <- setdiff(ids[seq_len(40L)], c('003', '005', '008', '023'))
  fixed <- lapply(c('overall_average', 'normoglycemia_average'), function(name) {
    overall <- name == 'overall_average'
    p <- subjects[GlucoseID %in% eval_ids, .(GlucoseID, n_gold_meals, tp, fp)]
    p[, `:=`(tp = pmax(1L, tp - if (overall) 1L else as.integer(seq_len(.N) %% 2L == 0L)),
      fp = fp + if (overall) 1L else 0L)]
    p[GlucoseID == (if (overall) '012' else '031'), tp := 0L]
    p[, fn := n_gold_meals - tp]
    list(meals = meals(name, p[, .(GlucoseID, tp)], if (overall) 1L else 2L),
      counts = p[, .(GlucoseID, tp, fp, fn)])
  }) |> stats::setNames(c('overall_average', 'normoglycemia_average'))
  finer_grids <- list(
    half = meals('half', primary_counts[GlucoseID %in% ids[1:40] & GlucoseID != '013'], 1L),
    quarter = meals('quarter', primary_counts[GlucoseID %in% ids[1:40] & GlucoseID != '033'], 2L))
  list(subjects = subjects, reference_meals = refs[, .(GlucoseID, reference_id, meal_date, NetCarbs)],
    primary_meals = primary, fixed = fixed, finer_grids = finer_grids)
}
