# The eleven published response features for one detected meal.
# CGM timestamps are POSIXct; glucose is mg/dL. Use the full CGM record.
positive_auc <- function(minutes, excursion) {
  order <- order(minutes); minutes <- minutes[order]; excursion <- excursion[order]
  if (length(minutes) < 2L) return(NA_real_)
  result <- 0
  for (i in 2:length(minutes)) {
    pair <- c(minutes[i - 1L], minutes[i], excursion[i - 1L], excursion[i])
    if (anyNA(pair) || minutes[i] <= minutes[i - 1L]) next
    result <- result + (excursion[i - 1L] + excursion[i]) / 2 * (minutes[i] - minutes[i - 1L])
  }
  result
}

meal_response <- function(cgm, detected_time) {
  x <- data.table::copy(data.table::as.data.table(cgm))
  stopifnot(inherits(detected_time, 'POSIXct'), inherits(x$Timestamp, 'POSIXct'))
  data.table::setorder(x, Timestamp)
  x[, minutes := as.numeric(difftime(Timestamp, detected_time, units = 'mins'))]
  x <- x[minutes >= -30 & minutes <= 240]
  out <- data.table::as.data.table(as.list(stats::setNames(rep(NA_real_, 11L), published_outcomes())))
  baseline <- x[minutes >= -30 & minutes <= 0, mean(GlucoseValue, na.rm = TRUE)]
  out[, g_baseline := baseline]
  post <- x[minutes >= 0]
  if (!nrow(post) || !is.finite(baseline)) return(out)
  observed <- post[!is.na(GlucoseValue)]
  if (!nrow(observed)) return(out)
  nearest <- observed[order(abs(minutes - 120), minutes)][1L]
  peak_window <- post[minutes <= 120]
  if (!nrow(peak_window)) peak_window <- post
  peak <- peak_window[which.max(GlucoseValue)]
  if (!nrow(peak)) return(out)
  out[, `:=`(delta_2h = nearest$GlucoseValue - baseline, g_peak = peak$GlucoseValue,
    t_to_peak_min = peak$minutes, delta_peak = peak$GlucoseValue - baseline)]
  post[, positive_excursion := pmax(GlucoseValue - baseline, 0)]
  out[, `:=`(auc_pos_2h = positive_auc(post[minutes <= 120, minutes], post[minutes <= 120, positive_excursion]),
    auc_pos_4h = positive_auc(post$minutes, post$positive_excursion))]
  half <- post[Timestamp > peak$Timestamp & GlucoseValue <= baseline + (peak$GlucoseValue - baseline) / 2][1L]
  if (nrow(half) && !is.na(half$Timestamp)) {
    out[, peak_to_half_min := as.numeric(difftime(half$Timestamp, peak$Timestamp, units = 'mins'))]
  }
  slope <- function(d) {
    if (nrow(d) < 2L) return(NA_real_)
    unname(stats::coef(stats::lm(GlucoseValue ~ minutes, data = d, na.action = stats::na.omit))[2L])
  }
  out[, slope_up_mgdl_per_min := slope(post[Timestamp <= peak$Timestamp])]
  if (is.finite(out$peak_to_half_min)) {
    out[, slope_down_mgdl_per_min := slope(post[Timestamp >= peak$Timestamp & Timestamp <= half$Timestamp])]
  }
  back <- post[Timestamp > peak$Timestamp & GlucoseValue <= baseline][1L]
  if (nrow(back) && !is.na(back$Timestamp)) out[, t_back_to_baseline_min := back$minutes]
  out
}
