# Trace the detector on its original, already snapped input.
.trace_meal_detection <- function(cgm_window, params) {
  times <- if (is.null(cgm_window)) as.POSIXct(character(), tz = "UTC") else cgm_window$Timestamp
  glucose <- if (is.null(cgm_window)) numeric() else cgm_window$GlucoseValue
  n <- length(times)
  if (!inherits(times, "POSIXct") || length(glucose) != n || anyNA(times) ||
      any(as.numeric(times) %% 300 != 0) || any(diff(as.numeric(times)) != 300)) {
    stop("Plotting requires the original five-minute detection grid.", call. = FALSE)
  }
  delta <- if (n) c(NA_real_, diff(glucose)) else numeric()
  accepted <- blocked <- rep(FALSE, n)
  rise_hit <- rep(NA_integer_, n)
  if (n >= 3L) {
    .validate_fixed_detector_params(params)
    if (is.null(params$confirm_window_min)) {
      stop("Plotting requires the returned detector settings, including the rise window.", call. = FALSE)
    }
    rise_bins <- as.integer(params$confirm_window_min / 5)
    blackout_bins <- as.integer(params$blackout_min / 5)
    next_allowed <- 2L
    for (i in seq.int(2L, n)) {
      if (i < next_allowed) {
        blocked[i] <- TRUE
        next
      }
      if (!isTRUE(delta[i] > 0 && delta[i] / 5 >= params$trigger_rate_mgdl_per_min)) next
      last <- i + params$consecutive_increase_n - 1L
      if (last > n || any(delta[i:last] <= 0, na.rm = TRUE)) next
      scan <- seq.int(i, min(n, i + rise_bins))
      hit <- which(glucose[scan] - glucose[i - 1L] >= params$confirm_rise_mgdl)
      if (!length(hit)) next
      rise_hit[i] <- scan[hit[1L]]
      accepted[i - 1L] <- TRUE
      next_allowed <- i - 1L + blackout_bins
    }
  }
  data.table::data.table(Timestamp = times, glucose = glucose, delta = delta,
    accepted = accepted, rise_hit = rise_hit, blocked = blocked)
}

.checked_meal_trace <- function(result) {
  trace <- .trace_meal_detection(result$cgm_window, result$params)
  if (!identical(as.numeric(trace$Timestamp[trace$accepted]),
      as.numeric(result$detections$Timestamp))) {
    stop("Plotting trace disagrees with the returned detector onsets.", call. = FALSE)
  }
  trace
}
