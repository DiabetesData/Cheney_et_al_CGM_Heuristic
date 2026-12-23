make_annotation_result <- function(t, minutes, glucose, reported = 0, window_start = min(minutes),
    mode = "nutrients", sequence_n = 1L) {
  cgm <- data.table::data.table(Timestamp = t + minutes * 60, GlucoseValue = glucose)
  window <- cgm[minutes >= window_start]
  params <- list(trigger_rate_mgdl_per_min = 1, consecutive_increase_n = sequence_n, confirm_rise_mgdl = 20,
    confirm_window_min = 60, blackout_min = 120)
  carbs <- if (mode == "nutrients") 24 else NA_real_
  refs <- data.table::data.table(meal_id = seq_along(reported), Timestamp = t + reported * 60,
    NetCarbs = carbs, in_30_90_subset = carbs >= 30 & carbs <= 90)
  matched <- assign_tp_fp_fn(window, refs, params)
  c(list(cgm = cgm, cgm_window = window, params = params, meal_mode = mode,
    participant_id = "synthetic-plot",
    meal_features = .matched_meal_features(cgm, matched$matches, refs, "synthetic-plot")), matched)
}

check_meal_plot_trace <- function(t) {
  verify <- function(glucose, n = 1L, rate = 1) {
    cgm <- data.table::data.table(Timestamp = t + (seq_along(glucose) - 1L) * 300,
      GlucoseValue = glucose)
    params <- list(trigger_rate_mgdl_per_min = rate, consecutive_increase_n = n,
      confirm_rise_mgdl = 20, confirm_window_min = 60, blackout_min = 120)
    trace <- .trace_meal_detection(cgm, params)
    detections <- detect_meals(cgm, params)
    stopifnot(identical(trace$Timestamp[trace$accepted], detections$t0),
      identical(trace$Timestamp[stats::na.omit(trace$rise_hit)], detections$t_confirm))
    trace
  }
  stopifnot(verify(c(100, rep(105, 12), 120))$rise_hit[2L] == 14L,
    !any(verify(c(100, rep(105, 13), 120))$accepted),
    verify(c(100, 105, NA_real_, 120), 2L)$rise_hit[2L] == 4L,
    !any(verify(c(100, 105, 105, 120), 2L)$accepted),
    !any(verify(c(100, 100, NA_real_, 120), rate = 0)$accepted))
  at_boundary <- verify(c(100, 120, rep(100, 22), 120, 100))
  stopifnot(identical(which(at_boundary$accepted), c(1L, 24L)),
    !at_boundary$blocked[2L], all(at_boundary$blocked[3:24]), !at_boundary$blocked[25L])
}

check_response_plot_fits <- function(t) {
  has_ggplot <- requireNamespace("ggplot2", quietly = TRUE)
  outcomes <- published_outcomes()
  near <- function(actual, expected) {
    difference <- all.equal(actual, expected, tolerance = 1e-10, scale = 1)
    if (!isTRUE(difference)) stop(paste(deparse(substitute(actual)),
      paste(difference, collapse = "; ")), call. = FALSE)
  }
  for (action in response_na_actions) {
    with_response_na_action(action, {
      for (case in response_gap_cases()) {
        glucose <- case$glucose
        minutes <- (seq_along(glucose) - 1L) * 5
        observed <- !is.na(glucose)
        f <- as.list(setNames(case$expected, outcomes))
        peak <- f$t_to_peak_min
        half <- peak + f$peak_to_half_min
        starts <- if (is.na(half)) 0 else c(0, peak)
        ends <- if (is.na(half)) peak else c(peak, half)
        fit <- function(start, end) {
          keep <- observed & minutes >= start & minutes <= end
          x <- minutes[keep]; y <- glucose[keep]
          centered <- x - mean(x)
          slope <- sum(centered * (y - mean(y))) / sum(centered^2)
          intercept <- mean(y) - slope * mean(x)
          c(slope = slope, intercept = intercept, y = intercept + slope * start,
            yend = intercept + slope * end)
        }
        expected <- as.data.frame(t(mapply(fit, starts, ends)))

        result <- make_annotation_result(t, minutes, glucose)
        d <- .meal_annotation_data(result, 1L, .checked_meal_trace(result))
        stopifnot(result$counts$tp == 1L, result$counts$score == 1,
          identical(d$feature$gold_Timestamp, t), identical(d$feature$detected_Timestamp, t),
          identical(d$observed$minutes, minutes[observed]),
          identical(d$observed$glucose, glucose[observed]),
          identical(d$fits$start, starts), identical(d$fits$end, ends),
          identical(d$feature$half_recovery_Timestamp, t + half * 60))
        near(as.list(d$feature[, ..outcomes]), f)
        slopes <- c(d$feature$slope_up_mgdl_per_min, d$feature$slope_down_mgdl_per_min)
        stopifnot(identical(is.na(slopes), c(FALSE, is.na(half))))
        near(slopes[!is.na(slopes)], expected$slope)
        near(d$fits$slope, expected$slope)
        near(d$fits$y - d$fits$slope * starts, expected$intercept)
        near(d$fits$y, expected$y)
        near(d$fits$yend, expected$yend)

        adjacent <- observed[-length(observed)] & observed[-1L]
        for (line in list(d$line, d$area_2h, d$area_4h)) {
          connected <- head(line$run, -1L) == tail(line$run, -1L)
          stopifnot(identical(head(line$minutes, -1L)[connected], minutes[which(adjacent)]),
            all(diff(line$minutes)[connected] == 5))
        }
        stopifnot(d$feature$cgm_observed_post_2h_pairs_n == sum(adjacent),
          d$feature$cgm_observed_post_4h_pairs_n == sum(adjacent))

        if (has_ggplot) {
          plot <- plot_meal_annotation(result)
          layer <- which(vapply(plot$layers, function(layer) {
            inherits(layer$geom, "GeomSegment") && identical(all.vars(layer$mapping$x), "start")
          }, logical(1)))
          stopifnot(length(layer) == 1L)
          segments <- ggplot2::layer_data(plot, layer)
          stopifnot(identical(segments$x, starts), identical(segments$xend, ends))
          near(segments$y, expected$y)
          near(segments$yend, expected$yend)
          near((segments$yend - segments$y) / (segments$xend - segments$x), d$fits$slope)
        }
      }
    })
  }
}

check_meal_plots <- function(t) {
  pdf <- tempfile(fileext = ".pdf")
  png <- tempfile()
  sentinel <- tempfile(fileext = ".pdf")
  on.exit(unlink(c(pdf, sentinel, png), recursive = TRUE))
  missing_ggplot <- new.env(parent = environment())
  missing_ggplot$requireNamespace <- function(package, quietly) FALSE
  sys.source(file.path("R", "meal_plots.R"), envir = missing_ggplot)
  msgs <- capture.output({
    stopifnot(is.null(missing_ggplot$plot_meal_annotation(NULL)),
      is.null(missing_ggplot$write_meal_plots(NULL, pdf, png)))
  }, type = "message")
  stopifnot(length(msgs) == 2L, all(grepl("install ggplot2", msgs, fixed = TRUE)),
    !file.exists(pdf), !dir.exists(png))

  minutes <- seq(-60, 240, by = 5)
  glucose <- rep(100, length(minutes))
  glucose[match(c(-25, seq(5, 30, 5), 115, 120, 125, 170), minutes)] <-
    c(120, 110, 130, 150, 150, NA, 123, 112, NA, 112, 125)
  result <- make_annotation_result(t, minutes, glucose, c(-2, 166), window_start = 0)
  trace <- .checked_meal_trace(result)
  stopifnot(identical(trace$Timestamp[trace$accepted], t + c(0, 165) * 60),
    !t %in% detect_meals(result$cgm, result$params)$t0)
  d <- .meal_annotation_data(result, 1L, trace)
  stopifnot(
    d$feature$NetCarbs == 24, d$match_offset == 2, -25 %in% d$line$minutes,
    d$rise$minutes == 10, d$streak$minutes == 5,
    identical(d$landmarks$minutes, c(15, 30, 35, 115)),
    identical(d$landmarks$glucose, c(150, 123, 100, 112)),
    d$feature$delta_2h_reading_offset_min == -5,
    identical(d$fits$start, c(0, 15)), identical(d$fits$end, c(15, 30)),
    abs(d$fits$slope[1L] - 3.4) <= 1e-10, abs(d$fits$y[1L] - 97) <= 1e-10,
    d$fits$yend[2L] != d$feature$g_half,
    d$line$run[d$line$minutes == 20] != d$line$run[d$line$minutes == 30],
    d$area_4h$run[d$area_4h$minutes == 115] != d$area_4h$run[d$area_4h$minutes == 125])
  area_from_runs <- function(a) sum(a[, .(area =
    sum(diff(minutes) * (head(top, -1L) + tail(top, -1L) - 2 * d$feature$g_baseline) / 2)),
    by = run]$area)
  stopifnot(abs(area_from_runs(d$area_2h) - d$feature$auc_pos_2h) <= 1e-10,
    abs(area_from_runs(d$area_4h) - d$feature$auc_pos_4h) <= 1e-10)
  missing_change <- make_annotation_result(t, seq(0, 15, 5), c(100, 105, NA, 120), sequence_n = 2L)
  markers <- .meal_annotation_data(missing_change, 1L, .checked_meal_trace(missing_change))
  stopifnot(identical(markers$streak$minutes, 5), identical(markers$rise$minutes, 15))
  changed <- result
  changed$detections <- changed$detections[-1L, ]
  error <- tryCatch(.checked_meal_trace(changed), error = conditionMessage)
  stopifnot(is.character(error), grepl("disagrees", error, fixed = TRUE))

  check_response_plot_fits(t)
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(invisible(NULL))
  deadline <- make_annotation_result(t, seq(0, 65, 5), c(100, rep(105, 12), 120))
  stopifnot(grepl("minimum rise >= 20 mg/dL (+5 to +65 min)",
    plot_meal_annotation(deadline)$labels$subtitle, fixed = TRUE))
  pages <- function(path) {
    bytes <- readBin(path, "raw", file.size(path))
    bytes[bytes == as.raw(0)] <- as.raw(32)
    text <- rawToChar(bytes)
    lengths(regmatches(text, gregexpr("/Type /Page /Parent ", text, fixed = TRUE, useBytes = TRUE)))
  }
  truncated <- make_annotation_result(t, seq(0, 15, 5), c(100, 110, 125, 130), mode = "times_only")
  complete <- make_annotation_result(t, seq(0, 240, 5), c(100, 126, 140, rep(130, 46)))
  stopifnot(grepl("unobserved (follow-up ends at +15 min)", plot_meal_annotation(truncated)$labels$caption,
    fixed = TRUE), grepl("not observed within 240 min", plot_meal_annotation(complete)$labels$caption,
    fixed = TRUE), grepl("not reported", plot_meal_annotation(truncated)$labels$subtitle, fixed = TRUE))
  written <- write_meal_plots(result, pdf, png)
  stopifnot(pages(pdf) == 2L, identical(basename(written$png), c("meal-001.png", "meal-002.png")),
    all(file.exists(written$png)))
  header <- readBin(written$png[1L], "raw", 24L)
  stopifnot(identical(readBin(header[17:24], "integer", 2L, size = 4L, endian = "big"),
    c(3150L, 1980L)))
  none <- make_annotation_result(t, seq(0, 240, 5), c(100, 125, rep(100, 47)), reported = 180)
  empty <- write_meal_plots(none, pdf, png)
  stopifnot(pages(pdf) == 1L, length(empty$png) == 0L)

  grDevices::pdf(sentinel)
  device <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(device), add = TRUE, after = FALSE)
  result$meal_features <- data.table::copy(result$meal_features)
  result$meal_features[1L, slope_up_mgdl_per_min := 0]
  error <- tryCatch(write_meal_plots(result, pdf), error = conditionMessage)
  stopifnot(is.character(error), grepl("fit disagrees", error, fixed = TRUE),
    identical(grDevices::dev.cur(), device))
}
