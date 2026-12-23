.meal_plot_available <- function() {
  if (requireNamespace("ggplot2", quietly = TRUE)) return(TRUE)
  message("Plotting skipped: install ggplot2 with install.packages('ggplot2').")
  FALSE
}

.meal_annotation_data <- function(result, match_index, trace) {
  meal <- result$matches[match_index, ]
  row <- match(meal$meal_id, result$meal_features$meal_id)
  onset <- meal$detected_Timestamp
  i <- match(onset, trace$Timestamp)
  if (is.na(i) || !trace$accepted[i] || is.na(row) ||
      !identical(onset, result$meal_features$detected_Timestamp[row])) {
    stop("No exact traced onset and feature row for matched meal ", meal$meal_id, ".", call. = FALSE)
  }
  f <- result$meal_features[row, ]
  mins <- function(timestamp) as.numeric(difftime(timestamp, onset, units = "mins"))
  minutes <- seq(-60, 240, by = 5)
  glucose <- result$cgm$GlucoseValue[match(onset + minutes * 60, result$cgm$Timestamp)]
  last_observed <- mins(max(result$cgm$Timestamp[is.finite(result$cgm$GlucoseValue)]))
  observed <- data.table::data.table(minutes, glucose, run = cumsum(!is.finite(glucose)))
  observed <- observed[is.finite(glucose)]
  connected <- function(d) d[, .SD[.N > 1L], by = run]
  area <- function(end) {
    d <- connected(observed[minutes >= 0 & minutes <= end])
    d[, top := pmax(glucose, f$g_baseline)]
    d
  }

  half <- mins(f$half_recovery_Timestamp)
  nearest <- mins(f$delta_2h_reading_Timestamp)
  landmarks <- data.table::data.table(
    kind = c("First peak", "Half-recovery", "Baseline return", "Nearest +120 reading"),
    minutes = c(f$t_to_peak_min, half, f$t_back_to_baseline_min, nearest))
  landmarks[, glucose := observed$glucose[match(minutes, observed$minutes)]]
  landmarks <- landmarks[is.finite(glucose)]
  fit <- function(start, end, expected, label) {
    if (!is.finite(expected)) return(NULL)
    d <- observed[minutes >= start & minutes <= end]
    coef <- stats::coef(stats::lm(glucose ~ minutes, data = d))
    slope <- unname(coef[2L])
    if (!is.finite(slope) || abs(slope - expected) > 1e-10) {
      stop(label, " fit disagrees with the returned slope for meal ", meal$meal_id, ".", call. = FALSE)
    }
    data.table::data.table(start, end, y = unname(coef[1L]) + slope * start,
      yend = unname(coef[1L]) + slope * end, slope)
  }
  fits <- data.table::rbindlist(list(
    fit(0, f$t_to_peak_min, f$slope_up_mgdl_per_min, "Pre-peak"),
    fit(f$t_to_peak_min, half, f$slope_down_mgdl_per_min, "Peak-to-half")))

  trigger <- i + 1L
  streak <- seq.int(trigger, length.out = result$params$consecutive_increase_n)
  streak <- streak[which(trace$delta[streak] > 0)]
  trace_points <- function(idx) {
    data.table::data.table(minutes = mins(trace$Timestamp[idx]), glucose = trace$glucose[idx])
  }
  list(feature = f, observed = observed, line = connected(observed),
    area_2h = area(120), area_4h = area(240), landmarks = landmarks, fits = fits,
    rate = trace_points(c(i, trigger)), streak = trace_points(streak),
    rise = trace_points(trace$rise_hit[trigger]), last_observed = last_observed,
    match_offset = -mins(meal$gold_Timestamp))
}

.draw_meal_annotation <- function(result, d) {
  f <- d$feature
  params <- result$params
  value <- function(x, unit) {
    if (is.finite(x)) paste(format(round(x, 3), trim = TRUE, scientific = FALSE), unit) else "unavailable"
  }
  signed <- function(x) {
    if (is.finite(x)) paste0(if (x >= 0) "+", value(x, "min")) else "unavailable"
  }
  setting <- function(x) {
    short <- format(x, trim = TRUE, decimal.mark = ".")
    if (as.numeric(short) == x) short else sprintf("%.17g", x)
  }
  clock <- function(x) format(x, "%Y-%m-%d %H:%M:%S", tz = "UTC")
  landmark <- function(name) d$landmarks[kind == name]
  half <- landmark("Half-recovery")
  back <- landmark("Baseline return")
  reading <- landmark("Nearest +120 reading")
  followup <- if (d$last_observed < 240) {
    paste0("follow-up ends at ", signed(d$last_observed))
  } else if (!f$cgm_complete_post_4h) "gaps within 240 min"
  absent <- if (is.null(followup)) "not observed within 240 min" else
    paste0("unobserved (", followup, ")")
  coverage <- function(window, suffix = "_n") paste0(f[[paste0("cgm_observed_", window, suffix)]],
    "/", f[[paste0("cgm_expected_", window, suffix)]])
  net <- if (result$meal_mode == "times_only") {
    "Net carbohydrate: not reported | Times-only references have no 15 g cutoff and differ from the manuscript."
  } else paste("Net carbohydrate:", value(f$NetCarbs, "g"))
  subtitle <- paste(
    sprintf("Reported: %s   |   Detected: %s   |   Offset (detected - reported): %s",
      clock(f$gold_Timestamp), clock(f$detected_Timestamp), signed(d$match_offset)),
    net,
    sprintf("Four criteria: rate >= %s mg/dL/min  |  sequence of %d %s  |  minimum rise >= %s mg/dL (+5 to +%d min)  |  %d min blackout",
      setting(params$trigger_rate_mgdl_per_min), params$consecutive_increase_n,
      if (params$consecutive_increase_n == 1L) "interval" else "intervals",
      setting(params$confirm_rise_mgdl), 5L + params$confirm_window_min, params$blackout_min),
    sep = "\n")
  caption <- paste(
    sprintf("Baseline (-30 to 0 min): %s    |    First peak: %s at %s    |    Peak excursion: %s",
      value(f$g_baseline, "mg/dL"), value(f$g_peak, "mg/dL"),
      signed(f$t_to_peak_min), value(f$delta_peak, "mg/dL")),
    sprintf("Fitted slopes (navy dashes): onset to peak %s    |    peak to half-recovery %s",
      value(f$slope_up_mgdl_per_min, "mg/dL/min"), value(f$slope_down_mgdl_per_min, "mg/dL/min")),
    sprintf("Half threshold: %s    |    Half-recovery: %s    |    Baseline return: %s",
      value(f$g_half, "mg/dL"),
      if (nrow(half)) sprintf("%s after peak (%s at %s)", value(f$peak_to_half_min, "min"),
        value(half$glucose, "mg/dL"), signed(half$minutes)) else absent,
      if (nrow(back)) signed(f$t_back_to_baseline_min) else absent),
    sprintf("2-h change: %s    |    Nearest +120 reading: %s",
      value(f$delta_2h, "mg/dL"), if (nrow(reading)) sprintf("%s at %s (offset %s)",
        value(reading$glucose, "mg/dL"), signed(reading$minutes),
        signed(f$delta_2h_reading_offset_min)) else "unavailable"),
    sprintf("Positive area:  2 h (darker) %s    |    4 h (full shaded area) %s",
      value(f$auc_pos_2h, "mg/dL * min"), value(f$auc_pos_4h, "mg/dL * min")),
    sprintf("Coverage (observed/expected bins): baseline %s, 2 h %s, 4 h %s    |    Adjacent pairs: 2 h %s, 4 h %s%s",
      coverage("baseline"), coverage("post_2h"), coverage("post_4h"),
      coverage("post_2h", "_pairs_n"), coverage("post_4h", "_pairs_n"),
      if (is.null(followup)) "" else paste0(" (", followup, ")")),
    sep = "\n")

  orange <- "#B84A00"
  navy <- "#173B63"
  purple <- "#744381"
  landmark_colors <- c("First peak" = "#005D91", "Half-recovery" = purple,
    "Baseline return" = navy, "Nearest +120 reading" = "#00745F")
  yr <- range(c(d$observed$glucose, d$fits$y, d$fits$yend, f$g_baseline, f$g_half))
  span <- max(diff(yr), 10)
  callout_y <- yr[2L] + 0.33 * span
  first <- d$rate[2L, ]
  callout_leads <- unique(rbind(first, d$rise))
  callout_leads[, label_x := if (.N == 1L) 43 else c(25, 58)]
  callout <- sprintf("Initial rate: %s (0 to +5 min)\nConsecutive increases: %d of %d changes observed\nMinimum rise met: %s at %s",
    value(diff(d$rate$glucose) / 5, "mg/dL/min"), nrow(d$streak), params$consecutive_increase_n,
    value(d$rise$glucose - d$rate$glucose[1L], "mg/dL"), signed(d$rise$minutes))

  p <- ggplot2::ggplot(d$observed, ggplot2::aes(minutes, glucose)) +
    ggplot2::annotate("rect", xmin = -30, xmax = 0, ymin = -Inf, ymax = Inf, fill = "#EDF0F4") +
    ggplot2::geom_ribbon(data = d$area_4h, ggplot2::aes(ymin = f$g_baseline, ymax = top, group = run),
      fill = "#DBEFF8") +
    ggplot2::geom_ribbon(data = d$area_2h, ggplot2::aes(ymin = f$g_baseline, ymax = top, group = run),
      fill = "#A8D8EF") +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "#686868") +
    ggplot2::geom_hline(yintercept = f$g_baseline, linetype = "dotted", colour = navy) +
    ggplot2::annotate("segment", x = f$t_to_peak_min, xend = if (nrow(half)) half$minutes else 240,
      y = f$g_half, yend = f$g_half, colour = purple, linetype = "dotdash", linewidth = 0.45) +
    ggplot2::geom_vline(data = half, ggplot2::aes(xintercept = minutes), colour = purple,
      linetype = "dotted") +
    ggplot2::geom_vline(data = back, ggplot2::aes(xintercept = minutes), colour = navy,
      linetype = "dotted") +
    ggplot2::geom_line(data = d$line, ggplot2::aes(group = run), colour = "#323232", linewidth = 0.55) +
    ggplot2::geom_point(colour = "#323232", size = 0.9)
  if (nrow(d$fits)) {
    p <- p + ggplot2::geom_segment(data = d$fits,
      ggplot2::aes(x = start, xend = end, y = y, yend = yend), inherit.aes = FALSE,
      colour = navy, linewidth = 0.8, linetype = "longdash")
  }
  p +
    ggplot2::geom_point(data = d$landmarks, ggplot2::aes(shape = kind, colour = kind),
      size = 3.3, stroke = 0.9) +
    ggplot2::scale_shape_manual(NULL, values = c("First peak" = 2, "Half-recovery" = 0,
      "Baseline return" = 6, "Nearest +120 reading" = 4)) +
    ggplot2::scale_colour_manual(NULL, values = landmark_colors) +
    ggplot2::geom_segment(data = callout_leads,
      ggplot2::aes(x = label_x, xend = minutes, y = callout_y, yend = glucose),
      inherit.aes = FALSE, colour = orange, linewidth = 0.35) +
    ggplot2::geom_line(data = d$rate, colour = orange, linewidth = 1.2) +
    ggplot2::geom_point(data = d$streak, shape = 1, colour = orange, size = 4.5, stroke = 0.85) +
    ggplot2::geom_point(data = d$rise, shape = 23, colour = orange, fill = "#FADDC8",
      size = 2.7, stroke = 0.7) +
    ggplot2::annotate("label", x = 43, y = callout_y, label = callout,
      colour = orange, fill = "#FFF9F3", size = 3.35, linewidth = 0.35) +
    ggplot2::scale_x_continuous(breaks = seq(-60, 240, by = 30)) +
    ggplot2::scale_y_continuous(sec.axis = ggplot2::sec_axis(~ . / 18, name = "Glucose (mmol/L)")) +
    ggplot2::coord_cartesian(xlim = c(-60, 240), ylim = yr + c(-0.06, 0.57) * span) +
    ggplot2::labs(title = paste("Matched meal", f$meal_id, "| Participant:", result$participant_id),
      subtitle = subtitle, x = "Minutes from detected onset", y = "Glucose (mg/dL)", caption = caption) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "bottom",
      legend.margin = ggplot2::margin(0, 0, 0, 0),
      plot.title = ggplot2::element_text(face = "bold", size = 15),
      plot.subtitle = ggplot2::element_text(lineheight = 1.15, size = 10),
      plot.caption = ggplot2::element_text(hjust = 0, lineheight = 1.15, size = 9.5),
      plot.margin = ggplot2::margin(12, 15, 12, 15))
}

plot_meal_annotation <- function(result, match_index = 1L) {
  if (!.meal_plot_available()) return(invisible(NULL))
  if (!is.numeric(match_index) || length(match_index) != 1L ||
      !is.finite(match_index) || match_index != floor(match_index) ||
      match_index < 1L || match_index > nrow(result$matches)) {
    stop("match_index must select a row of result$matches.", call. = FALSE)
  }
  trace <- .checked_meal_trace(result)
  .draw_meal_annotation(result, .meal_annotation_data(result, match_index, trace))
}

.with_meal_plot_device <- function(open, draw) {
  force(open)
  device <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(device))
  force(draw)
}

write_meal_plots <- function(result, pdf_path, png_dir = NULL) {
  if (!.meal_plot_available()) return(invisible(NULL))
  trace <- .checked_meal_trace(result)
  indices <- seq_len(nrow(result$matches))
  png_paths <- character()
  if (!is.null(png_dir) && length(indices)) {
    if (!dir.exists(png_dir) && !dir.create(png_dir, recursive = TRUE)) {
      stop("Cannot create PNG directory: ", png_dir, call. = FALSE)
    }
    if (length(list.files(png_dir, pattern = "^meal-[0-9]+\\.png$"))) {
      stop("Use a fresh PNG directory to avoid mixing images from different runs.", call. = FALSE)
    }
    png_paths <- file.path(png_dir, sprintf("meal-%03d.png", indices))
  }
  width <- 10.5
  height <- 6.6
  .with_meal_plot_device(grDevices::pdf(pdf_path, width, height, onefile = TRUE), {
    if (!length(indices)) {
      print(ggplot2::ggplot() +
        ggplot2::annotate("text", x = 0, y = 0, label = "No matched meals.", size = 6) +
        ggplot2::theme_void())
    }
    for (i in indices) {
      p <- .draw_meal_annotation(result, .meal_annotation_data(result, i, trace))
      print(p)
      if (length(png_paths)) {
        .with_meal_plot_device(
          grDevices::png(png_paths[i], width, height, units = "in", res = 300), print(p))
      }
    }
  })
  invisible(list(pdf = pdf_path, png = png_paths))
}
