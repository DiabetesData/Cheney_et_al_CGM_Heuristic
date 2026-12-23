# Invented seven-day example for one participant. Sourcing writes nothing;
# call make_synthetic_example(out_dir) to write the three example CSVs.

synthetic_example_plan <- function() {
  at <- function(day, clock) {
    as.POSIXct(sprintf("2001-01-%02d %s", day, clock), tz = "UTC")
  }
  items <- data.table::data.table(
    timestamp = at(
      c(1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 5, 6, 6, 6, 7, 7, 7, 7, 8),
      c("07:30", "07:30", "12:30", "18:30", "07:15", "12:00", "19:00", "07:45",
        "12:15", "18:45", "08:00", "11:00", "13:00", "19:15", "07:00", "10:00",
        "10:45", "13:30", "19:30", "08:00", "12:45", "19:00", "08:30", "13:00",
        "18:00", "22:30", "07:30")),
    carbohydrate_g = c(45, 6, 60, 70, 50, 27, 112, 55, 58, 52, 52, 18, 62, 75, 57,
      12, 14, 66, 63, 50, 60, 72, 52, 62, 70, 45, 57),
    fiber_g = c(5, 0, 8, 10, 6, 3, 12, 7, 8, 7, 6, 5, 7, 10, 7, 2, 2, 8, 8, 6, 8,
      10, 6, 8, 10, 5, 7)
  )
  # Glucose responses above baseline: amplitude (mg/dL), minutes to peak,
  # minutes of fall, and any level held until 240 minutes after the start.
  responses <- data.table::data.table(
    start = at(
      c(1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 6, 6, 6, 6, 7, 7, 7, 7),
      c("07:40", "12:35", "18:40", "07:20", "12:10", "15:30", "19:05", "07:50",
        "12:50", "16:00", "08:05", "11:00", "13:05", "19:20", "07:00", "10:05",
        "13:35", "19:35", "08:10", "12:50", "16:00", "19:05", "08:35", "13:10",
        "18:05", "22:35")),
    amp = c(70, 75, 80, 65, 45, 55, 110, 70, 70, 24, 70, 6, 75, 75, 70, 40, 75, 75,
      65, 72, 15, 80, 68, 74, 78, 55),
    peak = c(40, 35, 45, 35, 30, 30, 55, 40, 40, 60, 40, 30, 40, 50, 40, 30, 40, 45,
      35, 40, 40, 45, 40, 40, 45, 30),
    fall = c(120, 120, 130, 120, 100, 100, 150, 120, 120, 90, 120, 60, 120, 480, 120,
      100, 60, 120, 120, 120, 80, 130, 120, 120, 130, 100),
    residual = c(rep(0, 16), 22.5, rep(0, 9)),
    rise = c(rep("sine", 9), "linear", rep("sine", 16))
  )
  # Missing readings: a 20-minute baseline gap and a gap around +120 minutes.
  gaps <- at(c(2, 2, 2, 2, 4, 4, 4, 4, 4),
    c("06:55", "07:00", "07:05", "07:10", "14:55", "15:00", "15:05", "15:10", "15:15"))
  list(items = items, responses = responses, missing_bins = gaps,
    cgm_start = at(1, "00:00"), cgm_days = 7L, reading_offset_sec = 150)
}

.synthetic_response <- function(m, amp, peak, fall, residual, rise) {
  up <- if (rise == "linear") m / peak else sin(pi / 2 * pmin(m, peak) / peak)
  down <- function(d, span) (1 + cos(pi * pmin(pmax(d, 0), span) / span)) / 2
  y <- ifelse(m <= peak, amp * up, residual + (amp - residual) * down(m - peak, fall))
  y <- y - residual * (1 - down(m - 240, 90))
  ifelse(m <= 0, 0, y)
}

make_synthetic_example <- function(out_dir, overwrite = FALSE) {
  if (missing(out_dir) || !is.character(out_dir) || length(out_dir) != 1L ||
      is.na(out_dir) || !nzchar(out_dir)) {
    stop("Supply out_dir, the folder for the three example CSV files.", call. = FALSE)
  }
  paths <- file.path(out_dir, c("synthetic_cgm.csv", "synthetic_meals_nutrients.csv",
    "synthetic_meals_times_only.csv"))
  if (!overwrite && any(file.exists(paths))) {
    stop("Example files already exist; set overwrite = TRUE to replace: ",
      paste(paths[file.exists(paths)], collapse = ", "), call. = FALSE)
  }
  plan <- synthetic_example_plan()
  grid <- plan$cgm_start + (seq_len(plan$cgm_days * 288L) - 1L) * 300
  hour <- as.numeric(difftime(grid, trunc(grid, "days"), units = "hours"))
  # Small rise between 03:00 and 06:00, then a slower return by 10:00.
  glucose <- 92 + 8 * pmax(0, pmin((hour - 3) / 3, (10 - hour) / 4))
  for (k in seq_len(nrow(plan$responses))) {
    r <- plan$responses[k]
    m <- as.numeric(difftime(grid, r$start, units = "mins"))
    glucose <- glucose + .synthetic_response(m, r$amp, r$peak, r$fall, r$residual, r$rise)
  }
  keep <- !grid %in% plan$missing_bins
  clock <- function(x, fmt) format(x, fmt, tz = "UTC")
  cgm <- data.table::data.table(
    timestamp = clock(grid[keep] + plan$reading_offset_sec, "%Y-%m-%d %H:%M:%S"),
    glucose_mgdl = as.integer(round(glucose[keep])))
  meals <- data.table::copy(plan$items)[, timestamp := clock(timestamp, "%Y-%m-%d %H:%M")]

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  write <- function(x, path) data.table::fwrite(x, path, eol = "\n")
  write(cgm, paths[1L])
  write(meals, paths[2L])
  write(meals[, .(timestamp)], paths[3L])
  invisible(paths)
}
