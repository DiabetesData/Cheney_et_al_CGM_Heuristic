check_export <- function(t, nutrients) {
  root <- tempfile("export-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  example <- function(name) file.path("data", "example", paste0("synthetic_", name, ".csv"))
  csv <- function(dir, name) utils::read.csv(file.path(dir, paste0(name, ".csv")),
    colClasses = "character", check.names = FALSE)
  utc <- function(x) as.POSIXct(x, format = "%Y-%m-%d %H:%M:%S", tz = "UTC")
  lgl <- function(x) as.logical(ifelse(x == "", NA, x))
  close <- function(x, y) identical(is.na(x), is.na(y)) && all(abs(x - y) <= 1e-10, na.rm = TRUE)
  same_tables <- function(a, b) identical(lapply(a, as.list), lapply(b, as.list))
  inventory <- function(dir) sort(list.files(dir, recursive = TRUE, all.files = TRUE))
  csv_files <- c("cgm_import_report.csv", "meal_assignments.csv", "meal_features.csv",
    "parameters.csv", "reference_meals.csv")
  error <- function(expr) tryCatch({ force(expr); "<no error>" }, error = conditionMessage)
  pages <- function(path) {
    bytes <- readBin(path, "raw", file.size(path))
    bytes[bytes == as.raw(0)] <- as.raw(32)
    text <- rawToChar(bytes)
    lengths(regmatches(text, gregexpr("/Type /Page /Parent ", text, fixed = TRUE, useBytes = TRUE)))
  }
  renamed <- c(participant_id = "GlucoseID", reference_id = "gold_id", detection_id = "detected_id",
    reported_time = "gold_Timestamp", detected_time = "detected_Timestamp",
    net_carbohydrate_g = "NetCarbs", in_30_90_g_subset = "in_30_90_subset",
    half_recovery_threshold_mgdl = "g_half", half_recovery_time = "half_recovery_Timestamp",
    nearest_2h_reading_time = "delta_2h_reading_Timestamp")
  check_features <- function(label, exported, result) {
    internal <- result$meal_features
    expected <- names(internal)
    expected[match(renamed, expected)] <- names(renamed)
    expected <- c(setdiff(expected, "time_diff_sec"), "match_offset_min")
    stopifnot(nrow(exported) == nrow(internal), setequal(names(exported), expected))
    for (column in names(exported)) {
      x <- exported[[column]]
      if (column == "match_offset_min") {
        offset <- as.numeric(difftime(internal$detected_Timestamp, internal$gold_Timestamp, units = "mins"))
        ok <- identical(as.numeric(x), offset) && identical(abs(offset) * 60, internal$time_diff_sec)
      } else {
        y <- internal[[if (column %in% names(renamed)) renamed[[column]] else column]]
        ok <- if (inherits(y, "POSIXct")) identical(as.numeric(utc(x)), as.numeric(y))
          else if (is.logical(y)) identical(lgl(x), y)
          else if (is.numeric(y)) close(as.numeric(x), as.numeric(y))
          else identical(x, y)
      }
      if (!isTRUE(ok)) stop(label, ": exported meal_features$", column, " does not round-trip.", call. = FALSE)
    }
  }

  # Optimized nutrient example, CSV only: inventory, exact settings and replay.
  dir <- file.path(root, "nutrients")
  exported <- export_results(nutrients, dir, pdf = FALSE)
  stopifnot(identical(inventory(dir), sort(c(csv_files, "grid_scores.csv", "session_info.txt"))),
    identical(sort(exported$files), inventory(dir)))
  p <- csv(dir, "parameters")
  stopifnot(nrow(p) == 1L, p$run_type == "optimized", p$meal_mode == "nutrients",
    p$trigger_rate_mgdl_per_min == "0.60000000000000009", p$minimum_rise_mgdl == "10",
    p$must_rise_window_min == "60", p$n_settings_evaluated == "800",
    p$true_positives == "22", p$false_positives == "1", p$false_negatives == "1",
    p$n_reference_meals == "23", p$n_excluded_episodes == "2", p$reason == "", p$notice == "",
    as.numeric(p$score) == nutrients$counts$score)
  params <- read_parameters_csv(file.path(dir, "parameters.csv"))
  stopifnot(setequal(names(params), names(nutrients$params)),
    identical(unlist(params[names(nutrients$params)]), vapply(nutrients$params, as.numeric, 0)))
  ambiguous <- file.path(root, "ambiguous.csv")
  lines <- readLines(file.path(dir, "parameters.csv"))
  writeLines(paste0(lines, c(",trigger_rate_mgdl_per_min", ",0.8")), ambiguous)
  stopifnot(grepl("Ambiguous CSV headers", error(read_parameters_csv(ambiguous)), fixed = TRUE))

  g <- csv(dir, "grid_scores")
  grid <- nutrients$grid_scores
  stopifnot(nrow(g) == 800L, identical(g$rank, as.character(1:800)),
    identical(as.numeric(g$trigger_rate_mgdl_per_min), as.numeric(grid$trigger_rate_mgdl_per_min)),
    identical(as.numeric(g$minimum_rise_mgdl), as.numeric(grid$confirm_rise_mgdl)),
    identical(as.numeric(g$consecutive_increases_n), as.numeric(grid$consecutive_increase_n)),
    identical(as.numeric(g$blackout_min), as.numeric(grid$blackout_min)),
    all(g$must_rise_window_min == "60"), close(as.numeric(g$score), grid$score),
    identical(as.integer(g$true_positives), as.integer(grid$matches)),
    identical(as.integer(g$false_positives), as.integer(grid$falsePositives)),
    identical(as.integer(g$false_negatives), as.integer(grid$missedMeals)))

  replay <- run_participant(example("cgm"), example("meals_nutrients"), "nutrients", params = params)
  stopifnot(same_tables(replay[c("detections", "matches")], nutrients[c("detections", "matches")]),
    same_tables(replay$assignments, nutrients$assignments),
    identical(as.list(replay$counts[, .(tp, fp, fn, n_ref)]),
      as.list(nutrients$counts[, .(tp, fp, fn, n_ref)])),
    close(replay$counts$score, nutrients$counts$score))
  check_features("Optimized nutrients", csv(dir, "meal_features"), nutrients)
  check_features("Replay from parameters.csv", csv(dir, "meal_features"), replay)

  # The displayed 0.6 is not the grid value; replaying it adds the January 6 FP.
  rounded <- params
  rounded$trigger_rate_mgdl_per_min <- round(params$trigger_rate_mgdl_per_min, digits = 1)
  rounded_run <- run_participant(example("cgm"), example("meals_nutrients"), "nutrients", rounded)
  stopifnot(rounded$trigger_rate_mgdl_per_min == 0.6, params$trigger_rate_mgdl_per_min != 0.6,
    rounded_run$counts$fp == nutrients$counts$fp + 1L, rounded_run$counts$tp == nutrients$counts$tp)

  a <- csv(dir, "meal_assignments")
  tp <- a[a$status == "TP", ]
  m <- nutrients$matches
  stopifnot(nrow(a) == 24L, identical(as.vector(table(factor(a$status, c("TP", "FP", "FN")))),
      c(22L, 1L, 1L)),
    identical(as.integer(tp$reference_id), m$gold_id), identical(as.integer(tp$detection_id), m$detected_id),
    identical(as.integer(tp$meal_id), m$meal_id),
    identical(as.numeric(utc(tp$reported_time)), as.numeric(m$gold_Timestamp)),
    identical(as.numeric(utc(tp$detected_time)), as.numeric(m$detected_Timestamp)),
    identical(as.numeric(tp$match_offset_min) * 60,
      as.numeric(m$detected_Timestamp) - as.numeric(m$gold_Timestamp)),
    a$reported_time[a$status == "FP"] == "", a$detected_time[a$status == "FP"] == "2001-01-02 15:30:00",
    a$detected_time[a$status == "FN"] == "", a$reported_time[a$status == "FN"] == "2001-01-03 18:45:00",
    all(a$match_offset_min[a$status != "TP"] == ""))

  r <- csv(dir, "reference_meals")
  scored <- r[r$scored == "TRUE", ]
  stopifnot(nrow(r) == 25L, nrow(scored) == 23L, r$input_rows[1L] == "1;2",
    identical(as.integer(scored$reference_id), 1:23),
    identical(sort(r$eligibility_reason[r$scored == "FALSE"]),
      c("below_15_g_net_carbohydrate", "outside_cgm_grid")),
    all(r$reference_id[r$scored == "FALSE"] == ""), all(r$status[r$scored == "FALSE"] == ""),
    sum(scored$status == "FN") == 1L, any(r$in_30_90_g_subset == "FALSE" & r$scored == "TRUE"))
  report <- csv(dir, "cgm_import_report")
  stopifnot(identical(lapply(report[names(nutrients$import_reports$cgm)], as.integer),
      nutrients$import_reports$cgm),
    report$detection_window_start == "2001-01-01 01:30:00", report$last_bin_time == "2001-01-08 00:00:00")
  info <- readLines(file.path(dir, "session_info.txt"))
  private <- c(root, normalizePath(root), tempdir(), normalizePath(tempdir()), getwd(),
    path.expand("~"), Sys.getenv(c("HOME", "USERPROFILE", "R_LIBS_USER")))
  user <- Sys.info()[["user"]]
  if (nchar(user) >= 4L) private <- c(private, user)
  private <- unique(private[nzchar(private)])
  stopifnot(any(grepl("Run type: optimized", info, fixed = TRUE)),
    !any(vapply(private, function(x) any(grepl(x, info, fixed = TRUE)), logical(1))))

  # Fresh-directory policy: no overwrite and no mixing with unrelated files.
  contents <- function(path) lapply(file.path(path, inventory(path)),
    function(file) readBin(file, "raw", file.size(file)))
  before <- contents(dir)
  stopifnot(grepl("not empty", error(export_results(nutrients, dir, pdf = FALSE)), fixed = TRUE),
    identical(contents(dir), before))
  busy <- file.path(root, "busy")
  dir.create(busy)
  writeLines("keep", file.path(busy, "notes.txt"))
  stopifnot(grepl("not empty", error(export_results(nutrients, busy)), fixed = TRUE),
    identical(inventory(busy), "notes.txt"), identical(readLines(file.path(busy, "notes.txt")), "keep"))
  unused <- file.path(root, "unused")
  stopifnot(grepl("requires pdf", error(export_results(nutrients, unused, pdf = FALSE, png = TRUE)),
    fixed = TRUE), !file.exists(unused))
  taken <- new_output_dir("run", root)
  dir.create(taken)
  stopifnot(startsWith(basename(taken), "run-"), new_output_dir("run", root) != taken)

  # Fixed times-only replay into an existing empty folder keeps nutrients unknown.
  dir <- file.path(root, "times-only")
  dir.create(dir)
  times <- suppressMessages(run_participant(example("cgm"), example("meals_times_only"),
    "times_only", params))
  export_results(times, dir, pdf = FALSE)
  stopifnot(identical(inventory(dir), sort(c(csv_files, "session_info.txt"))))
  p <- csv(dir, "parameters")
  r <- csv(dir, "reference_meals")
  a <- csv(dir, "meal_assignments")
  stopifnot(p$run_type == "fixed", p$n_settings_evaluated == "", grepl("differs", p$notice),
    p$trigger_rate_mgdl_per_min == "0.60000000000000009",
    identical(read_parameters_csv(file.path(dir, "parameters.csv")), params),
    identical(c(p$true_positives, p$false_positives, p$false_negatives), c("22", "1", "2")),
    all(unlist(r[c("carbohydrate_g", "fiber_g", "net_carbohydrate_g", "carbohydrate_eligible",
      "in_30_90_g_subset")]) == ""),
    identical(sort(unique(r$eligibility_reason)), c("included", "outside_cgm_grid")),
    all(a$net_carbohydrate_g == ""), all(a$in_30_90_g_subset == ""))
  check_features("Fixed times-only", csv(dir, "meal_features"), times)

  # Small synthetic edge cases, including plots and the no-ggplot2 path.
  cgm_path <- file.path(root, "cgm.csv")
  meals_path <- file.path(root, "meals.csv")
  clock <- function(minutes) format(t + minutes * 60, "%Y-%m-%d %H:%M:%S", tz = "UTC")
  write_cgm <- function(spikes) {
    minute <- seq(-370, 915, by = 5)
    write.csv(data.frame(timestamp = clock(minute),
      glucose_mgdl = ifelse(minute %in% spikes, 125, 100)), cgm_path, row.names = FALSE)
  }
  fixed <- list(trigger_rate_mgdl_per_min = 1, confirm_rise_mgdl = 20,
    consecutive_increase_n = 1, blackout_min = 120)
  run <- function(meal_minutes) {
    writeLines(c("timestamp", clock(meal_minutes)), meals_path)
    suppressMessages(run_participant(cgm_path, meals_path, "times_only", fixed))
  }
  export_case <- function(label, result, counts, ...) {
    dir <- file.path(root, label)
    export_results(result, dir, ...)
    a <- csv(dir, "meal_assignments")
    stopifnot(identical(as.vector(table(factor(a$status, c("TP", "FP", "FN")))), counts))
    dir
  }
  write_cgm(c(65, 305))
  tp_fp <- export_case("tp-fp", run(0), c(1L, 1L, 0L), pdf = FALSE)
  write_cgm(65)
  tp_fn <- export_case("tp-fn", run(c(0, 200)), c(1L, 0L, 1L), pdf = FALSE)
  write_cgm(numeric())
  zero <- run(0)
  fn_only <- export_case("fn-only", zero, c(0L, 0L, 1L), pdf = FALSE)
  stopifnot(nrow(csv(fn_only, "meal_features")) == 0L,
    identical(names(csv(fn_only, "meal_features")), names(csv(tp_fn, "meal_features"))))

  write.csv(data.frame(timestamp = clock(0), carbohydrate_g = 14, fiber_g = 0), meals_path,
    row.names = FALSE)
  none <- run_participant(cgm_path, meals_path, "nutrients")
  none_dir <- export_case("none", none, c(0L, 0L, 0L), pdf = FALSE)
  p <- csv(none_dir, "parameters")
  r <- csv(none_dir, "reference_meals")
  stopifnot(identical(inventory(none_dir), sort(c(csv_files, "session_info.txt"))),
    p$run_type == "not_run", p$reason == "no_eligible_reference_meals", p$score == "",
    p$trigger_rate_mgdl_per_min == "", p$true_positives == "0",
    r$eligibility_reason == "below_15_g_net_carbohydrate", r$reference_id == "", r$status == "",
    identical(names(csv(none_dir, "meal_assignments")), names(csv(tp_fn, "meal_assignments"))),
    csv(none_dir, "cgm_import_report")$detection_window_start == "",
    grepl("no_eligible_reference_meals",
      error(read_parameters_csv(file.path(none_dir, "parameters.csv"))), fixed = TRUE))

  # Without ggplot2, requested CSVs are still written and the plots are skipped.
  missing_ggplot <- new.env(parent = environment())
  missing_ggplot$requireNamespace <- function(package, quietly) {
    package != "ggplot2" && base::requireNamespace(package, quietly = quietly)
  }
  for (file in c("meal_plots.R", "export.R")) sys.source(file.path("R", file), envir = missing_ggplot)
  no_plot <- file.path(root, "no-ggplot2")
  msgs <- capture.output(missing_ggplot$export_results(run(0), no_plot, pdf = TRUE, png = TRUE),
    type = "message")
  info <- readLines(file.path(no_plot, "session_info.txt"))
  stopifnot(identical(inventory(no_plot), sort(c(csv_files, "session_info.txt"))),
    any(grepl("install ggplot2", msgs, fixed = TRUE)),
    any(info == "Plots: skipped (ggplot2 not installed)"), any(info == "ggplot2: not installed"))

  if (!requireNamespace("ggplot2", quietly = TRUE)) return(invisible(NULL))
  write_cgm(c(65, 305))
  plotted <- export_case("plots", run(0), c(1L, 1L, 0L), pdf = TRUE, png = TRUE)
  stopifnot(identical(inventory(plotted),
      sort(c(csv_files, "meal_annotations.pdf", "png/meal-001.png", "session_info.txt"))),
    pages(file.path(plotted, "meal_annotations.pdf")) == nrow(csv(plotted, "meal_features")))
  for (dir in c(export_case("plots-none", zero, c(0L, 0L, 1L), png = TRUE),
      export_case("plots-no-refs", none, c(0L, 0L, 0L), png = TRUE))) {
    stopifnot(pages(file.path(dir, "meal_annotations.pdf")) == 1L, !dir.exists(file.path(dir, "png")))
  }
}
