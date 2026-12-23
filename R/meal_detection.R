default_infi_grid <- function() {
  expand.grid(
    trigger_rate_mgdl_per_min = seq(0, 1.8, by = 0.2),      # mg/dL/min (0–9 per 5 min)
    confirm_rise_mgdl = seq(10, 55, by = 5),       # mg/dL
    blackout_min = 120,
    consecutive_increase_n = 1:8,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
}

finer_grid_sensitivity_grid <- function(resolution = c("half", "quarter")) {
  resolution <- match.arg(resolution)
  if (resolution == "quarter") {
    # Insert midpoints while retaining every previous threshold bit-for-bit.
    previous <- finer_grid_sensitivity_grid("half")
    bisect <- function(x) {
      x <- sort(unique(x))
      sort(c(x, head(x, -1L) + diff(x) / 2))
    }
    return(expand.grid(
      trigger_rate_mgdl_per_min = bisect(previous$trigger_rate_mgdl_per_min),
      confirm_rise_mgdl = bisect(previous$confirm_rise_mgdl),
      blackout_min = 120,
      consecutive_increase_n = 1:8,
      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
    ))
  }
  expand.grid(
    trigger_rate_mgdl_per_min = sort(c(seq(0, 1.8, by = 0.2), seq(0, 1.6, by = 0.2) + 0.1)),
    confirm_rise_mgdl = 10 + (0:18) * 2.5,
    blackout_min = 120,
    consecutive_increase_n = 1:8,
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )
}

.as_meal_timestamp <- function(x) {
  dt <- data.table::as.data.table(x)
  
  if ("Timestamp" %in% names(dt)) return(dt)
  
  if ("t0" %in% names(dt)) {
    dt[, Timestamp := t0]
    return(dt)
  }
  
  if ("meal_time" %in% names(dt)) {
    dt[, Timestamp := meal_time]
    return(dt)
  }
  
  if ("detected_time" %in% names(dt)) {
    dt[, Timestamp := detected_time]
    return(dt)
  }
  
  stop("Expected a time column: one of Timestamp, t0, meal_time, detected_time")
}

subset_cgm_to_reference_window <- function(cgm_dt, ref_meals, pad_hours = 6) {
  stopifnot(data.table::is.data.table(cgm_dt), "Timestamp" %in% names(cgm_dt))
  stopifnot(data.table::is.data.table(ref_meals), "Timestamp" %in% names(ref_meals))
  if (!nrow(ref_meals)) return(cgm_dt[0])  # empty
  
  w <- range(ref_meals$Timestamp, na.rm = TRUE)
  pad <- pad_hours * 3600
  start <- as.POSIXct(as.numeric(w[1]) - pad, origin = "1970-01-01", tz = attr(w[1], "tzone"))
  end   <- as.POSIXct(as.numeric(w[2]) + pad, origin = "1970-01-01", tz = attr(w[2], "tzone"))
  
  cgm_dt[Timestamp >= start & Timestamp <= end]
}

.match_meals_nearest_neighbor <- function(
    ref_times,
    inf_times,
    cutoff_hours = 1
) {
  stopifnot(inherits(ref_times, "POSIXct"))
  stopifnot(inherits(inf_times, "POSIXct"))
  
  n_ref <- length(ref_times)
  n_inf <- length(inf_times)
  
  cutoffSec <- cutoff_hours * 3600
  
  # Output vectors
  match_ref_to_inf <- rep(NA_integer_, n_ref)
  time_diff_sec    <- rep(NA_real_,    n_ref)
  used_inf         <- rep(FALSE,       n_inf)
  
  # Early exit: no data
  if (n_ref == 0L || n_inf == 0L) {
    return(list(
      match_ref_to_inf = match_ref_to_inf,
      time_diff_sec    = time_diff_sec,
      used_inf         = used_inf
    ))
  }
  
  # Convert POSIXct → pure numeric seconds (fast & safe)
  ref_sec <- unclass(ref_times)
  inf_sec <- unclass(inf_times)
  
  # Greedy nearest-neighbor match (reference → inferred)
  for (i in seq_len(n_ref)) {
    
    # absolute second differences to all inferred times
    diffs <- abs(inf_sec - ref_sec[i])
    
    # block reuse of inferred events already matched
    diffs[used_inf] <- Inf
    
    # j = nearest inferred event
    j <- which.min(diffs)
    
    # If nearest is within cutoff → match it
    if (is.finite(diffs[j]) && diffs[j] <= cutoffSec) {
      used_inf[j]         <- TRUE
      match_ref_to_inf[i] <- j
      time_diff_sec[i]    <- diffs[j]
    } else {
      # leave NA
      match_ref_to_inf[i] <- NA_integer_
      time_diff_sec[i]    <- NA_real_
    }
  }
  
  list(
    match_ref_to_inf = match_ref_to_inf,
    time_diff_sec    = time_diff_sec,
    used_inf         = used_inf
  )
}

score_meals <- function(inferred, reference, cutoff_hours = 1) {
  stopifnot(is.data.frame(reference), is.data.frame(inferred))
  
  ref_aux <- .as_meal_timestamp(reference)
  inf_aux <- .as_meal_timestamp(inferred)
  
  # right after ref_aux/inf_aux are created to make sure empty lists are handled
  if (!("Timestamp" %in% names(ref_aux))) ref_aux[, Timestamp := as.POSIXct(character())]
  if (!("Timestamp" %in% names(inf_aux))) inf_aux[, Timestamp := as.POSIXct(character())]
  
  
  stopifnot(inherits(ref_aux$Timestamp, "POSIXct"), inherits(inf_aux$Timestamp, "POSIXct"))
  
  
  ref <- ref_aux[!is.na(Timestamp)][order(Timestamp)]
  inf <- inf_aux[!is.na(Timestamp)][order(Timestamp)]
  
  cutoffSec <- cutoff_hours * 3600
  false_positive_penalty <- -1
  missed_meal_penalty    <- -1
  
  # Use shared internal matcher
  matches <- .match_meals_nearest_neighbor(
    ref_times   = ref$Timestamp,
    inf_times   = inf$Timestamp,
    cutoff_hours = cutoff_hours
  )
  
  n_ref <- nrow(ref)
  match_ref_to_inf <- matches$match_ref_to_inf
  used_inf         <- matches$used_inf
  time_diff_sec    <- matches$time_diff_sec
  
  matchDetails <- vector("list", length = n_ref)
  
  for (i in seq_len(n_ref)) {
    j <- match_ref_to_inf[i]
    
    if (is.na(j)) {
      # missed gold meal
      matchDetails[[i]] <- list(
        detectedMeal   = NULL,
        timeDifference = NA_real_,
        scoreDelta     = missed_meal_penalty
      )
    } else {
      td <- time_diff_sec[i]  # seconds, already abs()
      scoreDelta <- if (td == 0) 1 else (1 - td / cutoffSec)  # in [0,1]
      matchDetails[[i]] <- list(
        detectedMeal   = j,
        timeDifference = td,
        scoreDelta     = scoreDelta
      )
    }
  }
  
  successfulMatches <- if (length(match_ref_to_inf)) {
    sum(!is.na(match_ref_to_inf))
  } else {
    0L
  }
    missedMeals       <- length(matchDetails) - successfulMatches
  falsePositives    <- sum(!used_inf)
  
  totalScore <- sum(vapply(matchDetails, function(x) x$scoreDelta, numeric(1)))
  totalScore <- totalScore + falsePositives * false_positive_penalty
  
  normalizedScore <- if (nrow(ref) > 0) totalScore / nrow(ref) else 0
  
  list(
    score          = normalizedScore,
    matches        = successfulMatches,
    falsePositives = falsePositives,
    missedMeals    = missedMeals,
    matchDetails   = matchDetails
  )
}

detect_meals <- function(cgm, params = list(), suppress_warnings = FALSE){
  # ---- input checks ----
  stopifnot(is.data.frame(cgm), all(c("Timestamp","GlucoseValue") %in% names(cgm)))
  x <- data.table::as.data.table(cgm)
  if (!inherits(x$Timestamp, "POSIXct")) stop("Timestamp must be POSIXct")
  data.table::setorder(x, Timestamp)
  if (nrow(x) < 3) {
    return(data.table::data.table(
      t0 = as.POSIXct(character(), tz = "UTC"),
      t_confirm = as.POSIXct(character(), tz = "UTC"),
      time_to_confirm_min = numeric(),
      t_peak = as.POSIXct(character(), tz = "UTC"),
      peak = numeric(),
      area_2h = numeric()
    ))
  }
  
  # ---- params ----
  if (!is.null(params$confirm_window_min) && params$confirm_window_min != 60) stop("The analysis uses a 60-minute rise window.")
  P <- utils::modifyList(list(
    trigger_rate_mgdl_per_min = 1.0, # mg/dL per minute
    consecutive_increase_n     = 3,   # forward streak length (bins)
    confirm_rise_mgdl          = 30,  # required net rise
    confirm_window_min         = 60,  # minutes
    blackout_min               = 120, # minutes
    grid                       = "5min",
    bin_agg                    = "mean"
  ), params)
  # ---- warn if using defaults for key parameters ----
  default_vals <- list(
    trigger_rate_mgdl_per_min = 1.0,
    consecutive_increase_n     = 3,
    confirm_rise_mgdl          = 30,
    confirm_window_min         = 60,
    blackout_min               = 120
  )
  
  # check which parameters are missing from the user-supplied list
  missing_keys <- setdiff(names(default_vals), names(params))
  
  # ignore confirm_window_min (default is stable and not critical to override)
  missing_keys <- setdiff(missing_keys, "confirm_window_min")
  
  if (!suppress_warnings && length(missing_keys)) {
    warning(sprintf(
      "detect_meals(): using default values for %s — verify these are intended.",
      paste(missing_keys, collapse = ", ")
    ), call. = FALSE)
  }
  
  
  # ---- snap to 5-min UTC-aligned grid & mean-aggregate ----
  tz_in <- attr(x$Timestamp, "tzone")
  if (is.null(tz_in) || is.na(tz_in)) tz_in <- "UTC"
  
  start <- as.POSIXct(floor(as.numeric(min(x$Timestamp, na.rm=TRUE))/300)*300,
                      origin="1970-01-01", tz=tz_in)
  end   <- as.POSIXct(ceiling(as.numeric(max(x$Timestamp, na.rm=TRUE))/300)*300,
                      origin="1970-01-01", tz=tz_in)
  grid_times <- seq(from=start, to=end, by=300) # 300s = 5 min
  
  # Assign each raw point to its 5-min bin index
  x[, bin := as.integer(floor(as.numeric(Timestamp)/300) -
                          floor(as.numeric(start)/300)) + 1L]
  x <- x[bin >= 1L & bin <= length(grid_times)]
  
  if (nrow(x) == 0) {
    return(data.table::data.table(
      t0 = as.POSIXct(character(), tz = "UTC"),
      t_confirm = as.POSIXct(character(), tz = "UTC"),
      time_to_confirm_min = numeric(),
      t_peak = as.POSIXct(character(), tz = "UTC"),
      peak = numeric(),
      area_2h = numeric()
    ))
  }
  
  agg <- x[, .(mgdl =
                 if (P$bin_agg == "mean") mean(GlucoseValue, na.rm=TRUE)
               else mean(GlucoseValue, na.rm=TRUE)),
           by=.(bin)]
  
  mg <- rep(NA_real_, length(grid_times))
  mg[agg$bin] <- agg$mgdl
  N <- length(mg)
  if (N < 3) {
    return(data.table::data.table(
      t0 = as.POSIXct(character(), tz = "UTC"),
      t_confirm = as.POSIXct(character(), tz = "UTC"),
      time_to_confirm_min = numeric(),
      t_peak = as.POSIXct(character(), tz = "UTC"),
      peak = numeric(),
      area_2h = numeric()
    ))
  }
  
  # ---- per-5min deltas ----
  delta <- c(NA_real_, diff(mg))   # mg/dL per 5 min
  rate_per_min <- delta / 5        # mg/dL per minute (5-min interval)
  
  confirm_bins  <- as.integer(P$confirm_window_min / 5)
  blackout_bins <- as.integer(P$blackout_min / 5)
  
  out <- list()
  i <- 2L
  next_allowed <- 2L   # blackout gate (index of earliest allowed start)
  
  while (i <= N) {
    if (i < next_allowed) { i <- i + 1L; next }
    
    # rate gate requires both mg[i] and mg[i-1] present
    rate_ok <- isTRUE(rate_per_min[i] >= P$trigger_rate_mgdl_per_min)
    stopifnot(!is.na(rate_ok))
    
    # forward streak: next n deltas strictly >0 OR NA
    n <- P$consecutive_increase_n
    streak_ok <- FALSE
    if (rate_ok && (i + n - 1L) <= N) {
      seg <- delta[i:(i + n - 1L)]
      # valid if there are no negative deltas; NA allowed
      streak_ok <- all(is.na(seg) | seg > 0, na.rm = FALSE)
    }
    
    if (rate_ok && streak_ok) {
      # ---- confirm within window ----
      base_ok <- !is.na(mg[i-1])
      j_star <- NA_integer_
      if (base_ok) {
        j_max <- min(N, i + confirm_bins)
        for (j in i:j_max) {
          if (!is.na(mg[j]) && (mg[j] - mg[i-1]) >= P$confirm_rise_mgdl) {
            j_star <- j
            break
          }
        }
      }
      
      if (!is.na(j_star)) {
        t0_idx <- i - 1L

        # Peak search: confirm window + 60 min buffer (12 bins)
        peak_end <- min(N, t0_idx + confirm_bins + 12L)
        seg_vals <- mg[t0_idx:peak_end]
        if (all(is.na(seg_vals))) {
          k_peak <- t0_idx
        } else {
          rel_idx <- which.max(ifelse(is.na(seg_vals), -Inf, seg_vals))
          k_peak <- t0_idx + rel_idx - 1L
        }
        
        # Area over 2h (24 bins) after start, skipping NA segments
        area <- 0
        j2 <- min(N, t0_idx + 24L)
        if (j2 > t0_idx) {
          for (k in (t0_idx+1L):j2) {
            a <- mg[k-1L]; b <- mg[k]
            if (is.na(a) || is.na(b)) next
            area <- area + (a + b) * 0.5 * 5  # mg/dL * minutes
          }
        }
        
        out[[length(out)+1L]] <- list(
          t0 = grid_times[t0_idx],
          t_confirm = grid_times[j_star],
          time_to_confirm_min = as.numeric(difftime(grid_times[j_star], grid_times[t0_idx], units="mins")),
          t_peak = grid_times[k_peak],
          peak = mg[k_peak],
          area_2h = area
        )
        
        # apply blackout
        next_allowed <- t0_idx + blackout_bins
        i <- next_allowed
        next
      }
    }
    
    i <- i + 1L
  }
  
  if (length(out) == 0L) {
    return(data.table::data.table(
      t0 = as.POSIXct(character(), tz = "UTC"),
      t_confirm = as.POSIXct(character(), tz = "UTC"),
      time_to_confirm_min = numeric(),
      t_peak = as.POSIXct(character(), tz = "UTC"),
      peak = numeric(),
      area_2h = numeric()
    ))
  }
  output = data.table::rbindlist(out)
  # Transitioning to Timestamp as canonical name of meal time columns
  output[, Timestamp := t0]
  return(output)
}

optimize_params_with_asa24 <- function(
    cgm_in,
    asa_meals,
    grid = NULL,
    cutoff_hours = 1,
    parallel = FALSE,
    return_grid = FALSE
) {
  
  # --- Validate / normalize ASA meals ---------------------------------------
  asa_meals <- .as_meal_timestamp(asa_meals)
  
  if (!is.data.frame(asa_meals)) stop("asa_meals must be a data.frame/data.table.")
  if (!"Timestamp" %in% names(asa_meals)) stop("asa_meals must contain Timestamp (POSIXct).")
  if (!"NetCarbs"  %in% names(asa_meals)) stop("asa_meals must contain NetCarbs.")
  
  asa_meals <- data.table::as.data.table(asa_meals)[!is.na(Timestamp)][order(Timestamp)]
  
  # --- Early exit: no gold meals --------------------------------------------
  if (nrow(asa_meals) == 0L) {
    warning("No gold meals provided. Cannot optimize.")
    return(list(
      best_params = NULL,
      best_score  = NA_real_,
      grid_results = if (return_grid) data.table::data.table() else NULL,
      reason      = "no_gold_meals"
    ))
  }
  
  # --- Restrict CGM to reference window (+ padding) -------------------------
  cgm <- subset_cgm_to_reference_window(cgm_in, asa_meals, pad_hours = 6)
  
  if (!nrow(cgm)) {
    warning("No CGM data in the ASA window (+ padding). Cannot optimize.")
    return(list(
      best_params = NULL,
      best_score  = NA_real_,
      grid_results = if (return_grid) data.table::data.table() else NULL,
      reason      = "no_cgm_overlap"
    ))
  }
  
  # --- Default grid ----------------------------------------------------------
  if (is.null(grid)) {
    grid <- default_infi_grid()
  }
  grid <- data.table::as.data.table(grid)
  
  required_grid_cols <- c(
    "trigger_rate_mgdl_per_min",
    "confirm_rise_mgdl",
    "blackout_min",
    "consecutive_increase_n"
  )
  if (!all(required_grid_cols %in% names(grid))) {
    stop("grid must contain columns: ", paste(required_grid_cols, collapse = ", "))
  }
  
  # --- Reference table for scoring ------------------------------------------
  ref <- asa_meals[, .(Timestamp)]
  
  # --- Evaluation function ---------------------------------------------------
  eval_one <- function(i) {
    p <- grid[i]
    
    params <- list(
      trigger_rate_mgdl_per_min = p$trigger_rate_mgdl_per_min,
      confirm_rise_mgdl         = p$confirm_rise_mgdl,
      consecutive_increase_n    = p$consecutive_increase_n,
      blackout_min              = p$blackout_min
    )
    
    det <- detect_meals(cgm, params = params, suppress_warnings = TRUE)
    det <- .as_meal_timestamp(det)   # should yield Timestamp
    
    score_res <- score_meals(
      inferred  = det,
      reference = ref,
      cutoff_hours = cutoff_hours
    )
    
    data.table::data.table(
      trigger_rate_mgdl_per_min = p$trigger_rate_mgdl_per_min,
      confirm_rise_mgdl         = p$confirm_rise_mgdl,
      consecutive_increase_n    = p$consecutive_increase_n,
      blackout_min              = p$blackout_min,
      score          = score_res$score,
      matches        = score_res$matches,
      missedMeals    = score_res$missedMeals,
      falsePositives = score_res$falsePositives
    )
  }
  
  # --- Evaluate grid ---------------------------------------------------------
  if (parallel) {
    grid_list <- future.apply::future_lapply(
      seq_len(nrow(grid)),
      eval_one,
      future.seed = TRUE,
      future.packages = "data.table"
    )
  } else {
    grid_list <- lapply(seq_len(nrow(grid)), eval_one)
  }
  
  grid_results <- data.table::rbindlist(grid_list)
  
  # --- Tie-breaking rules ----------------------------------------------------
  # Priority:
  # 1. higher score
  # 2. more matches (TP)
  # 3. fewer missed meals (FN)
  # 4. fewer false positives (FP)
  # 5. lower consecutive_increase_n
  # 6. lower confirm_rise_mgdl
  # 7. lower trigger_rate_mgdl_per_min
  data.table::setorder(
    grid_results,
    -score,
    -matches,
    missedMeals,
    falsePositives,
    consecutive_increase_n,
    confirm_rise_mgdl,
    trigger_rate_mgdl_per_min
  )
  
  best <- grid_results[1]
  
  best_params <- list(
    trigger_rate_mgdl_per_min = best$trigger_rate_mgdl_per_min,
    confirm_rise_mgdl         = best$confirm_rise_mgdl,
    consecutive_increase_n    = best$consecutive_increase_n,
    blackout_min              = best$blackout_min
  )
  
  if (return_grid) {
    list(
      best_params  = best_params,
      best_score   = best$score,
      grid_results = grid_results
    )
  } else {
    list(
      best_params = best_params,
      best_score  = best$score
    )
  }
}

align_asa24_and_detected_meals <- function(
    asa24_meals,
    detected_meals,
    cutoff_hours = 1
) {
  asa <- .as_meal_timestamp(asa24_meals)
  det <- .as_meal_timestamp(detected_meals)
  
  stopifnot("Timestamp" %in% names(asa))
  stopifnot("Timestamp" %in% names(det))
  
  # Sort and drop NA times
  asa <- asa[!is.na(Timestamp)][order(Timestamp)]
  det <- det[!is.na(Timestamp)][order(Timestamp)]
  
  n_ref <- nrow(asa)
  n_inf <- nrow(det)
  
  # -------------------------------------------------------------------------
  # 1. Run greedy nearest-neighbor matcher (reference → inferred)
  # -------------------------------------------------------------------------
  match_out <- .match_meals_nearest_neighbor(
    ref_times   = asa$Timestamp,
    inf_times   = det$Timestamp,
    cutoff_hours = cutoff_hours
  )
  
  match_ref  <- match_out$match_ref_to_inf   # length n_ref (indices into det or NA)
  time_diff  <- match_out$time_diff_sec      # length n_ref, in seconds
  used_inf   <- match_out$used_inf           # logical length n_inf
  
  # -------------------------------------------------------------------------
  # 2. Build gold_table (ASA24 meals: TP / FN)
  # -------------------------------------------------------------------------
  gold_id    <- seq_len(n_ref)
  gold_match <- !is.na(match_ref)
  
  detected_ts <- rep(as.POSIXct(NA), n_ref)
  detected_ts[gold_match] <- det$Timestamp[match_ref[gold_match]]
  
  gold_table <- data.table::data.table(
    gold_id       = gold_id,
    Timestamp     = asa$Timestamp,
    NetCarbs      = if ("NetCarbs" %in% names(asa)) asa$NetCarbs else NA_real_,
    SFAT          = if ("SFAT" %in% names(asa)) asa$SFAT else NA_real_,
    PFAT          = if ("PFAT" %in% names(asa)) asa$PFAT else NA_real_,
    matched       = gold_match,
    detected_id   = match_ref,
    detected_Timestamp = detected_ts,
    time_diff_sec = time_diff,
    status        = ifelse(gold_match, "TP", "FN")
  )
  
  
  # -------------------------------------------------------------------------
  # 3. Build detected_table (detected meals: TP / FP)
  #    Use match_ref to invert mapping via match()
  # -------------------------------------------------------------------------
  # For each detected j, find which gold_id matched it (if any)
  detected_id_vec <- seq_len(n_inf)
  gold_for_inf    <- match(detected_id_vec, match_ref)  # index i where match_ref[i] == j
  
  det_match <- !is.na(gold_for_inf)
  
  detected_table <- data.table::data.table(
    detected_id   = detected_id_vec,
    Timestamp = det$Timestamp,
    matched       = det_match,
    gold_id       = ifelse(det_match, gold_for_inf, NA_integer_),
    gold_Timestamp     = ifelse(
      det_match,
      asa$Timestamp[gold_for_inf],
      as.POSIXct(NA)
    ),
    time_diff_sec = ifelse(
      det_match,
      time_diff[gold_for_inf],
      NA_real_
    ),
    status        = ifelse(det_match, "TP", "FP")
  )
  
  # -------------------------------------------------------------------------
  # 4. Matched pairs only (TPs)
  # -------------------------------------------------------------------------
  match_pairs <- gold_table[
    matched == TRUE,
    .(gold_id, detected_id, time_diff_sec)
  ]
  
  # -------------------------------------------------------------------------
  # 5. Combined long-format table for plotting
  # -------------------------------------------------------------------------
  combined_gold <- gold_table[
    ,
    .(
      type          = "gold",
      id            = gold_id,
      gold_Timestamp          = Timestamp,
      matched       = matched,
      status        = status,
      time_diff_sec = time_diff_sec
    )
  ]
  
  combined_det <- detected_table[
    ,
    .(
      type          = "detected",
      id            = detected_id,
      detected_Timestamp          = Timestamp,
      matched       = matched,
      status        = status,
      time_diff_sec = time_diff_sec
    )
  ]
  
  combined <- data.table::rbindlist(
    list(combined_gold, combined_det),
    use.names = TRUE,
    fill = TRUE
  )
  
  # -------------------------------------------------------------------------
  # 6. Return everything
  # -------------------------------------------------------------------------
  list(
    gold_table     = gold_table,
    detected_table = detected_table,
    match_pairs    = match_pairs,
    combined       = combined
  )
}
