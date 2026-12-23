group_diet_data <- function(diet_data) {
  if (!"PFAT" %in% names(diet_data)) {
    diet_data <- data.table::copy(diet_data)
    diet_data[, PFAT := NA_real_]
  }
  diet_data[, .(
    Occ_No        = Occ_No[1],
    Occ_Name      = Occ_Name[1],
    Occ_Name_text = Occ_Name_text[1],
    Occ_Time      = Occ_Time[1],
    KCAL          = sum(KCAL,  na.rm = TRUE),
    PROT          = sum(PROT,  na.rm = TRUE),
    TFAT          = sum(TFAT,  na.rm = TRUE),
    SFAT          = sum(SFAT,  na.rm = TRUE),
    PFAT          = if (all(is.na(PFAT))) NA_real_ else sum(PFAT, na.rm = TRUE),
    CARB          = sum(CARB,  na.rm = TRUE),
    FIBE          = sum(FIBE,  na.rm = TRUE),
    # NetCarbs: compute from CARB and FIBE so it works whether or not
    # the input already had a NetCarbs column
    NetCarbs      = sum(CARB - FIBE, na.rm = TRUE),
    SUGR          = sum(SUGR,  na.rm = TRUE),
    Food_Description = paste(Food_Description, collapse = ";")
  ), by = .(GlucoseID, datetime)]
}

combine_meals <- function(
    diet_data_oneID,
    min_carbs = 15,
    gap_threshold_minutes = 60,
    max_meal_minutes = 120
) {
  dt <- data.table::copy(diet_data_oneID)
  if (!"PFAT" %in% names(dt)) {
    dt[, PFAT := NA_real_]
  }
  data.table::setorder(dt, datetime)

  # If no rows remain, return an empty data.table with the expected columns
  if (nrow(dt) == 0L) {
    return(data.table::data.table(
      meal_id = integer(),
      Occ_No = character(),
      Occ_Name = character(),
      Occ_Name_text = character(),
      Occ_Time = character(),
      datetime = as.POSIXct(character(), tz = "UTC"),
      KCAL = numeric(),
      PROT = numeric(),
      TFAT = numeric(),
      SFAT = numeric(),
      PFAT = numeric(),
      CARB = numeric(),
      FIBE = numeric(),
      NetCarbs = numeric(),
      SUGR = numeric(),
      Food_Description = character()
    ))
  }

  # If only one row remains, aggregate directly
  if (nrow(dt) < 2L) {
    dt[, meal_id := 1L]
    dt[, meal_start_time := datetime[1]]
    dt <- dt[, .(
      Occ_No = Occ_No[1],
      Occ_Name = Occ_Name[1],
      Occ_Name_text = Occ_Name_text[1],
      Occ_Time = Occ_Time[1],
      datetime = meal_start_time[1],
      KCAL = sum(KCAL, na.rm = TRUE),
      PROT = sum(PROT, na.rm = TRUE),
      TFAT = sum(TFAT, na.rm = TRUE),
      SFAT = sum(SFAT, na.rm = TRUE),
      PFAT = if (all(is.na(PFAT))) NA_real_ else sum(PFAT, na.rm = TRUE),
      CARB = sum(CARB, na.rm = TRUE),
      FIBE = sum(FIBE, na.rm = TRUE),
      NetCarbs = sum(NetCarbs, na.rm = TRUE),
      SUGR = sum(SUGR, na.rm = TRUE),
      Food_Description = paste(Food_Description, collapse = ";")
    ), by = .(meal_id)]
    if (!is.null(min_carbs) && !is.na(min_carbs) && min_carbs > 0) {
      dt <- dt[NetCarbs >= min_carbs]
    }
    return(dt[])
  }

  # Minutes since previous entry
  dt[, time_since_prev := as.numeric(difftime(datetime, data.table::shift(datetime), units = "mins"))]

  # Init meal_id and start time
  dt[, meal_id := 1L]
  dt[, meal_start_time := datetime[1]]

  for (i in 2:nrow(dt)) {
    gap <- dt$time_since_prev[i]
    meal_duration <- as.numeric(difftime(dt$datetime[i], dt$meal_start_time[i - 1], units = "mins"))

    if ((ifelse(is.na(gap), 0, gap) > gap_threshold_minutes) ||
        (ifelse(is.na(meal_duration), 0, meal_duration) > max_meal_minutes)) {
      data.table::set(dt, i, "meal_id", dt$meal_id[i - 1] + 1L)
      data.table::set(dt, i, "meal_start_time", dt$datetime[i])
    } else {
      data.table::set(dt, i, "meal_id", dt$meal_id[i - 1])
      data.table::set(dt, i, "meal_start_time", dt$meal_start_time[i - 1])
    }
  }

  dt <- dt[, .(
    Occ_No = Occ_No[1],
    Occ_Name = Occ_Name[1],
    Occ_Name_text = Occ_Name_text[1],
    Occ_Time = Occ_Time[1],
    datetime = meal_start_time[1],
    KCAL = sum(KCAL, na.rm = TRUE),
    PROT = sum(PROT, na.rm = TRUE),
    TFAT = sum(TFAT, na.rm = TRUE),
    SFAT = sum(SFAT, na.rm = TRUE),
    PFAT = if (all(is.na(PFAT))) NA_real_ else sum(PFAT, na.rm = TRUE),
    CARB = sum(CARB, na.rm = TRUE),
    FIBE = sum(FIBE, na.rm = TRUE),
    NetCarbs = sum(NetCarbs, na.rm = TRUE),
    SUGR = sum(SUGR, na.rm = TRUE),
    Food_Description = paste(Food_Description, collapse = ";")
  ), by = .(meal_id)]

  if (!is.null(min_carbs) && !is.na(min_carbs) && min_carbs > 0) {
    dt <- dt[NetCarbs >= min_carbs]
    if (nrow(dt) > 0L) {
      dt[, meal_id := seq_len(.N)]
    }
  }

  dt[]
}

combine_meals_by_id <- function(
    diet_data,
    min_carbs = 15,
    gap_threshold_minutes = 60,
    max_meal_minutes = 120
) {
  diet_data[, combine_meals(
    .SD,
    min_carbs = min_carbs,
    gap_threshold_minutes = gap_threshold_minutes,
    max_meal_minutes = max_meal_minutes
  ), by = GlucoseID]
}

prepare_asa24_meals <- function(
    diet_raw,
    min_carbs = 15,
    gap_threshold_minutes = 60,
    max_meal_minutes = 120
) {
  # 1. Group simultaneous entries
  diet_grouped <- group_diet_data(diet_raw)
  
  # 2. Combine into per-ID meal episodes
  meals <- combine_meals_by_id(
    diet_grouped,
    min_carbs = min_carbs,
    gap_threshold_minutes = gap_threshold_minutes,
    max_meal_minutes = max_meal_minutes
  )
  
  # 3. Rename to the canonical “meal_time” used by CGM alignment
  meals[, meal_time := datetime]
  
  # 4. Return standardized fields for downstream CGM analysis
  meals[, .(
    GlucoseID,
    meal_id,
    meal_time,
    NetCarbs,
    CARB,
    FIBE,
    PROT,
    TFAT,
    SFAT,
    PFAT,
    KCAL,
    Occ_Name,
    Occ_Name_text,
    Food_Description
  )]
  
}
