# Source from the candidate root in RStudio or a plain R session.
local({
  files <- c(file.path('R', c('io.R', 'meal_preparation.R', 'meal_detection.R', 'meal_response.R',
    'pipeline.R', 'synthetic.R', 'meal_trace.R', 'meal_plots.R', 'export.R')),
    file.path('analysis', c('mmtt_model.R', 'statistics.R')))
  missing <- files[!file.exists(files)]
  if (length(missing)) {
    stop('Run setup.R from the repository root. Missing: ', paste(missing, collapse = ', '),
      call. = FALSE)
  }
  if (getRversion() < '4.4.0') stop('R 4.4.0 or later is required.', call. = FALSE)
  if (!requireNamespace('data.table', quietly = TRUE)) {
    stop("Install data.table before sourcing setup.R: install.packages('data.table')",
      call. = FALSE)
  }
  library(data.table)
  for (file in files) source(file, local = parent.env(environment()))
})
