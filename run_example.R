# Run the bundled synthetic example from this folder:
#   source('run_example.R')                         in RStudio
#   Rscript --vanilla run_example.R                 nutrients meal file
#   Rscript --vanilla run_example.R times_only      times-only meal file
# Each run writes a new timestamped folder under outputs/.

meal_mode <- 'nutrients'   # 'nutrients': meals with >= 15 g net carbs (manuscript)
                           # 'times_only': every reported meal or snack
make_pdf <- TRUE           # needs ggplot2; CSV files are written either way
make_png <- FALSE

args <- commandArgs(trailingOnly = TRUE)
if (length(args)) meal_mode <- args[[1L]]

source('setup.R')
meal_files <- c(nutrients = 'data/example/synthetic_meals_nutrients.csv',
  times_only = 'data/example/synthetic_meals_times_only.csv')
if (!meal_mode %in% names(meal_files)) {
  stop("meal_mode must be 'nutrients' or 'times_only'.", call. = FALSE)
}

message('Searching 800 detector settings; this can take a minute.')
result <- run_participant('data/example/synthetic_cgm.csv', meal_files[[meal_mode]], meal_mode)
exported <- export_results(result, new_output_dir(paste0('example-', meal_mode)),
  pdf = make_pdf, png = make_png)
print_run_summary(result, exported)
