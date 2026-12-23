# Analyse one participant's CGM and meal files. Edit the settings below, then
# run from this folder with source('run_my_data.R') or
# Rscript --vanilla run_my_data.R. See INPUTS.md for the file formats.

cgm_path <- 'inputs/cgm.csv'       # columns: timestamp, glucose_mgdl
meals_path <- 'inputs/meals.csv'   # columns: timestamp, plus carbohydrate_g and fiber_g for nutrients
meal_mode <- 'nutrients'           # 'nutrients': meals with >= 15 g net carbs (manuscript)
                                   # 'times_only': every reported meal or snack
output_root <- 'outputs'           # each run writes a new timestamped folder here
parameters_path <- NULL            # NULL searches 800 settings; or an earlier parameters.csv to reuse its settings
make_pdf <- TRUE                   # needs ggplot2; CSV files are written either way
make_png <- FALSE

source('setup.R')
for (path in c(cgm_path, meals_path, parameters_path)) {
  if (!file.exists(path)) stop('File not found: ', path, call. = FALSE)
}
params <- if (is.null(parameters_path)) NULL else read_parameters_csv(parameters_path)
if (is.null(params)) message('Searching 800 detector settings; this can take a minute.')
result <- run_participant(cgm_path, meals_path, meal_mode, params = params)
exported <- export_results(result, new_output_dir(paste0('my-data-', meal_mode), output_root),
  pdf = make_pdf, png = make_png)
print_run_summary(result, exported)
