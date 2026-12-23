# CGM Heuristic for Meal Detection and Response Analysis

These R scripts find likely meals in one person's continuous glucose
monitoring (CGM) record and describe the glucose response to each one. The
person's own reported meals are used to tune the detector. A separate set of
scripts runs selected manuscript statistics on prepared study tables.

Much of the core code comes directly from the R scripts developed for the
article. We adapted the workflow so you can use your own CSV files and run
the scripts directly from this folder without installing the project as an
R package. All bundled examples use invented data. No study data are included.

## How the meal workflow works

You supply two CSV files for one person: CGM readings and reported meals.

1. **Prepare reference meals.** Meal rows reported close together are
   combined into one eating occasion. These reported occasions are the
   reference meals that the detector should find.
2. **Detect meals from glucose.** The detector looks for a qualifying glucose
   rise using four settings: the initial rate of rise, the number of
   consecutive increases, the minimum rise within a 60-minute window and the
   blackout period before another meal can be detected. The blackout is fixed
   at 120 minutes. See the [methods](docs/METHODS.md) for the exact rules.
3. **Compare detections with reported meals.** A detected meal that starts
   within 60 minutes of a reference meal can be matched to it. Each run counts
   matched meals, missed reference meals and detections without a reported
   meal.
4. **Describe matched meals.** For each match, the scripts calculate the
   glucose-response features used in the manuscript.

Detector settings can be chosen in two ways:

- **Optimized run (default):** try 800 combinations of settings and keep the
  one that best agrees with the person's reference meals. All 800 results are
  saved in ranked order.
- **Run with saved settings:** reuse the settings from an earlier run's
  `parameters.csv` and skip the search. Detection, matching and feature
  calculation still run. Use this to repeat an earlier result or apply chosen
  settings again.

## Choose a meal mode

Set `meal_mode` to match the information in your meal file.

| `meal_mode` | Meal file contains | Reference meals used | Use when |
|---|---|---|---|
| `nutrients` | Meal time, carbohydrate and fiber in grams | Eating occasions with at least 15 g net carbohydrate | You have amounts and want the manuscript definition |
| `times_only` | Meal time only | Every reported eating occasion | Carbohydrate amounts are not available |

Net carbohydrate is carbohydrate minus fiber, added across all rows in one
eating occasion. In both modes, only occasions within the CGM record are used.

**How `times_only` differs from the manuscript.** The manuscript counted an
eating occasion as a reference meal only if it had at least 15 g of net
carbohydrate. Smaller snacks and drinks were not counted, so the detector was
not penalized for missing them. A times-only file has no amounts, so this rule
cannot be applied. Every reported occasion counts, including a small snack that
may cause little or no glucose rise. As a result, the selected settings, match
counts and score may differ from a nutrient run for the same person, and they
are not directly comparable with the manuscript results. Carbohydrate amounts,
the 15 g check and the 30–90 g analysis flag are left blank because they are
unknown.

In the bundled example, the times-only log includes one occasion with less
than 15 g net carbohydrate. It therefore has 24 reference meals instead of 23.

## Before you start

Use R 4.4.0 or later (tested with R 4.5.2). Install the packages you need:

```r
install.packages("data.table")           # required
install.packages("ggplot2")              # optional PDF and PNG plots
install.packages(c("lme4", "lmerTest"))  # manuscript statistics and full tests
```

Without `ggplot2`, the meal workflow still writes all CSV files and skips the
plots.

Run every command from the folder containing this README. In RStudio, first
choose **Session > Set Working Directory > Choose Directory** and select this
folder.

## Run the bundled example

The example uses an [invented seven-day CGM record](data/example/) and two
versions of the same meal log: one with carbohydrate and fiber, and one with
times only.

**RStudio:** open [run_example.R](run_example.R). At the top, set
`meal_mode <- 'nutrients'` or `meal_mode <- 'times_only'`, then click
**Source**.

**Terminal:** from this folder, run either command:

```sh
Rscript --vanilla run_example.R              # nutrients mode
Rscript --vanilla run_example.R times_only   # times-only mode
```

The example is an optimized run and may take a minute. It prints the selected
settings and match counts, then writes a new timestamped folder under
`outputs/`. The folder contains:

- the selected settings, all 800 ranked settings and match counts;
- every reference and detected meal, labeled as matched or unmatched;
- response features for each matched meal;
- the reference meals, CGM import checks and R session details;
- with `ggplot2`, a PDF with one annotated plot per matched meal.

To change the plots, edit the top of the script. Set `make_png <- TRUE` to add
one PNG per matched meal. PNGs also require `make_pdf <- TRUE`. Set
`make_pdf <- FALSE` to write CSV files only. See
[output files and columns](docs/OUTPUTS.md).

## Run your own data

1. Prepare one CGM file and one meal file for the same person. Both files must
   use the same local clock time. Write timestamps like `2026-01-15 08:30`,
   without a time zone or UTC offset.
2. Use these column names:
   - CGM: `timestamp` and `glucose_mgdl`;
   - `nutrients` meals: `timestamp`, `carbohydrate_g` and `fiber_g`;
   - `times_only` meals: `timestamp`.
3. Put the files in the `inputs/` folder or another private location. See the
   [input guide](INPUTS.md#public-csv-readers) for accepted formats, missing
   readings and validation errors.
4. At the top of [run_my_data.R](run_my_data.R), set `cgm_path`, `meals_path`
   and `meal_mode`. Leave `parameters_path <- NULL` for an optimized run.
5. Click **Source** in RStudio, or run this from the terminal:

```sh
Rscript --vanilla run_my_data.R
```

Each run writes a new timestamped folder under `outputs/`, or under the folder
named by `output_root`. The scripts never write into a folder that already
contains files.

## Run again with saved settings

To reuse the settings chosen by an earlier run instead of searching again:

1. Find `parameters.csv` in the earlier output folder.
2. In [run_my_data.R](run_my_data.R), set `parameters_path` to that file, for
   example
   `parameters_path <- 'outputs/my-data-nutrients-20260115-083000/parameters.csv'`.
3. Use the same CGM file, meal file and `meal_mode` as the earlier run, then
   source the script.

The meal file is still needed. It defines which reference meals are scored and
limits detection to the period from six hours before the first reference meal
to six hours after the last.

Point to the saved file instead of retyping its values. `parameters.csv` keeps
full numeric precision. For example, a rate shown as `0.6` may be stored as
`0.60000000000000009`; typing `0.6` can change which meals are detected.

## Keep personal data private

Git ignores `inputs/` and `outputs/`, but this does not protect the files.
Output CSV files and plots can contain participant IDs and meal times. Keep
personal inputs, results, edited scripts with personal file paths and console
screenshots private. Use invented data when reporting a problem.

For interactive work, `source("setup.R")` loads the functions without running
an analysis.

## Manuscript statistics

The meal workflow analyzes one person at a time; it is not a cohort analysis.
A separate driver runs Tables 1–3, the pooled Figure 4 coefficients and
Supplementary Tables S1–S5 from prepared study tables. The
[data dictionary](analysis/DATA_DICTIONARY.md) lists the required inputs and
diagnostics.

With `lme4` and `lmerTest` installed, this example uses invented tables and
writes no files:

```r
source("setup.R")
source("analysis/run_manuscript_statistics.R")
source("analysis/synthetic_prepared.R")
prepared <- synthetic_prepared_tables()
results <- do.call(run_manuscript_statistics, prepared)
results$table3$display
results$figure4$coefficients
```

The invented tables illustrate the required input format and use preassigned
detector settings. The data dictionary also describes the
[reclassified detector-parameter comparison](analysis/DATA_DICTIONARY.md#reclassified-detector-parameter-comparison).

## Tests

From this folder, run:

```sh
Rscript --vanilla tests/run_tests.R
```

The full suite needs `data.table`, `lme4` and `lmerTest`. The tested `lmerTest`
version also requires `ggplot2`. The tests use invented data and need no
private files.

See [how the research code was adapted for reuse](PROVENANCE.md) and how
we checked the scripts using synthetic data.

## License and citation

These scripts are licensed under the [MIT license](LICENSE). If you use
them, please cite Michael C. Cheney, *CGM Heuristic for Meal Detection and
Response Analysis*, version 1.0.0. See the [citation metadata](CITATION.cff).
