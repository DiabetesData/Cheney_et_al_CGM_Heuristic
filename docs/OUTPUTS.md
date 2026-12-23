# Output files

See the [quick start](../README.md) for commands, the [input guide](../INPUTS.md)
for file formats and the [methods](METHODS.md) for scoring and feature rules.

`export_results(result, out_dir, pdf = TRUE, png = FALSE)` writes one
`run_participant()` result to a new or empty folder. It refuses a folder that
already contains files, so earlier plots and grids are never overwritten or
mixed with a new run. `run_example.R` and `run_my_data.R` create a new
timestamped folder under `outputs/` for each run, for example
`outputs/example-nutrients-20010101-080000/`. Folder names use local time.
The creation time in `session_info.txt` uses UTC. Git ignores `outputs/`.

| File | Written when | Rows |
|---|---|---|
| `parameters.csv` | Always | One |
| `grid_scores.csv` | Optimized runs only | One per setting (800), in ranked order |
| `meal_assignments.csv` | Always | One per TP, FP and FN |
| `meal_features.csv` | Always | One per matched meal, in match order |
| `reference_meals.csv` | Always | One per meal episode, scored or excluded |
| `cgm_import_report.csv` | Always | One |
| `session_info.txt` | Always | R and package versions, file list |
| `meal_annotations.pdf` | `pdf = TRUE` and ggplot2 installed | One page per match, or one notice page |
| `png/meal-001.png`, … | `png = TRUE` and at least one match | One per match, numbered in match order |

Without ggplot2 the CSV files and `session_info.txt` are still written and the
plots are skipped with a message. `png = TRUE` requires `pdf = TRUE`. Tables
with no rows keep their header. Session information omits input paths, user
names and environment variables. The CSVs and plots can contain the supplied
participant ID and meal times. Keep outputs from your own data private.

## Conventions

- **Times** are wall-clock `YYYY-MM-DD HH:MM:SS` without a timezone, as in the
  input files. Missing times are empty.
- **Missing values** are empty cells. Times-only runs leave nutrient amounts,
  carbohydrate eligibility and the 30–90 g flag empty because they are unknown.
- **Numbers** are written with 15 significant digits, or 17 when needed to
  recover the exact value. Grid settings therefore keep their exact binary
  values, such as `0.60000000000000009`.   Do not round them by hand: rerunning with
  `0.6` instead changes which intervals pass the rate criterion.
- **IDs** are text. Read the files with `colClasses = "character"` to keep
  leading zeros. `read.csv(path, colClasses = "character", na.strings = "")`
  reads every column as character and treats blank cells as missing; convert
  numeric columns separately when needed. Avoid `NA` as a
  participant ID: an unquoted `NA` can be interpreted as missing by the input
  reader, while a quoted `"NA"` can be retained as text. Default base R
  `read.csv()` can interpret that exported literal `NA` as missing again;
  `na.strings = ""` preserves it while retaining the blank-cell convention.
- **`meal_id`** is the meal episode number from the prepared meal file and can
  have gaps after exclusions. **`reference_id`** numbers the scored references
  in time order, and **`detection_id`** numbers the detected onsets in time
  order. In memory these are the assignment IDs `gold_id` and `detected_id`.
- **`match_offset_min`** is detected minus reported time, in minutes. Positive
  values mean the detected onset is later than the reported meal time. Matches
  require an absolute offset of at most 60 minutes.

## parameters.csv

| Column | Meaning | In memory |
|---|---|---|
| `participant_id` | Participant ID from the files, or `participant` | `participant_id` |
| `meal_mode` | `nutrients` or `times_only` | `meal_mode` |
| `run_type` | `optimized`, `fixed`, or `not_run` when no settings were selected | — |
| `trigger_rate_mgdl_per_min` | Initial-rate threshold for the first five-minute interval (mg/dL/min) | `params$trigger_rate_mgdl_per_min` |
| `minimum_rise_mgdl` | Minimum rise from onset glucose within the must-rise window (mg/dL) | `params$confirm_rise_mgdl` |
| `consecutive_increases_n` | Sequence length in five-minute intervals, including the first (1–8) | `params$consecutive_increase_n` |
| `blackout_min` | Testing resumes with the interval ending 120 min after onset | `params$blackout_min` |
| `must_rise_window_min` | 60 min from the end of the first interval (+5 through +65 min from onset) | `params$confirm_window_min` |
| `true_positives`, `false_positives`, `false_negatives` | TP, FP and FN counts | `counts$tp`, `counts$fp`, `counts$fn` |
| `score` | Optimization score; empty when there are no scored references | `counts$score` |
| `n_reference_meals` | Scored reference meals | `counts$n_ref` |
| `n_excluded_episodes` | Episodes excluded before scoring | rows of `excluded_references` |
| `n_settings_evaluated` | Grid settings searched; empty for fixed runs | rows of `grid_scores` |
| `reason` | Why no settings or score are available, for example `no_eligible_reference_meals` | `reason` |
| `notice` | Times-only notice that the reference definition differs from the manuscript | `notice` |

The four detection criteria are the initial rate, consecutive increases,
minimum rise and blackout. The first change must be observed, positive and
meet the rate threshold. Later missing changes are allowed in the sequence.
Every observed change in the sequence must be positive.

To run the bundled example again with its saved settings, without a new
search, run this code from the repository root in a fresh R session. Only the
first line searches the 800 settings.

```r
source("run_example.R")
params <- read_parameters_csv(file.path(exported$out_dir, "parameters.csv"))
fixed <- run_participant("data/example/synthetic_cgm.csv", meal_files[[meal_mode]],
                         meal_mode, params = params)
fixed$counts
```

## grid_scores.csv

One row per setting in the order used to select the best setting: higher
score, then more matches, fewer missed meals, fewer false positives, shorter
sequence, smaller minimum rise and lower rate. Row 1 is the selected setting.
Columns are `rank`, the five detector settings named as in `parameters.csv`,
`score`, `true_positives`, `false_positives` and `false_negatives` (in memory
`matches`, `falsePositives` and `missedMeals`).

## meal_assignments.csv

Each TP appears once, as do each FP and FN. Rows are ordered by reported time,
or detected time for FPs.

| Column | Meaning |
|---|---|
| `status` | `TP`, `FP` or `FN` |
| `meal_id`, `reference_id`, `detection_id` | IDs described above; empty when not applicable |
| `reported_time`, `detected_time` | Reported meal time and detected onset |
| `match_offset_min` | Detected minus reported time (TP only) |
| `net_carbohydrate_g` | Net carbohydrate of the reference meal (g) |
| `in_30_90_g_subset` | Net carbohydrate from 30 through 90 g; does not filter scoring |

## meal_features.csv

One row per matched meal in match order, including matches outside 30–90 g.
The first columns are `participant_id`, `meal_id`, `reference_id`,
`detection_id`, `reported_time`, `detected_time`, `match_offset_min`,
`net_carbohydrate_g` and `in_30_90_g_subset`, as above. The eleven features
use the names of `published_outcomes()` and are calculated from the detected
onset on the full snapped CGM.

| Column | Unit | Meaning |
|---|---|---|
| `g_baseline` | mg/dL | Mean of observed readings from −30 through 0 min |
| `slope_up_mgdl_per_min` | mg/dL/min | Least-squares slope from onset through the first peak |
| `t_to_peak_min` | min | Time from onset to the earliest maximum within 0–120 min |
| `g_peak` | mg/dL | Peak glucose |
| `delta_peak` | mg/dL | Peak minus baseline |
| `delta_2h` | mg/dL | Nearest observed reading to +120 min minus baseline |
| `slope_down_mgdl_per_min` | mg/dL/min | Least-squares slope from peak through half-recovery |
| `peak_to_half_min` | min | Time from the peak to the first observed reading strictly after it and at or below `half_recovery_threshold_mgdl` |
| `t_back_to_baseline_min` | min | Time from onset to the first observed reading strictly after the peak and at or below baseline |
| `auc_pos_2h`, `auc_pos_4h` | mg/dL·min | Positive area above baseline over adjacent observed pairs, 0–120 and 0–240 min |

These are threshold landmarks. With a zero or negative peak excursion, a
reading equal to the peak may meet a recovery threshold without a decline;
the reported time does not demonstrate physiological recovery from a
positive excursion. `peak_to_half_min` is measured from the peak, while
`t_back_to_baseline_min` is measured from onset.

Diagnostics follow the features.

| Column | Meaning | In memory |
|---|---|---|
| `half_recovery_threshold_mgdl` | Baseline plus half the peak excursion (mg/dL) | `g_half` |
| `half_recovery_time` | Time of the observed half-recovery reading | `half_recovery_Timestamp` |
| `nearest_2h_reading_time` | Observed reading used for `delta_2h` (0–240 min, earlier wins ties) | `delta_2h_reading_Timestamp` |
| `delta_2h_reading_offset_min` | That reading's time minus +120 min | same |
| `cgm_expected_*_n`, `cgm_observed_*_n` | Expected and observed five-minute bins | same |
| `cgm_coverage_*_pct`, `cgm_complete_*` | Observed percentage and complete-window flag | same |
| `cgm_expected_*_pairs_n`, `cgm_observed_*_pairs_n` | Adjacent observed pairs for the 2-h and 4-h areas (24 and 48 expected) | same |
| `<feature>_available` | The feature has a finite value | same |

Coverage windows are `baseline` (−30 to 0 min, 7 bins), `post_2h` (0 to
120 min, 25 bins), `post_4h` (0 to 240 min, 49 bins) and `full` (−30 to
240 min, 55 bins). Denominators stay fixed at record edges. Unavailable
features are empty, never zero, and gaps are not interpolated. In memory, the
absolute offset `time_diff_sec` equals `abs(match_offset_min) * 60`.

## reference_meals.csv

One row per meal episode after clustering, scored or excluded, in time order.

| Column | Meaning | In memory |
|---|---|---|
| `participant_id`, `meal_id`, `reported_time` | Episode ID and earliest reported time | `GlucoseID`, `meal_id`, `Timestamp` |
| `reference_id` | Assignment ID for scored episodes; empty if excluded | `gold_id` |
| `input_rows` | One-based data rows of the meal CSV in this episode, separated by `;` | `input_rows` |
| `carbohydrate_g`, `fiber_g`, `net_carbohydrate_g` | Episode totals (g); empty for times-only | `CARB`, `FIBE`, `NetCarbs` |
| `carbohydrate_eligible` | Net carbohydrate of at least 15 g; empty for times-only | `carbohydrate_eligible` |
| `in_30_90_g_subset` | Net carbohydrate from 30 through 90 g; empty for times-only | `in_30_90_subset` |
| `within_cgm_grid` | Episode start within the snapped CGM record | `within_cgm` |
| `scored` | Used as a reference meal for detection and matching | `reference_eligible` |
| `eligibility_reason` | `included`, `below_15_g_net_carbohydrate` or `outside_cgm_grid` | same |
| `status` | `TP` or `FN` for scored episodes; empty if excluded | assignment status |

Both carbohydrate flags use the stored episode value without rounding:
reference eligibility is inclusive at 15 g, and the analysis subset is
inclusive from 30 through 90 g. Times-only nutrient amounts and flags remain
empty because they are unknown.

In times-only mode every episode within the record is scored, so the reference
set differs from the manuscript's definition.

## cgm_import_report.csv

The `participant_id` identifies the record. `raw_rows`, `duplicate_rows_collapsed`, `invalid_or_missing_readings`,
`output_bins` and `missing_bins` come from `read_cgm_csv()` (see
[INPUTS.md](../INPUTS.md)). `first_bin_time` and `last_bin_time` bound the
snapped record. `detection_window_start` and `detection_window_end` bound the
CGM searched for onsets: six hours before the first and after the last scored
reference, within the record. They are empty when no references were scored.
