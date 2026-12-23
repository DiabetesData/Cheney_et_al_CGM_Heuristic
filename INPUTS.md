# Analysis inputs

No study records are distributed. The tests generate artificial tables and
temporary CSVs. See the [quick start](README.md) for the invented example,
the [methods](docs/METHODS.md) for the detector rules and the
[output dictionary](docs/OUTPUTS.md) for exported fields.
Use `data.table::as.data.table()` for input tables.

For the prepared-table driver, see the [manuscript statistics data
dictionary](analysis/DATA_DICTIONARY.md). The driver derives reference-day
counts from explicit prepared reference meals and requires separate
sensitivity inputs. The columns below also describe the lower-level
calculation helpers.

## Participant table

One row per participant with a unique text `GlucoseID`. Required columns are
`Diab_status` (0 = normoglycemia, 1 = prediabetes), `n_gold_meals`, `age4`, `sex`,
and `smoking` (0/1). Supply `BMI4` for the BMI comparison. Supply numeric
`PMM_GLUC` (2-hour post-MMTT glucose) and `GLUCOSE` (fasting glucose at that visit)
for the MMTT analysis; missing measurements remain missing.

For detector comparisons and common parameter settings, also supply
`best_score`, `trigger_rate_mgdl_per_min`, `confirm_rise_mgdl`,
`consecutive_increase_n`, `blackout_min`, `tp`, `fp`, `fn`, and `n_asa24_days`.
The day denominator is the number of prepared reference-meal dates for that
participant. Demographic summary columns are selected explicitly by the caller.

## Matched-meal table

One row per current TP meal with `GlucoseID`, `NetCarbs`, and all eleven columns
returned by `published_outcomes()`. `peak_to_half_min` is a positive interval
from the peak; it is missing when the recovery point is unobserved. The
post-peak slope uses the same recovery point. Inputs must reflect current
matching and the approved analytic cohort.

Primary and sensitivity models select meals with inclusive 30–90 g net
carbohydrate. Each detector/grid contributes its own matched-meal table.
For fixed-setting models, restrict the participant table to the cleaned primary
eligible participants used to calculate the fixed means. Those means are
participant weighted; the consecutive-increase mean is rounded for detection.

## Feature calculation and detection

`meal_response(cgm, detected_time)` accepts the full participant CGM table with
`Timestamp` as UTC POSIXct and numeric `GlucoseValue` in mg/dL. Pass the matched
detected onset as `detected_time`. CGM preprocessing uses the 5-minute clock grid,
mean aggregation of duplicate bins, and no interpolation.

`prepare_asa24_meals()` accepts cleaned dietary item records in the study format:
`GlucoseID`, `datetime`, nutrients, and meal descriptors. Refer to the short
function definitions for the selected column names. Net carbohydrate is
carbohydrate minus fiber. Reference meals are restricted to the observed CGM
window before detection/optimization.

`optimize_params_with_asa24()` defaults to serial evaluation. Detection and
optimization use the reference window with six hours of padding. Use
`align_asa24_and_detected_meals()` for one-to-one TP/FP/FN assignments, then
calculate response features for TP detected onsets using the full CGM record.
All supplied fixed settings must use `confirm_window_min = 60`.

Clinical classification, institutional import/linkage, and recruitment accounting
precede these analysis tables and remain the responsibility of the data holder.

## Public CSV readers

Source `setup.R` and use `read_cgm_csv(path)` for a one-participant CGM file.
The default columns are `timestamp` and `glucose_mgdl`; use `time_col`,
`glucose_col`, and `time_format` for different mapped names or explicit
wall-clock formats. Use `read_meals_csv(path, mode = "nutrients")` for item
rows containing `timestamp`, `carbohydrate_g`, and `fiber_g`, or
`read_meals_csv(path, mode = "times_only")` when nutrient amounts are not
reported.

Each file describes one participant. The optional `participant_id` header is
case-insensitive. If present, every row must carry the same nonempty ID.
IDs are read as text to preserve leading zeros.
For portability, use short, pseudonymous IDs made of ordinary ASCII letters
and digits, underscores, and internal hyphens. Avoid names or other direct
identifiers, leading or trailing spaces, embedded quotation marks, extremely
long IDs, non-ASCII characters that a plotting device may not support, and
spreadsheet formula prefixes. Avoid the literal `NA` as an ID; see the
[output conventions](docs/OUTPUTS.md#conventions) for its CSV reimport behavior.
These are recommendations, not additional validation rules. Import IDs as
text in spreadsheet software to preserve leading zeros.

Use the same wall clock in both files. The normal two-file workflow uses the
documented date-first ISO format, with a space or `T` before the time and
optional seconds. The reader stores clock values as UTC POSIXct without
converting them. Omit timezone labels and offsets. For custom numeric formats,
call an individual CSV reader with `time_format`, for example
`"%m/%d/%Y %H:%M"`. Include `%Y`, `%m`, `%d`, `%H` and `%M`, with optional
`%S`. Allowed separators are spaces, `T`, `-`, `.`, `/`, `:` and `_`.
A custom clock-first date ending in a hyphen and four-digit year may be
mistaken for a timezone offset: `"08:00 29-02-2000"` with
`"%H:%M %d-%m-%Y"` is rejected by the current reader. Use date-first ISO or a
suitable alternative such as `"02/29/2000 08:00"` with
`"%m/%d/%Y %H:%M"` instead. Actual timezone suffixes and offsets are not
supported.

CGM readings are snapped to a complete five-minute grid. Duplicate readings in
the same bin are averaged; all-missing and empty bins remain `NA` and are never
interpolated. Each reading goes into the bin starting at or immediately before
its time. The grid extends to the first grid time at or after the last reading.
For example, a final reading at 08:17 goes into 08:15 and leaves 08:20 empty.
Text readings such as `LOW`, `HIGH`, blanks, and
other nonnumeric values count as missing. Infinite values and numeric overflow
are rejected with the input row number. The reader attaches an `import_report` attribute with raw rows,
collapsed duplicate rows, invalid/missing readings, output bins, and missing bins.

Malformed CSVs, parser footers or blank-line partial imports are rejected
before data are returned. Header names must be unambiguous, including mapped
names. One-column times-only meal files are valid; each timestamp row is
preserved.

Meal nutrient amounts must be finite, nonnegative, paired carbohydrate/fiber
values in grams; fiber cannot exceed carbohydrate. Times-only meals keep
`CARB`, `FIBE`, and `NetCarbs` as `NA`. Supplied nutrient columns are retained
as raw text in `supplied_carbohydrate_g` and `supplied_fiber_g` rather than
treated as validated values.

## Two-file participant workflow

`run_participant(cgm_path, meals_path, meal_mode, params = NULL)` uses the
default CSV columns and timestamp format and always snaps the CGM. It rejects
conflicting IDs (for example, `001` versus `1`), uses the available ID if only
one file supplies it, and uses `participant` if neither does. Set `meal_mode`
explicitly to `nutrients` or `times_only`.

Both modes cluster simultaneous and nearby rows at the earliest reported
timestamp. An episode splits only when the gap exceeds 60 minutes or its span
exceeds 120 minutes. An episode start must be inside the full snapped grid,
including both endpoints even if a bin is missing. In nutrients mode,
carbohydrate minus fiber is calculated per item and carried through the
existing aggregation. The inclusive 15 g eligibility cutoff and inclusive
30–90 g analysis subset use the resulting stored floating-point value
directly, without rounding; the subset does not restrict scoring. Times-only
mode uses all overlapping episodes and leaves nutrients, carbohydrate
eligibility and the 30–90 g flag unknown.

Omit `params` to optimize on the 800-setting grid. The low-level
`optimize_params_with_asa24()` function defaults to serial evaluation; its
optional `parallel = TRUE` branch requires `future.apply`. The public workflow
uses serial optimization. For a fixed run, pass a
named list (for example, one returned by `fixed_parameters()`) with finite
numeric `trigger_rate_mgdl_per_min` (nonnegative), `confirm_rise_mgdl` (positive),
`consecutive_increase_n` (whole number 1–8), and `blackout_min` (120).
`confirm_rise_mgdl` is the minimum rise. The must-rise window is always
60 minutes. If supplied, `confirm_window_min` must be 60.
Both paths use the same six-hour padding around the reference range
and greedy one-to-one matching within an inclusive 60 minutes.
The snapped detection window must contain at least three grid rows before
detection runs; those rows need not all have observed glucose.

The result includes:

- `cgm`, `cgm_window`, and `import_reports`: the full snapped grid, the
  grid used for detection, and the two reader reports.
- `meal_items`, `references`, and `excluded_references`: imported rows,
  scored episodes, and excluded episodes with reasons. Each episode's
  `input_rows` lists its original one-based CSV data-row numbers.
- `params` and `grid_scores`: the settings and ranked grid results (no grid
  for a fixed run).
- `detections`, `assignments`, `matches`, and `counts`: detected onsets,
  reference/detection TP/FP/FN tables, paired timestamps, and one row with
  `tp`, `fp`, `fn`, `score`, and `n_ref`. Timestamp columns use UTC POSIXct.
- `meal_features`: one row per match, in match order, or an empty table with
  the same columns. It adds `GlucoseID`, `NetCarbs`, and `in_30_90_subset` to
  the match fields. `meal_id` identifies the prepared episode and can have
  gaps; `gold_id` and `detected_id` are the assignment IDs. `time_diff_sec`
  is the absolute match offset. Matches outside 30–90 g remain in the table.

For both optimized and fixed runs, the eleven `published_outcomes()` are
calculated from the detected onset on the full snapped CGM, not the reference
timestamp or the detection window. Each `<feature>_available` flag indicates
a finite result, not a complete window. The nearest observed reading to +120
minutes is selected from 0–240 minutes inclusive, with no distance cutoff and
earlier readings winning ties. Its time is `delta_2h_reading_Timestamp`, and
`delta_2h_reading_offset_min` is its signed distance from +120 minutes. The
half-recovery threshold (`g_half`, mg/dL) and `half_recovery_Timestamp` are
separate from `peak_to_half_min`, which is measured from the peak.

Coverage columns report expected and observed counts (`cgm_expected_*_n`,
`cgm_observed_*_n`), percentages (`cgm_coverage_*_pct`), and completeness
(`cgm_complete_*`) for `baseline`, `post_2h`, `post_4h`, and `full`. The
denominators are 7, 25, 49, and 55 bins, even at record edges. The 2- and
4-hour area windows also report expected and observed adjacent pairs
(`cgm_expected_*_pairs_n`, `cgm_observed_*_pairs_n`), out of 24 and 48.
Coverage does not filter matches or change feature values; positive areas
skip pairs with a missing endpoint.

With no eligible references, `reason` is `no_eligible_reference_meals`, the
score is `NA`, and there is no grid search or detection window. When eligible
references exist but no matches are found, every reference is an FN.
