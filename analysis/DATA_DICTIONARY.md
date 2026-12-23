# Prepared inputs for the manuscript statistics

See the [manuscript statistics example](../README.md#manuscript-statistics)
using invented tables and the [methods](../docs/METHODS.md) for the two-file
workflow that precedes cohort analysis.

Source `setup.R` and `analysis/run_manuscript_statistics.R` from the repository
root. Pass R data frames or data.tables to
`run_manuscript_statistics(subjects, reference_meals, primary_meals, fixed, finer_grids)`.
It returns named results in memory and does not read or write files. This is a
cohort workflow, not an analysis of one two-file export. It does not prepare
dietary records, link clinical data, fit the detector, align meals, or make
figures. Supply inputs outside this repository. See [INPUTS.md](../INPUTS.md)
for the separate participant workflow.

The public prepared example, [synthetic_prepared.R](synthetic_prepared.R),
constructs an invented cohort with dated references, nonoverlapping match
windows, known onset offsets, and unmatched references and detections.
Original settings are drawn directly from the optimizer grid, not estimated.
Matched-meal features are calculated from separate invented five-minute
response windows, including a missing two-hour reading in some windows and
incomplete recovery in others. Counts, score credits, eligibility and
feature relationships can be checked against the construction. Each
sensitivity arm has its own invented matches and response windows. These
windows are separate examples, not a continuous CGM record. The statistical
workflow uses the supplied matches without rerunning the detector or
searching finer grids.

[synthetic_smoke.R](synthetic_smoke.R) is a separate model-only regression
fixture. Its independently invented scores, settings and features preserve
numerical controls and exercise missingness and cleaning deficits. They
are not a consistent set of detector outputs.

## Participant and reference tables

`subjects` has one row per participant. Keep `GlucoseID` as nonblank text,
including leading zeros. The driver joins exactly on this key and never
recovers IDs from numeric values. Extra columns are ignored.

| Column(s) | Prepared values |
| --- | --- |
| `Diab_status` | Original glycemic status: `0` Normal (normoglycemia), `1` Prediabetes, `2` Diabetes (not analyzed); `NA` is also excluded. |
| `n_gold_meals` | Number of prepared in-overlap reference meals; `NA` is allowed only when no reference rows exist. Positive counts define the diet-eligible cohort for the two status groups. |
| `age4`, `sex`, `smoking` | Age in years; `1` male / `2` female; `0` no / `1` yes. These are the required model covariates (missing values are allowed in input). |
| `BMI4`, `HbA1c`, `Ven_glucose`, `ndays` | BMI (kg/m^2), HbA1c (%), venous glucose (mg/dL) and valid CGM wear days. Use `NA` for missing. `Ven_glucose` is the Table 1 measurement, not a substitute for `GLUCOSE`. |
| `Race_Eth_sum` | `1` Hispanic/Latino; `2` non-Hispanic American Indian / Alaska Native / Native Hawaiian / other Pacific Islander; `3` non-Hispanic Asian; `4` non-Hispanic Black; `5` non-Hispanic White or ethnicity unknown; `6` non-Hispanic multiracial; `7` non-Hispanic unknown race. |
| `Fasting` | Fasting at the Table 1 blood draw: `0` no / `1` yes. |
| `PMM_GLUC`, `GLUCOSE` | Two-hour post-MMTT glucose and fasting glucose at the MMTT visit, respectively (mg/dL). Supply the prepared lab join, with missing values as `NA`. |
| `best_score` | Original optimized detector score (unitless). |
| `trigger_rate_mgdl_per_min`, `confirm_rise_mgdl`, `consecutive_increase_n`, `blackout_min` | Original optimized minimum rate (mg/dL/min), minimum rise (mg/dL), consecutive increase count and blackout (min). These are the four peer detection criteria. Supply numeric values, not rounded display values; the legacy `confirm_rise_mgdl` name denotes minimum rise. |
| `tp`, `fp`, `fn` | Original alignment counts: matched detections, unmatched detections and unmatched references. Not counts of cleaned feature rows or 30-90 g meals. Use zero for an observed zero and `NA` if not available. Each known TP or FN count must be at most the prepared reference count, and when both are known their sum must equal it. |

Coded columns accept numeric codes, text codes or their factor equivalents.
All measurements/counts must be numeric, finite or `NA`; provide typed missing
columns (for example `NA_real_` when all ages are missing).

`reference_meals` has one row per prepared reference with a unique
(`GlucoseID`, `reference_id`) pair; `reference_id` is nonblank text. Supply
`meal_date` as an R `Date` on the study wall clock with finite whole-day
storage, and `NetCarbs` (carbohydrate minus fiber, g) at least 15. Fractional
dates are rejected even if they print as whole dates. These must already be
aggregated references inside the CGM overlap, including unmatched meals and
meals outside 30-90 g.
The driver checks the reference counts and derives `n_asa24_meals` and
`n_asa24_days` (distinct reference dates per participant) before model
eligibility is applied. It cannot confirm overlap or meal aggregation
without the original records. Do not provide
CGM wear days, ASA24 item dates, TP dates or days with only 30-90 g meals
as the denominator.

## Matched-meal tables

`primary_meals` is one row per current matched response after known stale or
invalid summaries have been removed. Use a unique (`GlucoseID`, `meal_id`)
pair, both text, within each table. Use IDs from `subjects`. The same local
meal ID may occur under another detector/grid, but the data must come from
that detector/grid's matching and full-CGM summaries. Supply all current
matched rows before the 30-90 g restriction. `NetCarbs` is the matched
reference's net carbohydrate (g); missing amounts are ineligible. Known
amounts must be at least 15 g. Use `NA` rather than zero for an unavailable
feature; other outcomes from that meal can still contribute.

For each scenario, verify one-to-one reference linkage, the correct net
carbohydrate exposure, the corresponding CGM response window, and applicable
cleaning against the source records. Count reconciliation alone cannot
verify these details.

The driver counts all supplied primary rows per exact text ID before cohort,
covariate, carbohydrate or outcome restrictions. More rows than a known `tp`
(including zero) are an error. If `tp` is missing, the row count cannot exceed
the prepared reference count minus known `fn`, or the reference count itself
when `fn` is also missing. The driver neither changes the original counts nor
adds or removes matches.

`table3$match_reconciliation` reports one row per input participant (including
those with no matches or outside the analysis cohort), in subject input order:

| Field | Meaning |
| --- | --- |
| `GlucoseID` | Exact participant ID. |
| `original_tp` | Original alignment TP count, or `NA` if unknown. |
| `n_supplied_primary_rows` | All supplied primary rows before restrictions. |
| `shortfall` | Original TP minus supplied rows, or `NA` if TP is unknown. |
| `status` | `agreement` for equal known counts, `deficit` for fewer rows than known TP, or `unknown` if TP is missing. |

When there is a deficit, the driver retains the supplied meals. Check your
cleaning records to identify which rows were omitted and why. This ledger
is separate from the model eligibility ledger.

| Column(s) | Meaning and units |
| --- | --- |
| `g_baseline`, `g_peak` | Baseline and peak glucose (mg/dL). |
| `delta_peak`, `delta_2h` | Peak excursion and 2-hour change from baseline (mg/dL). |
| `slope_up_mgdl_per_min`, `slope_down_mgdl_per_min` | Fitted onset-to-peak and peak-to-half-recovery slopes (mg/dL/min). |
| `t_to_peak_min`, `t_back_to_baseline_min` | Time from detected onset to peak and back to baseline (min). |
| `peak_to_half_min` | Positive time from the peak to the observed half-recovery (min), not time from onset. Supply this interval directly; the driver does not subtract peak time. |
| `auc_pos_2h`, `auc_pos_4h` | Positive areas above baseline through 2 and 4 hours (mg/dL * min). |

Separate sensitivity inputs are required:

- `fixed`: named list `overall_average` and `normoglycemia_average`. Each
  entry contains its own `meals` table and `counts` table. `counts` holds
  `GlucoseID`, `tp`, `fp`, `fn` for **every** cleaned primary modeled
  participant, including zero-match participants. Its TP count must
  equal the number of matched rows before carbohydrate selection, and TP
  plus FN must equal that participant's original references. Both scenarios
  evaluate the same cleaned primary cohort; only the average used for
  detector settings differs. To prepare settings before matching, use
  `fixed_parameters(analysis_subjects(subjects), primary_meals)` after sourcing
  `setup.R`. It checks primary rows against the available original TP and FN
  counts and `n_gold_meals` within the supplied participant set; rows for
  other IDs and unrelated columns are ignored by this helper. Use the exact
  returned settings.
- `finer_grids`: named list `half` and `quarter`, each a separate matched-meal
  table from reoptimization on its corresponding grid (2,888 or 10,952
  settings). They use the original study's diet-eligible optimization
  cohort, not the already cleaned primary model sample. Supply the intended
  per-grid exclusions during preparation. The 800-setting original arm is
  the cleaned primary fit; the driver neither reuses it for a finer grid nor
  re-optimizes any arm.

Original TP bounds apply only to primary rows, not to independently matched
fixed-setting or finer-grid meals. The driver checks the fixed arms against
their own counts as above. Each finer grid is checked separately: all supplied
rows count before model exclusions, and each participant's count must not
exceed their prepared reference-meal count. The two grids may have different
matches. Prepared summaries cannot establish which detector settings or
matching process produced the supplied rows.

## Results and denominators

| Result | Sample and interpretation |
| --- | --- |
| `table1` | Demographics on the original diet-eligible cohort (continuous mean/SD among observed values; categorical n/percent against full status-group N, excluding missing codes from the numerator). Meal means use cleaned, inclusive 30-90 g matches; each participant contributes once per available metric. Covariate completeness is not required for these meal descriptives. The MMTT row uses participants with baseline feature means and known MMTT glucose, age, sex and smoking; fasting MMTT glucose is not required for this row. |
| `table2` | Original detector optimization and performance. Four Welch comparisons in `parameters` and six in `performance` (TP/FP/FN counts and their per-reference-day rates). Blackout is descriptive only. Contrasts are Prediabetes minus Normal. Rate summaries use participant ratios. Counts can differ by metric. BH uses available p values separately for the parameter and performance families. |
| `table3` | Inclusive 30-90 g cleaned matches from the two groups with complete age, sex and smoking; original status. |
| `figure4` | `participant_features` uses original groups and means across inclusive 30-90 g meals for those with observed MMTT glucose, age, sex and smoking. Each of the ten ordered features uses its own complete cases including fasting MMTT glucose and mean net carbohydrate. Standardize the feature within that pooled sample. `n_excluded` is relative to `participant_features`, not the full cohort. Coefficients are mg/dL per pooled feature SD, with nominal 1.96-SE intervals and one ten-feature BH family. |
| `s1`, `s2` | `s1` reports paired IDs and group counts. Only Normal with observed `PMM_GLUC > 140` changes group. Exactly 140 and missing values retain the original status. `s2` refits the same cleaned meals and covariates with the new status. If nobody changes group, `s2` returns `reason = "no_reclassification"` and empty `raw` and `display` tables without fitting models. |
| `s3` | An entry for each fixed setting with averaging details, detector settings, participant rates, group-level performance and comparison models (see below). |
| `s4` | `original` is `table3`; `half` and `quarter` use their own matched meals, counts, sample ledgers and centers. |
| `s5` | With and without BMI, on identical BMI-complete rows within each outcome. Exclude missing or nonpositive BMI. Use the full primary sample's center, not the BMI-complete sample's center. `bmi_*` are unadjusted BMI coefficient statistics for the BMI-adjusted arm only. |

Constant inputs can leave Welch inference undefined. For example, two
all-zero FP groups can return a descriptive difference of zero with `NaN`
confidence limits, degrees of freedom and nominal p, and missing adjusted p.
If the test errors instead, as it can with constant nonzero data, group
summaries remain but the difference and inference are missing.

In each `s3` entry, `participant_ids` and `n_subjects_for_average` describe
the averaging pool: all cleaned primary modeled participants for the overall
setting, and its Normal subset for the normoglycemia setting. For each of
the four parameters, `parameter_contributors[[parameter]]` gives
`participant_ids` and `n_subjects` for the values actually used. Each
participant contributes one value per available parameter, not one per meal;
missing parameters are omitted separately. An empty pool or a parameter
with no contributors in either pool is an error.

Observed values used for averaging must be finite: rate must be nonnegative,
minimum rise positive, consecutive count a whole number from 1 to 8, and
blackout exactly 120 minutes. Values need not be on the optimizer grid.
`means` are unrounded; `settings` rounds only the consecutive count using
R's `round()`, retains the 120-minute blackout, and sets `confirm_window_min`
to the 60-minute must-rise window.

`evaluation_participant_ids` and `n_subjects_for_evaluation` describe the
separate performance sample, the same cleaned primary cohort for both
settings. `participant_rates` includes zero-match participants and uses their
original prepared reference days; unavailable optimized parameters do not
remove participants from evaluation. Each comparison model uses the
eligible matches produced by that setting.

Mixed-effects outputs include `center_g`, a participant/meal `sample` ledger,
and `raw` and `display` coefficient tables. The center is the meal-weighted
mean before outcome-specific filtering (and before BMI filtering for S5).
Each outcome then uses its finite observations. The meal ledger records
the exclusion reason or eligibility, plus a logical inclusion flag per
outcome. Participants absent from a scenario's input have no matched-row
entries. The driver cannot infer why preprocessing omitted a particular meal.

Use a fresh vanilla R session with standard treatment contrasts for
unordered factors and Normal as the reference group. Nondefault contrasts
such as `contr.sum` can prevent extraction of the named model coefficients.
Fits have a participant random intercept, status, centered carbohydrate,
their interaction, age, sex and smoking (plus BMI in the adjusted S5 fit).
`dx` estimates Prediabetes minus Normal at the center; `netcarbs` is the
Normal slope; `interaction` is the difference in slopes. The raw carbohydrate
terms are per gram. `display` scales only the carbohydrate and interaction
estimates and interval endpoints once, to per 15 g; SEs in both tables remain
in raw units. Confidence intervals are nominal and use coefficient-specific
Satterthwaite t degrees of freedom. Apply BH across the eleven outcomes
separately for each of `dx`, `netcarbs` and `interaction` within each arm.
Check `converged`, `singular`, `optimizer_code`, `convergence_messages` and
`warnings` before interpreting the output. Inadequate samples or unidentified
terms error out; no simpler model silently replaces a requested model.

## Reclassified detector-parameter comparison

After the [README example](../README.md#manuscript-statistics), run this
separate prepared-table comparison for R2 Section 3.5.4. It uses the
original diet-eligible participants before matching or model-covariate
restrictions. Only originally Normal participants with observed
`PMM_GLUC > 140` mg/dL move; exactly 140, missing values and originally
Prediabetes participants retain their group. Unrelated columns do not affect
these comparisons.

```r
eligible_subjects <- analysis_subjects(prepared$subjects)
reclassified <- reclassify_mmtt(eligible_subjects)
reclassified_parameters <- if (reclassified$n_reclassified == 0L) {
  message("Skipping detector-parameter comparison: no participants changed group.")
  NULL
} else {
  welch_comparisons(reclassified$subjects, c("best_score", "trigger_rate_mgdl_per_min",
    "confirm_rise_mgdl", "consecutive_increase_n"))
}
```

Display the comparison when participants changed groups:

```r
if (!is.null(reclassified_parameters)) print(reclassified_parameters)
```

The contrast is Prediabetes minus Normal with Welch confidence intervals
and a separate BH family for the four metrics, using available p values.
Unavailable contrasts retain their descriptive rows. Blackout and the six
performance tests are not included. This example does not reoptimize the
detector or change Table 2 or S1/S2.
