# Two-file workflow methods

These scripts implement the individual's rule-based CGM detector and
calibrate it against that individual's reference meals. See the
[quick start](../README.md), [input formats](../INPUTS.md) and
[output dictionary](OUTPUTS.md). The [prepared-cohort analysis](../analysis/DATA_DICTIONARY.md)
is separate from this workflow.

## CGM grid and reference meals

- Both files use the same wall clock; timezone-free timestamps are stored as
  UTC without conversion. The workflow floors readings into five-minute
  clock bins and averages observed glucose (mg/dL) within each bin. The grid
  extends from the floor of the first time to the ceiling of the last time.
  Empty bins and bins with only missing readings stay missing; there is no
  interpolation. Text readings such as `LOW` and `HIGH` count as missing.
- Meal rows are sorted by time and clustered, including simultaneous rows.
  A new episode starts only when the gap from the previous row exceeds 60
  minutes or the span from the episode start exceeds 120 minutes. The episode
  time is the earliest reported time, and original input row links are kept.
- A reference episode must start inside the snapped grid, endpoints
  included, even if the corresponding CGM readings are missing. In
  `nutrients` mode, net carbohydrate is calculated as carbohydrate minus
  fiber for each item, then carried through the existing grouping and episode
  aggregation. The stored episode value is eligible at 15 g or more,
  inclusive. The separate analysis subset is 30 through 90 g, also inclusive;
  both comparisons use the stored floating-point value directly, without
  rounding. Decimal inputs can therefore fall just outside a nominal
  boundary: 16.4 minus 1.4 is stored as 14.999999999999998 and is below the
  reference threshold; 32.3 minus 2.3 is 29.999999999999996 and is eligible
  as a reference but below the subset; two clustered items can total
  90.000000000000014 and be eligible but above the subset. These are results
  of the existing arithmetic and comparisons, not different thresholds. In
  `times_only` mode, score all overlapping episodes and leave nutrient
  amounts and carbohydrate eligibility unknown. This changes the reference
  definition relative to the manuscript.

- Before applying the four detection criteria, the snapped detection window
  must contain at least three grid rows. This window-size prerequisite does
  not require three observed readings, a third observation after a candidate
  onset, or a change to the required number of consecutive increases.
- Detection, search and runs with saved settings use snapped bins from six hours before
  the first eligible reference to six hours after the last, bounded by the
  available grid. With no eligible references, there is no search or
  detection run and no score.

## Four detection criteria

The assigned onset is the **start** of the first five-minute interval.

1. **Rate-of-rise threshold.** Both readings in the first interval must be
   observed. Glucose must increase, and the increase divided by five minutes
   must meet or exceed the threshold in mg/dL/min.
2. **Required consecutive increases.** Evaluate 1–8 consecutive five-minute
   intervals, including the first. At a setting of 1, the first qualifying increase
   alone satisfies this criterion. All selected intervals must fit in the
   detection grid. Every observed change must be positive. Missing changes
   after the first are allowed but are not evidence of a rise.
3. **Minimum rise threshold.** Find the first observed reading that exceeds
   onset glucose by at least the threshold (mg/dL). The must-rise window
   runs from the end of the first interval through 60 minutes later,
   inclusive (+5 through +65 minutes from onset).
   A missing reading cannot satisfy this criterion. The scan stops at the
   end of the detection grid if earlier.
4. **Blackout interval.** After accepting an onset, resume testing with the
   interval ending 120 minutes after it. Thus the earliest next onset is +115
   minutes; the interval ending at +115 cannot itself trigger.

## Matching, score and search

In chronological reference order, greedily assign the nearest unused
detected onset at an absolute distance of at most 60 minutes. On equal
distances choose the earlier detection. This matching tolerance is separate
from the detector's must-rise window. Each pair is a true positive (TP);
unmatched references are false negatives (FN) and unmatched detections are
false positives (FP).

A match earns `1 - absolute offset in minutes / 60` (zero at the allowed
boundary). Subtract one per FN and per FP, then divide by the number of
scored references. The default serial search evaluates 800 combinations of
rate-of-rise thresholds (0–1.8 mg/dL/min in steps of 0.2), required consecutive
increases (1–8) and minimum rise thresholds (10–55 mg/dL in steps of 5).
The blackout interval is fixed at 120 minutes. Rank by higher score, more
TPs, fewer FNs, fewer FPs, fewer required consecutive increases, lower
minimum rise threshold, then lower rate-of-rise threshold.
A run with saved settings uses the same detection window and matching rules
without searching; read the unrounded settings from `parameters.csv`.

## Matched-meal response

Features are calculated for every TP on the **full snapped CGM** relative to
the detected onset (minute 0), not to the reported time. The inclusive
30–90 g net-carbohydrate flag describes the analysis subset; it does not
filter matching, scoring, features or plots. It is unknown in `times_only`
mode.

| Feature | Units | Calculation |
|---|---|---|
| `g_baseline` | mg/dL | Mean of observed glucose from −30 through 0 minutes. |
| `slope_up_mgdl_per_min` | mg/dL/min | Least-squares slope from onset through the peak, using observed readings. |
| `t_to_peak_min` | min | Time from onset to the earliest maximum observed from 0 through 120 minutes. |
| `g_peak` | mg/dL | Glucose at that peak. |
| `delta_peak` | mg/dL | Peak minus baseline. |
| `delta_2h` | mg/dL | Nearest observed glucose to +120 minutes minus baseline. Search 0 through +240 minutes, with no distance limit; the earlier reading wins a tie. |
| `slope_down_mgdl_per_min` | mg/dL/min | Least-squares slope from the peak through half-recovery, using observed readings. |
| `peak_to_half_min` | min | Time **from the peak** to the first observed reading strictly after the peak and at or below baseline plus half of the peak excursion. |
| `t_back_to_baseline_min` | min | Time **from onset** to the first observed reading strictly after the peak and at or below baseline. |
| `auc_pos_2h` | mg/dL × min | Trapezoidal area of positive excursions from onset through +120 minutes. |
| `auc_pos_4h` | mg/dL × min | Same calculation through +240 minutes. |

Recovery searches stop at +240 minutes or the record end, whichever comes
first. A zero or negative peak excursion can put these thresholds at or
above the peak, so a later reading equal to the peak can satisfy them without
an observed decline. Such a time is a threshold crossing, not evidence of
physiological recovery from a positive excursion. Unobserved recovery
landmarks and the slope that requires half-recovery stay missing. Slope
regressions use observed readings at their actual elapsed minutes; missing
internal readings are omitted locally regardless of R's `na.action` setting.
The fitted line can span missing bins without imputing glucose. Slopes need
at least two observed readings. For area, set negative excursions to zero
and skip adjacent pairs with a missing endpoint; do not bridge gaps or
extrapolate. A window with fewer than two grid rows gives missing area;
otherwise the sum is zero if no pairs contribute. Truncated windows can
still produce features, including areas over the available pairs.

The exports report feature availability separately from coverage. Expected
bin counts for baseline, two hours, four hours and the full −30 to +240
minute interval are 7, 25, 49 and 55, even at record edges. Coverage gives
observed counts, percentages and completeness; the area windows also
report observed adjacent pairs out of 24 and 48. The two-hour reading's
signed offset is recorded relative to the nominal +120-minute time.

Annotated plots use exact accepted onsets and settings traced on the
original detection grid. Orange annotations show the observed rate of rise,
the changes observed across the required intervals and the first reading
that meets the minimum rise threshold. The plotted slope lines are the
actual fitted regressions; they may span missing bins but do not impute glucose.
