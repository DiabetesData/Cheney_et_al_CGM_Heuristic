# How the research code was adapted for reuse

Much of the core R code in this repository was copied directly from the
research code developed for the accompanying article and supplement. We
adapted the surrounding workflow so that other researchers can run the
scripts on their own continuous glucose monitoring (CGM) and meal data.

## Using the scripts with your own data

The [two-file workflow](README.md#run-your-own-data) takes one person's CGM
readings and reported meals as CSV files. It checks the inputs, selects
detector settings or reuses saved settings, and exports the matches and
response features. With `ggplot2`, it also produces an annotated plot for
each match. If only meal times are available,
the scripts can use them without applying the study's carbohydrate threshold.
A separate [statistical workflow](README.md#manuscript-statistics) takes
prepared cohort tables.

## Checks with synthetic data

We compared the standalone scripts with the research code using 200 synthetic
CGM records in both meal modes and 23 additional test cases. The two workflows
agreed on the ranking of detector settings, meal matches, CGM coverage and
which features could be calculated. Scores and the eleven response features
agreed within an absolute tolerance of `1e-10`.

On the same synthetic cohort tables, the analyses for Tables 1–3, Figure 4
and Supplementary Tables S1–S5 agreed on the samples included in each model,
statistical estimates, intervals, multiple-testing adjustments and formatted
results. The [test suite](README.md#tests) includes
[reference results](tests/reference) for the bundled example.

See the [MIT license](LICENSE) for terms of reuse.
