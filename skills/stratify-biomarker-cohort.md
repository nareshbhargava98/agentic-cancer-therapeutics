---
name: stratify-biomarker-cohort
description: Split a cohort by biomarker status and compare continuous response and censored time-to-event outcomes with non-parametric tests.
---

# Stratify a biomarker cohort

Use when asked whether a biomarker-defined subgroup responds differently.

## Inputs

- `biomarker`: binary status per subject.
- `response_pct`: percent change in target lesion, negative = shrinkage.
- `time_months` and `event`: observed time and 1 = event, 0 = right censored.
- Optional treatment-arm filter.

## Procedure

1. Confirm both strata contain at least three subjects; refuse otherwise.
2. Summarise each stratum: n, median response, responder rate at the 30 percent
   shrinkage threshold, median observed time, number of events.
3. Compare response with a two-sided Mann-Whitney U test and report the
   rank-biserial correlation as the effect size.
4. Compare time-to-event with the Mantel-Haenszel log-rank test and report the
   chi-square statistic, its p-value and the observed/expected hazard ratio.
5. Repeat within each treatment arm to check that the biomarker effect is not
   an artefact of arm imbalance.

## Commands

```bash
act-report stratify
```

## Output contract

A two-row stratum summary table followed by the Mann-Whitney line and the
log-rank line, each with the test statistic, p-value and effect size.

## Guardrails

- A p-value is not an effect size; always report both.
- Heavy censoring inflates uncertainty; say so when the event count is low.
- Never frame the result as a treatment recommendation.
- State that the cohort is simulated.
