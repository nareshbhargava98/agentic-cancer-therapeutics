---
name: quantify-combination-synergy
description: Fit single-agent Hill curves and quantify drug-combination synergy against Bliss independence, Loewe additivity and Highest Single Agent references.
---

# Quantify combination synergy

Use when a checkerboard dose-response matrix must be classified as
synergistic, additive or antagonistic.

## Inputs

- `doses_a`, `doses_b`: ascending dose vectors whose first element is `0`.
- `effects`: fractional effect matrix, `0` = no effect, `1` = maximal effect.
- Reference model: `bliss`, `loewe` or `hsa`.

## Procedure

1. Fit the four-parameter Hill equation to each single-agent edge of the matrix
   (`effects[:, 0]` and `effects[0, :]`), and record `E0`, `Emax`, `EC50`, the
   Hill slope and the fit RMSE.
2. Reject the analysis if either RMSE is large relative to the measurement
   noise; the reference surface inherits every error of the single-agent fit.
3. Compute the reference surface:
   - Bliss: `Ea + Eb - Ea*Eb`.
   - HSA: `max(Ea, Eb)`.
   - Loewe: solve `dA/DA(E) + dB/DB(E) = 1` for `E` by bracketed root finding.
4. Report `excess = observed - expected`, the mean excess over non-zero dose
   pairs in percentage points, and the peak excess with its dose pair.
5. For a specific dose pair of interest, report the Loewe combination index at
   the observed effect; `CI < 1` is synergy.

## Commands

```bash
act-report synergy
```

## Output contract

One row per reference model with mean excess, peak dose pair and peak excess,
plus the Hill parameters used. Name the reference model in every statement;
"synergy" without a named reference is not a result.

## Guardrails

- Loewe requires the observed effect to lie within both single-agent
  asymptotes; otherwise report the combination index as undefined.
- Do not extrapolate beyond the measured dose range.
- State that doses and effects are simulated.
