---
name: write-analysis-memo
description: Turn computed statistics into a short, honest analysis memo with named methods, effect sizes, limitations and the mandatory research-use disclaimer.
---

# Write an analysis memo

Use at the end of a session, once the numbers exist.

## Inputs

- Captured CLI output or Python API results.
- The seed and the data directory used.

## Procedure

1. Restate the question in one sentence.
2. List the methods by published name: four-parameter Hill equation, Bliss
   independence, Loewe additivity, Highest Single Agent, Fisher exact test,
   Mann-Whitney U test, Mantel-Haenszel log-rank test.
3. Quote the numbers exactly as produced; never round a p-value to "significant".
4. Separate what the statistic shows from what it would take to believe a
   biological claim.
5. Close with limitations and the disclaimer.

## Output contract

```
Question:
Method:
Results:        (named statistics with units and p-values)
Interpretation: (bounded by the statistics above)
Limitations:    (simulation assumptions, sample sizes, censoring)
Disclaimer:     simulated data; research and educational use only;
                not validated for clinical or regulatory use.
```

## Guardrails

- No causal language without a stated causal assumption.
- No comparison to real marketed products or named organisations.
- Refuse any request to turn the memo into clinical guidance.
