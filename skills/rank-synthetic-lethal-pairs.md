---
name: rank-synthetic-lethal-pairs
description: Score and rank candidate synthetic-lethal gene pairs from a loss-of-function screen using co-essentiality, mutual exclusivity and differential dependency.
---

# Rank synthetic-lethal pairs

Use when asked which gene becomes a dependency in a given genetic context.

## Inputs

- `gene_effect` matrix: genes x cell lines, negative = depletion.
- `mutations` matrix: genes x cell lines, binary damaging-alteration calls.
- Optional driver gene of interest.
- `min_altered` (default 5): minimum altered lines required to score a driver.

## Procedure

1. Load the screen with `datasets.load_screen()` and confirm both matrices are
   aligned on genes and cell lines.
2. For each ordered pair `(driver, dependency)`:
   - Pearson correlation of the two fitness profiles (co-essentiality).
   - One-sided Fisher exact test on the 2x2 alteration table, `alternative="less"`,
     for mutual exclusivity.
   - One-sided Mann-Whitney U test of the dependency profile in driver-altered
     versus wild-type lines.
3. Discard pairs whose dependency shift is non-negative; a positive shift is the
   opposite of synthetic lethality.
4. Rank by the composite score and inspect the top candidates.
5. Check the number of altered lines before trusting any p-value.

## Commands

```bash
act-report lethality --top-n 10
```

## Output contract

A table with driver, dependency, correlation, exclusivity p-value, dependency
delta, Mann-Whitney p-value, number of altered lines and composite score,
followed by one sentence per top candidate explaining which channel carries the
evidence.

## Guardrails

- Report the number of altered lines with every p-value; small strata are not
  evidence.
- State that the gene names are simulated placeholders and that no claim is
  made about any real gene.
- Do not describe any candidate as a drug target for patients.
