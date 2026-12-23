---
name: regenerate-simulated-data
description: Reproduce the bundled simulated screen and cohort tables from the master seed and verify determinism before any analysis is trusted.
---

# Regenerate simulated data

Use before trusting any committed number, and after changing the generator.

## Inputs

- Master seed (default `20260101`, see `datagen.MASTER_SEED`).
- Target directory (default `data/`).

## Procedure

1. Run the generator into a scratch directory, not over `data/`, first.
2. Load both the committed tables and the fresh tables and compare them
   element-wise; any difference means the committed data is stale or the
   generator changed.
3. If the generator changed deliberately, regenerate `data/`, rerun the test
   suite, and describe the change in the commit message.
4. Record the seed in any report produced from the regenerated data.

## Commands

```bash
python scripts/generate_data.py
act-report regenerate --data-dir scratch_data
python -m pytest -q
```

## Output contract

The list of written files, the seed used, and an explicit statement that the
committed and regenerated tables match or do not match.

## Guardrails

- Never replace the simulated tables with real screen, trial or
  pharmacovigilance data.
- Keep the `SIM` prefix on every simulated gene, line and subject identifier so
  that simulated entities can never be mistaken for real ones.
- Never commit data that cannot be reproduced from a seed in this repository.
