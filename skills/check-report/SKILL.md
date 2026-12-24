---
name: check-report
description: Reconcile the aggregate figures in the oncology example and verify a proposed JSON summary.
---

# Who was still under observation?

1. Use `examples/report-input.json` only. The figures are a snapshot from data/cohort.csv.
2. Count records with event = 0 in the simulated cohort. Keep the units and source references together.
3. Run `python -m agents.report` and compare with `examples/report-result.json`.
4. To evaluate a model answer, pass its raw JSON to `python -m agents.report check` on standard input.
   Reject mismatched values, missing sources and changed review status.
5. Explain this limit: Censoring does not mean a participant remained event-free after follow-up. Leave approval to a human.
