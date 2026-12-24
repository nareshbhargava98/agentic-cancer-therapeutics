# Oncology: Who was still under observation?

Count records with event = 0 in the simulated cohort.

**Source:** data/cohort.csv in `agentic-cancer-therapeutics`. The download includes the aggregate snapshot,
not the underlying dataset. These are synthetic project examples or software checks.

| Measure | Value |
| --- | ---: |
| Cohort records | 180 |
| Censored records | 18 |

**Calculation:** 18 ÷ 180 × 100 = 10%

Censored observations still contribute follow-up time. Counting them as observed events would change the question. **Limit:** Censoring does not mean a participant remained event-free after follow-up.

## Reproduce the calculation

From the extracted folder or repository root, use Python 3.11 or later. No dependencies or API keys are needed.

```console
python -m agents.report
python -m agents.report prompt
```

The first command calculates the [result](examples/report-result.json) from the
[source snapshot](examples/report-input.json). It does not rerun the underlying study.
The second prints the [model prompt](examples/report-prompt.txt) locally.

## Check a Claude or ChatGPT answer

Optionally paste only the supplied prompt into a new chat. Save the JSON reply without
Markdown fences as `reply.json`. Use `Get-Content -Raw reply.json | python -m agents.report check`
in PowerShell or `python -m agents.report check < reply.json` in a POSIX shell.
Try removing a source in a copy: the checker should reject it. No data is sent automatically.
Agreement checks arithmetic and provenance, not scientific validity.

[Review skill](skills/check-report/SKILL.md) · Research and education only. Human review required.
