# Skill index

The existing [AGENTS.md](AGENTS.md) defines the operating contract. These
playbooks are documentation for a human or compatible assistant; their
presence does not mean an autonomous runtime is running.

- [Evidence Handoff Review](skills/evidence-handoff-review.md)
- [Quantify Combination Synergy](skills/quantify-combination-synergy.md)
- [Rank Synthetic Lethal Pairs](skills/rank-synthetic-lethal-pairs.md)
- [Regenerate Simulated Data](skills/regenerate-simulated-data.md)
- [Stratify Biomarker Cohort](skills/stratify-biomarker-cohort.md)
- [Write Analysis Memo](skills/write-analysis-memo.md)

The evidence-handoff example is a deterministic, offline metadata check.
Bundled examples are synthetic and not validated for clinical or regulatory use.

<!-- review-case -->
## Oncology example

[Compared with what?](skills/review-comparison-context/SKILL.md) · [Metadata exercise](examples/evidence_case.json) · [Expected JSON](examples/expected-handoff.json)

Ask the author to identify the comparison in the source report. Leave the claim out of the evidence summary until then.

<!-- report-review -->
## Report review

[Who was still under observation?](SHOWCASE.md) · [Skill](skills/check-report/SKILL.md) · [Offline reviewer](agents/report.py)

Censoring does not mean a participant remained event-free after follow-up.
