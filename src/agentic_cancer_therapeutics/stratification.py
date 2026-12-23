"""Biomarker-driven stratification of a simulated cohort.

Two complementary comparisons are implemented:

* a **Mann-Whitney U test** on the continuous response readout (percent change
  in target lesion), which makes no distributional assumption; and
* a **Mantel-Haenszel log-rank test** on right-censored time-to-progression
  data, computed from the observed-minus-expected event counts at each
  distinct event time with the hypergeometric variance, and referred to a
  chi-square distribution with one degree of freedom.

The cohort is entirely simulated. No real subject data is used.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import stats

from .datasets import CohortData


@dataclass(frozen=True)
class GroupSummary:
    """Descriptive summary of one biomarker stratum.

    Attributes:
        label: Stratum name.
        n: Number of subjects.
        median_response: Median percent change in target lesion.
        responder_rate: Fraction with at least 30% shrinkage.
        median_time: Median observed follow-up time in months.
        events: Number of observed progression events.
    """

    label: str
    n: int
    median_response: float
    responder_rate: float
    median_time: float
    events: int


@dataclass(frozen=True)
class StratificationResult:
    """Outcome of a biomarker-positive versus biomarker-negative comparison.

    Attributes:
        positive: Summary of the biomarker-positive stratum.
        negative: Summary of the biomarker-negative stratum.
        mannwhitney_u: U statistic for response (positive versus negative).
        mannwhitney_p: Two-sided p-value for the response difference.
        rank_biserial: Rank-biserial correlation effect size in [-1, 1].
        logrank_chi2: Mantel-Haenszel log-rank statistic.
        logrank_p: Chi-square (1 df) p-value for the log-rank statistic.
        hazard_ratio: Observed/expected hazard ratio, positive versus negative.
    """

    positive: GroupSummary
    negative: GroupSummary
    mannwhitney_u: float
    mannwhitney_p: float
    rank_biserial: float
    logrank_chi2: float
    logrank_p: float
    hazard_ratio: float


def logrank_test(
    time_a: np.ndarray,
    event_a: np.ndarray,
    time_b: np.ndarray,
    event_b: np.ndarray,
) -> tuple[float, float, float]:
    """Mantel-Haenszel log-rank test for two right-censored samples.

    At each distinct event time ``t`` with ``n`` subjects still at risk and
    ``d`` events, the expected number of group-A events is ``d * n_a / n`` and
    the hypergeometric variance is
    ``d * (n_a/n) * (1 - n_a/n) * (n - d) / (n - 1)``.

    Args:
        time_a: Observed times for group A.
        event_a: 1 = event, 0 = censored, for group A.
        time_b: Observed times for group B.
        event_b: Event indicators for group B.

    Returns:
        ``(chi2, p_value, hazard_ratio)`` where the hazard ratio is the
        observed/expected ratio of group A relative to group B.
    """
    ta, ea = np.asarray(time_a, float), np.asarray(event_a, int)
    tb, eb = np.asarray(time_b, float), np.asarray(event_b, int)
    times = np.unique(np.concatenate([ta[ea == 1], tb[eb == 1]]))

    o_a = e_a = var = 0.0
    for t in times:
        n_a = float(np.sum(ta >= t))
        n_b = float(np.sum(tb >= t))
        n = n_a + n_b
        if n <= 1:
            continue
        d_a = float(np.sum((ta == t) & (ea == 1)))
        d_b = float(np.sum((tb == t) & (eb == 1)))
        d = d_a + d_b
        if d == 0:
            continue
        frac = n_a / n
        o_a += d_a
        e_a += d * frac
        var += d * frac * (1.0 - frac) * (n - d) / (n - 1.0)

    if var <= 0:
        return 0.0, 1.0, float("nan")
    chi2 = (o_a - e_a) ** 2 / var
    p = float(stats.chi2.sf(chi2, df=1))

    o_b = float(np.sum(eb))
    e_b = o_a + o_b - e_a
    if e_a <= 0 or e_b <= 0 or o_b <= 0:
        hazard_ratio = float("nan")
    else:
        hazard_ratio = float((o_a / e_a) / (o_b / e_b))
    return float(chi2), p, hazard_ratio


def _summarise(label: str, response: np.ndarray, time: np.ndarray, event: np.ndarray) -> GroupSummary:
    return GroupSummary(
        label=label,
        n=int(response.size),
        median_response=float(np.median(response)),
        responder_rate=float(np.mean(response <= -30.0)),
        median_time=float(np.median(time)),
        events=int(np.sum(event)),
    )


def stratify(cohort: CohortData, arm: str | None = None) -> StratificationResult:
    """Compare biomarker-positive and biomarker-negative subjects.

    Args:
        cohort: Loaded simulated cohort.
        arm: Optional treatment-arm filter (``"combination"`` or
            ``"monotherapy"``); ``None`` pools both arms.

    Returns:
        A :class:`StratificationResult`.

    Raises:
        ValueError: If either stratum has fewer than three subjects.
    """
    mask = np.ones(len(cohort), dtype=bool) if arm is None else (cohort.arm == arm)
    pos = mask & (cohort.biomarker == 1)
    neg = mask & (cohort.biomarker == 0)
    if pos.sum() < 3 or neg.sum() < 3:
        raise ValueError("each stratum needs at least three subjects")

    r_pos, r_neg = cohort.response_pct[pos], cohort.response_pct[neg]
    mw = stats.mannwhitneyu(r_pos, r_neg, alternative="two-sided")
    n1, n2 = r_pos.size, r_neg.size
    rank_biserial = float(2.0 * mw.statistic / (n1 * n2) - 1.0)

    chi2, p_lr, hr = logrank_test(
        cohort.time_months[pos], cohort.event[pos],
        cohort.time_months[neg], cohort.event[neg],
    )
    return StratificationResult(
        positive=_summarise("biomarker-positive", r_pos, cohort.time_months[pos], cohort.event[pos]),
        negative=_summarise("biomarker-negative", r_neg, cohort.time_months[neg], cohort.event[neg]),
        mannwhitney_u=float(mw.statistic),
        mannwhitney_p=float(mw.pvalue),
        rank_biserial=rank_biserial,
        logrank_chi2=chi2,
        logrank_p=p_lr,
        hazard_ratio=hr,
    )
