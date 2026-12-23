"""Synthetic-lethality candidate scoring.

Three orthogonal signals are combined for every ordered gene pair
``(driver, dependency)``:

1. **Co-essentiality correlation** -- Pearson correlation of the two fitness
   profiles across cell lines. Genes acting in the same complex or pathway tend
   to show correlated loss-of-function profiles, the principle behind
   co-essentiality / co-functionality network analysis.
2. **Mutual exclusivity** -- a one-sided Fisher exact test (equivalently the
   hypergeometric tail probability) on the 2x2 table of damaging alterations.
   Depletion of double-altered lines is the classical statistical signature
   used in driver mutual-exclusivity testing.
3. **Differential dependency** -- a Mann-Whitney U test comparing the
   dependency gene's fitness score in driver-altered versus driver-wild-type
   lines. This is the direct operational definition of synthetic lethality:
   loss of one gene makes the other gene required.

All inputs are simulated. Scores are not evidence about any real gene.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import permutations

import numpy as np
from scipy import stats

from .datasets import ScreenData


@dataclass(frozen=True)
class PairScore:
    """Scored synthetic-lethality hypothesis for one ordered gene pair.

    Attributes:
        driver: Gene whose loss is treated as the genetic context.
        dependency: Gene tested as the induced dependency.
        coessentiality_r: Pearson correlation of fitness profiles.
        coessentiality_p: Two-sided p-value of that correlation.
        exclusivity_p: One-sided Fisher exact p-value for depletion of
            co-alteration (smaller = more mutually exclusive).
        exclusivity_odds_ratio: Fisher odds ratio of the 2x2 alteration table.
        delta_dependency: Mean fitness score in altered lines minus wild-type
            lines (negative = selective dependency in the altered context).
        mannwhitney_p: One-sided Mann-Whitney U p-value for that shift.
        n_altered: Number of driver-altered cell lines.
        composite_score: Combined evidence score, higher = stronger candidate.
    """

    driver: str
    dependency: str
    coessentiality_r: float
    coessentiality_p: float
    exclusivity_p: float
    exclusivity_odds_ratio: float
    delta_dependency: float
    mannwhitney_p: float
    n_altered: int
    composite_score: float


def coessentiality(profile_a: np.ndarray, profile_b: np.ndarray) -> tuple[float, float]:
    """Pearson correlation between two fitness profiles.

    Returns:
        ``(r, p_value)``; ``(0.0, 1.0)`` if either profile has zero variance.
    """
    if np.std(profile_a) == 0 or np.std(profile_b) == 0:
        return 0.0, 1.0
    result = stats.pearsonr(profile_a, profile_b)
    return float(result.statistic), float(result.pvalue)


def mutual_exclusivity(alt_a: np.ndarray, alt_b: np.ndarray) -> tuple[float, float, np.ndarray]:
    """One-sided Fisher exact test for depletion of co-alteration.

    The 2x2 table is ``[[both, a_only], [b_only, neither]]``. The ``less``
    alternative tests whether the ``both`` cell is smaller than expected under
    independence, i.e. mutual exclusivity. For a 2x2 table this probability is
    exactly the hypergeometric lower tail.

    Args:
        alt_a: Binary alteration calls for gene A across cell lines.
        alt_b: Binary alteration calls for gene B across the same lines.

    Returns:
        ``(p_value, odds_ratio, table)``.
    """
    a = np.asarray(alt_a).astype(bool)
    b = np.asarray(alt_b).astype(bool)
    both = int(np.sum(a & b))
    a_only = int(np.sum(a & ~b))
    b_only = int(np.sum(~a & b))
    neither = int(np.sum(~a & ~b))
    table = np.array([[both, a_only], [b_only, neither]], dtype=int)
    result = stats.fisher_exact(table, alternative="less")
    return float(result.pvalue), float(result.statistic), table


def differential_dependency(
    dependency_profile: np.ndarray, driver_alterations: np.ndarray
) -> tuple[float, float, int]:
    """Test whether a gene is more depleted in driver-altered lines.

    Args:
        dependency_profile: Fitness scores of the candidate dependency gene.
        driver_alterations: Binary alteration calls for the driver gene.

    Returns:
        ``(delta_mean, one_sided_p, n_altered)`` where ``delta_mean`` is
        ``mean(altered) - mean(wild_type)``; a negative delta with a small
        p-value is the synthetic-lethal direction.
    """
    altered = dependency_profile[np.asarray(driver_alterations) == 1]
    wild_type = dependency_profile[np.asarray(driver_alterations) == 0]
    if altered.size < 3 or wild_type.size < 3:
        return 0.0, 1.0, int(altered.size)
    delta = float(np.mean(altered) - np.mean(wild_type))
    p = float(stats.mannwhitneyu(altered, wild_type, alternative="less").pvalue)
    return delta, p, int(altered.size)


def _neglog10(p: float) -> float:
    return float(-np.log10(max(p, 1e-300)))


def composite(
    coess_r: float, exclusivity_p: float, delta: float, mw_p: float
) -> float:
    """Combine the three evidence channels into a single ranking score.

    The weighting is a deliberate, documented modelling choice rather than a
    fitted model: differential dependency is the defining signal, mutual
    exclusivity is supporting genetic evidence, and positive co-essentiality
    adds pathway plausibility.

    Returns:
        Non-negative score; 0 when the dependency shift is in the wrong
        direction.
    """
    if delta >= 0:
        return 0.0
    return float(
        1.00 * _neglog10(mw_p)
        + 0.50 * _neglog10(exclusivity_p)
        + 2.00 * max(coess_r, 0.0)
        + 1.50 * abs(delta)
    )


def score_pair(screen: ScreenData, driver: str, dependency: str) -> PairScore:
    """Score one ordered ``(driver, dependency)`` hypothesis."""
    if driver == dependency:
        raise ValueError("driver and dependency must differ")
    eff_driver = screen.row(driver)
    eff_dep = screen.row(dependency)
    alt_driver = screen.row(driver, "mutations")
    alt_dep = screen.row(dependency, "mutations")

    r, r_p = coessentiality(eff_driver, eff_dep)
    excl_p, odds, _ = mutual_exclusivity(alt_driver, alt_dep)
    delta, mw_p, n_alt = differential_dependency(eff_dep, alt_driver)
    return PairScore(
        driver=driver,
        dependency=dependency,
        coessentiality_r=r,
        coessentiality_p=r_p,
        exclusivity_p=excl_p,
        exclusivity_odds_ratio=odds,
        delta_dependency=delta,
        mannwhitney_p=mw_p,
        n_altered=n_alt,
        composite_score=composite(r, excl_p, delta, mw_p),
    )


def rank_candidates(
    screen: ScreenData, min_altered: int = 5, top_n: int | None = None
) -> list[PairScore]:
    """Score every ordered gene pair and return them ranked by evidence.

    Args:
        screen: Loaded simulated screen.
        min_altered: Minimum number of driver-altered lines required for a pair
            to be scored, to avoid unstable small-group statistics.
        top_n: Optional truncation of the ranked list.

    Returns:
        Pairs sorted by descending composite score.
    """
    scores: list[PairScore] = []
    alt_counts = {g: int(np.sum(screen.row(g, "mutations"))) for g in screen.genes}
    for driver, dependency in permutations(screen.genes, 2):
        if alt_counts[driver] < min_altered:
            continue
        scores.append(score_pair(screen, driver, dependency))
    scores.sort(key=lambda s: s.composite_score, reverse=True)
    return scores[:top_n] if top_n else scores
