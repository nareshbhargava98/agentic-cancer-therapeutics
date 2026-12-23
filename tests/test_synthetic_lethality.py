"""Statistical checks for the synthetic-lethality scoring pipeline."""

from __future__ import annotations

import numpy as np
import pytest

from agentic_cancer_therapeutics import datagen, synthetic_lethality as sl


def test_mutual_exclusivity_detects_perfect_exclusivity():
    a = np.array([1] * 20 + [0] * 20)
    b = np.array([0] * 20 + [1] * 20)
    p, odds, table = sl.mutual_exclusivity(a, b)
    assert table.tolist() == [[0, 20], [20, 0]]
    assert p < 0.001
    assert odds == pytest.approx(0.0)


def test_mutual_exclusivity_not_significant_for_co_occurrence():
    a = np.array([1] * 20 + [0] * 20)
    p, _, table = sl.mutual_exclusivity(a, a)
    assert table.tolist() == [[20, 0], [0, 20]]
    assert p > 0.5


def test_mutual_exclusivity_is_symmetric_and_calibrated_under_independence():
    rng = np.random.default_rng(11)
    a = (rng.random(400) < 0.3).astype(int)
    b = (rng.random(400) < 0.3).astype(int)
    p_ab, _, _ = sl.mutual_exclusivity(a, b)
    p_ba, _, _ = sl.mutual_exclusivity(b, a)
    assert p_ab == pytest.approx(p_ba)
    assert 0.01 < p_ab < 0.99


def test_differential_dependency_recovers_an_injected_shift():
    rng = np.random.default_rng(3)
    alterations = np.array([1] * 25 + [0] * 45)
    profile = rng.normal(-0.1, 0.15, size=70)
    profile[alterations == 1] -= 0.8
    delta, p, n_alt = sl.differential_dependency(profile, alterations)
    assert n_alt == 25
    assert delta == pytest.approx(-0.8, abs=0.15)
    assert p < 1e-8


def test_differential_dependency_is_null_without_a_shift():
    rng = np.random.default_rng(5)
    alterations = np.array([1] * 30 + [0] * 30)
    profile = rng.normal(0.0, 0.2, size=60)
    delta, p, _ = sl.differential_dependency(profile, alterations)
    assert abs(delta) < 0.2
    assert p > 0.05


def test_differential_dependency_guards_small_groups():
    profile = np.linspace(-1, 1, 20)
    alterations = np.array([1, 1] + [0] * 18)
    delta, p, n_alt = sl.differential_dependency(profile, alterations)
    assert (delta, p, n_alt) == (0.0, 1.0, 2)


def test_composite_score_is_zero_in_the_wrong_direction():
    assert sl.composite(0.9, 1e-6, +0.5, 1e-6) == 0.0
    assert sl.composite(0.9, 1e-6, -0.5, 1e-6) > 0.0


def test_composite_score_increases_with_evidence():
    weak = sl.composite(0.1, 0.5, -0.1, 0.4)
    strong = sl.composite(0.7, 1e-4, -0.9, 1e-9)
    assert strong > weak > 0.0


def test_designed_pairs_dominate_the_ranking(screen):
    ranked = sl.rank_candidates(screen, top_n=6)
    recovered = {(s.driver, s.dependency) for s in ranked}
    designed = set(datagen.DESIGNED_SL_PAIRS)
    assert len(recovered & designed) >= 3
    top = ranked[0]
    assert (top.driver, top.dependency) in designed
    assert top.delta_dependency < -0.4
    assert top.mannwhitney_p < 1e-4


def test_scores_are_deterministic_and_well_formed(screen):
    first = sl.rank_candidates(screen, top_n=20)
    second = sl.rank_candidates(screen, top_n=20)
    assert [(s.driver, s.dependency, s.composite_score) for s in first] == [
        (s.driver, s.dependency, s.composite_score) for s in second
    ]
    for s in first:
        assert -1.0 <= s.coessentiality_r <= 1.0
        assert 0.0 <= s.exclusivity_p <= 1.0
        assert 0.0 <= s.mannwhitney_p <= 1.0
        assert s.n_altered >= 5
    assert all(a.composite_score >= b.composite_score for a, b in zip(first, first[1:]))


def test_score_pair_rejects_self_pairs(screen):
    with pytest.raises(ValueError):
        sl.score_pair(screen, screen.genes[0], screen.genes[0])


def test_coessentiality_handles_constant_profiles():
    constant = np.zeros(30)
    varying = np.linspace(0, 1, 30)
    assert sl.coessentiality(constant, varying) == (0.0, 1.0)
    r, p = sl.coessentiality(varying, 2 * varying + 0.5)
    assert r == pytest.approx(1.0)
    assert p < 1e-20
