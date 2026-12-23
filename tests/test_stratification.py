"""Checks for biomarker stratification, the log-rank test and the data layer."""

from __future__ import annotations

import numpy as np
import pytest

from agentic_cancer_therapeutics import datagen, datasets, report, stratification


def test_logrank_is_null_for_identical_distributions():
    rng = np.random.default_rng(21)
    ta = rng.exponential(8.0, size=200)
    tb = rng.exponential(8.0, size=200)
    chi2, p, hr = stratification.logrank_test(
        ta, np.ones(200, int), tb, np.ones(200, int)
    )
    assert chi2 < 3.84  # 95th percentile of chi-square with 1 df
    assert p > 0.05
    assert hr == pytest.approx(1.0, abs=0.35)


def test_logrank_detects_a_strong_separation():
    rng = np.random.default_rng(22)
    ta = rng.exponential(20.0, size=150)
    tb = rng.exponential(5.0, size=150)
    chi2, p, hr = stratification.logrank_test(
        ta, np.ones(150, int), tb, np.ones(150, int)
    )
    assert chi2 > 20.0
    assert p < 1e-4
    assert hr < 0.6


def test_logrank_handles_full_censoring():
    chi2, p, hr = stratification.logrank_test(
        np.array([5.0, 6.0]), np.array([0, 0]),
        np.array([5.0, 6.0]), np.array([0, 0]),
    )
    assert (chi2, p) == (0.0, 1.0)
    assert np.isnan(hr)


def test_censoring_reduces_but_does_not_invert_the_signal():
    rng = np.random.default_rng(23)
    raw_a = rng.exponential(18.0, size=200)
    raw_b = rng.exponential(6.0, size=200)
    horizon = 12.0
    chi2, p, hr = stratification.logrank_test(
        np.minimum(raw_a, horizon), (raw_a <= horizon).astype(int),
        np.minimum(raw_b, horizon), (raw_b <= horizon).astype(int),
    )
    assert hr < 1.0
    assert p < 0.01
    assert chi2 > 6.63


def test_stratification_of_the_simulated_cohort(cohort):
    result = stratification.stratify(cohort)
    assert result.positive.n + result.negative.n == len(cohort)
    assert result.positive.median_response < result.negative.median_response
    assert result.positive.responder_rate > result.negative.responder_rate
    assert result.mannwhitney_p < 1e-6
    assert -1.0 <= result.rank_biserial <= 1.0
    assert result.rank_biserial < -0.4
    assert result.logrank_p < 0.01
    assert 0.0 < result.hazard_ratio < 1.0


def test_stratification_within_each_arm(cohort):
    for arm in ("combination", "monotherapy"):
        result = stratification.stratify(cohort, arm=arm)
        assert result.positive.n + result.negative.n == int(np.sum(cohort.arm == arm))
        assert result.positive.median_response < result.negative.median_response


def test_stratify_requires_populated_strata():
    tiny = datasets.CohortData(
        subject_id=["a", "b", "c", "d"],
        biomarker=np.array([1, 0, 0, 0]),
        arm=np.array(["monotherapy"] * 4),
        response_pct=np.array([-40.0, 1.0, 2.0, 3.0]),
        time_months=np.array([10.0, 2.0, 3.0, 4.0]),
        event=np.array([1, 1, 1, 0]),
    )
    with pytest.raises(ValueError):
        stratification.stratify(tiny)


def test_generator_is_deterministic():
    a = datagen.simulate_screen()
    b = datagen.simulate_screen()
    assert np.array_equal(a["gene_effect"], b["gene_effect"])
    assert np.array_equal(a["mutations"], b["mutations"])
    c1 = datagen.simulate_cohort()
    c2 = datagen.simulate_cohort()
    assert np.array_equal(c1["response_pct"], c2["response_pct"])


def test_committed_tables_match_the_generator(screen, cohort, tmp_path):
    datagen.write_csvs(tmp_path)
    fresh_screen = datasets.load_screen(tmp_path)
    fresh_cohort = datasets.load_cohort(tmp_path)
    assert fresh_screen.genes == screen.genes
    assert np.allclose(fresh_screen.gene_effect, screen.gene_effect)
    assert np.array_equal(fresh_screen.mutations, screen.mutations)
    assert np.allclose(fresh_cohort.response_pct, cohort.response_pct)


def test_simulated_tables_are_internally_consistent(screen, cohort):
    assert screen.gene_effect.shape == screen.mutations.shape
    assert set(np.unique(screen.mutations)) <= {0, 1}
    assert np.all(cohort.time_months > 0)
    assert set(np.unique(cohort.event)) <= {0, 1}
    assert np.all(cohort.response_pct >= -100.0)
    housekeeping = [screen.row(g).mean() for g in datagen.GENE_MODULES["housekeeping"]]
    others = [
        screen.row(g).mean()
        for g in screen.genes
        if g not in datagen.GENE_MODULES["housekeeping"]
    ]
    assert max(housekeeping) < min(others)


def test_missing_data_directory_raises(tmp_path):
    with pytest.raises(FileNotFoundError):
        datasets.load_screen(tmp_path / "absent")
    with pytest.raises(FileNotFoundError):
        datasets.load_cohort(tmp_path / "absent")


def test_report_contains_every_section_and_the_disclaimer():
    text = report.build_report(top_n=5)
    assert "Synthetic lethality candidates" in text
    assert "Combination synergy" in text
    assert "Biomarker stratification" in text
    assert "bliss" in text and "loewe" in text and "hsa" in text
    assert report.DISCLAIMER in text
    assert "Log-rank chi2" in text
