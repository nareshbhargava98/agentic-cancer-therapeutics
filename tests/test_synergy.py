"""Numerical checks for the Hill fit and the three synergy reference models."""

from __future__ import annotations

import math

import numpy as np
import pytest

from agentic_cancer_therapeutics import synergy


def test_hill_curve_anchor_points():
    e0, emax, ec50, h = 0.05, 0.90, 2.0, 1.4
    assert synergy.hill4(0.0, e0, emax, ec50, h) == pytest.approx(e0)
    assert synergy.hill4(ec50, e0, emax, ec50, h) == pytest.approx((e0 + emax) / 2)
    assert synergy.hill4(1e9, e0, emax, ec50, h) == pytest.approx(emax, abs=1e-6)
    doses = np.array([0.1, 0.5, 2.0, 8.0, 32.0])
    values = synergy.hill4(doses, e0, emax, ec50, h)
    assert np.all(np.diff(values) > 0)


def test_fit_hill_recovers_known_parameters():
    doses = np.array([0.0, 0.05, 0.15, 0.45, 1.35, 4.05, 12.15])
    truth = (0.0, 0.85, 1.1, 1.6)
    effects = synergy.hill4(doses, *truth)
    fit = synergy.fit_hill(doses, effects, "probe")
    assert fit.rmse < 1e-6
    assert fit.emax == pytest.approx(truth[1], rel=1e-3)
    assert fit.ec50 == pytest.approx(truth[2], rel=1e-3)
    assert fit.hill == pytest.approx(truth[3], rel=1e-3)


def test_dose_for_effect_inverts_the_curve():
    fit = synergy.HillFit("probe", 0.0, 0.9, 1.5, 1.2, 0.0)
    for dose in (0.2, 1.5, 7.0):
        effect = float(fit.effect(dose))
        assert fit.dose_for_effect(effect) == pytest.approx(dose, rel=1e-8)
    assert fit.dose_for_effect(0.95) == math.inf
    assert fit.dose_for_effect(-0.1) == 0.0


def test_bliss_known_answers_and_bounds():
    assert synergy.bliss_expected(0.5, 0.5) == pytest.approx(0.75)
    assert synergy.bliss_expected(0.0, 0.37) == pytest.approx(0.37)
    assert synergy.bliss_expected(1.0, 0.4) == pytest.approx(1.0)
    a = np.linspace(0, 1, 11)[:, None]
    b = np.linspace(0, 1, 11)[None, :]
    expected = synergy.bliss_expected(a, b)
    assert np.all(expected >= np.maximum(a, b) - 1e-12)
    assert np.all(expected <= 1.0 + 1e-12)
    assert np.allclose(expected, synergy.bliss_expected(b, a).T)


def test_hsa_is_elementwise_maximum():
    a = np.array([0.1, 0.6, 0.3])
    b = np.array([0.4, 0.2, 0.3])
    assert np.allclose(synergy.hsa_expected(a, b), [0.4, 0.6, 0.3])


def test_loewe_sham_combination_is_exactly_additive():
    """A drug combined with itself must return its own single-agent curve."""
    fit = synergy.HillFit("probe", 0.0, 0.9, 1.5, 1.3, 0.0)
    for total in (0.3, 1.5, 6.0):
        expected = synergy.loewe_expected(fit, fit, total / 2, total / 2)
        assert expected == pytest.approx(float(fit.effect(total)), rel=1e-6)
        ci = synergy.combination_index(fit, fit, total / 2, total / 2, expected)
        assert ci == pytest.approx(1.0, rel=1e-6)


def test_loewe_degenerates_to_single_agent_at_zero_dose():
    fit_a = synergy.HillFit("a", 0.0, 0.9, 1.0, 1.0, 0.0)
    fit_b = synergy.HillFit("b", 0.0, 0.7, 2.0, 1.5, 0.0)
    assert synergy.loewe_expected(fit_a, fit_b, 2.0, 0.0) == pytest.approx(float(fit_a.effect(2.0)))
    assert synergy.loewe_expected(fit_a, fit_b, 0.0, 2.0) == pytest.approx(float(fit_b.effect(2.0)))


def test_loewe_is_monotone_and_at_least_hsa_for_equal_slopes():
    fit_a = synergy.HillFit("a", 0.0, 0.9, 1.0, 1.0, 0.0)
    fit_b = synergy.HillFit("b", 0.0, 0.9, 3.0, 1.0, 0.0)
    previous = -1.0
    for dose in (0.1, 0.5, 1.0, 3.0, 9.0):
        value = synergy.loewe_expected(fit_a, fit_b, dose, dose)
        hsa = max(float(fit_a.effect(dose)), float(fit_b.effect(dose)))
        assert value >= hsa - 1e-9
        assert value > previous
        previous = value


def test_combination_index_direction():
    fit_a = synergy.HillFit("a", 0.0, 0.9, 1.0, 1.0, 0.0)
    fit_b = synergy.HillFit("b", 0.0, 0.9, 1.0, 1.0, 0.0)
    additive = synergy.loewe_expected(fit_a, fit_b, 0.5, 0.5)
    assert synergy.combination_index(fit_a, fit_b, 0.5, 0.5, additive + 0.1) < 1.0
    assert synergy.combination_index(fit_a, fit_b, 0.5, 0.5, additive - 0.1) > 1.0


@pytest.mark.parametrize(
    "interaction, low, high",
    [(0.0, -1.5, 1.5), (0.25, 1.0, 12.0), (-0.25, -12.0, -1.0)],
)
def test_bliss_surface_tracks_the_simulated_interaction(interaction, low, high):
    matrix = synergy.simulate_dose_matrix(interaction=interaction, noise_sd=0.0)
    surface = matrix.synergy_surface("bliss")
    assert low <= surface.mean_excess <= high
    assert np.allclose(surface.excess[0, :], 0.0, atol=1e-6)
    assert np.allclose(surface.excess[:, 0], 0.0, atol=1e-6)


def test_model_ordering_on_the_simulated_matrix(matrix):
    bliss = matrix.synergy_surface("bliss")
    loewe = matrix.synergy_surface("loewe")
    hsa = matrix.synergy_surface("hsa")
    # Bliss expectation never falls below HSA, so its excess cannot exceed HSA's.
    assert bliss.mean_excess <= hsa.mean_excess + 1e-9
    assert loewe.expected.shape == matrix.effects.shape
    assert np.all(np.isfinite(loewe.expected))
    assert np.all(loewe.expected >= -1e-9)
    assert np.all(loewe.expected <= 1.0 + 1e-9)


def test_simulated_matrix_is_deterministic_and_well_formed(matrix):
    again = synergy.simulate_dose_matrix()
    assert np.allclose(matrix.effects, again.effects)
    assert matrix.doses_a[0] == 0.0 and matrix.doses_b[0] == 0.0
    assert np.all(matrix.effects >= 0.0) and np.all(matrix.effects < 1.0)
    assert np.all(np.diff(matrix.effects[:, -1]) > -0.05)


def test_fit_hill_requires_enough_points():
    with pytest.raises(ValueError):
        synergy.fit_hill(np.array([0.0, 1.0, 2.0]), np.array([0.0, 0.3, 0.5]))
