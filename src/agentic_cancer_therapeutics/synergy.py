"""Drug-combination synergy quantification.

Three published reference models are implemented from their standard
equations, each cited by name in the README:

* **Bliss independence** -- expected combined fractional effect
  ``E_A + E_B - E_A * E_B`` under probabilistic independence of action.
* **Loewe additivity** -- the dose-additivity reference, defined implicitly by
  the combination-index relation ``d_A / D_A(E) + d_B / D_B(E) = 1``, where
  ``D_X(E)`` is the single-agent dose of X producing effect ``E``.
* **Highest Single Agent (HSA)** -- expected effect equal to the larger of the
  two single-agent effects at the same doses.

Single-agent curves are fitted with the four-parameter Hill (logistic)
equation using non-linear least squares.

All dose-response data in this repository is simulated.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
from scipy.optimize import brentq, curve_fit

SynergyModel = Literal["bliss", "loewe", "hsa"]


def hill4(dose: np.ndarray | float, e0: float, emax: float, ec50: float, hill: float) -> np.ndarray:
    """Four-parameter Hill equation.

    ``E(d) = e0 + (emax - e0) / (1 + (ec50 / d) ** hill)``

    Args:
        dose: Concentration(s); ``0`` maps exactly to ``e0``.
        e0: Effect at zero dose (baseline).
        emax: Asymptotic maximum effect.
        ec50: Dose producing half of ``emax - e0``.
        hill: Hill slope.

    Returns:
        Effect(s) on the same scale as ``e0``/``emax``.
    """
    d = np.asarray(dose, dtype=float)
    safe = np.where(d > 0, d, 1.0)
    value = e0 + (emax - e0) / (1.0 + (ec50 / safe) ** hill)
    return np.where(d > 0, value, e0)


@dataclass(frozen=True)
class HillFit:
    """Fitted single-agent dose-response curve.

    Attributes:
        name: Agent label.
        e0: Fitted baseline effect.
        emax: Fitted maximum effect.
        ec50: Fitted half-maximal dose, in the units of the dose vector.
        hill: Fitted Hill slope.
        rmse: Root mean squared error of the fit.
    """

    name: str
    e0: float
    emax: float
    ec50: float
    hill: float
    rmse: float

    def effect(self, dose: np.ndarray | float) -> np.ndarray:
        """Predicted effect at one or more doses."""
        return hill4(dose, self.e0, self.emax, self.ec50, self.hill)

    def dose_for_effect(self, effect: float) -> float:
        """Invert the Hill curve: dose producing ``effect``.

        Returns:
            The required dose, or ``inf`` when the effect is at or beyond the
            fitted asymptote (unreachable by that agent alone).
        """
        span = self.emax - self.e0
        if span <= 0:
            return float("inf")
        frac = (effect - self.e0) / span
        if frac <= 0:
            return 0.0
        if frac >= 1:
            return float("inf")
        return float(self.ec50 * (frac / (1.0 - frac)) ** (1.0 / self.hill))


def fit_hill(doses: np.ndarray, effects: np.ndarray, name: str = "agent") -> HillFit:
    """Fit the four-parameter Hill equation by non-linear least squares.

    Args:
        doses: Non-negative concentrations.
        effects: Observed fractional effects (0 = no effect, 1 = maximal kill).
        name: Label stored on the result.

    Returns:
        A :class:`HillFit`.

    Raises:
        ValueError: If fewer than four points are supplied.
    """
    d = np.asarray(doses, dtype=float)
    e = np.asarray(effects, dtype=float)
    if d.size < 4:
        raise ValueError("at least four dose levels are required to fit 4 parameters")
    positive = d[d > 0]
    ec50_guess = float(np.sqrt(positive.min() * positive.max())) if positive.size else 1.0
    p0 = [float(e.min()), float(max(e.max(), e.min() + 1e-3)), ec50_guess, 1.0]
    bounds = (
        [-0.5, 0.0, positive.min() * 1e-3 if positive.size else 1e-9, 0.1],
        [0.5, 1.5, positive.max() * 1e3 if positive.size else 1e9, 8.0],
    )
    popt, _ = curve_fit(hill4, d, e, p0=p0, bounds=bounds, maxfev=200_000)
    resid = e - hill4(d, *popt)
    return HillFit(name, float(popt[0]), float(popt[1]), float(popt[2]), float(popt[3]),
                   float(np.sqrt(np.mean(resid**2))))


def bliss_expected(effect_a: np.ndarray | float, effect_b: np.ndarray | float) -> np.ndarray:
    """Bliss independence expectation ``Ea + Eb - Ea*Eb`` on fractional effects."""
    a = np.asarray(effect_a, dtype=float)
    b = np.asarray(effect_b, dtype=float)
    return a + b - a * b


def hsa_expected(effect_a: np.ndarray | float, effect_b: np.ndarray | float) -> np.ndarray:
    """Highest Single Agent expectation: the larger single-agent effect."""
    return np.maximum(np.asarray(effect_a, dtype=float), np.asarray(effect_b, dtype=float))


def loewe_expected(fit_a: HillFit, fit_b: HillFit, dose_a: float, dose_b: float) -> float:
    """Loewe additivity expected effect for a dose pair.

    Solves ``d_A / D_A(E) + d_B / D_B(E) = 1`` for ``E`` by bracketed root
    finding. Because ``D_X`` increases with ``E``, the left-hand side decreases
    monotonically in ``E`` and the root is unique on the reachable range.

    Args:
        fit_a: Fitted curve for agent A.
        fit_b: Fitted curve for agent B.
        dose_a: Dose of agent A in the combination.
        dose_b: Dose of agent B in the combination.

    Returns:
        The Loewe-additive expected effect.
    """
    if dose_a <= 0:
        return float(fit_b.effect(dose_b))
    if dose_b <= 0:
        return float(fit_a.effect(dose_a))

    lo = max(fit_a.e0, fit_b.e0)
    hi = min(fit_a.emax, fit_b.emax)
    if hi <= lo:
        return float(lo)

    def gap(effect: float) -> float:
        da = fit_a.dose_for_effect(effect)
        db = fit_b.dose_for_effect(effect)
        if not np.isfinite(da) or not np.isfinite(db):
            return -1.0
        if da <= 0 or db <= 0:
            return 1.0
        return dose_a / da + dose_b / db - 1.0

    eps = 1e-9 * max(1.0, hi - lo)
    low, high = lo + eps, hi - eps
    if gap(low) <= 0:
        return float(low)
    if gap(high) >= 0:
        return float(high)
    return float(brentq(gap, low, high, xtol=1e-12, rtol=1e-12, maxiter=500))


def combination_index(
    fit_a: HillFit, fit_b: HillFit, dose_a: float, dose_b: float, observed_effect: float
) -> float:
    """Loewe combination index at the observed effect.

    ``CI = d_A / D_A(E_obs) + d_B / D_B(E_obs)``; ``CI < 1`` indicates
    synergy, ``CI = 1`` additivity, ``CI > 1`` antagonism.

    Returns:
        The combination index, or ``inf`` if the observed effect exceeds both
        single-agent asymptotes (no additive dose explains it).
    """
    da = fit_a.dose_for_effect(observed_effect)
    db = fit_b.dose_for_effect(observed_effect)
    if not np.isfinite(da) and not np.isfinite(db):
        return float("inf")
    term_a = dose_a / da if np.isfinite(da) and da > 0 else 0.0
    term_b = dose_b / db if np.isfinite(db) and db > 0 else 0.0
    if da == 0.0 or db == 0.0:
        return 0.0
    return float(term_a + term_b)


@dataclass(frozen=True)
class SynergySurface:
    """Excess-over-reference surface for a dose-response matrix.

    Attributes:
        model: Reference model used.
        doses_a: Row doses (agent A).
        doses_b: Column doses (agent B).
        observed: Observed fractional effects.
        expected: Reference effects under ``model``.
        excess: ``observed - expected``; positive = synergy.
        mean_excess: Mean excess over the non-zero dose combinations, scaled to
            percentage points.
    """

    model: SynergyModel
    doses_a: np.ndarray
    doses_b: np.ndarray
    observed: np.ndarray
    expected: np.ndarray
    excess: np.ndarray
    mean_excess: float

    def peak(self) -> tuple[float, float, float]:
        """Return ``(dose_a, dose_b, excess)`` at the strongest synergy point."""
        idx = int(np.argmax(self.excess))
        i, j = np.unravel_index(idx, self.excess.shape)
        return float(self.doses_a[i]), float(self.doses_b[j]), float(self.excess[i, j])


@dataclass(frozen=True)
class DoseResponseMatrix:
    """A checkerboard combination experiment.

    Attributes:
        name_a: Agent A label.
        name_b: Agent B label.
        doses_a: Row dose levels, first element must be 0.
        doses_b: Column dose levels, first element must be 0.
        effects: ``(len(doses_a), len(doses_b))`` fractional effects.
    """

    name_a: str
    name_b: str
    doses_a: np.ndarray
    doses_b: np.ndarray
    effects: np.ndarray

    def single_agent_fits(self) -> tuple[HillFit, HillFit]:
        """Fit Hill curves to the two single-agent edges of the matrix."""
        fit_a = fit_hill(self.doses_a, self.effects[:, 0], self.name_a)
        fit_b = fit_hill(self.doses_b, self.effects[0, :], self.name_b)
        return fit_a, fit_b

    def synergy_surface(self, model: SynergyModel) -> SynergySurface:
        """Compute an excess-over-reference synergy surface.

        Args:
            model: ``"bliss"``, ``"loewe"`` or ``"hsa"``.

        Returns:
            A :class:`SynergySurface`. Cells where either dose is zero are
            exactly zero by construction and are excluded from ``mean_excess``.
        """
        fit_a, fit_b = self.single_agent_fits()
        ea = fit_a.effect(self.doses_a)[:, None]
        eb = fit_b.effect(self.doses_b)[None, :]
        if model == "bliss":
            expected = bliss_expected(np.broadcast_to(ea, self.effects.shape),
                                      np.broadcast_to(eb, self.effects.shape))
        elif model == "hsa":
            expected = hsa_expected(np.broadcast_to(ea, self.effects.shape),
                                    np.broadcast_to(eb, self.effects.shape))
        elif model == "loewe":
            expected = np.empty_like(self.effects)
            for i, da in enumerate(self.doses_a):
                for j, db in enumerate(self.doses_b):
                    expected[i, j] = loewe_expected(fit_a, fit_b, float(da), float(db))
        else:  # pragma: no cover - guarded by Literal typing
            raise ValueError(f"unknown synergy model: {model}")

        excess = self.effects - expected
        mask = np.ones_like(excess, dtype=bool)
        mask[0, :] = False
        mask[:, 0] = False
        return SynergySurface(
            model=model,
            doses_a=np.asarray(self.doses_a, dtype=float),
            doses_b=np.asarray(self.doses_b, dtype=float),
            observed=self.effects,
            expected=expected,
            excess=excess,
            mean_excess=float(np.mean(excess[mask]) * 100.0),
        )


def simulate_dose_matrix(
    name_a: str = "SIM-PARPi",
    name_b: str = "SIM-ATRi",
    seed: int = 20260101,
    interaction: float = 0.22,
    noise_sd: float = 0.015,
) -> DoseResponseMatrix:
    """Generate a simulated checkerboard experiment with known interaction.

    Single-agent effects follow Hill curves; the combination effect is
    generated from the Bliss reference plus a dose-weighted interaction term,
    so the ground-truth direction of the interaction is known to the tests.

    Args:
        name_a: Label for agent A.
        name_b: Label for agent B.
        seed: Seed for the measurement noise.
        interaction: Positive = synergistic, 0 = Bliss-additive, negative =
            antagonistic.
        noise_sd: Standard deviation of additive measurement noise.

    Returns:
        A :class:`DoseResponseMatrix` with fractional effects clipped to [0, 1).
    """
    rng = np.random.default_rng(seed)
    doses_a = np.array([0.0, 0.016, 0.047, 0.14, 0.42, 1.25, 3.75, 11.25])
    doses_b = np.array([0.0, 0.031, 0.094, 0.28, 0.84, 2.53, 7.59])
    ea = hill4(doses_a, 0.0, 0.92, 0.90, 1.30)
    eb = hill4(doses_b, 0.0, 0.78, 1.60, 1.05)
    base = bliss_expected(ea[:, None], eb[None, :])
    weight = (ea[:, None] * eb[None, :]) ** 0.5
    effects = base + interaction * weight * (1.0 - base)
    effects = effects + rng.normal(0.0, noise_sd, size=effects.shape)
    effects[0, 0] = 0.0
    effects[:, 0] = ea
    effects[0, :] = eb
    effects = np.clip(effects, 0.0, 0.999)
    return DoseResponseMatrix(name_a, name_b, doses_a, doses_b, effects)
