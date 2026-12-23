"""Plain-text report assembly for the three analysis modules."""

from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path

from . import datasets, stratification, synergy, synthetic_lethality

DISCLAIMER = (
    "DISCLAIMER: simulated data, research and educational use only. "
    "Not validated for clinical, diagnostic or regulatory use."
)


def _rule(title: str) -> str:
    return f"\n{title}\n{'-' * len(title)}"


def synthetic_lethality_section(data_dir: Path | str | None = None, top_n: int = 8) -> str:
    """Render the ranked synthetic-lethality candidate table."""
    screen = datasets.load_screen(data_dir)
    ranked = synthetic_lethality.rank_candidates(screen, top_n=top_n)
    lines = [_rule("1. Synthetic lethality candidates (simulated screen)")]
    lines.append(
        f"genes={len(screen.genes)}  cell_lines={len(screen.cell_lines)}  "
        f"ordered pairs scored={len(synthetic_lethality.rank_candidates(screen))}"
    )
    lines.append(
        f"{'driver':<12}{'dependency':<13}{'r_coess':>9}{'p_excl':>11}"
        f"{'dEffect':>9}{'p_MWU':>11}{'n_alt':>7}{'score':>9}"
    )
    for s in ranked:
        lines.append(
            f"{s.driver:<12}{s.dependency:<13}{s.coessentiality_r:>9.3f}"
            f"{s.exclusivity_p:>11.2e}{s.delta_dependency:>9.3f}"
            f"{s.mannwhitney_p:>11.2e}{s.n_altered:>7d}{s.composite_score:>9.2f}"
        )
    return "\n".join(lines)


def synergy_section() -> str:
    """Render Bliss, Loewe and HSA summaries for the simulated checkerboard."""
    matrix = synergy.simulate_dose_matrix()
    fit_a, fit_b = matrix.single_agent_fits()
    lines = [_rule("2. Combination synergy (simulated checkerboard)")]
    lines.append(f"matrix: {matrix.name_a} x {matrix.name_b}  shape={matrix.effects.shape}")
    for fit in (fit_a, fit_b):
        lines.append(
            f"  Hill fit {fit.name:<10} E0={fit.e0:+.3f} Emax={fit.emax:.3f} "
            f"EC50={fit.ec50:.3f} h={fit.hill:.2f} rmse={fit.rmse:.4f}"
        )
    lines.append(f"{'model':<8}{'mean excess %':>15}{'peak dose A':>14}{'peak dose B':>14}{'peak excess':>13}")
    for model in ("bliss", "loewe", "hsa"):
        surface = matrix.synergy_surface(model)
        da, db, excess = surface.peak()
        lines.append(
            f"{model:<8}{surface.mean_excess:>15.2f}{da:>14.3f}{db:>14.3f}{excess:>13.3f}"
        )

    i, j = matrix.effects.shape[0] - 2, matrix.effects.shape[1] - 2
    ci = synergy.combination_index(
        fit_a, fit_b, float(matrix.doses_a[i]), float(matrix.doses_b[j]),
        float(matrix.effects[i, j]),
    )
    lines.append(
        f"Loewe combination index at ({matrix.doses_a[i]:.3f}, {matrix.doses_b[j]:.3f}) "
        f"with observed effect {matrix.effects[i, j]:.3f}: CI={ci:.3f} "
        f"({'synergy' if ci < 1 else 'additive or antagonistic'})"
    )
    return "\n".join(lines)


def stratification_section(data_dir: Path | str | None = None) -> str:
    """Render the biomarker stratification comparison."""
    cohort = datasets.load_cohort(data_dir)
    result = stratification.stratify(cohort)
    lines = [_rule("3. Biomarker stratification (simulated cohort)")]
    lines.append(f"subjects={len(cohort)}")
    lines.append(
        f"{'stratum':<22}{'n':>5}{'median resp %':>15}{'resp rate':>11}"
        f"{'median t (mo)':>15}{'events':>8}"
    )
    for group in (result.positive, result.negative):
        lines.append(
            f"{group.label:<22}{group.n:>5d}{group.median_response:>15.2f}"
            f"{group.responder_rate:>11.3f}{group.median_time:>15.2f}{group.events:>8d}"
        )
    lines.append(
        f"Mann-Whitney U={result.mannwhitney_u:.1f}  p={result.mannwhitney_p:.3e}  "
        f"rank-biserial={result.rank_biserial:+.3f}"
    )
    lines.append(
        f"Log-rank chi2={result.logrank_chi2:.2f}  p={result.logrank_p:.3e}  "
        f"hazard ratio (pos/neg)={result.hazard_ratio:.3f}"
    )
    return "\n".join(lines)


def build_report(data_dir: Path | str | None = None, top_n: int = 8) -> str:
    """Assemble the full text report."""
    stamp = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    header = [
        "=" * 78,
        "agentic-cancer-therapeutics -- target and combination analysis report",
        f"generated {stamp}",
        DISCLAIMER,
        "=" * 78,
    ]
    body = [
        synthetic_lethality_section(data_dir, top_n),
        synergy_section(),
        stratification_section(data_dir),
    ]
    return "\n".join(header) + "\n" + "\n".join(body) + "\n\n" + DISCLAIMER + "\n"
