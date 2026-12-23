"""Seeded generator for the simulated datasets bundled with this repository.

Everything produced here is synthetic. No real cell line, patient, or
pharmacovigilance record is used, redistributed, or implied.

The generator builds three tables:

1. ``gene_effect.csv``  -- continuous loss-of-function fitness scores
   (negative = depletion/essentiality) for ``genes x cell lines``.
2. ``mutations.csv``    -- binary damaging-alteration calls for the same grid.
3. ``cohort.csv``       -- a virtual trial cohort with a binary biomarker,
   a continuous response readout and a right-censored time-to-event readout.

Running ``python scripts/generate_data.py`` reproduces the committed files
byte-for-byte from the master seed.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

MASTER_SEED = 20260101

#: Simulated gene panel grouped into functional modules.
GENE_MODULES: dict[str, tuple[str, ...]] = {
    "dna_damage_response": ("SIMBRCA1", "SIMBRCA2", "SIMPARP1", "SIMATM", "SIMATR", "SIMCHK1"),
    "chromatin": ("SIMARID1A", "SIMARID1B", "SIMSMARCA2", "SIMSMARCA4", "SIMEZH2"),
    "mapk": ("SIMKRAS", "SIMNRAS", "SIMBRAF", "SIMMEK1", "SIMERK2", "SIMSHP2"),
    "pi3k": ("SIMPIK3CA", "SIMPTEN", "SIMAKT1", "SIMMTOR"),
    "housekeeping": ("SIMRPL5", "SIMPOLR2A", "SIMEIF4A3"),
}

#: Designed synthetic-lethal partners: (driver_loss, dependency).
#: These are invented relationships used to give the simulated screen a known
#: ground truth that the scoring code is expected to recover.
DESIGNED_SL_PAIRS: tuple[tuple[str, str], ...] = (
    ("SIMBRCA1", "SIMPARP1"),
    ("SIMARID1A", "SIMARID1B"),
    ("SIMSMARCA4", "SIMSMARCA2"),
    ("SIMPTEN", "SIMMTOR"),
)


@dataclass(frozen=True)
class SimulationConfig:
    """Parameters controlling the simulated screen and cohort.

    Attributes:
        seed: Master seed; every draw is derived from it deterministically.
        n_cell_lines: Number of simulated cell lines in the screen.
        n_patients: Number of virtual subjects in the stratification cohort.
        driver_frequency: Per-gene probability of a damaging alteration.
        sl_effect: Extra depletion applied to a dependency when its designed
            partner is altered (more negative = stronger selective killing).
        noise_sd: Standard deviation of measurement noise on fitness scores.
    """

    seed: int = MASTER_SEED
    n_cell_lines: int = 72
    n_patients: int = 180
    driver_frequency: float = 0.28
    sl_effect: float = -0.85
    noise_sd: float = 0.18
    genes: tuple[str, ...] = field(
        default_factory=lambda: tuple(g for mod in GENE_MODULES.values() for g in mod)
    )


def _module_of(gene: str) -> str:
    for module, members in GENE_MODULES.items():
        if gene in members:
            return module
    raise KeyError(gene)


def simulate_screen(config: SimulationConfig | None = None) -> dict[str, object]:
    """Simulate a loss-of-function screen with embedded synthetic lethality.

    The mutation layer is drawn so that genes inside the same functional module
    are mutually exclusive more often than chance, mimicking the exclusivity
    pattern seen in real driver landscapes. The fitness layer gives each gene a
    baseline effect plus a conditional effect that only appears in lines where
    its designed partner is altered.

    Args:
        config: Simulation parameters; defaults to :class:`SimulationConfig`.

    Returns:
        Dictionary with ``genes``, ``cell_lines``, ``gene_effect`` (genes x
        lines float array) and ``mutations`` (genes x lines 0/1 int array).
    """
    cfg = config or SimulationConfig()
    rng = np.random.default_rng(cfg.seed)
    genes = list(cfg.genes)
    n_g, n_c = len(genes), cfg.n_cell_lines
    cell_lines = [f"SIMCL{i:03d}" for i in range(n_c)]
    index = {g: i for i, g in enumerate(genes)}

    mutations = np.zeros((n_g, n_c), dtype=int)
    for module, members in GENE_MODULES.items():
        if module == "housekeeping":
            continue
        for c in range(n_c):
            # One module member is altered at most, with the module itself
            # altered at a module-level rate: this creates exclusivity.
            if rng.random() < cfg.driver_frequency * 2.0:
                pick = members[rng.integers(0, len(members))]
                mutations[index[pick], c] = 1

    baseline = np.where(
        np.array([_module_of(g) == "housekeeping" for g in genes]),
        rng.normal(-1.6, 0.12, size=n_g),
        rng.normal(-0.12, 0.22, size=n_g),
    )
    gene_effect = baseline[:, None] + rng.normal(0.0, cfg.noise_sd, size=(n_g, n_c))

    # Shared "line fitness" component so that co-essentiality correlations are
    # not purely driven by the designed pairs.
    line_factor = rng.normal(0.0, 0.10, size=n_c)
    gene_effect += line_factor[None, :]

    for driver, dependency in DESIGNED_SL_PAIRS:
        altered = mutations[index[driver]] == 1
        gene_effect[index[dependency], altered] += cfg.sl_effect
        # Partner genes also co-vary across lines (shared complex membership).
        shared = rng.normal(0.0, 0.25, size=n_c)
        gene_effect[index[driver]] += shared
        gene_effect[index[dependency]] += shared

    return {
        "genes": genes,
        "cell_lines": cell_lines,
        "gene_effect": gene_effect,
        "mutations": mutations,
    }


def simulate_cohort(config: SimulationConfig | None = None) -> dict[str, object]:
    """Simulate a biomarker-stratified virtual cohort.

    Biomarker-positive subjects are drawn with a larger mean tumour shrinkage
    and a longer time-to-progression. Censoring is administrative (end of the
    simulated follow-up window).

    Returns:
        Dictionary with ``subject_id``, ``biomarker`` (0/1), ``arm``,
        ``response_pct`` (percent change in target lesion, negative = shrinkage),
        ``time_months`` and ``event`` (1 = progression, 0 = censored).
    """
    cfg = config or SimulationConfig()
    rng = np.random.default_rng(cfg.seed + 7)
    n = cfg.n_patients
    biomarker = (rng.random(n) < 0.42).astype(int)
    arm = np.where(rng.random(n) < 0.5, "combination", "monotherapy")

    response = np.where(
        biomarker == 1,
        rng.normal(-38.0, 16.0, size=n),
        rng.normal(-9.0, 18.0, size=n),
    )
    response += np.where(arm == "combination", -6.0, 0.0)
    response = np.clip(response, -100.0, 120.0)

    # Exponential time-to-progression with biomarker-dependent hazard.
    hazard = np.where(biomarker == 1, 1.0 / 14.0, 1.0 / 6.5)
    hazard *= np.where(arm == "combination", 0.85, 1.0)
    raw_time = rng.exponential(1.0 / hazard)
    horizon = 24.0
    event = (raw_time <= horizon).astype(int)
    time_months = np.minimum(raw_time, horizon)

    return {
        "subject_id": [f"SIMPT{i:04d}" for i in range(n)],
        "biomarker": biomarker,
        "arm": arm,
        "response_pct": response,
        "time_months": time_months,
        "event": event,
    }


def write_csvs(out_dir: Path, config: SimulationConfig | None = None) -> list[Path]:
    """Write the simulated screen and cohort to CSV files.

    Args:
        out_dir: Destination directory, created if missing.
        config: Simulation parameters.

    Returns:
        The list of written paths.
    """
    cfg = config or SimulationConfig()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    screen = simulate_screen(cfg)
    cohort = simulate_cohort(cfg)
    written: list[Path] = []

    for name, matrix, fmt in (
        ("gene_effect.csv", screen["gene_effect"], "{:.4f}"),
        ("mutations.csv", screen["mutations"], "{:d}"),
    ):
        path = out_dir / name
        with path.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow(["gene", *screen["cell_lines"]])
            for gene, row in zip(screen["genes"], matrix, strict=True):
                writer.writerow([gene, *(fmt.format(v) for v in row)])
        written.append(path)

    path = out_dir / "cohort.csv"
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["subject_id", "biomarker", "arm", "response_pct", "time_months", "event"])
        for i, sid in enumerate(cohort["subject_id"]):
            writer.writerow(
                [
                    sid,
                    int(cohort["biomarker"][i]),
                    cohort["arm"][i],
                    f"{cohort['response_pct'][i]:.3f}",
                    f"{cohort['time_months'][i]:.3f}",
                    int(cohort["event"][i]),
                ]
            )
    written.append(path)
    return written
