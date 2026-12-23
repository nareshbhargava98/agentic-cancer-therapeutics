"""Loaders for the simulated CSV tables bundled under ``data/``.

Only the standard library and NumPy are used so the package runs without
pandas. If pandas happens to be installed, :func:`to_dataframe` can convert a
loaded table, but no code path depends on it.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

DEFAULT_DATA_DIR = Path(__file__).resolve().parents[2] / "data"


@dataclass(frozen=True)
class ScreenData:
    """A loss-of-function screen.

    Attributes:
        genes: Row labels.
        cell_lines: Column labels.
        gene_effect: ``(genes, lines)`` fitness scores, negative = depleted.
        mutations: ``(genes, lines)`` binary damaging-alteration calls.
    """

    genes: list[str]
    cell_lines: list[str]
    gene_effect: np.ndarray
    mutations: np.ndarray

    def row(self, gene: str, matrix: str = "gene_effect") -> np.ndarray:
        """Return one gene's profile from ``gene_effect`` or ``mutations``."""
        data = getattr(self, matrix)
        return data[self.genes.index(gene)]


@dataclass(frozen=True)
class CohortData:
    """A virtual, fully simulated trial cohort.

    Attributes:
        subject_id: Synthetic subject identifiers.
        biomarker: 1 = biomarker positive, 0 = negative.
        arm: Treatment arm label.
        response_pct: Percent change in target lesion (negative = shrinkage).
        time_months: Observed time to progression or censoring.
        event: 1 = progression observed, 0 = right censored.
    """

    subject_id: list[str]
    biomarker: np.ndarray
    arm: np.ndarray
    response_pct: np.ndarray
    time_months: np.ndarray
    event: np.ndarray

    def __len__(self) -> int:
        return len(self.subject_id)


def _read_matrix(path: Path) -> tuple[list[str], list[str], np.ndarray]:
    with path.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh))
    header = rows[0][1:]
    labels = [r[0] for r in rows[1:]]
    values = np.array([[float(v) for v in r[1:]] for r in rows[1:]], dtype=float)
    return labels, header, values


def load_screen(data_dir: Path | str | None = None) -> ScreenData:
    """Load the simulated screen matrices.

    Args:
        data_dir: Directory holding ``gene_effect.csv`` and ``mutations.csv``.

    Raises:
        FileNotFoundError: If the tables are missing; regenerate them with
            ``python scripts/generate_data.py``.
    """
    directory = Path(data_dir) if data_dir else DEFAULT_DATA_DIR
    effect_path = directory / "gene_effect.csv"
    mut_path = directory / "mutations.csv"
    if not effect_path.exists() or not mut_path.exists():
        raise FileNotFoundError(
            f"Simulated screen not found in {directory}. "
            "Run 'python scripts/generate_data.py' to regenerate it."
        )
    genes, lines, effect = _read_matrix(effect_path)
    mgenes, mlines, mutations = _read_matrix(mut_path)
    if genes != mgenes or lines != mlines:
        raise ValueError("gene_effect.csv and mutations.csv are not aligned")
    return ScreenData(genes, lines, effect, mutations.astype(int))


def load_cohort(data_dir: Path | str | None = None) -> CohortData:
    """Load the simulated biomarker cohort table."""
    directory = Path(data_dir) if data_dir else DEFAULT_DATA_DIR
    path = directory / "cohort.csv"
    if not path.exists():
        raise FileNotFoundError(
            f"Simulated cohort not found at {path}. "
            "Run 'python scripts/generate_data.py' to regenerate it."
        )
    with path.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    return CohortData(
        subject_id=[r["subject_id"] for r in rows],
        biomarker=np.array([int(r["biomarker"]) for r in rows], dtype=int),
        arm=np.array([r["arm"] for r in rows]),
        response_pct=np.array([float(r["response_pct"]) for r in rows], dtype=float),
        time_months=np.array([float(r["time_months"]) for r in rows], dtype=float),
        event=np.array([int(r["event"]) for r in rows], dtype=int),
    )


def to_dataframe(records: list[dict[str, Any]]) -> Any:
    """Convert records to a pandas DataFrame when pandas is available.

    Returns the input list unchanged if pandas is not installed, so callers can
    always use the return value for display without a hard dependency.
    """
    try:
        import pandas as pd
    except ModuleNotFoundError:
        return records
    return pd.DataFrame.from_records(records)
