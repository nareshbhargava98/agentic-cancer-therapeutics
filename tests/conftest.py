"""Shared pytest fixtures."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from agentic_cancer_therapeutics import datasets, synergy  # noqa: E402


@pytest.fixture(scope="session")
def screen():
    return datasets.load_screen(ROOT / "data")


@pytest.fixture(scope="session")
def cohort():
    return datasets.load_cohort(ROOT / "data")


@pytest.fixture(scope="session")
def matrix():
    return synergy.simulate_dose_matrix()
