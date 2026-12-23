"""Regenerate the simulated CSV tables under ``data/`` from the master seed."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from agentic_cancer_therapeutics.datagen import write_csvs  # noqa: E402


def main() -> int:
    for path in write_csvs(ROOT / "data"):
        print(f"wrote {path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
