"""Command-line interface producing a readable analysis report."""

from __future__ import annotations

import argparse
from pathlib import Path

from . import datagen, report


def build_parser() -> argparse.ArgumentParser:
    """Construct the argument parser for the ``act-report`` console script."""
    parser = argparse.ArgumentParser(
        prog="act-report",
        description=(
            "Simulated oncology target and combination-therapy analysis. "
            "Research and educational use only; not for clinical decisions."
        ),
    )
    parser.add_argument(
        "section",
        nargs="?",
        default="all",
        choices=["all", "lethality", "synergy", "stratify", "regenerate"],
        help="Analysis section to run (default: all).",
    )
    parser.add_argument("--data-dir", type=Path, default=None, help="Directory of simulated CSVs.")
    parser.add_argument("--top-n", type=int, default=8, help="Candidate pairs to display.")
    parser.add_argument("--out", type=Path, default=None, help="Optional path to also write the report.")
    return parser


def main(argv: list[str] | None = None) -> int:
    """Entry point. Returns a process exit code."""
    args = build_parser().parse_args(argv)
    if args.section == "regenerate":
        target = args.data_dir or Path(datagen.__file__).resolve().parents[2] / "data"
        written = datagen.write_csvs(target)
        print("regenerated simulated data:")
        for path in written:
            print(f"  {path}")
        return 0

    if args.section == "all":
        text = report.build_report(args.data_dir, args.top_n)
    elif args.section == "lethality":
        text = report.synthetic_lethality_section(args.data_dir, args.top_n)
    elif args.section == "synergy":
        text = report.synergy_section()
    else:
        text = report.stratification_section(args.data_dir)

    print(text)
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(text, encoding="utf-8")
        print(f"[written] {args.out}")
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
