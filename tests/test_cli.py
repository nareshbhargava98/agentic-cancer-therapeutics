"""End-to-end checks for the console-script interface."""

from __future__ import annotations

import pytest

from agentic_cancer_therapeutics import cli


@pytest.mark.parametrize("section", ["all", "lethality", "synergy", "stratify"])
def test_cli_sections_run_and_print(section, capsys):
    assert cli.main([section, "--top-n", "3"]) == 0
    out = capsys.readouterr().out
    assert len(out.splitlines()) > 3


def test_cli_writes_a_report_file(tmp_path, capsys):
    target = tmp_path / "nested" / "report.txt"
    assert cli.main(["stratify", "--out", str(target)]) == 0
    capsys.readouterr()
    text = target.read_text(encoding="utf-8")
    assert "Mann-Whitney" in text and "Log-rank" in text


def test_cli_regenerates_data_into_a_chosen_directory(tmp_path, capsys):
    assert cli.main(["regenerate", "--data-dir", str(tmp_path)]) == 0
    capsys.readouterr()
    for name in ("gene_effect.csv", "mutations.csv", "cohort.csv"):
        assert (tmp_path / name).exists()


def test_cli_rejects_unknown_sections():
    with pytest.raises(SystemExit):
        cli.main(["not-a-section"])
