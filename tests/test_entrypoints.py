from __future__ import annotations

import os
from pathlib import Path
import subprocess
import sys

import pytest


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def run_script(script_name: str, working_directory: Path) -> subprocess.CompletedProcess[str]:
    environment = os.environ.copy()
    environment.update(
        {
            "MPLBACKEND": "Agg",
            "PYTHONDONTWRITEBYTECODE": "1",
            "PYTHONUTF8": "1",
        }
    )
    return subprocess.run(
        [sys.executable, "-B", str(PROJECT_ROOT / script_name)],
        cwd=working_directory,
        env=environment,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="strict",
        timeout=60,
        check=False,
    )


def test_main_script(tmp_path: Path) -> None:
    completed = run_script("main.py", tmp_path)

    assert completed.returncode == 0, completed.stderr
    for expected in (
        "-0.46647552",
        "0.42092598",
        "-0.57820294",
        "0.67026677",
    ):
        assert expected in completed.stdout


@pytest.mark.slow
def test_total_energy_script_creates_plot(tmp_path: Path) -> None:
    completed = run_script("scf_total_energy.py", tmp_path)
    output_path = tmp_path / "E_tot_dense_scan.pdf"

    assert completed.returncode == 0, completed.stderr
    assert "-1.1175058707028005" in completed.stdout
    assert output_path.is_file()
    assert output_path.stat().st_size > 1_000
