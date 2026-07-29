from __future__ import annotations

import json
from pathlib import Path
import re

import pytest


PROJECT_ROOT = Path(__file__).resolve().parents[1]
REPORT_DIRECTORY = PROJECT_ROOT / "docs" / "H2_RHF_STO-3G"


def active_latex_source() -> str:
    source = (REPORT_DIRECTORY / "main.tex").read_text(encoding="utf-8")
    return "\n".join(line.split("%", 1)[0] for line in source.splitlines())


def test_latex_local_dependencies_exist() -> None:
    source = active_latex_source()
    graphics = re.findall(
        r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", source
    )

    assert graphics
    assert (REPORT_DIRECTORY / "ref.bib").is_file()
    missing = [
        path for path in graphics if not (REPORT_DIRECTORY / path).is_file()
    ]
    assert not missing


@pytest.mark.parametrize(
    "notebook_path", sorted((PROJECT_ROOT / "notebooks").glob("*.ipynb"))
)
def test_notebook_is_valid_json(notebook_path: Path) -> None:
    notebook = json.loads(notebook_path.read_text(encoding="utf-8"))

    assert notebook["nbformat"] >= 4
    assert isinstance(notebook["cells"], list)
    assert notebook["cells"]


@pytest.mark.parametrize(
    "document",
    [
        PROJECT_ROOT / "README.md",
        PROJECT_ROOT / "README-zh.md",
        PROJECT_ROOT / "CONTRIBUTING.md",
        PROJECT_ROOT / "notebooks" / "README.md",
        PROJECT_ROOT / "validation" / "README.md",
        REPORT_DIRECTORY / "README.md",
    ],
)
def test_markdown_local_links_exist(document: Path) -> None:
    content = document.read_text(encoding="utf-8")
    targets = re.findall(r"\[[^\]]+\]\(([^)]+)\)", content)
    targets.extend(re.findall(r"""href=["']([^"']+)["']""", content))
    missing: list[str] = []

    for target in targets:
        target_without_fragment = target.split("#", 1)[0]
        if (
            not target_without_fragment
            or "://" in target_without_fragment
            or target_without_fragment.startswith("mailto:")
        ):
            continue
        if not (document.parent / target_without_fragment).resolve().exists():
            missing.append(target)

    assert not missing
