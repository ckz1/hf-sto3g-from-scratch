# Contributing

Thank you for considering a contribution. This repository is a small
educational codebase rather than a general-purpose quantum-chemistry package.
Changes should keep the calculations and their limitations easy to inspect.

## Development setup

Create a virtual environment and install the runtime and development
dependencies:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements-dev.txt
```

On POSIX shells, activate the environment with:

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements-dev.txt
```

The repository is not currently packaged for `pip install .`; run commands
from the repository root.

## Checks

Run the same lightweight checks used by continuous integration:

```powershell
python -m compileall -q integral_scf.py integral_scf_class_based.py main.py scf_orbital_energies.py scf_total_energy.py tests
python -m ruff check .
python -m pytest
```

The expected test result includes a strict `xfail` for the known
`R = 100.0 a.u.` dissociation-limit problem. Do not convert that test into a
passing assertion for the current incorrect result.

## Change guidelines

- Keep text files in UTF-8 with LF line endings.
- Avoid unrelated, repository-wide formatting changes to the historical
  scripts.
- Add a numerical regression test and document the tolerance for changes that
  intentionally affect scientific results.
- Do not hide a convergence or reference-data discrepancy by weakening a test.
- Preserve the current command-line entry points unless a migration plan and
  compatibility path are included.
- Treat the three notebooks as exploratory records. Do not assume that all
  saved cells execute cleanly from top to bottom.
- Run plotting scripts with `MPLBACKEND=Agg` in non-interactive environments
  and do not commit regenerated root-level PDF outputs.
- Build the Chinese report with XeLaTeX from
  [`docs/H2_RHF_STO-3G/`](docs/H2_RHF_STO-3G/README.md).

## Documentation and external material

Update both [`README.md`](README.md) and
[`README-zh.md`](README-zh.md) when user-facing commands, paths, or project
limitations change.

Before adding external papers, screenshots, proprietary-program outputs, or
other third-party material, confirm that redistribution is permitted and
record its provenance in the relevant documentation.
