<h1 align="center">H₂ RHF/STO-3G from Scratch</h1>

<p align="center">
  <strong>An inspectable, educational implementation of restricted
  Hartree–Fock for the hydrogen molecule.</strong>
</p>

<p align="center">
  <img alt="CI Python 3.9 and 3.14" src="https://img.shields.io/badge/CI%20Python-3.9%20%7C%203.14-3776AB?logo=python&logoColor=white" />
  <img alt="NumPy and SciPy" src="https://img.shields.io/badge/Numerics-NumPy%20%2B%20SciPy-4D77CF" />
  <img alt="pytest" src="https://img.shields.io/badge/Tests-pytest-0A9EDC?logo=pytest&logoColor=white" />
  <img alt="XeLaTeX" src="https://img.shields.io/badge/Docs-XeLaTeX-008080?logo=latex&logoColor=white" />
  <img alt="MIT License" src="https://img.shields.io/badge/License-MIT-2EA44F" />
</p>

<p align="center">
  <strong>English</strong> · <a href="README-zh.md">简体中文</a>
</p>

<p align="center">
  <a href="#why-this-project">Why this project</a> ·
  <a href="#quick-start">Quick start</a> ·
  <a href="#tests-and-development-checks">Tests</a> ·
  <a href="#validation">Validation</a> ·
  <a href="#building-the-report">Report</a>
</p>

This project exposes the small matrices and integral expressions behind a
two-electron self-consistent-field calculation. It is intended for students,
instructors, and readers who want to follow the algorithm from primitive
Gaussian integrals to converged orbital energies.

> [!IMPORTANT]
> The implementation is specialized for the two-atom, two-basis-function
> H₂/STO-3G problem. It is not a general-purpose quantum-chemistry package.

---

## Why this project

| Project characteristic | What it provides |
| --- | --- |
| **Transparent numerics** | Small matrices and direct formulas that can be inspected step by step |
| **Narrow, honest scope** | A focused two-electron RHF example without claiming general molecular support |
| **Reproducible context** | Scripts, notebooks, a Chinese theory report, reference values, and Gaussian comparison material |
| **Engineering guardrails** | Regression tests, static checks, CI configuration, UTF-8/LF rules, and explicit known failures |

## Implemented functionality

- Normalized primitive Gaussian overlap, kinetic-energy,
  nuclear-attraction, and two-electron integrals.
- Contracted STO-3G overlap, core-Hamiltonian, and electron-repulsion tensors.
- Symmetric orthogonalization, density and Fock matrix construction, and an
  iterative Roothaan–Hall solver.
- Orbital-energy and total-energy scans over H–H bond length.
- Exploratory Jupyter notebooks, a Chinese LaTeX report, and committed
  reference/validation material.
- Automated regression, entry-point, notebook-structure, and document-asset
  tests.

## Calculation flow

```mermaid
flowchart LR
    A["H₂ geometry<br/>STO-3G basis"] --> B["One- and two-electron integrals"]
    B --> C["S, H_core, and TEI"]
    C --> D["Build and transform the Fock matrix"]
    D --> E["Solve the Roothaan–Hall equations"]
    E --> F["Update density and G matrices"]
    F --> G{"max |Δε| ≤ 10⁻⁶?"}
    G -- "No" --> D
    G -- "Yes" --> H["Converged SCF state"]
    H --> I["Orbital energies"]
    H --> J["Electronic energy + nuclear repulsion"]
    J --> K["Optional total-energy scan"]
```

## Technology and project model

- Python with NumPy and SciPy for the core calculation.
- Matplotlib for the total-energy plot.
- Jupyter for the exploratory notebooks.
- XeLaTeX, `ctex`, and BibTeX for the Chinese report.
- pytest and Ruff for development checks.
- GitHub Actions for Python continuous integration.

The repository is a collection of directly executable scripts, not an
installable Python package. `requirements.txt` is the current pip dependency
list; versions are not locked. Notebook metadata records Python 3.9.1/3.9.2,
and CI is configured for Python 3.9 and 3.14. A broader supported-version range
has not been established.

Gaussian 09 is represented only by existing validation material. It is not
required to run the Python implementation or its automated tests.

---

## Installation

Run commands from the repository root.

Windows PowerShell:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

POSIX shell:

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
```

## Quick start

```powershell
python .\main.py
```

`main.py` calls the core implementation at H–H bond lengths of `2.0` and
`1.4 a.u.`. A current run prints:

```text
[[-0.46647552  0.        ]
 [ 0.          0.42092598]]
[[-0.57820294  0.        ]
 [ 0.          0.67026677]]
```

The last displayed digits can vary slightly with the numerical environment.

## Other workflows

Orbital-energy scan:

```powershell
python .\scf_orbital_energies.py
```

The script first evaluates `R = 1.3459 a.u.` and then prints orbital energies
for the 16 bond lengths in the committed reference grid.

Total-energy scan and plot:

```powershell
python .\scf_total_energy.py
```

The script prints the total energy at `R = 1.3459 a.u.`, scans a denser grid,
writes `E_tot_dense_scan.pdf` to the process working directory, and calls
Matplotlib's interactive display. In a headless PowerShell session:

```powershell
$env:MPLBACKEND = "Agg"
python .\scf_total_energy.py
```

Open the notebooks with:

```powershell
jupyter notebook .\notebooks
```

See the [notebook status and execution notes](notebooks/README.md) before using
**Run All**.

---

## Tests and development checks

Install the development dependencies:

```powershell
python -m pip install -r requirements-dev.txt
```

Run the checks:

```powershell
python -m compileall -q integral_scf.py integral_scf_class_based.py main.py scf_orbital_energies.py scf_total_energy.py tests
python -m ruff check .
python -m pytest
```

The test suite intentionally contains one strict expected failure for
`R = 100.0 a.u.`. This records a known numerical defect; it is not a passing
validation result. The CI workflow performs the Python checks but does not
execute every notebook or install a full TeX distribution.

## Validation

[`validation/`](validation/README.md) contains a 16-point orbital-energy CSV,
Gaussian inputs, the available Gaussian 09 Rev. E.01 optimization output,
formatted checkpoint data, screenshots, and manual comparison notes.

Verified properties recorded by the tests and existing material include:

- the integral matrices have the expected shapes and permutation symmetries;
- the `R = 1.4` and `2.0 a.u.` orbital energies reproduce the current baseline;
- the first 15 rows agree with the four-decimal reference values within
  `5.5 × 10⁻⁵ Hartree`;
- the Gaussian optimization log records an equilibrium distance of `0.7122 Å`
  (about `1.3459 a.u.`) and an RHF/STO-3G total energy of
  `−1.11750588516 Hartree`.

At `R = 100.0 a.u.`, the current SCF result differs substantially from the
reference values.

## Building the report

The report contains Chinese text and should be built with XeLaTeX. Run:

```powershell
Set-Location .\docs\H2_RHF_STO-3G
latexmk -xelatex main.tex
```

The command writes the generated, Git-ignored PDF to
`docs/H2_RHF_STO-3G/main.pdf`. The current source builds to 16 pages in the
tested TeX Live environment, with documented non-fatal warnings. See the
[report build and reproducibility notes](docs/H2_RHF_STO-3G/README.md).

---

## Repository layout

```text
.
├─ .github/workflows/ci.yml       # Python CI
├─ tests/                         # Regression and smoke tests
├─ notebooks/                     # Exploratory computational notebooks
├─ docs/
│  ├─ H2_RHF_STO-3G/             # Chinese LaTeX report and figures
│  └─ references/                 # Reference document retained for review
├─ validation/                    # Reference CSV and Gaussian material
├─ integral_scf.py                # Core integral and SCF implementation
├─ main.py                        # Minimal two-geometry example
├─ integral_scf_class_based.py    # Verbose class-based alternative
├─ scf_orbital_energies.py       # Orbital-energy scan
├─ scf_total_energy.py            # Total-energy scan and plotting
├─ pyproject.toml                 # pytest and Ruff configuration
├─ requirements.txt              # Runtime/notebook dependencies
├─ requirements-dev.txt          # Development checks
├─ CONTRIBUTING.md
├─ LICENSE.txt
├─ README.md
└─ README-zh.md
```

The root-level Python files remain in place because the entry points,
same-directory imports, documentation, and historical scripts depend on their
current locations. A `src/` migration should only be attempted together with a
separate compatibility and import-side-effect refactor.

---

## Known limitations

- The SCF loop has no maximum iteration count, damping/DIIS, or density- and
  total-energy-based convergence criteria.
- At `R = 100.0 a.u.`, degeneracy, orbital occupation, and the current
  convergence criterion produce an incorrect result.
- `main.py`, `integral_scf_class_based.py`, `scf_orbital_energies.py`, and
  `scf_total_energy.py` execute work at module import time. The total-energy
  module also writes a plot.
- Integral and SCF code is duplicated across several historical scripts. Some
  class-based variants use module-global basis and coordinate arrays inside
  two-electron integral evaluation.
- The implementation is hard-coded around two hydrogen atoms, two contracted
  basis functions, three primitives per contraction, and one occupied spatial
  orbital.
- The notebooks preserve incomplete cells, non-linear execution order, and
  historical error output.
- Code listings embedded in the report are historical copies and are not
  synchronized automatically with the root-level Python files.
- Dependencies are unpinned, and no distributable Python package or lock file
  is provided.

## Contributing

See [`CONTRIBUTING.md`](CONTRIBUTING.md) for setup, checks, numerical-change
requirements, and documentation rules.

---

## License and publication review

The repository contains an [MIT license](LICENSE.txt). That license does not
override rights in third-party reference documents, screenshots, or
proprietary-program output.
