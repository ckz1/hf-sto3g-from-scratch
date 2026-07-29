# H₂ RHF / STO-3G from scratch

[简体中文](README.md) | English

This is an educational, from-scratch restricted closed-shell Hartree–Fock
(RHF) implementation for H₂ in the STO-3G basis. It includes Python
implementations of one- and two-electron integrals, the Roothaan equations,
and the SCF iteration, together with bond-length scans, exploratory Jupyter
notebooks, a Chinese LaTeX report, and validation material based on Szabo's
textbook and Gaussian 09.

The current implementation is specialized for the two-electron,
two-basis-function H₂/STO-3G problem. It is not a general-purpose
quantum-chemistry package.

## Scope

- Evaluate overlap, kinetic-energy, nuclear-attraction, and two-electron
  integrals.
- Build the overlap, core-Hamiltonian, density, and Fock matrices.
- Solve the Roothaan–Hall equations through an SCF iteration.
- Scan orbital and total energies over different H–H bond lengths.
- Preserve theoretical derivations, plots, and exploratory calculations in
  notebooks.
- Build a Chinese LaTeX report that documents the theory, implementation, and
  validation.
- Preserve Gaussian 09 inputs, available outputs, reference data, and manual
  comparison material.

## Technology

- Python, NumPy, SciPy, and Matplotlib
- Jupyter Notebook
- XeLaTeX, `ctex`, and BibTeX
- Gaussian 09 for the existing validation material only; it is not required to
  run the Python code

The notebook metadata records Python 3.9.1/3.9.2, but the project does not
currently declare or systematically test a supported Python version range.
`requirements.txt` lists the direct dependencies without version pins.

## Repository layout

```text
.
├─ .gitignore
├─ README.md
├─ README.en.md
├─ requirements.txt
├─ main.py
├─ integral_scf.py
├─ integral_scf_class_based.py
├─ scf_orbital_energies.py
├─ scf_total_energy.py
├─ notebooks/
│  ├─ compare_reference_orbital_energies.ipynb
│  ├─ electron_integral_hf_scf.ipynb
│  └─ electron_integral_hf_scf_comparison.ipynb
├─ docs/
│  ├─ H2_RHF_STO-3G/
│  │  ├─ main.tex
│  │  ├─ ref.bib
│  │  └─ figures/
│  └─ references/
│     └─ szabo_appendix_a_1s_primitive_gaussian_integrals.pdf
├─ validation/
│  ├─ h2_sto3g_orbital_energies.csv
│  ├─ H2_OPT_STO_3G.gjf
│  ├─ H2_OPT_STO_3G.log
│  ├─ H2_OPT_STO_3G.fchk
│  ├─ H2_ENE_STO_3G.gjf
│  └─ images and manual comparison notes
└─ .vscode/
   └─ settings.json
```

Key files:

| Path | Purpose |
| --- | --- |
| `integral_scf.py` | Core integral and SCF implementation used by `main.py` |
| `main.py` | Minimal demonstration at bond lengths of 2.0 and 1.4 a.u. |
| `integral_scf_class_based.py` | Verbose class-based alternative that prints intermediate matrices |
| `scf_orbital_energies.py` | Orbital-energy scan over the reference bond-length grid |
| `scf_total_energy.py` | Total-energy scan and potential-energy curve generation |
| `notebooks/` | Exploratory derivations, plots, and computational snapshots |
| `docs/` | Chinese report, report figures, and textbook reference material |
| `validation/` | Gaussian material, reference CSV, screenshots, and manual comparison notes |

## Installation

On Windows PowerShell:

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

## Usage

### Minimal example

```powershell
python .\main.py
```

This command calls `integral_scf.py` and prints orbital energies at H–H bond
lengths of 2.0 and 1.4 a.u.

### Orbital-energy scan

```powershell
python .\scf_orbital_energies.py
```

The script first evaluates `R = 1.3459 a.u.` and then prints orbital energies
for 16 reference bond lengths from 0.6 to 100.0 a.u. It currently has no
command-line options.

### Total-energy scan

```powershell
python .\scf_total_energy.py
```

The script evaluates the total energy at `R = 1.3459 a.u.` and scans a
bond-length grid to generate a potential-energy curve. It writes
`E_tot_dense_scan.pdf` to the process's current working directory and then
opens a Matplotlib window. It does not automatically write the PDF into the
report's `figures/` directory.

### Notebooks

```powershell
jupyter notebook .\notebooks
```

The notebooks use relative paths in `savefig(...)`; consequently, regenerated
files are written relative to the current working directory of the Jupyter
server and kernel.

## Building the LaTeX report

Build the Chinese report with XeLaTeX. Run the build from the report directory
so that the relative paths to `ref.bib` and `figures/` resolve correctly:

```powershell
Set-Location .\docs\H2_RHF_STO-3G
latexmk -xelatex main.tex
```

If `latexmk` is unavailable, use the report's current BibTeX workflow:

```powershell
xelatex main.tex
bibtex main
xelatex main.tex
xelatex main.tex
```

The report builds as a 16-page PDF, although a few deprecation messages and a
minor `Overfull \hbox` warning remain.

## Validation material

`validation/` contains Gaussian 09 Rev. E.01 inputs and available outputs, a
CSV of Szabo reference orbital energies, screenshots, and manual comparison
notes. The existing optimization log terminates normally and records an
equilibrium bond length of 0.7122 Å (about 1.3459 a.u.) and an RHF/STO-3G total
energy of −1.11750588516 Hartree.

For the first 15 reference bond lengths, the current script agrees with the
tabulated orbital energies to within approximately `5.5 × 10⁻⁵ Hartree`. At
`R = 100.0 a.u.`, the script disagrees substantially with the reference
values. This point should be treated as an unresolved numerical issue rather
than a successful validation result.

No output log is included for `H2_ENE_STO_3G.gjf`, and binary `.chk` files are
not part of the project. The validation directory is therefore not a complete
archive of every original Gaussian run.

## Known limitations

- At `R = 100.0 a.u.`, degeneracy, orbital occupation, and the convergence
  criterion expose an unresolved numerical problem.
- `scf_total_energy.py`, `scf_orbital_energies.py`,
  `integral_scf_class_based.py`, and `main.py` contain module-level execution
  code; importing them may trigger calculations, output, plotting, or file
  writes.
- Multiple Python files duplicate the integral and SCF implementations, and
  some versions still use module-global basis-set and coordinate variables for
  two-electron integrals.
- The SCF loop has no maximum iteration count, damping/DIIS, or density- and
  total-energy-based convergence criteria.
- The three notebooks are exploratory snapshots and are not guaranteed to run
  cleanly from top to bottom. They preserve incomplete code and historical
  error output.
- Large code listings embedded in the report are not synchronized
  automatically with the current Python sources.
- The project has no automated test suite, continuous integration, or
  dependency lock file.

Historical notebook tracebacks and Gaussian logs contain old local paths,
usernames, host names, and execution dates. Review this metadata before making
the repository public.

## Encoding

Project text files use UTF-8. Build the Chinese report with XeLaTeX or
LuaLaTeX; do not compile it directly with `pdflatex`.

## License

No open-source license has been declared for this project.
