# Chinese LaTeX report

[`main.tex`](main.tex) documents the theory, implementation, and validation of
the H₂/STO-3G RHF calculation. It contains Chinese text and must be compiled
with XeLaTeX or LuaLaTeX rather than directly with `pdflatex`.

Run the build from this directory so that the relative paths to
[`ref.bib`](ref.bib) and `figures/` resolve:

```powershell
Set-Location .\docs\H2_RHF_STO-3G
latexmk -xelatex main.tex
```

If `latexmk` is unavailable, the report's current BibTeX workflow is:

```powershell
xelatex main.tex
bibtex main
xelatex main.tex
xelatex main.tex
```

The current source builds to a 16-page PDF in the tested TeX Live environment.
Known non-fatal warnings include deprecated `ctex`/`xcolor` options and an
approximately `5.05 pt` overfull box near the long
`two_electron_integral(...)` name.

## Reproducibility notes

- `main.pdf` and LaTeX auxiliary files are generated artifacts and are ignored
  by Git.
- The report uses `figures/E_tot.pdf`, while the active total-energy script
  writes `E_tot_dense_scan.pdf` to its process working directory.
- The notebooks save `erf.pdf`, while the report uses
  `figures/erf_lim.pdf`.
- The report embeds a historical copy of substantial Python code. It is not
  synchronized automatically with the root-level source files.
- Existing figures include Python/Notebook plots, a Draw.io diagram, Gaussian
  screenshots, and reference-derived material. Not every figure currently has
  a single automated regeneration command.

The report source and figures are retained unchanged until their scientific
and publication history can be reviewed safely.
