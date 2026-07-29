# Notebooks

These notebooks preserve derivations, plots, and exploratory calculations from
the development of the H₂/STO-3G implementation. They are historical
computational snapshots, not a guaranteed top-to-bottom tutorial.

## Contents

| Notebook | Role |
| --- | --- |
| [`electron_integral_hf_scf.ipynb`](electron_integral_hf_scf.ipynb) | Derivation and exploration of the Gaussian integrals and SCF procedure |
| [`electron_integral_hf_scf_comparison.ipynb`](electron_integral_hf_scf_comparison.ipynb) | Closely related exploration with additional reference-data comparisons |
| [`compare_reference_orbital_energies.ipynb`](compare_reference_orbital_energies.ipynb) | Plotting and comparison of orbital-energy reference values |

A practical reading order is the base integral/SCF notebook, the comparison
variant, and then the focused orbital-energy comparison.

## Current execution status

- The saved execution order is not consistently top to bottom.
- Two notebooks retain historical error output, and one contains incomplete
  code.
- Saved plots and numerical output may predate the current root-level Python
  files.
- Several `savefig(...)` calls use bare relative filenames. Their output
  location therefore depends on the Jupyter server and kernel working
  directory.
- The notebooks save `erf.pdf`, while the LaTeX report currently uses
  `figures/erf_lim.pdf`; regeneration includes an undocumented manual naming
  step.

Open the directory with:

```powershell
jupyter notebook .\notebooks
```

Review cells individually before using **Run All**. The automated test suite
parses the notebook JSON and checks repository assets, but deliberately does
not execute every notebook.
