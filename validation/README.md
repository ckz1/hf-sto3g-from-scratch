# Validation material

This directory contains committed reference values and existing Gaussian 09
material used to compare the educational H₂/STO-3G implementation. Gaussian is
not required to run the Python code or the automated tests.

## Contents

| Path | Role |
| --- | --- |
| [`h2_sto3g_orbital_energies.csv`](h2_sto3g_orbital_energies.csv) | Sixteen H–H bond lengths and two reference orbital energies, in atomic units and Hartree |
| [`H2_OPT_STO_3G.gjf`](H2_OPT_STO_3G.gjf) | Gaussian optimization input |
| [`H2_OPT_STO_3G.log`](H2_OPT_STO_3G.log) | Available Gaussian 09 Rev. E.01 optimization output |
| [`H2_OPT_STO_3G.fchk`](H2_OPT_STO_3G.fchk) | Formatted checkpoint data for the optimization |
| [`H2_ENE_STO_3G.gjf`](H2_ENE_STO_3G.gjf) | Gaussian energy input; no corresponding output log is committed |
| `*.png` and [`appendix_D_数据对比.txt`](appendix_D_数据对比.txt) | Screenshots and manual comparison notes |

The optimization log terminates normally and records:

- equilibrium H–H distance: `0.7122 Å`, approximately `1.3459 a.u.`;
- RHF/STO-3G total energy: `−1.11750588516 Hartree`.

The current Python total-energy script prints
`−1.1175058707028005 Hartree` at `R = 1.3459 a.u.` in the tested environment.

## Automated comparison

Run:

```powershell
python -m pytest -m reference
```

For the first 15 CSV rows (`R = 0.6` through `20.0 a.u.`), the current core
implementation agrees with the four-decimal reference values within
`5.5 × 10⁻⁵ Hartree`.

The `R = 100.0 a.u.` case is a strict expected failure. The current SCF
procedure disagrees substantially with the reference because of an unresolved
combination of degeneracy, orbital occupation, and convergence criteria. It
must not be reported as a successful validation result.

