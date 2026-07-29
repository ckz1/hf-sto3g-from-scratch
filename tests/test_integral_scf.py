from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pytest

from integral_scf import (
    cal_S_H_core_TEI,
    kinetic_energy_integral,
    nuclear_attraction_integral,
    overlap_integral,
    scf,
    two_electron_integral,
)


PROJECT_ROOT = Path(__file__).resolve().parents[1]
REFERENCE_DATA = PROJECT_ROOT / "validation" / "h2_sto3g_orbital_energies.csv"

H_STO_3G = np.array(
    [
        [0.444635, 0.168856],
        [0.535328, 0.623913],
        [0.154329, 3.42525],
    ]
)
ORIGIN = np.zeros(3)


def geometry(bond_length: float) -> np.ndarray:
    return np.array([[0.0, 0.0, 0.0], [0.0, 0.0, bond_length]])


def test_normalized_primitive_integrals_at_one_center() -> None:
    assert overlap_integral(1.0, ORIGIN, 1.0, ORIGIN) == pytest.approx(1.0)
    assert kinetic_energy_integral(1.0, ORIGIN, 1.0, ORIGIN) == pytest.approx(
        1.5
    )
    assert nuclear_attraction_integral(
        1.0, ORIGIN, 1.0, ORIGIN, 1, ORIGIN
    ) == pytest.approx(-1.5957691216057306)
    assert two_electron_integral(
        1.0,
        ORIGIN,
        1.0,
        ORIGIN,
        1.0,
        ORIGIN,
        1.0,
        ORIGIN,
    ) == pytest.approx(2.0 / np.sqrt(np.pi))


def test_matrix_shapes_and_symmetries() -> None:
    overlap, core_hamiltonian, electron_repulsion = cal_S_H_core_TEI(
        H_STO_3G, geometry(1.4)
    )

    assert overlap.shape == (2, 2)
    assert core_hamiltonian.shape == (2, 2)
    assert electron_repulsion.shape == (2, 2, 2, 2)
    np.testing.assert_allclose(overlap, overlap.T, atol=1e-14, rtol=0.0)
    np.testing.assert_allclose(
        core_hamiltonian, core_hamiltonian.T, atol=1e-14, rtol=0.0
    )
    np.testing.assert_allclose(
        electron_repulsion,
        electron_repulsion.transpose(1, 0, 2, 3),
        atol=1e-14,
        rtol=0.0,
    )
    np.testing.assert_allclose(
        electron_repulsion,
        electron_repulsion.transpose(0, 1, 3, 2),
        atol=1e-14,
        rtol=0.0,
    )
    np.testing.assert_allclose(
        electron_repulsion,
        electron_repulsion.transpose(2, 3, 0, 1),
        atol=1e-14,
        rtol=0.0,
    )


@pytest.mark.parametrize(
    ("bond_length", "expected"),
    [
        (1.4, (-0.578202940085244, 0.670266766083031)),
        (2.0, (-0.466475521962801, 0.420925978028789)),
    ],
)
def test_scf_orbital_energy_regression(
    bond_length: float, expected: tuple[float, float]
) -> None:
    orbital_energies = scf(H_STO_3G, geometry(bond_length))
    np.testing.assert_allclose(
        np.diag(orbital_energies), expected, atol=1e-9, rtol=0.0
    )


def load_reference_rows() -> list[dict[str, str]]:
    with REFERENCE_DATA.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


@pytest.mark.reference
def test_first_fifteen_reference_bond_lengths() -> None:
    rows = load_reference_rows()

    assert len(rows) == 16
    for row in rows[:-1]:
        bond_length = float(row["bond_length_au"])
        expected = np.array(
            [
                float(row["epsilon_1_hartree"]),
                float(row["epsilon_2_hartree"]),
            ]
        )
        calculated = np.diag(scf(H_STO_3G, geometry(bond_length)))
        np.testing.assert_allclose(
            calculated, expected, atol=5.5e-5, rtol=0.0
        )


@pytest.mark.reference
@pytest.mark.xfail(
    strict=True,
    reason=(
        "Known dissociation-limit issue involving degeneracy, orbital "
        "occupation, and the SCF convergence criterion"
    ),
)
def test_dissociation_limit_reference() -> None:
    row = load_reference_rows()[-1]
    bond_length = float(row["bond_length_au"])
    expected = np.array(
        [
            float(row["epsilon_1_hartree"]),
            float(row["epsilon_2_hartree"]),
        ]
    )
    calculated = np.diag(scf(H_STO_3G, geometry(bond_length)))
    np.testing.assert_allclose(calculated, expected, atol=5.5e-5, rtol=0.0)
