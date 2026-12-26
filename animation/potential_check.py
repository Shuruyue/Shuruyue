"""What the potential says about the stacking of copper: fcc against hcp, and the energy of a stacking fault.

A stacking fault costs energy in real copper, so its close-packed layers stack as fcc with few faults. This script computes
the same energies with the potential of the simulation (ASE's EMT), for perfect crystals at 0 K.

Output: animation/data/potential_check.csv (one row per quantity).

Run:  python animation/potential_check.py
"""

from __future__ import annotations

import csv

import numpy as np
from ase import Atoms, units
from ase.calculators.emt import EMT
from crystallization_md import RUNS

FCC, HCP = "ABC", "AB"
FAULT = "ABCABCABC" + "BCABC"  # fcc with one A layer left out: one intrinsic stacking fault per cell


def energy(stacking: str, a: float) -> float:
    """Energy of a periodic stack of close-packed Cu layers, one atom each (eV); a is the fcc lattice constant."""
    side, n = a / np.sqrt(2.0), len(stacking)
    cell = [(side, 0.0, 0.0), (side / 2.0, side * np.sqrt(3.0) / 2.0, 0.0), (0.0, 0.0, n * a / np.sqrt(3.0))]
    place = {"A": 0.0, "B": 1.0 / 3.0, "C": 2.0 / 3.0}
    layers = Atoms(f"Cu{n}", scaled_positions=[(place[s], place[s], k / n) for k, s in enumerate(stacking)], cell=cell, pbc=True)
    layers.calc = EMT()
    return layers.get_potential_energy()


def main() -> None:
    trial = np.linspace(3.55, 3.63, 33)
    fit = np.polynomial.Polynomial.fit(trial, [energy(FCC, a) / len(FCC) for a in trial], 4)
    a0 = next(float(r.real) for r in fit.deriv().roots() if trial[0] < r.real < trial[-1] and abs(r.imag) < 1e-9)
    e_fcc = energy(FCC, a0) / len(FCC)
    area = a0**2 * np.sqrt(3.0) / 4.0  # per atom in a close-packed layer
    rows = [
        ("fcc lattice constant", f"{a0:.4f}", "Angstrom"),
        ("energy of hcp relative to fcc", f"{(energy(HCP, a0) / len(HCP) - e_fcc) * 1000.0:.3f}", "meV/atom"),
        ("intrinsic stacking-fault energy",
         f"{(energy(FAULT, a0) - len(FAULT) * e_fcc) / area / (units.kJ / 1e6) * 1e20:.2f}", "mJ/m2"),
    ]
    with open(RUNS.parent / "potential_check.csv", "w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerows([("quantity", "value", "unit"), *rows])
    for row in rows:
        print(*row)


if __name__ == "__main__":
    main()
