"""What the potential says about the stacking of copper: fcc against hcp, and the energy of a stacking fault.

A stacking fault costs energy in real copper, so its close-packed layers stack as fcc with few faults. This script computes
the same energies with the potential of the simulation (ASE's EMT), for perfect crystals at 0 K.

ASE sets the cutoff of EMT by the largest atom in its parameter table (silver), whichever atoms are present, unless
asap_cutoff=True sets it by the atoms of the system. The simulation uses the cutoff set by copper; the energies with ASE's
default are computed for comparison.

Output: animation/data/potential_check.csv (one row per cutoff and quantity).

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


def energy(stacking: str, a: float, asap_cutoff: bool) -> float:
    """Energy of a periodic stack of close-packed Cu layers, one atom each (eV); a is the fcc lattice constant."""
    side, n = a / np.sqrt(2.0), len(stacking)
    cell = [(side, 0.0, 0.0), (side / 2.0, side * np.sqrt(3.0) / 2.0, 0.0), (0.0, 0.0, n * a / np.sqrt(3.0))]
    place = {"A": 0.0, "B": 1.0 / 3.0, "C": 2.0 / 3.0}
    layers = Atoms(f"Cu{n}", scaled_positions=[(place[s], place[s], k / n) for k, s in enumerate(stacking)], cell=cell, pbc=True)
    layers.calc = EMT(asap_cutoff=asap_cutoff)
    return layers.get_potential_energy()


def quantities(asap_cutoff: bool) -> list[tuple[str, str, str]]:
    """Name, value and unit of the three quantities with one cutoff."""
    trial = np.linspace(3.55, 3.63, 33)
    fit = np.polynomial.Polynomial.fit(trial, [energy(FCC, a, asap_cutoff) / len(FCC) for a in trial], 4)
    a0 = next(float(r.real) for r in fit.deriv().roots() if trial[0] < r.real < trial[-1] and abs(r.imag) < 1e-9)
    e_fcc = energy(FCC, a0, asap_cutoff) / len(FCC)
    e_hcp = energy(HCP, a0, asap_cutoff) / len(HCP)
    area = a0**2 * np.sqrt(3.0) / 4.0  # per atom in a close-packed layer
    fault = (energy(FAULT, a0, asap_cutoff) - len(FAULT) * e_fcc) / area  # eV/Angstrom^2
    return [
        ("fcc lattice constant", f"{a0:.4f}", "Angstrom"),
        ("energy of hcp relative to fcc", f"{(e_hcp - e_fcc) * 1000.0:.3f}", "meV/atom"),
        ("intrinsic stacking-fault energy", f"{fault / (units.kJ / 1e6) * 1e20:.2f}", "mJ/m2"),
    ]


def main() -> None:
    rows = [(cutoff, *row) for cutoff, asap_cutoff in (("ASE default", False), ("copper", True))
            for row in quantities(asap_cutoff)]
    with open(RUNS.parent / "potential_check.csv", "w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerows([("cutoff", "quantity", "value", "unit"), *rows])
    for row in rows:
        print(*row)


if __name__ == "__main__":
    main()
