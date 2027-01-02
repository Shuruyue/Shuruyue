"""EMT of ASE for one element without periodic boundaries, compiled with numba.

Same formulas, parameters and cutoff as `ase.calculators.emt.EMT(asap_cutoff=True)` (the parameters are read from it), so
energies and forces agree to round-off; check_against_ase() tests that. asap_cutoff=True sets the cutoff by the element
itself and not by silver, see potential_check.py. For Cu561 a time step is about 45 times faster.
"""

from __future__ import annotations

import numpy as np
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes
from ase.calculators.emt import EMT, beta
from numba import njit

SKIN = 0.6  # Angstrom; the pair list is rebuilt when an atom has moved by half of this


@njit
def pair_list(x: np.ndarray, r_max: float) -> np.ndarray:
    """All pairs (i < j) closer than r_max."""
    n = len(x)
    pairs = np.empty((n * (n - 1) // 2, 2), np.int32)
    count = 0
    for i in range(n):
        for j in range(i + 1, n):
            dx, dy, dz = x[j, 0] - x[i, 0], x[j, 1] - x[i, 1], x[j, 2] - x[i, 2]
            if dx * dx + dy * dy + dz * dz < r_max * r_max:
                pairs[count, 0], pairs[count, 1] = i, j
                count += 1
    return pairs[:count].copy()


@njit
def energy_and_forces(x, pairs, rc, rc_list, acut, e0, s0, v0, eta2, kappa, lam, inv12gamma1, neghalfv0overgamma2):
    """The names of the parameters are those in ase.calculators.emt; the energy is relative to the bulk (E0 taken off)."""
    n, m = len(x), len(pairs)
    d, r = np.empty((m, 3)), np.empty(m)
    dsigma1, dsigma2, dwdroverw = np.zeros(m), np.zeros(m), np.zeros(m)  # stay zero outside rc_list
    sigma1 = np.zeros(n)
    for k in range(m):
        i, j = pairs[k, 0], pairs[k, 1]
        for c in range(3):
            d[k, c] = x[j, c] - x[i, c]
        r[k] = np.sqrt(d[k, 0] ** 2 + d[k, 1] ** 2 + d[k, 2] ** 2)
        if r[k] < rc_list:
            w = 1.0 / (1.0 + np.exp(acut * (r[k] - rc)))
            dwdroverw[k] = acut * (w - 1.0)
            dsigma1[k] = w * np.exp(-eta2 * (r[k] - beta * s0))
            dsigma2[k] = w * np.exp(-kappa * (r[k] / beta - s0))
            sigma1[i] += dsigma1[k]
            sigma1[j] += dsigma1[k]

    # cohesive energy and second term of the atomic-sphere correction, with their derivative by sigma1
    ds = -np.log(sigma1 * inv12gamma1) / (beta * eta2)
    cohesive = e0 * (1.0 + lam * ds) * np.exp(-lam * ds)
    sphere = 6.0 * v0 * np.exp(-kappa * ds)
    deds = (-e0 * lam**2 * ds * np.exp(-lam * ds) - kappa * sphere) / (-beta * eta2 * sigma1)
    energy = np.sum(cohesive + sphere - e0) + 2.0 * neghalfv0overgamma2 * np.sum(dsigma2)

    forces = np.zeros((n, 3))
    for k in range(m):
        i, j = pairs[k, 0], pairs[k, 1]
        dedr = 2.0 * neghalfv0overgamma2 * dsigma2[k] * (dwdroverw[k] - kappa / beta)
        dedr += (deds[i] + deds[j]) * dsigma1[k] * (dwdroverw[k] - eta2)
        for c in range(3):
            f = dedr / r[k] * d[k, c]
            forces[i, c] += f
            forces[j, c] -= f
    return energy, forces


class FastEMT(Calculator):
    implemented_properties = ["energy", "forces"]

    def __init__(self, atoms: Atoms) -> None:
        super().__init__()
        if len(set(atoms.numbers)) != 1 or atoms.pbc.any():
            raise ValueError("FastEMT is for one element without periodic boundaries")
        reference = EMT(asap_cutoff=True)
        reference.initialize(atoms)
        names = ("E0", "s0", "V0", "eta2", "kappa", "lambda", "inv12gamma1", "neghalfv0overgamma2")
        self.constants = (reference.rc, reference.rc_list, reference.acut, *(float(reference.par[k][0]) for k in names))
        self.r_list = reference.rc_list + SKIN
        self.listed_at = None

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes) -> None:
        super().calculate(atoms, properties, system_changes)
        x = self.atoms.positions
        if self.listed_at is None or np.max(np.sum((x - self.listed_at) ** 2, axis=1)) > (SKIN / 2) ** 2:
            self.listed_at = x.copy()
            self.pairs = pair_list(x, self.r_list)
        energy, forces = energy_and_forces(x, self.pairs, *self.constants)
        self.results = {"energy": energy, "forces": forces}


def check_against_ase(atoms: Atoms) -> None:
    """Compare with ASE's EMT on displaced copies of the atoms, with one calculator so that its pair list is reused."""
    rng = np.random.default_rng(0)
    fast = FastEMT(atoms)
    for sigma in (0.0, 0.02, 0.1, 0.2):
        moved = atoms.copy()
        moved.positions += rng.normal(0.0, sigma, moved.positions.shape)
        results = []
        for calc in (EMT(asap_cutoff=True), fast):
            moved.calc = calc
            results.append((moved.get_potential_energy() / len(moved), moved.get_forces()))
        (e_ase, f_ase), (e_fast, f_fast) = results
        if abs(e_ase - e_fast) > 1e-10 or np.max(np.abs(f_ase - f_fast)) > 1e-10:
            raise RuntimeError(f"FastEMT differs from ASE's EMT at a displacement of {sigma} Angstrom")
