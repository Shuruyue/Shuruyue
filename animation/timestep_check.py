"""Check the MD time step: constant-energy (NVE) runs of the 1400 K liquid at several time steps.

Start: the cluster at the end of the 1400 K hold (t = 100 ps) of the run the header shows, with 12 different sets of
Maxwell-Boltzmann velocities at 1400 K (the trajectory stores no velocities). Every time step starts from the same
positions and velocities and runs 2 ps of velocity Verlet with EMT. Drift is the slope of a straight-line fit to the total
energy; RMS is the scatter of the total energy around that line.

Output: animation/data/timestep_check.csv (one row per time step and start).

Run:  python animation/timestep_check.py [--dt 5 2]   (after seed_check.py)
"""

from __future__ import annotations

import argparse
import csv

import numpy as np
from ase import Atoms, units
from ase.md.velocitydistribution import Stationary, ZeroRotation, thermalize_momenta
from ase.md.verlet import VelocityVerlet
from fast_emt import FastEMT
from seed_check import DATA, shown_run

START_PS = 100.0       # end of the 1400 K hold in both schedules
TEMPERATURE_K = 1400.0
RUN_PS = 2.0
STARTS = 12


def nve(positions: np.ndarray, dt_fs: float, start: int) -> dict:
    atoms = Atoms(f"Cu{len(positions)}", positions=positions)
    atoms.center(vacuum=10.0)
    atoms.calc = FastEMT(atoms)
    thermalize_momenta(atoms, temperature_K=TEMPERATURE_K, rng=np.random.default_rng(start))
    Stationary(atoms)
    ZeroRotation(atoms)
    n = len(atoms)
    times, energies, temps = [], [], []

    def record() -> None:
        times.append(dyn.nsteps * dt_fs / 1000.0)
        energies.append((atoms.get_potential_energy() + atoms.get_kinetic_energy()) / n * 1000.0)  # meV/atom
        temps.append(atoms.get_temperature())

    dyn = VelocityVerlet(atoms, timestep=dt_fs * units.fs)
    dyn.attach(record, interval=1)
    dyn.run(round(RUN_PS * 1000.0 / dt_fs))
    t, e = np.array(times), np.array(energies)
    slope, intercept = np.polyfit(t, e, 1)
    return {"dt_fs": f"{dt_fs:g}", "start": start, "steps": len(t) - 1, "drift_meV_per_atom_ps": f"{slope:.5f}",
            "rms_meV_per_atom": f"{np.sqrt(np.mean((e - (slope * t + intercept)) ** 2)):.5f}",
            "mean_T_K": f"{np.mean(temps):.1f}"}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--dt", type=float, nargs="+", default=[5.0, 2.0], help="time steps in fs")
    args = parser.parse_args()

    path = shown_run()
    with np.load(path) as md:
        k = int(np.argmin(np.abs(md["time_ps"] - START_PS)))
        positions = md["positions"][k].astype(np.float64)
        print(f"{path.stem}: start frame at t = {md['time_ps'][k]:.1f} ps, set point {md['target_K'][k]:.0f} K")
    rows = []
    for dt_fs in args.dt:
        rows += [nve(positions, dt_fs, start) for start in range(1, STARTS + 1)]
        drift, rms = (np.array([float(row[key]) for row in rows[-STARTS:]]) for key in ("drift_meV_per_atom_ps", "rms_meV_per_atom"))
        print(f"dt = {dt_fs:g} fs, {STARTS} starts: drift {drift.mean():+.4f} +- {drift.std(ddof=1):.4f} meV/atom/ps, "
              f"RMS {rms.mean():.4f} meV/atom", flush=True)
    with open(DATA / "timestep_check.csv", "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
