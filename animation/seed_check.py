"""How much of the outcome is chance: the runs of crystallization_md.py repeated with seeds 1 to 16.

Same start, thermostat, time step and temperature schedules as crystallization_md.py, one run per seed, but with
the EMT of ASAP (asap3), whose compiled code makes 48 runs affordable. It is the same potential as in ASE except for
the cutoff, which ASE takes from the largest atom in its parameter table and ASAP from the atoms present
(`EMT(asap_cutoff=True)` in ASE gives ASAP's energies). A seed therefore does not follow the trajectory that the
same seed gives with crystallization_md.py; only the statistics compare.

Output: animation/data/seed_check.csv: a-CNA fractions averaged over the final 30 ps hold at 300 K, one row per run.

Run:  python animation/seed_check.py [--seeds 16] [--jobs 4]     (needs asap3 3.13.11, built from source by pip)
"""

from __future__ import annotations

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from multiprocessing import get_context

import numpy as np
from ase import units
from ase.cluster import Icosahedron
from ase.md.velocitydistribution import Stationary, ZeroRotation, thermalize_momenta
from asap3 import EMT
from asap3.constraints import FixCom
from asap3.md.langevin import Langevin
from crystallization_md import DATA, DT_FS, FRICTION_PER_FS, SAVE_EVERY, SCHEDULES, T_START, target_temperature
from ovito.data import DataCollection, Particles
from ovito.modifiers import CommonNeighborAnalysisModifier as CNA
from ovito.pipeline import Pipeline, StaticSource

RUNS = [(6, "fast"), (6, "slow-freeze"), (4, "fast")]  # (shells, schedule), as described in README.md
FINAL_HOLD_PS = 30.0


def a_cna(positions: np.ndarray) -> np.ndarray:
    """Structure type of every atom (adaptive cutoff), as in render_header.py."""
    data = DataCollection()
    data.objects.append(Particles(count=len(positions)))
    data.particles_.create_property("Position", data=positions)
    pipeline = Pipeline(source=StaticSource(data=data))
    pipeline.modifiers.append(CNA(mode=CNA.Mode.AdaptiveCutoff))
    return np.array(pipeline.compute().particles["Structure Type"])


def final_fractions(job: tuple[tuple[int, str], int]) -> list:
    (shells, name), seed = job
    schedule = SCHEDULES[name]
    atoms = Icosahedron("Cu", noshells=shells)
    atoms.center(vacuum=10.0)
    atoms.calc = EMT()
    atoms.set_constraint(FixCom())
    rng = np.random.default_rng(seed)
    thermalize_momenta(atoms, temperature_K=T_START, rng=rng)
    Stationary(atoms)
    ZeroRotation(atoms)
    dyn = Langevin(atoms, DT_FS * units.fs, temperature_K=T_START, friction=FRICTION_PER_FS / units.fs, rng=rng)

    total_ps = sum(d for d, _ in schedule)
    n_steps = round(total_ps * 1000.0 / DT_FS)
    fractions = []
    for step in range(n_steps + 1):
        t_ps = step * DT_FS / 1000.0
        if step % SAVE_EVERY == 0 and t_ps >= total_ps - FINAL_HOLD_PS:
            types = a_cna(atoms.get_positions())
            fractions.append([np.mean(types == kind) for kind in (CNA.Type.FCC, CNA.Type.HCP, CNA.Type.ICO)])
        if step == n_steps:
            break
        dyn.set_temperature(temperature_K=target_temperature(t_ps, schedule))
        dyn.run(1)
    fcc, hcp, ico = np.mean(fractions, axis=0)
    return [len(atoms), name, seed, *(f"{x:.4f}" for x in (fcc, hcp, ico, fcc + hcp + ico))]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--seeds", type=int, default=16, help="seeds 1 to N for every size and schedule")
    parser.add_argument("--jobs", type=int, default=4, help="runs at the same time")
    args = parser.parse_args()
    jobs = list(product(RUNS, range(1, args.seeds + 1)))
    rows = []
    with ProcessPoolExecutor(args.jobs, mp_context=get_context("spawn")) as pool:  # OVITO crashes in a forked process
        for row in pool.map(final_fractions, jobs):
            rows.append(row)
            print(*row, flush=True)
    with open(DATA / "seed_check.csv", "w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["atoms", "schedule", "seed", "fcc", "hcp", "ico", "crystalline"])
        writer.writerows(rows)


if __name__ == "__main__":
    main()
