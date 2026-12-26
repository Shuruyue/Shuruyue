"""How much of the outcome is chance: how every run of crystallization_md.py ends, and which run the header shows.

For every saved run: adaptive common neighbor analysis (a-CNA, OVITO) of every frame, and from the crystalline fraction
(fcc + hcp + icosahedral)
- its mean over the final 30 ps hold at 300 K,
- the set point at which it first falls below half its start value on heating ("melts"),
- the set point at which its 5 ps running mean first reaches half its final value on cooling ("freezes"; only for runs
  that end above 10 %).

The header shows the middle run of Cu561 with the slow-freeze schedule: sorted by the final crystalline fraction, the lower
of the two in the middle. It is a typical run by construction, not one picked for its looks.

Output: animation/data/seed_check.csv (one row per run) and animation/data/header_run.csv (every frame of the run shown).

Run:  python animation/seed_check.py [--seeds 16] [--jobs 4]   (after crystallization_md.py)
"""

from __future__ import annotations

import argparse
import csv
import statistics
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

import numpy as np
from crystallization_md import CASES, RUNS, SCHEDULES, is_done, run_path
from ovito.data import DataCollection, Particles
from ovito.modifiers import CommonNeighborAnalysisModifier
from ovito.pipeline import Pipeline, StaticSource

DATA = RUNS.parent
HEADER_CASE = (6, "slow-freeze")
CRYSTALLIZED = 0.10     # a run that ends above this crystalline fraction counts as crystallized
SMOOTH_FRAMES = 11      # 5 ps
CNA = CommonNeighborAnalysisModifier


def a_cna(positions: np.ndarray) -> np.ndarray:
    """Structure type of every atom (adaptive cutoff), as in render_header.py."""
    data = DataCollection()
    data.objects.append(Particles(count=len(positions)))
    data.particles_.create_property("Position", data=positions)
    pipeline = Pipeline(source=StaticSource(data=data))
    pipeline.modifiers.append(CNA(mode=CNA.Mode.AdaptiveCutoff))
    return np.array(pipeline.compute().particles["Structure Type"])


def analyse(job: tuple[int, str, int]) -> tuple[dict, np.ndarray]:
    """The run's row of seed_check.csv and its table over time: time, set point, kinetic temperature, fcc, hcp, ico, other."""
    shells, name, seed = job
    with np.load(run_path(shells, name, seed)) as md:
        positions = md["positions"].astype(np.float64)
        t, target, kinetic = md["time_ps"], md["target_K"], md["kinetic_K"]
    fractions = np.array([[np.mean(types == kind) for kind in (CNA.Type.FCC, CNA.Type.HCP, CNA.Type.ICO)]
                          for types in map(a_cna, positions)])
    crystalline = fractions.sum(axis=1)

    ends = np.cumsum([duration for duration, _ in SCHEDULES[name]])  # start hold, heating, hot hold, cooling ..., end hold
    start_value = crystalline[t <= ends[0]].mean()
    fcc, hcp, ico = fractions[t >= ends[-2]].mean(axis=0)
    end_value = fcc + hcp + ico
    heating = (t > ends[0]) & (t <= ends[1])
    cooling = (t > ends[2]) & (t <= ends[-2])
    smooth = np.convolve(crystalline, np.ones(SMOOTH_FRAMES) / SMOOTH_FRAMES, mode="same")
    row = {"atoms": positions.shape[1], "schedule": name, "seed": seed, "fcc": f"{fcc:.4f}", "hcp": f"{hcp:.4f}",
           "ico": f"{ico:.4f}", "crystalline": f"{end_value:.4f}", "start": f"{start_value:.4f}",
           "melts_K": f"{target[heating & (crystalline < start_value / 2)][0]:.0f}",
           "freezes_K": f"{target[cooling & (smooth >= end_value / 2)][0]:.0f}" if end_value > CRYSTALLIZED else ""}
    return row, np.column_stack([t, target, kinetic, fractions, 1.0 - crystalline])


def shown_run() -> Path:
    """The trajectory of the run the header shows, as marked in seed_check.csv."""
    with open(DATA / "seed_check.csv", encoding="utf-8", newline="") as f:
        row = next(row for row in csv.DictReader(f) if row["header"] == "yes")
    return RUNS / f"cu{row['atoms']}_{row['schedule']}_s{int(row['seed']):02d}.npz"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--seeds", type=int, default=16, help="seeds 1 to N of every case")
    parser.add_argument("--jobs", type=int, default=4, help="runs analysed at the same time")
    args = parser.parse_args()

    jobs = [(shells, name, seed) for shells, name in CASES for seed in range(1, args.seeds + 1)]
    missing = [run_path(*job).name for job in jobs if not is_done(*job)]
    if missing:
        parser.exit(1, f"run crystallization_md.py first; {len(missing)} runs are missing, e.g. {missing[0]}\n")
    with ProcessPoolExecutor(args.jobs, mp_context=get_context("spawn")) as pool:  # OVITO crashes in a forked process
        results = dict(zip(jobs, pool.map(analyse, jobs)))

    candidates = {job: float(row["crystalline"]) for job, (row, _) in results.items() if job[:2] == HEADER_CASE}
    middle = statistics.median_low(candidates.values())
    shown = next(job for job, value in candidates.items() if value == middle)
    with open(DATA / "seed_check.csv", "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, [*results[shown][0], "header"], lineterminator="\n")
        writer.writeheader()
        for job, (row, _) in results.items():
            writer.writerow({**row, "header": "yes" if job == shown else ""})
            print(*row.values(), "<- header" if job == shown else "", flush=True)
    np.savetxt(DATA / "header_run.csv", results[shown][1], delimiter=",", fmt="%.4f", comments="",
               header="time_ps,target_K,kinetic_K,fcc,hcp,ico,other", newline="\n", encoding="utf-8")


if __name__ == "__main__":
    main()
