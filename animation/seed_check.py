"""How much of the outcome is chance: how every run of crystallization_md.py ends, and which run the header shows.

Every frame of every saved run goes through adaptive common neighbor analysis (a-CNA, OVITO). The result of a run is its
crystalline fraction (fcc + hcp + icosahedral atoms), averaged over the final 30 ps hold at 300 K.

The header shows the middle run of Cu561 with the slow-freeze schedule: sorted by that fraction, the lower of the two in
the middle. The run is chosen by this rule, not for its looks.

Output:
- animation/data/seed_check.csv: one row per run;
- animation/data/header_run.csv: every frame of the run shown, with its set point, kinetic temperature and fractions. bcc
  atoms are part of "other", as in the header; "center" is the type of the atom nearest to the middle of the cluster.

Run:  python animation/seed_check.py [--jobs 4]   (after crystallization_md.py)
"""

from __future__ import annotations

import argparse
import csv
import statistics
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

import numpy as np
from crystallization_md import CASES, RUNS, SCHEDULES, SEEDS, is_done, run_path
from ovito.data import DataCollection, Particles
from ovito.modifiers import CommonNeighborAnalysisModifier
from ovito.pipeline import Pipeline, StaticSource

DATA = RUNS.parent
HEADER_CASE = (6, "slow-freeze")
CNA = CommonNeighborAnalysisModifier
# as plain integers: a-CNA returns NumPy integers, which do not find OVITO's own type names in a dictionary on every system
NAMES = {int(CNA.Type.FCC): "fcc", int(CNA.Type.HCP): "hcp", int(CNA.Type.ICO): "ico", int(CNA.Type.OTHER): "other",
         int(CNA.Type.BCC): "bcc"}
CRYSTALLINE = [int(CNA.Type.FCC), int(CNA.Type.HCP), int(CNA.Type.ICO)]


def a_cna(positions: np.ndarray) -> np.ndarray:
    """Structure type of every atom (adaptive cutoff), as in render_header.py."""
    data = DataCollection()
    data.objects.append(Particles(count=len(positions)))
    data.particles_.create_property("Position", data=positions)
    pipeline = Pipeline(source=StaticSource(data=data))
    pipeline.modifiers.append(CNA(mode=CNA.Mode.AdaptiveCutoff))
    return np.array(pipeline.compute().particles["Structure Type"])


def kabsch_align(frames: np.ndarray) -> np.ndarray:
    """Center every frame and remove rigid rotation relative to the previous frame."""
    out = frames - frames.mean(axis=1, keepdims=True)
    for k in range(1, len(out)):
        h = out[k].T @ out[k - 1]
        u, _, vt = np.linalg.svd(h)
        d = np.sign(np.linalg.det(u @ vt))
        rot = u @ np.diag([1.0, 1.0, d]) @ vt
        out[k] = out[k] @ rot
    return out


def analyse(job: tuple) -> tuple[dict, list[dict]]:
    """The run's row of seed_check.csv, and its frames as rows of header_run.csv; job: the arguments of run_path."""
    with np.load(run_path(*job)) as md:
        positions = md["positions"].astype(np.float64)
        t, target, kinetic = md["time_ps"], md["target_K"], md["kinetic_K"]
    types = np.array([a_cna(frame) for frame in positions])
    share = {name: np.mean(types == kind, axis=1) for kind, name in NAMES.items()}
    share["other"] = 1.0 - sum(share[NAMES[kind]] for kind in CRYSTALLINE)
    distance = np.linalg.norm(positions - positions.mean(axis=1, keepdims=True), axis=2)
    center = types[np.arange(len(t)), distance.argmin(axis=1)]
    frames = [{"time_ps": f"{t[k]:.4f}", "target_K": f"{target[k]:.4f}", "kinetic_K": f"{kinetic[k]:.4f}",
               **{name: f"{share[name][k]:.4f}" for name in ("fcc", "hcp", "ico", "other", "bcc")},
               "center": NAMES[center[k]]} for k in range(len(t))]

    name, seed = job[1:3]
    final_hold = t >= sum(duration for duration, _ in SCHEDULES[name][:-1])
    fcc, hcp, ico = (share[NAMES[kind]][final_hold].mean() for kind in CRYSTALLINE)
    return {"atoms": positions.shape[1], "schedule": name, "seed": seed, "fcc": f"{fcc:.4f}", "hcp": f"{hcp:.4f}",
            "ico": f"{ico:.4f}", "crystalline": f"{fcc + hcp + ico:.4f}"}, frames


def shown_run() -> Path:
    """The trajectory of the run the header shows, as marked in seed_check.csv."""
    with open(DATA / "seed_check.csv", encoding="utf-8", newline="") as f:
        row = next(row for row in csv.DictReader(f) if row["header"] == "yes")
    return RUNS / f"cu{row['atoms']}_{row['schedule']}_s{int(row['seed']):02d}.npz"


def write_csv(path: Path, rows: list[dict]) -> None:
    with open(path, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--jobs", type=int, default=4, help="runs analysed at the same time")
    args = parser.parse_args()

    jobs = [(shells, name, seed) for shells, name in CASES for seed in SEEDS]
    missing = [run_path(*job).name for job in jobs if not is_done(*job)]
    if missing:
        parser.exit(1, f"run crystallization_md.py first; {len(missing)} runs are missing, e.g. {missing[0]}\n")
    with ProcessPoolExecutor(args.jobs, mp_context=get_context("spawn")) as pool:  # OVITO crashes in a forked process
        results = dict(zip(jobs, pool.map(analyse, jobs)))

    ends = {job: float(row["crystalline"]) for job, (row, _) in results.items() if job[:2] == HEADER_CASE}
    middle = statistics.median_low(ends.values())
    shown = next(job for job, value in ends.items() if value == middle)
    rows = [{**row, "header": "yes" if job == shown else ""} for job, (row, _) in results.items()]
    write_csv(DATA / "seed_check.csv", rows)
    write_csv(DATA / "header_run.csv", results[shown][1])
    for row in rows:
        print(*row.values(), flush=True)


if __name__ == "__main__":
    main()
