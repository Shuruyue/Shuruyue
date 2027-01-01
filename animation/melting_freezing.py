"""At which temperature the cluster melts and freezes, in the 16 runs of the case the header shows.

a-CNA compares the neighbours of an atom with a perfect arrangement, so the vibrations of a hot crystal hide part of it: at
1000 K a-CNA finds only about half of a crystal that is still intact. The vibrations are therefore removed before the
crystalline atoms (fcc + hcp + icosahedral) are counted, in two independent ways:
- relaxed: the atoms move downhill in energy (FIRE, same potential) until no force exceeds F_MAX. This is the count for
  melting. On cooling it is early, because relaxing completes a crystal that has only begun to grow, and the more so the
  smaller F_MAX is;
- averaged: the positions are averaged over 1 ps (three saved frames, without their rigid rotation). This is the count for
  freezing. On heating it is early, because the averages still contain part of the vibrations.

The cluster melts at the set point at which the count first falls below half its value at the start. It freezes at the set
point at which the 5 ps running mean of the count first reaches half its mean over the final hold; only runs that end above
10 % crystalline (seed_check.csv) are said to freeze.

Output: animation/data/melting_freezing.csv, the crystalline atoms (of 561) against time, two columns per run: every saved
frame up to 100 ps, while the set point rises by 9 K per frame, then one frame per ps. The counts of a run are kept in
animation/data/runs/ as soon as they are done, so an interrupted analysis continues where it stopped.

Run:  python animation/melting_freezing.py [--jobs 4] [--force]   (after seed_check.py)
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.optimize import FIRE
from crystallization_md import SCHEDULES, SEEDS, is_done, run_path
from fast_emt import FastEMT
from seed_check import (
    CRYSTALLINE,
    DATA,
    HEADER_CASE,
    a_cna,
    kabsch_align,
    shown_run,
    write_csv,
)

F_MAX = 0.05           # eV/Angstrom
AVERAGED_FRAMES = 3    # 1 ps
MELT_PS = 100.0        # heating and hot hold: every saved frame; then every second one
CRYSTALLIZED = 0.10


def crystalline_atoms(positions: np.ndarray) -> int:
    return int(np.isin(a_cna(positions), CRYSTALLINE).sum())


def relaxed(positions: np.ndarray) -> np.ndarray:
    atoms = Atoms(f"Cu{len(positions)}", positions=positions)
    atoms.calc = FastEMT(atoms)
    if not FIRE(atoms, logfile=None).run(fmax=F_MAX, steps=20000):
        raise RuntimeError("the relaxation did not converge")
    return atoms.get_positions()


def counts_path(seed: int) -> Path:
    path = run_path(*HEADER_CASE, seed)
    return path.with_name(f"{path.stem}_counts.npz")


def basis(seed: int) -> str:
    """What the counts of a run rest on: the saved trajectory and the settings above; compared before they are reused."""
    with np.load(run_path(*HEADER_CASE, seed)) as md:
        return json.dumps({"run": json.loads(str(md["settings"])), "made": json.loads(str(md["record"]))["date_utc"],
                           "f_max": F_MAX, "averaged_frames": AVERAGED_FRAMES, "melt_ps": MELT_PS})


def is_counted(seed: int) -> bool:
    path = counts_path(seed)
    if not path.exists():
        return False
    with np.load(path) as saved:
        return str(saved["basis"]) == basis(seed)


def count(seed: int) -> int:
    """Count the crystalline atoms of one run in both ways, and save the counts."""
    with np.load(run_path(*HEADER_CASE, seed)) as md:
        positions, t, target = md["positions"].astype(np.float64), md["time_ps"], md["target_K"]
    chosen = [k for k in range(len(t)) if t[k] <= MELT_PS or k % 2 == 0]
    half = AVERAGED_FRAMES // 2
    by_energy = [crystalline_atoms(relaxed(positions[k])) for k in chosen]
    by_time = [crystalline_atoms(kabsch_align(positions[max(0, k - half):k + half + 1]).mean(axis=0)) for k in chosen]
    part = counts_path(seed).with_suffix(".part")
    with open(part, "wb") as f:
        np.savez_compressed(f, time_ps=t[chosen], target_K=target[chosen], relaxed=by_energy, averaged=by_time,
                            basis=basis(seed))
    part.replace(counts_path(seed))
    return seed


def set_points(t: np.ndarray, target: np.ndarray, atoms: np.ndarray, ends: np.ndarray) -> tuple[float, float]:
    """Melting and freezing set point of one run (nan: does not happen); ends = end times of the schedule's segments."""
    melted = (t > ends[0]) & (t <= ends[2]) & (atoms < atoms[0] / 2)
    cooling = t > ends[2]                                          # one frame per ps from here on
    smooth = np.convolve(atoms[cooling], np.ones(5) / 5, mode="same")
    frozen = np.zeros(len(t), dtype=bool)
    if melted.any():
        frozen[cooling] = (smooth >= atoms[t >= ends[-2]].mean() / 2) & (t[cooling] <= ends[-2])
    return tuple(float(target[reached][0]) if reached.any() else math.nan for reached in (melted, frozen))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--jobs", type=int, default=4, help="runs analysed at the same time")
    parser.add_argument("--force", action="store_true", help="repeat counts that are already saved")
    args = parser.parse_args()

    missing = [run_path(*HEADER_CASE, seed).name for seed in SEEDS if not is_done(*HEADER_CASE, seed)]
    if missing:
        parser.exit(1, f"run crystallization_md.py and seed_check.py first; {len(missing)} runs are missing, e.g. {missing[0]}\n")
    todo = [seed for seed in SEEDS if args.force or not is_counted(seed)]
    print(f"{len(SEEDS)} runs, {len(SEEDS) - len(todo)} already counted", flush=True)
    with ProcessPoolExecutor(args.jobs, mp_context=get_context("spawn")) as pool:  # OVITO crashes in a forked process
        for future in as_completed([pool.submit(count, seed) for seed in todo]):
            print(f"seed {future.result()} counted", flush=True)

    saved = {seed: dict(np.load(counts_path(seed))) for seed in SEEDS}
    t, target = saved[SEEDS[0]]["time_ps"], saved[SEEDS[0]]["target_K"]
    columns = {f"{way}_s{seed:02d}": saved[seed][way] for way in ("relaxed", "averaged") for seed in SEEDS}
    write_csv(DATA / "melting_freezing.csv", [{"time_ps": f"{t[k]:.1f}", "target_K": f"{target[k]:.2f}",
                                               **{name: int(column[k]) for name, column in columns.items()}}
                                              for k in range(len(t))])

    with open(DATA / "seed_check.csv", encoding="utf-8", newline="") as f:
        frozen = {row["seed"] for row in csv.DictReader(f)
                  if row["schedule"] == HEADER_CASE[1] and float(row["crystalline"]) > CRYSTALLIZED}
    ends = np.cumsum([duration for duration, _ in SCHEDULES[HEADER_CASE[1]]])
    for way in ("relaxed", "averaged"):
        points = {seed: set_points(t, target, saved[seed][way], ends) for seed in SEEDS}
        for k, (verb, seeds) in enumerate((("melts", SEEDS), ("freezes", [s for s in SEEDS if str(s) in frozen]))):
            values = [points[seed][k] for seed in seeds if not math.isnan(points[seed][k])]
            print(f"{way}: {verb} at {statistics.median(values):.0f} K (median of {len(values)} of {len(seeds)} runs), "
                  f"{min(values):.0f} to {max(values):.0f} K; run shown {points[int(shown_run().stem[-2:])][k]:.0f} K")


if __name__ == "__main__":
    main()
