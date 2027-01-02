"""Molecular dynamics of a Cu nanocluster (Mackay icosahedron, 147 or 561 atoms): melt it, then cool it until it crystallizes again.

Potential: effective medium theory (EMT, Jacobsen, Stoltze & Norskov 1996) as shipped with ASE, compiled (fast_emt.py), with
the cutoff set by copper (see potential_check.py).
Thermostat: Langevin. The temperature follows a piecewise-linear schedule (see SCHEDULES).

Freezing is partly chance, so every case in CASES is run with seeds 1 to 16. A run is saved as soon as it ends, and a run
that is already there with the same settings is not repeated: an interrupted set continues where it stopped. The analysis
scripts need all 16 seeds; --seeds with a smaller number is for a first try.

Output: animation/data/runs/cu<N>_<schedule>_s<seed>.npz with positions (frames x atoms x 3, Angstrom), time (ps), target
temperature (K) and instantaneous kinetic temperature (K) for every saved frame, plus the settings of the run as JSON.

Run:  python animation/crystallization_md.py [--seeds 16] [--jobs 4] [--force]
"""

from __future__ import annotations

import argparse
import json
import platform
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import UTC, datetime
from importlib.metadata import version
from multiprocessing import get_context
from pathlib import Path
from zipfile import BadZipFile

import numpy as np
from ase import units
from ase.calculators.emt import EMT
from ase.cluster import Icosahedron
from ase.constraints import FixCom
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import Stationary, ZeroRotation, thermalize_momenta
from fast_emt import FastEMT, check_against_ase

# (duration in ps, temperature at the end of the segment in K); the run starts at T_START.
T_START = 300.0
SCHEDULES = {
    # melt; 4 K/ps to 1000 K, then 1 K/ps through the whole freezing range to 300 K
    "slow-freeze": [
        (20.0, 300.0),    # equilibrate the Mackay icosahedron
        (60.0, 1400.0),   # heat well above the cluster's melting range
        (20.0, 1400.0),   # hold: fully liquid
        (100.0, 1000.0),
        (700.0, 300.0),
        (30.0, 300.0),    # hold
    ],
    # same heating; 2.75 K/ps all the way down
    "fast": [
        (20.0, 300.0),
        (60.0, 1400.0),
        (20.0, 1400.0),
        (400.0, 300.0),
        (30.0, 300.0),
    ],
}
CASES = [(6, "slow-freeze"), (6, "fast"), (4, "fast")]  # (icosahedral shells, schedule); 6 -> Cu561, 4 -> Cu147
SEEDS = range(1, 17)
DT_FS = 5.0
SAVE_EVERY = 100          # steps between saved frames (0.5 ps)
FRICTION_PER_FS = 0.02

RUNS = Path(__file__).resolve().parent / "data" / "runs"


def target_temperature(t_ps: float, schedule: list) -> float:
    t0, temp0 = 0.0, T_START
    for duration, temp1 in schedule:
        if t_ps <= t0 + duration:
            return temp0 + (temp1 - temp0) * (t_ps - t0) / duration
        t0, temp0 = t0 + duration, temp1
    return temp0


def settings(shells: int, name: str, seed: int, compiled: bool = True) -> dict:
    """Everything that decides the outcome of a run (up to round-off); stored with it and compared before a rerun."""
    return {"shells": shells, "schedule_name": name, "schedule": [list(part) for part in SCHEDULES[name]],
            "T_start_K": T_START, "dt_fs": DT_FS, "friction_per_fs": FRICTION_PER_FS, "save_every": SAVE_EVERY,
            "seed": seed,
            "potential": "EMT (ase.calculators.emt, asap_cutoff=True)" + ", compiled in fast_emt.py" * compiled}


def run_path(shells: int, name: str, seed: int, compiled: bool = True) -> Path:
    return RUNS / f"cu{len(Icosahedron('Cu', noshells=shells))}_{name}_s{seed:02d}{'' if compiled else '_ase'}.npz"


def is_done(shells: int, name: str, seed: int, compiled: bool = True) -> bool:
    """Whether the run is saved with the same settings; a damaged file counts as missing, so the run is repeated."""
    path = run_path(shells, name, seed, compiled)
    if not path.exists():
        return False
    try:
        with np.load(path) as saved:
            return json.loads(str(saved["settings"])) == settings(shells, name, seed, compiled)
    except (BadZipFile, EOFError, KeyError, ValueError):
        return False


def simulate(shells: int, name: str, seed: int, compiled: bool = True) -> tuple[str, float]:
    """One run from start to end, with the compiled EMT or ASE's own; saves it, returns the file name and the minutes it took."""
    t_wall = time.perf_counter()
    schedule = SCHEDULES[name]
    atoms = Icosahedron("Cu", noshells=shells)
    atoms.center(vacuum=10.0)
    atoms.calc = FastEMT(atoms) if compiled else EMT(asap_cutoff=True)
    atoms.set_constraint(FixCom())  # keep the cluster in place; ASE's recommended form

    rng = np.random.default_rng(seed)
    thermalize_momenta(atoms, temperature_K=T_START, rng=rng)
    Stationary(atoms)
    ZeroRotation(atoms)
    dyn = Langevin(atoms, DT_FS * units.fs, temperature_K=T_START,
                   friction=FRICTION_PER_FS / units.fs, rng=rng, fixcm=False)

    n_steps = round(sum(duration for duration, _ in schedule) * 1000.0 / DT_FS)
    frames, times, targets, kinetic = [], [], [], []
    for step in range(n_steps + 1):
        t_ps = step * DT_FS / 1000.0
        if step % SAVE_EVERY == 0:
            frames.append(atoms.get_positions().astype(np.float32))
            times.append(t_ps)
            targets.append(target_temperature(t_ps, schedule))
            kinetic.append(atoms.get_temperature())
        if step == n_steps:
            break
        dyn.set_temperature(temperature_K=target_temperature(t_ps, schedule))
        dyn.run(1)

    minutes = (time.perf_counter() - t_wall) / 60.0
    record = {"date_utc": datetime.now(UTC).isoformat(timespec="seconds"), "minutes": round(minutes, 2),
              "platform": platform.platform(), "python": platform.python_version(),
              **{package: version(package) for package in ("ase", "numba", "numpy")}}
    path = run_path(shells, name, seed, compiled)
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_suffix(".part")  # renamed when complete, so a file with the final name is never half written
    with open(part, "wb") as f:
        np.savez_compressed(f, positions=np.array(frames), time_ps=np.array(times), target_K=np.array(targets),
                            kinetic_K=np.array(kinetic), settings=json.dumps(settings(shells, name, seed, compiled)),
                            record=json.dumps(record))
    part.replace(path)
    return path.name, minutes


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--seeds", type=int, default=len(SEEDS), help="only seeds 1 to N of every case")
    parser.add_argument("--jobs", type=int, default=4, help="runs at the same time")
    parser.add_argument("--force", action="store_true", help="repeat runs that are already saved")
    args = parser.parse_args()

    for shells in sorted({shells for shells, _ in CASES}):
        check_against_ase(Icosahedron("Cu", noshells=shells))
    jobs = [(shells, name, seed) for shells, name in CASES for seed in SEEDS[:args.seeds]]
    todo = [job for job in jobs if args.force or not is_done(*job)]
    print(f"{len(jobs)} runs, {len(jobs) - len(todo)} already saved", flush=True)
    with ProcessPoolExecutor(args.jobs, mp_context=get_context("spawn")) as pool:
        for n, future in enumerate(as_completed([pool.submit(simulate, *job) for job in todo]), 1):
            name, minutes = future.result()
            print(f"{n}/{len(todo)}  {name}  {minutes:.1f} min", flush=True)


if __name__ == "__main__":
    main()
