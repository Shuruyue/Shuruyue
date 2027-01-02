"""How much the last digit matters: the `fast` run of Cu561 with seed 7 once more, with ASE's own EMT.

The compiled EMT (fast_emt.py) does the same arithmetic in another order, so its forces differ from ASE's in the last digits
only. Start, velocities, noise and schedule of the two runs are the same.

Output: animation/data/roundoff_check.csv, the kinetic temperature and the crystalline fraction (fcc + hcp + icosahedral) of
both runs in every saved frame.

Run:  python animation/roundoff_check.py   (after crystallization_md.py)

The run with ASE's EMT takes 1 to 2 h on one core. It is kept in animation/data/runs/ and not repeated.
"""

from __future__ import annotations

from crystallization_md import is_done, run_path, simulate
from seed_check import DATA, analyse, write_csv

JOB = (6, "fast", 7)  # icosahedral shells, schedule, seed


def main() -> None:
    if not is_done(*JOB):
        raise SystemExit(f"run crystallization_md.py first; {run_path(*JOB).name} is missing")
    if not is_done(*JOB, compiled=False):
        simulate(*JOB, compiled=False)
    compiled, ase = (analyse((*JOB, way))[1] for way in (True, False))
    rows = []
    for a, b in zip(compiled, ase, strict=True):
        ends = [f"{sum(float(frame[kind]) for kind in ('fcc', 'hcp', 'ico')):.4f}" for frame in (a, b)]
        rows.append({"time_ps": a["time_ps"], "target_K": a["target_K"], "kinetic_K_compiled": a["kinetic_K"],
                     "kinetic_K_ase": b["kinetic_K"], "crystalline_compiled": ends[0], "crystalline_ase": ends[1]})
    write_csv(DATA / "roundoff_check.csv", rows)
    print(f"{len(rows)} frames")


if __name__ == "__main__":
    main()
