"""The numbers in animation/README.md and in the header's caption against the committed data (standard library only).

Each value is recomputed from animation/data/*.csv and must appear in the text as printed there.
"""

from __future__ import annotations

import csv
import statistics
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
README = " ".join((ROOT / "animation" / "README.md").read_text(encoding="utf-8").split())  # line breaks do not matter
CAPTION = " ".join((ROOT / "README.md").read_text(encoding="utf-8").split())
CRYSTALLIZED = 0.10  # as in seed_check.py


def load(name: str) -> list[dict[str, str]]:
    with open(ROOT / "animation" / "data" / name, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def crystalline(row: dict[str, float]) -> float:
    return row["fcc"] + row["hcp"] + row["ico"]


def mean(values) -> float:
    values = list(values)
    return sum(values) / len(values)


class AnimationNumbers(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.frames = [{k: float(v) for k, v in row.items()} for row in load("header_run.csv")]
        cls.cases = {}
        for row in load("seed_check.csv"):
            cls.cases.setdefault((row["atoms"], row["schedule"]), []).append(row)
        cls.slow, cls.fast, cls.small = (cls.cases[key] for key in (
            ("561", "slow-freeze"), ("561", "fast"), ("147", "fast")))
        cls.shown = next(row for rows in cls.cases.values() for row in rows if row["header"])

    def quoted(self, text: str, where: str = README) -> None:
        self.assertIn(text, where)

    def between(self, start: float, end: float) -> list[dict[str, float]]:
        return [r for r in self.frames if start <= r["time_ps"] <= end]

    def test_the_header_shows_the_middle_run(self):
        self.assertEqual([len(rows) for rows in self.cases.values()], [16, 16, 16])
        self.assertIn(self.shown, self.slow)
        ends = [float(row["crystalline"]) for row in self.slow]
        self.assertEqual(float(self.shown["crystalline"]), statistics.median_low(ends))
        self.quoted(f"(seed {self.shown['seed']})")

    def test_header_run_is_the_run_marked_in_the_seed_table(self):
        end, start = self.between(700, 730), mean(map(crystalline, self.between(0, 20)))
        for kind in ("fcc", "hcp", "ico"):
            self.assertAlmostEqual(mean(r[kind] for r in end), float(self.shown[kind]), delta=1.1e-4)
        self.assertAlmostEqual(start, float(self.shown["start"]), delta=1.1e-4)
        melts = next(r["target_K"] for r in self.frames if r["time_ps"] > 20 and crystalline(r) < start / 2)
        self.assertEqual(f"{melts:.0f}", self.shown["melts_K"])
        values, half = [crystalline(r) for r in self.frames], float(self.shown["crystalline"]) / 2
        freezes = next(self.frames[k]["target_K"] for k in range(201, len(values) - 5)
                       if mean(values[k - 5:k + 6]) >= half)  # frame 200 is 100 ps, the end of the 1400 K hold
        self.assertEqual(f"{freezes:.0f}", self.shown["freezes_K"])

    def test_start_and_end_table(self):
        for label, window in (("Start, 300 K (mean over 0–20 ps)", (0, 20)), ("End, 300 K (mean over 700–730 ps)", (700, 730))):
            rows = self.between(*window)
            fcc, hcp, ico, other = (100 * mean(r[k] for r in rows) for k in ("fcc", "hcp", "ico", "other"))
            self.quoted(f"| {label} | {fcc:.1f} % | {hcp:.1f} % | {ico:.1f} % | {other:.1f} % | {fcc + hcp + ico:.1f} % |")

    def test_seed_table(self):
        for (atoms, schedule), rows in self.cases.items():
            ends = [float(row["crystalline"]) for row in rows]
            self.quoted(f"| Cu<sub>{atoms}</sub>, `{schedule}` | {100 * statistics.median(ends):.1f} % | "
                        f"{100 * min(ends):.1f} % | {100 * max(ends):.1f} % | {sum(v > CRYSTALLIZED for v in ends)} |")

    def test_temperature_table(self):
        for label, column in (("melts", "melts_K"), ("freezes", "freezes_K")):
            values = [float(row[column]) for row in self.slow if row[column]]
            self.quoted(f"| {self.shown[column]} K | {statistics.median(values):.0f} K | {min(values):.0f} K | "
                        f"{max(values):.0f} K |")
            if label == "freezes":
                self.assertEqual(len(values), sum(float(row["crystalline"]) > CRYSTALLIZED for row in self.slow))

    def test_text_about_the_sixteen_runs(self):
        above = [sum(float(row["crystalline"]) > CRYSTALLIZED for row in rows) for rows in (self.slow, self.fast, self.small)]
        self.quoted(f"{above[0]} of the 16 `slow-freeze` runs end above 10 %, against {above[1]} of the 16 `fast` runs")
        self.quoted(f"({above[2]} and {above[1]} runs)")
        self.quoted(f"of 16 runs, {above[0]} crystallized, and this is the middle one", CAPTION)
        share = {row["seed"]: float(row["hcp"]) / float(row["crystalline"]) for row in self.slow
                 if float(row["crystalline"]) > CRYSTALLIZED}
        low, high = min(share, key=share.get), max(share, key=share.get)
        self.quoted(f"between {100 * share[low]:.0f} % (seed {low}) and {100 * share[high]:.0f} % (seed {high}) of the "
                    f"crystalline atoms in the {above[0]} `slow-freeze` runs")
        self.quoted(f"and {100 * share[self.shown['seed']]:.0f} % in the run shown")

    def test_same_seed_with_the_other_emt(self):
        rows = [{k: float(v) for k, v in row.items()} for row in load("fast_s07_ase_emt.csv")]
        ase = mean(crystalline(r) for r in rows if r["time_ps"] >= 500)
        compiled = next(float(row["crystalline"]) for row in self.fast if row["seed"] == "7")
        self.assertGreater(ase, max(float(row["crystalline"]) for row in self.fast))
        self.quoted(f"With ASE's EMT the run ended at {100 * ase:.1f} %, more than any of the 16 `fast` runs above; "
                    f"with the compiled one at {100 * compiled:.1f} %")
        # same heating as the run shown, which has the same seed: identical in the table until the cluster has melted
        self.assertEqual([r for r in rows if r["time_ps"] <= 70], self.between(0, 70))

    def test_hysteresis_and_final_hold(self):
        melts, freezes = (statistics.median(float(row[column]) for row in self.slow if row[column])
                          for column in ("melts_K", "freezes_K"))
        self.quoted(f"The medians are {melts - freezes:.0f} K apart")
        first, last = (100 * mean(map(crystalline, self.between(*window))) for window in ((700, 705), (725, 730)))
        self.quoted(f"from {first:.1f} % in its first 5 ps to {last:.1f} % in its last 5 ps")

    def test_thermostat_claims(self):
        self.quoted("within 10 K of the set point on average in every stage, and within 22 K while the cluster freezes")
        for window in ((0, 20), (20, 80), (80, 100), (100, 200), (200, 600), (600, 700), (700, 730)):
            self.assertLess(abs(mean(r["kinetic_K"] - r["target_K"] for r in self.between(*window))), 10)
        # freezing: from the first 5 ps with 1 % crystalline atoms on average to the end of the cooling
        def running(k: int, value) -> float:
            return mean(map(value, self.frames[k - 5:k + 6]))
        start = next(k for k in range(201, len(self.frames) - 5) if running(k, crystalline) > 0.01)
        end = next(k for k, r in enumerate(self.frames) if r["time_ps"] == 700)
        self.assertLess(max(abs(running(k, lambda r: r["kinetic_K"] - r["target_K"])) for k in range(start, end + 1)), 22)

    def test_time_step_check(self):
        five, two = ({k: float(v) for k, v in row.items()} for row in load("timestep_check.csv"))
        self.quoted(f"drifts {five['drift_meV_per_atom_ps']:+.3f} meV/atom/ps and scatters "
                    f"{five['rms_meV_per_atom']:.2f} meV/atom around its trend at 5 fs, against "
                    f"−{abs(two['drift_meV_per_atom_ps']):.4f} and {two['rms_meV_per_atom']:.3f} at 2 fs")


if __name__ == "__main__":
    unittest.main()
