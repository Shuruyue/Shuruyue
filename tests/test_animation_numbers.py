"""The numbers in animation/README.md against the committed data (standard library only).

Each value is recomputed from animation/data/*.csv and must appear in the README as printed there.
"""

from __future__ import annotations

import csv
import statistics
import unittest
from pathlib import Path

ANIMATION = Path(__file__).resolve().parent.parent / "animation"
README = " ".join((ANIMATION / "README.md").read_text(encoding="utf-8").split())  # line breaks do not matter


def load(name: str) -> list[dict[str, float]]:
    with open(ANIMATION / "data" / name, encoding="utf-8", newline="") as f:
        return [{k: float(v) for k, v in row.items()} for row in csv.DictReader(f)]


def crystalline(row: dict[str, float]) -> float:
    return row["fcc"] + row["hcp"] + row["ico"]


def mean(values) -> float:
    values = list(values)
    return sum(values) / len(values)


def between(rows: list[dict[str, float]], start: float, end: float) -> list[dict[str, float]]:
    return [r for r in rows if start <= r["time_ps"] <= end]


class AnimationNumbers(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.run561 = load("cu561_cna_fractions.csv")
        cls.start = mean(map(crystalline, between(cls.run561, 0, 20)))
        cls.end = mean(map(crystalline, between(cls.run561, 500, 530)))

    def quoted(self, text: str) -> None:
        self.assertIn(text, README)

    def test_start_and_end_table(self):
        for label, window in (("Start, 300 K (mean over 0–20 ps)", (0, 20)), ("End, 300 K (mean over 500–530 ps)", (500, 530))):
            rows = between(self.run561, *window)
            fcc, hcp, ico, other = (100 * mean(r[k] for r in rows) for k in ("fcc", "hcp", "ico", "other"))
            self.quoted(f"| {label} | {fcc:.1f} % | {hcp:.1f} % | {ico:.1f} % (1 atom) | {other:.1f} % | "
                        f"{fcc + hcp + ico:.1f} % |")

    def test_melting(self):
        heating = between(self.run561, 20, 80)
        half = next(r["target_K"] for r in heating if crystalline(r) < self.start / 2)
        gone = next(r["target_K"] for r in heating if crystalline(r) < 0.01)
        most = max(crystalline(r) for r in between(self.run561, 80, 100))
        self.quoted(f"falls to half its start value at {half:.0f} K and below 1 % at {gone:.0f} K")
        self.quoted(f"never exceeds {100 * most:.1f} %")

    def test_freezing_and_hysteresis(self):
        cooling = between(self.run561, 100, 500)
        first = {f: next(r["target_K"] for r in cooling if crystalline(r) > f * scale)
                 for f, scale in ((0.01, 1.0), (0.5, self.end), (0.9, self.end))}
        self.quoted(f"passes 1 % at {first[0.01]:.0f} K, reaches half its final value at {first[0.5]:.0f} K and "
                    f"90 % at {first[0.9]:.0f} K")
        half_melted = next(r["target_K"] for r in between(self.run561, 20, 80) if crystalline(r) < self.start / 2)
        self.quoted(f"about {round(half_melted - first[0.5], -1):.0f} K apart")

    def test_thermostat_claims(self):
        self.quoted("within 10 K of the set point on average in every stage, and within 18 K while the cluster freezes")
        for window in ((0, 20), (20, 80), (80, 100), (100, 500), (500, 530)):
            self.assertLess(abs(mean(r["kinetic_K"] - r["target_K"] for r in between(self.run561, *window))), 10)
        # freezing: 1 % to 90 % of the final crystalline fraction; running mean over 5 ps (11 frames)
        dev = [(r["time_ps"], r["kinetic_K"] - r["target_K"]) for r in self.run561]
        t_freeze = [r["time_ps"] for r in between(self.run561, 100, 500)
                    if crystalline(r) > 0.01 and crystalline(r) < 0.9 * self.end]
        running = [abs(mean(d for _, d in dev[k - 5:k + 6])) for k in range(5, len(dev) - 5)
                   if t_freeze[0] <= dev[k][0] <= t_freeze[-1]]
        self.assertLess(max(running), 18)

    def test_other_runs(self):
        small, slow = load("cu147_cna_fractions.csv"), load("cu561_slowfreeze_cna_fractions.csv")
        self.quoted(f"ended with {100 * mean(map(crystalline, between(small, 500, 530))):.1f} % crystalline atoms "
                    f"({100 * mean(map(crystalline, between(small, 0, 20))):.0f} % at the start)")
        self.assertEqual(between(self.run561, 0, 100), between(slow, 0, 100))
        self.assertLess(max(crystalline(r) for r in slow if r["time_ps"] >= 100 and r["target_K"] >= 600), 0.03)
        self.quoted(f"ended at {100 * mean(map(crystalline, between(slow, 700, 730))):.1f} % at 300 K")

    def test_seed_check(self):
        with open(ANIMATION / "data" / "seed_check.csv", encoding="utf-8", newline="") as f:
            runs = list(csv.DictReader(f))
        ends = {}
        for run in runs:
            ends.setdefault((run["atoms"], run["schedule"]), []).append(float(run["crystalline"]))
        for (atoms, schedule), values in ends.items():
            self.assertEqual(len(values), 16)
            self.quoted(f"| Cu<sub>{atoms}</sub>, `{schedule}` | {100 * statistics.median(values):.1f} % | "
                        f"{100 * min(values):.1f} % | {100 * max(values):.1f} % | {sum(v > 0.1 for v in values)} |")
        fast, slow, small = (ends[key] for key in (("561", "fast"), ("561", "slow-freeze"), ("147", "fast")))
        above = [sum(v > 0.1 for v in values) for values in (fast, slow, small)]
        self.quoted(f"ended at {100 * self.end:.1f} %, more than any of the 16 `fast` runs, most of which")
        self.assertGreater(self.end, max(fast))
        self.assertLess(above[0], 8)
        self.quoted(f"{above[1]} of the 16 `slow-freeze` runs end above 10 %, against {above[0]} of the 16 `fast` runs")
        self.quoted("Cu<sub>147</sub> ends above 10 % as often as Cu<sub>561</sub>")
        self.assertEqual(above[2], above[0])

    def test_time_step_check(self):
        five, two = load("timestep_check.csv")
        self.quoted(f"drifts {five['drift_meV_per_atom_ps']:+.3f} meV/atom/ps and scatters "
                    f"{five['rms_meV_per_atom']:.2f} meV/atom around its trend at 5 fs, against "
                    f"−{abs(two['drift_meV_per_atom_ps']):.4f} and {two['rms_meV_per_atom']:.3f} at 2 fs")


if __name__ == "__main__":
    unittest.main()
