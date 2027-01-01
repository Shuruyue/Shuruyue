"""The numbers in animation/README.md and in the header's caption against the committed data (standard library only).

Each value is recomputed from animation/data/*.csv and must appear in the text as printed there. The settings are read from
the scripts.
"""

from __future__ import annotations

import ast
import csv
import hashlib
import json
import statistics
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
README = " ".join((ROOT / "animation" / "README.md").read_text(encoding="utf-8").split())  # line breaks do not matter
CAPTION = " ".join((ROOT / "README.md").read_text(encoding="utf-8").split())
CRYSTALLIZED = 0.10  # as in melting_freezing.py


def load(name: str) -> list[dict[str, str]]:
    with open(ROOT / "animation" / "data" / name, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def numbers(name: str) -> list[dict[str, float]]:
    return [{key: float(value) for key, value in row.items()} for row in load(name)]


def settings(script: str) -> dict:
    """The constants of a script, read without importing it (that needs ASE)."""
    found = {}
    for node in ast.parse((ROOT / "animation" / script).read_text(encoding="utf-8")).body:
        if isinstance(node, ast.Assign):
            try:
                found[node.targets[0].id] = ast.literal_eval(node.value)
            except ValueError:  # not a plain value
                continue
    return found


def webp(path: Path) -> tuple[int, int, int, float]:
    """Width, height, number of frames and duration (s) of an animated WebP file."""
    data, at, frames, milliseconds = path.read_bytes(), 12, 0, 0
    while at < len(data):
        kind, size = data[at:at + 4], int.from_bytes(data[at + 4:at + 8], "little")
        body = data[at + 8:at + 8 + size]
        if kind == b"VP8X":
            width, height = (1 + int.from_bytes(body[k:k + 3], "little") for k in (4, 7))
        elif kind == b"ANMF":
            frames, milliseconds = frames + 1, milliseconds + int.from_bytes(body[12:15], "little")
        at += 8 + size + size % 2
    return width, height, frames, milliseconds / 1000


def crystalline(row: dict[str, float]) -> float:
    return row["fcc"] + row["hcp"] + row["ico"]


def mean(values) -> float:
    values = list(values)
    return sum(values) / len(values)


class AnimationNumbers(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.frames = [{k: v if k == "center" else float(v) for k, v in row.items()} for row in load("header_run.csv")]
        cls.cases = {}
        for row in load("seed_check.csv"):
            cls.cases.setdefault((row["atoms"], row["schedule"]), []).append(row)
        cls.slow, cls.fast, cls.small = (cls.cases[key] for key in (
            ("561", "slow-freeze"), ("561", "fast"), ("147", "fast")))
        cls.shown = next(row for rows in cls.cases.values() for row in rows if row["header"])
        cls.frozen = [row["seed"] for row in cls.slow if float(row["crystalline"]) > CRYSTALLIZED]
        cls.counts = numbers("melting_freezing.csv")
        cls.points = {way: cls.set_points(way) for way in ("relaxed", "averaged")}

    @classmethod
    def set_points(cls, way: str) -> dict[str, tuple[float, float]]:
        """Melting and freezing set point of every slow-freeze run, defined as in melting_freezing.py."""
        points = {}
        cooling = [row for row in cls.counts if row["time_ps"] > 100]
        for seed in (row["seed"] for row in cls.slow):
            name = f"{way}_s{int(seed):02d}"
            melts = next(row["target_K"] for row in cls.counts if row["time_ps"] > 20 and row[name] < cls.counts[0][name] / 2)
            half = mean(row[name] for row in cooling if row["time_ps"] >= 700) / 2
            freezes = next(cooling[k]["target_K"] for k in range(2, len(cooling) - 2)
                           if mean(row[name] for row in cooling[k - 2:k + 3]) >= half)
            points[seed] = melts, freezes
        return points

    def quoted(self, text: str, where: str = README) -> None:
        self.assertIn(text, where)

    def between(self, start: float, end: float) -> list[dict]:
        return [r for r in self.frames if start <= r["time_ps"] <= end]

    def test_settings(self):
        code = settings("crystallization_md.py")
        slow, fast = code["SCHEDULES"]["slow-freeze"], code["SCHEDULES"]["fast"]
        def rate(schedule: list, k: int) -> float:
            return abs(schedule[k][1] - schedule[k - 1][1]) / schedule[k][0]
        self.quoted(f"| {code['T_START']:.0f} K for {slow[0][0]:.0f} ps → heat to {slow[1][1]:.0f} K over {slow[1][0]:.0f} ps "
                    f"({rate(slow, 1):.0f} K/ps) → hold {slow[2][0]:.0f} ps → cool at {rate(slow, 3):g} K/ps to {slow[3][1]:.0f} K, "
                    f"at {rate(slow, 4):g} K/ps to {slow[4][1]:.0f} K and at {rate(slow, 5):g} K/ps to {slow[5][1]:.0f} K → "
                    f"hold {slow[6][0]:.0f} ps |")
        self.assertEqual(fast[:3], slow[:3])
        self.quoted(f"the same up to {sum(d for d, _ in fast[:3]):.0f} ps, then cool at {rate(fast, 3):g} K/ps to {fast[3][1]:.0f} K "
                    f"and hold {fast[4][0]:.0f} ps; also with Cu<sub>147</sub>")
        self.assertEqual(code["CASES"], [(6, "slow-freeze"), (6, "fast"), (4, "fast")])
        self.quoted(f"{code['DT_FS']:.0f} fs; a frame is saved every {code['SAVE_EVERY']} steps "
                    f"({code['DT_FS'] * code['SAVE_EVERY'] / 1000:g} ps)")
        self.quoted(f"Langevin, friction {code['FRICTION_PER_FS']:g} fs<sup>-1</sup>")
        self.quoted(f"Friction {code['FRICTION_PER_FS']:g} fs<sup>-1</sup> (velocity relaxation time {1 / code['FRICTION_PER_FS']:.0f} fs)")
        # the rates at which the runs freeze: 1 K/ps is 10^12 K/s
        ends = {(slow[k - 1][1], slow[k][1]): rate(slow, k) for k in (3, 4, 5)}
        rates = {r for (high, low), r in ends.items() for seed in self.frozen if low < self.points["averaged"][seed][1] <= high}
        self.quoted(f"while it is cooled at {min(rates):g} to {max(rates):g} × 10<sup>12</sup> K/s")

    def test_picture_files(self):
        for name in ("light", "dark"):
            width, height, frames, seconds = webp(ROOT / "assets" / f"crystallization-{name}.webp")
            self.quoted(f"{frames} frames at {frames / seconds:.0f} frames/s, {width} × {height} pixels shown at "
                        f"{width // 2} × {height // 2}")
        self.quoted(f'width="{width // 2}"', CAPTION)
        # written by render_header.py --header: the pictures were drawn from the committed table
        record = json.loads((ROOT / "animation" / "data" / "header_render.json").read_text(encoding="utf-8"))
        self.assertEqual(record["run"], f"cu{self.shown['atoms']}_{self.shown['schedule']}_s{int(self.shown['seed']):02d}")
        for name, digest in record["sha256"].items():
            folder = ROOT / "assets" if name.endswith(".webp") else ROOT / "animation" / "data"
            self.assertEqual(hashlib.sha256((folder / name).read_bytes()).hexdigest(), digest, name)

    def test_interior_atoms(self):
        def atoms(shells: int) -> int:  # of a Mackay icosahedron, counted as in ASE: one shell is one atom
            return (10 * shells**3 - 15 * shells**2 + 11 * shells - 3) // 3
        (large, inside), (small, inside_small) = ((atoms(n), atoms(n - 1)) for n in (6, 4))
        on_axes = 12 * 4  # inside, on the six five-fold axes: four on each side of the center
        self.quoted("(`ase.cluster.Icosahedron`, 6 shells)")
        self.quoted(f"{inside} of {large} atoms ({100 * inside / large:.0f} %), against {inside_small} of {small} "
                    f"({100 * inside_small / small:.0f} %)")
        self.quoted(f'the {large - inside + on_axes} "other" atoms are the {large - inside} surface atoms plus the {on_axes} interior atoms')
        self.quoted(f"so its {inside} interior atoms ({100 * inside / large:.0f} %) are about the most")
        self.quoted(f"the interior-atom fraction ({100 * inside / large:.0f} %)")
        self.quoted(f"{large - inside} of the {large} atoms ({100 * (large - inside) / large:.0f} %) here")
        self.assertEqual(self.counts[0]["relaxed_s01"], inside - on_axes)

    def test_the_header_shows_the_middle_run(self):
        self.assertEqual([len(rows) for rows in self.cases.values()], [16, 16, 16])
        self.assertIn(self.shown, self.slow)
        ends = [float(row["crystalline"]) for row in self.slow]
        self.assertEqual(float(self.shown["crystalline"]), statistics.median_low(ends))
        self.quoted(f"(seed {self.shown['seed']})")
        middle_fast = statistics.median_low(float(row["crystalline"]) for row in self.fast)
        self.quoted(f"The middle `fast` run ends at {100 * middle_fast:.0f} %")

    def test_header_run_is_the_run_marked_in_the_seed_table(self):
        for kind in ("fcc", "hcp", "ico"):
            self.assertAlmostEqual(mean(r[kind] for r in self.between(700, 730)), float(self.shown[kind]), delta=1.1e-4)

    def test_caption(self):
        ends = [100 * float(row["crystalline"]) for row in self.slow]
        start = 100 * mean(map(crystalline, self.between(0, 20)))
        self.quoted(f"in {len(ends)} runs, {min(ends):.0f} to {max(ends):.0f} % of the atoms ended up crystalline "
                    f"({start:.0f} % at the start); this is the middle run, with {100 * float(self.shown['crystalline']):.0f} %",
                    CAPTION)
        self.quoted(f"a copper nanocluster of {self.shown['atoms']} atoms is heated to {max(r['target_K'] for r in self.frames):.0f} K, "
                    f"melts, and is cooled back to {self.frames[-1]['target_K']:.0f} K", CAPTION)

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

    def test_text_about_the_sixteen_runs(self):
        def above(rows: list[dict], line: float) -> int:
            return sum(float(row["crystalline"]) > line for row in rows)
        ten = [above(rows, 0.10) for rows in (self.slow, self.fast, self.small)]
        self.quoted(f"{ten[0]} of the 16 `slow-freeze` runs end above 10 %, against {ten[1]} of the 16 `fast` runs; above 5 % "
                    f"it is {above(self.slow, .05)} against {above(self.fast, .05)}, above 30 % {above(self.slow, .3)} against "
                    f"{above(self.fast, .3)}.")
        self.quoted("wherever the line is drawn between 2 % and 50 %")
        for line in range(20, 501):
            self.assertGreater(above(self.slow, line / 1000), above(self.fast, line / 1000))
        self.quoted(f"({ten[2]} and {ten[1]} runs)")
        share = {row["seed"]: float(row["hcp"]) / float(row["crystalline"]) for row in self.slow if row["seed"] in self.frozen}
        low, *_, high = sorted(share, key=share.get)
        self.quoted(f"between {100 * share[low]:.0f} % (seed {low}) and {100 * share[high]:.0f} % (seed {high}) of the "
                    f"crystalline atoms in the {ten[0]} `slow-freeze` runs that end above 10 %, with a median of "
                    f"{100 * statistics.median(share.values()):.0f} %, and {100 * share[self.shown['seed']]:.0f} % in the run shown")
        self.quoted(f"not clearly lower than the {100 * statistics.median(share.values()):.0f} % above")
        rank = sorted(share.values(), reverse=True).index(share[self.shown["seed"]])
        self.quoted(f"is the {('highest', 'second highest', 'third highest')[rank]} of the {len(share)} runs that end above 10 %")

    def test_melting_and_freezing(self):
        melts, freezes = ({way: {seed: points[seed][k] for seed in seeds} for way, points in self.points.items()}
                          for k, seeds in ((0, [row["seed"] for row in self.slow]), (1, self.frozen)))
        for label, values in ((f"melts: half of the crystalline atoms are gone ({len(self.slow)} runs)", melts["relaxed"]),
                              (f"freezes: half of their final number is there (the {len(self.frozen)} runs above 10 %)",
                               freezes["averaged"])):
            self.quoted(f"| {label} | {values[self.shown['seed']]:.0f} K | {statistics.median(values.values()):.0f} K | "
                        f"{min(values.values()):.0f} K | {max(values.values()):.0f} K |")
        median = {name: statistics.median(values.values()) for name, values in (
            ("melts", melts["relaxed"]), ("freezes", freezes["averaged"]),
            ("melts, other count", melts["averaged"]), ("freezes, other count", freezes["relaxed"]))}
        self.quoted(f"The medians are {median['melts'] - median['freezes']:.0f} K apart")
        self.quoted(f"(melting at {median['melts, other count']:.0f} K, median)")
        self.quoted(f"(freezing at {median['freezes, other count']:.0f} K)")
        self.quoted(f"until no force exceeds {settings('melting_freezing.py')['F_MAX']} eV/Å")

    def test_correction(self):
        old = numbers("fast_s07_ase_emt.csv")
        start, end = (mean(crystalline(r) for r in old if first <= r["time_ps"] <= last) for first, last in ((0, 20), (500, 530)))
        half_gone = next(r for r in old if r["time_ps"] > 20 and crystalline(r) < start / 2)
        half_back = next(r for r in old if r["time_ps"] > 100 and crystalline(r) > end / 2)
        self.quoted(f"gave {half_gone['target_K']:.0f} K for melting, about "
                    f"{round(half_gone['target_K'] - half_back['target_K'], -1):.0f} K above freezing")
        self.quoted(f"{half_gone['target_K']:.0f} K was the first set point at which a-CNA found less than half")
        # at that set point the crystal is still whole in every run
        relaxed = next(r for r in self.counts if r["time_ps"] == half_gone["time_ps"])
        for seed in (row["seed"] for row in self.slow):
            self.assertEqual(relaxed[f"relaxed_s{int(seed):02d}"], self.counts[0][f"relaxed_s{int(seed):02d}"])
        melts = statistics.median(self.points["relaxed"][row["seed"]][0] for row in self.slow)
        freezes = statistics.median(self.points["averaged"][seed][1] for seed in self.frozen)
        self.quoted(f"the cluster melts at {melts:.0f} K and freezes at {freezes:.0f} K, {melts - freezes:.0f} K apart")

    def test_vibrations_hide_part_of_a_hot_crystal(self):
        now = next(r for r in self.frames if r["time_ps"] == 60)
        relaxed = next(r for r in self.counts if r["time_ps"] == 60)[f"relaxed_s{int(self.shown['seed']):02d}"]
        self.assertEqual(relaxed, self.counts[0][f"relaxed_s{int(self.shown['seed']):02d}"])  # still the whole crystal
        self.quoted(f"At 60 ps (set point {now['target_K']:.0f} K) panel c is down to {100 * crystalline(now):.0f} %, although "
                    f"the cluster still is the intact starting crystal ({100 * relaxed / 561:.0f} %)")

    def test_final_hold(self):
        first, last = (100 * mean(map(crystalline, self.between(*window))) for window in ((700, 705), (725, 730)))
        self.quoted(f"from {first:.1f} % in its first 5 ps to {last:.1f} % in its last 5 ps")
        self.quoted("The atom in the middle of the cluster is fcc in every frame of the final hold")
        self.assertEqual({r["center"] for r in self.between(700, 730)}, {"fcc"})
        self.quoted("In the starting icosahedron it is icosahedral, and the only atom that is")
        self.assertEqual((self.frames[0]["center"], round(561 * self.frames[0]["ico"])), ("ico", 1))

    def test_bcc_atoms(self):
        bcc = [round(561 * r["bcc"]) for r in self.frames]
        self.quoted(f"at most {max(bcc)} atoms in any frame of the run shown ({mean(bcc):.1f} on average)")

    def test_same_seed_with_the_other_emt(self):
        rows = numbers("fast_s07_ase_emt.csv")
        ase = mean(crystalline(r) for r in rows if r["time_ps"] >= 500)
        compiled = next(float(row["crystalline"]) for row in self.fast if row["seed"] == "7")
        self.assertGreater(ase, max(float(row["crystalline"]) for row in self.fast))
        self.quoted(f"With ASE's EMT the run ended at {100 * ase:.1f} %, more than any of the 16 `fast` runs above; "
                    f"with the compiled one at {100 * compiled:.1f} %")
        # the run shown has the same seed and, up to 100 ps, the same schedule
        self.assertEqual(self.shown["seed"], "7")
        apart = [(r["time_ps"], abs(r["kinetic_K"] - s["kinetic_K"])) for r, s in zip(rows, self.frames) if r["time_ps"] <= 100]
        same = [t for t, difference in apart if difference == 0]
        self.assertEqual(same, [t for t, _ in apart][:len(same)])
        self.quoted(f"the same to every stored digit up to {same[-1]:.1f} ps and {dict(apart)[81.0]:.0f} K apart at 81 ps")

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
        rows = numbers("timestep_check.csv")
        five, two = ([r for r in rows if r["dt_fs"] == dt] for dt in (5, 2))
        drift, scatter = ([r[key] for r in five] for key in ("drift_meV_per_atom_ps", "rms_meV_per_atom"))
        self.assertLess(abs(mean(drift)), 2 * statistics.stdev(drift) / len(drift) ** 0.5)
        self.quoted(f"{len(five)} starts each")
        self.quoted(f"no measurable drift (−{abs(mean(drift)):.3f} ± {statistics.stdev(drift):.3f} meV/atom/ps, mean and "
                    f"standard deviation) and scatters {mean(scatter):.2f} meV/atom around its trend, against "
                    f"{mean(r['rms_meV_per_atom'] for r in two):.3f} at 2 fs")

    def test_potential_check(self):
        value = {(row["cutoff"], row["quantity"]): float(row["value"]) for row in load("potential_check.csv")}
        hcp, fault = ({cutoff: value[cutoff, quantity] for cutoff in ("ASE default", "copper")}
                      for quantity in ("energy of hcp relative to fcc", "intrinsic stacking-fault energy"))
        self.quoted(f"hcp copper is {-hcp['ASE default']:.1f} meV/atom lower in energy than fcc, and an intrinsic stacking "
                    f"fault has −{-fault['ASE default']:.0f} mJ/m²")
        self.quoted(f"hcp is {hcp['copper']:.1f} meV/atom higher than fcc and the fault has {fault['copper']:.0f} mJ/m²")


if __name__ == "__main__":
    unittest.main()
