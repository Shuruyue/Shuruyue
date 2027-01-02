"""The numbers in animation/README.md and in the header's caption against the committed data (standard library only).

Each value is recomputed from animation/data/*.csv and must appear in the text as printed there. The settings are read from
the scripts.
"""

from __future__ import annotations

import ast
import csv
import hashlib
import json
import math
import statistics
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
README = " ".join((ROOT / "animation" / "README.md").read_text(encoding="utf-8").split())  # line breaks do not matter
CAPTION = " ".join((ROOT / "README.md").read_text(encoding="utf-8").split())
CRYSTALLIZED = 0.10  # as in melting_freezing.py, see test_constants_of_the_scripts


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


def calls(script: str, name: str) -> list[dict]:
    """The keyword arguments of every call of `name` in a script."""
    tree = ast.parse((ROOT / "animation" / script).read_text(encoding="utf-8"))
    return [{k.arg: ast.unparse(k.value) for k in node.keywords} for node in ast.walk(tree)
            if isinstance(node, ast.Call) and ast.unparse(node.func) == name]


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


def hcp_shares(rows: list[dict[str, str]]) -> dict[str, float]:
    """hcp atoms among the crystalline ones, by seed, for the runs that count as crystallized."""
    return {row["seed"]: float(row["hcp"]) / float(row["crystalline"]) for row in rows if float(row["crystalline"]) > CRYSTALLIZED}


def fisher(a: int, n: int, b: int, m: int) -> float:
    """Two-sided p of Fisher's exact test for a of n against b of m."""
    def chance(k: int) -> float:
        return math.comb(n, k) * math.comb(m, a + b - k) / math.comb(n + m, a + b)
    every = [chance(k) for k in range(max(0, a + b - m), min(n, a + b) + 1)]
    return sum(p for p in every if p <= chance(a) * (1 + 1e-9))


def mann_whitney(x: list[float], y: list[float]) -> float:
    """Two-sided p of the Mann–Whitney test from the normal approximation with continuity correction."""
    n, m, u = len(x), len(y), sum((a > b) + (a == b) / 2 for a in x for b in y)
    return math.erfc((abs(u - n * m / 2) - 0.5) / math.sqrt(n * m * (n + m + 1) / 6))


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
        ends = [0.0]  # of the stages of the header's schedule, in ps; the last one is the hold at 300 K
        for duration, _ in settings("crystallization_md.py")["SCHEDULES"]["slow-freeze"]:
            ends.append(ends[-1] + duration)
        cls.stages = list(zip(ends[:-1], ends[1:]))
        cls.hold = cls.stages[-1]
        cls.points = {way: cls.set_points(way) for way in ("relaxed", "averaged")}

    @classmethod
    def set_points(cls, way: str) -> dict[str, tuple[float, float]]:
        """Melting and freezing set point of every slow-freeze run, defined as in melting_freezing.py."""
        points = {}
        cooling = [row for row in cls.counts if row["time_ps"] > 100]
        for seed in (row["seed"] for row in cls.slow):
            name = f"{way}_s{int(seed):02d}"
            melts = next(row["target_K"] for row in cls.counts if row["time_ps"] > 20 and row[name] < cls.counts[0][name] / 2)
            half = mean(row[name] for row in cooling if row["time_ps"] >= cls.hold[0]) / 2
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
                    f"({rate(slow, 1):.0f} K/ps) → hold {slow[2][0]:.0f} ps → cool at {rate(slow, 3):g} K/ps to {slow[3][1]:.0f} K "
                    f"and at {rate(slow, 4):g} K/ps to {slow[4][1]:.0f} K → hold {slow[5][0]:.0f} ps |")
        self.assertEqual(fast[:3], slow[:3])
        self.quoted(f"the same up to {sum(d for d, _ in fast[:3]):.0f} ps, then cool at {rate(fast, 3):g} K/ps to {fast[3][1]:.0f} K "
                    f"and hold {fast[4][0]:.0f} ps; also with Cu<sub>147</sub>")
        self.quoted(f"the end of a run is the mean over its final {slow[5][0]:.0f} ps at {slow[5][1]:.0f} K")
        self.assertEqual(code["CASES"], [(6, "slow-freeze"), (6, "fast"), (4, "fast")])
        self.quoted(f"{code['DT_FS']:.0f} fs; a frame is saved every {code['SAVE_EVERY']} steps "
                    f"({code['DT_FS'] * code['SAVE_EVERY'] / 1000:g} ps)")
        self.quoted(f"Langevin, friction {code['FRICTION_PER_FS']:g} fs<sup>-1</sup>")
        self.quoted(f"Friction {code['FRICTION_PER_FS']:g} fs<sup>-1</sup> (velocity relaxation time {1 / code['FRICTION_PER_FS']:.0f} fs)")
        # every run freezes in the slow stage: 1 K/ps is 10^12 K/s
        self.assertLess(max(self.points["averaged"][seed][1] for seed in self.frozen), slow[3][1])
        self.assertEqual(rate(slow, 4), 1)
        self.quoted("while it is cooled at 10<sup>12</sup> K/s")

    def test_potential_of_the_runs(self):
        self.quoted("with the cutoff set by copper (`asap_cutoff=True`, see \"Potential\" below)")
        self.assertEqual(calls("fast_emt.py", "EMT"), [{"asap_cutoff": "True"}] * 2)  # the parameters, and the comparison
        self.assertEqual(calls("crystallization_md.py", "EMT"), [{"asap_cutoff": "True"}])  # the run with ASE's own code
        source = (ROOT / "animation" / "crystallization_md.py").read_text(encoding="utf-8")
        self.assertIn('"potential": "EMT (ase.calculators.emt, asap_cutoff=True)"', source)  # stored with every run

    def test_constants_of_the_scripts(self):
        runs, freezing, check = (settings(f"{name}.py") for name in ("crystallization_md", "melting_freezing", "timestep_check"))
        self.assertEqual(freezing["CRYSTALLIZED"], CRYSTALLIZED)
        averaged = (freezing["AVERAGED_FRAMES"] - 1) * runs["DT_FS"] * runs["SAVE_EVERY"] / 1000
        self.quoted(f"on cooling, their positions are averaged over {averaged:g} ps")
        seeds = next(node.value for node in ast.parse((ROOT / "animation" / "crystallization_md.py").read_text(encoding="utf-8")).body
                     if isinstance(node, ast.Assign) and node.targets[0].id == "SEEDS")
        first, stop = map(ast.literal_eval, seeds.args)  # range(first, stop)
        self.quoted(f"| Seeds | {first} to {stop - 1} for every case")
        for rows in self.cases.values():
            self.assertEqual([int(row["seed"]) for row in rows], list(range(first, stop)))
        self.quoted(f"Checked with {check['RUN_PS']:g}-ps constant-energy runs of the {check['TEMPERATURE_K']:.0f} K liquid, "
                    f"{check['STARTS']} starts each")
        self.assertEqual(settings("seed_check.py")["HEADER_CASE"], (6, self.shown["schedule"]))
        shells, schedule, seed = settings("roundoff_check.py")["JOB"]
        self.assertEqual(shells, 6)
        self.quoted(f"The `{schedule}` run with seed {seed}, the seed of an earlier header, was also run with ASE's own EMT")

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
            self.assertAlmostEqual(mean(r[kind] for r in self.between(*self.hold)), float(self.shown[kind]), delta=1.1e-4)

    def test_caption(self):
        ends = [100 * float(row["crystalline"]) for row in self.slow]
        start = 100 * mean(map(crystalline, self.between(0, 20)))
        self.quoted(f"in {len(ends)} runs, {min(ends):.0f} to {max(ends):.0f} % of the atoms ended up crystalline "
                    f"({start:.0f} % at the start); this is the middle run, with {100 * float(self.shown['crystalline']):.0f} %",
                    CAPTION)
        self.quoted(f"a copper nanocluster of {self.shown['atoms']} atoms is heated to {max(r['target_K'] for r in self.frames):.0f} K, "
                    f"melts, and is cooled back to {self.frames[-1]['target_K']:.0f} K", CAPTION)

    def test_start_and_end_table(self):
        for label, window in (("Start, 300 K (mean over 0–20 ps)", (0, 20)),
                              (f"End, 300 K (mean over {self.hold[0]:.0f}–{self.hold[1]:.0f} ps)", self.hold)):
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
        self.quoted("wherever the line is drawn between 1 % and 50 %")
        for line in range(10, 501):
            self.assertGreater(above(self.slow, line / 1000), above(self.fast, line / 1000))
        self.quoted(f"({ten[2]} and {ten[1]} runs)")
        share = hcp_shares(self.slow)
        low, *_, high = sorted(share, key=share.get)
        self.quoted(f"between {100 * share[low]:.0f} % (seed {low}) and {100 * share[high]:.0f} % (seed {high}) of the "
                    f"crystalline atoms in the {ten[0]} `slow-freeze` runs that end above 10 %, with a median of "
                    f"{100 * statistics.median(share.values()):.0f} %, and {100 * share[self.shown['seed']]:.0f} % in the run shown")

    def test_earlier_sets(self):
        sets, schedule = {}, "slow stage of the schedule ended at 600 K, and the cluster was cooled at 3 K/ps from there"
        for row in load("earlier_sets.csv"):
            sets.setdefault(row["commit"], []).append(row)
        self.quoted(schedule)
        self.assertEqual(len(sets), 4)
        self.quoted("Four sets of 16 runs of Cu<sub>561</sub> exist with that schedule")
        names = {"silver": "silver (ASE's default)", "copper": "copper", "fast_emt": "`fast_emt.py`",
                 "asap3": "ASAP, with its own Langevin code"}
        frozen, medians, points = {}, {}, {}
        for commit, rows in sets.items():
            self.assertEqual([int(row["seed"]) for row in rows], list(range(1, 17)))
            self.assertEqual(len({(row["cutoff"], row["emt"]) for row in rows}), 1)
            share = hcp_shares(rows)
            frozen[commit], medians[commit] = len(share), 100 * statistics.median(float(row["crystalline"]) for row in rows)
            points[commit] = {row["seed"]: float(row["freezes_K"]) for row in rows if row["freezes_K"]}
            self.assertIn(set(points[commit]), (set(), set(share)))  # known for every run that crystallized, or for none
            link = f"[{commit}](https://github.com/Shuruyue/Shuruyue/tree/{commit}/animation)"
            self.quoted(f"| {link if commit != 'none' else 'none, this table only'} | {names[rows[0]['cutoff']]} | "
                        f"{names[rows[0]['emt']]} | {len(share)} | {medians[commit]:.1f} % | "
                        f"{100 * statistics.median(share.values()):.0f} % |")
        self.assertEqual(list(sets), ["978ba0c", "e4e30b8", "54daecc", "none"])
        self.quoted(f"only {frozen['54daecc']} and {frozen['none']} of 16 runs did so in two sets with the same cutoff")
        self.quoted(f"{medians['54daecc']:.1f} and {medians['none']:.1f} % in the two sets with the cutoff of copper")
        silver, copper = (list(hcp_shares(sets[one]).values()) + list(hcp_shares(sets[two]).values())
                          for one, two in (("978ba0c", "e4e30b8"), ("54daecc", "none")))
        now = list(hcp_shares(self.slow).values())
        middle = {name: 100 * statistics.median(share) for name, share in (("silver", silver), ("copper", copper), ("now", now))}
        self.quoted(f"With that of silver {len(silver)} of 32 runs end above 10 %, with that of copper {len(copper)} of 32 "
                    f"(p = {fisher(len(silver), 32, len(copper), 32):.2f}). The hcp share is {middle['silver']:.0f} % in the first and "
                    f"{middle['copper']:.0f} % in the second (p = {mann_whitney(silver, copper):.2f})")
        known = [list(values.values()) for values in points.values() if values]
        self.assertEqual([commit for commit, values in points.items() if values], ["e4e30b8", "none"])
        self.quoted(f"its median is {statistics.median(known[0]):.0f} K and {statistics.median(known[1]):.0f} K "
                    f"(p = {mann_whitney(*known):.2f})")
        self.quoted(f"down to 300 K, {len(now)} of 16 runs end above 10 %, down to 600 K {len(copper)} of 32 "
                    f"(p = {fisher(len(now), 16, len(copper), 32):.2f}), and the hcp share is {middle['now']:.0f} % and "
                    f"{middle['copper']:.0f} % (p = {mann_whitney(now, copper):.2f})")
        self.quoted(f"{sum(point < 600 for point in known[1])} of the {len(known[1])} runs that crystallized froze below 600 K, at "
                    f"{min(known[1]):.0f} K the latest")
        for p in (fisher(len(silver), 32, len(copper), 32), mann_whitney(silver, copper), mann_whitney(*known),
                  fisher(len(now), 16, len(copper), 32), mann_whitney(now, copper)):
            self.assertGreater(p, 0.05)
        self.quoted("None is below 0.05")

    def test_the_two_tests_of_significance(self):
        self.assertAlmostEqual(fisher(3, 4, 1, 4), 34 / 70)  # Fisher's tea tasting: 3 of 4 cups right
        self.assertAlmostEqual(fisher(0, 5, 5, 5), 2 / math.comb(10, 5))
        self.assertAlmostEqual(mann_whitney(range(10), range(10, 20)), 1.82672e-4, delta=1e-9)  # scipy.stats.mannwhitneyu
        self.assertAlmostEqual(mann_whitney(range(0, 20, 2), range(1, 21, 2)), 0.733730, delta=1e-6)

    def test_fractions_add_up(self):
        for name in ("seed_check.csv", "earlier_sets.csv"):
            for row in load(name):
                self.assertLess(abs(crystalline({k: float(row[k]) for k in ("fcc", "hcp", "ico")}) - float(row["crystalline"])), 2e-4)

    def test_headings_of_the_tables(self):
        for heading in ("| Crystalline fraction at the end, 16 seeds | median | lowest | highest | runs above 10 % |",
                        "| a-CNA fraction | fcc | hcp | icosahedral | other | crystalline |",
                        "| Set point at which the cluster | run shown | median | lowest | highest |",
                        "| Commit with the code | Cutoff set by | EMT code | runs above 10 % | crystalline at the end, median | "
                        "hcp among the crystalline atoms, median of the runs above 10 % |"):
            self.quoted(heading)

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
        interval = self.counts[-1]["time_ps"] - self.counts[-2]["time_ps"]  # on cooling; five values, see set_points
        self.quoted(f"averaged positions ({5 * interval:g} ps running mean of the count)")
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
        code = settings("crystallization_md.py")
        duration, hot = code["SCHEDULES"]["slow-freeze"][1]
        frame = (hot - code["T_START"]) / duration * code["DT_FS"] * code["SAVE_EVERY"] / 1000
        self.quoted(f"They melt at {melts:.0f} K instead of 1299 K in the median, and the set point rises by {frame:.0f} K from one "
                    "saved frame to the next")
        last = [row for row in self.counts if 600 <= row["target_K"] <= 604 and row["time_ps"] > 100]  # the last 5 ps above 600 K
        self.assertEqual(len(last), 5)
        crystals = sum(mean(row[f"averaged_s{int(run['seed']):02d}"] for row in last) > CRYSTALLIZED * 561 for run in self.slow)
        self.quoted(f"{crystals} of the {len(self.slow)} runs are more than 10 % crystalline (averaged positions), as many as before")

    def test_vibrations_hide_part_of_a_hot_crystal(self):
        now = next(r for r in self.frames if r["time_ps"] == 60)
        relaxed = next(r for r in self.counts if r["time_ps"] == 60)[f"relaxed_s{int(self.shown['seed']):02d}"]
        self.assertEqual(relaxed, self.counts[0][f"relaxed_s{int(self.shown['seed']):02d}"])  # still the whole crystal
        self.quoted(f"At 60 ps (set point {now['target_K']:.0f} K) panel c is down to {100 * crystalline(now):.0f} %, although "
                    f"the cluster still is the intact starting crystal ({100 * relaxed / 561:.0f} %)")

    def test_final_hold(self):
        begin, end = self.hold
        first, last = (100 * mean(map(crystalline, self.between(*window))) for window in ((begin, begin + 5), (end - 5, end)))
        self.assertEqual(f"{first:.1f}", f"{last:.1f}")
        self.quoted(f"it is {first:.1f} % in its first and in its last 5 ps")
        self.quoted("One atom is icosahedral in every frame of the final hold, as at the start. At the start it is the atom in "
                    "the middle of the cluster; in the final hold another atom is in the middle, and it is hcp.")
        for window, center in (((0, 20), "ico"), (self.hold, "hcp")):
            self.assertEqual({(round(561 * r["ico"]), r["center"]) for r in self.between(*window)}, {(1, center)})

    def test_bcc_atoms(self):
        bcc = [round(561 * r["bcc"]) for r in self.frames]
        self.quoted(f"at most {max(bcc)} atoms in any frame of the run shown ({mean(bcc):.1f} on average)")

    def test_the_last_digit_matters(self):
        rows = numbers("roundoff_check.csv")
        begin = sum(duration for duration, _ in settings("crystallization_md.py")["SCHEDULES"]["fast"][:-1])
        compiled, ase = (mean(r[f"crystalline_{name}"] for r in rows if r["time_ps"] >= begin) for name in ("compiled", "ase"))
        self.assertAlmostEqual(compiled, next(float(r["crystalline"]) for r in self.fast if r["seed"] == "7"), delta=1.1e-4)
        self.quoted(f"With ASE's EMT the run ended at {100 * ase:.1f} %, with the compiled one at {100 * compiled:.1f} %")
        apart = {r["time_ps"]: abs(r["kinetic_K_ase"] - r["kinetic_K_compiled"]) for r in rows}
        same = next(t for t, difference in apart.items() if difference > 0) - 0.5
        far = next(t for t, difference in apart.items() if difference > 50)
        self.quoted(f"the same to four decimals up to {same:.1f} ps, when the cluster has just melted, and {apart[far]:.0f} K "
                    f"apart at {far:g} ps")
        left = {r["time_ps"]: r["relaxed_s07"] for r in numbers("melting_freezing.csv")}  # slow-freeze, the same first 100 ps
        self.assertTrue(left[same] < 0.1 * left[0] and left[same - 5] > 0.5 * left[0])

    def test_thermostat_claims(self):
        self.quoted("within 15 K of the set point on average in every stage")
        for window in self.stages:
            self.assertLess(abs(mean(r["kinetic_K"] - r["target_K"] for r in self.between(*window))), 15)
        # freezing: from the first 5 ps with 1 % crystalline atoms on average to the end of the cooling
        def running(k: int, value) -> float:
            return mean(map(value, self.frames[k - 5:k + 6]))
        start = next(k for k in range(201, len(self.frames) - 5) if running(k, crystalline) > 0.01)
        end = next(k for k, r in enumerate(self.frames) if r["time_ps"] == self.hold[0])
        self.assertLess(max(abs(running(k, lambda r: r["kinetic_K"] - r["target_K"])) for k in range(start, end + 1)), 23)
        self.quoted("Averaged over 5 ps it stays within 23 K while the cluster freezes")

    def test_time_step_check(self):
        rows = numbers("timestep_check.csv")
        five, two = ([r for r in rows if r["dt_fs"] == dt] for dt in (5, 2))
        drift, scatter = ([r[key] for r in five] for key in ("drift_meV_per_atom_ps", "rms_meV_per_atom"))
        self.assertLess(abs(mean(drift)), 2 * statistics.stdev(drift) / len(drift) ** 0.5)
        self.quoted(f"{len(five)} starts each")
        self.quoted(f"no measurable drift ({mean(drift):.3f} ± {statistics.stdev(drift):.3f} meV/atom/ps, mean and ".replace("-", "−") +
                    f"standard deviation) and scatters {mean(scatter):.2f} meV/atom around its trend, against "
                    f"{mean(r['rms_meV_per_atom'] for r in two):.3f} at 2 fs")

    def test_potential_check(self):
        value = {(row["cutoff"], row["quantity"]): float(row["value"]) for row in load("potential_check.csv")}
        hcp, fault = ({cutoff: value[cutoff, quantity] for cutoff in ("ASE default", "copper")}
                      for quantity in ("energy of hcp relative to fcc", "intrinsic stacking-fault energy"))
        self.quoted(f"hcp copper is {hcp['copper']:.1f} meV/atom higher in energy than fcc, and an intrinsic stacking fault has "
                    f"{fault['copper']:.0f} mJ/m²")
        self.quoted(f"hcp is {-hcp['ASE default']:.1f} meV/atom lower than fcc and the fault has −{-fault['ASE default']:.0f} mJ/m²")


if __name__ == "__main__":
    unittest.main()
