# animation

The header of the profile is a molecular dynamics simulation, not a drawing: a copper nanocluster is
melted and then cooled until it crystallizes again.

| Step | Script | Output |
|---|---|---|
| 1. Simulate | `crystallization_md.py` | `data/runs/*.npz`: 48 runs, 16 seeds for each of three cases (positions, time, temperatures, settings; not committed, 294 MB) |
| 2. Analyze | `seed_check.py` | `data/seed_check.csv` (how every run ends) and `data/header_run.csv` (every frame of the run shown) |
| 3. Melting and freezing | `melting_freezing.py` | `data/melting_freezing.csv` (crystalline atoms against time, vibrations removed, 16 runs) |
| 4. Render | `render_header.py --header` | `../assets/crystallization-{light,dark}.webp` and `data/header_render.json`, their hashes and the table's (without `--header`: `data/header-{light,dark}.webp`, not committed) |
| Checks | `timestep_check.py`, `potential_check.py`, `roundoff_check.py` | `data/timestep_check.csv` (constant-energy runs), `data/potential_check.csv` (fcc against hcp, stacking fault), `data/roundoff_check.csv` (one run with ASE's own code) |

A run is saved as soon as it ends, so an interrupted set continues where it stopped, and a new look for the
header needs step 4 only. Two tables are not written by these scripts: `data/earlier_sets.csv` (see "Earlier sets") and
`data/fast_s07_ase_emt.csv`, the run behind the correction of December 26, 2026.

## Simulation

| Setting | Value |
|---|---|
| System | Cu<sub>561</sub>, started as a Mackay icosahedron (`ase.cluster.Icosahedron`, 6 shells), in vacuum |
| Potential | effective medium theory, EMT ([Jacobsen, Stoltze & Nørskov, *Surf. Sci.* 366, 394, 1996](https://doi.org/10.1016/0039-6028%2896%2900816-3)), as shipped with ASE, with the cutoff set by copper (`asap_cutoff=True`, see "Potential" below), but compiled with numba (`fast_emt.py`): equal to round-off, which is checked before the runs, and about 45 times faster per time step |
| Thermostat | Langevin, friction 0.02 fs<sup>-1</sup>, center of mass fixed with `FixCom` |
| Time step | 5 fs; a frame is saved every 100 steps (0.5 ps). Checked with 2-ps constant-energy runs of the 1400 K liquid, 12 starts each (`timestep_check.py`): at 5 fs the total energy has no measurable drift (−0.002 ± 0.005 meV/atom/ps, mean and standard deviation) and scatters 0.05 meV/atom around its trend, against 0.007 at 2 fs |
| Schedule of the header (`slow-freeze`) | 300 K for 20 ps → heat to 1400 K over 60 ps (18 K/ps) → hold 20 ps → cool at 4 K/ps to 1000 K and at 1 K/ps to 300 K → hold 30 ps |
| For comparison (`fast`) | the same up to 100 ps, then cool at 2.75 K/ps to 300 K and hold 30 ps; also with Cu<sub>147</sub> |
| Seeds | 1 to 16 for every case (velocities and Langevin noise) |

## Analysis and rendering

- Structure: adaptive common neighbor analysis (a-CNA) in OVITO, on the whole cluster, every saved frame, with
  the atoms where they are at that moment. Colors: fcc green, hcp red, icosahedral yellow, other grey. bcc,
  which a-CNA assigns to at most 28 atoms in any frame of the run shown (2.5 on average), is counted and
  colored as other.
- Vibrations hide part of a hot crystal from a-CNA. At 60 ps (set point 1033 K) panel c is down to 24 %,
  although the cluster still is the intact starting crystal (47 %). The melting and freezing temperatures below
  therefore come from counts without vibrations (`melting_freezing.py`): on heating, the atoms are relaxed until no
  force exceeds 0.05 eV/Å; on cooling, their positions are averaged over 1 ps.
- Picture: each frame is centered and its rigid rotation relative to the previous frame removed (Kabsch);
  the cluster is then turned once around the vertical axis per loop, cut in half facing the camera so the
  inside shows, and ray traced with OVITO's Tachyon renderer (ambient occlusion).
- The picture is panel a of a figure laid out like a journal figure (panel letters, axis titles with italic
  symbols and units in brackets, outward ticks, no grid, Arial). Panels b and c are drawn from
  `data/header_run.csv`, up to the current frame: (b) the thermostat set point (blue, read out as
  T<sub>set</sub>; a thin line shows the rest of the schedule) and the cluster's instantaneous kinetic
  temperature (grey); (c) the fcc, hcp and icosahedral fractions and their sum, under a dashed line at the
  interior-atom fraction (55 %), about the most that can be crystalline.
- Output: 120 frames at 12 frames/s, 1680 × 560 pixels shown at 840 × 280. Twice the display size keeps it
  sharp on high-density screens, and lossy WebP (quality 80) stores color at half resolution, which then
  still matches a standard screen's pixels. The chart is drawn at twice that again and scaled down.

## Results

"Crystalline" means fcc + hcp + icosahedral, and the end of a run is the mean over its final 30 ps at 300 K.
`tests/test_animation_numbers.py` recomputes the numbers of this section from the committed CSV files.

### How much is chance

Freezing starts with a random event (nucleation), so one schedule ends differently with every seed:

| Crystalline fraction at the end, 16 seeds | median | lowest | highest | runs above 10 % |
|---|---|---|---|---|
| Cu<sub>561</sub>, `slow-freeze` | 44.6 % | 8.0 % | 51.0 % | 15 |
| Cu<sub>561</sub>, `fast` | 5.1 % | 0.5 % | 49.8 % | 5 |
| Cu<sub>147</sub>, `fast` | 3.1 % | 0.4 % | 27.1 % | 6 |

- **The header shows the middle run** (seed 2): the 16 `slow-freeze` runs sorted by their crystalline fraction at
  the end, the lower of the two in the middle.
- **The schedule is the favorable one,** chosen because most of its runs crystallize. With a slow stage that ended at
  600 K only 12 and 10 of 16 runs did so in two sets with the same cutoff (see "Earlier sets"). The middle `fast` run
  ends at 5 %.
- **Slower cooling helps,** wherever the line is drawn between 1 % and 50 %: 15 of the 16 `slow-freeze` runs end
  above 10 %, against 5 of the 16 `fast` runs; above 5 % it is 16 against 9, above 30 % 14 against 1.
- **Size matters less here.** Cu<sub>147</sub> ends above 10 % about as often as Cu<sub>561</sub> with the same
  schedule (6 and 5 runs). The header shows the larger cluster because more of it is interior, where a-CNA can
  recognize a crystal: 309 of 561 atoms (55 %), against 55 of 147 (37 %).
- **What forms is chance, too.** hcp atoms, which in an fcc metal mark twin boundaries and stacking faults, are
  between 23 % (seed 11) and 66 % (seed 12) of the crystalline atoms in the 15 `slow-freeze` runs that end above
  10 %, with a median of 50 %, and 55 % in the run shown.
- **Even the last digit matters.** The `fast` run with seed 7, the seed of an earlier header, was also run with ASE's
  own EMT, which differs from the compiled one by round-off only (`roundoff_check.py`). The kinetic temperatures of
  the two are the same to four decimals up to 75.5 ps, when the cluster has just melted, and 60 K apart at 82 ps.
  With ASE's EMT the run ended at 30.3 %, with the compiled one at 49.8 %.

### The run shown

| a-CNA fraction | fcc | hcp | icosahedral | other | crystalline |
|---|---|---|---|---|---|
| Start, 300 K (mean over 0–20 ps) | 14.3 % | 32.1 % | 0.2 % | 53.5 % | 46.5 % |
| End, 300 K (mean over 900–930 ps) | 20.1 % | 24.3 % | 0.2 % | 55.4 % | 44.6 % |

Only interior atoms can count as crystalline, because a-CNA needs a full shell of neighbors. In the perfect
starting icosahedron the 300 "other" atoms are the 252 surface atoms plus the 48 interior atoms on its six
five-fold axes (four on each side of the center), so its 309 interior atoms (55 %) are about the most that
can be crystalline.

| Set point at which the cluster | run shown | median | lowest | highest |
|---|---|---|---|---|
| melts: half of the crystalline atoms are gone (16 runs) | 1327 K | 1304 K | 1253 K | 1336 K |
| freezes: half of their final number is there (the 15 runs above 10 %) | 623 K | 576 K | 492 K | 643 K |

Melting is counted with relaxed atoms, freezing with averaged positions (5 ps running mean of the count). The other
way round, both come early: averages still contain part of the vibrations (melting at 1194 K, median), and relaxing
completes a crystal that has only begun to grow (freezing at 596 K).

- **Hysteresis.** The medians are 728 K apart: the crystal survives far above the temperature at which the liquid
  freezes again. The gap depends on both rates; the equilibrium melting point of this cluster lies in between and was
  not computed.
- **Settled at the end.** The crystalline fraction no longer changes during the final hold: it is 44.6 % in its first
  and in its last 5 ps.
- **The center of an icosahedron again, but not in the middle.** One atom is icosahedral in every frame of the final
  hold, as at the start. At the start it is the atom in the middle of the cluster; in the final hold another atom is in the
  middle, and it is hcp.
- **Temperatures are set points.** The kinetic temperature is within 15 K of the set point on average in every stage.
  Averaged over 5 ps it stays within 23 K while the cluster freezes, so the thermostat absorbs the latent heat as it
  is released.

### Earlier sets

Before January 2027 the slow stage of the schedule ended at 600 K, and the cluster was cooled at 3 K/ps from there. Four
sets of 16 runs of Cu<sub>561</sub> exist with that schedule (`data/earlier_sets.csv`), two for each cutoff of the
potential:

| Commit with the code | Cutoff set by | EMT code | runs above 10 % | crystalline at the end, median | hcp among the crystalline atoms, median of the runs above 10 % |
|---|---|---|---|---|---|
| [978ba0c](https://github.com/Shuruyue/Shuruyue/tree/978ba0c/animation) | silver (ASE's default) | `fast_emt.py` | 14 | 33.4 % | 47 % |
| [e4e30b8](https://github.com/Shuruyue/Shuruyue/tree/e4e30b8/animation) | silver (ASE's default) | `fast_emt.py` | 15 | 37.6 % | 49 % |
| [54daecc](https://github.com/Shuruyue/Shuruyue/tree/54daecc/animation) | copper | ASAP, with its own Langevin code | 12 | 42.5 % | 40 % |
| none, this table only | copper | `fast_emt.py` | 10 | 16.8 % | 39 % |

- **Sixteen runs do not fix a median:** 42.5 and 16.8 % in the two sets with the cutoff of copper.
- **Cutoff.** With that of silver 29 of 32 runs end above 10 %, with that of copper 22 of 32 (p = 0.06). The hcp share
  is 49 % in the first and 40 % in the second (p = 0.15). The freezing set point is known for one set each, e4e30b8 and
  the last one; its median is 601 K and 500 K (p = 0.13).
- **End of the slow stage,** with the cutoff of copper: down to 300 K, 15 of 16 runs end above 10 %, down to 600 K 22 of
  32 (p = 0.07), and the hcp share is 50 % and 40 % (p = 0.09). In the last set 7 of the 10 runs that crystallized
  froze below 600 K, at 402 K the latest.

p is the probability that chance alone gives a difference at least as large (Fisher's exact test for the counts,
Mann–Whitney test for the others). None is below 0.05: these differences may be real, but sets of this size do not show
it.

## Corrections

**Cutoff of the potential, January 2027.** Until then the header and its 48 runs used ASE's default cutoff, which is set by silver; with
it stacking faults in copper cost nothing (see "Potential" below). All 48 runs were repeated with the cutoff set by
copper, and the slow stage of the header's schedule, which ended at 600 K, was extended to 300 K. Neither melting nor
freezing of the `slow-freeze` runs changed by more than the scatter between runs. They melt at 1304 K instead of 1299 K
in the median, and the set point rises by 9 K from one saved frame to the next. When it reaches 600 K on cooling, down to
which both schedules are the same, 10 of the 16 runs are more than 10 % crystalline (averaged positions), as many as
before. What the cutoff alone may have changed is under "Earlier sets". The earlier picture, tables and text are at
[commit e4e30b8](https://github.com/Shuruyue/Shuruyue/tree/e4e30b8/animation).

**Melting temperature, December 26, 2026.** Until then this page gave 997 K for melting, about 390 K above freezing.
Both numbers came from one `fast` run with the default cutoff, the header at that time (`data/fast_s07_ase_emt.csv`).
997 K was the first set point at which a-CNA found less than half of the crystalline atoms of the start, but only
because vibrations hid the others: the crystal was still intact, and it melts at about 1300 K. The analysis was wrong,
not the simulation.

## Differences from standard practice

- **Cooling rate.** The cluster freezes while it is cooled at 10<sup>12</sup> K/s, typical of MD: roughly a million
  times faster than melt spinning (about 10<sup>6</sup> K/s). Experiments on nanoscale volumes have gone even further,
  to about 10<sup>14</sup> K/s ([Zhong et al., *Nature* 512, 177, 2014](https://doi.org/10.1038/nature13617)). Fast
  cooling traps defects and whichever structure nucleates first, so the final structure is one possible outcome, not
  necessarily the lowest-energy one.
- **Thermostat coupling.** Friction 0.02 fs<sup>-1</sup> (velocity relaxation time 50 fs) holds the
  temperature close to the set point but also damps the atoms' motion, which slows diffusion and probably
  crystallization. The freezing temperatures above hold for this coupling only.
- **Sixteen runs per case.** Enough to tell the two schedules apart, not enough for a precise median (see "Earlier
  sets").
- **Potential.** EMT is a fast, approximate many-body potential; its melting point and surface energies differ from
  experiment and from density functional theory. Here hcp copper is 5.2 meV/atom higher in energy than fcc, and an
  intrinsic stacking fault has 30 mJ/m² (`potential_check.py`), against 41 and 55 mJ/m² measured in copper ([Li et al.
  2015](https://arxiv.org/abs/1511.08634), Table 3). ASE's default cutoff is set by the largest atom in its parameter
  table (silver); with it hcp is 0.9 meV/atom lower than fcc and the fault has −5 mJ/m².
- **The hcp share may not be that of real copper,** where faults cost more than here. By how much it differs is open:
  with ASE's default cutoff, for which faults cost nothing, it was higher, but not by more than chance can give (see
  "Earlier sets").
- **Surface atoms.** a-CNA labels atoms by their full neighbor shell, so surface atoms are "other" even in a
  perfect crystal: 252 of the 561 atoms (45 %) here.
- **Presentation.** The camera turn, the cut and the even spacing of the shown frames in time are for display
  only. The animation shows a subset of the saved frames, with a short fade at the loop.

## Rebuild

```bash
pip install -r requirements.txt
python animation/crystallization_md.py --jobs 6    # 48 runs, about 25 min on a 10-core desktop
python animation/seed_check.py --jobs 6            # about 1 min
python animation/melting_freezing.py --jobs 6      # about 12 min
python animation/render_header.py --header         # about 7 min; uses all cores
python animation/timestep_check.py                 # less than 1 min
python animation/potential_check.py                # a few seconds
python animation/roundoff_check.py                 # 1 to 2 h, one core (ASE's own EMT)
```

On another machine the runs part from these ones once the cluster melts, as in the example above, so the middle
run may have another seed. It is still the middle one of its set.

`render_header.py` uses Arial (regular, italic and bold) from the Windows fonts folder; change `FONTS` on other
systems.
