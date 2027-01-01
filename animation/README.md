# animation

The header of the profile is a molecular dynamics simulation, not a drawing: a copper nanocluster is
melted and then cooled until it crystallizes again.

| Step | Script | Output |
|---|---|---|
| 1. Simulate | `crystallization_md.py` | `data/runs/*.npz`: 48 runs, 16 seeds for each of three cases (positions, time, temperatures, settings; not committed, 246 MB) |
| 2. Analyze | `seed_check.py` | `data/seed_check.csv` (how every run ends) and `data/header_run.csv` (every frame of the run shown) |
| 3. Melting and freezing | `melting_freezing.py` | `data/melting_freezing.csv` (crystalline atoms against time, vibrations removed, 16 runs) |
| 4. Render | `render_header.py --header` | `../assets/crystallization-{light,dark}.webp` and `data/header_render.json`, their hashes and the table's (without `--header`: `data/header-{light,dark}.webp`, not committed) |
| Checks | `timestep_check.py`, `potential_check.py` | `data/timestep_check.csv` (constant-energy runs), `data/potential_check.csv` (fcc against hcp, stacking fault) |

A run is saved as soon as it ends, so an interrupted set continues where it stopped, and a new look for the
header needs step 4 only.

## Simulation

| Setting | Value |
|---|---|
| System | Cu<sub>561</sub>, started as a Mackay icosahedron (`ase.cluster.Icosahedron`, 6 shells), in vacuum |
| Potential | effective medium theory, EMT ([Jacobsen, Stoltze & Nørskov, *Surf. Sci.* 366, 394, 1996](https://doi.org/10.1016/0039-6028%2896%2900816-3)), as shipped with ASE, but compiled with numba (`fast_emt.py`): equal to round-off, which is checked before the runs, and about 40 times faster per time step |
| Thermostat | Langevin, friction 0.02 fs<sup>-1</sup>, center of mass fixed with `FixCom` |
| Time step | 5 fs; a frame is saved every 100 steps (0.5 ps). Checked with 2-ps constant-energy runs of the 1400 K liquid, 12 starts each (`timestep_check.py`): at 5 fs the total energy has no measurable drift (−0.001 ± 0.005 meV/atom/ps, mean and standard deviation) and scatters 0.05 meV/atom around its trend, against 0.007 at 2 fs |
| Schedule of the header (`slow-freeze`) | 300 K for 20 ps → heat to 1400 K over 60 ps (18 K/ps) → hold 20 ps → cool at 4 K/ps to 1000 K, at 1 K/ps to 600 K and at 3 K/ps to 300 K → hold 30 ps |
| For comparison (`fast`) | the same up to 100 ps, then cool at 2.75 K/ps to 300 K and hold 30 ps; also with Cu<sub>147</sub> |
| Seeds | 1 to 16 for every case (velocities and Langevin noise) |

## Analysis and rendering

- Structure: adaptive common neighbor analysis (a-CNA) in OVITO, on the whole cluster, every saved frame, with
  the atoms where they are at that moment. Colors: fcc green, hcp red, icosahedral yellow, other grey. bcc,
  which a-CNA assigns to at most 15 atoms in any frame of the run shown (1.5 on average), is counted and
  colored as other.
- Vibrations hide part of a hot crystal from a-CNA. At 60 ps (set point 1033 K) panel c is down to 22 %,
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
| Cu<sub>561</sub>, `slow-freeze` | 37.6 % | 7.9 % | 50.7 % | 15 |
| Cu<sub>561</sub>, `fast` | 5.5 % | 1.3 % | 30.6 % | 7 |
| Cu<sub>147</sub>, `fast` | 1.5 % | 0.1 % | 24.8 % | 6 |

- **The header shows the middle run** (seed 7): the 16 `slow-freeze` runs sorted by their crystalline fraction at
  the end, the lower of the two in the middle. It is the middle in this number, not in every one: its share of hcp is
  the third highest of the 15 runs that end above 10 %.
- **The schedule is the favorable one,** chosen because most of its runs crystallize. The middle `fast` run ends at 5 %.
- **Slower cooling helps,** wherever the line is drawn between 2 % and 50 %: 15 of the 16 `slow-freeze` runs end
  above 10 %, against 7 of the 16 `fast` runs; above 5 % it is 16 against 9, above 30 % 10 against 1.
- **Size matters less here.** Cu<sub>147</sub> ends above 10 % about as often as Cu<sub>561</sub> with the same
  schedule (6 and 7 runs). The header shows the larger cluster because more of it is interior, where a-CNA can
  recognize a crystal: 309 of 561 atoms (55 %), against 55 of 147 (37 %).
- **What forms is chance, too.** hcp atoms, which in an fcc metal mark twin boundaries and stacking faults, are
  between 3 % (seed 16) and 84 % (seed 14) of the crystalline atoms in the 15 `slow-freeze` runs that end above
  10 %, with a median of 49 %, and 73 % in the run shown. This potential makes them cheap (see "Potential" below).
- **Even the last digit matters.** The `fast` run with seed 7 was also run with ASE's own EMT, which differs from
  the compiled one by round-off only (`data/fast_s07_ase_emt.csv`, the header until December 2026, made with the
  scripts of commit 5b7e632). The kinetic temperatures of the two are the same to every stored digit up to 73.5 ps
  and 78 K apart at 81 ps, while the cluster melts. With ASE's EMT the run ended at 36.2 %, more than any of the 16
  `fast` runs above; with the compiled one at 1.8 %.

### The run shown

| a-CNA fraction | fcc | hcp | icosahedral | other | crystalline |
|---|---|---|---|---|---|
| Start, 300 K (mean over 0–20 ps) | 14.3 % | 32.1 % | 0.2 % | 53.5 % | 46.5 % |
| End, 300 K (mean over 700–730 ps) | 9.8 % | 26.7 % | 0.3 % | 63.2 % | 36.8 % |

Only interior atoms can count as crystalline, because a-CNA needs a full shell of neighbors. In the perfect
starting icosahedron the 300 "other" atoms are the 252 surface atoms plus the 48 interior atoms on its six
five-fold axes (four on each side of the center), so its 309 interior atoms (55 %) are about the most that
can be crystalline.

| Set point at which the cluster | run shown | median | lowest | highest |
|---|---|---|---|---|
| melts: half of the crystalline atoms are gone (16 runs) | 1299 K | 1299 K | 1235 K | 1363 K |
| freezes: half of their final number is there (the 15 runs above 10 %) | 612 K | 601 K | 426 K | 646 K |

Melting is counted with relaxed atoms, freezing with averaged positions (5 ps running mean of the count). The other way
round, both come early: averages still contain part of the vibrations (melting at 1198 K, median), and relaxing completes
a crystal that has only begun to grow (freezing at 620 K).

- **Hysteresis.** The medians are 698 K apart: the crystal survives far above the temperature at which the liquid
  freezes again. The gap depends on both rates; the equilibrium melting point of this cluster lies in between and was
  not computed.
- **Not settled at the end.** The crystalline fraction still rises during the final hold, from 33.1 % in its first
  5 ps to 38.9 % in its last 5 ps: the run stops while atoms are still finding their places.
- **Not the starting icosahedron again.** The atom in the middle of the cluster is fcc in every frame of the final
  hold. In the starting icosahedron it is icosahedral, and the only atom that is.
- **Temperatures are set points.** Averaged over 5 ps, the kinetic temperature stays within 10 K of the set point
  on average in every stage, and within 22 K while the cluster freezes, so the thermostat absorbs the latent heat
  as it is released.

## Correction

Until December 26, 2026 this page gave 997 K for melting, about 390 K above freezing. Both numbers came from one `fast`
run, the header at that time (`data/fast_s07_ase_emt.csv`). 997 K was the first set point at which a-CNA found less than
half of the crystalline atoms of the start, but only because vibrations hid the others: the crystal was still intact.
With the vibrations removed, the cluster melts at 1299 K and freezes at 601 K, 698 K apart (medians of the `slow-freeze`
runs, see the table above). The analysis was wrong, not the simulation.

## Differences from standard practice

- **Cooling rate.** The cluster freezes while it is cooled at 1 to 3 × 10<sup>12</sup> K/s, typical of MD: roughly a
  million times faster than melt spinning (about 10<sup>6</sup> K/s). Experiments on nanoscale volumes have gone even
  further, to about 10<sup>14</sup> K/s ([Zhong et al., *Nature* 512, 177, 2014](https://doi.org/10.1038/nature13617)).
  Fast cooling traps defects and whichever structure nucleates first, so the final structure is one possible
  outcome, not necessarily the lowest-energy one.
- **Thermostat coupling.** Friction 0.02 fs<sup>-1</sup> (velocity relaxation time 50 fs) holds the
  temperature close to the set point but also damps the atoms' motion, which slows diffusion and probably
  crystallization. The freezing temperatures above hold for this coupling only.
- **Sixteen runs per case.** Enough to tell the two schedules apart, not enough for a precise median: an earlier set
  of 16 `slow-freeze` runs on another machine (`data/seed_check.csv` at commit 978ba0c) had a median of 33.4 %, with
  14 runs above 10 %.
- **Potential.** EMT is a fast, approximate many-body potential; its melting point and surface energies differ
  from experiment and from density functional theory. In ASE's version stacking faults cost nothing: hcp copper is
  0.9 meV/atom lower in energy than fcc, and an intrinsic stacking fault has −5 mJ/m² (`potential_check.py`), against
  41 and 55 mJ/m² measured in copper ([Li et al. 2015](https://arxiv.org/abs/1511.08634), Table 3). The cause is
  ASE's default cutoff, which is set by the largest atom in its parameter table (silver). With the cutoff set by
  copper (`EMT(asap_cutoff=True)`), hcp is 5.2 meV/atom higher than fcc and the fault has 30 mJ/m².
- **The hcp share may not be that of real copper.** By how much it differs is open: in 16 earlier `slow-freeze` runs
  with the cutoff set by copper
  ([`seed_check.csv` at commit 54daecc](https://github.com/Shuruyue/Shuruyue/blob/54daeccf29f4c23ffb96c51f932cda85c20cf1cb/animation/data/seed_check.csv)),
  the median share was 40 % in the 12 runs that ended above 10 % (between 16 % and 58 %), not clearly lower than the
  49 % above.
- **Surface atoms.** a-CNA labels atoms by their full neighbor shell, so surface atoms are "other" even in a
  perfect crystal: 252 of the 561 atoms (45 %) here.
- **Presentation.** The camera turn, the cut and the even spacing of the shown frames in time are for display
  only. The animation shows a subset of the saved frames, with a short fade at the loop.

## Rebuild

```bash
pip install -r requirements.txt
python animation/crystallization_md.py --jobs 6    # 48 runs, about 15 min on a 10-core desktop
python animation/seed_check.py --jobs 6            # about 1 min
python animation/melting_freezing.py --jobs 6      # about 9 min
python animation/render_header.py --header         # about 7 min; uses all cores
python animation/timestep_check.py                 # less than 1 min
python animation/potential_check.py                # a few seconds
```

On another machine the runs part from these ones once the cluster has melted, as in the example above, so the middle
run may have another seed. It is still the middle one of its set.

`render_header.py` uses Arial (regular, italic and bold) from the Windows fonts folder; change `FONTS` on other
systems.
