# animation

The header of the profile is a molecular dynamics simulation, not a drawing: a copper nanocluster is
melted and then cooled until it crystallizes again.

| Step | Script | Output |
|---|---|---|
| 1. Simulate | `crystallization_md.py` | `data/runs/*.npz`: 48 runs, 16 seeds for each of three cases (positions, time, temperatures, settings; not committed, 246 MB) |
| 2. Analyse | `seed_check.py` | `data/seed_check.csv` (one row per run) and `data/header_run.csv` (every frame of the run shown) |
| 3. Render | `render_header.py --header` | `../assets/crystallization-{light,dark}.webp` (without `--header`: `data/header-{light,dark}.webp`, not committed) |
| Time-step check | `timestep_check.py` | `data/timestep_check.csv` (constant-energy runs from the 1400 K liquid of the run shown) |

A run is saved as soon as it ends, so an interrupted set continues where it stopped, and a new look for the
header needs step 3 only.

## Simulation

| Setting | Value |
|---|---|
| System | Cu<sub>561</sub>, started as a Mackay icosahedron (`ase.cluster.Icosahedron`, 6 shells), in vacuum |
| Potential | effective medium theory, EMT (Jacobsen, Stoltze & Nørskov 1996), as shipped with ASE, but compiled with numba (`fast_emt.py`): equal to round-off, which is checked before the runs, and about 40 times faster per time step |
| Thermostat | Langevin, friction 0.02 fs<sup>-1</sup>, centre of mass fixed with `FixCom` |
| Time step | 5 fs; a frame is saved every 100 steps (0.5 ps). Checked with 2-ps constant-energy runs of the 1400 K liquid from the same start (`timestep_check.py`, `data/timestep_check.csv`): the total energy drifts +0.003 meV/atom/ps and scatters 0.04 meV/atom around its trend at 5 fs, against −0.0010 and 0.007 at 2 fs; negligible next to the energy the thermostat exchanges |
| Schedule of the header (`slow-freeze`) | 300 K for 20 ps → heat to 1400 K over 60 ps (18 K/ps) → hold 20 ps → cool at 4 K/ps to 1000 K, at 1 K/ps to 600 K and at 3 K/ps to 300 K → hold 30 ps |
| For comparison (`fast`) | the same up to 100 ps, then cool at 2.75 K/ps to 300 K and hold 30 ps; also with Cu<sub>147</sub> |
| Seeds | 1 to 16 for every case (velocities and Langevin noise) |

## Analysis and rendering

- Structure: adaptive common neighbor analysis (a-CNA) in OVITO, on the whole cluster, every saved frame.
  Colors: fcc green, hcp red, icosahedral yellow, other grey. bcc, which a-CNA assigns to at most 15 atoms
  in any frame of the run shown (1.5 on average), is counted and colored as other.
- Picture: each frame is centred and its rigid rotation relative to the previous frame removed (Kabsch);
  the cluster is then turned once around the vertical axis per loop, cut in half facing the camera so the
  inside shows, and ray traced with OVITO's Tachyon renderer (ambient occlusion).
- The picture is panel a of a figure laid out like a journal figure (panel letters, axis titles with italic
  symbols and units in brackets, outward ticks, no grid, Arial). Panels b and c are drawn from
  `data/header_run.csv`, up to the current frame: (b) the thermostat set point (blue, read out as
  T<sub>set</sub>) and the cluster's instantaneous kinetic temperature (grey); (c) the fcc, hcp and
  icosahedral fractions and their sum, under a dashed line at the interior-atom fraction (55 %), about the
  most that can be crystalline.
- Output: 120 frames at 12 frames/s, 1680 × 560 pixels shown at 840 × 280. Twice the display size keeps it
  sharp on high-density screens, and lossy WebP (quality 80) stores colour at half resolution, which then
  still matches a standard screen's pixels. The chart is drawn at twice that again and scaled down.

## Results

"Crystalline" means fcc + hcp + icosahedral, and the end of a run is the mean over its final 30 ps at 300 K.
`tests/test_animation_numbers.py` recomputes the fractions and temperatures from the committed CSV files; what is
said about single atoms comes from the trajectories, which are not committed.

### How much is chance

Freezing starts with a random event (nucleation), so one schedule ends differently with every seed:

| Crystalline fraction at the end, 16 seeds | median | lowest | highest | runs above 10 % |
|---|---|---|---|---|
| Cu<sub>561</sub>, `slow-freeze` | 37.6 % | 7.9 % | 50.7 % | 15 |
| Cu<sub>561</sub>, `fast` | 5.5 % | 1.3 % | 30.6 % | 7 |
| Cu<sub>147</sub>, `fast` | 1.5 % | 0.1 % | 24.8 % | 6 |

- **The header shows the middle run** (seed 7): the 16 `slow-freeze` runs sorted by their crystalline fraction at
  the end, the lower of the two in the middle. It is a typical run by construction, not one picked for its looks.
- **Slower cooling helps.** 15 of the 16 `slow-freeze` runs end above 10 %, against 7 of the 16 `fast` runs.
- **Size matters less here.** Cu<sub>147</sub> ends above 10 % about as often as Cu<sub>561</sub> with the same
  schedule (6 and 7 runs). The header shows the larger cluster because more of it is interior, where a-CNA can
  recognise a crystal: 309 of 561 atoms (55 %), against 55 of 147 (37 %).
- **What forms is chance, too.** hcp atoms, which in an fcc metal mark twin boundaries and stacking faults, are
  between 3 % (seed 16) and 84 % (seed 14) of the crystalline atoms in the 15 `slow-freeze` runs that end above
  10 %, and 73 % in the run shown, which is heavily twinned or faulted.
- **Even the last digit matters.** The `fast` run with seed 7 was also run with ASE's own EMT, which differs from
  the compiled one by round-off only (`data/fast_s07_ase_emt.csv`, the header until December 2026). The positions of
  the two are the same to every stored digit up to 70 ps and more than 1 Å apart at 81 ps, just after the melting.
  With ASE's EMT the run ended at 36.2 %, more than any of the 16 `fast` runs above; with the compiled one at 1.8 %.

### The run shown

| a-CNA fraction | fcc | hcp | icosahedral | other | crystalline |
|---|---|---|---|---|---|
| Start, 300 K (mean over 0–20 ps) | 14.3 % | 32.1 % | 0.2 % | 53.5 % | 46.5 % |
| End, 300 K (mean over 700–730 ps) | 9.8 % | 26.7 % | 0.3 % | 63.2 % | 36.8 % |

Only interior atoms can count as crystalline, because a-CNA needs a full shell of neighbours. In the perfect
starting icosahedron the 300 "other" atoms are the 252 surface atoms plus the 48 interior atoms on its six
five-fold axes (four on each side of the centre), so its 309 interior atoms (55 %) are about the most that
can be crystalline.

| Set point at which the cluster | run shown | median | lowest | highest |
|---|---|---|---|---|
| melts: its crystalline fraction falls below half the start value (16 runs) | 997 K | 960 K | 914 K | 1006 K |
| freezes: the fraction, averaged over 5 ps, reaches half its final value (the 15 runs above 10 %) | 522 K | 530 K | 422 K | 637 K |

- **Hysteresis.** The medians are 430 K apart: on cooling, the liquid stays liquid far below the temperature at
  which the crystal melted on heating. The gap depends on both rates; the equilibrium melting point of this
  cluster lies in between and was not computed.
- **Not settled at the end.** The crystalline fraction still rises during the final hold, from 33.1 % in its first
  5 ps to 38.9 % in its last 5 ps: the run stops while atoms are still finding their places.
- **Not the starting icosahedron.** The atom at the centre is fcc in every frame of the final hold, and the few
  icosahedral atoms (none to three) sit 5.2–9.0 Å from the centre of a cluster about 12.7 Å in radius. In the
  starting icosahedron the only one is the central atom.
- **Temperatures are set points.** Averaged over 5 ps, the kinetic temperature stays within 10 K of the set point
  on average in every stage, and within 22 K while the cluster freezes, so the thermostat absorbs the latent heat
  as it is released.

## Differences from standard practice

- **Cooling rate.** The cluster freezes while it is cooled at 1 to 3 × 10<sup>12</sup> K/s, typical of MD: roughly a
  million times faster than melt spinning (about 10<sup>6</sup> K/s). Only ultrafast quenching of nanoscale volumes
  comes close, up to about 10<sup>14</sup> K/s (Zhong et al., *Nature* 512, 177, 2014). Fast cooling traps defects
  and whichever structure nucleates first, so the final structure is one possible outcome, not necessarily the
  lowest-energy one.
- **Thermostat coupling.** Friction 0.02 fs<sup>-1</sup> (velocity relaxation time 50 fs) holds the
  temperature close to the set point but also damps the atoms' motion, which slows diffusion and probably
  crystallization. The freezing temperatures above hold for this coupling only.
- **Sixteen runs per case.** Enough to tell the two schedules apart, not enough for a precise median: an earlier set
  of 16 `slow-freeze` runs on another machine (`data/seed_check.csv` at commit 978ba0c) had a median of 33.4 %, with
  14 runs above 10 %.
- **Potential.** EMT is a fast, approximate many-body potential; its melting point and surface energies differ
  from experiment and from density functional theory.
- **Surface atoms.** a-CNA labels atoms by their full neighbour shell, so surface atoms are "other" even in a
  perfect crystal: 252 of the 561 atoms (45 %) here.
- **Presentation.** The camera turn, the cut and the even spacing of the shown frames in time are for display
  only. The animation shows a subset of the saved frames, with a short fade at the loop.

## Rebuild

```bash
pip install -r requirements.txt
python animation/crystallization_md.py --jobs 6    # 48 runs, about 15 min on a 10-core desktop
python animation/seed_check.py --jobs 6            # about 1 min
python animation/render_header.py --header         # about 7 min; uses all cores
python animation/timestep_check.py                 # a few seconds
```

On another machine the runs part from these ones once the cluster has melted, as in the example above, so the middle
run may have another seed. It is still the middle one of its set.

`render_header.py` uses Arial (regular, italic and bold) from the Windows fonts folder; change `FONTS` on other
systems.
