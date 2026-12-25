# animation

The header of the profile is a molecular dynamics simulation, not a drawing: a copper nanocluster is
melted and then cooled until it crystallizes again.

| Step | Script | Output |
|---|---|---|
| 1. Simulate | `crystallization_md.py --shells 6` | `data/cu561_md.npz` (positions, time, temperatures; not committed, 6 MB) |
| 2. Analyse and render | `render_header.py --system cu561 --header` | `data/cu561_cna_fractions.csv`, `../assets/crystallization-{light,dark}.webp` (without `--header`: `data/cu561-{light,dark}.webp`, not committed) |
| Time-step check | `timestep_check.py` | `data/timestep_check.csv` (constant-energy runs from the 1400 K liquid of step 1) |
| Seed check | `seed_check.py` | `data/seed_check.csv` (the same runs with 16 seeds each: how much of the outcome is chance) |

## Simulation

| Setting | Value |
|---|---|
| System | Cu<sub>561</sub>, started as a Mackay icosahedron (`ase.cluster.Icosahedron`, 6 shells), in vacuum |
| Potential | effective medium theory, EMT (Jacobsen, Stoltze & Nørskov 1996), as shipped with ASE |
| Thermostat | Langevin, friction 0.02 fs<sup>-1</sup>, centre of mass fixed with `FixCom` |
| Time step | 5 fs; a frame is saved every 100 steps (0.5 ps). Checked with 2-ps constant-energy runs of the 1400 K liquid from the same start (`timestep_check.py`, `data/timestep_check.csv`): the total energy drifts +0.003 meV/atom/ps and scatters 0.04 meV/atom around its trend at 5 fs, against −0.0004 and 0.007 at 2 fs; negligible next to the energy the thermostat exchanges |
| Schedule (`--schedule fast`, used for the header) | 300 K for 20 ps → heat to 1400 K over 60 ps (18 K/ps) → hold 20 ps → cool to 300 K over 400 ps (2.75 K/ps) → hold 30 ps |
| Alternative (`--schedule slow-freeze`) | same heating; cool at 4 K/ps to 1000 K, 1 K/ps to 600 K, 3 K/ps to 300 K; writes `data/cu561_slowfreeze_md.npz` (result below) |
| Seed | 7 (velocities and Langevin noise) |

## Analysis and rendering

- Structure: adaptive common neighbor analysis (a-CNA) in OVITO, on the whole cluster, every saved frame.
  Colors: fcc green, hcp red, icosahedral yellow, other grey. bcc, which a-CNA assigns to at most 11 atoms
  in any frame (1 on average), is counted and colored as other.
- Picture: each frame is centred and its rigid rotation relative to the previous frame removed (Kabsch);
  the cluster is then turned once around the vertical axis per loop, cut in half facing the camera so the
  inside shows, and ray traced with OVITO's Tachyon renderer (ambient occlusion).
- The picture is panel a of a figure laid out like a journal figure (panel letters, axis titles with italic
  symbols and units in brackets, outward ticks, no grid, Arial). Panels b and c are drawn from the same
  files, up to the current frame: (b) the thermostat set point (blue, read out as T<sub>set</sub>) and the
  cluster's instantaneous kinetic temperature (grey); (c) the fcc, hcp and icosahedral fractions and their
  sum, under a dashed line at the interior-atom fraction (55 %), about the most that can be crystalline.
- Output: 120 frames at 12 frames/s, 1680 × 560 pixels shown at 840 × 280. Twice the display size keeps it
  sharp on high-density screens, and lossy WebP (quality 80) stores colour at half resolution, which then
  still matches a standard screen's pixels. The chart is drawn at twice that again and scaled down.

## Results

Run shown: `--shells 6 --schedule fast`. Fractions and temperatures come from `data/cu561_cna_fractions.csv`
(time, set point, kinetic temperature, fractions), and `tests/test_animation_numbers.py` recomputes them from
the committed CSV files; what is said about single atoms comes from the trajectory, which is not committed.
"Crystalline" means fcc + hcp + icosahedral. Temperatures are set points: averaged over 5 ps, the kinetic
temperature stays within 10 K of the set point on average in every stage, and within 18 K while the cluster
freezes, so the thermostat absorbs the latent heat as it is released.

| a-CNA fraction | fcc | hcp | icosahedral | other | crystalline |
|---|---|---|---|---|---|
| Start, 300 K (mean over 0–20 ps) | 14.3 % | 32.1 % | 0.2 % (1 atom) | 53.5 % | 46.5 % |
| End, 300 K (mean over 500–530 ps) | 12.5 % | 23.5 % | 0.2 % (1 atom) | 63.8 % | 36.2 % |

Only interior atoms can count as crystalline, because a-CNA needs a full shell of neighbours. In the perfect
starting icosahedron the 300 "other" atoms are the 252 surface atoms plus the 48 interior atoms on its six
five-fold axes (four on each side of the centre), so its 309 interior atoms (55 %) are about the most that
can be crystalline.

- **Melting** (heating at 18 K/ps). The crystalline fraction falls to half its start value at 997 K and below
  1 % at 1262 K. During the hold at 1400 K it never exceeds 0.2 %.
- **Freezing** (cooling at 2.75 K/ps). It passes 1 % at 750 K, reaches half its final value at 605 K and
  90 % at 428 K.
- **Hysteresis.** The half-way points of melting and freezing are about 390 K apart: on cooling, the liquid
  stays liquid far below the temperature at which the crystal melted on heating. The gap depends on both
  rates; the equilibrium melting point of this cluster lies in between and was not computed.
- **Final structure.** Crystalline again, but not the starting icosahedron. hcp atoms, which in an fcc metal
  mark twin boundaries and stacking faults, still make up two thirds of the crystalline atoms, so the fcc
  regions are heavily twinned or faulted. In all 61 frames of the final hold the atom at the centre is
  "other", and the one icosahedral atom sits 7.9–8.2 Å from the centre of a cluster about 12.7 Å in radius
  (in 2 frames a second one appears, 9–10 Å out). In the starting icosahedron that atom is the central one.
- **Why Cu<sub>561</sub>.** A test with Cu<sub>147</sub> and the same schedule ended with 0.6 % crystalline
  atoms (21 % at the start), a disordered cluster (`data/cu147_cna_fractions.csv`), so the larger cluster was
  used. That was one run: over 16 seeds Cu<sub>147</sub> ends above 10 % as often as Cu<sub>561</sub> (below),
  although more of it is surface (92 of its 147 atoms, against 252 of 561 here).
- **The slower schedule.** The `slow-freeze` run (`data/cu561_slowfreeze_cna_fractions.csv`)
  is identical to the one shown, bit for bit, up to 100 ps; five picoseconds after the schedules split,
  some atoms already differ by more than an interatomic distance. Cooled at 1 K/ps from 1000 to 600 K, it
  stayed liquid: small crystalline patches came and went, the crystalline fraction stayed below 3 % down to
  600 K, and it ended at 4.2 % at 300 K, a disordered cluster. That run was an exception (below).

### How much is chance

Nucleation is a random event, so `seed_check.py` repeats the three runs with seeds 1 to 16. It uses ASE's EMT
compiled with numba (`fast_emt.py`), about 50 times faster and equal to round-off, which the script checks first.

| Crystalline fraction at the end, 16 seeds | median | lowest | highest | runs above 10 % |
|---|---|---|---|---|
| Cu<sub>561</sub>, `fast` | 7.2 % | 0.7 % | 22.4 % | 6 |
| Cu<sub>561</sub>, `slow-freeze` | 33.4 % | 1.0 % | 49.5 % | 14 |
| Cu<sub>147</sub>, `fast` | 7.0 % | 0.2 % | 31.1 % | 6 |

- **The run in the header is a lucky one.** It ended at 36.2 %, more than any of the 16 `fast` runs, most of
  which stayed largely disordered.
- **Slower cooling helps.** 14 of the 16 `slow-freeze` runs end above 10 %, against 6 of the 16 `fast` runs: the
  opposite of what the single run above suggests.

## Differences from standard practice

- **Cooling rate.** 2.75 × 10<sup>12</sup> K/s, typical of MD: roughly a million times faster than melt
  spinning (about 10<sup>6</sup> K/s). Only ultrafast quenching of nanoscale volumes comes close, up to about
  10<sup>14</sup> K/s (Zhong et al., *Nature* 512, 177, 2014). Fast cooling traps defects and whichever
  structure nucleates first, so the final structure is one possible outcome, not necessarily the
  lowest-energy one.
- **Thermostat coupling.** Friction 0.02 fs<sup>-1</sup> (velocity relaxation time 50 fs) holds the
  temperature close to the set point but also damps the atoms' motion, which slows diffusion and probably
  crystallization. The freezing temperatures above hold for this coupling only.
- **One trajectory.** The header, the melting and freezing temperatures and the hysteresis come from a single run
  with one seed, so they have no error bars. The seed check covers the final structure only, for two schedules.
- **Potential.** EMT is a fast, approximate many-body potential; its melting point and surface energies differ
  from experiment and from density functional theory.
- **Surface atoms.** a-CNA labels atoms by their full neighbour shell, so surface atoms are "other" even in a
  perfect crystal: 252 of the 561 atoms (45 %) here.
- **Presentation.** The camera turn, the cut and the even spacing of the shown frames in time are for display
  only. The animation shows a subset of the saved frames, with a short fade at the loop.

## Rebuild

```bash
pip install -r requirements.txt
python animation/crystallization_md.py --shells 6           # about 3 h on one desktop, one core
python animation/render_header.py --system cu561 --header   # about 20 min; uses all cores
python animation/timestep_check.py                          # NVE time-step check, a few minutes
python animation/render_header.py --system cu147 --csv-only # fractions only, for the Cu147 test
python animation/crystallization_md.py --shells 6 --schedule slow-freeze   # about 4 h
python animation/render_header.py --system cu561_slowfreeze --csv-only
python animation/seed_check.py                              # 48 runs, about 35 min on four cores
```

The same seed gives the same trajectory only until differences in the last digit between machines have grown: a
rebuild of the Cu<sub>147</sub> run on another machine matched the committed data to four decimals up to 71.5 ps,
late in the heating, and then went its own way. A rebuilt header is therefore another sample, not a copy of this one.

`render_header.py` uses Arial (regular, italic and bold) from the Windows fonts folder; change `FONTS` on other
systems.
