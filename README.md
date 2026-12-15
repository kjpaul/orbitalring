# Orbital Ring Engineering, Volume I: the design review of the orbital ring

Simulation code by Paul G. de Jong, part of *Astronomy's Shocking Twist*, a ten-part series of five technical works and five novels.

This repository holds the calculations behind *Orbital Ring Engineering*, Volume I, the design review of the orbital ring (until 2026-10-29 it was Volume IV of *The Orbital Ring*; the economic case is Volume IV). The scripts here produce the numbers, tables and figures of Volume I: an orbital ring at 700 km, a cable moving retrograde inside a stationary casing, held off the casing by a superconducting levitation bearing, deployed by linear induction motors, and used as a launch track by a linear synchronous motor mass driver. The first edition of the book, which the manuals in `docs/` were written for, is *Orbital Ring Engineering: Mechanics and Material Science for Space Launch Mass Transit Systems* (October 16, 2025).

Anyone can clone this repository, install the listed packages, run one command per subject, and get the numbers printed in the book.

## The design point

Set in `ring_altitude.py`, which every script reads (values from its log, `ring_altitude_700.txt`). Since 2026-11-06 the cable is sized by the quadratic with the build orbit: the ring is assembled unstressed on the circular orbit 172.6 km below the design altitude (527.4 km, R / (1 + 2.5 %)) and rises to 700 km as the cable is tensioned, conserving angular momentum, so the momentum constraint at 700 km uses v_mom = sqrt(GM r0) / R = 7,412.2 m/s in place of the circular velocity 7,504.3 m/s. The October 2026 design point (the fixed-radius quadratic: structural cable 115,005 kg/m, 8,270 m/s, 845.6 GN, 6,124 Mt, 18.8 EJ) comes back with `ORBITAL_RING_QUADRATIC=fixed`, and the reference tests run under it.

| Quantity | Value (rising quadratic, the default) | October 2026 (`ORBITAL_RING_QUADRATIC=fixed`) |
|---|---|---|
| Ring altitude | 700 km, equatorial | same |
| Build orbit | 527.4 km, circular velocity 7,597.5 m/s; rise 172.6 km | none |
| Cable direction | retrograde (westward) | same |
| Ring circumference | 44,473 km | same |
| Casing mass per meter | 12,000 kg/m | same |
| Cable hardware per meter (motor plates and bearing plates) | 10,686 kg/m | same |
| Momentum velocity v_mom | 7,412.2 m/s | 7,504.3 m/s (the circular velocity) |
| Cable mass per meter, structural | 92,883 kg/m | 115,005 kg/m |
| Cable mass per meter, with hardware | 103,569 kg/m | 125,691 kg/m |
| Cable speed | 8,330.8 m/s | 8,270 m/s |
| Cable speed relative to the casing | 8,847 m/s | 8,786 m/s |
| Cable tension | 683.0 GN | 845.6 GN |
| Cable cross-section | 54.64 m² (7.39 m square) | 67.65 m² (8.22 m square) |
| Ring mass | 5,140 million tonnes (cable with hardware 4,606) | 6,124 million tonnes |
| Deployment energy | 19.18 EJ (kinetic 11.57, the lift 7.24, elastic 0.37) | 18.8 EJ |
| Suspended solar array | 600 km, 100 km below the ring | same |

## Install

Python 3.10 or later. Then, from the repository root:

```bash
pip install -r requirements.txt
```

This installs numpy, scipy, matplotlib, pymsis (the NRLMSIS atmosphere model, for `altitude_trade.py`) and scikit-fem (the independent check of the field solver in `bearing_fem_check.py`). The logs behind the book were made with Python 3.14, numpy 2.4, scipy 1.18, matplotlib 3.11, pymsis 0.13 and scikit-fem 12.0, and a clean installation of the same list reproduced them.

Optional packages, only for the scripts named: `tabulate` for nicer tables in `lim_simulation.py` (the book's logs were made without it, so they carry the line "tabulate not installed"); `aep8`, `astropy`, `ppigrf`, `netCDF4` and `geant4_pybind` for the radiation chain in `radiation/` (the Geant4 and AP-8 results are tracked, so the Chapter 5 tables can be rebuilt without them); `cairosvg` to turn the bearing cross-section figure into a PNG; a LaTeX installation with `dvisvgm` for the equation images; `pytest` for the reference check.

## Reproduce the book

```bash
python run_all.py
```

This runs the 48 cases behind Chapters 1 to 7 and writes one log per case into `runs/` (`runs/ring_altitude_700.txt`, `runs/final_bearing.txt` and so on), with the figures and CSV files in subfolders. It took 3 hours 18 minutes on a laptop, with the solver caches in `data/` in place; the LIM deployment and the levitation bearing dynamics take most of it. `python run_all.py --list` prints the cases, `--only=name,name` runs a few, `--no-lim` skips the two deployment runs (about 20 minutes). The same list is in `run_700.sh` and `run_700_lim.sh` for bash.

The book's deployment is the design run, which `run_all.py` writes into `runs/design_run/` as the case `lim_simulation_design`: 165 turns, 12 MW per site, two LIMs per site, the rising radius, 368 days. The defaults of `lim_config.py` (208 turns, 8 MW per site) are the 8 MW verification case, not the book's design. The tools that read a deployment run (`j2_simulation.py`, `tools/fig03_02_deployment_tension.py`, `tools/fig_rising_radius.py`, `tools/rising_radius_hanging.py`) take a named file and have no default, so name the design run's files when the book's numbers are wanted.

## Subjects

Run each script from the repository root. Chapters are chapters of Volume I (*Orbital Ring Engineering*, the design review); "log" is the file `run_all.py` writes.

### The ring

| Script | What it prints | Chapter |
|---|---|---|
| `ring_altitude.py` | the design point: radius, speeds, cable mass and tension, ring mass, deployment energy (log `ring_altitude_700.txt`; the prograde, 250 km and 800 km tables through the environment variables) | 1, 3, 7 (Table 7.1), and every chapter's ring numbers |
| `j2_simulation.py --inclination=20` | J2 precession of an inclined ring and the torque the anchor lines hold (logs `j2_retrograde_i*.txt`, `j2_prograde_i*.txt`) | 2 |
| `anchor_line_analysis.py --inclination=20` | anchor lines of an inclined ring: lateral force, line angle, length, stress, taper, number of lines per station (logs `anchor_700_i*.txt`) | 2 (Table 2.1), 11 |
| `lim_simulation.py` | deployment of the ring by linear induction motors: months of decelerating the cable, power, current and thermal limits (`--model=4`, not the default, takes the reaction plate from the field calculation of round 41, `docs/round41_lim_thrust_at_speed_2026-12.md`; logs `lim_simulation.txt`, `lim_simulation_16MW.txt`, on the measured tape limit since 2026-10-26 and the flat winding with the Brandt-Indenbom hysteresis since 2026-10-27; `run_700_lim_tapelimit.sh` and `run_700_lim_brandt.sh` for the trades; manual in `docs/LIM_README.md`) | 3 (deployment time and energy), 8, 9 |
| `lim_simulation.py --rising-radius` (`rising_radius.py`) | the same deployment with the ring's radius as a state variable (2026-11-06): the ring built unstressed at r0 = r / (1 + sigma/E), 527 km, angular momentum conserved, the radius re-solved each step from the radial equilibrium and the cable's strain, the casing held by the anchor lines at ground speed in the final tensioning with the Earth's torque and the anchor reaction logged, the energy budget both ways; the LIM model untouched, the default run unchanged (log `rising_radius_lim_simulation.txt`, `rising_radius_daily.csv`, `rising_radius_deployment_tension.csv`, `rising_radius_summary.json`; report `docs/deployment_rising_radius_2026-11.md`) | 3 (Section 3.2), 9, 11 (Section 11.1), 12 (Section 12.11) |
| `debris_simulation.py` | where the released cable and the falling casing go after a break; drag lifetimes; minimum safe altitude (log `debris_simulation.txt`) | 4, 15 |
| `debris_orbits.py` | orbits of the released cable: apogee for each recoil case, the two halves (log `debris_orbits.txt`) | 4 |
| `altitude_trade.py` | released-cable orbits and drag lifetimes at several ring altitudes (log `altitude_trade.txt`) | 4, 15 |
| `radiation/` | the trapped-proton and cosmic-ray chain of Chapter 5: AP-8 spectra, the anomaly sector, Geant4 depth-dose, dose tables, Figures 5.1 to 5.4 (see `radiation/README_radiation.md`) | 5 |

### The levitation bearing

The bearing has four tracks of air-core superconducting coils: two support tracks under the cable that carry the casing, each with a driven compensation winding, and two lift tracks above the cable that pull against a passing spacecraft. There are no Halbach arrays and no iron on the casing.

| Script | What it prints | Chapter |
|---|---|---|
| `final_bearing.py` | the adopted bearing: track ratings, 114 dynamics cases (no single failure leads to contact, smallest gap 50 mm), losses, bundle and stray field, and the ring renumbered with the bearing's plates (log `final_bearing.txt`) | 7 (Sections 7.5 to 7.7, Tables 7.2 to 7.4) |
| `bearing_mass.py` | the mass of an iron-core bearing against the cable it costs, and the air-core alternative (log `bearing_mass.txt`) | 7 |
| `bearing_design.py` | iron-core field design: pole geometries solved with the 2-D solver, ratings, tape, coil lengths, protection (log `bearing_design.txt`) | 7 (the route that mass ruled out) |
| `bearing_fem_check.py` | the field solver checked against known answers and against scikit-fem (log `bearing_fem_check.txt`) | 7 |
| `compensation_fields.py` | the field cases of the compensation and support tracks; rewrites the cache `data/compensation_fields.json` (log `compensation_fields.txt`) | 7 |
| `sled_passage_simulation.py` | the load a passing spacecraft puts on the bearing: 12.6 g radial, the neutral speed, the casing's movement (log `sled_passage.txt`) | 7 (Section 7.7) |
| `magnetostatic_2d.py` | the two-dimensional field solver the bearing scripts import | 7 |
| `lsm_simulation.py` | the mass driver launch the bearing scripts take their speed profile from (see below) | 7, 10 |

| `bearing_optimize.py --part=1`, `--part=2 --stage=screen` (then `confirm25`, `confirm125`, `report`) | Part 1: the field solution checked for the present bearing (grid convergence, the tape limit from every tape of a modelled winding, an image-method check; two hours). Part 2: the support track search over loop width, center spacing, bundle cross-section, cryostat wall and loop count at 5 mm, confirmed at 2.5 and 1.25 mm (a day of computing; results cached in the output folder) | 7 |

### Launch and power

| Script | What it prints | Chapter |
|---|---|---|
| `lsm_simulation.py` | linear synchronous motor mass driver: the casing carries the stator coils and the sled carries DC superconducting magnets; laps, time, power and acceleration to the launch speed (log `lsm_simulation.txt`; manual in `docs/LSM_README.md`). Since 2026-11-17 the default stator is the ruled 6 m one (17 turns, 2,088 A, 14,190 coils facing the sled; above 5 km/s the power is held by lowering the sled's field and the coil current together; the heat in the stator's tape from the table `data/lsm_stator_ruled.json`, written by `tools/round13_stator_table.py`). `ORBITAL_RING_LSM_STATOR=table96` or `--stator=table96` gives the 130 m stator of the earlier Table 9.6 and the earlier printout. Since 2026-12-15 `--sled-kg-per-m=N` sets the sled's hardware on a meter and `--sled-extra-t=N` puts mass under the spacecraft that stays on the sled (the bearing's magnets, round 40); with neither the output is unchanged | 10 |
| `md_simulation.py --no-graphs` | four-stage linear induction mass driver, eddy current model (log `md_simulation.txt`) | 10 |
| `md_trade_study.py` | the induction driver's payload against length, plate and thermal margin, with figures (log `md_trade_study.txt`) | 10 |
| `power_simulation.py` | solar generation on the ring and the suspended array, HVDC distribution, deployment and operations demand (logs `power_*.txt`) | 8, 12 |
| `tether_stress.py`, `freefall_trajectory.py`, `climber_descent.py`, `atmospheric_loading.py`, `rendezvous_analysis.py` | the ground-anchored tether: taper, free fall from release, descent from GEO, wind loading, rendezvous speeds (logs `tether_stress.txt`, `freefall.txt`, `climber_descent.txt`, `atmospheric_loading.txt`, `rendezvous.txt`; `tether_run_all.py` runs the five) | 13 |
| `elevator_system.py`, `radiation/elevator_dose_rates.py` | the elevator as one system: pods of 25 to 400 seats, their water shield from the dose along the tether, the descent with a 1.5 g stop, the graded CNT brake track, the Halbach magnets, the heat into the water, the tether with the pods and the track as loads, free fall after a loss of the tether, cargo drop pods (logs `elevator_system.txt`, `elevator_dose_rates.txt`; the dose script needs `aep8` and writes `elevator_dose_rates.npz` to the output folder, which the system script reads) | 13 |
| `elevator_system2.py` | the second pass on the elevator system: the track's thickness from the heat of a pass and its conductivity profile, the ribbon to 2,000 K with a shielded carriage, where the cruise energy goes (passive ribbon, regenerating stator, free fall then one stop), 4,000 m/s and the stop acceleration, the facing-pair and iron-core magnets, throughput against pod spacing, and the safety case (Allen-Eggers, a break below or above the pod, the impulse to a rescue orbit); imports `elevator_system.py` (log `elevator_system2.txt`) | 13 |
| `casing_6000.py`, `run_700_casing_6000.sh` | the ring with a 6,000 kg/m casing for Chapter 16's Table 16.2: the Chapter 3 quadratic with the cable hardware unchanged, halved and sized; the levitation plates and bearing tape for the halved casing weight on `bearing_optimize.py`'s evaluator (`--bearing`); the deployment at 8 and 16 MW through `lim_simulation.py --m_load=6000` with the plates set by `lim_config.configure` (the shell script); the table from the logs (`--table`; logs `casing_6000_*.txt`) | 16 (Table 16.2) |
| `lunar/` | a mass driver on the Moon's surface (its own configuration, physics and simulation, as in the first edition; since round 38 `lunar_simulation.py --altitude_km=N` puts the track on a ring N km up, and with no setting the results are unchanged). The Moon is covered in Chapter 17 and Chapter 19 of Volume I and in Volume IV (the economic case). | 17 |

### Tools (reproduce a table or figure)

| Script | What it does | Chapter |
|---|---|---|
| `tools/ch4_numbers.py` | the numbers of the Chapter 4 tables, written to `runs/ch4_numbers.json` (log `ch4_numbers.txt`) | 4 (Table 4.5, and the tables held for Volume III that were Tables 4.5, 4.6 and 4.10) |
| `tools/ch4_extra.py` | Chapter 4 numbers the tables do not carry | 4 (Table 4.1) |
| `tools/ch4_figures.py` | Figures 4.1 to 4.5 (the design space is `fig04_05_design_space`) and the two figures held for Volume III, `vol3hold_proton_free_share` and `vol3hold_ring_mass_vs_altitude` (were Figures 4.5 and 4.6), as SVG and PNG in `runs/figures_ch04/` | 4 |
| `tools/fig03_02_deployment_tension.py` | Figure 3.2, the cable tension and the bearing load through the deployment, from the time series `lim_simulation.py` writes | 3 (Figure 3.2) |
| `tools/generate_equations_latex.py` | the worked equations with every number from `ring_altitude.py`, as LaTeX in `runs/equations/` (SVG when LaTeX is installed) | 1 to 4, 8 |
| `tools/generate_fig_bearing_cross_section.py` | Figure 7.4, the bearing cross section, in `runs/figures_ch07/` | 7 |
| `tools/ch08_numbers.py` (with `ORBITAL_RING_ARRAY_OFFSET_KM=0`), `tools/ch03_direction_numbers.py` | the Chapter 8 power numbers and the Chapter 3 cable-direction rows | 3 (Table 3.1), 8 (Table 8.1) |
| `tools/lim_tape_current_check.py` | the first check of the tape current of the deployment LIM coil against the THEVA limit, by winding layout and layers (superseded by the next row) | 9 (Table 9.2) |
| `lim_hysteresis.py` | the deployment LIM coil's winding as a set of tapes: the 2-D field each tape sees from the rest of the winding, its measured critical current at that field and angle, and the hysteresis loss on the Brandt-Indenbom strip model (the "brandt" option, the default since 2026-10-27); run alone for its checks | 9 (Sections 9.5 to 9.7), 14 (Table 14.2) |
| `tools/lim_hysteresis_model.py` | the three hysteresis models compared at the design point, the width, winding and turns trade on the Brandt model, and `--tables` for the Table 9.3 and 14.2 forms of the candidate runs (log `lim_hysteresis_model.txt`) | 9, 14 |
| `tools/ch14_thermal_series.py`, `tools/fig14_figures.py` | the thermal time series of the default deployment (cable and wall temperature, cold-side load, radiator width, the losses of a site) and Figures 14.1 and 14.2 drawn from it with the values Chapter 14 quotes | 14 (Figures 14.1, 14.2, Table 14.1) |
| `tools/fig13_figures.py` | Figures 13.2 (speed and brake power of the 100-seat pod at 4,000 m/s, the pod sized by `elevator_system2.py`) and 13.3 (whole elevator per passenger per day against passengers per day, from the throughput table `elevator_system2.py` writes), with the values the captions quote (log `fig17_values_2026-10-28.txt`) | 13 (Figures 13.2, 13.3) |
| `tools/anchor_lines_deployment.py` | the anchor lines during the deployment: the casing's rate of slowing and net weight day by day from the deployment time series, the pull on a stowed line and the gradient term below the casing, the brake energy of paying out 550 km of a trolley line early against after the deployment (the tapered line of Section 11.3), and the day a line tip at 100 km moves through the air at under 500 m/s (log `anchor_lines_deployment_700.txt`) | 11 (Section 11.1) |
| `tools/rising_radius_hanging.py`, `tools/fig_rising_radius.py`, `tools/fig03_02_deployment_tension.py --rising` | from the rising-radius run: the altitude of a point 20, 50, 100 km and a spreader arm's length below the casing day by day against the 150 km limit of Section 11.1, and the longest hang that clears it (`rising_radius_hanging.csv`); the figures of the run (altitude, tension, speeds, the phase 2 anchor reaction, the energy budget) in `runs/figures_rising_radius/`; Figure 3.2 redrawn from the rising series | 3, 11, 12 |
| `tools/rising_radius_study.py` | the deployment study on the rising radius (round 2, 2026-11-06): site power 8 to 24 MW, 150 to 260 turns, 2 to 6 LIMs per site, one at a time and combined, each a quick-step `lim_simulation.py --rising-radius` run through `lim_config.configure` (`--run`), and the table of days, the binding limits, LIM work, thermal peaks and the hardware per site (`--table`; `runs/rising_radius_study/`); the 16 MW and prograde reruns are in `docs/deployment_rising_radius_2026-11.md`, Section 10 | 3, 9, 14 |
| `tools/ch14_thermal_series.py --rising`, `tools/fig14_figures.py` | the thermal series of the rising-radius run and Figures 14.1 and 14.2 from it (2026-11-06; `runs/rising_radius_thermal/`); Figure 3.2 from the rising run is `Vol_III/figure_scripts_2026-11-06/gen_fig03_02_rising.py`; report Section 12 | 3, 14 |
| `tools/rising_radius_design_power.py` | the reruns of round 6a (2026-11-07) with the corrected slip rule: the design's power curve (150 turns, two LIMs, 8 to 24 MW), the 208-turn coil at 12 and 16 MW, and four LIMs per site with 150 and 208 turns at 16 and 24 MW, full-step `lim_simulation.py --rising-radius` runs (`--run`) and the table and curve (`--table`; `runs/rising_radius_design/`); report Section 15 | 8, 9, 14 |
| `tools/ch4_worst_orbits.py` | Table 4.4 and the lifetime rows of Table 4.7: the released cable's worst-case orbits at the design point and their lifetimes by the rules the repository has (the orbit-averaged decay on the Vallado mean atmosphere, that over the cycle-averaged factor, the circular bound) | 4 |
| `tools/design_point_numbers.py` | the hand-arithmetic rows of the design-point numbers sheet, October (fixed quadratic) beside new (rising), both cables: the Chapter 3 checks, Table 4.1, the Chapter 12 ratios, Chapter 15 and 17 quotes (`docs/design_point_numbers_2026-11.md`) | 1, 3, 4, 12, 15, 16, 17 |
| `tools/rising_radius_turns_sweep.py` | the number of turns at 12 MW (round 5, 2026-11-06): 120 to 280 turns per phase coil, two LIMs per site, the cable of the rising quadratic, full-step `lim_simulation.py --rising-radius` runs with the 183.1 A cap of the 208-turn winding and with each winding's own cap (`--run`), the table of days, the binding limits, LIM work, hysteresis, cryogenic power, tape and the end-of-run voltage, and the days-against-turns curve with its minimum (`--table`; `runs/rising_radius_turns/`); report Section 14 | 9, 14 |
| `tools/rising_radius_power_sweep.py` | the site power sweep on the rising radius with the cable of the rising quadratic (round 4, 2026-11-06): two LIMs per site at 208 turns from 6 to 24 MW, four LIMs at 208 turns from 8 to 32 MW and at 150 turns from 12 to 32 MW, full-step `lim_simulation.py --rising-radius` runs (`--run`), the table with the binding limits, LIM work, thermal peaks, tape, panel width and the quadratic's cable, and the days-against-power curves with their knees (`--table`; `runs/rising_radius_sweep/`); report Section 13 | 8, 9, 14 |
| `tools/rising_radius_options.py` | the deployment options table (round 3, 2026-11-06): the eight cases of the brief (8, 12, 16 MW per site with two LIMs; four LIMs at 8 and 16 MW, with 208 and 150 turns; six LIMs at 24 MW, 208 and 150 turns), each a full-step `lim_simulation.py --rising-radius` run (`--run`, hours each), and the table for Chapter 9's section on shortening the deployment (`--table`; `runs/rising_radius_options/`): days and phases, the 100 kV day, LIM work, peak site power with the ring total and the deployment panel width, the thermal peaks, the hardware on the cable with the quadratic's design point for it, the tape and cryogenic plant per site, the phase 2 anchor reaction, and the day a 450 and a 550 km hang clears 150 km; report Section 11 | 3, 9, 12 |
| `tools/lim_tape_limit.py` | the deployment LIM coil on the measured tape limit: the field at every tape of its own winding, the worst tape's critical current at its own field and angle (Robinson 70 K data), the layers, the coil current limit, the hysteresis by layer and width, the turns trade; `--tables` reads the deployment logs into the forms of Tables 9.3 and 14.2 (log `lim_tape_limit.txt`) | 9 (Table 9.2, Sections 9.5 to 9.7), 14 (Table 14.2) |
| `tools/fig09_01_traveling_wave.py`, `tools/fig09_02_load_angle.py` | Figures 9.1 and 9.2, in `runs/figures_ch09/` | 9 |
| `tools/numbers_700_hand.py` | hand calculations that check quoted numbers (Table 2.1, horizon, array shading) | 2, 3, 4, 11, 12 |
| `tools/number_sheet_hw10686.py` | the number sheet of the cable hardware change, from two folders of logs | the renumbering pass |
| `tools/lsm_chapter_metrics.py`, `tools/lsm_n_optimization_demo.py` | energies and cryogenic loads of the launch on the ruled stator, with the heat in the stator's tape; why a fixed stator turn count was best on the 130 m stator (logs `lsm_chapter_metrics.txt`, `lsm_n_optimization.txt`) | 10 |
| `tools/make_bifacial_24hr_graph.py`, `tools/make_solar_hammock_plots.py` | the solar panel and suspended array figures, in `runs/graphs_power/` | 8, 12 |
| `tools/sled_passage_config_table.py` | the configuration table of the sled passage problem | review only |
| `tools/graph_plate_thickness_vs_thrust.py`, `tools/hts_coil_inductance_analysis.py` | thrust against plate thickness; HTS coil inductance with eddy currents | 9 (not named by the chapter) |

### Design history

Kept and runnable, labelled in their first line. The bearing they describe is not the adopted one.

| Script | What it is | Chapter |
|---|---|---|
| `levitation_simulation.py all`, `levitation_physics.py`, `levitation_config.py` | the Halbach limiter bearing that Chapter 7 considered and did not adopt (log `levitation.txt`) | 7 |
| `compensation_tracks.py` | the six-track layout with Halbach and LIM limiters, also not adopted (log `compensation_tracks.txt`) | 7 |
| `sled_passage_limits.py`, `sled_passage_pulsed.py`, `sled_passage_spread.py` | the steps of the sled passage work that led to the adopted bearing (logs `sled_passage_limits.txt`, `sled_passage_pulsed.txt`, `sled_passage_spread.txt`) | 7 |

### Not yet mapped to a revised chapter

`gomory_lim_analysis.py`, `field_distribution.py`, `reentry.py`, `hts_coil_inductance_analysis.py` (in `tools/`), `gyro_simulation_v02.py`, `tools/lim_optimizer_alu.py`, `tools/lim_optimizer_gTiAl.py`. Chapters 10 onward have not yet been revised for the 700 km design; `docs/CHAPTER_MAP.md` maps Chapters 1 to 9 (and Chapter 14's figures).

## Environment variables

| Variable | Meaning | Default |
|---|---|---|
| `ORBITAL_RING_ALT_KM` | ring altitude in km | 700 |
| `ORBITAL_RING_CABLE` | `retrograde` or `prograde` | retrograde |
| `ORBITAL_RING_HW_KGM` | cable hardware mass per meter, kg/m | 10686 |
| `ORBITAL_RING_SLIP_RULE` | `both` (the deployment controller lowers the LIM slip toward 0.5 % at the coil voltage limit as it does at the site power cap) or `power` (the October rule: the power cap alone) | both |
| `ORBITAL_RING_QUADRATIC` | `rising` (the cable sized from the build orbit, conserving angular momentum) or `fixed` (the October 2026 quadratic, everything starting at the circular speed of the design radius) | rising |
| `ORBITAL_RING_ARRAY_OFFSET_KM` | how far below the ring the solar array hangs, km (0 puts the panels on the ring) | 100 |
| `ORBITAL_RING_OUT` | the folder every script writes to | runs |

Every script that imports `ring_altitude.py` reads the first five; each script's docstring says which it uses. For example, `ORBITAL_RING_ALT_KM=800 python ring_altitude.py` prints the 800 km reference table, and `ORBITAL_RING_CABLE=prograde python j2_simulation.py --inclination=20` runs the prograde ring.

## Tests

```bash
pip install pytest
python -m pytest tests
```

About a minute. The test asserts the design point of `ring_altitude.py` to the precision the book quotes, runs the 22 fast simulations and compares their headline lines with `tests/reference/` (copied from the reference run), and checks the 13 slow simulations against the logs of your own `python run_all.py` run (skipped, with the command to make them, until that run exists). Any difference is a changed number: the reference lines carry no run-time stamps and no paths.

## Data and documentation

- `data/`: input files the scripts read, all tracked: the THEVA tape data (used with permission of THEVA), the three solver caches with their recompute commands, and three design-history logs. See `data/README.md`.
- `docs/LIM_README.md` and `docs/LSM_README.md`: the manuals of the deployment simulator and the mass driver, written for the first edition at 250 km.
- `docs/CHAPTER_MAP.md`: for Chapters 1 to 9, the script and log behind each table and figure.
- `radiation/README_radiation.md`: the Chapter 5 radiation chain.

## License

MIT License, see `LICENSE`.

## Citation

Paul G. de Jong, *Orbital Ring Engineering, Volume I* (the design review of the orbital ring). https://orbitalring.space and https://github.com/kjpaul/orbitalring
