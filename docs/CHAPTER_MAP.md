# Chapter map: which script and log is behind each table and figure

*Orbital Ring Engineering, Volume I* (the design review of the orbital ring; the chapters as renumbered on 2026-10-29), Chapters 1 to 9. Logs are the files `python run_all.py` writes into the output folder (`runs/` by default); the equation images come from `tools/generate_equations_latex.py`, which takes every number from `ring_altitude.py`. Figures marked "drawn" are diagrams made by hand, not by a script. Chapter 10 onward have not yet been revised for the 700 km design and are not mapped here.

## Chapter 1: The Ring and Its Orbit

| Item | Script | Log or file |
|---|---|---|
| Table 1.1, orbital parameters at 700 km with 250 km for comparison | `ring_altitude.py` (`ORBITAL_RING_ALT_KM=250` for the second column) | `ring_altitude_700.txt`, `ring_altitude_250.txt` |
| Equations 1.3 to 1.8 (orbital velocity, gravity, ground-synchronous velocity, net acceleration, circumference at 700 km) | `tools/generate_equations_latex.py` | `equations/eq01_02_vorbit_700.tex` to `eq08_circumference_700.tex` |
| Equations 1.1, 1.2, 1.6 (sidereal day, angular velocity, equatorial surface speed) | constants, no script | |

## Chapter 2: Equatorial versus Inclined Orbits

| Item | Script | Log or file |
|---|---|---|
| Equation 2.1, the peak J2 lateral acceleration at 700 km and 30 degrees (9.0856e-3 m/s2) | `j2_simulation.py --inclination=30` | `j2_retrograde_i30.txt` |
| Equation 2.2, the J2 rate of the deployed retrograde ring at 700 km and 30 degrees (6.0679 degrees per day, eastward: the satellite rate, 5.9935, times v_orbit / v_mom) | `j2_simulation.py --inclination=30 --deployment=runs/design_run/rising_radius_daily.csv` (the end of Phase 1 and Phase 3; Phase 2 prints the rate at the states of the design's deployment run, which `run_all.py` writes into `design_run/` as `lim_simulation_design`: 165 turns, 12 MW, two LIMs per site, 368.0 days. `run_all.py` passes the file; Phase 2 is skipped when no file is named) | `j2_retrograde_i30.txt` |
| Table 2.1, lateral Earth-tracking forces by inclination | `anchor_line_analysis.py --inclination=5, 10, 20, 30`; hand check in `tools/numbers_700_hand.py` | `anchor_700_i5.txt` to `anchor_700_i30.txt` |
| Equation 2.9, lateral kinetic energy of the ring | `tools/generate_equations_latex.py` | `equations/eq02_09_lateral_KE.tex` |
| Figures 2.1 to 2.5 and 2.7 (great circle against latitude line, rotation radius, Earth spinning inside the ring, apex and node velocities, staged atmospheric braking) | drawn | `images/figures/fig02_01` to `fig02_07` in the book |
| Figure 2.6, relative ground velocity around the ring at 30 degrees | no script in this repository found for this plot [UNVERIFIED] | |
| Casing velocity at the apex and the nodes (447 m/s at 30 degrees) | `j2_simulation.py` | `j2_retrograde_i30.txt` |

## Chapter 3: The Cable

| Item | Script | Log or file |
|---|---|---|
| Table 3.1, prograde against retrograde cable at 700 km | `ring_altitude.py` (`ORBITAL_RING_CABLE=prograde` for the second column) | `ring_altitude_700.txt`, `ring_altitude_700_prograde.txt` |
| Equations 3.7 to 3.11 (delta-v, cable velocity, tension, second moment of area, bending length) | `tools/generate_equations_latex.py` | `equations/eq03_07_dv_retro_eq.tex`, `eq03_08_vcable_retro_eq.tex`, `eq03_09_tension_retro_eq.tex`, `eq03_10_second_moment.tex`, `eq03_11_Lchar.tex` |
| Equations 3.2 to 3.6 (momentum conservation, tension, stress, the sizing quadratic) | symbolic, no script; the quadratic is `ring_altitude.cable_mass_structural` | |
| Section 3.2, deployment time and energy (499.7 days at 8 MW per site, 427.3 at 16 MW, 18.8 EJ, on the flat winding at the measured tape limit with the Brandt-Indenbom hysteresis, the default since 2026-10-27; 597.8 and 424.6 on the 2026-10-26 pancake with the book's loss factor; 599.7 and 461.0 on the old 163 A cap) | `lim_simulation.py`; `ring_altitude.py` for the energy | `lim_simulation.txt`, `lim_simulation_16MW.txt` (the same runs as `lim_simulation_brandt_flat3mm_N208_8MW.txt`, `..._16MW.txt`), `ring_altitude_700.txt` |
| Figure 3.1, hoop tension force cancellation | drawn | |
| Section 3.2, the strain and the ring's radius: the deployment rerun with the radius as a state variable (the build orbit at 527 km, the 173 km rise, angular momentum in place of linear momentum, the final tensioning against the Earth through the anchor lines); not yet in the chapter (2026-11-06) | `lim_simulation.py --rising-radius` (`rising_radius.py`); the figures by `tools/fig_rising_radius.py --deployment=FILE` (the run's `rising_radius_daily.csv`, named; no default file) and `tools/fig03_02_deployment_tension.py --rising` | `rising_radius_lim_simulation.txt`, `rising_radius_daily.csv`, `rising_radius_deployment_tension.csv`, `rising_radius_summary.json`, `figures_rising_radius/`; report `docs/deployment_rising_radius_2026-11.md` |
| Round 2 of the rising radius (2026-11-06): the 16 MW rerun (573.9 days), the prograde deployment (476.9 days, 18.2 EJ against the fixed-radius 14.6), the turns variants, and the study of site power, turns and LIMs per site (not yet in the chapters) | `lim_simulation.py --rising-radius` with `lim_config.configure(MAX_SITE_POWER=16e6)` and with `ORBITAL_RING_CABLE=prograde`; `tools/rising_radius_study.py` | `rising_radius_16MW/`, `rising_radius_prograde/`, `rising_radius_study/` under the output folder; `docs/deployment_rising_radius_2026-11.md` Section 10 |
| The loose ends of the numbers pass (2026-11-07, round 6b): Table 4.5 from one rule (a tenth of the casing), Table 4.4's two candidate rules (`tools/ch4_worst_orbits.py`), the lighter casing's deployment with the design (`lim_simulation.py --m_load=6000 --rising-radius`), the four- and six-LIM rows of Table 9.4, the lowering spool on the design run (`tools/anchor_lines_deployment.py --length=`), Figures 2.4 and 8.1 and Equation 8.1 at the design point, the HVDC conductor at the book's 60 MS/m | as named | `rising_radius_design/casing_6000/`, `rising_quadratic/all/ch4_worst_orbits.txt`, `anchor_lines_deployment_*km.txt`, `power_12MW/`; `docs/deployment_rising_radius_2026-11.md` Section 16; the addendum of `docs/design_point_numbers_2026-11.md` |
| The slip rule at the voltage limit and the reruns Section 9.8 quotes (2026-11-07, round 6a): the controller lowers the slip at the coil voltage limit as at the power cap (`ORBITAL_RING_SLIP_RULE=power` restores October); the design's power curve, the 208-turn coil and the four-LIM options rerun; the thermal series of the design (150 turns, 12 MW) for Figures 14.1, 14.2 and Table 14.2; the numbers sheet of the design point for the re-keying, with the hard-coded October cable fixed in `debris_simulation.ring_state`, `radiation/sweetspot.py`, `radiation/fig05_04_sky_under_cable.py`, `tools/ch03_direction_numbers.py` and `tools/ch08_numbers.py` | `lim_simulation.py`, `tools/rising_radius_design_power.py`, `tools/ch14_thermal_series.py --rising --set ...`, `tools/design_point_numbers.py` | `rising_radius_design/`, `design_point_sheet/` under the output folder; `docs/deployment_rising_radius_2026-11.md` Section 15; `docs/design_point_numbers_2026-11.md` |
| The number of turns at 12 MW (2026-11-06, round 5): Section 9.7's choice redone for the round-4 design, 120 to 280 turns at 12 MW with two LIMs per site (not yet in the chapters) | `tools/rising_radius_turns_sweep.py` | `rising_radius_turns/` under the output folder; `docs/deployment_rising_radius_2026-11.md` Section 14 |
| The rising quadratic (2026-11-06, round 4): the cable sized from the build orbit so that the deployment ends at 700 km and 12.5 GPa on internal momentum alone (structural 92,883 kg/m, 8,330.8 m/s, 683.0 GN, 4,606 Mt; prograde 71,386 kg/m, 8,420.5 m/s, 524.9 GN), the verification run at 8 MW and the site power sweep for two and four LIMs per site (not yet in the chapters; the October design point behind `ORBITAL_RING_QUADRATIC=fixed`) | `ring_altitude.py` (`V_MOM`, `R_BUILD`, `deployment_energy`), `lim_simulation.py --rising-radius`, `tools/ch14_thermal_series.py --rising`, `tools/rising_radius_power_sweep.py`, `run_all.py` for the reruns | `rising_quadratic/` and `rising_radius_sweep/` under the output folder; `docs/deployment_rising_radius_2026-11.md` Section 13 |
| Figures 3.2, 14.1 and 14.2 redrawn from the rising-radius run (2026-11-06) | `tools/ch14_thermal_series.py --rising` and `tools/fig14_figures.py`; `Vol_III/figure_scripts_2026-11-06/gen_fig03_02_rising.py` | `rising_radius_thermal/` under the output folder; `Vol_III/images/figures/`; `docs/deployment_rising_radius_2026-11.md` Section 12 |
| Round 3 of the rising radius (2026-11-06): the deployment options table for Chapter 9's section on shortening the deployment, eight cases at full time steps, with the hang schedule of the 12 MW and the 16 MW four-LIM options for Chapter 12 and the quadratic's design point with the extra plates for Chapter 3 (not yet in the chapters) | `tools/rising_radius_options.py` | `rising_radius_options/` under the output folder; `docs/deployment_rising_radius_2026-11.md` Section 11 |
| Figure 3.2, cable tension, stress, casing net weight and cable excess force through the deployment; the deployment tension table of Section 3.2 (0, 13.1, 118.3, 328.6, 740.3, 845.6 GN at casing slowdowns of 0 to 8,020 m/s) | `lim_simulation.py` (the "DEPLOYMENT TENSION" section and `lim_deployment_tension.csv`), drawn by `tools/fig03_02_deployment_tension.py FILE` (the series is named as the first argument, there is no default file). The book's image is drawn from the design run's series, `design_run/rising_radius_deployment_tension.csv`, by `tools/round9_book_figures.py --only=3.2` (checked on 2026-12-03: the same paths and labels as the book's file). The older figure was drawn from the default run's series (since 2026-10-27 the flat winding on the Brandt model, `deployment_tension_700_brandt_flat.csv`, 499.7 days, the casing at rest on day 433); `ORBITAL_RING_CABLE=prograde` for the prograde curve | `lim_simulation.txt`, `figures_ch03/fig03_02_deployment_tension_700.svg` |

## Chapter 4: Why 700 Kilometers? Catastrophic Failure and the Design Altitude

| Item | Script | Log or file |
|---|---|---|
| Table 4.1, collision energy against casing mass participation | `tools/ch4_extra.py` | printed to the console |
| Section 4.4, the tension at the middle of a 1,000 km piece of released cable hanging along the vertical (on a circular orbit at the ring's radius, and at the perigee of the released cable's orbit) | `tools/ch4_extra.py` | printed to the console |
| Equation 4.4, the apogee of the released cable (was Equation 4.10) | `tools/generate_equations_latex.py` | `equations/eq04_04_apogee.tex` |
| Held for Volume III (were Equations 4.3 to 4.5, 4.11, 4.16, 4.18): centrifugal and net acceleration, gap crossing time, apogee at 700 km, lifetime estimate, critical delta-v at 700 km | `tools/generate_equations_latex.py` | `equations/vol3hold_eq04_03_a_centrifugal.tex`, `vol3hold_eq04_04_a_net_outward.tex`, `vol3hold_eq04_05_t_gap.tex`, `vol3hold_eq04_11_apogee_700.tex`, `vol3hold_eq04_16_lifetime.tex`, `vol3hold_eq04_18_dv_crit_700.tex` |
| Table 4.5 (prompt soot by altitude and beta), and three tables held for Volume III: the released cable's orbit by altitude (was Table 4.5), fragment lifetimes on a circular orbit (was Table 4.6), the 250 km cases (was Table 4.10) | `tools/ch4_numbers.py`, built on `debris_orbits.py` and `debris_simulation.py` | `ch4_numbers.txt`, `ch4_numbers.json` |
| Table 4.7, 250 km against 700 km (was Table 4.12) | `ring_altitude.py` at both altitudes, `debris_simulation.py`, `tools/ch4_numbers.py` | `ring_altitude_250.txt`, `ring_altitude_700.txt`, `debris_simulation.txt`, `ch4_numbers.txt` |
| Apogee of the released cable (4,565 km; 2,131 and 8,113 km for the two halves) | `debris_orbits.py` | `debris_orbits.txt` |
| Drag lifetimes by altitude (Section 4.6) | `altitude_trade.py` (needs pymsis) | `altitude_trade.txt` |
| Minimum safe altitude and the ejecta populations | `debris_simulation.py` | `debris_simulation.txt` |
| Figure 4.1 (orbit of the released cable, `fig04_01_kepler_orbit`), Figures 4.2 to 4.4 (`fig04_02_released_cable_orbits`, `fig04_03_fragment_lifetime`, `fig04_04_ejecta_soot_vs_altitude`) and Figure 4.5, the design space (`fig04_05_design_space`; was Figure 4.7). Held for Volume III: the proton-free share (`vol3hold_proton_free_share`, was Figure 4.5) and the ring mass against altitude (`vol3hold_ring_mass_vs_altitude`, was Figure 4.6) | `tools/ch4_figures.py` (the proton-free share reads `radiation/igrf_altscan_clean.txt`) | `figures_ch04/*.svg` and `.png` |

## Chapter 5: The Radiation Environment at 700 km

All scripts run from the `radiation/` folder and write there; see `radiation/README_radiation.md` for the order and the packages (the Geant4 and AP-8 results are tracked, so the tables can be rebuilt without them).

| Item | Script | Log or file |
|---|---|---|
| Table 5.1, the anomaly sector on the equator as of 2026 | `radiation/igrf_sector.py`, `radiation/igrf_altscan.py` | `igrf_sector.txt`, `igrf_altscan_clean.txt` |
| Table 5.2, trapped proton flux on the equator by altitude; Figure 5.2, flux around the ring | `radiation/ch5_figure.py` | `fig05_02_proton_flux_around_ring.svg` and the rows it prints |
| Table 5.3, range of protons in water, aluminium and carbon | NIST PSTAR tables `radiation/pstar_*.txt`, read by `radiation/response.py` | |
| Table 5.4, dose from trapped protons behind a water shield | `radiation/tables_trapped.py` (`fold_trapped.py`, Geant4 runs in `out_trap/`) | `tables_trapped_igrf2026.txt`, `tables_trapped_epoch.txt` |
| Table 5.5, solar cell degradation; Table 5.6, dose in silicon behind aluminium | `radiation/solar_cal.py`, `radiation/ch5_tables.py` | `solar_cal.txt`, `ch5_tables.txt` |
| Table 5.7, cosmic ray dose behind a water shield | `radiation/gcr.py` | `gcr_per_sr.txt` |
| Tables 5.8 and 5.9, dose under the cable (trapped protons, cosmic rays) | `radiation/sweetspot_trapped.py`, `radiation/sweetspot_run.py`, `radiation/sweetspot_scan.py` | `sweetspot_trapped.txt`, `sweetspot_gcr.txt` |
| Table 5.10, dose limits and reference values | from the sources cited in the chapter, no script | |
| Equation 5.1, the geomagnetic cutoff rigidity at 700 km | not in `tools/generate_equations_latex.py`; a hand-made image [UNVERIFIED] | |
| Equation 5.2, the kinetic energy of a proton at the vertical cutoff (11.6 GV gives 10.7 GeV) | `tools/generate_equations_latex.py` (the 11.6 GV and the proton's 0.938 GeV are typed in the entry); `radiation/spe_700.py` prints the same 11.6 GV and 10.7 GeV | `equations/eq05_02_proton_cutoff_energy.tex` |
| Low-energy protons and atomic oxygen checks (Section 5.10) | `radiation/ch5_checks.py`, `radiation/lowE_protons.py` | printed to the console |
| Figure 5.2, the sky seen from the room under the cable (shares of the sky from the sweet-spot logs) | `radiation/fig05_04_sky_under_cable.py` (reads `sweetspot_gcr.txt`, `sweetspot_trapped.txt`) | `fig05_04_sky_under_the_cable.svg` |
| Figure 5.3, dose against shield thickness, trapped protons and cosmic rays | `radiation/fig05_03_dose_vs_shield.py` (reads `tables_trapped_igrf2026.txt`, `sweetspot_gcr.txt`) | `fig05_03_dose_vs_shield.svg` |
| Figure 5.1, the anomaly sector on the equator as a strip map (Section 5.2) | `radiation/fig05_01_anomaly_sector_map.py` (reads `ap8_igrf2026_spectra.npz`; land from the Wikipedia "Equator" crossing table) | `fig05_01_anomaly_sector_map.svg` |
| Solar particle event dose (Section 5.9): reference events, quiet and storm-time cutoff, dose per event behind 5, 20, 100 cm of water and under the cable | `radiation/spe_700.py` (King 1974 and Koldobskiy et al. 2021 spectra, Stormer cutoff of `sweetspot.py`, Geant4 proton responses) | `spe_700.txt` |

## Chapter 6: Core Superconducting Technologies

| Item | Script | Log or file |
|---|---|---|
| Table 6.1, layers of the Theva TPL4000 tape | from the manufacturer's data, no script | |
| Table 6.2, critical current of a 12 mm Theva AP tape in a magnetic field | the 0 degree column of `data/THEVA_Pro-Line_Advanced_Pinning_2G_HTS_70K_Field_Dependence.csv` (the file `bearing_design.read_theva` reads), no script | |
| Table 6.3, solenoid and Halbach geometries on the ring | no script found [UNVERIFIED]; the chapter is a technology survey | |
| Equation 6.1 (Section 6.7), the field at the center of a thin flat coil: 6.3 T for 500 turns, 500 A and a radius of 0.025 m | an illustration typed in the book, no script behind it and no design value in it; the image entry is in `tools/generate_equations_latex.py` | `equations/eq06_01_coil_center_field.tex` |
| Figures 6.1 to 6.4 | drawings and photographs | |

## Chapter 7, Sections 7.1 to 7.4: Electromagnetic Levitation, EML vs EDL

| Item | Script | Log or file |
|---|---|---|
| Table 7.1, the three families of magnetic levitation | survey, no script | |
| Equation 7.1, the drag over the lift of the electrodynamic comparison (0.0011 at 8,847 m/s), and the drag that follows in the text (108 N on each meter, 0.96 MW per meter, about 42,000 GW around the ring) | `tools/generate_equations_latex.py` (the ratio from `ring_altitude.V_REL` with the chapter's 3.5e7 S/m and 25 m; the drag is the ratio times the casing's weight, `M_LOAD_M` x `G_NET`; printed in its value list as `EDL_RATIO`, `EDL_DRAG_N_M`, `EDL_POWER_MW_M`, `EDL_POWER_GW`) | `equations/eq07_01_edl_drag_lift_700.tex` |
| Equation 7.3, the field that carries 95,000 N on each meter over a 2.4 m pole face (0.32 T) | `tools/generate_equations_latex.py` (the weight from `ring_altitude.py`, the width typed) | `equations/eq07_03_plate_field.tex` |
| Figures 7.1 and 7.2 (`fig07_01_eml_vs_edl_mechanism`, `fig07_02_edl_lift_drag`) | no script in this repository found for these two figures [UNVERIFIED]; `levitation_simulation.py` (design history) draws the related `fig_levitation_*` figures | `graphs_levitation/` |

## Chapter 7: The Levitation System

The adopted bearing: four tracks of air-core superconducting coils (two support tracks under the cable with driven compensation windings, two lift tracks above it), four plates on the cable, no iron on the casing.

| Item | Script | Log or file |
|---|---|---|
| Table 7.1, reference case for the levitation system | `ring_altitude.py`; `final_bearing.py` Part A (the ring renumbered with the bearing's plates) | `ring_altitude_700.txt`, `final_bearing.txt` |
| Table 7.2, tape current in a support track against the corner limit | `final_bearing.py` Part D.1 (bundle shape, the corner field) | `final_bearing.txt` |
| Table 7.3, pull of a 1 m air-core loop on a 200 mm plate and the turns per bundle | `final_bearing.py` Part A, from the air-core cache `bearing_mass.py` makes (`data/bearing_air.json`) | `final_bearing.txt`, `bearing_mass.txt` |
| Table 7.4, compensation pull and casing movement during a launch | `final_bearing.py` Parts B and F (the dynamics cases) | `final_bearing.txt` |
| The 114 cases, no single failure leads to contact, smallest gap 50 mm | `final_bearing.py` Part B.6 | `final_bearing.txt` |
| The field solver and its check (named at Section 7.5) | `magnetostatic_2d.py`, `bearing_fem_check.py` | `bearing_fem_check.txt` |
| The mass argument against iron (named at Section 7.5) | `bearing_mass.py` | `bearing_mass.txt` |
| Section 7.7, the sled passage: 12.6 g radial load, the neutral speed, the casing's momentum | `sled_passage_simulation.py` | `sled_passage.txt` |
| The rejected options (Halbach limiters, LIM limiters, 200 m coils) | `compensation_tracks.py`, `sled_passage_limits.py` (design history) | `compensation_tracks.txt`, `sled_passage_limits.txt` |
| Figure 7.4, the bearing cross section | `tools/generate_fig_bearing_cross_section.py` | `figures_ch07/fig07_04_bearing_cross_section.svg` |
| The driven coils' voltage, insulation, current sharing and leads; the coupling of the load winding and the persistent support winding (the 2026-11-12 proof-read questions) | `bearing_electrical.py` (Parts 1a to 1d, `--part=sweep` for the protection-rise and lift-coil-length sweep) | `bearing_electrical.txt`, `bearing_electrical_sweep.txt` |
| What the flux pumps are asked to do and can do; the 114 cases with the support current frozen and the longest protection rise; whether a soldered persistent coil can be charged or protected (the 2026-11-12 layout round, Stage A); Stage B: the switched support winding (a cold 1 milliohm switch and a 1 kV supply per coil: modes, takeover, recovery, no power, failures, quench protection by the switch) and the 114 cases for the decoupled load winding, the switched support and both together | `bearing_layout.py` (`--part=switched`, `layouts`, `mass`, `stageB`; `demand`, `frozen`, `passages`, `pumps`, `solder`) | `bearing_layout.txt`, `bearing_layout_cases_tau<ms>_<on|frozen>.txt` |
| The bearing's coils, Stage B (2026-11-12): the support coils charged through a transformer, cold diodes and a superconducting switch strip (no pumps, no leads), the fast coils' length and rise with the support frozen, a standing bias, the load compensation coils on their own tracks and plates, the lightest plates, the 114 cases of the chosen combination, the 75 and 50 mm gap, the fields for Table 7.4, the plate heat of a launch, and the design point with six plates | `bearing_stageB.py` (`--part=slow`, `fast`, `fasttable`, `bias`, `layout`, `plates`, `whole`, `gap`, `table74`, `heat`), `tools/stageB_design_point.py` (`--hw`, `--all-runs`, `--lim`, `--sheet`, `--arith`) | `bearing_stageB_*.txt`, `stageB_hw/` (report `Vol_III/bearing_stageB_2026-11-12.md`) |
| The bearing, round 4 (2026-11-13): the support coils charged from a DC supply through leads (lead heat, the strip's substrate, the charging allowance, the failure table), the fast coils' series turns (1 to 20, the 1,500 A case, 12 mm against 3 mm tape), how the fast coils are fed and what the supplies and stores weigh (the 120 MVA per metre invariant, warm against cold feeds, the family count), the bias, the plate candidates at 2.5 mm, the cases on the 12,000 kg/m casing, the cold width and the deployment days of the candidates | `bearing_round4.py` (`--part=slow`, `turns`, `feed`, `bias`, `plates`, `casing`, `width`), `tools/round4_deployment.py` (`--list`, `--copy`, `--run=<tags>`) | `bearing_round4_*.txt`, `round4_hw/<tag>/` (report `Vol_III/bearing_round4_2026-11-13.md`) |

## Chapter 6, Sections 6.10 to 6.13: AC, DC, and Three-Phase Currents

| Item | Script | Log or file |
|---|---|---|
| The table of where DC lives on the ring and the two current figures (their numbers in the merged Chapter 6 not checked [UNVERIFIED]) | survey and drawings, no script | |
| Equation 6.2 (Section 6.12), the LIM's supply frequency: 44 Hz is 8,847 m/s over twice the 100 m pole pitch | no script beyond the two inputs: `ring_altitude.py` (`V_REL`, the cable past the casing, 8,847.0 m/s) and `lim_config.py` (`TAU_P` = 100.0 m); the image entry in `tools/generate_equations_latex.py` reads both (44.2 Hz, printed as 44) | `equations/eq06_02_lim_frequency.tex` |

## Chapter 8: Powering the System

| Item | Script | Log or file |
|---|---|---|
| Table 8.1, the HVDC conductors, and Table 8.2, the power budget summary (ring-mounted panels for deployment, demand during operations) | `power_simulation.py` with `ORBITAL_RING_ARRAY_OFFSET_KM=0`, `--power=12 --width=82.56` for the design (12 MW per site, 82.56 m of panel, which the book prints as 83 m; 257.3 GW of peak flow at 73.5 degrees), `--power=16` for the 16 MW case; `--demand=ops` for operations. The chapter's numbers come from `ORBITAL_RING_ARRAY_OFFSET_KM=0 python tools/ch08_numbers.py` (built on `power_config.py` and `power_physics.py`). | `power_deployment_ring_mounted_8MW.txt`, `power_deployment_ring_mounted_16MW.txt`, `power_ops.txt` |
| Figure 8.1, power around the ring during deployment (`fig08_01_ring_power_profile_700`) | `power_simulation.py --power=12 --width=82.56 --save ring_profile` with `ORBITAL_RING_ARRAY_OFFSET_KM=0` | `graphs_power/01-ring_profile.png` |
| Equations 8.1 and 8.2, deployment power and expanded power | `tools/generate_equations_latex.py` | `equations/eq08_01_deploy_power_700.tex`, `eq08_02_expanded_power_700.tex` |
| A check of the solar model behind the 291 W/m2 of Chapter 8 and the 293 W/m2 of Chapter 12 (2026-12-03, report only, no default changed): the direct sunlight on the inward face between 90 degrees and the shadow, the reflected light by an integration over a Lambertian Earth in place of the phase law, and the Sun's declination over the year | `tools/ch08_solar_model_check.py` | printed to the console |

## Chapter 9: Linear Induction and Linear Synchronous Motors

| Item | Script | Log or file |
|---|---|---|
| Table 9.1, choosing between a LIM and an LSM | the comparison draws on the three motor runs below; no single script | `lim_simulation.txt`, `lsm_simulation.txt`, `md_simulation.txt` |
| Table 9.2, LIM parameters for deployment | `lim_simulation.py` (parameters in `lim_config.py`, physics in `lim_physics.py`); the 16 MW column from the second run | `lim_simulation.txt`, `lim_simulation_16MW.txt` |
| Table 9.2, the tape current rows (layers of 3 mm tape, the limit in the winding's field, the coil current limit) | `tools/lim_tape_limit.py` (the field at every tape of the coil's own winding, the Robinson 70 K angle data of `data/`; the first check `tools/lim_tape_current_check.py` is superseded) | `lim_tape_limit.txt` |
| Table 9.3, deployment results on the measured tape limit (8 and 16 MW per site); Section 9.7, the turns trade (100, 150, 208, 300 turns) | `lim_simulation.py` with `lim_config.TAPE_LIMIT_MODE = "measured"` (the default since 2026-10-26); `run_700_lim_tapelimit.sh`; `tools/lim_tape_limit.py --tables` for the table forms | `lim_simulation_tapelimit.txt`, `lim_simulation_tapelimit_16MW.txt`, `lim_simulation_tapelimit_N100_8MW.txt` to `..._N300_16MW.txt`; report `lim_tape_limit_report_2026-10-26.md` (its pancake figures superseded by the next row) |
| The stator hysteresis on the Brandt-Indenbom strip model, the width, winding and turns trade on it, and the deployment of the candidates (Sections 9.5 to 9.7, Table 9.3; the flat winding and the Brandt model are the defaults since 2026-10-27) | `lim_hysteresis.py` (the field at every tape, the loss, its checks), `tools/lim_hysteresis_model.py` (comparison, trade; `--tables` for the table forms), `run_700_lim_brandt.sh` | `lim_hysteresis_model.txt`, `lim_hysteresis_model_tables.txt`, `lim_simulation_brandt_flat3mm_N208_8MW.txt` and the other seven candidates; report `lim_hysteresis_model_report_2026-10-27.md` |
| Table 9.3, mass driver LSM parameters | `lsm_simulation.py` (parameters in `lsm_config.py`; the ruled 6 m stator is the default since 2026-11-17, `ORBITAL_RING_LSM_STATOR=table96` gives the 130 m stator); `tools/lsm_chapter_metrics.py` for the energies and cryogenic loads | `lsm_simulation.txt`, `lsm_chapter_metrics.txt` |
| Figure 9.1, how three phases make a traveling wave; Figure 9.2, the load angle of a linear synchronous motor | `tools/fig09_01_traveling_wave.py`, `tools/fig09_02_load_angle.py` (no ring numbers in them) | `figures_ch09/fig09_01_traveling_wave.png`, `figures_ch09/fig09_02_load_angle.png` (and .svg) |
| Equations 9.1 to 9.3, slip frequency, LSM thrust, back EMF (symbolic) | `tools/generate_equations_latex.py` | `equations/eq09_01_slip_frequency.tex` to `eq09_03_back_emf.tex` |

## Chapter 9, Sections 9.5 to 9.8: The LIM Deployment

| Item | Script | Log or file |
|---|---|---|
| The deployment at 8 MW and 16 MW per site: time, current, slip, plate heating, the voltage limit (Sections 9.5 to 9.8) | `lim_simulation.py`, the scripts the chapter names (`lim_config.py`, `lim_physics.py`); manual in `docs/LIM_README.md` | `lim_simulation.txt`, `lim_simulation_16MW.txt` |
| The tape current | `tools/lim_tape_limit.py`, as Table 9.2 above (the 2-D field of the winding and the measured angle data) | `lim_tape_limit.txt` |
| Equations `eq09_04_V_lim` and `eq09_05_V_N2` (the LIM voltage) | images kept from the first edition, not in the generator | |

## Chapter 3, Section 3.1: The Retrograde Cable Question

| Item | Script | Log or file |
|---|---|---|
| Table 3.1, prograde and retrograde cables at 700 km as the subsystems see them | `ring_altitude.py` for both directions (`ORBITAL_RING_CABLE=prograde` for the second); the chapter's table rows come from `python tools/ch03_direction_numbers.py`, run once for each direction | `ring_altitude_700.txt`, `ring_altitude_700_prograde.txt` |
| The inclined-ring consequences of the cable direction | `j2_simulation.py --cable=prograde` | `j2_prograde_i5.txt` to `j2_prograde_i30.txt` |
| The deployment with a prograde cable | `ORBITAL_RING_CABLE=prograde python lim_simulation.py` (not in the run set; run on demand) | |

## Chapter 14: Cryogenics

| Item | Script | Log or file |
|---|---|---|
| Figures 14.1 (cable and wall temperature) and 14.2 (cold-side load and radiator width) through the deployment; Table 14.1's eddy loss per site | `tools/ch14_thermal_series.py` (reruns the default deployment and writes the thermal series), `tools/fig14_figures.py` (the two figures and the values the chapter quotes) | `ch14_thermal_series.csv`, `ch14_thermal_series_run.txt`, `fig18_values.txt` |
| Figures 13.2 (speed and brake power of the 100-seat pod at 4,000 m/s) and 13.3 (elevator per passenger per day against passengers per day, the pod spacing as the points) | `tools/fig13_figures.py` (sizes the pod with `elevator_system2.py`'s facing-pair magnets and 2 mSv shield, reads `elevator_system2/throughput.csv`, prints the caption values) | `fig17_values_2026-10-28.txt`, `fig17_report_2026-10-28.md` |
| Section 11.1's deployment figures: the casing's slowing and net weight, the pull on a stowed line, the gradient term, the brake energy of an early against a late 550 km payout, the day a tip at 100 km is under 500 m/s through the air | `tools/anchor_lines_deployment.py` (reads `deployment_tension_700_brandt_flat.csv`) | `anchor_lines_deployment_700.txt`, `anchor_lines_deployment_report_2026-10-31.md` |
| Section 11.1's sideways loads on the guide lines (a study of 2026-12-07, report only): one guide line with its foot set to the side, the Earth's uneven gravity on the equator at 700 km from EGM2008 to degree 360, the steady sideways path of the cable and casing at speed, the bend of the track at the lines' branches, the tide's tilt of the ring's plane, and a linear check of stability | `tools/ch11_sideways_hold.py` (reads `data/egm2008_to_degree_360.gfc.gz`) | `ch11_sideways_hold/ch11_sideways_hold.txt` and `.json`; report `docs/sideways_hold_track_straightness_2026-12.md` |
| Section 11.6, Table 11.3, the Chapter 11 summary and Table 19.2 with no vertical lines in the hold (round 26, 2026-12-08, report only): round 25's rows on the hold of the reaction lines alone (14,405 N/m), the one-way layout with no guide lines, the reaction lines re-sized to 6.37 kg/m as a side row; and a study of what holds the ring in its own plane (the force on a ring that sits off-center, what the lines give back, the standing push of the Earth's field from EGM2008) | `tools/round26_no_vertical_lines.py` (reads the logs of rounds 9, 20, 21, 23, 24 and 25; runs `lsm_simulation.py` three times) | `runs/round26_logs/round26_no_vertical_lines.txt` and `.json`; `docs/round26_no_vertical_lines_2026-12.md` |
| The ring in its own plane, simulated in time (round 27, 2026-12-08, report only; Chapter 11's opening and Section 17.6): a lumped-mass time simulation and a formula for small motions that check each other; the shift doubles every 10.9 minutes, every other shape grows too, the hold needed from the lines, delay, passive hold, standing force, damping | `tools/round27_ring_in_plane.py` | `docs/round27_ring_in_its_plane_2026-12.md`, `runs/round27_logs/` |
| The ring in its own plane during the build and the deployment (round 27b, 2026-12-08, report only): round 27's models at the build orbit and on eleven days of the design run; the loads (drag, uneven field, Moon and Sun); a hold by thrusters (Hall and THOR Drive figures), by the LIMs, by the sleds | `tools/round27b_build_and_deployment.py` (uses `tools/round27_ring_in_plane.py`; needs pymsis) | `docs/round27b_build_and_deployment_2026-12.md`, `runs/round27b_logs/` |
| What steadies the ring's shapes (round 28, 2026-12-08, report only; touches Sections 3.2, 3.3, 7.7, 16.2 to 16.4): bending of casing and cable, damping, the levitation as a controlled force, the LIMs for the long shapes, the short-shape test over the book's sizing choices, the literature, and a list of the book's statements the finding touches | `tools/round28_what_steadies.py` (uses `tools/round27_ring_in_plane.py`) | `docs/round28_what_steadies_2026-12.md`, `runs/round28_logs/` |
| A factory on the ring, from first principles (round 32, 2026-12-09, report only; touches Sections 3.2, 7.5 to 7.7, 11.6, 16.2): new particle models (a running string with a rider, and the closed ring) that use nothing from rounds 26 to 31; the string at rest, running and with the casing; the ring's shapes with a spring bearing; a bearing law, vertical lines and a LIM hold that keep the shape for three days with one and six loads | `python tools/round32_factory.py A12`, `A3`, `B1`, `B2`, `C`, `D1`, `D4`, `figs` (models in `tools/round32_sim.py`) | `runs/round32_logs/`; reports `docs/round32_factory_first_principles_2026-12.md` and `docs/round32_derivations_2026-12.md`; figures `docs/round32_figures/` |
| The factory on the ring, the open points and Paul's adjustments (round 33, 2026-12-10, report only; touches Sections 3.2, 7.5 to 7.7, 9 (deployment), 10, 11.6, 16.2): the gap at the load in a fine straight model with the following law; the ring topped up from the ground (calculated and simulated); the vertical lines with a reference that follows the standing shape, their delay, stations, spools and measurement; one sled pass; loads that come and go; placement; 30 days | `python tools/round33_factory.py <part>` with parts `A1`, `A1b`, `A1c`, `A3`, `A5`, `D`, `D5`, `R0`, `B1`, `B2s`, `B4a`, `B4b`, `B4c`, `CAL`, `CAL2`, `C1`, `C3`, `C4`, `C5`, `C6`, `E`, `E2`, `E3`, `F`, `G`, `G2`, `G3` (ring formulas in `tools/round33_modes.py`, models in `tools/round32_sim.py`); figures `python tools/round33_figures.py` | `runs/round33_logs/`; reports `docs/round33_factory_open_points_2026-12.md` and `docs/round33_derivations_2026-12.md`; figures `docs/round33_figures/` |
| Section 11.1 and Section 12.11 with the rising radius: the altitude of what hangs from the casing day by day (20, 50, 100 km below, the spreader arm) against the 150 km limit, the longest hang that clears it, the anchor lines' attachment when the casing comes to rest at 667 km and the reaction they carry in the final tensioning (2026-11-06, not yet in the chapters) | `tools/rising_radius_hanging.py FILE` (the run's `rising_radius_daily.csv`, named; no default file); the phase 2 numbers from `lim_simulation.py --rising-radius` | `rising_radius_hanging.csv`, `rising_radius_lim_simulation.txt`; report `docs/deployment_rising_radius_2026-11.md` |
| Table 14.2, the cold loop at one LIM site (hysteresis in the two LIMs, the cryostat leak, the levitation coils, the compressor power and the radiator) | from the deployment run's peak and its months 12 to 15 with the constants of `lim_config.py` and `lim_physics.py`; `tools/lim_hysteresis_model.py --tables` prints the table's form from the Brandt-model logs (`tools/lim_tape_limit.py --tables` from the 2026-10-26 ones) | `lim_simulation_brandt_flat3mm_N208_8MW.txt` (the default run), `lim_hysteresis_model_tables.txt` |

## Chapters 10 onward

Not yet revised for the 700 km design, so not mapped (Chapter 14's Table 14.2 above is the exception). The scripts that will serve them are listed in the README under "Launch and power" (Chapters 10, 12 and 13), "Tools" and "Not yet mapped to a revised chapter". The lunar mass driver in `lunar/` belongs to Chapter 17, Rings at Other Worlds and the Portable Ring.

Chapter 13's pod, shield, brake track, magnets and tether as one system (the 2026-10-28 review, not yet in the chapter): `elevator_system.py` with `radiation/elevator_dose_rates.py` (logs `elevator_system.txt` and `elevator_dose_rates.txt`, report `elevator_system_report_2026-10-28.md` in the Vol_III runs folder). It reproduces Table 13.3 (396 kN, 5.2 mm, 36,735 t, upper tether to 81,840 km) and Table 13.6 as checks before sizing the new system. The second pass, `elevator_system2.py` (log `elevator_system2.txt`, report `elevator_system_report2_2026-10-28.md`), settles the track rule (heat-sized thickness at 2 MS/m, run below peak drag in the cruise), the ribbon to 2,000 K, the facing-pair magnets, the stop at 1 g, 4,000 m/s, the pod spacing and the safety case.

Chapter 16's lighter casing (Section 16.6, Table 16.2; 2026-10-28): `casing_6000.py` runs the Chapter 3 quadratic for a 6,000 kg/m casing with the hardware unchanged, halved and sized, sizes the levitation plates and the bearing tape for the halved casing weight on `bearing_optimize.py`'s evaluator (`--bearing`, log `casing_6000_bearing.txt`), and assembles Table 16.2 from the deployment logs of `run_700_casing_6000.sh` (`--table`, log `casing_6000_table.txt`, deployment logs `casing_6000_lim_*.txt`, report `casing_6000_report_2026-10-28.md` in the Vol_III runs folder).
