# Round 37: a first sizing of the sled's own bearing and rails

Report for Paul, 14 December 2026. Brief: `Vol_III/Claude_Code_instructions_round37_sled_bearing_2026-12-14.md`. Tool: `tools/round37_sled_bearing.py`. Formulas: `docs/round37_derivations_2026-12.md` (V1 to V9). Logs: `runs/round37_logs/`. Nothing in `Vol_III` was edited.

## The plain answer

**"The sled rides on EMS bearings" stands. "The same kind that carries the casing" does not.** Attraction works for the sled. But the casing's kind of bearing, bare coils facing a sintered plate across 100 mm, would put 34 tonnes of plate on every meter of casing. The sled's bearing has to be built the other way around: magnets with iron poles on the sled, a small gap, and a rail of thin steel sheets on the casing.

**The rail is heavy.** For the design launch it is 2.6 to 7.7 tonnes on every meter of the ring, depending on the gap and on how cold the sled's tape is. That is the main finding of this round.

| | Gap 20 mm, sled on boiling nitrogen (77.5 K) | Gap 20 mm, tape at 70 K | Gap 10 mm, tape at 70 K |
|---|---|---|---|
| Width of the track under the spacecraft | 13.1 m | 9.0 m | 8.7 m |
| Rail on each meter of ring, with fixings | 7,720 kg | 5,310 kg | 2,560 kg |
| Magnets on each meter under the spacecraft | 15.1 t | 9.4 t | 5.0 t |
| Magnets on the whole sled | 3,665 t | 2,276 t | 1,217 t |
| Load on the rail under the spacecraft at the release | 8,114 kN/m | 7,406 kN/m | 6,866 kN/m |
| Casing, if the rail is added on top of 12,000 kg/m | 19,720 kg/m | 17,310 kg/m | 14,560 kg/m |

The answers to the brief's questions, in its order:

1. **The book session's arithmetic is right**, all five figures. One of them does not carry over into hardware. A pole face at 2 T would pull 1.6 MN on each square meter, but iron poles saturate long before that. A real magnet gives 0.6 to 0.8 MN on each square meter of track, so the track is 9 to 13 m wide, not 4 m.

2. **The loads (Part A).** Under the spacecraft the rail carries 400 kN/m toward the casing at rest and 6,245 kN/m away from it at the release, with the change at 6,988 m/s. The load is above half of its final value for the last 88 minutes of the launch, not only the last minutes. The first four launches of Table 10.1 ask no more of the rail than the parked spacecraft does. The crewed limit asks 4 times that and the cargo launch 16 times. Across the track the equatorial ring puts next to nothing on the bearing.

3. **The sled cannot share the spacecraft's load (Part B).** A frame that spreads it over 300 m would bend by tens of meters, or weigh thousands of tonnes. Over 1 km and 3 km it is not possible in carbon fiber or CNT. The sled's 525 kg/m and its "13 g" frame can only mean that the rail under the spacecraft carries all of the spacecraft's pull.

4. **The bearing (Part C).** Iron poles that run along the track, a superconducting winding in each slot, and a flat rail of thin steel sheets. It holds both ways with two sets of magnets on the same rail: the main set faces down onto the rail, and a small set hooked under the rail's edge carries the weight below the orbital velocity. Pole faces at 1.5 to 1.8 T pull 1.1 to 1.5 MPa on the pole and 0.6 to 0.8 MPa on the track.

5. **Paul's 8 m is close.** With the tape at 70 K the track is 8.7 to 9.0 m wide for a spacecraft resting on 100 m, and 7.0 to 7.3 m for one resting on 124 m. On boiling nitrogen it is 13.1 m.

6. **Several tracks work as Paul describes.** With 1 m tracks, the center track alone launches the full 5,000 t spacecraft to geosynchronous orbit, to the Moon and to Mars. The center track and one pair launch it at the crewed limit. Only the 30 km/s cargo launch needs the whole set of 9 to 15 tracks. One track alone launches 250 to 500 t at 30 km/s. The tracks should be used as the center alone or in pairs, because one side track alone turns the casing.

7. **It does not fit in 525 kg/m, except in the smallest case.** The sled allows 1,700 t for bearing and cryostats. The bearing is 1,217 t at 10 mm and 70 K, and 2,276 to 3,665 t at 20 mm. Nearly all of it is under the spacecraft, 5 to 15 t on each meter there. With the heavier sled the design launch takes 200 to 226 minutes in place of 190.

8. **Speed (Part D).** A solid steel rail does not work at 30 km/s, because the flux cannot get into it. A rail of thin sheets does, and the loss is tiny: a drag of 110 to 270 N against the motor's 13.88 MN. The book's sintered plate does not suit this rail. What is not shown is the control of the gap. The magnets must not follow the rail's waves at 30 km/s, so the rail has to be flat to a quarter of the gap, 2.5 to 5 mm, over every length up to about 10 km, and the control has to act within 2 to 5 ms. I have not designed that control or run it.

9. **Into the casing (Part E).** The bearing hands the casing the load that Chapter 7 and round 35 assume, in the same place, 10 to 30% larger because of the magnets' own weight. In round 35's fine model the plan still holds the gap, with the compensation tracks at 355 to 428 kN/m of their 574 kN/m. At rest the casing support tracks are over their cap of 245.5 kN/m, at 268 to 308 kN/m, and inside their rating.

10. **The lunar ring (Part F).** The book's lunar figures are right. A test mass of 1,190 t on 100 m of sled at 30 km/s on the lunar ring puts the Earth ring's design load on the rail. An attraction bearing of this kind runs out near 76 g, where it holds only itself.

11. **A light ring (Part G).** For craft of 50 and 500 t to the Moon the sled's rail is one pole pair wide and weighs 50 to 200 kg/m. It is the 12.6 g of the 30 km/s release that makes the rail heavy, not the 5,000 t.

12. **The ring (Part H).** With the rail added on top, the casing is 14,560 to 19,720 kg/m and the ring 6.2 to 8.2 billion tonnes, against 5.1. I ran the deployment for 15,000 and 20,000 kg/m: 460 and 615 days, against 368. Round 35's finding does not change with the casing's mass when the cable is sized for it.

**Three decisions that are Paul's.** The gap of the sled's bearing, which sets the rail's mass in proportion. Whether the sled's nitrogen is held at 70 K, which is worth a third of the rail. And whether the rail goes inside the 12,000 kg/m or on top of it.

## How this round was done

Everything is in one tool, `tools/round37_sled_bearing.py`, and the formulas it uses are worked out in `docs/round37_derivations_2026-12.md` (V1 to V9). Every figure below is marked one of two ways.

- **SIM** means the figure comes from a run. There are three kinds of run in this round. A launch is a run of `lsm_simulation.py` as it stands. A field is a run of the repository's two-dimensional field solver, `magnetostatic_2d.py`, with iron that saturates. A deployment is a run of `lim_simulation.py` with the design run's settings.
- **FORMULA** means the figure is worked out by hand in the derivations file from figures that the book or a run gives.

Nothing of a launch's thrust or profile is assumed. Each speed, time, thrust and acceleration is read from the series that `lsm_simulation.py` saves.

Logs are in `runs/round37_logs/`. They are named with each result.

Three things about the method need saying before the results.

**The casing's bearing models do not fit the sled as they stand.** The brief asks for the sled's bearing to be sized with the models of the casing's bearing. I used the repository's field solver, its tape data and its plate material. I could not use the casing's track itself, because the casing's bearing has no iron on the coil side. Its coils are bare tape and its iron is the plate on the cable. Part C starts by showing what that kind of track gives for the sled, and it is not a design. The iron-core track builder that the repository already had from the early bearing rounds, `compensation_fields.build_track`, is what the sizing uses.

**The field runs are made once and hold at any gap.** If every length of a magnet is a multiple of the gap and its ampere-turns go with the gap, the field is the same at any gap, and so is the pull on a square meter (formula V4). So each magnet shape was run once, at 20 mm, and the results are used at 10 and 40 mm.

**Two faults turned up in the field runs and were put right before any figure in this report was made.**

- With a solved region 0.8 m high, the solver's way of placing iron on its grid put the rail one cell too far from the poles. The gap was then 22.5 mm where 20 mm was asked, and the pull came out 20% low. A region of another size does not do this. The tool now reads the gap back from the grid in every run and stops if it is not the gap asked for. I also counted the cells of the gap, the rail, the poles and the magnets of every shape on the grid. All are as asked, but for the carried shape, whose poles are one cell too wide (102.5 mm for 100 mm at a 20 mm gap).
- The repository's solve for saturating iron repeats with a fixed step and does not settle when the iron is deep in saturation. The pull then jumps by up to 10% from one current to the next. I wrote the same loop with a step that shrinks each time the pull swings back (`solve_sat` in the tool). It settles in 12 to 30 passes, and the curves are smooth to a few percent.

This is a first sizing, and the pull figures are good to a few percent at best.

## The book session's arithmetic, checked first

All five figures in the brief are right. Log: `partA_loads.txt`.

| Figure in the brief | From the launch run (SIM) and formula V1 |
|---|---|
| Net outward acceleration at 30 km/s over the casing, 123.6 m/s2 (12.6 g) | 123.61 m/s2, 12.60 g. |
| The 5,000 t spacecraft pulls outward with 618 MN | 618.0 MN. |
| 6.2 MN on each meter where the spacecraft rests on 100 m | 6.18 MN/m for the spacecraft alone. With the sled's own 525 kg/m under it, 6,245 kN/m, which is Equation 7.4's figure. |
| 65 kN on each meter under the rest of the sled | 64.9 kN/m. |
| 396 kN on each meter at rest, toward the casing | 395.9 kN/m for the spacecraft alone, 400.1 with the sled under it. |

The load changes direction at 6,988 m/s over the casing, which is 15.1 minutes into the design launch.

**A pole face at 2 T, 1.6 MN on each square meter, about 4 m2 for each meter of track.** The arithmetic is right. The iron does not allow it. Part C finds that a magnet of electrical steel gives 0.6 to 0.8 MN on each square meter of track, slots included, so the track comes out 9 to 13 m wide.

**How round 35's 4.6 MN/m for 4 ms goes with 6.2 MN/m.** They are the same pull at another speed and on another length. Round 35's figure is in its case of a dead stretch of stator, where the sled is at 29 km/s, and round 35 has the spacecraft resting on 124 m, as Chapters 10 and 16 do. At 29 km/s the spacecraft pulls with 576 MN, and 576 MN on 124 m is 4.64 MN/m, which passes a point in 4.3 ms. At 30 km/s on 124 m it is 4.98 MN/m for 4.1 ms. On Chapter 7's 100 m it is 6.18 MN/m for 3.3 ms. The impulse on a meter of rail is the same in all three, 20.6 kN s at 30 km/s. It was hand arithmetic in round 35, not a figure from a run.

The book has two lengths for the spacecraft, 100 m in Chapter 7 and 124 m in Chapters 10 and 16. This report uses 100 m, because it gives the larger load on a meter. With 124 m every figure for the track's width and the rail's mass under the spacecraft is smaller by a fifth.

## Part A. The loads

### The design launch

Plus is away from the casing and minus is toward it. "Under the craft" is the spacecraft and the sled's own 525 kg/m on one meter of track. It does not yet include the magnets of the bearing itself, which Part C adds. SIM for the speed, the time, the thrust and the accelerations (`runs/round37_logs/md/v30516_m5000_L10000/launch.txt`); FORMULA V1 for the load on a meter.

| Speed over the casing | Time into the launch | Outward acceleration | Under the craft, on 100 m | Under the craft, on 124 m | Under the bare sled | Thrust | Acceleration along the track |
|---|---|---|---|---|---|---|---|
| At rest | 0 | -7.92 m/s2, -0.81 g | -400 kN/m | -323 kN/m | -4.2 kN/m | 83.29 MN | 8.13 m/s2 |
| 1 km/s | 2.1 min | -7.63 m/s2 | -386 kN/m | -312 kN/m | -4.0 kN/m | 83.29 MN | 8.13 m/s2 |
| 5 km/s | 10.3 min | -3.66 m/s2 | -185 kN/m | -149 kN/m | -1.9 kN/m | 83.29 MN | 8.13 m/s2 |
| 6,988 m/s, the orbital velocity | 15.1 min | 0 | 0 | 0 | 0 | 59.60 MN | 5.81 m/s2 |
| 10 km/s | 25.6 min | 7.67 m/s2, 0.78 g | 387 kN/m | 313 kN/m | 4.0 kN/m | 41.65 MN | 4.06 m/s2 |
| 20 km/s | 87.2 min | 51.51 m/s2, 5.25 g | 2,603 kN/m | 2,104 kN/m | 27.0 kN/m | 20.82 MN | 2.03 m/s2 |
| 30 km/s, the release | 189.7 min | 123.61 m/s2, 12.60 g | 6,245 kN/m | 5,049 kN/m | 64.9 kN/m | 13.88 MN | 1.35 m/s2 |

At the release the whole sled pulls outward with 1,267 MN, of which the spacecraft is 618 MN.

The load is large for a long time. It is above half of its final value for the last 88 minutes of the launch and above a tenth of it for the last 158 minutes. The book's sentence that the loads that size the track "come only in the last minutes" (Chapter 10) does not fit this run. It is a book check.

The largest load toward the casing is the one at rest. The same bearing has to hold both, and the two differ by a factor of 16.

Along the track the bearing carries nothing. The motor pushes each meter of the sled with 8.33 kN up to 5 km/s and with 1.39 kN at 30 km/s. The sled pulls the spacecraft along with 40.6 MN at the most, and that goes through the frame.

### The six launches of Table 10.1 and two light craft

Each of the six is the 5,000 t spacecraft on the 10 km sled, run to its own release velocity (SIM, logs in `runs/round37_logs/md/`). The two light craft are released at 10.5 km/s in space. For them I chose the sled's length so that the motor gives 1 g on the loaded sled at its coil current (formula V1): 200 m for 50 t and 2,000 m for 500 t.

| Launch | Release, in space | Time | Laps | Outward at release | Craft rests on | Under the craft at release | Under the bare sled | Under the craft at rest |
|---|---|---|---|---|---|---|---|---|
| Transfer to geosynchronous orbit | 9.8 km/s | 22.8 min | 0.159 | 0.57 g | 100 m | 284 kN/m | 2.95 kN/m | -400 kN/m |
| Transfer to the Moon | 10.5 km/s | 25.6 min | 0.195 | 0.78 g | 100 m | 385 kN/m | 4.00 kN/m | -400 kN/m |
| Mars, minimum energy | 11.0 km/s | 27.7 min | 0.224 | 0.93 g | 100 m | 462 kN/m | 4.80 kN/m | -400 kN/m |
| Mars, fast transit | 12.0 km/s | 32.2 min | 0.291 | 1.26 g | 100 m | 626 kN/m | 6.50 kN/m | -400 kN/m |
| Crewed limit of 3 g | 16.3 km/s | 56.2 min | 0.737 | 3.02 g | 100 m | 1,495 kN/m | 15.5 kN/m | -400 kN/m |
| Cargo, 30 km/s over the casing | 30.5 km/s | 189.7 min | 4.992 | 12.60 g | 100 m | 6,245 kN/m | 64.9 kN/m | -400 kN/m |
| Light craft of 50 t to the Moon, 200 m sled | 10.5 km/s | 20.3 min | 0.152 | 0.78 g | 21.5 m | 21.7 kN/m | 4.00 kN/m | -22.5 kN/m |
| Light craft of 500 t to the Moon, 2,000 m sled | 10.5 km/s | 20.1 min | 0.150 | 0.78 g | 46.4 m | 86.1 kN/m | 4.00 kN/m | -89.5 kN/m |

Two things stand out.

- For the first four launches the weight at rest is as large as the pull at the release, or larger. A bearing that carries the parked spacecraft carries those launches.
- The cargo launch asks 16 times what the first four ask, and the crewed limit 4 times.

The length a light craft rests on is assumed: the shape and density of the 5,000 t craft, so 100 m times the cube root of the mass ratio. The light sleds are 105 t and 1,050 t, and they draw 8.2 GW and 83 GW at the peak. A light launch covers 6,760 km and the empty sled is braked in 4,520 km more, so one launch uses a quarter of the ring for 34 minutes.

### Across the track

On the equatorial ring nothing pushes the sled steadily to the north or south. Its path, the Earth's rotation and gravity all lie in the ring's plane. What is left is small (FORMULA V2):

- The Earth's uneven gravity pulls the sled itself sideways with at most 4.4 N/m under the craft.
- The casing's own steady path under that gravity bows 0.042 mm over 10 km (the sideways-hold study of 7 December). Following it at 30 km/s takes 0.003 m/s2, which is 151 N/m under the craft and 1.6 N/m under the bare sled.

Section 2.3's 3 g across the track would be 1,486 kN/m under the craft. That figure is a limit on the track's shape. It is not a load that the equatorial ring produces, and the loads above are one ten-thousandth of it.

So what the bearing has to hold sideways is set by how straight the rail is built. A sideways wave in the rail of amplitude A and wavelength W, followed at 30 km/s, asks for an acceleration of A (2 pi u / W)^2:

| Wavelength | A = 0.1 mm | A = 1 mm | A = 10 mm |
|---|---|---|---|
| 100 m | 355 m/s2 | 3,550 m/s2 | 35,500 m/s2 |
| 1 km | 3.6 m/s2 | 36 m/s2 | 355 m/s2 |
| 10 km | 0.036 m/s2 | 0.36 m/s2 | 3.6 m/s2 |
| 100 km | 0.0004 m/s2 | 0.004 m/s2 | 0.036 m/s2 |

The sled cannot follow short waves at 30 km/s in either direction. It has to ride through them, and the gap has to take them up. Part D comes back to this, because the same table holds toward and away from the casing.

A flat rail gives a magnet with poles along the track no sideways hold at all, since moving the magnet sideways over a flat plate changes nothing. The sideways hold needs its own small magnets on an upright face of the center rail, or grooves in it. I have not sized it. The loads are small.

## Part B. How the sled shares the spacecraft's load

**The plain answer: it does not, and no frame of a sensible size could make it.** The rails under the spacecraft carry all of its pull. The sled's 525 kg/m and its "13 g" frame can only be that arrangement.

Log: `partB_spreading_frame.txt`. Everything in this part is FORMULA V3. The pull is 618.0 MN on 100 m at the release.

### What a spreading frame would have to be

Take the frame as a beam along the sled, with the spacecraft pulling outward on its middle and the magnets holding it down evenly over its length L. The spacecraft has to sit at least L/2 from the sled's tail for this to balance. Chapter 10 puts the spacecraft at the rear of the sled, and there an even hold is not possible at all, because the middle of the hold would not be under the pull.

Sized for strength alone, with CNT yarn at the cable's working stress of 12.5 GPa, the frame is light. The catch is how far it bends.

| Frame length | Depth | Material | Mass | Share of the sled's 5,250 t | The ends bow by |
|---|---|---|---|---|---|
| 300 m | 10 m | CNT | 64 t | 0.01 | 56 m |
| 300 m | 30 m | CNT | 27 t | 0.01 | 19 m |
| 300 m | 30 m | Carbon fiber | 498 t | 0.09 | 4.2 m |
| 1 km | 30 m | CNT | 270 t | 0.05 | 208 m |
| 1 km | 30 m | Carbon fiber | 4,955 t | 0.94 | 47 m |
| 1 km | 100 m | CNT | 107 t | 0.02 | 62 m |
| 3 km | 30 m | CNT | 2,216 t | 0.42 | 1,874 m |
| 3 km | 100 m | CNT | 750 t | 0.14 | 562 m |
| 3 km | 100 m | Carbon fiber | 13,777 t | 2.62 | 127 m |

The carbon fiber is the IM7 and 8552 laminate of Chapter 12's frames, at 633 MPa with its factor of safety of 2 and a modulus of 112 GPa. The full table, with 10, 30 and 100 m of depth for each length and material, is in the log.

"Bow" is how far the ends of the frame move toward the track, against its middle, when the full pull comes on. CNT at 12.5 GPa is stretched 2.5%, and a long beam whose chords are stretched 2.5% bends a long way. The magnets have to stay within millimeters of a straight rail. So either each magnet hangs from the frame on a link that can take up tens to hundreds of meters, or the frame is made stiff.

Made stiff, it is not a frame that can be carried. To hold the bow to 0.1 m:

| Frame length | Depth | CNT | Carbon fiber |
|---|---|---|---|
| 300 m | 30 m | 5,110 t | 21,200 t |
| 300 m | 100 m | 460 t | 1,910 t |
| 1 km | 100 m | 65,100 t | 270,000 t |
| 3 km | 100 m | 5,310,000 t | 22,000,000 t |

A frame 300 m long and 100 m deep, of CNT, at 460 t, is the only entry that is not out of the question, and it would stand 100 m above a sled that is doing 30 km/s. With a bow of 1 m allowed it is 46 t, and each magnet then needs a link with a meter of travel that carries 2 MN for each meter of track.

So a frame that spreads the pull over 300 m is at the edge of what could be drawn, with CNT only. Over 1 km and 3 km it is not possible with either material.

### What the sled's own frame is

`lsm_config.py` gives the 525 kg/m as: field coils 30, bearing 110, cryostats 60, nitrogen 5, structural frame 250, rails and locks 40, mounts 15, the rest 15.

- **250 kg/m of frame does not spread anything.** As two chords 2 to 5 m apart it has a stiffness of 2 x 10^10 to 5 x 10^11 N m2. On magnets that hold their gap, it spreads a point pull over 6 to 40 m.
- **"Rated for an outward load of 13 g"** can only mean that each meter of the sled hands its own load to the rail under it. 525 kg/m at 13 g is 66.9 kN on each meter. No length of frame is asked to carry it.
- **What the frame does carry is along the track.** The sled pulls the spacecraft along with 40.6 MN. That takes 5.5 kg/m of CNT or 101 kg/m of carbon fiber, which fits in 250 kg/m either way.
- **Under the spacecraft the load goes straight down.** The tie from the spacecraft's locks to the magnets under it carries 6.18 MN on each meter. For a tie 3 m long (assumed) that is 2.5 kg/m of CNT or 46 kg/m of carbon fiber.

The consequence for the rest of this report: under the spacecraft the rail is loaded with the full 6,245 kN/m, plus the weight of the magnets that hold it. That is also what Chapter 7 and round 35 assume (Part E).

## Part C. The bearing

Logs: `partC0_same_kind_as_the_casings.txt`, `partC1_field_runs.txt`, `partC2_sizing.txt`, `partC4_air_core_look.txt`, `partC5_layouts.txt`. The pull curves are SIM (the field solver). The widths, masses and tape counts are FORMULA V4 and V5 worked on those curves.

### The casing's kind of bearing does not fit the sled

The casing's bearing has bare coils of tape on the casing and plates of sintered iron on the cable, 100 mm apart. One of its fast tracks holds 287 kN/m at its rating on a plate 1.0 m wide and 200 mm thick, which weighs 1,574 kg/m. The even field on that plate is 0.85 T, which pulls 0.29 MN on each square meter.

For the sled the plate would have to be on the casing, all the way around the ring. Holding 6,245 kN/m takes 21.7 such tracks at their rating: 21.7 m of plate and 34,200 kg of plate on each meter of casing, with no margin. At the tracks' requirement it is 31.8 tracks and 50,000 kg/m. That is not a design. FORMULA, from Tables 7.3 and 7.5.

Chapter 7 keeps iron off the casing because every kilogram on the casing costs 8.6 kg of cable. The same rule, applied to the sled, turns the bearing around. The sled is not on the ring's mass budget, so the sled can carry the iron. Iron poles on the sled bring the field to the rail across a small gap, and the rail on the casing then only has to close the flux from one pole to the next.

### The kind that fits

- **On the sled:** magnets with iron poles. The poles are long strips that run along the track, north and south side by side across it, like the teeth of a comb seen end on. A winding of superconducting tape lies in each slot between two poles, in its own cryostat. A yoke of iron joins the poles behind the windings.
- **On the casing:** a flat rail of electrical steel. It is built of thin sheets that stand across the track and are stacked along it (Part D says why).
- **The gap:** 10 to 20 mm from iron to iron. This is not the 100 mm of the casing's bearing or of the motor.

Because the poles run along the track, a point on the rail sees a steady field for as long as the magnets are over it. That is what lets attraction work at 30 km/s (Part D).

**It holds both ways with two sets of magnets on one rail.** Above the orbital velocity the sled pulls away from the casing. The main magnets sit over the rail and face down onto it, so their pull on the rail holds the sled down. Below the orbital velocity the sled presses on the casing. A second, much smaller set of magnets hooks under the edge of the rail and pulls upward, which carries the weight. The rail under those stands off the deck on a web, so that it can be gripped from both faces. Nothing has to let go.

### The field runs

I ran twelve magnet shapes: poles 3 or 5 gaps wide, slots 2 to 4 gaps wide, rails 1 to 3.5 gaps thick, a rail of the book's sintered plate, and poles of cobalt iron. Each was run at eleven currents. The full tables are in `partC1_field_runs.txt`.

This is the shape I carried through the rest of the report (family W35 in the logs): poles 5 gaps wide, slots 4 gaps wide and 2.5 deep, yoke and rail 3.5 gaps thick.

| Ampere-turns on a pole, for each meter of gap | Pull on a square meter of track | What the pull would be with no saturation | Mean field at the pole faces | Largest field in the winding |
|---|---|---|---|---|
| 0.8 MA | 0.242 MPa | 0.246 MPa | 0.96 T | 1.6 T |
| 1.2 MA | 0.424 MPa | 0.553 MPa | 1.27 T | 1.8 T |
| 1.6 MA | 0.524 MPa | 0.984 MPa | 1.41 T | 1.8 T |
| 2.0 MA | 0.619 MPa | 1.537 MPa | 1.53 T | 1.9 T |
| 2.8 MA | 0.812 MPa | 3.012 MPa | 1.75 T | 2.2 T |
| 4.0 MA | 1.048 MPa | 6.148 MPa | 1.98 T | 2.4 T |

"Track" here includes the slots; the poles are 56% of it. Two things in this table decide the whole sizing.

- **The iron saturates early.** Flux leaks from pole to pole across the slots and adds to the flux in the root of each pole. Above about 1.2 T at the pole faces the pull stops following the square of the current. A pole face at 2 T, which the brief's arithmetic uses, takes two and a half times the current that an ideal magnet would need.
- **The pull on a square meter of track is 0.6 to 0.8 MPa, not 1.6.** So the track is 9 to 13 m wide, not 4 m.

### The rules I sized to

- The requirement is the load itself, with the tape at half of its critical current at the largest field found anywhere in its slot. The rating is the pull with 1.4 times that current, so with the tape at 70%. This is the rule of the casing's own tracks (Chapter 7).
- The rating has to be at least 1.25 times the requirement (assumed).
- The tape, 12 mm wide, fills no more than half of its slot (assumed). The rest is for the cryostat.
- The magnets carry their own weight. At 12.6 g that matters: they take a tenth to a quarter of their own pull.
- Magnet mass is iron, tape, a cryostat at one tape mass (the casing bearing's rule), and 15% for carriers (assumed). Rail fixings are 10% (assumed).

### Three bearings

The gap and the temperature of the tape decide almost everything, so I give three cases, not one.

| | Gap 20 mm, tape on boiling nitrogen (77.5 K) | Gap 20 mm, tape at 70 K | Gap 10 mm, tape at 70 K |
|---|---|---|---|
| Poles | 100 mm wide, every 180 mm | 100 mm wide, every 180 mm | 50 mm wide, every 90 mm |
| Slots | 80 mm wide, 50 mm deep | 80 mm wide, 50 mm deep | 40 mm wide, 25 mm deep |
| Ampere-turns in a slot | 80.0 kA | 114.0 kA | 54.0 kA |
| Tapes in a slot | 2,051 at 39 A | 1,093 at 104 A | 512 at 105 A |
| Tape's limit at the slot's worst field | 78 A at 1.93 T | 209 A at 2.22 T | 211 A at 2.17 T |
| Share of the slot the tape fills | 49% | 26% | 49% |
| Mean field at the pole faces | 1.53 T | 1.76 T | 1.73 T |
| Pull on the pole faces | 1.11 MPa | 1.48 MPa | 1.42 MPa |
| Pull on the track, at the requirement | 0.619 MPa | 0.822 MPa | 0.789 MPa |
| Pull on the track, at the rating | 0.812 MPa | 1.046 MPa | 1.006 MPa |
| Magnets on a square meter of track | 1,084 kg | 979 kg | 542 kg |
| Rail thickness | 70 mm | 70 mm | 35 mm |
| Rail on a square meter | 536 kg | 536 kg | 268 kg |
| **Width of the main magnets under the spacecraft** | **13.1 m** | **9.0 m** | **8.7 m** |
| Width of the hooked magnets under the spacecraft | 0.84 m | 0.58 m | 0.56 m |
| Width of the main magnets along the rest of the sled | 0.14 m | 0.09 m | 0.09 m |
| **Magnets on each meter under the spacecraft** | **15.1 t** | **9.4 t** | **5.0 t** |
| Magnets on each meter of the rest of the sled | 157 kg | 98 kg | 52 kg |
| **Magnets in all** | **3,665 t** | **2,276 t** | **1,217 t** |
| Load on the rail under the spacecraft at the release | 8,114 kN/m | 7,406 kN/m | 6,866 kN/m |
| Load on the hooked magnets at rest | 520 kN/m | 474 kN/m | 440 kN/m |
| **Rail on each meter of ring, with fixings** | **7,720 kg** | **5,310 kg** | **2,560 kg** |
| Rail around the whole ring | 343 Mt | 236 Mt | 114 Mt |
| Cable that the ring needs to carry that rail | 66,600 kg/m | 45,800 kg/m | 22,100 kg/m |

The magnets under the spacecraft are taken over 140 m: the 100 m of the spacecraft and 20 m at each end where the field comes up and goes down (Part D).

**What the table says, in order of weight:**

1. **The rail is 2.6 to 7.7 tonnes on every meter of the ring.** That is a fifth to two thirds of a 12,000 kg/m casing, for the rail alone.
2. **The rail's mass goes with the gap.** Every length of the magnet is a number of gaps, and so is the rail's thickness. Halving the gap halves the rail and the magnets. This is the one figure that most needs deciding, and nothing in this round decides it. Trains that ride on attraction use about 10 mm, at less than half a percent of this speed.
3. **Boiling nitrogen is too warm for this bearing.** At 77.5 K the tape carries 78 A where at 70 K it carries 209 A. The winding then fills its slot before the iron is used, the pull is lower, and both the rail and the magnets come out half again as large. Chapter 10 has the sled on its own boiling nitrogen at 77 K. Holding that nitrogen at 70 K, as the ring's own coils are held, is worth a third of the rail.
4. **The magnets are heavy.** Under the spacecraft they weigh 5 to 15 t on each meter, against the spacecraft's own 50 t. They add 10 to 30% to the load on the rail.
5. **Paul's 8 m is close for the tape at 70 K.** The track comes out 8.7 to 9.0 m wide for a spacecraft that rests on 100 m, and 7.0 to 7.3 m for one that rests on 124 m. On 8 m the 70 K magnets hold the 100 m spacecraft with about 14% more current than my rule allows, which puts the tape near 58% of its limit in place of 50%. On boiling nitrogen the track is 13.1 m.

### What each rule is worth

For the carried shape (`partC2_sizing.txt`, last table):

| Case | As sized | Tape rated at the mean field of its slot, not the worst | Spacecraft resting on 124 m |
|---|---|---|---|
| 20 mm, 77.5 K | 13.1 m, rail 7,720 kg/m | 9.1 m, 5,350 kg/m | 10.6 m, 6,240 kg/m |
| 20 mm, 70 K | 9.0 m, 5,310 kg/m | 8.9 m, 5,250 kg/m | 7.3 m, 4,290 kg/m |
| 10 mm, 70 K | 8.7 m, 2,560 kg/m | 8.3 m, 2,430 kg/m | 7.0 m, 2,070 kg/m |

Asking for a rating only 1.10 times the requirement changes nothing for this shape.

Other shapes give less rail at the price of width. The least rail found in each case:

| Case | Least rail found | Its width | Its magnets under the spacecraft |
|---|---|---|---|
| 10 mm, 77.5 K | 4,110 kg/m (a thinner rail and yoke) | 19.5 m | 10.4 t/m |
| 20 mm, 77.5 K | 7,070 kg/m (narrow poles, rail 20 mm thick) | 42 m | 32.7 t/m |
| 20 mm, 70 K | 3,170 kg/m (narrow poles, rail 20 mm thick) | 18.8 m | 14.6 t/m |
| 10 mm, 70 K | 2,420 kg/m (poles of cobalt iron) | 11.5 m | 5.6 t/m |

At 40 mm of gap the rail is 12 to 13 t/m for the carried shape. Three things did not help:

- **Poles of cobalt iron** (2.3 T, assumed) gave a few percent less rail. The higher field in the slot lowers what the tape can carry.
- **A rail of the book's sintered plate** (1.2 T) is two to three times as heavy as the steel one, and Part D finds that it does not fill with flux in the time it has.
- **Magnets with no iron over a thin saturated rail** (`partC4_air_core_look.txt`, a look at a coarser grid). They pull well for the rail they need, but the tape cannot carry the current at nitrogen temperature: the winding would be larger than the room for it, and on boiling nitrogen the tape and its cryostat cannot hold even their own weight at 12.6 g. This kind would need tape far colder than nitrogen. I have not sized that.

### Layout 1: one wide track

The figures of the table above. One rail 8.7 to 13.1 m wide, flat on the deck except along its edges, where it stands off on a web for the hooked magnets. Under the spacecraft the sled carries magnets across the whole width. Along the other 9,860 m it carries a strip 9 to 14 cm wide.

### Layout 2: several tracks

Tracks 1.0 m wide with 0.2 m between them (both assumed). A center track that is gripped from both sides, and side tracks flat on the deck.

| | 20 mm, 77.5 K | 20 mm, 70 K | 10 mm, 70 K |
|---|---|---|---|
| Tracks | 15 (center and 7 each side) | 11 (center and 5 each side) | 9 (center and 4 each side) |
| Width over all | 17.8 m | 13.0 m | 10.6 m |
| Rail with fixings | 8,840 kg/m | 6,480 kg/m | 2,650 kg/m |
| One track holds, at its requirement | 619 kN/m | 822 kN/m | 789 kN/m |
| One track holds, at its rating | 812 kN/m | 1,046 kN/m | 1,006 kN/m |
| Magnets on one track | 1,084 kg/m | 979 kg/m | 542 kg/m |

Whole tracks cost a little more rail than one wide track, because the last track is not fully used.

**The center track carries the sled where there is no spacecraft**, as Paul describes: the bare sled needs 9 to 14 cm of magnets, which is a small part of one track. **It also carries the weight below the orbital velocity.** The hooked magnets need 0.56 to 0.84 m of its underside.

**What the tracks launch.** Each sled carries only the magnets of the tracks it uses. The craft rests on 100 m, as the design craft does. In tonnes:

| Launch | 20 mm, 77.5 K: center alone | center and one pair | 20 mm, 70 K: center alone | center and one pair | 10 mm, 70 K: center alone | center and one pair |
|---|---|---|---|---|---|---|
| Transfer to geosynchronous orbit, to the Moon, Mars at minimum energy | 6,310 | 6,100 | 5,780 | 5,590 | 5,420 | 5,310 |
| Mars, fast transit | 4,750 | 6,100 | 5,780 | 5,590 | 5,420 | 5,310 |
| Crewed limit of 3 g | 1,840 | 5,810 | 2,570 | 5,590 | 2,530 | 5,310 |
| Cargo, 30 km/s over the casing | 250 | 1,030 | 460 | 1,590 | 500 | 1,670 |

With every track in use the figure is the 5,000 t the bearing is sized for.

So the center track alone launches the full 5,000 t spacecraft to geosynchronous orbit, to the Moon and to Mars. It is the weight at rest that limits those launches, not the pull at the release. The center track and one pair launch it at the crewed limit of 3 g. Only the 30 km/s cargo launch needs the whole set. One track alone launches 250 to 500 t at 30 km/s.

The tracks should be used as the center alone, or the center with pairs, one on each side. A single side track pulls off the casing's center line and turns the casing (Part E).

**How many light launches can be under way at once.** A light launch to the Moon covers 6,760 km, and the empty sled is braked in 4,520 km more. That is a quarter of the ring for 34 minutes (Part A). So three light launches can follow one another around one track at the same time, as far as the bearing goes. With 9 to 15 tracks side by side that is 27 to 45. What limits it is not the bearing. The book's motor has one stator, which lies on both sides of one sled. Sleds that run side by side each need a stator of their own beside their track, and each light launch draws 8 GW for a 50 t craft or 83 GW for a 500 t craft. I have not sized stators for side by side tracks.

### Does it fit in 525 kg/m?

`lsm_config.py` gives the sled 110 kg/m for its bearing and 60 kg/m for cryostats, which is 1,700 t on 10 km.

- **10 mm, 70 K:** 1,217 t. It fits, with 483 t to spare.
- **20 mm, 70 K:** 2,276 t, which is 576 t more than the 1,700 t.
- **20 mm, 77.5 K:** 3,665 t, which is 1,965 t more.

It is not spread as 110 kg/m, though. Along 9,860 m of the sled the bearing weighs 52 to 157 kg/m. Under the spacecraft it weighs 5 to 15 t/m.

I ran the design launch again with the extra mass on the sled (SIM, logs `runs/round37_logs/md/v30516_m5576_L10000/` and `v30516_m6965_L10000/`). With 576 t more it takes 200.4 minutes and 5.27 laps. With 1,965 t more it takes 226.1 minutes and 5.95 laps. The book's launch is 189.7 minutes and 4.99 laps.

### What it takes out of the casing's 12,000 kg/m

Table 16.1 has about 3,000 kg/m of known items, and about 9,000 kg/m for everything not yet weighed, the rails among them. The rail with its fixings is 2,560 to 7,720 kg/m, so it takes 28% to 86% of that 9,000. Part H carries this on.

### What I did not size

- **The sideways hold.** A flat rail gives none (Part A). It needs small magnets on an upright face of the center rail.
- **The windings that steer the gap.** Part D gives their size and power as an estimate only.
- **The cryostat.** I allowed half of each slot for it and one tape mass. At a 10 mm gap the slot is 40 mm by 25 mm, and I have not shown that a cryostat fits in it. If the cold has to include the iron, the cryostat's wall lies in the gap, and the room between the wall and the rail is less than the gap.
- **The shape of the poles.** They are plain rectangles. Poles that are wider at the root would saturate later.
- **A failed length of rail or magnet.** Paul has ruled that it is not to be modeled. The rating is 27 to 31% above the requirement and nothing more is claimed for it.

## Part D. Speed

**The plain answer.** Attraction on a solid steel rail does not work at 30 km/s. The flux cannot get into the steel in the time it has. Attraction on a rail of thin steel sheets does work, on the estimates made here, and it costs almost nothing: a drag of 110 to 270 N against the motor's 13.88 MN, and a few hundred joules of heat in each meter of rail for a whole launch. The hard part at 30 km/s is not the loss. It is holding a gap of 10 to 20 mm over a rail that cannot be perfectly flat, and that part is not shown in this round.

Logs: `partD_speed.txt`, `partC3_stiffness.txt`. FORMULA V6 and V7, except the stiffness figures, which are SIM.

### What changes in time, and what does not

The poles run along the track. So a point on the rail under the magnets sees a field that stays the same while the magnets pass over it. It changes only twice: when the front of an energized zone arrives, and when its back leaves. There are two such zones. The bare sled's narrow strip is energized for all 10 km, a third of a second at 30 km/s. The wide magnets under the spacecraft are energized for 100 m, which is 3.3 ms.

In the sled's own frame nothing changes at all, as long as the rail is even. So an even rail leaves no eddy current and no hysteresis in the sled's magnets. Chapter 10's sentence that there are no eddy currents in the sled stays true.

### A solid steel rail does not work

A field put on one face of a steel plate gets in by diffusion, in about 4 mu sigma d^2 / pi^2 for a plate of thickness d. With a relative permeability of 1,000 and 5 x 10^6 S/m (assumed, plain steel):

| Plate | Time for the field to get in | Travel at 30 km/s in that time |
|---|---|---|
| 10 mm | 0.25 s | 7.6 km |
| 20 mm | 1.0 s | 31 km |
| 35 mm | 3.1 s | 94 km |
| 70 mm | 12.5 s | 374 km |

The spacecraft is over a point for 3.3 ms. In that time the field reaches 0.7 mm into solid steel. Eddy currents in the steel keep the flux out, so there is almost no pull, and those currents are a drag. This is the effect the maglev literature describes for solid rails at speed: S. Yamamura and T. Ito, "Analysis of speed characteristics of attracting magnet for magnetic levitation of vehicles", IEEE Transactions on Magnetics, 1975. I have read its abstract only. It says the eddy currents weaken the gap field most near the magnet's leading end, lower the lift as the speed rises, and add drag.

### A rail of thin sheets works

The flux in the rail lies in the plane across the track: it comes in from the pole and runs sideways to the next pole. The currents that a change of that flux drives run along the track. Sheets that stand across the track and are stacked along it hold the flux in their plane and cut those currents. So the rail is a stack of thin slices of its own cross-section, like a loaf of bread.

Inside one sheet the field gets in fast (2 x 10^6 S/m, assumed, for silicon steel):

| Sheet | Time for the field to get in | Travel at 30 km/s |
|---|---|---|
| 0.50 mm | 64 microseconds | 1.9 m |
| 0.35 mm | 31 microseconds | 0.94 m |
| 0.10 mm | 2.5 microseconds | 0.08 m |

So the field at the front of the spacecraft's zone has to come up over a length that is long against a meter. I took 20 m (assumed, swept below). The magnets in those 20 m pull on the rail before the spacecraft's pull is over them, so the sled's frame has to carry that over 20 m, which it can (Part B: it spreads a pull over 6 to 40 m).

### The loss and the drag

The heat that one pass leaves in a meter of rail is taken from the sled as it moves that meter. So joules for each meter are newtons of drag. Sheets of 0.35 mm, the field coming up over 20 m, hysteresis at 150 J/m3 for one rise and fall to 1.5 T (assumed):

| Bearing | Rail | Field in the rail | Eddy heat | Hysteresis | Drag at 30 km/s | Share of the 13.88 MN thrust | Rail warms, each pass |
|---|---|---|---|---|---|---|---|
| 20 mm, 77.5 K | 70 mm of sheets | 1.53 T | 132 J/m | 142 J/m | 274 N | 0.002% | 0.09 mK |
| 20 mm, 70 K | 70 mm of sheets | 1.76 T | 120 J/m | 122 J/m | 242 N | 0.002% | 0.11 mK |
| 10 mm, 70 K | 35 mm of sheets | 1.73 T | 56 J/m | 57 J/m | 113 N | 0.001% | 0.11 mK |
| The book's sintered plate, 20 mm gap | 70 mm, sintered | 1.13 T | 4,234 J/m | 77 J/m | 4,311 N | 0.03% | 0.72 mK |
| The book's sintered plate, 10 mm gap | 35 mm, sintered | 1.13 T | 2,403 J/m | 31 J/m | 2,434 N | 0.02% | 1.0 mK |

How the length of the rise changes it (drag in newtons, and in brackets the share of the flux that is in the rail when the rise ends):

| Bearing | 2 m | 5 m | 20 m | 50 m | 100 m |
|---|---|---|---|---|---|
| 20 mm, 77.5 K, sheets | 1,462 (0.53) | 670 (0.81) | 274 (0.95) | 195 (0.98) | 169 (0.99) |
| 10 mm, 70 K, sheets | 614 (0.53) | 280 (0.81) | 113 (0.95) | 80 (0.98) | 68 (0.99) |
| Sintered plate, 70 mm | 4,666 (0.06) | 4,550 (0.09) | 4,311 (0.18) | 4,175 (0.28) | 4,080 (0.39) |
| Sintered plate, 35 mm | 3,008 (0.12) | 2,855 (0.18) | 2,434 (0.35) | 1,944 (0.54) | 1,436 (0.71) |

**The book's sintered plate does not suit this rail.** Its loss is still small. But the field does not get through it in time: with a 20 m rise only 18% of the flux is in a 70 mm plate when the spacecraft arrives, and 35% in a 35 mm plate. A rail that has not filled with flux does not give the pull. The sintered plate is right for the casing's bearing, where the field changes in tens of milliseconds. For the sled's rail under the spacecraft, where it changes in under a millisecond, the sheets are right. Chapter 7 says "Sintered iron, not laminated steel" for the plates on the cable, and that stays as it is. The sled's rail is the opposite case.

**Over a whole launch** (the loss of each pass summed over the launch's own series, the field going as the root of the load):

| Bearing | Eddy heat | Hysteresis | Share of the launch's 4,612 TJ | On each meter of rail |
|---|---|---|---|---|
| 20 mm, 77.5 K | 14.3 GJ | 20.0 GJ | 0.0007% | 769 J |
| 20 mm, 70 K | 13.0 GJ | 17.2 GJ | 0.0007% | 677 J |
| 10 mm, 70 K | 6.0 GJ | 8.0 GJ | 0.0003% | 316 J |

For comparison, the compensation plates of the casing's own bearing take 247 GJ in the same launch (Chapter 7).

### Heat on the sled, and the nitrogen

With an even rail the magnets see a steady field. What reaches the cold is the leak into the cryostats. By the book's own rule for the sled (1 W on each square meter of cryostat, a quarter more for supports):

| Bearing | Cryostat wall under the spacecraft | Leak in all | Nitrogen for one launch |
|---|---|---|---|
| 20 mm, 77.5 K | 20.1 m2 on each meter | 6.1 kW | 0.32 t |
| 20 mm, 70 K | 13.8 m2 on each meter | 4.2 kW | 0.22 t |
| 10 mm, 70 K | 13.4 m2 on each meter | 4.1 kW | 0.22 t |

That is on top of the 1.3 t that Chapter 14 counts for the sled's motor coils, so 1.5 to 1.6 t in all, of the 50 t on board. It does not include the currents that steer the gap, which I have not computed.

### How fast the gap has to be steered

A magnet fed with a steady current pulls harder as it comes closer to the rail, so the gap runs away. For ideal iron the gap error grows by e in sqrt(gap / (2 a)), whatever the mass:

| Gap | At 3 g | At 12.6 g | The loop has to act within (a quarter of it) |
|---|---|---|---|
| 10 mm | 13.0 ms | 6.4 ms | 1.6 ms |
| 20 mm | 18.4 ms | 9.0 ms | 2.2 ms |
| 40 mm | 26.1 ms | 12.7 ms | 3.2 ms |

The field runs give the real magnets, whose iron is partly saturated (SIM, `partC3_stiffness.txt`):

| Bearing | Change of pull for a 1% change of gap, current held | The same, flux held | Runaway time at 20 mm and 12.6 g, current held | Flux held |
|---|---|---|---|---|
| Ideal iron | 2% | 0 | 9.0 ms | No runaway |
| 20 mm, 77.5 K | 0.87% | 0.46% | 13.6 ms | 18.8 ms |
| 20 mm, 70 K | 0.74% | 0.43% | 14.7 ms | 19.4 ms |
| Narrow poles and a 20 mm rail, 70 K | 0.88% | 0.75% | 13.5 ms | 14.7 ms |

At a 10 mm gap the times are shorter by the square root of two, so 9.6 to 13.7 ms. The "flux held" figures take the flux as twice the field's energy over the current, which is exact only while the iron is not saturated.

So the sized magnets run away more slowly than the ideal ones, because saturated iron is less sensitive to the gap. A winding of tape that is closed on itself holds its flux, and that slows the runaway further, but it does not stop it. The gap needs an active control that acts within 2 to 5 ms. The casing's own regulator works with 1 ms of delay, a 1 ms sample and a 2 ms window, so this is the same class of control. The sled's bearing needs a regulator of its own of that kind.

What the steering costs is an estimate only. The field under the spacecraft holds 24 to 53 MJ. Swinging the pull by a tenth, 100 times a second, is a reactive power of 1.5 to 3.3 GW at the peak. That is far more than a flat rail would ask, and it is small beside the motor's 1,229 GVA of inverters. If a copper winding does the steering, at 5 A/mm2 (assumed), it is 40 to 57 kg on each square meter of track and 3 to 3.5 MW of heat at full swing.

### How flat the rail has to be

A wave in the rail of amplitude A and wavelength W meets a magnet every W / u seconds. There are two ways to meet it, and at 30 km/s only one of them is open.

**If the magnets follow the wave**, the load is thrown up and down with it. For the pull on the rail to change by no more than a tenth at 30 km/s and 12.6 g:

| Wavelength | Passes in | Amplitude allowed |
|---|---|---|
| 10 m | 0.33 ms | 0.00003 mm |
| 100 m | 3.3 ms | 0.0035 mm |
| 1 km | 33 ms | 0.35 mm |
| 10 km | 0.33 s | 35 mm |
| 100 km | 3.3 s | 3.5 m |

I do not expect any rail to be flat to a third of a millimeter over a kilometer. So below about 10 km of wavelength the magnets must not follow the rail.

**If the magnets do not follow the wave**, the gap takes it up, and A has to stay inside the share of the gap that is given to the rail. With a quarter of the gap: 2.5 mm at a 10 mm gap and 5 mm at 20 mm, over every length up to about 10 km. A step between two lengths of rail is felt in full, and has to be a small part of the gap.

These two pull against each other. A loop that is fast enough to stop the runaway also follows the rail's waves down to 600 to 850 m of wavelength, where following is not allowed. So the control cannot simply hold the gap. It has to hold the magnets on their own line through space over short lengths, and let the gap follow the rail only over long ones. Attraction trains have the same trade between the gap and the ride, at a far lower speed. I have not designed this control or run it, and it is the largest open point of the bearing.

The casing under the sled moves by plan, 13 to 22 mm at 30 km/s (Table 7.6, round 35, and Part E below). That movement travels with the sled. The sled sees it as a standing dip 2,250 m long, not as a wave, and its frame has to bend to it.

### What is not in this model

- **The field along the track at the front and back of a zone.** It crosses the sheets and drives currents in their plane. A model across the track does not see it. With the field coming up over 20 m, which is 300 times the rail's thickness, it should be small. I have not computed it.
- **Joints.** Between lengths of rail, and between the magnet units of the sled. Each joint is a small step in the field that passes at 30 km/s. The ends of the casing's coils are staggered for the same reason (Chapter 7). Not computed.
- **Saturation in the diffusion.** The diffusion figures use one permeability. Saturated iron lets the field in faster, so the sheets' figures are on the safe side.
- **The control.** As said above.

Measured drag on a laminated rail is reported as under 0.3% of the attraction at 170 km/h (Yamaguchi, Watanabe and Yamada, IEEJ Transactions on Industry Applications, volume 114, page 753; abstract only, title not confirmed). The figures here are less than a millionth of the attraction at 30 km/s, for a magnet whose field does not change along the track at all. I know of no measurement anywhere near this speed, and the figures here are estimates, not a demonstration.

## Part E. Into the casing

**The plain answer.** The bearing hands the casing the load that Chapter 7 and round 35 assume, in the place they assume it, and larger by the weight of its own magnets: 10 to 30% more under the spacecraft. The compensation tracks still hold it inside their rating. The casing support tracks at rest are over their cap.

Logs: `partE_into_the_casing.txt` (FORMULA V9) and `partE2_fine_model_with_the_magnets.txt` (SIM).

### The path

The sled's magnets pull on the rail. The rail pulls on the deck it is fixed to. Under the spacecraft the deck pulls the casing outward, with 0.8 MPa over the 9 m of rail in the middle case. The casing takes that pull on its own mass for the 3.3 ms it lasts, and the compensation tracks of the casing's bearing answer over the next 75 ms. This is the path Chapter 7 gives: sled, rails, casing structure, levitation bearing, cable.

### Does it agree with Chapter 7 and round 35?

In where the load lands, yes. Chapter 7 puts the spacecraft's pull straight on the casing as a box 100 m long. Round 35 uses a box 124 m long. Both put the whole pull on the rail under the spacecraft and none on the rest of the sled. Part B finds no frame that could do anything else, so the bearing is what they assume.

In size, it is larger. The book's 6,245 kN/m for 3.3 ms counts the spacecraft and the sled's 525 kg/m. It does not count the bearing's magnets, which did not exist. With them (FORMULA):

| Bearing | Magnets under the spacecraft | Pull on the rail | Above the book's 6,245 kN/m | Speed it leaves a 12,000 kg/m casing with |
|---|---|---|---|---|
| The book, no magnets | 0 | 6,245 kN/m | | 1.73 m/s |
| 10 mm, 70 K | 5.0 t/m | 6,866 kN/m | 10% | 1.91 m/s |
| 20 mm, 70 K | 9.4 t/m | 7,406 kN/m | 19% | 2.06 m/s |
| 20 mm, 77.5 K | 15.1 t/m | 8,114 kN/m | 30% | 2.25 m/s |

A heavier casing is kicked less. For the middle case a 15,000 kg/m casing leaves at 1.65 m/s and a 20,000 kg/m casing at 1.23 m/s.

**The pass in round 35's fine model, run again with the magnets' weight added** (SIM: `round35_plan.pass_case` as it stands, 20 m masses, 30 km/s, the plan of round 35):

| Case | Spacecraft's push with the magnets | Planned movement of the casing in the gap | Pull of the compensation tracks, the pair | The law adds | Gap error off the plan at the spacecraft |
|---|---|---|---|---|---|
| Round 35, no magnets | 618 MN | 15.3 mm | 318.5 kN/m | 34.2 kN/m | 0.05 mm |
| 10 mm, 70 K (magnets 703 t) | 705 MN | 17.4 mm | 354.7 kN/m | 39.0 kN/m | 0.06 mm |
| 20 mm, 70 K (magnets 1,314 t) | 780 MN | 19.3 mm | 386.2 kN/m | 43.2 kN/m | 0.07 mm |
| 20 mm, 77.5 K (magnets 2,116 t) | 880 MN | 21.8 mm | 427.6 kN/m | 48.7 kN/m | 0.08 mm |

The first row reproduces round 35. The plan still works with the heavier load: the gap error off the plan stays under a tenth of a millimeter. The tracks pull 355 to 428 kN/m against the 574 kN/m rating of a pair, and the casing's planned movement grows from 15 mm to 17 to 22 mm of the 100 mm gap. Table 7.6 has 398 kN/m from Chapter 7's own model. I did not run that model again. By the same proportion it would be 440 to 540 kN/m, which is still inside 574 but with little left at the heaviest case.

**At rest the casing support tracks are over their cap.** The book counts the parked spacecraft as 396 kN/m, half on each support track, which with the track's half of the casing gives its cap of 245.5 kN/m (Table 7.3). The sled under the spacecraft and the magnets are also parked there. In the middle case the parked load is 474 kN/m, and each support track carries 47.5 + 237.2 = 284.7 kN/m. That is 16% over the cap and inside the 341 kN/m rating. With the 10 mm bearing it is 267.5 kN/m, and with the bearing on boiling nitrogen 307.5 kN/m. It is a book check.

### Inside the casing

The rail's pull lasts 3.3 ms. In that time the casing's section has to move as one piece, or the deck would be pulled off the rest of it. The ties that hold the deck to the rest carry at most the full pull. For ties 10 m long, the depth the repository's casing frame assumes:

- CNT: 0.0006 m2 and 10 kg on each meter of ring. A stress wave crosses them in 0.6 ms.
- Carbon fiber: 0.012 m2 and 185 kg on each meter of ring. A stress wave crosses them in 1.2 ms.

So the section follows within the pulse, and the ties are a small mass. The casing along its length does not help, because the sled outruns every wave in it (Chapter 7).

### Off the center

A track that lies off the casing's center line turns the casing as well as lifting it. One track of layout 2, loaded to its requirement of 822 kN/m and 4.8 m off the center, leaves a 12,000 kg/m casing turning at 33 mrad/s. At 5 m from the center line that is 165 mm/s, about a tenth of the 2 m/s the centered pull gives. The plan of Chapter 7 has no part for a turn. So the tracks of layout 2 should be used as the center alone or in pairs. The radius of gyration, 5.77 m, is the repository's unverified figure.

## Part F. The lunar ring

Log: `partF_lunar_ring.txt`. FORMULA V8, with the Moon's radius and surface gravity from `lunar/lunar_config.py`. The repository has no lunar ring, only a mass driver on the surface, so the ring's figures here are worked out from the radius alone.

A ring 50 km above the Moon has a radius of 1,787.4 km. Gravity there is 1.533 m/s2 and the orbital velocity is 1,656 m/s. A casing that turns with the Moon moves at 4.8 m/s, so on the Moon the speed over the casing and the speed in space are nearly the same.

| Speed over the casing | Outward acceleration | Under the Earth ring's design craft (50 t on a meter, with the sled) | Under the bare sled |
|---|---|---|---|
| 7.4 km/s on the Moon | 29.1 m/s2, 2.97 g | 1,472 kN/m | 15.3 kN/m |
| 14.6 km/s on the Moon | 117.8 m/s2, 12.01 g | 5,952 kN/m | 61.8 kN/m |
| 20 km/s on the Moon | 222.4 m/s2, 22.7 g | 11,235 kN/m | 116.7 kN/m |
| 30 km/s on the Moon | 502.2 m/s2, 51.2 g | 25,371 kN/m | 263.6 kN/m |
| 30 km/s on the Earth ring | 123.6 m/s2, 12.60 g | 6,245 kN/m | 64.9 kN/m |

The book's 12 g at 14.6 km/s, 3 g near 7.4 km/s and 51 g at 30 km/s are all right.

**The test mass that loads a meter of rail as the Earth ring's design launch does** (6,245 kN/m):

| Speed on the lunar ring | Outward | Mass on each meter of track | Test mass resting on 100 m |
|---|---|---|---|
| 14.6 km/s | 12.0 g | 53.0 t | 5,249 t, with 52.5 t of sled under it |
| 20 km/s | 22.7 g | 28.1 t | 2,756 t |
| 30 km/s | 51.2 g | 12.4 t | 1,191 t |

So a test mass of about 1,200 t on 100 m of sled, run to 30 km/s on the lunar ring, puts the Earth ring's design load on the rail. At 14.6 km/s it takes the full 5,250 t, because 12 g is 12 g. The lunar ring reaches the Earth ring's 12.6 g at 14.95 km/s.

**The bearing of Part C on the lunar ring.** Take the middle bearing (gap 20 mm, tape at 70 K, 9.0 m wide). It holds 7,406 kN/m at its requirement and 9,422 kN/m at its rating. Its own magnets weigh 9.4 t on each meter under the load, and on the Moon they are pulled outward with the rest:

| Speed on the lunar ring | Outward | Test mass at the requirement, resting on 100 m | Test mass at the rating |
|---|---|---|---|
| 14.6 km/s | 12.0 g | 5,295 t | 7,007 t |
| 20 km/s | 22.7 g | 2,339 t | 3,246 t |
| 30 km/s | 51.2 g | 484 t | 885 t |
| 40 km/s | 91.1 g | None | 63 t |

At 30 km/s on the Moon the magnets and the sled alone take 4,977 kN/m of the track's 7,406 kN/m. That is the kind of limit Paul wants the lunar ring to find. An attraction bearing with iron poles holds less and less payload as the load rises, because it has to hold its own magnets first. At 51 g two thirds of this bearing's pull goes to its own magnets and the sled. At 76 g, which is 36.6 km/s on the lunar ring, all of it does.

The 1,191 t in the table further up counts no magnets. With this bearing's magnets the test mass that puts 6,245 kN/m of payload load on the rail at 30 km/s is the same 1,191 t, and the rail then carries 6,245 + 4,714 = 10,959 kN/m, which is over this bearing's rating. To load this bearing to its Earth requirement of 7,406 kN/m at 30 km/s takes 484 t.

## Part G. What a light ring needs

**The plain answer.** A ring that launches only light craft to the Moon and the Lagrange points needs a sled rail of 50 to 200 kg on each meter, against 2,600 to 7,700 kg/m for the design launch. The bearing is one pole pair wide.

Log: `partG_light_ring.txt`. FORMULA V5 on the bearings of Part C, with the loads of Part A.

| Launch | Pull at the release | Weight at rest | Main magnets | Hooked magnets | Rail on the casing | Magnets under the craft |
|---|---|---|---|---|---|---|
| 50 t craft to the Moon | 21.7 kN/m | 22.5 kN/m | 28 mm | 29 mm | 9 to 22 kg/m | 31 to 80 kg/m |
| 500 t craft to the Moon | 86.1 kN/m | 89.5 kN/m | 110 mm | 115 mm | 34 to 88 kg/m | 122 to 316 kg/m |
| 5,000 t craft to the Moon | 385 kN/m | 400 kN/m | 0.49 m | 0.51 m | 151 to 391 kg/m | 0.5 to 1.4 t/m |
| 5,000 t craft at 30 km/s | 6,245 kN/m | 400 kN/m | 8.7 m | 0.56 m | 2,564 to 7,721 kg/m | 5.0 to 15.1 t/m |

The widths are for the 10 mm bearing at 70 K. The ranges run from that bearing to the 20 mm bearing on boiling nitrogen.

Three things follow.

- **For a Moon launch the weight at rest is the larger load.** The release at 10.5 km/s pulls outward with 0.78 g, and the craft at rest presses with 0.81 g. So the hooked magnets are as large as the main ones, and the rail has to be gripped from both faces over its whole width.
- **The widths for the light craft are less than one pole pair.** A magnet cannot be narrower than one north pole and one south pole, which is 180 mm at a 10 mm gap and 360 mm at 20 mm. A track that narrow has 53 kg/m of rail at 10 mm (212 kg/m at 20 mm) and holds 142 kN/m (223 to 296 kN/m at 20 mm). That is more than either light craft asks. Two such tracks, one on each side of the center line, are 106 kg/m of rail (424 kg/m at 20 mm).
- **The light ring's sled rail is about one fortieth of the heavy one.** Even the 5,000 t spacecraft, if it only goes to the Moon, asks for a rail of 150 to 390 kg/m. It is the 12.6 g of the 30 km/s release that makes the rail heavy, not the 5,000 t.

**What else on the ring is sized by the heavy launch.** I have not sized these again, but the book has their figures. The casing support tracks are built for a parked load of 396 kN/m. The four compensation tracks are built for 199 kN/m each at 30 km/s. Their plates on the cable are 6,296 kg/m of the 10,057 kg/m of hardware there, and their stores and switches are 587 kg/m of the 1,690 kg/m of bearing on the casing (Table 7.5). A ring for light craft needs far less of each. Table 16.2 of the book already has a 6,000 kg/m casing.

## Part H. The ring that the bearing asks for

Log: `partH_rings.txt`. The ring sizes are FORMULA (the book's own sizing, `ring_altitude.design`). The deployment days are SIM (`lim_simulation.py --rising-radius --m_load=...` with the design run's settings: 165 turns, 12 MW a site, two LIMs a site).

### Does the casing have to be heavier than 12,000 kg/m?

This round cannot prove that it has to be, because nobody has weighed the casing's shell. It does show what the rail takes, and with a 20 mm gap I do not think 12,000 kg/m holds.

Table 16.1 has about 3,000 kg/m of known items. It leaves about 9,000 kg/m for everything not yet weighed: the shell, the LIM cryostats and inverters, the cryogenic plant, the radiators, the mass driver's rails and stator, and the canopy. The sled's rail alone, with its fixings (Part C):

| Bearing | Rail with fixings | Left of the 9,000 kg/m if the rail is inside the 12,000 | Casing if the rail is added on top of the 12,000 |
|---|---|---|---|
| Gap 10 mm, tape at 70 K | 2,564 kg/m | 6,436 kg/m | 14,560 kg/m |
| Gap 20 mm, tape at 70 K | 5,306 kg/m | 3,694 kg/m | 17,310 kg/m |
| Gap 20 mm, tape on boiling nitrogen | 7,721 kg/m | 1,279 kg/m | 19,720 kg/m |

With the smallest bearing the rail takes 28% of what is unweighed, and 12,000 kg/m may still hold. With the 20 mm bearings it takes 59% and 86%. That the shell, the stator, the cryogenic plant, the radiators and the canopy fit in the 1,300 to 3,700 kg/m that is left is my doubt, not a result. If they do not, the casing for the design launch is 15,000 to 20,000 kg/m, which is the range Paul named.

The rings for those three casings, from the same sizing:

| Casing | Cable with plates | Tension | Whole ring | Deployment energy | Deployment |
|---|---|---|---|---|---|
| 14,560 kg/m | 123,915 kg/m | 832.6 GN | 6,158 Mt | 23.30 EJ | About 446 days |
| 17,310 kg/m | 145,774 kg/m | 993.3 GN | 7,253 Mt | 27.73 EJ | About 531 days |
| 19,720 kg/m | 164,932 kg/m | 1,134.2 GN | 8,212 Mt | 31.62 EJ | About 606 days |

The days in this small table are read between the runs of the next table, not run.

The rail itself is 114 to 343 million tonnes of electrical steel around the ring.

### The ring for each casing

The cable works at 12.5 GPa and carries 10,686 kg/m of plates in every row. The build orbit is 527.4 km for every casing, because it depends only on how far the cable stretches.

| Casing | Structural cable | Cable with plates | Cable speed | Past the casing | Tension | Cable's side | Whole ring | Deployment energy | Deployment (SIM) |
|---|---|---|---|---|---|---|---|---|---|
| 6,000 kg/m | 45,231 kg/m | 55,917 kg/m | 8,262.9 m/s | 8,779.1 m/s | 332.6 GN | 5.16 m | 2,754 Mt | 9.51 EJ | 186.7 days |
| 9,000 kg/m | 69,048 kg/m | 79,734 kg/m | 8,307.1 m/s | 8,823.3 m/s | 507.7 GN | 6.37 m | 3,946 Mt | 14.34 EJ | Not run |
| 12,000 kg/m, the design | 92,883 kg/m | 103,569 kg/m | 8,330.8 m/s | 8,847.0 m/s | 683.0 GN | 7.39 m | 5,140 Mt | 19.18 EJ | 368.0 days |
| 15,000 kg/m | 116,726 kg/m | 127,412 kg/m | 8,345.6 m/s | 8,861.7 m/s | 858.3 GN | 8.29 m | 6,334 Mt | 24.01 EJ | 459.9 days |
| 20,000 kg/m | 156,472 kg/m | 167,158 kg/m | 8,360.8 m/s | 8,877.0 m/s | 1,150.5 GN | 9.59 m | 8,324 Mt | 32.07 EJ | 614.5 days |

The 15,000 and 20,000 kg/m deployments are new runs (`runs/round37_logs/deploy_15000/` and `deploy_20000/`). Both end on the design tension at 700 km with the LIM work equal to the formula's energy (24.009 and 32.067 EJ). The 6,000 and 12,000 kg/m rows are the runs of round 9.

The ring grows a little slower than the casing. Each kilogram of casing costs 8.63 kg of cable at 12,000 kg/m, 8.49 at 15,000 and 8.36 at 20,000, because the plates on the cable do not grow. The deployment time goes with the ring's mass, since the sites and their power are the same: 31 days for each 1,000 kg/m of casing.

So a 20,000 kg/m casing is a ring of 8.3 billion tonnes that takes 20 months to deploy, against 5.1 billion tonnes and 12 months.

### How round 35's finding scales

Round 35 found that the cable and the casing together carry no wave, because T (m_c + m_k) is less than m_c m_k v^2 (formula T1). On the present cable the casing would have to be lighter than 9,529 kg/m for a wave to travel.

That figure belongs to the present cable. When the cable is sized again for each casing, the test hardly moves:

| Casing | Left side over right side | A wave would travel if the casing were lighter than |
|---|---|---|
| 6,000 kg/m | 0.796 | 4,676 kg/m |
| 9,000 kg/m | 0.806 | 7,103 kg/m |
| 12,000 kg/m | 0.811 | 9,529 kg/m |
| 15,000 kg/m | 0.814 | 11,955 kg/m |
| 20,000 kg/m | 0.817 | 15,998 kg/m |

Every ring sized this way sits at about 0.8, heavy or light. So a heavier casing on its own cable is in the same state as the design: no wave, a bend that is carried along and grows, and the same cures as rounds 32 to 36 found. Making the casing heavier does not help or hurt on this point.

A heavier casing on the present cable is not a ring. The cable is sized for 12,000 kg/m.

### The light ring

For light craft the sled's rail is 50 to 400 kg/m (Part G), so the rail is not what sets the casing. What a light ring's casing weighs depends on the items the book has not weighed, and this round adds nothing to those. So I cannot give the casing mass of a light ring. I can give what the heavy launch puts on the ring that a light ring would not need in that size (from Table 7.5, not sized again here):

- On the casing, the four compensation tracks are about 1,100 kg/m of the bearing's 1,690 kg/m: 260 kg/m of tape, the same again for formers and cryostats, and 587 kg/m of stores and switches.
- On the cable, their four plates are 6,296 kg/m of the 10,057 kg/m of hardware.
- The sled's rail, 2,600 to 7,700 kg/m.

A 500 t craft passing at 10 km/s puts 86 kN/m on 46 m of rail for 4.6 ms, which is an impulse 50 times smaller than the design launch's. How much of the compensation tracks a light ring still needs is not worked out.

The 6,000 and 9,000 kg/m rows of the table above are the examples for a light ring: 2,754 and 3,946 Mt, against 5,140 Mt for the design. The book's Table 16.2 already carries the 6,000 kg/m ring.

## What was not run, and what is not shown

1. **The control of the gap at 30 km/s.** This is the largest open point. Part D gives how fast it has to act and how flat the rail has to be. No control was designed and nothing was run in time. Whether a gap of 10 or 20 mm can be held over a real rail at 30 km/s is not shown.
2. **The field along the track** at the front and back of an energized zone, and the **joints** between lengths of rail and between magnet units. They need a three-dimensional model. The loss figures of Part D are for a field that changes across the track only.
3. **A failed length of rail or a failed magnet.** Paul has ruled that it is not to be modeled.
4. **The sideways hold** of the sled on the rail. The loads are small (Part A). The magnets for it are not sized.
5. **The cryostat.** Half of each slot and one tape mass are allowed for it. That one fits in a slot of 40 mm by 25 mm, at the 10 mm gap, is not shown. The gap here is from iron to iron. If the cryostat's wall has to lie in the gap, the free room is less.
6. **Shaped poles.** The poles are rectangles. Twelve shapes were run, and none was tuned further.
7. **Chapter 7's own model of the pass** (`bearing_round13`) with the heavier load. Round 35's fine model was run with it. The 398 kN/m of Table 7.6 was scaled by hand to 440 to 540 kN/m.
8. **The deployment** for casings of 9,000, 14,560, 17,310 and 19,720 kg/m. The runs are 6,000, 12,000, 15,000 and 20,000 kg/m, and the others are read between them.
9. **Stators for tracks side by side.** The book's motor has one stator.
10. **The casing mass of a light ring.** It depends on the unweighed items of Table 16.1.
11. **The heavier sled in the launch model.** `lsm_simulation.py` has no setting for the sled's mass on a meter. I put the extra mass on the spacecraft (`--mass`), which gives the right total mass and the wrong split between spacecraft and sled. The time and the laps are right. The braking of the empty sled was not run again.
12. **Magnets with no iron and tape far colder than nitrogen.** Part C only looked at them at nitrogen temperature, on a coarser grid, and found that the tape cannot carry the current.
13. **The hooked magnets and the web of the center rail** as a structure. Their width and mass are worked out. The web is inside the 10% for fixings.
14. **Other bearing runs in the repository and the grid fault I found.** With one size of solved region, the field solver's way of placing iron on its grid put the rail one cell too far away. I found it in my own runs, moved to a size that does not do it, and added a check of the gap to every run. I checked the two default builders of the repository, `compensation_fields.build_track` and `bearing_mass.build_air`, and their gap is right. In `build_track`'s default the plate is one cell thicker than asked. I have not checked every earlier bearing run.

## Every assumed figure, with its sweep

| Assumed figure | Value used | Sweep, and what it does |
|---|---|---|
| Length the spacecraft rests on | 100 m (Chapter 7) | 124 m (Chapters 10 and 16): width and rail 19% less. |
| Gap of the sled's bearing, iron to iron | 20 mm and 10 mm | 10, 15, 20, 40 mm in `partC2_sizing.txt`. Rail and magnets go with the gap: 2.6 t/m of rail at 10 mm, 5.3 at 20 mm, 12.7 at 40 mm (70 K). |
| Temperature of the sled's tape | 77.5 K and 70 K | Both carried through. 70 K gives a third less rail. |
| Tape rated at the worst field in its slot | Half of its limit there | At the slot's mean field: 13.1 m becomes 9.1 m on boiling nitrogen; little change at 70 K. |
| Rating at least 1.25 times the requirement | 1.25 | 1.10: no change for the carried shape. |
| Tape fills at most half of its slot | 0.5 | Not swept. It is what limits the bearing on boiling nitrogen and at 10 mm. |
| Electrical steel: relative permeability 1,000, saturation 1.8 T | The repository's figures, unverified there | Cobalt iron poles at 2.3 T: a few percent less rail. |
| The book's sintered plate: 200, 1.2 T, 10^-4 ohm m | The repository's figures, unverified there | Used as given. |
| Tape 12 mm wide, 0.08 mm thick, 8,890 kg/m3 | As the casing's bearing, unverified there | Not swept. Tape is 5 to 9% of the magnets' mass. |
| Cryostat, formers and supports at one tape mass | The casing bearing's rule, unverified there | Not swept. |
| Carriers of the magnets | 15% of iron and tape | Not swept. |
| Fixings of the rail | 10% of the rail | Not swept. |
| Length over which the field comes up and goes down | 20 m | 2 to 100 m in Part D: drag 1,460 to 170 N. |
| Steel sheet 0.35 mm, 2 x 10^6 S/m | Handbook order of size | 0.1 and 0.5 mm for the time to get in. |
| Hysteresis of the sheet | 150 J/m3 for one rise and fall to 1.5 T | Not swept. It is half of the loss. |
| Solid steel 5 x 10^6 S/m | Handbook order of size | Not swept. The result does not depend on it within a factor of ten. |
| Track width and spacing in layout 2 | 1.0 m and 0.2 m | Not swept. |
| Shape of a light craft | That of the 5,000 t craft, so its length goes as the cube root of its mass | Not swept. |
| Length of the light sleds | 200 m for 50 t, 2,000 m for 500 t | Chosen for 1 g at the motor's coil current. |
| Tie from the spacecraft's locks to the magnets | 3 m long | Not swept. Small either way. |
| Depth of the casing for the ties to the deck | 10 m | The repository's casing frame. |
| Radius of gyration of the casing | 5.77 m | The repository's figure, unverified there. |
| Loop has to act within a quarter of the runaway time | 0.25 | Not swept. |
| Copper for the steering windings | 5 A/mm2 | Not swept. An estimate only. |
| Carbon fiber: IM7 and 8552, 633 MPa, 112 GPa, 1,582 kg/m3 | As Chapter 12's frames (`tools/round14_truss_spreader.py`) | CNT at 12.5 GPa and 500 GPa beside it. |
| The Moon's radius and surface gravity | 1,737.4 km, 1.623 m/s2 (`lunar/lunar_config.py`) | Not swept. |

## Book checks (reported, nothing edited)

1. **Section 10.1, "the same kind of attractive levitation that carries the casing (Chapter 7)".** Attraction stands. "The same kind" does not. The casing's bearing has no iron on the coil side and a 100 mm gap. The sled's bearing needs iron poles on the sled and a gap of 10 to 20 mm (Part C).
2. **Section 10.1, the sled's 525 kg/m "covers ... the magnetic bearings".** The bearing sized here is 1,217 to 3,665 t against the 1,700 t that the mass allows for bearing and cryostats. It is not spread evenly: 52 to 157 kg/m along most of the sled and 5 to 15 t/m under the spacecraft.
3. **Section 10.1, "The frame is rated for an outward load of 13 g".** It can only mean that each meter of the sled hands its own 67 kN to the rail under it. No frame spreads the spacecraft's pull (Part B).
4. **Chapter 10, the loads that size the track "come only in the last minutes of a heavy, fast launch".** In the run the load is above nine tenths of its final value for the last 17.6 minutes. It is above half for the last 88 minutes and above a tenth for the last 158 minutes.
5. **Section 10.1, the sled's own liquid nitrogen at 77 K (Table 10.2: "77 K, constant").** On boiling nitrogen the bearing's tape carries 78 A where at 70 K it carries 209 A, and the rail is half again as heavy. The repository's count of the sled's nitrogen (`tools/lsm_chapter_metrics.py`) has it start at 70 K and warm to 77.4 K.
6. **Section 10.2, "about a hundred times harder under the spacecraft than under the rest of the sled".** Right: 6,245 against 64.9 kN/m is 96 times.
7. **Chapter 10 puts the spacecraft at the rear of the sled.** The bearing under it needs 20 m of magnets beyond each end of the spacecraft for the field to come up and go down, so the sled has to reach at least that far behind it.
8. **Chapter 7 has the spacecraft resting on 100 m and Chapters 10 and 16 on 124 m.** The rail under it is 19% lighter with 124 m. The book should use one length.
9. **Equation 7.4, 6,245 kN/m.** It does not count the magnets of the sled's bearing. With them the pull on the rail is 6,866 to 8,114 kN/m, and the casing is left at 1.9 to 2.25 m/s where Chapter 7 has 1.7 m/s.
10. **Table 7.6, 398 kN/m for the pair at 30 km/s.** With the magnets' weight, round 35's fine model gives 355 to 428 kN/m where it gave 318.5. Chapter 7's own model was not rerun; by the same proportion its 398 becomes 440 to 540 kN/m, against the 574 kN/m rating.
11. **Table 7.3, a casing support track's cap of 245.5 kN/m "under a parked 5,000 tonne spacecraft".** The sled under the spacecraft and the bearing's magnets are parked there too. Each support track then carries 268 to 308 kN/m, which is over the cap and inside the 341 kN/m rating.
12. **Chapter 7, "Sintered iron, not laminated steel".** Right for the plates on the cable. The sled's rail is the opposite case: under the spacecraft the field changes in under a millisecond, and a sintered plate 35 to 70 mm thick does not fill with flux in that time (Part D).
13. **Section 2.3, "A ripple of a hair's width is nothing in the 100 mm gap of a magnetic bearing".** The sled's own bearing does not have a 100 mm gap. The 100 mm gaps are the casing's bearing and the motor's.
14. **Section 2.3 has the Earth's uneven gravity pulling each meter of the ring sideways with "up to about 10 N".** Chapters 7, 11 and 19 have 1.05 N on each meter of casing. Found on the way; the two should be made to agree or the difference explained.
15. **Chapter 1 says there are two mass driver rails, a high-speed rail and a low-speed rail.** Chapters 7, 10 and 16 speak of "the rails" only. The layout with several tracks is what Chapter 1 describes: the center track is the low-speed rail and the whole set is the high-speed rail.
16. **Table 16.1 and Chapter 19, the mass driver's rails inside "about 9,000 kg/m".** The rail alone is 2,560 to 7,720 kg/m for the design launch (Part H).
17. **Chapter 14 and Section 10.1, 1.3 t of nitrogen for a launch.** The bearing's cryostats add 0.2 to 0.3 t by the same rule, before the currents that steer the gap.
18. **Table 9.5 and Section 10.1, a launch of 190 minutes and 5.0 laps.** With the bearing's mass on the sled it is 200 to 226 minutes and 5.3 to 6.0 laps for the two 20 mm bearings.
19. **Chapter 17's lunar figures** (12 g near 14.6 km/s, 3 g near 7.4 km/s, 51 g at 30 km/s, 1,657 m/s) are right.
20. **Chapter 19, "Mass driver rails" in the open items.** It can now say what the rails are, what they weigh, and that the control of their gap at 30 km/s is the open point.

## Files

- `docs/round37_sled_bearing_2026-12.md`: this report.
- `docs/round37_derivations_2026-12.md`: the formulas V1 to V9.
- `tools/round37_sled_bearing.py`: the tool. `python tools/round37_sled_bearing.py` runs every part in order. The field runs are kept in `runs/round37_logs/fd_*.json` and are not made again.
- `runs/round37_logs/`: `partA_loads.txt`, `partB_spreading_frame.txt`, `partC0_same_kind_as_the_casings.txt`, `partC1_field_runs.txt`, `partC2_sizing.txt`, `partC3_stiffness.txt`, `partC4_air_core_look.txt`, `partC5_layouts.txt`, `partD_speed.txt`, `partE_into_the_casing.txt`, `partE2_fine_model_with_the_magnets.txt`, `partF_lunar_ring.txt`, `partG_light_ring.txt`, `partH_rings.txt`, the launches in `md/`, and the two deployments in `deploy_15000/` and `deploy_20000/`. `runs/` is not tracked, as in the rounds before.
