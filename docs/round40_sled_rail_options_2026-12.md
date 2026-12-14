# Round 40: a lighter rail for the sled's bearing, the control of its gap, and the deep-space launches

Report for Paul, 15 December 2026. Brief: `Vol_III/Claude_Code_instructions_round40_sled_rail_options_and_deep_space_2026-12-14.md`. Tool: `tools/round40_sled_rail_options.py`. Formulas: `docs/round40_derivations_2026-12.md` (X1 to X9). Logs: `runs/round40_logs/`. Continues round 37. Nothing in `Vol_III` was edited.

## The plain answer

**The 5,000 t launch at 30 km/s can be kept.** It fits under a rail of 5,000 kg on each meter of ring, and under a good deal less, as long as the sled's tape is held at 70 K.

**What is where.** The rail is on the casing: a flat strip of thin steel sheets on every meter of the ring, with no current in it. The magnets are on the sled, and two thirds of them are in the 140 to 164 m under the spacecraft. Above the orbital velocity the spacecraft pulls outward, away from the Earth. It pulls the magnets outward, the magnets pull the rail toward themselves across the gap, and the rail pulls the casing outward. Below the orbital velocity the spacecraft presses toward the Earth, and a small second set of magnets hooked under the center rail carries it.

Paul's questions, in his order.

**"Putting that on the sled makes the sled a lot heavier."** It does not. The loaded sled is 9,600 to 11,700 t against the book's 10,250 t. The book already allows 1,700 t for bearing along the sled. The bearing needs less than that along 9,860 m and far more under the spacecraft, and the two nearly cancel. With the tape at 70 K the sled is 4,600 to 5,500 t against the book's 5,250 t. The mass that hurts is the rail, because it is on every meter of the ring: 2,560 to 7,700 kg/m is 114 to 342 million tonnes.

**"Are there other options?"** Yes. In order of what they are worth:

1. **A longer craft.** The rail goes as one over the length the craft rests on. On 200 m in place of 124 m it is 38% lighter, and on 300 m, 58% lighter. This is the largest gain and it costs nothing on the ring. It asks for a craft that is 200 m long, or one launched in pieces.
2. **A smaller gap.** The rail goes with the gap: 4,270, 3,080 and 2,060 kg/m at 20, 15 and 10 mm, for the craft on 124 m. Part D says what each gap asks of the rail's flatness.
3. **Tape at 70 K, not on boiling nitrogen.** A third less rail, as round 37 found.
4. **A thinner rail with a wider track.** 40% less rail, with a track twice as wide and half again the magnets.
5. **A rail of a steel that saturates higher, and poles that are wider at the root.** 13% and 11%. Cobalt iron for the rail is not possible: it would take 34 to 70 million tonnes of cobalt.
6. **Magnets with no iron and tape at 30 K.** A rail of 830 to 1,430 kg/m at a 20 mm gap, a third to a fifth of the reference. The field runs are real and the tape figures are measured, but the rest of that magnet is not designed, and I mark it speculative.

**"Or is that just needed under the load."** The magnets are needed only under the load. The rail is needed everywhere, at full size, because in its last lap the sled passes every meter of the ring at 86% or more of the final pull. A rail sized place by place would be 7% lighter and would tie every fast launch to one point on the ring.

**"Say the load has a maximum length of 200 m. How heavy would the loaded sled be."** With the 20 mm bearing at 70 K: the loaded sled is 10,324 t, the track is 4.5 m wide, and the rail is 2,660 kg/m as one wide track or 2,950 kg/m as five 1 m tracks. With the 10 mm bearing: 9,499 t and 1,290 kg/m. The launch takes 176 to 191 minutes against the book's 190.

**"Limit the track to say 5,000 kg/m and calculate the maximum load and launch velocity."** For the craft on 124 m:

| Bearing | Under a cap of 5,000 kg/m: heaviest craft at 30 km/s | Heaviest at the crewed limit, 15.8 km/s | Fastest release of 5,000 t |
|---|---|---|---|
| Gap 20 mm, tape at 77.5 K | 3,300 t | 8,100 t | 25.6 km/s |
| Gap 20 mm, tape at 70 K | 4,830 t as seven 1 m tracks, 5,860 t as one wide track | 11,000 t | 29.6 km/s, or 30 as one wide track |
| Gap 15 mm, tape at 70 K | 7,920 t | 11,100 t | 30 km/s or more |
| Gap 10 mm, tape at 70 K | 10,070 t | 10,800 t | 30 km/s or more |

Part B has the same for caps of 2,000, 3,000 and 4,000 kg/m, for six speeds, and for the craft on 200 m. A cap of 3,000 kg/m launches the 5,000 t craft at 30 km/s with the 10 mm bearing, and with the 15 and 20 mm bearings at 70 K if the craft rests on 200 m.

**"Passenger spacecraft would probably need to be heavier but they launch slower."** The rail has room for them. Every rail in Part B launches 7,000 t or more at the crewed limit. What limits a heavy, slow craft is not the sled's rail. It is the casing's own support tracks under the parked craft, which are at their cap near 6,200 t on 124 m and at their rating near 9,100 t.

**The control of the gap** (round 37's largest open point). A control was designed and run in time at 30 km/s and 12.6 g. It puts a copper winding on each pole tip, which holds the flux that reaches the rail. With that flux held, the pull hardly depends on the gap: 0.03% for 1% of gap, against 0.74% for a magnet fed with a steady current (SIM). The magnets then ride straight through every wave of the rail shorter than about 7 km, and the spacecraft feels less than 1% of its load. It holds at 10, 15 and 20 mm. What it asks is a rail flat to about 1 mm at a 10 mm gap and 2 mm at 20 mm for any one wave, half of that for a real rail, and a control that acts within about 3 ms. The 20 mm gap has the most margin and the 10 mm gap the least. The steering takes a few megawatts and adds about 0.01 t of nitrogen to a launch.

**Deep space.** The book's 58 km/s is right: 58.4 km/s around the Sun for the 30 km/s launch, and 58.9 at the December solstice. The crewed limit of 3 g turns out to be the launch that just leaves the solar system. A resupply to Titan takes one year with the 30 km/s launch and two and a half years with the 3 g launch, so Paul's statement holds: the excess speed of the solar system is about what a Titan resupply needs. The fast launches arrive fast: 14 km/s against Saturn after two and a half years, 42 km/s after one.

**Three things for Paul to rule on.**

1. **The length the design craft rests on.** The book has 100 m in Chapter 7 and 124 m in Chapter 16. At a 20 mm gap and 70 K the 5,000 kg/m cap is missed by 6% on 100 m and met on 124 m. On 200 m it is met with every bearing. The whole rail hangs on this one figure.
2. **The gap.** 10 mm is the lightest and has the least margin. 20 mm is the heaviest and has the most. My reading is 15 mm: 3,080 kg/m of rail for the craft on 124 m, and it holds with sensors three times as late as designed.
3. **Whether the sled's tape is held at 70 K.** With boiling nitrogen the 5,000 t launch at 30 km/s does not fit under 5,000 kg/m unless the craft rests on 200 m.

## How this round was done

One tool, `tools/round40_sled_rail_options.py`, which takes round 37's field runs, sizing rules and tape data from `tools/round37_sled_bearing.py` as they stand. The formulas are worked out in `docs/round40_derivations_2026-12.md`. Every figure is marked one of three ways.

- **SIM** is a figure from a run. This round has five kinds. A launch is a run of `lsm_simulation.py`. A pass is a run of round 35's fine model, `round35_plan.pass_case`, as it stands. A field is a run of the repository's two-dimensional field solver with round 37's saturating solve. A deployment is a run of `lim_simulation.py` with the design run's settings. A gap run is this round's own run in time of a magnet over a rail.
- **FORMULA** is worked out by hand in the derivations file from figures that the book or a run gives.
- **ASSUMED** is a figure I had to choose. Each is listed near the end with what it does.

No launch's thrust or profile is assumed. Each speed, time and acceleration is read from a run of `lsm_simulation.py`.

Four things about the method.

**The launch model has two new settings.** `--sled-kg-per-m` sets the sled's hardware on a meter, and `--sled-extra-t` puts mass under the spacecraft that stays on the sled. With neither, the output is unchanged line for line. I compared the default run, a braking run, and a run with another mass, speed and sled length, before and after.

**The sled under the spacecraft is counted once.** Round 37 took the sled under the craft as the book's 525 kg/m and added the magnets. The 525 already has 170 kg/m for bearing and cryostats. Here the sled is 355 kg/m and the magnets. The widths are 0.3% smaller than round 37's for that reason.

**The new field runs were checked against round 37's.** Round 37's carried magnet, built again by this round's own builder, gives 0.814 MPa where round 37 has 0.812. The new runs at other gaps give 0.74% and 0.44% of pull for a percent of gap, where round 37 has 0.74 and 0.43.

**The craft rests on 124 m in Parts C and D.** That is Chapter 16's figure and the one rounds 33 to 36 use. Parts A and B give 100 m and 200 m beside it.

## Part A. Where the mass is, and the loaded sled

Logs: `partA_where_the_mass_is.txt`, `partA3_length_the_craft_rests_on.txt`, `partA4_loaded_sleds_in_the_launch_model.txt`. The widths and masses are FORMULA X1 worked on round 37's field runs. The launches and the passes in round 35's fine model are SIM.

### What is on the casing and what is on the sled

**On the casing: the rail.** It is a flat strip of thin steel sheets, fixed to the deck on the outside of the casing, and it is the same on every meter of the ring. It carries no current and has no moving part. Its mass is on the ring's budget, and the cable has to carry 8.6 kg for each kilogram of it.

**On the sled: the magnets.** They are iron poles with a superconducting winding in each slot. They are not on the ring's budget. Two thirds of them are in the 140 m under the spacecraft, and the rest is a strip a few centimeters wide along the other 9,860 m.

**What pushes on what.** Above the orbital velocity the spacecraft pulls outward, away from the Earth. It pulls the sled's frame outward under it, and the frame pulls the magnets outward. The magnets sit just outside the rail and pull it toward themselves across the gap, so the rail is pulled outward too. The rail pulls the deck, and the deck pulls the casing outward. Below the orbital velocity all of it is the other way: the spacecraft presses toward the Earth, and a small second set of magnets, hooked under the edge of the center rail, carries the weight.

Round 37's table gave both in one column, and that is how it read as mass on the sled over its whole 10 km. Here they are apart. The craft rests on 100 m, as in Chapter 7.

| Bearing | Rail on each meter of ring, one wide track | The same as 1 m tracks | Rail around the whole ring | Magnets under the spacecraft, 140 m | Magnets along the other 9,860 m | The whole sled | The loaded sled |
|---|---|---|---|---|---|---|---|
| The book's sled, no bearing sized | | | | | | 5,250 t | 10,250 t |
| Gap 20 mm, tape at 77.5 K | 7,700 kg, 13.1 m wide | 8,840 kg, 15 tracks | 342 Mt | 2,109 t, 15.1 t on a meter | 1,047 t, 106 kg on a meter | 6,707 t | 11,707 t |
| Gap 20 mm, tape at 70 K | 5,290 kg, 9.0 m wide | 5,300 kg, 9 tracks | 235 Mt | 1,310 t, 9.4 t on a meter | 650 t, 66 kg on a meter | 5,510 t | 10,510 t |
| Gap 15 mm, tape at 70 K | 3,810 kg, 8.6 m wide | 3,980 kg, 9 tracks | 169 Mt | 982 t, 7.0 t on a meter | 488 t, 50 kg on a meter | 5,020 t | 10,020 t |
| Gap 10 mm, tape at 70 K | 2,560 kg, 8.7 m wide | 2,650 kg, 9 tracks | 114 Mt | 700 t, 5.0 t on a meter | 348 t, 35 kg on a meter | 4,598 t | 9,598 t |

The same with the craft resting on 124 m, as in Chapter 16:

| Bearing | Rail, one wide track | As 1 m tracks | Magnets under the spacecraft, 164 m | The whole sled | The loaded sled |
|---|---|---|---|---|---|
| Gap 20 mm, 77.5 K | 6,220 kg/m, 10.6 m | 6,480 kg/m, 11 tracks | 1,996 t | 6,591 t | 11,591 t |
| Gap 20 mm, 70 K | 4,270 kg/m, 7.3 m | 5,300 kg/m, 9 tracks | 1,239 t | 5,438 t | 10,438 t |
| Gap 15 mm, 70 K | 3,080 kg/m, 7.0 m | 3,090 kg/m, 7 tracks | 929 t | 4,966 t | 9,966 t |
| Gap 10 mm, 70 K | 2,060 kg/m, 7.0 m | 2,650 kg/m, 9 tracks | 663 t | 4,559 t | 9,559 t |

The tracks are counted in odd numbers, a center track and pairs. That is why 7.3 m of wide track becomes 9 tracks.

**The sled is not much heavier, and with a small gap it is lighter.** The book's 525 kg/m allows 170 kg/m for bearing and cryostats along the whole sled, which is 1,700 t. Along 9,860 m the bearing needs 35 to 106 kg/m, not 170. Under the spacecraft it needs 5 to 15 t on a meter. The two nearly cancel. The loaded sled is 9,600 to 11,700 t against the book's 10,250 t. With the tape at 70 K it is within 3% of the book's figure at a 20 mm gap, and lighter than the book's at 15 and 10 mm.

So Paul's worry does not hold as he put it. The bearing does not make the sled a lot heavier over 10 km. The mass that hurts is the rail on the casing, because it is on every meter of the ring.

These figures differ from round 37's by a little. Round 37 counted the sled under the craft as the full 525 kg/m and then added the magnets, which counts the bearing's allowance twice. Here the sled under the craft is 355 kg/m and the magnets. The widths come out 0.3% smaller.

### Why the rail has to be the same all the way around

It could be 7% lighter at the most, and only by tying every fast launch to one release point.

The largest pull that a place on the ring sees is the pull on the sled's last pass there. The design launch covers 4.99 laps. In its last lap the sled goes from 27.8 to 30.0 km/s, and the pull under the spacecraft goes from 0.855 to 1.000 of its final value (SIM, the design launch's own series).

| Place, as a share of a lap behind the release point | Last passed, before the release | Speed then | Pull, as a share of the release pull |
|---|---|---|---|
| At the release point | 0 | 30.00 km/s | 1.000 |
| A tenth of a lap behind | 2.5 min | 29.80 km/s | 0.986 |
| Half a lap behind | 12.6 min | 28.96 km/s | 0.929 |
| Nine tenths of a lap behind | 23.0 min | 28.07 km/s | 0.870 |
| Just ahead of the release point | 25.6 min | 27.84 km/s | 0.855 |

A rail sized place by place for this one launch would be 7.2% lighter as a mean. For that, every 30 km/s launch would have to be released at the same point on the ring. The ring turns with the Earth, so one point faces a given direction in space once a day. A resupply launch is aimed at a direction in space, and seven launches a day are not possible from one point. I would not take the 7%.

The load is above nine tenths of its final value for the last 17.6 minutes and above half for the last 88 minutes. A lap at 30 km/s takes 24.7 minutes. So every meter of the ring sees more than half of the final pull three times over, and more than 85% of it once.

### The length the spacecraft rests on

This is the largest lever there is, and it costs nothing on the ring. The rail and the magnets go down as one over the length.

For the bearing with a 20 mm gap and tape at 70 K:

| Craft rests on | Track width | 1 m tracks | Rail, one wide track | Rail as tracks | Magnets on the sled | Loaded sled | Rail load at the release | Rail load at rest | Casing's kick, 12,000 kg/m | Compensation tracks' pull (rating 574 kN/m) | Casing's planned movement |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 100 m | 9.0 m | 9 | 5,290 kg/m | 5,300 kg/m | 1,960 t | 10,510 t | 7,381 kN/m | 473 kN/m | 2.16 m/s | 385 kN/m | 19.5 mm |
| 124 m | 7.3 m | 9 | 4,270 kg/m | 5,300 kg/m | 1,888 t | 10,438 t | 5,962 kN/m | 382 kN/m | 2.14 m/s | 372 kN/m | 19.1 mm |
| 200 m | 4.5 m | 5 | 2,660 kg/m | 2,950 kg/m | 1,774 t | 10,324 t | 3,716 kN/m | 238 kN/m | 2.10 m/s | 364 kN/m | 18.0 mm |
| 300 m | 3.0 m | 5 | 1,790 kg/m | 2,950 kg/m | 1,712 t | 10,262 t | 2,495 kN/m | 160 kN/m | 2.08 m/s | 360 kN/m | 17.0 mm |
| 500 m | 1.9 m | 3 | 1,090 kg/m | 1,770 kg/m | 1,663 t | 10,213 t | 1,518 kN/m | 97 kN/m | 2.06 m/s | 357 kN/m | 15.1 mm |

The rail with one wide track, for all four bearings:

| Craft rests on | Gap 20 mm, 77.5 K | Gap 20 mm, 70 K | Gap 15 mm, 70 K | Gap 10 mm, 70 K |
|---|---|---|---|---|
| 100 m | 7,700 kg/m | 5,290 kg/m | 3,810 kg/m | 2,560 kg/m |
| 124 m | 6,220 kg/m | 4,270 kg/m | 3,080 kg/m | 2,060 kg/m |
| 200 m | 3,880 kg/m | 2,660 kg/m | 1,920 kg/m | 1,290 kg/m |
| 300 m | 2,600 kg/m | 1,790 kg/m | 1,290 kg/m | 860 kg/m |
| 500 m | 1,580 kg/m | 1,090 kg/m | 780 kg/m | 530 kg/m |

The full tables for the other three bearings, with the tracks, the loads and the fine model's results, are in the log.

**What a longer craft does not change.** The casing's kick stays at 1.9 to 2.4 m/s, and the compensation tracks' pull stays at 330 to 430 kN/m. The reason is that the craft's impulse on a meter of rail is its mass times the outward acceleration over the speed, 20.6 kN s, whatever its length. A longer craft pulls less hard for longer. Chapter 7 already says this of the compensation tracks: the result hardly depends on how the weight is spread, because what has to be matched is the impulse. The kick is above Chapter 7's 1.7 m/s because of the magnets' own weight, as round 37 found. In the fine model the plan holds in every case: the casing's bearing stays within 0.1 mm of its planned gap (SIM).

**What a craft that rests on 200 m or more has to be.** Round 37 found that no frame can spread the craft's pull along the sled. So every meter of the craft has to rest on the meter of sled under it, and a craft that rests on 200 m is a craft 200 m long, or several craft in a row.

| Rests on | Mass on a meter | Cross-section at a mean density of 0.5 t/m3 | At 1.0 t/m3 | At 2.0 t/m3 |
|---|---|---|---|---|
| 100 m | 50 t | 100 m2, 11.3 m round | 50 m2, 8.0 m round | 25 m2, 5.6 m round |
| 124 m | 40 t | 81 m2, 10.1 m round | 40 m2, 7.2 m round | 20 m2, 5.1 m round |
| 200 m | 25 t | 50 m2, 8.0 m round | 25 m2, 5.6 m round | 12 m2, 4.0 m round |
| 300 m | 17 t | 33 m2, 6.5 m round | 17 m2, 4.6 m round | 8 m2, 3.3 m round |
| 500 m | 10 t | 20 m2, 5.0 m round | 10 m2, 3.6 m round | 5 m2, 2.5 m round |

The densities are assumed: 0.5 t/m3 is a tank of liquid methane or a loosely packed hold, 1.0 is water, 2.0 is dense cargo. A 5,000 t craft on 200 m is a cylinder 6 to 8 m across and 200 m long. That is a long, thin craft, and it has to carry 12.6 g across its own length without bending, resting on its cradle the whole way.

The other way is several pieces. Four craft of 1,250 t, each on its own 50 m of sled with its own magnets, load the rail as one craft on 200 m does. They are released together and join up afterward, or go as a convoy. The book says a supply craft is "mostly a power plant, one or more THOR Drives, and the cargo" in a light shell (Section 18.4). Whether such a craft can be 200 m long, or be launched in pieces, is a question for the craft's design, and I cannot answer it from the repository.

### The launch with each loaded sled

`lsm_simulation.py` now has two settings, `--sled-kg-per-m` for the sled along its length and `--sled-extra-t` for the magnets under the spacecraft. With neither, its output is unchanged line for line (three cases compared before and after, the default among them).

Each row is the design launch to 30 km/s, run with the sled that the bearing makes, and then the braking of the empty sled with its magnets still on it (SIM, logs in `runs/round40_logs/md/`).

| Bearing | Craft rests on | Sled along its length | Extra under the craft | Loaded sled | Time | Laps | Energy | Braking time | Braking distance | Energy returned |
|---|---|---|---|---|---|---|---|---|---|---|
| The book | | 525 kg/m | 0 | 10,250 t | 189.7 min | 4.99 | 4,613 TJ | 97.2 min | 113,700 km | 2,360 TJ |
| Gap 20 mm, 77.5 K | 100 m | 461 kg/m | 2,094 t | 11,707 t | 216.7 min | 5.70 | 5,268 TJ | 124.1 min | 145,300 km | 3,014 TJ |
| Gap 20 mm, 77.5 K | 200 m | 461 kg/m | 1,795 t | 11,407 t | 211.1 min | 5.56 | 5,133 TJ | 118.6 min | 138,800 km | 2,880 TJ |
| Gap 20 mm, 70 K | 100 m | 421 kg/m | 1,301 t | 10,510 t | 194.5 min | 5.12 | 4,730 TJ | 102.0 min | 119,400 km | 2,476 TJ |
| Gap 20 mm, 70 K | 124 m | 421 kg/m | 1,229 t | 10,438 t | 193.2 min | 5.08 | 4,697 TJ | 100.7 min | 117,800 km | 2,444 TJ |
| Gap 20 mm, 70 K | 200 m | 421 kg/m | 1,115 t | 10,324 t | 191.1 min | 5.03 | 4,646 TJ | 98.5 min | 115,300 km | 2,393 TJ |
| Gap 15 mm, 70 K | 124 m | 404 kg/m | 921 t | 9,966 t | 184.5 min | 4.85 | 4,485 TJ | 91.9 min | 107,600 km | 2,232 TJ |
| Gap 10 mm, 70 K | 100 m | 390 kg/m | 695 t | 9,598 t | 177.6 min | 4.67 | 4,319 TJ | 85.1 min | 99,600 km | 2,066 TJ |
| Gap 10 mm, 70 K | 200 m | 390 kg/m | 596 t | 9,499 t | 175.8 min | 4.63 | 4,274 TJ | 83.3 min | 97,400 km | 2,022 TJ |

All twenty cases are in the log. The peak power is the motor's 416.5 GW in every one. The motor's thrust and power are its own, so the time goes with the mass: 175 to 217 minutes against the book's 190. With the tape at 70 K the launch is within 5 minutes of the book's at a 20 mm gap, and 5 to 14 minutes shorter at 15 and 10 mm.

The braking of the empty sled takes 82 to 124 minutes against 97. The frame's 13 g limit is not met in any case. The magnets under the spacecraft stay on the sled while it brakes, and at 30 km/s they still pull outward on the rail with their own weight, 0.6 to 1.9 MN on each meter, with no spacecraft above them.

## Part B. A rail with a cap

Log: `partB_a_rail_with_a_cap.txt`. The craft masses are FORMULA X2 on round 37's bearings at their requirement. The outward acceleration at each speed is read from the design launch's series (SIM), and the launches at the end are SIM.

**The plain answer.** Yes, the 5,000 t launch at 30 km/s fits under 5,000 kg on a meter of rail, and with room, provided the tape is held at 70 K. It does not fit with the sled on boiling nitrogen unless the craft rests on 200 m.

| Bearing | Craft on 100 m (Chapter 7) | Craft on 124 m (Chapter 16) | Craft on 200 m |
|---|---|---|---|
| Gap 10 mm, tape at 70 K | Fits: 2,560 kg/m wide, 2,650 kg/m as 9 tracks | Fits: 2,060 kg/m wide, 2,650 kg/m as 9 tracks | Fits: 1,290 kg/m wide, 1,470 kg/m as 5 tracks |
| Gap 15 mm, tape at 70 K | Fits: 3,810 kg/m wide, 3,980 kg/m as 9 tracks | Fits: 3,080 kg/m wide, 3,090 kg/m as 7 tracks | Fits: 1,920 kg/m wide, 2,210 kg/m as 5 tracks |
| Gap 20 mm, tape at 70 K | Does not fit, by 6%: 5,290 kg/m wide | Fits as one wide track of 4,270 kg/m. As 1 m tracks, 7 tracks (4,120 kg/m) launch 4,825 t, and 9 tracks are 5,300 kg/m | Fits: 2,660 kg/m wide, 2,950 kg/m as 5 tracks |
| Gap 20 mm, tape at 77.5 K | Does not fit: 7,700 kg/m | Does not fit: 6,220 kg/m. Under the cap it launches 3,300 t, or 5,000 t at 25.6 km/s | Fits: 3,880 kg/m wide, 4,120 kg/m as 7 tracks |

So the brief's reading of round 37 is confirmed, with two corrections. At a 10 mm gap and 70 K the rail is 2,060 to 2,650 kg/m, as the brief says. At 20 mm and 70 K it "nearly does" only for a craft on 100 m. On Chapter 16's 124 m it does fit, as one wide track or as eight tracks. And a 15 mm gap, which round 37 did not carry through, fits under 4,000 kg/m.

### The whole curve: heaviest craft against release speed

Tracks are 1 m wide and come in odd numbers, a center track and pairs, with the rail and its fixings inside the cap. Speeds are over the casing. Masses are in tonnes. A star means the weight at rest is the limit, not the pull at the release.

**The craft rests on 124 m.**

| Bearing | Cap | Tracks | Rail | 10.5 km/s (0.9 g) | 12 km/s (1.5 g) | 15.8 km/s (3.0 g) | 20 km/s (5.3 g) | 25 km/s (8.6 g) | 30 km/s (12.6 g) | Fastest for 5,000 t |
|---|---|---|---|---|---|---|---|---|---|---|
| 20 mm, 77.5 K | 2,000 | 3 | 1,770 kg/m | 8,420* | 8,340* | 7,210 | 3,960 | 2,260 | 1,390 | 18.2 km/s |
| | 3,000 and 4,000 | 5 | 2,950 kg/m | 8,420* | 8,340* | 8,110* | 6,630 | 3,790 | 2,350 | 22.4 km/s |
| | 5,000 | 7 | 4,120 kg/m | 8,420* | 8,340* | 8,110* | 7,770* | 5,320 | 3,300 | 25.6 km/s |
| 20 mm, 70 K | 2,000 | 3 | 1,770 kg/m | 11,310* | 11,240* | 9,810 | 5,470 | 3,200 | 2,040 | 20.8 km/s |
| | 3,000 and 4,000 | 5 | 2,950 kg/m | 11,310* | 11,240* | 11,020* | 9,150 | 5,360 | 3,430 | 25.7 km/s |
| | 5,000 | 7 | 4,120 kg/m | 11,310* | 11,240* | 11,020* | 10,720* | 7,520 | 4,830 | 29.6 km/s |
| 15 mm, 70 K | 2,000 | 3 | 1,330 kg/m | 11,360* | 11,310* | 9,910 | 5,570 | 3,290 | 2,130 | 20.9 km/s |
| | 3,000 | 5 | 2,210 kg/m | 11,360* | 11,310* | 11,140* | 9,310 | 5,500 | 3,580 | 26.0 km/s |
| | 4,000 | 9 | 3,980 kg/m | 11,360* | 11,310* | 11,140* | 10,900* | 9,940 | 6,470 | 30 km/s or more |
| | 5,000 | 11 | 4,860 kg/m | 11,360* | 11,310* | 11,140* | 10,900* | 10,550* | 7,920 | 30 km/s or more |
| 10 mm, 70 K | 2,000 | 5 | 1,470 kg/m | 10,940* | 10,900* | 10,790* | 9,060 | 5,410 | 3,560 | 25.9 km/s |
| | 3,000 | 9 | 2,650 kg/m | 10,940* | 10,900* | 10,790* | 10,620* | 9,770 | 6,430 | 30 km/s or more |
| | 4,000 | 13 | 3,830 kg/m | 10,940* | 10,900* | 10,790* | 10,620* | 10,370* | 9,310 | 30 km/s or more |
| | 5,000 | 15 | 4,420 kg/m | 10,940* | 10,900* | 10,790* | 10,620* | 10,370* | 10,070* | 30 km/s or more |

**The craft rests on 200 m.**

| Bearing | Cap | Tracks | 15.8 km/s (3.0 g) | 20 km/s | 25 km/s | 30 km/s | Fastest for 5,000 t |
|---|---|---|---|---|---|---|---|
| 20 mm, 77.5 K | 2,000 | 3 | 11,630 | 6,390 | 3,640 | 2,240 | 22.1 km/s |
| | 3,000 and 4,000 | 5 | 13,080* | 10,700 | 6,110 | 3,780 | 27.0 km/s |
| | 5,000 | 7 | 13,080* | 12,540* | 8,580 | 5,330 | 30 km/s or more |
| 20 mm, 70 K | 2,000 | 3 | 15,820 | 8,830 | 5,160 | 3,290 | 25.3 km/s |
| | 3,000 and 4,000 | 5 | 17,780* | 14,760 | 8,640 | 5,540 | 30 km/s or more |
| | 5,000 | 7 | 17,780* | 17,290* | 12,130 | 7,780 | 30 km/s or more |
| 15 mm, 70 K | 2,000 | 3 | 15,980 | 8,980 | 5,300 | 3,430 | 25.6 km/s |
| | 3,000 | 5 | 17,970* | 15,010 | 8,880 | 5,770 | 30 km/s or more |
| 10 mm, 70 K | 2,000 | 5 | 17,400* | 14,620 | 8,720 | 5,730 | 30 km/s or more |
| | 3,000 | 9 | 17,400* | 17,130* | 15,760 | 10,380 | 30 km/s or more |

The log has every cap for every bearing, and the two slowest speeds for 200 m.

Three things to read from these tables.

- **The curve is steep.** The craft that a rail launches goes as one over the outward acceleration. A rail that launches 5,000 t at 30 km/s launches 7,500 t at 25 km/s, and more than 10,000 t at 20 km/s. This is Paul's point: heavier craft for slower launches, lighter craft for the fast ones.
- **A 1 m track at a 20 mm gap is a coarse step.** One track is 590 kg/m, so caps of 3,000 and 4,000 kg/m both give five tracks. A cap is used better by one wide track, or by narrower tracks (Part C item 4). One wide track at the cap of 5,000 kg/m launches 5,860 t at 30 km/s with the 20 mm bearing at 70 K, and 4,010 t on boiling nitrogen.
- **Below about 16 km/s the rail is not the limit.** The weight at rest is. The parked craft is carried by the magnets hooked under the center rail, and I allowed them 0.9 m of its 1 m (assumed). That holds 8,400 to 11,400 t on 124 m.

### What limits a heavy, slow craft before the sled's rail does

The passenger craft that Paul has in mind are heavier and slower. For those the sled's rail has room to spare, and two other things on the ring come first (FORMULA, from the book's own ratings).

| Speed over the casing | Outward | Craft whose impulse on a meter of rail equals the design launch's | Craft, on 124 m, that puts the casing support tracks at their cap of 245.5 kN/m when parked | The same at their rating of 341 kN/m |
|---|---|---|---|---|
| 10.5 km/s | 0.94 g | 23,500 t | 6,160 t | 9,150 t |
| 12 km/s | 1.45 g | 17,400 t | 6,160 t | 9,150 t |
| 15.8 km/s | 3.02 g | 11,000 t | 6,160 t | 9,150 t |
| 20 km/s | 5.25 g | 8,000 t | 6,160 t | 9,150 t |
| 25 km/s | 8.57 g | 6,130 t | 6,160 t | 9,150 t |
| 30 km/s | 12.60 g | 5,000 t | 6,160 t | 9,150 t |

- **The casing's own bearing under a parked craft.** The casing support tracks are built for a parked load of 396 kN/m, which is 5,000 t on 100 m or 6,200 t on 124 m. A craft of more than about 6,000 t on 124 m is over that cap when it stands on the sled, whatever its launch speed. Up to about 9,000 t it is inside the tracks' rating. The magnets under the craft come off these figures, 2 to 8 t on each meter. A longer craft is the way around this as well: the cap is on the load on a meter.
- **The compensation tracks during the pass.** They are sized for the impulse of the design launch, 20.6 kN s on a meter of rail. A craft at the crewed limit of 3 g gives that impulse at 11,000 t, so a crewed craft of twice the design mass is still inside them.

So for a passenger craft at 3 g, the order of the limits is: the parked weight on the casing's support tracks (about 6,000 t on 124 m at the cap), then the weight at rest on the hooked magnets (8,000 to 11,000 t), then the compensation tracks (11,000 t). The sled's rail under a cap of 3,000 kg/m or more holds all of them.

### The launches of the heaviest craft

Each craft of the 5,000 kg/m rows above for 124 m, run in `lsm_simulation.py` with the sled that its bearing makes (SIM, one second steps). The peak power is the motor's 416.5 GW in every row.

| Bearing | Speed | Craft | Loaded sled | Time | Laps | Energy |
|---|---|---|---|---|---|---|
| 20 mm, 70 K | 10.5 km/s | 11,310 t | 15,240 t | 41.2 min | 0.33 | 840 TJ |
| | 15.8 km/s | 11,020 t | 15,420 t | 84.8 min | 1.11 | 1,925 TJ |
| | 20 km/s | 10,720 t | 15,620 t | 132.8 min | 2.27 | 3,125 TJ |
| | 25 km/s | 7,520 t | 12,730 t | 165.5 min | 3.59 | 3,978 TJ |
| | 30 km/s | 4,830 t | 10,220 t | 189.2 min | 4.98 | 4,599 TJ |
| 10 mm, 70 K | 15.8 km/s | 10,790 t | 14,810 t | 81.4 min | 1.07 | 1,848 TJ |
| | 25 km/s | 10,370 t | 15,080 t | 196.2 min | 4.26 | 4,714 TJ |
| | 30 km/s | 10,070 t | 15,290 t | 283.1 min | 7.45 | 6,882 TJ |
| 20 mm, 77.5 K | 15.8 km/s | 8,110 t | 12,660 t | 69.6 min | 0.91 | 1,581 TJ |
| | 30 km/s | 3,300 t | 9,220 t | 170.7 min | 4.49 | 4,149 TJ |

A craft of 11,000 t at the crewed limit takes 85 minutes and 1.1 laps, against 56 minutes and 0.74 laps for the 5,000 t craft. The motor is the same, so the time goes with the mass.

### The ring for each cap

If the rail goes on top of the 12,000 kg/m, the casing is heavier by the cap, and the cable is sized for it by the book's own sizing (FORMULA, `ring_altitude.design`). The deployment days are SIM where a run exists.

| Rail on top of the 12,000 kg/m | Casing | Cable with its plates | Tension | Whole ring | Deployment energy | Deployment |
|---|---|---|---|---|---|---|
| None, the design | 12,000 kg/m | 103,570 kg/m | 683 GN | 5,140 Mt | 19.2 EJ | 368 days (SIM) |
| 2,000 kg/m | 14,000 kg/m | 119,460 kg/m | 800 GN | 5,940 Mt | 22.4 EJ | 429 days (SIM) |
| 3,000 kg/m | 15,000 kg/m | 127,410 kg/m | 858 GN | 6,330 Mt | 24.0 EJ | 460 days (SIM) |
| 4,000 kg/m | 16,000 kg/m | 135,360 kg/m | 917 GN | 6,730 Mt | 25.6 EJ | 491 days (SIM) |
| 5,000 kg/m | 17,000 kg/m | 143,310 kg/m | 975 GN | 7,130 Mt | 27.2 EJ | 522 days (SIM) |
| 8,000 kg/m | 20,000 kg/m | 167,160 kg/m | 1,151 GN | 8,320 Mt | 32.1 EJ | 615 days (SIM) |

Each 1,000 kg/m of rail adds about 400 Mt to the ring, 1.6 EJ to the deployment and a month to its length. A rail of 2,650 kg/m, the 10 mm bearing, is a ring of about 6,200 Mt against 5,140 Mt. A rail at the cap of 5,000 kg/m is 7,130 Mt.

Whether the rail goes on top of the 12,000 kg/m or inside it is Paul's to rule, as round 37 said. Part C item 3 has what the rail is worth to the casing as structure, which is little, and as mass against the kick, which is all of it.

## Part C. Other ways to a lighter rail

Log: `partC_other_ways_to_a_lighter_rail.txt`. New field runs are SIM (`fd_*.json` and `air_*.json` in the logs). The sizing on them is FORMULA, by round 37's rules. Everything in this part is for the 5,000 t craft at 30 km/s, resting on 124 m, as one wide track with its fixings.

The reference is round 37's carried magnet: 4,270 kg/m at a 20 mm gap and 70 K, and 2,060 kg/m at 10 mm.

**What each way is worth, in one table.** The figures are kilograms of rail on a meter of ring.

| Way | Gap 20 mm | Gap 10 mm | What it costs or asks |
|---|---|---|---|
| The reference: iron poles, tape at 70 K | 4,270 | 2,060 | |
| A longer craft: 200 m in place of 124 m | 2,660 | 1,290 | A craft 200 m long, or pieces (Part A) |
| A rail of low-carbon iron sheet in place of silicon steel | 3,730 | 1,810 | A steel that saturates at 2.1 T. Its losses at speed are not checked |
| A rail of cobalt iron sheet | 3,540 | 1,710 | 34 to 70 Mt of cobalt. Not possible |
| Poles wider at the root | 3,790 | No gain | Nothing on the ring |
| Poles of cobalt iron | No gain | 1,950 | 600 t of cobalt on a sled |
| Thinner rail and narrower poles, tape at 70 K (round 37's family N10) | 2,550 | 1,970 | A track 15 to 23 m wide and half again the magnets |
| The same with tape at 50 to 30 K | 2,260 to 2,340 | 1,030 to 1,040 | The same width at 20 mm, 12 m at 10 mm. A colder sled |
| Windings with no iron, tape at 50 K | 1,430 to 2,520 | 1,630 (upper tape figure only) | 17 to 30 m wide. A colder sled. Not a design yet |
| Windings with no iron, tape at 30 K | 830 to 1,430 | 880 to 1,640 | 10 to 17 m wide at 20 mm. A sled at 30 K. Not a design yet |
| The rail counted as deck structure | Saves about 960 of other structure | Saves about 460 | Webs under the rail every 0.4 to 0.9 m |
| Narrower tracks, so less rail is left unused | 4,450 to 4,670 as tracks, against 5,300 | 2,230 to 2,330 against 2,650 | More webs and edges |

Where a cell has two figures for cold tape, the first is with the higher tape figure and the second with the tape as it was measured. The tape figures are explained under item 1.

### 1. Tape on the sled colder than nitrogen

**The plain answer.** With iron poles, colder tape is worth little at a 20 mm gap, because the iron is what limits the magnet and not the tape. Without iron it is worth a great deal: at 30 K a winding with no iron over a thin rail holds the load with a rail of 830 to 1,430 kg/m at a 20 mm gap, a third to a fifth of the reference. This is the largest gain found in this round after the craft's length, and it is the least proven.

**The tape data.** The casing's own tape is measured at 70 K and 77.5 K only. The repository has one set of colder measurements, of a 2019 sample of another grade, at 30, 50, 60 and 70 K (`data/THEVA_ProLine_TPL4420c_Robinson_2019_30K_50K_60K_70K.csv`). At 70 K that sample carries about half of what the casing's tape carries. I give every cold figure two ways:

- **As measured:** the 2019 sample's own figures, at the worst field angle. This is data.
- **Scaled:** those figures times what the casing's tape carries over the 2019 sample at 70 K and the same field, and no more than twice. This is ASSUMED. It supposes that the better tape keeps its gain in the cold. I do not know that it does.

Critical current of a 12 mm tape, in amperes:

| Tape | 1 T | 2 T | 3 T | 5 T | 7 T |
|---|---|---|---|---|---|
| The casing's tape at 77.5 K | 116 | 76 | 53 | 28 | 12 |
| The casing's tape at 70 K | 316 | 220 | 169 | 110 | 75 |
| 2019 sample at 70 K | 188 | 111 | 72 | 33 | 15 |
| 2019 sample at 50 K | 556 | 378 | 288 | 194 | 144 |
| Scaled, 50 K | 936 | 745 | 577 | 388 | 289 |
| 2019 sample at 30 K | 1,065 | 738 | 586 | 431 | 345 |
| Scaled, 30 K | 1,793 | 1,454 | 1,171 | 861 | 691 |

**Iron poles with colder tape.** I tried every plain magnet shape of round 37 with each tape and kept the one with the least rail.

| Tape | Gap | Best shape | Track width | Rail | Magnets under the craft | Against the reference |
|---|---|---|---|---|---|---|
| Casing's tape, 70 K | 20 mm | Narrow poles, thin rail (N10) | 15.2 m | 2,550 kg/m | 11.7 t/m | 0.60 |
| Casing's tape, 70 K | 10 mm | The same | 23.4 m | 1,970 kg/m | 8.5 t/m | 0.95 |
| 50 K, as measured | 20 mm | The same | 13.9 m | 2,340 kg/m | 9.7 t/m | 0.55 |
| 50 K, as measured | 10 mm | Wide poles, thinner rail (T25) | 7.3 m | 1,540 kg/m | 3.8 t/m | 0.75 |
| 30 K, as measured | 20 mm | Narrow poles, thin rail (N10) | 13.6 m | 2,280 kg/m | 8.6 t/m | 0.53 |
| 30 K, as measured | 10 mm | The same | 12.4 m | 1,040 kg/m | 4.3 t/m | 0.51 |
| 30 K, scaled | 20 mm | The same | 13.4 m | 2,260 kg/m | 8.0 t/m | 0.53 |
| 30 K, scaled | 10 mm | The same | 12.3 m | 1,030 kg/m | 3.9 t/m | 0.50 |

Two things are mixed in this table, and they should be kept apart.

- **The thin-rail shape is the gain, not the cold.** The shape with narrow poles and a rail one gap thick has 40% less rail than the carried magnet at 70 K already. It pays for that with a track twice as wide and magnets half again as heavy, because the thin rail saturates at a lower pole field. Round 37 listed it as "the least rail found" and did not carry it.
- **What the cold adds** is 10% at a 20 mm gap, from 2,550 to about 2,270 kg/m. At a 10 mm gap it adds more, because there the slot is too small for the 70 K tape: the cold halves the track's width and takes the rail from 1,970 to 1,040 kg/m.

**Windings with no iron.** Round 37 looked at these on a coarse grid and found that tape at nitrogen temperature cannot carry the current. Here they are run properly: sixteen arrangements at six currents each, on the same grid as the iron-pole runs and with the same saturating solve.

The arrangement: on the sled, flat windings side by side across the track, their currents alternating in sign, in a cryostat with a 10 mm wall (assumed). On the casing, a rail of steel sheets only 10 mm thick, driven far into saturation. The pull is the saturated steel being drawn into the stronger field near the windings.

Sized by round 37's rules, for the lightest rail in each case:

| Tape | Gap | Coil pitch | Rail thickness | Pull on the track | Track width | Rail | Magnets under the craft | Largest field in the winding | Current density in the winding |
|---|---|---|---|---|---|---|---|---|---|
| Casing's tape at 77.5 K | 20 and 10 mm | Nothing meets the rules | | | | | | | |
| Casing's tape at 70 K | 20 mm | 160 mm | 10 mm | 0.13 MPa | 48.6 m | 4,090 kg/m | 11.9 t/m | 1.6 T | 65 A/mm2 |
| 50 K, as measured | 20 mm | 160 mm | 10 mm | 0.20 MPa | 29.9 m | 2,520 kg/m | 7.2 t/m | 2.2 T | 91 A/mm2 |
| 50 K, scaled | 20 mm | 120 mm | 10 mm | 0.33 MPa | 17.0 m | 1,430 kg/m | 4.1 t/m | 3.1 T | 146 A/mm2 |
| 30 K, as measured | 20 mm | 160 mm | 10 mm | 0.33 MPa | 16.9 m | 1,430 kg/m | 4.1 t/m | 3.4 T | 141 A/mm2 |
| 30 K, scaled | 20 mm | 120 mm | 10 mm | 0.54 MPa | 9.9 m | 830 kg/m | 2.4 t/m | 4.9 T | 229 A/mm2 |
| 30 K, as measured | 10 mm | 60 mm | 7.5 mm | 0.21 MPa | 25.9 m | 1,640 kg/m | 3.1 t/m | 2.0 T | 188 A/mm2 |
| 30 K, scaled | 10 mm | 60 mm | 7.5 mm | 0.38 MPa | 14.0 m | 880 kg/m | 1.7 t/m | 3.1 T | 292 A/mm2 |

What this says:

- **At nitrogen temperature it does not work**, as round 37 found. At 70 K the track would be 49 m wide.
- **At 30 K it works on the measured tape figures**: 1,430 kg/m of rail at a 20 mm gap, a third of the reference, with a track 17 m wide and magnets of 4 t on a meter in place of 7.6. With the scaled tape figure it is 830 kg/m and 10 m wide.
- **The gap matters much less.** With iron poles the rail goes with the gap. Here the rail is about as heavy at 20 mm as at 10 mm, because the rail's thickness is set by the coil pitch and the current, not by the gap. So this kind of magnet is the one that could afford a large gap.
- **The pull is less sensitive to the gap.** In the runs at four clearances, the pull changes by about 0.4% for a 1% change of the gap with the current held, against 0.74% for the iron poles.

What is not shown, and it is a long list. I have marked this option "not a design yet" for these reasons.

- The windings are limited by the room for tape in every row (the tape fills half of the winding). A deeper winding was run once and gave less pull for the same current, so the best depth is not found.
- The forces inside the windings are not checked. The field's pressure is up to 9 MPa.
- The magnets that carry the weight at rest are not sized. They would be the same kind of winding under the rail's edge.
- What a sled at 30 K carries to stay there is not sized. Nitrogen freezes at 63 K, so it would be another cryogen or a refrigerator, and the sled's 50 t of nitrogen and its 1.3 t for a launch would not apply.
- What happens when a tape goes normal in a winding at 150 to 230 A/mm2 is not looked at.
- The control of the gap (Part D) was designed for the iron-pole magnet. A winding with no iron has no pole tips to put a copper winding on.
- A rail of sheets only 10 mm thick, pulled with 0.3 to 0.5 MPa, needs webs under it every 0.2 m or so (item 3's formula), or a backing plate that is not magnetic.

It is a speculative option. The field runs and the measured tape figures behind the 1,430 kg/m are real, and the rest is open.

### 2. Cobalt iron poles, shaped poles, and a rail of a better steel

Each is a new field run of the carried magnet with one thing changed, then sized with the casing's tape at 70 K. The first new run is round 37's own magnet through this round's builder, as a check: it gives 4,262 against 4,272 kg/m.

| Change | Rail at 20 mm | Rail at 10 mm | Track width at 20 mm | Magnets at 20 mm |
|---|---|---|---|---|
| The reference | 4,270 kg/m | 2,060 kg/m | 7.3 m | 7.6 t/m |
| Rail of low-carbon iron sheet (2.1 T, assumed), 14% thinner | 3,730 kg/m | 1,810 kg/m | 7.2 m | 7.5 t/m |
| Rail of cobalt iron sheet (2.3 T, assumed), 21% thinner | 3,540 kg/m | 1,710 kg/m | 7.2 m | 7.5 t/m |
| Poles and yoke of cobalt iron (round 37's run) | 4,300 kg/m | 1,950 kg/m | 10.2 m | 9.2 t/m |
| Poles, yoke and rail of cobalt iron | 4,380 kg/m | 2,010 kg/m | 8.9 m | 7.9 t/m |
| Poles wider at the root: 6.5 gaps under a 5 gap face | 3,790 kg/m | 2,430 kg/m | 6.4 m | 7.1 t/m |
| Pole shoes: a 6.5 gap face on a 5 gap pole | 4,220 kg/m | 2,890 kg/m | 7.2 m | 7.7 t/m |
| A wider root and a deeper slot | 4,260 kg/m | 3,360 kg/m | 7.2 m | 9.1 t/m |

- **A rail of a better steel is worth 13 to 17%.** The rail only has to close the flux from one pole to the next, so a steel that saturates higher can be thinner in proportion, and the pull does not change (0.816 MPa against 0.812). The repository's 1.8 T for electrical steel is a working figure. Low-carbon iron saturates near 2.1 T and cobalt iron near 2.3 T; both figures are assumed here, not measured.
- **Cobalt iron for the rail is not possible.** A cobalt iron rail is 49% cobalt, which is 70 Mt of cobalt around the ring at a 20 mm gap and 34 Mt at 10 mm. The world mined 238,000 t of cobalt in 2023 (U.S. Geological Survey, Minerals Yearbook 2023, cobalt chapter). Low-carbon iron has no such problem, but its losses in a field that changes in under a millisecond are higher than silicon steel's, and round 37's loss figures would have to be worked again for it. I have not done that.
- **Cobalt iron poles do nothing for the rail.** They carry more flux, and the rail then has to be thicker to take it. Round 37 found the same.
- **Poles that are wider at the root are worth 11% at a 20 mm gap.** They saturate later, so the pull at the same current is 0.908 MPa against 0.812. At 10 mm they are worse, because the wider root takes room from a slot that is already full of tape.
- **Pole shoes do not help.**

The better steel and the wider root were not run together. If their gains multiply, the rail at 20 mm and 70 K would be about 3,300 kg/m.

### 3. The rail as part of the casing's structure

**The plain answer.** The rail can be its own deck plate across the track, and that saves about a fifth of its own mass in other structure. Along the ring it carries nothing. As mass, all of it counts for the casing.

FORMULA X4. The rail is a stack of thin sheets that stand across the track, like the slices of a loaf.

- **Along the ring** the stack is a pile of separate sheets. It cannot carry the motor's push or any pull along the casing.
- **Across the track** each sheet is a beam as deep as the rail is thick. The rail therefore spans from one web of the deck to the next by itself, and needs no plate under it.

| Bearing | Rail thickness | Pull on the rail | Webs every 1.2 m: stress, sag | Webs every 0.6 m: stress, sag | Web spacing for a sag of 5% of the gap | A carbon fiber deck plate that would do the same |
|---|---|---|---|---|---|---|
| Gap 20 mm, 77.5 K | 70 mm | 0.62 MPa | 136 MPa, 3.1 mm | 34 MPa, 0.19 mm | 0.91 m | 1,390 kg/m |
| Gap 20 mm, 70 K | 70 mm | 0.82 MPa | 181 MPa, 4.1 mm | 45 MPa, 0.26 mm | 0.84 m | 960 kg/m |
| Gap 15 mm, 70 K | 52 mm | 0.82 MPa | 322 MPa, 9.7 mm | 81 MPa, 0.61 mm | 0.63 m | 690 kg/m |
| Gap 10 mm, 70 K | 35 mm | 0.79 MPa | 695 MPa, 31 mm | 174 MPa, 2.0 mm | 0.43 m | 460 kg/m |

The sag is how far the rail bows toward the magnets under the full pull. It comes out of the gap, so I asked for no more than 5% of the gap (assumed). That takes webs every 0.4 to 0.9 m, closer than one to a 1 m track. The first frequency of the rail between such webs is 220 to 440 Hz, well above the 120 Hz of a pull that lasts 4.1 ms, so the rail takes the pull as a steady load.

**What the deck under the mass driver has to be in any case.** Three things, none of them heavy by themselves:

- Webs under the rail every 0.4 to 0.9 m, and a taller web under the center rail so that the hooked magnets can reach its underside.
- Ties from those webs into the casing that carry the whole pull, 6.0 MN on each meter of ring. Round 37 has them at 10 kg/m in CNT or 185 kg/m in carbon fiber for ties 10 m long.
- A surface for the rail that is flat to what Part D asks.

**As mass.** The casing's kick from the passing spacecraft goes with one over the casing's mass, and every kilogram of rail counts there. Table 16.1 lists "mass driver rails and stator" among the items that have to fit in about 9,000 kg/m. The stator's tape is 31.7 kg/m (Table 9.5). So the rail is by far the larger part of that item, and with it the item is 2,100 to 6,200 kg/m of the 9,000.

I cannot say what the rest of the 9,000 kg/m needs. The book has not weighed the shell, and neither has the repository.

### 4. Fewer, wider tracks against more, narrower ones

A wider track wastes more rail, because the last pair is not fully used. A narrower track wastes less and launches less by itself. FORMULA X2, the craft on 124 m, an odd number of tracks.

For the 20 mm bearing at 70 K, which needs 7.25 m of track:

| Track width | Tracks | Rail | Rail not used | Center track alone at 10.5 km/s | At 15.8 km/s | At 30 km/s | Center and one pair at 30 km/s |
|---|---|---|---|---|---|---|---|
| 0.36 m (one pole pair) | 21 | 4,450 kg/m | 180 kg/m | 3,870 t | 1,140 t | 210 t | 710 t |
| 0.72 m | 11 | 4,670 kg/m | 390 kg/m | 7,780 t | 2,320 t | 460 t | 1,460 t |
| 1.0 m | 9 | 5,300 kg/m | 1,030 kg/m | 10,820 t | 3,240 t | 650 t | 2,040 t |
| 1.44 m | 7 | 5,940 kg/m | 1,670 kg/m | 15,610 t | 4,690 t | 960 t | 2,960 t |
| 2.0 m | 5 | 5,890 kg/m | 1,620 kg/m | 21,690 t | 6,520 t | 1,350 t | 4,130 t |
| 3.0 m | 3 | 5,300 kg/m | 1,030 kg/m | 32,560 t | 9,810 t | 2,040 t | 6,220 t |

For the 10 mm bearing at 70 K, which needs 7.01 m:

| Track width | Tracks | Rail | Rail not used | Center alone at 15.8 km/s | At 30 km/s |
|---|---|---|---|---|---|
| 0.36 m | 21 | 2,230 kg/m | 160 kg/m | 1,110 t | 220 t |
| 0.72 m | 11 | 2,330 kg/m | 270 kg/m | 2,270 t | 470 t |
| 1.0 m | 9 | 2,650 kg/m | 590 kg/m | 3,170 t | 680 t |
| 1.44 m | 5 | 2,120 kg/m | 60 kg/m | 4,580 t | 990 t |
| 2.0 m | 5 | 2,950 kg/m | 880 kg/m | 6,380 t | 1,400 t |
| 3.0 m | 3 | 2,650 kg/m | 590 kg/m | 9,600 t | 2,120 t |

The masses at 10.5 km/s take the hooked magnets as nine tenths of the center track's width. The casing's support tracks limit a parked craft to about 6,200 t on 124 m before that (Part B).

- **The width that wastes least is the one that divides the needed width into a whole odd number.** For the 20 mm bearing, 0.72 m tracks (eleven of them) cost 400 kg/m over one wide track, and 1 m tracks cost 1,030 kg/m. For the 10 mm bearing, 1.44 m tracks (five) cost only 60 kg/m.
- **The center track alone launches the lighter missions in every case.** A center track of 1 m launches the 5,000 t craft to the Moon and to Mars, 3,200 t at the crewed limit, and 650 t at 30 km/s. This is as round 37 found, and it is Paul's point that each track can be used by itself.
- **A center track of 1.44 to 2 m launches the full 5,000 t at the crewed limit by itself.** That is a useful size: every crewed launch then needs the center track only.

### 5. Anything else the sizing points to

For the carried magnet at a 20 mm gap and 70 K, the craft on 124 m, one wide track of 4,270 kg/m (FORMULA):

| Change | Rail | Share of the reference |
|---|---|---|
| The craft resting on 200 m | 2,660 kg/m | 0.62 |
| The craft resting on 300 m | 1,790 kg/m | 0.42 |
| The gap 15 mm | 3,080 kg/m | 0.72 |
| The gap 10 mm | 2,060 kg/m | 0.48 |
| The release at 25 km/s over the casing (8.6 g) | 2,750 kg/m | 0.64 |
| The release at 20 km/s (5.3 g) | 1,620 kg/m | 0.38 |
| A craft of 3,000 t on the same 124 m | 2,580 kg/m | 0.60 |
| A craft of 2,000 t | 1,730 kg/m | 0.41 |
| A craft of 1,000 t | 880 kg/m | 0.21 |
| No margin: the rail loaded to the bearing's rating, not its requirement | 3,230 kg/m | 0.76 |
| The tape rated at the mean field of its slot, not the worst | 4,230 kg/m | 0.99 |
| Magnets half as heavy, if that could be had | 3,910 kg/m | 0.92 |
| Round 37's thin-rail shape (N10), 15 m wide | 2,550 kg/m | 0.60 |

The order of the levers is plain from this table. The rail goes with the load on a meter of track, so it goes down with the craft's length, with the craft's mass, and with the square of the release speed. It goes with the gap. Everything about the magnet itself is worth a quarter at the most, short of taking the iron out.

**Electrodynamic suspension stays ruled out** (Section 7.4 and Section 10.1), and nothing here brings it back.

**Not evaluated:** permanent magnets on the sled in place of the superconducting windings. Their field is lower than the 1.7 T of these poles, so I would expect a wider track and no lighter rail, but I have not run it.

## Part D. The control of the gap at 30 km/s

Log: `partD_gap_control.txt`. The magnet's behavior is SIM (the carried magnet over a rail at nine gaps and seven currents, `fd_W35*_R40.json`). The runs in time are SIM (`sim_*.json`). The model that joins them is FORMULA X5 to X8.

**The plain answer.** A control was designed and run, and it holds the gap at 10, 15 and 20 mm at 30 km/s and 12.6 g. It does so only while everything that moves the gap, added up, stays inside one tenth of the gap. That tenth is the rating of a copper winding on the pole tips, and it is a choice of how much copper to carry. So the control asks the rail to be flat to about 1 mm at a 10 mm gap and 2 mm at a 20 mm gap, over every length from a joint up to about 20 km. The 20 mm gap has the most margin in every test, and the 10 mm gap the least.

This is one design, run in a model of one magnet unit. It is not a proof that the bearing can be built.

### What the magnet does when its gap changes

Round 37 measured how fast the pull changes with the gap in two cases. The new field runs repeat those two and add a third.

| Gap, as a share of the design gap | Pull with the current held | Pull with the winding's own flux held | Pull with the flux that reaches the rail held |
|---|---|---|---|
| 0.50 | 1.40 | 1.22 | 1.04 |
| 0.75 | 1.19 | 1.11 | 1.01 |
| 0.875 | 1.10 | 1.05 | 1.005 |
| 1.00 | 1.00 | 1.00 | 1.00 |
| 1.125 | 0.91 | 0.95 | 0.997 |
| 1.25 | 0.83 | 0.89 | 0.995 |
| 1.50 | 0.68 | 0.79 | 0.993 |
| 2.00 | 0.45 | 0.61 | 0.998 |

For a 1% change of the gap the pull changes by 0.74% with the current held and by 0.44% with the winding's flux held. Round 37 had 0.74 and 0.43, so the new runs agree with the old.

The third column is the finding. **If the flux that reaches the rail is held, the pull changes by only 0.03% for a 1% change of the gap.** The pull is set by how much flux crosses into the rail, and the pattern of that flux at the rail hardly changes as the gap opens and closes. A magnet whose flux at the rail is held is almost indifferent to its gap.

The superconducting winding in the slot cannot hold that flux by itself. When the gap opens, some of the flux that it holds stops crossing the gap and leaks from pole to pole across the slot. That leak is why its 0.44% is not zero.

### The design

**On the sled, on each pole of each magnet under the spacecraft: a copper winding around the pole's tip, right at the gap, with its own amplifier.** It links the flux that goes from that pole to the rail, and nothing else. The superconducting winding in the slot is left closed on itself and is not steered.

What pushes on what:

- A winding that is fed with a voltage holds the flux through it. If the gap opens, the flux tries to fall, and that drives a current in the tip winding that keeps the flux up. The current follows the gap at once, with no sensor and no computer in between. The pull stays what it was.
- The current the tip winding needs is the gap's own ampere-turns: the field at the pole face times the change of gap, over mu_0. That is 1,400 A for each millimeter, at every gap.
- Copper has resistance, so a tip winding left to itself loses the flux in 14 to 28 ms. The amplifier makes up nine tenths of the copper's resistive voltage from the winding's own measured current, which is a local and immediate correction (assumed share). That stretches the 14 to 28 ms tenfold.
- The amplifier also changes the flux when the control asks for a different pull.
- The main winding's own supply slowly takes any steady current off the tip winding, in about half a second, so that the tip winding is free for the fast work (assumed).

**The sensors** on each magnet unit: the gap, the flux at the pole face, and an accelerometer. I took all three as 1 ms late and the control as acting every 0.1 ms, which is the class of the casing's own regulator.

**The law.** The pull wanted is the load, plus three corrections:

- A spring on the gap error, at 4 Hz for a 20 mm gap, 4.6 Hz for 15 mm and 5.7 Hz for 10 mm.
- A damper on the magnet's own motion toward and away from the casing, taken from its accelerometer. It is not taken from the rate of change of the gap. A damper on the gap would pass every wave of the rail to the spacecraft as a force.
- A slow integral of the gap error.

The flux that gives that pull at the measured gap is read from the field runs' table, and the amplifier steers the tip winding's flux to it.

**What the law does.** Below about 4 Hz the magnet follows the rail. At 30 km/s that is waves longer than about 7.5 km. Above it the magnet does not follow. It rides straight on, the gap takes the whole wave, the flux stays, and the pull stays. That is what round 37 said was needed: the magnets must not follow the rail's short waves, and the gap has to take them up.

The spring cannot be made much softer. It has to be stiffer than what is left of the magnet's own pull toward the rail, which asks for at least 2.7 Hz at 20 mm and 3.8 Hz at 10 mm.

**The steering winding, sized for one tenth of the gap** (copper at 5 A/mm2, assumed):

| Bearing | Ampere-turns across the gap | Winding's rating | Copper on a pole | Copper on each m2 of track | Share of round 37's slot that the copper would take | Share the tape already takes |
|---|---|---|---|---|---|---|
| Gap 20 mm, 70 K | 28,060 A | 2,810 A | 561 mm2 | 56 kg | 0.28 | 0.26 |
| Gap 15 mm, 70 K | 21,050 A | 2,110 A | 421 mm2 | 56 kg | 0.37 | 0.35 |
| Gap 10 mm, 70 K | 14,030 A | 1,400 A | 281 mm2 | 56 kg | 0.56 | 0.49 |

The copper for one millimeter of gap is the same at every gap, 281 mm2 on a pole. So a tenth of a 20 mm gap costs twice the copper of a tenth of a 10 mm gap, and buys twice the millimeters.

The copper does not fit in the slot as round 37 sized it at a 10 mm gap, where the tape and the copper together would be over the slot's area before any cryostat. The poles have to be longer by about 14 mm at the tip to make room. I have not made a field run of the longer pole. The copper adds 56 kg to each square meter of magnet, 6 to 10% of the magnets' mass, about 70 t under the spacecraft.

### How fast a magnet left to itself runs away

The time in which a gap error grows by e, at 12.6 g (FORMULA X5 on the SIM figures). "Magnets alone" is the case where the spacecraft hangs on a soft tie, so that only the magnets' own 16% of the mass moves with them.

| Bearing | Current held | Winding's flux held | Tip winding, shorted | Tip winding with nine tenths of its resistance made up | Flux at the rail held exactly |
|---|---|---|---|---|---|
| Gap 20 mm, craft tied rigidly | 14.7 ms | 19.3 ms | 26 ms | 43 ms | 69 ms |
| Gap 15 mm | 12.8 ms | 16.7 ms | 22 ms | 36 ms | 60 ms |
| Gap 10 mm | 10.4 ms | 13.6 ms | 17 ms | 28 ms | 49 ms |
| Gap 20 mm, magnets alone | 5.8 ms | 7.6 ms | 12 ms | 20 ms | 27 ms |
| Gap 15 mm, magnets alone | 4.5 ms | 5.8 ms | 10 ms | 15 ms | 21 ms |
| Gap 10 mm, magnets alone | 3.1 ms | 4.1 ms | 7 ms | 11 ms | 15 ms |

Round 37 had 14.7 and 19.4 ms at 20 mm, which the first two columns repeat. The tip winding makes the runaway two to three times slower. It does not remove it. The control still has to act within a few milliseconds, and the runs below find how many.

### The runs in time

One magnet unit 2 m long (assumed), at 30 km/s and 12.6 g, over a rail with waves. The waves are 5% of the gap. For the 20 mm bearing:

| Wavelength | Passes at | Gap's swing over the wave | Pull's swing, % of the load for each % of gap in the wave | Winding's current over its rating | Amplifier's peak, on each m2 of track |
|---|---|---|---|---|---|
| 10 m | 3,000 Hz | 0.94 | 0.036 | 0.47 | 1.9 kW |
| 100 m | 300 Hz | 1.00 | 0.056 | 0.48 | 0.9 kW |
| 300 m | 100 Hz | 1.00 | 0.085 | 0.48 | 2.5 kW |
| 1 km | 30 Hz | 1.01 | 0.109 | 0.65 | 2.1 kW |
| 3 km | 10 Hz | 1.14 | 0.098 | 0.73 | 1.4 kW |
| 5 km | 6 Hz | 1.21 | 0.076 | 0.73 | 1.4 kW |
| 7 km | 4.3 Hz | 1.20 | 0.058 | 0.70 | 1.3 kW |
| 10 km | 3 Hz | 1.11 | 0.039 | 0.63 | 1.0 kW |
| 20 km | 1.5 Hz | 0.77 | 0.014 | 0.42 | 0.5 kW |
| 30 km | 1 Hz | 0.55 | 0.007 | 0.29 | 0.2 kW |
| 100 km | 0.3 Hz | 0.14 | 0.001 | 0.05 | 0.01 kW |

The other two gaps give the same figures to within a few percent, and they are in the log.

Reading it:

- **Short waves go into the gap and nowhere else.** Below 1 km the gap swings by the wave's own height, and the pull on the spacecraft changes by less than a tenth of a percent for each percent of gap. A wave of 1 mm on a 20 mm gap changes the pull by half a percent at the most.
- **The gap swings by a fifth more than the wave near 5 km**, where the spring is.
- **Long waves are followed.** At 100 km the gap sees a seventh of the wave.
- **The winding is what runs out.** A wave of 5% of the gap takes half to three quarters of its rating.

### What it asks of the rail and of the casing

The largest wave that keeps the winding inside its rating, each wavelength taken alone and then run at that height to check it (SIM). In every row the gap's swing is under 10% of the gap and the pull's swing under 1% of the load, so the winding is the limit in every row.

| Wavelength | Gap 20 mm | Gap 15 mm | Gap 10 mm |
|---|---|---|---|
| 10 m to 300 m | 1.9 to 2.0 mm | 1.4 to 1.5 mm | 1.0 mm |
| 1 km | 1.5 mm | 1.1 mm | 0.7 mm |
| 3 km | 1.3 mm | 1.0 mm | 0.6 mm |
| 5 km | 1.3 mm | 1.0 mm | 0.7 mm |
| 10 km | 1.5 mm | 1.2 mm | 0.9 mm |
| 20 km | 2.3 mm | 1.9 mm | 1.4 mm |
| 30 km | 3.3 mm | 2.8 mm | 2.2 mm |
| 100 km | 19 mm | 17 mm | 15 mm |

These are for one wave alone. A real rail has all of them at once, and they add. So the rail and the casing under it have to be flat to well inside these figures: something like half a millimeter at a 10 mm gap and one millimeter at a 20 mm gap, over lengths up to 20 km, and a few millimeters over 30 km. Round 37's estimate was a quarter of the gap, 2.5 to 5 mm. The control asks for less than half of that, because the copper runs out before the gap does.

Twice the copper would allow twice the wave, up to the quarter of the gap where the gap itself becomes the limit.

**Of the casing's control** it asks the same thing over the lengths that the casing sets. Over 30 to 100 km the casing may be off its line by 3 to 20 mm. Over longer lengths the slow integral in the law takes over, and what is allowed grows with the square of the length: about a meter over 1,000 km, and hundreds of meters around the whole ring (FORMULA X7, not run). The 30 m by which the casing leaves its circle in the heaviest launch is once or twice around the ring, so it is well inside that. Round 39 is to say how far the casing is from its planned height near a sled, and that figure can be laid beside this table.

**Joints.** A step in the rail passes a 2 m magnet unit in 67 microseconds (SIM):

| Step | Gap 20 mm | Gap 15 mm | Gap 10 mm |
|---|---|---|---|
| 1% of the gap | 0.2 mm, held, pull 0.1% | 0.15 mm, held | 0.1 mm, held |
| 5% | 1.0 mm, held, pull 0.4% | 0.75 mm, held | 0.5 mm, held |
| 8% | 1.6 mm, held, pull 0.6% | 1.2 mm, held | 0.8 mm, held |
| 10% and more | 2.0 mm, NOT HELD | 1.5 mm, NOT HELD | 1.0 mm, NOT HELD |

A step inside the winding's rating is taken by the winding, the pull hardly changes, and the magnet settles onto the new height in about a quarter of a second. A step of the rating or more is not held by this winding. At its rating the winding can no longer keep the flux. The pull then changes with the gap as it does for a magnet left to itself, and a 4 Hz spring is far too soft to catch that. This is the arrangement of this report with its winding rated at a tenth of the gap. It is not being ruled out. It says how the winding has to be rated: for everything that moves the gap, added up.

**The casing's own movement under the spacecraft.** The craft pulls the rail outward while it passes, so the rail under the craft's tail has already moved. This shape travels with the sled, so each magnet unit sees a steady height of its own (FORMULA).

| Bearing | Craft on 124 m | Craft on 200 m |
|---|---|---|
| Gap 20 mm | 4.2 mm at the tail, 21% of the gap | 6.9 mm, 34% |
| Gap 15 mm | 4.1 mm, 27% | 6.6 mm, 44% |
| Gap 10 mm | 3.9 mm, 39% | 6.4 mm, 64% |

A craft held rigidly to all of its magnets would have half of that as a gap error at each end, which is most or all of the winding's rating. So each magnet unit has to find its own height. The cradle between the craft and its magnets needs a few millimeters of slow travel, or it is set to the planned slope before the launch. The plan is known, so this is a setting and not a control problem. It is worse for a longer craft, which is the one cost of length that this round found.

Behind the craft the casing goes on moving by plan to 17 to 22 mm (Part A). The bare sled's own magnets follow that as a steady dip about 2 km long.

### The margin

The same control over a rail that has waves of 3% of the gap at 300 m and 2% at 8 km at once, and a step of 1%. One thing is made worse in each row. The three figures are the gap's largest swing in percent, the pull's in percent of the load, and the winding's largest current over its rating. "NOT HELD" means that the gap left 45% of itself with the arrangement of that row. The first row is the design. Every other row is a test of it, and none of them is a design that is being proposed or ruled out.

| Test | Gap 20 mm | Gap 15 mm | Gap 10 mm |
|---|---|---|---|
| As designed, sensors 1 ms late | 5.4, 0.4, 0.57 | 5.4, 0.4, 0.56 | 5.3, 0.3, 0.55 |
| Sensors 3 ms late | 5.4, 0.5, 0.54 | 5.4, 0.5, 0.53 | 5.3, 0.4, 0.52 |
| Sensors 10 ms late, gain as designed | NOT HELD | NOT HELD | NOT HELD |
| Sensors 10 ms late, the flux gain lowered tenfold to suit | 8.0, 0.3, 0.91 | 8.6, 0.3, 0.96 | NOT HELD |
| Sensors 20 ms late, the gain lowered to suit | NOT HELD | NOT HELD | NOT HELD |
| The control acting every 5 ms | 5.4, 0.4, 0.59 | 5.4, 0.4, 0.58 | 5.3, 0.3, 0.56 |
| The amplifier makes up half of the resistance, not nine tenths | 5.6, 0.3, 0.58 | 5.6, 0.3, 0.58 | 5.8, 0.3, 0.59 |
| No make-up of the resistance | 5.6, 0.3, 0.58 | 5.8, 0.3, 0.60 | NOT HELD |
| The amplifier off, the tip winding shorted | NOT HELD | NOT HELD | NOT HELD |
| The craft on a tie of 20 Hz | 5.4, 0.5, 0.56 | 5.4, 0.6, 0.53 | 6.7, 2.8, 1.00 |
| The craft on a tie of 5 Hz | 5.7, 0.5, 0.61 | 5.7, 0.6, 0.60 | 5.6, 0.7, 0.54 |
| The craft on a tie of 5 Hz and sensors 10 ms late | NOT HELD | NOT HELD | NOT HELD |
| The load rising by 1% a second, a hundred times the launch's own rate | 13.1, 0.4, 0.76 | 12.0, 0.3, 0.73 | 10.7, 0.3, 0.70 |
| The gap 8% off at the start | 5.4, 0.4, 0.58 | 5.4, 0.4, 0.57 | 5.3, 0.3, 0.55 |
| The gap 20% off at the start | NOT HELD | NOT HELD | NOT HELD |
| The main winding not trimmed | 5.4, 0.4, 0.56 | 5.4, 0.4, 0.55 | 5.3, 0.3, 0.54 |

What the table says, for each gap:

- **20 mm.** It holds with sensors three times as late as designed, and still holds at ten times as late if the gain is lowered, with the winding then near its rating. It holds with no make-up of the copper's resistance, and with the craft on a soft tie.
- **15 mm.** The same, a little closer to the winding's rating in each case.
- **10 mm.** It holds as designed and with sensors 3 ms late. It does not hold with sensors 10 ms late, nor without the make-up of the resistance, and with the craft on a 20 Hz tie the winding reaches its rating.

So the control has to act within about 3 ms, and at 20 and 15 mm there is a factor of three beyond that. Round 37 asked for 1.6 ms at 10 mm and 2.2 ms at 20 mm with no tip winding. The tip winding buys a factor of about two in time. It does not make the problem slow.

In every row that holds, the spacecraft feels less than 1% of its load as a swing, except in the 20 Hz row at 10 mm.

### The power, the heat, and the nitrogen

For the craft on 124 m.

| Bearing | Copper under the spacecraft | Copper's heat with every winding at its rating all the time | Copper's heat over waves of 5% of the gap | In the last 17.6 minutes | That warms the magnets by | Amplifiers' peak power, all together |
|---|---|---|---|---|---|---|
| Gap 20 mm | 71 t | 3.4 MW | 0.42 MW | 0.45 GJ | 0.8 K | 3.1 MW |
| Gap 15 mm | 68 t | 3.3 MW | 0.41 MW | 0.43 GJ | 1.0 K | 2.4 MW |
| Gap 10 mm | 68 t | 3.3 MW | 0.41 MW | 0.43 GJ | 1.5 K | 2.0 MW |

- **The steering takes a few megawatts at the most**, against the motor's 416 GW. Round 37's estimate was 3 to 3.5 MW of heat for a copper winding at full swing, and that stands. Round 37's other figure, a reactive power of 1.5 to 3.3 GW, was for swinging the pull by a tenth a hundred times a second. This control does not do that. It holds the pull steady and lets the gap swing, and holding the flux through a changing gap takes current but almost no power, because the work the gap does goes into and out of the field in the gap itself.
- **The copper is on the pole tips, outside the cryostats.** Its heat goes into the iron of the magnets and warms them by about a degree in a launch. It adds nothing to the nitrogen.
- **What reaches the cold** is the tape's own loss when the flux is changed, which happens only when the control changes the pull (FORMULA X8, an estimate). For a pull that swings by 1% at 4 Hz for the last 17.6 minutes it is 2 kW and 0.01 t of nitrogen. In the runs the pull swings by 0.3 to 0.8%. So the steering adds about 0.01 t to the 1.3 t of a launch and the 0.2 t of round 37's cryostat leak.
- A pull made to swing by 10% for all of that time would cost 6 to 7 t of nitrogen. That is the reason, beside the spacecraft's comfort, for a control that holds the pull and lets the gap move.

### What the choice between 10, 15 and 20 mm now rests on

- The rail's mass goes with the gap: 2,060, 3,080 and 4,270 kg/m for the craft on 124 m.
- The flatness that the control asks for goes with the gap: about 1, 1.5 and 2 mm for a single wave, and about half of that for a real rail.
- The margin in time goes with the gap: 20 and 15 mm hold with sensors 10 ms late, and 10 mm does not.
- The copper for a millimeter of flatness is the same at every gap, and at 10 mm it does not fit in the slot as sized.

A 15 mm gap sits between the two on every count, and it fits under a cap of 4,000 kg/m with the craft on 100 m and of 3,100 kg/m with the craft on 124 m. If I had to carry one case forward, it would be 15 mm. That is my reading, and the choice is Paul's.

### What is not in this model

- **One magnet unit, by itself.** A real sled has hundreds of units under the spacecraft, joined by the craft and its cradle. How they share the load when their gaps differ is not modeled, beyond the two tests with a tie.
- **The field in two dimensions and in steady state.** The table of pull against gap and flux is from steady field runs across the track. What the field does along the track at the ends of a unit, and how fast flux can change in poles made of sheet, are not in it.
- **The tip winding's own leak.** It is taken to link all of the flux that reaches the rail and none other. A real winding near the tip links a little of the slot's leak too. No field run was made with a tip winding in it, or with the longer pole that the copper needs.
- **Sensor noise.** The sensors are late but exact.
- **The hooked magnets** that carry the weight below the orbital velocity. The load there is one sixteenth of the release load, and the same control would serve.
- **The sideways hold.** Round 37 left it unsized, and so does this round.
- **A failed amplifier or winding.** Paul has ruled that failures of the rail and the magnets are not to be modeled. The row "amplifier off" above is there to show what holds the gap, not as a failure study.

## Part E. Deep-space launches

Log: `partE_deep_space.txt`. Everything is FORMULA X9 unless marked SIM.

### The model, and where each figure comes from

**The model is two-body.** The craft leaves the Earth under the Earth's pull alone, out to where that pull has faded. From there it moves under the Sun's pull alone. The planets are on circles in the plane of the Earth's orbit, at their mean distances. No planet's pull is counted on the way.

I checked the first step with both bodies pulling at once (SIM): a craft released from the ring at 72 points around it, stepped for 40 days with the Sun and the Earth together. The best release point gives 42.16 km/s around the Sun for the crewed limit and 58.39 km/s for the cargo launch. The two-body figures are 42.16 and 58.40. So the two-body figures stand.

**From the repository:** the ring's radius, 7,078,137 m, and its orbital velocity, 7,504.3 m/s, from `ring_altitude.py`. The escape velocity at the ring is the square root of two times that, 10,612.7 m/s. The casing's own 516.1 m/s. Each launch's time and felt load are from `lsm_simulation.py`.

**Not in the repository before this round:** anything about the Sun or the planets. The tool now carries the Sun's GM, the astronomical unit, and the mean distance, GM and radius of Mars, Jupiter, Saturn, Uranus, Neptune and Titan. They are the standard published values, and they are listed at the head of Part E in the tool.

### What "with the Earth's motion at the best time of year" means for a ring over the equator

A craft released from an equatorial ring leaves the Earth in the plane of the equator. That plane is tilted 23.4 degrees to the plane of the Earth's orbit. The two planes share one line, and the Earth's motion points along that line only twice a year, at the solstices. Then the launch's excess speed adds to the Earth's speed in full.

At an equinox the Earth's motion is 23.4 degrees out of the equator's plane, and the best a launch can do is that far off it.

The Earth is also a little faster in December than in June, 30.27 against 29.30 km/s, because it is nearest the Sun in early January. So the best time of year is the December solstice. The tables below use the Earth's mean speed, 29.78 km/s, and the first table gives the best and the worst beside it.

### Leaving the Earth and the Sun

Speeds in km/s. Each launch is the 5,000 t craft on the book's sled (SIM for the time and the felt load).

| Launch | Release in space | Over the casing | Felt at release | Launch time | Excess on leaving the Earth | Speed around the Sun | Best (December) | Worst (an equinox) | Excess on leaving the solar system |
|---|---|---|---|---|---|---|---|---|---|
| Transfer to geosynchronous orbit | 9.80 | 9.28 | 0.57 g | 22.8 min | Stays in Earth orbit | | | | |
| Transfer to the Moon | 10.50 | 9.98 | 0.78 g | 25.6 min | Stays in Earth orbit | | | | |
| Mars, minimum energy | 11.00 | 10.48 | 0.93 g | 27.7 min | 2.89 | 32.68 | 33.17 | 32.46 | None. Farthest from the Sun 1.51 AU |
| Mars, fast transit | 12.00 | 11.48 | 1.26 g | 32.2 min | 5.60 | 35.39 | 35.87 | 34.99 | None. Farthest from the Sun 2.40 AU |
| Crewed limit of 3 g | 16.30 | 15.78 | 3.02 g | 56.2 min | 12.37 | 42.16 | 42.65 | 41.43 | 1.7 (3.9 in December) |
| 20 km/s over the casing | 20.52 | 20.00 | 5.25 g | 87.2 min | 17.56 | 47.34 | 47.83 | 46.42 | 21.6 |
| 25 km/s over the casing | 25.52 | 25.00 | 8.57 g | 133.3 min | 23.20 | 52.99 | 53.48 | 51.90 | 32.2 |
| Cargo, 30 km/s over the casing | 30.52 | 30.00 | 12.60 g | 189.7 min | 28.61 | 58.40 | 58.88 | 57.18 | 40.5 |

The brief's 15.8 km/s over the casing is the crewed limit itself, 16.3 km/s in space, so it has no row of its own.

**The book's "about 58 km/s" is right.** The 30 km/s launch gives 58.40 km/s around the Sun at the Earth's mean speed. It is 58.9 km/s at the December solstice and 57.9 km/s at the June solstice. At an equinox it is 57.2 km/s, and the path is then tilted out of the plane of the Earth's orbit.

**The crewed limit is the launch that just leaves the solar system.** The escape velocity from the Sun at the Earth's distance is 42.12 km/s. The Earth supplies 29.78 of it, so the craft needs an excess of 12.34 km/s on leaving the Earth. That is a release of 16.27 km/s in space, 15.76 km/s over the casing, at 3.00 g. Table 10.1's crewed limit is 16.30 km/s at 3.02 g. The two are the same launch to within 0.03 km/s. This is a coincidence of the ring's altitude and the 3 g limit, and it is what Paul's sentence about the v-infinity of the solar system points at: a launch at the crewed limit, released with the Earth's motion, is on a path that never comes back to the Sun.

The 30 km/s launch leaves the solar system with 40 km/s to spare.

### Flight times with no burn on the way

Released along the Earth's motion. Each cell is the time to the planet's orbit and the excess speed on arriving, which is the craft's speed against the planet before the planet's own pull is counted. That is what the craft has to lose to stay. The planet has to be at that place when the craft gets there, so the launch waits for the right year and the right day.

| Launch | Mars | Jupiter | Saturn | Uranus | Neptune |
|---|---|---|---|---|---|
| Mars, minimum energy (11.0 km/s) | Falls 0.01 AU short of Mars's mean distance | Does not reach | Does not reach | Does not reach | Does not reach |
| Mars, fast transit (12.0 km/s) | 117 days, 10.2 km/s | Does not reach | Does not reach | Does not reach | Does not reach |
| Crewed limit of 3 g (16.3 km/s) | 70 days, 20.4 km/s | 1.10 years, 17.4 km/s | 2.53 years, 14.0 km/s | 6.7 years, 10.6 km/s | 12.8 years, 8.7 km/s |
| 20 km/s over the casing | 56 days, 26.7 km/s | 0.78 years, 27.2 km/s | 1.58 years, 25.5 km/s | 3.5 years, 23.9 km/s | 5.7 years, 23.2 km/s |
| 25 km/s over the casing | 46 days, 33.2 km/s | 0.62 years, 35.8 km/s | 1.21 years, 34.7 km/s | 2.6 years, 33.7 km/s | 4.1 years, 33.2 km/s |
| Cargo, 30 km/s over the casing | 40 days, 39.2 km/s | 0.52 years, 43.1 km/s | 1.01 years, 42.4 km/s | 2.1 years, 41.6 km/s | 3.4 years, 41.3 km/s |

The least-energy path to each planet, for comparison:

| Planet | Excess on leaving the Earth | Release in space | Over the casing | Felt at release | Flight |
|---|---|---|---|---|---|
| Mars | 2.94 km/s | 11.01 km/s | 10.50 km/s | 0.94 g | 0.7 years |
| Jupiter | 8.79 km/s | 13.78 km/s | 13.27 km/s | 1.93 g | 2.7 years |
| Saturn | 10.30 km/s | 14.79 km/s | 14.27 km/s | 2.34 g | 6.1 years |
| Uranus | 11.28 km/s | 15.49 km/s | 14.97 km/s | 2.64 g | 16.0 years |
| Neptune | 11.65 km/s | 15.76 km/s | 15.25 km/s | 2.77 g | 30.6 years |

Aiming a little away from the Earth's motion shortens the flight to Mars by 10 to 30% and the flights to the outer planets by under 1%. The log has the best aim for each case. It leaves the plane of the equator for most of the year, so I have not used it.

**The fast launches arrive very fast.** A 30 km/s launch reaches Saturn in a year and passes it at 42 km/s. Nothing in the two-body figures slows it. A craft that is to stop there has to carry the means to lose that speed. It is the trade the book describes for the resupply runs, seen from the far end: the faster the ring throws the craft, the less it has to carry to get there, and the more it has to carry to stop.

### Titan

The craft comes to Saturn with the excess of the table, falls to Titan's orbit, 1,221,870 km from Saturn, and meets Titan, which moves at 5.57 km/s around Saturn. The speed against Titan depends on which side of Saturn Titan is.

| Launch | Flight | Excess at Saturn | Speed past Titan's orbit, against Saturn | Speed against Titan, moving with it or against it | Speed at Titan's surface level |
|---|---|---|---|---|---|
| Crewed limit of 3 g | 2.53 years | 14.0 km/s | 16.1 km/s | 10.5 or 21.6 km/s | 10.8 or 21.8 km/s |
| 20 km/s over the casing | 1.58 years | 25.5 km/s | 26.7 km/s | 21.1 or 32.3 km/s | 21.3 or 32.4 km/s |
| 25 km/s over the casing | 1.21 years | 34.7 km/s | 35.6 km/s | 30.0 or 41.2 km/s | 30.1 or 41.3 km/s |
| Cargo, 30 km/s over the casing | 1.01 years | 42.4 km/s | 43.1 km/s | 37.5 or 48.7 km/s | 37.6 or 48.8 km/s |

Titan's own escape velocity is 2.64 km/s. How the craft loses its speed there, by its own drive, in Titan's air, or both, is not worked out in this round.

### The other way around: what a resupply to Titan needs

The launch for a given flight time, released along the Earth's motion, no burn on the way.

| Flight to Saturn's orbit | Excess on leaving the Earth | Release in space | Over the casing | Felt at release | Speed around the Sun | Excess at Saturn | Speed against Titan |
|---|---|---|---|---|---|---|---|
| 9 months | 41.1 km/s | 42.5 km/s | 42.0 km/s | 25.2 g | 70.9 km/s | 58.2 km/s | 53 or 64 km/s |
| 1 year | 28.9 km/s | 30.8 km/s | 30.3 km/s | 12.9 g | 58.7 km/s | 42.8 km/s | 38 or 49 km/s |
| 1.5 years | 18.5 km/s | 21.3 km/s | 20.8 km/s | 5.7 g | 48.3 km/s | 27.1 km/s | 23 or 34 km/s |
| 2 years | 14.4 km/s | 17.9 km/s | 17.4 km/s | 3.8 g | 44.2 km/s | 19.1 km/s | 15 or 26 km/s |
| 3 years | 11.5 km/s | 15.6 km/s | 15.1 km/s | 2.7 g | 41.3 km/s | 11.1 km/s | 8 or 19 km/s |
| 4 years | 10.6 km/s | 15.0 km/s | 14.5 km/s | 2.4 g | 40.4 km/s | 7.4 km/s | 5 or 16 km/s |
| 5 years | 10.4 km/s | 14.8 km/s | 14.3 km/s | 2.4 g | 40.1 km/s | 5.8 km/s | 4 or 15 km/s |
| 6.1 years, the least-energy path | 10.3 km/s | 14.8 km/s | 14.3 km/s | 2.3 g | 40.1 km/s | 5.4 km/s | 4 or 15 km/s |

Three things stand out.

- **A year to Titan is the design launch.** It takes 30.3 km/s over the casing at 12.9 g. The book's 30 km/s gets there in 1.01 years.
- **Paul's statement holds.** The launch that just leaves the solar system, 15.8 km/s over the casing at 3 g, reaches Saturn's orbit in 2.5 years. A resupply to Titan in two to three years takes 15 to 17 km/s over the casing, at 2.7 to 3.8 g. So the excess speed of the solar system is about what a Titan resupply needs, and it is inside or just above the crewed limit.
- **Slower than three years gains almost nothing at the launch.** From three years to six, the launch drops only from 15.1 to 14.3 km/s. What it saves is at the far end: the craft arrives at 5 km/s in place of 11.

A launch of nine months is beyond the ring. It would take 42 km/s over the casing at 25 g.

### What this means for the rail

The deep-space launches are the 3 g launches and up. Part B gives what each rail launches at those speeds. At 15.8 km/s every rail in Part B launches 7,000 t or more. So a Titan resupply in two and a half years does not need the rail of the 30 km/s launch at all. It is the one-year flight, and the resupply of a ship that is already leaving the solar system, that need 12.6 g.

## What was not run, and what is not shown

1. **Many magnet units together.** The gap runs are of one unit 2 m long. The hundreds of units under a spacecraft, joined through the craft and its cradle, are not modeled, beyond two tests with the craft on a tie.
2. **The field in three dimensions.** The ends of a magnet unit, the ends of the energized zone, and a joint as a break in the steel are not in a model across the track. A joint is run only as a step in the rail's height.
3. **A field run with the tip winding in it,** and with the longer pole that its copper needs. The winding is taken to link exactly the flux that reaches the rail.
4. **A rail with all of its waves at once.** The waves were run one wavelength at a time, and once as two wavelengths and a step together. A rail with a measured or specified spectrum was not run, because none exists.
5. **The windings with no iron** beyond their pull and their tape: the forces in them, their protection, the cryogen for 30 K, the set that carries the weight at rest, a backing for the thin rail, and a control of their gap.
6. **The losses of a low-carbon iron rail at speed.** Round 37's loss figures are for silicon steel sheet.
7. **The better rail steel and the wider pole root together.**
8. **Chapter 7's own model of the pass** (`bearing_round13`) with these loads. Round 35's fine model was run for all twenty cases of Part A.
9. **The launches for every capped rail.** They were run for the 5,000 kg/m rows with the craft on 124 m. The other rows have the craft's mass by formula only.
10. **The casing's own bearing under a craft heavier than its cap.** Part B says where the cap and the rating are. The support tracks were not sized again.
11. **The real solar system.** The planets are on circles in one plane. Their real places, the launch windows, a target out of the plane of the Earth's orbit, any swing past a planet on the way, and the braking at the far end are not worked out.
12. **The best aim for the shortest flight** from a ring over the equator. The log has the best aim in the plane of the Earth's orbit, which the equator's plane holds only twice a year.
13. **The sideways hold** of the sled, and the control of the hooked magnets below the orbital velocity.
14. **A failed amplifier, winding, magnet or length of rail.** Paul has ruled that failures of the rail and the magnets are not to be modeled.
15. **Permanent magnets** on the sled in place of the superconducting windings.
16. **Stators for tracks side by side.** Round 37 left this open and it still is.

## Every assumed figure, with its sweep

| Assumed figure | Value used | Sweep, and what it does |
|---|---|---|
| Length the spacecraft rests on | 100, 124, 200, 300, 500 m | All five carried in Part A. The rail goes as one over it. |
| Gap of the sled's bearing | 10, 15, 20 mm | All three carried. The rail goes with it. |
| Temperature of the sled's tape | 77.5 K and 70 K; 60, 50 and 30 K in Part C | 70 K gives a third less rail than 77.5 K. |
| Cold tape, scaled figure | The 2019 sample times the casing's tape's lead at 70 K, at most twice | Given beside the measured figure everywhere. It halves the rail of the windings with no iron. |
| The sled without any bearing | 355 kg/m (525 less 110 and 60) | Round 37's 525: widths 0.3% larger. |
| Magnets reach beyond each end of the craft | 20 m | Round 37 swept the length of the field's rise from 2 to 100 m for the losses. Not swept here. |
| Width of one track, and odd numbers of tracks | 1.0 m | 0.36 to 3.0 m in Part C item 4. |
| Hooked magnets grip at most | 0.9 of the center track's width | Not swept. It sets the starred figures of Part B, 8,000 to 11,000 t on 124 m. |
| Rail fixings, magnets' carriers, cryostat mass, tape's share of its slot, rating rules | 10%, 15%, one tape mass, one half, 1.4 and 1.25 | Round 37's, unchanged. "No margin" in Part C item 5: 24% less rail. |
| Low-carbon iron sheet saturates at | 2.1 T | Not swept. The rail's thickness goes as one over it. |
| Cobalt iron saturates at | 2.3 T, 8,120 kg/m3, 49% cobalt | Round 37's figure. |
| Stack of sheets, modulus in the sheets' plane | 190 GPa | Not swept. The sag goes as one over it. |
| Rail's sag between webs | 5% of the gap | Not swept. The web spacing goes as its fourth root. |
| Cryostat wall of a winding with no iron | 10 mm | One run each at 5, 20 and 30 mm of extra clearance: the pull falls by a quarter for 10 mm more. |
| Copper of the steering winding | 5 A/mm2, at room temperature | As round 37. The copper's mass goes as one over it and its heat with it. |
| Steering winding's rating | A tenth of the gap | Not swept in the runs. Twice the copper allows twice the wave. |
| Amplifier makes up of the copper's resistive voltage | Nine tenths | One half, and none, in the margin table. |
| Main winding's supply trims the tip winding's steady current | In 0.5 s, at most 5% a second | With no trim at all: no change in the test. |
| Sensors late by, and the control's step | 1 ms and 0.1 ms | 3, 10, 20 ms and 5 ms in the margin table. |
| The law's spring, damping and integral | 4 Hz at 20 mm (as one over the root of the gap), 1.0, spring cubed over 20 | A softer spring (1.5 Hz) loses the gap at 10 mm. A stronger integral makes the gap swing 1.6 to 1.8 times the wave near 10 km. |
| Flux loop's gain | 250 /s | Lowered to 25 and 12 /s with later sensors. |
| Length of one magnet unit | 2 m | Not swept. It matters only for waves of 10 m and less and for the time a joint takes to pass. |
| Share of the mass that moves with the magnets when the craft hangs on a tie | The magnets' own, 14 to 16% | Ties of 20 Hz and 5 Hz. |
| Mean density of a craft | 0.5, 1.0 and 2.0 t/m3 | All three given. |
| The Sun, the planets and Titan | Standard published values | Not swept. |
| The Earth's speed around the Sun | 29.78 km/s (a circle) | 30.27 km/s in December and 29.30 km/s in June, given beside it. |
| Planets on circles in the plane of the Earth's orbit | Their mean distances | Not swept. Mars is between 1.38 and 1.67 AU. |

## Book checks (reported, nothing edited)

Round 37's twenty book checks stand. These are new, or sharpen one of them.

1. **Section 10.1, "The sled hardware has a mass of about 525 kg for each meter of its 10 km length. That covers ... the magnetic bearings".** With its bearing the sled is 4,600 to 6,700 t against 5,250 t, and 4,600 to 5,500 t with the tape at 70 K. It is 390 to 460 kg/m along its length and carries 540 to 2,100 t more under the spacecraft. The total is close to the book's. The even 525 kg/m is not how it is spread.
2. **Section 10.1, "The LSM sled and spacecraft have a mass of 10,250 tonnes", and the launch of 190 minutes and 5.0 laps.** The loaded sled is 9,600 to 11,700 t, and the launch 175 to 217 minutes and 4.6 to 5.7 laps. With the tape at 70 K it is 9,440 to 10,510 t and 175 to 195 minutes.
3. **Chapter 7 has the spacecraft resting on 100 m and Chapter 16 on 124 m.** Round 37 reported this. It now decides something: at a 20 mm gap and 70 K, a rail under 5,000 kg/m launches the design craft on 124 m and misses by 6% on 100 m.
4. **Section 7.7, "The result hardly depends on how the spacecraft's weight is spread along the sled, because what has to be matched is the impulse."** Confirmed by run for the casing's compensation tracks: 357 to 385 kN/m for a craft resting on 100 to 500 m. The sled's own rail is the opposite case. It goes as one over that length.
5. **Section 7.7, the casing left "moving upward at 1.7 m/s".** With the magnets' weight it is 1.9 to 2.4 m/s on a 12,000 kg/m casing (round 37). If the rail is added on top of the 12,000 kg/m, it is 1.4 to 2.0 m/s.
6. **Table 10.2, the sled's motor parts at "77 K, constant", and Section 10.1's sled on its own liquid nitrogen.** On boiling nitrogen the 5,000 t launch at 30 km/s does not fit under a rail of 5,000 kg/m unless the craft rests on 200 m. At 70 K it does.
7. **Section 10.2, "This book leaves the design of the rails open (Chapter 19)", and Table 19.2, "Mass driver rails".** The book can now say what the rail is, what it weighs for each gap and craft length, and that a control of the gap has been run at 10, 15 and 20 mm. Still open: many magnet units together, the field in three dimensions, the joints, and how the sled crosses a failed section.
8. **Table 16.1 and Chapter 19, "mass driver rails and stator" inside "about 9,000 kg/m".** The rail is 2,060 to 6,220 kg/m for the craft on 124 m. The stator's tape is 31.7 kg/m (Table 9.5).
9. **Chapter 1, "There are two mass driver rails. The high-speed rail ... The low-speed rail".** With several tracks, a center track of 1 m launches the 5,000 t craft to the Moon and to Mars and 3,200 t at the crewed limit. A center track of 1.44 to 2 m launches the full craft at the crewed limit. That is the low-speed rail, and the whole set is the high-speed rail.
10. **Table 7.3, a casing support track's cap "under a parked 5,000 tonne spacecraft".** Paul's heavier passenger craft meet this cap before they meet any limit of the sled's rail: about 6,200 t on 124 m at the cap, about 9,100 t at the tracks' rating.
11. **Section 2.x, "The force is also higher on cargo sleds, which are typically much heavier than crewed sleds."** Paul's statement of 14 December is the other way: cargo vessels are lighter because they need no shielding, and passenger craft are heavier and slower. Section 18.4 agrees with Paul ("Most cargo needs no radiation shielding of its own, so the vessels stay light"). Section 11.6 says "most spacecraft are lighter than 5,000 tonnes and most launches are slower". The three should be made to agree.
12. **Table 10.1, "Crewed limit of 3 g, 16.3 km/s, 3.0 g, 12.3 km/s".** A release of 16.30 km/s leaves 12.37 km/s and is felt as 3.02 g. Exactly 3 g is 16.27 km/s and leaves 12.33 km/s. So 12.3 goes with 3.00 g and 12.4 with 16.3 km/s.
13. **Table 10.1, "Mars, minimum energy, 11.0 km/s, 2.9 km/s".** A release of 11.00 km/s leaves 2.89 km/s and reaches 1.51 AU. Mars's mean distance, 1.52 AU, takes 2.94 km/s and 11.01 km/s. Mars is between 1.38 and 1.67 AU from the Sun, so the table's figure is inside the rounding.
14. **Section 10.1, at 16.3 km/s "fast enough to reach Mars in weeks instead of months".** Right: 70 days to Mars's orbit. The craft then passes Mars at 20 km/s, which it has to lose.
15. **"About 58 km/s" (Sections 10.1, 17.2 and 18.4, the summaries of Chapters 18 and 19).** Right: 58.4 km/s at the Earth's mean speed. It is 58.9 km/s at the December solstice and 57.9 km/s at the June solstice.
16. **Section 18.4, "once a year Earth's own orbital motion of 29.8 km/s points most favorably along that direction".** For a ring over the equator there is one more condition. The launch leaves the Earth in the plane of the equator, and that plane holds the direction of the Earth's motion only at the solstices. In other months the launch is up to 23.4 degrees off the Earth's motion, and the speed around the Sun is down to 57.2 km/s. The book could say that the 58 km/s is the best case.
17. **Section 18.4, "A crewed launch in the same window departs at about 42 km/s."** Right: 42.16 km/s. The escape velocity from the Sun at the Earth's distance is 42.12 km/s, so the crewed limit is the launch that just leaves the solar system. The book does not say this, and it is Paul's point of 14 December.
18. **Section 10.1, "The velocities above 16.3 km/s are for unmanned payloads and for deliveries to the outer solar system", and Section 18.2, the cargo class "opens the outer solar system".** A release of 13.8 to 15.8 km/s in space already reaches Jupiter, Saturn, Uranus and Neptune on the least-energy path, all below the crewed limit, and the crewed limit reaches Saturn in 2.5 years. What the speeds above 16.3 km/s buy is time: Saturn in a year in place of two and a half, Neptune in 3.4 years in place of 12.8.
19. **No chapter names Titan, Saturn or any outer planet.** Part E has the figures Paul asked for: a Titan resupply takes 15 to 17 km/s over the casing for two to three years and 30 km/s for one year, and the craft meets Titan at 8 to 49 km/s.
20. **Chapters 7 and 10, the design spacecraft as "about the mass of a fully loaded and fully fueled SpaceX Starship", and Chapter 16's "Starship of 5,000 tonnes resting on 124 m".** A craft that rests on 200 m, which is what makes the rail light, is not that shape. It is 6 to 8 m across and 200 m long, or it goes in pieces.
21. **Chapter 14 and Section 10.1, 1.3 t of nitrogen for a launch.** The bearing's cryostats add 0.2 t (round 37) and the steering of the gap about 0.01 t.

## Files

- `docs/round40_sled_rail_options_2026-12.md`: this report.
- `docs/round40_derivations_2026-12.md`: the formulas X1 to X9.
- `tools/round40_sled_rail_options.py`: the tool. `python tools/round40_sled_rail_options.py` runs Parts A, A3, A4, B, C, D and E from the kept field runs. `FD`, `FC` and `FA` make the field runs (about 25 minutes each), and `DEPLOY` the three deployments.
- `lsm_simulation.py` and `lsm_config.py`: the two new settings, `--sled-kg-per-m` and `--sled-extra-t`. The default output is unchanged.
- `runs/round40_logs/`: `partA_where_the_mass_is.txt`, `partA3_length_the_craft_rests_on.txt`, `partA4_loaded_sleds_in_the_launch_model.txt`, `partB_a_rail_with_a_cap.txt`, `partC_other_ways_to_a_lighter_rail.txt`, `partD_gap_control.txt`, `partE_deep_space.txt`; the field runs `fd_*.json` and `air_*.json`; the gap runs `sim_*.json`; the passes `fine_*.json`; the launches in `md/`; the deployments in `deploy_14000/`, `deploy_16000/` and `deploy_17000/`. `runs/` is not tracked, as in the rounds before.

Source for the one figure taken from outside the repository and the standard constants: U.S. Geological Survey, Minerals Yearbook 2023, cobalt chapter (world mine production of 238,000 t in 2023), https://pubs.usgs.gov/myb/vol1/2023/myb1-2023-cobalt.pdf.
