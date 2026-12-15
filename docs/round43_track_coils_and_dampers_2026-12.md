# Round 43: superconducting coils in the track, coils fed from the HVDC system, and solenoids or hydraulics on the sled

Report for Paul, 15 December 2026. Brief: `Vol_III/Claude_Code_instructions_round43_track_coils_and_dampers_2026-12-15.md`. Tool: `tools/round43_track_coils.py`. Formulas: `docs/round43_derivations_2026-12.md` (Q1 to Q9). Logs: `runs/round43_logs/`. Continues round 42 and uses its tool, its loads and its design case.

**Correction (round 44, 15 December 2026).** This report's tool took the field energy of a row of coils twice too large. Every stored energy and charging power below is half of what is printed (1.81 MJ on each meter is 0.90 MJ at the tape's rating; 80 TJ is 40 TJ; 54 GW is 27 GW; 1.08 GW for each percent is 0.54 GW; 25 GW is 12.5 GW). The share by which a closed coil's current falls is 0.69, not 0.34, and the statement that a closed coil does not hold the gap is withdrawn: with the sled carrying more of the ampere-turns it does. The 65 kJ on each meter for a pass was an upper estimate and is 0.01 to 0.8 kJ for tapes stacked in bundles. A loading place for row 4 is 10.9 km of floor, not 615 m. The three sources and two figures given from memory are looked up in round 44. See `docs/round44_fed_floor_cold_and_release_2026-12.md`. The sizes, forces, response times and Part W of this report stand.

All of it is for the 5,000 t craft resting on 200 m, released at 30 km/s. The book is not edited, no default of an existing tool is changed, and no deployment was run. Every figure is marked SIM (a run), FORMULA (worked from a formula in the derivations) or ASSUMED.

## The plain answer

**Paul's arrangement works as he describes it, and it is the only new arrangement of this round that lifts a standing sled by itself.** Fed superconducting coils in the floor of a U-shaped track, steady superconducting coils under the sled, 100 mm of room. The track pushes the sled outward below the orbital velocity and pulls it toward the casing above it. Sized for the release, both sides carry 1.33 MA-turns in each coil side and the field in the windings is 3 to 4 T. The magnets under the craft weigh 100 kg on each meter, against 683 kg for round 42's ladders. The loaded sled is 8,623 t and the launch takes 159.6 minutes.

**What it costs is on the ring, and in the cold.** The track is 1,186 kg on each meter of ring with the casing's tape at 70 K, or 95 to 133 kg at 20 to 30 K. Round 42's aluminium ladders are 21 kg. The 70 K track holds 63 km of tape on every meter of ring. Above the orbital velocity its gap runs away, in 50 ms at the release, so the track has to be controlled all the way round. And every pass of the craft leaves heat in the track's tape, in the cold.

**A superconducting ladder with no supply is not worth carrying.** It holds a moving sled with no drag, as the hand reasoning expected. But it cannot lift a sled that rests, its joints let a standing sled sink within minutes, and at speed the alternating field of the sled's magnets heats its tape past where the tape works, in one pass.

**No pattern of fed rows is stable both ways.** The book session's statement holds. Pull, push, push, pull with rows of one pitch is the same as its net. Rows of two different pitches can choose which way the sled is unstable, and that is the only thing a pattern can do.

**For the damper: a passive eddy-current damper beside a soft spring, and no solenoid.** That holds for round 42's ladders. In Paul's arrangement nothing on the sled has to move at all, because the gap is set by the track's currents.

### Paul's arrangement: what is where, and what pushes on what

"Outward" is away from the Earth. The track is on the outside of the casing.

**On the casing.** A U-shaped channel that runs along the ring, its floor 4 m wide. In the floor, four rows of superconducting coils. The coil sides run along the track, and the poles lie side by side across it, one every meter. The field is the same all along the track. The coils are fed from the HVDC system. In each wall of the U: the motor's stator, and a null-flux ladder like round 42's.

**On the sled.** Under it, four rows of superconducting coils at a steady current, facing the floor's rows, 100 mm of room between the two cryostats (140 mm from winding to winding). On its sides: the motor's magnets, and small split magnets that face the walls' ladders.

**What pushes on what.**

- At rest and up to the orbital velocity (the first 15.1 minutes), the load is the weight, toward the Earth. The floor's coils carry current the opposite way to the sled's and push the sled outward. The gap holds itself. The sled slides off across the track with the same stiffness, so the walls hold it.
- Above the orbital velocity the craft pulls outward, up to 3,146 kN on each meter at the release. The floor's current is the other way round and pulls the sled toward the casing. Now the sled is centered across the track by the floor itself, and the gap runs away, so the track's control holds it.
- Along the track, the motors in the walls drive the sled, as in the book.

**How the sled is lifted from rest, with no wheels.** The sled rests on the floor while the craft is loaded, with the track's coils off, so there is no stray field. The coils under it are then run up. At 0.045 of their release current the push equals the weight and the sled leaves the floor. At 0.064 it rides 100 mm up. The energy in those coils is 7.4 kJ on a meter, which any supply gives in seconds. From the moment it lifts, the motors in the walls hold the sled to the middle by control. (FORMULA Q1.)

### The hand figures, confirmed or corrected

| Hand figure | This round | |
|---|---|---|
| Response time sqrt(pitch / (pi a)): 32 ms for 0.4 m, 45 ms for 0.8 m at 12.6 g | The law holds coil to coil. For this arrangement: 49.7 ms at 12.6 g and 101.8 ms at 3 g (pitch 1 m); 35.8 and 73.3 ms for 0.5 m | Confirmed. The gain is from the pitch, not from the gap |
| 2.2 MA-turns on each meter of width on each side (0.5 m pitch, 100 mm, 0.8 MPa) | 2.18 MA/m for thin sheets with nothing in hand. With real windings, 40 mm of cryostat walls and 1.25 in hand: 3.6 MA/m for 0.5 m, 2.7 MA/m for 1 m | Confirmed as a floor |
| 100 to 400 kg of tape on each meter of ring at 70 K | 516 kg (pitch 1 m) to 676 kg (0.5 m) with the sled's magnets at 20 K. 41 to 58 kg with the track at 20 to 30 K | Corrected upward |
| "About 5 T" in the windings | 3.7 T on the sled, 3.0 T in the track; 1.0 T from the sled at the track | 3 to 4 T |
| Repelling: stable in the gap, slides off across. Attracting: the reverse | Yes, and with equal stiffness both ways: 10.3 MN/m for each meter at the release, 0.66 MN/m at rest | Confirmed |
| The change from pushing to pulling has 50 minutes | 53 minutes. Only the first 3,312 km ever push | Confirmed |
| Energy to put in ahead: load times distance, 160 kJ on a meter, 5 GW | 991 kJ on a meter and 30 GW, if the coil's current is held. The distance is the pitch over pi (0.32 m), not the gap | Corrected |
| A join dips the field by its width over the distance | 1.1 to 1.7 times that: 0.48 for 50 mm seen from 140 mm, 0.10 for 10 mm | About right |
| 200 mm holds 0.53 of the release load (0.5 m) or 0.73 (1 m); to 22 and 26 km/s; 3 g at 330 mm; 1.4 to 1.9 times the product | 0.53 and 0.72; to 22.3 km/s (107 of 190 min, 41% of the distance) and 25.8 km/s (141 min, 63%); 3 g at 328 mm and 553 mm; 2.13 and 1.41 times the product, 1.58 and 1.21 times the track's tape | Confirmed |
| A ladder of tape: 930 to 2,700 tapes in a rail, 30 to 90 kg for four rails, 170 to 480 million km | 3,657 tapes in a rail at the 4.9 T the rails lie in; 120 kg for four rails and 37 kg for the rungs; 849 million km | The top of the range, and past it |
| Two motors center by control, not by themselves | Right, with one addition: left alone at the book's 30 degrees they pull the sled off the middle | Confirmed and added to |
| Lines pay out 21 m, 185 m, 2.1 km; 3.2, 29, 318 GJ; 6, 17, 57 GW; 62, 185, 618 m/s | 21 m, 185 m, 2.06 km; 3.2, 28.6, 318 GJ; 5.7, 17.0, 56.6 GW; 62, 185, 618 m/s | Confirmed |

### Paul's questions, in his words

**"Would a solenoid work instead of hydraulics?"** For round 42's ladders the job is damping, and a driven solenoid does it best in the run: the craft's load swings by 3% at the worst wave against 10% for a passive damper. It needs sensors, amplifiers and power, about 280 kg of copper on a meter and 14 kW on a meter while it pushes. A copper plate in a magnet's field does most of the job with none of that. For round 42's attraction bearing a solenoid beside jacks is not the better way: round 40's windings on the pole tips do the same job and move nothing.

**"How about superconducting coils in the track. They would work for both the EMS and EDS by switching the direction of current."** Yes. That is Part P. One set of coils pushes or pulls by the direction of its current, and the switch has 53 minutes.

**"The track knows what is coming so it can charge the coils as needed in advance."** Yes, and it must. A coil is under the craft for 8 ms and cannot answer what it sees. The control sets the coils the craft is about to reach.

**"Would there be tracks set to EMS EDS EDS EMS or whatever pattern works."** No pattern of rows with one pitch does anything that its net does not. Through the changeover nothing has to be switched fast: the current under the sled falls with the weight, passes through nothing, and comes up the other way over minutes.

**"The coils in the track would be fast, the coils in the sled would be slow."** The coils in the track do not have to be fast if they are set ahead and left charged. What is fast is the trimming, about 1.1 GW for each percent of pull held under the craft.

**"With superconducting coils on both the sled and the track it seems like the gap could be much larger."** Yes. 100 mm at the release, and 200 mm for the first 141 of the 190 minutes with the same currents.

**"~5 T is probably more likely."** 3 to 4 T.

**"The main cost is the extra cryo."** It is one of three. The others are the tape (63 km on every meter of ring at 70 K) and the heat that each pass of the craft leaves in the track's tape.

**"Coils do not suffer from eddy currents, so we don't need to worry about the ripple."** A superconducting tape does lose heat when the field on it changes, and the metal around it carries eddy currents. At a join seen from 140 mm the field dips by half. Coils pressed end to end do not act as one. Conductors that run on without end legs do.

**"Can we achieve a 200 mm gap for most of the travel?"** Yes: to 25.8 km/s, 141 of the 190 minutes, with a pole every meter.

**"Not every section of the sled needs the same gap."** Right. The other 9,760 m need 1.4% of the ampere-turns under the craft, and can ride at 200 mm or more all the way.

**"I don't think the LSM centers, if they do the LIMs may not be needed."** The motors do not center the sled by themselves. They can by control, at a cost of a few percent of the thrust, and that is enough at rest and at low speed. From about 100 m/s null-flux ladders in the walls do it with no control. The LIMs are not needed.

**"The spools are variable resistance SC motors."** They work, and they are heavy. A spread of 1 s takes motors of about 280 t on the sled, and 3 s about 850 t [ASSUMED 20 kW for a kilogram, UNVERIFIED]. The planned release already leaves a gap error under 1 mm, so the spread buys little for a release that is in the plan.

### The table

Kilograms on a meter, for the craft on 200 m. Rows A and D are round 42's.

| | On each meter of ring | Under the craft | Along the rest of the sled | Loaded sled | Launch | The ring that carries it |
|---|---|---|---|---|---|---|
| A. Attraction both ways, steel rail (round 42) | 1,919 kg | 3,532 kg | 50 kg | 9,880 t | 182.9 min | 132,737 kg/m, 5,903 Mt |
| D. Aluminium ladders, wheels to 100 m/s (round 42) | 21 kg | 683 kg | 27 kg | 8,980 t | 166.2 min | 115,759 kg/m, 5,148 Mt |
| Superconducting ladders all around, no supply | 181 kg | 1,354 kg | 27 kg | 9,141 t | 169.2 min | 117,185 kg/m, 5,212 Mt |
| Aluminium ladders, fed coils at the loading places | 21 kg (and 151 kg over 615 m at each loading place) | 683 kg and 12 kg | 27 kg | 8,980 t and 3 t | 166.2 min | 115,759 kg/m, 5,148 Mt |
| P. Paul's fed coils in the floor, track at 70 K | 1,186 kg | 100 kg | 5 kg [ASSUMED] | 8,623 t | 159.6 min | 126,182 kg/m, 5,612 Mt |
| P. The same, track at 20 K | 95 kg | 100 kg | 5 kg [ASSUMED] | 8,623 t | 159.6 min | 116,423 kg/m, 5,178 Mt |

The ring is the whole ring that carries a 12,000 kg/m casing with that track on top, by the book's own sizing (`ring_altitude.design` through round 37's `ring_for`). With no track it is 115,569 kg/m and 5,140 Mt. The rows P do not have the walls' centering ladders (about 8 kg of aluminium on each meter of ring) or their magnets (about 68 kg on each meter under the craft, 16 t), which Part W scaled and did not size.

**How each row lifts the sled from rest with no wheels.** A: its own magnets, as rounds 37 and 40 have it. D: it cannot; round 42 used wheels, and row 4 is D with Paul's fed floor at the loading places. Superconducting ladders: they cannot (Part A). Row 4: the fed floor pushes the sled up and carries it to 100 m/s, 615 m, where the ladders take over. P: the fed floor, all the way.

### My reading

**What superconducting or fed coils in the track buy over the aluminium ladder.** A sled that is lifted from rest with no wheels. Twice to four times the room (100 to 200 mm against 50 mm). A lighter sled: magnets of 100 kg on a meter at 3.7 T in place of 683 kg at 9.3 T, 357 t off the loaded sled and 6.6 minutes off the launch. No alternating field anywhere: the ladders' magnets alternate at 7.5 kHz beside the motor, and Paul's rows are steady.

**What they cost.** The aluminium ladder is a spring both ways with nothing to control. Paul's floor above the orbital velocity is not: its gap runs away in 50 ms, all the way round the ring for the last 175 minutes. Its track is 4.5 to 56 times the ladders' mass on each meter of ring, and the lighter end of that range is bought with a cold plant of 111 to 171 GW for the heat leak alone [ASSUMED 1.25 W/m2], beside the ring's own 156 GW. Each launch leaves heat in the track's tape that costs up to 1,350 TJ of compressor work at 70 K, against 8.9 TJ of drag for the ladders. That last figure is an upper estimate and is the first thing to pin down.

**Row 4 is the arrangement I would look at next.** It keeps what round 42 found (a 21 kg track that is stable with no control at speed) and takes from Paul's arrangement the one thing the ladders cannot do, which is to lift a standing sled. The fed floor then exists only at the loading places, 93 t each, and only ever pushes, which is the stable way. It has not been sized beyond the figures in Part E, and round 42's own open items for the ladders all still stand.

**If Paul rules for his own arrangement** it can be carried, and this round has its sizes. The open risks are the control of the gap from the track's side (not run in time), the loss in the track's tape, and the joins.

**The damper.** For the ladders: a soft spring between the magnets and the frame, as soft as the ladders' own spring or softer, with a passive eddy-current damper beside it. A hydraulic damper does the same job and needs seals in vacuum. A driven solenoid is better in the run and is not needed.

### What waits for Paul

1. The ruling between A, D, row 4 and his own arrangement P.
2. If P: whether the track is at 70 K (heavy, 1,186 kg/m) or colder (light, and a second cold plant the size of the ring's).
3. Whether a spread release is wanted at all, given what the spool motors weigh.

## How this round was done

**The tool** is `tools/round43_track_coils.py`, with parts P, A, B, W, C, D, REL, R and E. It imports round 42's tool and through it rounds 40 and 37. A full run takes about four minutes after the release run (191 s) is kept.

**New in it.** Two rows of windings with no iron facing each other (FORMULA Q1), built on round 42's windings and tapes. A run in time of two masses on the ladders' spring with a damper (SIM, Q9). Round 35's planned release with a picture every tenth of a second, added up over a spread (SIM, then Q8).

**Launches.** Every speed, acceleration and time is read from a run of `lsm_simulation.py` through round 40's helpers. Paul's arrangement has its own launch run (sled 3,623 t, loaded 8,623 t).

**Checks.** The thin-sheet hand figure, 2.18 MA/m, comes out of the model. The runaway time from the windings' force curve agrees with the law to 2%. The run in time of the two masses agrees with the formula for a small wave (2.01 against 2.01, and 1.21 against 1.22). The spread release with no spread gives the release run's own peak (0.82 mm). The full tool runs with no error, and `tests/test_reference_values.py` gives 32 passed, 11 skipped.

**The tapes.** The casing's tape as measured at 70 K, and published tape A at 30 K and 20 K, all from round 42. Every winding works at half of its tape's limit at the largest field in it. The currents can give 1.25 times the load. Tape is 8.2 g for a meter of 12 mm. Mass is tape times 2.3 for formers, cryostat and carriers [ASSUMED, round 37's rule].

## The loads

From round 42 (FORMULA Z1, on the launch run). The craft puts 25,000 kg on each meter and the sled 355 kg. The net acceleration is 7.918 m/s2 toward the Earth at rest, nothing at 6,988 m/s over the casing, and 12.6 g outward at the release. With Paul's magnets on board the load is 202 kN on each meter at rest and 3,146 kN at the release, 0.79 MPa on a 4 m floor. Along the rest of the sled it is 2.8 kN at rest and 43.9 kN at the release.

## Part P. Paul's arrangement, sized

Log: `partP_pauls_arrangement.txt`. FORMULA Q1 to Q4, Q6 and Q7. The launch and the pass over the casing are SIM.

### 1. The two rows

Only the product of the two sides' ampere-turns is fixed by the load. The table takes them equal.

| Pitch | Sled's tape | Track's tape | MA-turns in a coil side, each | Field in the sled's winding | Field in the track's | Sled magnets | Track | Runs away in |
|---|---|---|---|---|---|---|---|---|
| 0.5 m | 70 K | 70 K | 1.06 | 3.1 T | 3.1 T | 1,925 kg/m | 1,925 kg/m | 35.8 ms |
| 0.5 m | A, 20 K | 70 K | 0.89 | 4.1 T | 2.9 T | 141 kg/m | 1,554 kg/m | 35.8 ms |
| 0.5 m | A, 20 K | A, 20 K | 0.81 | 3.9 T | 3.9 T | 124 kg/m | 124 kg/m | 35.7 ms |
| 1.0 m | 70 K | 70 K | 1.42 | 3.1 T | 3.1 T | 1,283 kg/m | 1,283 kg/m | 49.9 ms |
| 1.0 m | A, 30 K | 70 K | 1.33 | 3.7 T | 3.0 T | 139 kg/m | 1,189 kg/m | 49.7 ms |
| **1.0 m** | **A, 20 K** | **70 K** | **1.33** | **3.7 T** | **3.0 T** | **100 kg/m** | **1,186 kg/m** | **49.7 ms** |
| 1.0 m | A, 20 K | A, 30 K | 1.28 | 3.7 T | 3.6 T | 96 kg/m | 133 kg/m | 49.4 ms |
| 1.0 m | A, 20 K | A, 20 K | 1.28 | 3.7 T | 3.7 T | 95 kg/m | 95 kg/m | 49.4 ms |

The case carried through is the row in bold: a pole every meter, four rows, the sled's tape A at 20 K, the track's tape the casing's own at 70 K. A pole every meter needs less tape than a pole every half meter, and gives more time.

### 2. Which way it is unstable, and how fast

For rows that are the same all along the track, whatever the pair gains toward and away from the casing it loses across the track (Q2). At the release the gap runs away with 10.3 MN/m for each meter under the craft, and the sled is held to the middle with the same 10.3 MN/m. At rest the gap is held with 0.66 MN/m and the sled slides off with 0.66 MN/m. Along the rest of the sled the figures are 9.2 kN/m at rest and 144 kN/m at the release.

The runaway time is 49.7 ms at 12.6 g and 101.8 ms at 3 g. Round 40's iron poles had 13 to 17 ms.

### 3. A coil that is closed on itself

A track coil that is closed while the craft is over it keeps its flux (Q4). Its current falls by 34% as the sled's magnets arrive, so it is charged that much higher beforehand. The wrong-way stiffness falls by the same 34%. The gap still runs away, in 61 ms. So a closed coil helps the gap a little and does not hold it. It does one more thing that matters: the sled's flux through one turn of a track coil is 0.64 Wb for each meter, which is 19 kV for each turn while the craft's front passes. A coil whose current is held by its supply has to stand that. A closed coil does not.

### 4. A larger gap for most of the launch

With the currents left as sized for the release at 100 mm, the room at which the pull equals the load:

| Speed | Time | Load | Room |
|---|---|---|---|
| 10,000 m/s | 25.6 min | 195 kN/m | 981 mm |
| 15,800 m/s | 56.3 min | 755 kN/m | 550 mm |
| 20,000 m/s | 87.2 min | 1,311 kN/m | 375 mm |
| 22,000 m/s | 104.4 min | 1,621 kN/m | 307 mm |
| 25,000 m/s | 133.3 min | 2,139 kN/m | 220 mm |
| 27,500 m/s | 160.2 min | 2,620 kN/m | 156 mm |
| 30,000 m/s | 189.7 min | 3,146 kN/m | 100 mm |

The walls' height limits the room long before the currents do. The runaway time and the force's change for a millimeter of error do not change with the gap: both go with the pitch (0.31% for a millimeter at a pitch of 1 m). A larger gap halves the dip at a join. The motors' coils are 2 m high, so a sled that rides 100 mm higher loses 5% of the thrust, and 23% at 553 mm, unless its motor magnets are taller than the stator by the travel.

**Not one gap for the whole sled.** The track's coils are the same under the whole sled. The magnets along the other 9,760 m need 19 kA-turns in a coil side at 100 mm, or 26 kA-turns at 200 mm, against 1,330 under the craft. So the rest of the sled can ride at 200 mm or higher all the way. Where the two lengths meet the frame does not have to step: the magnets under the craft sit 100 mm lower on their carriers than the others. What it saves is on the sled, not on the ring.

### 5. The energy, the changeover and the trimming

Charged for the release, the track's coils hold 1.81 MJ on each meter and 80 TJ around the ring. The launch is 4,612 TJ. Charged just ahead of the sled and emptied behind it, that is 54 GW in and 54 GW out at 30 km/s, so they are better left charged.

The sled passes the orbital velocity 3,312 km from its start at 15.1 minutes and comes back to that stretch at 67.9 minutes. Only those 3,312 km ever push, at 0.064 of the release current. Charging all of the ring's coils for the pull in the 53 minutes between is 25 GW as a mean.

To change the pull by 1% the current changes by 1%, 36 kJ on each meter. Held under the craft that is 1.08 GW for each percent. A gap error of 5 mm asks for 1.6%.

### 6. What the track's tape sees as the craft passes

The magnets under the craft put 1.01 T on the track's winding. It comes on in about 9 microseconds and goes off 8 ms later. A tape loses heat when the field across it changes (Q7). If the whole step lies across the tape, that is 65 kJ on each meter of ring for a pass. It does not depend on the tape's temperature, because colder tape carries more and there is less of it.

At 70 K it warms the tape by 0.6 K a pass [200 J/kg/K ASSUMED]. At 20 K the same heat falls on a twelfth of the tape, whose heat capacity is some 25 times smaller there [handbook order for copper, UNVERIFIED for the tape], and it would not stay at 20 K. So the light, cold track is the one this loss threatens.

The craft passes each meter 5.0 times in a launch: 14 TJ into the cold, and 1,352 TJ of compressor work at 70 K for one launch. This is an estimate at the most. A winding laid so that the sled's field runs along its tapes loses several times less. How much less is not worked out.

### 7. The cold

Four cryostats around the rows are 8.1 m2 on each meter of ring. At 1.25 W/m2 [ASSUMED, the book's rule for the sled] that is 10.1 W into the cold on each meter and 449 MW around the ring.

| Track at | Tape | Track | Compressor work for each watt | On each meter | Around the ring |
|---|---|---|---|---|---|
| 70 K | 516 kg/m | 1,186 kg/m | 94 W | 1.0 kW | 42 GW |
| 30 K (tape A) | 58 kg/m | 133 kg/m | 247 W | 2.5 kW | 111 GW |
| 20 K (tape A) | 41 kg/m | 95 kg/m | 380 W | 3.8 kW | 171 GW |

The ring's own cold plant stands at 1.75 MW for each 500 m site, 156 GW. So the balance for the track is plain: 70 K costs a tonne on every meter of ring and a quarter more cold plant, and 20 K costs a twelfth of the mass and more than doubles the cold plant, before the loss of item 6.

For the sled the balance goes the other way, because the sled carries its cold with it and its tape is short:

| Sled at | Tape under the craft | Magnets under the craft | Field |
|---|---|---|---|
| 70 K | 558 kg/m | 1,283 kg/m | 3.1 T |
| 30 K (tape A) | 61 kg/m | 139 kg/m | 3.7 T |
| 20 K (tape A) | 43 kg/m | 100 kg/m | 3.7 T |

At 70 K the sled's magnets are 284 t heavier than at 20 K. The launch with that sled was not run. Between 30 K and 20 K there is little to choose, so neon or hydrogen both serve, and nitrogen does not.

### 8. The ring that carries the track

| | Casing | Cable | Ring | In all | Tension |
|---|---|---|---|---|---|
| No track | 12,000 kg/m | 103,569 kg/m | 115,569 kg/m | 5,140 Mt | 683 GN |
| P, track at 70 K | 13,186 kg/m | 112,996 kg/m | 126,182 kg/m | 5,612 Mt | 752 GN |
| P, track at 20 K | 12,095 kg/m | 104,328 kg/m | 116,423 kg/m | 5,178 Mt | 689 GN |
| Round 42 A, the steel rail | 13,919 kg/m | 118,820 kg/m | 132,739 kg/m | 5,903 Mt | 795 GN |
| Round 42 D, the ladders | 12,021 kg/m | 103,736 kg/m | 115,757 kg/m | 5,148 Mt | 684 GN |

FORMULA, the book's own sizing. No deployment was run.

### 9. Many small coils: the joins

Coils laid end to end with the same current. At a join the two end legs carry opposite currents. The field toward the sled dips over a join by this share (Q6, straight filaments):

| Legs apart at a join | Seen from 100 mm | 140 mm | 200 mm | 240 mm |
|---|---|---|---|---|
| 10 mm | 0.17 | 0.10 | 0.06 | 0.05 |
| 30 mm | 0.51 | 0.30 | 0.18 | 0.14 |
| 50 mm | 0.82 | 0.48 | 0.29 | 0.23 |
| 100 mm | 1.41 | 0.89 | 0.56 | 0.45 |

**(a) Where the heat goes.** A magnet on the sled sees the track's 0.74 T dip by 0.36 T at a 50 mm join, in a pulse about 9 microseconds long. These are estimates. A metal wall of the cryostat takes about 13 J on each square meter for a pulse. A bare tape would lose at the most 4.3 J for each meter for a pulse. With coils 100 m long that is 300 pulses a second: 3.9 kW on each square meter of wall. With coils 1 m long it is a hundred times that. So Paul's point holds for the winding's own eddy currents and not for the superconductor or for the metal around it. A metal wall a few millimeters thick keeps a pulse of microseconds off the cold parts (its skin is 0.26 mm deep) and takes the heat itself, at room temperature. The shaking is nothing the craft feels: the pull dips over 0.3 m of the craft's 200 m at a time.

**(b) Coils pressed end to end do not act as one.** Each end leg is as wide as its winding and its cryostat, 50 mm or more, and from 140 mm that is a dip of half the field. What does act as one is a row whose conductors run on along the track without end legs, cut into lengths that are each fed through a pair of leads lying together, which make no field. Two neighbouring lengths then differ only by what the controller trims, a percent or two, and the dip at a feed point is that share of the table. Long lengths, and feed points that do not line up across the four rows, bring it down further.

### 10. The sled and the launch

SIM. Magnets of 100 kg/m under the craft (24 t) and 5 kg/m along the rest [ASSUMED, mostly cryostat]: sled 3,623 t, loaded 8,623 t. Launch 159.6 minutes, braking 67.1 minutes. Into the casing, in round 35's fine model: 621 MN, the compensation tracks at 300 of their 574 kN/m, the casing's planned movement in the gap 14.8 mm.

## Part W. Centering the sled across the track

Log: `partW_centering.txt`. FORMULA Q2 and Q5, and round 42's Z2 and Z3.

**How much is needed.** Above the orbital velocity the floor centers the sled. Below it the sled slides off with 0.66 MN/m for each meter under the craft and 9.2 kN/m along the rest at the start, falling to nothing at the orbital velocity. A sled 10 mm off the middle at the start is pushed with 6.6 kN on each meter under the craft (1.6 MN on its 240 m) and 92 N on each meter of the rest (0.9 MN). Left alone it runs off in 0.20 s.

### 1. The motors in the walls

A synchronous motor with no iron pushes along the track with F sin(delta) and pulls toward its own wall with F cos(delta). Past 90 degrees the pull is a push. Each wall's force grows as the sled comes closer, as exp(-pi x gap / 6 m) for the motor's pole pitch of 6 m.

**Left alone** at the book's 30 degrees both walls pull, and the sled is drawn off the middle with 7.6 kN/m for each meter of sled at the start (thrust 83.3 MN). That comes on top of the floor's 9.2 kN/m. Run at 150 degrees the same thrust comes with a push from both walls, which centers the sled with the same 7.6 kN/m: 0.82 of what the bare sled needs at the start and a hundredth of what the craft's length needs. How the motor is controlled at such an angle is not worked out.

**By control**, one wall's angle is moved up and the other's down by the same amount. The thrust kept is the cosine of the change and the net pull to one wall is the sine of the change times the thrust.

| Angles | Thrust kept | Net pull to one wall |
|---|---|---|
| 35 and 25 degrees | 99.6% | 0.09 x thrust, 0.73 kN on each meter of sled |
| 40 and 20 | 98.5% | 0.17, 1.45 kN/m |
| 50 and 10 | 94.0% | 0.34, 2.85 kN/m |
| 55.8 and 4.2 | 90.0% | 0.44, 3.63 kN/m |
| 60 and 0 | 86.6% | 0.50, 4.16 kN/m |

With a tenth of the thrust given up the motors pull the sled to one side with 36.3 MN. A sled 10 mm off the middle at the start needs 3.2 MN. So the motors have 11 times what 10 mm asks, if the sled's frame carries the craft's side load to the 437 m of sled whose motors answer it. They have to act well inside 0.20 s. The hand reasoning is right: they center by control, and they are not a spring.

### 2. Induction motors in the walls, for centering alone

A plate on each side of the sled faces a LIM in each wall. A plate is pushed away from a wave that slips past it, so the two walls push the sled to the middle. To hold the craft's length the two walls need a stiffness of 0.86 MN/m for each meter, which takes a standing push of 34 kN on each meter of each side at the start, for a wave with a pole every 0.5 m [ASSUMED]. A plate that is pushed by a slipping wave takes heat in proportion to the push. Worked with round 42's sheet formula for each plate, at the slip where the plate has half of a mirror's push:

| Plate | Thickness | Slip | Heat for each newton | Plates | Heat at the start | For the craft | Plates warm by |
|---|---|---|---|---|---|---|---|
| Aluminium | 20 mm | 2.6 m/s | 2.35 W | 54 kg/m | 161 kW/m | 39 MW | 1,500 K (too hot) |
| Aluminium | 60 mm | 1.1 m/s | 0.87 W | 162 kg/m | 60 kW/m | 14 MW | 186 K |
| Molybdenum | 20 mm | 4.8 m/s | 4.41 W | 204 kg/m | 302 kW/m | 72 MW | 2,682 K (too hot) |
| Molybdenum | 60 mm | 2.1 m/s | 1.64 W | 613 kg/m | 112 kW/m | 27 MW | 332 K |
| Titanium aluminide | 20 mm | 68 m/s | 62 W | 78 kg/m | 4,269 kW/m | 1,025 MW | too hot |
| Titanium aluminide | 60 mm | 30 m/s | 23 W | 234 kg/m | 1,586 kW/m | 381 MW | too hot |

Two plates 0.5 m high on each meter; the heat stays in the plates for the 15 minutes; resistivities and heat capacities are handbook orders [ASSUMED]. **Aluminium is the best of the three**, because the heat goes with the resistivity, and a thick plate is better than a thin one twice over. Titanium aluminide is the worst by far. The best row is 60 mm of aluminium: 162 kg on a meter (39 t under the craft), warmer by 186 K. So LIMs can do the centering under the craft with thick aluminium plates. They cost 39 t, 14 MW of heat, and a supply that runs at the sled's speed over twice the pole pitch: 100 Hz at 100 m/s and 7 kHz at the orbital velocity.

### 3. Null-flux ladders in the walls

Round 42 Part D's ladder, turned to hold across the track: a ladder in each wall of the U, and split magnets on the sled's sides. No current while the sled is in the middle, and a spring when it is not. The stiffness of 0.86 MN/m takes windings of 105 kA-turns, about 68 kg of magnets on each meter under the craft [scaled from round 42's, not sized again], and ladders of about 8 kg of aluminium on each meter of ring. Their spring comes up with speed: 0.07 of the full stiffness at 10 m/s, 0.37 at 30 m/s, 0.86 at 100 m/s. The sled reaches 100 m/s after 12 s and 615 m.

**So:** at rest and for the first 12 seconds the motors center the sled by control. From about 100 m/s the ladders in the walls do it with no control and no heat while the sled is centered. Above the orbital velocity the floor centers it. LIMs in the walls are not needed.

## Part A. Round 42's ladder with superconducting tape, closed, with no supply

Log: `partA_superconducting_ladder.txt`. FORMULA Z3 of round 42 and Q7.

**What is where.** On the casing: round 42's two walls, each with a ladder whose rails and rungs are stacks of tape in place of aluminium, in a cryostat. On the sled: round 42's split magnets on both faces of each wall. The ladder pushes the magnets back toward its middle line, both ways.

**1. Does it hold from rest.** With no resistance at all the ladder gives the same push at any speed, 3,290 kN/m at 0.01 m/s as at 30 km/s, with no drag. But it cannot lift a sled that rests on the track: its cells have no current while the sled rests, and nothing puts one in. And it does not hold a sled that was set on the middle line for long. A ladder of tape has two joints in every cell. With soldered joints of 50 nano-ohm for a tape [ASSUMED] a cell's current dies in 100 s, or 17 minutes with joints ten times better, and the sled sinks through the ladder's travel in a few of those times. That is not the time of loading. So with no wheels, something that is fed has to lift the sled and hold it while it stands.

**2. The tape.** The magnets put 4.9 T on the rails, all of it across the wall. With the casing's tape at 70 K at half its limit: 3,657 tapes in a rail at 57 A each, and 223 in a rung. Four rails are 120 kg and the rungs 37 kg: 156 kg of tape on each meter of ring, 849 million km around the ring.

**3. The cryostat.** 20 mm of insulation and shell on each face of a wall [ASSUMED] puts the magnets 20 mm farther off. They grow from 683 to 1,354 kg on each meter under the craft, and their current from 1.05 to 1.59 MA-turns. On the ring: tape 156 kg, walls 13 kg, cryostat 11 kg: 181 kg on each meter, against 21 kg for the aluminium ladder.

**4. The loss in the tape.** The rails see 60 cycles of the magnets' field in a pass. From the rails' own current the loss is small, 0.2 kJ on each meter of ring in a pass. From the field across the tape it is 6.7 J for each meter of tape for each cycle with the tapes flat to the wall, 5,847 kJ on each meter of ring in a pass. If the tapes stand edge on to the field and see a tenth of it [ASSUMED] it is 585 kJ. The aluminium ladder leaves 93 kJ, at room temperature. One pass, edge on, warms the tape by about 24 K if the heat stays in it: from 70 K that is past where the tape carries its current. For a launch of 5 passes: at least 2,925 kJ on each meter at 70 K, 276 MJ of compressor work on each meter, 12,264 TJ around the ring. The launch itself is 4,612 TJ. **At speed the superconducting ladder is the worse ladder.**

**5. More current than the tape carries.** The cell goes normal and is a poor aluminium ladder for the rest of the pass, with its heat left in the cold. The 1.25 in hand covers the push that is lost. Whether the cell is cold again before the next pass, 26 minutes later at the least, is not worked out.

**6. At the loading places only.** Over the first 615 m a ladder of tape carries the weight from 0.02 m/s with 293 tapes in a rail. Its tape is warmed by the magnets' field as in item 4, and it still cannot lift a sled that rests. With no wheels, fed coils are needed there anyway, and with those the superconducting ladder is not needed.

## Part B. Coils in the track that are fed

Log: `partB_fed_coils.txt`. FORMULA Q1 to Q5. The sizes are Part P's.

**1. Is the gap stable.**

| Pattern, all rows of one pitch | Gap | Across the track |
|---|---|---|
| Four rows pull (above the orbital velocity) | -10.3 MN/m | +10.3 MN/m |
| Four rows push (at rest) | +0.7 MN/m | -0.7 MN/m |
| Pull, push, push, pull (pull 2 x the load, push 1 x) | -10.3 MN/m | +10.3 MN/m |
| Push, pull, pull, push (the same) | -10.3 MN/m | +10.3 MN/m |

Plus is a push back. No pattern is stable both ways, and a pattern of pushes and pulls of one pitch costs more current for the same result.

**What a pattern can do** is choose the way it is unstable, if the rows that push have a shorter pitch than the rows that pull. With pull rows of pitch 1 m at 2.3 times the load and push rows of pitch 0.5 m at 1.3 times the load, the gap holds itself with 3.0 MN/m and the sled slides off across the track with 3.0 MN/m. The walls' ladders can hold that with no control. The sled would then have no control at all above the orbital velocity. The price is about 2.9 times the ampere-turns. This is FORMULA only and is not sized.

**The sled's windings closed on themselves** take 34% off the wrong-way stiffness and do not change its sign. A winding that starts with no flux and is closed is the ladder, and that is the case that holds.

**2. What has to be fast.** If the sled's poles alternated along the track every 2 m, a fed coil would have to follow them at 7.5 kHz. The track's coils under the craft hold 433 MJ, and swinging that at 7.5 kHz is about 20,000 GVA of converters. Not possible. With the poles side by side across the track, as in Part P, the track's coils carry a steady current while the craft is over them, and nothing is fast but the trimming.

**3. A control from the track's side.** A coil is under the craft for 8 ms and the gap runs away in 50 ms. The control sets the coils the craft is about to reach. It has to know the sled's place to a few meters and the gap along the craft, and act within about 12 ms, which is the coils up to 372 m ahead of the craft's nose. A trim of 1.6% is 58 kJ on a meter and 1.7 GW while it is held. Round 40's control on the sled had 13 to 17 ms and a copper winding. This one has 50 ms, no copper on the sled, and converters that are on the casing anyway. It was not run in time.

**4. The changeover.** The load is within a fiftieth of a g of nothing for 32 s, from 6,895 to 7,080 m/s. Nothing has to be switched. With no current the floor holds nothing either way, so for that half minute the sled is held by the control, or by a small standing pull against a small standing push from rows of two pitches, and across the track by the walls.

**5. Mass, cold and converters.** Part P items 1, 5, 7 and 8. Track 1,186 kg on each meter at 70 K, beside 21 kg (D) and 1,919 kg (A). Cold plant 1.0 kW on each meter. Converters: 25 GW as a mean to charge the ring's coils in 53 minutes, about 0.6 kW on each meter, and 1.1 GW for each percent trimmed.

**6. The motor's own stator.** With all of its current used to hold and none to drive, the stator has 2.8 kN on each meter of sled at the release and 16.7 kN at the start. The bare sled needs 43.9 kN at the release. So the stator holds 6% of the bare sled's pull there, and no useful part of the load.

## Part C. Solenoids or hydraulics on the sled

Log: `partC_dampers.txt`. The runs in time are SIM. The sizes of the three kinds are FORMULA Q9.

**The run.** For each meter under the craft: the craft and frame (25,355 kg), the magnets' carrier (683 kg), a spring and a damper between them, and round 42's ladders under the carrier, with their own push-back curve worked out every 2.5 mm. The wall's middle line waves by 3 mm at every wave length [ASSUMED: round 42 gave no figure for the wall]. The casing's own movement under the craft travels with the sled, so the craft does not feel it as a wave. What is left of it in round 35's model is 0.03 mm at the craft.

**Why a spring as well, and why a soft one.** A damper acts on a speed between two parts. With the magnets bolted to the frame nothing moves between them. So the load goes through a spring and the damper lies beside it. The craft bounces on the ladders' spring and this spring one after the other, and the damper only works on the share of the bounce that its own spring takes. A driven actuator is under the same rule. I found this by getting it wrong first: a spring four times as stiff as the ladders' leaves a damper almost nothing to do.

**At the release, 30 km/s and 12.6 g.** The magnets ride 43 mm off the middle line with 29 mm in hand. For each case: how far the craft's load swings, how far the magnets swing, and the power under the whole craft, at its worst wave.

| | Spring gives under the load | Worst wave | Load swings | Magnets swing | Power |
|---|---|---|---|---|---|
| Bolted, no damper | | 7.1 Hz (4.2 km) | 43% | 36.5 mm (29 in hand) | |
| Spring 4 x the ladders', best damper | 16 mm | 6.7 Hz | 29% | 20.0 mm | 11.2 MW |
| Spring as stiff as the ladders', best damper | 63 mm | 5.7 Hz | 9.7% | 6.0 mm | 4.0 MW |
| Spring a quarter of the ladders', best damper | 251 mm | 3.3 Hz | 3.8% | 2.3 mm | 0.9 MW |
| Spring as stiff as the ladders', driven actuator | 63 mm | 7.7 Hz | 2.9% | 1.7 mm | 1.8 MW |

**At the crewed limit, 15.8 km/s and 3 g,** the ladders' spring is stiffer (84 MN/m against 51) and the load is a quarter, so the same wave shakes the craft more as a share: bolted, 477% at 9.1 Hz; spring as stiff as the ladders' with its damper, 41%; a quarter as stiff, 17%; driven, 15%. A 3 mm wave 300 m long swings the load by a third in every case, because it comes near the carrier's own bounce at about 60 Hz. At 1 km only the softest spring (9%) and the driven actuator (15%) do better than a third. So a crewed launch on the ladders needs a straight wall, whatever the damper. In all of these the swings go with the wave's size, so a wall straight to 0.3 mm gives a tenth of them.

**The three kinds,** for the spring as stiff as the ladders' (damper 1,334 kN s/m on each meter):

| | On each meter under the craft | Power and heat | In vacuum, near 9 T, at 20 K |
|---|---|---|---|
| Hydraulic dampers | 50 to 100 kg [UNVERIFIED, from makers' lists for building dampers of this force, 287 kN] | The heat goes into the oil, up to 4 MW under the craft at the worst wave | Seals have to hold in vacuum; no steel that is drawn to the magnets; oil does not like the cold |
| Passive eddy-current damper | 206 kg of copper (a plate 10 mm thick, 2.3 m2, in 1 T) | No power. The same heat, in the plate | No seals, no oil. Works in the cold, and better there. Whether the bearing's own field can serve is not worked out |
| Driven solenoid or voice coil | 283 kg of copper for 158 kN on a meter in 1 T at 5 A/mm2 | 13.6 kW on a meter while it pushes that hard; needs sensors and amplifiers | Works; its own field adds to what the tape sees |

**Slow and fast, for the ladders.** Slow: where the magnets ride moves from a few millimeters inside the middle line to 45 mm outside over the launch. Nothing has to follow it, because it is the spring's own travel. Fast: nothing runs away, so nothing has to be fast. The ride height could be set by the magnets' current. The windings under the craft hold about 1.7 GJ [a rough figure], and changing the current by a tenth in ten minutes is 0.6 MW. It can be done and is not needed.

**For round 42's A.** The fast part is the magnets' wrong-way force: 104 kN on each meter for each millimeter of gap error, within 3 ms. A voice coil for that is 186 kg of copper on a meter and 8.9 kW on a meter for each millimeter it holds, and it would have to move the magnets by that millimeter within the 3 ms. Round 40's windings on the pole tips change the field where the force is made and move nothing. A solenoid beside jacks is not the better way.

## Part D. Left over from round 42

Log: `partD_left_over.txt`. FORMULA and estimates; nothing here is a run.

**1. Can the motor's magnets also be the bearing's magnets along the bare sled?** Not with the motor as the book has it. The motor's magnets put 0.10 T at the stator and are turned down above 5,000 m/s, to 0.049 T at the release. Round 42's bearing magnets for the bare sled put 0.53 T on the ladder's rails. By a scaling with the square of the field and the magnets' height, the motor's magnets would give about 1.5 kN on a meter at the release against the 43.9 kN needed. The pole pitch is no trouble: with a pole every 6 m the ladder has nine tenths of its push from about 390 m/s. It would take motor magnets of 0.5 T at the ladder, held at that to the release, which is another motor. The SCMaglev's magnets are bearing magnets first.

**What 9 T magnets beside the motor do to it.** The craft's bearing magnets alternate every 2 m and put 4.9 T on the ladder. A stator coil is 6 m long, so three of their poles lie along it, an odd number, and one pole's flux is left over, alternating at 7.5 kHz. As estimates: 22 kV in a stator coil with the bearing's wall 3 m away, 1 kV at 5 m, nothing that matters at 8 m. So the walls belong several meters from the stator, or the bearing's pole pitch is made 1.5 or 3 m so that an even number of poles lies along a stator coil. In Paul's arrangement the bearing's field does not alternate along the track, and the stator sees no volts from it.

**2. What holds the sled across the track near the orbital velocity,** where round 42's ladders carry no current? Nothing pushes it off the middle there either, so what is needed is small. The motors give it: by control, up to 2.6 kN on each meter of sled for a tenth of the thrust; or with no control, 5.4 kN/m for each meter with both walls pushing. A small pair of ladders turned the other way would also do it and is not sized.

## Part R. A release spread over time

Log: `partR_release_spread.txt`. The lines and spools are FORMULA Q8. The ring's answer is SIM (round 35's planned release for this craft, 191 s of computing) added up over the spread.

**What is where.** On the sled: spools, each a motor worked as a brake, and a heat store. Between the sled and the craft: lines that run from the spools outward to the craft. The craft's pull on the sled falls evenly from 618 MN to nothing over the time T. The sled stays on the track.

| T | Line paid out | Craft leaves at | Spools take up | Peak | Lines | Heat store | Motors | Sled gets ahead by | Path turned by |
|---|---|---|---|---|---|---|---|---|---|
| 1 s | 21 m | 62 m/s | 3.2 GJ | 5.7 GW | 1.7 t | 1.6 t | 283 t | 0.7 m | 0.12 degrees |
| 3 s | 185 m | 185 m/s | 28.6 GJ | 17.0 GW | 16 t | 14 t | 849 t | 7.3 m | 0.35 degrees |
| 10 s | 2,060 m | 618 m/s | 318 GJ | 56.6 GW | 173 t | 159 t | 2,829 t | 112 m | 1.16 degrees |
| 30 s | 18.5 km | 1,854 m/s | 2,865 GJ | 170 GW | 1,558 t | 1,432 t | | 1,809 m | 3.5 degrees |

Lines at 12.5 GPa and 1,700 kg/m3 [density ASSUMED], 84 kg for each meter of length. Heat store at 2.0 MJ/kg [ASSUMED]. Motors at 20 kW for a kilogram [ASSUMED, UNVERIFIED, SPECULATIVE at this size].

**The lines stay clear.** The craft moves straight out from the sled, away from the casing. The sled gets ahead of it by 0.039 of the line's length for a spread of 3 s, so the lines lean back by 2.3 degrees and stay over the sled. They are let go at the spools when the pull is nothing and leave with the craft, which winds them in.

**The spools.** At the start of the spread the lines hold the whole 618 MN with the spools standing still. So the brake has to give its full force at no speed. A brake that works by eddy currents cannot. A motor that is driven can, and so can a friction brake. A motor that brakes makes power, and the sled has no way to send 17 GW to the ring, so the power ends as heat in a store on the sled. The motors are the heavy part. About 1 second is what the sled can carry without growing by a tenth.

**The craft's path** is turned as if the release had been sudden and half the spread later.

**The ring's answer.** The largest gap error off the plan, anywhere, with the release in the plan:

| Spread | At the craft | Along the sled | Anywhere |
|---|---|---|---|
| None (the book's release) | 0.82 mm | 0.81 mm | 0.88 mm |
| 1 s | 0.53 mm | 0.53 mm | 0.57 mm |
| 3 s | 0.23 mm | 0.24 mm | 0.24 mm |
| 10 s (the first 7.6 s of it only) | 0.07 mm | 0.07 mm | 0.07 mm |
| 30 s (the first 7.6 s of it only) | 0.03 mm | 0.02 mm | 0.03 mm |

This adding up is right only while nothing in the model is at a limit, which holds here: the tracks pull 300 of their 574 kN/m. A spread release was not run as a release of its own.

**What a spread changes.** For the gap at the sled: the error is already under a millimeter and a spread makes it smaller. For the compensation tracks: the craft's push on the casing fades over 30, 90 or 300 km in place of ending at one place. For the preparation 30 to 45 minutes ahead: nothing. The ring loses the same 618 MN, and its shapes answer over minutes to hours, so a spread of seconds is sudden for them. The hand reasoning is right. For a release that is not in the plan, a spread was not run. It would give the controllers the time of the spread to learn of it.

**The spread that serves the ring best, with the lines counted:** none is needed for a planned release. If one is wanted, 1 second: 1.7 t of line, 1.6 t of store and motors of about 280 t take a third off the gap error.

## Part E. One table

Log: `partE_one_table.txt`. The table and my reading are at the top of this report.

**The loading places for row 4** (FORMULA Q1, Part P's rows sized for the weight alone). Over the first 615 m: four rows of fed coils in the floor, pushing, with 328 kA-turns in a coil side on each side and 1.0 T. Under the craft, 12 kg of magnets on each meter for the weight only (3 t). In the floor, 151 kg of track on each meter of that 615 m at 70 K, 93 t at each loading place. The gap holds itself there, and the motors center the sled by control.

## What was not run, and what is not shown

1. **The control of the gap from the track's side** above the orbital velocity. Part B gives its times, its energy and its power. No run in time was made. This is the largest open item for Paul's arrangement.
2. **The loss in the track's tape as the craft passes** is an estimate at the most, for a single tape with the whole field across it. The real winding, with its tapes stacked and partly along the field, was not worked out. Nor were the joins' heat on the sled beyond an order of size.
3. **No field calculation** of Paul's rows was made. The rows are sheets of current with the windings' depth, the same all along the track. The floor's edges, the rows' ends at the front and back of the craft, and the U's walls are left out.
4. **The forces inside the windings,** their struts and their cryostats. The mass rule (tape times 2.3) is round 37's and is not a design.
5. **A spread release as a release of its own** in round 35's model, and any spread for a release that is not in the plan.
6. **The launch with the sled's magnets at 70 K** (284 t more), and the launches with the walls' centering magnets (16 t) or with spool motors on the sled.
7. **The walls' null-flux ladders** for centering are scaled from round 42's, not sized. The motors' control of the sled's place across the track was not run, and neither was the motor at 150 degrees.
8. **Rows of two pitches** that make the gap hold itself above the orbital velocity: FORMULA only.
9. **The dampers:** the wall's waviness is assumed, the ladders' own damping is left out, and the casing's movement is taken from one figure of round 35's model. The eddy-current damper's magnet is not designed.
10. **The spools** as machines, their heat store, and the lines' attachment to the craft.
11. **Converters** for charging and trimming the track's coils are given as power only.
12. **The lunar ring and the light ring** were not looked at.
13. **Cost.** 2.8 billion km of tape around the ring at 70 K is not weighed against anything.
14. **No deployment** was run, by Paul's ruling.

## Every assumed figure

| Figure | Value | What it does |
|---|---|---|
| Cryostat walls between the two windings | 40 mm (20 mm each side) | Sets the 140 mm from winding to winding at 100 mm of room |
| Floor width, rows, pitch | 4 m, four rows, 1.0 m (0.5 m also shown) | The brief's hand figure; the pitch sets the response time |
| Coil side width | 0.6 of the pitch | The windings' shape |
| In hand on the currents | 1.25 | Round 37's margin |
| Tape at half of its limit | 0.5 | Chapter 7's rule |
| Formers, cryostat, carriers | tape x 2.3 | Round 37's rule; sets every magnet and track mass |
| Heat through a cryostat wall | 1.25 W/m2 | The book's rule for the sled, used for the track too |
| A row's cryostat | 0.9 of the pitch wide, 30 mm of wall above and below | 8.1 m2 on each meter of ring |
| Cold plant | work = heat x (400 - T) / T / 0.05 | `lim_config.py`'s rule |
| Bare sled's magnets in P | 5 kg/m | Mostly cryostat |
| Soldered joint | 50 nano-ohm for a tape | How long a ladder of tape holds a standing sled |
| Cryostat on a ladder's wall | 20 mm and 5 kg/m2 on each face | Part A item 3 |
| Tapes edge on to the field | a tenth of the flat loss | Part A item 4 |
| Heat capacity of tape near 70 K | 200 J/kg/K | How far a pass warms it |
| LIM wave pole pitch, plate height | 0.5 m, 0.5 m | Part W item 2 |
| Plates' resistivity, density, heat capacity | handbook orders | Part W item 2 |
| Wall waviness | 3 mm at every wave length | Part C's runs |
| Copper in a voice coil | 5 A/mm2 in 1 T | Part C |
| Line density | 1,700 kg/m3 at 12.5 GPa | Part R |
| Heat store | 2.0 MJ/kg | Part R |
| Superconducting motor | 20 kW for a kilogram | Part R; UNVERIFIED |

## Book checks (reported, nothing edited)

Nothing about the sled's bearing goes into the book until Paul has ruled. These are the places a ruling would touch.

**Stands whatever the ruling:**

1. **Any sentence that says superconducting coils have no loss in a changing field.** A tape loses heat whenever the field across it changes, and the heat leaves in the cold. Worth a look wherever the book leans on "no eddy currents" for a superconducting winding near moving magnets.
2. **Section 10.1 on what centers the sled.** A synchronous motor with no iron pulls the sled toward its own wall at the book's 30 degrees. Two walls cancel in the middle and pull the sled off it once it moves. If the text says or implies that the motors hold the sled to the middle, it needs the control stated.
3. **Section 10.2, the release.** The planned release leaves a gap error of 0.82 mm at the craft in round 35's model for the 5,000 t craft on 200 m. A spread of seconds does not change the preparation 30 to 45 minutes ahead.

**If Paul rules for his arrangement P:**

4. Section 10.1's bearing: fed coils in the floor of a U, 100 mm of room, the track pushing below the orbital velocity and pulling above it, with the control on the casing.
5. The track's mass and the ring that carries it (Part P item 8), kept inside the mass driver's chapter by his ruling of 14:06.
6. The cold plant for the track, and the track's temperature.
7. The sled's mass and the launch time: 3,623 t, 8,623 t loaded, 159.6 minutes.

**If Paul rules for row 4 (ladders, with a fed floor at the loading places):** round 42's book checks for D stand, with "wheels at the loading places" replaced by the fed floor.

## References

No new sources were looked up in this round. The formulas rest on round 42's sources and on three standard results, cited from memory and not looked up again:

1. Earnshaw, S., "On the nature of the molecular forces which regulate the constitution of the luminiferous ether", Transactions of the Cambridge Philosophical Society 7 (1842) 97 to 112.
2. Norris, W. T., "Calculation of hysteresis losses in hard superconductors carrying ac: isolated conductors and edges of thin sheets", Journal of Physics D: Applied Physics 3 (1970) 489.
3. Brandt, E. H. and Indenbom, M., "Type-II-superconductor strip with current in a perpendicular magnetic field", Physical Review B 48 (1993) 12893.

Two figures are marked UNVERIFIED because they are from memory: the mass of hydraulic dampers of 250 to 500 kN, and the power for a kilogram of a superconducting motor.

## Files

- `tools/round43_track_coils.py`: the tool (parts P, A, B, W, C, D, REL, R, E).
- `docs/round43_derivations_2026-12.md`: formulas Q1 to Q9.
- `docs/round43_track_coils_and_dampers_2026-12.md`: this report.
- `runs/round43_logs/`: one log and one json for each part, and `release_step.pkl` (round 35's planned release for this craft). The folder `runs/` is not in the repository.
