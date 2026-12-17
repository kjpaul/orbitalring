# Round 52: the carried sled at the loading place, across the track, and on its way back

Report for Paul, 17 December 2026. Brief: `Vol_III/Claude_Code_instructions_round52_carried_sled_loading_place_and_return_2026-12-16.md`. Tools: `tools/round52_body.py` (the engine), `tools/round52_carried_sled.py` (Parts A and B), `tools/round52_return.py` (C and D), `tools/round52_launch.py` (E and F). Formulas: `docs/round52_derivations_2026-12.md` (N1 to N12). Logs: `runs/round52_logs/`.

This round is about the mass driver's sled only: its bearing on the null-flux ladders, the coils in the floor at the loading place, and the empty sled's return. Nothing in the book is edited and no existing tool is changed. Every result is marked SIM (a run), FORMULA or ASSUMED. I made every run myself. The lookups for Part F came from a helper's notes (`runs/round54_logs/lookup_notes.md`, item L12).

**What is where.** On the casing: two upright walls, each with an aluminum ladder in it; between them, at the loading places, the floor with its superconducting coils in nitrogen; on both sides the motor's stators. On the sled: the ladders' magnets on both faces of each wall, hydrogen-cold, on carriers with a spring and a damper; small magnets underneath that face the floor; the motor's field coils. "The heavy magnets" are the ones under the spacecraft, 240 m of them. The spacecraft is at the rear of the sled, as you ruled.

## The plain answer

**1. The lift and the hand-over work on the carried sled (SIM).** The sled rises in 28 seconds without bouncing, runs on the floor to 80 m/s, and the ladders have all of its weight at 120 m/s. The magnets then ride 2.7 mm low under the spacecraft and 4.0 mm along the rest. The floor in nitrogen is 286 t.

**2. NEW: the taller magnets have lost the ladders' hold across the track.** With round 45's magnets, 0.5 m high, the ladders centered every part of the sled a little. With magnets 0.8 m high they push the long light part of the sled weakly toward a wall, up to about 24 km/s (SIM, by three methods). Under the spacecraft the hold is a sixteenth of what it was. So the sled is held sideways by the motor and by nothing else, for almost the whole launch.

**3. NEW: the motor does not have to pull the sled to its walls. Run the other way it pushes it to the middle, for the same thrust and less voltage.** Rounds 43 and 48 assumed that it pulls. `lsm_simulation.py` works out its voltage for a motor that pushes, so the 83 kV in the book already belong to it. The same motor pulling would need 118 kV, above its 100 kV limit. So this costs nothing. What it needs is inverters that steer the current by the sled's measured place. It does not replace the control, because it is a spring with no damper, but it takes the urgency out: if the control fails at 5,500 m/s, a pulled sled is at a wall within a second and a half and a pushed one is not.

**4. The empty sled, as it is after a launch, cannot brake to a stop (SIM).** Its heavy magnets sit on a light frame, and between 122 and 391 m/s the ladders feed their bounce. It doubles in 0.04 seconds and is lost. It can be held for as long as you like at 400 m/s and above, so your "well above 200 m/s" stands if it means 400.

**5. The best cure is simpler than either of yours: the same spring and damper, set softer for the way back.** With the spring at a quarter and the damper at a thirtieth of the launch's setting, the light frame swings against the magnets and takes the bounce out, at every speed. Your two remedies also bring the sled home, but only just: the current has to come down to a tenth, or the magnets have to stand 300 to 400 mm further off, and they still swing by 85 to 100 mm. Running the current down and up again would also boil about 550 kg of hydrogen each time, ten times what the launch takes.

**6. The landing strip is 16.2 km long, at 1.5 times the need.** A launch facility has 548 t of floor coils and a landing strip 307 t. Spread over the ring each is about a hundredth of a kilogram on a meter. Each takes 0.3 MW of cooling, which is 28 MW of compressor by the book's rule and 5 MW by plants as built.

**7. Four landing zones are about enough.** They cut a light launch from 87 to 31 minutes in flight. More zones gain little. The heaviest launch hardly changes.

**8. A parked sled can be moved aside by the floor, if the floor's coils are built to move their pattern sideways.** The move itself takes 10 to 20 seconds. What is in the way is the wall and the stator on one side, 10 km of them. They have to fold or sink, or the sled leaves endwise on a side track, which takes 17 minutes and leaves each wall open over about 200 m.

**9. The magnets that face the floor should be narrow.** With coil sides 0.10 m wide in place of 1.2 m they have a seventh of the cold surface, weigh less, and make the floor lighter too. The sled's hydrogen for the heaviest launch, with them counted, is 84 kg, and 3.4 t of nitrogen. As laid out now it would be 237 kg and 10.2 t.

**10. Round 45's strand formula is three times too low, not cautious (Part F).** The ladder's strands have to be 0.05 mm, not 0.1 mm, for round 50's heat and drag to stand.

**11. The whole launch holds in time (Part E, SIM).** For 167 minutes, with waves of 1 mm in the walls, the sled stays on the ladders. At the release the spacecraft's part rides 44 mm off the middle and the light part 62 mm, and the push is greatest at 120 mm. Across the track it never strays by more than 9 mm with the motor's control on. The loss of a third of the magnets at the release is held. A kilometer of open ladder is not.

### What waits for Paul

1. **The motor across the track.** Should the book say that the motor is run so that it pushes the sled to the middle? I recommend it. It costs no thrust and no voltage. The book's Chapter 9 has the sled's poles pulled along by the stator's, at 60 degrees, and that picture would change.
2. **The bounce of the empty sled.** A spring and damper with two settings (recommended), or the magnets moved 300 to 400 mm away?
3. **How many landing zones.** I would take four to eight. With eight, the nearest is never more than 5,560 km ahead and a sled that misses one is at the next in 18 minutes.
4. **The parked sled.** A wall and a stator that fold over 10 km, or a side track with a switch?
5. **The strands of the ladder:** 0.05 mm in place of 0.1 mm.

### The spacecraft at the rear: what changes

Rounds 37 to 48 had it in the middle. I ran the lift and the hand-over both ways.

- **Round 50's carried row does not change.** The magnets, the tape, the field, the mass and the cold are all set by the load on each meter, which is the same. Nor do the launch time, the floor's mass or the fault table.
- **The ladders' hottest place moves.** At the rear it is 990 m from the sled's tail, 2.8 K (4.1 K in the hottest metal). In the middle it was at 5,860 m, 3.0 K.
- **The floor's heavy length moves** to the rear end of the loading place, the first 1,015 m.
- **The frame is in tension all along (FORMULA).** It pulls the spacecraft with 46.2 MN at the start, which is the weight of 4,710 t at sea level, or 292 MPa in the frame's carbon fiber if all of it carries. In the middle it would be 23.1 MN of pull ahead and 23.1 MN of push behind, and a thin frame can buckle under a push. The rear is better.

## Part A. The lift and the hand-over

**The sled and its floor.** Mass on each meter: 25,946 kg under the spacecraft (200 m), 946 kg on the 20 m of heavy magnets beyond each end of it, 390 kg along the rest. The sled is 4,033 t, loaded 9,033 t. Launch 167.2 minutes, braking 74.6 (SIM).

| | This round, Theva AP in nitrogen at 70 K | Round 48's floor for round 45's sled |
|---|---|---|
| Coils under the spacecraft | 177 kg on a meter, 365 kA-turns | 170 kg, 369 kA-turns |
| Coils under the rest | 10.9 kg, 45 kA-turns | 10.5 kg, 44 kA-turns |
| The whole floor | 286 t, 124 t of it tape | |
| Length for the launch | 10,775 m | 10,781 m |
| Heat at 70 K | 200 kW | |
| Compressors, the book's rule; as built | 18.8 MW; 3.1 MW | |

(FORMULA, the tape's lowest measured value over the angles.) In hydrogen at 20 K the same floor would be 30 t and would take 29.5 MW by the book's rule, so your ruling for nitrogen costs mass and saves power.

**The sequence (SIM).** The stators come on first. The floor's current rises over 2 seconds. The sled is within 5 mm of the middle line after 17 seconds and within 1 mm after 28 (round 48: 23 and 38). Then the thrust starts.

| Time | Speed | Floor carries | Magnets under the spacecraft | Magnets of the rest | Ladders' drag |
|---|---|---|---|---|---|
| 0 s | 0 | all | 0.2 mm | 0.4 mm | 0 |
| 8.7 s | 80 m/s | all | 0 | 0.1 mm | 0 |
| 10.9 s | 100 m/s | half | 1.4 mm | 2.0 mm | 26 kN |
| 13.0 s | 120 m/s | nothing | 2.7 mm | 4.0 mm | 84 kN |
| 21.1 s | 195 m/s | nothing | 2.6 mm | 3.9 mm | 51 kN |

**What changed against round 48, and why.** The magnets ride lower (2.7 mm against 1.7 mm), because the taller, weaker magnets make a softer spring: 66 MN/m for each meter against 105. The lift is quicker, because they also brake less on the standing ladders. The ladders warm a little more, 2.8 K against 2.3 K.

**Every run (SIM)**, with the motor taken to pull, as in round 48. Room: 50 mm to a wall.

| Run | Magnets, craft and rest | Across, craft and rest | Outcome |
|---|---|---|---|
| As designed | 2.7, 4.0 mm | 0, 0 | held |
| 1 mm off the middle; control 20 ms late | 2.7, 4.0 | 1.0, 1.0 | held |
| Control 50 ms late | | 1.0, 50 | at a wall 0.75 s after the thrust starts (round 48 still held) |
| Control 100 ms late | | | at a wall while it stands |
| No control | | 50, 50 | at a wall 3.4 s after the floor comes on; doubling time 0.17 s |
| Set down 20 mm off | 2.7, 4.0 | 20, 20 | held, with all that the motor has (9.6 kN on a meter, 980 kg at sea level) |
| Side push of 1 MN for 1 s (102 t at sea level), standing | 2.7, 4.0 | 7.2, 7.0 | held |
| The same at 40 m/s | | 50, 41 | at a wall |
| Floor 3% strong or weak under the spacecraft | 12, 10 to 11 | 0, 0 | held |
| No dampers | 3.0, 171 | 0, 0 | lost at 156 m/s |
| Hand-over from 120 to 160 m/s | 2.7, 4.0 | 0, 0 | held, 2.1 K |
| Half the time step; pieces of 5 m | 2.7, 4.0 | 0, 0 | the same |
| No stiffness from the spacecraft, stretches of stator of 100 m | | 50, 5 | at a wall while it stands |
| The same, stretches of 50 m | 86, 15 | 0.3, 0 | **lost at 147 m/s** |

The last row is worse than round 48 had it. The 20 m of heavy magnets beyond each end of the spacecraft have only a light frame on them, and they bounce as the empty sled's do (Part C). So the spacecraft's cradle has to be stiff over all 240 m, or those end magnets need the soft setting of Part C.

## Part B. The hold across the track

**The finding, made again in time (SIM).** The launch from 5,500 to 8,500 m/s, 455 seconds, through the orbital velocity. The line of the stators and of the walls waves by 1 mm at each of six lengths from 300 m to 100 km [ASSUMED].

| The motor | Control | Most across: spacecraft, rest | Outcome |
|---|---|---|---|
| Pulls the sled to its walls (rounds 43 and 48) | on | 0.6, 1.2 mm | held |
| Pulls | off | | at a wall in under 2 s; doubling time 0.26 s |
| Pulls | stops at 6,900 m/s | | at a wall 1.5 s later |
| At 90 degrees, neither | off | | at a wall after 100 s |
| **Pushes the sled to the middle** | off | 22, 11 mm | **held** |
| Pushes | on | 0.5, 0.8 mm | held |

Round 48 was right that nothing but the motor holds the sled near the orbital velocity. For the carried sled it is worse than round 48 had it, and over more of the launch:

| Speed | Ladders' hold under the spacecraft | Ladders' hold along the rest | The motor's own pull, if it pulls |
|---|---|---|---|
| 120 m/s | 6.5 kN/m | -0.02 kN/m | 2.5 kN/m |
| 4,000 m/s | 2.3 | -0.01 | 2.5 |
| 6,988 m/s, orbital velocity | 0 | 0 | 1.8 |
| 10,000 m/s | 5.9 | -0.02 | 1.3 |
| 20,000 m/s | 240 | -0.5 | 0.6 |
| 25,000 m/s | 690 | +0.5 | 0.5 |
| 30,000 m/s | 1,750 | +9.2 | 0.4 |

(For each meter of sled and each meter off the middle. Minus: toward a wall.) With round 45's 0.5 m magnets the rest of the sled had +0.5 kN/m at 120 m/s and held itself from 11.4 km/s. The reason for the minus is geometry: the rails now lie close to the middles of tall coils, where the field falls off the wrong way for centering. Bringing the rails closer together or further apart would give some of it back, at a cost in lift (`partLAD_ladder.txt`). None of those brings the hold near the motor's pull at the hand-over.

### 1. Control by the motor alone

- **What it asks of the supply.** The force is small, 0.2% of the thrust in the passage. The rating of the inverters does not change. The two walls' currents have to be turned apart, stretch by stretch.
- **The length of a stretch and the delay (SIM).** On the floor, with a stiff spacecraft: stretches of up to 100 m, read and answered within 50 ms, or 20 to 30 ms for stretches of 20 to 50 m. If the spacecraft gives no stiffness: 50 m. Longer stretches do not see the sled's bends and lose it. On the ladders at 7 km/s: up to 200 m, within 100 ms.
- **A lost stretch (SIM).** On the ladders a stretch of up to 2 km that is simply dead does no harm at any speed tried: with no current it does not pull either, and the sled drifts 1 to 3 mm. 10 km dead at 1,000 m/s lets it drift 17 to 24 mm. **On the floor, more than 100 m dead loses the sled in 1.2 seconds**, because the floor itself pushes it off.
- **What it puts on the ring:** nothing but sensors and the right to steer each stretch by itself. On the sled: nothing.

### 2. The motor run so that it does not pull

| How it is run | Thrust for the same current | Sideways | Coil voltage at 30 km/s |
|---|---|---|---|
| 60 degrees, the stator attracts the sled | 1.00 | pulls to the walls, 2.5 kN/m on each meter | 118 kV |
| 90 degrees | 1.15 | nothing | 102 kV |
| **120 degrees, the stator repels the sled** | **1.00** | **pushes to the middle, 2.5 kN/m** | **83 kV** |

(FORMULA.) So the cost in thrust is nothing, and the voltage is lowest. Round 53's field run in three dimensions agrees: the two fields partly cancel at the stator's face. What has to be true is that the current follows the sled's measured place. A motor fed at a set frequency would fall out of step past 90 degrees, as the book's Section 9.3 says. One whose inverters are told where the sled is does not.

**What it does not do (SIM).** It is a spring with no damper. The sled swings on it once in 2.5 seconds, and waves in the stators' line push that swing up as the speed passes each wave's own pace. With 1 mm waves and no control at all the sled is at a wall at 1,800 m/s. A control that only damps is enough, and it may be slow, but its stretches still have to be 100 m or less to keep the sled within a few millimeters. On the floor the push is far too weak (2.5 kN/m against 372 under the spacecraft), so there the quick control of item 1 is needed in any case.

**What it puts on the ring and the sled:** nothing.

### 3. Ladders that hold with no control

**a. A ladder lying flat on the deck, with split magnets above it (SIM).** It works from about 120 m/s to the release, and at the orbital velocity as well, because its hold does not depend on the load. It does not work at rest or at the loading place below about 50 m/s.

| Full hold | Magnets on the sled | Aluminum on the ring | Hold at 10, 30, 80, 120 m/s |
|---|---|---|---|
| 25 kN/m on each meter | 2.4 kg on a meter, 24 t in all | 4.1 kg on a meter, 180,000 t around the ring | 1.8, 9.5, 20, 23 kN/m |
| 10 kN/m | 1.4 kg | 4.1 kg | 0.7, 3.8, 8.1, 9.1 |

With 25 kN/m and no control, against a motor that pulls, the sled passes the orbital velocity 17 mm off at the most. From 150 m/s it is at a wall at 1,260 m/s, because this ladder too is a spring with no damper. It needs dampers of its own. With 10 kN/m it is lost in the passage.

**b. The two walls' ladders joined.** This does not work, at the loading place, below the hand-over or at the orbital velocity (SIM of the flux). A join can carry only what a sideways move puts into the ladders. Around a cell that is nothing, because the two halves of each magnet cancel at any distance. Along the rails it is next to nothing, because one face comes closer as the other goes away. It works on the SCMaglev because its magnets are not split and sit on one side.

**My reading.** Run the motor so that it pushes. Keep the control, in stretches of 50 to 100 m. Let the floor's coils help at the loading place: with a floor that can push sideways with a tenth of the weight it carries, a dead stretch of any length is held there (1.0 mm), and so is the side push of 1 MN at 40 m/s that the motor cannot hold (7 mm, SIM). The flat ladder is a third line if you want one that needs no control above 120 m/s.

## Part C. The empty sled on its way back

### 1. Staying up, and the bounce

**The ladders carry it down to 3.7 m/s (FORMULA).** Their heat sets the practical limit: 20 K in a pass at 42 m/s. Holding the sled up costs the motor 5 MW at any speed from 100 to 1,000 m/s, and 2 MW at 4,000 m/s. That is nothing beside its 416 GW.

**The bounce.** In the spacecraft's place 576 kg of magnets sit on 371 kg of frame. Round 48's model said 130 to 700 m/s for the old magnets. For the carried ones:

| Speed, m/s | 100 | 120 | 150 | 200 | 250 | 300 | 400 | 700 | 1,000 |
|---|---|---|---|---|---|---|---|---|---|
| Growth in a second (minus: it dies) | -7.5 | -0.6 | +11.8 | +15.5 | +8.3 | +3.6 | -0.2 | -2.7 | -3.3 |

It grows from 122 to 391 m/s. Braking through that band takes 13 seconds, and the bounce would double 137 times over. So no start is small enough. **The lowest speed at which the sled can be held for long as it is: 400 m/s.**

**A correction to round 48's runs.** Its time step took about 10 in a second off such a bounce. Its empty sled was lost at 174 m/s in the run. With the step put right it is lost at 218 m/s. The findings for the loaded sled do not change, because that bounce dies anyway. This round's engine works in second order and agrees with the formula within 4% (derivations N2).

**The remedies (FORMULA for the growth, SIM for the run from 1,000 m/s to rest and the set-down).**

| Remedy | Fastest growth | Doublings while braking | In the run |
|---|---|---|---|
| None | +16.6 /s | 137 | lost at 274 m/s |
| **Paul: current to 50%** | +9.4 | 67 | lost |
| to 30% | +5.5 | 35 | lost |
| to 10% | +1.1 | 6 | home, swinging 90 mm (the push is greatest at 125 mm) |
| **Paul: magnets 100 mm further off** | +10.0 | 74 | lost |
| 200 mm | +5.1 | 33 | thrown past the greatest push; came back by luck |
| 300 mm | +2.2 | 13 | home, swinging 100 mm |
| 400 mm | +0.9 | 5 | home, swinging 85 mm |
| 480 t of weight in the spacecraft's place | +3.5 | 8 | home, 40 mm |
| 960 t | +0.1 | 0 | home, 2 mm |
| The damper alone set softer | +11.9 at best | | not enough |
| **Spring at 0.25 and damper at 0.03 of the launch's setting** | **-2.0: it dies at every speed** | **0** | **home, 1.4 mm; 14 mm with walls ten times as wavy; the same from 5,000 m/s** |

Why the soft setting works: the frame becomes a weight that swings against the magnets and takes their bounce out. With that spring any damper between 0.02 and 0.08 of the launch's will do. Under the loaded sled the same setting would be wrong (the spring would give 165 mm at the release, and the bounce would grow), so there have to be two settings, changed when the spacecraft has gone. A hydraulic unit with a valve and a second gas spring could do that [SPECULATIVE; not designed].

**What running the current down costs (SIM for the field, FORMULA for the heat).** The heavy magnets hold 1.9 GJ. Each change of their field makes heat in the tape itself: 122 MJ for going down to a tenth, which boils 274 kg of hydrogen, and as much again on the way up. How fast it could be done without warming the winding past its limit was not run. Moving the magnets away makes no heat.

### 2. The stop and the strip

| | Length |
|---|---|
| The launch: the sled's 10,000 m and 775 m to 120 m/s | 10,775 m |
| The stop: 10,000 m and 349 m from 120 m/s at 20.7 m/s2 | 10,349 m |
| **The strip, 1.5 times the longer** | **16,160 m** |

That leaves 6,160 m to stop in, 18 times what the motor needs. The sled could stop at 1.2 m/s2, or come down anywhere along it.

| | Coils | Mass | Heat at 70 K | Compressors: book's rule; as built |
|---|---|---|---|---|
| A launch facility | 1,520 m at 177 kg on a meter, 14,640 m at 19 | 548 t, 238 t of it tape | 298 kW | 28.1 MW; 4.7 MW |
| A landing strip only | 16,160 m at 19 kg on a meter | 307 t, 134 t of it tape | 297 kW | 28.0 MW; 4.7 MW |

(FORMULA.) The 19 kg let the empty sled stop anywhere, with its heavy magnets over any part of the strip. Each strip adds 0.007 to 0.012 kg to a meter of ring as a mean. On its own 16 km it adds 19 kg to a meter, or 177 over the first 1.5 km of a launch facility.

### 3. What several landing zones save

The book has no number of loading stations. It has "perhaps 10 to 20" ground stations for trolley cars (Section 11) and launch stations "anywhere around" the ring (Section 18). So the results are given against the number, evenly spaced (SIM for the launch and the braking, FORMULA for the coast and the cold, the sled's magnets as in Part D).

| Zones | Apart | Light launch, 500 t to the Moon: coast, in flight | Hydrogen, nitrogen | Heaviest launch: coast, in flight | Hydrogen, nitrogen |
|---|---|---|---|---|---|
| 1 | 44,473 km | 60 min, 87 min | 29 kg, 1.14 t | 16 min, 258 min | 84 kg, 3.37 t |
| 2 | 22,237 km | 23, 50 | 16, 0.65 | 3, 245 | 80, 3.20 |
| 3 | 14,824 km | 11, 38 | 12, 0.49 | 8, 249 | 82, 3.26 |
| **4** | 11,118 km | **4, 31** | **10, 0.41** | 3, 245 | 80, 3.20 |
| 8 | 5,559 km | 4, 31 | 10, 0.41 | 0.3, 242 | 79, 3.16 |
| 24 | 1,853 km | 1, 28 | 9, 0.37 | 0.3, 242 | 79, 3.16 |

The figures jump a little, because what counts is where the braking happens to end. The Anomaly's sector is 14,200 km of the ring. With four zones one or two fall inside it and would be landing strips with no people.

### 4. A sled that misses a zone, or a zone that is not ready

The sled should decide before 120 m/s, where the hand-over to the floor begins. Until then it is on its ladders and can go on. Holding at 1,000 m/s it uses 20 kg of hydrogen and 0.78 t of nitrogen in an hour. Speeding up and braking again is far better (FORMULA):

| Zones | To the next, held at 1,000 m/s | Sped up and braked again |
|---|---|---|
| 1 | 12.4 hours, 243 kg of hydrogen | 62 min, 20 kg, up to 19 km/s |
| 4 | 3.1 hours, 61 kg | 26 min, 9 kg |
| 8 | 93 min, 30 kg | 18 min, 6 kg |
| 24 | 31 min, 10 kg | 10 min, 3 kg |

So the sled needs a reserve of about 10 to 20 kg of hydrogen and 0.4 to 0.8 t of nitrogen for one missed zone with four to eight zones. The motor can hold it up for as long as the cold lasts.

### 5. Moving a parked sled aside

The sled straddles the two ladder walls, and the stators stand beside it. Three ways (FORMULA):

- **Lifted over the walls.** It has to rise 0.83 m. The floor's push there is a quarter of what it is at the working height, so the floor's and the sled's magnets would each need 1.9 times the ampere-turns. And it would still have the stator's 2 m wall in its way. I would not.
- **Sideways, pushed by the floor.** Yes, as you thought, with one condition: the floor's coils, which run along the track with a pole every 2 m, have to be fed apart from each other, so that their pattern can be moved across. The sled follows it. Five degrees behind it feels 0.7 m/s2: 18 kN on each meter under the spacecraft, 6.3 MN on a loaded sled, which is the weight of 640 t at sea level. 12 m take about 10 seconds. In practice it would be done in a minute. The pattern has to follow the sled's measured place, because the sled runs off a standing pattern with a doubling time of 0.18 s. The tape takes at most 23 MJ for it, 113 kg of nitrogen.
  - What has to go: both ladder walls where they cross the sled's way, and the stator on that side, over the sled's 10 km. They have to fold down or sink into the deck and come back true to a millimeter, because the passing launch needs them. The Japanese SCMaglev has switches in which only the side walls of its channel are moved, left and right or up and down; its other kind takes 30 seconds (lookup L11). Those are tens of meters long, not 10 km. [SPECULATIVE at this length.]
  - How wide: the sled needs about 10 m [ASSUMED], so the floor is about 20 to 22 m wide for one line and one place beside it.
- **Endwise, as a train leaves a line.** A side track that leaves in curves of 5 km moves the sled 12 m aside over 490 m. Its frame is strained by 0.08%, which is nothing. Each wall that it crosses is open over about 200 m, and round 50 found that 300 m of open ladder is held even at 30 km/s. At 10 m/s the sled is clear in 17 minutes. This needs no moving wall, only floor under the opening. It is what I would look at first.

## Part D. The magnets that face the floor

(FORMULA: round 44's sizing with the width of the coil sides left free, the Theva AP tape at 20 K, round 50's figures for the cold.)

| Width of a coil side | On the sled | The floor under it | Cold surface | Heat at 20 K, at the shield | Hydrogen, nitrogen, heaviest launch |
|---|---|---|---|---|---|
| 1.20 m, as laid out | 18.2 t | 286 t | 102,400 m2 | 5.1 kW, 103 kW | 178 kg, 8.0 t |
| 0.40 m | 12.8 t | 224 t | 38,400 m2 | 1.9 kW, 39 kW | 67 kg, 3.0 t |
| 0.20 m | 11.5 t | 216 t | 22,400 m2 | 1.1 kW, 23 kW | 39 kg, 1.8 t |
| **0.10 m** | **11.6 t** | **229 t** | **14,400 m2** | **0.7 kW, 15 kW** | **26 kg, 1.1 t** |
| 0.20 m, a pole every 4 m | 8.5 t | 172 t | 11,200 m2 | 0.6 kW, 11 kW | 20 kg, 0.9 t |

- **Narrow sides win on every count.** The field at the tape rises from 0.6 to 2.0 T, which the tape stands easily.
- **Fewer cryostats:** poles 4 m wide save a little more, and hold the gap with 81% of the stiffness.
- **One flat cryostat** under all 8 m has more surface, not less.
- **Letting them warm after the hand-over does not pay.** Cooling them again from 70 K boils 92 kg of hydrogen. Keeping them cold for the whole flight takes 26 kg.

**The sled's cold for the heaviest launch, 258 minutes in flight, behind a nitrogen shield:**

| | Hydrogen | Nitrogen |
|---|---|---|
| The bearing's magnets alone (round 50) | 59 kg | 2.2 t |
| With the floor-facing magnets as laid out | 237 kg | 10.2 t |
| **With them 0.10 m wide** | **84 kg** | **3.4 t** |

The floor of Part A and the strips of Part C are for the 1.2 m layout. With narrow sides they would be about a fifth lighter. That was not worked through again.

## Part E. What round 50 left for the carried layout

Log: `partE_the_rest_of_round_50.txt`, `partE.json`.

### 1. The whole launch on the ladders, in time

SIM: all 1,000 pieces of the sled, both ways across at once, from 120 m/s to 29,990 m/s, 167 minutes of launch. The walls wave by 1 mm at eight lengths toward the casing (300 m to 1,000 km) and at six lengths across the track (300 m to 100 km). The control of the motor is on.

**The sled holds all the way.** It was run twice: once with round 45's damper and a motor that pulls, and once with a damper sized for this sled and a motor that pushes to the middle. The two agree within a millimeter or two toward the casing.

| Time | Speed | Off the middle toward the casing, under the spacecraft | The same, along the rest | Across the track, the largest | Drag of the ladders |
|---|---|---|---|---|---|
| 0.4 min | 204 m/s | 5.7 mm | 7.0 mm | 2.9 mm | 84 kN |
| 1.8 min | 1,000 m/s | 6.5 mm | 9.0 mm | 1.9 mm | 12 kN |
| 9.0 min | 5,000 m/s | 7.3 mm | 8.9 mm | 0.8 mm | 1 kN |
| 16 min | 8,000 m/s | 7.8 mm | 7.5 mm | 0.7 mm | 1 kN |
| 45 min | 15 km/s | 12.7 mm | 19.9 mm | 1.5 mm | 8 kN |
| 77 min | 20 km/s | 20.6 mm | 30.8 mm | 2.8 mm | 24 kN |
| 118 min | 25 km/s | 34.0 mm | 46.3 mm | 6.6 mm | 48 kN |
| 166 min | 29.9 km/s | 43.7 mm | 61.9 mm | 2.1 mm | 83 kN |

The figures are for the motor that pushes, each the largest within 20 s of that moment. The greatest push of the ladders comes at 120 mm toward the casing, so at the release the light part of the sled is at half of it. Across the track the largest in the whole launch is 8.8 mm, and the control never uses more than 0.56 kN on a meter (57 kg at sea level). The drag does not have the strands' own eddy currents in it.

### 2. The damper sized for this sled

FORMULA. The damper that takes the loaded sled's bounce out fastest is 2.02 MN s/m on each meter. Round 45's is 1.33. The gain is small: 8.1 against 6.7 for the rate a second at which a bounce dies.

**The fault table with each** (SIM, 10 s at the release, 30 km/s, margin 2.0). The largest offset of any carrier. The push is greatest at 125 mm in this model.

| | Round 45's damper | Sized for this sled | Half of that |
|---|---|---|---|
| Still walls, steady load | 49 mm | 49 mm | 49 mm |
| Walls waving 3 mm at the bounce's own length | 55 mm | 53 mm | 56 mm |
| The load swinging by 10% | 67 mm | 63 mm | 71 mm |
| Both together | 73 mm | 68 mm | 78 mm |
| A fifth of the magnets lost at the release | 69 mm | 69 mm | 69 mm |
| **A third of the magnets lost** | **93 mm** | **94 mm** | **92 mm** |
| A third lost, and walls waving 3 mm | 95 mm | 95 mm | 96 mm |
| Two fifths of the magnets lost | 115 mm | 117 mm | 115 mm |
| 100 m of ladder open | 57 mm | 55 mm | 58 mm |
| 300 m of ladder open | 73 mm | 69 mm | 77 mm |
| 1 km of ladder open | lost at 2.1 s | lost at 2.1 s | lost at 2.1 s |

**The loss of a third of the magnets is held,** with 31 mm to spare. Two fifths leaves 8 to 10 mm, which is the edge. The damper hardly matters for lost magnets, because that is a steady load and not a swing. A kilometer of open ladder loses the sled with any of them.

**Keep round 45's damper.** The larger one gains 5 mm at the most.

### 3. The deck

FORMULA (round 45's L6). The magnets' lower edge stays 0.175 m above the deck. A thick aluminum deck would brake the sled with 203 kN under the spacecraft and 96 kN along the rest at 30 km/s, 299 kN in all (the weight of 30 t at sea level). That is 2.2% of the thrust at the release. Round 45 had 400 N on a meter under the spacecraft, and the taller magnets make it 846 N. The small magnets that face the floor are not in this.

### 4. The motor next door

SIM for the field, with round 48's corrected method. The distance is from a ladder's wall to the stator's face, and the stator's 2 m of height is taken from the deck upward [ASSUMED], as in round 48. Where the stator stands is not fixed anywhere. The volts are the peak in one coil of 17 turns at 30 km/s, beside the coil's own 83 kV.

| Distance | Field on the stator under the spacecraft | Round 48 (magnets 0.5 m high) | Heat added to the stator's tape in a launch | Volts in a coil |
|---|---|---|---|---|
| 1.0 m | 0.0986 T | 0.0536 T | 121% | 32.5 kV |
| 1.5 m | 0.0236 T | 0.0122 T | 7.6% | 12.6 kV |
| 2.0 m | 0.0071 T | 0.0036 T | 0.6% | 4.4 kV |
| 2.5 m | 0.0024 T | 0.0012 T | under 0.1% | 1.6 kV |
| 3.0 m | 0.0009 T | 0.0004 T | nothing | 0.6 kV |

The taller magnets double the field next door. **The stator should stand 2 m or more from the bearing's nearest wall.** At 3 m, round 43 had 22 kV in a stator coil. It is 0.6.

## Part F. Two questions on round 45

**1. Joints.** Forty is right. A rung every 25 mm is 40 rungs on a meter, and each meets each rail once, so there are 40 joints on a meter of each rail. Round 45's 80 is the number of rungs for each pole of 2 m, or the joints of both rails together. No sum in round 45 or 50 uses it.

**2. The strand.** The formula is not cautious. It is about three times too low.

- **The roundness helps.** For the same field a round strand takes three quarters of what the formula gives (looked up: pi^2 B^2 d^2 f^2 / (8 rho) against 6).
- **The field's shape hurts far more.** The formula takes the field along the ladder as one sine. It is nearly a square wave, because the magnets are 1.9 m long with 0.1 m between them. Each higher wave counts with the square of its frequency. Together they make 3.5 to 4 times as much heat under the spacecraft, and 6 to 7 times along the rest of the sled, where the magnets' windings are thinner (SIM for the field, FORMULA for the heat).
- **The rail's own current adds a little.**
- **Round 45's check was low as well.** Its run gave 1.50 times the formula, and it put that down to "both parts of the field". It is not that: up the wall there is no field at the rail's middle. The run counts only the flux of the magnets' long bars and leaves out their upright ends. I can show it: with the long bars alone the field's waves give 1.60, and the run made again with a longer row gives 1.58. With all four bars they give 3.35.

| | By round 45's formula | With everything counted |
|---|---|---|
| Round 45's 117 N/m and 4.4 K a pass (106 N and 4.2 K with the windings' real section) | 106 N, 4.2 K | 288 N, 11.5 K |
| The carried ladder under the spacecraft | 191 N, 3.7 K | 600 N, 11.8 K |

**What it does to round 50's carried row:**

| Strand | Hottest cable in a pass | In a launch | Drag of the whole sled at the release |
|---|---|---|---|
| 0.1 mm, as round 50 has it | 13.3 K | 44 K | 166 kN |
| 0.1 mm, all counted | 28.7 K | 110 K | 375 kN |
| **0.05 mm, all counted** | **13.0 K** | **42 K** | **164 kN** |
| 0.03 mm, all counted | 10.5 K | 32 K | 119 kN |

So strands of 0.05 mm bring everything back. Round 45 has a maker's list of such wire down to 0.03 mm. A rail would then have about 250,000 strands in place of 64,000 for each 1,000 mm2 halved [a count, not a design]. The same correction applies to round 45's figures for small solid pieces in the field, such as a joint's tab: they warm about three times as much as it says.

## What was not run

1. **The motor's force across the track by a field calculation.** It is round 43's formula, with either sign. Round 54 finds that the stator's thrust itself is less than the formula gives if its end runs are set back; the sideways force would fall with it.
2. **The inverters' control** that holds the angle at 120 degrees, and what happens in the first milliseconds when it fails.
3. **The motor's push toward and away from the floor.** A stator that repels the sled also pushes it up or down if it is not level with it. Not worked out.
4. **Waves in the walls at sizes other than assumed.** The swings across the track go in proportion to them.
5. **The hydraulic unit** with two settings, the time it takes to change, and the sled between the release and the change. Above 400 m/s it does not matter.
6. **Running the heavy magnets' current down** in time, and a quench on the way.
7. **The release itself** on this sled (rounds 35 and 47).
8. **The floor fed in phases.** Its extra leads, its control, and its field when neighboring coils differ.
9. **Walls and a stator that fold**, and the side track's switch.
10. **A spacecraft whose weight is uneven along it**, roll about the track's line, and the casing as a body that moves.
11. **Landing strips with Part D's narrow magnets.**
12. **Strands finer than 0.1 mm as a cable:** how it is made, how its strands are joined to a rung.
13. **No deployment, no stator cooling, no LIMs,** as the brief rules.
14. **The whole launch with a fault in it.** The faults were run for 10 s at the release only.
15. **The launch with less thrust.** Every run here has the book's 83.3 MN. Round 54 finds about 32 MN for the stator as laid out, and 64 MN with its end runs moved. Less thrust would lengthen the time on the floor and the strips.

## Assumed figures

| Figure | Value | What rests on it |
|---|---|---|
| Waves across the track | 1 mm at six lengths, 300 m to 100 km | Every swing across the track in Part B |
| Waves toward the floor on the way back | 1 mm at 300 m, 0.3 at 30 m, 0.1 at 10 m, 0.05 at 5 m | How far the remedies of Part C swing |
| The control's law, 5 ms, stretches of 100 m | Round 48's | Parts A and B; both were varied |
| The sled rests 60 mm low; the frame's stiffness; its damping | Round 48's | Part A; varied there |
| The spacecraft stiff over 240 m | | Part A; run without it as well |
| The damper under the spacecraft | Round 45's 1.33 MN s/m | All loaded runs |
| A sled 10 m wide with its magnets; 12 m to the next line | | Part C item 5 |
| The floor may push sideways with a tenth of its load | | Two runs in Part B |
| A cable half metal; its current even | Round 45's | The rail's own field in Part F |
| The heat of the floor's and the sled's cryostats, the tape at half of its limit | Rounds 42 to 50 | All masses and cryogens |

## Book checks (reported, nothing edited)

1. **Chapter 10, "The sled rides on electromagnetic suspension (EMS) bearings... Electrodynamic suspension is ruled out for the sled."** Overtaken by the ruling for the ladders.
2. **Chapter 10, "The sled hardware has a mass of about 525 kg for each meter".** The carried sled is 390 kg along most of it and 403 kg as a mean.
3. **Section 9.3 and Section 10, the load angle of 60 degrees with the sled's poles drawn along by the stator's.** The voltage in the book (83 kV) is for the stator repelling the sled. The text and the voltage describe two different motors. If the motor is to push the sled to the middle, the text should say so; if it is to attract it, the voltage is 118 kV.
4. **Section 9.3, "Past 90 degrees the thrust falls and the sled loses step with the wave."** True for a motor fed at a set frequency. Not for one whose current follows the sled's place.
5. **Chapter 10, "returns to the loading station".** Several landing zones, by your ruling. Four to eight do it.
6. **Chapter 10, "a launch to 30 km/s evaporates about 1.3 tonnes" of the sled's nitrogen.** For the carried sled: 84 kg of hydrogen and 3.4 t of nitrogen for the bearing's and the floor-facing magnets, with the coast and the braking, besides the motor's field coils.
7. **Section 10, the spacecraft "at the rear of the sled, because the sled pulls it".** Supported: the frame is then in tension all along.
8. **Any sentence that says the ladders center the sled, or hold it across the track.** Not with the carried magnets.
9. **Any sentence that gives 0.1 mm for the ladder's strands.** 0.05 mm.

## References

- Sullivan, C. R., "Optimal Choice for Number of Strands in a Litz-Wire Transformer Winding", IEEE Transactions on Power Electronics 14 (2), 1999, 283 to 291. Opened (lookup L12): the round wire and the flat strip.
- Zhu, W., Sun, Y., Chen, X., and others, "AC loss calculation for Litz wire windings in electrical machines", IEEE Transactions on Transportation Electrification 12 (1), 2026, 21 to 31. Opened, accepted version: the round wire across and along the field.
- US Patent 5,287,811, Railway Technical Research Institute, 1994, and the report of the Superconducting Maglev Practical Technology Evaluation Committee, Japan, 28 July 2009. Opened (lookup L11): the SCMaglev's switches.
- He, J. L., Rote, D. M., Chen, S. S., Argonne National Laboratory, ANL/ESD/TM-66, 1994: negative damping of bearings of shorted loops (round 48's reference).
- The repository's own: rounds 40 to 50 and 53, their tools and logs. The book's Chapters 3, 7, 9, 10, 11 and 18 were read and not edited.

## Files

- `tools/round52_body.py`, `tools/round52_carried_sled.py` (LAD CHK A B), `tools/round52_return.py` (D C), `tools/round52_launch.py` (E F). They need numba: run them with `runs/round51_logs/_venv/Scripts/python`.
- `docs/round52_derivations_2026-12.md`; `runs/round52_logs/` with a log and a json for each part and the kept runs.
