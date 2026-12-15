# Round 44: Paul's fed floor carried further, its cold, the mixed arrangement beside it, and a release that can never break the cable's bearing

Report for Paul, 15 December 2026. Brief: `Vol_III/Claude_Code_instructions_round44_fed_floor_cold_and_release_2026-12-15.md`. Tool: `tools/round44_fed_floor.py`. Formulas: `docs/round44_derivations_2026-12.md` (R1 to R7). Logs: `runs/round44_logs/`. Continues round 43 and uses its tool and its design case.

All of it is for the 5,000 t craft resting on 200 m, released at 30 km/s. It is only about the mass driver's track and sled. The book is not edited, no default of an existing tool is changed, and no deployment was run. Every figure is marked SIM (a run), FORMULA (worked from a formula in the derivations) or ASSUMED. Every outside source and figure was looked up for this round; what could not be found is marked NOT FOUND.

## The plain answer

**1. Paul's floor can hold its own gap, with no control, at every speed.** This is the main finding, and it comes out of a mistake of mine in round 43. Round 43's tool had the field energy of a row of coils twice too large. With the right figure, a length of the track's conductor that is charged ahead of the craft and then closed on itself does hold the gap, where round 43 said it did not. The sled's magnets take current off a closed length as they arrive, and they take less off when the gap opens, so the pull grows as the gap opens. I ran it in time, from the orbital velocity to the release, and the gap was held all the way.

**2. The heat that a pass leaves in the track's tape is small.** Round 43's upper estimate was 65 kJ on each meter for a pass. For a winding made of tapes stacked in bundles it is 0.77 kJ at 70 K and 0.013 kJ at 30 K. A launch leaves 2.6 GJ around the ring at 30 K, where round 43 had 14,000 GJ.

**3. The track is best run at 30 K inside a shield cooled with nitrogen.** It is then 339 kg on each meter of ring, against 2,965 kg at 70 K. Its cold takes 0.49 kW of compressor on each meter and 22 GW around the ring by the figures of plants that exist, or 2.9 kW and 130 GW by the book's rule. The book's rule for the cold plant is 4 to 6 times worse than large plants that exist.

**4. The release has to be one event, right to about 5 milliseconds, and the craft has to be held twice.** As planned, the release moves the cable's bearing by 0.9 mm of its 100 mm. A hold that opens 10 ms late moves it by 31 mm, past the 15 mm at which its protection acts. A hold that does not open at all is as bad as a release with no preparation: 479 mm within 8 seconds, and no force at the sled answers it. A spread of the pull over seconds does not help with any of this. A second hold does: Paul's lines, with the spools locked, half a tonne.

**5. The mixed arrangement works, and its loading place is 10.9 km of floor, not 615 m.** The whole sled rests on the floor, so the floor is as long as the sled.

### Paul's fed floor as it is now carried: what is where, and what pushes on what

"Outward" is away from the Earth. The track is on the outside of the casing.

**On the casing.** A channel 8 m wide along the ring. In its floor, four rows of superconducting coils in one cold box: coil sides 1.2 m wide that run along the track, a pole every 2 m across it. Each row is cut into lengths of about 25 m. Each length has a small supply and a switch. The winding is tape A at 30 K, inside a shield at 70 K. In each wall: the motor's stator, and the centering ladder of round 43's Part W.

**On the sled.** Under it, four rows of superconducting coils at a steady current, 100 to 200 mm above the floor's. Magnets of 238 kg on each meter under the craft. On its sides, the motor's magnets.

**What happens as the craft passes.** Before the craft reaches a length, the length's supply charges it to the current the plan has for that place, and its switch closes it on itself. The craft's magnets arrive and take three quarters of that current off. What is left pulls the sled toward the casing, or pushes it away, as the load asks. When the craft has passed, the length's current comes back, and its supply has 26 minutes to set it for the next pass.

**What pushes on what.**

- Below the orbital velocity the load is the weight, toward the Earth. The current left under the craft is a little the other way from the sled's, and the floor pushes the sled outward. The gap holds itself. The sled slides off across the track, and the walls hold it.
- Above the orbital velocity the craft pulls outward, up to 3,163 kN on each meter at the release. The current left under the craft is the same way as the sled's, and the floor pulls the sled toward the casing. The gap holds itself, with 9.7 MN/m for each meter at the release. The sled is centered across the track by the floor, with 5.6 MN/m.
- The charge on the track never changes its direction. Nothing is switched at the orbital velocity.

**How the sled is lifted from rest.** It rests on the floor with the track's coils off. The lengths under it are charged, and their push lifts it. No wheels.

**What it still needs.** Damping: the sled bounces on the floor at 3 Hz. The track can give it by trimming the charges ahead of the craft, if it knows the gap within 20 ms. Dampers on the sled give it with no such limit.

### Paul's questions, in his words

**"Cryo is at least a 20:1 loss, and probably more for 20 K."** About right. Large plants that exist take 11 W for a watt at 70 K and 68 W at 20 K, with the heat given up at 300 K. With the heat given up at the book's 400 K radiators that is 16 and 92. The book's rule gives 94 and 380.

**"Is the loss 42 GW and 171 GW for the entire ring? How much per meter?"** Yes, for the whole ring, by the book's rule: 1.0 kW and 3.8 kW on each meter of round 43's 4 m floor. For the floor carried here: 0.49 kW on each meter and 22 GW by the plants' figures, 2.9 kW and 130 GW by the book's rule.

**"There is a lot more room between 93 K and 20 K than 70 K and 93 K."** Right. A tape at 30 K that works at 0.42 of its limit does not begin to share its current until 53 K, and it takes 1,385 J/kg to warm it that far. A pass puts 1.9 J/kg into the hottest bundle.

**"Instead of 95 kg/m of coils it could be 300 kg/m or whatever makes sense."** The least is 339 kg of track on each meter at 30 K (147 kg of it tape). More tape than that is not needed for the passes. It would be a margin against a fault.

**"The track can be as wide as it needs to be. 5 m seems tight."** 8 m is what a pole every 2 m and four rows need. A wider floor costs tape and buys nothing.

**"How do we keep the release from shocking the ring... That can not be allowed to happen no matter what the cost."** By making sure that the only release that can happen is the planned one at the planned moment: the lean 30 to 45 minutes ahead, the hold and the tracks tied to one trigger, two holds in a row with two openers each, and the craft's mass known to a percent. A release that is not as planned cannot be answered, so it has to be prevented.

**"How else would we do a gentle release of the 5000 tonne spacecraft at 30 km/s?"** The planned release is already gentle: 0.9 mm. What can be added is a release in parts, which divides the harm of a part that goes wrong. A spread over seconds adds nothing, and a spread long enough to stand in for the preparation would need 67,000 km of line.

### The table

Kilograms on each meter. The cold is by the plants' figures, with the book's rule in brackets.

| | Track on each meter of ring | The ring that carries it | Cold on each meter | Cold around the ring | Magnets under the craft | Loaded sled | Launch | What holds the gap |
|---|---|---|---|---|---|---|---|---|
| Paul's fed floor, lengths closed, 30 K in a nitrogen shield | 339 kg | 5,275 Mt | 0.49 kW (2.9) | 22 GW (130) | 238 kg | 8,656 t | 160.2 min | Itself, at every speed. Run in time |
| The same at 70 K | 2,965 kg | 6,320 Mt | 0.40 kW (2.4) | 18 GW (106) | 238 kg | 8,656 t | 160.2 min | The same |
| Mixed: aluminium ladders, a fed floor to load | 21 kg | 5,148 Mt | none | none | 696 kg | 8,996 t | 166.5 min | Itself. The hand-over run in time |
| Round 42 A: attraction to a steel rail | 1,919 kg | 5,903 Mt | none | none | 3,532 kg | 9,880 t | 182.9 min | A control on the sled, within 3 ms |

With no track the ring is 5,140 Mt.

### My reading

Round 43 said to look at the mixed arrangement next, because Paul's floor needed a control that had not been run. That reason is gone. With its lengths closed the floor holds its own gap, and the heat in its tape is small. Its cold, behind a nitrogen shield and by the figures of plants that exist, is 22 GW around the ring.

What is left between the two arrangements is a cold track against a 9 T sled. By the mass on each meter of ring the mixed arrangement still wins, 21 kg against 339. By room, by the sled, and by having nothing that alternates beside the motor, Paul's floor wins. The chapter can describe both without choosing.

For the release, the design is the plan, one trigger, and two holds.

### What waits for Paul

1. Whether the chapter carries the floor with closed lengths as its first form. It is a change from "fed and controlled" to "charged ahead and closed".
2. Whether the book's rule for the cold plant (5% of the ideal) is to be looked at. This round only reports it.
3. Whether the release in the book is to say "one trigger, two holds", and whether a release in parts is wanted.
4. The ruling between the two arrangements, if he wants one.

### What I got wrong in round 43

- The field energy of a row, twice too large. Stored energies and charging powers halve. "A closed coil does not hold the gap" is withdrawn.
- 615 m and 93 t for a loading place. The sled is 10 km long and all of it rests there.
- Three sources and two figures from memory. All are now looked up. The damper's mass stands. The 20 kW for a kilogram of superconducting motor is a paper figure, and built machines give 0.5 to 8.8.

## How this round was done

**The tool** is `tools/round44_fed_floor.py`, with parts A, B, C, D, E, F and G, and three sets of kept runs (BRUN, DRUN, FRUN). It imports round 43's tool and through it rounds 42, 40, 37 and 35.

**Sources.** Nothing in this round is given from memory. Three lookups were made, and their notes are kept in `runs/round44_logs/lookup_sc.md` and `runs/round44_logs/lookup_cryo.md`. Where a paper could not be opened, the citation is from its Crossref record and the formula from an open paper that quotes it, and the reference says so. Where nothing was found, the text says NOT FOUND and what rests on it.

**New in the tool.**

- The floor with its width, pole pitch, coil sides and the split of the ampere-turns free, and with the track's lengths closed on themselves (FORMULA R1).
- The track's winding as bundles of tape, run in time while the craft's front and tail pass (SIM, R2), and the superconductor's heat by a looked-up formula on that model's field (R3).
- The craft's 240 m over lengths of conductor, run in time (SIM, R5).
- The lift and the hand-over from the floor to the ladders, run in time (SIM, R6).
- Round 35's release, with the craft's hold given its own time and share (SIM, R7).

**Checks.** They are listed with each part. The main ones: a closed winding's current in the run in time dips by the share the corrected formula gives; one tape by itself matches Brandt and Indenbom's strip to 2%; the copper's heat for a sudden front matches the energy of the screening currents to 1%; the full tool runs with no error, and `tests/test_reference_values.py` passes.

## A correction to round 43

Round 43's tool took the field energy of a row of coils as the sum of mu0 K^2 / (4 k) over its waves. The right figure is mu0 K^2 / (8 k), half of that (R1). Three things in round 43 change.

| | Round 43 | Corrected |
|---|---|---|
| Field energy of its track's coils at their working currents | 1.81 MJ on each meter at the tape's rating, 80 TJ around the ring | 0.72 MJ on each meter, 32 TJ |
| Power to charge, trim and empty the coils | 54 GW; 1.08 GW for each percent; 25 GW as a mean | half of each |
| The sled's flux in a track coil, over the coil's own | 0.34 | 0.69 |

The third line is the one that matters. Round 43 wrote that a closed coil takes a third off the wrong-way stiffness and does not hold the gap. With the right figure a closed coil can hold the gap, and Part A is built on that. Round 43's sizes, forces, response times and its Part W (centering) do not change. A note is added at the top of round 43's report.

## Part A. The floor, with its width free

Log: `partA_floor.txt`. FORMULA R1.

### 0. What a closed length does

A length of the track's conductor is charged with no sled near and then closed on itself. With no resistance it keeps its flux. When the sled's magnets arrive over it, they put flux through it, and its current falls to make up for that. Call kappa the current the sled takes off, over the current that is left.

Now let the gap open a little. The sled takes less off, so the current left in the track grows. At the same time the reach of the pull falls. The first effect wins when kappa is above 1: the pull then grows as the gap opens, and the gap holds itself. The stiffness is (pi / pitch) x (kappa - 1) x the load.

So the floor can be laid out to hold its own gap with no control, above the orbital velocity as well as below it. The sled is centered across the track by the same pull, as before. This does not break Earnshaw's theorem [1], which is for fixed currents: a closed superconducting loop changes its current as the sled moves.

The pull has a largest value as the gap opens further. A load above it is not held:

| kappa | The floor holds this much more than the planned load | Sled magnets | Track at 70 K |
|---|---|---|---|
| 1.5 | 3% | 150 kg/m | 2,407 kg/m |
| 2 | 11% | 180 kg/m | 2,566 kg/m |
| 3 | 31% | 238 kg/m | 2,965 kg/m |
| 4 | 53% | 294 kg/m | 3,404 kg/m |

kappa 3 is carried, for that margin.

**What it costs.** A length has to be charged to (1 + kappa) times its working current, and its tape is sized for that. The sled carries more of the ampere-turns.

### 1. The forces on the track's coil sides

Kilonewtons on each meter of track. "Across" is across the track, plus toward the last coil side; "up" is toward the sled.

| | Coil side 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| Round 43's floor, current held, at the release, track alone | -254 across | 144 across | -144 across | 254 across |
| The same, with the sled over it | -498 across, 832 up | 286, 782 | -286, 782 | 498, 832 |
| The carried floor, closed, at the release | -247 across, 810 up | 141, 789 | -141, 789 | 247, 810 |
| The carried floor, charged, before the craft arrives | -868 across | 491 | -491 | 868 |
| The carried floor at rest (pushing the weight) | 12 across, -52 up | -7, -51 | 7, -51 | -12, -52 |

**The hand figure** (two long wires 1 m apart with round 43's working current): 283 kN/m between neighbours and 236 kN/m outward on the outer ones. With the windings' real width it is 254 kN/m on the outer ones and 144 kN/m on the inner ones. The hand figure took the tape's rating (1.33 MA), which gives 354 and 295. Every coil side is pushed away from the middle of the floor.

**What carries them.** Ties across the floor, cold, from winding to winding. The largest pull in them is at the middle of the floor while the lengths stand charged with no craft over them: 1,359 kN on each meter for the carried floor. In stainless steel at 200 MPa [ASSUMED] that is a plate 6.8 mm thick, 429 kg on each meter of ring. The ties take no room between the rows and bring no heat in, provided the four rows sit in one cold box. What crosses from cold to warm is then only the pull toward the sled, 3,163 kN on each meter at the release. Part C sizes those supports.

### 2. The floor laid out again

The sled's tape A at 20 K, the track's tape the casing's own at 70 K. Part C takes up the track's temperature.

| Layout | Rows | Sled, MA-turns | Track: left under the craft, and charged | Field: sled, track, sled at the track | Magnets under the craft | Track's tape | Track at 70 K | The gap at the release | 200 mm up to | Room at 3 g | Ring |
|---|---|---|---|---|---|---|---|---|---|---|---|
| round 43: 4 m, a pole every 1 m, current held | 4 | 1.19 | 1.19 held | 3.3, 2.7, 0.90 T | 100 kg/m | 516 kg/m | 1,186 kg/m | runs away in 50 ms | 28.6 km/s | 621 mm | 5,612 Mt |
| 4 m, a pole every 1 m, closed, kappa 3 | 4 | 2.53 | 0.63, 2.53 | 5.2, 3.1, 1.89 T | 286 kg/m | 1,197 kg/m | 2,754 kg/m | holds itself, 4.4 Hz | 22.2 km/s | 325 mm | 6,236 Mt |
| 4 m, a pole every 2 m, closed, kappa 3 | 2 | 3.97 | 1.14, 4.57 | 4.7, 3.3, 2.10 T | 211 kg/m | 1,139 kg/m | 2,620 kg/m | holds itself, 3.1 Hz | 25.6 km/s | 545 mm | 6,182 Mt |
| 8 m, a pole every 1 m, closed, kappa 3 | 8 | 1.77 | 0.41, 1.65 | 3.9, 2.4, 1.34 T | 326 kg/m | 1,288 kg/m | 2,961 kg/m | holds itself, 4.4 Hz | 22.2 km/s | 325 mm | 6,318 Mt |
| 8 m, a pole every 2 m, current held | 4 | 1.44 | 1.44 held | 2.4, 2.1, 0.77 T | 100 kg/m | 530 kg/m | 1,218 kg/m | runs away in 67 ms | 30.0 km/s | 1,128 mm | 5,624 Mt |
| 8 m, a pole every 2 m, closed, kappa 1.5 | 4 | 1.97 | 1.09, 2.72 | 2.7, 2.3, 1.05 T | 150 kg/m | 1,047 kg/m | 2,407 kg/m | holds itself, 1.4 Hz | 18.7 km/s | 325 mm | 6,098 Mt |
| 8 m, a pole every 2 m, closed, kappa 3 | 4 | 2.80 | 0.78, 3.11 | 3.4, 2.5, 1.49 T | 238 kg/m | 1,289 kg/m | 2,965 kg/m | holds itself, 3.1 Hz | 25.6 km/s | 543 mm | 6,320 Mt |
| 8 m, a pole every 2 m, closed, kappa 2 | 4 | 2.28 | 0.94, 2.83 | 3.0, 2.4, 1.21 T | 180 kg/m | 1,116 kg/m | 2,566 kg/m | holds itself, 2.1 Hz | 21.2 km/s | 415 mm | 6,161 Mt |
| 8 m, a pole every 2 m, closed, kappa 3, wide coil sides | 4 | 3.17 | 0.88, 3.51 | 3.3, 2.6, 1.44 T | 265 kg/m | 1,469 kg/m | 3,378 kg/m | holds itself, 3.1 Hz | 25.7 km/s | 545 mm | 6,484 Mt |
| 8 m, a pole every 4 m, closed, kappa 3 | 2 | 4.93 | 1.50, 6.00 | 3.3, 2.7, 1.68 T | 204 kg/m | 1,317 kg/m | 3,029 kg/m | holds itself, 2.2 Hz | 27.5 km/s | 970 mm | 6,345 Mt |
| 12 m, a pole every 2 m, closed, kappa 3 | 6 | 2.28 | 0.63, 2.50 | 2.8, 2.2, 1.21 T | 265 kg/m | 1,390 kg/m | 3,196 kg/m | holds itself, 3.1 Hz | 25.6 km/s | 543 mm | 6,412 Mt |
| 12 m, a pole every 3 m, closed, kappa 3 | 4 | 3.15 | 0.92, 3.68 | 2.7, 2.3, 1.30 T | 240 kg/m | 1,403 kg/m | 3,226 kg/m | holds itself, 2.5 Hz | 26.9 km/s | 757 mm | 6,423 Mt |
| 20 m, a pole every 2 m, closed, kappa 3 | 10 | 1.77 | 0.48, 1.91 | 2.2, 1.8, 0.94 T | 295 kg/m | 1,583 kg/m | 3,641 kg/m | holds itself, 3.1 Hz | 25.6 km/s | 542 mm | 6,588 Mt |
| 20 m, a pole every 5 m, closed, kappa 3 | 4 | 3.79 | 1.16, 4.65 | 2.1, 1.9, 1.11 T | 245 kg/m | 1,602 kg/m | 3,684 kg/m | holds itself, 1.9 Hz | 28.0 km/s | 1,179 mm | 6,606 Mt |

A longer pole pitch buys room, because the pull dies out over the pitch divided by pi. A wider floor lowers the field and raises the tape, about as the root of the width. Closing the lengths costs tape on the ring: against the held current the carried floor has 2.4 times the track's tape and 2.4 times the sled's magnets. What it buys is a gap that holds itself at every speed, and no supply that has to stand the volts of a pass.

**The layout carried: 8 m wide, a pole every 2 m, four rows, coil sides 1.2 m wide, lengths closed, kappa 3.**

- At the release: 2.80 MA-turns in a coil side of the sled; 0.78 MA-turns left in the track's under the craft, charged to 3.11 MA-turns beforehand.
- 3.4 T in the sled's winding, 2.5 T in the track's, 1.5 T from the sled at the track.
- Magnets 238 kg/m under the craft. Track 2,965 kg/m at 70 K (Part C: 339 kg/m at 30 K).
- The gap holds itself with 9.7 MN/m for each meter, and the sled bounces on it at 3.1 Hz. Across the track the sled is centered with 5.6 MN/m.

I carry 8 m because it is the narrowest floor with a pole every 2 m and four rows. Paul's "5 m seems tight" is right for this pitch.

**The charge through the launch.** Each length is charged before the craft reaches it, for the load the craft will have there.

| Speed | Load | Room | Charged to | Left under the craft | kappa | The gap holds with | Bounce |
|---|---|---|---|---|---|---|---|
| 0 m/s | -203 kN/m | 200 mm | 1.93 MA-turns | -0.06 | large | 11.2 MN/m | 3.3 Hz |
| 3,000 m/s | -159 kN/m | 200 mm | 1.94 MA-turns | -0.05 | large | 11.1 MN/m | 3.3 Hz |
| 6,000 m/s | -50 kN/m | 200 mm | 1.97 MA-turns | -0.01 | large | 10.9 MN/m | 3.3 Hz |
| 6,988 m/s | 0 kN/m | 200 mm | 1.99 MA-turns | 0.00 | large | 10.9 MN/m | 3.3 Hz |
| 8,000 m/s | 59 kN/m | 200 mm | 2.00 MA-turns | 0.02 | large | 10.8 MN/m | 3.3 Hz |
| 10,000 m/s | 196 kN/m | 200 mm | 2.04 MA-turns | 0.06 | 34.7 | 10.5 MN/m | 3.2 Hz |
| 12,000 m/s | 363 kN/m | 200 mm | 2.09 MA-turns | 0.11 | 18.8 | 10.3 MN/m | 3.2 Hz |
| 15,800 m/s | 759 kN/m | 200 mm | 2.21 MA-turns | 0.22 | 9.0 | 9.6 MN/m | 3.1 Hz |
| 20,000 m/s | 1,318 kN/m | 200 mm | 2.37 MA-turns | 0.38 | 5.2 | 8.7 MN/m | 2.9 Hz |
| 25,000 m/s | 2,151 kN/m | 200 mm | 2.61 MA-turns | 0.63 | 3.2 | 7.3 MN/m | 2.7 Hz |
| 27,500 m/s | 2,634 kN/m | 155 mm | 2.85 MA-turns | 0.71 | 3.0 | 8.2 MN/m | 2.8 Hz |
| 30,000 m/s | 3,163 kN/m | 100 mm | 3.11 MA-turns | 0.78 | 3.0 | 9.7 MN/m | 3.1 Hz |

The charge never changes its direction. It is the sled's magnets that turn the current under the craft around. So nothing is switched at the orbital velocity, and the gap holds itself there too. Below the orbital velocity the sled still slides off across the track, as round 43's Part W has it (the motors by control, then ladders in the walls).

### 3. The rows as conductors that run on, cut into lengths

Each coil side is a bundle of tapes that runs along the track with no end legs. A length is fed at one end through a pair of leads that lie together, and its coil sides are joined across the track at its two ends, under the floor.

**What a pass would ask of a supply that held the current.** While the craft's front crosses a length, one turn sees 38 kV (1.26 Wb for each meter, at 30 km/s), and the same the other way at the tail. For a row that is 55 GW in and out. So a length is closed on itself for the pass, through a switch at its feed point, and then there are no volts at the leads.

**How long a length can be.** It has to be short beside the craft. A closed length shares one current along itself, so a length that the craft only partly covers pulls too hard on the part that is over it. The pull then swings as the craft's ends cross from length to length:

| Length | It holds | The craft's front crosses it in | The pull swings by up to | To charge it in 20 minutes |
|---|---|---|---|---|
| 10 m | 52 MJ | 0.33 ms | 3.1% at 3,000 Hz | 44 kW |
| 25 m | 131 MJ | 0.83 ms | 7.8% at 1,200 Hz | 109 kW |
| 50 m | 262 MJ | 1.67 ms | 15.6% at 600 Hz | 218 kW |
| 100 m | 524 MJ | 3.33 ms | 31% at 300 Hz | 437 kW |
| 240 m | 1,257 MJ | 8.0 ms | 75% at 125 Hz | 1,048 kW |

A swing at a kilohertz does not move the gap, and the sled's frame has to take it. Part D's runs lose the sled with lengths of 240 m. So: lengths of about 25 m, each with a switch and a small supply, 1.8 million of them around the ring. A supply has 26 minutes or more between passes.

**Charged for the release** the lengths hold 5.24 MJ on each meter of ring, 233 TJ around the ring. That is energy that stays in the coils from pass to pass.

**What the sled's magnets see at a feed point.** The conductors run on, so two lengths with the same current look like one. Under the craft their currents are the same. At the craft's two ends a length that is partly covered carries more than its neighbour, and the sled's end magnets see that step of the track's field (up to 1.15 T). It is a step in a steady field that moves with the craft's end, not a pulse at each feed point.

## Part B. The heat left in the track's tape when the craft passes

Logs: `partB_tape_heat.txt`, the runs in `brun/`. The copper's heat and the current's dip are SIM (R2). The superconductor's heat is FORMULA (R3) on that model's field, with a factor from a run.

**The plain answer.** Round 43's 65 kJ on each meter for a pass is 0.77 kJ for a winding at 70 K and 0.013 kJ at 30 K. A launch leaves 3.2 kJ on each meter at 70 K and 0.06 kJ at 30 K, where round 43 had about 315 kJ. Around the ring that is 141 GJ or 2.6 GJ, where round 43 had 14 TJ.

### 1. The winding, and how it was worked

One coil side of the track is taken as bundles of tape. A bundle is 100 tapes face to face, 12 mm wide and 10 mm high, in a cell of 16 mm, and the bundles are joined in series [ASSUMED layout]. The 70 K winding of the carried floor has 39,300 tapes in a coil side, in 393 bundles. The 30 K winding has 4,490.

**The run in time** takes each tape's superconductor with its copper beside it (20 um of copper [ASSUMED for the repository's 80 um tape; makers' usual tape has 40 um [32]]). The bundles' currents are tied to the length's one current, and the length is closed. The sled's field comes on as the craft's front passes and goes off at the tail, twice over.

**What the run can and cannot give.** It gives the copper's heat and the current's dip. It cannot give the superconductor's own heat, because the field enters a bundle by a fraction of a millimeter at its edges, which the elements do not resolve. That heat is taken from the slab formula [4], with the change of the field across each bundle's tapes read from the model.

**Checks.**

| Check | Run | Formula | |
|---|---|---|---|
| One tape by itself, a field across it swinging by 0.1 T slowly | 0.3156 J/m | 0.3101 J/m (Brandt and Indenbom's strip [3]) | 1.02 |
| The same, swinging in 0.02 s | 0.398 J/m | 0.310 J/m | 1.28: the tape's voltage law lets it carry more than its critical current when driven fast |
| The 70 K winding with its superconductor taken out, a sudden front | 14,900 J/m in the copper | 15,050 J/m (energy of the screening currents) | 0.99 |
| The 30 K winding, the same | 1,913 J/m | 1,933 J/m | 0.99 |
| A closed winding's current under the craft, over its charge | 0.26 to 0.31 | 0.25 (1 / (1 + kappa)) | |

**One bundle by itself** loses 5 to 9 times what an endless slab does, because the field crowds in at its corners (SIM: 8.4, 7.1 and 5.0 times for swings of 0.12, 0.24 and 0.48 of the field that fills it). The slab formula is multiplied by that. Measured stacks show the same screening [9].

### 2. One pass at the release

"Flat": the tapes' faces lie along the floor. "Field": each bundle is turned along the sled's field. "Net": each bundle is turned along the change of the whole field there, to 3 degrees [ASSUMED].

| Track | Lay | Tapes in a coil side | One tape, before and under the craft | Largest change of field across the tapes | Field that fills the weakest bundle | Superconductor, a coil side | Copper, a coil side | On a meter of ring | Hottest bundle warms by |
|---|---|---|---|---|---|---|---|---|---|
| 70 K, the casing's tape | flat | 39,309 | 79 A, 20 A | 0.66 T | 1.31 T | 189 J/m | 3.7 J/m | 771 J/m | 0.09 K |
| | field | | | 1.27 T | | 3,665 J/m | not run | 14,660 J/m | 0.42 K |
| | net | | | 0.11 T | | 5.5 J/m | none | 22 J/m | none |
| Tape A at 50 K | flat | 9,079 | 328 A, 82 A | 0.62 T | 5.9 T | 12 J/m | none | 48 J/m | 0.04 K |
| Tape A at 30 K | flat | 4,494 | 659 A, 165 A | 0.63 T | 11.7 T | 3.3 J/m | none | 13 J/m | 0.06 K |
| | net | | | 0.06 T | | under 0.05 J/m | none | 0.1 J/m | none |
| Tape A at 20 K | flat | 3,220 | 918 A, 230 A | 0.51 T | 17.0 T | 1.2 J/m | none | 4.6 J/m | 0.06 K |

**Why it is so much less than round 43's figure.** Three things.

1. Tapes stacked face to face screen each other. The field gets into a bundle only from its edges, and a colder tape, which carries more, keeps it out better.
2. A closed length cancels most of the change itself. Its own current falls as the sled's field arrives, so the field in the winding changes far less than the sled's field alone.
3. While the superconductor is not full it carries the screening current, so the copper beside it carries next to none.

**Laying the tapes along the sled's field is worse than flat.** It turns them across the winding's own field, which changes as the current dips. What counts is the change of the whole field. Flat is good, and "net" is better still but hardly needed.

### 3. A launch, and a day of seven launches

The sled rides at 200 mm while the floor allows it. One pass, tapes flat, on a meter of ring:

| Speed | Room | Load, share of the release's | 70 K | 50 K | 30 K | 20 K |
|---|---|---|---|---|---|---|
| 1,000 m/s | 200 mm | -0.06 | 540 J/m | 34 J/m | 9.7 J/m | 3.6 J/m |
| 8,000 m/s | 200 mm | 0.02 | 549 J/m | 35 J/m | 9.9 J/m | 3.6 J/m |
| 15,800 m/s | 200 mm | 0.24 | 573 J/m | 37 J/m | 10.3 J/m | 3.8 J/m |
| 25,000 m/s | 200 mm | 0.68 | 616 J/m | 40 J/m | 11.4 J/m | 4.2 J/m |
| 27,500 m/s | 155 mm | 0.83 | 698 J/m | 46 J/m | 12.8 J/m | 4.7 J/m |
| 30,000 m/s | 100 mm | 1.00 | 756 J/m | 48 J/m | 13.3 J/m | 4.6 J/m |

The heat hardly changes with the load, because the charge and the sled's field hardly do. The speed does not enter: the superconductor's heat is for each swing, however fast. Nowhere does the swing pass the threshold above which a tape that carries a steady current also shows a resistance [8].

| Track | A launch (5.0 passes) | Around the ring | A day of seven launches | As a mean power |
|---|---|---|---|---|
| 70 K | 3,161 J/m | 141 GJ | 22,126 J/m | 0.26 W on a meter |
| 50 K | 204 J/m | 9.1 GJ | 1,430 J/m | 0.017 W |
| 30 K | 57 J/m | 2.6 GJ | 403 J/m | 0.005 W |
| 20 K | 21 J/m | 0.9 GJ | 147 J/m | 0.002 W |

Round 43 had 14 TJ into the cold for a launch.

### 4. What lowers it, and what does not

- **Narrower tapes or filaments: no.** While a bundle keeps the field out, its heat goes as the cube of the swing over the width. At 30 K a coil side loses 3.3 J/m with 12 mm tape and 20 J/m with 4 mm tape. Narrow tapes help only where the field fills the tape, which was round 43's case and is not this one.
- **A larger gap while the load is light: yes,** as the cube of the field. At half the load and 200 mm a coil side at 30 K loses 2.7 J/m in place of 3.3.
- **How the tapes are laid: yes,** as the table of item 2 shows. Flat, or along the net change.
- **A length whose current is held by its supply in place of closed:** 4.1 J/m for a coil side at 30 K. The winding's own field then does not change, and the whole of the sled's field does.
- **A shield: no, and the reverse.** A sheet of metal between the sled and the track takes the front itself. If its currents last longer than the front takes to pass (75 microseconds at 30 km/s), it keeps the field out at first and then lets it in. The heat it takes is the energy of the currents that kept the field out, B^2 / (2 mu0 k) on each square meter: 4.5 MJ on each meter of ring for each front, with the sled's 1.49 T. Front and tail over a launch are 1,988 TJ, a drag on the sled. The currents of 1 mm of stainless steel last 0.56 ms and those of 1 mm of cold aluminium 160 ms [resistivities ASSUMED, handbook orders]. **So the cold box's walls, its heat shields and the sled's cryostat face have to be of glass fibre, or of metal cut into strips across the track.** The insulation's foils are thin enough.

### 5. How far a pass warms the tape

The heat capacity of a tape [looked up: copper by NIST's fit [21]; stainless steel standing in for Hastelloy [22], whose own figures were NOT FOUND]: 11 J/kg/K at 20 K, 30 at 30 K, 96 at 50 K, 174 at 70 K. The hottest bundle takes 15 J/kg in a pass at 70 K and warms by 0.09 K. At 30 K it takes 1.9 J/kg and warms by 0.06 K, and at 20 K 0.7 J/kg and 0.06 K. The mean over the winding is far less.

## Part C. The cold

Log: `partC_cold.txt`. FORMULA R4, on looked-up figures.

### 1. The compressor work for a watt

The repository's rule is in `lim_config.py`: the cold plant reaches 5% of the ideal (Carnot) figure, and gives its heat up at the radiators' 400 K. The repository does not say where the 5% comes from. Large plants that exist do better:

- **20 K:** 66 to 70 W for a watt, measured on an 18 kW helium plant [11]. That is 21% of the ideal against 300 K.
- **40 K:** 40% of the ideal, reached by 50 kW turbo-Brayton plants [12]. 16 W for a watt.
- **69 K:** 13 W for a watt for a 2 kW neon machine [13], 25% of the ideal. A maker of larger ones gives "above 40%" [14].
- **4.5 K:** 220 to 230 W for a watt at the LHC [29].
- **30 K and 50 K:** no plant figure was found. They are taken between the 20 K and the 40 K figures [ASSUMED].

| At | Ideal, against 300 K | The book's rule | Plants, heat given up at 300 K | Plants, at the book's 400 K |
|---|---|---|---|---|
| 70 K | 3.3 | 94 | 11 | 16 |
| 50 K | 5.0 | 140 | 14 | 20 |
| 30 K | 9.0 | 247 | 30 | 41 |
| 20 K | 14.0 | 380 | 68 | 92 |

So Paul's "at least 20 to 1" is about right at nitrogen's temperature for a plant in space, and at 20 K it is about 90 to 1. The book's rule is 6 times worse than the plants at 70 K and 4 times worse at 20 K. Both are carried below. The last column takes the plants' share of the ideal as unchanged with the heat given up at 400 K [ASSUMED].

**To Paul's question, "Is the loss 42 GW and 171 GW for the entire ring? How much per meter?"** Yes, those were for the whole ring, by the book's rule: 1.0 kW and 3.8 kW on each meter, for 10.1 W of heat into the cold on each meter of round 43's 4 m floor. The table of item 3 gives both for the floor carried here.

### 2. The heat leak

One cold box around all the rows: 17.4 m2 on each meter of ring for the 8 m floor.

- **Insulation** (measured on the LHC [15]): 1.0 W/m2 from 300 K to a wall at 50 to 75 K through 30 layers. 0.05 W/m2 from such a wall to the cold through 10 layers. 1.2 W/m2 from 290 K straight to the cold with no shield. The book's 1.25 W/m2 is right for the first.
- **Supports.** The winding is pulled toward the sled with 3,163 kN on each meter at the release, and the straps are sized for 1.25 times that. Glass and epoxy bands at 275 MPa: a quarter of 1,100 MPa. The quarter is the practice for glass laminates in the cold [19]; the 1,100 MPa is for E-glass at room temperature [20] and is UNVERIFIED for the band (a strength for S-glass at 77 K was NOT FOUND). That is 144 cm2 on each meter. At 0.30 m long [ASSUMED] they leak 7.3 W on each meter from 300 K to 70 K, with the band's conductivity summed along it [16]. While the track pushes, at rest, the same straps have to be stiff the other way, or posts are added. NOT SIZED.
- **Current leads.** Each length of 25 m has a pair, for one tape's current. At the least 45 W for a kiloampere for each lead to 77 K [18].

### 3. A cold winding inside a shield cooled with nitrogen, and the balance

Heat into the cold on each meter of ring, and the compressor power for it. Part B's heat is in, as the mean of a day of seven launches.

| Track | Tape | Track | Insulation | Straps | Leads | Passes | Heat at 70 K | Heat at the winding | Book's rule: on a meter, around the ring | Plants: on a meter, around the ring |
|---|---|---|---|---|---|---|---|---|---|---|
| 70 K, the casing's tape | 1,289 kg/m | 2,965 kg/m | 17.4 W | 7.3 W | 0.28 W | 0.256 W | 25.2 W | 0.00 W | 2.38 kW, 106 GW | 0.40 kW, 18 GW |
| tape A at 50 K, no shield | 298 kg/m | 685 kg/m | 20.9 W | 7.6 W | 1.18 W | 0.017 W | 0.0 W | 29.65 W | 4.15 kW, 185 GW | 0.59 kW, 26 GW |
| tape A at 50 K, nitrogen shield | 298 kg/m | 685 kg/m | 17.4 W | 7.6 W | 1.18 W | 0.017 W | 25.7 W | 1.32 W | 2.61 kW, 116 GW | 0.43 kW, 19 GW |
| tape A at 30 K, no shield | 147 kg/m | 339 kg/m | 20.9 W | 7.8 W | 2.37 W | 0.005 W | 0.0 W | 31.07 W | 7.66 kW, 341 GW | 1.28 kW, 57 GW |
| tape A at 30 K, nitrogen shield | 147 kg/m | 339 kg/m | 17.4 W | 7.8 W | 2.37 W | 0.005 W | 26.9 W | 1.55 W | 2.92 kW, 130 GW | 0.49 kW, 22 GW |
| tape A at 30 K, nitrogen shield, 2 x the tape | 295 kg/m | 678 kg/m | 17.4 W | 7.8 W | 1.19 W | 0.005 W | 25.7 W | 1.55 W | 2.81 kW, 125 GW | 0.47 kW, 21 GW |
| tape A at 20 K, no shield | 106 kg/m | 243 kg/m | 20.9 W | 7.9 W | 3.31 W | 0.002 W | 0.0 W | 32.10 W | 12.20 kW, 542 GW | 2.96 kW, 132 GW |
| tape A at 20 K, nitrogen shield | 106 kg/m | 243 kg/m | 17.4 W | 7.9 W | 3.31 W | 0.002 W | 27.8 W | 1.64 W | 3.25 kW, 144 GW | 0.59 kW, 26 GW |
| tape A at 20 K, nitrogen shield, 2 x the tape | 211 kg/m | 486 kg/m | 17.4 W | 7.9 W | 1.65 W | 0.002 W | 26.2 W | 1.64 W | 3.09 kW, 138 GW | 0.56 kW, 25 GW |
| tape A at 20 K, nitrogen shield, 3 x the tape | 317 kg/m | 729 kg/m | 17.4 W | 7.9 W | 1.10 W | 0.002 W | 25.6 W | 1.64 W | 3.04 kW, 135 GW | 0.55 kW, 25 GW |

The ring's own cold plant, by the book's rule, is 3.5 kW on each meter and 156 GW.

**The hand reasoning holds.** Behind a shield at 70 K the insulation lets 0.05 W/m2 through to the winding in place of 1.2. The winding's own plant is left with the straps' cold end and the passes' heat. A cold track then costs a little more than a 70 K track for the leak, and it has a ninth of the tape. With no shield, a 20 K winding takes the whole leak at 20 K, at 6 times the price.

### 4. Paul's margin

A winding at 20 or 30 K with more tape than the least. For each: the share of its limit a tape works at when the length stands charged, the temperature at which it would begin to share its current with its copper, the heat that takes it there, and how that compares with one pass at the release in the hottest bundle.

| Track | Tape | Track | Share of its limit | Shares its current at | Heat to get there | A pass, hottest bundle |
|---|---|---|---|---|---|---|
| Tape A at 30 K, the least | 147 kg/m | 339 kg/m | 0.42 | 52.7 K | 1,385 J/kg | 1.9 J/kg |
| 2 x | 295 kg/m | 678 kg/m | 0.21 | 63.5 K | 2,762 J/kg | 0.9 J/kg |
| 3 x | 442 kg/m | 1,017 kg/m | 0.14 | 68.2 K | 3,544 J/kg | 0.6 J/kg |
| Tape A at 20 K, the least | 106 kg/m | 243 kg/m | 0.42 | 44.5 K | 878 J/kg | 0.7 J/kg |
| 2 x | 211 kg/m | 486 kg/m | 0.21 | 59.3 K | 2,398 J/kg | 0.3 J/kg |
| 3 x | 317 kg/m | 729 kg/m | 0.14 | 64.2 K | 3,104 J/kg | 0.2 J/kg |
| Tape A at 50 K, the least | 298 kg/m | 685 kg/m | 0.42 | 64.0 K | 1,576 J/kg | 3.6 J/kg |

Paul's point is right: there is a lot of room between 20 K and where the tape stops carrying. Even the least tape at 20 K has 24 K and 878 J/kg in hand, and a pass uses 0.7 J/kg of it in the hottest bundle. There are 26 minutes or more between passes for the plant to take that out. So a pass, a launch and a day of seven launches all stay inside the least tape's margin. More tape than the least buys margin against things this round did not size (a fault, a length that loses its cooling), not against the passes. The temperature the tape shares its current at rests on the repository's measured fall of one tape between 30 and 70 K, taken for tape A [ASSUMED].

### 5. The one to carry

**Tape A at 30 K inside a shield cooled with nitrogen, the winding itself cooled with helium gas or with liquid neon.**

- Track 339 kg on each meter of ring, against 2,965 kg at 70 K.
- Compressor power 0.49 kW on each meter and 22 GW around the ring by the plants' figures (2.9 kW and 130 GW by the book's rule). At 70 K: 0.40 kW and 18 GW (2.4 kW and 106 GW).
- The ring that carries it: 5,275 Mt, against 6,320 Mt with the 70 K track and 5,140 Mt with none.

At 20 K the tape is a quarter less again and the winding's own plant costs twice as much for each watt. Liquid hydrogen would do it, and there is little to choose. At 50 K the tape is twice that of 30 K for about the same power. Nitrogen, as a liquid kept below its boiling point of 77.4 K, serves the shield in every case [33].

## Part D. The gap from the track's side, run in time

Logs: `partD_gap_in_time.txt`, `drun_tests.json`, `drun_launch.json`. SIM (R5).

**What is run.** The craft's 240 m as one stiff body, 25,593 kg on each meter, that moves toward and away from the floor and tips nose up or down. The floor's conductors are lengths of 25 m, each charged before the craft reaches it and closed for the pass. A closed length's current follows the gap at once, because it keeps its flux. The floor is not flat: one wave 3 mm high [ASSUMED], of the length given. The casing's own movement under the craft travels with the sled and is 0.03 mm off its plan (round 43, SIM), so it is left out.

**What the track does.** The closed lengths hold the gap by themselves. They do not damp it: the sled bounces on them at 3.1 Hz. So the track is told the mean gap under the craft, and it trims the charge of the lengths ahead of the craft against the gap's rate. A length's charge is fixed 20 ms before the craft's nose reaches it, and nothing is done to a length while the craft is over it.

Each cell: the gap's largest swing about its plan, the swing of the craft's load, and the largest trim as a share of the charge.

| Test | At the release, 30 km/s, 12.6 g, room 100 mm | At the crewed limit, 15.8 km/s, 3 g, room 200 mm | Just above the orbital velocity, 8 km/s, room 200 mm |
|---|---|---|---|
| As designed: lengths of 25 m, fixed 20 ms ahead, wave at the bounce | 4.1 mm, 0.52 g, 0.24% | 3.8 mm, 0.43 g, 0.41% | 3.7 mm, 0.47 g, 0.49% |
| No trimming at all (the closed lengths alone) | 95.1 mm, 4.19 g, 0.00% | 121.4 mm, 5.15 g, 0.00% | 131.3 mm, 6.23 g, 0.00% |
| No trimming, wave 300 m long | 2.8 mm, 0.39 g, 0.00% | 2.3 mm, 0.29 g, 0.00% | 2.1 mm, 0.29 g, 0.00% |
| No trimming, wave 10 km long | NOT HELD (4.0 s) | 4.2 mm, 0.36 g, 0.00% | 1.9 mm, 0.28 g, 0.00% |
| Wave 300 m long | 1.8 mm, 0.54 g, 0.42% | 1.6 mm, 0.35 g, 0.38% | 1.4 mm, 0.29 g, 0.22% |
| Wave 1 km long | 3.7 mm, 1.08 g, 1.74% | 3.7 mm, 0.81 g, 1.81% | 6.2 mm, 1.00 g, 2.01% |
| Wave 10 km long | 4.0 mm, 0.50 g, 0.22% | 1.6 mm, 0.27 g, 0.06% | 0.9 mm, 0.24 g, 0.01% |
| Wave 100 km long | 1.1 mm, 0.32 g, 0.00% | 0.8 mm, 0.23 g, 0.01% | 0.7 mm, 0.23 g, 0.00% |
| Charges fixed 5 ms ahead | 4.1 mm, 0.50 g, 0.24% | 3.8 mm, 0.41 g, 0.40% | 3.6 mm, 0.45 g, 0.50% |
| Charges fixed 50 ms ahead | NOT HELD (4.0 s) | NOT HELD (3.1 s) | NOT HELD (1.3 s) |
| Charges fixed 100 ms ahead | NOT HELD (0.9 s) | NOT HELD (0.9 s) | NOT HELD (0.8 s) |
| Charges fixed 200 ms ahead | NOT HELD (1.0 s) | NOT HELD (1.3 s) | NOT HELD (1.4 s) |
| Charges fixed 500 ms ahead | NOT HELD (1.3 s) | NOT HELD (1.7 s) | NOT HELD (1.6 s) |
| Lengths of 10 m | 5.1 mm, 0.66 g, 0.24% | 3.1 mm, 0.49 g, 0.40% | 3.3 mm, 0.52 g, 0.48% |
| Lengths of 50 m | 4.0 mm, 1.54 g, 0.27% | 3.8 mm, 1.18 g, 0.47% | 3.7 mm, 1.21 g, 0.55% |
| Lengths of 100 m | 5.1 mm, 1.72 g, 0.30% | 4.9 mm, 1.37 g, 0.56% | 3.6 mm, 1.36 g, 0.74% |
| Lengths of 240 m | NOT HELD (0.2 s) | 10.7 mm, 9.31 g, 1.82% | 24.3 mm, 10.10 g, 3.28% |
| Each length's charge 1 % off, at random | 6.5 mm, 1.08 g, 1.32% | 6.4 mm, 0.80 g, 1.76% | 7.5 mm, 0.92 g, 1.87% |
| Each length's charge 3 % off, at random | 11.9 mm, 2.22 g, 3.67% | 11.7 mm, 1.59 g, 4.65% | 14.8 mm, 1.86 g, 4.78% |
| The load 1 % more than planned | 2.4 mm, 0.31 g, 0.00% | 0.1 mm, 0.23 g, 0.01% | 0.6 mm, 0.23 g, 0.00% |
| The load 5 % more than planned | 17.1 mm, 0.30 g, 0.00% | 3.4 mm, 0.23 g, 0.01% | 0.4 mm, 0.23 g, 0.00% |
| The gap 20 % off at the start | 1.1 mm, 0.32 g, 0.00% | 0.8 mm, 0.24 g, 0.01% | 0.7 mm, 0.26 g, 0.02% |

**What the table says.**

- **The closed floor holds the gap in every test but the ones made to break it.** With the trimming, a 3 mm wave at the worst length swings the gap by 4 mm. A gap that starts 20% off comes back. A load 5% above the plan moves the gap by 17 mm at the release and is held.
- **It needs damping.** With no trimming a 3 mm wave at the bounce's own length swings the gap by 95 to 131 mm, and at the release a wave 10 km long (3 Hz at 30 km/s) loses the sled. The damping can come from the track's trimming, as here, or from dampers on the sled as round 43's Part C sized them. The second is the simpler.
- **How late the track may be.** The trimming works with charges fixed 5 or 20 ms ahead and loses the sled at 50 ms. That is a limit of this damping law, which acts on the gap's rate. A track that only follows its plan and leaves the damping to the sled has no such limit.
- **The lengths.** 10 to 100 m are held; 240 m is not. The swing of the craft's load is the ripple of Part A item 3: 0.4 to 0.5 g at about a kilohertz for 25 m, 1.4 to 1.7 g for 50 and 100 m. The run cuts the craft into 5 m pieces, so it does not show the gain from 10 m.
- **How exact the charges have to be.** Each length's charge 1% off at random: 6.5 mm and 1.1 g. 3% off: 12 mm and 2.2 g. A load 1% above the plan: 2.4 mm. The charge has to be set to about 1%.
- **The floor's flatness.** The gap's swing is about 1.3 times the height of a wave at the worst length (10 km at the release, 5 km at 3 g), and about 0.6 times for a wave 300 m long. For a swing of a tenth of the room, waves of 7 mm at the release. The craft's ride asks more than the gap does: a 3 mm wave 1 km long shakes the craft by 1.1 g at the release and 0.8 g at the crewed limit. For 0.1 g from the waves the floor has to be flat to about half a millimeter over a kilometer, or the craft needs a softer seat on the sled. The ripple from the lengths themselves, 0.3 to 0.5 g at about a kilohertz, is there whatever the floor's flatness, and the sled's frame has to keep it from the craft.

**The power.** A length's charge is trimmed before the craft reaches it and let back after. A trim of 1% of the charge is 105 kJ on each meter: 3.1 GW at 30 km/s in ahead of the craft and the same out behind it. The tests ask for trims of 0.2 to 2%, so 0.6 to 6 GW of converters, working both ways. Dampers on the sled need none of it.

**The launch from the orbital velocity to the release (SIM, 830 s of computing).** 174 minutes with the charge following the plan, the room 200 mm and then brought in to 100 mm, very short lengths, and a floor with eight waves of 1 mm each from 300 m to 1,000 km [ASSUMED]. The gap was held all the way. Its largest swing about the plan was 4.6 mm, the craft's load swung by 0.79 g at the most, and the largest trim was 1.8% of the charge.

**The same floor with the current held by its supply** (round 43's arrangement: the gap runs away in 67 ms at the release). The track sets the current of the lengths ahead against the gap and its rate.

| Test | At the release | At the crewed limit | Just above the orbital velocity |
|---|---|---|---|
| Lengths set 5 ms ahead | NOT HELD (0.9 s) | NOT HELD (1.8 s) | NOT HELD (6.7 s) |
| Lengths set 10 ms ahead | NOT HELD (0.9 s) | NOT HELD (1.9 s) | NOT HELD (6.6 s) |
| Lengths set 20 ms ahead | NOT HELD (0.9 s) | NOT HELD (1.9 s) | NOT HELD (6.2 s) |
| Lengths set 40 ms ahead | NOT HELD (0.5 s) | NOT HELD (2.0 s) | NOT HELD (7.4 s) |
| Set 10 ms ahead, wave 1 km long | NOT HELD (0.7 s) | NOT HELD (1.7 s) | NOT HELD (6.0 s) |
| Set 10 ms ahead, the load 1 % more than planned | NOT HELD (0.5 s) | NOT HELD (1.0 s) | NOT HELD (3.9 s) |
| The craft kept from tipping, lengths set 5 ms ahead | 0.8 mm, 0.08 g, 0.79% | 2.8 mm, 0.10 g, 3.58% | 3.4 mm, 0.03 g, 12.31% |
| The craft kept from tipping, set 20 ms ahead | 7.1 mm, 1.22 g, 10.89% | 3.7 mm, 0.13 g, 4.74% | 3.7 mm, 0.03 g, 13.55% |
| The craft kept from tipping, set 40 ms ahead | NOT HELD (0.5 s) | 6.0 mm, 0.21 g, 7.95% | 4.2 mm, 0.03 g, 15.29% |

With held currents the craft tips. The gap at each end runs away by itself, and a current that was set ahead is the same for every part of the craft that passes over it, so it cannot hold one end against the other. With the craft kept from tipping, the same control holds the gap when the lengths are set 5 to 20 ms ahead and loses it at 40 ms at the release. So a floor of held currents would have to drive each length while the craft is over it, against the 38 kV for each turn of a pass. I did not design that. The closed floor does not need it.

## Part E. The mixed arrangement

Log: `partE_mixed_arrangement.txt`. FORMULA R1 for the floor, round 42's circuit model for the ladders, and a run in time of the two together (SIM, R6).

**What is where.** On the casing, all around the ring: round 42's two thin walls with an aluminium ladder in each, 21 kg on each meter of ring. At a loading place only: Paul's fed floor between the walls, 10.9 km long. On the sled: round 42's split magnets on both faces of each wall, and small magnets under the sled that face the floor. The floor here only ever pushes, with its current held by its supply. That is the way a floor of held current is stable in the gap.

### 1. The sled with both sets of magnets

| | For the ladders | For the floor | Together |
|---|---|---|---|
| Under the craft (240 m) | 683 kg/m | 13 kg/m | 696 kg/m |
| Along the rest (9,760 m) | 27 kg/m | 1.3 kg/m | 29 kg/m |

The ladders' magnets are round 42's (tape A at 20 K, 9.3 T). The floor's magnets carry the weight only: 366 kA-turns in a coil side under the craft and 44 kA-turns along the rest, 0.6 T. Sled 3,996 t, loaded 8,996 t. Launch 166.5 minutes, braking 74.0 minutes over 86,567 km (SIM).

**The floor** at a loading place has Part A's layout (8 m, a pole every 2 m), with the casing's tape at 70 K: 366 kA-turns in a coil side and 168 kg on each meter where the craft stands and runs; 44 kA-turns and 10.5 kg on each meter under the rest of the sled.

### 2. The lift, the run on the floor, and the hand-over

SIM, for each meter under the craft: 26,051 kg, weight 206 kN. The sled rests on the floor with its magnets 60 mm below the ladders' middle line [ASSUMED]. The floor's current is run up over 2 s and lifts the sled to the middle line, where the ladders carry no current. The motors start. Between 80 and 120 m/s the floor's current is run down, and the ladders take the weight.

| Time | Speed | Distance | The floor's share | Magnets below the middle line | The ladders carry | Ladders' drag on the craft | A meter of ladder warms by |
|---|---|---|---|---|---|---|---|
| -3.0 s | 0 | 0 | 0 | 60 mm (resting) | 0 | 0 | 0 |
| -1.0 s | 0 | 0 | all | 54 mm, rising | 0 | 0 | 0 |
| 1.2 s | 10 m/s | 6 m | all | -1.9 mm | -5% | 43 kN | 5.9 K |
| 6.2 s | 50 m/s | 151 m | all | 0 | 0 | 0.1 kN | 0 |
| 9.8 s | 80 m/s | 390 m | all | 0 | 0 | 0 | 0 |
| 12.3 s | 100 m/s | 610 m | half | 1.4 mm | 50% | 29 kN | 4.0 K |
| 14.8 s | 120 m/s | 880 m | none | 2.7 mm | 100% | 84 kN | 11.6 K |
| 23.4 s | 190 m/s | 2,212 m | none | 2.5 mm | 100% | 50 kN | 6.9 K |

The largest warming of the ladder anywhere is 44 K, in the first second, while the sled is still settling from the lift at a few meters a second. A gentler lift would lower it. Round 42 had 15 K for a sled let down from wheels at 100 m/s, and took 100 K as the most a launch may leave.

**The floor's length.** The floor is needed to 120 m/s, 880 m and 14.8 s from the start. The sled is 10,000 m long and all of it rests on the floor. So the floor is 10,880 m long: the heavy floor under the craft's 240 m and the 880 m it runs, and the light floor under the other 9,760 m. Round 43 wrote 615 m and 93 t for a loading place. That left out the sled's own length.

**Across the track** the floor pushes the sled off the middle while it carries the weight, with 0.37 MN/m for each meter under the craft. The motors hold it by control from rest (round 43 Part W), and the ladders' own hold sideways comes up with the speed. That was not run here.

### 3. The empty sled coming back

The launch covers 194,863 km and the braking 86,567 km. Left to itself the sled stops 6.33 laps from its start, a third of a lap past the loading place. The ladders do not carry a sled below about 80 m/s, so it has to come to rest over a fed floor. The braking is timed for that: the sled coasts for 29,883 km before it brakes (16.6 minutes at 30 km/s), and then stops at the loading place it left. From 120 m/s down the floor takes the weight back from the ladders, the reverse of item 2. At rest the floor's current is run down over a few seconds and the sled is set down on the floor. So the sled needs no way of its own to get to a loading place. The cycle is launch 166, coast 17 and braking 74 minutes.

### 4. How many loading places

Round 34's day of seven launches has them 3.43 hours apart from one starting place. Each loaded sled stands there 3 to 3.5 hours, and each empty sled is taken off the track within 40 minutes of stopping. With the braking timed as in item 3, the empty sled stops at that same place. **So the ring needs one fed floor, 10.9 km long.** A second one, for a spare or for sleds taken off elsewhere, is the same again.

One floor is 188 t under the craft's stretch and 102 t under the rest, 290 t in all, against 130,560 t of casing over the same length. Its cold box takes about 16 W on each meter, 178 kW for the floor. On the ring's scale that is nothing. The ring that carries the mixed arrangement is round 42's: 115,759 kg/m and 5,148 Mt.

**Not looked at:** with launches 3.43 hours apart and a cycle of 4.3 hours, two sleds are on the one track at once. Round 34 has that too.

### 5. What is still not shown for the ladders

**Settled since round 42:** the sled's motion on the ladders' spring with dampers (round 43 Part C: a soft spring and a passive eddy-current damper); the wheels (not needed: this part); what holds the sled sideways near the orbital velocity (round 43 Part D: the motors).

**Still open:** a field calculation of the ladder in three dimensions (the circuit model is checked only against the SCMaglev at 139 m/s); currents in the walls, the cryostats and the deck; the magnets at 9 T and 20 K with the whole load carried through them; joints in the ladders' rails, which 200 kA crosses; the rails as thin strips at 7.5 kHz; the 3 kV on the rungs in the thin plasma; the motor beside magnets that alternate at 7.5 kHz (round 43 Part D: estimates only); a wall straight enough for a crewed launch (round 43 Part C).

## Part F. The release, and the cable's bearing

Logs: `partF_release.txt`, the runs in `frun/`. SIM: round 35's fine model of the release, `tools/round35_plan.release_case` as it stands (400 km of casing and cable in 20 m pieces, the sled at 30 km/s), with the craft's hold given its own time and share (R7). 16 runs, 3 to 24 minutes each.

"The gap" is the gap of the casing's own bearing on the cable, 100 mm. "Gap error" is how far it is from what the plan has for it. The bearing's protection acts at 15 mm.

### 1. What the cable's bearing sees in the planned release

The craft's pull of 625 MN is let go at once, at the moment and place the plan has.

| Largest gap error | Before | After |
|---|---|---|
| At the spacecraft | 0.03 mm | 0.83 mm |
| Along the sled | 0.00 mm | 0.82 mm |
| Within 5 km of the place of release | 0.01 mm | 0.44 mm |
| Elsewhere behind the sled | 0.03 mm | 0.89 mm |
| Ahead of the sled | 0.27 mm | 0.81 mm |

The largest anywhere is 0.89 mm: 6% of the 15 mm at which the protection acts, and under 1% of the gap. Around the whole ring, round 35's ring model has 1 to 2.5 mm for the same release when the ring has leaned into it for 30 to 45 minutes. That was not run again here.

### 2. How wrong a release may be

Each of these is a run of its own. The plan is the same in all of them, and only what the craft's hold really does is changed.

| What the hold does | Largest gap error | When | Where | Over 15 mm from |
|---|---|---|---|---|
| As planned | 0.89 mm | | | never |
| Lets go 0.01 s late | 30.8 mm | 0.04 s | at the spacecraft | 0.02 s |
| Lets go 0.1 s late | 108 mm | 0.87 s | behind the sled | 0.02 s |
| Lets go 1 s late | 497 mm | 7.6 s | behind the sled | 0.02 s |
| Does not open at all | 479 mm | 7.6 s | behind the sled | 0.02 s |
| Lets half of the craft go | 240 mm | 7.6 s | behind the sled | 0.12 s |
| Lets go 0.01 s late, the tracks following the craft | 10.5 mm | 0.51 s | within 5 km of the place of release | never |
| Lets go 0.1 s late, the tracks following the craft | 95 mm | 1.0 s | behind the sled | 0.04 s |
| Lets go 1 s late, the tracks following the craft | 555 mm | 7.6 s | behind the sled | at once |

"The tracks following the craft" means that the compensation tracks take the craft's push from what is really on the sled, and only the reference is on the clock. All of these peaks are within the 7.6 s after the planned moment that a run covers. The slow ones are still growing at its end.

By adding (R7), checked against the run with half of the craft let go (240.0 mm by adding, 239.5 mm in the run):

| | Largest gap error within 7.6 s |
|---|---|
| The craft 1% heavier or lighter than planned | 5.7 mm |
| 5% | 25 mm |
| 20% | 97 mm |
| 99% of the craft let go, the rest held | 5.7 mm |
| 90% | 49 mm |

An early release is the same as a late one with the sign turned.

**The tolerance.**

- **In time:** under 5 mm for a release that is off by 1.4 ms, and under 15 mm for 4.7 ms, when the tracks are on the clock. With the tracks following the craft: about 5 ms and 15 ms. At 30 km/s, 5 ms is 150 m of track.
- **In the craft's mass, or in the share let go:** under 5 mm for 0.9% off, under 15 mm for 2.9% off, within the 7.6 s of a run.

**Why it is so tight.** Each meter of casing gets a push from the craft as it passes, and an equal pull from the compensation tracks. Together they are nothing. Apart, each is 1.7 m/s for the casing (Chapter 7's figure). If the craft is still on the sled 10 ms after the tracks have stopped pulling for it, 300 m of casing has had the one without the other.

### 3. Every way to make the release gentle or safe

**(a) The plan alone.** Under a millimeter when it goes as planned, and the tolerance of item 2 when it does not. So the release has to be one event, in which the hold, the tracks and the reference agree to a few milliseconds, and the craft's mass has to be known to a percent. The load on the sled's bearing gives the mass for three hours before the release.

**(b) Paul's lines on spools, as a spread of the pull.** Now as releases of their own, with the plan made for the spread:

| | Largest gap error |
|---|---|
| The planned release, at once | 0.89 mm |
| Spread over 1 s | 4.6 mm |
| Spread over 3 s | 1.5 mm |

Round 43 had 0.57 and 0.24 mm by adding up. The runs of their own are larger. In them the reference is made in steps of 0.2 s while the pull falls smoothly, and that mismatch shows. So a spread is not shown to do better than the planned release at once, and it is not needed for it.

**The spools, with looked-up figures.** Superconducting machines that have been built and tested give 0.5 kW for a kilogram (a 36.5 MW ship motor) to 8.8 kW (1.3 MW at 10,000 turns a minute). Designs on paper give 16 to 40 [25, 26]. Round 43 took 20 from memory, which is a paper figure.

| Spread | Peak | Energy | Motors at 8.8 kW/kg | Motors at 25 kW/kg | A carbon friction brake at 1.64 MJ/kg [27] |
|---|---|---|---|---|---|
| 1 s | 5.7 GW | 3.2 GJ | 643 t | 226 t | 1.9 t |
| 3 s | 17.0 GW | 28.6 GJ | 1,929 t | 679 t | 17.4 t |

A friction brake of carbon is also its own heat store, and it holds at no speed. It is the lighter spool by far.

**How long a spread would have to be for a release with no preparation.** The preparation is the ring leaning into the release. Its long shapes grow by e in 290 to 1,000 s (round 35), which is why it takes 30 to 45 minutes. A spread stands in for it only if it is as long. The line paid out is a T^2 / 6: 74 km for 60 s, and 67,000 km for 30 minutes. So a spread cannot stand in for the preparation. The hand reasoning is right.

**(c) The same lines as a second hold.** The spools stay locked. Lines for 1.5 times the craft's 618 MN at 12.5 GPa are 742 cm2 of line, 126 kg for each meter of their length [density 1,700 kg/m3 ASSUMED]. Five meters of them is 0.6 t. If the main hold lets go at the wrong moment, the lines keep the craft on the sled and nothing reaches the ring. It takes no power and no heat store.

It makes an early release impossible. It does not help a release that comes late or not at all: the plan then runs without the craft leaving, which is the run "does not open at all" above, 479 mm and growing. So two holds in a row guard against opening early, and each of them needs two openers side by side to guard against not opening.

What the sled and the ring do when a release is called off in time: the sled is braked with the craft on it. `lsm_simulation.py` brakes the empty sled only, so that was NOT RUN.

**(d) A release in parts,** some seconds apart, each part with its own plan (by adding up the planned run):

| | Largest gap error |
|---|---|
| One release | 0.88 mm |
| 2 parts, 1 s apart | 0.51 mm |
| 4 parts, 1 s apart | 0.30 mm |
| 4 parts, 2 s apart | 0.22 mm |
| 8 parts, 0.5 s apart | 0.21 mm |

A part let go at the wrong moment does a half, a quarter or an eighth of the harm of item 2. That is its real use: with eight parts, one part 10 ms late is 4 mm in place of 31. It takes a craft that comes apart, or several craft on one sled, each with its own hold. The whole pull is still lost within seconds, so the preparation is the same.

**(e) More reach for what answers on the ring,** for a release with no plan at all. Round 35's unplanned release: the tracks pull as if the craft were there until the controllers know, then bring the casing back with their rated force, 574 kN/m for the pair.

| | Largest gap error within 7.6 s | Over 15 mm from |
|---|---|---|
| Known after 100 ms | 479 mm | 0.02 s |
| Known after 10 ms | 479 mm | 0.09 s |
| Known after 10 ms, tracks 3 times as strong | 479 mm | 0.09 s |
| Known after 10 ms, tracks 10 times as strong | 479 mm | 0.09 s |
| Known after 1 ms, tracks 10 times as strong | 478 mm | 0.09 s |

More force does nothing. Knowing sooner moves the first 15 mm from 0.02 s to 0.09 s and no further. What comes after is the cable, relieved of the craft's pull, leaving the path the casing is held to, and no force at the sled answers that. The lean takes 30 to 45 minutes (round 35). The launch lines near the place of release were not run here.

### 4. My reading

**What protects the cable's bearing is that no release happens that is not the planned one, at the planned moment.** Everything else follows from that. In order of what each does:

1. **The plan and the lean,** 30 to 45 minutes ahead, as the book has it. With it the release is 0.9 mm at the sled and 1 to 2.5 mm around the ring.
2. **One trigger.** The hold, the compensation tracks and the reference have to agree to about 5 ms. The surest way is that the hold's opening is itself what starts the tracks' and the reference's part, and not three clocks.
3. **Two holds in a row, each with two openers.** The second hold can be Paul's lines with the spools locked: half a tonne. An early release then needs two failures, and a release that does not come needs two.
4. **The craft's mass known to a percent,** from the sled's own bearing during the three hours of the launch.
5. **The release in parts,** if the craft allows it. It does not make the planned release gentler in any way that matters, but it divides the harm of a part that goes wrong.
6. **A last look before the lean begins.** Round 35 has that in the last 25 minutes the release can be neither moved nor cancelled. So every check of the holds belongs before that.

A spread of the pull over seconds is not on the list. It does not replace the preparation, it is not needed for the planned release, and its spools are a new thing that can fail.

**What the book should say the design is:** the release is prepared 30 to 45 minutes ahead; it is one commanded event, with the tracks and the hold tied together to a few milliseconds; the craft is held twice; and a release that is not as planned is prevented, because it cannot be answered.

## Part G. One table, and the chapter's two arrangements

Log: `partG_one_table.txt`. Kilograms on each meter; the craft of 5,000 t on 200 m at 30 km/s. The cold is the compressor power for the track's own cold, by the plants' looked-up figures, with the book's rule in brackets.

| | Track on each meter of ring | The ring that carries it | Cold on each meter | Cold around the ring | Magnets under the craft | Loaded sled | Launch | What holds the gap | Run in time |
|---|---|---|---|---|---|---|---|---|---|
| Paul's fed floor, lengths closed, winding at 30 K in a nitrogen shield | 339 kg | 118,602 kg/m, 5,275 Mt | 0.49 kW (2.9 kW) | 22 GW (130 GW) | 238 kg | 8,656 t | 160.2 min | Itself, at every speed | Yes (Part D) |
| The same, winding at 70 K | 2,965 kg | 142,103 kg/m, 6,320 Mt | 0.40 kW (2.4 kW) | 18 GW (106 GW) | 238 kg | 8,656 t | 160.2 min | Itself, at every speed | Yes (Part D) |
| Mixed: aluminium ladders around the ring, a fed floor to load | 21 kg | 115,759 kg/m, 5,148 Mt | none (178 kW at a loading place) | none | 696 kg | 8,996 t | 166.5 min | Itself: the ladders are a spring | The hand-over (Part E); the ladders with dampers (round 43) |
| Round 42 A: attraction to a steel rail | 1,919 kg | 132,737 kg/m, 5,903 Mt | none | none | 3,532 kg | 9,880 t | 182.9 min | A control on the sled, within 3 ms | Yes (round 40) |

With no track the ring is 115,569 kg/m and 5,140 Mt. The sled's own cold is carried on the sled and is not in the table.

**What is not shown, for each.**

- **Paul's fed floor:** a field calculation of the rows with their ends and the U's walls; the lengths' switches and supplies as hardware; a length that goes normal with 131 MJ in it; the cold box, its straps and its heat shields as a design, with no continuous metal toward the sled; the craft's two ends, where a partly covered length pulls harder; what centers the sled below the orbital velocity (round 43 Part W: scaled, not sized); the sled's magnets held at a steady current while the track's flux through them changes.
- **The mixed arrangement:** round 42's list for the ladders (Part E item 5); the floor's hold across the track during the hand-over; two sleds on one track.

**What each is best at.**

**Paul's fed floor** is best at room and at the sled. The sled rides at 100 to 200 mm over a floor that holds its gap at every speed, with nothing to switch at the orbital velocity and no alternating field anywhere. The magnets under the craft are a third of the ladders', and the launch is six minutes shorter. It lifts a standing sled by itself. Its price is a track that is cold all the way round: 339 kg on each meter, 1.8 million lengths with a switch each, and a cold plant of about 22 GW.

**The mixed arrangement** is best at the ring. Its track is 21 kg of aluminium on each meter with no cold, no supplies and no switches for all but 11 km of the ring, and it is a spring both ways with nothing to control. Its price is on the sled: magnets of 9 T at 20 K, 50 mm of room, a field that alternates at 7.5 kHz beside the motor, and a wall that has to be very straight for a crewed launch.

**My reading.** Round 43 said to look at the mixed arrangement next, because Paul's floor needed a control that had not been run. That reason is gone: with its lengths closed the floor holds its own gap, and it has been run. What is left between the two is the price of a cold track against the price of a 9 T sled. By Paul's first test of round 42, the mass on each meter of ring, the mixed arrangement still wins, 21 kg against 339. By what has been shown to work at 30 km/s and what is left open, they are now about level. The chapter can describe both without choosing.

## What was not run, and what is not shown

1. **No field calculation** of the floor's rows was made. The rows are sheets of current with the windings' depth, the same all along the track. Their ends at the craft's nose and tail are handled only as lengths that are partly covered.
2. **The superconductor's heat** (Part B) is a formula on the model's field, times a factor from a run of one bundle by itself. Bundles packed side by side, the tape's real critical current against the field's direction, and a tape that carries a steady current in a swinging field below the threshold are not in it. The winding's layout (bundles of 100 tapes in series) is assumed.
3. **The cold** (Part C) is a budget from looked-up figures, not a design. The straps' strength is for E-glass at room temperature. No plant figure was found for 30 K or 50 K. The straps or posts for the push at rest are not sized. The current leads are taken at their least.
4. **The gap in time** (Part D): the craft is one stiff body; the sled's other 9,760 m, the craft's own bending, and the sled across the track are not in it. The damping law is one design. The launch run uses very short lengths.
5. **The held-current floor** was not given a control that drives each length while the craft is over it.
6. **The mixed arrangement's hand-over** is run for each meter under the craft, not for the sled as a body, and not across the track.
7. **The release:** the ring-scale preparation was not run again (round 35's figures are quoted). Every release run covers 7.6 s after the planned moment. A spread release with a smooth reference, the launch lines near the place of release, and braking the sled with the craft on it were not run.
8. **Two sleds on one track** in the day of seven launches.
9. **Cost.** Nothing here weighs 150 kg of tape on each meter of ring against a 9 T sled.
10. **No deployment** was run, by Paul's ruling.

## Every assumed figure

| Figure | Value | What it does |
|---|---|---|
| Cryostat walls between the two windings | 40 mm | Sets 140 mm from winding to winding at 100 mm of room |
| Coil sides' width | 0.6 of the pole pitch | The windings' shape |
| In hand on the pull | 1.25 (the root of it on each side's current) | Round 37's margin |
| Tape at half of its limit | 0.5 | Chapter 7's rule |
| Formers, cryostat, carriers | tape x 2.3 | Round 37's rule; every magnet and track mass |
| kappa | 3 | The floor's stiffness and its 31% of overload |
| Tape A between 30 and 70 K | falls as the repository's 2019 sample was measured to fall | The 50 K winding, and where a tape shares its current |
| Ties across the floor | stainless steel at 200 MPa | 429 kg on each meter |
| A bundle | 100 tapes, 12 mm by 10 mm, in a 16 mm cell, in series | Part B |
| Copper on a tape | 20 um in all, a quarter of the mass | Part B's copper heat; the tape's heat capacity |
| The tape's voltage law | power 25 | Part B's run (measured tapes: 18 to above 30 [17]) |
| Bundles laid along the field's change | to 3 degrees | Part B's "net" rows |
| Resistivity of stainless steel and cold aluminium | 0.72 and 0.0025 micro-ohm m | How long a sheet's currents last (Part B item 4) |
| Hastelloy's heat capacity | stainless steel's [22]; carried down to 20 K | How far a pass warms the tape |
| Plants at 30 K and 50 K | 30% and 35% of the ideal | Part C |
| Plants' share of the ideal with heat given up at 400 K | unchanged | Part C's last column |
| Strap length; cold box beyond the coil sides | 0.30 m; 0.2 m each side, 0.3 m deep | Part C's leak |
| The floor's waves | 3 mm (tests); eight of 1 mm (the launch) | Part D |
| Rest height on the floor; hand-over speeds | 60 mm; 80 to 120 m/s | Part E |
| Line density | 1,700 kg/m3 at 12.5 GPa | Part F's second hold |

## Book checks (reported, nothing edited)

Nothing about the sled's bearing goes into the book until Paul has ruled. These are for the new chapter and for the places it touches.

1. **The stored energy of round 43** is halved (0.72 MJ on each meter for its floor at working currents, not 1.81 at rating). If the book session has carried 1.81 MJ/m, 80 TJ, 54 GW or 1.08 GW for each percent anywhere, they are wrong by a factor of two.
2. **"A closed coil does not hold the gap"** (round 43) is wrong. With the sled carrying about three times the ampere-turns left in the track, closed lengths hold the gap at every speed.
3. **The heat in the track's tape:** round 43's 65 kJ on each meter for a pass and 1,352 TJ of compressor work for a launch were upper estimates for single tapes. For tapes stacked in bundles, 0.013 kJ at 30 K and 0.77 kJ at 70 K.
4. **The cold plant's rule** (5% of the ideal against 400 K) is 4 to 6 times worse than large plants that exist. It is used through the book (Tables 14.2, 16.2 and the 156 GW). This round does not change it. It is worth a look by itself.
5. **No continuous metal between the sled's magnets and the track's windings.** If the chapter draws a cryostat, its face toward the sled is glass fibre or slit metal.
6. **Section 10.2, the release.** The planned release stands (0.89 mm here for the 5,000 t craft on 200 m). New: the hold, the tracks and the reference have to agree to about 5 ms; the craft's mass has to be known to about a percent; a hold that does not open is as bad as a release with no preparation. Worth a sentence each.
7. **Section 10.2, "the casing meets the cable within a second at 29 km/s"** for a release with no preparation: confirmed in kind (over 15 mm within 0.02 to 0.09 s, 479 mm within 7.6 s), and more force in the tracks does not change it.
8. **The loading place** for the mixed arrangement is 10.9 km of floor, not 615 m.
9. **Round 43's 20 kW for a kilogram** of superconducting motor is a paper figure. Built machines give 0.5 to 8.8.

## References

Looked up for this round on 15 December 2026. "Opened" means the page or file itself was read. Where it was not, the reference says so.

1. Earnshaw, S., "On the Nature of the Molecular Forces which regulate the Constitution of the Luminiferous Ether", Transactions of the Cambridge Philosophical Society, Vol. VII, Part I, pp. 97-112 (read 18 March 1839; the volume is dated 1842). Opened in the scanned volume.
2. Norris, W. T., "Calculation of hysteresis losses in hard superconductors carrying ac: isolated conductors and edges of thin sheets", Journal of Physics D: Applied Physics 3 (4), 489-507 (1970), DOI 10.1088/0022-3727/3/4/308. Citation from Crossref; the paper was not opened. Formula as quoted in [5].
3. Brandt, E. H., Indenbom, M., "Type-II-superconductor strip with current in a perpendicular magnetic field", Physical Review B 48 (17), 12893-12906 (1993), DOI 10.1103/PhysRevB.48.12893. Citation from Crossref; the paper was not opened. Formula as quoted in [4] and [6].
4. Grilli, F., Pardo, E., Stenvall, A., Nguyen, D. N., Yuan, W., Gömöry, F., "Computation of Losses in HTS Under the Action of Varying Magnetic Fields and Currents", IEEE Transactions on Applied Superconductivity 24 (1), 78-110 (2014), DOI 10.1109/TASC.2013.2259827, arXiv:1306.6251. Opened. Eq. (35): the slab.
5. Clem, J. R., "Field and current distributions and ac losses in superconducting strips", Physical Review B 80, 184517 (2009), arXiv:0909.1351. Opened.
6. Furman, G., Spektor, M., Meerovich, V., Sokolovsky, V., Journal of Superconductivity and Novel Magnetism 24, 1045-1051 (2011), arXiv:1005.4819. Opened.
7. Mawatari, Y., "Critical state of periodically arranged superconducting-strip lines in perpendicular fields", Physical Review B 54 (18), 13215-13221 (1996), DOI 10.1103/PhysRevB.54.13215. Citation from Crossref; not opened.
8. Jiang, Z., Zhou, W., Li, Q., Yao, M., Fang, J., Amemiya, N., Bumby, C. W., "The dynamic resistance of YBCO coated conductor wire: effect of DC current magnitude and applied field orientation", Superconductor Science and Technology 31, 035002 (2018), DOI 10.1088/1361-6668/aaa49e. Accepted manuscript opened.
9. Bykovsky, N., De Marzi, G., Uglietti, D., Bruzzone, P., Muzzi, L., "Magnetization loss for stacks of ReBCO tapes", Superconductor Science and Technology 30, 024010 (2017), DOI 10.1088/1361-6668/30/2/024010. Preprint opened.
10. Sumption, M. D., Collings, E. W., Barnes, P. N., "AC loss in striped (filamentary) YBCO coated conductors leading to designs for high frequencies and field-sweep amplitudes", Superconductor Science and Technology 18 (1), 122-134 (2005), DOI 10.1088/0953-2048/18/1/020, arXiv:cond-mat/0410300. Opened.
11. Homan, J., Redman, R., Ganni, V., Sidi-Yekhlef, A., Knudsen, P., Norton, R., Lauterbach, J., Linza, R., Vargas, G., "Commissioning of a 20 K Helium Refrigeration System for NASA-JSC Chamber A", CEC-ICMC 2013, NASA Technical Reports Server 20130013844. Opened.
12. Millet, F., Tavian, L., "Outcome of the engineering studies for the FCC-hh cryoplants", FCC Week 2019, 26 June 2019, slide 5. Opened.
13. Ishii, M., Hirai, H., Ozaki, S., "Utilizing of Mixture Refrigerant in Brayton Cycle Using Turbomachinery", Taiyo Nippon Sanso Technical Report No. 41 (2022). Opened.
14. Gondrand, C., "Turbo-Brayton cryogenic systems", Air Liquide, EASISchool2, 4 October 2019. Opened.
15. Parma, V., "Cryostat Design", CERN Accelerator School: Superconductivity for Accelerators, CERN-2014-005, pp. 353-399, DOI 10.5170/CERN-2014-005.353, arXiv:1501.07154. Opened.
16. Hust, J. G., "Thermal Conductivity of Glass Fiber/Epoxy Composite Support Bands for Cryogenic Dewars, Phase II", NBSIR 84-3003, National Bureau of Standards, March 1984. Opened; the sums over temperature are worked from its Table 2. Also: NIST Cryogenic Material Properties, G-10 CR (Fiberglass Epoxy). Opened.
17. Pardo, E., Souc, J., Frolek, L., "Electromagnetic modelling of superconductors with a smooth current-voltage relation: variational principle and coils from a few turns to large magnets", Superconductor Science and Technology 28, 044003 (2015), arXiv:1410.0772. Opened.
18. Ballarino, A., "Current Leads, Links and Buses", CERN-2014-005, pp. 547-558, DOI 10.5170/CERN-2014-005.547, arXiv:1501.07166. Opened. Table 1.
19. Kasen, M. B., "Cryogenic properties of filamentary-reinforced composites: an update", in NBSIR 80-1627, National Bureau of Standards, 1980, p. 263 on. Opened (scan).
20. Reed, R. P., McColskey, J. D. (eds.), "Composite Struts for SMES Plants", NISTIR 5024, NIST, October 1994. Opened (scan; the table's columns were scrambled, so the 1,100 MPa is UNVERIFIED).
21. NIST Cryogenic Material Properties, OFHC Copper: the fit for heat capacity. Opened.
22. Hussain, A., Dadhich, A., Pardo, E., Superconductor Science and Technology 38, 105012 (2025), arXiv:2507.20178. Opened. Table 1 (stainless steel taken for Hastelloy), and a critical temperature of 92 K as a modelling figure. Hastelloy's own heat capacity (Lu, J., Choi, E. S., Zhou, H. D., Journal of Applied Physics 103, 064908 (2008)) was NOT FOUND in the open.
23. Simon, N. J., Drexler, E. S., Reed, R. P., "Properties of Copper and Copper Alloys at Cryogenic Temperatures", NIST Monograph 177 (1992). Opened; the resistivity figures are worked from a formula rebuilt from a damaged scan and are UNVERIFIED.
24. You, J. S., Yang, J. H., Song, K. J., "Superconductivity for HTS GdBCO CC with heat treatment", Progress in Superconductivity and Cryogenics 23 (1), 12-16 (2021), DOI 10.9714/psac.2021.23.1.012. Opened: onset near 93.0 K.
25. Haran, K. S., Kalsi, S., Arndt, T., Karmaker, H., Badcock, R., Buckley, B., Haugan, T., Izumi, M., Loder, D., Bray, J. W., Masson, P., Stautner, E. W., "High power density superconducting rotating machines - development status and technology roadmap", Superconductor Science and Technology 30, 123002 (2017), DOI 10.1088/1361-6668/aa833e. Opened.
26. Jansen, R. H., De Jesus-Arce, Y., Dyson, R., Woodworth, A., Scheidler, J., Edwards, R., Stalcup, E., Wilhite, J., Duffy, K., Passe, P., McCormick, S., "High Efficiency Megawatt Motor Conceptual Design", NASA Glenn, NASA Technical Reports Server 20190002832. Opened.
27. Bok, L. D., "Engineering report. Part 3: NASA lightweight wheel and brake sub-system. Lightweight brake development", B. F. Goodrich, NASA-CR-134130 (1973), NASA Technical Reports Server 19740004393. Opened (poor scan).
28. Taylor Devices, "Fluid Viscous Dampers & Lock-Up Devices Dimensions", Rev 2-2025. Opened: 250 kN, 41 to 45 kg; 500 kN, 82 to 98 kg. This confirms round 43's 50 to 100 kg for 287 kN.
29. Koettig, T., Borges de Sousa, P., Bremer, J., "Introduction to Cryogenics", CERN Accelerator School 2024, slides 26-29. Opened.
30. Strobridge, T. R., "Cryogenic Refrigerators - An Updated Survey", NBS Technical Note 655 (1974). Opened; its figures of share against size are in a graph that was not read.
31. Senatore, C., Barth, C., Bonura, M., Kulich, M., Mondonico, G., "Field and temperature scaling of the critical current density in commercial REBCO coated conductors", Superconductor Science and Technology 29, 014002 (2016), arXiv:1512.01930. Opened.
32. Tape dimensions: Hanyu, S., Fujita, S., Adachi, Y., Kakimoto, K., Iijima, Y., Daibo, M., "Recent status of Fujikura's 2G HTS wire", IEEE CSC & ESAS Superconductivity News Forum 52 (2023); Hazelton, D. W., "SuperPower 2G HTS Conductor", WAMHTS-1 (2014); Barth, C., Mondonico, G., Senatore, C., arXiv:1502.06713 (2015). Opened.
33. NIST Chemistry WebBook, saturation properties of nitrogen, neon, hydrogen and helium. Opened.
34. Haynes International, "HASTELLOY C-276 alloy" data sheet; Aurubis, "Material Datasheet Cu-OFE". Opened: 8.89 and 8.94 g/cm3.

**NOT FOUND, and what rests on it:** the strength of an S-glass band at 77 K (the straps' section, and so 7 of the 27 W on a meter); a plant's work for a watt at 30 K and at 50 K (the cold winding's own plant, about a seventh of the cold's power); Hastelloy's heat capacity (how far a pass warms the tape, which is a tenth of a kelvin either way); the voltage-law power of a tape at 20 to 65 K in field (the copper's small part of Part B); a maker's mass for a meter of tape (the repository's 8.2 g is kept).

## Files

- `tools/round44_fed_floor.py`: the tool (parts A, B, C, D, E, F, G; BRUN, DRUN, FRUN for the kept runs).
- `docs/round44_derivations_2026-12.md`: formulas R1 to R7.
- `docs/round44_fed_floor_cold_and_release_2026-12.md`: this report.
- `docs/round43_track_coils_and_dampers_2026-12.md`: a correction note added at its top.
- `runs/round44_logs/`: one log and one json for each part, the kept runs, and the two lookup notes. The folder `runs/` is not in the repository.
