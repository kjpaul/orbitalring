# Round 42: the sled's bearing, with attraction, repulsion, or both

Report for Paul, 15 December 2026. Brief: `Vol_III/Claude_Code_instructions_round42_sled_ems_and_eds_2026-12-15.md`. Tool: `tools/round42_sled_ems_eds.py`. Formulas: `docs/round42_derivations_2026-12.md` (Z1 to Z9). Logs: `runs/round42_logs/`. Continues rounds 37 and 40. Nothing in `Vol_III` was edited, and no default of an existing tool was changed.

All of it is for the 5,000 t craft resting on 200 m, released at 30 km/s. I found no reason for a shorter length than 200 m.

## The plain answer

**Repulsion can hold the sled, both ways, and the track for it weighs about 21 kg on each meter of ring against 1,919 kg for the steel rail.** That is the main finding of this round. It comes from Paul's two ideas put together: magnets on the sled at a steady high field, colder than nitrogen, and the SCMaglev's figure-eight coils in the track. It is a first sizing on a circuit model, and a good deal is not shown for it.

**The loads.** The craft puts 25,000 kg on each meter. Below the orbital velocity (the first 15 minutes) it presses toward the Earth with at most 198 kN on each meter. Above it the craft pulls outward, up to 3,090 kN on each meter at the release. The bare sled is 2.8 and 44 kN on each meter. So the weight is 6% of the load at the release.

**Four arrangements, and what is where in each.** The track is on the outside of the casing and the sled rides over it. "Outward" is away from the Earth.

**A. Attraction both ways** (rounds 37 and 40). On the casing: a flat steel rail, 1,919 kg on each meter of ring. On the sled, above the rail: iron-pole magnets, 15 mm from it. On the sled, below the rail: a small second set, hooked under the rail's center strip. Above the orbital velocity the craft pulls outward and the main magnets pull the rail outward with them. Below it the hooked magnets pull up on the rail's underside to carry the weight. The gap runs away if left alone, so it needs a control that acts within 3 ms, and the hooked magnets catch the sled on the rail.

**B. Repulsion below the orbital velocity, attraction above it** (Paul's first idea). On the casing: the same steel rail, and beside it a strip of aluminium sheet, 30 kg on each meter of ring. On the sled, above the track: the main magnets, and push magnets over the sheet. Below the track: nothing. Below the orbital velocity the push magnets drive currents in the sheet, and those push the sled outward and carry the weight. Above it, as A. It works. It takes everything out from under the rail. It does not make the ring lighter, and it needs wheels for the first seconds.

**C. Attraction, with repulsion as the keeper of its gap** (Paul's "if the gap starts to close the EDS magnets work to quickly compensate"). The physics is right, and the sizes are against it. A sheet that keeps a 15 mm gap needs push magnets with a pole every 50 mm, takes 30 to 50% of the attraction, and its face melts at 30 km/s. Null-flux coils that keep the gap have to be about twice as strong as null-flux coils that hold the sled with no attraction at all.

**D. Null-flux coils alone** (Paul's second idea, the SCMaglev's coils). On the casing: two thin walls of carbon fibre that stand up from the deck and run along the ring, with an aluminium ladder in each. 21 kg on each meter of ring. On the sled: magnets with no iron on both faces of each wall, about 9 T in the winding, tape at 20 or 30 K. Nothing is above or below anything: the magnets are beside the walls. When the magnets are level with the ladder's middle line, no current flows. When the craft pulls the sled outward, the magnets ride outside the middle line, currents flow in the ladder, and they pull the magnets back toward the Earth. When the sled presses toward the Earth, it is the other way. The ladder is pulled along the wall's own height, so the wall is in tension. Nothing runs away, nothing is switched at the orbital velocity, and the room is 50 mm.

**Paul's questions, in his words.**

**"Do we add EDS for the pre-orbital velocity part since it pushes down instead of up?"** It can be done (B). Push magnets of 195 kg on each meter under the craft over a 10 to 20 mm sheet carry the weight from 10 to 20 m/s. The sheet's heat at low speed is the limit: wheels are needed to 50 m/s with a 20 mm sheet and to 200 m/s with a 10 mm sheet. It saves no mass on the ring. What it buys is a sled with nothing under the rail.

**"Set to DC at a very high field, maybe use LH2 instead of LN2 ... 10 T or maybe even 20 T."** Yes, and it is the key. The field that the sled's load asks for comes out at 7 to 10 T in the winding. Nitrogen is too warm for it: with the casing's tape at 70 K no magnet closes. Published tape at 20 K does it, and at 30 K with 45% more tape, so liquid hydrogen is the easy cryogen and not the only one. 20 T is not needed. It would cost seven to nine times the magnet and buys nothing for this load. Hydrogen for a launch: 1.3 t.

**"Then the EDS gap could be held by hydraulics instead of a changing field."** For repulsion, yes. A null-flux track is a spring. It does not run away, and the sled bounces on it at 2 to 9 Hz. What it lacks is damping, and hydraulic dampers do that. For attraction, no: iron poles at 12.6 g run away in 13 to 17 ms, hydraulics that carry meganewtons answer in about 10 ms, and the gap at which they would be fast enough is 85 to 146 mm, with a rail of 11 to 19 tonnes on each meter. At the crewed 3 g they would do at 20 to 35 mm.

**"When the sled passes orbital velocity the EMS magnets are lowered."** In B they are: they stand off at 50 to 100 mm while the sheet carries the sled, and come down to 15 mm in the five minutes before the orbital velocity, with their own control on. The sheet does not hold the sled through that by itself. In D nothing is lowered.

**"Is this feasible? That puts everything supporting the sled above the track."** B does that and is feasible. D does better: it puts nothing under anything, and takes the steel rail away as well.

**"The Japanese SCMaglev figure 8 coils in the track ... once the sled is going fast enough."** They hold the sled both ways from about 10 m/s, and without burning the track from about 100 m/s. Built as the SCMaglev builds them, as separate coils, they do not survive 30 km/s: each coil has 95 kV where its conductor crosses itself, and the magnets see the separate coils go by as a ripple that would heat their cryostats by megawatts on a square meter. Built as a ladder, with the two opposed halves in the magnet and not in the coil, the same principle has neither problem. That form is this round's own, and I know of nothing built that way.

**"The EMS magnets could be moved away from the ferromagnetic plate."** With null-flux coils strong enough to matter, the attraction magnets and the steel rail are not needed at all.

**The table.** Kilograms on a meter, for the craft on 200 m:

| | On each meter of ring | On each meter of sled under the craft | Along the rest of the sled | Loaded sled | Launch |
|---|---|---|---|---|---|
| A. Attraction both ways, 15 mm, 70 K | 1,919 kg | 3,532 kg | 50 kg | 9,880 t | 182.9 min |
| B. Sheet below the orbital velocity, attraction above | 1,950 kg | 3,514 kg | 49 kg | 9,873 t | 182.7 min |
| D. Null-flux ladders alone, 50 mm of room, 20 K | **21 kg** | 683 kg | 27 kg | 8,980 t | 166.2 min |
| E. Magnets with no iron over a steel rail, 10 to 20 T | 300 to 550 kg | 700 to 4,000 kg | Not sized | | |

**Does the drag rule repulsion out?** No. Carrying the whole load on a plain sheet would cost 6 to 19% of the motor's thrust at the release. That is a real cost, and the sheet's heat would be a real problem. The null-flux ladders cost 0.7% of the thrust at the release and 0.2% of the launch's energy. Section 10.1's sentence does not hold for the sled.

**My reading.** By Paul's own first test, the mass on each meter of ring, the book should carry D. It is also the arrangement with nothing that runs away, with 50 mm of room in place of 15 mm, with nothing under the track, and with nothing to switch at the orbital velocity. But it is one round old, the ladder form is not known to me from anything built, the magnet is not designed, and the sled's motion on it has not been run. I would not put it in the book as settled. I would take Section 10.1's sentence out now, and give D a round of its own.

**Three things for Paul to rule on.**

1. **D or A as the arrangement the book carries,** or both described: A as the one that has been run, and D as the one that is ninety times lighter on the ring.
2. **Hydrogen at 20 K, or a cooler at 30 K,** for D's magnets.
3. **Wheels at the loading places.** D and B need them. A does not.

## How this round was done

One tool, `tools/round42_sled_ems_eds.py`. It takes the attraction magnets, their rail, the tape data, the launch and round 35's fine model from rounds 37 and 40 as they stand, and adds three models of its own. The formulas are worked out in `docs/round42_derivations_2026-12.md` (Z1 to Z9). Every figure is marked one of three ways.

- **SIM** is a figure from a run: a launch (`lsm_simulation.py`), a field (the repository's field solver, in rounds 37 and 40), a pass (round 35's fine model), or a run in time of magnets passing coils (this round).
- **FORMULA** is worked out in the derivations file from figures that the book or a run gives. Most of this round is FORMULA: the sheet, the coils and the windings with no iron are each a closed formula or a small set of linear equations, solved by the tool.
- **ASSUMED** is a figure I had to choose. Each is listed near the end.

No launch's thrust or profile is assumed. Each speed, time and acceleration is read from a run of `lsm_simulation.py`.

**The three new models, and how each was checked** (log: `partCHK_checks.txt`).

1. **A conducting sheet under moving magnets** (Z2). The magnets' field is taken apart into waves along the track, and each wave is solved through the sheet. Checked against a finite-difference solve of the same equation: within 2%, and within 0.1% where the grid resolves the sheet. Its fast, thick limit is the book's own Equation 7.1.
2. **Shorted coils in the track as circuits** (Z3). Every loop's inductance is worked out from Neumann's formula, and the currents are solved wave by wave for a long row of magnets. Checked two ways. Against a run in time of a short row of magnets passing a row of coils, with all the inductances between them: within 0.6%, for separate coils and for a ladder. And against the measured lift and drag of the SCMaglev, below.
3. **Windings with no iron** (Z4): the field in and around them, and the pull on a steel rail that is saturated through. Checked against round 40's sixteen field runs at their largest current, 7 to 11 T in the winding: the largest field in the winding within 3%, and the pull within 2% in eleven runs, within 7% in fourteen, and 14% off at worst. Below about 4 T the rail is not saturated through and the formula is too high.

**The SCMaglev as a check of the coil model.** With the published magnets and coils of the Yamanashi test line (Fujimoto and others 2000; Murai and others 2003), the model gives:

| | Measured (read from the published graphs) | This round's model |
|---|---|---|
| Lift for a bogie with the magnets 25 to 48 mm below the coils' middle line | 130 to 225 kN | 134 to 246 kN |
| Stiffness for a bogie | about 4.8 MN/m | 4.9 MN/m |
| Drag for one side of a bogie at 90 kN of lift, 150 km/h | about 2.1 kN | 2.25 kN |
| The same at 300 km/h | about 1.0 kN | 1.05 kN |

Two figures in this check are not from the sources I could read. The distance from the magnets to the coils is 185 mm from memory, and it matters: with 155 mm the lift is half again as large, and with 200 mm a sixth less. The coil's conductor is taken as 24 turns of 1 cm2 of aluminium; the 24 turns are published and the 1 cm2 is that of the older MLU002 coil. So the agreement is good, and it is not proof.

**Units.** Every mass that stands beside another is in kilograms on a meter: on a meter of ring for what is on the casing, and on a meter of sled for what is on the sled.

**Directions.** The track is on the outside of the casing, the side away from the Earth, and the sled rides over it. "Above the track" means farther from the Earth than the track, on the sled's side. "Below the track" means between the track and the casing's deck. "Outward" is away from the Earth.

## The loads

Log: `partL_loads.txt`. SIM: the design launch.

The craft of 5,000 t rests on 200 m, so it puts 25,000 kg on each meter. The sled with no bearing is 355 kg on each meter.

| Speed over the casing | Time | Traveled | Motor's thrust | Acceleration across the track | Craft alone, on each meter | Bare sled, on each meter |
|---|---|---|---|---|---|---|
| At rest | 0 | 0 | 83.3 MN | 0.81 g toward the Earth | 198 kN toward the Earth | 2.8 kN toward the Earth |
| 1,000 m/s | 2.1 min | 62 km | 83.3 MN | 0.78 g toward the Earth | 191 kN | 2.7 kN |
| 3,000 m/s | 6.2 min | 554 km | 83.3 MN | 0.63 g toward the Earth | 155 kN | 2.2 kN |
| 5,000 m/s | 10.3 min | 1,538 km | 83.3 MN | 0.37 g toward the Earth | 91 kN | 1.3 kN |
| 6,988 m/s (the orbital velocity) | 15.1 min | 3,312 km | 59.6 MN | nothing | nothing | nothing |
| 10,000 m/s | 25.6 min | 8,716 km | 41.7 MN | 0.78 g outward | 192 kN outward | 2.7 kN outward |
| 15,800 m/s (the crewed limit) | 56.3 min | 32,870 km | 26.4 MN | 3.02 g outward | 741 kN outward | 10.5 kN outward |
| 20,000 m/s | 87.2 min | 66,142 km | 20.8 MN | 5.25 g outward | 1,288 kN outward | 18.3 kN outward |
| 25,000 m/s | 133.3 min | 128,696 km | 16.7 MN | 8.57 g outward | 2,101 kN outward | 29.8 kN outward |
| 30,000 m/s (the release) | 189.7 min | 222,013 km | 13.88 MN | 12.60 g outward | 3,090 kN outward | 43.9 kN outward |

Three things in this table shape everything that follows.

- **The weight is a small load.** Below the orbital velocity the sled presses on the casing with at most 6.4% of what it pulls with at the release. That phase is 8% of the launch's time and 1.5% of its travel.
- **The motor is strong at the start.** It pushes with 83 MN for the first ten minutes, six times its thrust at the release. A drag of a few meganewtons at low speed costs little. A drag of one meganewton at the release costs 7% of the thrust.
- **Every place on the ring is passed five times.** The place where the craft is released sees the sled at 17.5, 22.1, 25.3, 27.8 and 30.0 km/s, with 0.31, 0.52, 0.70, 0.86 and 1.00 of the release load. A track's heat is counted over all five.

The magnets under the craft add to these loads. They are counted in each part.

## Part A. Attraction both ways: the arrangement of rounds 37 and 40

Log: `partA_attraction_both_ways.txt`. FORMULA X1 of round 40 on round 37's field runs (SIM). The launches are SIM.

**What is where.**

- **On the casing:** a flat rail of thin steel sheets on the deck, on every meter of the ring. It carries no current. Its center strip stands off the deck on a web, so that it can be reached from underneath.
- **On the sled, above the rail:** the main magnets, iron poles with a superconducting winding in each slot, facing down onto the rail across a gap of 15 mm.
- **On the sled, below the rail:** a second, small set of the same kind of magnet, hooked under the center strip and facing up at its underside.
- **What pulls on what.** Above the orbital velocity the craft pulls outward. It pulls the sled's frame and the main magnets outward with it. The main magnets pull the rail toward themselves, so the rail is pulled outward, and the rail pulls the casing outward. Below the orbital velocity the craft presses toward the Earth. The hooked magnets under the rail pull themselves up toward the rail's underside, which carries the sled's weight, and the rail is pulled toward the Earth.

**The figures for the craft on 200 m, with the tape at 70 K:**

| | Gap 10 mm | Gap 15 mm | Gap 20 mm |
|---|---|---|---|
| Rail, steel sheets | 35 mm thick, 4.37 m wide | 52.5 mm thick, 4.34 m wide | 70 mm thick, 4.52 m wide |
| **Rail on each meter of ring, one wide track** | 1,287 kg | **1,919 kg** | 2,663 kg |
| The same as five tracks of 1 m | 1,473 kg | 2,209 kg | 2,945 kg |
| Main magnets under the craft, on each meter of sled | 2,367 kg | 3,320 kg | 4,427 kg |
| Hooked magnets under the craft, on each meter of sled | 152 kg, 0.28 m wide | 213 kg, 0.28 m wide | 284 kg, 0.29 m wide |
| Magnets along the rest of the sled, on each meter | 35 kg | 50 kg | 66 kg |
| Magnets in all | 948 t | 1,330 t | 1,774 t |
| The sled, and the loaded sled | 4,499 t and 9,499 t | 4,880 t and 9,880 t | 5,324 t and 10,324 t |
| Pull on the rail under the craft at the release | 3,445 kN/m | 3,571 kN/m | 3,716 kN/m |
| Load on the hooked magnets at rest | 221 kN/m | 229 kN/m | 238 kN/m |
| The launch (SIM) | 175.8 min | 182.9 min | 191.1 min |

With Paul's rulings (200 m, 15 mm, 70 K) the baseline is **1,919 kg of rail on each meter of ring**, 85 million tonnes around the ring, and a sled that is 370 t lighter than the book's.

**The control it needs** (round 40 Part D, SIM there). An attraction magnet left alone runs away. At a 15 mm gap and 12.6 g the error grows by e in 12.8 ms with the current held, and in 16.7 ms with the winding closed on itself. Round 40's control puts a copper winding on each pole tip, 421 mm2 on a pole, 56 kg on each square meter of magnet. It holds the flux that reaches the rail, and the pull then changes by 0.03% for 1% of gap in place of 0.74%. It asks for a rail flat to about 1.5 mm for any one wave, half of that for a real rail, and for sensors and amplifiers that act within about 3 ms.

**What has to be under the rail, and how the sled gets on and off.** The hooked magnets are under the center strip along the whole sled, 0.28 m wide under the craft and 4 mm wide along the rest. With them in place the sled is caught on the rail. It cannot be lifted off the casing or set down on it unless the hooked magnets swing or slide out from under the rail, along all 10 km. That mechanism has not been designed in any round. It is the price of holding both ways with attraction, and it is what Paul's question is about.

## Part B. Everything above the track: repulsion below the orbital velocity, attraction above it

Log: `partB_repulsion_below_attraction_above.txt`. FORMULA Z2, Z4, Z6 and Z7.

**The plain answer.** It works, and it takes everything out from under the rail. It does not make the ring lighter. The steel rail stays as it is, and a sheet of aluminium of 15 to 60 kg on each meter of ring is added beside it. The sled needs wheels for the first seconds of every launch. The change at the orbital velocity is not held by the sheet: the attraction magnets' own control has to be working before the weight is gone.

**What is where.**

- **On the casing:** the steel rail of Part A, lying flat on the deck with nothing under it, and beside it a strip of aluminium sheet about 1 m wide.
- **On the sled, above the rail:** the main attraction magnets of Part A.
- **On the sled, above the sheet:** push magnets. These are flat windings with no iron, with the sled's tape at 70 K, and their poles alternate along the track.
- **Below the track:** nothing.
- **What pushes on what.** Below the orbital velocity the craft presses toward the Earth. As the push magnets move over the sheet they drive currents in it, and those currents push the magnets away from the sheet, outward, which carries the weight. The sheet is pushed toward the Earth. Above the orbital velocity it is Part A: the main magnets pull the rail outward.

### 1. Repulsion against a sheet

A design that carries the weight under the craft (229 kN on each meter, with the main magnets' own weight): push magnets 1 m wide with a pole every 0.4 m, 50 mm above the sheet, 375 kA-turns in each coil side, 1.45 T at the most in the winding. They weigh 195 kg on each meter under the craft, 47 t in all, a little less than the hooked magnets they replace. They are sized to push 1.25 times the weight at speed.

What decides the design is the sheet's thickness, because a thin sheet drags hard at low speed.

| Sheet | On each meter of ring | Carries the weight from | Drag at 50 m/s | Drag at 200 m/s | Wheels until (my rule) | That is |
|---|---|---|---|---|---|---|
| 5 mm | 15 kg | 20 m/s | 10.0 MN, 12% of the thrust | 2.7 MN | 1,000 m/s | 123 s and 62 km from the start |
| 10 mm | 30 kg | 20 m/s | 5.4 MN, 6.5% | 2.2 MN | 200 m/s | 25 s and 2.5 km |
| 20 mm | 59 kg | 10 m/s | 4.4 MN, 5.3% | 2.3 MN | 50 m/s | 6 s and 154 m |

"My rule" is that the sheet under the craft warms by no more than 100 K in the pass, and that the drag is under a tenth of the thrust. The heat is the limit, not the drag: the motor has 83 MN at the start. A 10 mm sheet warms by 222 K if the sled is let down onto it at 50 m/s, and by 89 K at 200 m/s.

Above a few hundred meters a second the drag falls away: 1.0 MN at 1,000 m/s, 0.33 MN at 4,000 m/s, and nothing at the orbital velocity, because the weight is gone. The heat left in the sheet over the whole 15 minutes is 0.8 to 0.9 TJ, 0.02% of the launch's energy.

The sheet can be thick near the loading places and thin elsewhere, since the sled is fast everywhere else. With 20 mm for the first few kilometers and 5 mm after 60 km, the mean is close to 15 kg on each meter of ring. I did not lay that out.

**Coils in place of a sheet** do better at low speed, because shorted coils carry the weight with less drag than a sheet (Part D has the figures for a ladder). I did not size a flat ladder for this part. The sheet is the simplest thing that works.

**The wheels.** Under the craft the weight is 227 kN on each meter. At 100 kN a wheel (assumed, a railway wheel under a 20 t axle) that is 2.3 wheels on each meter, 545 wheels under the craft. Along the rest of the sled it is 3.2 kN on each meter, a wheel every 31 m. The whole loaded sled weighs 78 MN at rest. The wheels run only where a sled starts and stops, so their rails are at the loading places and not around the ring. With the 20 mm sheet they run to 180 km/h, which is ordinary railway speed. With the 10 mm sheet they run to 720 km/h, which is not.

### 2. The change at the orbital velocity

The push of a sheet falls off with height as exp(-2 k h). So as the weight falls, the sled rides higher:

| Weight left | Speed | The sled rides higher by |
|---|---|---|
| 50% | 4,803 m/s | 44 mm |
| 20% | 6,200 m/s | 102 mm |
| 10% | 6,605 m/s | 147 mm |
| 1% | 6,951 m/s | 293 mm |

With nothing pulling it down, the sled floats away from the sheet as its weight goes to nothing. So the attraction magnets have to be pulling before that. A pull of half the rest weight, 114 kN on each meter, is 3.2% of what the main magnets hold at the release, and it keeps the sled down on the sheet's push.

**What holds the sled in between.** The pair of them, but not by itself. With that pull, the sheet pushes back with 1.8 MN/m for each meter when the gap closes. The attraction magnets at their working gap of 15 mm run away with 5.6 MN/m (current held) or 3.3 MN/m (winding closed). The attraction wins, and the pair is not stable. It is stable by itself only with the attraction magnets standing off at 50 mm or more.

So the order of events is this. The main magnets stand off at 50 to 100 mm while the sheet carries the sled. In the five minutes in which the weight falls from a half to nothing (4,800 to 6,988 m/s) they are brought down to 15 mm, which is the "lowering" in Paul's note, and their own control (round 40 Part D) is switched on as they come. From there on the control holds the gap and the sheet is a soft spring under it.

**Letting the repulsion go.** It does not have to be let go. If the push magnets stay where they are, their 114 kN/m of push is 3.2% more load on the main magnets at the release, and their drag there is 93 kN, 0.7% of the thrust. Or they are lifted clear.

### 3. Can one set of magnets do both?

No. The two jobs ask for opposite things of the same magnet.

- **Attraction at speed needs a field that does not change along the track.** The main magnets' poles run along the track for that reason (round 37): a place on the rail then sees a steady field while the magnets pass, and the steel takes no loss. A steady field drives no current in a sheet. Only the front of the magnets does, and the currents it starts die out in 9.6 ms in a 10 mm sheet. At 1,000 m/s that is the first 10 m of 240 m.
- **Repulsion needs a field that changes along the track.** The push magnets' poles alternate along the track. A steel rail under them would see 4 to 17 kHz at the orbital velocity and 19 to 75 kHz at the release. Round 37 found that a 0.35 mm sheet of the rail takes 31 microseconds to fill with flux, which is a whole cycle at 32 kHz. The rail would screen the field, and it would take the loss of 300 swings of the field in every pass in place of one.

### 4. Against Part A

| | Part A | Part B |
|---|---|---|
| On each meter of ring | 1,919 kg of rail | 1,919 kg of rail and 15 to 59 kg of sheet |
| Under the craft, on each meter of sled | 3,320 kg of main magnets and 213 kg of hooked magnets | 3,320 kg of main magnets and 195 kg of push magnets |
| Under the rail | Hooked magnets, 80 t in all, and a web | Nothing |
| Getting the sled on and off | The hooked magnets have to swing clear along 10 km | The sled sits on the track and lifts off it |
| At rest and below 50 to 200 m/s | The hooked magnets carry it | Wheels, with rails at the loading places |
| Control | One, for both sets | The same one, and it has to take over through the change |

**Is the mass saved under the rail worth the second track?** There is no mass saved on the ring. The second track costs 15 to 59 kg on each meter, 1 to 3% of the rail. What is bought is a sled with nothing under the rail, at the price of wheels. That is a question of mechanism and not of mass, and I would take it: a hook that has to clear the rail along 10 km is a larger thing to design than 545 wheels that work for six seconds. But Part D changes the question.

## Part D. Null-flux coils alone

Log: `partD_coils_alone.txt`. FORMULA Z3, Z4, Z5 and Z8; the launch is SIM. The coil model is the one checked against the SCMaglev above.

I take Part D before Part C, because Part C's second question needs its figures.

**The plain answer.** Yes. Coils of the SCMaglev's kind can hold the sled both ways, toward the Earth below the orbital velocity and outward above it, with no steel rail and with nothing under anything. The track comes out near 60 kg on each meter of ring. Built the way the SCMaglev builds them, as separate figure-eight coils, they do not survive 30 km/s, for two reasons given below. Built as a ladder, with each magnet split in two, the same principle does, and the track is then about 21 kg on each meter of ring against Part A's 1,919 kg. The magnets have no iron and have to be colder than nitrogen: about 9 T in the winding, with tape at 20 or 30 K. This is Paul's high-field idea, and the field comes out where he put it.

**What is where.**

- **On the casing:** two walls of carbon fibre that stand up from the deck and run along the ring. In each wall is a row of shorted aluminium circuits. The walls are about 0.55 m high and 8 mm thick.
- **On the sled:** magnets with no iron on both faces of each wall, so four rows of magnets for two walls. Their poles alternate along the track. The sled straddles the walls.
- **Above and below the track:** nothing is under anything. The magnets are beside the walls, and the sled lifts straight off them.
- **What pushes on what.** When the magnets are level with the circuits' middle line, no current flows in the circuits. Above the orbital velocity the craft pulls the sled outward, and the magnets ride a little outside the middle line. That drives currents in the circuits, and the currents pull the magnets back toward the middle line, toward the Earth. The circuits are pulled outward along the wall's own height, so the wall is in tension, and it pulls the casing outward. Below the orbital velocity all of it is the other way: the magnets ride a little inside the middle line and are pushed outward, and the wall is pressed toward the deck.

Nothing has to be switched or lowered at the orbital velocity. The sled passes through the middle line there, with no current in the circuits and no drag.

### 1. The SCMaglev's kind of coil at this load and speed

Two walls, magnets 0.5 m high with a pole every 2 m, 50 mm of room between each magnet's cryostat and the wall, published tape A at 20 K:

| Coils | Magnet current | Largest field in the winding | Magnets under the craft, on each meter of sled | Track on each meter of ring | Drag at the release | Voltage around one loop | Ripple at the magnets (estimate) |
|---|---|---|---|---|---|---|---|
| A coil every 500 mm | 1.42 MA-turns | 9.6 T | 537 kg | 60 kg | 118 kN | 95 kV | 0.3 T at 60 kHz |
| A coil every 200 mm | 1.64 MA-turns | 10.2 T | 664 kg | 83 kg | 183 kN | 63 kV | 0.3 T at 150 kHz |
| A coil every 50 mm | 2.83 MA-turns | 13.0 T | 1,507 kg | 113 kg | 1,104 kN | 12 kV | 0.005 T at 600 kHz |

So coils of that kind hold the load with a track of about 60 kg on each meter. Two things at 30 km/s stop them as they are.

- **The voltage.** Anything on the track under the magnets sees an electric field of speed times field: 30 kV on each meter for each tesla. Around one loop of a coil 0.4 m high that adds up to 95 kV. The two loops of a figure-eight coil oppose each other, so little current flows. But where the conductor crosses from one loop to the other, the two bars that cross are 95 kV apart, at every coil, for the 8 ms the craft is over it.
- **The ripple.** The coils are separate. A magnet sees their currents come by one coil after another, as a ripple of 0.3 T at 60 kHz at the face of its cryostat. By the estimate of Z8 that would heat an aluminium wall there with megawatts on a square meter. The SCMaglev has the same effect at 300 Hz, where it is a known source of heat in the magnets.

Closer coils weaken the ripple. But each coil's upright bars then carry the full current beside a neighbour's bars that carry nearly the opposite current. The drag goes up nine times and the magnets have to be twice as strong (third row).

### 2. The same principle built for this speed: a ladder, and magnets split in two

In each wall, two aluminium rails run along the ring, one 250 mm outside the other, joined by a rung every 25 mm. Each magnet on the sled is two windings, one outside the other, with opposite currents.

Level with the ladder's middle line, the flux of the two windings through a cell of the ladder cancels, and no current flows. That is the figure-eight coil's principle turned around: the SCMaglev puts the two opposed loops in the track, and this puts them in the magnet. Three things follow.

- A rung carries only the difference between two neighbouring cells' currents, 13 kA where the rails carry 209 kA. So close rungs cost almost nothing.
- No conductor crosses another. The middle of a rung is 3 kV from the rails at the release, and two neighbouring rungs are 0.13 kV apart.
- With a rung every 25 mm and the cryostat 61 mm from the ladder, the ripple at the magnets is nothing. It falls as exp(-2 pi x distance / rung pitch): with a rung every 100 mm it would be 0.02 T and 18 kW on a square meter, and with a rung every 50 mm, 13 W on a square meter.

I know of no bearing built this way. The Inductrack (Post and Ryutov 2000) is a ladder under a row of permanent magnets, but it is not null-flux. The null-flux principle is Powell and Danby's. Putting the two together is this round's own arrangement, and it stands on the circuit model only.

**Which tape, and how much room.** Two walls, magnets 0.5 m high every 2 m, rails of 500 mm2 and rungs of 50 mm2:

| Tape | Room on each face | Winding current | Largest field in the winding | Tape works at | Magnets under the craft, on each meter of sled | Tape on each meter of sled | Rides off the middle line at the release | Track on each meter of ring |
|---|---|---|---|---|---|---|---|---|
| The casing's tape at 70 K | 15 to 100 mm | Does not work: the winding outgrows the magnet | | | | | | |
| The repository's 2019 sample at 30 K | 15 mm | 1.38 MA-turns | 8.1 T | 157 A | 2,684 kg | 137 km | 46 mm | 22 kg |
| The same | 30 mm or more | Does not work | | | | | | |
| Published tape A at 30 K | 15 mm | 0.65 MA-turns | 7.0 T | 469 A | 458 kg | 23 km | 47 mm | 21 kg |
| | 30 mm | 0.83 MA-turns | 7.8 T | 436 A | 628 kg | 32 km | 45 mm | 21 kg |
| | 50 mm | 1.18 MA-turns | 9.5 T | 385 A | 988 kg | 50 km | 45 mm | 21 kg |
| | 100 mm | Does not fit: the winding is too wide for the magnet | | | | | | |
| Published tape A at 20 K | 15 mm | 0.59 MA-turns | 7.3 T | 643 A | 308 kg | 16 km | 49 mm | 21 kg |
| | 30 mm | 0.75 MA-turns | 8.1 T | 602 A | 416 kg | 21 km | 46 mm | 21 kg |
| | **50 mm** | **1.05 MA-turns** | **9.3 T** | **506 A** | **683 kg** | **35 km** | **45 mm** | **21 kg** |
| | 100 mm | Does not work | | | | | | |
| Published tape B at 30 K | 50 mm | 0.92 MA-turns | 9.9 T | 821 A | 374 kg | 19 km | 46 mm | 21 kg |
| | 100 mm | 1.88 MA-turns | 14.7 T | 651 A | 938 kg | 48 km | 46 mm | 21 kg |
| Published tape B at 20 K | 50 mm | 0.89 MA-turns | 10.2 T | 937 A | 320 kg | 16 km | 46 mm | 21 kg |
| | 100 mm | 2.17 MA-turns | 15.8 T | 471 A | 1,469 kg | 75 km | 47 mm | 22 kg |

What this says:

- **The track does not care which tape or how much room.** It is 21 kg on each meter in every row: 8 kg of ladder and 13 kg of wall. The tape and the room decide the magnets, which are on the sled.
- **Nitrogen is too warm.** With the casing's tape at 70 K no magnet closes. The winding needs about 250 A on each mm2 at 9 T, and at 70 K the tape carries about a twentieth of that.
- **30 K does it, and 20 K does it with 30% less tape.** So liquid hydrogen is not required. It is the easiest cryogen that is cold enough.
- **The field is 7 to 10 T,** as Paul guessed. 20 T is not needed and buys nothing here: the winding's own field uses up the tape before the field at the track pays for it.
- **The room costs tape, steeply.** 15 mm of room takes half the magnets that 50 mm takes, and 100 mm is out of reach for tape A. I carried 50 mm.

**Other layouts** (tape A at 20 K, 50 mm of room):

| Layout | Winding current | Largest field | Magnets under the craft | Rides off the middle line | Bounces at | Track on the ring | Drag at the release |
|---|---|---|---|---|---|---|---|
| One wall, magnets 0.8 m high | 1.18 MA-turns | 9.2 T | 400 kg/m | 79 mm | 5.6 Hz | 21 kg/m | 144 kN |
| Two walls, 0.8 m | 0.76 MA-turns | 7.5 T | 426 kg/m | 87 mm | 5.6 Hz | 26 kg/m | 161 kN |
| **Two walls, 0.5 m (carried)** | **1.05 MA-turns** | **9.3 T** | **683 kg/m** | **45 mm** | **7.0 Hz** | **21 kg/m** | **93 kN** |
| Four walls, 0.5 m | 0.64 MA-turns | 7.2 T | 660 kg/m | 46 mm | 7.0 Hz | 29 kg/m | 96 kN |
| Pole pitch 1 m | 1.17 MA-turns | 9.9 T | 847 kg/m | 45 mm | 6.9 Hz | 21 kg/m | 108 kN |
| Pole pitch 4 m | 1.01 MA-turns | 9.1 T | 622 kg/m | 45 mm | 7.0 Hz | 21 kg/m | 87 kN |
| Rails 0.75 of the magnet's height apart | 1.26 MA-turns | 10.3 T | 914 kg/m | 46 mm | 6.8 Hz | 26 kg/m | 90 kN |
| Rails and rungs of half the section | 1.10 MA-turns | 9.6 T | 736 kg/m | 45 mm | 7.0 Hz | 17 kg/m | 173 kN |
| Rails and rungs of twice the section | 1.06 MA-turns | 9.3 T | 691 kg/m | 45 mm | 6.9 Hz | 29 kg/m | 50 kN |
| Winding four times as wide as thick | 1.43 MA-turns | 14.1 T | 1,431 kg/m | 47 mm | 6.9 Hz | 22 kg/m | 97 kN |

Taller magnets are lighter and softer: 0.8 m in place of 0.5 m takes 40% less magnet, and the sled then rides 87 mm off the middle line and bounces at 5.6 Hz. One wall is enough. I carried two walls and 0.5 m as a middle case and did not look for the best.

### 3. The design carried through

Two walls, 50 mm of room on each face, split magnets 0.5 m high every 2 m, published tape A at 20 K.

**On the sled.** Each winding carries 1.05 MA-turns and is 89 mm by 45 mm. The largest field in it is 9.3 T, and the tape works at 506 A of its 1,012 A. There are four rows of magnets, with two windings in each magnet. Under the craft they weigh 683 kg on each meter, 164 t in 240 m, against Part A's 3,532 kg on each meter.

**On the casing.** Each wall has two rails of 500 mm2 of aluminium 250 mm apart and a rung of 50 mm2 every 25 mm. The ladders are 8 kg on each meter and the walls 13 kg (7.6 mm of carbon fibre each): **21 kg on each meter of ring**.

**The spring.** The push back against the offset from the middle line, at 30 km/s, for both walls together:

| Offset | 25 mm | 50 mm | 75 mm | 100 mm | 125 mm | 150 mm |
|---|---|---|---|---|---|---|
| Push back on each meter of track | 2,049 kN | 3,532 kN | 4,023 kN | 3,385 kN | 1,860 kN | none |

At the release the load is 3,219 kN on each meter and the magnets ride 45 mm outside the middle line. The most the ladders can give is 4,023 kN at 75 mm, which is the 1.25 margin. Beyond 150 mm they push the wrong way, so the sled's frame needs stops before that. The stiffness is 82 MN/m for each meter near the middle line and 50 MN/m at the release, and the loaded sled bounces on it at 7 Hz.

**At each speed** (the craft's 240 m of magnets):

| Speed | Load on each meter | Rides off the middle line | Bounces at | Poles pass a cell | Drag | Share of the thrust | The ladder warms in the pass |
|---|---|---|---|---|---|---|---|
| 10 m/s | 206 kN toward the Earth | 40 mm inside | 2.0 Hz | 3 Hz | 18.6 MN | 22% | 2,545 K |
| 30 m/s | 206 kN | 6.8 mm inside | 5.5 Hz | 7 Hz | 0.91 MN | 1.1% | 125 K |
| 50 m/s | 206 kN | 4.1 mm inside | 7.1 Hz | 13 Hz | 0.32 MN | 0.4% | 44 K |
| 100 m/s | 206 kN | 2.9 mm inside | 8.5 Hz | 25 Hz | 0.11 MN | 0.13% | 15 K |
| 1,000 m/s | 199 kN | 2.4 mm inside | 9.1 Hz | 250 Hz | 9 kN | 0.01% | 1.2 K |
| 6,900 m/s | 5 kN | 0.1 mm inside | 9.1 Hz | 1.7 kHz | nothing | | nothing |
| 10,000 m/s | 200 kN outward | 2.4 mm outside | 9.1 Hz | 2.5 kHz | 0.9 kN | 0.00% | 0.1 K |
| 15,800 m/s | 772 kN | 9.4 mm outside | 9.0 Hz | 4.0 kHz | 8 kN | 0.03% | 1.2 K |
| 20,000 m/s | 1,341 kN | 16.4 mm outside | 8.9 Hz | 5.0 kHz | 20 kN | 0.10% | 2.7 K |
| 25,000 m/s | 2,188 kN | 27.3 mm outside | 8.4 Hz | 6.3 kHz | 44 kN | 0.26% | 6.0 K |
| 30,000 m/s | 3,219 kN | 45 mm outside | 7.0 Hz | 7.5 kHz | 93 kN | 0.67% | 13 K |

The ladders are so much stronger than the weight needs that they carry it from 10 m/s. But at that speed the drag is a fifth of the thrust and the ladder would melt. So the sled starts on wheels.

**Below the lift-off speed.** The wheels carry 206 kN on each meter under the craft: 2.1 wheels on each meter at 100 kN a wheel (assumed), 495 wheels. With my rule of 20 K of warming in the pass, they run to 100 m/s, which is 360 km/h, 12 seconds and 615 m from the start. Rails for them are needed at the loading places only. While the sled is on its wheels they hold the magnets level with the middle line, where the ladders carry no current and give no drag. At 100 m/s the sled is let down onto the ladders, and it settles 3 mm inside the middle line.

**Heat and drag of a whole launch.** At the place where the craft is released, a cell of the ladder takes 1.2 kJ in the last pass and 3.1 kJ in the five passes of the launch. It warms by 34 K as a mean, with no cooling counted, and in the last pass alone the rails warm by 16 K and the rungs by 6 K. The drag at the release is 93 kN, 0.67% of the motor's 13.88 MN. The work against the drag over the whole launch is 8.9 TJ, 0.19% of the launch's 4,612 TJ.

The currents at the release are 209 kA rms in the rails, 417 A on each mm2, and 13 kA in a rung, 254 A on each mm2. Aluminium takes that for 8 ms, and it is why the track can be so light: the craft is over any one place for 8 ms, so the track's metal is sized by 8 ms of heating and not by a steady current.

**The conductors have to be thin strips.** At 7.5 kHz the current keeps to a skin 1 mm deep. The figures above take rails built of strips thin enough for the current to fill them. As solid square bars the rails would have 6 times the resistance, and the drag at the release would be 560 kN, 4% of the thrust.

**The rest of the sled.** The same walls hold the other 9,760 m, which carry 355 kg on each meter. The push goes as the square of the magnets' current, so a load 68 times smaller still takes windings a twelfth as strong: 0.09 MA-turns, 27 kg on each meter. That is 267 t along the rest against 164 t under the craft. The whole sled is 3,980 t and the loaded sled 8,980 t, against the book's 5,250 and 10,250 t. The launch takes 166.2 minutes and the braking 73.7 (SIM).

**The tape.** The sled holds 21,900 km of 12 mm tape, at 20 K: 8,400 km under the craft and 13,600 km along the rest. Part A's sled holds 10,600 km, at 70 K. The ring is lighter by 1,900 kg on every meter, and the sled pays for it in tape.

### 4. The motion on the ladders' spring

**No damping of its own.** Each cell of the ladder is under the craft's magnets for 8 ms at the release. The flux through it swings 60 times in that time, and its current follows the flux at once. So the force at any moment depends on where the magnets are and not on how fast they are moving along the wall's height. What is left over is of the order of a thousandth of the spring force. The published work on such bearings says the same: very little damping of their own, slightly negative above a few meters a second (Rote and Cai 2002; He, Rote and Chen 1994).

So the sled needs dampers between the magnets and its frame. They work at 2 to 9 Hz. That is slow, and it is the place for Paul's hydraulics (Part E).

**Room.** The magnets have 30 mm between where they ride at the release and where the push is largest, and 50 mm of room to the wall on each face. A wave of 1 mm in the height of the wall changes the pull by 1.5% if the sled does not follow it. The sled does not follow waves shorter than about 4 km at 30 km/s, since it bounces at 7 Hz. So a wall that wanders by 3 mm shakes the craft with about 5% of its load, unless the dampers and a softer mount between magnets and frame take that out.

**Sideways.** With the same magnets on both faces of a wall, the ladders also push the sled back toward the middle between the faces, but only while they carry current. Across the wall the stiffness is 19 MN/m for each meter at the release, 0.4 of the stiffness along the wall's height. At 15.8 km/s it is 0.9 MN/m, and near the orbital velocity, where the ladders carry no current, it is nothing. So this arrangement holds the sled sideways when it is heavily loaded and not otherwise. The hold sideways is not designed in this round, as it was not in rounds 37 and 40.

**If power or cold is lost.** The magnets are closed on themselves and need no power. The ladders need none. With no sensors and no amplifiers there is nothing to fail in milliseconds. If a winding loses its cold, its current dies in seconds to minutes and its share of the push goes with it. The 1.25 margin covers the loss of a fifth of the magnets under the craft.

## Part C. Repulsion as the keeper of the gap above the orbital velocity

Log: `partC_repulsion_as_keeper.txt`. FORMULA Z6, with the attraction magnets' figures from round 40's field runs (SIM).

**The plain answer.** Paul's statement is right as physics: attraction alone runs away, and repulsion grows as the gap closes, with no sensor. A pair of them can hold itself. But for the sled's attraction magnets at a 15 mm gap, the keeper has to be nearly as large as a bearing, and at 30 km/s a sheet that does it melts. Round 40's copper windings ask less of everything except the sensors.

**What the keeper has to beat.** The attraction magnets of Part A pull 3,571 kN on each meter under the craft at the release. When their gap closes by 1%, the pull grows by 0.74% with the current held, or 0.44% with the winding closed on itself. So they push the wrong way with 177 or 104 MN/m for each meter of track. A keeper holds the gap when it pushes back harder than that.

### 1. Attraction to the rail together with repulsion from a sheet

Both are above the track: the main magnets over the rail and push magnets over a sheet beside it. The sheet pushes the sled outward, which is the same way the craft pulls. So every newton of push is a newton more for the attraction magnets to hold, and their wrong-way stiffness grows with it.

A push of x times the load has a stiffness of 2 k x times the load, where k is pi over the push magnets' pole pitch. The pair is stable when 2 k x is more than (c / gap)(1 + x). With a margin of 1.3:

| Push magnets' pole pitch | Push needed, attraction windings closed | The same, current held | More rail, on each meter of ring | Frequency in the sheet at the release | Drag at the release | The sheet's face warms in one pass |
|---|---|---|---|---|---|---|
| 30 mm | 0.22 of the load | 0.45 of the load | 421 kg | 500 kHz | 2.4 MN, 17% of the thrust | 790 K |
| 50 mm | 0.43 of the load | 1.06 of the load | 823 kg | 300 kHz | 3.6 MN, 26% | 612 K |
| 100 mm | 1.50 of the load | never | 2,881 kg | 150 kHz | 8.8 MN, 64% | 432 K |
| 200 mm or more | never | never | | | | |

What this says:

- **It holds only with a fine pole pitch.** The push has to fall off faster with the gap than the pull grows, and that takes a pole pitch of 100 mm or less. With a coarser pitch no amount of push is enough.
- **A fine pole pitch has to be close.** Push magnets reach about a third of their pole pitch. A pitch of 50 mm means a gap of about 15 mm for them as well. So the sheet has to be as flat as the rail.
- **It spends 30 to 50% of the attraction against the repulsion,** and the rail and the main magnets grow by that much: 420 to 820 kg more rail on each meter of ring, on top of 1,919 kg.
- **The sheet does not live at 30 km/s.** At a pole pitch of 50 mm the sheet sees 300 kHz. The drag is a quarter of the motor's thrust, and the face of an aluminium sheet warms by 600 K in one pass of the craft. Aluminium melts 630 K above room temperature.
- **Range.** The pair holds for every gap smaller than the working gap, because the push grows faster than the pull. It is lost if the gap opens by 6 mm (50 mm pitch) or 29 mm (100 mm pitch).

So a sheet works as a keeper at low load and low speed, which is the change at the orbital velocity in Part B, with the attraction magnets standing off. It does not work at the release.

### 2. Attraction to the rail together with null-flux coils

Null-flux coils push only when the magnets are off their middle line. At the middle line they take none of the pull and they carry no current, so there is no drag and no heat. That is the right kind of keeper.

But they have to be stiffer than the attraction magnets are the wrong way: 1.3 times 177 MN/m, which is 230 MN/m for each meter with the current held, or 135 MN/m with the windings closed. The two ladder walls of Part D, which carry the whole load by themselves, have 82 MN/m near their middle line. A keeper would need 1.6 to 2.8 times that.

**So coils strong enough to keep the attraction magnets' gap are about twice the coils that hold the sled with no attraction at all.** If the ladders are on the casing, the steel rail is not needed.

### 3. Against round 40's control

| | Copper winding on each pole tip (round 40) | Sheet under push magnets | Null-flux coils |
|---|---|---|---|
| Sensors and amplifiers | Yes, acting within about 3 ms | None | None |
| Damping | In the control law | None of its own, to be added | None of its own, to be added |
| Rail flat to, for any one wave up to 20 km long | About 1.5 mm at a 15 mm gap | The same or tighter | The same or tighter |
| What a 1 mm wave of the rail does to the pull | 0.2% | 0.9% | 0.9% |
| Share of the attraction spent | None | 30 to 51% | None |
| Added on the ring | Nothing | A sheet and 43% more rail | Coils about twice Part D's |
| Added on the sled | 56 kg of copper on each m2 of magnet | Push magnets at a 15 mm gap | Magnets with no iron, about 9 T |

"The same or tighter" for the flatness: a keeper makes the magnets follow the rail. With a net stiffness of 0.3 of the wrong-way stiffness, the sled bounces on the pair at 5 Hz, which is close to round 40's control (a 4.6 Hz spring at this gap). But the keeper passes four times as much of a wave of the rail into the pull. And the gap has the same 15 mm to spend either way, because the attraction magnets set it.

**Which asks less of the rail's flatness and of the sensors.** The keeper asks nothing of sensors and more of the rail. Round 40's control asks for sensors within 3 ms and less of the rail. Neither is the answer to flatness. The answer to flatness is a larger gap, and only the arrangement of Part D has one: 50 mm of room on each face and 30 mm of travel in hand, with no sensors.

## Part E. High-field magnets with no iron, and a gap held by moving the magnets

Log: `partE_high_field_hydrogen_hydraulics.txt`. FORMULA Z4, Z6 and Z9.

### 1. Magnets at 10 T and 20 T

**The tapes.** The repository has measurements of the casing's tape at 70 and 77.5 K, and of one 2019 sample down to 30 K, all up to 7 T. For this part I looked up published measurements at 20 and 30 K (references at the end). Critical current of a 12 mm tape, in amperes; half of it is used:

| Tape | 5 T | 8 T | 10 T | 15 T | 20 T |
|---|---|---|---|---|---|
| The casing's tape at 70 K | 110 | 64 | 49 | 31 | 22 |
| The repository's 2019 sample at 30 K | 431 | 316 | 273 | 209 | 173 |
| Published tape A at 30 K | 1,167 | 861 | 745 | 574 | 476 |
| Published tape A at 20 K | 1,639 | 1,215 | 931 | 573 | 406 |
| Published tape B at 30 K | 2,442 | 1,858 | 1,632 | 1,289 | 1,090 |
| Published tape B at 20 K | 3,602 | 2,733 | 1,929 | 1,024 | 654 |

Tape A is a Shanghai Superconductor sample with the field across the tape: measured to 8 T at both temperatures, and at 19 T at 20 K. Tape B is a Faraday Factory sample at its worst field angle to 8 T, joined to a SuperOx figure at 19 T, and I treat it as an upper figure. Beyond the last measured field each tape is carried on a straight line (assumed). So the 30 K figures above 8 T are extrapolated, and that is why tape A reads higher at 30 K than at 20 K at 20 T. I use nothing at 30 K above 10 T. Modern tape at 20 to 30 K carries three to eight times what the repository's own cold sample does, and that is what makes the magnets of Part D possible.

**A row of windings with no iron**, coil sides 0.6 of the pole pitch wide, with tape A at 20 K. "Gap" is the room between the cryostat and the track, and the winding's face is 20 mm behind the cryostat's (assumed):

| Largest field in the winding | Pole pitch | Winding depth | Ampere-turns in a coil side | Magnets on a m2 | Field at the track, gap 15 / 30 / 50 / 100 mm | Push on a conductor at speed, the same gaps | Pull on a thick steel rail, the same gaps |
|---|---|---|---|---|---|---|---|
| 5 T | 0.4 m | 12 mm | 1.20 MA | 72 kg | 2.4 / 2.1 / 1.8 / 1.2 T | 4.5 / 3.5 / 2.6 / 1.2 MPa | 3.4 / 3.0 / 2.6 / 1.7 MPa |
| 10 T | 0.4 m | 60 mm | 3.49 MA | 369 kg | 5.7 / 5.1 / 4.3 / 2.9 T | 26 / 21 / 15 / 6.8 MPa | 8.2 / 7.3 / 6.2 / 4.2 MPa |
| 10 T | 0.8 m | 48 mm | 5.55 MA | 292 kg | 5.9 / 5.6 / 5.2 / 4.3 T | 29 / 25 / 22 / 14 MPa | 8.6 / 8.1 / 7.4 / 6.1 MPa |
| 20 T | 0.8 m | 444 mm | 22.6 MA | 2,723 kg | 12.5 / 11.8 / 10.9 / 9.0 T | 125 / 111 / 95 / 64 MPa | 18 / 17 / 16 / 13 MPa |
| 20 T | 1.6 m | 291 mm | 29.6 MA | 1,787 kg | 14.2 / 13.8 / 13.2 / 12.0 T | 162 / 152 / 141 / 115 MPa | 20 / 20 / 19 / 17 MPa |

The log has the same for 0.2 and 1.6 m at every field, for tape A at 30 K and for tape B.

What this says:

- **Half or more of the winding's field reaches the track** across 15 to 50 mm, if the pole pitch is 0.4 m or more.
- **The forces on the track are far more than the sled needs.** The load is 3.2 MN on each meter. A 10 T magnet pushes a conductor with 15 to 26 MPa, so 0.2 m of track width would hold it. The field is not what limits a bearing of this kind.
- **20 T costs seven to nine times the magnet of 10 T,** because the tape carries less at 20 T and the winding has to be 0.3 to 0.4 m deep. With a pole pitch under 0.8 m no depth of winding reaches 20 T with tape A.
- **Inside the magnet** the field presses on the winding with B squared over 2 mu0: 10 MPa at 5 T, 40 MPa at 10 T, 160 MPa at 20 T. That is ten times or more what the same magnet puts on the track. A high-field magnet is built to hold itself together first. At 20 T that is steel bands around every winding.
- **What a steel rail does once it is saturated.** It adds its own 1.8 T and no more. The pull is (1.8 T / mu0) times the fall of the field across the rail's thickness (Z4), so it grows with the field and not with its square. At 5 T the steel pulls about as hard as a conductor pushes. At 10 T a conductor does three times as much, and at 20 T, seven times. **Above about 5 T a conductor is the better thing to put under a magnet, and it is ten to a hundred times lighter.**

### 2. The steel rail under magnets with no iron, carried further

Round 40 found 830 to 1,430 kg/m for the craft on 124 m with tape at 30 K and 3 to 5 T in the winding, and called it speculative. Here it is for the craft on 200 m, with the published tapes and higher fields: the lightest rail that is saturated through, on a track no wider than 10 m (assumed).

| Tape | Field in the winding | Gap 15 mm | Gap 30 mm | Gap 50 mm | Gap 100 mm |
|---|---|---|---|---|---|
| A at 30 K | 5 T | 552 kg/m, 8.2 m wide | 775 kg/m | 1,126 kg/m | 2,109 kg/m |
| A at 30 K | 10 T | 354 kg/m, 3.5 m wide | 457 kg/m | 574 kg/m | 946 kg/m |
| A at 20 K | 5 T | 543 kg/m, 8.1 m wide | 791 kg/m | 1,164 kg/m | 2,216 kg/m |
| A at 20 K | 10 T | 319 kg/m, 3.8 m wide | 412 kg/m | 554 kg/m | 935 kg/m |
| A at 20 K | 20 T | 441 kg/m, 1.0 m wide | 484 kg/m | 536 kg/m | 669 kg/m |
| B at 20 K | 10 T | 265 kg/m, 7.9 m wide | 369 kg/m | 527 kg/m | 979 kg/m |
| B at 20 K | 20 T | 288 kg/m, 1.3 m wide | 329 kg/m | 393 kg/m | 531 kg/m |

The magnets for these are 0.7 to 4 t on each meter under the craft.

So with high-field magnets a steel rail comes down to 300 to 550 kg on each meter of ring at gaps of 15 to 50 mm, a sixth to a quarter of Part A's 1,919 kg. Unlike the iron-pole magnet, a 20 T magnet can afford a 100 mm gap at about 600 kg/m.

**What stops it.** Nothing in the field. It is the same magnet as Part D's, with the same things not designed: its own structure, what happens when a winding goes normal, the load carried through the cold. And it keeps three things that Part D does not have. It still needs a hooked set under the rail for the weight below the orbital velocity. It still runs away (item 4), and a winding with no iron has no pole tip to put round 40's copper winding on. And its rail is still fifteen to twenty-five times the ladder's 21 kg/m. With the same magnet on the sled, the ladder is the better track. I would not carry this option further.

### 3. Hydrogen on the sled

For the magnets of Part D, the heat that reaches the cold (Z9):

| | Cryostat wall on each meter of sled | Through the walls | Through the struts that carry the load |
|---|---|---|---|
| Under the craft, 240 m | 4.1 m2 | 1.2 kW | 8.7 kW (322 cm2 of struts on each meter, for 3,219 kN/m) |
| Along the rest, 9,760 m | 2.1 m2 | 25.5 kW | 5.2 kW |

In all 41 kW, for the 240 minutes of a launch and the braking after it: 584 MJ. That boils **1.3 t of hydrogen**, 18 m3 of liquid, for one launch. If the cold of the vapour is used to cool a shield on its way out, 0.6 t. The same heat at 77 K would boil 2.9 t of nitrogen. The sled now carries 50 t of nitrogen and uses 1.3 t in a launch for its motor coils.

Not counted: the ripple's heat in the cold parts, which Part D's estimate puts at nothing for a ladder with close rungs, and cooling the magnets down in the first place.

**What it asks of the sled.** A hydrogen tank of about 20 m3 and its fill at every reset. Vent lines. Cryostats with a shield cooled by the vapour. And struts that carry the whole load of the craft from 20 K to the warm frame: in Part A the load is on warm iron poles and the cold winding carries almost none of it, and here the winding carries all of it. Under the craft the struts let in seven times what the walls do.

**What it asks of the ring.** Liquid hydrogen at the loading places, which the ring does not have now. Taking a joule out at 20 K costs at least 14 J of work, against 2.9 J at 77 K, so about five times the work for each joule before the plant's own losses. For 1.3 t a launch and seven launches a day that is 9 t of hydrogen a day to liquefy again or to bring up. I did not size the plant.

**30 K without hydrogen.** Part D shows the magnets also close at 30 K, with 45% more tape. That is the temperature of a closed-cycle cooler with helium or neon gas, with no liquid on the sled. I did not size that either. It is the question to settle before hydrogen is.

### 4. A gap held by hydraulics that move the magnets

**How fast each kind of magnet runs away,** if left alone. The time in which the error grows by e:

| Magnet | At 12.6 g | At the crewed 3 g |
|---|---|---|
| Iron poles, gap 10 mm, current held / winding closed | 10 / 14 ms | 21 / 28 ms |
| Iron poles, gap 15 mm | 13 / 17 ms | 26 / 34 ms |
| Iron poles, gap 20 mm | 15 / 19 ms | 30 / 40 ms |
| Iron poles, gap 40 mm | 21 / 27 ms | 43 / 56 ms |
| Iron poles, gap 100 mm | 33 / 43 ms | 68 / 88 ms |
| No iron over a saturated rail, pole pitch 0.2 m | 23 ms | 47 ms |
| No iron, pole pitch 0.4 m | 32 ms | 66 ms |
| No iron, pole pitch 0.8 m | 45 ms | 93 ms |
| No iron, pole pitch 1.6 m | 64 ms | 132 ms |
| Null-flux coils (Part D) | No runaway. The sled bounces at 2 to 9 Hz | |

For iron poles the time is the root of gap over (c a). For windings with no iron over a saturated rail the pull goes as exp(-k gap), so the time is the root of pole pitch over (pi a), whatever the gap. A larger gap buys nothing there. A longer pole pitch does.

**What can follow it.** Round 37's rule is that the control has to act within a quarter of the runaway time. Round 40's copper windings act within 1 to 3 ms. A hydraulic gap control that carries meganewtons, a rolling mill's, has a bandwidth of 15 to 20 Hz (Wu and Yan 2019), which is a response time of about 10 ms. So hydraulics can hold a magnet whose runaway time is 40 ms or more.

**The gap at which hydraulics would do.**

- **Iron poles at 12.6 g: 146 mm with the current held, 85 mm with the windings closed.** The rail goes with the gap, so that rail is 11 to 19 tonnes on each meter of ring. It is not a design.
- **Iron poles at the crewed 3 g: 35 mm or 20 mm.** So a crewed launch at 15.8 km/s could be held hydraulically at a gap of 20 to 35 mm. The 30 km/s launch could not.
- **No iron: a pole pitch of 0.6 m or more, at any gap.**

**What it costs.** The jacks stand in the load's path, with 857 MN on them under the craft. To follow a wave of the rail of 1.5 mm at 16 Hz they move at 0.15 m/s. That is 129 MW at the peak, against 2.8 MW for round 40's copper windings. A changing field moves no mass and carries no load, and that is why it is cheaper.

**So for an attraction magnet, hydraulics are the wrong tool** at 12.6 g: too slow for iron poles at any gap the rail can afford, and fifty times the power where they are fast enough.

**Where Paul's hydraulics fit is Part D.** The ladders' spring does not run away. It needs only damping, at 2 to 9 Hz, which is well inside what hydraulics do, and a damper takes energy out and does not have to follow anything. Paul's picture was high-field magnets set to a steady current, with hydraulics and not a changing field doing the work on the gap. That is what Part D comes to, with one change: the repulsion is from null-flux ladders and holds both ways, so there is no attraction magnet to lower.

## Part F. One table, the book's sentence, and my reading

Log: `partF_one_table.txt`.

### 1. Every arrangement side by side

All for the 5,000 t craft on 200 m at 30 km/s. Masses are kilograms on a meter.

| | A. Attraction both ways | B. Sheet below the orbital velocity, attraction above | C. Attraction with a keeper | D. Null-flux ladders alone | E. Magnets with no iron over a steel rail |
|---|---|---|---|---|---|
| **On each meter of ring** | **1,919 kg** of steel rail | **1,950 kg**: the rail and 30 kg of sheet | 2,340 to 2,740 kg with a sheet; the rail and about 40 kg of ladders | **21 kg**: 8 kg of ladders, 13 kg of walls | 300 to 550 kg of steel rail |
| On each meter of sled under the craft | 3,532 kg | 3,514 kg | More than A | 683 kg | 900 to 4,000 kg |
| On each meter along the rest of the sled | 50 kg | 49 kg | More than A | 27 kg | Not sized |
| Loaded sled | 9,880 t | 9,873 t, wheels not counted | | 8,980 t, wheels not counted | |
| Launch (SIM) | 182.9 min | 182.7 min | | 166.2 min | |
| Magnets | Iron poles, 1.8 T, tape at 70 K | The same, and push magnets at 1.5 T | The same, and more | No iron, 9 T, tape at 20 or 30 K | No iron, 10 to 20 T, tape at 20 K |
| Tape on the sled | 10,600 km at 70 K | About the same | More | 21,900 km at 20 K | Not sized |
| Above the track | Main magnets | Main magnets and push magnets | Both | Nothing: the magnets are beside the walls | Main magnets |
| Below the track | Hooked magnets | Nothing | Nothing or hooked magnets | Nothing | Hooked magnets |
| Gap or room | 15 mm | 15 mm, and 50 mm over the sheet | 15 mm | 50 mm on each face, 30 mm of travel in hand | 15 to 100 mm |
| Drag at the release | 0.1 to 0.3 kN | The same, or 93 kN with the push magnets left down | 2.4 to 8.8 MN with a sheet | 93 kN, 0.7% of the thrust | Like A |
| Heat left in the track by a launch | A few hundred joules on a meter | 0.8 to 0.9 TJ in the sheet, below the orbital velocity | The sheet's face melts | 34 K of warming in the ladder | Like A |
| What has to be controlled, and how fast | The gap, within 3 ms | The same, and the hand-over at the orbital velocity | Damping to be added | Nothing runs away. Dampers at 2 to 9 Hz | The gap, within 6 to 16 ms, by means not designed |
| The track has to be flat to | About 1.5 mm | About 1.5 mm | The same or tighter | 10 mm or so (my reading of 30 mm in hand) | Not worked out |
| If power is lost at 30 km/s | The control stops and the gap is gone in 13 to 17 ms | The same | Holds | Nothing changes: the magnets are closed on themselves | The gap is gone in 20 to 60 ms |
| If cold is lost at 30 km/s | The magnets fade in seconds to minutes and the sled leaves the track outward | The same | The same | The same, with a fifth of the magnets in hand | The same |
| What carries the sled at rest | The hooked magnets | Wheels, to 50 to 200 m/s | | Wheels, to 100 m/s | The hooked magnets |
| Load into the casing at the release (SIM) | 721 MN; the compensation tracks pull 347 kN/m of their 574 | As A | | 638 MN; 310 kN/m of 574 | |

"If cold is lost": in every arrangement a sled that loses its magnets above the orbital velocity is thrown outward off the track, away from the ring. Below the orbital velocity it comes down on the track. No arrangement here changes that.

**The load into the casing** (SIM, round 35's fine model at 30 km/s, as round 40 ran it). With arrangement A the craft and the magnets under it are 5,836 t and push the casing with 721 MN: a kick of 2.0 m/s on a 12,000 kg/m casing, a pull of 347 kN/m on the compensation tracks, a planned movement of 17.2 mm, and a gap error of 0.04 mm in the casing's own bearing. With arrangement D they are 5,157 t and 638 MN: 1.8 m/s, 310 kN/m, 15.2 mm and 0.03 mm. The lighter magnets take 12% off the load. With D the load goes into the deck along the foot of two walls and not across a rail 4.3 m wide, and that is not in round 35's model.

### 2. The book's sentence

Section 10.1 says: "Electrodynamic suspension is ruled out for the sled. It gives no lift at rest, and its drag rules it out at 30 km/s (Section 7.4)."

**"It gives no lift at rest"** is true. It is answered by wheels for the first few hundred meters of a launch, at the loading places only.

**"Its drag rules it out at 30 km/s"** does not hold for the sled. With figures:

| The whole load at the release carried by | Drag at the release | Share of the motor's 13.88 MN | Work against it in a launch | Share of the launch's 4,612 TJ |
|---|---|---|---|---|
| A thick aluminium sheet, magnets with a pole every 0.4 m | 2.58 MN | 18.6% | 366 TJ | 7.9% |
| The same, a pole every 1 m | 1.63 MN | 11.7% | 231 TJ | 5.0% |
| The same, a pole every 2 m | 1.15 MN | 8.3% | 164 TJ | 3.5% |
| The same, a pole every 4 m | 0.82 MN | 5.9% | 116 TJ | 2.5% |
| Null-flux ladders (Part D) | 0.093 MN | 0.67% | 8.9 TJ | 0.19% |
| Attraction on a rail of thin sheets (round 37) | 0.0001 to 0.0003 MN | 0.002% | 0.03 TJ | 0.0007% |

So the drag of a plain sheet is a real cost, 6 to 19% of the thrust at the end, and its heat would be a real problem for the sheet. It is a cost and not a bar. The drag of null-flux ladders is under 1% of the thrust.

**Why Section 7.4's argument does not carry over.** Section 7.4 is about the cable's bearing, which works every second for as long as the ring stands. Any drag there is a power that the ring has to make up for ever, and Equation 7.1 gives it. The sled's bearing works for three hours. Its drag is a share of the motor's thrust for those hours, and the motor has six times more thrust than it needs at the speeds where the drag is worst. Equation 7.1 itself is right, and it is the same formula this round uses for a sheet.

There is a second reason. Section 7.4 says "the lift and the loss come from the same currents." That is true of a plain sheet. It is not true of a null-flux track, which carries only the current that the offset from its middle line asks for. That is the difference between the first five rows and the sixth.

### 3. My reading

**Which arrangement the book should carry.** Paul set the first test himself: the mass on each meter of ring. By that test it is D, the null-flux ladders with split magnets, at 21 kg on each meter of ring against 1,919 kg for attraction. That is 85 million tonnes of steel that the ring does not carry, and by Chapter 16's 8.6 kg of cable for each kilogram on the casing, 730 million tonnes of cable that does not have to hold it.

D also wins on four things that were open problems for attraction:

- Nothing runs away, so there is no control that has to act in 3 ms.
- The room is 50 mm and not 15 mm, so the track does not have to be flat to a millimeter.
- Nothing is under the track, so the sled sits on it and lifts off it.
- Nothing has to change at the orbital velocity.

And it is Paul's own picture: magnets with no iron at a steady high field, colder than nitrogen, with hydraulics on the sled. The field comes out at 9 T. The hydraulics are dampers.

**What D costs:**

- Magnets at 20 or 30 K with 9 T in the winding, where attraction needs 70 K and 1.8 T of iron. Hydrogen on the sled, 1.3 t a launch, or a cooler at 30 K.
- Twice the tape: 21,900 km on a sled against 10,600 km.
- Wheels for the first 12 seconds, and rails for them at the loading places.

**What is not shown for it.** The list is at the end of this report, and it is long. The three that matter most:

1. The ladder with split magnets is this round's own arrangement. I know of nothing built that way. It stands on a circuit model that agrees with the SCMaglev at 139 m/s, and the sled is 200 times faster.
2. The magnet is not designed: 1 MA-turn at 9 T with the whole load of the craft carried through its cold structure.
3. The sled's motion on the spring, with its dampers, has not been run in time.

**So what the book can say now, and what it should not.** It should not yet describe the sled's bearing as settled either way. Round 40's attraction bearing has a control that was designed and run in time. Round 42's ladder has a tenth of a percent of the mass and none of that depth behind it. What the book can say now without risk:

- Section 10.1's sentence about electrodynamic suspension should go. The drag does not rule it out.
- The sled's bearing is one of two kinds, and the lighter kind is repulsive.

**What I would do next,** if Paul rules for D: one round on the ladder alone. A field calculation of the ladder and the magnets in three dimensions at one speed, to check the circuit model where it has never been checked. The sled's motion in time on the spring with dampers over a wavy wall. The magnet's structure and its struts. And the hold sideways.

**Three things for Paul to rule on.**

1. **D or A as the arrangement the book carries**, or both described, with A as the one that has been run and D as the one that is a hundred times lighter.
2. **Hydrogen at 20 K, or a cooler at 30 K,** for D's magnets. 30 K takes 45% more tape and no liquid.
3. **Wheels at the loading places.** D and B both need them. A does not.

## What was not run, and what is not shown

For the ladder of Part D, which is the arrangement my reading points to, the list is long. In order of how much each could change the answer:

1. **Nothing in this round is a field calculation of the ladder.** The coil model is circuits with inductances from straight filaments. It agrees with the SCMaglev's measured forces at 42 to 139 m/s. The sled's speed is 200 times that. The model says the force does not depend on speed once the coils are fast against their own time constant, and at 30 km/s that holds by a factor of a thousand, but no measurement stands behind it at that speed.
2. **Currents anywhere but in the ladder.** The walls are taken as carbon fibre that carries no current. Carbon fibre conducts a little. The cryostats' walls, the magnets' own formers and the deck near the walls are not in the model. The ripple estimate (Z8) is one wave and a rule of thumb.
3. **The magnets.** A winding of 1 MA-turn at 9 T, at 20 or 30 K, with the whole load of the craft carried through it to a warm frame: the forces inside it, the struts, what happens when a tape goes normal, how it is charged and kept charged. None of that is designed. The tape figures at 20 and 30 K are published measurements of short samples, carried beyond 8 T on a straight line between two points.
4. **The sled's motion in time on the ladders' spring**, with dampers, over a track that is not straight. Part D gives the spring and says the damping has to be added. No run in time was made.
5. **The hold sideways.** Part D gives its stiffness from the same model. Whether that is enough, and what holds the sled sideways at the orbital velocity where the ladders carry no current, is not worked out.
6. **Joints in the rails of the ladder.** The rails carry about 200 kA along the track under each pole. Where a rail is cut for expansion, that current has to cross the joint, or the rungs next to the joint have to be as heavy as the rails.
7. **The conductors as strips.** The rails are taken as thin strips so that the current fills them at 7.5 kHz. How such a rail is built, and how the strips share the current, is not designed.
8. **The wheels**, their rails at the loading places, and the letting down onto the ladders at 100 m/s.
9. **What the voltage of 3 kV on the rungs does** in the thin plasma at 250 km. Not looked at.
10. **The motor.** The sled's own motor coils and the casing's stator are as the book has them. A sled with 9 T magnets a few meters from the motor's coils changes the field there. Not looked at.

For the other parts:

11. **Part B:** a flat ladder in place of the sheet; the sheet laid out thick near the loading places and thin elsewhere; the sheet's edges; the hand-over to the attraction magnets' control as a run in time.
12. **Part C:** the pair of attraction and repulsion as a run in time. The stability figures are stiffnesses at one gap.
13. **Part E:** the magnets with no iron over a steel rail are sized by formula on round 40's field runs; no new field run was made at 10 or 20 T. The hydrogen plant on the ring is not sized. No jack was designed.
14. **The lunar ring and the light ring** (rounds 37 and 38) were not looked at with these arrangements.
15. **Cost.** The ladder's sled holds twice the tape of Part A's. Nothing here weighs that against 1,900 kg of steel on every meter of ring.
16. **The electric field under any of these magnets.** At 30 km/s everything on the track sees speed times field, 30 kV on each meter for each tesla. That holds for Part A's steel rail too: about 53 kV on each meter across the track under a 1.76 T pole, 4 kV between two neighbouring poles. Rounds 37 and 40 did not look at it and neither did this one.

## Every assumed figure

| Figure | Value | What it does |
|---|---|---|
| The track's metal | Aluminium at 293 K, 2.82 x 10^-8 ohm m | A colder track has less resistance, less drag and less heat. Its temperature in orbit is not sized |
| Warming a launch may leave in a track | 100 K (20 K in the pass where the sled is let down) | Sets the speed to which the wheels run |
| Cryostat wall, from the winding's face to its outside | 20 mm at 20 to 30 K, 10 mm at 70 K (round 40) | Adds to the distance from magnet to track. Part D's table of rooms shows what 15 mm more or less does |
| Half the thickness of a wall of circuits | 10 mm | The same |
| Margin of the circuits' largest push over the load | 1.25 | Round 37's margin of a rating over its requirement. The magnets' current goes as its root |
| Tape at half of its limit, in half of the winding | 0.5 and 0.5 | Chapter 7's rule for a requirement, and round 37's for the slot |
| Winding twice as wide as thick | 2 | Swept in Part D: 1 changes nothing, 4 doubles the magnets |
| Magnets' pole pitch along the track | 2 m | Swept: 1 m takes 24% more magnets, 4 m takes 9% less |
| Rungs every | 25 mm | Set by the ripple estimate. 50 mm changes nothing else; 100 mm is too coarse for a magnet 61 mm away |
| Rails and rungs of the ladder | 500 mm2 and 50 mm2 | Swept: half of that doubles the drag, twice halves it |
| Carbon fibre in a wall | 633 MPa (round 37) with a further 3 for joints | The wall's mass goes with it: 13 kg/m of the 21 |
| The wall's height | The ladder's and 0.3 m more to the deck | The same |
| Tape beyond its last measured field | The slope between its last two points | Used above 8 T for the 30 K figures and between 8 and 19 T for the 20 K ones. The carried design is at 9.3 T |
| Tape below its lowest published field (5 T) | The shape of the repository's own 30 K sample | Used for the small magnets along the rest of the sled |
| "Published tape B" joins two makers' samples | Faraday Factory to 8 T, SuperOx at 19 T | Tape B is an upper figure. The carried design uses tape A |
| A wheel carries | 100 kN | The number of wheels |
| Heat through a cryostat's wall | 1.25 W/m2, the book's rule for the sled | Kept for a colder cryostat with a shield. The hydrogen goes with it |
| Struts from the cold winding to the warm frame | Glass-epoxy at 100 MPa, 0.1 m long, 0.4 W/m/K | The hydrogen goes with it |
| Bandwidth of a hydraulic jack that carries meganewtons | 16 Hz (a rolling mill's gap control) | Sets what hydraulics can follow |
| Push on the sheet in Part C's heat figure | 0.5 MPa | The face's warming goes with it |
| Widest track for a rail | 10 m | Part E's rails |
| From SCMaglev sources, not confirmed | 185 mm from magnet to coils; a coil conductor of 24 cm2 | The check in Part CHK, not the sled's design |

Carried over from rounds 37 and 40 without change: the sled without bearing at 355 kg/m, 20 m of magnets beyond each end of the craft, 15% for carriers, the cryostat at one tape mass, the rail's fixings at 10%, the tape's thickness and density.

## Book checks (reported, nothing edited)

Nothing about the sled's bearing goes into the book until Paul has ruled. These are the places a ruling would touch, and the places this round found something that stands whatever he rules.

**Stands whatever the ruling:**

1. **Section 10.1, "Electrodynamic suspension is ruled out for the sled. It gives no lift at rest, and its drag rules it out at 30 km/s (Section 7.4)."** The first reason is true and is answered by wheels at the loading places. The second does not hold for the sled: a plain sheet would cost 6 to 19% of the thrust at the release, and null-flux circuits 0.7% (Part F). The sentence should go or be rewritten.
2. **Section 7.4, Equation 7.1,** "at the ring's relative velocity of 8,847 m/s the ratio is 0.0011" for an aluminium plate and a pattern that repeats every 25 m. This round's formula for a thick sheet gives 0.00113 for the same case. It stands.
3. **Section 7.4, "The same eddy currents that produce the lift also produce a drag force on the moving magnet, and the two forces cannot be separated"** and "The lift and the loss come from the same currents." True of a conducting plate, which is what the section is about. Not true of a null-flux track, which carries only the current that the offset from its middle line asks for. If the section is to be exact, it could say "in a conducting plate".
4. **Chapter 7, the table of bearing kinds: "EDS (electrodynamic suspension) | Repulsive | Large, because the eddy currents that lift also drag | Japanese SCMaglev train."** The SCMaglev is the example given for a large drag, and its levitation coils are null-flux coils whose lift is 90 to 250 times their drag at 500 km/h by calculation (He, Rote and Coffey 1994; Murai and others 2003). The measured drag at Yamanashi is about 1 kN for 90 kN of lift at 300 km/h (Fujimoto and others 2000). The row's "Large" does not fit its own example.
5. **Section 7.2, "SCMaglev operates at a nominal gap of 10 cm above the guideway."** The sources give a levitation height of 100 mm. The coils that lift it are in the side walls of the guideway, not under the train. Worth a look at how the sentence and Figure 7.1 read beside that.
6. **Section 10.1, "The sled rides on electromagnetic suspension (EMS) bearings, the same kind of attractive levitation that carries the casing."** Round 37 already found that the casing's kind of bearing does not fit the sled. Whatever Paul rules, the sled's bearing is not the same kind as the casing's.

**If Paul rules for D (null-flux ladders):**

7. **Section 10.1 and Chapter 10's description of the sled:** the bearing is repulsive, with magnets beside two walls on the casing, and wheels at the loading places.
8. **The sled's cryogen.** Chapter 10 has the sled on nitrogen at 77 K, with 50 t on board, and round 40 asked for 70 K. D's bearing magnets need 20 or 30 K: 1.3 t of hydrogen a launch, or a cooler. The sled's motor coils can stay on nitrogen.
9. **Chapter 14's count of the sled's nitrogen,** 1.3 t a launch for the motor coils: the bearing would add 1.3 t of hydrogen, or 0.6 t if the vapour cools a shield.
10. **The sled's mass and the launch's time.** The book's 5,250 t, 10,250 t loaded and 190 minutes become 3,980 t, 8,980 t and 166 minutes with D (4,880 t, 9,880 t and 183 minutes with A on 200 m at 15 mm).
11. **The sled's mass on a meter, 525 kg/m with 110 kg for bearing and 60 kg for cryostats** (`lsm_config.py`, Chapter 10). With D the bearing along the sled is 27 kg on each meter and 683 kg on each meter under the craft.
12. **The casing's mass budget** (Table 16.1's rails and stator, Section 10.2, Table 19.2). With D the sled's track is 21 kg on each meter of ring. With A it is 1,919 kg, on top of the 12,000 kg/m casing or inside it, which round 37 left open.
13. **The deployment and the cable.** Round 40 ran casings of 14,000 to 17,000 kg/m for a rail on top of 12,000. With D none of that is needed.
14. **Whatever Chapter 10 says the sled rests on at a loading place.** With D or B it is wheels on rails, for the first 150 m to 2.5 km.

**If Paul rules for A (attraction both ways):**

15. **Round 40's book checks stand**, with the craft on 200 m: rail 1,919 kg/m as one wide track (2,209 kg/m as five 1 m tracks), loaded sled 9,880 t, launch 182.9 minutes.
16. **How the sled gets on and off the rail** is not described anywhere, in the book or in rounds 37 and 40. The hooked magnets under the center strip hold the sled on the rail along all 10 km.

**From Paul's rulings of 15 December, whatever the bearing:**

17. **The length the craft rests on:** 100 m in Chapter 7, 124 m in Chapter 16 (line 55 only), and now 200 m as the design length. Every figure of rounds 33 to 37 that used 100 or 124 m is for a shorter craft.
18. **The gap of 15 mm and the tape at 70 K** for the attraction bearing, where Chapter 10 has the sled at 77 K.

## References

- J. R. Reitz, "Forces on Moving Magnets due to Eddy Currents", Journal of Applied Physics 41(5), 2067-2071 (1970). Record confirmed; text not read. Its thin-plate ratio of lift to drag is taken as reported by Kraftmakher.
- Y. Kraftmakher, "Maglev for students", European Journal of Physics 29, 663-669 (2008).
- J. R. Reitz and L. C. Davis, "Force on a Rectangular Coil Moving above a Conducting Slab", Journal of Applied Physics 43(4), 1547-1553 (1972). Record confirmed; text not read.
- J. R. Powell and G. T. Danby, "High speed transportation by magnetically suspended trains", ASME paper 66-WA/RR-5 (1966), as listed in NBS Technical Note 635 (1973); and "Magnetic suspension for levitated tracked vehicles", Cryogenics 11(3), 192-204 (1971). Records confirmed; texts not read. These are the original null-flux papers.
- J. L. He, D. M. Rote and H. T. Coffey, "Study of Japanese Electrodynamic-Suspension Maglev Systems", Argonne National Laboratory report ANL/ESD-20, April 1994.
- T. Fujimoto, M. Aiba, H. Suzuki, T. Umeki and S. Nakamura, "Characteristics of Electromagnetic Force of Ground Coil for Levitation and Guidance at the Yamanashi Maglev Test Line", Quarterly Report of RTRI 41(2), 63-67 (2000).
- T. Murai, M. Iwamatsu and H. Yoshioka, "Optimized Design of 8-Figure Null-Flux Coils in EDS Maglev", IEEJ Transactions on Industry Applications 123(1), 9-14 (2003), in Japanese.
- H. Ohsaki, "Review and update on MAGLEV", slides, European Cryogenics Days, Karlsruhe, 13 September 2017.
- R. F. Post and D. D. Ryutov, "The Inductrack: a simpler approach to magnetic levitation", IEEE Transactions on Applied Superconductivity 10(1), 901-904 (2000); the formulas were read in the same authors' "The Inductrack Approach to Magnetic Levitation", Lawrence Livermore National Laboratory UCRL-JC-138593 (2000).
- D. M. Rote and Y. Cai, "Review of dynamic stability of repulsive-force maglev suspension systems", IEEE Transactions on Magnetics 38(2), 1383-1390 (2002). The Maglev '98 preprint was read.
- J. L. He, D. M. Rote and S. S. Chen, Argonne National Laboratory report ANL/ESD/TM-66, May 1994.
- S. C. Wimbush and N. M. Strickland, "A public database of high-temperature superconductor critical current data", IEEE Transactions on Applied Superconductivity 27(4) (2017). "Published tape A" to 8 T is its Shanghai Superconductor sample with the field across the tape; "tape B" to 8 T is its Faraday Factory sample at the worst angle.
- C. Senatore, M. Bonura and T. Bagni, Superconductor Science and Technology 37, 115013 (2024). The 20 K figures at 19 T.
- J. Wu and X. Yan, Journal of Vibroengineering 21(7), 1795-1809 (2019). The bandwidth of a rolling mill's hydraulic gap control.
- NIST Chemistry WebBook, SRD 69, Thermophysical Properties of Fluid Systems. The latent heats and the enthalpy of hydrogen vapour.
- S. Yamamura and T. Ito, IEEE Transactions on Magnetics, 1975, as cited in round 37 (abstract only).

These go to the reference list on pauldejong.com if any of this reaches the book.

## Files

- `tools/round42_sled_ems_eds.py`: the tool. Parts CHK, L, A, B, D, C, E, F.
- `docs/round42_derivations_2026-12.md`: formulas Z1 to Z9.
- `runs/round42_logs/`: `partCHK_checks.txt`, `partL_loads.txt`, `partA_attraction_both_ways.txt`, `partB_repulsion_below_attraction_above.txt`, `partC_repulsion_as_keeper.txt`, `partD_coils_alone.txt`, `partE_high_field_hydrogen_hydraulics.txt`, `partF_one_table.txt`, and a `.json` beside each.
- Nothing in `Vol_III` was edited. No default of an existing tool was changed.
