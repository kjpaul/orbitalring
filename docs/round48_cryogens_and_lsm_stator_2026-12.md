# Round 48: the cryogen for each cold part of the mass driver, and the LSM's stator reviewed

16 December 2026. Brief: `Vol_III\Claude_Code_instructions_round48_cryogens_and_lsm_stator_2026-12-15.md`, as revised on 16 December (the sections "The tape" and "The open database of measured tapes"). Report only: nothing in the book was edited, no existing tool was changed, and no default of a tool was changed.

The round is for the mixed arrangement. All around the ring it has aluminum ladders in two upright walls, with nothing cold in them, and the LSM's stator, which is superconducting and cold. At the one loading place only it has superconducting coils in the floor. On the sled are the bearing's magnets, which face the walls, and the motor's field coils.

Every result is marked SIM (a run in time, a field calculation, or a run of `lsm_simulation.py`), FORMULA (a closed formula, derived or cited) or ASSUMED. Every launch is a run of `lsm_simulation.py`. Every outside figure was looked up on an opened page and is cited, or is marked NOT FOUND or UNVERIFIED.

## The plain answer

**Each cold part gets its own cryogen, and they are not the same.**

- **The stator, all around the ring: liquid nitrogen at 70 K, in a closed loop under pressure.** Nitrogen suffices, for the tape and for the launches. Hydrogen there would double the compressor power and is not needed.
- **The coils at the loading place: hydrogen at 20 K, inside a shield cooled with nitrogen.** On the Theva AP tape the 10.9 km floor is 32 t in place of 304 t, for 0.9 MW more compressor power.
- **The sled's bearing magnets: hydrogen at 20 K, inside a nitrogen shield,** as Paul ruled on 16 December. Round 50 sizes them on the Theva AP tape at a margin of 2.0. On that row the heaviest launch boils 59 kg of hydrogen and 2.2 t of nitrogen behind the shield, and 1.2 t of hydrogen with no shield.
- **The sled's motor field coils: my reading is the same hydrogen inside the same shield,** in place of the book's nitrogen at 77 K. At 20 K they need a thirtieth of the tape. That sizing is a formula on an assumed winding, so it is marked speculative until a tool sizes them.

**There is plenty of hydrogen for the sleds, and the track does not need it.** A day of seven of the heaviest launches boils 0.41 t of hydrogen behind shields (8.3 t with no shields). The most that any day in the tables asks for, 300 light launches with no shields, is 120 t of hydrogen, 1,716 t of water and 332 MW, at a place that launches with 416 GW. The stator is on nitrogen, the ladders are not cold, and the loading place's floor holds tens of tonnes of hydrogen in a loop. So "is there also plenty for the tracks" does not come up for hydrogen in this arrangement.

**What a nitrogen loop around the ring asks is lift, not power.** The first fill is 2.24 Mt of nitrogen for the 0.06 m2 of channel assumed here (373,000 t for each 100 cm2), which is 22,000 trolley loads up the anchor lines. Nitrogen cannot be made on the ring. How much a cold loop of this length loses in a year was NOT FOUND. The LHC lost 16 to 30% of its helium a year. At a tenth of the fill a year the make-up is 6 trolley loads a day.

**The stator's heat for a launch is a third of what the book has, but the book's cold budget leaves out what stands on the stator between launches.**

- Worked the way round 44 worked the floor's tape, with each turn run in time as one bar of soldered tapes, the design launch with its braking leaves 28.5 MJ at each site on the best measured tape for 70 K (33.2 MJ on the Theva AP tape). `lsm_simulation.py` has 81.7 MJ for the same launch, and the book 97 MJ for its heavier sled.
- The stator's insulation, supports and current leads take 41.6 W on each meter, 20.8 kW at each site, all the time. That is eight to nine times the launches' heat on a day of seven. Table 14.2 has none of it, and the spare in the book's plant is 11.9 kW a site. The leads are the largest part and the least certain: one pair for each coil, rated for a fifth of the current, is ASSUMED.
- For a day of seven the stator's plants draw 32 to 33 GW by the figures of large plants as built, and 194 to 197 GW by the book's rule of 5% of the ideal.

**Two things the stator's surroundings must obey.** No whole sheet of metal may lie in the stator's face toward the sled, and that includes the foils of its insulation. A 25 um steel liner, or 30 whole aluminized foils, would brake the sled with half of the thrust at 5 km/s and twice the thrust at the release. Foils aluminized in 10 mm squares take nothing that matters. And the stator has to stand 1.5 to 2 m from the bearing's magnets. Their field falls about 15 times for each meter, so distance alone screens the stator and no shield is needed.

**At the loading place the hand-over holds toward the floor, and is held across the track only by control.** The run is for the whole 10 km sled as a chain of 1,000 pieces. The lift is a slow creep of about 40 s with no bounce. The ladders take the weight between 80 and 120 m/s and warm by 2.3 K. Across the track the floor pushes the sled off the middle with a doubling time of 0.18 s, and the ladders hold nothing while the magnets ride on their middle line. The motor has to hold the sled sideways from before the lift, and under the spacecraft it can only just do it. The empty sled is lost on the way back as it stands, at 174 m/s, because the heavy magnets then sit on a light frame.

**The tapes.** Every winding is given on the Theva AP tape, as ruled, and on the best measured tape for that winding in the Robinson database. The best one differs by winding: the Faraday Factory sample at 20 to 50 K, the Shanghai Creative SCST-W12 sample at 65 and 70 K in low field. The Theva AP tape carries about half of the best at 20 K and 0.5 to 0.75 of the best at 65 K and above. Each tape in the database is one sample, and the Faraday Factory sample is exceptional. Nothing in this round is beyond the measured fields except the sled's bearing magnets, which are round 50's: its carried row lies at 9.1 T, where the Theva AP tape rests on the maker's curve of October 2023.

### What is where, and what pushes on what

**On the casing, all around the ring.** The sled runs in a channel on the outside of the casing. In each of the channel's two walls is one side of the motor's stator, a band of superconducting coils 2 m high that faces the sled across a gap of 100 mm. The stator is cold. On the channel's floor stand two thin glass fiber walls with the aluminum ladders in them. The ladders are not cold.

**On the casing, at the loading place only.** Superconducting coils in the floor between the walls, 10.9 km long. They push the standing sled outward, away from the Earth, and carry it until the ladders can.

**On the sled.** The bearing's magnets, on both faces of each ladder wall. They face across the track. When the sled moves and the magnets are off the ladders' middle line, the ladders push them back toward it. Small magnets underneath face the floor at the loading place. Along both flanks are the motor's field coils, which face the stator.

**What pushes on what.** The stator's traveling field pushes the sled's field coils forward along the track, and the field coils push the stator, and so the casing, back. The spacecraft, held to the sled, pulls outward with up to 12.6 g at the release, and the sled's magnets pass that pull to the ladders and the casing.

**Which is cold, and how.** The stator and the floor's coils stay where they are, so their cryogen goes round in a loop through a cold plant and is not used up. The sled's magnets and field coils travel, so their cryogen is carried, boils in flight, and is let go or caught.

### Paul's questions, in his words

"The track coils and the sled coils don't need to use the same cryo fluid. Those should be ruled on separately." They come out different: nitrogen for the stator, hydrogen for the floor at the loading place and for the sled. Part F has the table.

"I think LH2 is the way to go on the sled." Yes, for the bearing's magnets, and by this round's reading for the motor's field coils too.

"LH2 is a lot more expensive to make. There would be plenty for the sleds. The question is if there is also plenty for the tracks." There is plenty for the sleds: 0.41 t a day behind shields for seven of the heaviest launches. The track of the mixed arrangement asks for hydrogen only in the 10.9 km floor, tens of tonnes in a loop. A hydrogen stator all around the ring would hold 190,600 t for the channel assumed here, and the water for it weighs about as much as the nitrogen fill would.

"Keep in mind that the cable radiates heat under the track, so it also has that to deal with." Taken at the book's Chapter 14 temperatures. In the working ring the wall under the floor is at 254 K, colder than the 300 K round 44 took, and the floor's leak is 160 kW in place of 202 kW. Early in the deployment, at 335 K, it is 248 kW. The stator's box leaks 9.6 W on a meter at 254 K, 17.6 W at 300 K and 26.5 W at 335 K.

"The sled coils face sideways." They do, toward the ladder walls and the stator, and their cryostats were counted so. The small magnets that face the floor are a different matter: their cold surface is four times that of the ladders' magnets and is in neither round 45's heat nor round 50's (Part E item 1).

"The other thing are the LSM coils. Those do span the entire ring, so we need to consider those as well. It has been covered already, but we should review it using our new understandings." Parts A and B. The launch's heat comes down to a third. The standing heat, the rule of no whole metal in the face, and the distance from the bearing's magnets are new.

"The cryo factories may not be able to keep up with LH2 all the way around the ring. It is probably possible, but if LN2 suffices for that job, then great." Nitrogen suffices. By power the factories would keep up with either. By lift, either fill is about 20,000 trolley loads.

"Use the Theva AP (Advanced Pinning) tape." Every winding has its row on it. And, 16 December, 10:28, that another maker's tape may be carried where it is better: every winding also has its row on the best measured tape, named.

On storage with no boil-off (Blue Origin, NASA): NASA's GODU-LH2 tests at Kennedy held 125,000 liters of liquid hydrogen with no loss, with a 390 W refrigerator against a measured leak of about 300 W. Blue Origin's plans were found at second hand only, with no data. A store like those at Kennedy costs tens of kilowatts to keep.

"There is plenty of room for radiators and plenty of power, and heat pumps reduce the radiator area." They are stated in Part E item 4. The loading place needs 4,000 to 32,000 m2 of radiator and 5 to 55 MW. The stator needs 300 m2 at each site by the plants' figures, and 1,700 m2 by the book's rule.

### What waits for Paul

1. **The cryogen for each part,** from the table in Part F: nitrogen at 70 K under pressure for the stator; hydrogen at 20 K behind a nitrogen shield for the floor at the loading place; and whether the motor's field coils go onto the sled's hydrogen.
2. **The stator's tape count.** The ruled stator has 30 tapes in a turn. On the Theva AP tape, with the bar's own field at its edge counted, 30 tapes put the worst tape at 0.57 of its limit, and the half rule asks for 34. On the best measured tape for 70 K it asks for 21.
3. **The stator's place in the cold budget.** Whether Table 14.2 is to carry the stator's standing heat (20.8 kW a site with the leads as assumed here), and whether the book's 0.4 atm for the nitrogen is to become a loop under pressure.
4. **The rule of no whole metal in the stator's face,** and the stator's distance from the ladders, which is not fixed anywhere in the book or the tools.
5. **The hold across the track at the loading place.** It is the motor's control and nothing else until the ladders carry, and the stators have to be on before the floor's current. The returning empty sled needs a remedy that is not designed.
6. **The light launches.** The book gives no rate for them. A light launch boils a third of what the heaviest does, because sixty of its 87 minutes are the coast around the ring back to the one loading place. A second loading place would cut that.
7. **Which tape the book names.** The Theva AP rows are the ruled ones. The best measured sample is twice as good at 20 K, but it is one sample.

### What was found wrong in earlier rounds, in the book and in the brief

- **Round 44 Part B item 4** passed the insulation's foils as thin enough. Under 10 km of alternating poles, whole foils brake the sled with half to twice the thrust.
- **Round 43 Part D and round 45 Part D item 3** took the bearing's field at the stator to fall as exp(-pi x / 2 m). The split magnets make it fall about 15 times for each meter, so round 43's 22 kV at 3 m rests on a field about 200 times too high.
- **Round 44 Part E item 2:** the 16 mm bounce when the motors start, and the 44 K in the first second, came from reading the ladder's steady push for magnets that were moving through it. In time the lift is a slow creep and the ladders warm by 2.3 K.
- **Round 43 Part W** worked the motor's sideways force at a load angle of 30 degrees. The book and `lsm_simulation.py` have 60 degrees. And "from about 100 m/s the ladders do it with no control" (rounds 43 and 44) was scaled for separate sideways ladders that the mixed arrangement does not have.
- **Round 44's 178 kW** for the floor is the insulation's heat only, and its 70 K floor is 6% light, because the repository's 70 K tape file holds the lower of two field directions and not the lowest over all of them.
- **Round 45 Part F** has no coast in its 0.93 t and 44 kg of hydrogen, and did not count the cold surface of the magnets that face the floor.
- **The book:** Table 14.2 has no standing heat for the mass driver's stator. Nitrogen at 0.4 atm boils at 70 K and has no room to warm. Section 14.5 has the field coils in persistent mode, while Section 10.1 lowers their field during the launch. The 30 kg on a meter for the field coils at 77 K is less than their tape alone by this round's sizing. Chapter 10 has the spacecraft at the rear of the sled, where rounds 37 to 45 have it at the middle.
- **The brief:** `lsm_simulation.py` has no site and no plant in it; it only prints "per 500 m site". The site is Chapter 14's.

### How this round was done

Three helpers worked the three parts, each with its own tool, log and lookup file, and I assembled the report, wrote Part F, and checked it. The stator (Parts A and B, Part C items 1 and 2, half of Part D item 2) is `tools/round48_stator.py`. The cryogen loops, the loading place's coils, the sled's hydrogen and the factory (Part C items 3 and 4, Part D items 1 and 2, Part E) are `tools/round48_cryogens.py`. The lift and the hand-over for the sled as a body (Part D item 3) is `tools/round48_loading_place.py`.

The measured tapes come through one shared module, `tools/tapes_measured.py`, which round 50 wrote from the Robinson database's 24 datasets. I checked it against the figures the brief quotes. It gives the Theva AP tape's 4,307, 1,540, 1,248 and 1,142 A/cm at 20 K (lowest over the angles, at 0, 5, 7 and 8 T), and the SuperPower HM tape's 4,144, 2,858, 2,060 and 1,217 A/cm at 1, 3, 5 and 8 T, to the digit. The repository's own 70 K Theva file, on which the ruled stator and round 44's floor were built, is rows of the same sample as the database's.

Each tool was checked on cases with known answers before it was used, and the checks are in each part. The stator's bar model reads 1 to 32% high against Brandt, Norris and the slab formula and was not corrected. The cryogens tool gives round 44's floor (168 and 10.5 kg on a meter, 290 t, 178 kW) and round 45's hydrogen again. The body model of the sled gives round 44's hand-over table again to 0.005 mm when it is run round 44's way.

What I did not do: I did not run the helpers' long runs again myself. I read their reports and the heads of their sections, read the loading place's section in full, checked the shared tape module, checked the console of each tool's last clean run for errors (none), and checked that the figures that pass from one part to another agree (`stator_key.json`, round 50's `sled_magnets_key.json`, and the stator's and the sled's rows in Parts C, E and F). The repository's reference tests pass (32 passed, 11 skipped).

## The stator in short (Parts A and B, and Part C items 1 and 2)

Every figure here is for the design launch on round 44 Part E's sled (8,996 t) with its braking, the stator at 70 K. Each is given on the best measured tape for the stator at that temperature (SCST-W12 [S18]), with the Theva AP tape [S17] beside it in brackets.

- **The tape.** 21 tapes in a turn and 22.2 kg of tape on each meter of ring (Theva AP: 34 tapes and 35.9 kg). The ruled stator has 30 tapes and 31.7 kg. On Theva AP those 30 put the worst tape at 0.57 of its limit, where the rule is 0.50.
- **The heat of a launch with its braking.** 57.0 kJ on each meter, 28.5 MJ for each site, 2.54 x 10^12 J around the ring (Theva AP: 66.3 kJ, 33.2 MJ, 2.95 x 10^12 J). `lsm_simulation.py` has 81.7 MJ for each site for the same launch, and the book 97 MJ for its heavier sled.
- **A day of seven.** 200 MJ a site, 2.3 kW as a steady load (Theva AP: 232 MJ, 2.7 kW).
- **What stands on the stator between launches** does not depend on the tape: 41.6 W on each meter, 20.8 kW a site, with the leads rated for a fifth of the current [ASSUMED]. That is eight to nine times the launches' heat on a day of seven, and the book's cold budget has none of it.
- **Nitrogen suffices** for the tape and for the launches. The turn reaches its limit at 78.5 K (Theva AP: 77.2 K). The loop has to be under pressure.
- **Colder does not pay.** At 20 K the best tape there (Faraday Factory [S19]) needs 2 tapes and 2.1 kg on a meter (Theva AP: 4 tapes and 4.2 kg). The launch's heat falls to 15.8 MJ a site (20.3 MJ). The compressor power for the day rises 1.7 times by the book's rule and 2.1 times by the looked-up plants (Theva AP: 1.8 and 2.2 times).
- **No whole sheet of metal** may lie in the stator's face, the insulation's foils included. **Distance alone** screens the stator from the bearing's magnets, from 1.5 m.

**A caution on the tapes, said once.** Each tape in the database is one sample [S16]. Makers' batches differ by 30 % and more (Senatore and others 2024 [S20]). The Faraday Factory sample is exceptional: the Faraday Factory tape of Babouche and others 2026 [S21] carries about a third as much at 20 K and 7.5 T. So "best measured" means the best sample that was measured, not what a builder could count on from that maker. The Theva AP rows are the ruled ones. The caution is the tape helper's finding (`runs/round50_logs/tapes_ready.json`, `runs/round50_logs/lookup_tapes.md`); the two papers were not opened for this part.

**Which figures are on which tape.** Parts B item 5 and C are on the measured tapes, two rows for each temperature. Part B item 1's runs against the formulas and its long table are on a looked-up table of the Fujikura FESC sample [S4], because they are the check of the method and were made before the measured tapes were to hand. Items 2 to 4 of Part B and Part D do not depend on the tape, apart from two comparisons that say which tape they are on.

## Part A. The stator as it stands, on the new sled

Log: `partA_stator_as_it_stands.txt`. SIM for every launch; the stator's own figures are those of `data/lsm_stator_ruled.json`, which `lsm_config.py` reads.

### 1. The stator

The stator is the same whatever sled runs on it.

| | Figure | Source |
|---|---|---|
| Pole pitch | 6 m | `lsm_config.py` |
| Coil | 17 turns; each turn is 30 tapes of 3 mm soldered face to face, standing on edge | the same |
| Coils | 1.46 for each phase in each pole pitch on each side; 1.46 coils on each meter of ring | the same |
| One turn | 20 m long: 4 m cross the track and push (the active sides), 12 m run along the track in two flat bands set 1 m behind the face (the end runs), 4 m are the legs between | `tools/round13_stator_table.py` |
| Tape | 14,845 m and 31.7 kg on each meter of ring, 1.41 Mt around the ring | `data/lsm_stator_ruled.json` |
| The winding with its solder | 47.5 cm2 for each meter of ring | this tool |
| A turn, seen end on | a bar 3.2 mm by 3.0 mm; 24.7 of them side by side on each meter of track, 40 mm apart | this tool |
| Current | 2,088 A at the peak in a coil, 69.6 A in each tape, up to 5 km/s; then lowered as (5 km/s / v)^0.6 to 712 A at 30 km/s | `lsm_config.py` |
| Current across each meter of track | 49,300 A at the peak of the wave; 16,800 A at 30 km/s | the same |
| The winding's own field at its face | 0.031 T (the book's measure in Equation 10.1 is twice that, 0.062 T) | FORMULA |
| The sled's field at the stator | 0.10 T up to 5 km/s; then lowered as (5 km/s / v)^0.4 to 0.049 T at 30 km/s | `lsm_config.py` |
| Frequency | v / 12 m: 417 Hz at 5 km/s, 2,500 Hz at 30 km/s | |

Only one fifth of the tape pushes. Four fifths of it is return path.

**Mass on each meter of ring.** The tape is 31.7 kg. The repository has no figure for the stator's formers, cold jacket, insulation and supports. By the rule the bearing's tables use (formers, cryostats and supports at one tape mass, Table 7.5) the stator would be about 63 kg on each meter [ASSUMED rule]. It is not sized here.

### 2. The launches (SIM)

The sled of the mixed arrangement by round 44 Part E is 383.6 kg on each meter and 160 t more under the spacecraft, 8,996 t loaded. Round 45's sled, with the corrected ladder at a margin of 1.5, is 384.5 kg on each meter and 249 t under the spacecraft, 9,094 t loaded.

| Launch | Loaded | Time | Distance | Laps | Outward at the release | Braking | Braking distance |
|---|---|---|---|---|---|---|---|
| Design launch, 5,000 t to 30 km/s, round 44's sled | 8,996 t | 166.5 min | 194,863 km | 4.38 | 12.60 g | 74.0 min | 86,567 km |
| The same on round 45's sled | 9,094 t | 168.3 min | 196,972 km | 4.43 | 12.60 g | 75.8 min | 88,676 km |
| Crewed launch to the 3 g limit, 5,000 t, 15.8 km/s | 8,996 t | 49.4 min | 28,850 km | 0.65 | 3.02 g | 22.0 min | 12,818 km |
| Transfer to the Moon (Table 10.1), 5,000 t, 9.98 km/s | 8,996 t | 22.4 min | 7,616 km | 0.17 | 0.78 g | 10.0 min | 3,384 km |
| Transfer to the Moon, a light spacecraft of 500 t [ASSUMED mass] | 4,496 t | 17.0 min | 5,098 km | 0.11 | 0.78 g | 10.0 min | 3,385 km |
| Transfer to geosynchronous orbit, 500 t | 4,496 t | 15.8 min | 4,394 km | 0.10 | 0.57 g | 8.9 min | 2,760 km |

Speeds are over the casing. Each launch is run at the motor's full thrust with `lsm_simulation.py`'s own cap of 1 g along the track. The braking is of the empty sled at the motor's limits. The book has no mass for a light spacecraft; 500 t is taken.

**Which sled is carried.** The two design launches differ by 1.5 % in the stator's heat. That does not matter for anything in this part. Round 44 Part E's sled (8,996 t, 166.5 min, braking 74.0 min) is carried.

### 3. The heat in the stator's tape as `lsm_simulation.py` has it

SIM on that program's own model, which item 5 describes. A site is 500 m of ring with its own cold plant (Chapter 14: 88,946 sites).

| Launch | Launch | Braking | Both | Each meter of ring, both | Each site, launch | Each site, both | The worst site | Seven a day, each site |
|---|---|---|---|---|---|---|---|---|
| Design launch, round 44's sled | 5.03 x 10^12 J | 2.24 x 10^12 J | 7.27 x 10^12 J | 163 kJ | 56.6 MJ | 81.7 MJ | 143 MJ | 572 MJ, 6.6 kW |
| Design launch, round 45's sled | 5.09 x 10^12 J | 2.29 x 10^12 J | 7.38 x 10^12 J | 166 kJ | 57.2 MJ | 82.9 MJ | 140 MJ | 581 MJ, 6.7 kW |
| Crewed, 3 g | 1.69 x 10^12 J | 0.75 x 10^12 J | 2.44 x 10^12 J | 54.7 kJ | 19.0 MJ | 27.4 MJ | 72 MJ | 192 MJ, 2.2 kW |
| Moon, 5,000 t | 0.71 x 10^12 J | 0.32 x 10^12 J | 1.03 x 10^12 J | 23.2 kJ | 8.0 MJ | 11.6 MJ | 73 MJ | 81 MJ, 0.9 kW |
| Moon, 500 t | 0.51 x 10^12 J | 0.32 x 10^12 J | 0.83 x 10^12 J | 18.6 kJ | 5.7 MJ | 9.3 MJ | 73 MJ | 65 MJ, 0.8 kW |
| Geosynchronous, 500 t | 0.46 x 10^12 J | 0.28 x 10^12 J | 0.74 x 10^12 J | 16.6 kJ | 5.2 MJ | 8.3 MJ | 71 MJ | 58 MJ, 0.7 kW |

"Each meter" and "each site" are means around the ring. "The worst site" is the 500 m that gets the most from the launch and the braking together. The laps do not cover the ring evenly, and the stretch after the loading place is passed slowly at full current on every launch. A light launch covers a tenth of a lap, so nearly all of its heat lies on a few thousand kilometers, and the worst site there gets about as much as it does from a heavy launch.

In parts, for the design launch on round 44's sled: hysteresis 4.88 x 10^12 J, eddy currents in the tape's own metal 0.089 x 10^12 J, the soldered layers 0.065 x 10^12 J. For the braking: 2.17, 0.039 and 0.029 x 10^12 J.

### 4. One pass

A meter of stator sees 812.5 cycles of the current while the sled passes, whatever the speed, because the sled is 9,750 m of poles and a cycle is 12 m of travel. So the heat a pass leaves on a meter does not depend on how fast the sled goes, only on the current and the field at that speed.

| Where in the launch | Coil current | Sled's field | Frequency | Each meter of ring, one pass | Each site, one pass | Power on a site while the sled is over it |
|---|---|---|---|---|---|---|
| Below 5 km/s, any launch | 2,088 A | 0.100 T | up to 417 Hz | 133 kJ | 66.7 MJ | |
| Release of the design launch, 30 km/s | 712 A | 0.049 T | 2,500 Hz | 13.9 kJ | 6.95 MJ | 20.8 MW |
| Release of the crewed launch, 15.8 km/s | 1,047 A | 0.063 T | 1,317 Hz | 35.7 kJ | 17.9 MJ | 28.2 MW |
| Release to the Moon, 9.98 km/s | 1,379 A | 0.076 T | 832 Hz | 64.2 kJ | 32.1 MJ | 32.1 MW |
| Release to geosynchronous orbit, 9.28 km/s | 1,441 A | 0.078 T | 774 Hz | 69.9 kJ | 35.0 MJ | 32.5 MW |

All SIM on `lsm_simulation.py`'s model.

### 5. What the model of the stator's heat is, and what it leaves out

`lsm_simulation.py` does not work the heat out itself. At each step it calls `lsm_physics.calc_stator_heat_strip`, which reads a table (`data/lsm_stator_ruled.json`) made once by `tools/round13_stator_table.py`. The table holds joules for each meter of track and each cycle against the speed. It is the sum of three things.

- **Hysteresis, each tape taken by itself as a thin strip.** Brandt and Indenbom's formula for the field through the tape's face, and Norris's strip formula for the current of one tape (69.6 A in a tape whose limit is about 139 A).
- **The soldered layers.** The 30 tapes of a turn as one slab 3.2 mm thick, for the field along the tapes' faces (Bean's slab).
- **Eddy currents in the tape's own metal** for the field through its face, pi^2 f^2 w^3 G B^2 / 6, with G = 731 siemens for 80 micrometers of Hastelloy and 2 micrometers of silver.

The fields in it are two. The winding's own, taken as an even sheet of current: 0.032 T at the tape's edges. And the sled's field coils', 0.10 T from poles of 13 nested loops, by Biot and Savart. The critical current is the repository's measured 70 K tape at the field and angle where each tape sits.

By region, at full current, for each meter of tape and each cycle:

| Region | Tape's limit | Field through the face | Field along the face | Strip, field | Strip, one tape's current | Slab |
|---|---|---|---|---|---|---|
| Active sides (2 m of each 10 m) | 148 A | 0.065 T | 0.160 T | 0.0170 J | 0.00008 J | 0.00075 J |
| End runs (6 m) | 178 A | 0.044 T | 0.074 T | 0.0089 J | 0.00005 J | 0.00006 J |
| Legs (2 m) | 167 A | 0.048 T | 0.107 T | 0.0101 J | 0.00006 J | 0.00020 J |

Summed over the 742 tapes on a meter and the 10 m of half a turn that is 82.1 J for each meter of track and each cycle, which is what the table has. Nearly all of it is the first formula: every tape, by itself, in the whole field through its face.

**What the model leaves out:**

1. **The turn's own current as one conductor.** Thirty tapes soldered together carry 2,088 A in a bar 3.2 mm by 3.0 mm. The field of that current at the bar's own surface is about 0.21 T. That is seven times the 0.032 T the model takes for the winding's own field. Norris's formula for one tape at 70 A misses it altogether. Part B item 1 works it out.
2. **That the tapes of a turn screen each other** from the field through their faces, which is round 44 Part B's finding. The model has every tape see that field whole.
3. **The current and the field together.** The model adds the heat of each as if the other were not there.
4. **Any metal that is not tape:** the solder, the cold jacket, formers, shields, the wall (Part B item 2).
5. **The bearing's magnets** (Part B item 3) and **the ladders** (Part B item 4).
6. **Everything that is there between launches:** the cryostat's leak, the supports and the current leads (Part B item 5, Part D item 2).
7. Harmonics of the inverter's current, and the higher waves of a real winding of 4.4 coils to a pole. NOT RUN here either.

### 6. Against the book

The book has 5.7 x 10^12 J in the stator's tape for the design launch, 64 MJ for each site and 97 MJ with the braking (Section 14.5). Those are `lsm_simulation.py`'s figures for the old sled: 10,250 t loaded, 189.7 min, 222,015 km. On the mixed arrangement's sled the same program gives 5.03 x 10^12 J, 56.6 MJ and 81.7 MJ. They are lower because the lighter sled covers 194,863 km in place of 222,015 km. The braking of the lighter empty sled leaves 0.44 of the launch's heat, where the book has "about half as much again".

So the book's figures do come out of `lsm_simulation.py`, for the sled the book has. What they are is the table of item 5: single tapes as strips. Part B item 1 shows what that is worth.

## Part B. The stator reviewed with what the last rounds found

### 1. The heat in the tape by round 44's method

Logs: `partB1_checks.txt`, `partB1_tape_heat.txt`. SIM (derivations S1 to S5).

**What round 44's method is, and what had to change for the stator.** Round 44 Part B took the floor's winding as bundles of tape, cut each bundle's cross-section into elements with the tape's own voltage law, and ran them in time as the sled's front passed (`Section`, `run_pass`). It found that tapes stacked face to face screen each other, and that what counts is the change of the whole field at the tape. The floor's winding carries a steady current. The stator's does not: each turn carries up to 2,088 A that alternates, and the turn is 30 tapes soldered into one bar 3.2 mm by 3.0 mm. So the same method is written here for one bar (`Bundle` in the tool): 14 by 14 elements, thin at the bar's surface where the field enters, the turn's own alternating current as a condition on the sum of the elements' currents, and the outside field with its two parts and their phases. The outside field is that of rounds 11 to 13's model: the rest of the winding and the sled's field coils. The bars are 40 mm apart, so each is run by itself in that field.

Round 44's bundle factors (`STACK_X`, `STACK_F`) are for a bundle 12 mm by 10 mm in a field with no current of its own. They are not used here; the run gives the bar's heat directly.

**Which tape each run in time was made on.** The runs of this item are the checks, the long table below, and the launch's heat beside `lsm_simulation.py`'s. They are on a looked-up table of one sample, the Fujikura FESC tape of the Robinson Research Institute's database [S4], measured from 20 K to 77.5 K. The table has the field through the tape's face only, and is scaled to 3 mm by the tape's width. They are kept on it because they are the check of the method. It is not the repository's 70 K table, because one tape had to serve at every temperature.

The answers of item 5 and of Part C are on the measured tapes: the best measured tape of each temperature and the Theva AP tape. Their heats are not scaled from this item. For each of those rows the turn was run in time again (SIM) on that tape, with that number of tapes in the turn and the whole field and its angle at each element, in each of the three regions, at the two ends of the launch: full current (5 km/s and below) and the release (30 km/s). Between the two ends each region's heat follows the shape of this item's four-point run, scaled to the row's own two ends (FORMULA, S5). That is 6 runs for each row and 72 runs in all, kept in `runs/round48_logs/b1run/`. At 70 K it stands close to the repository's tape: in the bar of 30 tapes the worst tape works at 0.50 of its limit, which is the repository's rule for the stator. On the same sample with its full angle data the rule gives 31.5 tapes; on the Theva AP tape 34; on the best measured tape at 70 K (SCST-W12) 21.

**The checks** (`partB1_checks.txt`). The formulas are for the critical state, so the tool is run with a steep voltage law (exponent 100) at the rate that puts the tape at its critical current (S4).

| Check | The run over the formula |
|---|---|
| A thin strip, 12 mm, 300 A, in a field across it that swings by 0.005, 0.02 and 0.1 T, against Brandt and Indenbom's strip [1, Eq. 40] | 1.15, 1.05 and 1.01 |
| The same strip carrying an alternating current of 0.3, 0.5 and 0.8 of its limit, against Norris's strip [1, Eq. 43] | 1.25, 1.13 and 1.11 |
| The same at 0.5 with 160 elements in place of 80 | 1.13, the same |
| The same at 0.5 with exponent 40 and with exponent 20 | 1.23 and 1.39 |
| A slab 1 mm by 30 mm in a field along it that swings by 0.03, 0.06 and 0.2 T (it is full at 0.126 T), against Bean's slab [1, Eq. 35] | 1.21, 1.32 and 1.07 |
| The bar itself, 4,000 A, at 0.05 to 0.9 of its limit, against Norris's round wire [1, Eq. 42] | 1.47 at 0.05, 1.28 at 0.1 and 0.2, 1.17 at 0.3 and 0.5, 1.15 at 0.7, 1.13 at 0.9 |
| The bar at half of its limit with 10, 14 and 20 elements each way (thin at the surface) | 0.227, 0.223 and 0.231 J/m: within 4 % |

The tool reads right where the field fills the conductor, and high where it enters only part of it. The cause is the voltage law: no finite exponent gives the critical state exactly, and the steeper the law the closer the run comes (the fourth row). No formula is exact for a square bar; it should lose a little more than a round wire of the same limit, and the run has it 13 to 28 % (47 % at a twentieth of the limit) above. The figures below are not corrected for this. They are on the high side by between 1 % and about 30 %.

Two things were found in testing and matter for anyone who uses the method again. A run that starts with current already in the bar leaves a current frozen in its middle and reads half as much again too high. And with equal elements the run loses the heat altogether when the current flows in a skin thinner than an element, which is the case at the release; that is why the elements are thin at the surface.

**What a turn sees, and its heat for a cycle** (J for each meter of turn; SIM):

| Region | Speed | Frequency | Turn's current | Outside field through the faces | Along the faces | Turn's limit | Share | `lsm_simulation.py` | Bundle, critical state | Bundle, voltage law | Bundle over lsm |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Active sides | 5 km/s | 417 Hz | 2,088 A | 0.044 T | 0.090 T | 5,761 A | 0.36 | 0.534 | 0.295 | 0.241 | 0.55 |
| End runs | 5 km/s | 417 Hz | 2,088 A | 0.043 T | 0.015 T | 5,770 A | 0.36 | 0.271 | 0.201 | 0.163 | 0.74 |
| Legs | 5 km/s | 417 Hz | 2,088 A | 0.046 T | 0.048 T | 5,742 A | 0.36 | 0.312 | 0.223 | 0.178 | 0.71 |
| Active sides | 10 km/s | 833 Hz | 1,377 A | 0.033 T | 0.068 T | 6,300 A | 0.22 | 0.287 | 0.088 | 0.071 | 0.31 |
| End runs | 10 km/s | 833 Hz | 1,377 A | 0.030 T | 0.012 T | 6,333 A | 0.22 | 0.120 | 0.050 | 0.040 | 0.42 |
| Legs | 10 km/s | 833 Hz | 1,377 A | 0.032 T | 0.036 T | 6,309 A | 0.22 | 0.145 | 0.059 | 0.048 | 0.41 |
| Active sides | 20 km/s | 1,667 Hz | 909 A | 0.025 T | 0.052 T | 6,705 A | 0.14 | 0.126 | 0.029 | 0.023 | 0.23 |
| End runs | 20 km/s | 1,667 Hz | 909 A | 0.021 T | 0.009 T | 6,750 A | 0.13 | 0.044 | 0.014 | 0.011 | 0.31 |
| Legs | 20 km/s | 1,667 Hz | 909 A | 0.023 T | 0.028 T | 6,731 A | 0.13 | 0.055 | 0.016 | 0.013 | 0.30 |
| Active sides | 30 km/s | 2,500 Hz | 712 A | 0.021 T | 0.044 T | 6,887 A | 0.10 | 0.072 | 0.0150 | 0.0114 | 0.21 |
| End runs | 30 km/s | 2,500 Hz | 712 A | 0.017 T | 0.008 T | 6,937 A | 0.10 | 0.022 | 0.0060 | 0.0052 | 0.27 |
| Legs | 30 km/s | 2,500 Hz | 712 A | 0.018 T | 0.023 T | 6,919 A | 0.10 | 0.029 | 0.0078 | 0.0063 | 0.27 |

"Critical state" is the figure carried. It is what the formulas inside `lsm_simulation.py` also assume, so the two columns compare like with like. "Voltage law" is the same run with the looked-up exponent of 20 at the launch's own frequency. It is lower, because at hundreds of hertz the electric field in the tape is thousands of times the 1 microvolt for a centimeter at which the critical current is defined, and the law then lets the tape carry more than its critical current. The law is measured near that 1 microvolt for a centimeter. Whether a tape follows it at 2,500 Hz is NOT KNOWN, and no measurement at that frequency was found [S13]. So the voltage-law column is shown and not carried.

The turn's own field matters. A tape alone in the outside field of the active side would carry 228 A. In the bar a tape's limit runs from 139 A at the edge, which sits in the bar's own 0.2 T, to 226 A in the middle. Each tape carries 69.6 A if they share evenly, so the worst works at 0.50 of its limit and the turn as a whole at 0.36.

Other runs of the active side at full current. At 40 Hz (480 m/s) with the voltage law: 0.268 J/m. With the whole field counted as if it were across the tape, which is the low bound on the tape: 0.359 J/m, at 0.41 of the limit. With 20 by 20 elements: 0.301 J/m against 0.295 with 14 by 14, and 0.01510 against 0.01498 at 30 km/s.

**For a meter of track and a cycle,** one side of the stator (24.7 turns on a meter; 2 m of active side, 6 m of end run and 2 m of leg for each):

| Speed | Frequency | `lsm_simulation.py` | Bundle, critical state | Bundle, voltage law | Critical state by region: active, end, leg |
|---|---|---|---|---|---|
| 5 km/s and below | up to 417 Hz | 82.1 J | 55.5 J | 44.9 J | 14.6, 29.9, 11.0 J |
| 10 km/s | 833 Hz | 39.2 J | 14.7 J | 11.8 J | 4.4, 7.4, 2.9 J |
| 20 km/s | 1,667 Hz | 15.5 J | 4.2 J | 3.3 J | 1.4, 2.0, 0.8 J |
| 30 km/s | 2,500 Hz | 8.3 J | 2.0 J | 1.6 J | 0.7, 0.9, 0.4 J |

More than half of the heat is in the end runs, which push nothing. They are 60 % of the tape.

**The design launch and its braking** (the speeds and times of `lsm_simulation.py`'s run of round 44 Part E's sled; the heat of each cycle from the table above):

| | Launch | Braking | Both | Each site, launch | Each site, both | Each meter of ring, both |
|---|---|---|---|---|---|---|
| `lsm_simulation.py`, hysteresis and soldered layers | 4.94 x 10^12 J | 2.20 x 10^12 J | 7.14 x 10^12 J | 55.6 MJ | 80.3 MJ | 161 kJ |
| The turn as a bundle, critical state (SIM), on the looked-up Fujikura table | 1.55 x 10^12 J | 0.69 x 10^12 J | 2.24 x 10^12 J | 17.4 MJ | 25.1 MJ | 50.3 kJ |
| The turn as a bundle, voltage law (SIM, not carried), the same table | 1.24 x 10^12 J | 0.55 x 10^12 J | 1.79 x 10^12 J | 13.9 MJ | 20.1 MJ | 40.3 kJ |

On the measured tapes the tape's heat for the launch with its braking is 2.24 x 10^12 J on SCST-W12 and 2.65 x 10^12 J on Theva AP (item 5), so 0.31 and 0.37 of `lsm_simulation.py`'s.

**The reading.** On the looked-up table the tape's heat for the design launch with its braking comes out at 0.31 of what `lsm_simulation.py` has. Two things in the old model are wrong, and they work against each other.

- It has every tape, by itself, see the sled's field through its face. In a bar of 30 tapes the outer tapes keep that field out of the inner ones, as round 44 found for the floor. The outside field alone leaves little heat in a bar that is far from full.
- It has each tape carry 70 A by itself. In fact the turn carries 2,088 A in one bar, and the field of that current at the bar's own surface is 0.2 T. The heat of a bar carrying an alternating current at a third to a half of its limit is most of what the run finds, and the strip formulas for single tapes do not have it at all.

Below 5 km/s, at full current, the bundle's heat is 0.68 of lsm's. At the release it is 0.24 of it, because the bar's heat falls about as the cube of its current and the current there is a third of the full one. So the launch's heat lies even more in the slow part near the loading place than the book has it.

How good the figure is: the tool reads up to 32 % high against the formulas; the low bound on the tape raises the heat at full current by 22 %; and the tape is a looked-up one. The tape's heat is known to about a third either way.

### 2. No continuous metal

Log: `partB2_no_continuous_metal.txt`. FORMULA S7 (a whole thin sheet under a traveling field, which is round 45's L6), S8 (a sheet cut into pieces), S9 (a thin tube). Resistivities at 77 K were looked up [S7]; the insulation foil's coating was looked up [S11].

**The field that crosses the stator's face.** Two fields travel along the stator together at the sled's speed: the field of the sled's coils and the winding's own. They lie at the load angle to each other, so they partly cancel. Anything fixed to the casing in that face sees their sum alternate at v / 12 m.

| Speed | Frequency | Sled's field | Winding's own | Sum |
|---|---|---|---|---|
| up to 5 km/s | up to 417 Hz | 0.100 T | 0.031 T | 0.089 T |
| 15 km/s | 1,250 Hz | 0.064 T | 0.016 T | 0.058 T |
| 30 km/s | 2,500 Hz | 0.049 T | 0.011 T | 0.045 T |

**A whole sheet of metal in the face** (FORMULA S7). This is the cold jacket's wall, a heat shield, a vacuum wall, a liner, or the insulation's foils left whole. There are 39,000 m2 of face under the sled. The motor's thrust is 83.3 MN at the peak and 13.9 MN at the release.

| Sheet | Thickness over resistivity | Speed of largest drag | Drag at 5 km/s | Of the thrust | Field let through | Drag at 30 km/s | Of the thrust | Field let through |
|---|---|---|---|---|---|---|---|---|
| Stainless steel 304L, 1 mm | 1,942 S | 0.8 km/s | 39 MN | 47 % | 16 % | 1.7 MN | 12 % | 3 % |
| Stainless steel 304L, 0.1 mm | 194 S | 8.2 km/s | 108 MN | 130 % | 85 % | 15.6 MN | 113 % | 26 % |
| Stainless steel foil, 25 micrometers | 49 S | 33 km/s | 36 MN | 44 % | 99 % | 30.6 MN | 220 % | 74 % |
| Titanium alloy Ti-6Al-4V, 1 mm | 667 S | 2.4 km/s | 95 MN | 114 % | 43 % | 4.9 MN | 35 % | 8 % |
| Aluminum 6061, 1 mm | 59,900 S | 0.03 km/s | 1.3 MN | 1.6 % | 0.5 % | 0.05 MN | 0.4 % | 0.1 % |
| Insulation, 30 foils aluminized on both faces | 60 S | 27 km/s | 44 MN | 53 % | 98 % | 30.5 MN | 220 % | 66 % |
| One such foil | 2 S | 796 km/s | 1.5 MN | 1.8 % | 100 % | 2.3 MN | 17 % | 100 % |

"Field let through" is the share of the field that still passes the sheet, and so the share of the thrust that is left. A sheet that conducts well drags little, but only because it lets almost no field through: it screens the sled from the stator and the motor has no thrust. A sheet that conducts badly lets the field through and brakes.

So no whole sheet of any metal can lie in the stator's face, however thin. A steel liner of 25 micrometers takes twice the motor's thrust at the release. The insulation's own foils, left whole, take half the thrust at 5 km/s and twice the thrust at the release.

**This corrects round 44.** Round 44 Part B item 4 passed the insulation's foils as thin enough, at tens of nanometers of aluminum. That was for one front passing a winding that carries a steady current. Under 10 km of alternating poles it does not hold. The looked-up coating is 1,000 angstrom at 1 ohm for a square on each face [S11]; thirty foils coated on both faces conduct like 25 micrometers of steel.

**The same metal cut into pieces** (FORMULA S8). Strips or squares of width b, with no path for current around more than one piece. The heat of a piece goes as the square of its width and of the frequency.

| Metal | Piece | At 5 km/s | At 30 km/s | Of the motor's power at 30 km/s | Design launch and braking, each meter of ring |
|---|---|---|---|---|---|
| Insulation, 30 foils, aluminum in 10 mm squares | 10 mm | 14 W/m2 | 122 W/m2 | 0.001 % | 0.9 kJ |
| Insulation, 30 foils, strips 100 mm wide | 100 mm | 1.35 kW/m2 | 12.2 kW/m2 | 0.11 % | 93 kJ |
| Stainless steel 0.1 mm, strips 10 mm wide | 10 mm | 44 W/m2 | 395 W/m2 | 0.004 % | 3.0 kJ |
| Stainless steel 1 mm, strips 10 mm wide | 10 mm | 436 W/m2 | 3.95 kW/m2 | 0.04 % | 30 kJ |
| Aluminum 6061 1 mm, strips 10 mm wide | 10 mm | 13.4 kW/m2 | 122 kW/m2 | 1.1 % | 930 kJ |

The watts are for each square meter of face while the sled is over it. Insulation foils with the aluminum laid down in 10 mm squares are made for magnets whose field changes [S12]. With them the foils take 0.9 kJ on a meter of ring in a launch, which is nothing beside the tape's own heat. A steel wall 1 mm thick cut into 10 mm strips would still put 30 kJ on each meter into the cold, and a wall that is cut holds neither vacuum nor liquid.

**Tubes** (FORMULA S9). Chapter 9 has the LIM's coils "housed in tubing that circulates liquid nitrogen at 70 K and 0.4 atm", and Section 9.11 has the LSM's cryogenic plumbing "much the same". A metal tube around each turn lies across the outside field. The turn's own field goes round the tube and drives no eddy current in it. There are 495 m of turn on each meter of ring.

| Tube around each turn | One pass at 5 km/s, each meter of ring | One pass at 30 km/s, each meter of ring |
|---|---|---|
| Stainless steel 304L, 10 mm across, 0.3 mm wall | 3.1 kJ | 3.9 kJ |
| Stainless steel 304L, 6 mm across, 0.2 mm wall | 0.45 kJ | 0.56 kJ |
| Aluminum 6061, 10 mm across, 0.5 mm wall | 160 kJ | 201 kJ |

The tape itself takes 90.2 kJ on each meter of ring in a pass at 5 km/s and 3.3 kJ at 30 km/s (item 1, on the looked-up Fujikura table; 94 and 3.2 kJ on SCST-W12, 108 and 3.9 kJ on Theva AP). Steel tubes 10 mm across would add 3 % to that at 5 km/s and 119 % at 30 km/s. Aluminum tubes would add 1.8 and 61 times it. Over the design launch and its braking a meter of ring is passed 6.3 times on the mean, so such steel tubes would add about 22 kJ to the tape's 50 kJ. Thin steel tubes could be borne at low speed and not at the release; aluminum tubes not at all. Glass fiber channels take nothing.

**The wall of the U behind the stator.** Behind the face the traveling field falls off as exp(-pi x / 6 m) at the fastest. A thick aluminum wall a distance x behind the face, at 30 km/s (the thick-plate limit of round 45 Part D):

| Behind the face | Field | Drag | Of the thrust | Heat in the wall while the sled is over it |
|---|---|---|---|---|
| 0.3 m | 0.038 T | 48 kN | 0.35 % | 149 kW on each meter of ring |
| 1.2 m | 0.024 T | 19 kN | 0.14 % | 58 kW |
| 2.0 m | 0.016 T | 8 kN | 0.06 % | 25 kW |
| 3.0 m | 0.009 T | 3 kN | 0.02 % | 9 kW |

That heat is in the warm wall, not in the cold, and it lasts a third of a second for each pass. So a metal wall is no trouble a meter or more behind the face, which is where the end bands are. The formers that carry the tape sit between the turns in the full field. They have to be glass fiber, as the ladders' walls are.

**What they have to be made of.**

- The cold jacket around the winding, its channels, the formers, and the vacuum wall toward the sled: glass fiber and epoxy with no metal liner. Whether a glass fiber wall holds liquid nitrogen or hydrogen for decades without a liner is NOT KNOWN here.
- Heat shields in the face: none of sheet metal. If a shield is needed (Part C item 2), it is strips or wires 10 mm wide or less, cooled along their length. NOT DESIGNED.
- Insulation foils: aluminized in squares of about 10 mm, on every face within about 2 m of the gap.
- Bolts, brackets and sensors in the face: small, of titanium alloy or stainless steel, each checked as a piece.
- The wall of the U: metal is allowed from about a meter behind the face.

The bearing's magnets on the same metal are in item 3. From 1.5 m away they do far less to it than the sled's field coils do.

### 3. The bearing's magnets beside the stator

Log: `partB3_bearing_magnets.txt`. SIM for the field (S10) and for its heat in the tape (S1). This carries on from round 45 Part D item 3, which had only round 43's estimate: a field falling off as exp(-pi x / 2 m) from 9.3 T.

**The magnets** are round 45's corrected design (rails of twice the section, margin 1.5). Under the spacecraft, over 240 m: 1.38 MA-turns, 10.9 T in the winding, 1,068 kg on each meter. Along the rest of the sled, 9,760 m: 0.095 MA-turns, 3.0 T, 29 kg on each meter. A pole every 2 m, the magnets 0.5 m high, split in two along their height, on both faces of each wall, 114 mm from its middle. Their field alternates at v / 4 m: 7.5 kHz at 30 km/s, three times the stator's own frequency. At the ladder's rail it is 5.5 T under the spacecraft.

**Where the stator is: NOT FIXED** anywhere in the book or the repository. Round 44 has the channel 8 m wide with the stator in its two walls. The ladders' two walls stand on the deck somewhere between. So the answer is given against the distance from a ladder's wall to the stator's face. The stator's 2 m of height is taken from the deck upward [ASSUMED]; the ladder's middle line is 0.425 m above the deck.

**The field at the stator** (SIM: the magnets' windings as straight filaments, both faces, 61 poles). The largest swing over the stator's height of each part of the field:

| Distance from the wall | Under the spacecraft: along the track | Across, toward the stator | Up the wall | Along the rest of the sled, the largest part | Round 43's estimate |
|---|---|---|---|---|---|
| 0.5 m | 0.212 T | 0.368 T | 0.434 T | 0.030 T | 4.24 T |
| 1.0 m | 0.026 T | 0.044 T | 0.049 T | 0.0035 T | 1.93 T |
| 1.5 m | 0.0065 T | 0.0102 T | 0.0099 T | 0.0007 T | 0.88 T |
| 2.0 m | 0.0021 T | 0.0029 T | 0.0026 T | 0.0002 T | 0.40 T |
| 2.5 m | 0.0007 T | 0.0010 T | 0.0008 T | 0.00007 T | 0.18 T |
| 3.0 m | 0.0003 T | 0.0003 T | 0.0003 T | 0.00003 T | 0.084 T |
| 4.0 m | 0.00004 T | 0.00005 T | 0.00003 T | | 0.017 T |

The field falls about 15 times for each meter. Round 43's estimate had it fall 4.8 times for each meter, and so was 36 times too high at 1 m and 200 times too high at 3 m. The reason is the split: each magnet's two halves carry opposite currents, and from afar they nearly cancel. That is the same split that makes the ladder null-flux.

**What the field does to the tape at 70 K** (SIM). The active side at full current, the turn as a bundle as in item 1, with a field of this swing on top, through the tapes' faces and along them alike, at three times the stator's frequency:

| Swing of the bearing's field | Turn's limit | Share | Heat at 5 km/s, each meter of turn and cycle | Times | Heat at 30 km/s | Times |
|---|---|---|---|---|---|---|
| none | 5,761 A | 0.36 | 0.295 J | | 0.0150 J | |
| 0.01 T | 5,677 A | 0.37 | 0.313 J | 1.06 | 0.0196 J | 1.31 |
| 0.03 T | 5,493 A | 0.38 | 0.408 J | 1.38 | 0.0396 J | 2.64 |
| 0.10 T | 4,798 A | 0.44 | 1.13 J | 3.8 | 0.326 J | 22 |
| 0.30 T | 3,701 A | 0.56 | 9.36 J | 32 | 6.23 J | 416 |

So a field of a hundredth of a tesla is the most the stator's tape should see from the bearing while the magnets pass.

**The heat it leaves for the design launch and its braking** (SIM on the table above). On each pass the spacecraft's 240 m of magnets are over a turn for 20 of its cycles, and the rest of the sled's for 793. The added heat is taken on all 10 m of each half turn as if it were active side [ASSUMED: the high side, because the end bands are a meter further back].

| Distance | Swing under the spacecraft, mean over the height | Under the rest | Added heat | Each site | Against the tape's own heat (looked-up Fujikura table) | A tape's limit comes down by | |
|---|---|---|---|---|---|---|---|
| 0.5 m | 0.222 T | 0.0155 T | 9.9 x 10^12 J | 111 MJ | 4.4 times | 53 % | too close |
| 1.0 m | 0.037 T | 0.0027 T | 1.6 x 10^11 J | 1.8 MJ | 7.2 % | 13 % | too close |
| 1.5 m | 0.0098 T | 0.0007 T | 1.6 x 10^10 J | 0.18 MJ | 0.7 % | 3.2 % | no shield needed |
| 2.0 m | 0.0030 T | 0.0002 T | 4.7 x 10^8 J | 0.005 MJ | 0.02 % | 1.0 % | no shield needed |
| 3.0 m | 0.0004 T | 0.00003 T | 7.7 x 10^5 J | nothing | nothing | 0.1 % | no shield needed |

"A tape's limit comes down by" is for a tape alone in the outside field with the largest swing added, at 70 K, on the looked-up tape.

**The answer to the brief's question.** Distance alone screens the stator. From about 1.5 m between a ladder's wall and the stator's face the bearing's magnets add less than a hundredth to the tape's heat and take about 3 % of its current. From 2 m they do nothing. No shield is needed, and item 2 says a metal one could not be there anyway. In a channel 8 m wide the two ladder walls can stand 2 m or more from the stator on each side and 4 m or less from each other.

**The same field on metal in the stator's face** (FORMULA S7, S8, at 30 km/s and 7.5 kHz; the spacecraft's 240 m and the rest of the sled together):

| Distance | Field through the face under the spacecraft | Insulation foils left whole: drag | Steel 0.1 mm: drag | Foils in 10 mm squares: heat under the whole sled |
|---|---|---|---|---|
| 0.5 m | 0.134 T | 8,086 kN | 4,142 kN | 11.4 MW |
| 1.0 m | 0.024 T | 253 kN | 130 kN | 356 kW |
| 1.5 m | 0.0063 T | 18 kN | 9 kN | 26 kW |
| 2.0 m | 0.0020 T | 1.7 kN | 0.9 kN | 2.4 kW |
| 3.0 m | 0.0002 T | 0.02 kN | 0.01 kN | 0.03 kW |

Against 13,883 kN of thrust at the release. From 1.5 m the bearing's magnets do far less to metal in the face than the sled's field coils do. What item 2 asks of the face covers the bearing as well.

**NOT DONE:** the voltage the magnets put into a stator coil, and the force on it. Round 43 had 22 kV at 3 m from its estimate of the field. If the voltage goes with the field, it is about 0.1 kV at 3 m. One coil's flux over the poles was not summed, so that figure is not carried.

### 4. The stator beside the ladders

Log: `partB4_stator_at_ladders.txt`. FORMULA S11: the ladder as two rails joined by rungs, in a field through its plane that travels along it.

The stator's face and the ladder's wall are both upright and parallel. So the field that crosses the stator's face also crosses the ladder, a few meters away. The ladder is fixed to the casing. The stator's wave and the sled's field coils both pass it at the sled's speed. The ladder is null-flux only for the bearing's split magnets. The motor's field is the same over the ladder's height, so it links the ladder whole.

The ladder is round 45's: rails of 1,000 mm2, 250 mm apart, a rung of 50 mm2 every 25 mm, aluminum. A meter of the pair of rails has 5.6 x 10^-5 ohm and 1.16 x 10^-6 H. At 417 Hz the second is 54 times the first. So the ladder keeps nearly all of the field's change out of the strip between its rails, and the current in a rail is the field times 216 kA for a tesla at any speed above about 280 m/s.

The field at the ladder is taken as the sum at the stator's face (item 2) falling off as exp(-pi x / 6 m) with the distance x. That is the high side: a stator 2 m high falls off faster beyond a meter or two. NOT WORKED OUT.

| Distance | Field at 5 km/s | Rail current | Heat in a meter of one ladder | A rail warms in one pass | Field at 30 km/s | Rail current | Heat | A rail warms | Launch and braking, two ladders | Mean drag |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.5 m | 0.068 T | 14.8 kA | 6.2 kW | 2.5 K | 0.034 T | 7.4 kA | 1.6 kW | 0.10 K | 7.2 x 10^11 J | 2.5 kN |
| 1.0 m | 0.053 T | 11.4 kA | 3.7 kW | 1.5 K | 0.026 T | 5.7 kA | 0.9 kW | 0.06 K | 4.2 x 10^11 J | 1.5 kN |
| 2.0 m | 0.031 T | 6.7 kA | 1.3 kW | 0.5 K | 0.016 T | 3.4 kA | 0.3 kW | 0.02 K | 1.5 x 10^11 J | 0.5 kN |
| 3.0 m | 0.018 T | 4.0 kA | 0.5 kW | 0.2 K | 0.009 T | 2.0 kA | 0.1 kW | 0.01 K | 0.5 x 10^11 J | 0.2 kN |
| 4.0 m | 0.011 T | 2.4 kA | 0.2 kW | 0.06 K | 0.006 T | 1.2 kA | 0.04 kW | 0.003 K | 0.2 x 10^11 J | 0.07 kN |

The heat is while the sled is over that meter. It stays in the ladder, which is not cooled, and goes to the casing's warm side. None of it reaches the cold. The power comes from the sled as drag and from the stator's supply. Against the motor's 83 MN it is nothing.

For scale: the bearing itself puts about 200 kA in a rail under the spacecraft and warms it 14 K in a pass (round 45). At 2 m the motor's field adds 7 kA to a rail and half a kelvin in a slow pass. The strands of the cables (0.1 mm) take 2.5 kW in a cubic meter at 1 m and 30 km/s, which is nothing.

The walls are glass fiber (round 45 Part D) and carry no current. A foot or a seat of metal under a wall is in the same field as the rail. It has to be cut into pieces as item 2 has it.

### 5. The stator's heat again, all of it

Log: `partB5C_measured_tapes.txt` (the measured tapes) and `partB5_all_the_heat.txt` (the same on the looked-up Fujikura table, with the parts of the other heat). The design launch on round 44 Part E's sled (8,996 t) with its braking, and a day of seven. The ring is 44,473 km. A site is 500 m with its own cold plant; there are 88,946 of them (Chapter 14). `lsm_simulation.py` has no figure for a site's length or its plant; it only prints the peak heat "per 500 m site".

**The short answer.** At 70 K on the best measured tape (SCST-W12): 57.0 kJ on each meter and 28.5 MJ for each site for a launch with its braking. On the Theva AP tape: 66.3 kJ and 33.2 MJ. What stands on the stator between launches is 20.8 kW a site on either tape, eight to nine times the launches' heat on a day of seven.

**What does not depend on the tape, said once.**

- The other heat of a launch: 0.205 x 10^12 J in the launch and 0.091 x 10^12 J in the braking, 6.7 kJ on each meter and 3.3 MJ a site for both. Of it, eddy currents in the tape's metal and its solder are 0.255 x 10^12 J (FORMULA S15, the high side), the insulation foils in 10 mm squares 0.041 x 10^12 J (FORMULA S8), and the bearing's magnets with the walls 2 m away 0.0005 x 10^12 J (SIM). The cold jacket, the formers and the wall toward the sled are glass fiber and take nothing [ASSUMED]. This heat is taken the same for every tape and temperature [ASSUMED; with fewer tapes there is less metal, so it is the high side for the colder rows].
- What stands on the stator all the time (FORMULA S12 to S14), at 70 K with the wall at 300 K:

| | Each meter of ring | Each site | Mark |
|---|---|---|---|
| Insulation: 17.6 m2 of vacuum box on each meter at 1.0 W/m2 | 17.6 W | 8.8 kW | FORMULA on an ASSUMED box |
| Supports: straps for the motor's force, 0.45 cm2 on each meter | 0.02 W | 0.01 kW | FORMULA |
| Current leads, rated for a fifth of the coil's current | 24.0 W | 12.0 kW | FORMULA on an ASSUMED rating |
| Current leads, rated for all of it (1,476 A rms) | 120 W | 60 kW | FORMULA |
| **In all, leads at a fifth** | **41.6 W** | **20.8 kW** | |

**The leads are the largest and the least known.** There are 1.46 coils on each meter of ring. Table 9.5 gives each its own inverter, so each has its own pair of leads from warm to cold. A conduction-cooled lead brings 45 W for a kiloampere to 77 K at the least [S8], and 0.62 of that when it carries no current [S9]. A stator coil carries current only while the sled is over it, for 0.3 to 50 seconds in a launch. A lead might therefore be rated for a fraction of the coil's current and run far above its rating for those seconds. No source was found for leads rated that way. A fifth is ASSUMED. Coils fed in groups through a cold bus with cold switches would need far fewer leads; nothing in the book or the repository says how the coils are grouped. The book's Table 14.2 has none of these three for the mass driver's stator.

**The table the brief asks for, at 70 K** (the tape's heat SIM; the rest FORMULA):

| | SCST-W12, the best measured: each meter | Each site | Around the ring | Theva AP: each meter | Each site | Around the ring |
|---|---|---|---|---|---|---|
| Tapes in a turn; tape on a meter of ring; worst tape's share | 21; 22.2 kg; 0.49 | | | 34; 35.9 kg; 0.49 | | |
| The tape alone, launch | 34.9 kJ | 17.4 MJ | 1.55 x 10^12 J | 41.3 kJ | 20.6 MJ | 1.84 x 10^12 J |
| The tape alone, braking | 15.5 kJ | 7.7 MJ | 0.69 x 10^12 J | 18.3 kJ | 9.2 MJ | 0.82 x 10^12 J |
| The launch, all of it | 39.5 kJ | 19.7 MJ | 1.76 x 10^12 J | 45.9 kJ | 23.0 MJ | 2.04 x 10^12 J |
| The braking, all of it | 17.5 kJ | 8.8 MJ | 0.78 x 10^12 J | 20.4 kJ | 10.2 MJ | 0.91 x 10^12 J |
| Launch and braking | 57.0 kJ | 28.5 MJ | 2.54 x 10^12 J | 66.3 kJ | 33.2 MJ | 2.95 x 10^12 J |
| Seven of them | 399 kJ | 200 MJ | 17.8 x 10^12 J | 464 kJ | 232 MJ | 20.6 x 10^12 J |
| Seven of them, as a steady load | 4.6 W | 2.3 kW | 0.21 GW | 5.4 W | 2.7 kW | 0.24 GW |
| What stands, leads at a fifth | 41.6 W | 20.8 kW | 1.85 GW | 41.6 W | 20.8 kW | 1.85 GW |
| A day of seven, all of it | 46.2 W | 23.1 kW | 2.06 GW | 47.0 W | 23.5 kW | 2.09 GW |
| One pass below 5 km/s, the tape | 94.1 kJ | 47 MJ | | 107.9 kJ | 54 MJ | |
| One pass at 30 km/s, the tape | 3.2 kJ | 1.6 MJ | | 3.9 kJ | 2.0 MJ | |
| The worst site, launch and braking | | 79.7 MJ | | | 90.8 MJ | |

For comparison: `lsm_simulation.py` has 7.27 x 10^12 J and 81.7 MJ a site for the same launch and braking. The book has 5.7 x 10^12 J for the launch and 97 MJ a site with braking, for its heavier sled.

**The same sizing on the Fujikura sample,** the tape of item 1's runs, as a check. With its full angle data: 31.5 tapes, 33.3 kg on a meter, 30.5 MJ a site. On the looked-up table of that sample, with the field through the face only and 30 tapes: 28.5 MJ a site. So the three tapes at 70 K lie between 28.5 and 33.2 MJ a site, and the step from the looked-up table to the full angle data is 7 %.

**Where it lies.** The launch covers 4.38 laps and the braking 1.95, so the ring is not covered evenly. The first 1,350 km from the loading place are passed at full current on every launch, light or heavy. So on a day of seven of the heaviest launches, about nine tenths of the stator's heat is what stands on it between launches.

**The other launches** (the tape alone, launch and braking, SIM): each site as a mean, and the worst site.

| Launch | SCST-W12: each site | The worst site | Theva AP: each site | The worst site |
|---|---|---|---|---|
| Design launch, round 44's sled | 25.2 MJ | 70 MJ | 29.8 MJ | 82 MJ |
| Design launch, round 45's sled | 25.6 MJ | 69 MJ | 30.3 MJ | 80 MJ |
| Crewed, 3 g, 5,000 t | 11.4 MJ | 51 MJ | 13.3 MJ | 58 MJ |
| Moon, 5,000 t | 6.3 MJ | 51 MJ | 7.2 MJ | 59 MJ |
| Moon, 500 t | 5.2 MJ | 51 MJ | 6.0 MJ | 59 MJ |
| Geosynchronous, 500 t | 4.8 MJ | 50 MJ | 5.5 MJ | 58 MJ |

A light launch covers a tenth of a lap. Its heat lies on the few thousand kilometers after the loading place, and the worst site there takes about 0.72 of what it takes from the heaviest launch. A day of many light launches loads the plants near the loading place and leaves the rest of the ring alone.

## Part C. The cryogen for the stator

Log: `partB5C_measured_tapes.txt` (the measured tapes); `partC12_cryogen_for_the_stator.txt` has the same on the looked-up Fujikura table. The tape's heat is the bundle's (SIM, run on each tape); the plants and the insulation are round 44's looked-up figures [S15].

### 1. Does nitrogen suffice?

**The short answer.** Yes, for the tape and for the heat of the launches, at 70 K as the book has it, on the best measured tape and on Theva AP alike, with the loop under pressure. The plant of a site does not suffice as the book sizes it, once the stator's box and leads are counted. That is a matter of the plant's size and of how the coils are fed, not of the cryogen or the tape.

| Stator at | Tape | Tapes in a turn | Tape on a meter of ring | Worst tape's share | Turn's share | Turn reaches its limit at | Launch, each meter | Braking, each meter | Each site, both | Day of seven, each site | Around the ring, both | One pass below 5 km/s, each meter | That pass warms the nitrogen by |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 70 K | SCST-W12, the best measured | 21 | 22.2 kg | 0.49 | 0.41 | 78.5 K | 39.5 kJ | 17.5 kJ | 28.5 MJ | 200 MJ | 2.54 x 10^12 J | 94.1 kJ | 0.93 K |
| 70 K | Theva AP | 34 | 35.9 kg | 0.49 | 0.43 | 77.2 K | 45.9 kJ | 20.4 kJ | 33.2 MJ | 232 MJ | 2.95 x 10^12 J | 107.9 kJ | 1.06 K |
| 65 K | SCST-W12, the best measured | 15 | 15.8 kg | 0.49 | 0.42 | 75.0 K | 37.5 kJ | 16.7 kJ | 27.1 MJ | 190 MJ | 2.41 x 10^12 J | 90.4 kJ | 0.87 K |
| 65 K | Theva AP | 23.5 | 24.8 kg | 0.50 | 0.43 | 73.7 K | 41.4 kJ | 18.4 kJ | 29.9 MJ | 209 MJ | 2.66 x 10^12 J | 100.1 kJ | 0.97 K |

SIM for the shares and the heat. The tapes in a turn follow the rule of half the limit for the worst tape, so at 65 K the turn has fewer tapes and about the same heat, not more margin. "Warms the nitrogen" is for a pass whose heat all goes into the 50 kg of nitrogen that the loop holds on a meter (0.060 m2 of liquid, ASSUMED). The standing heat is the same in every row: 41.6 W on a meter, 20.8 kW a site.

The bearing's magnets 2 m away take 1 % off the tape's current and add 0.02 % to its heat (Part B item 3, on the looked-up table). They change nothing here.

**The tape's margin.** At 70 K the worst tape works at half of its limit by the rule. The turn would reach its limit at 78.5 K on SCST-W12 and at 77.2 K on Theva AP, 7 to 8.5 K above where it works. At 65 K, sized by the same rule, it has 9 to 10 K. Keeping the 70 K tape count at 65 K would give more room and less heat; the looked-up table has that case (30 tapes at 65 K: the limit 1.34 times, the launch's heat 0.79 times).

**The liquid's margin is the tighter one.** Nitrogen at 70 K boils at 0.39 bar and at 65 K at 0.17 bar, and it freezes at 63.2 K [S6]. The book runs its nitrogen at 0.4 atm, where 70 K is the boiling point. There the liquid has no room to warm: the heat of a pass boils it inside the winding. The stator's loop has to be under pressure, so that the liquid stays liquid while it warms by a kelvin in a pass. And 65 K is only 1.8 K above freezing.

**How many of the heaviest launches a day a site's plant carries.** The book's "about ten" is in Section 14.5 and Section 10.1. It is worked from the plant built for the deployment's peak: 33.3 kW a site, of which 21.4 kW is in use in a launch window, so 11.9 kW is spare; and 97 MJ a site for a launch with its braking. 11.9 kW x 86,400 s / 97 MJ = 10.6.

| | SCST-W12 at 70 K | Theva AP at 70 K | SCST-W12 at 65 K | Theva AP at 65 K |
|---|---|---|---|---|
| Heat for each site, launch and braking | 28.5 MJ | 33.2 MJ | 27.1 MJ | 29.9 MJ |
| Launches a day on the book's spare of 11.9 kW | 36.0 | 31.0 | 34.7 | 31.5 |
| Less the stator's box and straps (3.1 kW left) | 9.4 | 8.0 | 9.0 | 8.2 |
| Less the leads at a fifth as well (8.9 kW short) | 0 | 0 | 0 | 0 |

FORMULA on the SIM heat; at 65 K the same compressor lifts 0.91 of the heat. For comparison, the book's own heat on the book's spare gives 10.6, and `lsm_simulation.py`'s 81.7 MJ gives 12.6.

So the heat of the launches is not what limits the day. What the book leaves out is the stator's own standing heat. Its insulation alone takes 8.8 of the 11.9 kW that is spare. With leads at a fifth of the current the stator needs 23.1 kW a site for a day of seven on SCST-W12 and 23.5 kW on Theva AP, 11 to 12 kW more than the spare. With leads at the full current it needs 71 kW a site. With the wall at 254 K in place of 300 K the standing heat is 14.8 kW a site in place of 20.8 kW (Part D item 2), and the plant is still short.

### 2. Colder, for comparison

**The short answer.** Colder does not pay for the stator, on the best measured tape or on Theva AP. From 70 K to 20 K the tape on a meter of ring falls from 22.2 kg to 2.1 kg (Theva AP: 35.9 kg to 4.2 kg) and the launch's heat to 0.56 of what it was (0.61), while the compressor power for a day rises 1.7 times by the book's rule and 2.1 times by the looked-up plants (1.8 and 2.2 times).

50 K, 30 K and 20 K are each inside a shield cooled with nitrogen at 70 K. The tapes in a turn follow the rule of half the limit for the worst tape at every temperature. The best measured tape is SCST-W12 at 70 K and 65 K and Faraday Factory YBCO at 50 K, 30 K and 20 K.

| Stator at | Tape | Tapes in a turn | Tape on a meter of ring | Worst tape's share | Launch, each meter | Braking, each meter | Each site, both | Around the ring, both | Heat taken out at 70 K, each meter | At the winding's temperature | Compressor, book's rule, each meter | Around the ring | Compressor, looked-up plants, each meter | Around the ring |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 70 K | SCST-W12 | 21 | 22.2 kg | 0.49 | 39.5 kJ | 17.5 kJ | 28.5 MJ | 2.54 x 10^12 J | 46.2 W | | 4.36 kW | 194 GW | 0.73 kW | 32 GW |
| 70 K | Theva AP | 34 | 35.9 kg | 0.49 | 45.9 kJ | 20.4 kJ | 33.2 MJ | 2.95 x 10^12 J | 47.0 W | | 4.43 kW | 197 GW | 0.74 kW | 33 GW |
| 65 K | SCST-W12 | 15 | 15.8 kg | 0.49 | 37.5 kJ | 16.7 kJ | 27.1 MJ | 2.41 x 10^12 J | 46.0 W (at 65 K) | | 4.74 kW | 211 GW | 0.79 kW | 35 GW |
| 65 K | Theva AP | 23.5 | 24.8 kg | 0.50 | 41.4 kJ | 18.4 kJ | 29.9 MJ | 2.66 x 10^12 J | 46.4 W (at 65 K) | | 4.79 kW | 213 GW | 0.80 kW | 36 GW |
| 50 K | Faraday Factory | 6.5 | 6.9 kg | 0.47 | 28.8 kJ | 12.8 kJ | 20.8 MJ | 1.85 x 10^12 J | 41.6 W | 9.1 W | 5.20 kW | 231 GW | 0.84 kW | 37 GW |
| 50 K | Theva AP | 11.5 | 12.1 kg | 0.49 | 35.1 kJ | 15.6 kJ | 25.3 MJ | 2.25 x 10^12 J | 41.6 W | 9.9 W | 5.30 kW | 236 GW | 0.85 kW | 38 GW |
| 30 K | Faraday Factory | 3 | 3.2 kg | 0.44 | 22.8 kJ | 10.1 kJ | 16.4 MJ | 1.46 x 10^12 J | 41.6 W | 9.5 W | 6.25 kW | 278 GW | 1.04 kW | 46 GW |
| 30 K | Theva AP | 5.5 | 5.8 kg | 0.49 | 29.9 kJ | 13.3 kJ | 21.6 MJ | 1.92 x 10^12 J | 41.6 W | 10.3 W | 6.46 kW | 287 GW | 1.08 kW | 48 GW |
| 20 K | Faraday Factory | 2 | 2.1 kg | 0.46 | 21.9 kJ | 9.8 kJ | 15.8 MJ | 1.41 x 10^12 J | 41.6 W | 9.6 W | 7.59 kW | 337 GW | 1.54 kW | 69 GW |
| 20 K | Theva AP | 4 | 4.2 kg | 0.49 | 28.2 kJ | 12.5 kJ | 20.3 MJ | 1.81 x 10^12 J | 41.6 W | 10.4 W | 7.86 kW | 350 GW | 1.61 kW | 72 GW |

SIM for the tape's heat (each row run on its own tape, see item 1 of Part B for how); FORMULA for the rest. The heat columns on the right are for a day of seven with what stands, leads at a fifth, wall at 300 K. What stands does not depend on the tape: 41.6 W on a meter at nitrogen's level in every row, and behind the shield 5.8 W on a meter at 50 K, 6.8 W at 30 K and 7.1 W at 20 K at the winding's own temperature. The compressor power is by the book's rule (5 % of the ideal against a 400 K radiator) and by round 44's looked-up plants with the heat given up at 400 K. Watts of compressor for a watt: by the book's rule 94 at 70 K, 103 at 65 K, 140 at 50 K, 247 at 30 K and 380 at 20 K; by the plants 16, 20, 41 and 92 at 70, 50, 30 and 20 K.

These totals are large because of the standing heat. For comparison, the book's whole cold plant after the deployment is 156 GW by the book's rule. The stator's standing heat is not in it.

**The reading.** For the floor's winding, which carries a steady current, colder meant far less tape for about the same power (round 44 Part C). The stator is different.

- Its heat is the heat of an alternating current in a bar, and that does not fall much when the tape is cut to match. At 20 K the launch's heat is 0.56 of that at 70 K on the best tapes and 0.61 on Theva AP, and each watt of it costs 4.0 times as much to take out by the book's rule (5.7 times by the plants).
- Cutting the tape saves 20 kg on a meter of ring on the best tapes and 32 kg on Theva AP, against a casing of 12,000 kg on a meter. It costs 1.7 to 1.8 times the compressor power by the book's rule and 2.1 to 2.2 times by the plants.
- Keeping all the 70 K tape at 20 K takes the launch's heat far down (on the looked-up table, 30 tapes at 20 K: 0.23 of the heat at 70 K, the turn at 0.05 of its limit). The power is still 1.6 times (1.9 times), because the cold ends of the leads and the box are taken out at 20 K and the shield still takes the standing heat at 70 K. That case was not rerun on the measured tapes.

So nitrogen is the stator's cryogen, on either tape. Hydrogen would buy margin and a lighter winding. It would not buy power, and it would not make the ring lighter by anything that counts.

**Mass on each meter of ring.** The tape is as in the table. The cold jacket, the formers and the box are the same at every temperature and are NOT SIZED here. A shield of strips adds its own mass at 50 K and below; NOT SIZED. The cryogen in the loop is 50 kg of nitrogen or 4.3 kg of hydrogen for 0.060 m2 [ASSUMED].

### 3. What "all the way around the ring" asks of a factory

FORMULA Q1 to Q3 and Q9. Log: `partC34_loop_fill.txt`.

**What is where.** The stator is on the casing, all around the ring, 44,473 km. It is two bands of coils, one on each side of the sled, each 2 m high. Its cryogen goes round in a closed loop through the cold plant of each site, one every 500 m, 88,946 sites. Nothing is used up. So a factory has to supply two things only: the first fill, and what leaks.

**The one setting.** The mass of the fill is the liquid's density times the cross-section of liquid in the stator's cold box times the ring's length. The book gives no cross-section. Chapter 9 says only that the coils "are housed in tubing that circulates liquid nitrogen at 70 K and 0.4 atm". The stator's helper sets it in `runs/round48_logs/stator_key.json`, and the tool reads it from there: 0.06 m2 for both sides together. That is a cold jacket that follows each side's winding, 6 m of developed length and 10 mm deep inside, half of it cryogen [ASSUMED by the stator's helper]. Every mass below goes in proportion to that setting, so the table also gives the fill for each 100 cm2. For scale, the 1 km superconducting cable at Essen holds 3,000 liters of nitrogen in its circuit, which is 30 cm2 [G9].

**The fill.** Liquid under 0.3 MPa, densities from NIST [G1, G2].

| Cryogen | Density | On each meter of ring | At a site of 500 m | Around the ring | For each 100 cm2 of channel, around the ring |
|---|---|---|---|---|---|
| Nitrogen at 70 K | 839.1 kg/m3 | 50.3 kg | 25.2 t | 2,239,000 t | 373,000 t |
| Nitrogen at 65 K | 860.1 kg/m3 | 51.6 kg | 25.8 t | 2,295,000 t | 383,000 t |
| Hydrogen at 20 K | 71.4 kg/m3 | 4.28 kg | 2.14 t | 190,600 t | 31,800 t |

FORMULA on an ASSUMED cross-section. For scale: the LHC holds 136 t of helium for its 26.7 km, 5.1 kg on each meter [G7]. The stator's own tape is 31.7 kg on each meter of ring at 70 K and 3.7 kg at 20 K, on the Theva AP tape (the stator helper's key). The casing is 12,000 kg on each meter of ring.

**The first fill.** Nitrogen cannot be made on the ring. It is separated from air on the ground and brought up the anchor lines as liquid: 2,239,000 t, which is 22,400 loads of the 100 t that a trolley line is sized for (Table 11.2). Hydrogen is made on the ring from water.

| For the hydrogen fill | Amount |
|---|---|
| Hydrogen | 190,600 t |
| Water, by the chemistry | 1,703,000 t (17,000 trolley loads) |
| Water, as electrolysis plants use it | 2,726,000 t (27,300 trolley loads) |
| Oxygen that comes with it | 1,512,000 t |
| Electricity to split, at 55 kWh/kg | 10.48 TWh |
| Electricity to liquefy, at 11.5 kWh/kg (plants as built) | 2.19 TWh |
| The same at 6.5 kWh/kg (a design study) | 1.24 TWh |
| Together | 12.67 TWh: 528 days at 1 GW, 53 days at 10 GW, or 14.1 hours of the ring's 900 GW of surplus |

FORMULA on round 45's looked-up figures [K10 to K13].

So by what has to come up the anchor lines, the two loops ask about the same: the water for the hydrogen is 0.76 of the nitrogen's mass by the chemistry and 1.22 of it as plants use water. The hydrogen loop asks for power as well, and the power is small.

When: once, before the first launch. The stator has to be cooled down as well as filled. The heat taken out of its metal in that cool-down is the plants' work, and it uses up no cryogen. The book gives no figure for what the anchor lines lift in a day [NOT FOUND], so the time the first fill takes is not worked out.

**The make-up for leakage in a year.** Looked up: the LHC, 26.7 km of helium at 1.9 K, lost 30% of its 136 t in 2010, 25% in 2011, and 16% in 2012 after a campaign to find its leaks [G7]. CERN's later figure of 10% a year was seen only in a search result [UNVERIFIED, G8]. That is helium, which leaks more easily than any other gas, and part of it was lost in operation and not through leaks. A figure for a long nitrogen or hydrogen loop was NOT FOUND. Three sources that look as if they answer it do not:

- The Essen cable boils 68 kg of nitrogen an hour away on purpose, as its way of cooling [G9]. It is an open plant.
- The St. Petersburg line, a closed nitrogen loop of 5 km, gives no inventory and no make-up in the slides opened [G10].
- NASA's launch sites lost about half of the hydrogen they bought, to boil-off, chill-down and venting, not to leaks [G11]. Hydrogen fueling stations lose 2 to 15% of what is delivered, to the same causes [G21].

So the leak is carried as a share of the fill in a year, for a range.

| Share of the fill lost in a year | Nitrogen, t a year | Nitrogen, t a day | Trolley loads a day | Hydrogen, t a year | Hydrogen, t a day | Water for it, t a day | Trolley loads a day | Power to make it, as a mean |
|---|---|---|---|---|---|---|---|---|
| 30% (the LHC in 2010) | 672,000 | 1,839 | 18.4 | 57,200 | 157 | 2,239 | 22.4 | 434 MW |
| 25% (the LHC in 2011) | 560,000 | 1,533 | 15.3 | 47,600 | 130 | 1,866 | 18.7 | 361 MW |
| 16% (the LHC in 2012) | 358,000 | 981 | 9.8 | 30,500 | 83 | 1,194 | 11.9 | 231 MW |
| 10% [ASSUMED] | 224,000 | 613 | 6.1 | 19,100 | 52 | 746 | 7.5 | 145 MW |
| 1% [ASSUMED] | 22,400 | 61 | 0.6 | 1,910 | 5.2 | 75 | 0.7 | 14.5 MW |

FORMULA Q2. Water as plants use it, 14.3 kg for a kilogram of hydrogen. On the ring every leak is a loss to space, and nothing leaks in, whatever the loop's pressure.

**The fill as a store of heat.** The book says that a design launch leaves 64 MJ in the stator's tape at each site, and 97 MJ with the braking. It also says that "how far the nitrogen warms while that heat waits to be removed has not been worked out" (Chapter 14, Section 14.5). With a fill it can be. Liquid nitrogen takes 2.01 kJ/kg for each kelvin near 70 K, and liquid hydrogen 9.48 kJ/kg near 20 K [G1, G2]. For each cubic meter and kelvin that is 1.69 MJ for nitrogen and 0.68 MJ for hydrogen.

The heat of a launch in this table is the stator helper's, from `stator_key.json`, and no longer a stand-in. It is a run in time of each turn as a bundle of tapes, on the Theva AP tape, for the mixed arrangement's sled. It gives 33.2 MJ at a site as a mean for the design launch with its braking at 70 K, 77.5 MJ at the worst site, and 20.3 MJ as a mean at 20 K.

| Cryogen | Fill at a site | Heat for each kelvin | Heat of one launch with its braking (stator on the Theva AP tape) | Warms by | Room before its limit | Launches that fit in the room | At the worst site (77.5 MJ) |
|---|---|---|---|---|---|---|---|
| Nitrogen at 70 K | 25.2 t | 50.7 MJ | 33.2 MJ | 0.65 K | 357 MJ, to 77 K | 10.8 | 1.5 K, 4.6 launches |
| Nitrogen at 65 K | 25.8 t | 51.6 MJ | 33.2 MJ | 0.64 K | 624 MJ, to 77 K | 18.8 | 1.5 K, 8.1 launches |
| Hydrogen at 20 K | 2.14 t | 20.3 MJ | 20.3 MJ | 0.97 K | 93 MJ, to 24 K (it boils at 24.6 K under 0.3 MPa) | 4.6 | Not given at 20 K |

FORMULA Q3 on the ASSUMED cross-section and the stator helper's heat. The heat that the tape, the formers and the cold box take up themselves is left out, so the true warming is less. So the fill is the buffer that lets a plant work at its mean load. Liter for liter nitrogen is 2.5 times the buffer that hydrogen is, with nearly twice the room in kelvin. With the stator helper's heat, which is a third of the book's, one launch warms the nitrogen by two thirds of a kelvin.

**Do the factories keep up?** By power, yes, by a wide margin, for either cryogen. The hydrogen fill is 14 hours of the ring's surplus, and the make-up at a tenth of the fill a year is 145 MW. What is scarce is the lift. The first fill is 22,000 trolley loads for nitrogen, and 17,000 to 27,000 for the water of the hydrogen. The make-up at a tenth of the fill is 6 to 8 loads a day for either. There is one more difference. Nitrogen comes up as a finished liquid, at any anchor line around the ring. Hydrogen is made where a factory stands, and one factory at the loading place would have to send its make-up up to 22,200 km each way through the loop itself. How the liquid is moved along the loop was NOT RUN.

### 4. Hydrogen in a loop of this length: the metals and the joints

Looked up, not worked out. Sources G14 to G17.

**The metals.** The metals used for liquid hydrogen are the austenitic stainless steels of the 300 series (304, 304L, 316, 316L) and aluminum alloys. Sandia's summary for liquid hydrogen [G14]: the 300 series has "high toughness, high ductility, good performance in H2"; aluminum alloys have "low sensitivity to hydrogen" and no temperature at which they turn brittle; the ferritic and martensitic nickel steels (3.5, 5 and 9% nickel) are not used below 76 K. For hydrogen service "high toughness must extend down to 20K".

**Cold hydrogen against hydrogen gas.** Embrittlement needs hydrogen to split on the metal's surface, dissolve in the metal and move to where the stress is [G14]. Cold slows that movement. Sandia: "Cryogenic temperatures greatly limit hydrogen diffusion", and "Ductility loss due to external gaseous H2 appears to diminish at <100 K". For 304 and 304L the loss of ductility in hydrogen gas is largest between 150 and 230 K and negligible below 100 K. In fatigue at 10 cycles a second, hydrogen shortened the life of 304L at 293 K and at 190 K and had no measured effect at 20 K.

So the worst place in a hydrogen loop is not the 20 K pipe. It is every part that sits between about 150 K and room temperature with hydrogen in it: the warm ends of transfer lines, vents, relief valves, compressors, the fittings of a bladder, and the whole loop each time it is warmed up.

**Hydrogen that is already in the metal still counts at 20 K.** 304L charged with hydrogen beforehand had a lower reduction of area at every temperature down to 20 K [G14]. A 316 steel made for hydrogen tanks, tested in 2026, lost about 10% of its strength and 40 to 50% of its ductility at 20 K when it was charged, and kept a reduction of area of about 30% [G17]. Charging beforehand stands in for decades of exposure. A loop that is to last a century is that case.

**Which steel, and its welds.** 316 resists hydrogen better than most other austenitic steels, and better still with nickel at the high end of its range [G15]. Strain-made martensite is where the weakness is, and nickel suppresses it. Electron beam and gas tungsten arc welds in 316 "were found to be unaffected by high-pressure hydrogen gas in tension". Welded 316L disks with 8.5% ferrite burst at 15 to 20% lower pressure in hydrogen than in helium [G15]. So welds are held to low ferrite.

**Aluminum.** In dry hydrogen gas aluminum alloys "appear to have good resistance to hydrogen-assisted fracture", from short tests. Their oxide skin keeps hydrogen out. In wet hydrogen the high-strength alloys are degraded [G16]. Sandia also says that the effects of hydrogen on aluminum "are not well understood". A loop of dry hydrogen in a vacuum is the good case. No section for the 6000 series was found.

**What is not known.** Sandia calls slow fracture testing at low temperature a "notable gap in literature" [G14]. That is the test that would stand for a loop under steady pressure for decades. NOT KNOWN.

**Joints.** A looked-up leak figure for welded against flanged or bayonet joints in hydrogen was NOT FOUND. The LHC's loss fell from 25% to 16% in the year its leaks were hunted [G7]. That says that joints and valves, not walls, are where a long loop loses its gas. A loop around the ring has a plant, with its valves and pumps, every 500 m.

**My reading.** Hydrogen in a loop around the ring is not ruled out by the metals: 316L with high nickel and low-ferrite welds, or aluminum, both dry. It is a loop of 88,946 plants with joints in each, on a gas for which the long-time test has not been done, and which has to be made on the ring. Nitrogen has none of those questions.

---

### 5. The stator and the motor's field coils on the measured tapes

Log: `partC12_tapes.txt`. This item is the full table behind the answers of Part B item 5 and Part C, which are already on these tapes. It has every tape that was sized side by side, the check of the repository's own tape file, and the sled's field coils. Paul's ruling is the Theva AP tape. Every winding is sized on it from the complete measured dataset, and on the best measured tape for that winding at its own temperature, field and angle.

**Where the tapes come from.** The tool reads no dataset itself. It asks the shared module `tools/tapes_measured.py`, which holds the Robinson Research Institute's database [S16]: one measured sample of each tape, with its critical current against temperature, field and the field's angle. Three samples are used below: Theva Pro-Line Advanced Pinning (TPL4622-AP, sample THV202, 12.5 K to 85 K, 0 to 8 T) [S17]; Shanghai Creative Superconductor Technologies SCST-W12 (sample SCS005, 20 K to 80 K) [S18]; Faraday Factory Japan YBCO (sample FDY003, 20 K to 85 K) [S19]. Every field the stator and the field coils need is under 1 T, far inside what was measured. No figure in this item is beyond the data.

**Which figures are on which tape.** Part B item 1's runs are on a looked-up table of one of the same database's samples, the Fujikura FESC tape [S4], with the field through the tape's face only. This item, Part B item 5 and Part C are on the measured tapes with the whole field and its angle. The two are set side by side in the first table.

#### 1. The field at the stator's tape, and its angle

In the active side at full current the worst tape of a turn sits at the bar's edge. There the bar's own field goes straight through the tapes' faces: 0.25 T with 30 tapes in the turn, more in a thinner bar. For the measured tapes each element of the bar takes the tape's current at the size of the whole field there and at its angle from the tape's normal. The lower of the two sides of the normal is taken, because the field alternates and the Theva tapes are grown tilted. So the full dataset is used, and Part B's assumption that a field along the faces does nothing is not needed here.

#### 2. The stator on each tape

The tapes in a turn are set by the repository's rule for the stator: the worst tape of the turn at half of its limit in the field it sits in (S6). The heat is the bundle's run on that tape (SIM, critical state) for the design launch and its braking. The other heat of a launch (0.30 x 10^12 J: eddy currents, the bearing's magnets, the foils) is added the same in every row.

| Stator at | Tape | Tapes in a turn | Tape on each meter of ring | Worst tape's share | Turn's share | Turn reaches its limit at | Launch, each meter | Launch and braking, each meter | Each site, launch | Each site, both | Around the ring, both |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 70 K | **Theva AP** | 34 | 35.9 kg | 0.49 | 0.43 | 77.2 K | 45.9 kJ | 66.3 kJ | 23.0 MJ | 33.2 MJ | 2.95 x 10^12 J |
| 70 K | Theva AP, the ruled stator's 30 tapes kept | 30 | 31.7 kg | 0.57 | 0.49 | 76.0 K | 50.7 kJ | 73.3 kJ | 25.4 MJ | 36.6 MJ | 3.26 x 10^12 J |
| 70 K | Fujikura FESC, full angle data | 31.5 | 33.3 kg | 0.49 | 0.41 | 78.6 K | 42.3 kJ | 61.1 kJ | 21.1 MJ | 30.5 MJ | 2.72 x 10^12 J |
| 70 K | Fujikura FESC as Parts B and C have it (field through the face only) | 30 | 31.7 kg | 0.50 | 0.36 | 81.5 K | 39.4 kJ | 57.0 kJ | 19.7 MJ | 28.5 MJ | 2.53 x 10^12 J |
| 70 K | SCST-W12, the best measured | 21 | 22.2 kg | 0.49 | 0.41 | 78.5 K | 39.5 kJ | 57.0 kJ | 19.7 MJ | 28.5 MJ | 2.54 x 10^12 J |
| 65 K | **Theva AP** | 23.5 | 24.8 kg | 0.50 | 0.43 | 73.7 K | 41.4 kJ | 59.8 kJ | 20.7 MJ | 29.9 MJ | 2.66 x 10^12 J |
| 65 K | SCST-W12, the best measured | 15 | 15.8 kg | 0.49 | 0.42 | 75.0 K | 37.5 kJ | 54.2 kJ | 18.8 MJ | 27.1 MJ | 2.41 x 10^12 J |
| 50 K | **Theva AP** | 11.5 | 12.1 kg | 0.49 | 0.42 | 65.9 K | 35.1 kJ | 50.7 kJ | 17.5 MJ | 25.3 MJ | 2.25 x 10^12 J |
| 50 K | Faraday Factory YBCO, the best measured | 6.5 | 6.9 kg | 0.47 | 0.38 | 64.6 K | 28.8 kJ | 41.5 kJ | 14.4 MJ | 20.8 MJ | 1.85 x 10^12 J |
| 30 K | **Theva AP** | 5.5 | 5.8 kg | 0.49 | 0.43 | 51.9 K | 29.9 kJ | 43.2 kJ | 15.0 MJ | 21.6 MJ | 1.92 x 10^12 J |
| 30 K | Faraday Factory YBCO, the best measured | 3 | 3.2 kg | 0.44 | 0.36 | 52.7 K | 22.8 kJ | 32.9 kJ | 11.4 MJ | 16.4 MJ | 1.46 x 10^12 J |
| 20 K | **Theva AP** | 4 | 4.2 kg | 0.49 | 0.44 | 43.9 K | 28.2 kJ | 40.7 kJ | 14.1 MJ | 20.3 MJ | 1.81 x 10^12 J |
| 20 K | Faraday Factory YBCO, the best measured | 2 | 2.1 kg | 0.46 | 0.39 | 44.5 K | 21.9 kJ | 31.7 kJ | 11.0 MJ | 15.8 MJ | 1.41 x 10^12 J |

SIM for the shares and the heat. "Best measured" is, of Theva AP and the module's first-ranked tapes at that temperature and 0.25 T (ranked with the field across the tape, and by the lowest over all angles), the one that needs the fewest tapes in a turn. "Reaches its limit at" is read at the temperatures the database measured at, on a straight line of the logarithm of the limit between two of them. The tape counts are to half a tape; a real turn has a whole number.

**What the table says.**

- **On the Theva AP tape at 70 K the stator needs 34 tapes in a turn, not 30.** That is 35.9 kg of tape on each meter of ring in place of 31.7 kg. With the ruled stator's 30 tapes the worst tape works at 0.57 of its limit. The cause is not the tape: see item 3. It is the bar's own field, 0.25 T at the edge, which rounds 11 to 13 did not count.
- **The heat on Theva AP at 70 K is 33.2 MJ for each site** for the design launch with its braking, against 28.5 MJ on SCST-W12 and on the looked-up Fujikura table. Seven a day are 232 MJ, 2.7 kW a site as a steady load. That is still a third of `lsm_simulation.py`'s 81.7 MJ, and it changes none of Part C's answers: the standing heat is nearly eight times the launches' heat.
- **Theva AP is not the best tape for the stator at any temperature.** At 65 K and 70 K the SCST-W12 sample does the same job with 0.62 of the tape and about 0.88 of the heat. At 50 K and below the Faraday Factory sample does it with about half the tape and about 0.8 of the heat. The stator's tape works at a quarter of a tesla, where the tapes that carry most with little field win. Theva AP is 14 kg more tape on a meter of ring than SCST-W12 at 70 K, against a casing of 12,000 kg on a meter. On the Theva AP tape the stator works; another tape would save a third of the tape.
- **Nitrogen still suffices.** On Theva AP at 70 K with 34 tapes the turn reaches its limit at 77.2 K, 7 K above where it works. At 65 K with the same rule it needs 23.5 tapes and has 9 K. That is less room than Part C item 1 had on the looked-up table (11.5 K), because the full angle data lowers the tape's current where the field is not straight through its face.
- **Colder does not pay, on any tape.** From 70 K to 20 K on Theva AP the tape falls from 35.9 kg to 4.2 kg on a meter. The launch's heat falls only from 33.2 MJ to 20.3 MJ a site, and each watt costs four to six times as much to take out. Part C item 2's reading stands.

#### 3. Is the repository's own 70 K Theva file the same sample as the database's?

Yes. `data/THEVA_Robinson_70K_angle_dependence.csv`, which the ruled stator's table was built on, against the module's Theva AP sample at 70 K, in A for a centimeter of width:

| Field | File, field across the tape | Module | File, lowest over the angles | Module |
|---|---|---|---|---|
| 0 T | 743.2 | 746.0 | 742.7 | 742.7 |
| 0.1 T | 570.4 | 570.4 | 553.5 | 553.5 |
| 0.2 T | 466.6 | 466.6 | 449.8 | 449.8 |
| 0.5 T | 339.0 | 339.0 | 324.3 | 324.3 |
| 1 T | 263.4 | 263.4 | 245.7 | 245.7 |
| 3 T | 159.6 | 159.6 | 129.7 | 129.7 |

The two agree to four figures everywhere but at no field, where they differ by 0.4 %. So the ruled stator already stands on the Theva AP tape, and nothing changes on that account. What changes the tape count from 30 to 34 is the field the tape is sized in. Rounds 11 to 13 took the winding's own field as an even sheet, 0.032 T at a tape's edge, with the sled's field on top. A bar of 30 tapes carrying 2,088 A makes 0.25 T at its own edge.

#### 4. The motor's field coils on the sled

FORMULA (S16); no tool sizes them. Each pole is 13 nested loops with 147,144 ampere-turns for 0.10 T at the stator, and there are 285,744 ampere-meters of conductor on each meter of sled on each side (round 12's model). A loop is taken as a pack one 12 mm tape wide [ASSUMED]; its own field at its faces is then 0.59 T. Each tape is at half of its limit at that field, with the lowest current over all angles, because the field's angle at the coil's tape is not worked out. The coils carry direct current, so their own current leaves no heat in the tape.

| Field coils at | Tape | Critical current at 0.59 T, lowest over the angles | Current in a 12 mm tape | Tapes in a loop | Tape on each meter of sled |
|---|---|---|---|---|---|
| 77.5 K | **Theva AP** | 114 A/cm | 68 A | 165 | 71.3 kg |
| 77.5 K | SCST-W12, the best measured | 203 A/cm | 122 A | 93 | 40.1 kg |
| 70 K | **Theva AP** | 304 A/cm | 182 A | 62 | 26.8 kg |
| 70 K | SCST-W12, the best measured | 479 A/cm | 287 A | 39 | 17.0 kg |
| 65 K | **Theva AP** | 468 A/cm | 281 A | 40 | 17.4 kg |
| 65 K | SCST-W12, the best measured | 712 A/cm | 427 A | 27 | 11.4 kg |
| 50 K | **Theva AP** | 1,088 A/cm | 653 A | 17 | 7.5 kg |
| 50 K | Faraday Factory YBCO, the best measured | 1,998 A/cm | 1,199 A | 9 | 4.1 kg |
| 30 K | **Theva AP** | 2,406 A/cm | 1,443 A | 8 | 3.4 kg |
| 30 K | Faraday Factory YBCO, the best measured | 5,037 A/cm | 3,022 A | 4 | 1.6 kg |
| 20 K | **Theva AP** | 3,407 A/cm | 2,044 A | 5.5 | 2.4 kg |
| 20 K | Faraday Factory YBCO, the best measured | 7,456 A/cm | 4,473 A | 2.5 | 1.1 kg |

The tape is for both sides of the sled together. For scale, the book's sled has 30 kg on each meter for its field coils with their formers, at 77 K.

**What it says.** At the book's 77 K the field coils on the Theva AP tape need 71 kg of tape on each meter of sled, more than twice the 30 kg the book has for the coils and their formers together. At 70 K they need 27 kg and at 65 K 17 kg. At 20 K, on the hydrogen that the bearing's magnets on the same sled already have, they need 2.4 kg. So the field coils belong on the sled's hydrogen, or at least on nitrogen pumped down to 65 K. They are 54 to 69 kg lighter on each meter of sled for it, which is 540 to 690 t on the whole sled. This rests on the ASSUMED pack and on the lowest current over all angles; a winding laid so that its own field lies along the tapes' faces would need less.

## Part D. The coils at the loading place

### 1. The floor on nitrogen and on hydrogen, on measured tapes

FORMULA Q7 and Q15 on round 44's `floor()` and its looked-up figures, with the tapes of `tools/tapes_measured.py`. No run in time. Log: `partD12_loading_place.txt`.

**What is where, and what pushes on what.** On the casing, at the loading place only: superconducting coils in the floor, 10,880 m long, 8 m wide, a pole every 2 m, their current held by a supply. On the sled: magnets that face the floor. The floor's coils push outward on those magnets, away from the Earth, and carry the sled's weight from rest to 120 m/s. By then the ladders in the two walls have taken the weight over. The push's reaction presses the floor's winding toward the Earth, onto the casing's deck, through posts. The heavy floor lies under the spacecraft's 240 m and the 880 m it runs before the hand-over, 1,120 m in all. The light floor lies under the other 9,760 m of sled. The weight on the floor is 206 kN on each meter under the spacecraft and 3.04 kN on each meter under the rest.

**The check: round 44's row.** With the repository's 70 K file (`Tape42(70, 'ap')`) the tool still gives 168 and 10.5 kg on each meter, 290 t, and 178 kW by Part E's own count. That file is the same sample as the database's Theva AP dataset (sample THV202, measured April and May 2024). At each field it holds the lower of two values, the one with the field across the tape and the one with the field along it, and it agrees with the database to the digit. It does not hold the lowest value over all angles. The Theva tape is grown with its crystal tilted, so its lowest value lies near 30 degrees from across. At the floor's 0.67 T the file has 368 A for 12 mm, and the sample has 367 A across, 382 A along and 347 A at its lowest angle. So round 44's row is 6% light against the safe figure.

**The field at the tape, and its direction, as round 44's floor has them.** Round 44 sizes each winding at the largest field anywhere in it. That is the winding's own field with the field of the sled's magnets on top, added as magnitudes. It gives the tape a field and no direction. Under the spacecraft the winding's own field is 0.40 T and the sled's magnets add 0.20 T: 0.60 T, and 0.67 T with the 1.25 in hand on the pull. Under the rest of the sled it is 0.08 T. The winding's own largest field is at the edge of the coil side, and there it points straight through the coil side's thickness. For tapes that lie flat in the coil side [ASSUMED; round 44 does not say which way the tape lies], that is the field across the tape, 0 degrees in the database's convention. If all of the sled's 0.20 T lay along the tape, the field would stand 26 degrees from across. The Theva tape's lowest value is near 30 degrees. So the lowest value over all angles is the safe figure, and it is the one I carry. The across and the along values are given beside it.

**Which tape is best at the floor's field.** Lowest over the angles, in A for each centimeter of width, measured on one sample of each [T1 to T8]:

| Temperature and field | Best | Second | Third | Fourth | Theva AP |
|---|---|---|---|---|---|
| 70 K, 0.67 T | Shanghai Creative SCST-W12, 445 | Fujikura FYSC, 405 | Faraday Factory Japan YBCO, 365 | Eastsuper MF, 309 | 290 |
| 65 K, 0.68 T | Shanghai Creative SCST-W12, 660 | Faraday Factory Japan YBCO, 636 | Fujikura FYSC, 585 | Eastsuper MF, 488 | 446 |
| 30 K, 0.69 T | Faraday Factory Japan YBCO, 4,757 | Eastsuper MF, 3,607 | Shanghai Creative SCST-W12, 2,835 | SuperPower HM, 2,805 | 2,302 |
| 20 K, 0.70 T | Faraday Factory Japan YBCO, 7,103 | Eastsuper MF, 5,380 | SuperPower HM, 4,461 | Shanghai Creative SCST-W12, 3,855 | 3,280 |

The three best at each temperature were sized as whole floors and the lightest carried. At 70 K that is the SCST-W12 tape (sample SCS005; 193 t against 205 t and 224 t). At 65 K it is the Faraday Factory tape (sample FDY003; 132.5 t against 134.8 t for SCST-W12, so the two are level). At 30 K and 20 K it is the Faraday Factory tape by a wide margin. The light floor lies in 0.08 T, and the same tape is the best there as well. So the best tape at 20 K is not the best at 70 K, as the brief expected. The Theva AP tape carries 0.65 of the best at 70 K and 0.46 of the best at 20 K.

Each of these is one sample. The tape helper's note is that the Faraday Factory sample is exceptional: another Faraday Factory tape in the literature carries about a third as much at 20 K. So "best" means the best sample that has been measured, and a tape bought under that name may carry less.

**The floor on each tape.** Each winding is sized as round 44 sizes it: for 1.25 times the load, at half of the tape's limit at the field it then lies in. The ampere-turns are the same on every tape and at every temperature, 366 kA-turns in a coil side under the spacecraft and 44 under the rest. The floor's mass is the tape with its formers and cold box, 2.3 times the tape, as round 44 counts it. Every row is measured on the sample, inside its data. The carried rows are in bold.

| Winding at | Tape | Direction of the field | Tape's limit at the heavy floor's field, A for 12 mm | Heavy floor | Light floor | Tape in the heavy floor | Tape in the light floor | Whole floor | Its tape |
|---|---|---|---|---|---|---|---|---|---|
| 70 K, nitrogen | The repository's 70 K file (round 44's row, the check) | Lower of across and along | 368 | 167.9 kg/m | 10.46 kg/m | 73.0 kg/m | 4.55 kg/m | 290 t | 126 t |
| **70 K, nitrogen** | **Theva AP** | **Lowest over the angles** | **348** | **177.7 kg/m** | **10.80 kg/m** | **77.2 kg/m** | **4.70 kg/m** | **304 t** | **132 t** |
| 70 K, nitrogen | Theva AP | Across the tape | 367 | 168.4 kg/m | 10.51 kg/m | 73.2 kg/m | 4.57 kg/m | 291 t | 127 t |
| 70 K, nitrogen | Theva AP | Along the tape | 382 | 161.7 kg/m | 9.83 kg/m | 70.3 kg/m | 4.28 kg/m | 277 t | 121 t |
| **70 K, nitrogen** | **Shanghai Creative SCST-W12** | **Lowest over the angles** | **531** | **116.1 kg/m** | **6.48 kg/m** | **50.5 kg/m** | **2.82 kg/m** | **193 t** | **84 t** |
| 70 K, nitrogen | Shanghai Creative SCST-W12 | Across the tape | 637 | 96.9 kg/m | 6.34 kg/m | 42.1 kg/m | 2.75 kg/m | 170 t | 74 t |
| 70 K, nitrogen | Shanghai Creative SCST-W12 | Along the tape | 550 | 112.1 kg/m | 6.44 kg/m | 48.7 kg/m | 2.80 kg/m | 189 t | 82 t |
| **65 K, nitrogen pumped down** | **Theva AP** | **Lowest over the angles** | **536** | **115.2 kg/m** | **7.48 kg/m** | **50.1 kg/m** | **3.25 kg/m** | **202 t** | **88 t** |
| 65 K, nitrogen pumped down | Theva AP | Across the tape | 561 | 109.9 kg/m | 7.30 kg/m | 47.8 kg/m | 3.17 kg/m | 194 t | 85 t |
| 65 K, nitrogen pumped down | Theva AP | Along the tape | 579 | 106.6 kg/m | 6.95 kg/m | 46.4 kg/m | 3.02 kg/m | 187 t | 81 t |
| **65 K, nitrogen pumped down** | **Faraday Factory Japan YBCO** | **Lowest over the angles** | **761** | **81.1 kg/m** | **4.27 kg/m** | **35.3 kg/m** | **1.86 kg/m** | **133 t** | **58 t** |
| 65 K, nitrogen pumped down | Faraday Factory Japan YBCO | Across the tape | 805 | 76.6 kg/m | 4.24 kg/m | 33.3 kg/m | 1.84 kg/m | 127 t | 55 t |
| 65 K, nitrogen pumped down | Faraday Factory Japan YBCO | Along the tape | 1,161 | 53.1 kg/m | 3.84 kg/m | 23.1 kg/m | 1.67 kg/m | 97 t | 42 t |
| **30 K, helium gas, nitrogen shield** | **Theva AP** | **Lowest over the angles** | **2,763** | **22.3 kg/m** | **1.89 kg/m** | **9.7 kg/m** | **0.82 kg/m** | **43.5 t** | **18.9 t** |
| 30 K, helium gas, nitrogen shield | Theva AP | Across the tape | 2,849 | 21.6 kg/m | 1.89 kg/m | 9.4 kg/m | 0.82 kg/m | 42.6 t | 18.5 t |
| 30 K, helium gas, nitrogen shield | Theva AP | Along the tape | 3,199 | 19.3 kg/m | 1.86 kg/m | 8.4 kg/m | 0.81 kg/m | 39.7 t | 17.3 t |
| **30 K, helium gas, nitrogen shield** | **Faraday Factory Japan YBCO** | **Lowest over the angles** | **5,701** | **10.8 kg/m** | **0.92 kg/m** | **4.7 kg/m** | **0.40 kg/m** | **21.1 t** | **9.2 t** |
| 30 K, helium gas, nitrogen shield | Faraday Factory Japan YBCO | Across the tape | 5,715 | 10.8 kg/m | 0.92 kg/m | 4.7 kg/m | 0.40 kg/m | 21.1 t | 9.2 t |
| 30 K, helium gas, nitrogen shield | Faraday Factory Japan YBCO | Along the tape | 7,903 | 7.8 kg/m | 0.91 kg/m | 3.4 kg/m | 0.40 kg/m | 17.6 t | 7.7 t |
| **20 K, hydrogen, nitrogen shield** | **Theva AP** | **Lowest over the angles** | **3,936** | **15.7 kg/m** | **1.47 kg/m** | **6.8 kg/m** | **0.64 kg/m** | **31.9 t** | **13.9 t** |
| 20 K, hydrogen, nitrogen shield | Theva AP | Across the tape | 4,029 | 15.3 kg/m | 1.46 kg/m | 6.7 kg/m | 0.64 kg/m | 31.4 t | 13.7 t |
| 20 K, hydrogen, nitrogen shield | Theva AP | Along the tape | 4,550 | 13.5 kg/m | 1.45 kg/m | 5.9 kg/m | 0.63 kg/m | 29.3 t | 12.8 t |
| **20 K, hydrogen, nitrogen shield** | **Faraday Factory Japan YBCO** | **Lowest over the angles** | **8,517** | **7.2 kg/m** | **0.68 kg/m** | **3.1 kg/m** | **0.30 kg/m** | **14.8 t** | **6.4 t** |
| 20 K, hydrogen, nitrogen shield | Faraday Factory Japan YBCO | Across the tape | 8,550 | 7.2 kg/m | 0.68 kg/m | 3.1 kg/m | 0.30 kg/m | 14.7 t | 6.4 t |
| 20 K, hydrogen, nitrogen shield | Faraday Factory Japan YBCO | Along the tape | 10,916 | 5.6 kg/m | 0.68 kg/m | 2.5 kg/m | 0.29 kg/m | 12.9 t | 5.6 t |

FORMULA on MEASURED tapes. The casing over the same 10.9 km is 130,560 t.

**The heat into the cold,** for the whole 10.9 km, on the carried rows, with the warm side at 300 K as round 44 has it. The cold box is 17.4 m2 on each meter (round 44 Part C's count). Insulation: 1.0 W/m2 to 70 K and 0.05 W/m2 from a 70 K shield to the winding [C3]. Posts of glass and epoxy for 1.25 times the weight at 275 MPa, 0.30 m long [ASSUMED in round 44]: 9.4 cm2 on each meter under the spacecraft. A pair of leads for each 25 m, each at 45 W for a kiloampere of one turn's current [C17]. Compressor power by the book's rule (5% of the ideal, radiators at 400 K) and by the plants' looked-up share of the ideal, with the heat given up at 400 K.

The heat does not rest on the tape, except through the leads. A tape that carries more has fewer turns with more current in each, and round 44's rule of a lead for each turn's current then lets in more heat. That is a choice, not a law. So the cold windings (30 K and 20 K) are given twice: with a lead for each turn as sized, and with the tape slit so that a turn carries what it carries in round 44's 70 K floor (164 A under the spacecraft, 320 A under the rest). The slit rows are the ones I carry.

| Winding at | Tape (lowest over the angles) | Current in a turn, heavy and light | Insulation | Posts | Leads | Heat taken out at 70 K (at 65 K in the 65 K rows) | Heat taken out at the winding's own temperature | Compressor, the book's rule | Compressor, the plants' figures |
|---|---|---|---|---|---|---|---|---|---|
| 70 K, nitrogen | The repository's 70 K file (the check) | 164 A, 320 A | 189 kW | 0.6 kW | 11.9 kW | 202 kW | | 19.0 MW | 3.17 MW |
| **70 K, nitrogen** | **Theva AP** | 155 A, 310 A | 189 kW | 0.6 kW | 11.5 kW | **201 kW** | | **19.0 MW** | **3.17 MW** |
| **70 K, nitrogen** | **Shanghai Creative SCST-W12** | 238 A, 516 A | 189 kW | 0.6 kW | 19.1 kW | **209 kW** | | **19.7 MW** | **3.28 MW** |
| **65 K, nitrogen pumped down** | **Theva AP** | 239 A, 447 A | 189 kW | 0.6 kW | 16.7 kW | **207 kW** | | **21.3 MW** | **3.55 MW** |
| **65 K, nitrogen pumped down** | **Faraday Factory Japan YBCO** | 340 A, 782 A | 189 kW | 0.6 kW | 28.8 kW | **219 kW** | | **22.6 MW** | **3.76 MW** |
| 30 K, helium gas, shield | Theva AP, a lead for each turn as sized | 1,235 A, 1,768 A | 199 kW | 0.6 kW | 67 kW | 257 kW | 9.5 kW | 26.6 MW | 4.43 MW |
| **30 K, helium gas, shield** | **Theva AP, slit** | 164 A, 320 A | 199 kW | 0.6 kW | 11.9 kW | **202 kW** | **9.5 kW** | **21.4 MW** | **3.56 MW** |
| 30 K, helium gas, shield | Faraday Factory Japan YBCO, as sized | 2,550 A, 3,620 A | 199 kW | 0.6 kW | 138 kW | 327 kW | 9.5 kW | 33.2 MW | 5.54 MW |
| **30 K, helium gas, shield** | **Faraday Factory Japan YBCO, slit** | 164 A, 320 A | 199 kW | 0.6 kW | 11.9 kW | **202 kW** | **9.5 kW** | **21.4 MW** | **3.56 MW** |
| 20 K, hydrogen, shield | Theva AP, a lead for each turn as sized | 1,760 A, 2,280 A | 199 kW | 0.7 kW | 87 kW | 277 kW | 9.5 kW | 29.8 MW | 5.23 MW |
| **20 K, hydrogen, shield** | **Theva AP, slit** | 164 A, 320 A | 199 kW | 0.7 kW | 11.9 kW | **202 kW** | **9.5 kW** | **22.7 MW** | **4.05 MW** |
| 20 K, hydrogen, shield | Faraday Factory Japan YBCO, as sized | 3,809 A, 4,892 A | 199 kW | 0.7 kW | 187 kW | 377 kW | 9.5 kW | 39.2 MW | 6.81 MW |
| **20 K, hydrogen, shield** | **Faraday Factory Japan YBCO, slit** | 164 A, 320 A | 199 kW | 0.7 kW | 11.9 kW | **202 kW** | **9.5 kW** | **22.7 MW** | **4.05 MW** |

FORMULA. The insulation column is the leak to the shield and from the shield to the winding together. At 65 K the plants' share of the ideal is taken as at 70 K [ASSUMED]. With no shield a 20 K winding takes the whole leak at 20 K, about 33 MW in place of 4 MW (first run of this part, on tape A; the leak does not rest on the tape). The leads are also needed only for the 18 seconds of a start. Leads that are disconnected between starts were NOT SIZED.

**Which is better, and by how much.** Carried rows: lowest over the angles, the cold windings slit.

| Winding at | Tape | Floor | Tape | Tape, as length of 12 mm tape | Compressor, the plants' figures | Compressor, the book's rule |
|---|---|---|---|---|---|---|
| 70 K, nitrogen | Theva AP | 304 t | 132 t | 16,100 km | 3.17 MW | 19.0 MW |
| 70 K, nitrogen | Shanghai Creative SCST-W12 (best at 70 K) | 193 t | 84 t | 10,300 km | 3.28 MW | 19.7 MW |
| 65 K, nitrogen pumped down | Theva AP | 202 t | 88 t | 10,700 km | 3.55 MW | 21.3 MW |
| 65 K, nitrogen pumped down | Faraday Factory Japan YBCO (best at 65 K) | 133 t | 58 t | 7,030 km | 3.76 MW | 22.6 MW |
| 30 K, helium gas, shield | Theva AP | 43.5 t | 18.9 t | 2,300 km | 3.56 MW | 21.4 MW |
| 30 K, helium gas, shield | Faraday Factory Japan YBCO (best at 30 K) | 21.1 t | 9.2 t | 1,120 km | 3.56 MW | 21.4 MW |
| 20 K, hydrogen, shield | Theva AP | 31.9 t | 13.9 t | 1,690 km | 4.05 MW | 22.7 MW |
| 20 K, hydrogen, shield | Faraday Factory Japan YBCO (best at 20 K) | 14.8 t | 6.4 t | 780 km | 4.05 MW | 22.7 MW |

| Hydrogen at 20 K against nitrogen at 70 K | Floor | Tape | Tape, as length | Compressor, plants | Compressor, the book's rule |
|---|---|---|---|---|---|
| On the Theva AP tape at both temperatures | 32 t in place of 304 t | 13.9 t in place of 132 t: 118 t less | 14,450 km less | 0.88 MW more | 3.7 MW more |
| On the best measured tape of each (Faraday Factory at 20 K, SCST-W12 at 70 K) | 15 t in place of 193 t | 6.4 t in place of 84 t: 78 t less | 9,470 km less | 0.77 MW more | 2.9 MW more |

The tape's length is at round 43's 8.2 g for a meter, the same for every tape [ASSUMED].

**The reading has not changed: hydrogen, at 20 K, behind a nitrogen shield.** On either tape the hydrogen floor saves about nine tenths of its tape for about a quarter more compressor power. The power that it adds is the 9.5 kW that reaches the winding through the shield, lifted from 20 K. The rest is the nitrogen shield's, which a nitrogen floor needs just the same. The cryogen counts for more than the maker: the Theva AP tape on hydrogen (13.9 t of tape) needs a sixth of the tape that the best measured tape needs on nitrogen at 70 K (84 t). Nitrogen pumped down to 65 K takes a third off the 70 K floor's tape and is still six times the hydrogen floor's. Helium gas at 30 K is close to hydrogen, 18.9 t of Theva AP tape against 13.9 t, with no hydrogen under the standing sled. All of these are nothing on the ring's scale: the casing over the same length is 130,560 t and a launch draws 416 GW. The tape is the cost that differs. The hydrogen is at the loading place anyway, for the sleds, and the floor is the one cold part on the casing that is short enough for a hydrogen loop to be a small thing.

What did change with the measured tapes is the size of the nitrogen floor. On the lowest angle of the Theva AP sample it is 304 t with 132 t of tape, where round 44's file gave 290 t and 126 t.

**What the launches add.** The floor's current is run up and down once for each start, and the sled's magnets cross it at under 120 m/s. The heat that leaves in the floor's tape was NOT RUN. Round 44 Part B has windings of this kind crossed at 30 km/s all around the ring, on its own tapes: 0.26 W on each meter at 70 K and 0.002 W at 20 K, as a mean of seven launches a day. So it is expected to be small beside the 18 W on each meter that leaks in.

**The cryogen that fills the floor.** The cold box's own cross-section of liquid is not designed. It does not rest on the tape. Bracketed [ASSUMED]:

| Cross-section of liquid | Volume in the 10.9 km | Nitrogen at 70 K | Hydrogen at 20 K |
|---|---|---|---|
| A tube like the Essen cable's, 30 cm2 | 33 m3 | 27 t | 2.3 t |
| A layer 10 mm deep over the 8 m, 800 cm2 | 870 m3 | 730 t | 62 t |

It goes round in a loop through the loading place's plant and is not used up. A hydrogen floor also has the shield's nitrogen. For scale, one extreme launch boils 1.2 t of hydrogen on the sled with no shield (Part E, round 50's magnets on the Theva AP tape).

### 2. The warm casing under the coils

FORMULA Q4 to Q6.

**Paul: "the cable radiates heat under the track."** The book (Chapter 14, Figure 14.1) has the cable at 345 K and the casing wall at 335 K on the first day of the deployment, and the cable at 261 K and the wall at 254 K at its end. The cable is inside the casing. It radiates to the inside of the wall, and the wall gives that heat to its own radiators through the warm loop. What the floor's cold box sees is the wall under it.

**How the leak goes with the warm wall's temperature.** Looked up, not assumed. The LHC's formula for its 30 layers of insulation has a radiation part that goes as the difference of the fourth powers of the two temperatures, and a conduction part that goes as their mean times their difference [G3]. Radiation is 84% of the leak from 300 K to 70 K, so the leak goes nearly as the fourth power of the warm wall's temperature. The posts go as the conductivity of glass and epoxy summed up to the wall's temperature [G5]. A lead goes as the root of the difference of the squares of its two end temperatures [G4].

| The wall under the floor | Temperature | Insulation, times its figure at 300 K | Posts | A lead with its warm end there |
|---|---|---|---|---|
| The cable on the first day | 345 K | 1.68 | 1.26 | 1.16 |
| The wall on the first day | 335 K | 1.51 | 1.20 | 1.12 |
| Round 44's figure | 300 K | 1.00 | 1.00 | 1.00 |
| The cable at the end of the deployment | 261 K | 0.60 | 0.79 | 0.86 |
| The wall at the end of the deployment | 254 K | 0.54 | 0.75 | 0.83 |

To a cold side at 70 K. The glass and epoxy fit stops at 300 K and is held at its 300 K value above that [ASSUMED]. In the floor's budget the leads' warm end is the supply, taken to stay at 300 K [ASSUMED].

**The floor's leak again,** on the Theva AP tape (lowest over the angles): on nitrogen at 70 K, and on hydrogen at 20 K behind its shield with the tape slit. The best tapes' floors differ from these through the leads only, by 8 kW at 70 K and by nothing at 20 K once slit. "Under only": the under face of the box and the posts see the wall, and the upper face and the sides stay at 300 K. "All around": every face sees that temperature. What the upper face really sees (the sled, the station, the Sun, the Earth) is NOT KNOWN from the book.

| The wall under the floor | Nitrogen floor at 70 K, Theva AP: under only | All around | Compressor, plants (under only) | Hydrogen floor at 20 K with shield, Theva AP: under only | All around | Compressor, plants (under only) |
|---|---|---|---|---|---|---|
| The cable on the first day, 345 K | 264 kW | 331 kW | 4.15 MW | 274 kW | 341 kW | 5.03 MW |
| The wall on the first day, 335 K | 248 kW | 298 kW | 3.90 MW | 258 kW | 308 kW | 4.78 MW |
| Round 44's figure, 300 K | 201 kW | 201 kW | 3.17 MW | 211 kW | 211 kW | 4.05 MW |
| The cable at the end of the deployment, 261 K | 165 kW | 126 kW | 2.59 MW | 175 kW | 135 kW | 3.47 MW |
| The wall at the end of the deployment, 254 K | 160 kW | 115 kW | 2.51 MW | 169 kW | 125 kW | 3.39 MW |

FORMULA. The hydrogen floor's heat at 20 K itself is 9.5 kW in every row, because the shield stands between the winding and the wall.

**So the casing does not load the floor's cold.** The wall of the first day would raise the floor's leak from 201 kW to 248 kW. But the 335 K belongs to the first days of the deployment, when nothing is launched. After the deployment the wall is at 254 K, colder than round 44's 300 K, and the leak is 160 kW. Launches warm the cable by about half a degree at fourteen a day (Chapter 7). The cable's heat goes to the warm loop before it reaches anything cold. A hydrogen winding behind its shield does not feel the wall at all.

The stator's cryostat is the other helper's. The three factors in the first table are what applies to it.

---

### 2b. The stator's cryostat with the wall at the book's temperatures

Log: `partD2_stator_leak.txt`. FORMULA S12 to S14.

#### 1. How the insulation's leak goes with the warm wall

This was looked up, not assumed [S5]. The LHC's formula for N foils between walls at T1 and T2 is

q = 3.741 x 10^-9 / (N + 1) x (T1^4 - T2^4) + 1.401 x 10^-4 / (N + 1) x (T1 + T2) / 2 x (T1 - T2), in W/m2.

For 30 foils from 300 K to 70 K it gives 1.17 W/m2, of which 0.97 is radiation. Round 44 carries the measured 1.0 W/m2 for that case. Here round 44's figure is kept and scaled by the formula's own ratio to 300 K. So the leak goes nearly as the fourth power of the wall's temperature.

#### 2. The stator at 70 K

A vacuum box around each side's winding, 3.2 m by 1.2 m outside [ASSUMED: the winding's own 3 m by 1 m and 0.1 m each way]. That is 17.6 m2 of wall on each meter of ring, all of it taken at the casing wall's temperature [ASSUMED: the box sits on the wall of the U, and its face toward the track sees the sled only while it passes]. The winding is at 70 K in nitrogen and needs no shield. The leads are rated for a fifth of the coil's current (Part B item 5 says why and what it rests on).

| The wall | Temperature | Leak over the leak at 300 K | Box | Straps | Leads | In all, each meter | Each site |
|---|---|---|---|---|---|---|---|
| The cable on the first day of the deployment | 345 K | 1.68 | 29.6 W | 0.03 W | 27.8 W | 57.5 W | 28.7 kW |
| The wall on the first day | 335 K | 1.51 | 26.5 W | 0.03 W | 27.0 W | 53.5 W | 26.8 kW |
| The cable at two and a half months | 310 K | 1.13 | 19.9 W | 0.02 W | 24.8 W | 44.7 W | 22.4 kW |
| Round 44's figure | 300 K | 1.00 | 17.6 W | 0.02 W | 24.0 W | 41.6 W | 20.8 kW |
| The cable at six months | 278 K | 0.76 | 13.3 W | 0.02 W | 22.1 W | 35.4 W | 17.7 kW |
| The cable at the end | 261 K | 0.60 | 10.6 W | 0.02 W | 20.6 W | 31.2 W | 15.6 kW |
| The wall at the end | 254 K | 0.54 | 9.6 W | 0.02 W | 20.0 W | 29.6 W | 14.8 kW |

All FORMULA on ASSUMED sizes. The straps are nothing: the motor's force is small beside the floor's.

**The reading.** The mass driver does not run during the deployment, so the stator need not be cold while the wall is at 335 K. If it is kept cold then, its box leaks 1.5 times what it does at 300 K. After the deployment the wall is at 254 K and the box leaks 0.54 times. So round 44's 300 K was on the high side for the years in which the mass driver works. Chapter 14 does not say what the wall settles at after the deployment, when the heat of the LIMs is gone. With sunlight and the Earth alone on the radiators of Table 14.3 it would be colder still. NOT WORKED OUT.

The leads' warm end is taken at the wall's temperature too [ASSUMED]. If the inverters sit warmer than the wall, the leads' figure stays near the 300 K row.

#### 3. The stator at 20 K inside a nitrogen shield, and with no shield

| The wall | Temperature | Into the shield at 70 K | Into the winding at 20 K | With no shield, at 20 K |
|---|---|---|---|---|
| The cable on the first day of the deployment | 345 K | 57.5 W | 7.1 W | 68.8 W |
| The wall on the first day | 335 K | 53.5 W | 7.1 W | 63.8 W |
| Round 44's figure | 300 K | 41.6 W | 7.1 W | 48.7 W |
| The cable at the end | 261 K | 31.2 W | 7.1 W | 35.8 W |
| The wall at the end | 254 K | 29.6 W | 7.1 W | 33.8 W |

Each for a meter of ring. Behind the shield the 20 K winding takes 7.1 W on each meter whatever the wall does: the box 0.88 W, the straps 0.002 W, and the cold ends of the leads 6.2 W. The shield takes what the 70 K winding took. The cold end of a lead from 77 K down to 20 K is worked by the same law as its warm end [S8]. A superconducting link there would bring less; a figure for it was NOT FOUND (round 44, C17).

A shield in the stator's face cannot be a sheet (Part B item 2). It would be strips 10 mm wide, cooled along their length. NOT DESIGNED.

#### 4. Around the ring

With the wall at 254 K, the stator at 70 K and the leads at a fifth: 29.6 W on each meter and 1.32 GW of heat around the ring. That is 124 GW of compressor power by the book's rule and 21 GW by round 44's looked-up plants. For comparison, the book's whole cold plant after the deployment draws 1.75 MW a site, 156 GW around the ring. The stator's standing heat is not in that figure.

### 3. The lift and the hand-over for the sled as a body

Tool: `tools/round48_loading_place.py` (parts LAD, CHK, RUN, D3). Logs: `runs/round48_logs/partD3_loading_place.txt`, `partD3_ladder.txt`, `partD3_checks.txt`; every run is kept in `partD3_runs.json`. Formulas: `runs/round48_logs/derivations_loading_place.md` (P1 to P9). Lookups: `runs/round48_logs/lookup_loading_place.md`.

Round 44 Part E ran the lift and the hand-over for one meter under the spacecraft, with nothing across the track. This item runs them for the whole sled, 10 km of it, toward and away from the floor and across the track together. "Toward the Earth" here is toward the casing and its floor, because the track is on the outside of the casing. "Across the track" is from one wall toward the other.

**What is where.** On the casing at the loading place: the two upright walls with their aluminum ladders, the floor between them with its superconducting coils (current held by its supply), and the motor's stators on both sides. On the sled: the split magnets on both faces of each wall, on carriers with a spring and a damper (round 45); small magnets underneath that face the floor; and the motor's field coils, which face sideways. The floor pushes the sled outward, away from the Earth. The ladders push the magnets back toward their middle line when the magnets are off it and the sled is moving. The motor pushes along the track, and each stator also pulls the sled toward its own wall.

**The short answer.**

1. **Toward and away from the floor, the hand-over holds with room to spare.** With round 45's ladder the magnets under the spacecraft ride 1.7 mm off the middle line when the ladders have all the weight, and the rest of the sled's ride 3.0 mm off. The ladders' push is greatest at 75 mm. The ladders warm by 2.3 K at the worst place (3.6 K in the hottest metal). Round 44 had 44 K.
2. **The lift is slow and does not bounce.** The standing ladders brake the magnets that move through them. The spacecraft's stretch is within 5 mm of the middle line 23 s after the floor's current starts up, and within 1 mm after 38 s. Round 44's bounce of 16 mm at the start does not happen.
3. **Across the track nothing holds the sled at the loading place but control.** The floor pushes every part of the sled off the middle, with a doubling time of 0.18 s. The ladders hold nothing across the track while the magnets are on their middle line. With no control the sled is at a wall 3.2 s after the floor's current starts up.
4. **The motor can hold it, but under the spacecraft only just, and only if the stators are on before the floor.** With no thrust the motor gives 9.6 kN across the track on each meter of sled. Under thrust, with a tenth of the thrust given up, it gives 3.6 kN. On its own meter that holds the spacecraft's stretch while it is less than 25 mm off the middle at rest, and less than 9.5 mm under thrust. A sled set down 20 mm off the middle is held, using all the motor has. A side push of 1 MN on the spacecraft for one second is held at rest (6.7 mm). The same push at 40 m/s puts the sled on a wall in 0.8 s.
5. **The ladders alone hold the spacecraft's stretch from 116 m/s. They do not hold the rest of the sled below 11.4 km/s.** The motor at its 60 degrees pulls each meter of sled off the middle with 2.5 kN/m. The bare sled's ladders hold with 0.5 kN/m. If the control stops after the hand-over, the rest of the sled runs off with a doubling time of 0.3 s.
6. **A sled 10 km long is not stiff, and it matters here.** The frame carries a load to its neighbors over 3 to 92 m, not over 10 km. So the spacecraft's stretch has to be held by the floor, the ladders and the motor that are under it.
7. **The empty sled is lost on the way back as it stands.** With the spacecraft gone, the heavy magnets sit on a light frame, and the damper between them has nothing to work against. The ladders feed their bounce, and they are lost at 174 m/s. With their current run down to a tenth the sled comes back, hands over and is set down. That remedy is not designed.

**Three things in the earlier rounds do not stand.**

- Round 44 Part E item 2: the sled "still settling" by 16 mm when the motors start, and the 44 K in the first second. Both come from reading the ladder's steady push for magnets that are in fact moving through it. With the ladder's currents in time the lift is a slow creep, and the heat of the whole lift and hand-over is 2.3 K.
- Round 43 Part W: the motor at 30 degrees. `lsm_simulation.py` runs its stator at 60 degrees while the thrust is the limit, and the book has 60 degrees (Chapter 10). At 60 degrees the motor's own pull off the middle is 2.52 kN/m for each meter of sled and not 7.55, and its most force across the track with no thrust is 9.62 kN on a meter and not 16.7.
- Round 43 Part W and round 44 Part E: "from about 100 m/s the ladders do it with no control". That was scaled for separate ladders turned sideways, which the mixed arrangement does not have. The bearing's own ladders hold across the track only by the square of the offset at which they carry the load. Under the spacecraft that is enough from 116 m/s. Along the rest of the sled it is a fifth of the motor's pull.

**The sled, the floor and the launch.** All SIM or the repository's own sizing.

| | Under the spacecraft | Along the rest of the sled |
|---|---|---|
| Length | 200 m, and 20 m of the same magnets beyond each end | 9,760 m |
| Mass on each meter | 26,436 kg (1,436 kg on the 20 m ends) | 386 kg |
| Magnets for the ladders | 1,068 kg/m, 1.383 MA-turns, 10.9 T | 29.5 kg/m, 0.095 MA-turns, 3.0 T |
| Magnets that face the floor | 12.9 kg/m, 369 kA-turns | 1.3 kg/m, 44 kA-turns |
| The floor's coils | 369 kA-turns in a coil side, 170 kg/m | 44 kA-turns, 10.5 kg/m |
| The floor holds the gap with, and pushes off the middle with | 0.379 MN/m for each meter | 5.5 kN/m for each meter |

Round 44 had 366 kA-turns and 168 kg/m under the spacecraft's stretch, and 44 kA-turns and 10.5 kg/m under the rest. The floor here is the same one, sized again by round 44's own tool for round 45's heavier magnets.

Sled 4,110 t, loaded 9,110 t. Launch 168.6 minutes, braking 76.1 minutes (SIM, `runs/round48_logs/md/v30000_m05000_s0386_x00252_b/launch.txt`). At the start the thrust is 83.29 MN and the sled gains 9.14 m/s each second. Round 44 read the book's heavier sled, 8.13 m/s each second. This sled passes 80 m/s after 8.7 s and 346 m, 100 m/s after 10.9 s and 542 m, 120 m/s after 13.1 s and 781 m, and 160 m/s after 17.5 s and 1,392 m.

**Which tape each figure is on.** No coil was sized again in this item, and no tape data was read.

- The sled's ladder magnets are on round 42's tape A at 20 K (its `SST_20`, a published tape, with the field across the tape), working at half of its limit. The sizing is round 42's, at round 45's margin of 1.5 under the spacecraft and 1.25 along the rest.
- The sled's magnets that face the floor are on the same tape A at 20 K, at half of its limit (round 44's `floor`).
- The floor's coils are on the casing's Advanced Pinning tape as measured at 70 K (round 40's `Tape('ap')`), at half of its limit, with round 43's 1.25 in hand. Their largest field is 0.6 T.

**If the tape were stronger or weaker.** The floor's ampere-turns are set by the weight and the gap, not by the tape. A stronger tape on the floor means fewer tapes and less than 170 kg on a meter. The push, the stiffness of 0.379 MN/m and everything in these runs stay as they are. On the sled, a stronger tape makes the ladder magnets lighter for about the same ampere-turns (round 45 has 394 kg/m with tape B against 907 with tape A, at round 42's rails). In these runs that would take about 2% off the mass under the spacecraft, and it would ease item 7: lighter magnets on the bare frame are less far from what the damper can hold. A weaker tape on the sled, or the same tape warmer, lowers the magnets' current. The ladders' push goes as its square, so the sled rides further off the middle line, the heat rises, and the hand-over moves to a higher speed and the floor grows (round 45 Part F has 13 to 121 km for a sled on nitrogen). None of this was run.

**The sled, stiff or bending.** The sled is run as a chain of 1,000 pieces of 10 m that bend against each other (SIM, P1 and P2). Each piece has its own place toward the floor, its own place across the track, its own magnets on their carriers and its own ladder current. Heave, pitch, sway and yaw are what the chain does as a whole. Bending is what it does besides. The sled's frame is 250 kg on each meter (`lsm_config.py`) of the repository's carbon fiber (112 GPa, 1,582 kg/m3, round 37). Half of it is taken to lie in four chords [ASSUMED], 1 m apart toward the floor and 8 m apart across the track [ASSUMED]. That gives E I = 2.22 x 10^9 N m2 toward the floor and 1.42 x 10^11 N m2 across the track.

A beam on a hold of stiffness k for each meter carries a load to its neighbors over about (4 E I / k)^(1/4) (FORMULA P2, round 37's V3):

| Direction and hold | Stiffness of the hold, N/m for each meter | Reach |
|---|---|---|
| Toward the floor, on the floor, under the spacecraft | 378,850 | 12.4 m |
| Toward the floor, on the floor, the rest | 5,539 | 35.6 m |
| Toward the floor, on the ladders at 120 m/s, under the spacecraft | 101,537,000 | 3.1 m |
| Toward the floor, on the ladders at 120 m/s, the rest | 1,020,000 | 9.7 m |
| Across the track, on the floor, under the spacecraft | 381,368 | 34.9 m |
| Across the track, on the floor, the rest | 8,057 | 91.6 m |

Every reach is far below the sled's 10 km and below the 240 m under the spacecraft. A sled taken as one stiff body would be wrong by a wide margin: its far ends would be counted as helping to hold the spacecraft, and they cannot. What the spacecraft's own body adds is NOT KNOWN (round 40 has it as a cylinder 6 to 8 m across). So the runs are made both ways: with the 240 m under the spacecraft as one stiff body, as rounds 44 and 45 took it, and with no stiffness from the spacecraft at all. Runs with the frame a tenth as stiff and ten times as stiff, and with pieces of 5 m, give the same figures as the run as designed (the table of runs below).

**The ladder used.** Round 45's corrected ladder: rails of twice the section (1,000 mm2 of aluminum each), glass walls, and a margin of 1.5 under the spacecraft. The forces are from round 45's ladder wave by wave (log `partD3_ladder.txt`, SIM), for each meter under the magnets and both walls:

| | Under the spacecraft | Along the rest |
|---|---|---|
| Full push for each meter off the middle line | 105 MN/m | 1.05 MN/m |
| Speed at which the ladder gives half of that | 22.1 m/s | 21.9 m/s |
| The ladder's own time (its currents build and die in this) | 28.8 ms | 29.1 ms |
| Hold across the track, magnets 2 mm off the middle line, at 100 m/s | 51 kN/m | 0.22 kN/m |
| Hottest metal over the mean of all the metal | 1.28 (rungs) | 1.61 (rungs) |

**The ladder's currents take time, and that changes two things.** Rounds 44 and 45 read the ladder's steady push at each speed and offset. In the lift and the hand-over the magnets move through the ladder while it stands or passes slowly. So this item gives the ladder's currents their own time (FORMULA P3: one circuit for each stretch of magnets, fitted to the wave-by-wave push to within 0.5% from 20 m/s up).

- **Standing magnets are braked.** Magnets that move through a standing ladder drive currents in it, as a transformer would. The ladder is then a damper of 2,724 kN s/m for each meter under the spacecraft (SIM, P4; 2,990 by the one circuit). That is 14 times what would stop a bounce on the floor's own spring.
- **Above 22 m/s the ladder feeds a bounce.** For magnets that bounce while they pass, the ladder is a spring and a damper, and the damper changes sign at 22 m/s. Wave by wave it is -321 kN s/m for each meter under the spacecraft at 40 m/s, -170 at 80 m/s, -87 at 120 m/s and -34 at 200 m/s (SIM, P4). The one circuit that the runs use has -376, -184, -93 and -36, so the runs are on the cautious side. This is the "negative damping" of bearings of this kind. That it exists for a guideway of shorted loops is in the literature [P1]; the figures here are this ladder's own. Round 45's dampers between the carriers and the frame are what answer it, as long as the frame is heavy.

**The checks of the stepper** (log `partD3_checks.txt`).

| Check | Result |
|---|---|
| A mass on a spring (one piece on a floor of one wave) | period 1.570796 s in the run, 1.570796 s by the formula; the swing unchanged after 20 s |
| The same piece let go 0.1 mm off the middle of the floor | runs off with a doubling time of 0.17357 s; 0.17329 s by ln 2 / sqrt(a k) |
| A free beam of 100 pieces started in its first bending shape | first free-free frequency 0.19906 Hz in the run, 0.19906 Hz by the formula (P2) |
| A straight chain set at a slope and left alone | no bending force: largest speed after 1 s is 2 x 10^-15 m/s |
| The ladder's circuit in time against the ladder wave by wave, magnets held 2 mm off | push within 0.5% at 20, 50, 100 and 200 m/s; drag within 0.4% at 50 m/s and above, 4.7% low at 20 m/s |
| Round 44's hand-over table: the body model held to one meter, nothing across the track, with round 44's ladder, floor, damper and launch | every figure of round 44's table again, to 0.005 mm: -15.55 mm at the start, -1.86 mm at 10 m/s, 1.40 mm and 50% at 100 m/s, 2.69 mm and 84.4 kN at 120 m/s |
| Half the time step (0.25 ms) | the same figures as the run as designed |

**The sequence, in the run as designed** (SIM). The spacecraft's stretch is stiff, the hand-over is from 80 to 120 m/s, and the control is on. The stators are switched on at -42 s and hold the sled across the track. The floor's current starts up at -40 s and takes 2 s. The thrust starts at 0 s.

| Time | Speed | Distance | Floor set to | Frame under the spacecraft | Its magnets | Rest of the sled, most | Ladders carry | Floor carries | Ladders' drag, whole sled | Heat into the ladders |
|---|---|---|---|---|---|---|---|---|---|---|
| -42 s | 0 | 0 | 0 | 62.2 mm (on its rests) | 62.3 mm | 62.5 mm | 0 | 0 | 0 | 0 |
| -39 s | 0 | 0 | half | 61.0 mm | 61.2 mm | 61.4 mm | -1% | 56% | 0 | 1 kW |
| -38 s | 0 | 0 | all | 58.6 mm | 58.9 mm | 59.0 mm | -11% | 112% | 0 | 114 kW |
| -35 s | 0 | 0 | all | 37.4 mm | 37.7 mm | 36.7 mm | -7% | 107% | 0 | 32 kW |
| -30 s | 0 | 0 | all | 20.4 mm | 20.6 mm | 19.8 mm | -4% | 104% | 0 | 6.5 kW |
| -20 s | 0 | 0 | all | 6.9 mm | 7.0 mm | 6.7 mm | -1% | 101% | 0 | 0.5 kW |
| 0 s | 0 | 0 | all | 0.84 mm | 0.95 mm | 1.09 mm | 0 | 100% | 0 | 0 |
| 0.6 s | 5 m/s | 1 m | all | 0.55 mm | 0.66 mm | 0.79 mm | 0 | 100% | 5.1 kN | 26 kW |
| 1.1 s | 10 m/s | 5 m | all | -0.07 mm | 0.04 mm | 0.14 mm | 0 | 100% | 0.1 kN | 0.8 kW |
| 4.4 s | 40 m/s | 85 m | all | -0.11 mm | 0.00 mm | 0.04 mm | 0 | 100% | 0 | 0 |
| 8.8 s | 80 m/s | 346 m | all | -0.12 mm | 0.00 mm | 0.03 mm | 0 | 100% | 0 | 0 |
| 9.9 s | 90 m/s | 439 m | 0.75 | 0.90 mm | 0.44 mm | 0.77 mm | 25% | 75% | 5.0 kN | 0.45 MW |
| 11.0 s | 100 m/s | 543 m | 0.50 | 1.92 mm | 0.88 mm | 1.53 mm | 50% | 50% | 17.9 kN | 1.8 MW |
| 12.1 s | 110 m/s | 658 m | 0.25 | 2.95 mm | 1.31 mm | 2.29 mm | 75% | 25% | 36.5 kN | 4.0 MW |
| 13.1 s | 120 m/s | 779 m | none | 3.92 mm | 1.72 mm | 3.01 mm | 99% | 1% | 58.4 kN | 7.0 MW |
| 16.4 s | 150 m/s | 1,222 m | none | 3.94 mm | 1.71 mm | 2.99 mm | 100% | 0 | 46.5 kN | 7.0 MW |
| 21.4 s | 195 m/s | 2,074 m | none | 3.92 mm | 1.69 mm | 2.96 mm | 100% | 0 | 35.4 kN | 6.9 MW |

"Frame" and "magnets" are how far toward the Earth they are from the place where the magnets are on the ladders' middle line. The frame sits lower than its magnets once the ladders carry, by what the carriers' springs give (2.2 mm). A minus under "ladders carry" is the standing ladders braking the lift: the floor then pushes with more than the weight.

**Resting, the floor's current, and the lift.** The sled rests 60 mm low [ASSUMED by round 44] and gives 2 mm on its rests. As the floor's current comes up the sled leaves its rests after about a second and creeps outward. It does not overshoot. It is within 5 mm of the middle line 23.0 s after the floor's current starts up and within 1 mm after 38.2 s. A current that is brought up over 10 s in place of 2 s gives the same creep (2.0 mm left when the thrust starts, against 0.95 mm). So the wait between lifting and starting is about 40 s, or the sled should rest closer to the middle line than 60 mm.

**The motors start, and the run on the floor.** In the first second the ladders pull the last millimeter out: by 10 m/s the magnets are on the middle line. From there to 80 m/s the floor carries everything, the ladders carry no current, and they make no drag and no heat. The magnets stay within 0.01 mm of the middle line.

**The hand-over.** Round 45 found that round 44's 80 to 120 m/s stands with rails of twice the section and should be about 150 m/s with round 42's rails. This item has the doubled rails, so the run as designed keeps 80 to 120 m/s. The ladders take a quarter, half, three quarters and all of the weight at 90, 100, 110 and 120 m/s. Nothing bounces. One more run hands over from 120 to 160 m/s. What changes: the floor is 610 m longer, the ladders' heat falls from 2.3 K to 1.8 K, and nothing else.

**The floor's end, and its length.** The floor is needed until the last part of the sled has handed over. The sled's nose is 10,000 m ahead of its tail, and the sled has run 781 m when it passes 120 m/s. So the floor is 10,781 m long for this sled (round 44: 10,880 m with the heavier sled's speeds), and 11,392 m for a hand-over that ends at 160 m/s. In the run the nose reaches the floor's end as the floor's share reaches nothing, so nothing happens there. The floor's lengths are taken to follow the sled exactly [ASSUMED]; a length that is switched late or early was not run.

**The ladders' heat** along the track after the run as designed (SIM, P8; all the metal of a meter taken together, 13.5 kg/m at 900 J/kg/K):

| Place along the track | 2,500 m | 5,000 m | 5,300 m | 5,600 m | 5,800 m | 6,000 m | 7,500 m | 10,500 m | 11,000 m |
|---|---|---|---|---|---|---|---|---|---|
| Warming | 0.35 K | 0.41 K | 0.36 K | 1.29 K | 2.19 K | 2.13 K | 0.35 K | 0.34 K | 0.24 K |

The sled stands from 0 to 10,000 m with the spacecraft at 4,880 to 5,120 m. The warmest place is where the spacecraft passes as the hand-over ends. The hottest metal is the rungs, at 1.28 times the mean under the spacecraft's magnets and 1.61 times under the rest's. So the hottest metal warms by 3.6 K at the most. Round 45's table has 14 to 19 K for a steady pass at 80 to 100 m/s; that was for the magnets at a margin of 1.25 and for the whole sled passing at the one speed. Here the magnets are stronger, the ladders carry nothing below 80 m/s, and most of the sled passes a given place at a higher speed.

**The forces on each meter**, the largest in the run as designed (SIM): the floor's push 233.7 kN/m under the spacecraft, during the lift, against a weight of 209.3 kN/m there; the ladders' push 176.7 kN/m as a mean over the 240 m of magnets under the spacecraft, and 3.10 kN/m along the rest; the ladders' drag 59.3 kN on the whole sled, 0.07% of the thrust. The forces across the track are in the runs below.

**Across the track: what pushes, and what the motor can give** (FORMULA Q2 and Q5 on this sled's figures).

- **The floor** pushes the sled off the middle with the same stiffness that it holds the gap with: 0.379 MN/m for each meter under the spacecraft and 5.5 kN/m along the rest, with all the weight on the floor. The push goes with the weight, so every part of the sled runs off at the same pace, as exp(t / 0.264 s). The doubling time is 0.183 s.
- **The motor's own pull.** Each stator pulls the sled toward its own wall with the thrust times cot(delta). Off the middle the nearer wall wins, with 2.52 kN/m for each meter of sled at the full thrust and 60 degrees.
- **What the motor can give sideways.** `lsm_simulation.py` has no force across the track in it, and nothing else in the repository sizes one. Round 43's Q5 gives it from the thrust. With no thrust, one wall pulling and the other pushing at full current: 9.62 kN on each meter of sled, 96 MN in all. Under thrust, one wall's angle up and the other's down: the thrust times the sine of the change. With a tenth of the thrust given up that is 3.63 kN on each meter, 36 MN in all.
- **The need against it.** Each meter under the spacecraft needs 0.38 kN for each millimeter it is off the middle. So on its own meter the motor holds the spacecraft's stretch only while it is less than 25.4 mm off with no thrust, and less than 9.5 mm under thrust. The frame's reach across the track is 35 m, so the motors beyond the ends of the 240 m add little. Along the rest of the sled the motor has nine times what a sled at the wall would ask.

**The control law in the runs** [ASSUMED]. Each stretch of stator is 100 m long. It reads the mean place y of the sled over its length and the speed y' across the track, and 5 ms later it pushes each meter with -(Kp y + Kd y'), no more than the limit above. Kp is 3 times the most that pushes that meter off the middle. Kd gives 0.7 of critical damping. That is Kp = 1.14 MN/m and Kd = 199 kN s/m for each meter under the spacecraft, and 24.2 kN/m and 3.5 kN s/m along the rest. The frame is taken to damp its own bending by 1% of critical at 50 Hz [ASSUMED].

The length of a stretch and the frame's damping are not details. With each 10 m of stator acting by itself and a frame with no damping, the late push feeds the frame's bending waves shorter than 49 m (FORMULA P7), and the standing sled goes to a wall with a doubling time of 0.17 s (SIM). Either a stretch of 100 m or the 1% of damping stops it (SIM, one run each).

**The ladders' own hold across the track** (FORMULA P5, SIM for the figures). The currents in a ladder push the magnets on its two faces apart, so the ladder centers the sled between the faces. The currents go with the magnets' offset from the middle line and so does the gain of the push, so the hold goes with the square of the offset. With the magnets on the middle line it is nothing, at any speed. Along the launch:

| Speed over the casing | Load | Thrust | Under the spacecraft: offset, ladders' hold | Rest of the sled: offset, ladders' hold | Motor's own pull | Held by the ladders alone |
|---|---|---|---|---|---|---|
| 120 m/s | 0.81 g | 83.3 MN | 1.73 mm, 38.9 kN/m | 2.99 mm, 0.49 kN/m | 2.52 kN/m | spacecraft's stretch only |
| 1,000 m/s | 0.78 g | 83.3 MN | 1.62 mm, 35.2 kN/m | 2.79 mm, 0.45 kN/m | 2.52 kN/m | spacecraft's stretch only |
| 4,000 m/s | 0.52 g | 83.3 MN | 1.08 mm, 15.5 kN/m | 1.86 mm, 0.20 kN/m | 2.52 kN/m | spacecraft's stretch only |
| 6,000 m/s | 0.20 g | 69.4 MN | 0.42 mm, 2.3 kN/m | 0.72 mm, 0.03 kN/m | 2.10 kN/m | spacecraft's stretch only |
| 6,988 m/s | 0 | 59.6 MN | 0, nothing | 0, nothing | 1.80 kN/m | neither |
| 8,000 m/s | 0.23 g | 52.1 MN | 0.49 mm, 3.2 kN/m | 0.84 mm, 0.04 kN/m | 1.57 kN/m | spacecraft's stretch only |
| 10,000 m/s | 0.78 g | 41.7 MN | 1.63 mm, 35.5 kN/m | 2.81 mm, 0.45 kN/m | 1.26 kN/m | spacecraft's stretch only |
| 12,000 m/s | 1.45 g | 34.7 MN | 3.01 mm, 121 kN/m | 5.19 mm, 1.54 kN/m | 1.05 kN/m | both |
| 30,000 m/s | 12.6 g | 13.9 MN | 27.9 mm, 10,100 kN/m | 49.7 mm, 135 kN/m | 0.42 kN/m | both |

All holds and pulls are for each meter the sled moves across the track, on each meter of sled. The spacecraft's weight is spread over the 240 m of magnets under it (22,269 kg on a meter with the sled), as a stiff spacecraft spreads it. At 6,000 m/s the ladders' hold under the spacecraft is only 0.2 kN/m more than the motor's pull, and at 8,000 m/s it is 1.6 kN/m more. So under the spacecraft the ladders alone do not hold from about 6,000 m/s to somewhere between 7,000 and 8,000 m/s. Round 45 has the sled "within 300 m/s of the orbital velocity for about 100 seconds"; with the motor's own pull counted the stretch without a hold is several times as long.

**The speed from which the ladders alone hold.** In the hand-over the ladders' hold grows as the square of the share they carry, and the floor's push off the middle falls with its share. Under the spacecraft the ladders' hold passes the floor's push and the motor's pull together at 116 m/s, when the ladders carry 91% of the weight (FORMULA). From there the ladders alone hold the spacecraft's stretch, except around the orbital velocity (from about 6,000 m/s to somewhere between 7,000 and 8,000 m/s), where the load and with it the ladders' hold pass through nothing. The rest of the sled is not held by its ladders alone at any speed below 11.4 km/s while the motor runs at 60 degrees. With the motor's pull taken away (delta at 90 degrees, or no current) the bare sled would swing on its ladders with a period of 5.5 s from the hand-over on.

**If the control stops below that speed** (SIM). At 50 m/s, on the floor: the whole sled runs off, the spacecraft's stretch with a doubling time of 0.19 s and the rest with 0.16 s. After the hand-over, at 150 m/s: the spacecraft's stretch stays within 0.1 mm on its ladders, and the rest of the sled runs off with a doubling time of 0.31 s (0.30 s by the formula) until it is at a wall. So the control across the track has to work without a break from before the lift to above 11 km/s, or the motor has to be run so that it does not pull the sled to its walls.

**Every run** (SIM). The largest movement in each direction after the thrust starts; across the track, at any time. The room: 50 mm at the walls across the track (round 42); toward the floor 60 mm from the middle line to the rests and 100 mm to the floor's cryostat; away from the floor, the ladders' push is greatest at 75 mm.

| Run | Magnets off the middle line: under the spacecraft, rest | Frame outward | Across the track: spacecraft's stretch, rest | Ladder warms: mean, hottest | Motor's push across, most on a meter: spacecraft's stretch, rest | Outcome |
|---|---|---|---|---|---|---|
| As designed | 1.7 mm, 3.0 mm | 0.3 mm | 0, 0 (nothing disturbs it) | 2.3 K, 3.6 K | 0, 0 | held |
| The whole sled 1 mm off the middle before the thrust | 1.7, 3.0 | 0.3 | 1.0, 1.0, back to the middle | 2.2, 3.6 | 1.14 kN, 0.02 kN | held |
| Control read 20 ms late | 1.7, 3.0 | 0.3 | 1.0, 1.0 | 2.2, 3.6 | 1.14, 0.02 | held |
| Control read 50 ms late | 1.7, 3.0 | 0.3 | 1.0, 5.7 and growing slowly | 2.2, 3.6 | 1.14, 0.30 | held to 200 m/s, not sound |
| Control read 100 ms late | | | 1.0, 50 | | 1.59, 1.64 | at a wall 3.8 s after the thrust starts; doubling time 0.36 s |
| No control from the lift | | | 50, 50 | | 0, 0 | at a wall 3.2 s after the floor's current starts up; doubling time 0.14 s |
| Control stops at 50 m/s | 0.9, 1.1 | 0.3 | 0.6, 50 | | | at a wall at 86 m/s |
| Control stops at 150 m/s | 1.7, 3.0 | 0.3 | 0.1, 50 | 2.3, 3.8 | | at a wall at 227 m/s |
| Each 10 m of stator by itself, frame with no damping | | | 0.05, 50 | | 4.28, 9.62 | the standing sled at a wall; doubling time 0.17 s |
| Stretches of 100 m, frame with no damping (standing) | | | 0, 0 | | | held |
| Each 10 m by itself, frame damped (standing) | | | 0, 0 | | | held |
| **Fault:** floor's current 3% high under the spacecraft | 15.2, 13.1 | 15.3 | 0, 0 | 2.3, 3.6 | | held |
| **Fault:** floor's current 3% low under the spacecraft | 17.2, 15.4 | 0.7 | 0, 0 | 2.3, 3.6 | | held |
| **Fault:** sled set down 20 mm off the middle | 1.7, 3.0 | 0.3 | 20, 20, brought back | 2.3, 3.6 | 9.62 (the limit), 0.48 | held |
| The same, the motor limited to its figure under thrust (3.63 kN) | | | 50, 48 | | 3.63, 1.27 | at a wall 2.2 s after the floor's current starts up |
| **Fault:** side push of 1 MN on the spacecraft for 1 s, standing | 1.7, 3.0 | 0.3 | 6.7, 6.5 | 2.2, 3.6 | 8.14, 0.13 | held |
| Side push of 3 MN for 1 s, standing | | | 50, 48 | | 9.62, 1.34 | at a wall 0.5 s after the push starts |
| Side push of 1 MN for 1 s at 40 m/s | 0.9, 1.1 | 0.3 | 50, 48 | | 3.63 (a tenth of the thrust given up), 1.29 | at a wall 0.8 s after the push starts |
| No dampers between carriers and frame | 1.9, 118 | 0.3 | 0, 0 | 2.6, 4.2 | | LOST at 183 m/s: the rest of the sled's magnets bounce off the ladders, doubling time 0.18 s |
| Ladder taken as steady (as rounds 44 and 45 took it), from 1 s before the thrust | 1.7, 3.0 | 0.7 | 0, 0 | 2.2, 3.6 | | held |
| Hand-over from 120 to 160 m/s | 1.7, 3.0 | 0.3 | 0, 0 | 1.8, 2.9 | | held |
| Floor's current up over 10 s | 2.0, 3.0 | 0.3 | 0, 0 | 2.3, 3.6 | | held |
| Half the time step | 1.7, 3.0 | 0.3 | 0, 0 | 2.2, 3.6 | | held |
| Pieces of 5 m | 1.7, 3.1 | 0.3 | 0, 0 | 2.3, 3.6 | | held |
| Frame a tenth as stiff | 1.7, 3.0 | 0.3 | 0, 0 | 2.3, 3.6 | | held |
| Frame ten times as stiff | 1.7, 3.1 | 0.3 | 0, 0 | 2.2, 3.6 | | held |
| No stiffness from the spacecraft, stretches of 100 m | | | 50, 47 | | 3.43, 1.15 | the standing sled at a wall; doubling time 0.23 s |
| No stiffness from the spacecraft, stretches of 50 m | 105, 26 | 108 | 0.3, 0.4 | 119 K, 191 K | 0.64, 0.20 | held across the track; not held toward the floor (below) |
| The empty sled coming back | 138, 3.2 | 141 | 0, 0 | | | LOST at 174 m/s; doubling time 0.12 s |
| The empty sled coming back, heavy magnets at a tenth of their current | 11.5, 3.6 | 5.1 | 0, 0 | 0.9, 1.5 | | held, set down |
| The same, no control | 11.3, 3.6 | | 3.7, 50 | | | at a wall at 170 m/s; doubling time 0.31 s |

The spacecraft's 240 m did not tip or turn in any run: the pitch and the yaw of the stiff stretch were below 0.01 mm from end to end, because every load in these runs is even along it. A load that is not even along the spacecraft was not run.

**What the three faults show.**

- **The floor's current 3% off.** The floor's spring is soft: 1% of current is 5.5 mm of height. So the standing sled sits 15.2 mm outside the middle line (3% high) or 17.2 mm inside it (3% low) when the thrust starts. The ladders pull it to the line in the first 1.5 s, by about 15 m/s, with no heat worth the name. It is held. The floor's current is not trimmed by the measured height in these runs; a trim would take the offset away before the start.
- **Set down 20 mm off the middle.** The floor then pushes the spacecraft's stretch sideways with up to 6.6 kN on a meter as it lifts. The motor holds it and brings it back to the middle only with its no-thrust force, 9.62 kN on a meter, all of which it uses. So the stators have to be on, in a centering mode with no thrust, before the floor's current is run up. Round 44's sequence has "the motors start" after the lift. For the hold across the track they have to start before it. And the sled has to be centered before the thrust starts, because under thrust the motor holds less than 9.5 mm.
- **A side push.** Standing, the motor holds about 2.3 MN on the spacecraft's stretch (9.62 kN on each of 240 m, FORMULA), and 1 MN for a second moves the sled 6.7 mm. Under thrust it holds about 0.87 MN, which is 2% of the weight of the spacecraft's stretch, and 1 MN for a second puts the sled on a wall. More thrust given up would give more: 7.2 kN on a meter for half of the thrust (FORMULA Q5). No side push of that size is known at the loading place; what would make one was not looked for.

**Where the spacecraft is not stiff.** With no stiffness from the spacecraft two things go wrong, both in the 240 m under it.

- Across the track, stretches of stator 100 m long do not see a bend of the frame shorter than 200 m, and the frame does not hold a bend longer than 155 m against the floor's push (FORMULA P2 on 0.379 MN/m). The standing sled goes to a wall with a doubling time of 0.23 s. With stretches of 50 m it is held, within 0.4 mm.
- Toward the floor, the 20 m of heavy magnets beyond each end of the spacecraft have little weight on them (1,436 kg on a meter) and the full braking of the strong magnets (2,724 kN s/m). Left to themselves they would take minutes to rise: the floor's spring under them is 20.6 kN/m for each meter, so their creep has a time of about 130 s. They are still tens of millimeters low when the thrust starts, are thrown 105 mm the other way in the first second, and leave 119 K in the ladder there. So those end magnets have to be carried by something stiff, the spacecraft's cradle or a stiffer frame over the 240 m, or they need their own lift.

**The bounce on the ladders, loaded and empty** (FORMULA: the roots of one meter of frame, its carrier, the spring and damper between them, and the ladder's circuit, P3). Growth in a second; minus means the bounce dies.

| Speed | Under the spacecraft | The same, no dampers | Spacecraft gone (1,068 kg of magnets on 368 kg of frame) | Spacecraft gone, magnets at a tenth | Rest of the sled |
|---|---|---|---|---|---|
| 22 m/s | -7.3 | -4.7 | -17.1 | -0.6 | -4.7 |
| 40 m/s | -3.6 | +1.2 | -16.4 | +1.1 | -3.4 |
| 80 m/s | -10.1 | +0.7 | -12.5 | +0.6 | -7.7 |
| 120 m/s | -11.8 | +0.3 | -1.7 | +0.3 | -8.7 |
| 200 m/s | -12.5 | +0.1 | +17.8 | +0.1 | -9.1 |
| 500 m/s | -12.8 | +3.7 | +0.6 | 0.0 | -9.3 |
| 1,000 m/s | -12.8 | +0.7 | -1.2 | 0.0 | -9.3 |
| 30,000 m/s | -12.9 | 0.0 | -1.7 | 0.0 | -9.3 |

With the spacecraft on it and round 45's dampers, the sled's bounce dies at every speed. Without the dampers it grows, which is what the run shows. With the spacecraft gone, the heavy magnets on the bare frame bounce at 30 to 43 Hz, and between about 130 and 700 m/s the bounce grows, at 200 m/s with a doubling time of 0.04 s. The damper between carrier and frame needs a heavy frame to work against, and the spacecraft was that weight.

**The empty sled coming back** (SIM, one run as it stands and one with the remedy). The sled brakes at 20.27 m/s2 (83.29 MN on 4,110 t, from this sled's run with `--brake`). It passes from 120 to 80 m/s in 2.0 s and stops 355 m after 120 m/s. The floor has to be under its tail from 120 m/s on. So the sled stops with its tail 355 m inside the floor's back end: either the floor is 355 m longer at its back (11,136 m in all), or the empty sled is moved back on the floor afterwards.

As it stands, the run starts on the ladders at 230 m/s and the heavy magnets are lost 2.8 s later, at 174 m/s, for the reason above. With those magnets' current run down to a tenth for the way back [ASSUMED remedy, not designed; whether the magnets can be run down and up between launches is NOT KNOWN]:

| Time | Speed | Floor set to | Magnets under the spacecraft's place | Rest of the sled, most | Ladders carry | Floor carries |
|---|---|---|---|---|---|---|
| 0 s | 230 m/s | 0 | 10.9 mm | 2.9 mm | 100% | 0 |
| 5.3 s | 123 m/s | 0 | 11.2 mm | 3.6 mm | 100% | 0 |
| 6.0 s | 108 m/s | 0.29 | 8.0 mm | 2.5 mm | 71% | 30% |
| 7.2 s | 84 m/s | 0.90 | 1.3 mm | 0.4 mm | 11% | 90% |
| 9.0 s | 48 m/s | all | -1.2 mm | 0.2 mm | -9% | 100% |
| 11.3 s | 0 | all | 0.0 mm | 0.1 mm | 0 | 100% |
| 26.4 s | 0 | all | 0.1 mm | 0.3 mm | 0 | 100% |
| 27.4 s | 0 | half | 61.0 mm | 47.3 mm | 1% | 56% |
| 28.4 s | 0 | 0 | 62.3 mm (on its rests) | 62.4 mm | 0 | 0 |

The hand-over down takes 2 s and overshoots the middle line by 1.2 mm. The sled stands on the floor from the stop. Fifteen seconds later the floor's current is run down over 2 s and the sled is on its rests. The ladders warm by 0.9 K (1.5 K hottest). Across the track nothing disturbs it in this run; with no control the rest of the sled is at a wall at 170 m/s, with a doubling time of 0.31 s. At a tenth of their current the heavy magnets ride 11 mm off the middle line, and their bounce still grows slowly below 200 m/s (the table above), which the run's 11 s did not bring out.

## Part E. The sled, and the hydrogen factory

### 1. The sled, in one paragraph

SIM for every launch time; FORMULA Q8 on round 50's heat, with round 45's beside it. Log: `partE1_sled.txt`.

The sled's bearing magnets face the ladders in the two walls across the track, and they need 20 K. Round 42 found that no magnet closes at 70 K for the full load, and round 45 found that the same windings filled with nitrogen push with 4 to 10% of their hydrogen push; both findings are on tape A of those rounds. The magnets carried here are round 50's: the Theva AP tape at 20 K, a margin of 2.0, 576 kg on each meter under the spacecraft, 465 t on the whole sled, 24,300 m2 of cold surface. They take in 34.1 kW with no shield, or 1.7 kW at 20 K and 28.8 kW at a shield cooled with nitrogen. That heat does not change with the launch, so what a launch boils goes with its time in flight. The extreme launch (5,000 t to 30 km/s) is 166.8 minutes of launch, 16.2 minutes of coast back to the loading place and 74.3 minutes of braking, 257 minutes in all. It boils 1.18 t of hydrogen with no shield, 0.54 t if the vapor is warmed to 70 K on its way out, or 59 kg of hydrogen and 2.23 t of nitrogen behind a shield. A light launch (500 t to the Moon on the same sled) is 17.0 minutes of launch, 60.1 minutes of coast and 10.0 minutes of braking, 87 minutes in all. It boils 400 kg with no shield, 182 kg with the vapor used, or 20 kg of hydrogen and 755 kg of nitrogen behind a shield. A sled kept cold for a whole day boils 6.6 t of hydrogen with no shield, or 0.33 t of hydrogen and 12.5 t of nitrogen behind a shield.

**Which magnets this stands on.** Round 50's carried row, from `runs/round50_logs/sled_magnets_key.json`. Paul has ruled the Theva AP tape and a margin of 1.5 to 2.0, so that row is the one carried through items 1 to 4. Round 45's magnets (round 42's windings on tape A at 20 K, margin 1.25) are kept as the comparison, and round 50's best-tape row beside them. The heat is the cryostats' walls and the straps, as round 50 worked it out. It is not worked out again here.

| Bearing magnets | Under the spacecraft | Whole sled | Field in the winding | Walls | Loaded sled | Cold surface | Heat, no shield | Heat to 20 K behind a shield | Heat to the shield |
|---|---|---|---|---|---|---|---|---|---|
| Round 45: round 42's magnets, tape A at 20 K, margin 1.25 (the comparison) | 683 kg/m | 430 t | 9.3 T | 2 | 8,996 t | 21,400 m2 | 28.8 kW | 1.37 kW | 24.2 kW |
| **Round 50, carried: Theva AP at 20 K, margin 2.0, 0.8 m high** | **576 kg/m** | **465 t** | **9.06 T (beyond the measured 8 T)** | 2 | **9,015 t** | **24,300 m2** | **34.1 kW** | **1.70 kW** | **28.8 kW** |
| Round 50, best tape: Faraday Factory YBCO at 20 K, margin 2.0 | 303 kg/m | 258 t | 10.8 T (beyond 8 T) | 2 | 8,808 t | 22,700 m2 | 32.1 kW | 1.61 kW | 27.1 kW |
| Round 50, Theva AP inside 8 T, four walls, margin 2.0 | 684 kg/m | 598 t | 7.41 T | 4 | 9,148 t | 46,200 m2 | 60.4 kW | 2.80 kW | 50.7 kW |
| Round 50, SuperPower HM, margin 2.0 | 549 kg/m | 377 t | 9.16 T (beyond 8 T) | 2 | 8,927 t | 23,500 m2 | 33.1 kW | 1.65 kW | 27.9 kW |
| Round 50, Theva AP, margin 1.5 | 461 kg/m | 381 t | 8.29 T (beyond 8 T) | 2 | 8,931 t | 23,700 m2 | 32.1 kW | 1.54 kW | 27.0 kW |

Round 50's figures, as its file gives them. Two things about the carried row have to be said with it.

- **It is beyond the measured data.** Its winding lies in 9.06 T and the Theva AP sample is measured to 8 T. Above 8 T round 50 takes the sample's value at 8 T times the maker's plotted 20 K curve of October 2023, read from the figure. So the carried magnets rest on the maker's curve, not on a measurement.
- **The row that stays inside 8 T costs twice the cold.** It has four walls in place of two and 1.9 times the cold surface: 46,200 m2, 2.8 kW at 20 K and 50.7 kW at the shield, 60.4 kW with no shield. If Paul rules for the measured field, every hydrogen and nitrogen figure of this Part is about 1.8 times larger.

The heat hardly moves with the tape or the margin: 32 to 34 kW with no shield for every two-wall row. Most of the cold surface is along the 9,760 m of sled that carries no spacecraft.

**The launches behind that paragraph** (SIM; hydrogen and nitrogen on round 50's carried magnets, Theva AP at 20 K).

| Mission (Table 10.1) | Spacecraft | Launch | Coast | Braking | In flight | Laps in the launch | Hydrogen, no shield (a) | Hydrogen, the vapor used (b) | Hydrogen behind a shield (c) | Nitrogen the shield boils (c) | Nitrogen the motor's field coils boil |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Cargo, 30 km/s over the casing | 5,000 t | 166.8 min | 16.2 min | 74.3 min | 257.3 min | 4.38 | 1,181 kg | 536 kg | 59 kg | 2,231 kg | 1,763 kg |
| Crewed limit of 3 g | 5,000 t | 49.3 min | 3.1 min | 21.9 min | 74.3 min | 0.65 | 341 kg | 155 kg | 17 kg | 644 kg | 509 kg |
| Transfer to the Moon | 5,000 t | 22.4 min | 55.9 min | 10.0 min | 88.3 min | 0.17 | 405 kg | 184 kg | 20 kg | 766 kg | 605 kg |
| Transfer to the Moon | 500 t | 17.0 min | 60.1 min | 10.0 min | 87.1 min | 0.11 | 400 kg | 182 kg | 20 kg | 755 kg | 597 kg |
| Transfer to the Moon | 50 t | 17.0 min | 60.1 min | 10.0 min | 87.1 min | 0.11 | 400 kg | 182 kg | 20 kg | 755 kg | 597 kg |
| Transfer to geosynchronous orbit | 500 t | 15.8 min | 67.0 min | 8.9 min | 91.7 min | 0.10 | 421 kg | 191 kg | 21 kg | 795 kg | 628 kg |

**The same beside the other magnets.**

| Bearing magnets | Launch | In flight | Hydrogen, no shield (a) | Hydrogen, the vapor used (b) | Hydrogen behind a shield (c) | Nitrogen the shield boils (c) |
|---|---|---|---|---|---|---|
| Round 45's (tape A at 20 K), the comparison | Heaviest, 30 km/s | 257.1 min | 994 kg | 452 kg | 47 kg | 1,872 kg |
| Round 45's (tape A at 20 K), the comparison | Light, 500 t to the Moon | 87.1 min | 337 kg | 153 kg | 16 kg | 634 kg |
| **Round 50's carried row (Theva AP at 20 K, margin 2.0)** | **Heaviest, 30 km/s** | **257.3 min** | **1,181 kg** | **536 kg** | **59 kg** | **2,231 kg** |
| **Round 50's carried row (Theva AP at 20 K, margin 2.0)** | **Light, 500 t to the Moon** | **87.1 min** | **400 kg** | **182 kg** | **20 kg** | **755 kg** |
| Round 50's best-tape row (Faraday Factory YBCO at 20 K) | Heaviest, 30 km/s | 254.6 min | 1,099 kg | 499 kg | 55 kg | 2,077 kg |
| Round 50's best-tape row (Faraday Factory YBCO at 20 K) | Light, 500 t to the Moon | 87.1 min | 376 kg | 171 kg | 19 kg | 710 kg |

Round 50's own figures for its carried row are 1,107 kg, 55 kg and 2,091 kg. Those are for the launch and the braking with no coast, 241.1 minutes. Mine add the coast.

**The launch times, and what was run again.** Round 50's carried sled is 9,015 t loaded, where round 44 Part E's is 8,996 t. For the heaviest launch I did not run the launch again and did not scale it. I read round 50's own run of `lsm_simulation.py` for its sled (`runs/round50_logs/md/v30000_m05000_s0388_x00130_b/launch.txt`) and put the coast rule on its distances: 166.8 minutes of launch, 16.2 of coast and 74.3 of braking, 257.3 minutes in flight, against 257.1 minutes on round 44's sled. That is 0.1% more. The best-tape row is read the same way from its own run: 254.6 minutes. The other launches of the table were not run again on round 50's sled. They are this tool's runs on round 44's sled, which is 0.2% lighter loaded. The light launches are held at the motor's limit of acceleration, so their times should not change with a sled this much heavier. That was not checked by a run. The launch and the braking are SIM. The coast is FORMULA, round 44 Part E item 3's rule: the empty sled coasts around the rest of its lap at the release speed, so that it stops over the fed floor it left. Four things follow.

- **A light launch is mostly coast.** Sixty of its 87 minutes in flight are the trip around the ring back to the one loading place. So a light launch boils a third of what the extreme launch does, not a tenth. A second fed floor part of the way around would cut that. NOT SIZED.
- **The spacecraft's mass hardly matters.** The 50 t and the 500 t spacecraft take the same 17.0 minutes, because the motor holds the sled at its limit of acceleration. A light launch is short because the release is slow.
- **A shorter sled boils less.** The book (Chapter 10): a light load does not need the whole 10 km sled. The heat goes with the sled's length, so a sled a fifth as long boils a fifth. No run of a short sled was made here.
- **The motor's field coils.** The book has them at 77 K in nitrogen, with 1.3 t boiled in the 190 minutes of the design launch. That is 22.7 kW (FORMULA on the book's figure; the repository does not show where the 1.3 t comes from). For the 257 minutes in flight it is 1.76 t.

**The magnets that face the floor: which tape.** Round 44 Part E put them on the sled, at 20 K, sized by its `floor()` for 1.25 times the weight at half of the tape's limit. They are on "tape A" there. That is round 42's set of Shanghai Superconductor figures, which are published at 5, 8 and 19 T with the field across the tape. These magnets lie in 0.62 T, and 0.70 T with the margin. Below 5 T round 42 gave tape A the shape of the 2019 Theva sample [ASSUMED there]. So their present figure is not on a measurement at their own field. The database's own Shanghai Superconductor sample has 3,981 A for 12 mm at that field and 20 K at its lowest angle, where round 42's tape A function gives 4,834 A. On the measured tapes at 20 K (FORMULA Q15, MEASURED samples, inside the data):

| Tape of the sled's floor-facing magnets, at 20 K | Tape's limit at 0.70 T, A for 12 mm | Under the spacecraft | Along the rest | Tapes in a coil side | Current in a tape | On the whole sled |
|---|---|---|---|---|---|---|
| Tape A of rounds 42 to 45 (as round 44 has them now; not measured at this field) | 4,834 | 12.8 kg/m | 1.33 kg/m | 169 | 2,162 A | 16 t |
| **Theva AP, lowest over the angles** | 3,936 | **15.7 kg/m** | **1.47 kg/m** | 208 | 1,760 A | **18 t** |
| Theva AP, field across the tape | 4,029 | 15.3 kg/m | 1.46 kg/m | 203 | 1,802 A | 18 t |
| **Faraday Factory Japan YBCO, lowest over the angles (the best measured at 20 K)** | 8,517 | **7.2 kg/m** | **0.68 kg/m** | 96 | 3,809 A | **8 t** |
| Faraday Factory Japan YBCO, field across the tape | 8,550 | 7.2 kg/m | 0.68 kg/m | 96 | 3,823 A | 8 t |

The masses are the magnets with their carriers, 2.3 times the tape. On a sled of 3,996 t the change from 16 t to 18 t or to 8 t changes nothing in the launch, so the launches were not run again.

**Their cold surface is not in round 45's figure, and not in round 50's.** Both count the heat of the magnets that face the ladders only. The magnets that face the floor are cold surface too. A count on the layout as it stands takes each coil side, 1.2 m wide and 8 m long across the track, one every 2 m, in its own cryostat with round 42's 20 mm wall [ASSUMED]. It gives 10.2 m2 on each meter of sled and 102,000 m2 in all, against 24,300 m2 for the bearing's magnets of round 50's carried row. That would be 123 kW with no shield, or 5.1 kW at 20 K and 102 kW at a shield. For the extreme launch it is 4.3 t of hydrogen with no shield, or 177 kg of hydrogen and 7.9 t of nitrogen behind a shield. The surface is set by the coil sides' width and does not change with the tape. These magnets work only for the first 15 seconds of a launch, and their layout was sized for the pull and not for the cold surface. NOT SIZED: narrower coil sides, or magnets that are let warm once the ladders have the weight [SPECULATIVE]. This figure is not carried into the tables below. It is here because it is three and a half times the heat that the sled's hydrogen is sized for.

**The motor's field coils on hydrogen.** Paul: "I think LH2 is the way to go on the sled." If the field coils took their same 22.7 kW at 20 K with no shield [ASSUMED: the same wall], the extreme launch would boil 0.79 t more hydrogen. Behind a nitrogen shield [ASSUMED: the wall's leak in the ratio 0.05 to 1.0] it is 39 kg of hydrogen, and the 1.76 t of nitrogen that they boil now. The field coils make 0.10 T at the gap (the book). They do not need 20 K for their field. Whether they need it beside the 9 T bearing magnets is Part B item 3 of this round.

### 2. Is there plenty?

FORMULA Q9 and Q10 on round 45's looked-up figures. Log: `partE2_factory.txt`.

Hydrogen is made at the loading place from water brought up the anchor lines, and the oxygen comes with it. The figures are all from round 45's lookup [K3, K10 to K13]. To split a kilogram takes 55 kWh in plants as built, and 39.4 kWh at the very least. A kilogram needs 8.94 kg of water by the chemistry and 14.3 kg as plants use it, and 7.94 kg of oxygen comes with it. To liquefy a kilogram takes 10 to 13 kWh in plants as built, 6.5 kWh in a design study, and 3.9 kWh at the least. I carry 11.5 kWh.

**Ortho and para.** Hydrogen made warm is three parts ortho to one part para. As a liquid it changes to para by itself, slowly, and gives up 527 kJ/kg as it does. That is more than the 446 kJ/kg that boils it [G13: 254 and 216 calories for a mole, 1958]. A tank of unconverted liquid loses about 1% in its first day from that alone [G13]. So the liquefier changes the hydrogen to para over a catalyst as it cools it. That work is in the 3.9 kWh/kg least figure (3.3 without the change) and in the plants' 10 to 13. The vapor that boils off the sled is para already.

**Hydrogen that comes back in a bladder.** It is para and it is cold, so it is cheaper to make liquid again than new gas is. Round 45 left this as not worked out. The least work, with the heat given up at 300 K, from NIST's entropy and enthalpy of parahydrogen (Q10):

| Hydrogen that comes back as | Least work | At the plants' share of the least work [ASSUMED] |
|---|---|---|
| Vapor at its boiling point, 20.3 K | 1.71 kWh/kg | 5.0 kWh/kg |
| Gas kept at 77 K | 2.75 kWh/kg | 8.1 kWh/kg |
| Gas at 300 K | 3.49 kWh/kg | 10.3 kWh/kg |
| New hydrogen, normal, changed to para | 3.9 kWh/kg | 11.5 kWh/kg (plants as built: 10 to 13) |

So catching the gas saves the 55 kWh/kg to split, the water, and a third to a half of the liquefier's work.

**A day.** "Lost": the boiled hydrogen is let go to space and made new. "Caught": it comes back in a bladder at 77 K and is made liquid again; then no water is needed and no oxygen is made. Case a is no shield. Case c is a shield cooled with nitrogen.

| A day of | Hydrogen boiled | Water, by the chemistry | Water, as plants use it | Oxygen that comes with it | Electricity to split | Electricity to liquefy | Lost: mean power | Caught: electricity | Caught: mean power | Nitrogen boiled |
|---|---|---|---|---|---|---|---|---|---|---|
| **Seven of the heaviest, a** | **8.27 t** | 74 t | 118 t | 66 t | 455 MWh | 95 MWh | **22.9 MW** | 67 MWh | 2.8 MW | |
| **Seven of the heaviest, c** | **0.41 t** | 3.7 t | 5.9 t | 3.3 t | 23 MWh | 5 MWh | **1.1 MW** | 3.3 MWh | 0.1 MW | 15.6 t |
| 24 light launches (500 t to the Moon), a | 9.59 t | 86 t | 137 t | 76 t | 528 MWh | 110 MWh | 26.6 MW | 78 MWh | 3.2 MW | |
| 24 light launches, c | 0.48 t | 4.3 t | 6.8 t | 3.8 t | 26 MWh | 5 MWh | 1.3 MW | 3.9 MWh | 0.2 MW | 18.1 t |
| 100 light launches, a | 40.0 t | 357 t | 572 t | 317 t | 2,199 MWh | 460 MWh | 111 MW | 324 MWh | 13.5 MW | |
| 100 light launches, c | 1.99 t | 18 t | 28 t | 16 t | 109 MWh | 23 MWh | 5.5 MW | 16 MWh | 0.7 MW | 76 t |
| 300 light launches, a | 120 t | 1,072 t | 1,716 t | 952 t | 6,596 MWh | 1,379 MWh | 332 MW | 972 MWh | 40 MW | |
| 300 light launches, c | 5.96 t | 53 t | 85 t | 47 t | 328 MWh | 69 MWh | 17 MW | 48 MWh | 2.0 MW | 227 t |
| Seven of the heaviest, a, on round 45's magnets (the comparison) | 6.96 t | 62 t | 100 t | 55 t | 383 MWh | 80 MWh | 19.3 MW | 56 MWh | 2.3 MW | |
| Seven of the heaviest, c, on round 45's magnets | 0.33 t | 3.0 t | 4.7 t | 2.6 t | 18 MWh | 4 MWh | 0.9 MW | 2.7 MWh | 0.1 MW | 13.1 t |
| Seven of the heaviest, a, on round 50's best-tape row | 7.69 t | 69 t | 110 t | 61 t | 423 MWh | 88 MWh | 21.3 MW | 62 MWh | 2.6 MW | |
| Seven of the heaviest, c, on round 50's best-tape row | 0.38 t | 3.4 t | 5.5 t | 3.1 t | 21 MWh | 4 MWh | 1.1 MW | 3.1 MWh | 0.1 MW | 14.5 t |

The rows with no name are on round 50's carried magnets (Theva AP at 20 K, margin 2.0). FORMULA on SIM launch times.

**The ring's usual rate of light launches: NOT FOUND in the book.** Chapter 10 says: "The scheduling of launches is beyond the scope of this book." Chapter 19 speaks of "hundreds of sled passages a day". So the light day is given for 24, 100 and 300 a day [ASSUMED range], each on a full 10 km sled.

**To Paul's words, "There would be plenty for the sleds."** Yes. The most in the table is 120 t of hydrogen in a day, 1,716 t of water as plants use it, which is 17.2 trolley loads of 100 t, and 332 MW as a mean. The design launch draws 416 GW and the ring has about 900 GW of surplus (Chapter 8). The book gives no figure for what the anchor lines lift in a day [NOT FOUND], so the 17 loads cannot be set against a capacity.

Two things in the table are worth a ruling. First, twenty-four light launches a day with no shield already boil more hydrogen than seven of the heaviest do, because of the coast. Second, a shield cuts the hydrogen twentyfold and moves the load to nitrogen, 16 to 227 t a day. Nitrogen cannot be made on the ring, so the shield's nitrogen has to be caught and made liquid again. The sled's motor coils already keep their nitrogen in a closed system (Chapter 10).

### 3. Storage with no boil-off

Looked up: G11, G12, G18 to G20. FORMULA Q11. Log: `partE3_store.txt`.

**NASA, Kennedy Space Center, GODU-LH2 (tests of 2015 and 2016)** [G11]. A tank of 125,000 liters of liquid hydrogen, with 80 layers of insulation in a vacuum jacket and a measured heat leak of about 300 W, was kept with no loss by a helium refrigerator through a heat exchanger inside the tank. The refrigerator, a Linde LR1620, gives 390 W at 20 K, or 880 W with nitrogen pre-cooling. Zero boil-off was held at 33%, 67% and 100% full, by three ways of control. The same tests made the hydrogen denser (colder than its boiling point) and liquefied gas in the tank. The paper's words: "the ability to maintain the liquid hydrogen as a liquid with no losses for an indefinite period of time". The refrigerator's electrical input is not in the paper [NOT FOUND]. NASA's own estimate there is that 12 to 19 cents of electricity saves a dollar of hydrogen on the ground.

**What that replaces.** The same paper: over the Shuttle program, the two NASA sites that use the most hydrogen lost "approximately 50% of hydrogen purchased", to heat leak in storage and transport, chill-down of warm equipment, bleeds and venting. The two old spheres at Launch Complex 39 hold 3,220,000 liters each and boiled off 1,200 and 2,700 liters a day [G11].

**The new sphere at Launch Complex 39B** [G12]. Begun in 2018, 4,700 m3 (1.24 million US gallons, which is the 1.25 million gallon sphere). It has glass bubbles in place of perlite as insulation, which cut boil-off by 46% in field tests, and the same kind of heat exchanger built in, so that a refrigerator outside gives it zero boil-off. Its heat leak in watts and the refrigerator planned for it were not on the page opened [NOT FOUND].

**In space.** NASA's Zero Boil-Off Tank experiments flew on the space station from 2017. The first "proved that ZBO pressure control is feasible and effective in microgravity using subcooled jet mixing" [G18]. They are small and do not use hydrogen. In 2025 NASA's Marshall center tested a hydrogen tank cooled in two stages, helium at 20 K in tubes on the tank and helium at 90 K in a shield around it. The page opened gives no result [G19]. That is the same arrangement as a 20 K winding inside a nitrogen shield.

**Blue Origin** [G20]. Found at second hand only; the company's own page refused the fetch. Blue Origin plans a zero boil-off system with solar-powered cryocoolers at 20 K, for liquid hydrogen and liquid oxygen on its Blue Moon lander and on the Cislunar Transporter that refuels it. A report of 1 August 2025 says the company claimed to have held liquid hydrogen and liquid oxygen with no evaporation on prototype flight hardware in ground tests, and to have met NASA's objectives for it. No method, duration or data was given. The system is for a spacecraft, not for a ground store. Its size, its heat leak and its power: NOT FOUND.

**The store at the loading place.** Three sizes that exist, with their heat leaks as measured on the ground. Power to keep each: the leak times the watts for a watt at 20 K.

| A store like | Volume | Hydrogen | Heat leak | Heaviest launches it holds, no shield (a) | Heaviest, behind a shield (c) | Light launches, no shield (a) | Days of seven of the heaviest a day, hydrogen lost | Power to keep it, the plants' figure | The book's rule | Boiled away in a day if it is not kept |
|---|---|---|---|---|---|---|---|---|---|---|
| The GODU-LH2 tank | 125 m3 | 8.9 t | 300 W (measured) | 7 | 151 | 22 | 1.1 | 28 kW | 114 kW | 58 kg |
| An old sphere at LC-39 | 3,220 m3 | 228 t | 439 W (from 1,200 liters a day) | 193 | 3,890 | 570 | 28 | 41 kW | 167 kW | 85 kg |
| The leakier old sphere | 3,220 m3 | 228 t | 987 W (from 2,700 liters a day) | 193 | 3,890 | 570 | 28 | 91 kW | 375 kW | 191 kg |
| The new sphere at LC-39B | 4,700 m3 | 333 t | 305 W [FORMULA: the old sphere's, 46% less, by its surface] | 282 | 5,670 | 833 | 40 | 28 kW | 116 kW | 59 kg |

The launches held are on round 50's carried magnets (Theva AP at 20 K). On round 45's magnets the same stores hold 9, 229 and 335 of the heaviest launches with no shield. FORMULA on looked-up figures. The launches held are for the hydrogen each boils in flight (item 1). The plants' figure is round 44's looked-up 20 K plant (66 to 70 W for a watt measured against 300 K [C4]; 92 W for a watt with the heat given up at 400 K).

So keeping a store costs tens of kilowatts, whatever its size. A sphere like those at Kennedy holds four to six weeks of seven of the heaviest launches a day with no shields on the sleds. In orbit the tank already stands in a vacuum, and its leak depends on what it faces. That was NOT WORKED OUT, so the ground figures stand in.

### 4. Radiators and power

FORMULA Q12 to Q14. Log: `partE4_radiators.txt`.

Paul: there is plenty of room for radiators and plenty of power, and heat pumps reduce the radiator area. Those are assumed. These figures are for the book to state.

A radiator gives up emissivity times 5.670 x 10^-8 times the fourth power of its temperature, for each square meter of face that sees space. The book (Table 14.2) takes 400 K and an emissivity of 0.9: 1,306 W/m2. Looked up: Z-93P white paint is 0.919 to 0.921 as measured, unchanged by ultraviolet, electrons and protons [G6]. With 0.92 it is 1,335 W/m2. So the book's 0.9 is on the safe side by 2%. One face is counted. Sunlight and the Earth's heat falling on the radiator are not taken off, as in the book.

**The price of a hotter radiator.** A cold plant is a heat pump. It gives its heat up at whatever temperature it is built for. For one kilowatt taken out of the cold, at the plants' looked-up share of the ideal [ASSUMED to hold at every radiator temperature]:

| Radiator at | From 70 K: compressor | Radiator | From 20 K: compressor | Radiator |
|---|---|---|---|---|
| 300 K | 11.0 kW | 28.9 m2 | 68.0 kW | 167 m2 |
| 350 K | 13.3 kW | 18.7 m2 | 80.1 kW | 106 m2 |
| 400 K | 15.7 kW | 12.8 m2 | 92.2 kW | 71 m2 |
| 500 K | 20.5 kW | 6.7 m2 | 116.5 kW | 37 m2 |
| 600 K | 25.2 kW | 4.0 m2 | 140.8 kW | 21 m2 |
| The book's rule (5% of the ideal, 400 K) | 94 kW | 73 m2 | 380 kW | 292 m2 |

FORMULA. From 300 K to 400 K the compressor power goes up 1.43 times and the radiator comes down to 0.44 of its area. To 500 K it is 1.87 times the power and 0.23 of the area. Paul is right: a hotter radiator is smaller, nearly as one over the cube of its temperature, and the power grows only as the temperature.

**The loading place's plant,** for a day of seven of the heaviest launches. One sled stands at the loading place at a time as a mean (seven a day, 3 to 3.5 hours each, round 44). Radiators at 400 K. The floor's rows are Part D's carried rows on the Theva AP tape; on the best measured tapes the floor takes the same heat to within 8 kW. The sled's rows are on round 50's carried bearing magnets (Theva AP at 20 K, margin 2.0); on round 45's magnets a standing sled takes 28.8 kW with no shield, or 1.4 kW and 24.2 kW.

| Load | Heat taken out at 70 K | At 20 K | Power, the plants' figures | Power, the book's rule | Radiator, plants | Radiator, the book's rule |
|---|---|---|---|---|---|---|
| The floor's coils on nitrogen at 70 K (Theva AP) | 201 kW | | 3.17 MW | 19.0 MW | 2,580 m2 | 14,690 m2 |
| The floor's coils on hydrogen at 20 K, nitrogen shield (Theva AP, slit) | 202 kW | 9.5 kW | 4.05 MW | 22.6 MW | 3,260 m2 | 17,500 m2 |
| The hydrogen store (a tank like GODU-LH2's) | | 0.30 kW | 0.03 MW | 0.11 MW | 21 m2 | 87 m2 |
| A sled standing, no shield (a) (round 50's magnets, Theva AP) | | 34.1 kW | 3.15 MW | 13.0 MW | 2,440 m2 | 9,950 m2 |
| A sled standing, nitrogen shield (c) (round 50's magnets, Theva AP) | 28.8 kW | 1.7 kW | 0.61 MW | 3.36 MW | 490 m2 | 2,590 m2 |
| Caught hydrogen made liquid again, seven a day (a) | | | 2.79 MW | 2.79 MW | 2,210 m2 | 2,210 m2 |
| Lost hydrogen made new: the liquefier, seven a day (a) | | | 3.96 MW | 3.96 MW | 3,360 m2 | 3,360 m2 |
| Lost hydrogen made new: the electrolysis, seven a day (a) | | | 18.95 MW | 18.95 MW | 4,120 m2 | 4,120 m2 |
| The shield's nitrogen caught and made liquid again, seven a day (c) | | | 0.28 MW | 0.28 MW | 270 m2 | 270 m2 |

| Together | Power, plants | Power, the book's rule | Radiator, plants | Radiator, the book's rule |
|---|---|---|---|---|
| Nitrogen floor, sleds with no shield, hydrogen lost | 29.3 MW | 55.0 MW | 12,510 m2 | 32,210 m2 |
| Nitrogen floor, sleds with no shield, hydrogen caught | 9.1 MW | 34.9 MW | 7,250 m2 | 26,950 m2 |
| Hydrogen floor, sleds with shields, everything caught | 5.0 MW | 26.4 MW | 4,050 m2 | 20,450 m2 |

FORMULA. The liquefiers give up as heat all the electricity they take and the heat they take out of the gas. The electrolysis gives up 28% of its electricity as heat, and the rest stays in the hydrogen and the oxygen. It gives that heat up at its own temperature, which was NOT LOOKED UP, so its area at 400 K is the least it needs if a heat pump lifts the heat there. The shield's nitrogen is taken as warmed to 300 K in its bladder [ASSUMED].

The loading place is 10.9 km long. The largest total is a strip of radiator 3.0 m wide along it by the book's rule, and 1.15 m by the plants' figures. The power is 5 to 55 MW at a place that launches with 416 GW.

**The stator's plants around the ring.** This table is now on the stator helper's figures from `runs/round48_logs/stator_key.json`, and no longer on stand-ins. Its stator is on the Theva AP tape (Paul's ruling), with the tapes in a turn by the half rule. At 70 K on nitrogen it has 17.6 W on each meter through the insulation and the straps and 24.0 W through the leads, standing, and 33.2 MJ at each site for the design launch with its braking, as a mean over the sites. The book has 97 MJ. At 20 K on hydrogen inside a nitrogen shield it has 41.6 W on each meter at the shield, 7.07 W on each meter at 20 K (leak 0.88 W, leads 6.19 W), and 20.3 MJ at each site for the launch with its braking. What I add is the compressor power and the radiators.

| Cryogen (stator on the Theva AP tape) | Heaviest launches a day | Heat at 70 K, each site | Heat at 20 K, each site | Compressor, plants, each site | Around the ring | Compressor, the book's rule, each site | Around the ring | Radiator, plants, each site | Radiator, the book's rule, each site |
|---|---|---|---|---|---|---|---|---|---|
| Nitrogen at 70 K | 0 | 20.8 kW | | 327 kW | 29.1 GW | 1,961 kW | 174 GW | 266 m2 | 1,517 m2 |
| Nitrogen at 70 K | 7 | 23.5 kW | | 369 kW | 32.8 GW | 2,214 kW | 197 GW | 300 m2 | 1,713 m2 |
| Nitrogen at 70 K | 10 | 24.6 kW | | 387 kW | 34.4 GW | 2,323 kW | 207 GW | 315 m2 | 1,797 m2 |
| Nitrogen at 70 K | 14 | 26.2 kW | | 411 kW | 36.6 GW | 2,468 kW | 220 GW | 335 m2 | 1,909 m2 |
| Hydrogen at 20 K, shield | 0 | 20.8 kW | 3.5 kW | 653 kW | 58.1 GW | 3,305 kW | 294 GW | 518 m2 | 2,548 m2 |
| Hydrogen at 20 K, shield | 7 | 20.8 kW | 5.2 kW | 805 kW | 71.6 GW | 3,931 kW | 350 GW | 636 m2 | 3,029 m2 |
| Hydrogen at 20 K, shield | 10 | 20.8 kW | 5.9 kW | 870 kW | 77.4 GW | 4,199 kW | 374 GW | 686 m2 | 3,235 m2 |
| Hydrogen at 20 K, shield | 14 | 20.8 kW | 6.8 kW | 957 kW | 85.1 GW | 4,557 kW | 405 GW | 754 m2 | 3,510 m2 |

FORMULA on the stator helper's heats. For seven of the heaviest launches a day, the hydrogen stator takes 2.2 times the compressor power of the nitrogen stator and 2.1 times the radiator. Two things make it so. The launches' heat is made in the tape itself, and on hydrogen it has to be lifted from 20 K. And the cold ends of the leads put 3.1 kW into the 20 K level at each site whether anything is launched or not. With no launches at all the hydrogen stator already takes twice the nitrogen stator's power. The standing load is now most of the nitrogen stator's power too: 20.8 kW of each site's 23.5 kW at seven launches a day. For scale, the book's plant at a site is built for 33.3 kW of cold load, 3.14 MW and 2,429 m2 of radiator (Table 14.2), and the ring's cold plants draw 156 GW by the book's rule (Chapter 8).

---

### 5. The sled's motor field coils, and the stator's row for the last table

Plain figures, as the tools have them. Nothing here is a new run.

| | Figure | Where it is from |
|---|---|---|
| Where they are | On the sled's two flanks, facing the stator in each wall of the channel, along 9,750 m of the 10 km | `lsm_config.py` (39,000 m2 of active face) |
| Poles | 1,625 on each side, a pole every 6 m, north and south in turn | Chapter 10; `lsm_config.py` |
| Winding | Each pole is 13 nested loops, placed so that the field at the stator is a smooth wave | `tools/round12_stator_model.py` (`sled_loops`), `data/lsm_stator_ruled.json` |
| Ampere-turns | 147,144 for a pole, for 0.10 T at the stator across the 100 mm gap; 11,319 in each loop | `data/lsm_stator_ruled.json` (`sled_At_per_pole`) |
| Conductor | 286,000 ampere-meters on each meter of sled on each side | round 12's model, read through this tool |
| Field at the stator | 0.10 T up to 5 km/s; lowered as (5 km/s / v)^0.4 to 0.049 T at 30 km/s | `lsm_config.py` |
| Field at their own tape | no tool gives it; about 0.6 T for a loop taken as a pack one tape wide (FORMULA, ASSUMED pack) | the item on the measured tapes |
| Tape | on Theva AP: 71 kg on a meter of sled at 77.5 K, 27 kg at 70 K, 17 kg at 65 K, 2.4 kg at 20 K; on the best measured tape: 40, 17, 11 and 1.1 kg | the item on the measured tapes |
| Temperature | 77 K in the book (Table 10.2), with nitrogen carried on the sled; no tool sets it | Chapter 10 |
| Mass | 30 kg on each meter of sled for the coils, 76 modules | `lsm_config.py`, a comment; no tool sizes them |
| Heat in a launch | no tool gives it. The book has 1.3 t of nitrogen boiled in a launch to 30 km/s, which is 259 MJ at 199 kJ/kg | Chapters 10 and 14; round 45 Part F carries that figure and covers the sled's cold |
| Mode | The book has them in persistent mode (Section 14.5) and also lowers their field during the launch (Section 10.1). Both cannot hold | book check 7 |

**The stator's row for the last table** (design launch with braking; the best measured tape, with the Theva AP tape in brackets):

| Stator at | Tape | Tapes in a turn | Tape on a meter of ring | Launch, each meter | Braking, each meter | Each site, both | Around the ring, both | Day of seven, each site | Standing heat, each meter | Compressor for the day, book's rule | Looked-up plants |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 70 K, nitrogen | SCST-W12 (Theva AP) | 21 (34) | 22.2 kg (35.9 kg) | 39.5 kJ (45.9 kJ) | 17.5 kJ (20.4 kJ) | 28.5 MJ (33.2 MJ) | 2.54 (2.95) x 10^12 J | 200 MJ (232 MJ) | 41.6 W | 194 GW (197 GW) | 32 GW (33 GW) |
| 65 K, nitrogen | SCST-W12 (Theva AP) | 15 (23.5) | 15.8 kg (24.8 kg) | 37.5 kJ (41.4 kJ) | 16.7 kJ (18.4 kJ) | 27.1 MJ (29.9 MJ) | 2.41 (2.66) x 10^12 J | 190 MJ (209 MJ) | 41.6 W | 211 GW (213 GW) | 35 GW (36 GW) |
| 20 K, hydrogen, nitrogen shield | Faraday Factory (Theva AP) | 2 (4) | 2.1 kg (4.2 kg) | 21.9 kJ (28.2 kJ) | 9.8 kJ (12.5 kJ) | 15.8 MJ (20.3 MJ) | 1.41 (1.81) x 10^12 J | 111 MJ (142 MJ) | 41.6 W at 70 K and 7.1 W at 20 K | 337 GW (350 GW) | 69 GW (72 GW) |

**The field coils' tape for the last table** (both sides of the sled; best measured, Theva AP in brackets; FORMULA on an ASSUMED pack): at 77.5 K 40 kg on a meter of sled on SCST-W12 (71 kg); at 65 K 11 kg (17 kg); at 20 K 1.1 kg on Faraday Factory (2.4 kg).

The stator's traveling field is steady as seen from the sled, so it leaves no heat in the field coils. What reaches them is the ripple of a winding of 4.4 coils to a pole and of the inverters, and the change as their own current is lowered. NOT WORKED OUT.

## Part F. One table, for Paul's rulings

Every figure in this table comes from Parts A to E above or from the round named in the row. Nothing here is a new run. Where a figure rests on a tape's critical current it is given on the best measured tape for that winding, with the Theva AP tape in brackets. "Plants" is the compressor power by the looked-up large plants of round 44, with the heat given up at 400 K. "Book's rule" is the book's 5% of the ideal against 400 K. The heaviest launch is the design launch, 5,000 t to 30 km/s over the casing, with the coast back and the braking: 257 minutes in flight on the mixed arrangement's sled.

| Cold part | Where it is, and over what length | Temperature and cryogen | Carried and used up, or in a loop | Its heat for a launch | Compressor power, or cryogen used | What a factory has to supply |
|---|---|---|---|---|---|---|
| **The sled's bearing magnets** (they face the ladders in the two walls) | On the sled: the heavy magnets along 240 m under the spacecraft, lighter ones along the other 9,760 m | 20 K, liquid hydrogen, inside a shield cooled with nitrogen (Paul's ruling of 16 December for one kind of sled) | Carried. It boils in flight and is either let go to space or caught in a bladder and made liquid again at the loading place | Through the cryostats' walls and straps, for the whole sled, on round 50's carried row (Theva AP, margin 2.0, 576 kg of magnets on a meter under the spacecraft): 1.70 kW at 20 K and 28.8 kW at the shield, or 34.1 kW with no shield. In the 257 minutes of the heaviest launch that is 26 MJ at 20 K and 445 MJ at the shield. On the best measured tape (Faraday Factory, 303 kg on a meter): 1.61 kW and 27.1 kW | Heaviest launch: 59 kg of hydrogen and 2.23 t of nitrogen behind the shield (best measured tape: 55 kg and 2.08 t), or 1.18 t of hydrogen with no shield. A light launch (500 t to the Moon): 20 kg and 0.76 t | For a day of seven of the heaviest: 0.41 t of hydrogen, from 3.7 to 5.9 t of water, or none if the gas is caught; and 15.6 t of nitrogen, which has to be caught and made liquid again. With no shields: 8.3 t of hydrogen, 74 to 118 t of water, 22.9 MW (2.8 MW if the gas is caught) |
| **The sled's motor field coils** (they face the stator, sideways) | On the sled's two flanks, along 9,750 m | The book: 77 K, liquid nitrogen. This round's reading: 20 K on the sled's hydrogen, inside the same nitrogen shield | Carried. The book keeps their nitrogen in a closed system on the sled | 22.7 kW through their cryostats by the book's own figure (1.3 t of nitrogen in its 190 minutes), 350 MJ in the 257 minutes. The heat the stator's ripple leaves in them: NOT WORKED OUT | On nitrogen: 1.76 t boiled in the heaviest launch. On hydrogen behind the shield: 39 kg of hydrogen more, and the same 1.76 t of nitrogen at the shield [ASSUMED: the same wall]. Tape: 1.1 kg on a meter of sled at 20 K against 40 kg at 77.5 K (Theva AP: 2.4 kg against 71 kg) [FORMULA on an ASSUMED pack] | Nitrogen: nothing new, it is caught and made liquid again. Hydrogen: 0.27 t more a day for seven of the heaviest launches, made at the loading place |
| **The stator, all around the ring** | On the casing, in the two walls of the sled's channel: 44,473 km, 88,946 sites of 500 m | 70 K, liquid nitrogen under pressure (the book's 0.4 atm leaves no room to warm) | In a closed loop through the cold plant of each site. Nothing is used up | Launch with braking: 28.5 MJ a site, 2.54 x 10^12 J around the ring (33.2 MJ, 2.95 x 10^12 J). Standing, whatever the tape: 41.6 W on a meter, 20.8 kW a site, 1.85 GW around the ring, with the leads rated for a fifth of the current [ASSUMED] | For a day of seven: 32 GW by plants, 194 GW by the book's rule (33 GW, 197 GW). With no launches at all: 29 GW and 174 GW. On hydrogen at 20 K it would be 69 GW and 337 GW (72 GW, 350 GW) | The first fill: 2.24 Mt of nitrogen for 0.06 m2 of channel [ASSUMED], 373,000 t for each 100 cm2, which is 22,000 trolley loads. The make-up for leaks: NOT FOUND for a long cold loop; at a tenth of the fill a year it is 6 loads a day. Nitrogen cannot be made on the ring |
| **The coils at the loading place** | On the casing, in the floor between the walls, at the one loading place: 10.8 km for this sled, 11.1 km if the empty sled is to stop on it | This round's reading: 20 K, hydrogen, inside a nitrogen shield. Round 44 had 70 K, nitrogen | In a closed loop at the loading place's own plant | Standing: 202 kW at the shield and 9.5 kW at 20 K. On nitrogen at 70 K: 201 to 209 kW. The heat a start leaves in the floor's tape: NOT RUN | Hydrogen: 4.05 MW by plants, 22.7 MW by the book's rule. Nitrogen: 3.2 to 3.3 MW and 19 to 20 MW. Floor on hydrogen: 15 t with 6 t of tape (32 t with 14 t). On nitrogen: 193 t with 84 t of tape (304 t with 132 t) | Hydrogen: a first fill of 2.3 to 62 t [ASSUMED bracket for the loop's cross-section] and the shield's nitrogen. Both are made or stored at the loading place, where the sled's hydrogen is made already |
| **The alternative: coils in the floor all around the ring** (Paul's arrangement; round 44's figures on round 44's tapes, not sized again here) | On the casing, in the floor, all around: 44,473 km | Round 44 carried 30 K inside a nitrogen shield; 70 K on nitrogen is its other row | In a closed loop | A launch leaves 2.6 GJ in the tape around the ring at 30 K, and 141 GJ at 70 K (round 44 Part B). Its standing heat is in round 44 Part C | 30 K: 0.49 kW on a meter and 22 GW by plants, 2.9 kW on a meter and 130 GW by the book's rule; track 339 kg on a meter. 70 K: 0.40 kW on a meter and 18 GW by plants, 106 GW by the book's rule; track 2,965 kg on a meter | The fill of a floor all around was NOT WORKED OUT in round 44 or here. It is a second loop of the ring's length beside the stator's |

### The reading: which cryogen each part should have, and why

**The sled's bearing magnets: hydrogen at 20 K, behind a nitrogen shield.** They are the only part that needs high field. Rounds 42 and 45 found that no magnet closes at 70 K for the full load, and round 50 sizes them at 20 K on the measured tapes. Its carried row lies at 9.1 T, beyond the 8 T that was measured on the Theva AP sample, and rests on the maker's curve there. Its row inside 8 T has four walls and nearly twice the cold surface, and would boil about 1.8 times as much. The small magnets that face the floor are counted in neither: their cold surface as laid out is four times that of the bearing's magnets (Part E item 1), and that needs a ruling of its own. Hydrogen is carried and boiled, so what counts is the mass boiled in a flight, and a shield cuts that twentyfold. The price is that the shield boils nitrogen, which cannot be made on the ring, so the shield's nitrogen has to be caught and made liquid again.

**The sled's motor field coils: the same hydrogen, inside the same shield.** They make only 0.10 T at the gap and do not need 20 K for their field. But Paul has ruled one kind of sled, and at 20 K their tape is a thirtieth of what it is at 77 K on the same sample. On the Theva AP tape at 77.5 K the tape alone is 71 kg on a meter of sled, more than twice the book's 30 kg for the coils with their formers. That sizing is a formula on an assumed pack, so the reading is [SPECULATIVE] until the coils are sized by a tool. Two things are open either way: the heat the stator's ripple leaves in them, and the book's two statements about them (persistent mode, and a field that is lowered during the launch), which cannot both hold.

**The stator: nitrogen at 70 K, in a loop under pressure.** Nitrogen suffices. The tape has margin: the turn reaches its limit at 77 to 78.5 K. A launch with its braking warms the fill by two thirds of a kelvin. And colder does not pay. At 20 K the launch's heat falls to a little over half, but each watt costs four to six times as much to lift, and the compressor power for the day rises 1.7 to 2.2 times. The fill is where nitrogen is heavy: 2.24 Mt for the channel assumed here, against 190,600 t of hydrogen whose water weighs about as much. Hydrogen in a loop this long is not ruled out by the metals (Part C item 4), but it has 88,946 plants with joints in each, on a gas whose long-time test has not been done. Nitrogen has none of those questions. So Paul's "if LN2 suffices for that job, then great" is the answer: it does.

What the stator does need, whatever its cryogen, is a cold budget. The book's Table 14.2 has no insulation, supports or leads for the mass driver's stator. With them, each site carries 20.8 kW standing, against 11.9 kW of spare in the book's plant. Nine tenths of the stator's cold load on a day of seven launches is that standing heat, not the launches.

**The coils at the loading place: hydrogen at 20 K, behind a nitrogen shield.** This is the one place where hydrogen in the track pays. The floor is short, it stands next to the plant that already makes the sled's hydrogen, and at 20 K it needs a sixth to a tenth of the tape: 32 t of floor in place of 304 t on the Theva AP tape. The price is 0.9 MW more compressor power by the plants' figures. The warm casing under it does not load its cold: in the working ring the wall under the floor is at 254 K, and the leak is a fifth less than round 44 took.

**The alternative with coils in the floor all around.** It would put a second cold loop of the ring's length beside the stator's, at 30 K to keep its tape and its heat down. That is 22 GW more by the plants' figures and 130 GW more by the book's rule, on round 44's figures. The mixed arrangement needs none of it: its ladders are aluminum and not cold.

**To Paul's question, "The question is if there is also plenty for the tracks."** For the track of the mixed arrangement the question does not come up for hydrogen. The stator is on nitrogen, the ladders are not cold, and only the 10.9 km floor is on hydrogen, with a fill of tens of tonnes. For nitrogen all around the ring, the power is there with a wide margin. What is scarce is the lift up the anchor lines for the first fill, and nobody has measured how much a cold loop of this length loses in a year.

**On the tapes.** The Theva AP rows are the ruled ones. The best measured tape is a different one for each part: the Faraday Factory sample at 20 to 50 K, the Shanghai Creative SCST-W12 sample at 65 and 70 K in the stator's and the floor's low fields. Each is one sample, and the Faraday Factory sample is exceptional (Babouche and others 2026 measured a Faraday Factory tape that carries about a third as much at 20 K and 7.5 T). The cryogen counts for more than the maker: the Theva AP tape on hydrogen needs a sixth of the tape that the best measured tape needs on nitrogen at 70 K.

## What was not run, and what is not shown

### The stator

1. **The winding as a whole in three dimensions.** A turn is run as a long straight bar in the field of its region. The corners where an active side turns into a leg, the crossings of the three phases in the end bands, and the ends of a coil are not in it.
2. **The voltage law at 2,500 Hz.** The tape's law is measured near 1 microvolt for a centimeter. At 2,500 Hz the run uses it at fields ten thousand times that. Whether the tape follows the same law there is NOT KNOWN. The figures carried are the critical-state ones, which do not rest on it. No measurement of a REBCO tape or stack at 2 to 3 kHz was found on an opened page (lookup T7); the highest found was 576 Hz, on a coil of insulated tapes.
3. **Coupling through the solder.** Thirty tapes soldered face to face are taken as free to share current at once. The time the current takes to cross from tape to tape through the solder and the Hastelloy was not worked out, and no measurement of a soldered stack against single tapes was found (T7). If the tapes share slowly, the outer tapes carry more and the heat is higher.
4. **Eddy currents in the bar's metal with the superconductor's screening in.** The figure carried takes the field through every tape whole (the high side).
5. **Harmonics** of the inverter's current and of a winding with 4.4 coils to a pole. They put fields at higher frequencies on the tape and on the sled's coils.
6. **The voltage and the force the bearing's magnets put on a stator coil,** with the field of Part B item 3 summed over a coil. Round 43's 22 kV at 3 m was from an estimate of the field that is far too high; the corrected voltage was not worked out.
7. **The stator's field at the ladder beyond a meter or two** with the stator's real height (Part B item 4 uses the slowest fall-off).
8. **A design of the cold jacket** in glass fiber: whether it holds the liquid, its mass, its channels. The cross-section of cryogen (0.06 m2 for each meter of ring) is ASSUMED.
9. **A shield of strips** in the stator's face for a winding below 70 K, and its mass.
10. **The leads.** Their number and rating are the largest unknown of the stator's cold. Nothing here says how coils are grouped on inverters, or whether leads can be rated for a fifth of the current.
11. **The wall's temperature after the deployment.**
12. **The sled's motor field coils.** No tool in the repository gives their heat, their field at the winding, or their temperature. They are not worked out here.
13. **A quench** of a stator coil, and a coil that loses its cooling.

### The cryogen loops, the loading place's coils, the sled's hydrogen and the factory

- No run in time or field calculation of any cold part. Every heat figure is FORMULA on looked-up fluxes and on round 44's and round 45's areas.
- The heat that a start leaves in the floor's tape at the loading place (the current run up and down, the sled's magnets crossing at under 120 m/s).
- The cool-down of the stator and of the floor from the casing's temperature, and how liquid is moved along a loop of 44,473 km from the places where it comes up.
- The stator's cold box. Its cross-section of liquid and its outer wall are read from the stator helper's `stator_key.json`, where both are ASSUMED. Its heat figures are read from the same file and are the stator helper's, on the Theva AP tape. The tool says in its log whether it read them or fell back on stand-ins.
- The sled's bearing magnets were not sized here. Part E carries round 50's row (Theva AP at 20 K, margin 2.0) as its file gives it, heat and cold surface included. That row's winding lies in 9.06 T, beyond the measured 8 T.
- The launches on round 50's sled. The heaviest is read from round 50's own run. The crewed launch and the light launches were not run again on its 9,015 t sled; they are the runs on round 44's 8,996 t sled.
- Any figure of mine beyond the measured field of a tape. None was needed: the floor and the sled's floor-facing magnets lie in 0.1 to 0.7 T. Round 50's bearing magnets are beyond it, as said above.
- The floor's field direction at the tape. Round 44's floor gives a field and no direction. The lowest value over all angles is carried; the direction was worked out for the winding's own field only.
- A tape's own thickness and mass. Every tape is given round 37's thickness and round 43's 8.2 g for a meter.
- A sled shorter than 10 km for the light launches.
- The magnets that face the floor, on the sled: their cryostats are counted on the layout as it stands and not sized.
- Leads for the floor that are disconnected between starts.
- A store of liquid hydrogen in orbit: its leak is taken from tanks on the ground.
- What the upper face of the floor's cold box sees. The wall under it is taken from the book; the rest is left at 300 K.
- A second fed floor part of the way around the ring, which would cut the light launches' coast.

### The lift and the hand-over

1. Roll about the track's line, and the sled's stretch along the track. The speed along the track is the launch's own, the same for every piece.
2. The casing as a body that moves, and walls or a floor that are not straight. Round 45 ran the walls' waves from 120 m/s up; they are not in these runs.
3. The floor in lengths. Its current follows the sled exactly here. A length switched late, a length that fails, and the heavy floor's current as the spacecraft's stretch leaves each length were not run. Nor was a trim of the floor's current by the measured height.
4. The motor's force across the track by a field calculation. It is round 43's Q5 formula on `lsm_simulation.py`'s thrust and angle. Whether the stator's supply can turn each 100 m by itself, the control's effect on the sled's speed, and the change of the motor's own pull when the control acts were not worked out.
5. Anything above 320 m/s in time. The hold across the track from there to the release is by formula (the table along the launch), and the passage through the orbital velocity across the track is still not run in time.
6. The spacecraft at the rear of the sled, where the book has it. These runs have it at the middle, as round 37's V3 has it. The frame's reach is 3 to 92 m, so the place makes little difference to these results; the floor's heavy stretch would move with it.
7. A spacecraft whose weight is not even along its length, and a mass known only to half a percent (which is 2.8 mm of height on the floor).
8. Round 42's rails with the hand-over at 145 m/s, heavier spacecraft, a sled on nitrogen, and other margins.
9. The empty sled's braking from 30 km/s down to 230 m/s in time, and any designed remedy for its bounce. The loaded sled above 200 m/s with the ladder's currents in time: by the table of the bounce it dies at every speed, and round 45 ran it with the steady push.
10. The ladder's higher waves as circuits of their own, the first and last cells under each stretch of magnets, the strands' eddy heat (nothing at these speeds), and the warming's effect on the resistance.
11. Faults other than the three asked for: a stretch of stator lost, a sensor lost, a magnet that goes normal at the loading place.

## Every assumed figure

### The stator

| Figure | Value | What it does |
|---|---|---|
| The field along a tape's face does not lower its critical current | | Sets the turn's limit. The low bound (the whole field counted) is run once in Part B item 1 |
| The tape at 65 K | between the measured 60 K and 70 K, by the logarithm | Part C item 1's 65 K row |
| The tape above 77.5 K | a straight line to nothing at 92 K, as round 44 | The temperature at which a turn reaches its limit |
| The band's own field in the end runs is in step with the turn's current | | The end runs' heat (they are 60 % of the tape) |
| The bearing's field acts on all 10 m of half a turn as on the active side | | The high side of Part B item 3's heat |
| The stator's 2 m of height starts at the deck | | Where the bearing's field is taken |
| A light spacecraft | 500 t | Part A's light launches |
| The vacuum box around each side of the stator | 3.2 m by 1.2 m, 17.6 m2 on each meter of ring | The insulation's leak, in proportion |
| The box's whole outer wall is at the casing wall's temperature | | Part D item 2 |
| The cryogen in the loop | 0.060 m2 for each meter of ring: 5 mm of liquid over a developed length of 6 m on each side | How far a pass warms the liquid; the other helper's fill |
| A lead rated for a fifth of the coil's rms current | 295 A | The leads' heat, in proportion. At the full rating it is five times as much |
| Each coil has its own pair of leads | 1.46 pairs on each meter of ring | The same |
| The strap's leak goes straight with the wall's temperature | | Nothing that matters |
| The insulation has 30 foils | as round 44 | The foils' drag and heat in Part B item 2 |
| Formers, jacket and supports at one tape mass | 31.7 kg on each meter | Only the "about 63 kg" of Part A item 1 |
| The heat of a launch other than the tape's is the same at every temperature | | Part C item 2's rows below 70 K |
| The exponent of the tape's voltage law | 20 (looked up: 15 to 25) | The "voltage law" figures only |
| The rule for the tapes in a turn | the worst tape at half of its limit | The tape on each meter and the share in the tapes table |
| On a measured tape, the lower of the two sides of the normal at the field's angle | | The same |
| A loop of the sled's field coil is a pack one 12 mm tape wide; lowest current over all angles | 0.59 T at the tape | The field coils' tape, in proportion |

### The cryogen loops, the loading place's coils, the sled's hydrogen and the factory

| Figure | Value | What it does |
|---|---|---|
| Cross-section of cryogen in the stator's loop, both sides together (the stator helper's, in `stator_key.json`; the tool's own stand-in if the file is missing is 0.04 m2) | 0.06 m2 | Sets every mass of Part C item 3 in proportion. Results are also given for each 100 cm2. |
| Pressure of the liquid in a loop | 0.3 MPa | Sets the densities (to under 1%) and hydrogen's room to 24 K. |
| Share of the fill lost in a year, beside the LHC's 30, 25 and 16% | 10% and 1% | The make-up of Part C item 3. |
| Every tape has round 37's thickness and round 43's 8.2 g for a meter of 12 mm | | Every tape mass and every tape length in Part D and for the sled's floor-facing magnets. |
| The tapes lie flat in the floor's coil side | | The direction of the winding's own field at the tape (across it). The carried figure, the lowest over the angles, does not rest on this. |
| One sample stands for each tape | | Every figure on a measured tape. The Faraday Factory sample is said to be exceptional. |
| The cold windings' tape is slit so that a turn carries 164 A (heavy) and 320 A (light), as in round 44's 70 K floor | | The carried heat and power of the 30 K and 20 K floors; unslit, the leads add 55 to 175 kW. |
| Posts under the floor: 0.30 m long, at a quarter of 1,100 MPa (round 44) | | The posts' leak, under 1 kW in all. |
| A pair of leads for each 25 m of floor, for one turn's current (round 44) | | 12 to 187 kW of the floor's heat, by the tape and by whether it is slit. |
| The plants' share of the ideal at 65 K is that at 70 K | 30% | The 65 K row of Part D item 1. |
| The plants' share of the ideal holds at any radiator temperature | 30% at 70 K, 20.6% at 20 K | The heat pump table of Part E item 4. |
| Glass and epoxy's conductivity above 300 K is its value at 300 K | | The posts with the wall at 335 and 345 K. |
| The floor's leads have their warm end at 300 K | | The leads do not change with the wall. |
| The upper face and sides of the floor's cold box see 300 K | | The "under only" column of Part D item 2. |
| Liquid in the floor's cold box | 30 cm2 to 800 cm2 | The floor's fill, 27 to 730 t of nitrogen or 2.3 to 62 t of hydrogen. |
| The light launch | 500 t to the Moon on the full 10 km sled | Parts E2 to E4. |
| Light launches in a day | 24, 100, 300 | Part E item 2. |
| Caught hydrogen comes back at 77 K; the liquefier works at the same share of the least work as plants as built | | 8.1 kWh/kg in place of 11.5. |
| The motor's field coils on hydrogen take the same 22.7 kW; behind a shield, a twentieth of it at 20 K | | 0.79 t or 39 kg of hydrogen more in the extreme launch. |
| The floor-facing magnets on the sled: each coil side in its own cryostat, 20 mm wall | | 102,000 m2, not carried into the tables. |
| The new LC-39B sphere's leak goes with its surface, 46% under the old sphere's | 305 W | The power to keep a large store. |
| Sleds standing at the loading place as a mean | 1 | Part E item 4. |
| The shield's nitrogen is warmed to 300 K in its bladder | | Its liquefier's heat. |
| The stator's standing heat and its heat in a launch are the stator helper's (its own assumed figures are listed in its section) | 41.6 W on each meter at 70 K; 33.2 MJ and 20.3 MJ for each site and launch | Part C item 3's store of heat and Part E item 4's stator table. |
| The sled's bearing magnets are round 50's carried row: Theva AP at 20 K, margin 2.0, two walls, its field of 9.06 T taken from the maker's curve above 8 T (round 50's own assumed figures are in its report) | 34.1 kW with no shield; 1.70 kW and 28.8 kW behind a shield | Every hydrogen and nitrogen figure of Part E. The row inside 8 T (four walls) would make them about 1.8 times larger. |
| The crewed and the light launches take the same time on round 50's sled as on round 44's | 0.2% lighter loaded | The light launch's 87 minutes. |

### The lift and the hand-over

| Figure | Value | What it does |
|---|---|---|
| The sled rests this far below the middle line | 60 mm (round 44) | sets the length of the lift; the time to within 1 mm grows with it |
| Give of the rests, and their friction | 2 mm (60 rad/s); 0.3 | holds the standing sled across the track until it lifts |
| Share of the frame's 250 kg/m in its chords | half | E I; a tenth and ten times were run and change nothing |
| The frame's depth and width | 1 m and 8 m | E I toward the floor and across the track |
| The spacecraft's own stiffness | stiff over the 240 m, or none | none: stretches of 50 m are needed, and the end magnets are not carried |
| The spacecraft's place on the sled | the middle (round 37) | where the floor's heavy stretch lies |
| The floor's current follows the sled exactly | | no error at the ends of the spacecraft's stretch |
| Floor's current up over | 2 s (round 44) | 10 s gives the same creep |
| Time between the floor's current and the thrust | 40 s | the offset left at the start: 0.95 mm |
| Carriers' spring and damper | round 45's: as stiff as the ladders at the release, damper time 26.7 ms, for both stretches of magnets | answer the ladders' feeding of the bounce |
| The control law across the track | -(Kp y + Kd y'), Kp 3 times the push off the middle, 0.7 of critical | the hold across the track |
| Delay of the control | 5 ms | 20 ms holds, 50 ms is not sound, 100 ms fails |
| Length of one stretch of stator | 100 m | below about 75 m is needed under a spacecraft that is not stiff |
| The frame's own damping | 1% of critical at 50 Hz | with the 100 m, stops the control feeding short bending waves |
| Thrust given up at the limit of the control | a tenth | 3.63 kN on a meter under thrust |
| Each stator stretch can be turned by itself, and can pull with no thrust | | the centering mode before the lift |
| The empty sled's heavy magnets run down to a tenth | | the only run in which the empty sled comes back |
| Hottest metal over the mean | 1.28 and 1.61, from the wave-by-wave ladder at 100 m/s | the hottest figure in the tables |

## Book checks (reported, nothing edited)

The checks are in three lists, as the three parts of the round were worked. Each is numbered within its own list.

### From the stator

1. **Chapter 14, Section 14.5:** "Over the whole design launch the stator tape takes 5.7 x 10^12 J, 0.12% of the launch energy, which is 64 MJ for each site as a mean." And Section 14.6: "64 MJ for each site ... 97 MJ with the braking". These are `lsm_simulation.py`'s figures for the 10,250 t sled. For the mixed arrangement's sled the same program gives 5.03 x 10^12 J, 56.6 MJ and 81.7 MJ. With each turn taken as the bar of 30 soldered tapes that it is, this round finds 1.76 x 10^12 J for the launch, 19.7 MJ for each site and 28.5 MJ with the braking, with everything else that a launch leaves in the cold counted. Those are on the best measured tape at 70 K (SCST-W12, 21 tapes in a turn). On the Theva AP tape, with 34 tapes in a turn, it is 2.04 x 10^12 J for the launch, 23.0 MJ for each site and 33.2 MJ with the braking.
2. **Chapter 10, "LSM versus LIM":** "The waste heat is in the stator tape. For the design launch it is about 0.12% of the launch energy, nearly all of it hysteresis". The share stands in size. The statement that the waste heat is only in the tape holds only if nothing in the stator's face is a whole sheet of metal (Part B item 2).
3. **Chapter 14, Section 14.5:** "The hysteresis in the stator tape during that pass is large while it lasts, about 21 MW for the site ... and leaves 6.9 MJ." By this round a pass at 30 km/s leaves 1.6 MJ on a site (Theva AP: 2.0 MJ), and a pass below 5 km/s 47 MJ (54 MJ). The pass that matters is the slow one near the loading place, not the fast one.
4. **Chapter 14, Section 14.5:** "On that spare the plant carries about ten of the heaviest launches a day with their braking." The spare is 11.9 kW a site. The book's Table 14.2 has no line for the mass driver's stator: not its insulation, not its supports, not its leads. With the box ASSUMED here the insulation alone takes 8.8 kW a site at a wall of 300 K (4.8 kW at 254 K), and leads rated for a fifth of the current take 12 kW more. On those figures there is no spare for any launch, and the plant of a site has to be larger by about 11 kW for a day of seven.
5. **Chapter 9, Section 9.5,** on the LIM's coil: "The coils are housed in tubing that circulates liquid nitrogen at 70 K and 0.4 atm."
   **Section 9.11:** "The HTS coils, their cryogenic plumbing, and their mounting are much the same for the two motor types." **Chapter 14, Section 14.3:** "at 0.4 atm it boils at 70 K". For the LSM's stator two things follow. Metal tubing around each turn takes heat from the sled's field (Part B item 2). And at 0.4 atm the liquid has no room to warm: the heat of a pass boils it in the winding. The loop has to be under pressure.
6. **Chapter 10, "One Pole Pitch for the LSM":** "The heat in the tape is held down by standing the 3 mm tape on edge, by using tape without a copper layer, and by winding the coils of the sled for a smooth field." All three stand. A fourth belongs with them: nothing in the stator's face may be a whole sheet of metal, the insulation's foils included.
7. **Chapter 14, Section 14.5:** "Its field coils are superconducting magnets in persistent mode" against **Chapter 10:** "Above that the controller lowers the sled's field and the stator's current together." A coil in persistent mode keeps its current. To lower the sled's field from 0.10 T to 0.049 T during a launch the field coils have to be driven. The two statements do not agree. The stator's heat at high speed rests on the lowered field.
8. **Chapter 9, Table 9.5** has the stator's tape as 30 soldered layers of 3 mm tape without copper, standing on edge, 31.7 kg for each meter of ring. With the bar's own field counted, the rule of half the limit for the worst tape asks for 34 layers of the Theva AP tape at 70 K, 35.9 kg on each meter. With 30 layers the worst tape works at 0.57 of its limit. The figure is the tape alone; the book gives no mass for the stator's formers, jacket and box.

   **Chapter 10, Section 10.1, and Table 10.2:** the sled's field coils at 77 K, 30 kg on each meter in the sled's mass. On the Theva AP tape at 77.5 K the coils' tape alone comes to 71 kg on each meter by the sizing of this round (an ASSUMED pack); at 65 K it is 17 kg and at 20 K 2.4 kg.
9. **Chapter 14, "A colder option":** "The gain is of little use to the levitation and LIM coils, whose cold load is set by the hysteresis and the leak rather than by the tape." This round finds the same for the mass driver's stator (Part C item 2).
10. **Round 44 Part B item 4** (not the book) passed the insulation's foils as thin enough, at tens of nanometers of aluminum. Not under a row of alternating poles; see Part B item 2.
11. **Round 45 Part D item 3 and round 43 Part D** (not the book): 22 kV in a stator coil with the bearing's wall 3 m away, from a field falling as exp(-pi x / 2 m). The field falls about 15 times for each meter, not 4.8 times, because the magnets are split: at 3 m it is 0.0004 T, not 0.084 T.

### From the cryogen loops, the loading place's coils, the sled's hydrogen and the factory

1. **Chapter 14, Section 14.5** (`Vol_III_Ch14.md` line 110): "How far the nitrogen warms while that heat waits to be removed has not been worked out." It can be worked out once the stator's cold box has a size. With 0.06 m2 of liquid for each meter [ASSUMED], the book's 97 MJ of a design launch with its braking would warm a site's 25.2 t of nitrogen by 1.9 K if no plant runs. With the stator helper's 33.2 MJ (Theva AP tape) it is 0.65 K, and 1.5 K at the worst site.
2. **Chapter 9** (`Vol_III_Ch09.md` line 169): "The coils are housed in tubing that circulates liquid nitrogen at 70 K and 0.4 atm." The book gives no size for the tubing and no nitrogen inventory for the ring, for the stator or for the levitation and LIM coils. Each 100 cm2 of liquid nitrogen for each meter of ring is 373,000 t around the ring, 3,700 trolley loads of 100 t. The 0.4 atm is right: NIST has 38.5 kPa for nitrogen boiling at 70 K.
3. **Chapter 14, opening** (line 5): "a real cryocooler reaches about 5% of it." Round 44 looked up plants at 20 to 40% of the ideal. One more, as built: the St. Petersburg cable's plant gives 12 kW at 66 K for no more than 300 kW, which is at least 14% of the ideal against 300 K [G10]. The book's 5% is on the safe side by three to six times.
4. **Chapter 14, Table 14.2 caption**: "the output of a radiator at 400 K with an emissivity of 0.9", 1,306 W/m2. The tool reproduces it, with the table's 3.14 MW and 2,429 m2. A measured white radiator paint (Z-93P) is 0.92 [G6]. The book's figure stands.
5. **Chapter 14, Section 14.2** (line 43): "The small difference between the casing interior and the 70 K coils also keeps the heat leak through the coil insulation small." Borne out, with a figure. By the LHC's insulation formula a wall at 254 K leaks 0.54 of what a wall at 300 K does, and a wall at 335 K leaks 1.51 times as much.
6. **Chapter 14, Section 14.3** (line 79): "at 0.4 atm it boils at 70 K, and at 63 K it freezes." Right: 38.5 kPa at 70 K, and the triple point is 63.151 K (NIST).
7. **Chapter 10** (line 139) and **Chapter 14** (line 116): the sled "carries its own liquid nitrogen, 50 tonnes in a closed system, and a launch to 30 km/s evaporates about 1.3 tonnes of it". That is 22.7 kW for 190 minutes. Nothing in `lsm_simulation.py`, `lsm_config.py` or `lsm_physics.py` produces the 1.3 t. For the mixed arrangement's sled, with its coast back to the loading place, the same heat boils 1.76 t. The book's sled has no hydrogen. The sled of rounds 42 to 50 carries bearing magnets at 20 K, which the book's sled does not have; on round 50's Theva AP magnets they boil 1.18 t of hydrogen in the heaviest launch with no shield.
8. **Chapter 10** (line 159): "The scheduling of launches is beyond the scope of this book." So the book has no usual rate of light launches, and **Chapter 19** (line 61) speaks of "hundreds of sled passages a day". At hundreds of light launches a day on full-length sleds, the sleds' hydrogen is 40 to 120 t a day with no shield (round 50's magnets, Theva AP at 20 K).
9. **Chapter 10** (line 155): "A light load does not need the whole 10 km sled either." It also matters for the cold. On the full sled a light launch to the Moon boils a third of what the extreme launch boils. The sled's heat goes with its length and its time in flight, not with its load.
10. **Chapter 11, Table 11.2** (line 53): a trolley line is "for a 100 t load". The book gives no figure for what the anchor lines lift in a day. This section counts trolley loads and cannot say how long they take.
11. **Chapter 8** (lines 157 to 160): 156 GW for the cold plants and about 900 GW for export. The sleds' hydrogen is 1 to 330 MW. On the stator helper's heats (Theva AP tape), a nitrogen stator all around the ring is 33 GW by the plants' figures and 197 GW by the book's rule at seven of the heaviest launches a day, and a hydrogen stator 72 GW and 350 GW. By the book's rule either is more than the book's whole cold budget, because the stator's standing heat (41.6 W on each meter, 20.8 kW at a site) is not a line of Table 14.2.
12. **The book's tape: Theva AP at 70 K for the casing's coils** (Chapter 6, Table 6.2; Chapter 14, Section 14.3: "The measured critical current of the Theva tape"). The repository's 70 K file that round 44 used for the casing's tape is rows of the database's Theva AP sample (THV202). At each field it is the lower of the value with the field across the tape and the value with the field along it. The sample's lowest value over all angles lies near 30 degrees and is 4 to 7% lower at 0.3 to 1 T, 5 to 8% lower at 2 to 3 T, and 18% lower at 5 T. A winding of the book that was sized on that file and whose field is not straight across or straight along the tape is that much light. For the floor at the loading place it is 6%: 304 t in place of 290 t.
13. **The book's tape against the others, at 70 K.** At 70 K and 0.67 T the Theva AP sample carries 290 A for each centimeter at its lowest angle. Three other samples in the database carry more there: Shanghai Creative SCST-W12 445, Fujikura FYSC 405, Faraday Factory Japan YBCO 365. So for a low-field winding at 70 K the book's tape is not the best that has been measured, by a factor of 1.5. At 20 K and 0.70 T the Faraday Factory sample carries 2.2 times the Theva AP sample. Each is one sample.

### From the lift and the hand-over

1. **`Vol_III_Ch10.md` line 103:** "δ (delta) is the load angle between the two field patterns, held at 60° for a stability margin (Section 9.3)." `lsm_simulation.py` agrees. Round 43 Part W's figures for the motor across the track were worked at 30 degrees. At 60 degrees the motor's own pull off the middle is a third of round 43's, and its most force across the track with no thrust is 9.6 kN on a meter and not 16.7.
2. **`Vol_III_Ch10.md` line 137:** "Electrodynamic suspension is ruled out for the sled. It gives no lift at rest, and its drag rules it out at 30 km/s (Section 7.4)." The mixed arrangement is that kind of bearing with a floor added for the rest and the slow start. This item shows what "no lift at rest" costs there: a fed floor 10.8 to 11.1 km long, a lift of about 40 s, and a hold across the track that is control and nothing else until the ladders carry. If the chapter is to take up the mixed arrangement, the sentence has to change, and these are the figures for it.
3. **`Vol_III_Ch10.md` line 196:** "The spacecraft rides at the rear of the sled, because the sled pulls it". Round 37's V3 has it at the middle, so that the frame can spread its pull both ways, and rounds 42 to 45 and this item follow round 37. For the loading place the difference is where the floor's heavy stretch lies. The two should be made to agree.
4. **`Vol_III_Ch10.md` line 186:** "The mass of the loaded sled, known to half a percent an hour before the launch begins." On a floor of held current, half a percent of the weight is 2.8 mm of height. That is harmless (3% was run and held), but the floor's current should be trimmed by the measured height and not only set from the mass.
5. **`Vol_III_Ch10.md` line 135:** "The frame is rated for an outward load of 13 g." The book gives the frame a strength and no stiffness. This item needs its stiffness and had to assume it. With 250 kg on a meter the frame carries a load to its neighbors over tens of meters, so nothing in the book should lean on the sled as a stiff body. The same line has "liquid nitrogen"; the sled's magnets here are at 20 K, which is the other helpers' matter.
6. **`Vol_III_Ch10.md` line 175:** "While the spacecraft stands parked, the loading station carries its weight." In the mixed arrangement the sled rests on the floor's rests 60 mm low, and the floor's coils take the weight for about a minute before the start and for the first 13 s and 781 m of the launch.
7. **The book does not have the sled's hold across the track.** Chapter 10 has no force across the track for the motor, and neither has `lsm_simulation.py`. If the mixed arrangement goes into the book, the hold across the track needs its own paragraph: control by the motor from before the lift, and no hold from the ladders for most of the sled below 11 km/s.

## References

The references are in three lists, as the three parts of the round were worked: S for the stator, G, T, C and K for the cryogens (C and K are blocks of rounds 44 and 45), and P for the lift and the hand-over. The words read on each opened page are in the lookup files named under Files.

### The stator (S)

[S1] Grilli, F., Pardo, E., Stenvall, A., Nguyen, D. N., Yuan, W., Gömöry, F., "Computation of Losses in HTS Under the Action of Varying Magnetic Fields and Currents", IEEE Transactions on Applied Superconductivity 24 (1), 78-110 (2014), DOI 10.1109/TASC.2013.2259827, arXiv:1306.6251. Opened: https://ar5iv.labs.arxiv.org/html/1306.6251 . Equations 35 (slab), 40 (strip in a field), 42 (round wire with current), 43 (strip with current), 45 to 47 (eddy loss and the split of the loss).

[S2] Norris, W. T., "Calculation of hysteresis losses in hard superconductors carrying ac: isolated conductors and edges of thin sheets", Journal of Physics D: Applied Physics 3 (4), 489-507 (1970), DOI 10.1088/0022-3727/3/4/308. Not opened; the formulas are as quoted in [S1].

[S3] Brandt, E. H., Indenbom, M., "Type-II-superconductor strip with current in a perpendicular magnetic field", Physical Review B 48 (17), 12893-12906 (1993), DOI 10.1103/PhysRevB.48.12893. Not opened; the formula is as quoted in [S1].

[S4] Wimbush, S., Strickland, N., Pantoja, A., "Critical current characterisation of Fujikura FESC 2G HTS superconducting wire", figshare, dataset (2021), DOI 10.6084/m9.figshare.15095703.v1; and the same authors, "Critical current characterisation of SuperPower Advanced Pinning 2G HTS superconducting wire", figshare, dataset, DOI 10.6084/m9.figshare.4256624.v3. Both in the collection "A high temperature superconducting (HTS) wire critical current database" (Robinson Research Institute). The data files were opened. The describing paper was not: Wimbush, S. C., Strickland, N. M., IEEE Transactions on Applied Superconductivity 27, 8000105 (2017).

[S5] Parma, V., "Cryostat Design", in Proceedings of the CAS-CERN Accelerator School: Superconductivity for Accelerators, Erice, 2013, CERN-2014-005, pp. 353-399, DOI 10.5170/CERN-2014-005.353, arXiv:1501.07154. Opened. Equation 30 and the measured figures round 44 carries.

[S6] Lemmon, E. W., Bell, I. H., Huber, M. L., McLinden, M. O., "Thermophysical Properties of Fluid Systems", in NIST Chemistry WebBook, NIST Standard Reference Database Number 69, https://webbook.nist.gov/chemistry/fluid/ . Opened (the data pages; the author list was not read on them).

[S7] Ekin, J. W., "Experimental Techniques for Low-Temperature Measurements: Cryostat Design, Material Properties, and Superconductor Critical-Current Testing", Oxford University Press (2006), Appendix A6.5a and A6.5b, pp. 575-576; alloy data from Clark, A. F., Childs, G. E., Wallace, G. H., Cryogenics 10, 295-305 (1970). The appendix tables were opened.

[S8] Ballarino, A., "Current Leads, Links and Buses", in the same proceedings as [S5], CERN-2014-005, pp. 547-558, DOI 10.5170/CERN-2014-005.547, arXiv:1501.07166. Opened. Table 1.

[S9] Wang, L., Li, L. K., Wu, H., Pan, H., Xu, F. Y., Liu, X. K., Jia, L. X., Green, M. A., "Design of Current Leads for the MICE Coupling Magnet", MICE Note 219, Lawrence Berkeley National Laboratory, OSTI 938525. Opened.

[S10] Tsui, Y., Surrey, E., Hampshire, D., "Soldered joints: an essential component of demountable high temperature superconducting fusion magnets", Superconductor Science and Technology 29, 075005 (2016), DOI 10.1088/0953-2048/29/7/075005. Opened. Table 2.

[S11] Sheldahl Flexible Technologies, "The Red Book" (thermal control materials catalogue), Rev E, 24 January 2020, Northfield, Minnesota. Opened. And Finckenor, M. M., Dooling, D., "Multilayer Insulation Material Guidelines", NASA/TP-1999-209263 (1999), https://ntrs.nasa.gov/citations/19990047691 . Opened.

[S12] Mayrhofer, R., Stipsitz, J., "Minimizing Eddy Currents in Superinsulation", Cold Facts (Cryogenic Society of America), 20 December 2013. Opened.

[S13] Kováč, J., Kopera, L., Pardo, E., and others, "Measurement of AC loss down to 25 K in a REBCO racetrack coil for electrical aircraft motor", Scientific Reports 12, 16454 (2022), DOI 10.1038/s41598-022-20625-6. Opened.

[S14] Sumption, M. D., Collings, E. W., Barnes, P. N., "AC loss in striped (filamentary) YBCO coated conductors leading to designs for high frequencies and field-sweep amplitudes", Superconductor Science and Technology 18 (1), 122-134 (2005), DOI 10.1088/0953-2048/18/1/020, arXiv:cond-mat/0410300. Opened in round 44 (lookup_sc.md S9).

[S16] Wimbush, S. C., Strickland, N. M., "A public database of high-temperature superconductor critical current data", IEEE Transactions on Applied Superconductivity 27, 8000105 (2017), DOI 10.1109/TASC.2016.2628700; The Robinson Research Institute HTS Wire Critical Current Database, https://htsdb.wimbush.eu/ ; figshare collection DOI 10.6084/m9.figshare.c.2861821. Read through `tools/tapes_measured.py` (another helper's module; its lookups are in `runs/round50_logs/lookup_tapes.md`).

[S17] Pantoja, A., Strickland, N., "Critical current characterisation of THEVA Pro-Line Advanced Pinning 2G HTS superconducting wire", figshare, dataset (2024), DOI 10.6084/m9.figshare.25893079.v2. Sample THV202, TPL4622-AP.

[S18] Pantoja, A., Strickland, N., "Critical current characterisation of Shanghai Creative Superconductor Technologies SCST-W12 2G HTS superconducting wire", figshare, dataset (2017), DOI 10.6084/m9.figshare.5309947.v2. Sample SCS005.

[S19] Pantoja, A., Wimbush, S., Strickland, N., "Critical current characterisation of Faraday Factory Japan YBCO 2G HTS superconducting wire", figshare, dataset (2023), DOI 10.6084/m9.figshare.23536374.v4. Sample FDY003.

[S20] Senatore, C., Bonura, M., Bagni, T., Superconductor Science and Technology 37, 115013 (2024). As cited by the tape helper's module `tools/tapes_measured.py` and its lookups (`runs/round50_logs/lookup_tapes.md`); not opened for this part.

[S21] Babouche and others, Superconductor Science and Technology 39, 085021 (2026). As cited by the same module and lookups; not opened for this part.

[S15] The plants, straps and insulation of round 44: `runs/round44_logs/lookup_cryo.md`, C1 to C8, C11, C17 to C19, with their full citations there.

### The cryogens (G, T, C, K)

Looked up in this round (full blocks with the words read are in `runs/round48_logs/lookup_cryogens.md`):

- [G1] NIST Chemistry WebBook, NIST Standard Reference Database 69, Thermophysical Properties of Fluid Systems, nitrogen (ID C7727379), isobar at 0.3 MPa. Equation of state: Span, R., Lemmon, E. W., Jacobsen, R. T, Wagner, W., Yokozeki, A., J. Phys. Chem. Ref. Data 29 (6), 1361-1433 (2000), DOI 10.1063/1.1349047. https://webbook.nist.gov/cgi/fluid.cgi?ID=C7727379&Action=Page
- [G2] NIST Chemistry WebBook, the same database, parahydrogen (ID B5000001), isobars at 0.3 MPa and 0.101325 MPa. Equation of state: Leachman, J. W., Jacobsen, R. T, Penoncello, S. G., Lemmon, E. W., J. Phys. Chem. Ref. Data 38 (3), 721-748 (2009), DOI 10.1063/1.3160306. https://webbook.nist.gov/cgi/fluid.cgi?ID=B5000001&Action=Page
- [G3] Parma, V., "Cryostat Design", in Proceedings of the CAS-CERN Accelerator School: Superconductivity for Accelerators, Erice, Italy, 24 April to 4 May 2013, CERN-2014-005, pp. 353-399 (2014), DOI 10.5170/CERN-2014-005.353, arXiv:1501.07154. https://arxiv.org/pdf/1501.07154
- [G4] Ballarino, A., "Current Leads, Links and Buses", in CERN-2014-005, pp. 547-558 (2014), DOI 10.5170/CERN-2014-005.547, arXiv:1501.07166. https://arxiv.org/pdf/1501.07166
- [G5] NIST Cryogenic Material Properties, "Material Properties: G-10 CR (Fiberglass Epoxy)". https://trc.nist.gov/cryogenics/materials/G-10%20CR%20Fiberglass%20Epoxy/G10CRFiberglassEpoxy_rev.htm
- [G6] Jaworske, D. A., Kline, S. E., "Review of End-of-Life Thermal Control Coating Performance", NASA/TM-2008-215173, NASA Glenn Research Center, April 2008. https://ntrs.nasa.gov/citations/20080018585
- [G7] Delikaris, D., Brodzinski, K., Claudet, S., Ferlin, G., Tavian, L., Wagner, U., "The LHC Cryogenic Operation Availability Results from the First Physics Run of Three Years", Proceedings of IPAC2013, Shanghai, China, paper THPME034 (2013). https://epaper.kek.jp/IPAC2013/papers/thpme034.pdf
- [G8] CERN, Environment Report 2019-2020, "Environmental compliance" (helium losses). Not opened (404). UNVERIFIED.
- [G9] Herzog, F., Kutz, T., Stemmle, M., Kugel, T., "Liquid Nitrogen operated Cooling Systems for Superconducting Power Lines", 2nd International Workshop on Cooling Systems for HTS Applications, Karlsruhe, 14 September 2017 (slides). https://publikationen.bibliothek.kit.edu/1000075558/4402818
- [G10] Sytnikov, V., "Implementation of a 2400-meter long HTS cable line project in the power system of St. Petersburg", EUCAS 2025, Porto, 22 September 2025, presentation 1-LO-PT.4; IEEE-CSC, ESAS and CSSJ Superconductivity News Forum, Issue No. 61, November 2025. https://snf.ieeecsc.org/files/ieeecsc/slides/sytnikov-presentation.pdf
- [G11] Notardonato, W. U., Swanger, A. M., Fesmire, J. E., Jumper, K. M., Johnson, W. L., Tomsik, T. M., "Zero Boil-Off Methods for Large Scale Liquid Hydrogen Tanks using Integrated Refrigeration and Storage", CEC/ICMC 2017, Madison, Wisconsin, 9 to 13 July 2017; KSC-E-DAA-TN44054. https://ntrs.nasa.gov/citations/20170006481
- [G12] Fesmire, J. E., Swanger, A. M., Jacobson, J. A., Notardonato, W. U., "Energy Efficient Large-Scale Storage of Liquid Hydrogen", Cryogenic Engineering Conference (virtual), 14 to 23 July 2021 (record and abstract). https://ntrs.nasa.gov/citations/20210018293
- [G13] Weitzel, D. H., Loebenstein, W. V., Draper, J. W., Park, O. E., "Ortho-Para Catalysis in Liquid-Hydrogen Production", Journal of Research of the National Bureau of Standards 60 (3), 221 on (March 1958), Research Paper 2840. https://nvlpubs.nist.gov/nistpubs/jres/60/jresv60n3p221_A1b.pdf
- [G14] Ronevich, J., San Marchi, C., "Materials Performance at Liquid Hydrogen Temperatures", Sandia National Laboratories, SAND2022-1749 PE, U.S. Department of Energy Liquid Hydrogen Technologies Virtual Workshop, 22 to 23 February 2022. https://www.energy.gov/sites/default/files/2022-03/Liquid%20H2%20Workshop-SNL.pdf
- [G15] San Marchi, C., "Technical Reference on Hydrogen Compatibility of Materials. Austenitic Stainless Steels: Type 316 (code 2103)", Sandia National Laboratories, 17 March 2005; in San Marchi, C., Somerday, B. P. (eds.), "Technical Reference for Hydrogen Compatibility of Materials", SAND2012-7321 (2012). https://www.sandia.gov/app/uploads/sites/158/2021/12/2103TechRef_316SS.pdf
- [G16] San Marchi, C., "Technical Reference on Hydrogen Compatibility of Materials. Aluminum Alloys, Non-Heat Treatable Alloys: Pure Aluminum (code 3101)", Sandia National Laboratories, April 2007. https://www.sandia.gov/app/uploads/sites/158/2021/12/3101TechRef_pureAluminum.pdf
- [G17] Li, W., Zafra, A., Armendariz, L., Wang, Z., Bailey, W., Martinez-Paneda, E., Afshan, S., "Cryogenic hydrogen embrittlement of 316plus (EN 1.4420) stainless steel at 77 K and 20 K", arXiv:2604.08751 (April 2026), preprint. https://arxiv.org/abs/2604.08751
- [G18] NASA Science Editorial Team, "Zero-Boil-Off Tank Experiments to Enable Long-Duration Space Exploration", NASA Science, 12 March 2024. https://science.nasa.gov/science-research/science-enabling-technology/zero-boil-off-tank-experiments-to-enable-long-duration-space-exploration/
- [G19] Boyette, D., "Stay Cool: NASA Tests Innovative Technique for Super Cold Fuel Storage", NASA, 18 July 2025. https://www.nasa.gov/directorates/stmd/tech-demo-missions-program/cryogenic-fluid-management-cfm/stay-cool-nasa-tests-innovative-technique-for-super-cold-fuel-storage
- [G20] Marquez, J., "La empresa espacial de Jeff Bezos ha adelantado a SpaceX en un hito clave para ir a la Luna y Marte: evaporacion cero", Xataka, 1 August 2025. https://www.xataka.com/espacio/empresa-espacial-jeff-bezos-ha-adelantado-a-spacex-hito-clave-para-ir-a-luna-marte-evaporacion-cero . Also Wikipedia, "Blue Moon (spacecraft)" (a last resort), citing Davenport, C., The Washington Post, 19 May 2023, and Klotz, I., Aviation Week and Space Technology, 17 July 2023, pp. 32-35 (neither opened). Blue Origin's own statement: not opened, UNVERIFIED.
- [G21] Petitpas, G., "Boil-off losses along LH2 pathway", Lawrence Livermore National Laboratory, LLNL-TR-750685, 30 April 2018, DOI 10.2172/1466121. https://www.osti.gov/biblio/1466121

The measured tapes, through `tools/tapes_measured.py` (round 50's shared module; I did not open the datasets myself). The database and each dataset are cited as the module gives them; the license is CC BY 4.0:

- [T1] Wimbush, S. C., Strickland, N. M., "A public database of high-temperature superconductor critical current data", IEEE Trans. Appl. Supercond. 27 (2017) 8000105, DOI 10.1109/TASC.2016.2628700; The Robinson Research Institute HTS Wire Critical Current Database, https://htsdb.wimbush.eu/ ; figshare collection DOI 10.6084/m9.figshare.c.2861821.
- [T2] Pantoja, Andres; Strickland, Nick (2024). Critical current characterisation of THEVA Pro-Line Advanced Pinning 2G HTS superconducting wire. figshare. Dataset. https://doi.org/10.6084/m9.figshare.25893079.v2 (sample THV202; every Theva AP figure of Part D and of the sled's floor-facing magnets).
- [T3] Pantoja, Andres; Wimbush, Stuart; Strickland, Nick (2023). Critical current characterisation of Faraday Factory Japan YBCO 2G HTS superconducting wire. figshare. Dataset. https://doi.org/10.6084/m9.figshare.23536374.v4 (sample FDY003; the best tape at 65, 30 and 20 K).
- [T4] Pantoja, Andres; Strickland, Nick (2017). Critical current characterisation of Shanghai Creative Superconductor Technologies SCST-W12 2G HTS superconducting wire. figshare. Dataset. https://doi.org/10.6084/m9.figshare.5309947.v2 (sample SCS005; the best tape at 70 K).
- [T5] Wimbush, Stuart; Strickland, Nick; Pantoja, Andres (2016). Critical current characterisation of Fujikura FYSC 2G HTS superconducting wire. figshare. Dataset. https://doi.org/10.6084/m9.figshare.3759321.v2 (sample FK094; ranked and sized at 70 and 65 K).
- [T6] Pantoja, Andres; Strickland, Nick (2025). Critical current characterisation of Eastsuper MF 2G HTS superconducting wire. figshare. Dataset. https://doi.org/10.6084/m9.figshare.30338536.v1 (sample ESC006; ranked and sized at 30 and 20 K).
- [T7] Pantoja, Andres; Strickland, Nick (2025). Critical current characterisation of SuperPower HM 2G HTS superconducting wire. figshare. Dataset. https://doi.org/10.6084/m9.figshare.30184966.v1 (sample SP108; ranked and sized at 20 K).
- [T8] Wimbush, Stuart; Strickland, Nick; Pantoja, Andres (2017). Critical current characterisation of Shanghai Superconductor High Field Low Temperature 2G HTS superconducting wire. figshare. Dataset. https://doi.org/10.6084/m9.figshare.5331145.v3 (sample SHS112; set beside round 42's tape A at 0.70 T).

Reused from earlier rounds, by their blocks there: [C3] Parma 2014 (insulation as measured on the LHC); [C4] Homan et al. 2013 (the 20 K plant); [C5] to [C7] (plants at 40 and 70 K); [C11] Hust 1984 (glass and epoxy bands); [C17] Ballarino 2014 (leads); [C18], [C19] (strap stress), all in `runs/round44_logs/lookup_cryo.md`. [K1], [K2] NIST nitrogen and hydrogen; [K3] molar masses; [K10] U.S. Department of Energy 2024 (electrolysis); [K11] to [K13] (hydrogen liquefaction); [K14] (nitrogen liquefaction), all in `runs/round45_logs/lookup_cold.md`.

### The lift and the hand-over (P)

[P1] He, J. L., Rote, D. M. and Chen, S. S., "Characteristics and computer model simulation of magnetic damping forces in maglev systems", Argonne National Laboratory report ANL/ESD/TM-66, May 1994, OSTI ID 10159679, DOI 10.2172/10159679. https://www.osti.gov/biblio/10159679 (the record was opened on 16 December 2026; its words on negative damping are in `lookup_loading_place.md`, block P-L1. The figure of 5 to 10 m/s for the speed at which the damping turns was seen only in a search summary and is UNVERIFIED and not used.)

Everything else is from the repository: rounds 37, 40, 42, 43, 44 and 45 (their reports in `docs/`, their tools in `tools/`), `lsm_simulation.py` and `lsm_config.py`.

## Files

All under `C:\Users\Paul\Documents\Claude2\localbrain\Python\orbitalring\`.

- This report: `docs/round48_cryogens_and_lsm_stator_2026-12.md`. Formulas: `docs/round48_derivations_2026-12.md` (S1 to S16 for the stator, Q1 to Q15 for the cryogens, P1 to P9 for the lift and the hand-over).
- Tools, each new in this round and each runnable as `python tools\<name>.py [PARTS]`:
  - `tools/round48_stator.py`: Parts A and B, Part C items 1 and 2, the stator's half of Part D item 2, and the stator and field coils on the measured tapes (part `ANS`).
  - `tools/round48_cryogens.py`: parts CHK, C34, D12, E1, E2, E3, E4.
  - `tools/round48_loading_place.py`: parts LAD, CHK, RUN, D3. RUN takes about 70 minutes the first time and is kept.
  - `tools/tapes_measured.py`, with its data in `data/tapes_measured/`: the measured tapes of the Robinson database. It was written in round 50 and is used here as it stands.
- Logs, not in git: `runs/round48_logs/`. Each part has a text log and a json. The helpers' sections as they were delivered are `section_stator.md`, `section_cryogens.md` and `section_loading_place.md`. The words read on each opened page are in `lookup_stator.md`, `lookup_cryogens.md` and `lookup_loading_place.md`. The consoles of the last clean runs are `_console_round48_stator.txt`, `_console_round48_cryogens.txt` and `_console_round48_loading_place.txt`. `stator_key.json` holds the stator's figures that the other parts read.
- Nothing in `Vol_III\book\` was edited, no existing tool was changed, and no default of an existing tool was changed.
