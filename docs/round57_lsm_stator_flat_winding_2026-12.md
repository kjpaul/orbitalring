# Round 57: the mass driver's motor: the stator as a flat winding

18 December 2026. Brief: `V1\claude\briefs\Claude_Code_instructions_round57_lsm_stator_flat_winding_2026-12-18.md`. Nothing in the book was edited and nothing in `D:\AST\ORE\V1` was created or changed. One new setting was added to `lsm_config.py` and `lsm_simulation.py` (Part B item 2). Its default is 1.0, and with it the book's run prints the same bytes as before. Round 56's files were not touched.

This round is about the mass driver's motor only: the LSM's stator in the walls beside the sled's track. It is not about the ring's LIMs, the sled's bearing or the release.

Every figure is marked SIM (a run in time or a field calculation), FORMULA (a closed formula, derived in `docs/round57_derivations_2026-12.md` or cited), ASSUMED or LOOKED UP. A table's mark stands for all of its figures unless a row says otherwise. Names of logs are files in `runs\round57_logs\`. A force is also given as the mass it would hold at sea level.

**The winding in a few words.** A turn of the stator goes up the face of the wall, along the track, down again, and back. The two upright sides push the sled. The two end runs along the track only close the loop. Paul's ruling of 18 December: a coil lies flat in the wall's face. "The leading windings" are the three flat windings of Part A that give the most thrust: L1, L2 and L3.

## The plain answer

**What the book has.** The book has a thrust of 83.3 MN at 2,088 A (Equation 10.2, Table 9.5), which is the thrust of a flat coil whose end runs all lie on one line. It has the stator at 70 K on liquid nitrogen. It does not say where the end runs lie.

**What the runs show.**

1. **A flat winding that can be built gives 69 to 73 MN at 2,088 A, which is 83 to 88% of the book's 83.3 MN.** The best one found gives 73.2 MN (7,460 t at sea level). About 74 end runs pass every place, and they cannot all lie on the one best line. Each centimeter that an end run lies away from that line costs about 1% of the thrust, and 2% if it lies straight back from the face. The launch hardly notices: 191 to 192 minutes in place of the book's 190, because most of a launch runs at full power and not at full thrust. To give the book's 83.3 MN these windings need 2,380 to 2,530 A in place of 2,088 A.

2. **At 70 K the two windings with the most thrust do not stay cold, and the third does only just.** This is new and it is the most serious finding of the round. The best place for an end run is right behind the edge of the sled's poles, and the field there is strong: 0.1 to 0.3 T, where rounds 11 to 53's end runs sat in about 0.07 T. Packing the end runs tightly also makes a strong field of their own. So the turn makes 3 to 5 times the heat of rounds 11 to 53's winding, and its hottest place 5 to 12 times. With four stacks every leading winding passes its limit. With thin stacks, and with the tape of every end run turned to lie along the field, L1 and L2 still pass their limit at the hottest place, pumped or not. L3 holds with thin stacks and pumped liquid, 2.6 K under its limit, at 65 MN.

3. **So yes, for these windings colder is needed, or else thrust has to be given up.** With the same tape and the stator's coolant at 50 K in place of 70 K, the tape is far from its limit, the range is 26 K in place of about 6 K, and the heat of a launch falls to less than half. Helium or hydrogen gas at 20 bar then holds L1 with thin stacks 5 to 6 K under its limit at a slow flow, and at 40 K with 14 K. By the book's rule the compressors take about the same power at 50 K as at 70 K (1.2 MW at a site with seven launches a day), because the heat falls as fast as the cost of removing it rises. Against it: gas holds off less voltage than the liquid, the box has to hold 20 bar, and no superconducting machine cooled this way was found (round 54). Staying at 70 K means the end runs farther from the poles' edge, about 52 to 65 MN, and liquid pumped past every stack.

**Thrust and heat pull against each other.** The nearer the end runs lie to the poles' edge, and the tighter they are packed, the more thrust and the more heat. This was not seen before, because rounds 11 to 53 had the end runs a meter away, where there is little field and little thrust.

### What waits for Paul

Each names its system. Neither is a choice between designs; each is a ruling that only Paul can give.

1. **The LSM stator's thrust and current in the book (Table 9.5, Equation 10.2).** The book has 83.3 MN at 2,088 A. The runs give 69 to 73 MN at 2,088 A for a flat winding that can be built. The book can keep 2,088 A and carry the lower thrust, with a launch of 191 to 192 minutes. Or it can keep 83.3 MN and carry 2,380 to 2,530 A, with as much more tape and, by round 54's rule, a third to a half more heat (FORMULA; not run). Which should the next round work through?

2. **The LSM stator's temperature.** 70 K on liquid nitrogen is in force, and Paul opened colder as a question. The runs show that the windings with 71 to 73 MN do not hold at 70 K, and that the one with 65 MN holds only with thin stacks, turned tape and pumped liquid. At 50 K on helium or hydrogen gas at 20 bar the 72 MN winding holds, at about the same compressor power. Should the next round carry the stator at 50 K on gas, or hold 70 K and take the thrust that holds there?

The thin stacks, the 5 m coil and a line for the inverters in Table 16.1 are still not ruled. They are run below as variants and nothing is chosen.

## Part A. The flat winding that can be built

### 1. How near to flat can it be built?

**The two methods.** SIM, `A1_thrust_against_height_and_depth.txt`. FORCE: the sled's field at every piece of a turn that does not run along the track. FLUX: the sled's flux through the closed turn by Neumann's integral, with no field worked out. They share only the list of the sled's loops.

| Check | FLUX | FORCE | Before |
|---|---|---|---|
| The book's flat coil, all end runs on one line | 83.37 MN | 83.34 MN | 83.29 MN in Equation 10.2 and `lsm_simulation.py` |
| Rounds 11 to 53: end runs 1 m back, 0.5 to 1.5 m up | 31.59 MN | 31.60 MN | 31.5 and 31.7 MN in round 54 |
| Round 54's nearest: 0.1 m back, 1 to 1.5 m up | 63.67 MN | 63.63 MN | 63.6 MN in round 54 |

Over 210 places of the end runs the two methods differ by at most 0.05% of 83.3 MN, and over 33 windings by at most 0.06%.

**Where an end run should lie.** The sled's field through the face changes sign 1.032 m above the middle of the face, at the edge of its poles. A turn whose end runs lie there, in the face, links the most flux: 84.1 MN. Away from that line a turn loses, in percent (SIM, `A3_the_ways_to_wind_it.txt`):

| Behind the face | 0.2 m lower | 0.1 m lower | At that height | 0.1 m higher | 0.2 m higher | 0.5 m higher |
|---|---|---|---|---|---|---|
| In the face | 23.0 | 7.7 | 0 | 6.5 | 16.6 | 33.5 |
| 20 mm | 24.5 | 11.0 | 4.4 | 9.2 | 17.8 | 33.7 |
| 40 mm | 26.1 | 14.2 | 8.2 | 11.8 | 19.0 | 34.0 |
| 60 mm | 27.8 | 17.0 | 11.7 | 14.2 | 20.3 | 34.3 |
| 100 mm | 31.0 | 22.1 | 17.6 | 18.7 | 23.0 | 34.9 |
| 200 mm | 38.3 | 32.1 | 28.5 | 27.9 | 29.4 | 36.9 |

A turn with endless upright sides gives 39.0 MN (3,980 t), 0.47 of the flat coil. That is what is left when the end runs are far away in any direction.

**What sets the least distance behind the face.** An end run that lay in the face would cross the upright sides of the other turns, about 74 of them along its 6 m. So the sides and the end runs need two planes, like the lines on the two sides of a circuit board. Between a side of one coil and an end run of another stands the coil's whole voltage. By round 53's rule that is 16.6 mm of glass fiber for 83 kV at 5 kV/mm (FORMULA). From the middle of a side's tape to the middle of the first layer of end runs it is 30.5 mm with the tape upright in the end run and 25.6 mm with it level, for four stacks of 9 tapes. Each further layer is 35.4 or 25.6 mm deeper. The cold box adds nothing: the end runs lie in the same glass fiber body as the sides, behind the same front wall. The channels of round 53 set the size of each end run, not its distance.

One layer of end runs can lie in the face itself, if the sides' upper ends step back behind it first. That is how L1 is built.

**The thrust for end runs stacked in a band.** SIM, both methods, `A2_bands_and_whether_the_turns_fit.txt`. 2,088 A. The two methods agree to 0.1 MN in every row, so one figure is given.

| Band | End runs | Band from 1 m up, MN | Of 83.3 | Band placed for the most thrust, MN |
|---|---|---|---|---|
| 0.25 m | In the face (cannot be built) | 78.2 | 0.94 | 80.8 (from 0.92 to 1.17 m) |
| 0.25 m | One layer, 30 mm back | 74.7 | 0.90 | 76.4 |
| 0.25 m | Two layers, 30 and 65 mm back | 72.9 | 0.88 | 74.3 |
| 0.25 m | Two layers, in the face and 61 mm back | 74.9 | 0.90 | 76.7 |
| 0.5 m | In the face (cannot be built) | 70.2 | 0.84 | 75.2 (from 0.83 to 1.33 m) |
| 0.5 m | One layer, 30 mm back | 68.1 | 0.82 | 72.1 |
| 0.5 m | Two layers, 30 and 65 mm back | 67.0 | 0.80 | 70.4 |
| 0.5 m | Two layers, in the face and 61 mm back | 68.2 | 0.82 | 72.2 |
| 1.0 m | In the face (cannot be built) | 60.9 | 0.73 | 66.2 (from 0.72 to 1.72 m) |
| 1.0 m | One layer, 30 mm back | 59.7 | 0.72 | 64.3 |
| 1.0 m | Two layers, 30 and 65 mm back | 59.1 | 0.71 | 63.3 |
| 1.0 m | Two layers, in the face and 61 mm back | 59.7 | 0.72 | 64.3 |

A band does best when it straddles the best line, with part of it lower than the ends of the 2 m sides. The turns in the lower part then have sides shorter than 2 m.

### 2. Do the turns fit there?

FORMULA on round 53's channel, `A2_bands_and_whether_the_turns_fit.txt`. 12.37 turns begin on each meter of a side and each end run is 6 m long, so 74.2 end runs pass any one place above the face and as many below.

**The channel of a turn** (round 53: 3 mm of liquid on every side of every stack):

| Turn | Channel |
|---|---|
| Four stacks of 8.5 (round 53) | 18.6 mm by 9.0 mm |
| Four stacks of 9 | 18.8 mm by 9.0 mm |
| Eight stacks of 5 | 31.3 mm by 9.0 mm |
| Nine stacks of 4 | 33.8 mm by 9.0 mm |

Between two turns of one coil stand 4.9 kV, and a rib of 2 mm is taken [ASSUMED]. Between two coils stands the whole voltage, 16.6 mm. With the tape upright in the end run a channel is 9 mm high. With the tape level it is as high as the stacks are wide.

| Turn | Tape in the end run | Height of band for 74 end runs in one layer | In two | In four | Layers needed for a band of 0.25, 0.5 and 1.0 m |
|---|---|---|---|---|---|
| Four stacks of 9 | Upright | 0.88 m | 0.44 m | 0.22 m | 4, 2, 1 |
| Four stacks of 9 | Level | 1.61 m | 0.81 m | 0.40 m | 7, 4, 2 |
| Nine stacks of 4 | Upright | 0.88 m | 0.44 m | 0.22 m | 4, 2, 1 |
| Nine stacks of 4 | Level | 2.72 m | 1.36 m | 0.68 m | 11, 6, 3 |
| Eight stacks of 5 | Level | 2.53 m | 1.27 m | 0.63 m | 11, 6, 3 |

So 74 end runs do not fit in one layer of 0.25 or 0.5 m. Round 53 counted 74 channels of 18.6 mm in a 1 m band at 13.5 mm apiece, in two layers, with no wall for the voltage between them.

**Layers and crossings (NEW).** Plain lap turns, each 6 m long and one step along the track from the last, cannot have two layers of end runs behind their sides. The piece that goes back to the second layer would pass through an end run of the first. They can have one layer in front of the sides' upper ends and one behind. The turns of a nested coil, each inside the next as a racetrack coil is wound, never cross one another. Their 17 end runs can lie in a tight bundle with only thin ribs inside it (derivation A6).

### 3. Other ways to wind it

SIM, `A3_the_ways_to_wind_it.txt`. 2,088 A. Thrust by the FORCE method over every turn of each winding. The FLUX method on four turns of each agrees within 0.06% of 83.3 MN. The bundle of end runs is put at the height that gives the most thrust.

- **Lap turns, one layer of end runs behind the sides.** The plain winding. With the tape upright the band is 0.88 m high: 65.8 MN. With the tape level it is 1.61 m high: 58.1 MN.
- **Lap turns, a layer of end runs in front of the sides' upper ends and one behind (L1).** The band is 0.44 m high and half of it lies in the face: 73.2 MN. With the tape level, 67.2 MN.
- **Nested coils, the sides in the face, tight bundles behind.** The 17 turns of a coil lie inside one another: the outermost is 7.29 m long and the innermost 4.71 m, which keeps 0.979 of a 6 m turn's thrust as a mean (FORMULA). A whole coil overlaps 5.3 others, so six bundles pass any place, one above the other. The best bundle is 3 deep and 6 high with the tape upright (68.7 MN) and 9 deep and 2 high with it level (68.9 MN).
- **The same with three bundles in front of the sides' upper ends and three behind (L2):** 71.3 MN upright, 70.3 MN level.
- **Whole flat coils, one behind another (L3).** Each coil is wound flat in one plane, and nothing in it leaves that plane. Six coils overlap, so they lie in six planes, 25.6 mm apart. The sides in the back planes are farther from the sled. With the tape level there is no twist anywhere, only bends the easy way: 68.7 MN. This is the nearest to a coil that lies flat in the wall's face. Only one coil's sides lie next to each other in a plane, so thin stacks fit: 65.0 MN with nine stacks of 4.
- **A winding in two layers,** as most machines are wound, is the last one with two planes in place of six. The coils of one plane still overlap three deep, so the band is three bundles high: 69.6 MN.
- **A wave winding,** as the Transrapid's stator is wound. Each side still has 6 m of end run, the same 74 end runs pass every place, and overlapping conductors cross as lap turns do. The thrust, the face and the tape are those of the lap winding. A coil of 34 sides then reaches over 204 m of track in place of 7.4 m. No gain.
- **Longer upright sides,** so that the end runs lie beyond the sled's poles. They only lose: with the band begun 1.25 m up 53.4 MN, 1.5 m up 48.8 MN, 2 m up 44.1 MN. The field beyond the pole points the other way.
- **Others.** Diamond coils save length along a round machine's shaft, and here height is what costs. Tooth coils need iron teeth. A ring winding puts its return runs in the sled's field, which is rounds 11 to 53's fault in another form. Fewer turns in a coil with more current in each was not looked at, because it changes Table 9.5's 17 turns.

### 4. The room

**What the height comes to.** With a leading winding the face grows from 2 m to 2.45 to 2.58 m. The end runs lie from 0.86 to 1.28 m above the middle, and as much below.

**What is written down about the channel** (LOOKED UP in rounds 44 to 53 and the draft chapter):

- Round 44 has a channel 8 m wide with the stator in its two walls. Rounds 48 and 52 take the stator's 2 m from the deck upward [ASSUMED there] and say that where the stator stands is not fixed anywhere.
- The draft of Chapter 11 has the stator "in the two walls of the U" only where it describes superconducting coils in the floor (Section 11.3). For the arrangement that the chapter carries, Section 11.4 has two ladder walls 0.775 m high on the deck and does not say where the stator stands.
- The sled straddles the two ladder walls. Its motor poles are 1.8 to 2.2 m high and 100 mm from the stator's face. Of that 100 mm, 63 mm is left for the sled's own cryostat, its warm plate and the clearance (round 53).

**What limits the height.**

- **Below.** If the 2 m face stands on the deck, the lower end runs of a leading winding reach 0.23 to 0.29 m below the deck's level, and the box's wall below that. Either the deck has a trench beside each stator wall, or the stator's middle and the sled's poles stand about 0.3 m higher.
- **Above.** Nothing on the ring limits it. The spacecraft and the sled's frame do, if they reach out over the stator's walls. Their width against the 8 m channel has not been drawn.
- **Toward the sled.** The end runs now lie opposite the edge of the sled's poles and of its warm plate, which is 2.2 m high. What the end runs' field does to the plate and to the sled's cold parts was not run.
- **The sled off the middle (NEW).** The sled does not ride at the middle of the track. Section 11.4 has its magnets 49 mm outside the ladders' middle lines at the release, and the ladders' push is greatest at 125 mm. The motor's poles move with it, up or down the stator's face. SIM, `A4_the_sled_off_the_middle.txt`: at 49 mm the leading windings keep 0.983 to 0.986 of their thrust and the book's flat coil 0.958. At 125 mm they keep 0.95 to 0.96 and the flat coil 0.90. So a real winding minds this less than the book's coil does.

**Not drawn:** a cross-section of the channel with the stator in it. That means the walls' height, where the deck is against the stator's middle, what lies behind the stator, and how far the sled and the spacecraft reach over the walls.

### 5. One table

SIM for the thrust, FORMULA for the tape. 2,088 A. The book: 83.3 MN, a face of 2 m, 31.7 kg of tape on a meter (30 tapes in turns of 20 m). Tape for 36 tapes in a turn unless said.

| Winding | Thrust | At sea level | Of 83.3 | Face | Turn | Tape on a meter of ring |
|---|---|---|---|---|---|---|
| The book's flat coil, end runs on one line (cannot be built; 30 tapes) | 83.3 MN | 8,500 t | 1.00 | 2.00 m | 16.0 m | 11,880 m, 25.3 kg |
| Rounds 11 to 53: 1 m back (30 tapes) | 31.6 MN | 3,220 t | 0.38 | 2.96 m | 20.0 m | 14,850 m, 31.7 kg |
| Round 54's nearest: 0.1 m back, 1 to 1.5 m up (34 tapes) | 63.6 MN | 6,490 t | 0.76 | 2.98 m | 17.4 m | 14,640 m, 31.2 kg |
| Lap, one layer behind, tape upright | 65.8 MN | 6,710 t | 0.79 | 3.20 m | 16.8 m | 15,000 m, 32.0 kg |
| Lap, one layer behind, tape level | 58.1 MN | 5,930 t | 0.70 | 4.45 m | 17.9 m | 15,970 m, 34.1 kg |
| **L1: lap, a layer in front and one behind, tape upright** | **73.2 MN** | **7,460 t** | **0.88** | **2.56 m** | **16.5 m** | **14,720 m, 31.4 kg** |
| The same, tape level | 67.2 MN | 6,850 t | 0.81 | 3.10 m | 16.9 m | 15,010 m, 32.0 kg |
| Nested, bundles 3 by 6 behind the sides, upright | 68.7 MN | 7,000 t | 0.83 | 2.62 m | 16.6 m | 14,740 m, 31.5 kg |
| Nested, bundles 9 by 2 behind the sides, level | 68.9 MN | 7,030 t | 0.83 | 2.44 m | 16.6 m | 14,760 m, 31.5 kg |
| **L2: nested, three bundles in front and three behind, upright** | **71.3 MN** | **7,270 t** | **0.86** | **2.44 m** | **16.6 m** | **14,810 m, 31.6 kg** |
| The same, tape level | 70.3 MN | 7,170 t | 0.84 | 2.53 m | 16.6 m | 14,820 m, 31.6 kg |
| **L3: whole flat coils in six planes, tape level, no twist** | **68.7 MN** | **7,000 t** | **0.83** | **2.47 m** | **16.3 m** | **14,490 m, 30.9 kg** |
| The same with nine stacks of 4 | 65.0 MN | 6,630 t | 0.78 | 2.80 m | 16.5 m | 14,660 m, 31.3 kg |
| The same with eight stacks of 5 (40 tapes) | 65.6 MN | 6,690 t | 0.79 | 2.74 m | 16.4 m | 16,240 m, 34.6 kg |
| Two planes of nested coils, upright | 69.6 MN | 7,100 t | 0.84 | 2.79 m | 16.4 m | 14,620 m, 31.2 kg |
| Lap, one layer, band begun 1.25 m up (longer sides) | 53.4 MN | 5,450 t | 0.64 | 4.22 m | 18.9 m | 16,820 m, 35.9 kg |

**The three that lead:** L1, L2 and L3. L1 and L2 need a quarter twist of the tape at each corner, and their sides stand 40.4 mm apart in one plane, which leaves thin stacks 6.6 mm of wall where 83 kV needs 16.6 mm. L3 needs no twist and takes thin stacks. Its six planes make a thick body: by round 53's rule about 1,380 kg of glass fiber on a meter of ring, where L1 has about 430 kg and round 53 had 596 kg (FORMULA, an estimate, Part D item 3).

The flat turns are 16.3 to 16.6 m long where rounds 11 to 53's were 20 m. So 36 tapes in a flat turn are about the book's 31.7 kg on a meter.

## Part B. The motor on the leading windings

### 1. Thrust, current, time, voltage and MVA

`B1_the_motor_on_the_leading_windings.txt`. Thrust: SIM (Part A). Minutes: SIM, `lsm_simulation.py` with the new setting. Volts and MVA: FORMULA on `lsm_physics.py` with each winding's own coil inductance (SIM, derivation G3). The book has 190 minutes with 10,250 t, 83 kV at 30 km/s and 86.6 MVA for a coil.

**At the book's current, 2,088 A at the most.** The full current then flows up to 5 km/s divided by the winding's share, where the power reaches 416 GW.

| | The book's flat coil | L1 | L2 | L3 |
|---|---|---|---|---|
| Thrust | 83.3 MN (8,490 t) | 73.2 MN (7,460 t) | 71.3 MN (7,270 t) | 68.7 MN (7,000 t) |
| Full current up to | 5.0 km/s | 5.69 km/s | 5.84 km/s | 6.06 km/s |
| To 30 km/s with the book's 10,250 t | 189.7 min | 191.2 min | 191.6 min | 192.1 min |
| To 30 km/s with the rounds' 8,996 t | 166.5 min | 167.8 min | 168.2 min | 168.6 min |
| The sled's braking afterward (10,250 t; 8,996 t) | 97.2; 74.0 min | 97.9; 74.6 min | 98.1; 74.7 min | 98.4; 74.9 min |
| Coil inductance | 3.365 mH in `lsm_config.py` | 3.46 mH | 4.80 mH | 4.08 mH |
| Voltage at 30 km/s | 83.0 kV | 76.3 kV | 76.6 kV | 73.9 kV |
| Largest MVA of a coil at one time | 29.6 | 29.9 | 33.0 | 31.4 |

**At the current that gives the book's 83.3 MN.** The launch is then the book's: 189.7 minutes with 10,250 t and 166.5 with 8,996 t.

| | L1 | L2 | L3 |
|---|---|---|---|
| Current | 2,376 A | 2,440 A | 2,532 A |
| More than 2,088 A by | 14% | 17% | 21% |
| Voltage at 30 km/s | 72.4 kV | 73.9 kV | 69.8 kV |
| Largest MVA of a coil at one time | 30.6 | 35.7 | 34.0 |

The voltage comes down because a winding that links less of the sled's flux has less back-EMF. All cases stay under the 100 kV limit.

### 2. The one new setting

`lsm_config.WINDING_SHARE`, the winding's share of the flat coil's thrust for the same current. Its default is 1.0, which is the book. Each file was changed in one save. The full difference is in `B2_the_change_line_by_line.txt`.

**`lsm_config.py`:** four lines added after `STATOR_TABLE = None`: the setting `WINDING_SHARE = 1.0` and three lines of comment that say what it does.

**`lsm_simulation.py`:**

- One line added to the list of options at the top: `--winding-share=N`.
- In the launch, before the loop: three lines added. They work out the speed at which this winding reaches the stator's power, `V_CORNER / WINDING_SHARE`, and a copy of the stator's heat table with that speed in it.
- In the launch's loop: the corner speed in the line for `s_lim` is that new speed. The thrust of the current sheet is multiplied by `WINDING_SHARE`. The back-EMF is multiplied by `WINDING_SHARE`. The heat is read from the copy of the table.
- In the launch's printed summary: the line "Power limited" prints the new speed.
- In the braking: the same two lines added before the loop, and the same four changes in the loop, and the line "Power-limited for" prints the new speed.
- In the printed parameters: two lines added that print the share, only when it is not 1.0.
- In the command line: two lines added that read `--winding-share=`.

With the setting at 1.0, `python lsm_simulation.py --brake` prints the same bytes as before the change (`B2_book_run_before_the_change.txt`, `B2_book_run_after_the_change.txt`, compared with `cmp`).

### 3. The design launch with the setting

SIM, `B3_the_design_launch_with_the_new_setting.txt`. 5,000 t to 30 km/s with the sled's braking.

| | Share | Peak thrust | Peak power | To 5 km/s | To 30 km/s | Laps | Voltage at 30 km/s |
|---|---|---|---|---|---|---|---|
| The book's sled, 10,250 t, setting at 1.0 | 1.0000 | 83.29 MN | 416.47 GW | 615 s | 189.7 min | 4.99 | 83.0 kV |
| L1 | 0.8786 | 73.18 MN | 416.47 GW | 700 s | 191.2 min | 5.00 | 76.3 kV |
| L2 | 0.8556 | 71.27 MN | 416.47 GW | 719 s | 191.6 min | 5.00 | 75.1 kV (76.6 with its own inductance) |
| L3 | 0.8246 | 68.69 MN | 416.47 GW | 746 s | 192.1 min | 5.00 | 73.4 kV (73.9) |
| The rounds' sled, 8,996 t, setting at 1.0 | 1.0000 | 83.29 MN | 416.47 GW | 540 s | 166.5 min | 4.38 | 83.0 kV |
| L1 | 0.8786 | 73.18 MN | 416.47 GW | 615 s | 167.8 min | 4.39 | 76.3 kV |
| L2 | 0.8556 | 71.27 MN | 416.47 GW | 631 s | 168.2 min | 4.39 | 75.1 kV (76.6) |
| L3 | 0.8246 | 68.69 MN | 416.47 GW | 655 s | 168.6 min | 4.39 | 73.4 kV (73.9) |

The setting leaves the coil's inductance as `lsm_config.py` has it. The figures in brackets are the same run with the winding's own inductance set in that process only. The stator's heat that `lsm_simulation.py` prints is its strip model's for rounds 11 to 13's winding. It is not this winding's heat. Part C has that.

## Part C. The cold, and Paul's question

The tape is the Theva AP tape, from the measured set in `D:\AST\ORE\Superconductors\Theva_data` (LOOKED UP; the files are listed under Sources). The turn's heat is round 53's method, and the pass, the still liquid, the pumped flow and the gases are round 54's, on this round's fields.

### 1. At 70 K on liquid nitrogen

**The field on the turn.** SIM, `C_heat_runs.txt`. At full current, in tesla:

| | At the sides, through the tapes' faces | At the end runs, through the faces | At the end runs, along the faces |
|---|---|---|---|
| Rounds 11 to 53 (round 53) | about 0.04 | 0.074 as a mean | |
| L1 as laid | 0.039 mean, 0.044 most | 0.113 mean, 0.27 most | 0.14 mean, 0.30 most |
| L1, the end runs' tape turned to the field | the same | 0.047 mean, 0.16 most | 0.18 mean, 0.34 most |
| L3, turned | 0.042 mean, 0.061 most | 0.044 mean, 0.15 most | 0.15 mean, 0.33 most |

"Turned to the field" means that each end run's stack is turned about the run until its faces lie along the field there (derivation C2). The sled's field can be met this way. The winding's own field cannot be met at the same time, because the two are out of step. How the stacks are held at those angles is not designed.

**The turn's heat and its limit.** SIM, `C1_at_70_K_on_liquid_nitrogen.txt`. 2,088 A at the most. The limit is the temperature at which the turn carries 0.97 of what its tape can. For comparison, rounds 11 to 53's winding with four stacks (round 54): 0.144 J at the mean place and 0.294 J at the worst, limits 78.1 and 77.4 K, and 20.2 MJ at a site for a launch with its braking.

| Winding | Stacks | End runs' tape | Thrust | Worst place's share of its limit | Heat in a cycle on a meter of turn, mean and worst | Limit, mean and worst place | Tape's heat, launch with braking, at a site |
|---|---|---|---|---|---|---|---|
| L1 | 4 of 9 | As laid | 73.2 MN | 0.52 | 0.64 and 2.79 J | 77.0 and 75.6 K | 114 MJ |
| L2 | 4 of 9 | As laid | 71.3 MN | 0.52 | 0.71 and 2.95 J | 76.9 and 75.4 K | 128 MJ |
| L3 | 4 of 9 | As laid | 68.7 MN | 0.51 | 0.60 and 3.51 J | 77.1 and 75.6 K | 107 MJ |
| L1 | 4 of 9 | Turned | 73.2 MN | 0.51 | 0.48 and 1.86 J | 77.3 and 75.5 K | 92 MJ |
| L2 | 4 of 9 | Turned | 71.3 MN | 0.50 | 0.57 and 1.87 J | 77.4 and 75.6 K | 111 MJ |
| L3 | 4 of 9 | Turned | 68.7 MN | 0.47 | 0.38 and 1.45 J | 77.8 and 76.1 K | 67 MJ |
| L1 | 9 of 4 | Turned | 72.4 MN | 0.50 | 0.37 and 1.60 J | 77.8 and 75.7 K | 92 MJ |
| L1 | 8 of 5 | Turned | 72.6 MN | 0.45 | 0.41 and 1.70 J | 78.2 and 76.4 K | 96 MJ |
| L2 | 9 of 4 | Turned | 69.1 MN | 0.49 | 0.42 and 2.14 J | 77.6 and 76.0 K | 113 MJ |
| L2 | 8 of 5 | Turned | 69.5 MN | 0.45 | 0.47 and 2.15 J | 78.1 and 76.7 K | 118 MJ |
| L3 | 9 of 4 | Turned | 65.0 MN | 0.43 | 0.19 and 0.59 J | 78.3 and 76.9 K | 43 MJ |
| L3 | 8 of 5 | Turned | 65.6 MN | 0.39 | 0.22 and 0.81 J | 78.8 and 77.5 K | 47 MJ |

Thin stacks as laid, with the tape not turned, are worse than four stacks: 0.43 to 0.73 J at the mean place and 2.9 to 3.4 J at the worst. A thin stack shields its own tapes less, so the turned tape matters most for thin stacks.

**The hottest place against its limit.** SIM. One pass at any speed of the launch, and the whole launch with its braking at eight places from 5 km to the far side. The liquid in three ways: (a) round 53's film by natural convection, (b) standing still, by conduction alone, (c) pumped at 0.41 m/s (round 54). The figure is how many kelvin the hottest moment stays under the limit. "None" means that it passes its limit.

| Winding | Stacks | End runs' tape | Mean place: (a), (b), (c) | Worst place: (a), (b), (c) | Flow that keeps the worst place 3 K under |
|---|---|---|---|---|---|
| L1, L2, L3 | 4 of 9 | As laid | none, none, none | none, none, none | none up to 3 m/s |
| L1 | 4 of 9 | Turned | none, none, none | none, none, none | none |
| L2 | 4 of 9 | Turned | none, none, none | none, none, none | none |
| L3 | 4 of 9 | Turned | none, none, 1.1 K | none, none, none | none |
| L1 | 9 of 4 | Turned | 4.0, 2.5, 5.4 K | none, none, none | none |
| L1 | 8 of 5 | Turned | 2.9, 0.8, 4.9 K | none, none, none | none |
| L2 | 9 of 4 | Turned | 3.3, 1.7, 4.8 K | none, none, none | none |
| L2 | 8 of 5 | Turned | 1.4, none, 4.0 K | none, none, none | none |
| **L3** | **9 of 4** | **Turned** | **5.2, 4.5, 6.7 K** | **1.1, none, 2.6 K** | **0.48 m/s** |
| L3 | 8 of 5 | Turned | 5.2, 4.4, 6.8 K | 0.3, none, 1.9 K | 0.61 m/s |

- **Through the whole launch** the hottest moments are the same within a kelvin, and the liquid on a meter of ring warms by 0.8 K for L3 with nine stacks of 4 and by 3 to 4 K for the windings that do not hold.
- **The hottest pass is no longer the one at 5 km/s.** Where the sled's field makes most of the heat, the heat for a second goes on rising above the corner speed. For L3's worst place the hottest pass is at 17 to 21 km/s.
- **The flow for L3 with nine stacks of 4:** 0.48 m/s past the tape, a film of 1,590 W/m2/K, 1.4 bar along a coil, and 44 W of pump on a meter of ring while it runs (FORMULA, Gnielinski, as round 54).
- **The plant.** On the spare of a site (11.9 kW less the 4.8 kW that stands on the stator, round 53) the heat of L3 with nine stacks of 4 allows 13 of the heaviest launches a day. For L1 and L2 it would allow 5 to 6.

### 2. "Does it need to run colder?"

Plainly, for each leading winding at 2,088 A:

- **L1 (73 MN): it does not hold at 70 K.** Its mean place holds with thin stacks and turned tape, with 2.5 to 5.4 K to spare. Its hottest place, an end run in the face right behind the poles' edge, passes its limit from 2 km/s up, pumped or not.
- **L2 (71 MN): it does not hold at 70 K,** in the same way.
- **L3 (65 MN with thin stacks): it holds at 70 K, with little to spare.** It needs nine stacks of 4, the end runs' tape turned to the field, and liquid pumped at 0.48 m/s for 3 K. With the liquid's own film it has 1.1 K, and with the liquid standing still it passes its limit.

**How far back the end runs would have to lie to hold at 70 K.** SIM, `C2_where_the_end_runs_hold_at_70_K.txt`. Lap turns with one layer of end runs 0.88 m high, the tape turned to the field, moved back from the face. Not all of this study was run: the cases with two layers and thin stacks, and one case of four stacks, are missing.

| First layer behind the face | Stacks | Thrust | Heat, mean and worst | Worst place: (a), (b), (c) | Flow for 3 K at the worst place |
|---|---|---|---|---|---|
| 30 mm | 9 of 4 | 65.8 MN (0.79) | 0.23 and 0.87 J | none, none, none | 1.08 m/s, 5.8 bar along a coil |
| 60 mm | 9 of 4 | 63.9 MN (0.77) | 0.20 and 0.79 J | none, none, 0.1 K | 0.90 m/s, 4.3 bar |
| 100 mm | 9 of 4 | 61.5 MN (0.74) | 0.18 and 0.69 J | none, none, 0.3 K | 0.75 m/s, 3.1 bar |
| 150 mm | 9 of 4 | 58.7 MN (0.71) | 0.16 and 0.63 J | none, none, 0.1 K | 0.69 m/s, 2.7 bar |
| 200 mm | 9 of 4 | 56.3 MN (0.68) | 0.15 and 0.50 J | none, none, 1.4 K | 0.54 m/s, 1.9 bar |
| 300 mm | 9 of 4 | 52.2 MN (0.63) | 0.13 and 0.40 J | 1.8, 0.1, 3.9 K | 0.31 m/s, 0.7 bar |
| 30 to 300 mm | 4 of 9 | 65.8 to 52.2 MN | 0.29 to 0.16 and 0.95 to 0.45 J | none in every case | 1.4 to 2.4 m/s, or none |
| Two layers 0.44 m high, 30 to 200 mm | 4 of 9 | 71.3 to 58.2 MN | 0.49 to 0.35 and 1.8 to 1.3 J | none in every case | none |

- **Moving back helps slowly.** The mean heat comes down to rounds 11 to 53's only at about 150 mm, where the thrust is 59 MN. The hottest place stays two to three times rounds 11 to 53's.
- **A lower band is hotter at any distance.** Two layers in 0.44 m make twice the heat of one layer in 0.88 m. The same 94 kA of end runs in half the height make twice the field of their own.
- **So at 70 K without a pump a flat winding of this kind holds only at about 52 MN,** and then with 1.8 K to spare. With liquid pumped at 0.3 to 1.1 m/s it holds with 3 K at 52 to 66 MN. The fast flows need 3 to 6 bar along a coil.

### 3. What colder would buy and cost

There are two ways to use the cold. Both were run.

**(a) The same tape, colder: range and less heat.** SIM, FORMULA for the plant. `C4_colder_with_the_same_tape.txt`. The turn of 36 tapes is kept and the coolant comes in colder. The tape is then at 0.15 of its limit at 50 K and 0.10 at 40 K. The limit stays at about 76 K, so the range is 26 K from 50 K and 36 K from 40 K. The heat falls as well, because a tape far from its limit lets less of the field in.

| Winding and stacks | Coolant in at | Worst place's share of its limit | Heat in a cycle, mean and worst | Range to the limit | Tape's heat, launch with braking, at a site | On a meter of ring, seven launches a day | Compressors on a meter, book's rule (at a site) | As plants are built | Radiators at 400 K on a meter, book's rule |
|---|---|---|---|---|---|---|---|---|---|
| L1, nine stacks of 4 | 70 K | 0.50 | 0.37 and 1.60 J | 6 K | 92 MJ | 25.1 W | 2,370 W (1.18 MW) | 395 W | 1.83 m2 |
| | 50 K | 0.15 | 0.23 and 1.36 J | 26 K | 45 MJ | 17.4 W | 2,440 W (1.22 MW) | 350 W | 1.88 m2 |
| | 40 K | 0.10 | 0.17 and 1.01 J | 36 K | 29 MJ | 14.9 W | 2,690 W (1.34 MW) | 410 W | 2.07 m2 |
| | 30 K | 0.07 | 0.12 and 0.77 J | 46 K | 16 MJ | 12.8 W | 3,150 W (1.58 MW) | 530 W | 2.42 m2 |
| | 20 K | 0.05 | 0.10 and 0.63 J | 56 K | 9 MJ | 11.7 W | 4,430 W (2.22 MW) | 1,080 W | 3.40 m2 |
| L1, four stacks of 9 | 50 K | 0.15 | 0.21 and 1.10 J | 26 K | 40 MJ | 16.6 W | 2,330 W (1.16 MW) | 330 W | 1.79 m2 |
| L2, nine stacks of 4 | 70 K | 0.49 | 0.42 and 2.14 J | 6 K | 113 MJ | 28.5 W | 2,680 W (1.34 MW) | 450 W | 2.08 m2 |
| | 50 K | 0.15 | 0.26 and 1.28 J | 26 K | 54 MJ | 19.0 W | 2,660 W (1.33 MW) | 380 W | 2.05 m2 |
| | 40 K | 0.10 | 0.20 and 0.91 J | 36 K | 38 MJ | 16.4 W | 2,960 W (1.48 MW) | 460 W | 2.28 m2 |
| L3, nine stacks of 4 | 70 K | 0.43 | 0.19 and 0.59 J | 7 K | 43 MJ | 17.2 W | 1,620 W (0.81 MW) | 270 W | 1.25 m2 |
| | 50 K | 0.13 | 0.08 and 0.40 J | 27 K | 17 MJ | 12.9 W | 1,810 W (0.90 MW) | 260 W | 1.39 m2 |
| | 40 K | 0.09 | 0.06 and 0.36 J | 37 K | 9 MJ | 11.7 W | 2,110 W (1.05 MW) | 320 W | 1.62 m2 |
| L3, four stacks of 9 | 50 K | 0.14 | 0.15 and 0.83 J | 26 K | 28 MJ | 14.7 W | 2,060 W (1.03 MW) | 290 W | 1.58 m2 |

"On a meter of ring" is what stands on the box (9.6 W, round 53) and the heat of seven of the heaviest launches a day. The rows at 70 K are for comparison: L1 and L2 do not hold there.

The compressors by the book's rule take about the same at 50 K as at 70 K, because the launch's heat falls as fast as the cost of a watt rises. At 40 K they take about a seventh more, and at 20 K about twice as much.

**In gas.** Gas through round 53's channels, coming in at the temperature given, with the slowest flow from 1 to 40 m/s that keeps the hottest place 3 K under its limit in the hottest pass.

| Winding and stacks | In at | Helium, 10 bar | Helium, 20 bar | Hydrogen, 10 bar | Hydrogen, 20 bar |
|---|---|---|---|---|---|
| L1, nine stacks of 4 | 50 K | 20 m/s: 7.7 K under, blower 42% of the turn's heat | 5 m/s: 4.8 K under, blower 2% | 20 m/s: 12.1 K under, 22% | 2 m/s: 6.0 K under, under 1% |
| | 40 K | 5 m/s: 8.5 K under, 1% | 2 m/s: 14.2 K under | 2 m/s: 7.3 K under | 1 m/s: 25.5 K under |
| | 30 K | 2 m/s: 14.7 K under | 1 m/s: 21.6 K under | liquid | liquid |
| | 20 K | 1 m/s: 30.7 K under | 1 m/s: 45.9 K under | liquid | liquid |
| L2, nine stacks of 4 | 50 K | 20 m/s: 5.8 K under, 36% | 5 m/s: 4.0 K under, 1% | 20 m/s: 9.4 K under, 19% | 2 m/s: 4.7 K under |
| | 40 K | 5 m/s: 4.3 K under | 2 m/s: 10.3 K under | 2 m/s: 4.4 K under | 1 m/s: 25.6 K under |
| L3, nine stacks of 4 | 50 K | 1 m/s: 3.2 K under | 1 m/s: 9.7 K under | 1 m/s: 5.2 K under | 1 m/s: 14.6 K under |
| | 40 K | 1 m/s: 15.5 K under | 1 m/s: 27.5 K under | 1 m/s: 24.2 K under | 1 m/s: 33.8 K under |
| L1, four stacks of 9 | 50 K | none up to 40 m/s | 40 m/s: 19.0 K under, blower 3 times the turn's heat | 40 m/s: 13.0 K under, 92% | 20 m/s: 17.3 K under, 25% |
| | 40 K | 20 m/s: 15.7 K under, 41% | 5 m/s: 4.8 K under, 1% | 10 m/s: 9.5 K under, 3% | 1 m/s: 13.0 K under |
| L3, four stacks of 9 | 50 K | 40 m/s: 14.5 K under, 2.4 times | 20 m/s: 14.4 K under, 59% | 40 m/s: 18.2 K under, 1.2 times | 5 m/s: 4.2 K under, 1% |

SIM for the turn, FORMULA for the film (Gnielinski, NIST's properties, as round 54). Each cell is the slowest flow that keeps 3 K; a faster flow keeps more. The blower's share is of the turn's heat while it runs, and where none is given it is under 1%.

- **Thin stacks matter in gas too.** With four stacks, gas at 50 K has to run at 20 to 40 m/s and the blower makes a quarter to three times the turn's heat. With nine stacks of 4 at 20 bar a few meters a second are enough.
- **Hydrogen at 40 K and 20 bar is hardly a gas.** It is near its critical point (33 K and 13 bar), and a liter of it takes up heat much as a liquid does. That is why 1 m/s is enough. Below 31 to 33 K hydrogen at 10 to 20 bar is liquid.
- **Helium at 10 bar** does not hold four stacks at 50 K at any speed up to 40 m/s.

**(b) Fewer tapes at the colder temperature.** SIM, `C3_colder_on_helium_or_hydrogen_gas.txt`. The tape's limit is read from the measured data in each winding's own field, and the turn is given the fewest whole tapes that keep its worst place at half of its limit.

| | 70 K | 50 K | 40 K | 30 K | 20 K |
|---|---|---|---|---|---|
| Tapes in a turn, L1 and L2 | 40 (4 of 10) | 12 | 8 | 6 to 8 | 4 |
| Tapes in a turn, L3 | 36 (4 of 9) | 12 | 8 | 6 to 8 | 4 |
| Tape on a meter of ring, L1, two stacks | 31.4 kg with 36 | 10.4 kg | 7.0 kg | 5.2 kg | 3.5 kg |
| Thrust, L1, with those tapes in 4, 2 and 1 stacks | 73.2 MN | 73.3, 73.6, 73.8 MN | 73.3, 73.6, 73.8 | 73.3, 73.7, 73.8 | 73.4, 73.7, 73.8 |
| Thrust, L2 | 71.3 MN | 71.7, 72.6, 73.1 MN | 71.7, 72.7, 73.2 | 71.7, 72.7, 73.2 | 71.8, 72.8, 73.3 |
| Thrust, L3 | 68.7 MN | 69.3, 70.5, 71.1 MN | 69.4, 70.6, 71.1 | 69.4, 70.7, 71.1 | 69.5, 70.7, 71.2 |
| L1, two stacks: heat in a cycle, mean and worst | | 0.22 and 0.75 J | 0.17 and 0.53 J | 0.13 and 0.40 J | 0.12 and 0.36 J |
| L1, two stacks: limit at the worst place, and range | | 63.8 K, 14 K | 57.0 K, 17 K | 51.0 K, 21 K | 41.4 K, 21 K |
| L1, two stacks: tape's heat, launch with braking, at a site | 92 MJ | 30.9 MJ | 22.4 MJ | 17.4 MJ | 15.3 MJ |
| L1: compressors on a meter, book's rule; as plants are built | 2,370 W; 390 W | 2,130 W; 300 W | 2,490 W; 380 W | 3,220 W; 540 W | 4,820 W; 1,170 W |
| L1: radiators at 400 K on a meter, book's rule | 1.83 m2 | 1.64 m2 | 1.92 m2 | 2.47 m2 | 3.70 m2 |

- **By the rule of half, 70 K asks 40 tapes on L1 and L2,** not 36: their end runs sit in a stronger field than rounds 11 to 53's did.
- **Fewer tapes hardly make the band lower or the thrust higher.** With the tape upright in the end run a channel is 9 mm high whatever is in it: 3 mm of tape and 3 mm of coolant each side. The gain is 0.1 to 0.6 MN on L1. On L3, whose tape lies level, it is 0.6 to 2.4 MN.
- **Fewer tapes leave little range and little surface.** The limit comes down with the tape: 14 K of range at 50 K and 17 K at 40 K. With two stacks, gas at 50 K holds L1 only as hydrogen at 20 bar and 40 m/s, 7 K under its limit, and the blower then makes as much heat as the turn. It does not hold L3 at 50 K at all. So way (a) is the one that works in gas.

**The cold plant's rule, and where it is from.** The book, Equation 14.1: the plant reaches 5% of the ideal between the cold and its radiators at 400 K. That is (400 - T) / T / 0.05 watts of compressor for a watt removed: 94 at 70 K, 140 at 50 K, 180 at 40 K, 247 at 30 K and 380 at 20 K. The tool (`tools/round44_fed_floor.py`): the share of the ideal that large plants reach, 0.30 at 70 K and 0.206 at 20 K looked up in round 44, 0.35 at 50 K and 0.30 at 30 K assumed there, 0.325 at 40 K assumed here: 16, 20, 28, 41 and 92 watts for a watt. Radiators: 1,306 W/m2 at 400 K, the book's.

**What stands on the box** with no shield is taken as round 53's 9.6 W on a meter of ring at every temperature (FORMULA: the foils' formula changes it by 1%). With a nitrogen shield at 70 K around a colder winding it would be far less at the low temperature (round 54). Not worked out for these boxes.

**The gas as an insulator.** LOOKED UP in round 54; nothing new was opened. Round 53 takes 3.8 kV/mm for liquid nitrogen and 5 kV/mm for glass fiber. Helium gas at 77 K between smooth plates breaks down at 2.3 kV/mm at 5 bar, 4.3 at 10 bar and 7.5 at 20 bar, and along a glass fiber surface at 2.5 to 4 times less. A gas holds off voltage in step with its density, so the same pressure at 50 K is worth about 1.5 times as much [ASSUMED: Paschen's law, not a measurement at 50 K]. The coil's voltage is 74 to 77 kV on these windings. The glass fiber walls hold it, not the 3 mm of coolant. But every channel's wall is a path along glass fiber in the gas. NOT WORKED OUT for this box. A figure for pure cold hydrogen gas was NOT FOUND in round 54.

**The blower's heat.** It is in the table: 1 to 2% of the turn's heat for thin stacks at 20 bar. It runs only around a pass, as round 54's pump does.

## Part D. The 5 m coil, the inverters, and what rested on 83.3 MN

### 1. The coil that spans 5 m of its 6 m pole (a variant, not chosen)

SIM for the thrust, FORMULA for the rest. `D1_the_5_m_coil_and_the_inverters.txt`. The sled's poles stay 6 m apart, so the frequency stays 2,500 Hz at 30 km/s (round 54). A 5 m coil has 62 end runs past a place in place of 74, so its bundle is lower, and that gives back part of what the shorter coil loses.

| | L1, 6 m | L1, 5 m | L2, 6 m | L2, 5 m | L3, 6 m | L3, 5 m |
|---|---|---|---|---|---|---|
| Thrust at 2,088 A | 73.2 MN | 72.0 MN | 71.3 MN | 68.8 MN | 68.7 MN | 66.3 MN |
| Current for 83.3 MN | 2,376 A | 2,414 A | 2,440 A | 2,526 A | 2,532 A | 2,622 A |
| Face | 2.58 m | 2.49 m | 2.45 m | 2.45 m | 2.48 m | 2.46 m |
| Turn | 16.5 m | 14.5 m | 16.6 m | 14.6 m | 16.3 m | 14.2 m |
| Tape on a meter of ring, 36 tapes | 31.4 kg | 27.6 kg | 31.6 kg | 27.8 kg | 30.9 kg | 27.0 kg |
| Thrust for a kilogram of tape on a meter | 2.33 MN | 2.61 MN | 2.25 MN | 2.48 MN | 2.22 MN | 2.45 MN |

So on L1 the 5 m coil costs 1.6% of the thrust and saves 12% of the tape. On L2 and L3 it costs 3.5%. L2 was kept at six bundles and L3 at six planes, though five would do. The heat and the ripple of the 5 m coil on these windings were not run.

### 2. The inverters: round 54's figures again

FORMULA (derivation B1). No new study.

| | Most current | Voltage at 30 km/s | Largest MVA of a coil at one time | GVA under the sled | Highest voltage times highest current |
|---|---|---|---|---|---|
| The book's flat coil (round 54) | 2,088 A | 83.0 kV | 29.6 | 419 | 86.6 MVA |
| L1, the book's current | 2,088 A | 76.3 kV | 29.9 | 424 | 79.6 MVA |
| L1, the current for 83.3 MN | 2,376 A | 72.4 kV | 30.6 | 434 | 86.0 MVA |
| L2, the book's current | 2,088 A | 76.6 kV | 33.0 | 468 | 80.0 MVA |
| L2, the current for 83.3 MN | 2,440 A | 73.9 kV | 35.7 | 507 | 90.1 MVA |
| L3, the book's current | 2,088 A | 73.9 kV | 31.4 | 446 | 77.2 MVA |
| L3, the current for 83.3 MN | 2,532 A | 69.8 kV | 34.0 | 483 | 88.4 MVA |

The last column is the way Table 9.5 counts its 86.6 MVA. Round 54's weights of 421 to 907 kg on a meter of ring go with the switches' voltage times current, so they change in the ratio of the last column to 86.6: down by 8 to 11% at the book's current, and within 4% either way at the current for 83.3 MN. L2 and L3 have more inductance, so a coil takes 7 to 22% more MVA at one time than its power.

### 3. What in rounds 11 to 53 rested on 83.3 MN at 2,088 A in the set-back winding

A list, not a rerun. "Changes" is for the leading windings at 2,088 A unless said.

**Figures that change:**

| What | Where | It had | On a leading winding |
|---|---|---|---|
| The thrust at 2,088 A | Table 9.5, Equation 10.2, rounds 11 to 53 | 83.3 MN | 68.7 to 73.2 MN (SIM). The set-back winding itself gave 31.6 MN (round 54). |
| The launch's time | Chapter 10; rounds 48 to 53 | 190 min; 167 min | 191.2 to 192.1 min; 167.8 to 168.6 min (SIM) |
| The sled's braking | Rounds 20 to 53 | 97.2 min; 74.0 min | 97.9 to 98.4 min; 74.6 to 74.9 min (SIM) |
| The speed up to which the full current flows | Chapter 10, round 13 | 5 km/s | 5.7 to 6.1 km/s (FORMULA) |
| The tape on a meter | Table 9.5; rounds 53 and 54 | 31.7 kg (30 tapes, 20 m turns); 35.9 kg (34 tapes) | 30.9 to 31.6 kg with 36 tapes, because a flat turn is 16.3 to 16.6 m. By the rule of half, 40 tapes on L1 and L2: about 35 kg (SIM). |
| The heat a launch with its braking leaves at a site | Round 53: 20.2 MJ of tape, 23.6 MJ in all; round 54: 17.7 MJ with eight stacks. The book's Section 14.5 has 97 MJ. | | 43 to 128 MJ of tape at 70 K, by winding and stacks (SIM) |
| The heaviest launches a day on the plant's spare | Round 53: 26 at a mean site (20 with the bearing's heat) | | 13 for L3 with thin stacks; 5 to 6 for L1 and L2, which do not hold at 70 K anyway (FORMULA) |
| The hottest place against its limit | Round 54: 3.2 K to spare with eight stacks and the liquid standing still | | None for L1 and L2. L3: none with the liquid still, 1.1 K with its film, 2.6 K pumped at 0.41 m/s (SIM) |
| The coil's voltage at 30 km/s | Table 9.5, round 13 | 83 kV | 73.9 to 76.6 kV (FORMULA). The 16.6 mm of glass fiber for 83 kV would be about 15 mm. Not redone. |
| The coil's inductance | `lsm_config.py`, rounds 11 and 12 | 3.365 mH | 3.46 to 4.80 mH (SIM) |
| The inverters | Round 54 | 29.6 MVA at one time, 419 GVA under the sled | 29.9 to 33.0 MVA, 424 to 468 GVA (FORMULA) |
| The box | Round 53: 788 kg on a meter, of which 596 kg glass fiber; 15.1 m2 of surface; 9.6 W standing | | The legs and the bands a meter back are gone. Glass fiber by round 53's rule on this round's sections: about 430 kg for L1 and 460 kg for L2. L3 as one solid body six planes deep is about 1,380 kg, and about 540 kg if its sides are brought forward into the face below the bundles, which thin stacks do not allow (FORMULA, an estimate, `D2_the_box_an_estimate.txt`; not designed). The surface, and what stands on it, were not worked out. |
| The nitrogen in the channels | Round 53: 78 kg on a meter | | About 70 kg with four stacks, 117 kg with nine (FORMULA) |

**Figures that change only if the current is raised to give 83.3 MN** (2,376 to 2,532 A): the leads' heat, which goes as the square of the current, is 30 to 47% more (round 53's lead for seconds); the limit comes down by about 0.9 K for each tenth more current (round 54), so 1.3 to 1.9 K; the tape and its heat rise with the current. Not run.

**What does not change:** the pole pitch of 6 m and the 2,500 Hz; the 17 turns and the 14,190 coils under the sled; the 416 GW; the 60 degree load angle; the 100 kV limit, which is not reached; round 53's way of feeding the coils and the seconds a coil carries current; the sled's field coils at the 0.10 T setting.

**What rested on the set-back winding's field and was not run again:** the ripple on the sled's warm plate and its heat (round 54: 344 GJ for the 6 m coil); the stator's field at the sled's field coils (round 53); the force across the gap between stator and sled (round 52); the rule that no whole metal may lie in the stator's face, which now covers a face of 2.5 m (round 48).

## What was not run, and what is not shown

- **The current that gives 83.3 MN was not run in the cold.** Part C is at 2,088 A.
- **The study of end runs moved back** is not complete: two layers with thin stacks, and one case of four stacks, were not run. It was stopped to finish the round.
- **The fewer-tapes cases at 50 to 20 K** were run in the heat and in gas for L1 and L3 with two stacks only. L2 has its tape count and its thrust.
- **The 5 m coil's heat, limit and ripple** on the leading windings.
- **The end runs' field on the sled:** its warm plate, its cryostats, its field coils. The end runs carry 94 kA at their peak and now lie opposite the poles' edge.
- **The force on the end runs** and how the bundles are held, and the force across the gap.
- **How a stack is turned to the field** in an end run and held there, and the quarter twists of L1 and L2. The transposition of the stacks is taken as perfect, as in rounds 53 and 54.
- **The sides of L1 and L2 with thin stacks.** They need two planes for their walls. Not laid out. The cold figures for L1 and L2 with thin stacks are for the fields of the one-plane layout.
- **The stack at 2,500 Hz.** No measurement above 507 Hz was found in round 54, and nothing new was looked up in this round.
- **A whole launch in gas.** One pass at each speed only. The gas's pressure in the box was not worked out.
- **The worst place** is one of 186 to 330 places sampled on a turn, away from the corners by 0.15 m, as in round 53. A finer search could find a hotter one.
- **The sled off the middle of the track** was run for the thrust only.
- **A shorter or lower pole on the sled,** or another shape of its edge, would change where the best line is and how strong the field there is. That is the sled's design and was not touched.

## Every assumed figure

| Figure | Value | What rests on it |
|---|---|---|
| The rib between two turns of one coil | 2 mm (4.9 kV needs 1 mm at 5 kV/mm) | The height of every bundle and band |
| The wall between two coils | 16.6 mm, round 53's rule for the whole 83 kV | The least distance behind the face, the planes' spacing, every thrust in Part A |
| The stacks share the current evenly | Yes, by changing places (rounds 53 and 54) | All of Part C |
| A turn's limit is 0.97 of its critical current | Round 53's | The limits |
| Liquid or gas on every side of every stack | 3 mm, round 53's | Channels, films, flows |
| An end run's stack can be turned to any angle with no more room | Yes | The rows marked "turned" |
| Pumps' and blowers' efficiency | 0.63, round 53's | Pump and blower power |
| The share of the ideal a plant reaches at 40 K | 0.325, between round 44's 0.35 and 0.30 | "As plants are built" at 40 K |
| What stands on the box at any temperature, no shield | 9.6 W on a meter, round 53's | The plant's figures in Part C item 3 |
| The other heat of a launch | 6.7 kJ on a meter, round 48's | The same, and launches a day |
| A gas holds off voltage in step with its density | Paschen's law | The 1.5 times at 50 K |
| The coil's voltage for an ampere in Part B | Each winding's own inductance from filaments, with the stacks' section as its geometric mean distance | Volts and MVA |
| A nested coil's phase | That of the middle of its sides; lap turns by their 2 m belt as round 53 | The fields of L2 and L3 |
| The belts' factor 3 / pi for every winding | As `lsm_config.py` | Every thrust |

## Sources

Nothing was looked up on the web in this round. Every outside figure is from the repository's own lookups, named where it is used, or from the tape data on disk.

- **The tape.** `D:\AST\ORE\Superconductors\Theva_data`: THEVA Pro-Line Advanced Pinning, sample TPL4622-AP, measured at the Robinson Research Institute in April and May 2024 (the folder's `Description.txt`; figshare 25893079). The files used are `20K`, `22.5K`, `25K`, `27.5K`, `30K`, `32.5K`, `35K`, `37.5K`, `40K`, `45K`, `50K`, `55K`, `60K`, `65K`, `70K`, `75K`, `77.5K` and `80K angle dependences.xlsx`, each with a sheet for every field. The tools read them through `tools/tapes_measured.py`. Five of the files were read directly and compared with the module at four fields and angles each: the same to the ampere (`C0_the_tape_data.txt`). Temperatures between two files are on a straight line of the logarithm, as rounds 50 and 53 have it. The folder `SuperPowerHM` was not used: the book's tape is the Theva AP tape.
- **Round 53's lookups** (`runs\round53_logs\lookup_box_loop.md`, `lookup_materials.md`): 5 kV/mm for glass fiber and 3.8 kV/mm for liquid nitrogen at 77 K; nitrogen's properties; Hastelloy's heat capacity from 20 K.
- **Round 54's lookups** (`runs\round54_logs\lookup_notes.md`): the NIST tables for helium and hydrogen, the breakdown of cold helium gas, Gnielinski's formula.
- **Round 44's** share of the ideal for cold plants (`tools/round44_fed_floor.py`).
- **The book, read only:** `V1\book\Vol_III_Ch09.md`, `Ch10.md`, `Ch14.md`, `Ch16.md`, and the draft `Vol_III_ChXX_sled_and_track.md`.

## Book checks (reported, nothing edited)

**Table 9.5, row by row.**

| Row | The book | This round |
|---|---|---|
| Stator length | 44,473 km | Stands. |
| Pole pitch | 6 m | Stands. Ruled. |
| Turns in each stator coil | 17 | Stands. |
| Coils | 1.46 for each phase in each pole pitch; 14,190 face the sled | Stands. A nested coil has to be a whole coil of 17 turns, so 1.46 coils in a belt cannot be built as written; it holds as a mean. |
| Coil current | 2,088 A at the peak, 712 A at 30 km/s | At 2,088 A a flat winding that can be built gives 69 to 73 MN. Its current at 30 km/s is 770 to 800 A, because the full current flows up to 5.7 to 6.1 km/s. For 83.3 MN: 2,376 to 2,532 A. |
| Stator coil tape | 3 mm, on edge, 30 soldered layers; 31.7 kg on a meter | A solid bar overheats (round 53). By the rule of half the leading windings ask 36 to 40 tapes. With flat turns of 16.3 to 16.6 m, 36 tapes are 30.9 to 31.6 kg. "On edge" holds for the sides; in the end runs the tape has to lie along the field. |
| Gap | 100 mm | Stands. Ruled. |
| Coil voltage limit | 100 kV; 83 kV at 30 km/s | 74 to 77 kV at 30 km/s at 2,088 A; 70 to 74 kV at the current for 83.3 MN. |
| Sled length | 10 km | Not this round's. |
| Sled hardware mass | 525 kg/m | Not this round's. Rounds 44 to 53 have 8,996 t for sled and spacecraft. |
| Sled magnet field at the gap | 0.10 T, lowered to 0.049 T at 30 km/s | With the full current up to 5.7 to 6.1 km/s it is lowered to 0.051 to 0.053 T at 30 km/s (FORMULA). |
| Design launch | 5,000 t to 30 km/s | Stands. |
| Peak thrust | 83 MN, 0.83 g | 69 to 73 MN at 2,088 A: 0.68 to 0.73 g on 10,250 t. |
| Peak power | 416 GW | Stands. |
| Peak supply frequency | 2,500 Hz | Stands. |
| Inverters | 86.6 MVA a coil, 1,229 GVA under one sled | Round 54: the two peaks never meet. At one time 30 to 33 MVA a coil and 424 to 468 GVA at 2,088 A. |
| Launch duration | 190 minutes, 5.0 laps | 191 to 192 minutes, 5.0 laps, at 2,088 A. |

**Equation 10.2 and the text around it.** The brief names Section 10.4. Chapter 10 as it stands has Sections 10.1 to 10.3; Equation 10.2 is in Section 10.1 under "LSM versus LIM". The equation gives 83.3 MN as the field times the area of the upright sides. That is a flat coil whose end runs lie on the line of its sides' ends. Both of this round's methods give it 83.3 to 83.4 MN, so the equation is right for that coil. No coil that can be built has all its end runs there. The book does not say where the end runs lie. Equation 10.1's 0.062 T is not touched. The sentence that the voltage at the terminals is 83 kV at 30 km/s holds for the flat coil with 3.365 mH.

**Section 14.5.** It has the stator's heat at 64 MJ for each site for the design launch and 97 MJ with the braking, and about ten of the heaviest launches a day. Round 53 found 23.6 MJ for the set-back winding with four stacks. On a flat winding at 70 K the tape's heat is 43 to 128 MJ with the braking, and the plant's spare carries 13 launches a day for L3 with thin stacks and 5 to 6 for L1 and L2. The section says nothing of the hottest place of a turn. "How far the nitrogen warms while that heat waits to be removed has not been worked out": 0.8 K in a launch for L3 with thin stacks, 3 to 4 K for L1 and L2 at 70 K. The section's "persistent mode" for the sled's coils was reported in round 53 and is not this round's.

**Table 16.1.** It has no line for the stator or for the inverters. Round 53 had 788 kg on a meter for the stator's box. A flat winding's box is a different shape and was not weighed again; the estimate above is 420 to 530 kg of glass fiber in place of 596. The inverters' line is not ruled and is not proposed here.

**The draft of Chapter 11 (`Vol_III_ChXX_sled_and_track.md`), read only.** Section 11.4 does not say where the motor's stator stands beside the ladder walls, or how high it is. Section 11.3 has it "in the two walls of the U" for the arrangement with coils in the floor only.

## How this round was done

I ran every run myself, and no helper was used. Nothing was looked up outside the repository and the tape folder.

**Another session was working in the repository** on round 56. I made only files of my own (`tools\round57_*.py`, `runs\round57_logs\`, `docs\round57_*`) and the one setting in `lsm_config.py` and `lsm_simulation.py`. I ran no git command. My runs were held to 8 threads. I stopped only processes that I had started.

**A fault of mine that the checks caught.** My first FORCE method took the sled's field at 24 positions in a cycle and came out 1.4% low on the book's flat coil. With 192 positions it gives 83.34 MN against the FLUX method's 83.37. Round 53's field routine also uses 24 positions; its fields are used here only through its heat method, with this round's own fields at 192.

**Checks.** The two thrust methods agree within 0.06% on every winding. The book's flat coil comes out at 83.3 to 83.4 MN. Rounds 11 to 53's winding at 31.6 MN and round 54's nearest case at 63.6 to 63.7 MN, as round 54 had them. The sled's field kept on a grid gives the same quarter turn as the field worked out place by place, to five figures. The span factor of a 5 m coil is 0.9659 by the run and by the formula. The inductance routine gives Grover's formula for a rectangle and Neumann's integral for two filaments to six figures. The winding's own field through the face at the sides of rounds 11 to 53's winding is 0.036 T, against round 53's 0.034 T with straight legs. The tape module agrees with the folder's files to the ampere. The book's run with the new setting at 1.0 prints the same bytes as before.

**The tests.** `tests\test_reference_values.py` was run once, at the end, with `PYTHONUTF8=1`: 32 passed and 11 skipped, as before. It passed at the first run, so no clash with the other session was seen.

## Files

- Tools: `tools/round57_winding.py` (the thrust against where an end run lies, the bands), `tools/round57_ways.py` (the windings), `tools/round57_geom.py` (the leading windings in three dimensions, the inductance), `tools/round57_motor.py` (Part B, Part D items 1 and 2, the sled off the middle), `tools/round57_cold.py` (Part C).
- Formulas: `docs/round57_derivations_2026-12.md`.
- Logs: `runs/round57_logs/`: `A1` to `A4`, `B1` to `B3`, `C0` to `C4`, `C_heat_runs.txt`, `D1`, `D2`, `G_checks.txt`, with their `.json` files; `md/` holds the launches of `lsm_simulation.py`. The three `C_heat*.json` files hold the heat runs; three were kept so that parts could run side by side.
- Changed: `lsm_config.py`, `lsm_simulation.py` (the one setting, default 1.0).
