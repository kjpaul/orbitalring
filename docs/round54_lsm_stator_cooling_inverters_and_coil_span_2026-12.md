# Round 54: the LSM's stator: a winding that stays cold at 70 K, its inverters, and a coil that spans 5 m of its 6 m pole

17 December 2026. Brief: `Vol_III\Claude_Code_instructions_round54_lsm_stator_cooling_inverters_and_coil_span_2026-12-16.md`. Report only: nothing in the book was edited, no existing tool was changed, and no default was changed.

This round is about the mass driver's motor only: the LSM's stator in the walls beside the sled's track, all around the ring. It is not about the ring's LIMs or the sled's bearing.

Every result is marked SIM (a run in time or a field calculation), FORMULA (a closed formula, derived in `docs/round54_derivations_2026-12.md` or cited) or ASSUMED. Names of logs are files in `runs\round54_logs\`.

**The winding in a few words.** A turn of the stator goes up the face of the wall, back along the track, and down again. The two upright sides push the sled. The two end runs along the track only close the loop. Rounds 11 to 53 put the end runs 1 m behind the face, out of the sled's way, and join them to the sides with four short legs.

## The plain answer

1. **NEW, not asked for, and the most serious finding: the stator as laid out gives about 38% of the book's thrust.** The book's 83.3 MN (8,490 t at sea level) is the thrust of a flat coil. With the end runs 1 m behind the face, the sled's field also crosses the four legs, and there it pushes the wrong way. What is left is 31.5 to 31.7 MN (3,210 to 3,230 t). Two methods that share no code agree. The cure is to move the end runs close behind the face and higher and lower than the sled's poles. That gives 63.6 MN (6,490 t), and the climb to 30 km/s then takes 170 minutes in place of 167 (with the 8,996 t sled and spacecraft of rounds 48 to 53; the book has 10,250 t and 190 minutes). The layout is Paul's to choose, and the figures below have to be checked again on the one chosen.

2. **The winding can be kept cold at 70 K, and thinner stacks do it.** Split the same 34 tapes into eight thin stacks in place of four. Then the hottest spot stays 3 K or more under its limit even if the liquid beside the tape does not move at all. No pump is needed for that. A slow flow adds 2 to 3 K more.

3. **Round 53's cure, four stacks, is not enough without a pump.** Its worst place reaches 77.1 K with round 53's own film and goes over its limit if the liquid stands still. With the liquid pumped at 0.41 m/s it holds at 74.4 K.

4. **Cold gas: yes, helium or hydrogen gas would carry the heat away,** if it comes in at about 50 K and at 5 to 20 bar. The range then is 27 K in place of 7. At 1 bar it does not work, and from 66 K it needs a blower that makes a third to twice as much heat as the coil does. Gas is a poorer electrical insulator than the liquid, and no superconducting machine cooled with hydrogen gas was found.

5. **The number of inverters cannot come down, but their mass can.** Paul is right that an inverter cannot serve two coils under the same sled. To share, coils must be 10 km apart, and the cables for that would weigh 141 t on each meter of ring. The mass is another matter. An inverter that works for seconds and then rests for hours comes to about 420 to 910 kg on a meter on paper, where round 53 had 5,000 to 10,500. Nobody has built one. [SPECULATIVE]

6. **The book asks too much of the inverters.** The 86.6 MVA in Table 9.5 is the highest voltage times the highest current, and no coil ever has both together. At any one moment a coil takes 29.6 MVA at the most, and the coils under the sled take 419 GVA, not 1,229.

7. **The 5 m coil does not raise the frequency, and it is worth taking.** The frequency comes from the sled's poles, which stay 6 m apart: 2,500 Hz at 30 km/s for both coils, in the run. The 5 m coil needs 3.3% more current for the same thrust, and 10% less tape. The stator's ripple heats the sled's plate 3.3 times less. That is less than round 53's formula promised.

### What waits for Paul

Each names its system.

1. **The LSM stator's end runs: where do they go?** There are three ways. (a) Leave them 1 m behind the face and accept about 32 MN: the climb to 30 km/s takes about 218 minutes in place of 167, and the tape makes roughly eleven times the heat. (b) Leave them there and raise the current by 2.6 times, with 2.6 times the tape and about seven times the heat. (c) Put them 0.1 m behind the face, from 1 to 1.5 m above and below the middle of the track: about 64 MN at the same current, 170 minutes, about twice the heat. I recommend (c). It makes the stator's face 3 m high in place of 2 m, and nobody has drawn whether the channel has that room. Which one should the next round work through?
2. **The stator's turn (Table 9.5).** Eight thin stacks in place of the solid bar, with the tape on edge all round. I ran 34 tapes, which is 4.25 in a stack. To build it takes a whole number, such as nine stacks of 4 (36 tapes, 38 kg on a meter) or eight of 5 (40 tapes, 42 kg). Shall the book carry that?
3. **The stator's coils: 5 m or 6 m along the track.** I recommend 5 m. Paul's doubt was the frequency, and it does not change. Shall the book take it?
4. **The inverters' line in Table 16.1.** The table has nothing for them. Shall it carry about 800 kg on each meter of ring, marked as speculative? That is the figure if the rest of an inverter weighs four times its switches.

## The thrust (found while checking Part C)

**How it came up.** To compare the 5 m coil with the 6 m coil I worked out the push on every piece of a turn in three dimensions. The 6 m coil gave 31.7 MN where `lsm_simulation.py` has 83.3. I took that for an error and checked it by a second way: the sled's magnetic flux through the closed loop of the turn (Neumann's integral). It uses no field and shares no code. For a flat coil it gives 83.3 MN, exactly the book's figure. For the coil with its end runs set back it gives 31.5. So the difference is real. `lsm_simulation.py` counts only the two upright sides, as if the rest of the turn were not in the sled's field.

**Why.** A turn pushes in proportion to the sled's flux that goes through it. A flat turn catches all the flux that enters between its sides. If the ends of the loop are 1 m further back, much of the flux bends around and leaves between the legs, above and below. It counts for nothing.

SIM and FORMULA (C1, C2), `C1_motor_with_a_5_m_span.txt`. Thrust for 2,088 A:

| Where the end runs lie | Thrust | Mass at sea level | Of the flat coil |
|---|---|---|---|
| Flat in the face, as Equation 10.2 counts it | 83.3 MN | 8,490 t | 1.00 |
| **1 m back, 0.5 to 1.5 m up (rounds 11 to 53)** | **31.5 MN** | **3,210 t** | **0.38** |
| 0.5 m back, the same height | 41.4 MN | 4,220 t | 0.50 |
| 0.25 m back, the same height | 50.2 MN | 5,120 t | 0.60 |
| 1 m back, 1 to 2 m up | 37.2 MN | 3,790 t | 0.45 |
| 0.1 m back, 1 to 2 m up | 57.1 MN | 5,820 t | 0.69 |
| **0.1 m back, 1 to 1.5 m up** | **63.6 MN** | **6,490 t** | **0.76** |

"Up" is above the middle of the track, and as much again below it.

**What each choice asks.** FORMULA (C6), `C4_what_the_layout_asks.txt`, for 8,996 t and 416 GW. The heat is the tape's in the climb, as an estimate and not a run. A coil's own voltage for each ampere is kept as it is [ASSUMED].

| | Most current | Minutes to 30 km/s | Volts at 30 km/s | Most MVA at one time, at 5 or 30 km/s | Heat against the flat coil |
|---|---|---|---|---|---|
| Flat coil, as the book counts | 2,088 A | 167 | 83 kV | 30 | 1 |
| 1 m back, same current | 2,088 A | 218 | 87 kV | 82 | about 11 |
| 1 m back, same launch | 5,512 A | 167 | 87 kV | 121 | about 7 |
| **0.1 m back, 1 to 1.5 m up, same current** | 2,088 A | 170 | 64 kV | 30 | about 2 |
| The same, same launch | 2,733 A | 167 | 64 kV | 33 | about 1.7 |

The launch loses little time in the recommended layout because most of it runs at full power, not at full thrust. 157 of its 167 minutes are above 5 km/s.

**What this touches.** Table 9.5, Equation 10.2 and the text of Section 10.4 around it, and every figure of rounds 11 to 53 that rests on 83.3 MN at 2,088 A. It also touches this round: the temperatures of Part A and the weights of Part B are for 2,088 A and for the book's fall of the current above 5 km/s. With twice the heat a launch, Part A has to be run again on the chosen layout. The plant's spare would also shrink. The sled's field coils could be made stronger in place of the stator's current. That was not worked out.

## Part A. A winding that stays cold at 70 K

The turn is round 53's: 34 tapes of Theva AP, on edge all round, with 3 mm of nitrogen under pressure on every side of every stack. The limit is the temperature at which the turn's current reaches 0.97 of what its tape can carry: 78.1 K at the mean place of the winding and 77.4 K at the worst.

A pass at 5 km/s is the hard one. It lasts 2 s and leaves 117 J on a meter of turn at the mean place and 238 J at the worst. Each square meter of tape surface then gives off 1.9 kW and 3.9 kW.

### 1. The film as it usually is

"Film" is how many watts a square meter of tape gives to the liquid for each kelvin between them. SIM, `A1_the_film.txt`. Four stacks, the hottest moment of one pass, in kelvin:

| Film, W/m2/K | Mean place at 1, 2, 5 km/s | Worst place at 1, 2, 5 km/s |
|---|---|---|
| 10 | over, over, over | over, over, over |
| 30 | over, over, over | over, over, over |
| 100 | 74.7, 77.6, over | over, over, over |
| 300 | 71.8, 73.4, 76.8 | 74.1, over, over |
| 1,000 | 70.8, 71.2, 72.6 | 71.7, 72.7, 76.0 |
| Round 53's formula (640 to 810) | 71.2, 71.8, 73.6 | 72.4, 73.6, 77.1 |
| Measured on a 25 mm copper ball (210 to 430) [1] | 72.5, 73.6, 76.1 | 74.1, 76.0, over |
| The liquid standing still | 72.3, 73.1, 74.5 | 75.3, 77.1, over |

- **At 10 and 30 nothing holds. At 100 and 300 only the mean place holds, and not at every speed.** So the book session was right: round 53's four stacks were not shown to hold.
- **But 10 to 100 cannot happen in a pass.** Those are figures for a steady state. In the first seconds the liquid next to the tape is still cold, and it soaks up heat by plain conduction, with no movement at all. Over a pass that alone is worth 188 W/m2/K at 1 km/s and 420 at 5 km/s (FORMULA, A2). That is the floor, and the last row of the table is the safe case to design for.
- **Gravity.** Round 53's formula used 7.96 m/s2. On the casing it is 7.92. The film falls by 0.14%. Gravity also helps only where the gaps stand upright. In the end bands the stacks' faces lie level, so the natural flow there is NOT KNOWN. The row for the still liquid does not need it.
- Round 53 gave 76.4 K for the worst place. With finer tables it is 77.1 K.

### 2. Pumped flow

FORMULA for the film (Gnielinski's for a channel [2]), SIM for the turn. `A2_pumped_flow.txt`. Measured values for liquid nitrogen in a 5.4 mm tube are higher than the formula: about 1,500 W/m2/K at 0.37 m/s, where the formula gives 1,260 [3]. No measurement in a flat gap of a few millimeters was found.

**For four stacks, the flow that keeps the worst place 3 K under its limit:**

| | |
|---|---|
| Speed past the tape | 0.41 m/s, film 1,380 W/m2/K |
| Flow through a coil | 0.06 L/s |
| Pressure drop along a coil's 340 m of channel | 1.27 bar |
| Pumps while they run | 18.8 W on a meter of ring, 9.4 kW at a site, all of it heat in the nitrogen |
| The same, 10 s around each pass, seven launches a day | 0.05 kW at a site as a mean, 0.4% of the site's spare |
| The same, all day | 9.4 kW, 79% of the spare |

**It has to run only around a pass.** The turn follows its film within 0.35 s. The flow has to be up to speed when the sled arrives. To set the 45 kg of liquid in a coil moving in 5 s takes 0.23 bar more.

**Where the flow comes from.** A small circulator at each coil that moves the coil's own liquid round needs 13 W. If all the coils of a site were fed from the plant at once, the flow in round 53's 0.10 m headers would be 3 m/s. The circulator is the simpler way, but it means 65 million small pumps in the cold. That is a reason to prefer a winding that does not need them.

### 3. Thinner stacks

SIM, `A3_thinner_stacks.txt`. The same 34 tapes. One pass at 5 km/s, the hottest place, in kelvin:

| | Four stacks | Six stacks | **Eight stacks** |
|---|---|---|---|
| Limit of the worst place | 77.4 | 77.6 | 77.7 |
| Round 53's film | 77.1 | 74.5 | **73.2** |
| Half of that film | over | 77.2 | **75.0** |
| The liquid standing still | over | 76.4 | **74.5** |
| Pumped at 0.41 m/s | 74.4 | 72.7 | 71.8 |
| Flow needed for 3 K of margin, with the formula's film | 0.41 m/s | 0.21 m/s | 0.13 m/s |
| Tape's heat for a launch with its braking, at a site | 20.2 MJ | 18.0 MJ | 17.7 MJ |
| Tape on a meter of ring | 35.9 kg | 35.9 kg | 35.9 kg |
| Box with tape, glass fiber and nitrogen, on a meter of ring | 697 kg | 698 kg | 699 kg |
| A channel's width in its 40.4 mm pitch | 18.6 mm | 24.6 mm | 30.6 mm |

**Eight stacks hold without a pump.** With the liquid standing still the worst place is 3.2 K under its limit. The mass of the box does not change, because the wider channel takes the place of glass fiber. What gets worse is the room: less than 10 mm of glass fiber is left between two channels, and the end bands lie three layers deep in place of two. Whether that wall holds the voltage between neighboring turns was NOT WORKED OUT.

### 4. The limit

SIM of the field and the tape's measured critical current, `A4_the_limit.txt`. A superconducting tape carries less current as it warms and as the field on it grows. The limit of 77 to 78 K is where the turn's 2,088 A is all that its 34 tapes can carry in the stator's own field.

| Current in the turn, of 2,088 A | Limit at the mean place | Limit at the worst place |
|---|---|---|
| 0.8 | 79.9 K | 79.2 K |
| 1.0 | 78.1 K | 77.4 K |
| 1.2 | 76.5 K | 75.6 K |
| 1.4 | 75.0 K | 73.9 K |

So the limit falls by about 0.9 K for each tenth more current. It is also a cliff. The tape makes 1.4 times as much heat at 75 K as at 70 K. With a film below about 1,000 W/m2/K the worst place of four stacks never settles, and only the end of the pass saves it.

**The margin for the book.** I propose: the hottest place of the winding stays 3 K or more under its limit, with liquid at 70 K. Three things use the margin up. The liquid coming back to the plant is up to 2 K warmer than the supply (round 53). A tape that carries a tenth less than it should moves the limit by 0.9 K, and the spread for this tape is NOT KNOWN. The field model has its own error.

### 5. The whole launch

SIM, `A5_the_whole_launch.txt`. Each place followed pass after pass through the heaviest launch and its braking, with the liquid warming as it does. The worst place of the winding, in kelvin, with round 53's film, the liquid standing still, and the liquid pumped at 0.41 m/s:

| Distance from the start | Passes | Longest | Four stacks | Eight stacks |
|---|---|---|---|---|
| 5 km (the loading place) | 7 | 32.9 s | 72.1, 74.5, 71.4 | 71.3, 72.3, 70.9 |
| 100 km | 6 | 7.5 s | 72.8, 75.9, 71.6 | 71.4, 72.6, 70.9 |
| 1,000 km | 6 | 2.3 s | 76.2, over, 73.8 | 72.8, 74.2, 71.6 |
| **1,350 km** | 6 | 2.0 s | **77.0, over, 74.3** | **73.1, 74.4, 71.8** |
| 10,000 km | 7 | 0.9 s | 72.6, 72.4, 71.6 | 71.7, 71.4, 70.8 |
| The far side | 6 | 0.7 s | 71.7, 71.4, 71.1 | 71.3, 71.0, 70.7 |

- **The hottest place is about 1,350 km from the start,** where the sled passes at 5 km/s with full current.
- **The loading place is gentle.** The current turns over the same 812 times in a pass there, but the pass lasts far longer, so the heat has time to leave. The longest pass in this table is 32.9 s, 5 km from the start. Round 53's 46.5 s is at 10 km. The place of 20 km and this one lie on both sides of it, and both stay under 72.5 K with eight stacks.
- **The box's liquid warms by 0.7 K at the most** in a launch with its braking.

### 6. Other coolants, as a comparison only

**(a) Liquid hydrogen at 20 K behind a nitrogen shield.** SIM for the tape, FORMULA for the rest. `A6_other_coolants.txt`.

| | Hydrogen at 20 K | Nitrogen at 70 K |
|---|---|---|
| Tapes in a turn | 4, at half of their limit | 34, at half of their limit |
| Tape on a meter of ring | 4.2 kg | 35.9 kg |
| Tape's heat in a launch with its braking, on a meter | 30.8 kJ at 20 K (14.8 as two stacks of 2.5) | 40.3 kJ at 70 K |
| What stands on the box's 15.1 m2, with no launch | 0.75 W on a meter at 20 K, 0.4 kW at a site, 34 MW around the ring | 9.6 W on a meter at 70 K |
| In all, seven launches a day, on a meter | 3.4 W at 20 K and 9.5 W at 70 K | 13.4 W at 70 K |
| Compressors around the ring, book's rule | 97 GW | 56 GW |
| Compressors, plants as built, at 300 and 400 K | 15 and 21 GW | 6.5 and 9.4 GW |

Paul's reason for nitrogen is borne out, with one change. The surface is not what costs the most: behind a shield it lets little through to 20 K. The launches' own heat at 20 K does. Hydrogen saves about 32 kg of tape on a meter and takes about twice the compressor power.

**(b) Would helium or hydrogen gas remove enough heat?** FORMULA for the film (NIST's properties [4]), SIM for the turn. Four stacks, a pass at 5 km/s, gas through the same channels:

| Gas | Comes in at | Pressure | Speed | Worst place | Gas leaves at | Blower, against the coil's heat |
|---|---|---|---|---|---|---|
| Helium | 50 K | 5 bar | 2 m/s | 63.7 K | 69.3 K | under 1% |
| Helium | 50 K | 10 bar | 2 m/s | 58.9 K | 57.3 K | under 1% |
| Helium | 50 K | 20 bar | 2 m/s | 55.2 K | 53.3 K | under 1% |
| Hydrogen | 50 K | 5 bar | 2 m/s | 62.7 K | 65.9 K | under 1% |
| Hydrogen | 50 K | 10 bar | 2 m/s | 57.4 K | 55.4 K | under 1% |
| Hydrogen | 50 K | 20 bar | 2 m/s | 53.3 K | 51.8 K | under 1% |
| Helium | 66 K | 20 bar | 30 m/s | 70.5 K | 69.6 K | 187% |
| Hydrogen | 66 K | 10 bar | 50 m/s | 70.6 K | 69.6 K | 228% |
| Hydrogen | 66 K | 20 bar | 20 m/s | 71.5 K | 70.4 K | 31% |

At 1 bar neither gas works, and at 66 K neither works at 5 bar.

**So the answer is yes, and Paul's reason is right: the range is 27 K from a 50 K inlet, where the liquid has about 7.** Gas does not freeze. The gain comes from the colder start, not from the gas itself. A liter of nitrogen soaks up 1,690 J for each kelvin, and a liter of helium at 10 bar and 50 K soaks up 50 J.

What speaks against it:

- **Voltage.** Round 53 takes 3.8 kV/mm for the liquid. Helium at 77 K breaks down at 2.3 kV/mm at 5 bar, 4.3 at 10 bar and 7.5 at 20 bar between smooth plates [5]. Along a glass fiber surface it gives way at 2.5 to 4 times less [6]. The coil runs at 83 kV. A figure for pure hydrogen gas in the cold was NOT FOUND.
- **Pressure.** The glass fiber body would have to hold 5 to 20 bar all around the ring. NOT WORKED OUT.
- **Compressor power.** Heat taken at 50 K costs about 1.5 times as much as at 70 K by the ideal rule, with the radiator at 300 K (FORMULA).
- **Little heat store.** If a blower stops, the gas warms at once.

**What has been built with gas.** Helium gas cooled cables of 30 m at Florida State University, 5.5 kA at 65 K and 3.2 kA for each of three phases at 60 K [7]. A 10 m cable of wound tapes at 17 bar, tested at 60 to 74 K [8]. CERN's link for its magnets, 94 kA in the test, with its ceramic superconductor at 50 to 60 K [9]. The US Navy chose helium over nitrogen for the cables on its ships, because it reaches 55 K and a leak does not smother or burn the crew [10]. An HTS machine, cable or magnet cooled with hydrogen gas: NOT FOUND. A Moscow cable of 30 m ran in liquid hydrogen [11].

**Verdict.** Stay with the liquid, as ruled. Eight stacks hold in it with no moving part. Helium gas at 50 K is the fallback if the winding's heat doubles with the new layout.

### 7. What the winding asks to be built

For the stacks to share the current evenly, each has to take every other's place along the coil. And each stack has to turn by 90 degrees in each leg, so that it stands on edge all round. What exists that is like it:

| What | What it shows | What it does not show |
|---|---|---|
| X-cable: nine strands of eight tapes each change places by bending in their own plane [12] | Stacks can be transposed. Made 10 m long on a factory line, 1.6 m for a full exchange. | It bends at 400 to 500 mm. Its loss with alternating current was not measured. |
| Roebel cable: tapes cut in a zigzag and woven [13] | 2.6 kA at 77 K, 45 strands | Single tapes, not stacks. Measured to about 500 Hz. |
| Four stacks in a twisted copper former (VIPER) [14], and the same with the stacks insulated from each other [15] | Insulating the stacks from each other cut the loss about 15 times | Pulsed direct current, not kilohertz |
| A twisted stack of 40 tapes [16] | A full turn in 100 to 200 mm, so a quarter turn in 25 to 50 mm. The legs are 1 m long. | Nothing at high frequency |
| Wound tape cable (CORC) in nitrogen at 75 K [17] | Tested to 507 Hz, the highest frequency found for any such cable | It quenched when its loss passed 2 W on a meter, because its insulation kept the heat in |

**The last row is a warning.** This winding makes 60 to 120 W on a meter of turn in the hard pass, though only for 2 s. The tape has to touch the liquid. An insulation wrapped tightly around each stack would keep the heat in. How the turns are insulated from each other and still wetted is NOT DESIGNED. **Nothing was found above 507 Hz, and the ring needs 2,500.** The stack needs a test at 2,500 Hz before the book can rest on it.

## Part B. The inverters

### 1. The book's way, weighed properly

**What a coil asks.** SIM (the kept launch) and FORMULA (its voltage). `B1_what_each_place_needs.txt`.

| Speed | Volts, peak | Amperes, peak | MVA | MW |
|---|---|---|---|---|
| 1 km/s | 5.6 kV | 2,088 A | 5.9 | 5.9 |
| 5 km/s | 28.2 kV | 2,088 A | 29.4 | 29.4 |
| 10 km/s | 42.6 kV | 1,377 A | 29.4 | 29.4 |
| 20 km/s | 64.8 kV | 909 A | 29.5 | 29.4 |
| 30 km/s | 83.0 kV | 712 A | 29.6 | 29.4 |

The switches must stand the highest voltage and carry the highest current that their own place ever sees. As a mean around the ring that is 81 kV and 1,288 A, or 52 MVA. The book's 86.6 MVA is true only near the loading place. A mean place is under the sled for 3.2 s in a launch with its braking.

**An inverter for seconds.** FORMULA (B3, B4), `B2_an_inverter_for_seconds.txt`. It has no cooler. The parts soak up the heat of a pass and give it to the casing afterward. The switch is a silicon carbide module of 3.3 kV and 0.8 kg [18]. 92 of them stand in series in each string. The rest of the inverter is taken to weigh as much as its switches [ASSUMED].

| | kg on a meter of ring |
|---|---|
| Every coil's inverter sized for 83 kV and 2,088 A | 907 |
| **Each place sized for its own passes, three coils on one supply** | **421** |
| The same, if the rest weighs four times the switches | 776 |
| The same, each coil with its own cells | 642 |
| The same with silicon press-packs | 804 |
| Round 53: inverters as built, running all day | 5,000 to 10,500 |

**How far to trust it.** The gain is a factor of 12 to 25 on paper. It comes from the seconds, and those are real. But nobody has built a string of 92 such switches at 166 kV and 2,500 Hz. The mass of any inverter made for pulses was NOT FOUND, not even for the US Navy's aircraft launcher, whose inverters give 150 MW for 2 to 3 s [19]. So the figure to carry is the cautious one, about 800 kg, and it is [SPECULATIVE].

### 2. Fewer inverters

FORMULA (B5, B6) on a maker's table of 110 kV cable [20]. `B3_fewer_inverters.txt`.

**Paul's worry about the distance is right, and it decides the matter.** All 14,190 coils under the sled work at the same moment, and each needs its own current. If one inverter serves two coils 10 km apart, the current for a coil may have to come from 10 km away. Then at every meter of the ring 14,550 cables lie side by side: **141 t on a meter, where Table 16.1 has 9 t left.** Higher voltage does not save it, because 416 GW has to cross every cut through the ring.

A single cable has a trouble of its own. At 2,500 Hz the voltage on it goes in waves, and a quarter of a wave is 11.4 km. A 10 km cable takes more current to charge itself (269 A for each kilometer) than the coil takes at 30 km/s. Its loss is 4% at 30 km/s and 21% at 500 m/s.

- **One sled or two:** the count is the same, because it comes from one sled. With two sleds under way, shared inverters would also tie the sleds' spacing to the sharing distance. With an inverter at each coil two sleds do not disturb each other.
- **A shorter sled** lets nearer coils share, but at 1 km it is still 14 t of cable on a meter.
- **Two neighboring coils in series on one inverter** halve the number, to 32.4 million. Each is then twice as big, so the mass stays the same. If Paul minds the count more than the size, this is the way to lower it.

So the number stays at 64.7 million, or 32.4 million of twice the size.

### 3. Less apparent power

FORMULA (B7), `B4_less_rating_and_the_table.txt`. **There is nothing to compensate.** The motor runs so that the stator pushes the sled toward the middle of the track (round 52, Part B). In that mode the voltage and the current are in step: the power factor is 0.993 to 1.000 from 500 m/s to 30 km/s. The book's 1,229 GVA is the product of two peaks that never meet.

If the motor pulled the sled toward the wall, a coil would take 42.2 MVA for its 29.4 MW. To compensate that would take about 353 kg of capacitors on each meter of ring [21]. Another reason for the motor that pushes.

With the recommended end runs the power factor stays near 1 at 30 km/s. With the end runs left 1 m back it falls to about 0.36 there.

### 4. How long stators are fed today

- **The Japanese SCMaglev at Yamanashi** [22], [23]. One converter station of 38 or 20 MVA feeds one train, through 22 or 11 kV cables. The coils belong to three systems in turn. Two of the three feed the train at any moment, and if one fails the train runs on the other two. The section switches never open with current in them, and they spring open when they fail.
- **The Transrapid** [24], [25]. Stator sections of 300 to 1,200 m are fed from substations along stretches of about 30 km. The switch is a vacuum contactor of 24 kV and 800 A, weighs 80 kg, and opens in 50 to 100 ms [26].

**What carries over:** the habit of switching only with no current, systems that take over from each other, and switches that fail open. **What does not:** there a train uses one or two sections at a time, so one converter can follow it. Here the sled covers 10 km and needs all of its coils at once. 50 ms is also too slow: at 30 km/s the sled has moved 1.5 km.

### 5. Other ways, failures, and a sled that stops

- **The coil's two halves in series or in parallel,** changed between passes by contactors. A place that sees high current at low speed and high voltage at high speed then needs 18% less (42.7 MVA in place of 52.2). It saves about 47 kg on a meter and needs contactors for 80 kV. None was found above 24 kV.
- **Thyristors** that the sled's own voltage turns off are light and rugged, but they need about 500 microseconds to recover [27]. They stop at a few hundred hertz, below 5 km/s.
- **Less power in the launch.** The inverters' mass goes with the power. Half of the 416 GW would halve the switches' work and nearly double the 157 minutes above 5 km/s. Not run.

**When a part fails.** A press-pack fails to a short circuit and the string carries on. A module does not, so each string needs one or two spares that can be bridged. An inverter that stops has to open, and then one coil of 14,190 is dead, 0.007% of the thrust. If three coils share a supply, a failed supply takes three.

**A sled that crawls or stops.** The inverter for seconds cannot hold full current. It can give a tenth of the current for about a hundred times as long, as round 53 found for the leads. At the landing zones, where sleds move slowly, the inverters need coolers.

### 6. The ways side by side

Table 16.1 has about 9,000 kg on each meter left for everything not yet weighed.

| Way | Inverters around the ring | kg on a meter of ring | Of the 9,000 | What has not been built |
|---|---|---|---|---|
| One at each coil, as built today, running all day, 86.6 MVA (round 53) | 64.7 million | 5,000 to 10,500 | 56 to 117% | An inverter of 83 kV and 2,500 Hz |
| The same, sized for seconds | 64.7 million | 907 | 10% | The same, with 92 switches in series |
| **Each place for its own passes** | **64.7 million** | **421, or 776 with the rest four times heavier** | **5 to 9%** | The same |
| The same, each coil with its own cells | 64.7 million | 642 | 7% | Such converters exist for 50 Hz |
| The same with press-packs | 64.7 million | 804 | 9% | Silicon in series at 2,500 Hz |
| The same with the coil's halves switched | 64.7 million | about 374 | 4% | Contactors for 80 kV |
| Two coils in series on one | 32.4 million | as without | | An inverter of twice the rating |
| One for coils 10 km apart, through cables | 32.4 million | 141,000 of cable | 1,570% | Cables at 2,500 Hz |

## Part C. A coil that spans 5 m of its 6 m pole

### 1. Does the frequency rise?

**No.** The frequency is how often the sled's poles go past. They alternate every 6 m, so a full cycle is 12 m, and at 30 km/s that is 30,000 / 12 = 2,500 Hz. The stator coil's own length does not come into it. In the run, the voltage that the passing sled puts in a turn repeats at 2,500 Hz for the 6 m coil and for the 5 m coil (SIM). Paul would be right if the poles on the sled were made shorter too. They are not.

What the span does change is how much of a pole's field the coil catches, and how well it ignores the fast waves that only make ripple.

### 2. Thrust, current, voltage, tape and heat

SIM, `C1_motor_with_a_5_m_span.txt`, `C2_heat_and_tape.txt`, for round 53's winding with four stacks, end runs 1 m back. The ratios are what counts.

| | 6 m | 5 m |
|---|---|---|
| Thrust for the same current | 1 | 0.968 |
| Current for the same thrust | 2,088 A | 2,157 A, 3.3% more |
| Voltage at 30 km/s, same thrust | 83.0 kV | 80.3 kV |
| Largest MVA of a coil at one time | 29.6 | 29.6 |
| Length of a turn | 20.2 m | 18.2 m |
| End runs side by side in a band, and their pitch | 74, 13.5 mm | 62, 16.1 mm |
| Tapes in a turn for the same share of the limit (0.44 at the mean place) | 34 | 34 |
| Tape on a meter of ring | 35.9 kg | 32.3 kg, 10% less |
| Heat in a cycle on a meter of turn, mean place | 0.144 J | 0.161 J |
| The same, worst place | 0.294 J | 0.221 J, 25% less |
| Tape's heat in a launch with its braking, at a site | 20.3 MJ | 21.2 MJ, 4% more |

The worst place makes a quarter less heat, so the 5 m coil also helps Part A.

### 3. The ripple on the sled

SIM, `C3_the_ripple_on_the_sled.txt`. The stator's field from every turn within 30 m, at a warm aluminum plate that rides with the sled, 60 mm in front of the stator's face.

| | 6 m | 5 m |
|---|---|---|
| Ripple at 6 times the supply's frequency | 5.44 mT | 1.31 mT |
| Ripple at 12 times | 2.33 mT | 2.23 mT |
| Heat in a 2 mm plate (23.8 kg on a meter of sled), heaviest launch with its braking | 344 GJ | 104 GJ |
| Its most heat at 5 km/s | 1,260 W/m2 | 380 W/m2 |
| Its temperature if it gives that off all the time | 423 K | 335 K |
| Heat in a 3 mm plate (35.6 kg) | 334 GJ | 101 GJ |
| Heat in a 1 mm plate (11.9 kg) | 445 GJ | 134 GJ |

**The gain is a factor of 3.3, not the fourteen of round 53's formula.** That formula looked only at the strongest ripple, at 6 times the supply's frequency. The run shows that the next one, at 12 times, hardly changes.

**The plate.** With the 5 m coil 2 mm is enough: 23.8 kg on a meter of sled, 232 t on the sled's 9,750 m. That is both sides. Below 2 mm the heat climbs.

### 4. The verdict: take 5 m

| | Keeping 6 m costs | Taking 5 m costs |
|---|---|---|
| Stator | 3.6 kg more tape on each meter of ring, 33% more heat at the winding's worst place | 3.3% more current, 4% more heat for the plant |
| Sled | 240 GJ more heat in the plate in each launch, and a plate 88 K hotter next to hydrogen at 20 K | Nothing found |

## What was not run, and what is not shown

- **Nothing was run on a winding with its end runs close behind the face.** Its heat, its limit, its hottest place, its side force on the sled, and whether the channel has room for it are all open. This comes first.
- The end runs near the face also lie beside the sled's own cryostats and its plate. What their field does there was not looked at.
- The 5 m coil with eight stacks was not run together. The 5 m coil was run with four.
- 36 and 40 tapes in whole stacks of 4 and 5 were not run.
- The stack itself at 2,500 Hz: no measurement exists above 507 Hz.
- Natural flow in the level gaps of the end bands. The still liquid stands in for it.
- The voltage between neighboring turns across the thinner glass fiber ribs of eight stacks.
- The inverter's drives, frame and insulation to 166 kV were not designed, only given a factor.
- Two sleds over the same place within minutes of each other.
- Gas cooling through a whole launch. One pass only.

## Every assumed figure

| Figure | Value | What rests on it |
|---|---|---|
| The stacks share the current evenly | yes, by changing places | All of Part A |
| A turn's limit is 0.97 of its critical current | round 53's | The limits |
| Liquid gap on every side of every stack | 3 mm, round 53's | Film, flow, still liquid |
| Pumps' efficiency | 0.63, round 53's | Pump power |
| A tenth of the leads' heat reaches 20 K with hydrogen | 0.1 | Hydrogen's standing heat |
| The rest of an inverter weighs as much as its switches | 1, and 4 as the cautious case | 421 and 776 kg |
| A module's heat capacity | 400 J/kg/K | The seconds' gain |
| Capacitors | 250 J/kg, from makers' 200 to 291 | The link's 82 to 197 kg a coil |
| Modules used at 1.8 kV of 3.3 | 1.8 kV | 92 in series |
| The plate: warm 6061 aluminum, 60 mm before the face | 4.2 x 10^-8 ohm m. Round 53's source has 3.94 x 10^-8 at 273 K. | The plate's heat |
| The plate gives its heat to a cover at 254 K as a gray body | 0.8 | 335 and 423 K |
| A coil's own voltage for an ampere, in every layout | as `lsm_physics.py` has it | The volts and MVA of the layouts |
| The tape's heat goes as the square or the cube of the current | as stated | The last column of the layout table |

## Book checks (reported, nothing edited)

1. **Table 9.5 (83 MN) and Chapter 10 (83.3 MN in Equation 10.2 and in the text and table after it)** have a flat coil's thrust: the field times the area of the upright sides. With end runs 1 m behind the face the coils give 31.5 MN. The book does not say where the end runs lie. Either it should say that they lie close behind the face, or the figure has to change.
2. **Table 9.5: 86.6 MVA for each coil.** This is the product of two peaks that never come together. The most at one time is 29.6 MVA. The switches' rating is 52 MVA as a mean of the ring.
3. **Table 9.5: 1,229 GVA for the coils under one sled.** It is 419 GVA for 416 GW.
4. **Table 9.5: one solid bar of 30 tapes.** It overheats (round 53). Eight thin stacks hold.
5. **Table 9.5: the coil's span.** 5 m of the 6 m pole, if Paul takes it: 3.3% more current. The pole pitch and the 2,500 Hz stay.
6. **Table 16.1** has no line for the inverters.
7. The end runs are not mentioned in any chapter. The 1 m comes from this repository's rounds 11 to 13.

## How this round was done

I ran every run myself. Two helper programs looked up sources and ran nothing. The sources are in `lookup_notes.md` with what each gives. "Read from a graph" there means within about 10%.

**Checks.** The flat coil's thrust by the flux integral is 83.3 MN, the same as `lsm_simulation.py`. The thrust of the set back coil by two methods is 31.5 and 31.7 MN. The 5 m coil's share of the thrust is 0.968 in the run and 0.966 by the formula. The film formula lies 16 to 42% below the nitrogen measurements in a tube. The launch's time in the layout table is 166.5 minutes for the flat coil, and the kept launch has 167.

In the log of C1, "the book's winding" means the winding of rounds 11 to 53.

## References

Opened for this round unless marked.

1. E. W. Lewis, J. A. Clark, H. Merte, "Boiling of Liquid Nitrogen in Reduced Gravity Fields with Subcooling", University of Michigan for NASA. https://ntrs.nasa.gov/api/citations/19690007510/downloads/19690007510.pdf (read from a graph)
2. B. Jacimovic et al., FME Transactions 54 (1), 2026, for Gnielinski's and Filonenko's formulas and their ranges. https://simlab.mas.bg.ac.rs/_media/istrazivanje/fme/vol54/3/1_b._jacimovic_et_al.pdf ; laminar values between plates: A. W. Date, IIT Bombay lectures. https://archive.nptel.ac.in/content/storage2/courses/112101002/downloads/l14.pdf
3. H. Tatsumoto et al., "Forced convection heat transfer of subcooled liquid nitrogen in a vertical tube", J. Phys.: Conf. Ser. 234 (2010) 032057. https://iopscience.iop.org/article/10.1088/1742-6596/234/3/032057/pdf (read from a graph)
4. NIST Chemistry WebBook, SRD 69, fluid tables. https://webbook.nist.gov/chemistry/fluid/
5. L. Graber et al., "Dielectric Properties of Cryogenic Gas Mixtures", IOP Conf. Ser. 102 (2015) 012018. https://iopscience.iop.org/article/10.1088/1757-899X/102/1/012018/pdf (read from a graph)
6. A. Al-Taie et al., "Understanding Surface Flashover in Helium Gas Cooled High Temperature Superconducting Devices", IOP Conf. Ser. 756 (2020) 012011. https://iopscience.iop.org/article/10.1088/1757-899X/756/1/012011/pdf
7. S. Pamidi et al., ASC 2016 talk. https://snf.ieeecsc.org/files/ieeecsc/slides/hdr1MOr3C-01_annotated_mod_0.pdf
8. D. C. van der Laan et al., "Development of CORC cables for helium gas cooled power transmission", 2018 (abstract only). https://api.openalex.org/works/doi:10.1088/1361-6668/aacf6b
9. A. Ballarino et al., CERN talk on the cold powering system. https://indico.cern.ch/event/1296489/contributions/5881351/attachments/2902212/5090236/Talk_Ballarino.pdf
10. Cold Facts, Cryogenic Society of America, on the Navy's degaussing cables. https://cold-facts.org/?p=46053
11. V. S. Vysotsky et al., abstract STP427. https://snf.ieeecsc.org/files/ieeecsc/2023-06/STP427_Vysotsky_abstract.pdf
12. J. Wang et al., "Development of a novel transposed cable with in-plane bending of HTS tapes (X-cable)". https://arxiv.org/pdf/2109.07660
13. W. Goldacker et al., "Roebel cables from REBCO coated conductors". https://arxiv.org/pdf/1406.4244
14. Z. S. Hartwig et al., "VIPER", Supercond. Sci. Technol. 33 (2020) 11LT01. https://iopscience.iop.org/article/10.1088/1361-6668/abb8c0/pdf
15. C. Sanabria et al., Supercond. Sci. Technol. 37 (2024) 115010. https://iopscience.iop.org/article/10.1088/1361-6668/ad7efc/pdf
16. M. Takayasu et al., WAMHTS-1 slides. https://indico.cern.ch/event/308828/contributions/1680713/attachments/589814/811821/WAMHTS-1_Takayasu.pdf
17. M. Noe et al., Supercond. Sci. Technol. 39 (2026) 023501. https://iopscience.iop.org/article/10.1088/1361-6668/ae15c2/pdf
18. Mitsubishi Electric, FMF800DC-66BEW data sheet. https://www.mitsubishielectric.co.jp/semiconductors/powerdevices/datasheets/sic/fmf800dc-66bew_e.pdf ; capacitors: TDK B25690. https://www.tdk-electronics.tdk.com/inf/20/50/ds/B25690.pdf ; press-pack: Infineon P5000ZL45X202. https://www.infineon.com/assets/row/public/documents/60/49/infineon-p5000zl45x202-datasheet-en.pdf
19. G. Staines, General Atomics, NIST workshop, 2007. https://www.nist.gov/document/2007staines-ipdf
20. Caledonian, High Voltage Cables, 64/110 kV tables. https://www.caledonian-cables.com/files/download/hv/HV%20cable.pdf
21. NWL / Cornell Dubilier, WFC capacitors. https://shop.amstechnologies.com/media/b6/88/53/1720718935/WFC-Series-Film-Capacitors-NWL-Cornell-Dubilier-CDE-DatasheetrFtSnnCiv0eXN.pdf
22. Superconducting Maglev evaluation committee, Japan, 28 July 2009 (in Japanese). https://www.mlit.go.jp/common/000046104.pdf
23. Hitachi Hyoron 79 (2), 1997 (in Japanese). https://www.hitachihyoron.com/jp/pdf/1997/02/1997_02_11.pdf
24. US Patent 6,411,049. https://patents.google.com/patent/US6411049B1/en
25. B. D. Sands, "The Transrapid Magnetic Levitation System", University of California. https://escholarship.org/content/qt6ds64496/qt6ds64496.pdf?t=mc2stq
26. Siemens, "3TL Vacuum Contactors", HG 11.21. https://cache.industry.siemens.com/dl/files/515/109745515/att_992150/v1/HG_11_21_EN_2019_web_201907181803500675.pdf
27. eupec, T4003NH data sheet. https://datasheetq.com/pdf-view/T4003Nh-EUPEC.pdf

**NOT FOUND,** and what rests on it: a measured film for liquid nitrogen in a flat gap of 1 to 5 mm (the pumped flow; the still liquid does not need it); the breakdown of pure cold hydrogen gas (gas cooling); any hydrogen gas cooled superconducting machine; the loss of a transposed or twisted tape cable above 507 Hz (the whole winding); the mass of any inverter made for pulses (Part B's weights); a contactor near 80 kV or for kilohertz (the switched halves); the length of a Yamanashi section in an official document.

## Files

- Tools: `tools/round54_cooling.py` (Part A), `tools/round54_inverters.py` (Part B), `tools/round54_span.py` (Part C), `tools/round54_layout.py` (the layouts).
- Formulas: `docs/round54_derivations_2026-12.md`.
- Logs: `runs/round54_logs/` (A1 to A6, B1 to B4, C1 to C4, `A_heat_tables.txt`, `lookup_notes.md`).
