# Round 53: the LSM's stator, how its coils are fed, its cold box and its line in the cold budget

16 December 2026. Brief: `Vol_III\Claude_Code_instructions_round53_lsm_stator_feed_and_cold_budget_2026-12-16.md`. Report only: nothing in the book was edited, no existing tool was changed, and no default was changed.

This round is about the mass driver's motor only: the LSM's stator in the two walls of the sled's channel, all around the ring, and the motor's field coils on the sled. It is not about the ring's LIMs or the sled's bearing.

Every result is marked SIM (a run in time or a field calculation), FORMULA (a closed formula, derived in `docs/round53_derivations_2026-12.md` or cited) or ASSUMED. "The ruled turn" is the book's: 30 tapes soldered into one solid bar. Names of logs are files in `runs\round53_logs\`.

## The plain answer

1. **The plant the book already has is big enough for the stator.** With the leads and the box designed, 4.8 kW stands on the stator at a site in the working ring. Round 48 had 20.8 kW (14.8 kW at the same wall temperature). A site's spare is 11.9 kW, so 7.1 kW is left for launches. That carries 26 of the heaviest launches a day at a mean site and 13 at the worst site (20 and 11 with the bearing's own heat taken as well).

2. **The leads were the mistake, and they are the cure.** A coil carries current for seconds, not all day. Away from the loading place a coil gets less than one second's worth of full current in a whole launch with its braking (mean around the ring 0.88 s). So the lead is sized for those seconds: 1 kg of copper, 5.3 m long. It brings 0.44 W into the cold, where round 48 assumed about 8 W. The book's feed stays: one inverter and one pair of leads for each coil, with all switches in the warm.

3. **NEW, and the most serious finding: the ruled turn overheats.** The solid bar of 30 or 34 tapes makes heat faster than nitrogen can take it off. On the mean stretch of a turn it passes its limit by the time the sled is doing 2 km/s, in the first minutes of every launch. Round 48 did not see this, because it let each pass's heat go into the nitrogen at once. Nitrogen at 66 K does not save it either.

4. **A cure that keeps the same tape.** Split the turn into four thin stacks with 3 mm of liquid between them, and stand the tape on edge in the end bands too. The same 35.9 kg of tape on a meter then makes about half the heat: 23.6 MJ a site for a launch with its braking, where the solid bar makes 42.2. The hottest spot reaches 76.4 K with nitrogen at 70 K, and 71.0 K with nitrogen at 66 K. The limit is at 77 to 78 K, so at 70 K the margin is thin. This changes Table 9.5 and waits for Paul.

5. **The tape count is confirmed.** By a second method that shares no code with round 48's, 30 tapes work at 0.57 of their limit and 34 at 0.49 to 0.50. The launch's heat in the solid bar comes out 24 to 30% higher than round 48's on the Theva AP tape, nearly all of it in the end bands.

6. **The stator is heavy.** About 790 kg on each meter of ring, of which 600 kg is glass fiber that holds off 83 kV. Round 48's rule of thumb gave 63 kg.

7. **The inverters may be the heaviest thing on the ring, and nobody has weighed them.** One inverter of 86.6 MVA for each coil is 126 MVA on each meter of ring. At what is built or demonstrated today (12 to 18 kVA for a kilogram) that is 7,000 to 10,500 kg on a meter. Table 16.1 has about 9,000 kg on a meter left for everything that is not yet weighed.

8. **The motor's field coils need a field that can be changed.** Held at 0.10 T, they would drive a stator coil to 186 kV, and its limit is 100 kV. On the sled's hydrogen at 20 K they take 2.8 kg of tape on each meter of sled; at 77 K they would take 72 kg.

### What waits for Paul

Each names its system.

1. **The stator's turn (Table 9.5).** Four thin stacks in place of one solid bar, with the tape on edge all round. As run it is 34 tapes (4 x 8.5); as built it would be 36 (4 x 9), 38 kg on a meter.
2. **The stator's nitrogen: 70 K or 66 K.** Both are liquid nitrogen under pressure, so both are inside the ruling. At 66 K the hottest spot has 6 to 7 K to spare in place of 1 to 2 K. It costs about 7% more compressor power for each watt. Nitrogen freezes at 63.1 K.
3. **The inverters' mass.** Whether a round should look at how to feed the stator with less inverter on each meter.
4. **Shorter stator coils: 5 m long in place of 6 m.** This would cut the ripple that heats the sled to about a quarter (its heat to 7%), and it shortens the end runs. FORMULA only; the stator was not worked through with it.

## Part A. How the stator's coils are fed

### 1. What the book and the repository say now

- **Table 9.5** has an inverter for each coil: "86.6 MVA for each coil, 1,229 GVA for the coils under one sled". Section 9.11: each inverter "has to give up to 83 kV at up to 2,500 Hz, and no converter of that kind has been built". Section 14.4 has the inverters outside the casing. Nothing says how the current gets from the warm inverter to the cold coil.
- **`lsm_config.py`** has the coils (1.455 on each meter of ring), 2,088 A at the peak, and the 100 kV limit. It has no leads and no supply.
- **The levitation bearing** is fed differently (Chapter 7, Section 14.3): warm switches, leads that run into the cold, twenty overlapping sets with ten connected between launches, flux pumps for slow trims. Its 25 m coils are fed from stores at the same place. That is direct current that changes slowly. It does not carry over to a stator at 83 kV and 2,500 Hz, and a flux pump gives direct current only.

### 2. How long a coil carries current

SIM, the kept launch of `lsm_simulation.py` (8,996 t to 30 km/s, the coast, the braking back to the loading place). `feed_duty.txt`. "Full-current seconds" is the time at 2,088 A that would heat a conductor as much.

| Distance from the loading place | Passes | Longest pass | Full-current seconds in a launch | Largest current |
|---|---|---|---|---|
| 10 km | 6 | 46.5 s | 46.9 s | 2,088 A |
| 100 km | 6 | 7.5 s | 7.9 s | 2,088 A |
| 1,000 km | 6 | 2.3 s | 2.7 s | 2,088 A |
| 10,000 km | 7 | 0.9 s | 0.7 s | 1,302 A |
| The far side, 22,237 km | 6 | 0.7 s | 0.5 s | 1,104 A |
| Mean around the ring | | | 0.88 s | 1,289 A |

Only 360 km of the ring sees more than 5 full-current seconds in a launch.

### 3. The ways, each sized

FORMULA on the lead runs (SIM) and looked-up figures. `feed_lead.txt`, `feed_ways.txt`. The casing's wall is at 254 K in the working ring.

| Way | Standing heat on a meter | At a site | Verdict |
|---|---|---|---|
| A pair of leads for each coil, rated for all of the current | 95.5 W | 47.8 kW | Far too much. |
| The same, rated for a fifth (round 48's) | 19.1 W | 9.6 kW | Safe if it is long enough, and still far more than needed. |
| **A pair for each coil, sized for the seconds** | **1.29 W** | **0.64 kW** | **Carried.** |
| The same, with three coils in a star that meet in the cold | 0.64 W | 0.32 kW | Works, saves little, and ties three coils together. |
| Groups on a cold bus with switches in the cold | The same leads, plus 435 to 730 kJ on a meter in each launch from the switches | | Ruled out. The tape itself makes 40 kJ. |
| Leads parted between launches | Saves at most 0.64 kW a site | | Not worth 129 million moving contacts. |
| Inverters in the cold | About 1,300 kJ on a meter in each launch at 1% lost | | Ruled out. |

**The lead for seconds.** A lead leaks in proportion to its copper section and the inverse of its length. A lead that carries current all day needs a large section. A lead that carries it for a second can be thin and long, because its copper only has to soak up the heat of that second. The product of leak and mass is then fixed by the time the current flows (derivation A3).

| Where | Copper in a lead | Section and length | Mean heat into the cold, seven launches a day | Hottest | Full current from cold until 400 K |
|---|---|---|---|---|---|
| Most of the ring | 1 kg | 21 mm2, 5.3 m | 0.42 W | 259 K | 6 s |
| 1,000 km after the loading place | 1 kg | 27 mm2, 4.1 m | 0.77 W | 281 K | 10 s |
| 100 km after it | 1 kg | 34 mm2, 3.3 m | 1.3 W | 311 K | 16 s |
| At the loading place | 2 kg | 70 mm2, 3.2 m | 2.6 W | 307 K | 70 s |

SIM at a wall of 254 K. The heat of the passes is in the mean. The insulation for 83 kV (16.6 mm of glass fiber) adds 0.02 W to each lead and is far heavier than the copper: 33 kg on a meter of ring against 2.9 kg.

**A lead run above its rating.** Round 48's lead, rated for a fifth, stays cool on most of the ring at any length. At the loading place a 0.3 m one burns out, a 1 m one reaches 273 K, and a 3 m one does not notice. Published support is thin: a 50 kA lead was calculated to be acceptable at 70 kA for 30 s [1], and a patent has a lead pair for under 10% duty [2]. A test of a lead to 77 K at several times its rating for seconds was NOT FOUND. The lead needs a test.

**Why a cold bus does not help.** This corrects round 48, which said that coils in groups on a cold bus "would need far fewer leads". All 14,190 coils under the sled carry current at the same time. A bus for a group has to bring in the sum of their currents, and a lead's heat goes with the amperes, not with the number of leads. The switches also sit in the cold with the full current in them. Transistors or IGBTs at 77 K would make 340 to 570 kW for each coil while the sled is over it (FORMULA, parts from [3], [4]). A superconducting switch would need about 640 m of tape to hold 83 kV, and such tape was tested for 50 ms [5].

### 4. What the carried way asks of the supply

- **Voltage:** up to 83 kV at the peak, 2,500 Hz, as in the book.
- **Switches:** all in the warm. How many on a meter depends on the part that is chosen, and was not worked out. A coil's inverter has to hold at least 166 kV across its supply to give plus and minus 83 kV, so it is many tens of parts in series.
- **Harmonics:** low-order harmonics in the coil's current below about 5% (Part G).
- **A failed inverter that opens:** one coil of 14,190 is dead, 0.007% of the thrust. Nothing else is touched.
- **A failed inverter that shorts its coil:** the sled's field drives about 3,700 A in it at 5 km/s, 1.8 times its design current (FORMULA, an estimate). A turn without copper heats at about 14 K in a millisecond once it has failed [6]. So the inverter must fail open, and it must see a failing turn within a few milliseconds. NOT DESIGNED.
- **A sled that stops or crawls:** away from the loading place a lead takes 6 s of full current. A sled that has to be held or moved slowly somewhere else on the ring can only use a small current there: a tenth of the current for a hundred times as long. This bears on the returning sled and its landing strip.

**The inverters' mass (FORMULA).** At 12 kVA for a kilogram (a 1 MW inverter as built [7]) the inverters of Table 9.5 are 10,500 kg on a meter of ring. At 18 kVA (a 1 MW unit tested cold, without its case or cooling [8]) they are 7,000 kg. At NASA's stretch goal of 25 kW [9] they are 5,000 kg. Rating each place for the largest current it ever carries takes 38% off. All the sources are around 1 MW and a few kilovolts. Nothing was found near 86.6 MVA, 83 kV and 2,500 Hz.

## Part B. The stator's cold box

FORMULA B1 to B5. `box.txt`. On the split turn of Part D.

**What it is.** Each turn lies in its own channel in a body of glass fiber and epoxy, with 3 mm of liquid nitrogen on every side of every stack. The body follows the winding: a face 2.1 m high toward the sled, two legs going back 1 m, two end bands. The insulation foils, aluminized in 10 mm squares, lie on the outside of it. Over them is a 1 mm glass fiber cover against knocks. There is no whole sheet of metal anywhere.

**It needs no vacuum jacket.** Outside at 700 km the pressure is 3 x 10^-8 Pa, and 2 x 10^-6 Pa when the Sun is most active [10]. The foils need less than 10^-3 Pa [11]. Space is the vacuum. This also helps with leaks: what seeps through the glass fiber goes away and does not spoil a closed vacuum.

| | This round | Round 48 |
|---|---|---|
| Surface on each meter of ring | 15.1 m2 | 17.6 m2, ASSUMED |
| Cross-section of liquid | 0.078 m2 in the channels and 0.016 m2 in two headers | 0.060 m2, ASSUMED |
| Liquid on a meter | 78 kg | 50 kg |

**What stands on a meter of ring:**

| The wall | Foils | Straps | Leads | In all | At a site |
|---|---|---|---|---|---|
| 254 K, the working ring | 8.2 W | 0.1 W | 1.3 W | 9.6 W | 4.8 kW |
| 300 K | 15.1 W | 0.1 W | 1.6 W | 16.8 W | 8.4 kW |
| 335 K, early in the deployment | 22.8 W | 0.1 W | 1.8 W | 24.7 W | 12.3 kW |

If the cover of the face warms to 300 K in sunlight with the rest at 254 K, the first row is 11.5 W. The face's real temperature was NOT WORKED OUT. The straps carry the thrust both ways, the pull across the gap and the weight, 2.1 cm2 of glass fiber on a meter.

**Mass, kg on each meter of ring:**

| Part | kg |
|---|---|
| Tape | 35.9 |
| Glass fiber body | 596 |
| Nitrogen | 78 |
| Headers | 6 |
| Foils | 7 |
| Cover | 29 |
| Leads, copper and insulation | 36 |
| **In all** | **788** |

The body is thick because of the voltage: 16.6 mm in front of the winding for 83 kV at 5 kV/mm, the design value for glass fiber at 77 K [12]. Better insulation would save most of the mass. NOT WORKED OUT.

**The 100 mm gap.** From the middle of the tape to the outside of the cover is 37 mm (the foils at 15 mm are ASSUMED). So 63 mm is left for the sled's own cryostat wall, its foils, the warm plate of Part F and the running clearance. That is tight, and nobody has drawn it.

**Cooling it down** from 254 K takes 59 MJ on a meter, 23 days for a site with 15 kW to spare.

**Does a glass fiber wall hold liquid nitrogen for decades with no liner? NOT FOUND.** What was found: helium seeps through glass and epoxy at 2 to 3 x 10^-13 m2/s at room temperature and little faster after 100 cold cycles [13]. Glass fiber cryostats around AC machines have had trouble keeping their vacuum [14]. One showed no aging after seven cooldowns [15]. A figure for nitrogen itself, one at 77 K, and any record of decades of service were not found. It has to be tested.

## Part C. The stator's line in the cold budget

FORMULA C1 to C3 on the runs. `budget.txt`. For the split turn at 70 K with the wall at 254 K.

**For Table 14.2, a new row:** "The mass driver's stator: 4.8 kW" in the two columns after the deployment, and 0 during the deployment, when it does not have to be cold. If it is kept cold early in the deployment it takes 12.3 kW, and at the three-month peak the plant has nothing to spare.

| A site | Stands | Launches | In all | With the rest of the site | Compressor, book's rule | Radiator width, book's rule | Compressor, plants as built | Radiator width, as built |
|---|---|---|---|---|---|---|---|---|
| No launch | 4.8 kW | 0 | 4.8 kW | 23.4 kW | 0.45 MW | 0.77 m | 0.09 MW | 0.16 m |
| Seven a day, mean | 4.8 kW | 1.9 kW | 6.7 kW | 28.1 kW | 0.63 MW | 1.08 m | 0.13 MW | 0.23 m |
| Ten a day, mean | 4.8 kW | 2.7 kW | 7.5 kW | 28.9 kW | 0.71 MW | 1.22 m | 0.14 MW | 0.25 m |
| Seven a day, worst site | 4.8 kW | 3.9 kW | 8.7 kW | 30.1 kW | 0.82 MW | 1.41 m | 0.16 MW | 0.29 m |
| Ten a day, worst site | 4.8 kW | 5.6 kW | 10.4 kW | 31.8 kW | 0.98 MW | 1.68 m | 0.20 MW | 0.35 m |

Power and width are for the stator alone. "With the rest" adds Table 14.2's 21.4 kW (18.6 kW between launches). Every row is below the 33.3 kW that the plant is built for, so **the plant does not have to grow.** The book's rule is 94 W of compressor for a watt. Plants of this size as built reach about 25% of the ideal [16], which is 19 W.

**A launch with its braking:** 23.6 MJ a site as a mean, 48 MJ at the worst site, 2.1 x 10^12 J around the ring.

**Around the ring,** by the book's rule: 40 GW for what stands, 56 GW with seven launches a day, 63 GW with ten. As built: 8, 11 and 13 GW. The book's 156 GW does not have the stator in it, so by its own rule it becomes about 196 GW between launches.

**How many of the heaviest launches a day the plant carries** (in brackets with the bearing's 6.8 MJ a launch taken as well):

| The turn | Heat at a site | Wall at 254 K | Wall at 300 K |
|---|---|---|---|
| The split turn | 23.6 MJ | 26 (20) | 13 (10) |
| Round 48's figure for 34 tapes | 33.2 MJ | 18 (15) | 9 (8) |
| The solid bar of 34, by this round | 42.2 MJ | 15 (13) | 7 (6) |

At the worst site the split turn allows 13 (11) with the wall at 254 K. The solid bar's rows are the plant's arithmetic only; its turn does not survive the launch.

## Part D. The tape count, and the turn's own temperature

### 1. The second way

SIM. `bar_checks.txt`, `bar_field3d.txt`, `bar_count.txt`, `bar_heat.txt`. Two things are independent of round 48:

- **The bar** is solved as a least-energy problem (Prigozhin's method [17]) with no voltage law in it. Against formulas it reads 3 to 29% high, closest where the field fills the conductor, as round 48's did.
- **The field** comes from every turn as wires in three dimensions, corners and end bands with it, and not from three averaged regions.

The measured tape, the winding's layout and the launch are the same as round 48's.

| Share of the limit at the worst place | 30 tapes | 34 tapes |
|---|---|---|
| Round 48 | 0.567 | 0.493 |
| Second way, round 48's field | 0.556 | 0.480 |
| Second way, field in three dimensions | 0.571 | 0.497 |

**So the rule of half asks for 34 on the Theva AP tape.** On the best measured tape at 70 K (SCST-W12) it asks for 21, as round 48 had.

| Solid bar, launch with braking | 30 tapes, 31.7 kg on a meter | 34 tapes, 35.9 kg on a meter | SCST-W12, 21 tapes, 22.2 kg |
|---|---|---|---|
| Tape alone, round 48 | 33.3 MJ a site | 29.8 MJ | 25.2 MJ |
| Second way, round 48's field | 32.4 MJ | 29.5 MJ | 24.4 MJ |
| Second way, field in three dimensions | 41.2 MJ | 38.9 MJ | 29.6 MJ |
| The same with the rest of a launch's heat | 44.6 MJ | 42.2 MJ | 32.9 MJ |

The solver agrees with round 48 to 3%. With the field in three dimensions the heat is 17 to 30% above round 48's, which is inside the third either way that round 48 gave. The cause is the end bands: the field through the tapes' faces there is 0.074 T as a mean, where round 48 had 0.043 T. It depends on the order in which the turns lie in the band, which nothing in the repository fixes.

### 2. The turn's own temperature (NEW)

SIM. `bar_temp.txt`, `bar_split.txt`, `bar_edge.txt`.

A pass at 5 km/s leaves 274 J on each meter of turn in two seconds. With no cooling that would warm the bar by 19 K. The turn reaches its limit 7 to 8 K above 70 K, and the warmer it gets the more heat it makes. So the nitrogen has to take the heat away during the pass, and a solid bar has little surface.

The liquid was given 640 to 810 W/m2/K by natural convection [18], with bare metal in the liquid. That is generous: the source calls 10 to 100 usual, and insulation on the turn would make it worse. The liquid is under pressure, so it does not boil and gives no help from boiling.

| Turn | Tape on a meter | Tape alone, launch and braking | Hottest, mean place, 70 K nitrogen | Hottest, worst place, 70 K | Hottest, worst place, 66 K |
|---|---|---|---|---|---|
| One bar of 34, as ruled | 35.9 kg | 38.9 MJ a site | Over its limit | Over | Over |
| Two stacks of 17, on edge all round | 35.9 kg | 28.1 MJ | Over | Over | Over |
| **Four stacks of 8.5, on edge all round** | **35.9 kg** | **20.2 MJ** | **73.3 K** | **76.4 K** | **71.0 K** |
| Four stacks of 10, on edge all round | 42.2 kg | 20.9 MJ | 73.1 K | 76.8 K | 70.9 K |
| SCST-W12, four stacks of 5.5, on edge all round | 23.2 kg | 13.4 MJ | 72.4 K | 74.7 K | 69.2 K |

Temperatures are the peak of a pass at 5 km/s. With half the film coefficient the carried turn's worst place goes over at 70 K and reaches 74.9 K at 66 K. That is the case for 66 K.

**Why splitting helps.** Each stack carries a quarter of the current, so its own field is weaker, and four stacks have more than twice the surface. The stacks have to change places along the coil so that each carries its share. Standing the tape on edge in the end bands turns the strongest field along the faces, where it does little harm. The tape then needs a quarter twist in each leg. Neither has been built for a coil like this.

## Part E. The nitrogen loop

FORMULA E1 to E5. `loop.txt`.

- **Pressure.** Nitrogen boils at 70 K under 0.39 bar, at 77.4 K under 1.01 bar [19]. The tape fails at 77 to 78 K, so above 1 bar the liquid does not boil before the tape has failed for another reason. Carried: 3 bar at the lowest, 5 bar at the pumps. The book's 0.4 atm does not work for this stator.
- **How far it warms.** One pass below 5 km/s leaves 58 kJ on a meter and warms the liquid in the channels by 0.44 K. A launch with its braking warms the whole fill by 0.30 K, 0.61 K at the worst place. With the plant off for a whole day, seven launches warm it by 2.1 K and the standing heat by 5.2 K more.
- **The flow.** 1.7 kg/s at a site for a 2 K rise on a day of seven, through two headers of 100 mm. The pressure drops are about a kilopascal and the pumps take 5 W.
- **The first fill.** 78 kg on a meter, 3.5 million tonnes around the ring, 34,800 loads of 100 t. Round 48 had 2.2 million.
- **Moving it from where it comes up.** The loop is its own pipeline. With lines coming up at 15 places (the book has 10 to 20), each feeds 1,480 km each way. At 1 m/s in both headers the fill takes 102 days and the pumps add 1.3 W on a meter while it lasts. That needs a pump about every 10 km for a drop of 5 bar, and the plants run to hold the liquid cold on the way. How fast the lines can lift it was NOT FOUND in the book and is likely the slower step.
- **What it loses in a year: NOT FOUND, again.** Nine projects with closed nitrogen loops were searched, and none gives a figure. The nearest is the LHC's helium, 9 to 14% a year since 2015 [20]. At those shares the make-up is 860 to 1,340 t a day, 9 to 13 loads. At 1% (ASSUMED) it is 95 t a day. The longest closed loops that were found are a few kilometers; 10 km between cooling stations is given as a planning figure [21].

## Part F. The motor's field coils on the sled

`fc_size.txt`, `fc_mode.txt`, `fc_ripple.txt`, `fc_cold.txt`.

### 1. Persistent or lowered? Lowered.

FORMULA FC6, SIM for the stator's heat. Section 10.1 and `lsm_simulation.py` are right, and Section 14.5's "persistent mode" has to go, or be qualified.

| At 30 km/s | Field | Coil current | Voltage at a stator coil |
|---|---|---|---|
| Lowered above 5 km/s, as Section 10.1 has it | 0.049 T | 712 A | 83 kV |
| Held at 0.10 T | 0.10 T | 348 A | 186 kV |

The limit is 100 kV. The reason is the voltage only: the stator's heat is the same either way (29.5 and 29.1 MJ a site). A held field would need about half the turns and twice the current in every stator coil.

The change is slow. The field coils hold 242 MJ. Of that, 184 MJ has to come out between 5 and 30 km/s and go back in during the braking. At one circuit for each pole that is 1.3 to 2.9 A/s at 63 to 140 mV. Flux pumps of 5.8 A/s [22] and, separately, of 60 to 100 mV [23] have been shown. So a flux pump on each pole is within reach of what exists, though not at both figures in one device. The coils can stay closed on themselves and be driven slowly.

### 2. The coils sized

SIM for the fields, with each tape at half of its limit in the field and at the angle where it sits.

| At | Tape | Tapes in a loop | Field at the tape | Tape on a meter of sled | Coils with formers (ASSUMED twice the tape) |
|---|---|---|---|---|---|
| 20 K, the sled's hydrogen | **Theva AP** | 6.5 | 1.1 T | 2.8 kg | 5.6 kg |
| 20 K | Faraday Factory, best measured | 3 | 1.2 T | 1.3 kg | 2.6 kg |
| 77.5 K | **Theva AP** | 167.5 | 0.75 T | 72 kg | 144 kg |
| 77.5 K | SCST-W12, best measured | 111 | 0.82 T | 48 kg | 96 kg |

Round 48's formula gave 2.4 and 71 kg on the Theva AP tape, so it stands. At 77 K the book's 30 kg is less than the tape alone, and the packs no longer fit the 0.2 m the winding gives them.

### 3. Their cold

A cryostat that follows the conductors has 5.2 m2 on each meter of sled; one flat box on each flank has 9.2 m2. FORMULA FC3, 257 minutes in flight, behind a nitrogen shield:

| | At 20 K | At the shield | Boiled in the heaviest launch |
|---|---|---|---|
| The motor's field coils, following cryostat | 2.6 kW | 52 kW | 89 kg of hydrogen, 4.0 t of nitrogen |
| The same, flat box | 4.6 kW | 92 kW | 159 kg and 7.1 t |
| The bearing's magnets (round 50) | 1.7 kW | 28.8 kW | 59 kg and 2.2 t |

**So the field coils ask for more hydrogen than the bearing does,** because they run along the whole sled. Rounds 48 and 50 do not have this in the sled's hydrogen. The two together are about 150 kg of hydrogen and 6 t of nitrogen.

### 4. The stator's ripple

SIM for the field, FORMULA for the heat. As seen from the sled the stator's wave stands still. What changes is the fifth and seventh harmonics of the winding: 5.5 mT as a mean at the coils, at 2.5 kHz at 5 km/s and 15 kHz at 30 km/s.

- **In the tape** it does almost nothing: it enters a few thousandths of a millimeter. 4 MJ on the whole sled in a launch, 9 kg of hydrogen, and up to 33 MJ with the largest ripple taken everywhere.
- **In metal** it does a great deal. A half millimeter aluminum shield at 77 K in front of the coils would take 189 GJ in a launch, which no nitrogen on the sled could carry. So the sled needs **a warm aluminum plate, about 3 mm, in front of everything cold**. It takes up to 740 W on each square meter, gives that off as a radiator at about 350 K, and weighs 36 kg on a meter of sled.
- **With stator coils 5 m long in place of 6 m** the plate's heat falls from 178 to 13 GJ (FORMULA). The published case is a warning: a superconducting generator's coil without a shield quenched itself on a small ripple, and its aluminum shield overheated [24].

## Part G. What round 48 did not settle

Can each raise the launch's heat by more than a third?

| | Can it? | What was found |
|---|---|---|
| The tapes sharing current through the solder | **No.** | SIM. With no sharing at all between the coil's ends the heat is 0.75 to 0.88 of the figure with free sharing. The solder's own loss adds about 12% at 0.5 km/s and 1% at 5 km/s (FORMULA, from a measured time constant [25] scaled to 77 K). `bar_solder.txt` |
| The corners and the crossings in the end bands | **Nearly.** | SIM. The whole turn in three dimensions raises the heat by 17 to 30%. With sharp corners, which a wound coil does not have, so this is the high side there. It is in Part D's figures. `bar_field3d.txt`, `bar_heat.txt` |
| The harmonics of the supply | **Yes, if the supply is poor.** | SIM. A fifth harmonic of 5% of the current adds 14%, 10% adds 31%, 20% adds 73%. Converters of many levels give 6 to 12% in the voltage [26], which is less in the current, because the coil's reactance holds it back. With 5% in all the heat rises by about a tenth. `bar_harm.txt` |

Two warnings came up in the lookups. The maker says that solder easily dissolves the thin silver on its tape without copper [27], and the whole stator is that tape soldered. And one coil's loss was found to come mostly from weak magnetism in the tape's Hastelloy or its buffer layers [28], which no model here has.

## What was not run, and what is not shown

1. The split turn with its stacks really changing places, its twist in the legs, and how it is held. The sharing was taken as perfect.
2. The harmonics and the solder on the split turn. They were run on the solid bar.
3. The liquid's flow around the stacks. The film is one formula for natural convection, used for a body smaller than it was made for. **This carries the most weight of anything in this list.**
4. The heat inside the bar's thickness: its middle is about 2.5 K warmer than its surface in the solid bar, not counted.
5. The voltage law at 2,500 Hz. No measurement of a soldered stack above 400 Hz was found.
6. The order of the turns in the end bands, and the insulation between phases there. At 13.5 mm a turn the channels need two layers.
7. The stator with coils of 5 m.
8. The temperature of the stator's face in sunlight, and the wall after the deployment.
9. The inverter: its parts, its protection, a shorted coil worked in full.
10. The straps and the glass fiber under pressure and fatigue. Micrometeoroids.
11. The field coils' supports, their protection, and their shaking. A maglev magnet over ground coils took tens of watts from shaking [29].
12. The launch on round 50's sled. Round 44 Part E's sled was kept, as in round 48; the two differ by 0.2% loaded.
13. Light launches and crewed launches for the split turn.

## Every assumed figure

| Figure | Value | What it does |
|---|---|---|
| Foils | 30, with round 48's measured 1.0 W/m2 at 300 K | The largest standing heat |
| The whole outside at the wall's temperature | 254 K | The same |
| Liquid round each stack | 3 mm | The nitrogen's mass, the channel |
| Glass fiber behind the channels, headers, cover | 5 mm, 100 mm across, 1 mm | Mass |
| Strap length | 0.30 m | Nothing that matters |
| Safe stress of glass fiber | a fifth of its strength [30] | The same |
| Other heat of a launch | 6.7 kJ on a meter, from round 48 | A seventh of the launch's heat |
| Lead's limit in service | 350 K | The lead's size |
| Copper above 300 K, bar's heat capacity as Hastelloy's | | Small |
| Coils of the sled at twice the tape's mass | | The last column of Part F |
| Places where nitrogen comes up | 15 | Filling time |
| Foils in the gap | 15 mm | The 63 mm left |

## How this round was done

Three helpers looked up outside figures and did nothing else. **I wrote all four tools and ran every run myself; no helper ran anything.** Every outside figure is from a page opened for this round, with its address in the three lookup files. The exceptions are round 48's and round 50's results, which are this repository's own, and the smooth-pipe friction formulas, which are marked UNVERIFIED. Two of the helpers' sources were read as abstracts or second hand, and the lookup files say which.

The repository's tests pass (73 passed, 11 skipped).

## Book checks (reported, nothing edited)

1. **Table 9.5 and Section 9.11, "30 soldered layers":** a solid bar passes its limit in the first minutes of a launch by this round's runs. And 30 is 34 by the rule of half on the Theva AP tape.
2. **Table 14.2:** no line for the mass driver's stator. 4.8 kW in the two columns after the deployment, with the split turn and the leads of this round.
3. **Section 14.3, the cold loop's "four cold-side heat sources", and Section 14.6's summary:** the stator is a fifth.
4. **Section 14.5:** "64 MJ for each site as a mean", "97 MJ with the braking": 23.6 MJ with the braking for the split turn, 42.2 MJ for a solid bar of 34. "About ten of the heaviest launches a day": 11 at the worst site and 20 at a mean one, with the stator's standing heat and the bearing's heat both taken.
5. **Section 14.5:** "How far the nitrogen warms while that heat waits to be removed has not been worked out." For the stator: 0.3 K for a launch with its braking, 0.6 K at the worst place.
6. **Section 14.5:** "Its field coils are superconducting magnets in persistent mode" does not agree with Section 10.1. The field has to be lowered, because of the voltage.
7. **Section 14.5 and Section 10.1:** 1.3 t of nitrogen boiled and 77 K on the sled (Table 10.2). On hydrogen: about 90 kg of hydrogen and 4 t of nitrogen for the motor's coils alone.
8. **The 30 kg on a meter for the field coils** is in a comment in `lsm_config.py`. It was not found in Table 10.2, where the brief places it.
9. **Section 14.3 and Chapter 9, nitrogen at 0.4 atm:** not for the stator. Above 1 bar everywhere, 3 to 5 bar carried.
10. **Table 16.1:** the stator is about 790 kg on a meter, and the inverters of Table 9.5 are 5,000 to 10,500 kg on a meter by today's figures, against about 9,000 kg left for everything unweighed.
11. **Chapter 8's 156 GW** for the cold plants: about 40 GW more by the book's rule with the stator in it.
12. **Round 48** (not the book): a cold bus does not save lead heat (Part A item 3); the 41.6 W on a meter is 9.6 W; the launch's heat was let into the nitrogen at once.

## References

The words read on each page are in `lookup_feed.md`, `lookup_box_loop.md` and `lookup_materials.md`, with full citations.

[1] KfK 4947, a 50 kA lead: https://publikationen.bibliothek.kit.edu/270031261/7530901
[2] US patent 4,600,802: https://patentimages.storage.googleapis.com/pdfs/US4600802.pdf
[3] Liao and others 2025, 650 V GaN at 77 K: https://strathprints.strath.ac.uk/91976/1/Liao-etal-2025-Characterization-of-650-V-GaN-Transistors-at-Cryogenic-Temperature-in-All-electric-Aircraft-Applications.pdf
[4] Yang, thesis, 2005, IGBTs in the cold: https://etheses.bham.ac.uk/896/1/Yang05PhD.pdf
[5] REBCO limiter tape, 130 V/m for 50 ms (abstract only): https://api.openalex.org/works/W4212938430
[6] Lacroix and others 2022 (read off a figure): https://iopscience.iop.org/article/10.1088/1361-6668/ac56ff/pdf
[7] GE, 1 MW inverter: https://www.osti.gov/servlets/purl/1799281
[8] NASA and partners, 1 MW cryogenic inverter, 2020: https://ntrs.nasa.gov/citations/20205005738
[9] NASA, 2025: https://ntrs.nasa.gov/citations/20250006231
[10] Atmosphere at 700 km: https://ntrs.nasa.gov/api/citations/19770009539/downloads/19770009539.pdf ; active Sun: http://www.braeunig.us/space/atmos.htm
[11] Parma, "Cryostat Design", CERN-2014-005: https://arxiv.org/pdf/1501.07154
[12] KIT, high voltage design values in liquid nitrogen: https://publikationen.bibliothek.kit.edu/1000161057/151658799 and https://publikationen.bibliothek.kit.edu/1000129780/102845294
[13] KIT, helium through glass fiber and epoxy: https://publikationen.bibliothek.kit.edu/6597/3813600
[14] AC transformer cryostat: https://snf.ieeecsc.org/files/ieeecsc/slides/ST313.pdf
[15] G-10 cryostat: https://arxiv.org/pdf/2412.12818
[16] Strobridge, NBS Technical Note 655: https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote655.pdf ; Taiyo Nippon Sanso: https://nsc.jp.nipponsanso.com/Portals/0/resources/en/rd/giho/pdf/41/tnscgiho41_E01.pdf
[17] Pardo and others 2007, which credits Prigozhin: https://arxiv.org/pdf/cond-mat/0510314
[18] Baudouy, CERN-2014-005: https://arxiv.org/pdf/1501.07153
[19] NIST Chemistry WebBook, nitrogen: https://webbook.nist.gov/chemistry/fluid/ (tables kept in `n2_props.csv`)
[20] LHC helium: https://inspirehep.net/files/f527a635302cee56358872921aa8a667
[21] Roadmap on superconducting cables: https://iopscience.iop.org/article/10.1088/1361-6668/ae15c2/pdf
[22] Flux pump, 1,150 A in 200 s at 77 K: https://arxiv.org/pdf/1901.07983
[23] Flux pumps, 60 mV and 100 mV: https://arxiv.org/pdf/2210.12999 and https://www.repository.cam.ac.uk/handle/1810/306132
[24] Fogarty and Bray, GE generator: https://www.osti.gov/servlets/purl/907950
[25] Yagotintsev and others 2020: https://ris.utwente.nl/ws/files/247242275/10.1088_1361_6668_ab97.pdf
[26] Converter harmonics: https://vbn.aau.dk/ws/files/221609787/Paper_uploaded.pdf and https://amsdottorato.unibo.it/id/eprint/7817/1/PhD%20thesis%20-%20Milan%20Srndovic%20-%20final.pdf
[27] THEVA, handling guide: https://www.theva.de/wp-content/uploads/2021/09/HandlingGuideV2.pdf
[28] Kováč and others 2022: https://www.nature.com/articles/s41598-022-20625-6.pdf
[29] Ohmori and others 1994 (abstract only): https://www.jstage.jst.go.jp/article/jcsj1966/29/10/29_10_510/_article
[30] G-10CR at 76 K, NBSIR 80-1627: https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nbsir80-1627.pdf

The measured tapes are the Robinson database's, through `tools/tapes_measured.py` (rounds 48 and 50): https://htsdb.wimbush.eu/ . Hydrogen's properties are from the NIST WebBook (`h2_sat.txt`). Copper, glass fiber and aluminum are from NIST and NBS pages listed in `lookup_materials.md`.

## Files

- Tools: `tools/round53_feed.py` (Part A, the leads), `tools/round53_box_loop.py` (the ways, Parts B, C and E), `tools/round53_bar.py` (Parts D and G), `tools/round53_fieldcoils.py` (Part F).
- Formulas: `docs/round53_derivations_2026-12.md`.
- Logs, lookups and the material figures used (`materials.json`): `runs/round53_logs/`. The tools read `materials.json`; it is not in git, like the other logs.
- Some logs written before 18:29 name `tools/round53_bar.py` in their first line, which is right for every `bar_*.txt`.
