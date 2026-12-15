# Round 45: does the null-flux ladder really hold the sled, and does it survive

Report for Paul, 15 December 2026. Brief: `Vol_III/Claude_Code_instructions_round45_ladder_verification_2026-12-15.md`. Tools: `tools/round45_ladder_check.py` (Parts A to E and G) and `tools/round45_cold_and_heaviest.py` (Parts F and G item 5). Formulas: `docs/round45_derivations_2026-12.md` (L1 to L8, V1 to V12). Logs: `runs/round45_logs/`. Uses round 42's design case for the ladders (Part D, section 3) and round 44's for the fed floor.

All of it is for the 5,000 t craft resting on 200 m, released at 30 km/s over the casing, unless a table says otherwise. It is only about the mass driver's track and sled. The book is not edited, no default of an existing tool is changed, and no deployment was run. Every figure is marked SIM (a run), FORMULA (worked from a formula in the derivations) or ASSUMED. Every outside source and figure was looked up for this round on an opened page; what could not be found is marked NOT FOUND, with what rests on it.

## The plain answer

Paul, on round 42's ladder: "Can code do a run on this to verify that it works. Seems like cheating. So much cheaper."

**1. The force is real.** I wrote a second method apart from round 42's, with every conductor cut into pieces that carry their own currents and the magnets as a row with a front and a tail. With the current filling the conductors, as round 42 took it, the two agree to a part in a thousand: the ladders push back with 4,024 kN on each meter at the most, against round 42's 4,023. The force holds to 30 km/s, because a cell of the ladder keeps its current for 15 ms and a pole of the magnets passes in 0.07 ms.

**2. The ladder as round 42 drew it does not survive.** Five things in it fail, and round 42 had none of them.

- **The conductors.** At 30 km/s the magnets' field at a rail alternates at 7.5 kHz with 4.9 T. Strips or bars of aluminum in that field carry eddy currents of their own, load or no load. Solid bars take 6 to 12% of the motor's thrust as drag and their hottest parts go past 1,000 K in one pass. Strips are worse.
- **The walls.** A carbon fiber wall between the magnets conducts. With plies both ways it would brake the sled with many times the motor's thrust. With every fiber one way it still takes 18% of the thrust and warms 210 K in a pass.
- **The bond.** A rail glued to the wall's face puts 9 to 19 MPa of shear on the glue, 120 times in each pass. The adhesive that was looked up stands 10 MPa for ten million cycles. The ladder sees 77 million in 50 years.
- **Buckling.** Below the orbital velocity the weight presses the walls toward the casing. A glass wall of round 42's 7.6 mm buckles at less than half that load.
- **The rest of the sled.** Round 42 counted the heat and the drag of the 240 m of magnets under the spacecraft. The other 9,760 m of sled ride on the same ladders, on weaker magnets, and take 41 times as long to pass. They add 60 to 70% to the ladder's heat and drag. A rail then warms 32 K in a pass and 100 K in a launch, which takes the resin beside it to about 143 C, at or past what such resins stand.

**3. With these changes it holds, on paper:**

- cables of fine insulated strands that change places along the cable (Litz wire), 0.1 mm strands, in place of strips;
- rails of twice the section, 1,000 mm2 of aluminum each;
- walls of glass fiber 13.4 mm thick, with the cables seated in the wall and not glued to it;
- no metal in the deck within about half a meter of a wall, and every conductor covered;
- a margin of 1.5 in place of 1.25 (item 4).

| | Round 42 | With this round's changes | The steel rail (round 42 Part A) |
|---|---|---|---|
| Track on each meter of ring | 21 kg | 48 kg, and what is not sized (foot, seats, joints) | 1,919 kg |
| Magnets on each meter under the spacecraft | 683 kg, 9.3 T | 777 kg, 9.7 T at a margin of 1.25; 1,068 kg, 10.9 T at 1.5 | 3,532 kg |
| Loaded sled, launch (SIM) | 8,980 t, 166.2 min | 9,094 t, 168.3 min at a margin of 1.5 | 9,880 t, 182.9 min |
| Drag at the release, whole sled | 93 kN, 0.67% of the thrust | 161 kN, 1.16% | |
| Hottest cable, a pass and a launch | 13 K a pass (the mean) | 14 K and 46 K | |
| Ring for a 12,000 kg/m casing and this track | 5,148 Mt | 5,159 Mt | |

So the ladder is still very much lighter than the steel rail. It is 2.3 times what round 42 said, not 5 times.

**4. A margin of 1.25 is not enough, and stronger magnets do raise it.** I ran the sled on the ladders in time, with the real push-back curve, which falls off beyond 75 mm. The whole launch from 120 m/s to the release holds at 1.25, with the magnets never more than 47 mm off the middle line. But at 1.25 the sled is lost if the load swings by 10% at the bounce's own frequency, or if a fifth of the magnets fail at the release. At 1.5 it holds every case I ran but one. To Paul's question, "Will increasing the magnetic field increase the margin?": yes, the push goes as the square of the magnets' current. With tape A and round 42's rails, 1.5 costs 224 kg more magnets on each meter under the spacecraft and one minute of launch; with tape B, 74 kg. Stronger magnets also lower the ladder's current, drag and heat for the same load. The one case that no margin holds is a kilometer of open ladder. A ladder must never be open over more than about 100 m.

**5. What could still break it: the joints.** Every rung has to be joined to each rail, 80 joints on each meter of each rail. A joint that is a solid lug a few millimeters across, in that field, is past any limit in one pass. It has to be a thin tab that lies along the field. I did not design it, and I know of no one who has built one. Two more things are not shown: whether Litz wire of this size is made in aluminum (NOT FOUND on an opened page), and what a potted cable on its seat stands over 77 million load swings. None of these can be settled by code. The field and the frequency together exist only under a sled at speed, so the first rings on the Moon are where they are tried.

**6. The verdict:** it holds with these changes. It does not hold as round 42 has it. And it is not shown until the joint is.

**7. The sled's cold, as Paul describes it** (Part F). The hydrogen for a launch is small, and it can be let go: 0.93 t for the longest launch with no shield on the magnets, 44 kg with a shield cooled by nitrogen. 86% of it leaves the Earth for good. The same windings do run on nitrogen, weakly: at 65 K they carry a third of their current and push a tenth as hard. That is enough, by the push, for 5,000 t to the Moon and to Mars on the slow path, and not for the crewed limit (1,900 t). Two things stand in nitrogen's way as built: the ladder's heat at low speed, and the change from one cryogen to the other, which takes 2 to 3 t of hydrogen, more than the launch. So a sled is better kept on one cryogen: hydrogen sleds and nitrogen sleds.

**8. The heaviest spacecraft at 3 g** (Part G item 5). To Paul's question, "if the ring can handle a 5000 tonne 12.6 g launch, how massive could that ship be at 3.0 g?": 21,500 t by the sled's bearing. 12,600 t by the casing's compensation tracks if they work no harder than in the design launch, and they come first. 9,800 t by the ordinary casing as the sled leaves the station on a 200 m zone. A longer loading zone is the way past that: 408 m for 20,000 t. The hand figures for the parked limit are confirmed: 9,931 t at the cap and 14,755 t at the rating.

### What is where, and what pushes on what

"Outward" is away from the Earth. The track is on the outside of the casing.

**On the casing.** Two thin walls of glass fiber, 0.55 m high and 13.4 mm thick, stand up from the deck and run along the ring. In each wall lies a ladder: two rails 250 mm apart and a rung every 25 mm, all of them cables of fine aluminum strands. Nothing on the casing is cooled or fed for this bearing.

**On the sled.** Superconducting magnets with no iron, on both faces of each wall, 50 mm clear of it. Under the spacecraft they are strong (about 10 T in the winding, hydrogen at 20 K). Along the rest of the sled they are weak. Each magnet is split in two along its height, so that when it is level with the ladder's middle line its flux through the ladder cancels and no current flows.

**What pushes on what.** At the release the spacecraft pulls the sled outward with 3,219 kN on each meter. The magnets then ride 43 mm outside the ladder's middle line. Their moving field drives about 200 kA in each rail. The field pulls on those currents, so the ladder pulls the magnets back toward the Earth, and the magnets pull the ladder outward. The ladder passes that pull into the wall, along the wall's own height, and the wall's foot pulls on the casing. Below the orbital velocity it is the other way: the magnets ride on the Earth's side, the ladders push them outward, and the walls are pressed toward the casing.

### Paul's questions, in his words

- **"Can code do a run on this to verify that it works."** Code can verify the force, and did: Part B. Code also found what round 42 left out: Parts A, C and D. Code cannot show the joints or the cable in its seat.
- **"Seems like cheating. So much cheaper."** It is a trade, not a cheat, and Part A item 4 has the whole of it in one table. The steel rail is heavy because iron saturates at about 2 T. The ladder has no iron, so the mass moves into the magnets' field: 10 T in place of 3 T, twice the tape, hydrogen in place of nitrogen. What round 42 did not have is the price on the track's side. With it, the track is 48 kg and not 21 kg, against 1,919 kg.
- **"Will increasing the magnetic field increase the margin?"** Yes, as the square of the magnets' current. Part E has the table for 1.25, 1.5 and 2.0 with tape A and tape B.
- **"LH2 is cheap enough that it can be lost into space."** Yes for the launch itself. Not for changing a sled from nitrogen to hydrogen and back, which costs more hydrogen than the launch.
- **"The other launches can run on LN2."** By the push, at 65 K: the Moon and Mars at the design mass, not the crewed limit. As built, two things have to be mended first (Part F item 1).
- **"A bladder can be quite large."** It does not have to be. All of the longest launch's hydrogen at 77 K fits a tube 0.6 m across along the sled, with 4 to 11 t of skin.
- **"How massive could that ship be at 3.0 g?"** Item 8 above and Part G item 5.
- **"The station can be built like a bridge ... the sled can distribute the load more."** Both work and they are not equal. For 20,000 t on 200 m the bridge would be 1,600 to 3,400 km long. The longer loading zone does it in 408 m.

### What waits for Paul

1. **Whether to carry the ladder forward before its joint is shown.** The conductors, the walls and the margin are now sized from known figures. The foot and the cables' seats are not sized, and the joint is not designed at all.
2. **The margin.** I carry 1.5. With tape A that is 10.9 T in the winding once the rails are doubled. Tape B does it at about 10.7 T with far less tape (that figure is with round 42's rails; tape B was not run with the doubled rails). Taller magnets (0.8 m) would lower the field to about 7.5 T at the same push; that was not sized with the new wall.
3. **Hydrogen sleds and nitrogen sleds,** or one kind of sled on hydrogen behind a nitrogen shield.
4. **The loading zone's length** for spacecraft heavier than about 9,800 t.
5. **Whether the compensation tracks' requirement** in Section 7.7 is to cover crewed spacecraft heavier than 12,600 t at 3 g.

### What I got wrong in round 42

- The walls as carbon fiber. I did not ask what the magnets' field does to a wall that conducts.
- "Strips thin enough for the current to fill them", with no check of the eddy currents the field itself drives in a strip.
- The heat and the drag for the spacecraft's 240 m of magnets only. The helper that did Parts F and G item 5 found the same gap on its own, from round 42's model.
- "A margin of 1.25 covers a fifth of the magnets." Standing still, with nothing in hand. In motion, no.
- The bond, the foot and the buckling of the wall were not sized.
- 250 km for the ring's altitude in the voltage item. It is 700 km.

## How this round was done

**A second method, written apart from round 42's.** Round 42 sized the ladder with a circuit model: one circuit for each cell, the current filling each conductor, an endless row of magnets, the steady state. This round's tool (`tools/round45_ladder_check.py`) does it another way. Each rail and each rung is cut across its section into filaments. Every filament has its own current. All the filaments of a rail meet all the filaments of a rung at the rung's end. The magnets are a row with a front and a tail, with their real winding sections. The ladder's equations are solved wave by wave, which is exact for a ladder that is the same all along (derivations L1 to L3). Skin effect, proximity effect and the sharing of current between strips come out of the run. From round 42's tool it takes only the design's dimensions and the formula for the mutual inductance of two straight filaments.

The brief asked for a run in time. A ladder that is the same in every cell, under a row of magnets at a steady speed, has an exact answer wave by wave, with the row's two ends in it and no time step to converge. I used that. Round 42's own check already compared its model with a run in time of a short row and found 0.6%. What a run in time would add is a ladder that changes along the track (a cut rail, a joint). That is not in this round's tool; joints are treated by formula in Part B item 6 and an open length in Part E.

**The checks of the new tool** (log `partCHK_checks.txt`).

| Check | Result |
|---|---|
| Against round 42's model in the case the two share (current filling the conductors), 15 cases at 100 m/s, 1 km/s and 30 km/s | push within 0.1% at 1 and 30 km/s, 0.7% at 100 m/s; drag within 0.1% and 0.7%; rail currents equal to four figures |
| Energy: drag times speed against the heat in the ladder | 4.65015 x 10^8 W against 4.65015 x 10^8 W |
| Window of 2,048 to 16,384 cells | push 1,646,215 to 1,646,220 N/m |
| Row of 4, 8, 20, 40, 80 magnets | push 1,649,714 to 1,645,566 N/m at 30 km/s (0.25%); at 100 m/s it rises 7% from 4 magnets to 80, which is the front of the row |
| Magnets' windings cut 4 x 4 in place of 2 x 2 | 1.1% less push |
| A plain ladder under one-winding magnets on one face, against the Inductrack's formulas (Post and Ryutov [1]) | the lift over the drag goes with the speed as their formula has it, at 2.5 times their omega L / R at every speed from 10 to 3,000 m/s; the rise of the lift with speed follows their 1 / (1 + (R / omega L)^2) to 4% at 100 m/s and 0.3% at 300 m/s |
| Eddy currents inside one strip 1 mm thick, no load, against the strip formula [9] | 1.5, 1.3 and 0.9 times the formula for strips 0.5, 1 and 2 mm high |

The factor of 2.5 against the Inductrack is not a fault of either. Their formula is for an array whose field falls off with the gap as exp(-k gap), so that the flux changes as fast with the gap as it does along the track. These magnets are 0.5 m high with a pole every 2 m. Their flux in the ladder falls off 2.7 times as fast as that in a rail and 1.8 times in a rung, by the model's own flux, and the run's 2.5 lies between the two.

**Lookups.** Every outside figure in this round was looked up on an opened page by helpers that could read the web, and written down with its source in `runs/round45_logs/lookup_materials.md` and `lookup_cold.md`. What could not be found on an opened page is marked NOT FOUND where it is used, and collected near the end.

**Parts F and G item 5** (the sled's cold; the heaviest spacecraft) are in a second tool, `tools/round45_cold_and_heaviest.py`, with their own logs.

## Part A. Where the force goes, and where the mass went

Log: `partA_load_path.txt`. FORMULA L5 on the currents of Part B's run and on looked-up strengths.

**Round 42's ladder, in plain words.** On the casing stand two thin walls, 0.55 m high, that run along the ring. In each wall lies a ladder of aluminum: two rails 250 mm apart, 500 mm2 each, and a rung of 50 mm2 every 25 mm. On the sled, magnets with no iron pass on both faces of each wall, 50 mm clear of it. When the craft pulls the sled outward at the release, the magnets ride 43 mm outside the ladder's middle line. Currents then flow in the ladder, about 200 kA in each rail. The magnets' field pulls on those currents, and the ladder pulls the magnets back toward the Earth. The ladder is pulled outward by the same force, along the wall's own height. So the wall is in tension, and its foot pulls on the casing.

### 0. The force is not even along the track

A rail's current and the magnets' field rise and fall together along each pole. So the force on a rail swings between nothing and 1.16 times its mean, once for every pole, every 2 m (SIM). A place on the wall sees its load come on and go off 120 times as the spacecraft passes, at 15 kHz at the release. Round 42 sized the wall for the mean.

### 1. The load path, link by link, at the release

The two walls carry 3,219 kN on each meter under the spacecraft, 1,609 kN each.

| Link | Force, each meter | Stress or size | Against (looked up) |
|---|---|---|---|
| Spacecraft, cradle and sled frame | 3,219 kN on each meter of the loading zone | round 40's and round 42's frame; not sized again | |
| The magnets' cold mass to the warm frame (straps) | 4,023 kN (the ladders' most) | 146 cm2 of glass band on a meter at 275 MPa | glass laminates are used at 20 to 30% of 1,100 MPa [19][20]; its heat leak is in Part F |
| The field | the same | 9.3 T in the winding | tape A at 20 K at half its limit (round 42) |
| A rail, as a cable 20 mm by 50 mm [ASSUMED shape], pressed on its seat in the wall | 934 kN at the peak | 47 MPa on the seat | strength of the potting and of the laminate across its fibers: NOT FOUND |
| The same rail held by a bond, on one face or on both | 934 kN | 19 MPa of shear, or 9 MPa | an aerospace film adhesive: 38 MPa at once, 10.3 MPa for 10 million cycles [8]. Fails in fatigue |
| Rail against rail (opposite currents, 250 mm apart) | 70 kN | 3 MPa | small |
| A rung (force along the track, turning with every pole) | 13 kN | held by the wall along its whole length | small. A rung standing free between the rails would bend and break |
| The wall along its height, 7.6 mm of carbon fiber (round 42) | 1,868 kN at the peak | 245 MPa (211 at the mean) | 2,550 MPa [5]: 10 times. But see Part D: the wall cannot be carbon |
| The same wall in glass fiber, 7.6 mm | 1,868 kN | 245 MPa | 1,100 MPa [20, UNVERIFIED scan; 1,000 to 1,240 in 14 and 24]: 4.5 times |
| The wall's foot on the casing | 1,868 kN, pulling the wall out of its root | NOT SIZED | |

What round 42 left out: the swing of the force along the track, the bond, the rungs' ends and the foot. The bond is the one that fails. A rail cannot be glued to the wall's face. It has to sit in the wall, with the wall's fibers wrapped around it, so that it bears on a seat.

### 2. The other direction: buckling

Below the orbital velocity the ladders press the walls toward the casing with the weight: 206 kN on each meter, 103 kN for each wall, and 1.16 times that at the peaks. The part of the wall between its foot and the lower rail is a strip 0.30 m high. It is held at the foot and free above, because the magnets pass on both of its faces and nothing can brace it. Euler's load for such a strip [16]:

| Wall | Buckles at | Load, mean and peak | |
|---|---|---|---|
| Carbon fiber, 7.6 mm (round 42) | 137 kN/m | 103 and 120 kN/m | holds, with less than 2 in hand |
| Glass fiber, 7.6 mm | 45 kN/m | 103 and 120 kN/m | BUCKLES |
| Glass fiber, 6.8 mm (sized for the pull alone) | 32 kN/m | 103 and 120 kN/m | BUCKLES |
| Glass fiber, 13.4 mm | 240 kN/m | 103 and 120 kN/m | twice the peak |

So it is buckling that sizes the wall, not the pull. The wall is 13.4 mm of glass fiber, 28 kg on each meter of ring for the two walls, against round 42's 13.1 kg of carbon fiber. It is still thinner than the rails, which are 22 mm through the wall as round 42 has them and are what the 50 mm of room is measured from. So the thicker wall takes no room from the magnets.

What stops it otherwise: a wider foot, a wall that is thicker below the lower rail only, or a lower rail closer to the deck. None of these is sized. The ladder itself also pushes the wall back toward the middle between the two rows of magnets, and the formula takes no credit for that.

### 3. Fatigue

Each pass is 120 swings of the load from nothing to its peak. Five passes a launch and seven launches a day are 4,200 swings a day, 1.5 million a year and 77 million in 50 years.

- **The bond.** The film adhesive stood 10 million cycles at 10.3 MPa [8]. A rail's shear on a bond would be 9 to 19 MPa. So it is not a bond.
- **The wall.** One-way glass and epoxy in pulsed tension follows S = A N^B [14]. The two epoxy laminates of that paper, carried to 77 million cycles, give 426 MPa and 255 MPa, which are 0.31 and 0.26 of their strength. That is beyond the cycles I read as tested, so it is an extension of their fit. The wall of item 2 works at 140 MPa at the peak, 0.13 of the glass's strength. It is inside both.
- **The aluminum.** The fatigue strength of the conductor alloys (1350, 6101) was NOT FOUND. The structural alloy 6061-T6 stands 96.5 MPa for 500 million reversed cycles [13]. In a potted cable each strand passes its own force into the potting, 47 MPa at the seat. The potting's fatigue was NOT FOUND.

So the wall can be sized with what is known. The rail's seat and the rungs' joints cannot. They need a test.

### 4. Where the steel rail's 1,919 kg went

Round 42's figures for both; this round's changes to the ladder are in Part G.

| | Attraction to a steel rail (round 42 Part A) | Null-flux ladders (round 42 Part D) |
|---|---|---|
| On each meter of ring | 1,919 kg of steel rail | 8.1 kg of aluminum and 13.1 kg of wall |
| Magnets on each meter under the spacecraft | 3,532 kg, with iron poles | 683 kg, windings with no iron |
| Field at the tape | about 3 T in the slot | 9.3 T in the winding |
| Tape on the sled | 10,567 km | 21,930 km |
| The tape's temperature and cryogen | 70 K, nitrogen | 20 K, hydrogen. No magnet closes at 70 K for this load |
| Room between sled and track | 15 mm | 50 mm |
| What holds the gap | a control on the sled, acting within 3 ms | the ladders themselves, as a spring |
| What the track does at rest | carries the sled | nothing. The sled is lifted another way |
| Loaded sled, launch | 9,880 t, 182.9 min | 8,980 t, 166.2 min |

**The trade in plain words.** The steel rail is heavy because iron is what makes an ordinary magnet pull, and iron saturates at about 2 T. The pull on each square meter is then small, so the rail has to be wide. The ladder has no iron. Its pull comes from currents that the sled's own magnets drive in it, and those can be as strong as the magnets are. So the mass does not vanish. It moves into the magnets' field: 9 T in place of 3 T, twice the tape, tape at 20 K in place of 70 K, hydrogen in place of nitrogen, and windings with no iron that pass the whole load through their cold structure. The track also gives up carrying the sled at rest. What Paul called cheating is this trade, and the trade is real. What round 42 did not have is the price on the track's side, which is the rest of this report: the conductors, the wall, the joints and the heat.

## Part B. The force, checked by a second method

Log: `partB_force.txt`. SIM (L1 to L3) unless marked.

### 1. The six speeds, each at its own load

The spacecraft's 240 m of magnets as a row of 120 magnets with a front and a tail, the current filling the conductors.

| Speed over the casing | Load, kN/m | Offset, mm | Drag, N/m | Drag over thrust | Rail, kA | Rung, kA | Round 42's offset, mm | First and last pole's current over the middle's |
|---|---|---|---|---|---|---|---|---|
| 100 m/s | 206 | 2.8 | 429 | 0.12% | 12.6 | 0.8 | 2.8 | 1.00 and 0.66 |
| 1 km/s | 199 | 2.3 | 33.7 | 0.01% | 11.2 | 0.7 | 2.3 | 1.01 and 0.95 |
| 6,988 m/s (orbital) | 0 | 0 | 0 | | 0 | 0 | | no load: the ladders carry no current |
| 15.8 km/s (crewed limit) | 772 | 9.0 | 32.4 | 0.03% | 43.7 | 2.7 | 9.0 | 1.01 and 1.00 |
| 25 km/s | 2,188 | 26.9 | 176.5 | 0.25% | 128.5 | 7.8 | 26.9 | 1.01 and 1.01 |
| 30 km/s | 3,219 | 43.3 | 365 | 0.63% | 202.4 | 12.3 | 43.3 | 1.01 and 1.01 |

Below the orbital velocity the magnets ride on the Earth's side of the middle line, and above it on the outer side. The row's two ends change the push on the whole 240 m by 0.02% at 30 km/s. At 100 m/s the current under the last pole is two thirds of the middle's, because the cells take 15 ms to build their current and a pole takes 20 ms to pass.

**The rest of the sled, which round 42's drag and heat left out.** The other 9,760 m of sled ride on the same ladders. Round 42 gave them weaker magnets, 0.09 MA-turns and 27 kg on a meter, to carry the sled's own 47 kN on a meter at the release. By this round's method they ride 50 mm off the middle line with 26 kA in a rail and a drag of 6.2 N on a meter. That is small for each meter, and the length is 41 times the spacecraft's. It comes to 61 kN, which is 0.70 of the drag under the spacecraft (0.76 at 15.8 km/s). The ladder's drag at the release is then 148 kN in all, 1.07% of the thrust, before the strands' own eddy currents in item 5. Round 42 had 93 kN and 0.67%. The heat is in Part C, and it matters more there.

### 2. The checks

They are in "How this round was done". The SCMaglev is item 3.

### 3. The two figures of round 42's SCMaglev check that were from memory

Round 42 checked its coil model against the measured lift and drag of the SCMaglev. Two figures in that check were from memory.

**185 mm from the magnet's middle plane to the levitation coil's: NOT FOUND as a printed figure.** No page that was opened prints it. What was found is a table in Murai and Fujiwara [2] (in Japanese; the row labels are a helper's translation): superconducting coil at the lateral position 1.49 m, the surface of its outer vessel at 1.55 m, and a lateral air gap of 0.1 m without a collector coil. The ground coil has 0.01 m of insulation and a conductor of 0.002 to 0.004 m2 that is 1.7 times as wide as it is thick. Added up, that is 60 + 100 + 10 + 17 to 24 mm, so 187 to 194 mm. The addition is mine, and it rests on a translated table, so it is UNVERIFIED. It lies within a few millimeters of round 42's 185 mm.

**1 cm2 of aluminum in the coil's conductor: found only for another machine.** An Argonne study of the Japanese system [4] uses "36 turns, Al conductor cross-section 1 cm2" for a coil like the older MLU002's. That is a scanned table whose columns do not line up, so it is UNVERIFIED too, and it is not the Yamanashi coil. For the Yamanashi line the number of turns and the conductor were NOT FOUND. Murai and others [3] give 0.015 m3 of conductor on each meter of guideway. Round 42's coil, 24 cm2 of conductor around two loops of 0.35 m by 0.34 m every 0.45 m, is 0.0147 m3 on a meter by my arithmetic. So the conductor's total section in round 42's check agrees with a published figure, and its split into turns does not matter to the check.

**The check again, with what was found.** The magnets (700 kA, 1.07 m by 0.5 m, a pole every 1.35 m) and the coil pitch (0.45 m) are confirmed on opened pages [2][3]. Round 42's check stands as it was: 134 to 246 kN of lift for a bogie at 25 to 48 mm against 130 to 225 kN measured [27]. Its own spread says how much the unconfirmed distance matters: at 48 mm the model gives 365, 246 and 203 kN for 155, 185 and 200 mm. With the 187 to 194 mm of the addition above it would give about 220 to 240 kN, read between those three figures, around the measured 225 kN. So the SCMaglev check is good to about a tenth, and it cannot be made better than that from what I could open. It was never the proof for 30 km/s anyway. This round's second method is the better check on the force, and the Inductrack comparison is the better check on the second method.

### 4. Against round 42, in one table

At 30 km/s, both walls, kN on each meter under the spacecraft's magnets. "Filled": the current fills each conductor, as round 42 takes it. "Solid bars": each rail a solid square bar of 22 mm and each rung a solid bar of 7 mm, cut into pieces so that the current finds its own place.

| Offset from the middle line | Round 42 | This round, filled | This round, solid bars | Rail kA, round 42 | Filled | Solid bars |
|---|---|---|---|---|---|---|
| 25 mm | 2,049 | 2,049 | 2,772 | 120 | 120 | 170 |
| 50 mm | 3,532 | 3,534 | 4,776 | 231 | 231 | 328 |
| 75 mm | 4,023 | 4,024 | 5,437 | 326 | 326 | 463 |
| 100 mm | 3,385 | 3,386 | 4,578 | 397 | 398 | 565 |
| 125 mm | 1,860 | 1,860 | 2,524 | 441 | 441 | 626 |

| | Round 42 | This round, filled |
|---|---|---|
| Offset at the release | 44.7 mm | 43.3 mm |
| The most the ladders push | 4,023 kN/m at 75 mm | 4,024 kN/m at 75 mm |
| Margin | 1.25 | 1.25 |
| Drag at the release, under the spacecraft | 388 N/m | 365 N/m |
| Rail and rung current (root mean square) | 209 kA and 12.7 kA | 202 kA and 12.2 kA |

**With the current filling the conductors, round 42's force stands to a part in a thousand.** The solid bars push harder, because the current moves to the bar's skin and the cell's inductance falls. What they cost is in item 5.

**Does the force hold to 30 km/s, and why.** Yes. A cell's current dies away in 14.8 ms, which is its inductance over its resistance. A pole of the magnets passes in 0.067 ms at 30 km/s. So a cell has no time to lose its current between one pole and the next. It carries the current that keeps the magnets' changing flux out of it, whatever the speed. The push then depends on where the magnets are and not on how fast they go. The product of the wave's frequency and the cell's time is 697 at 30 km/s and 2.3 at 100 m/s. The push is within 1% of its full value from about 430 m/s up.

### 5. The conductors as they can be built

This is where the ladder of round 42 breaks, and where it has to change.

Round 42 took "strips thin enough for the current to fill them". At 30 km/s the magnets' field at a rail alternates at 7.5 kHz with 4.9 T at its peak. That is a very strong alternating field. Any piece of metal more than a fraction of a millimeter across carries eddy currents of its own in it, with or without a load. One pass of the spacecraft at 30 km/s, both walls (SIM):

| Rails and rungs | Push, kN/m | Drag, N/m | Drag over thrust | Mean warming | Hottest piece | Drag with no load |
|---|---|---|---|---|---|---|
| Filled (round 42) | 3,294 | 387 | 0.7% | 13 K | 13 K | 0 |
| Solid bars, cut 4 x 4 | 4,406 | 3,543 | 6.1% | 117 K | 1,186 K | 2,342 N/m |
| Solid bars, cut 6 x 6 | 4,449 | 5,295 | 9.2% | 174 K | 3,327 K | 3,429 N/m |
| Solid bars, cut 8 x 8 | 4,467 | 6,655 | 11.5% | 219 K | 6,434 K | 4,382 N/m |
| 5 strips, 1 mm by 100 mm, flat to the wall | 3,638 | 32,365 | 56% | 1,066 K | 23,223 K | 32,576 N/m |
| 20 strips, 1 mm by 25 mm, edge on to the wall | 4,546 | 8,854 | 15% | 291 K | 7,923 K | 4,465 N/m |

The solid bars' drag is still rising with the number of pieces. The skin there is 1 mm deep and the pieces are 3 to 6 mm, so those figures are too low, not too high. The temperatures are what the formula gives if the metal stayed whole, to show the size. None of these conductors survives one pass.

**Why strips do not work.** Strips laid side by side do not share the current. It crowds to their edges, and the field drives eddy currents across their faces. A design note from the power electronics field says the same of transformer windings: dividing a thick strip into thin ones joined at their ends "doesn't work", because the strips lie in different places in the field and currents circulate between them [10].

**What does work: a transposed cable of fine insulated strands (Litz wire).** The conductor has to be fine in both directions across its length, and its strands have to change places along it, so that each links the same flux and carries its share. Then the current fills the cable, which is round 42's case. What is left is the eddy heat inside each strand (FORMULA L4):

| Strand | Adds to the drag, N/m | A rail warms, each pass | Strands in one rail |
|---|---|---|---|
| 1.0 mm | 11,730 | 445 K | 637 |
| 0.5 mm | 2,933 | 111 K | 2,546 |
| 0.2 mm | 469 | 18 K | 15,915 |
| 0.1 mm | 117 | 4.4 K | 63,662 |
| 0.05 mm | 29 | 1.1 K | 254,648 |

With strands of 0.1 mm the ladder is round 42's again, with about 30% more drag under the spacecraft. The strand formula used is for a flat piece of that width, which is on the cautious side for a round strand.

**What that asks.**

- A rail is a cable of about 64,000 strands of 0.1 mm. A maker's table lists that strand size for 50 to 100 kHz and goes down to 0.03 mm [15], so the strand is ordinary. A cable of that many strands is large for the trade.
- The strands have to change places within a length that is short beside the pole pitch of 2 m. Otherwise the field along the track is not the same for every strand, and currents circulate between them. The lay was not sized.
- A cable of such strands is about half metal [ASSUMED; a maker's figure for the metal's share was NOT FOUND]. So a rail of 500 mm2 of aluminum is a cable of about 1,000 mm2, taken here as 20 mm by 50 mm.
- **Litz wire of aluminum: NOT FOUND on an opened page.** Search results name two makers that offer it, and neither page could be opened. The trade's tables are for copper. If the ladder had to be copper, its mass and its heat would have to be worked again. That was not done.

**How a rung meets a rail.** Every strand of the rung has to reach the rail's strands. Where strands are pressed or welded into one solid lug, the lug is a solid piece in the alternating field again. A lug 7 mm across heats as the 7 mm solid rung of the table does. The joint has to be a thin tab that lies along the field, a few tenths of a millimeter across it, or it has to sit where the field is small. There are 80 such joints on each meter of each rail. **This joint is NOT DESIGNED here. It is the first thing a test would have to show.**

### 6. Joints in the rails

FORMULA; not in the run, which takes the ladder as the same all along. A rail carries about 200 kA along the track under each pole, and a rung 12.7 kA. Where a rail is cut, that current cannot cross. It turns into the last rung before the cut, which then carries 16 times what it is sized for, and the cell across the cut is lost to the push. So a rail is never simply cut. At an expansion joint or a section's end the two rail ends are tied by a flexible length of the same cable, of the rail's full section, which lets the wall move and carries the whole current. The magnets see one cell that is a little longer there. A length of ladder that is open altogether is in Part E.

## Part C. Heat: the hottest place, not the mean

Log: `partC_heat.txt`. SIM for the load's heat, FORMULA L4 for the strands, L7 for the cooling. The conductors are cables of 0.1 mm strands. Aluminum at 900 J/kg/K (the repository's figure; 896 for the alloy 6061-T6 [13]) and 2.82 x 10^-8 ohm m (2.8264 for conductor grade at 20 C [25]).

### 1. One pass at the release, and a launch

Round 42 counted the 240 m of magnets under the spacecraft. The rest of the sled counts as well. Its rail current is 26 kA against 202 kA, and it takes 41 times as long to pass.

| | Under the spacecraft: load's heat | strands' eddy | Under the rest of the sled: load's heat | strands' eddy | A pass | A launch |
|---|---|---|---|---|---|---|
| A rail | 15.2 K | 4.4 K | 10.2 K | 2.1 K | 31.9 K | 100 K |
| A rung | 5.4 K | 2.7 K | 4.7 K | 1.5 K | 14.3 K | 46 K |

"A launch" adds up the passes at one place with no cooling between them: the load's heat as round 42 adds it, 2.89 times the last pass, and the strands' eddy heat, which goes with the speed, 4.09 times. Round 42 had 13 K for a pass, as the mean over all the metal and for the spacecraft's magnets alone.

**The hottest places are the joints, and they are not in that table.** A solid piece of metal in the rails' field heats by itself in one pass: 18 K for a piece 0.2 mm across the field, 111 K for 0.5 mm, 445 K for 1 mm, 1,779 K for 2 mm (FORMULA L4). This is why the joint of Part B has to be a thin tab along the field.

### 2. Seven launches a day

A launch leaves 341 kJ on each meter of ring from the load (round 42's 201 kJ, and 0.70 as much again for the rest of the sled) and 171 kJ from the strands' eddy currents: 512 kJ. Seven a day are 3.6 MJ on each meter, 41.5 W as a mean.

The two walls show 2.2 m2 on each meter. With an emittance of 0.85 (black anodize 0.82 to 0.88 and paints 0.90 to 0.92 [11], carbon laminate 0.80 to 0.84 [26]) and surroundings at 300 K [ASSUMED], the walls settle 3.6 K above their surroundings as a mean. The metal and the wall together are 36 kg on a meter. One launch's heat spread through them is 16 K, and it leaves by radiation with a halving time of 0.5 hours. The launches are 3.4 hours apart. So the ladder starts each launch near its surroundings' temperature, and its mean runs about 16 K above them just after a launch.

**The rail at the end of a launch.** If none of its heat has left it during the launch, a rail peaks 100 K above that: 416 K, 143 C. Against what resins stand (glass transition, looked up): a film adhesive 108 C dry [8]; a 120 C cure laminate resin 146 C dry and 131 C wet [18]; a 180 C cure resin 200 C dry and 154 C wet, made for use up to 121 C [17]. **So the resin beside a rail is at or past its limit at the end of a launch. Round 42's rails are too light once the rest of the sled is counted.** What lowers it:

| Change | A rail warms in a pass | In a launch | It ends at | Magnets under the spacecraft |
|---|---|---|---|---|
| As round 42 has it | 32 K | 100 K | 143 C | 683 kg/m, 9.3 T |
| Rails of twice the section, 1,000 mm2 (SIM) | 13 K | 46 K | 88 C | 777 kg/m, 9.7 T |
| Rails of three times the section, 1,500 mm2 (SIM) | 10 K | 36 K | 79 C | 863 kg/m, 10.1 T |
| Magnets along the rest of the sled 1.5 times as strong (FORMULA) | | 94 K | 137 C | |

The rows for heavier rails are runs of round 42's own sizing with the rail changed. The load's heat in a rail goes as one over the square of its section. The strands' eddy heat does not change with the section. A thicker rail also stands the magnets further off, so they come out stronger. With rails of twice the section the rungs are as hot as the rails: 14 K in a pass and 46 K in a launch. **So the rails are made twice as heavy, and Part G carries that.** Walls that run colder than room temperature would give the same room. What temperature a wall on the outside of the casing settles at was not worked out.

### 3. The low-speed end

Below the orbital velocity the ladders carry the weight, and their heat for a pass rises as the speed falls. The hottest metal after the sled has passed once at a steady speed (SIM):

| Speed | Offset | Rail, under the spacecraft alone | Rail, whole sled | Rung, whole sled | Drag, whole sled |
|---|---|---|---|---|---|
| 20 m/s | 11.7 mm | 357 K | 605 K | 492 K | 4,135 kN |
| 30 m/s | 6.8 mm | 139 K | 238 K | 160 K | 1,542 kN |
| 50 m/s | 4.1 mm | 51 K | 88 K | 47 K | 540 kN |
| 80 m/s | 3.1 mm | 24 K | 42 K | 19 K | 251 kN |
| 100 m/s | 2.9 mm | 18 K | 31 K | 14 K | 184 kN |
| 120 m/s | 2.7 mm | 14 K | 25 K | 11 K | 146 kN |
| 150 m/s | 2.6 mm | 11 K | 19 K | 8 K | 112 kN |
| 200 m/s | 2.5 mm | 8 K | 14 K | 6 K | 81 kN |
| 300 m/s | 2.5 mm | 5 K | 9 K | 4 K | 52 kN |

**With the whole sled counted, the hottest metal stays under 20 K a pass from 145 m/s and under 50 K from 75 m/s.** Round 42 took 20 K for the mean under the spacecraft and let the sled down at 100 m/s. Round 44 hands over between 80 and 120 m/s. At 100 m/s a rail takes 31 K in the pass. With rails of twice the section the rail's figure is about a quarter of that [FORMULA], and the rungs are then the hottest: 14 K at 100 m/s and 19 K at 80 m/s. So the hand-over speed of round 44 can stay where it is if the rails are doubled, and should be about 150 m/s if they are not. With the sled held on the middle line until the hand-over, the ladders carry nothing below it and make no heat there.

### 4. How much the ladder lengthens

Aluminum lengthens by 23.6 millionths for each kelvin. That figure is for the alloy 6061-T6 [13]; for pure aluminum a figure on an opened page was NOT FOUND. A rail that ends a launch 100 K warmer than the wall wants to be 2.4 mm longer on each meter: 59 mm on a 25 m length. With rails of twice the section it is 46 K and 1.1 mm on a meter. The glass wall's own expansion along the track was NOT FOUND to a usable figure.

The rails are held along their whole length by the wall, so they do not slide in it. The difference shows as a push along the cable. A solid aluminum bar held so would press with 165 MPa (modulus 70 GPa [12]) against a yield of 172 MPa for 6101-T6 [7], which is no margin at all. A cable of strands is softer along its length than solid metal and presses less. By how much is NOT KNOWN. This comes and goes with every launch, seven times a day. It is one more reason for the heavier rails, and one more thing for the test of the cable in its seat. What it asks of the joints of Part B item 6 is small: the tie there takes up the wall's movement, not the rail's.

## Part D. Everything else that conducts or is cold

Log: `partD_other_conductors.txt`. FORMULA L6 on the magnets' field, with looked-up conductivities.

### 1. Currents outside the ladder

**The wall cannot be carbon fiber.** The magnets on a wall's two faces send their field straight through it: 4.6 T (root mean square along a pole) at the rails' height, and nothing on the middle line. At 30 km/s that field alternates at 7.5 kHz. A wall that conducts is then a sheet under a moving magnet, and it brakes.

| The wall | Drag, N/m | Over the thrust | It warms in one pass |
|---|---|---|---|
| Carbon fiber, plies both ways | 7,817,000 | 135 times | 159,000 K |
| Carbon fiber, every fiber along the height | 10,300 | 18% | 210 K |
| Glass fiber | 0 | 0 | 0 |

The conductivity of a one-way carbon laminate was looked up: 30,000 S/m along the fibers, 3.5 S/m across them in the sheet, 0.8 S/m through it [6]. With every fiber one way, the eddy currents have to cross from fiber to fiber, so the figure across the fibers is used. The huge figures are what the formula gives for a wall that stayed whole; they mean the wall is destroyed. Even the best carbon wall takes 18% of the thrust and warms 210 K in a pass. Glass fiber does not conduct. So the wall is glass, and Part A sizes it in glass. The volume resistivity of glass and epoxy was NOT FOUND as a figure; that it is an insulator is taken as known.

**The casing's deck under the magnets.** The magnets' lower edge is 0.17 m above the deck. The field there is 0.445 T at the most (root mean square). A thick aluminum deck at 30 km/s brakes with about 400 N on each meter for the two walls, 0.69% of the thrust. That is as much again as the ladders' own drag under the spacecraft. It is small only because the split magnets' field dies out quickly below them. A steel deck was NOT WORKED OUT. The deck under the walls is best not metal for about half a meter each side. The same under the rest of the sled, with its weaker magnets, was not worked out.

**The sled's own metal** (cryostat walls, formers). The pattern of currents in the ladder travels with the magnets. On the sled it is a steady field, and it drives nothing. What is left is the ripple from the rungs, one every 25 mm. It falls off as exp(-2 pi x 104 mm / 25 mm), which is 5 x 10^-12 of the field. Nothing. This is the gain of the ladder over the SCMaglev's separate coils, and it holds.

### 2. The sled's magnets

The ladder's currents put a field back on the windings. A rail carries 295 kA at its peak, 85 mm from the nearest tape, which is 0.70 T at the most. The other rail's current is opposite and takes some of that off. The field is steady on the sled, so it makes no heat in the windings at 20 K. It does add to the field the tape works in: 9.3 T becomes 10.0 T at the worst. Tape A then carries 928 A where it carried 1,012 A, 8% less. The windings were sized at half of their limit, so they stay inside it through the release.

A winding that goes normal at the release is in Part E.

### 3. The motor next door

Round 43 Part D's estimates, not run again. The bearing's magnets alternate every 2 m and the stator's coils are 6 m long. So one pole's flux is left over in each stator coil and alternates at 7.5 kHz: about 22 kV in a coil with the bearing's wall 3 m away, and 1.0 kV at 5 m. The walls belong several meters from the stators, or the bearing's pole pitch is made 1.5 or 3 m. The stator's own field at the bearing's magnets travels with them, so it is steady on the sled, and it is small beside their 9 T. A field calculation of the two together was NOT DONE.

### 4. The voltage

3.2 kV stands between a rung's middle and the rails at the release (round 42). The ring is at 700 km. Round 42 wrote 250 km there, which was wrong. At 700 km the plasma has 2 x 10^11 electrons in a cubic meter at 3,000 K, and a bare conductor at 1,500 V collects 2.7 mA on each square meter [21]. At 3 kV that is of the order of 18 W on a square meter of bare metal, which is nothing as power.

The harm is arcing. The same handbook says that surfaces more negative than about 100 V against their surroundings arc in that plasma, and that no bare array has stood more than 300 V [21]. The remedy it gives, and NASA's standard with it [22], is to cover every conductor. A cable of insulated strands potted into a glass wall is covered. Its joints and its ties at the expansion joints have to be covered too, with no trapped gas. Hydrogen vented near them (Part F) breaks down at 273 V at the least, at 1.15 torr cm [23]. So vented gas must not reach a bare joint.

## Part E. The sled on the ladders, run in time

Log: `partE_sled_in_time.txt`. SIM (L8).

**What is in the run.** The spacecraft and the sled's frame are one stiff body, 25,355 kg on each meter, 240 m long. It moves toward and away from the walls' middle line, and it tips. Under it are 8 carriers of magnets, 683 kg on each meter. Each carrier rides on the ladders' own push-back curve, from this round's method, out to 300 mm:

| Offset from the middle line, mm | 0 | 25 | 50 | 75 | 100 | 125 | 150 | 175 | 200 | 250 | 300 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Push back, kN/m | 0 | 2,051 | 3,536 | 4,027 | 3,388 | 1,860 | -34 | -1,712 | -2,757 | -2,785 | -1,449 |

The push is greatest at 75 mm. Beyond that it falls, and beyond 150 mm it pushes the wrong way. A carrier that passes 75 mm under a steady load is on its way out. Each carrier is tied to the frame by a spring as stiff as the ladders and by a damper (round 43 Part C's sizes). The walls are not straight: their middle line waves [ASSUMED sizes, as in rounds 43 and 44]. The load is the launch's own.

### 1. The whole launch, from the hand-over to the release

From 120 m/s to 30 km/s, with eight waves of 1 mm each in the walls, from 300 m to 1,000 km long. **Every carrier stayed inside the peak all the way.** The largest offset of any carrier was 46.7 mm, at the release.

| Time, min | Speed, m/s | Mean offset, mm | Largest offset, mm |
|---|---|---|---|
| 0.2 | 120 | -1.1 | 1.8 |
| 14.8 | 6,872 | 0.2 | 0.7 |
| 29.4 | 10,874 | 1.8 | 3.1 |
| 58.5 | 16,134 | 9.9 | 11.1 |
| 102.2 | 21,761 | 18.0 | 18.8 |
| 145.9 | 26,203 | 31.3 | 32.4 |
| 175.1 | 28,786 | 38.5 | 39.6 |
| 189.7 | 29,997 | 41.5 | 42.3 |

(The speed against time is the book's design launch, 189.7 minutes. The ladders' sled is lighter and reaches the release in 166.2 minutes. The load at each speed is the same.)

### 2. The passage through the orbital velocity

The load passes through nothing there, and with it the ladders' current. **Toward and away from the casing the ladders do not lose their hold.** Their push goes with the offset whatever the load: 86 MN/m for each meter near the middle line. They are a spring whose force is zero when the magnets are on the middle line, and they stay that spring at any load, including none. The magnets cross the middle line from the Earth's side to the outer side. Within 300 m/s of the orbital velocity the largest offset in the run was 2.4 mm.

The brief has the ladders with "no stiffness" there. That is true only across the wall, between its two faces (item 5).

### 3 and 4. The margin in motion, and faults

At the release (30 km/s, 12.6 g), 10 seconds each. The largest offset of any carrier, to set beside the 75 mm where the push is greatest. "LOST": a carrier went past the peak and out.

| Case | Margin 1.25 | Margin 1.5 | Margin 2.0 |
|---|---|---|---|
| Still walls, steady load | 43.4 mm | 34.1 mm | 24.5 mm |
| Walls waving 3 mm at the bounce's own length | 48.2 mm | 36.4 mm | 25.7 mm |
| The same, no dampers | LOST at 1.14 s | 50.5 mm | 30.0 mm |
| Walls waving 3 mm, 1 km long | 46.5 mm | 37.2 mm | 27.5 mm |
| The load swinging 3% at the bounce's own frequency | 49.4 mm | 37.0 mm | 26.0 mm |
| The load swinging 10% | 76.3 mm, past the peak | 44.1 mm | 29.5 mm |
| Walls waving 3 mm and the load swinging 10% | LOST at 0.79 s | 46.8 mm | 30.8 mm |
| A fifth of the magnets lost at the release | LOST at 2.15 s | 52.2 mm | 33.9 mm |
| A tenth of the magnets lost | 55.6 mm | 41.0 mm | 28.5 mm |
| 25 m of ladder open | 44.6 mm | 35.4 mm | 25.7 mm |
| 100 m of ladder open | 50.8 mm | 41.6 mm | 31.9 mm |
| 1 km of ladder open | LOST at 2.05 s | LOST at 2.05 s | LOST at 2.05 s |
| The walls out of line by 10 mm | 48.1 mm | 37.8 mm | 27.2 mm |
| The walls out of line by 30 mm | 59.7 mm | 45.8 mm | 32.7 mm |

**A margin of 1.25 is not enough.** It holds the launch, walls that wave by 3 mm, a load that swings by 3%, a wall out of line by 30 mm and 100 m of open ladder. It does not hold a load that swings by 10%, and it does not hold the loss of a fifth of the magnets. Round 42 said that 1.25 "covers a fifth of the magnets". Standing still it does, exactly, with nothing in hand: four fifths of 1.25 is 1.0. In motion the sled passes the peak and is lost in 2 seconds. It also needs its dampers.

**A margin of 1.5 holds every case but one.** The one is a kilometer of open ladder, which no margin holds: for 1/30 of a second the whole spacecraft has nothing under it at 12.6 g, and it is 68 mm further out when the ladder comes back. So a ladder must never be open over more than about 100 m. That is a rule for how the walls are built and inspected, not a margin.

### What a larger margin costs

Paul, 18:05: "Will increasing the magnetic field increase the margin?" **Yes.** The push goes as the square of the magnets' current. Round 42's own sizing with the margin changed, round 42's rails; the launches are SIM:

| Tape, margin | MA-turns in a winding | Field in the winding | Tape under the spacecraft | Magnets, kg/m under the spacecraft | Loaded sled | Launch | Offset at the release | Rail current | Drag under the spacecraft | Mean warming, a pass |
|---|---|---|---|---|---|---|---|---|---|---|
| Tape A at 20 K, 1.25 | 1.05 | 9.3 T | 8,353 km | 683 | 8,980 t | 166.2 min | 44.7 mm | 209 kA | 388 N/m | 12.8 K |
| Tape A, 1.5 | 1.25 | 10.3 T | 11,091 km | 907 | 9,034 t | 167.2 min | 35.4 mm | 185 kA | 304 N/m | 10.0 K |
| Tape A, 2.0 | 1.95 | 14.5 T | 25,141 km | 2,056 | 9,310 t | 172.3 min | 25.7 mm | 157 kA | 214 N/m | 7.0 K |
| Tape B at 20 K, 1.25 | 0.89 | 10.2 T | 3,913 km | 320 | 8,893 t | 164.6 min | 46.3 mm | 208 kA | 393 N/m | 13.0 K |
| Tape B, 1.5 | 1.02 | 10.7 T | 4,814 km | 394 | 8,911 t | 164.9 min | 36.8 mm | 186 kA | 311 N/m | 10.2 K |
| Tape B, 2.0 | 1.27 | 11.9 T | 6,974 km | 570 | 8,953 t | 165.7 min | 24.8 mm | 149 kA | 199 N/m | 6.5 K |

So a margin of 1.5 costs 224 kg more magnets on each meter under the spacecraft with tape A, a field of 10.3 T, 54 t on the sled and one minute of launch. With tape B it costs 74 kg. A margin of 2.0 with tape A is three times the magnets and 14.5 T, because tape A carries little at that field. Tape B makes it cheap.

**The hand reasoning in the brief is right.** With stronger magnets the ladder carries less current for the same load: 185 kA in place of 209 kA at a margin of 1.5. Its drag falls from 388 to 304 N/m and its warming from 12.8 to 10.0 K. A larger margin helps the ladder twice.

**The other ways to more push** (round 42 Part D's layouts, at its margin of 1.25; magnets on each meter under the spacecraft, track on each meter of ring):

| Layout | Magnets | Field | Ladders | Walls (round 42's carbon) |
|---|---|---|---|---|
| 2 walls, magnets 0.5 m high (carried) | 683 kg | 9.3 T | 8.1 kg | 13.1 kg |
| 2 walls, magnets 0.8 m high | 426 kg | 7.5 T | 9.7 kg | 16.5 kg |
| 4 walls, magnets 0.5 m high | 660 kg | 7.2 T | 16.2 kg | 13.1 kg |

Taller magnets or more walls lower the field for the same push, at more metal on the ring. Less room does the same and leaves less room. Taller magnets are the cheapest of these: 0.8 m in place of 0.5 m gives the same push with 7.5 T, which leaves tape A the room for a margin of 1.5 without going past 10 T. That combination was not sized here, and a taller wall buckles more easily (Part A).

### 5. Across the track, between the two faces of a wall

The currents in the ladder push the magnets on each face away from the wall. So the sled is held to the middle between the faces by a push that goes with the square of the ladders' current. Round 42's figures for that hold, for each meter: 0.07 MN/m at 100 m/s, 0.04 at 3 km/s, nothing at 6.9 km/s, 0.06 at 10 km/s, 0.89 at 15.8 km/s, 19.2 at 30 km/s.

**At the orbital velocity the current is nothing and so is this hold.** The magnets then have 50 mm of room on each side and nothing from the ladders pushing them either way. What holds the sled there is the motors in the walls of the track, by control or by running both past 90 degrees (round 43 Parts W and D: up to 2.6 kN on each meter of sled for a tenth of the thrust, or 5.4 kN/m for each meter with no control). The sled is within 300 m/s of the orbital velocity for about 100 seconds.

**Stops.** There is nothing that a magnet's cryostat can touch at 7 km/s and live. The stop is the room itself, 50 mm, and the motors' hold. This was NOT RUN in time. It is the weakest part of what the ladders do, and round 43's centering by the motors is what it stands on.

## Part F. The sled's cold

Tool: `tools/round45_cold_and_heaviest.py`, parts F1 to F6. Logs: `runs/round45_logs/partF1_two_cryogens.txt`, `partF2_hydrogen_and_changeover.txt`, `partF3_venting.txt`, `partF4_bladder.txt`, `partF5_supply.txt`, `partF6_fed_floor.txt`, each with its json. Looked-up figures: `runs/round45_logs/lookup_cold.md` and `lookup_materials.md`. Formulas V1 to V8 are in `docs/round45_derivations_2026-12.md`.

This part uses round 42's design as it was: 683 kg of magnets on each meter under the spacecraft, a margin of 1.25, 21 kg of track. The magnets of Part G (1,068 kg on each meter at a margin of 1.5) are 92 t more cold mass on 374 t, so a cool-down from nitrogen takes about a quarter more hydrogen. The heat leak hardly changes, because most of it comes through the cryostat walls along the rest of the sled. That was not run again.

**The plain answer.** The hydrogen for a launch is small, and Paul is right that it can be let go. An extreme launch boils 0.93 t of it if the magnets have no shield, and 44 kg if they sit behind a shield cooled with nitrogen. The same windings do work on nitrogen, but weakly. They carry a fifth to a third of their hydrogen current, and the ladders' push goes as the square of that, so it is 4 to 10% of the push on hydrogen. With nitrogen pumped down to 65 K that is still enough, by the push alone, for a 5,000 t spacecraft to the Moon and to Mars on the slow path, and for 4,800 t on the fast path to Mars. It is not enough at the crewed limit (1,900 t) or beyond. Two things stand in the way of nitrogen that the push does not show. The first is the ladder's heat at low speed: weak magnets need three to five times the current in the ladder to carry the same weight, and that is ten to twenty times the heat. The second is the change from one cryogen to the other: cooling the windings from 70 K down to 20 K takes 2.1 to 3.4 t of hydrogen, more than the extreme launch itself. So a sled that is ever to run on hydrogen is better left on hydrogen, behind a nitrogen shield. Venting does no harm if the vents are spread along the sled. A bladder for the gas is a tube 0.3 to 1.2 m across.

### What is where

**On the sled.** Round 42's magnets, built for tape A at 20 K. Under the spacecraft: split windings of 1.05 MA-turns on both faces of each wall, 2,081 tapes in a winding at 506 A each, 9.3 T at the most in the winding, 683 kg on each meter of sled. Along the other 9,760 m: windings of 0.089 MA-turns, 79 tapes at 1,127 A, 3.0 T, 27 kg on each meter. Each winding is in its own cryostat. The cryogen is in the cryostats and in a tank on the sled.

**On the casing.** The two walls with an aluminum ladder in each (21 kg on each meter of ring in round 42, 48 kg with this round's changes). They are warm. Nothing on the casing is cooled for the sled's bearing.

**What pushes on what.** The magnets ride a little off the ladder's middle line, and the currents that this drives in the ladder push them back. The push goes as the square of the magnets' current. A magnet that carries less current is pushed back less at the same offset. To carry the same load it rides farther off the middle line, and the ladder then carries more current for each newton.

### 1. One set of magnets, two cryogens

FORMULA V1 on round 42's design and round 44's tape data. The launches are SIM.

**The tape.** Tape A, amperes for 12 mm at its limit. Half of it is used, as in round 42.

| Tape A at | 0.5 T | 1 T | 2 T | 3 T | 5 T | 9.3 T |
|---|---|---|---|---|---|---|
| 20 K (hydrogen) | 5,636 | 4,055 | 2,808 | 2,229 | 1,639 | 1,015 |
| 65 K (nitrogen pumped down) | 1,045 | 706 | 437 | 301 | 157 | 51 |
| 70 K (nitrogen) | 770 | 509 | 302 | 196 | 89 | 21 |
| 77 K (nitrogen boiling at one atmosphere) | 525 | 347 | 206 | 134 | 61 | 14 |

The 20 K row is published. The other three rows are round 44's `tape_a()`. It takes tape A to fall with temperature as the repository's 2019 sample was measured to fall between 30 and 70 K, and in a straight line from 70 K to 92 K [ASSUMED]. No measurement of tape A itself at 65 to 77 K is in the repository.

**The current the same windings carry.** A winding with no iron makes a field in itself that goes with its current. So at a lower current the tape lies in a lower field and can carry more than its 9.3 T figure. The current settles where the tape is at half of its limit at its own field (V1).

| Cryogen | Under the craft: share of the built current | Amperes in a tape | Field in the winding | Ampere-turns | Ladders' largest push, both walls | Along the rest: share | Largest push |
|---|---|---|---|---|---|---|---|
| Hydrogen, 20 K | 1.00 | 506 A | 9.3 T | 1.05 MA | 4,023 kN/m | 1.00 | 59.1 kN/m |
| Nitrogen pumped down, 65 K | 0.311 | 157 A | 2.9 T | 0.33 MA | 389 kN/m | 0.323 | 6.2 kN/m |
| Nitrogen, 70 K | 0.257 | 130 A | 2.4 T | 0.27 MA | 266 kN/m | 0.265 | 4.2 kN/m |
| Nitrogen boiling at one atmosphere, 77 K | 0.209 | 106 A | 1.9 T | 0.22 MA | 176 kN/m | 0.209 | 2.6 kN/m |

The loads to set beside these: under the 5,000 t spacecraft, 3,219 kN on each meter at the 30 km/s release and 206 kN on each meter of weight at rest. Along the rest of the sled, 47.3 and 3.03 kN on each meter.

So round 42's "no magnet closes at 70 K" stands for the full load. What is new is that the hydrogen windings, filled with nitrogen, still push with 176 to 389 kN on each meter. That is the weight of the design spacecraft, and little more.

**The heaviest spacecraft at each release speed** (tonnes on the 200 m zone, FORMULA V9, the ladders keeping round 42's margin of 1.25).

| Cryogen | 10.5 km/s (0.94 g) | 12 km/s (1.45 g) | 15.8 km/s (3.02 g) | 20 km/s (5.25 g) | 25 km/s (8.57 g) | 30 km/s (12.6 g) | By the weight, from 120 m/s | The rest of the sled holds to |
|---|---|---|---|---|---|---|---|---|
| Hydrogen, 20 K | 69,800 | 45,200 | 21,500 | 12,290 | 7,450 | 5,000 | 72,800 | 30 km/s |
| Nitrogen, 65 K | 6,570 | 4,180 | 1,890 | 1,000 | 530 | 300 | 6,860 | 11.6 km/s |
| Nitrogen, 70 K | 4,420 | 2,790 | 1,230 | 620 | 300 | 140 | 4,610 | Does not hold the sled's own weight with 1.25 in hand |
| Nitrogen, 77 K | 2,850 | 1,780 | 740 | 340 | 130 | 20 | 2,990 | The same |

Speeds are over the casing. "By the weight" is the spacecraft whose weight the ladders push back at 120 m/s, the speed at which round 44 has them take the weight over from the fed floor. "The rest of the sled holds to" is the release speed up to which the light magnets along the other 9,760 m hold the sled's own 355 kg on a meter.

**The fastest release for 5,000 t.** On nitrogen at 65 K the ladders push back 5,000 t up to 11.4 km/s over the casing (1.22 g outward), which is 11.9 km/s in space (FORMULA V9). At 70 K and at 77 K the weight of 5,000 t at 120 m/s is already more than the ladders push back with 1.25 in hand.

**Against the book's range of missions** (Table 10.1, `Vol_III_Ch10.md` lines 62 to 69; velocities in space, the sled's speed over the casing is 0.516 km/s less). The heaviest spacecraft by the push, in tonnes. A star means that the weight is the limit and not the pull at the release.

| Mission | Release | Felt at release | Hydrogen, 20 K | Nitrogen, 65 K | Nitrogen, 70 K | Nitrogen, 77 K |
|---|---|---|---|---|---|---|
| Transfer to geosynchronous orbit | 9.8 km/s | 0.57 g | 72,800* | 6,860* | 4,610* | 2,990* |
| Transfer to the Moon | 10.5 km/s | 0.78 g | 72,800* | 6,860* | 4,610* | 2,990* |
| Mars, minimum energy | 11.0 km/s | 0.93 g | 70,200 | 6,600 | 4,440 | 2,870 |
| Mars, fast transit | 12.0 km/s | 1.26 g | 51,800 | 4,820 | 3,220 | 2,060 |
| Crewed limit of 3 g | 16.3 km/s | 3.02 g | 21,600 | 1,900 | 1,230 | 740 |
| Cargo, 30 km/s over the casing | 30.5 km/s | 12.6 g | 5,000 | 300 | 140 | 20 |

The magnets along the rest of the sled, as built, hold at 65 K for the first four missions and not for the last two. At 70 K and 77 K they do not hold for any.

**Where the line falls, by the push.** With nitrogen pumped down to 65 K, the design spacecraft of 5,000 t goes to geosynchronous orbit, to the Moon and to Mars on the slow path. On the fast path to Mars it is 4,800 t. At the crewed limit of 3 g it is 1,900 t, and a crewed spacecraft of 5,000 t or more needs hydrogen. Every launch above about 12 km/s in space needs hydrogen for anything near the design mass. With nitrogen at 70 K the line is lower by a third, and the rest of the sled's magnets need more tape first.

**What the push does not show: the ladder's heat at low speed.** This is the finding that matters most in this item, and it is from round 42's circuit model, not from a run in time. Below the orbital velocity the ladders carry the weight. The current in the ladder for a given push goes as one over the magnets' current. So with the magnets at a quarter of their current, the ladder carries four times the current for the same weight, and takes sixteen times the heat. Round 42's rule is that a pass may warm a cell of the ladder by 20 K at the most.

Two sets of magnets heat each cell as the sled goes by: the 240 m under the spacecraft, and then the other 9,760 m of sled. The second is weak, but it is over the cell 40 times longer. At 120 m/s under the 5,000 t spacecraft on hydrogen, a cell warms by 12.2 K from the first and by 8.7 K more from the second (FORMULA, round 42's model). Rounds 42 and 44 counted the first only.

| Cryogen | The empty sled alone warms a cell at 120 m/s by | Speed from which the ladders can carry a 1,000 t spacecraft | 2,000 t | 3,000 t | 5,000 t |
|---|---|---|---|---|---|
| Hydrogen, 20 K | 9 K | 120 m/s, 0.7 km from the start | 120 m/s, 0.7 km | 120 m/s, 0.7 km | 150 m/s, 1.2 km |
| Nitrogen, 65 K | 88 K | 500 m/s, 12.7 km | 700 m/s, 24.9 km | 700 m/s, 24.9 km | 1,500 m/s, 121 km |
| Nitrogen, 70 K | 140 K | 1,000 m/s, 51 km | 1,000 m/s, 51 km | 1,500 m/s, 115 km | 2,000 m/s, 216 km |
| Nitrogen, 77 K | Not held | 4,000 m/s, 816 km | 4,000 m/s, 816 km | 4,000 m/s, 816 km | 4,000 m/s, 862 km |

The speed is the first of a coarse list (120, 150, 200, 300, 400, 500, 700, 1,000, 1,500, 2,000, 3,000, 4,000 m/s) at which the ladders hold the weight with 1.25 in hand and the whole sled's pass warms a cell by no more than 20 K. The distance is read from the launch of that spacecraft (SIM). Something else has to carry the sled up to that speed. In round 44's mixed arrangement that is the fed floor at the loading place, which reaches 880 m beyond the sled there. For nitrogen at 65 K it would have to reach 13 to 121 km.

So on nitrogen, the same windings can hold the spacecraft, and the track as round 42 sized it cannot take the heat of the first minutes. Three ways out, none of them run here: a fed floor some tens of kilometers long at the loading place; more aluminum in the ladders for the first hundred kilometers after a loading place (round 42 found half the heat for twice the section, so a quarter of the warming); or more tape in the magnets, so that nitrogen leaves them stronger.

**More tape, for nitrogen alone** (round 42's `design()` with tape A at that temperature, FORMULA).

| | Hydrogen, as built | Nitrogen, 65 K | Nitrogen, 70 K | Nitrogen, 77 K |
|---|---|---|---|---|
| Along the rest of the sled, for a release at 12 km/s over the casing | 27 kg/m | 29 kg/m | 38 kg/m | 54 kg/m |
| The same, for 15.8 km/s | 27 kg/m | 49 kg/m | 66 kg/m | 95 kg/m |
| The same, for 30 km/s | 27 kg/m | 158 kg/m | 248 kg/m | 491 kg/m |
| Under the spacecraft, 5,000 t released at 10.5 km/s | 683 kg/m (sized for 30 km/s) | 494 kg/m | 805 kg/m | 2,020 kg/m |
| The same, at 12 km/s | 683 kg/m | 860 kg/m | 2,490 kg/m | Does not close |
| The same, at 15.8 km/s | 683 kg/m | Does not close | Does not close | Does not close |

So the light magnets along the rest of the sled can be made to hold on nitrogen at little cost: 29 to 66 kg on each meter in place of 27, for every launch up to the crewed limit. The magnets under the spacecraft cannot be made for nitrogen beyond about 12 km/s. This sizing is for the push only. The heat at low speed is not in it.

**To Paul's words, "That would only be needed for the extreme launches. The other launches can run on LN2."** By the push, yes at 65 K for the Moon and Mars with spacecraft near the design mass, and no at the crewed limit. As built, no for any of them, for two reasons that can both be mended: the magnets along the rest of the sled need a little more tape, and the ladders near the loading place need more metal or a longer floor. Nitrogen has to be pumped down to 65 K to be worth it. At 77 K the push is less than half of that at 65 K.

### 2. The hydrogen for an extreme launch

FORMULA V2 and V3. The launch and braking times are SIM (round 42: 166.2 and 73.7 minutes, 240 minutes in all).

**The heat into the cold.** Round 42 took 1.25 W on each square meter of cryostat wall and struts 0.10 m long at 100 MPa, all assumed, and had 40.6 kW and 1.3 t of hydrogen. Here it is again with the figures that round 44 looked up. Insulation: 1.2 W/m2 from room temperature straight to the cold, 1.0 W/m2 from room temperature to a shield at nitrogen's temperature, and 0.05 W/m2 from that shield to the cold, as measured on the LHC [F18]. Straps of glass and epoxy at 275 MPa, sized for 1.25 times the load, 0.30 m long [ASSUMED], with their conductivity summed along their length [F19, F20]. The cryostat wall is counted as round 42 counts it: 4.1 m2 on each meter under the spacecraft and 2.1 m2 on each meter along the rest.

| | Cryostat wall | Straps | No shield: walls, to 20 K | No shield: straps | With a shield: walls, to 20 K | With a shield: straps, to 20 K | To the shield: walls | To the shield: straps |
|---|---|---|---|---|---|---|---|---|
| Under the spacecraft, 240 m | 982 m2 | 146 cm2 on each meter | 1.18 kW | 1.93 kW | 0.05 kW | 0.19 kW | 0.98 kW | 1.74 kW |
| Along the rest, 9,760 m | 20,410 m2 | 2.1 cm2 on each meter | 24.49 kW | 1.15 kW | 1.02 kW | 0.11 kW | 20.41 kW | 1.04 kW |
| The whole sled | 21,392 m2 | | 25.67 kW | 3.08 kW | 1.07 kW | 0.30 kW | 21.39 kW | 2.79 kW |

Most of the heat comes through the walls of the small cryostats along the 9,760 m, because there is so much wall. The straps under the spacecraft, which carry the whole 3,219 kN on each meter through the cold, let in less than round 42 feared: 1.9 kW with no shield.

**What a launch boils** (FORMULA V2; parahydrogen boils at 20.3 K and takes 446 kJ/kg, and its vapor takes 536 kJ/kg more on the way to 70 K [F1]; nitrogen takes 199 kJ/kg at 77.4 K [F2]).

| Arrangement of the cryostats | Heat at 20 K | Heat at the shield | Hydrogen boiled | Nitrogen boiled | Liquid on the sled |
|---|---|---|---|---|---|
| a. No shield, the vapor let go cold | 28.8 kW | none | 0.93 t | none | 13.1 m3 |
| b. No shield, the vapor warmed to 70 K by the leak on its way out | 28.8 kW | none | 0.42 t | none | 6.0 m3 |
| c. A shield cooled with nitrogen | 1.4 kW | 24.2 kW | 0.044 t | 1.75 t | 0.6 m3 and 2.2 m3 |
| d. A shield cooled by the hydrogen's own vapor | 1.4 kW | 24.2 kW | 0.65 t | none | 9.2 m3 |

Round 42 had 1.3 t for case a and 0.6 t for case b. With the looked-up insulation they are 0.93 t and 0.42 t. In case d the hydrogen is boiled to feed the shield: the winding itself boils only 44 kg, and the shield's 24 kW needs fifteen times that much vapor to carry it away.

**The heat of Parts C and D of this round adds nothing here.** The pattern of currents in the ladder travels with the magnets, so on the sled it is a steady field, and it leaves no heat in the windings or in the cryostat walls (Part D item 1). The rungs' ripple is 5 x 10^-12 of the field. The field that the ladder puts back on the tape, 0.7 T at the most, lowers the tape's limit by 8% and makes no heat. So the hydrogen figures stand as they are. The tool keeps a setting, `R45_EXTRA_20K_KW`, for any heat found later: each kilowatt at 20 K through the 240 minutes boils 32 kg of hydrogen.

**The tank.** 13 m3 for case a, against round 42's 20 m3. Under a tenth of that if the shield is on nitrogen. The sled already carries 50 t of nitrogen (`lsm_config.py`, 5 kg on each meter).

**The nitrogen launches.** With the windings in nitrogen the same cryostats let in 24.2 kW. For the heaviest spacecraft that 65 K allows, 5,000 t at the most (launch and braking are SIM):

| Mission | Spacecraft | Launch | Braking | Laps | Nitrogen boiled by the magnets |
|---|---|---|---|---|---|
| Transfer to geosynchronous orbit | 5,000 t | 20.0 min | 8.9 min | 0.14 | 0.20 t |
| Transfer to the Moon | 5,000 t | 22.4 min | 9.9 min | 0.17 | 0.22 t |
| Mars, minimum energy | 5,000 t | 24.2 min | 10.7 min | 0.20 | 0.24 t |
| Mars, fast transit | 4,818 t | 27.6 min | 12.5 min | 0.25 | 0.27 t |
| Crewed limit of 3 g | 1,897 t | 35.4 min | 21.8 min | 0.44 | 0.39 t |

The sled's motor coils use 1.3 t of nitrogen in a launch to 30 km/s on top of this (`Vol_III_Ch10.md` line 139).

**Changing from nitrogen to hydrogen and back** (FORMULA V3). The cold mass is the tape, its formers and the cold parts of the cryostats: 374 t, which is the magnets' 430 t less their warm carriers [ASSUMED all of it cold]. Its heat capacity is taken as the tape's own, from round 44's looked-up copper and stainless steel [ASSUMED for the formers].

| Change | Heat to move | Hydrogen, if only its boiling is used | Hydrogen, if the vapor's cold is used as well | Power to do it in one hour | Left to the leak alone |
|---|---|---|---|---|---|
| Cooling from 65 K to 20 K | 1.22 GJ | 2.7 t | 1.8 t | 339 kW | |
| Warming from 20 K to 65 K | 1.22 GJ | | | 339 kW of heaters | 12 hours with no shield, 10 days with one |
| Cooling from 70 K to 20 K | 1.53 GJ | 3.4 t | 2.1 t | 424 kW | |
| Warming from 20 K to 70 K | 1.53 GJ | | | 424 kW of heaters | 15 hours with no shield, 13 days with one |
| Cooling from 77 K to 20 K | 2.02 GJ | 4.5 t | 2.7 t | 560 kW | |

Four things the change asks of the windings and the cryostats.

- **Hydrogen for the cool-down.** 1.8 to 3.4 t each time, against 0.93 t or less for the launch itself. The cool-down, not the launch, is where the hydrogen goes.
- **Heaters for the warm-up,** or a wait of half a day to two weeks.
- **No nitrogen left behind.** Nitrogen freezes at 63.15 K [F2]. Any that is left in the passages when the hydrogen goes in freezes there and blocks them. So the passages are pumped out and flushed before each change, or the cryostat has two circuits, one that only ever sees nitrogen and one that only ever sees hydrogen. Going back, the windings have to be above 63 K before nitrogen is let in. Nitrogen pumped down to 65 K stands at 17.4 kPa, a sixth of an atmosphere, so its circuit runs under vacuum and must not leak air in.
- **The current.** The windings are closed on themselves. On hydrogen each tape carries 506 A, and at 70 K the same tape may carry 130 A. A winding that warmed to 70 K with its hydrogen current still in it would go normal. So the current is run down before the windings warm, and run up again after they are cold. That is leads or a flux pump on every winding, used at every change. NOT SIZED.

**My reading.** One set of magnets can run on either cryogen, but it should not be changed back and forth between launches. A sled that is kept on hydrogen behind a nitrogen shield boils 44 kg of hydrogen and 1.75 t of nitrogen in the longest launch. A sled that changes over spends 2 to 3 t of hydrogen on each change. The ring has several sleds in a day of seven launches. Some can be hydrogen sleds for every launch they make, and the others nitrogen sleds.

**To Paul's words, "The sled can be loaded with enough LH2 for the run."** Yes. 13 m3 at the most, and 0.6 m3 with the shield on nitrogen.

### 3. Losing it to space

FORMULA V4 to V6. No run of the gas's flow was made.

**Where the gas goes.** Gas that is let out of the sled has the sled's speed, and nothing holds it to the track. So it flies on as the spacecraft does at its release. Seen from the sled it falls away with the same acceleration that loads the sled's bearing.

| Sled's speed over the casing | Time in the design launch | The gas falls away at | After 1 second it is | Where it ends up |
|---|---|---|---|---|
| At rest | 0 | 0.81 g toward the Earth | 4.0 m below | Falls to the Earth |
| 3,000 m/s | 6.2 min | 0.63 g toward the Earth | 3.1 m below | Falls to the Earth |
| 6,000 m/s | 12.5 min | 0.20 g toward the Earth | 1.0 m below | Falls to the Earth |
| 6,988 m/s (the orbital velocity) | 15.1 min | nothing | level | Stays level with the ring |
| 8,000 m/s | 18.3 min | 0.23 g outward | 1.1 m outside | An orbit from 700 km out to 6,400 km, back at 700 km after 2.7 hours |
| 10,097 m/s (the escape velocity) | 26.0 min | 0.81 g outward | 4.0 m outside | Leaves the Earth for good |
| 15,800 m/s | 56.3 min | 3.02 g outward | 14.8 m outside | Leaves the Earth for good |
| 30,000 m/s | 189.7 min | 12.6 g outward | 61.8 m outside | Leaves the Earth for good |

Of the design launch's 189.7 minutes, the sled is above the escape velocity for 163.7 minutes, 86% of the time. Gas let go then never comes back. For the first 14.7 minutes, below 6,826 m/s, the gas comes down into the air (its orbit dips under 120 km [ASSUMED as the height that stops it]). For 11 minutes between the orbital and the escape velocity it is thrown onto an orbit that returns to the ring's height one orbit later, by then spread over thousands of kilometers. The braking is the same in reverse.

**Whether it reaches the track, the walls, the cryostats or the spacecraft.** Above the orbital velocity, no: gas let out on the sled's outer face, the face away from the Earth, goes outward and away from all of them. Below the orbital velocity the gas falls toward the Earth, which is toward the casing. Gas let out on the outer face then falls back past the sled and onto the track. So for the first 15 minutes of a launch, and the last minutes of the braking, the vents have to throw the gas clear to the side, or the gas has to be held in the tank until the sled is past the orbital velocity. Fifteen minutes of boiling is 58 kg of hydrogen in case a. The tank holds it with a small rise of pressure. NOT SIZED.

**The 3 kV on the rungs** (Part D4). The gas leaves at about the shield's temperature, 70 K, where hydrogen molecules move at 857 m/s as a mean (V5).

| | Flow | One vent for all of it: pressure at 1 m | At 3 m | At 10 m | Vents all along the sled: pressure at 1 m |
|---|---|---|---|---|---|
| Hydrogen, 0.93 t in 240 min | 64 g/s | 3.5 Pa | 0.38 Pa | 0.035 Pa | 0.0007 Pa |
| Nitrogen, 1.75 t in 240 min | 122 g/s | 1.8 Pa | 0.20 Pa | 0.018 Pa | 0.0004 Pa |

The gas that is there already, at about 500 km, is at 0.00000001 to 0.000007 Pa [F16]. A figure for 700 km was NOT FOUND, and it is less.

A voltage strikes a discharge in a gas only where the pressure times the distance is in a certain range. For hydrogen the lowest voltage that strikes at all is 290 V, at 1.6 Pa m [F5]. 3 kV strikes only above about 0.40 to 0.48 Pa m. That figure is bracketed and not measured at 3 kV: it lies between a measurement at 1.6 kV [F5] and a model above 40 kV [F6]. The middle of a rung is 0.125 m from a rail, and the rails are 0.25 m apart. So hydrogen at 1.6 Pa or more across 0.25 m, or 3.2 Pa or more across 0.125 m, lets the rungs' 3 kV strike.

- **One vent that takes all of the hydrogen** makes that pressure within about 1.5 m of itself. It must not be near a wall.
- **Vents spread along the sled** stay 2,300 times under it at 1 m. Hydrogen at the rungs then does not matter.
- **Nitrogen:** the lowest voltage is about 280 V at 0.8 Pa m [F7]. Where 3 kV stops striking on the low-pressure side was NOT FOUND. It is below 0.27 Pa m, which is 1.1 Pa across 0.25 m. Vents along the sled are at 0.0004 Pa, 2,900 times under that bound.

NASA's standard for high voltage in low orbit says the same in its own words: "Keep potentials of exposed conductors below the Paschen minimum for all ambient and emitted gases", and "Venting only gases with high Paschen minimum voltages" [F17]. The rungs' 3 kV is ten times the Paschen minimum of either gas. So the rule for the sled is a rule of place: no vent near a wall, and the gas spread out.

**The push on the sled** (V6). Hydrogen leaves at 1,250 m/s at the most, and 64 g/s of it pushes with 80 N. Nitrogen: 400 m/s and 49 N. The motor pushes with 13.88 MN at the release. The vents' push is nothing, whichever way they point.

**To Paul's words, "LH2 is cheap enough that it can be lost into space."** For the launch itself, yes, and it goes cleanly: 86% of it leaves the Earth. What it costs to make is in item 5.

### 4. Catching it in a bladder

FORMULA V7.

**The volume,** at one atmosphere, with looked-up densities [F1, F2].

| Gas | Mass | Kept at | Density | Volume | As a tube along the sled's 10 km |
|---|---|---|---|---|---|
| Hydrogen, case a | 0.93 t | 20.3 K, as it boils off | 1.34 kg/m3 | 690 m3 | 0.30 m across |
| | | 77 K | 0.320 kg/m3 | 2,900 m3 | 0.61 m across |
| | | 300 K | 0.082 kg/m3 | 11,300 m3 | 1.20 m across |
| Hydrogen, case c | 0.044 t | 77 K | 0.320 kg/m3 | 140 m3 | 0.13 m across |
| Nitrogen, 240 min | 1.75 t | 77.4 K, as it boils off | 4.61 kg/m3 | 380 m3 | 0.22 m across |
| | | 300 K | 1.14 kg/m3 | 1,540 m3 | 0.44 m across |

At a tenth of an atmosphere each volume is ten times larger and the tube 3.2 times wider.

**To Paul's words, "There is no air friction and the sled is at least 10 km long, so a bladder can be quite large."** Right, and it does not have to be large. All of the hydrogen of the longest launch, warmed to 300 K, fits a tube 1.2 m across along the sled.

**The bladder's mass.** For a long round bag, the skin's mass is twice the pressure times the volume, times the skin's density over its working stress (V7). A wider bag at a lower pressure needs the same skin. So the size does not set the mass. The gas's temperature does, because pressure times volume goes with it.

Skins: polyimide film (Kapton), 317 MPa at 78 K in its weaker direction and 208 MPa at 25 C, 1,420 kg/m3 [F13, F14]; and a fiber laminate made for airship hulls (Zylon), 997 N for each centimeter of width at 157 g/m2 [F15]. Each works at a quarter of its strength [ASSUMED]. A film strength at 20 K was NOT FOUND.

| Gas | Kept at | Skin of Kapton | Skin of fiber laminate |
|---|---|---|---|
| Hydrogen, 0.93 t | 20.3 K | 2.8 t | 1.0 t |
| | 77 K | 10.6 t | 3.7 t |
| | 300 K | 62.7 t | 14.5 t |
| Hydrogen, 0.044 t | 77 K | 0.50 t | 0.18 t |
| Nitrogen, 1.75 t | 77.4 K | 1.4 t | 0.5 t |
| | 300 K | 8.5 t | 2.0 t |

Seams, ends, fittings and straps are not in these figures. So the gas is caught cold. Hydrogen kept near 77 K in a tube 0.6 m across takes 4 to 11 t of skin on a sled of 3,980 t. Along the sled that is 1.06 kg of Kapton on each meter, against the sled's 355 kg on each meter.

**The load at 12.6 g.** The gas and the bladder are pulled outward with everything else on the sled. For the hydrogen at 77 K in Kapton: 0.093 kg of gas and 1.06 kg of skin on each meter, pulled outward with 142 N on each meter. The sled's own 355 kg on each meter is pulled with 43,900 N. So the straps that hold the bladder to the sled carry 142 N on each meter. Inside the bladder, the gas's own weight at 12.6 g makes the pressure 24 Pa higher on the outer side than on the inner, of 101,325 Pa. The bladder is loaded by its own pressure, and 12.6 g adds nothing to that.

**What leaks through.** Kapton 25 micrometers thick passes 3.85 liters of hydrogen through each square meter in a day at one atmosphere and 23 C [F13]. For this bladder, 0.39 mm thick and 19,100 m2, that is about 0.07 kg in the 240 minutes if it were at 23 C. Cold film passes less. By how much was NOT FOUND.

**At the reset.** The bladder is emptied through a hose at the loading place. Hydrogen goes to the station's liquefier, or to the departing spacecraft as fuel. Nitrogen goes back to the nitrogen plant.

### 5. What the ring has to supply

FORMULA V8, on looked-up figures: 55 kWh of electricity for a kilogram of hydrogen in electrolysis plants as they are now [F8]; 39.4 kWh at the very least; 8.94 kg of water for a kilogram of hydrogen by the chemistry, and 14.3 kg as plants use it [F8]; 7.94 kg of oxygen with each kilogram of hydrogen; 10 to 13 kWh to liquefy a kilogram in plants that exist [F9], 6.5 kWh in a design study [F10], 3.9 kWh at the least [F9]. I carry 11.5 kWh.

**Hydrogen for one extreme launch, lost to space.**

| | Hydrogen | Water, by the chemistry | Water, as plants use it | Oxygen that comes with it | Electricity to split | Electricity to liquefy |
|---|---|---|---|---|---|---|
| a. No shield | 0.93 t | 8.3 t | 13.3 t | 7.4 t | 51 MWh | 10.7 MWh |
| b. No shield, the vapor used | 0.42 t | 3.8 t | 6.0 t | 3.3 t | 23 MWh | 4.8 MWh |
| c. A shield on nitrogen | 0.044 t | 0.39 t | 0.63 t | 0.35 t | 2.4 MWh | 0.5 MWh |
| d. A shield on the vapor | 0.65 t | 5.8 t | 9.3 t | 5.1 t | 36 MWh | 7.5 MWh |
| One cool-down from 70 K, the vapor used | 2.1 t | 19 t | 31 t | 17 t | 118 MWh | 25 MWh |
| One cool-down from 70 K, boiled only | 3.4 t | 31 t | 49 t | 27 t | 188 MWh | 39 MWh |

**For a day of them.** The rate at which extreme launches are made is Paul's to set. If all seven launches of round 34's day were extreme and the sleds stayed cold:

| | Hydrogen | Water | Oxygen | Electricity | As a mean power |
|---|---|---|---|---|---|
| a. No shield, seven launches | 6.5 t | 58 t | 52 t | 432 MWh | 18 MW |
| c. A shield on nitrogen, seven launches | 0.31 t | 2.8 t | 2.5 t | 21 MWh | 0.9 MW |
| Seven cool-downs from 70 K, the vapor used | 15 t | 134 t | 119 t | 995 MWh | 41 MW |

The launch itself draws 416 GW. Making its hydrogen is 18 MW at the most.

**To Paul's words, "LH2 is cheap and a loading station can make as much as is needed. Water can be brought up from the surface."** Yes. The most a day could ask is 58 t of water and 18 MW. The 52 t of oxygen that comes with it goes to the departing spacecraft. How much oxygen a departing spacecraft needs is not in the repository, so I cannot say what share of it this is.

**If the hydrogen is caught.** It comes back as cold gas and only has to be liquefied again: 10.7 MWh for case a in place of 61.7 MWh, and no water. Gas that is still cold is cheaper to liquefy than gas at room temperature. By how much is NOT WORKED OUT. The oxygen then has to be made for its own sake.

**Nitrogen for a day of the other launches** (magnets at 65 K, with the 1.3 t that the motor coils use in a launch; the book has that 1.3 t for the 30 km/s launch, so for the short launches it is an upper figure).

| Mission | Boiled by the magnets, one launch | With the motor coils | Seven launches, lost: brought up the anchor lines | Seven launches, caught: electricity to liquefy again |
|---|---|---|---|---|
| Transfer to geosynchronous orbit | 0.20 t | 1.50 t | 10.5 t | 4.5 MWh |
| Transfer to the Moon | 0.22 t | 1.52 t | 10.6 t | 4.6 MWh |
| Mars, minimum energy | 0.24 t | 1.54 t | 10.8 t | 4.6 MWh |
| Mars, fast transit | 0.27 t | 1.57 t | 11.0 t | 4.7 MWh |
| Crewed limit of 3 g | 0.39 t | 1.69 t | 11.8 t | 5.1 MWh |
| A 30 km/s launch on a hydrogen sled with a nitrogen shield | 1.75 t | 3.05 t | 21.4 t | 9.2 MWh |

The electricity to liquefy nitrogen is 0.43 kWh for a kilogram, from a simulated industrial cycle [F12]. A measured figure for a working plant was NOT FOUND. If the nitrogen is caught, what has to be brought up is what leaks. For 2 percent lost at each fill [ASSUMED] that is 0.2 to 0.4 t a day.

**To Paul's words, "N2 is a little tougher to bring up, but it is brought up the anchor lines as needed."** Lost, it is 11 to 21 t a day. Most of that is the motor coils' nitrogen, which the book already has in a closed system (`Vol_III_Ch10.md` line 139). The magnets add 0.2 to 0.4 t to a launch on nitrogen. Catching it is worth more for nitrogen than for hydrogen, because nitrogen cannot be made on the ring from water.

### 6. The sled magnets of Paul's fed floor

FORMULA V1 and V2 on round 44's carried floor: 8 m wide, a pole every 2 m, the track's lengths closed. On the sled under the spacecraft: 2.80 MA-turns in a coil side, 3.4 T, 3,152 tapes at 887 A, 238 kg of magnets on each meter (tape A at 20 K). Round 43's floor was 4 m wide and had 100 kg on each meter; round 44 widened it.

**One set of magnets, two cryogens.** The floor's pull goes as the sled's current times the track's. With the sled's current at a share x, the floor keeps its hold on the gap only up to the share x squared of the load (V1). Heaviest spacecraft, tonnes on the 200 m zone:

| Cryogen | Share of the built current | Amperes in a tape | 10.5 km/s | 12 km/s | 15.8 km/s | 20 km/s | 25 km/s | 30 km/s | By the weight |
|---|---|---|---|---|---|---|---|---|---|
| Hydrogen, 20 K | 1.00 | 887 A | 68,700 | 44,500 | 21,200 | 12,160 | 7,410 | 5,000 | 79,800 |
| Nitrogen, 65 K | 0.319 | 283 A | 6,900 | 4,430 | 2,060 | 1,130 | 650 | 400 | 8,030 |
| Nitrogen, 70 K | 0.258 | 229 A | 4,480 | 2,860 | 1,310 | 700 | 380 | 220 | 5,220 |
| Nitrogen, 77 K | 0.205 | 182 A | 2,780 | 1,760 | 780 | 400 | 200 | 100 | 3,250 |

These are within a few percent of the ladders' figures, because both go as the square of the same tape's current. The line between nitrogen and hydrogen falls in the same place. The floor has no ladder to heat, so the low-speed limit of item 1 is not there.

**Magnets that run every launch on nitrogen.** For the floor they close, where for the ladders they do not (round 44's `floor()` with the sled's tape at that temperature, the full load at 30 km/s):

| Sled's tape | Magnets under the spacecraft | More than at 20 K, on the 240 m |
|---|---|---|
| Tape A at 20 K | 238 kg/m | |
| Tape A at 65 K | 1,830 kg/m | 382 t |
| Tape A at 70 K | 2,870 kg/m | 632 t |
| Tape A at 77 K | 4,340 kg/m | 984 t |
| The casing's own tape at 70 K | 3,250 kg/m | 724 t |

Round 43 had 284 t more at 70 K for its 4 m floor. For the 8 m floor it is 632 t more. So the fed floor's sled can do without hydrogen at the price of 400 to 600 t on a sled of 3,660 t.

**The hydrogen, the nitrogen and the change** (the 30 km/s launch on this sled: 160.2 minutes and braking 67.7 minutes, SIM). One cold box around the sled's four rows under the spacecraft, 4,176 m2. Along the rest, 20,410 m2 [ASSUMED: the size of the ladders' small cryostats; rounds 43 and 44 did not size those magnets].

| | Heat at 20 K | Heat at the shield | Hydrogen | Nitrogen |
|---|---|---|---|---|
| No shield, the vapor let go cold | 32.5 kW | none | 1.00 t | none |
| A shield cooled with nitrogen | 1.5 kW | 27.3 kW | 0.047 t | 1.87 t |
| On nitrogen alone | | 27.3 kW | none | 1.87 t |

The cold mass is 92 t, a quarter of the ladders' magnets. A cool-down from 70 K takes 0.38 GJ and 0.5 to 0.8 t of hydrogen.

**Venting, the bladder and the supply** are as for the ladders, in proportion. One thing differs. The floor has no bare conductor at 3 kV. Its windings are closed and inside a cold box. So the vented gas has nothing to strike a discharge on.

## Part G. What it comes to

Log: `partG_what_it_comes_to.txt`. The rows for the changed ladder are runs of round 42's own sizing with the rails doubled, and of this round's method on that design; the launches are SIM.

### 1. Round 42's row again

| | Round 42 | With this round's changes |
|---|---|---|
| The ladder's metal, each meter of ring | 8.1 kg of aluminum strip | 13.5 kg of aluminum in cables of 0.1 mm strands |
| The cables' insulation and potting | not counted | 6.8 kg [ASSUMED: half the metal's mass] |
| The walls | 13.1 kg of carbon fiber, 7.6 mm | 27.9 kg of glass fiber, 13.4 mm |
| The walls' foot, the cables' seats, the joints | not counted | NOT SIZED |
| Stops and their rails | none | none: nothing can touch at these speeds (Part E item 5) |
| The track in all | 21.2 kg | 48 kg, and what is not sized |
| Magnets under the spacecraft, margin 1.25 | 683 kg, 9.3 T, 1.05 MA-turns | 777 kg, 9.7 T, 1.14 MA-turns |
| The same at a margin of 1.5 | | 1,068 kg, 10.9 T, 1.38 MA-turns |
| Loaded sled, launch (SIM) | 8,980 t, 166.2 min | 9,024 t, 167.0 min (margin 1.25); 9,094 t, 168.3 min (1.5) |
| Drag at the release, the whole sled | 93 kN, 0.67% of the thrust | 161 kN, 1.16% of the thrust |
| Hottest cable, a pass and a launch | 13 K a pass (the mean) | 14 K and 46 K (a rung; a rail 13 K and 46 K) |
| The joints of rung to rail | not counted | NOT DESIGNED; the hottest place, NOT KNOWN |
| Margin | 1.25 | 1.25 standing still; 1.5 carried, from Part E |
| The ring for a 12,000 kg/m casing and this track | 115,759 kg/m, 5,148 Mt | 116,000 kg/m, 5,159 Mt |

The magnets grow with the heavier rails because a thicker rail stands them further from the ladder's middle plane: round 42 measures the 50 mm of room from the rail's face.

**The drag at the release, in parts** (kN on the whole sled):

| | Round 42's rails | Rails of twice the section |
|---|---|---|
| The load, under the spacecraft | 87 | 50 |
| The strands' eddy currents, under the spacecraft | 28 | 50 |
| The load, under the rest of the sled | 61 | 36 |
| The strands, under the rest of the sled | 14 | 25 |
| In all | 190 (1.37% of the thrust) | 161 (1.16%) |

Round 42 had the first row alone, as 93 kN. A metal deck under the spacecraft's magnets would add 96 kN; the deck is taken as not metal there. The heavier rails have twice the strands, so the strands' share doubles while the load's share falls. Finer strands would bring the strands' share down by the square of their size.

### 2. The verdict

**It holds with these changes.** It does not hold as round 42 has it: with strips or bars, a carbon wall, glued rails, a 7.6 mm wall and a margin of 1.25, it fails in the first launch.

The changes, once more: cables of fine transposed strands; rails of twice the section; a glass fiber wall of 13.4 mm with the cables seated in it; no metal deck near the walls; every conductor covered; a margin of 1.5; never more than about 100 m of ladder open.

And one thing stands outside the verdict. The joint of each rung to each rail is not designed. If it cannot be made as a thin tab along the field, the ladder does not hold, whatever else is right.

### 3. What is still not shown, and what test would show it

| Not shown | What rests on it | The test |
|---|---|---|
| The joint of a rung's strands to a rail's strands, in 4.9 T at 7.5 kHz with 12 kA through it | The whole ladder | The field and the frequency together exist only under a sled at speed. A short length of wall under a test sled on the first lunar ring, with the joints' temperatures read after each pass |
| Litz wire of aluminum, 64,000 to 127,000 strands of 0.1 mm in one cable, with a lay short beside 2 m | Whether the ladder is aluminum or copper, and its mass | A maker's answer first. Then a length of the cable in the same lunar test, for its drag and its warming against Part B's figures |
| The cable on its seat in the wall: 47 MPa at the peak, 77 million swings, and the push along the cable as it warms and cools seven times a day | The rail's hold in the wall | A mechanical fatigue test on Earth of a potted cable in a glass wall. No field is needed for it |
| The push itself at speed | Everything | Both methods here agree, and both are circuits with inductances from straight filaments. Round 42's check against the SCMaglev is at 42 to 139 m/s and good to a tenth. The lunar test sled measures the push against offset at its own speed |
| The sled across the track at the orbital velocity | The 50 mm of room | A run in time of the sled between the walls with the motors' centering. Not run here |
| The walls in a pass: a plate under a load that swings at 15 kHz | The wall's 13.4 mm | A plate model, then the lunar test |

The book has the sled and its track tried at full speed on the first rings on the Moon. Of the six rows, four need that test and cannot be closed before it.

### 4. The mixed arrangement of round 44 Part E

Round 44 Part E has the ladders around the ring and Paul's fed floor at the loading places. With this round's results it stands in kind, and these things in it change.

- **The ladders around the ring** are 48 kg on each meter in place of 21 kg, with the conductors, walls and margin of this round. Against the fed floor all around the ring (339 kg on each meter at 30 K, with its cold plant), the ladders are still the light way.
- **The sled's ladder magnets** are 1,068 kg on each meter under the spacecraft at a margin of 1.5, in place of 683 kg. That is 92 t more on the mixed sled. By the ladders-only launches above, about 110 t and 2 minutes more than round 44's 8,996 t and 166.5 minutes [FORMULA; the mixed sled's launch was not run again].
- **The hand-over speed.** Round 44 hands over between 80 and 120 m/s. With the whole sled counted and round 42's rails, the hottest cable passes 20 K below 145 m/s. With rails of twice the section the rungs are the hottest, at 19 K for a pass at 80 m/s and 14 K at 100 m/s. So round 44's hand-over stands, with the heavier rails.
- **Heavy spacecraft** move the hand-over up: 300 m/s for 10,000 t on 200 m and 1,000 m/s for 20,000 t (item 5 below), so the floor at the loading place would reach 7.5 km and 144 km beyond the sled. A longer loading zone brings that back.
- **Nitrogen launches on the ladders** need a floor of 13 to 121 km at the loading place, or heavier ladders near it (Part F item 1). The fed floor has no such limit. So if most launches are to run on nitrogen, the mixed arrangement's floor is tens of kilometers long, not 10.9 km.
- **The fed floor's own magnets** are untouched by this round's findings on the ladder. The floor has no conductor in a field that alternates 120 times in a pass: its windings see the sled's field come once and go once.

### 5. The heaviest spacecraft at each release speed

Tool: `tools/round45_cold_and_heaviest.py`, part G5. Log: `runs/round45_logs/partG5_heaviest.txt` and `partG5.json`. Launch logs: `runs/round40_logs/md/`. Formulas V9 to V12 are in the derivations.

This item uses round 42's ladders as they were (683 kg of magnets on each meter, a margin of 1.25) and round 44's floor. With Part G's heavier magnets at a margin of 1.5, the ladders' figures in the column "the sled's bearing holds" keep their size, with 1.5 in hand in place of 1.25 and about 80 t less for the magnets.

**The plain answer.** At 3 g the sled's bearing holds a spacecraft of 21,500 t on the 200 m zone, on the ladders or on Paul's fed floor. That is the 5,000 t of the 12.6 g launch times 12.6 over 3.02, less the magnets. The compensation tracks of the casing's bearing come first. They see the pull of the design launch from a spacecraft of 12,600 t at 3 g, and they reach their rating at 22,300 t. The parked limit is 9,800 t at the support tracks' cap and 14,600 t at their rating, which confirms the hand figures of 9,900 and 14,800 t. With the parked weight left to the station, what is left is the sled as it leaves: a spacecraft of more than about 9,800 t on 200 m loads the ordinary casing beyond the book's 50 tonnes on a meter until the sled nears the orbital velocity, which is thousands of kilometers. A bridge cannot be that long. A longer loading zone does the job: 204 m for 10,000 t and 408 m for 20,000 t.

#### What is where

**On the sled:** the spacecraft on its 200 m, the sled's frame (355 kg on each meter), and the bearing's magnets under the spacecraft: 683 kg on each meter for the ladders, 238 kg on each meter for the fed floor.

**On the casing:** the sled's track on the outside. Inside the casing, the bearing that holds the casing to the cable: two casing support tracks, which carry the casing's weight and any standing load, and four compensation tracks, which pull the casing for a fraction of a second as the spacecraft passes.

**What pushes on what.** Below the orbital velocity the spacecraft presses on the sled's track toward the Earth, the track presses on the casing, and the casing hangs harder on its support tracks. Above the orbital velocity the spacecraft pulls the track outward. The casing is too light to stay put under that pull, so the lift compensation tracks pull it toward the Earth just before the spacecraft arrives, and the two cancel.

#### 5.1 The table

FORMULA V9 to V11. The outward acceleration at each speed is read from the design launch (SIM). Tonnes; speeds over the casing.

**The ladders** (round 42 D, tape A at 20 K; they hold 3,219 kN on each meter with 1.25 in hand):

| Release speed | Outward | The sled's bearing holds | Parked, support tracks at their cap | Parked, at their rating | Compensation tracks: round 40's impulse figure | The plan, at the design launch's pull | The plan, at the tracks' rating | Which comes first |
|---|---|---|---|---|---|---|---|---|
| 10.5 km/s | 0.94 g | 69,800 | 9,790 | 14,620 | 23,400 | 27,900 | 48,700 | The compensation tracks, 27,900 |
| 12 km/s | 1.45 g | 45,200 | 9,790 | 14,620 | 17,300 | 20,500 | 35,900 | The compensation tracks, 20,500 |
| 15.8 km/s | 3.02 g | 21,500 | 9,790 | 14,620 | 10,800 | 12,600 | 22,300 | The compensation tracks, 12,600 |
| 20 km/s | 5.25 g | 12,290 | 9,790 | 14,620 | 7,840 | 8,900 | 16,000 | The compensation tracks, 8,900 |
| 25 km/s | 8.57 g | 7,450 | 9,790 | 14,620 | 5,970 | 6,500 | 11,900 | The compensation tracks, 6,500 |
| 30 km/s | 12.6 g | 5,000 | 9,790 | 14,620 | 4,840 | 5,000 | 9,430 | Both, 5,000 |

**Paul's fed floor** (round 44, lengths closed; it holds the 3,163 kN on each meter it was laid out for):

| Release speed | Outward | The sled's bearing holds | Parked, at the cap | Parked, at the rating | Round 40's impulse figure | The plan, at the design launch's pull | The plan, at the rating | Which comes first |
|---|---|---|---|---|---|---|---|---|
| 10.5 km/s | 0.94 g | 68,700 | 9,880 | 14,710 | 23,500 | 27,300 | 48,900 | The compensation tracks, 27,300 |
| 12 km/s | 1.45 g | 44,500 | 9,880 | 14,710 | 17,400 | 20,100 | 36,100 | The compensation tracks, 20,100 |
| 15.8 km/s | 3.02 g | 21,200 | 9,880 | 14,710 | 10,900 | 12,400 | 22,500 | The compensation tracks, 12,400 |
| 20 km/s | 5.25 g | 12,160 | 9,880 | 14,710 | 7,940 | 8,790 | 16,100 | The compensation tracks, 8,790 |
| 25 km/s | 8.57 g | 7,410 | 9,880 | 14,710 | 6,070 | 6,460 | 12,100 | The compensation tracks, 6,460 |
| 30 km/s | 12.6 g | 5,000 | 9,880 | 14,710 | 4,940 | 5,000 | 9,580 | Both, 5,000 |

What each column is.

- **The sled's bearing.** The pull goes as one over the outward acceleration (V9). Below the orbital velocity the weight is the load. It is the smaller load for every release above 10.1 km/s, so it does not limit any row here.
- **The parked limit** is round 40's formula at 200 m (V10): each casing support track at its cap of 245.5 kN/m, or at its rating of 341 kN/m, with its half of the casing (47.5 kN/m), the sled and the magnets counted. Round 40's formula as it stands gives 9,931 t and 14,755 t on 200 m. The hand scaling gave 9,900 and 14,800. Confirmed. The magnets under the spacecraft take 137 t off for the ladders and 48 t for the floor.
- **Round 40's impulse figure** is the spacecraft that gives a meter of track the impulse of the design launch, 20.6 kN s, less the magnets. It has 11,000 t at 3 g, and 10,800 t with the ladders' magnets taken off.
- **The plan** is round 35's plan of the compensation tracks' pull, which is Section 7.7's scheme: a pull that lasts 75 ms at any one place. For the design launch on the ladders' sled it asks 331 kN on each meter of the pair, and the casing moves 15.2 mm by plan. "At the design launch's pull" is the spacecraft that asks the same 331 kN/m at that speed. "At the rating" is the spacecraft that asks 574 kN/m, the pair's rating (Table 7.3).
- **Which comes first** is the least of the bearing and the plan at the design launch's pull. The parked limit is left out, as Paul rules: the station carries the parked weight.

The plan gives more than round 40's impulse figure, 12,600 t against 10,800 t at 3 g, because at lower speeds the pull's ends are shorter and more of the 75 ms is at full pull. The fine model confirms the plan (item 5.3): for the spacecraft of the column "at the design launch's pull" the casing's tracks pull 310 to 322 kN/m at every speed, and the design launch itself is 310 kN/m.

**To Paul's question, "if the ring can handle a 5000 tonne 12.6 g launch, how massive could that ship be at 3.0 g?"** By the sled's bearing, 21,500 t. By the casing's compensation tracks as they are sized for the design launch, 12,600 t. With those tracks used to their rating, 21,500 t again, since the bearing then comes first (22,300 t for the tracks). And by the ordinary casing as the sled leaves the station, 9,800 t on a 200 m zone, or any of the above on a zone made longer in proportion (item 5.4).

#### 5.2 The ladders at low speed under a heavy spacecraft

FORMULA, round 42's circuit model; the distances are SIM. This applies to the ladders and not to the fed floor.

The ladders carry the weight from the hand-over to the orbital velocity. The heat they take goes as the square of the load on each meter. Round 42's rule is 20 K in a pass at the most. The speed from which the ladders hold the weight with 1.25 in hand inside that rule:

| Spacecraft on 200 m | Counting the spacecraft's 240 m of magnets only | Counting the whole sled |
|---|---|---|
| 5,000 t | 120 m/s, 0.8 km and 13 s from the start | 150 m/s, 1.2 km and 16 s |
| 10,000 t | 300 m/s, 7.5 km and 50 s | 300 m/s, 7.5 km and 50 s |
| 20,000 t | 1,000 m/s, 144 km and 288 s | 1,000 m/s, 144 km and 288 s |

At 120 m/s under the 5,000 t spacecraft a cell of the ladder warms by 12.2 K from the spacecraft's magnets and by 8.7 K more from the other 9,760 m of the sled. Rounds 42 and 44 counted the first only. With both, the design spacecraft is just over the rule at 120 m/s (the heaviest that passes is 4,800 t), and the hand-over moves to 150 m/s.

So for a heavy spacecraft on 200 m, the fed floor at the loading place has to reach 7.5 km beyond the sled for 10,000 t and 144 km for 20,000 t, where round 44 had 880 m. A longer loading zone lowers the load on each meter and brings this back down. That case was not run.

#### 5.3 The launches

SIM: `lsm_simulation.py` through round 40's `launch`, the spacecraft of the column "which comes first" on the sled of each arrangement, then the braking of the empty sled. The pass is SIM: round 35's fine model with that spacecraft at that speed. The peak power is the motor's 416.5 GW in every row.

| Arrangement | Release | Spacecraft | Loaded sled | Time | Laps | Energy | Braking | Pass: the casing's tracks pull (rating 574) | Gap at the spacecraft, off its plan | Casing's planned movement |
|---|---|---|---|---|---|---|---|---|---|---|
| Ladders | 10.5 km/s | 27,874 t | 31,854 t | 86.2 min | 0.70 | 1,756 TJ | 10.8 min | 322 kN/m | 0.014 mm | 14.4 mm |
| | 12 km/s | 20,487 t | 24,467 t | 82.7 min | 0.79 | 1,762 TJ | 13.5 min | 321 kN/m | 0.014 mm | 14.9 mm |
| | 15.8 km/s | 12,600 t | 16,580 t | 91.1 min | 1.20 | 2,070 TJ | 21.9 min | 318 kN/m | 0.018 mm | 15.6 mm |
| | 20 km/s | 8,896 t | 12,876 t | 109.5 min | 1.87 | 2,575 TJ | 33.9 min | 314 kN/m | 0.024 mm | 15.9 mm |
| | 25 km/s | 6,503 t | 10,483 t | 136.3 min | 2.96 | 3,276 TJ | 51.8 min | 311 kN/m | 0.029 mm | 15.7 mm |
| | 30 km/s | 5,000 t | 8,980 t | 166.2 min | 4.37 | 4,041 TJ | 73.7 min | 310 kN/m | 0.033 mm | 15.2 mm |
| Fed floor | 10.5 km/s | 27,278 t | 30,934 t | 83.7 min | 0.68 | 1,705 TJ | 9.9 min | not run | | |
| | 12 km/s | 20,079 t | 23,735 t | 80.3 min | 0.76 | 1,709 TJ | 12.4 min | not run | | |
| | 15.8 km/s | 12,395 t | 16,051 t | 88.2 min | 1.16 | 2,003 TJ | 20.1 min | 310 kN/m | 0.018 mm | 15.3 mm |
| | 20 km/s | 8,788 t | 12,444 t | 105.8 min | 1.81 | 2,489 TJ | 31.1 min | not run | | |
| | 25 km/s | 6,460 t | 10,116 t | 131.6 min | 2.86 | 3,161 TJ | 47.6 min | not run | | |
| | 30 km/s | 5,000 t | 8,656 t | 160.2 min | 4.22 | 3,895 TJ | 67.7 min | not run | | |

The two slowest rows are spacecraft of 20,000 to 28,000 t on 200 m, 100 to 140 t on each meter. The sled's bearing and the compensation tracks hold them. The ordinary casing under the departing sled does not (item 5.4), so those rows need a loading zone of 400 to 560 m before they mean anything.

**The heaviest crewed spacecraft at 3 g** (15.8 km/s over the casing, 3.02 g), three readings, all SIM:

| Arrangement | Reading | Spacecraft | Loaded sled | Time | Distance | Laps | Energy | Braking | Tracks' pull by the plan (fine model) | Casing's planned movement |
|---|---|---|---|---|---|---|---|---|---|---|
| Ladders | Inside the ordinary casing's cap as it leaves the station | 9,794 t | 13,774 t | 75.7 min | 44,173 km | 0.99 | 1,719 TJ | 21.9 min | 260 kN/m (249) | 12.2 mm |
| | The compensation tracks at the design launch's pull | 12,600 t | 16,580 t | 91.1 min | 53,172 km | 1.20 | 2,070 TJ | 21.9 min | 331 kN/m (318) | 15.6 mm |
| | The sled's bearing, with the tracks near their rating | 21,499 t | 25,479 t | 140.0 min | 81,710 km | 1.84 | 3,180 TJ | 21.9 min | 553 kN/m (537) | 26.5 mm |
| Fed floor | Inside the ordinary casing's cap | 9,883 t | 13,539 t | 74.4 min | 43,419 km | 0.98 | 1,690 TJ | 20.1 min | 259 kN/m | 12.2 mm |
| | The compensation tracks at the design launch's pull | 12,395 t | 16,051 t | 88.2 min | 51,474 km | 1.16 | 2,003 TJ | 20.1 min | 322 kN/m | 15.3 mm |
| | The sled's bearing, with the tracks near their rating | 21,217 t | 24,873 t | 136.7 min | 79,765 km | 1.79 | 3,105 TJ | 20.1 min | 543 kN/m | 26.1 mm |

So the heaviest crewed spacecraft that the ring launches with its casing's bearing worked no harder than in the design launch is 12,600 t. It takes 91 minutes and 1.2 laps, against 49 minutes and 0.65 laps for 5,000 t at the same speed. The motor is the same, so the time goes with the mass. At 21,500 t the casing moves 26.5 mm by plan in each pass, twice the design launch's 15 mm, and the tracks are at 94% of their rating.

#### 5.4 The sled as it leaves the station

FORMULA V12; where the sled is at each speed is SIM (the launch of that spacecraft); the passes at 1,000 and 3,000 m/s are SIM (round 35's fine model). The figures are for the ladders' sled. The floor's sled is 445 kg lighter on each meter under the spacecraft.

Paul, 20:06: "the loading station where the spacecraft is parked has two things going for it: the orbital ring's cable's hypersonic stiffness and the station can be built like a bridge spreading the load over several km if needed." So the parked weight is the station's. From rest to the orbital velocity the weight is still on the sled's 200 m, and the 200 m moves along the casing.

The yardsticks, from the book:

- A casing support track's cap, 245.5 kN/m, and its rating, 341 kN/m (Table 7.3, `Vol_III_Ch07.md` lines 189 and 190). Each track also carries its half of the casing, 47.5 kN/m.
- The allowance for a standing load, 50 tonnes on a meter (`Vol_III_Ch07.md` line 273, `Vol_III_Ch16.md` lines 55 and 98). At the ring's 7.918 m/s2 that is 396 kN on each meter, and it puts the two support tracks at their cap.
- The pair of load compensation tracks at their rating, 574 kN/m (`Vol_III_Ch07.md` lines 192 and 277). Section 7.7 has these carrying a spacecraft that moves.

**5,000 t on 200 m: 26,038 kg on each meter under the spacecraft.** The orbital velocity comes after 13.3 minutes and 2,902 km.

| Sled's speed | After | At | Load on each meter of casing | As a standing load | Any one place carries it for | Each support track, if they carry it all | Share of the cap | The plan's pull | The fine model's pull | Gap off its plan |
|---|---|---|---|---|---|---|---|---|---|---|
| At rest | 0 | 0 | 206 kN | 26,000 kg/m | parked | 150.6 kN/m | 61% | the load | | |
| 10 m/s | 1.1 s | 5 m | 206 kN | 26,000 kg/m | 20 s | 150.6 kN/m | 61% | the load | | |
| 100 m/s | 10.8 s | 0.53 km | 206 kN | 26,000 kg/m | 2 s | 150.4 kN/m | 61% | the load | | |
| 1,000 m/s | 108 s | 54 km | 199 kN | 25,100 kg/m | 0.2 s | 146.9 kN/m | 60% | 200 kN/m | 199 kN/m | 0.006 mm |
| 3,000 m/s | 323 s | 485 km | 162 kN | 20,400 kg/m | 0.07 s | 128.3 kN/m | 52% | 145 kN/m | 144 kN/m | 0.003 mm |

**10,000 t on 200 m: 51,038 kg on each meter.** The orbital velocity comes after 20.7 minutes and 4,517 km.

| Sled's speed | After | At | Load on each meter | As a standing load | Carried for | Each support track | Share of the cap | The plan's pull | The fine model's pull | Gap off its plan |
|---|---|---|---|---|---|---|---|---|---|---|
| At rest | 0 | 0 | 404 kN | 51,000 kg/m | parked | 249.6 kN/m | 102% | the load | | |
| 10 m/s | 1.7 s | 8 m | 404 kN | 51,000 kg/m | 20 s | 249.5 kN/m | 102% | the load | | |
| 100 m/s | 16.8 s | 0.83 km | 403 kN | 50,900 kg/m | 2 s | 249.2 kN/m | 101% | the load | | |
| 1,000 m/s | 168 s | 84 km | 389 kN | 49,200 kg/m | 0.2 s | 242.2 kN/m | 99% | 390 kN/m | 390 kN/m | 0.009 mm |
| 3,000 m/s | 504 s | 755 km | 317 kN | 40,000 kg/m | 0.07 s | 206.0 kN/m | 84% | 283 kN/m | 281 kN/m | 0.004 mm |

**20,000 t on 200 m: 101,038 kg on each meter.** The orbital velocity comes after 35.4 minutes and 7,749 km.

| Sled's speed | After | At | Load on each meter | As a standing load | Carried for | Each support track | Share of the cap | The plan's pull | The fine model's pull | Gap off its plan |
|---|---|---|---|---|---|---|---|---|---|---|
| At rest | 0 | 0 | 800 kN | 101,000 kg/m | parked | 447.5 kN/m | 182% | the load | | |
| 10 m/s | 2.9 s | 14 m | 800 kN | 101,000 kg/m | 20 s | 447.5 kN/m | 182% | the load | | |
| 100 m/s | 28.8 s | 1.43 km | 798 kN | 100,800 kg/m | 2 s | 446.7 kN/m | 182% | the load | | |
| 1,000 m/s | 288 s | 144 km | 771 kN | 97,400 kg/m | 0.2 s | 433.0 kN/m | 176% | 772 kN/m | 771 kN/m | 0.016 mm |
| 3,000 m/s | 864 s | 1,295 km | 627 kN | 79,200 kg/m | 0.07 s | 361.2 kN/m | 147% | 559 kN/m | 554 kN/m | 0.009 mm |

Three things to read from these tables.

- **The load hardly falls until the sled is fast.** The weight on a meter is the same at 100 m/s as at rest, 3% less at 1,000 m/s and 21% less at 3,000 m/s. It is gone only at the orbital velocity, 6,988 m/s.
- **Going fast does not spread it.** Section 7.7's plan lets the compensation tracks pull for 75 ms at any one place. A spacecraft 200 m long is over a place for longer than that below 2,667 m/s. So below that speed the pull cannot be spread along the ring, and the casing's bearing has to give the full load, meter by meter, wherever the spacecraft is. The fine model agrees: at 1,000 m/s the tracks pull exactly the load. At 3,000 m/s the spreading has just begun, and the pull is 11% under the load.
- **Who carries it is not settled in the book.** If the support tracks carry it, the table's "each support track" applies. If the load compensation tracks carry it, their rating for the pair is 574 kN/m. The book leaves the hand-over between the two to a later volume (`Vol_III_Ch07.md` line 370). Both yardsticks are given below.

**How long the bridge has to be, with the 200 m zone.** The bridge, or a length of casing with a strengthened bearing, runs until the load on a meter has fallen inside the yardstick. The distance is read from the launch (SIM).

| Spacecraft | Until inside the support tracks' cap (50 tonnes on a meter) | Until inside their rating | Until inside the compensation pair's rating |
|---|---|---|---|
| 5,000 t | none needed | none needed | none needed |
| 10,000 t | 37 km (to 665 m/s, 1.9 minutes) | none needed | none needed |
| 20,000 t | 3,357 km (to 4,829 m/s, 23.2 minutes) | 1,646 km (to 3,382 m/s, 16.2 minutes) | 1,760 km (to 3,497 m/s) |

**How long the loading zone has to be on ordinary casing, with no bridge beyond the station** (V12; the magnets under the spacecraft kept at 683 kg on each meter, which is more than a longer zone needs):

| Spacecraft | For the support tracks' cap (50 tonnes on a meter) | For their rating | For the compensation pair's rating |
|---|---|---|---|
| 5,000 t | 102 m | 68 m | 70 m |
| 10,000 t | 204 m | 137 m | 140 m |
| 20,000 t | 408 m | 274 m | 280 m |

**To Paul's words, "The sled can distribute the load more if needed or there can be multiple sections of the bridge continuing as long as necessary."** Both work, and they are not equal. For 10,000 t the 200 m zone is 2% over the allowance, and either 37 km of strengthened casing or 4 m more of zone mends it. For 20,000 t the bridge would be 1,600 to 3,400 km long, 4 to 8% of the ring's 44,473 km, and it would have to be there at every loading place. The zone only has to grow from 200 m to 408 m. So the longer loading zone is the way, and the rule is the book's own: 50 tonnes on a meter, with the sled and the magnets counted in it. Whether a longer loading zone does the same job: yes, for the casing, for the parked limit, and for the ladders' heat at low speed, because all three go with the load on a meter.

**What a longer zone asks.** Round 37 found that no frame can spread the spacecraft's pull along the sled at 12.6 g. So a spacecraft on a 408 m zone has to be 408 m long, or several spacecraft in a row, each on its own length. At 3 g the pull on a meter is a quarter of that at 12.6 g, and a frame that spreads it may be possible. That was not looked at here.

**What the plan of Section 7.7 does at low speed.** Round 35's plan gives the pull ends 25 m long. At 1,000 m/s the casing moves 1.6 mm by plan with such ends. At 100 m/s it would move 170 mm, and at 10 m/s 17 m. So below a few hundred meters a second the pull has to follow the load's own shape much more closely than that plan does. The fine model was not run there, and the hand-over between support tracks and compensation tracks at those speeds is not designed in the repository.

## What was not run, and what is not shown

**Parts A to E and G.**

1. **The joint of a rung to a rail.** Not designed and not modeled. Every figure for the ladder takes the cables as joined with no solid metal in the field. This is the largest open item.
2. **The cable as a cable.** It is taken as a conductor that the current fills, with the strand formula added. Currents that circulate between strands when the lay is not short beside the pole pitch were not modeled. The lay was not sized.
3. **A ladder that changes along the track** (a cut rail, a tie at an expansion joint, an open length) was not run by the second method, which needs a ladder that is the same in every cell. Part B item 6 is a formula. Part E takes an open length as a place with no push.
4. **Heat leaving a rail during a launch.** The rail's warming in a launch adds up five passes with no cooling between them. The launch lasts 166 minutes and the wall cools with a halving time of 0.6 hours, so the real figure is lower. By how much was not worked out.
5. **The wall as a structure.** Buckling is Euler's formula for a strip. No model of the wall as a plate under a load that swings at 15 kHz, of the foot, of the seat, or of the wall's own vibration.
6. **The deck in steel,** and the deck under the rest of the sled.
7. **The motor next door.** No field calculation. Round 43's estimates are repeated.
8. **Part E** leaves out the frame's bending, the casing as a body that moves, the time the ladders' currents take to build (15 ms against a bounce of 0.2 s), and everything across the track. The passage through the orbital velocity across the track was NOT RUN in time.
9. **The margins of 1.5 and 2.0** in Part E's runs scale the push-back curve. The magnets for them are round 42's sizing, not put through the second method. The magnets with rails of twice the section were put through it at the margin of 1.25 only.
10. **Taller magnets with a margin of 1.5** (0.8 m high, tape A) are named as a way to a lower field and were not sized.
11. **The SCMaglev check was not run again** with a new geometry, because the one figure that matters was not found.
12. **No deployment,** as the brief rules.

**Parts F and G item 5.**

- No run in time of the hand-over with magnets on nitrogen. The low-speed heat in the ladder is round 42's circuit model in its steady state at each speed. Part B of this round checks that model by a second method; the low-speed figures here were not put through it.
- The warming of the ladder from the 9,760 m of light magnets comes, in Parts F and G item 5, from round 42's model. Part C has it from this round's second method at the release and at low speed, for hydrogen only.
- A heavier ladder near the loading place, and a fed floor tens of kilometers long, are named as ways out for nitrogen and were not sized.
- Part D of this round finds no heat in the 20 K parts from the ladder's currents, so none is in the hydrogen figures. The tool keeps a setting for any found later.
- No flow calculation of the vented gas. The pressures are V5's estimate.
- No bladder was designed: no filling, no straps, no behavior at the release or in braking.
- No hydrogen or nitrogen plant was sized. No liquefier for cold caught gas.
- The run-down and run-up of the windings' current at a change of cryogen, and what happens if a winding warms with its current in it.
- The fed floor's magnets along the rest of the sled are not sized (rounds 43 and 44 took 5 kg on a meter). Their cryostat is a stand-in.
- The fine model of a pass was not run below 1,000 m/s, and not for the fed floor except at 15.8 km/s.
- A pass in which the support tracks take a slowly moving load from the compensation tracks.
- A loading zone longer than 200 m: no launch, no pass and no ladder heat was run for one. The zone lengths are V12.
- A frame that spreads a spacecraft's pull along the sled at 3 g.
- The mixed arrangement's 13 kg on a meter of floor magnets is not in the G5 launches.
- No deployment, as the brief rules.

## Every assumed figure

**Parts A to E and G.**

| Figure | Value | Where it is used | What rests on it |
|---|---|---|---|
| A cable's share of metal | half | Parts A, B, G | The cable's size (20 by 50 mm for round 42's rail), the seat's stress. A maker's figure was NOT FOUND |
| The cable's shape | 20 mm through the wall by 50 mm | Part A | 47 MPa on the seat |
| Insulation and potting on the cables | half the metal's mass | Part G | 7 kg of the track's 48 kg |
| The strand | 0.1 mm | Parts B, C, G | The strands' drag and heat, by its square |
| The casing and the walls between launches | 300 K | Part C | Every temperature in C. The walls' own temperature on the outside of the casing was not worked out |
| Emittance of the walls | 0.85 | Part C | Inside the looked-up range of 0.80 to 0.92 |
| Heat capacity of the wall | 900 J/kg/K | Parts C, D | The mean warming of 15 K for a launch; the carbon wall's warming |
| Glass laminate worked at a quarter of its strength | 275 MPa | Part A | The straps. The wall is sized by buckling, at 0.13 |
| Twice the peak load against buckling | 2 | Part A | The wall's 13.4 mm and 28 kg |
| The wall's free height below the lower rail, and its height | 0.30 m and 0.55 m | Part A | Round 42's. Buckling goes as one over the square of the first |
| Modulus and strength of one-way glass and epoxy | 44 GPa and 1,100 MPa | Part A | UNVERIFIED scan; two opened sources give 40 to 44.6 GPa and 1,000 to 1,240 MPa. At 40 GPa the wall is 13.8 mm |
| The dampers between carriers and frame | 1.33 MN s/m for each meter | Part E | Round 43 Part C's. Without them a margin of 1.25 does not hold a 3 mm wave |
| Waves in the walls | 1 mm each (the launch), 3 mm (the tests) | Part E | As in rounds 43 and 44. What a built wall does is not known |
| The load's swing | 3% and 10% at the bounce's own frequency | Part E | Round 43's range, as the brief gives it. A swing at the bounce's own frequency is the worst case |
| The tape works at half its limit | 0.5 | All | Round 42's rule |

**Parts F and G item 5.**

| Figure | Value | Where it is used | What rests on it |
|---|---|---|---|
| Tape A between 30 and 92 K falls as the repository's 2019 sample | round 44's `tape_a()` | F1, F6 | Every nitrogen figure. A tape that holds up better when warm moves the line toward nitrogen |
| The tape works at half of its limit at every temperature | 0.5 | F1, F6 | The shares 0.21 to 0.32 |
| The ladders' margin | 1.25 | F1, G5 | Round 42's. Part E of this round may change it |
| The most a pass may warm the ladder at low speed | 20 K | F1, G5 item 2 | Round 42's rule. The hand-over speeds |
| The hand-over speed | 120 m/s | F1, G5 | Round 44 Part E |
| Strap length, cold to warm | 0.30 m | F2, F6 | Round 44's. The straps' 3 kW of 29 kW |
| Cryostat wall on each meter | 4.1 and 2.1 m2 | F2 | Round 42's count. Most of the heat |
| All of the magnets but their carriers is cold mass | 374 t | F2 | The cool-down's hydrogen |
| The cold mass has the tape's heat capacity | 4.08 kJ/kg from 20 to 70 K | F2, F6 | The same |
| The vapor leaves at the winding's mean temperature in a cool-down | half of its heat used | F2 | 2.1 t against 3.4 t |
| The air stops vented gas below | 120 km | F3 | 14.7 minutes against 15.1 |
| The vapor leaves at | 70 K | F3 | Pressures and push, by its root |
| A film or fabric works at a quarter of its strength | 4 | F4 | Bladder masses, in proportion |
| Hydrogen through Kapton, volume taken as at 0 C | | F4 | The 0.07 kg |
| Nitrogen lost at each fill when caught | 2 percent | F5 | 0.2 to 0.4 t a day |
| The motor coils use 1.3 t of nitrogen in every launch | the book's figure for 30 km/s | F5 | An upper figure for the short launches |
| The fed floor's cryostats along the rest of the sled | 20,410 m2 | F6 | 24 kW of its 32 kW |
| Seven extreme launches in a day | 7 | F5 | The day's totals. The rate is Paul's to set |

## Book checks (reported, nothing edited)

The book does not have the ladders. Nothing about the sled's bearing goes into the book until Paul has ruled. These are for the new chapter and for the places it touches.

1. **Round 42's row for the ladders** (21 kg on each meter of ring, 683 kg of magnets, 13 K a pass, margin 1.25) does not stand as it is. With this round's changes the track is about 48 kg plus what is not sized, the magnets about 1,068 kg on each meter at a margin of 1.5, and the hottest cable warms about 46 K in a launch. If the book session has carried round 42's figures anywhere, they need these beside them.
2. **The walls are glass fiber, not carbon fiber.** A carbon wall between the magnets brakes the sled. If the chapter draws or names the wall, it is glass.
3. **The conductors are cables of fine strands, not strips or bars.** If the chapter says "aluminum strip" or "bars", it is wrong for 30 km/s.
4. **The ring's altitude in round 42's voltage item** was written as 250 km. The ring is at 700 km. If that sentence was carried anywhere, it is wrong.
5. **"A margin of 1.25 covers the loss of a fifth of the magnets"** (round 42) holds only for a sled that stands still, with nothing in hand. In motion it does not hold.
6. **The hand-over speed of round 44** (80 to 120 m/s) stands with rails of twice the section. With round 42's rails it should be about 150 m/s, because the rest of the sled heats the ladder as well.
7. **The drag of the sled's bearing.** Round 42 had 93 kN at the release, 0.67% of the thrust. With the rest of the sled and the strands counted it is 161 kN, 1.16% of the thrust, with the heavier rails.
8. **Chapter 7's table of bearing kinds** has the EDS row with a large drag and the SCMaglev as its example. Round 42 reported that already. This round's figure for a ladder at 30 km/s is about 1% of the thrust, which is small.

**From Parts F and G item 5.**

9. **`Vol_III_Ch07.md` line 370.** "How the support coils and the compensation coils hand that load to each other is covered in Volume III." The sentence stands in the Volume III files. This part finds what that hand-over has to cover: below 2,667 m/s for a spacecraft on 200 m, and below 1,333 m/s for one on 100 m, the spacecraft is over any one place for longer than the 75 ms of the compensation pull, so the casing's bearing has to give the full weight meter by meter for the first minutes of every launch.
10. **Table 7.6, `Vol_III_Ch07.md` line 357.** It has 275 kN/m for the pair at 1 km/s under a 5,000 t spacecraft on 100 m. The weight on a meter there is 50,525 kg x 7.63 m/s2 = 386 kN, and at 1 km/s the spacecraft is over a place for 0.1 s. Round 35's plan and its fine model give a pull equal to the load at that speed (for 200 m: 200 kN/m against a load of 199). So 275 looks low. I did not open the tool that made Table 7.6. UNVERIFIED, to be checked.
11. **`Vol_III_Ch07.md` line 273 and `Vol_III_Ch16.md` line 98.** The allowance of 50 tonnes on a meter has to count the sled and the bearing's magnets under the spacecraft. A 10,000 t spacecraft on 200 m is 51,038 kg on a meter with them, 2% over.
12. **`Vol_III_Ch07.md` lines 271 and 368 have the parked spacecraft on 100 m of sled. `Vol_III_Ch16.md` line 55 has it on 124 m.** Rounds 42 to 45 use 200 m. The three lengths give 50, 40 and 25 tonnes on a meter.
13. **`Vol_III_Ch10.md` line 139.** "It carries its own liquid nitrogen, 50 tonnes in a closed system, and a launch to 30 km/s evaporates about 1.3 tonnes of it." A closed system is nitrogen that is caught. If the sled's bearing magnets are cooled with nitrogen as well, they add 0.2 to 0.4 t to a short launch and 1.75 t to the longest.
14. **Table 10.1, `Vol_III_Ch10.md` lines 64 to 69.** The felt accelerations agree with the launch model: 0.57 g against the table's 0.6 g, 0.78 against 0.8, 0.93 against 0.9, 1.26 against 1.3, 3.02 against 3.0, 12.6 against 12.6.
15. **`Vol_III_Ch07.md` line 277.** "Each compensation track is built for the pull of the design launch." By that rule the heaviest crewed spacecraft at 3 g is 12,600 t and not the 21,500 t that the sled's bearing would hold. If the book is to offer crewed spacecraft heavier than about 12,000 t, the compensation tracks' requirement has to say so.

## References

"Opened" means that the page or file was opened in this round by a lookup helper and the figure was read there. The notes, with every figure as read, are in `runs/round45_logs/lookup_materials.md` and `lookup_cold.md`. References 1 to 27 are for Parts A to E and G. References F1 to F22 are for Parts F and G item 5.

1. Post, R. F., Ryutov, D. D., "The Inductrack Approach to Magnetic Levitation", Lawrence Livermore National Laboratory preprint UCRL-JC-138593, 19 April 2000, for MAGLEV 2000, Rio de Janeiro. https://www.osti.gov/servlets/purl/791522 . Opened.
2. Murai, T., Fujiwara, S., "Design of Coil Specifications in EDS Maglev Using Optimization Program", Transactions of the IEE of Japan (Industry Applications) 117-D (7), 1997, from page 905. https://www.jstage.jst.go.jp/article/ieejias1987/117/7/117_7_905/_pdf . Opened. In Japanese; the table's row labels are a helper's translation.
3. Murai, T., Iwamatsu, M., Yoshioka, H., "Optimized Design of 8-Figure Null-Flux Coils in EDS Maglev", IEEJ Transactions on Industry Applications 123 (1), 2003, from page 9. https://www.jstage.jst.go.jp/article/ieejias/123/1/123_1_9/_pdf . Opened.
4. He, J. L., Rote, D. M., Coffey, H. T., "Study of Japanese Electrodynamic-Suspension Maglev Systems", ANL/ESD-20, Argonne National Laboratory, April 1994. https://www.osti.gov/servlets/purl/10150166 . Opened (a scan; its tables' columns do not line up in the text layer, so table values are UNVERIFIED unless the body text repeats them).
5. Toray Carbon Fibers America, "Torayca T700S Data Sheet", Technical Data Sheet CFA-005, no date printed. https://thyme.ornl.gov/CFCrush/materials/cmh17/T700SDataSheet.pdf (an older revision). Opened. The sheet says its values are for material selection only.
6. Chen, M., Zhang, Z., Zhang, B., Allegri, G., Yuan, X., Hallett, S. R., "Electrical and thermal behaviour of Z-pin reinforced carbon-fibre composite laminates under fault currents", Composites Science and Technology 248 (2024) 110466, DOI 10.1016/j.compscitech.2024.110466. Opened. The three conductivities are for an IM7/8552 laminate and are quoted there from another paper, which was not opened.
7. The Aluminum Association, Aluminum Standards and Data, page 16-4 (May 2009), Table 16.3, "Property Limits - Rod, Bar, Tube, Pipe, Structural Profiles and Sheet - Electric Conductors". https://aluminum.org/sites/default/files/2022-12/Table_16.3.pdf . Opened.
8. 3M, "Scotch-Weld Structural Adhesive Film AF 163-2 Technical Datasheet", November 2009. https://cdn.shopify.com/s/files/1/1604/3169/files/af163_2.pdf (a reseller's copy). Opened.
9. Sumption, M. D., Collings, E. W., Barnes, P. N., "AC loss in striped (filamentary) YBCO coated conductors leading to designs for high frequencies and field-sweep amplitudes", Superconductor Science and Technology 18 (1), 122-134 (2005), DOI 10.1088/0953-2048/18/1/020, arXiv:cond-mat/0410300. Opened in round 44, not opened again.
10. Dixon, L. H., "Eddy Current Losses in Transformer Windings and Circuit Wiring", Unitrode power supply design seminar paper, distributed by Texas Instruments as SLUP197. https://www.ti.com/lit/ml/slup197/slup197.pdf . Opened (a scan). A seminar paper, not a refereed journal.
11. Henninger, J. H., "Solar Absorptance and Thermal Emittance of Some Common Spacecraft Thermal-Control Coatings", NASA Reference Publication 1121, Goddard Space Flight Center, 1984. https://ntrs.nasa.gov/citations/19840015630 . Opened. The emittances are normal emittances.
12. AZoM, "Aluminium / Aluminum 1350 Alloy (UNS A91350)", 21 September 2012. https://www.azom.com/article.aspx?ArticleID=6591 . Opened. Modulus 70 to 80 GPa.
13. ASM Aerospace Specification Metals (MatWeb), "Aluminum 6061-T6; 6061-T651" data sheet, print of 12 May 2023. https://quickparts.com/wp-content/uploads/2024/05/Aluminum-6061.pdf . Opened. This is the alloy 6061, not the conductor grades.
14. Samborsky, D. D., Mandell, J. F., Miller, D., "The SNL/MSU/DOE Fatigue of Composite Materials Database: Recent Trends", Montana State University (AIAA, 2012 by the file's name). https://www.montana.edu/composites/documents/AIAA%202012%20fatigue%20of%20composite%20materials.pdf . Opened. The shares of static strength in this report are worked from its Table 7; the paper does not print them.
15. MWS Wire Industries, "Litz Wire" (web page, strand gauge against frequency). https://mwswire.com/specialty-wire/litz-wire/ . Opened.
16. "Euler's critical load", Wikipedia, https://en.wikipedia.org/wiki/Euler%27s_critical_load ; and MechaniCalc, "Column Buckling", https://mechanicalc.com/reference/column-buckling (effective length factor 2 for a column fixed at one end and free at the other; table adapted from Gere, Mechanics of Materials). Both opened. The textbook itself was not opened.
17. Hexcel Corporation, "HexPly 8552 Epoxy matrix (180 C/356 F curing matrix) Product Data Sheet", 2023, FTA-072-MC23. https://hexcel.com/wp-content/uploads/2025/12/HexPly_8552_eu_DataSheet1.pdf . Opened.
18. Toray Composite Materials America, "2510 Prepreg System", revision of 5 June 2025. https://www.toraycma.com/wp-content/uploads/2510-Prepreg-System.pdf . Opened.
19. Kasen, M. B., "Cryogenic properties of filamentary-reinforced composites: an update", in NBSIR 80-1627, National Bureau of Standards, 1980, from page 263. Opened in round 44 (a scan), not opened again.
20. Reed, R. P., McColskey, J. D. (eds.), "Composite Struts for SMES Plants", NISTIR 5024, NIST, October 1994. Opened in round 44 (a scan whose table columns were scrambled, so the 1,100 MPa and 44 GPa are UNVERIFIED). Two other opened sources bracket them: 1,240 MPa and 44.6 GPa in [14], 1,000 MPa and 40 GPa in [24].
21. NASA Technical Handbook NASA-HDBK-4006A, "Low Earth Orbit Spacecraft Charging Design Handbook", 28 November 2018. https://standards.nasa.gov/sites/default/files/standards/NASA/A/0/nasa-hdbk-4006a.pdf . Opened.
22. NASA Technical Standard NASA-STD-4005, "Low Earth Orbit Spacecraft Charging Design Standard", 2007. https://standards.nasa.gov/sites/default/files/standards/NASA/A/0/Historical/nasa-std-4005.pdf . Opened.
23. Lux, J., "Gaseous Breakdown & Paschen's Law" (web page, 1997, updated 2001), table "data from Naidu, p. 27". https://pe2bz.philpem.me.uk/Power/-%20HV/Site-101-Information-HV/paschen.htm . Opened. The textbook itself was not opened.
24. Performance Composites Ltd, "Mechanical Properties of Carbon Fibre Composite Materials" (web table, with a column for one-way E-glass and epoxy at 60% fiber). http://www.performance-composites.com/carbonfibre/mechanicalproperties_2.asp . Opened. A reference table, not a guarantee.
25. National Bureau of Standards, "Aluminum Wire Tables", NBS Handbook 109. https://nvlpubs.nist.gov/nistpubs/Legacy/hb/nbshandbook109.pdf . Opened. Resistivity of conductor-grade aluminum at 20 C, 2.8264 x 10^-8 ohm m; the repository uses 2.82 x 10^-8.
26. Druiff, P., Monnot, P., Dell'Anno, G., Di Francesco, M., Ward, C., "Effective Emissivity Characterisation and Correction for Accurate Control of Automated Fibre Placement Processes", SAMPE Europe Conference 2020, Amsterdam. https://research-information.bris.ac.uk/ws/files/301171376/PDruiff_Effective_emissivity_SAMPE_Ams_2020.pdf . Opened. Carbon laminate 0.80 to 0.84.
27. Fujimoto, T., Aiba, M., Suzuki, H., Umeki, T., Nakamura, S., "Characteristics of Electromagnetic Force of Ground Coil for Levitation and Guidance at the Yamanashi Maglev Test Line", Quarterly Report of RTRI 41 (2), 63-67 (2000). Round 42's source for the measured forces. Not opened again in this round.

**NOT FOUND in this round, and what rests on each.**

- The distance from the SCMaglev's magnet to its levitation coil as a printed figure, and the Yamanashi coil's turns and conductor: round 42's SCMaglev check, which is good to about a tenth because of it.
- Litz wire of aluminum on an opened page; the metal's share of a Litz cable's section: whether the ladder can be aluminum at all, and the cable's size.
- Strength and fatigue of a potted cable on its seat, and of a laminate across its fibers: the rail's seat.
- Fatigue strength of the conductor alloys 1350 and 6101; expansion, melting point and specific heat of pure aluminum on an opened page (the alloy 6061-T6's figures are used).
- The expansion of glass and epoxy along the fiber to a usable figure; its volume resistivity; fatigue data for glass and epoxy tested to 10^8 cycles.
- The round-wire formula for eddy heat in a strand (the flat piece's formula is used, on the cautious side).
- The plasma at 700 km through the day and the solar cycle (one table row is used).

**Parts F and G item 5.**

Opened means that the page or file was opened in this round by one of the two lookup helpers. Their notes, with the figures as read, are in `runs/round45_logs/lookup_cold.md` (K numbers) and `runs/round45_logs/lookup_materials.md` (item numbers). The round 44 notes are in `runs/round44_logs/lookup_cryo.md` (C numbers).

- **[F1]** NIST Chemistry WebBook, SRD 69, Thermophysical Properties of Fluid Systems: hydrogen (normal) and parahydrogen. Equation of state: J. W. Leachman, R. T Jacobsen, S. G. Penoncello, E. W. Lemmon, "Fundamental Equations of State for Parahydrogen, Normal Hydrogen, and Orthohydrogen", J. Phys. Chem. Ref. Data 38(3), 721-748 (2009), DOI 10.1063/1.3160306. https://webbook.nist.gov/cgi/fluid.cgi?ID=B5000001&Action=Page . Opened (K2).
- **[F2]** NIST Chemistry WebBook, the same database: nitrogen. Equation of state: R. Span, E. W. Lemmon, R. T Jacobsen, W. Wagner, A. Yokozeki, "A Reference Equation of State for the Thermodynamic Properties of Nitrogen for Temperatures from 63.151 to 1000 K and Pressures to 2200 MPa", J. Phys. Chem. Ref. Data 29(6), 1361-1433 (2000), DOI 10.1063/1.1349047. https://webbook.nist.gov/cgi/fluid.cgi?ID=C7727379&Action=Page . Opened (K1).
- **[F3]** NIST Chemistry WebBook, species pages: molar masses of H2, N2, O2 and H2O, and the enthalpy of formation of liquid water. https://webbook.nist.gov/cgi/cbook.cgi?ID=C7732185&Units=SI&Mask=2 . Opened (K3).
- **[F4]** NIST, "CODATA Value: molar gas constant", 2022 CODATA recommended values. https://physics.nist.gov/cgi-bin/cuu/Value?r . Opened (K4).
- **[F5]** I. Korolov and Z. Donko, "Breakdown in hydrogen and deuterium gases in static and radio-frequency fields", arXiv:1512.08726 (2015); journal reference as given by the other helper and not checked: Physics of Plasmas 22, 093501 (2015), DOI 10.1063/1.4929858. https://arxiv.org/pdf/1512.08726 . Opened (K5). The left branch was read from its Figure 2, good to 5 to 10 percent.
- **[F6]** A. V. Khrabrov, D. J. Smith, I. D. Kaganovich, "Modeling the low-pressure high-voltage branch of the Paschen curve for hydrogen and deuterium", arXiv:2404.01187 (2024). https://arxiv.org/pdf/2404.01187 . Opened (K6).
- **[F7]** V. A. Lisovskiy, S. D. Yakovin, V. D. Yegorenkov, "Low-pressure gas breakdown in uniform dc electric field", J. Phys. D: Appl. Phys. 33 (2000) 2722-2730. https://ekhnuir.karazin.ua/bitstreams/42ca169e-3f8c-4e43-bfd9-597665c3bcbc/download . Opened (K7).
- **[F8]** U.S. Department of Energy, "Hydrogen Shot: Water Electrolysis Technology Assessment", M. Hubert, A. M. Esposito, D. Peterson, E. Miller, J. Stanford, December 2024. https://www.energy.gov/sites/default/files/2024-12/hydrogen-shot-water-electrolysis-technology-assessment.pdf . Opened (K10; item 10 A).
- **[F9]** M. Gardiner, "Energy requirements for hydrogen gas compression and liquefaction as related to vehicle storage needs", DOE Hydrogen and Fuel Cells Program Record 9013, 2009. https://www.hydrogen.energy.gov/pdfs/9013_energy_requirements_for_hydrogen_gas_compression.pdf . Opened (item 10 B).
- **[F10]** European Commission CORDIS, "Final Report Summary - IDEALHY (Integrated Design for Efficient Advanced Liquefaction of Hydrogen)", FP7 grant 278177. https://cordis.europa.eu/project/id/278177/reporting . Opened (K13).
- **[F11]** E. Connelly, M. Penev, A. Elgowainy, C. Hunter, "Current Status of Hydrogen Liquefaction Costs", DOE Hydrogen and Fuel Cells Program Record 19001, 2019. https://www.hydrogen.energy.gov/pdfs/19001_hydrogen_liquefaction_costs.pdf . Opened (K11). Existing liquefiers 10 to 20 kWh/kg; a cross-check of [F9].
- **[F12]** C. Arnaiz-del-Pozo, I. Lopez-Paniagua, A. Lopez-Grande, C. Gonzalez-Fernandez, "Optimum Expanded Fraction for an Industrial, Collins-Based Nitrogen Liquefaction Cycle", Entropy 22(9), 959 (2020), DOI 10.3390/e22090959. https://pmc.ncbi.nlm.nih.gov/articles/PMC7597247 . Opened (K14). A simulation, not a plant.
- **[F13]** DuPont, "DuPont Kapton Summary of Properties", K-50102-5 (2017). https://static.elitesecurity.org/uploads/4/0/4056124/DEC-Kapton-summary-of-properties.pdf (a mirror of the bulletin). Opened (K15).
- **[F14]** E. J. Hughes and J. L. Rutherford, "Determination of Mechanical Properties of Polymer Film Materials", The Singer Company, Kearfott Division, NASA-CR-147115 (1975). https://ntrs.nasa.gov/citations/19760015291 . Opened (K16).
- **[F15]** A. Li, R. Vallabh, P. D. Bradford, A.-F. M. Seyam, "Textile Laminates for High-altitude Airship Hull Materials - a review", Journal of Textile and Apparel, Technology and Management 11(1), 2019. https://jtatm.textiles.ncsu.edu/index.php/JTATM/article/download/14767/6869/55067 . Opened (K18).
- **[F16]** NASA Technical Handbook NASA-HDBK-4006A, "Low Earth Orbit Spacecraft Charging Design Handbook", 2018. https://standards.nasa.gov/sites/default/files/standards/NASA/A/0/nasa-hdbk-4006a.pdf . Opened (item 7 A).
- **[F17]** NASA Technical Standard NASA-STD-4005, "Low Earth Orbit Spacecraft Charging Design Standard", 2007. https://standards.nasa.gov/sites/default/files/standards/NASA/A/0/Historical/nasa-std-4005.pdf . Opened (item 7 B).
- **[F18]** V. Parma, "Cryostat Design", CERN-2014-005, pp. 353-399, DOI 10.5170/CERN-2014-005.353, arXiv:1501.07154. Opened in round 44 (C3), not opened again.
- **[F19]** J. G. Hust, "Thermal Conductivity of Glass Fiber/Epoxy Composite Support Bands for Cryogenic Dewars, Phase II", NBSIR 84-3003 (1984). https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nbsir84-3003.pdf . Opened in round 44 (C11), not opened again.
- **[F20]** M. B. Kasen, "Cryogenic properties of filamentary-reinforced composites: an update", in NBSIR 80-1627 (1980); and R. P. Reed, J. D. McColskey (eds.), "Composite Struts for SMES Plants", NISTIR 5024 (1994). Opened in round 44 (C18, C19), not opened again. The 1,100 MPa is for E-glass at room temperature and is UNVERIFIED for a band in the cold, as round 44 says.
- **[F21]** M. Melaina, M. Penev, B. Zavell, A. Khanal, M. Koleva, "Water Use in Hydrogen Production", DOE Program Record 25003, 2026. https://www.energy.gov/documents/record-25003-water-use-hydrogen-production . Opened (item 10 C). A cross-check of the water figures.
- **[F22]** P. B. Tamarona, R. Pecnik, M. Ramdin, "Viability assessment of large-scale Claude cycle hydrogen liquefaction: A study on technical and economic perspective", International Journal of Hydrogen Energy (2024), DOI 10.1016/j.ijhydene.2024.06.021. https://repository.tudelft.nl/file/File_33afbb05-417a-4605-9b96-e4cab6585bc3 . Opened (K12). A cross-check of the liquefaction figures.

NOT FOUND, and what rests on each: tape A's limit at 65 to 77 K (every nitrogen figure); the low-pressure limit of 3 kV in nitrogen (the nitrogen line of item 3); a measurement at 3 kV in hydrogen (the 0.40 to 0.48 Pa m is bracketed); the gas density at 700 km (not needed, it is below the 500 km figure); a measured power for a working nitrogen liquefier (the day's MWh for nitrogen); film strength at 20 K and hydrogen through cold film (the bladder kept at 20 K); an opened source for a Vectran or Kevlar bladder laminate (the Zylon laminate stands in).

## Files

- `tools/round45_ladder_check.py`: the ladder wave by wave (class `Ladder`), parts CHK, B, A, C, D, ERUN, E, G. `python tools/round45_ladder_check.py` runs them all; the launch on the ladders (ERUN) takes about 50 minutes the first time and is kept.
- `tools/round45_cold_and_heaviest.py`: parts F1 to F6 and G5.
- `docs/round45_derivations_2026-12.md`: formulas L1 to L8 and V1 to V12.
- `runs/round45_logs/`: `partCHK_checks.txt`, `partB_force.txt`, `partA_load_path.txt`, `partC_heat.txt`, `partD_other_conductors.txt`, `partE_sled_in_time.txt`, `partG_what_it_comes_to.txt`, `partF1` to `partF6`, `partG5_heaviest.txt`, each with its json; `lookup_materials.md` and `lookup_cold.md` (the lookup helpers' notes); `section_F_G5.md` (the helper's sections as delivered).
