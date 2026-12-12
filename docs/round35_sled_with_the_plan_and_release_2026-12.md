# Round 35: the gap at the sled with the plan in it, the release, and a launch that does not go to plan

December 2026. Report only: nothing here is written into the book. Brief: `Vol_III/Claude_Code_instructions_round35_sled_with_the_plan_and_release_2026-12-12.md` (Parts A to G), with the addition of 13 December from the book session (other cables, the casing copying fully, the safe answer to a failed stretch of track). Tool: `tools/round35_plan.py`. Derivations: `docs/round35_derivations_2026-12.md` (T1 to T12). Logs: `runs/round35_logs/`.

Every result is marked SIM (a run of a particle model), FORMULA (worked out, with its derivation) or ASSUMED.

PLAIN_ANSWER


## How this round's runs are set up

Five things are new against round 34.

**1. The pair on a straight stretch (FORMULA T1).** Round 34 worked out the ring's planned movement shape by shape around the ring. For the fine straight model the same thing is written for a straight stretch. It comes out simple. With the gap held, the cable and the casing obey one equation, and a push that travels with the sled leaves a path that is straight ahead of the sled and straight behind it, with a corner of (the sled's push) / (m_c U^2 + m_k V^2 - T) at the sled. The fine model is given this path as the reference of its law, the casing's own share in the commanded support (6.5% of the pull at 30 km/s turns the casing itself), and a start in the steady state that travels with the sled. Nothing else in the fine model is changed: 20 m masses, the bearing of 1e7 N/m^2, the 10 km sled with the spacecraft on its last 124 m, the tracks commanded ahead over 75 ms as in Section 7.7.

**2. One fact about the pair that the round turns on (FORMULA T1).** The same equation says that the cable and the casing together cannot carry a wave. A wave of the pair would need a speed c with m_c (c - v)^2 + m_k c^2 = T, and with the book's figures there is none. Every shape of the pair travels with the cable at 7,928 m/s over the casing and either grows or dies, at 1,172 m/s times its wavenumber. The pair would carry waves if the casing weighed less than 9,530 kg/m. It weighs 12,000. This is the growing motion of round 32 seen from the straight stretch, and it has a plain consequence: with the gap held, a change in the sled's push cannot be carried away as a wave. Either it is known ahead and the ring leans into it before it happens, or the casing and the cable part. Parts B, C and D are the three cases of that.

**3. A release in the fine model (FORMULA T2).** The pair's answer to a pull that stops at a known moment has a closed form for each wavelength: before the release only the growing motion, at just the size that leaves nothing growing afterward, and after it the new steady shape and the dying motion. The fine model is given this as its reference, with the cable arriving at the model's end on that path.

**4. The release on the plan's time grid (ring model).** The ring's plan is kept on a grid of 1 s. The release is a step in the sled's push, so the planned acceleration jumps there. Round 34 read the plan straight across the jump, which smeared the step over a second. In this round the release falls on a point of the grid and the acceleration is read from the right side of it. I expected this to explain part of round 34's release figure. It does not: the figure is the same to 0.2 mm either way (Part B item 2). The correct reading is kept all the same.

**5. A launch that leaves its plan, and a plan put right (FORMULA T4).** The sled can let the spacecraft go early, lose its power, be heavier than planned or run late. The controllers hold the old plan until a stated moment. From then on the plan is the old one plus the bounded answer to what the sled now does, less what the ring could not have done before it was told. The part of that shortfall that dies by itself is left to die. The part that grows is taken out over 300 s or its own growth time, and that takes force from outside the pair: the lines for the shapes of up to 20 waves, the gap for the rest.

**Where the ring runs start.** The plan leans into the coming of the sled's weight for well over an hour (the off-center shape grows by e in 1,000 s). So every ring run starts from an unloaded ring at rest 9,000 s before the weight begins to come on, as in round 34. The loaded sled then comes on over 30 minutes and stands 10 minutes before the launch (round 34: 3 hours). The push is spread over 185 km as in round 34, and "away from the sled" has round 34's meaning (more than 10 masses, 620 km on the ring of 720 masses).

**What each model shows.** As in round 34: the ring model (masses 62 km apart, or 31, 15 and 8 km) shows the whole ring, the lines and the long shapes. The fine straight model (20 m) shows the sled, the bearing and the first seconds near an event, out to a few hundred kilometers. They now overlap (Part A item 3).

## Part A. The straight model with the plan in it

### 1. The gap error at the spacecraft, along the sled and behind it (SIM, log `partA1_fine_model_with_the_plan.txt`)

The design sled passes over the fine straight stretch at a fixed speed, against the cable's travel. The reference of the law is the pair's planned path (T1), the commanded support carries the casing's own share, and the run starts in the steady state that travels with the sled.

Largest gap error off the plan during the pass, in millimeters:

| Sled over the casing | At the spacecraft | Along the sled | 0 to 10 km behind | 10 to 30 km | 30 to 60 km | 60 to 100 km | 100 to 250 km | 250 to 600 km |
|---|---|---|---|---|---|---|---|---|
| 1 km/s | 0.006 | 0.002 | 0.007 | 0.004 | 0.004 | 0.004 | | |
| 10 km/s | 0.003 | 0.001 | 0.002 | 0.002 | 0.001 | 0.001 | 0.001 | |
| 20 km/s | 0.022 | 0.001 | 0.020 | 0.009 | 0.003 | 0.003 | | |
| 30 km/s | 0.053 | 0.002 | 0.050 | 0.017 | 0.007 | 0.005 | 0.003 | 0.003 |

("Behind" is counted from the end of the commanded zone. The last two columns are from the longer stretches of item 2.)

- **The gap is held inside 15 mm everywhere, by a factor of about 300.** The largest error is 0.05 mm, at the spacecraft and just behind it at 30 km/s. Along the 10 km of the sled it is 0.002 mm, and from 100 km behind the sled on it is 0.003 mm.
- **The 0.05 mm is the model's own step.** With half the time step it is 0.013 mm, and with 10 m masses it is 0.013 mm.
- **What the tracks do is unchanged from round 33.** The casing moves in the gap by plan under the spacecraft, 15.3 mm at 30 km/s, which is the 15 mm that round 33 already reported against Table 7.6. The tracks pull 318 kN/m at the most, inside the 574 kN/m of a compensation pair, and the law adds 34 kN/m of its own for a few milliseconds as the spacecraft's edge passes.
- **Behind the sled the pair moves as planned, and it does not come back.** At 30 km/s the casing 600 km behind the sled has moved 4.5 m outward with the cable, on a straight line that leaves the old path at 7.61 microradians, and the gap there is right to 0.003 mm. This is the corner of round 34's S1 with the real sled on it.

**Where round 33's 0.1 to 0.3 m came from.** The same pass from the same start with round 33's reference (the path of a cable alone) and its support:

| Sled over the casing | At the spacecraft | 0 to 10 km behind | 10 to 30 km | 30 to 60 km | 60 to 100 km |
|---|---|---|---|---|---|
| 1 km/s | 0.03 | 0.08 | 0.16 | 0.27 | 0.34 |
| 10 km/s | 0.13 | 0.66 | 1.3 | 2.1 | 2.5 |
| 20 km/s | 0.69 | 3.6 | 7.2 | 11 | 13 |
| 30 km/s | 1.2 | 6.3 | 13 | 20 | 24 |

The error grows with the distance behind the sled, 0.25 mm for each kilometer at 30 km/s. The cable alone turns by 8.14 microradians where the pair turns by 7.61, and the law shows a third of a reference's error in the gap (T1). That part was the casing's share, which round 34 put in and which took off a tenth. The other nine tenths of round 34's 136 to 346 mm were the push being switched on and off inside the model: a start from rest is a change that the pair cannot carry away as a wave (T1), and the cable-alone reference could not know what the pair then did. With a start in the steady shape there is no such change.

### 2. The push switched on and off at the ends of the track: removed by starting in the steady shape (SIM, same log)

I chose the start from the steady travelling shape, and not only a longer stretch, because of T1: a push that is switched on has no small answer however long the stretch is. In the steady shape the sled is on the casing from the first step to the last, the path behind it is already the straight line of the corner, and nothing is switched.

That the answer does not depend on the stretch's length, at 30 km/s (mm):

| Stretch | Sled starts | At the spacecraft | 0 to 10 km behind | 30 to 60 km | 60 to 100 km | 100 to 250 km | 250 to 600 km |
|---|---|---|---|---|---|---|---|
| 130 km | 25 km from the far end | 0.053 | 0.050 | 0.007 | 0.005 | | |
| 250 km | 25 km from the far end | 0.053 | 0.050 | 0.007 | 0.005 | 0.003 | |
| 250 km | 100 km from the far end | 0.053 | 0.050 | 0.019 | 0.021 | 0.020 | |
| 640 km | 25 km from the far end | 0.053 | 0.050 | 0.007 | 0.005 | 0.003 | 0.003 |
| 640 km, bearing 3e6 N/m^2 | 25 km from the far end | 0.046 | 0.051 | 0.005 | 0.005 | 0.003 | 0.003 |

The figures at and near the sled are the same to the last digit on 130, 250 and 640 km. Far behind the sled they are a few thousandths of a millimeter in every case, and 0.02 mm where the run starts with 100 km of moved casing behind the sled, which is the start itself (the steady shape is put on the model's masses from the formula). At 10 km/s the two 250 km runs give 0.001 to 0.003 mm. A bearing three times softer changes nothing. A bearing three times stiffer could not be run: the model is not stable at that stiffness with its step, so the stiffness was swept downward only.

### 3. Joined to the ring model (SIM, Part B item 2 and this part)

The two models now overlap. The fine model reaches 600 km behind the sled. The ring model's "away from the sled" starts at 510 to 620 km, and its "near the sled" is everything closer.

| Model | Masses | Gap error near the sled, launch up to 10 min before the release | away from the sled |
|---|---|---|---|
| Ring | 62 km apart (720) | 9.3 mm | 2.65 mm |
| Ring | 31 km (1,440) | 3.1 mm | 0.98 mm |
| Ring | 15 km (2,880) | 0.83 mm | 0.33 mm |
| RING_5760 |
| Fine straight model, real sled and bearing | 20 m | 0.05 mm at the spacecraft, 0.003 to 0.02 mm from 30 to 600 km behind | |

- **They agree in the sense that the ring model's figure goes to the fine model's as its masses get closer.** Each halving of the spacing takes the ring's figure down by a factor of about three, near the sled and away from it. Round 34's "2 to 4 mm near the sled" was the 15 km ring's figure with the minutes of the release in it. Up to ten minutes before the release the same ring gives 0.8 mm near the sled and 0.3 mm away from it.
- **Where they overlap the fine model is the one to believe.** It has 750 masses where the ring model at its finest has one, and the real bearing. Its figure there is 0.003 mm.
- **So the ring's 2 to 4 mm was the ring model's own.** Behind the sled the gap is held to hundredths of a millimeter in the model that has the sled, the bearing and the plan together. This closes the first open point of round 34.

One thing the join rests on: near the sled the ring's plan has to be the straight stretch's plan plus a straight line. The ring's long shapes are straight over a few hundred kilometers to a part in 10^4 (a shape of 12 waves bends by 0.7 m over 3,700 km), and a straight line added to the path changes nothing in the fine model, so this holds.

### 4. The track's own periods (FORMULA T8; SIM, log `partA4_track_periods.txt`)

The question from round 34: the ring model's masses made a false ripple because the sled crossed them in step with the cable's short waves. The real track repeats too, every 25 m (a compensation coil) and every 500 m (a LIM site). Does that matter?

**By formula.** A track that repeats every p meters turns a part of the sled's pattern of wavelength p (V + w) / w into a force that runs with the cable at one of the cable's own wave speeds w. At 30 km/s that is 91 to 144 m of pattern for the 25 m coils and 1.8 to 2.9 km for the 500 m sites. The commanded zone is 2,250 m long with ends of 300 m. It has next to nothing at 100 m, so the coils cannot feed a wave. It does have content at 2 km, so the LIM sites can, into cable waves of 600 to 690 m. The size by formula, for a tenth of the zone's pull: 0.06 mm.

**In the fine model.** The pass of item 1 with a track that is not the same everywhere, and a plan that knows nothing of it. Largest gap error off the plan (mm):

| Track (30 km/s unless noted) | At the spacecraft | Along the sled | 0 to 10 km behind | 10 to 30 km | 30 to 100 km |
|---|---|---|---|---|---|
| Even | 0.05 | 0.002 | 0.05 | 0.02 | 0.007 |
| Support the same along each 25 m coil (5 m masses; even track there: 0.005 / 0.010) | 0.14 | 0.03 | 0.20 | 0.02 | 0.006 |
| The same at 10 km/s | 0.08 | 0.006 | 0.11 | 0.002 | 0.001 |
| 5 t more casing on 20 m every 500 m (ASSUMED) | 0.36 | 0.007 | 0.25 | 0.02 | 0.03 |
| 20 t more on 20 m every 500 m (ASSUMED) | 1.4 | 0.03 | 1.0 | 0.06 | 0.09 |
| 20 m of track every 500 m give half of the commanded pull, the law still acts there (ASSUMED) | 12.5 | 2.7 | 11.9 | 0.26 | 0.10 |
| 20 m every 500 m give none of the commanded pull, the law still acts there (ASSUMED) | 25.1 | 5.5 | 23.8 | 0.53 | 0.19 |
| The same at 20 km/s | 14.8 | 2.3 | 14.5 | 0.16 | 0.13 |
| The same at 10 km/s | 4.4 | 0.4 | 4.3 | 0.06 | 0.06 |

- **A sled that crosses the track's periods in step with a wave of the cable does not matter.** What stays behind the sled, where a wave that had been fed would show, is 0.02 to 0.5 mm in every case, the most extreme one included. The coils' 25 m do nothing (0.1 to 0.2 mm, and that is at the sled, not behind it).
- **What does show is local and has nothing to do with being in step.** If a piece of casing is heavier than the plan thinks, the spacecraft's kick moves it less than planned: 20 t more on 20 m is 8% more mass there and 8% of the planned 15 mm, 1.4 mm. The plan has to carry the casing's real mass along the ring, which it can.
- **A stretch of track that does not give its commanded pull under the spacecraft is another matter.** If 20 m of compensation track give none of the pull that is commanded ahead while the plan thinks they do, the casing there gets the spacecraft's kick and no planned pull back. In these runs the law still acts on those 20 m, and it catches the casing with 408 kN/m of its own, inside the tracks' rating. The gap error there is 25 mm at 30 km/s, 15 mm at 20 km/s and 4 mm at 10 km/s. That is over the 15 mm line at the top speed, at one place, once.
- **This is a coil that misses its command, not a dead coil.** A stretch that gives no force at all, with no law either, is taken up in Part D (the addition's item 3). It is a much harder case.

The mass at a LIM site and the share of support that a site lacks are ASSUMED (the book gives the spacing of the sites, not what a site weighs or interrupts). They are swept above.

## Part B. The release

### 1. The planned release in the fine model (FORMULA T2; SIM, log `partB1_release_in_the_fine_model.txt`)

The design sled runs at a fixed speed over a fine stretch of 400 km and lets the spacecraft go 3 s into the run. The release is in the plan. The reference is the steady path of the loaded sled plus the pair's bounded answer to the loss of the spacecraft's pull (T2), and the cable arrives at the model's end on that path. The tracks are commanded for the spacecraft only on the casing that the spacecraft will really pass over: the zone that is commanded ahead stops at the place of release. What that changes for the cable is worked out ahead and is part of the plan.

**The wave that the plan sends toward the sled.** In the model's 400 km the release's part of the reference looks like this at 30 km/s (m, casing and cable together, counted from the steady path of the loaded sled):

| Time against the release | 50 km ahead of the place of release | 20 km | 10 km | 5 km | at the place | 5 km behind | 10 km | 20 km | 50 km |
|---|---|---|---|---|---|---|---|---|---|
| 2 s before (sled 60 km short of the place) | 0.69 | 0.54 | 0.18 | 0.08 | 0.03 | 0.00 | 0.00 | 0.05 | 0.47 |
| 1 s before | 0.66 | 0.75 | 0.52 | 0.28 | 0.14 | 0.06 | 0.01 | 0.00 | 0.33 |
| 0.2 s before | 0.62 | 0.85 | 0.75 | 0.62 | 0.34 | 0.16 | 0.07 | 0.00 | 0.23 |
| 0.2 s after | 0.60 | 0.88 | 0.82 | 0.73 | 0.55 | 0.26 | 0.12 | 0.01 | 0.18 |
| 1 s after | 0.53 | 0.87 | 0.85 | 0.80 | 0.71 | 0.56 | 0.31 | 0.06 | 0.10 |
| 3 s after | 0.16 | 0.62 | 0.70 | 0.72 | 0.72 | 0.70 | 0.66 | 0.46 | -0.02 |

("Ahead" is the side the sled is going to, which is the side the cable comes from. A straight line in place and time is taken out, since the pair keeps one by itself.) Before the release a rise of most of a meter sits ahead of the place of release and runs in with the cable, at 7.9 km/s. It reaches the place as the spacecraft leaves and then passes on behind with the cable. This is round 34's wave seen close up. Over 1,000 km and half a minute it is the 29 m of round 34, and over the model's 400 km and a few seconds it is under a meter. The casing and the cable make it together.

**The gap error.** Largest gap error off the plan (mm):

| Sled over the casing | Spacecraft's pull that goes | Before the release: at the spacecraft, elsewhere | After it: at the sled | within 5 km of the place of release | elsewhere behind the sled | Tracks' largest pull | of which the law adds |
|---|---|---|---|---|---|---|---|
| 10 km/s | 38 MN | 0.003, 0.04 | 0.15 | 0.04 | 0.19 | 54 kN/m | 4 kN/m |
| 20 km/s | 258 MN | 0.02, 0.16 | 0.53 | 0.19 | 0.59 | 188 kN/m | 25 kN/m |
| 30 km/s | 618 MN | 0.05, 0.28 | 0.80 | 0.44 | 0.86 | 318 kN/m | 60 kN/m |
| 30 km/s, stretch of 250 km | 618 MN | 0.05, 0.23 | 0.58 | 0.44 | 0.59 | 318 kN/m | 34 kN/m |

- **The step of 618 MN at 30 km/s passes with 0.9 mm of gap error, at the sled and behind it.** Before the release, while the wave of most of a meter is running in, the gap error is 0.05 mm at the spacecraft and 0.3 mm at the model's edge. After it a small packet of 0.3 to 0.9 mm travels off behind the sled with the cable, and that is all.
- **What makes the 0.9 mm** is the 75 ms around the release in which the tracks ahead of the place of release do not pull for a spacecraft that will not come. The cable is planned 7 mm off the reference for that moment, the casing 15 mm in the gap as in any pass, and the model follows both to under a millimeter.
- **The tracks stay inside their rating** (318 of 574 kN/m).
- The 250 km stretch gives 0.6 mm, the 400 km stretch 0.9 mm. The difference is the model's edge, where the cable is put onto the plan as it arrives.

So in the model that has the real sled, the real bearing and the plan, the planned release of the heaviest launch is no event for the gap. What it asks is that the release comes when planned. Part D is about when it does not.

B2_PENDING

### 3. Keeping the LIMs' hold inside 1.605 N/m (SIM, 1,440 masses, log `partB34_gentler_plan_and_other_launches.txt`)

Round 34's plan asks the LIMs' hold along the ring for 1.88 N/m at the release, where the LIMs give 1.605 N/m. Two things came out.

**Holding the LIMs to their limit costs nothing in the gap.** In item 2 the same launch was run with the hold allowed 5 N/m and with the hold cut off at 1.605 N/m. The gap figures are the same in every column. The LIMs ask for 1.88 N/m for a short time at the release, they give 1.605, and the gap does not see the difference.

**A softer hold stays inside the limit with room to spare.** The wave that the release sends around the ring is as steep as the spacecraft's pull makes it. A plan cannot make it less steep without lines. What loads the LIMs is how hard they hold the casing in its place along the ring while that wave passes. So the hold was set softer, in the plan and on the ring alike:

| LIMs' hold along the ring | Most the LIMs give, N/m | Gap error within a minute of the release, away from the sled (near it), mm | Casing slides along the ring: around the release | in the launch before |
|---|---|---|---|---|
| As in round 33 (0.1 N/m^2 and 69 N s/m^2) | 1.605 (the limit; 1.88 asked) | 8.79 (10.83) | 6.5 m | 5.2 m |
| Half as hard | 1.275 | 8.78 (10.83) | 11.1 m | 10.7 m |
| A quarter | 0.818 | 8.78 (10.83) | 18.5 m | 22.6 m |
| A tenth | 0.615 | 8.89 (10.94) | 31.5 m | 51.3 m |

With the hold half as hard the LIMs stay a fifth under their limit through the whole launch and its release. The cost is that the casing slides 11 m along the ring in place of 6.5 m. The gap is the same to a hundredth of a millimeter. Whether 11 m of slide suits the reaction lines of Section 11.6 is for the book. The gap does not ask for a change either way.

### 4. The crewed limit and the fast Mars launch (SIM, 1,440 masses, same log)

Scaling from the heavy launch by the size of the pull was tried first and is not sound: for each MN of pull that goes at the release, the lighter launches show about twice the heavy launch's gap error, because the speed at the release and the time the launch takes are different. So both were run, each with its own plan.

Largest gap error away from the sled (near the sled in brackets), mm:

| Launch | Release over the casing | Spacecraft's pull that goes | Launch up to 10 min before the release | 10 to 1 min before | Within a minute of it | 1 to 10 min after | 10 to 20 min after | Line stations | LIMs |
|---|---|---|---|---|---|---|---|---|---|
| Mars, fast transit | 11.5 km/s | 62 MN | 0.98 (3.08) | 1.27 (0.98) | 1.71 (2.27) | 1.48 (0.62) | 1.55 (1.54) | 0.37 MN | 0.71 N/m |
| Crewed limit | 15.8 km/s | 148 MN | 0.98 (3.09) | 2.26 (1.41) | 4.16 (4.41) | 4.84 (1.28) | 4.55 (1.40) | 0.45 MN | 0.85 N/m |
| Cargo, 30 km/s (item 2) | 30.0 km/s | 618 MN | 0.98 (3.09) | 6.27 (2.25) | 8.79 (10.83) | 8.23 (4.23) | 7.18 (3.97) | 1.38 MN | 1.605 N/m (limit) |

- Both lighter launches release inside 5 mm on this ring, with the LIMs at half their limit and the line stations under 0.5 MN.
- The first column is the same for all three because it is the same thing: the loaded sled coming onto the ring and the first minutes of the launch.
- These are figures of the 1,440-mass ring. Item 2 shows how the heavy launch's figure moves with the ring's fineness, and the lighter launches will move the same way.

## Part G. Paul's statement of 12 December: lines that take the outward pull to the ground

Paul's words: "But the anchor lines absorb the upward deflection. They use actuators. They act at both microsecond precision and with exact knowledge of what is coming, so they should be able to completely counteract deflection. I am pretty sure this is a problem with the simulations. Moving an outward force down is easy. The downward forces do not have the same advantage."

The short answer first. The lines can do what Paul says: with actuators and exact knowledge they can hold the ring still against a launch, as closely as wanted. The check found no error in round 34's physics, and timing is not what limits them. What the check did find is that round 34's sizes were the wrong sizes for the question. They were worked out for zones of fixed length and for the heaviest launch, and its "real line about twice" was a guess. With the zone chosen for a stated limit on the casing's movement, and with the real tapered line, the line needed for the ordinary launches of Table 10.1 is about what the book's anchor system already weighs. Only the crewed limit and the 30 km/s cargo launch need more. So Paul's sentence is right for every launch but the two heaviest, and round 34 did not show that.

### 1. Round 34 Part C checked (FORMULA T5, S5 to S7; log `partG1_lines_to_the_ground.txt`)

I went through S5 to S7 and the zone runs again from the start.

**What stands.**

- A reel at the top of a line makes the pull at once, with no wait for the ground (S5, and the chain of masses and springs of round 34). A reel on the ground run 40.8 s ahead does the same with half the speed. So actuators and foreknowledge remove every limit of timing. Paul is right about that, and round 34 said so.
- A line pulls with its tension, and its tension is its cross-section times its stress. That is the same whether the pull is made slowly by stretch or at once as a wave. So for the pull that has to reach the ground through a line, the line cannot be less than (pull) / (stress swing), however it is timed. Timing and foreknowledge decide when and where a line pulls. They do not let it pull harder. I looked for an arrangement that gets under this and found none: a mass in the line or in the force spreader cable gives the impulse back (S6), a pull made ahead of the sled or after it moves the ring in the meantime by the same rule as a longer zone, and the ring's own inertia is already used, since it is what lets the zone be longer than the sled.
- The zone runs of round 34 Part C item 3 are sound: lines that pull down with the sled's pull in a zone at the sled hold the ring still, and the dip they leave is F Z / (8 D).

**What made round 34's lines heavier than they need be.**

1. *The zone length was not chosen for a limit.* Round 34 gave 100, 400 and 1,000 km. For a casing that is to stay within X of its circle the zone may be 8 D X / F long (T5), and the pull for each meter of ring is then F^2 / (8 D X). For the heaviest launch and 1 m that is 1,051 km, so round 34's 1,000 km row was close. But the zone grows as the launch gets lighter: 2,754 km for the fast Mars launch and 4,783 km for a transfer to geosynchronous orbit. Round 34's line for the fast Mars launch (12 to 151 kg/m, in its table for statement 13) was for a 1,000 km zone and is 2 to 20 times too heavy.
2. *"Within a meter" can mean a meter to either side.* Then the zone is twice as long and the lines half as heavy.
3. *The columns for a swing of 1 and 2 GPa do not apply to a tapered line.* Round 34 took them because an even line has only 2 GPa left over its own weight. A tapered line has the whole 12.5 GPa left at its ground end (item 2). Only the 12.5 GPa column counts, and with it the reels and powers of that column.

**What made them lighter than they are.** The 12.5 GPa column was for an even line whose own weight is not counted, 0.0952 kg for each newton. The real line is 0.151 kg/N (item 2). That is 1.59 times, where round 34 guessed twice.

**The single fact that sets the size:** a line can pull no harder than its cross-section times its working stress, and to keep the ring within a distance X of its circle the sled's whole pull has to go down the lines that are within 4 D X / F of the sled at that moment. For the heaviest launch and 1 m that is 525 km to either side of the sled.

**The least line that holds the ring to its circle** depends on what "to its circle" allows. With no movement at all, the lines under the 10 km sled carry everything: 127 kN/m and 19,100 kg/m of line. With the casing within 1 m: 182 kg/m. Within 1 m to either side: 91 kg/m. Within 10 m: 18 kg/m. With only the mean radius held: 4.3 kg/m. These are for the heaviest launch. The table of item 3 has the others.

### 2. The real line in place of the estimate (FORMULA T6; SIM of one line, log `partG2_wave_in_a_tapered_line.txt`)

A line from the ground to the ring carries its own weight and, on top of it, a pull at the ground end that swings between nothing and S. The lightest such line has the working stress everywhere at the moment of the largest pull. Its cross-section grows upward as exp(rho Phi(z) / sigma), Phi the work against gravity from the ground to the height z, and is 2.31 times as large at the ring as at the ground.

| Line | kg for each N of swing | Top against ground | Hangs on the casing when eased | Reel at the top, whole swing |
|---|---|---|---|---|
| Even, own weight not counted (round 34's tables) | 0.0952 | 1 | | 17.5 km |
| Even, carrying its own weight (10.46 GPa at the top, 2.04 GPa left) | 0.585 | 1 | | |
| **Tapered, slow swing (longer than 82 s), slack at the ground when eased** | **0.151** | 2.31 | 1.31 N for each N | 11.7 km |
| Tapered, a tenth of the swing kept at the ground when eased | 0.166 | 2.31 | 1.54 N/N | 10.6 km |
| Tapered, a quarter kept | 0.189 | 2.31 | 1.89 N/N | 9.4 km |
| Tapered for a fast swing (a wave), slack when eased | 0.109 | 3.74 | 0.94 N/N | |
| The book's trolley line (15 mm at the ring, 10 mm at the ground, 148 t, 100 t at its lower end) | 0.151 | 2.25 | | |

- **The estimate "about twice" is replaced by 1.59 times: 0.151 kg for each newton of swing.** The slow tapered line that is 15 mm at the ring swings 0.956 MN and weighs 145 t. That is the book's trolley line. So the book already has this line, and every figure below can be read as a number of trolley lines.
- The taper is worth a factor of 3.9 against an even line that carries itself.
- While it is eased, the line still hangs on the casing with its own weight, 1.31 N for each newton it can pull. That weight is always there, and every kilogram on the casing takes 8.6 kg of cable (Section 11.1).
- At other working stresses: 0.214 kg/N at 10 GPa, 0.116 at 15 GPa, 0.079 at 20 GPa.
- **A fast swing needs less line.** A pull that comes and goes in less than the wave's 82 s there and back runs down the line as a wave. In a line that gets thinner downward the wave's force falls as the square root of the cross-section, so the thin end sees less force than the top. A line shaped for that is 0.109 kg/N. I checked the rule with a tapered line of 1,400 masses and springs (SIM): for a pull of 10 s the force at the ground end is 0.521 of the top's against the rule's 0.523. For 35 s it is 0.563, 8% over, and for 80 s it is 0.76, well on the way to the slow line. So the fast line is good for pulls of up to about 20 s, the slow line's 0.151 kg/N is safe for any timing, and the tables use the slow line.
- The same check shows again what the ground end has to do. With a ground end that takes the wave up, the stress at the thin end is 1.9 times the stress change at the top, as designed. With a fixed ground end it is 4 to 10 times, because the wave doubles there and comes back. A line that pulls fast needs the giving ground end of statement 12 of round 34.

### 3. A table by launch class, for the book (FORMULA T5 to T7; mass and profile from `lsm_simulation.py`)

The mass driver simulation was run as it stands for each release velocity of Table 10.1 (`--v_launch`, `--brake`). It carries the 5,000 t spacecraft on the 5,250 t sled in every case, with 83.3 MN and 416 GW. Nothing of the profile is assumed here. The pull at release is F = m ((V + 516 m/s)^2 / R - g).

| Launch | Release, in space | Launch takes | Distance | Pull at release | Mean radius alone: trolley lines, kg/m | Ring still within 1 m: zone, time at one place | pull for each meter | line, kg/m | within 1 m to either side, kg/m |
|---|---|---|---|---|---|---|---|---|---|
| Transfer to geosynchronous orbit | 9.80 km/s | 22.8 min | 7,077 km | 57.5 MN | 60 lines, 0.20 kg/m | 4,783 km, 515 s | 12.0 N/m | 1.8 | 0.9 |
| Transfer to the Moon | 10.50 km/s | 25.6 min | 8,677 km | 78.1 MN | 82 lines, 0.27 kg/m | 3,814 km, 382 s | 20.5 N/m | 3.1 | 1.5 |
| Mars, minimum energy | 11.00 km/s | 27.7 min | 9,966 km | 93.7 MN | 98 lines, 0.32 kg/m | 3,359 km, 320 s | 27.9 N/m | 4.2 | 2.1 |
| Mars, fast transit | 12.00 km/s | 32.2 min | 12,937 km | 127.0 MN | 133 lines, 0.43 kg/m | 2,754 km, 240 s | 46.1 N/m | 7.0 | 3.5 |
| Crewed limit of 3 g | 16.30 km/s | 56.2 min | 32,772 km | 303.2 MN | 317 lines, 1.03 kg/m | 1,719 km, 109 s | 176 N/m | 26.7 | 13.3 |
| Cargo, 30 km/s over the casing | 30.52 km/s | 189.7 min | 222,016 km | 1,267 MN | 1,325 lines, 4.3 kg/m | 1,051 km, 35 s | 1,206 N/m | 182 | 91 |

(All with 10,250 t on the sled. "Trolley lines" are the book's line, 15 mm at the ring, each good for a swing of 0.956 MN. Line masses are for the slow tapered line, 0.151 kg/N. The zone of the cargo launch passes a place in 35 s, where the fast line's 0.109 kg/N would nearly do: 131 kg/m in place of 182.)

For other limits on the casing's movement the line goes as one over the limit:

| Launch | 0.1 m | 0.3 m | 1 m | 3 m | 10 m | 30 m |
|---|---|---|---|---|---|---|
| Geosynchronous | 18 | 6.1 | 1.8 | 0.6 | 0.2 | 0.2 |
| Moon | 31 | 10 | 3.1 | 1.0 | 0.3 | 0.3 |
| Mars, minimum | 42 | 14 | 4.2 | 1.4 | 0.4 | 0.3 |
| Mars, fast | 70 | 23 | 7.0 | 2.3 | 0.7 | 0.4 |
| Crewed limit | 267 | 89 | 27 | 8.9 | 2.7 | 1.0 |
| Cargo, 30 km/s | 1,822 | 607 | 182 | 61 | 18 | 6.1 |

(kg of line for each meter of ring. Where the zone would be longer than the ring, the lines hold the mean radius only and the figure is that one.)

**For which launches the book's present anchor system is enough.** The book gives the anchor system about 5 to 7 kg for each meter of ring.

- To hold the mean radius alone it is enough for every launch, the 30 km/s cargo launch included (4.3 kg/m).
- To hold the ring still within 1 m it is enough for the transfers to geosynchronous orbit and the Moon and for the minimum-energy Mars launch (1.8 to 4.2 kg/m). The fast Mars launch is at the top of it (7.0 kg/m), and comfortably inside if the casing may be a meter to either side (3.5 kg/m).
- It is not enough for the crewed limit (27 kg/m, or 13 kg/m to either side) or the cargo launch (182 or 91 kg/m). Within 30 m it would hold the cargo launch too (6.1 kg/m).

This counts mass only. The book's lines have their own work (the trolley lines carry 100 t each, the reaction lines lean along the ring), and whether their swing is free for a launch is for the book to say. And the lines have to be reeled: a line that is sized for just this pull goes through its whole swing while the zone passes, 11.7 km of line at its top in half the passing time. For the fast Mars launch that is 97 m/s. Lines that are thicker than the pull needs move less in proportion.

So the sentence for Chapter 11, "the number and size of the anchor lines needs to be tailored to the maximum launch capability", holds with these figures: up to a fast Mars launch the lines of the book can hold the ring still to a meter, and beyond that the line goes up with the square of the launch's pull, to 26 times as much for the 30 km/s cargo launch. Holding the ring still is a choice, since the cable carries every one of these launches with no line at all (round 34 and Parts A and B here). Part D asks what the lines buy besides a quiet ring when a launch does not go to plan. The answer there is: little, unless the zone is about 100 km long, which no launch class can have with lines of this weight.

ITEM4

### 5. Down against up (FORMULA T5; figures of rounds 33 and 34)

Paul's last two sentences: "Moving an outward force down is easy. The downward forces do not have the same advantage."

**He is right that there is an advantage, and it has two parts.**

- *Lines can only pull.* A pull outward can be met by lines that stand slack and pull when the sled comes. A load that presses down can be met by lines only if they were pulling already and ease off, so the line has to stand loaded all the time, and the cable has to carry that standing pull as weight.
- *A moving pull is easier to hold than a standing load of the same size.* The line needed is F^2 / (8 D X), and D grows with the square of the speed at which the cable passes the load. One spacecraft's weight of 39.6 MN standing still needs 26 N/m over a zone of 1,500 km to keep the casing within 1 m, 4.0 kg/m of line that stands pulling. The same 39.6 MN moving at 30 km/s over the casing would need 1.2 N/m and 0.18 kg/m, 22 times less.

**What makes the heaviest launch hard all the same is its size.** Its pull is 32 times one spacecraft's weight, and the line goes with the square: 32^2 / 22 = 46 times the standing spacecraft's 4.0 kg/m, which is the 182 kg/m of the table.

**What each takes.**

| | A spacecraft standing (39.6 MN down) | The fast Mars launch at release (127 MN outward, 11.5 km/s) | The cargo launch at release (1,267 MN outward, 30 km/s) |
|---|---|---|---|
| Carried by the cable with no line: corner in the path | 5.3 microradians | 2.9 | 7.6 |
| mean radius | -1.2 m | +3.9 m | +39 m |
| the 48 line stations of round 33 change their pull by | 0.15 MN | under 0.3 MN | 0.3 MN in the launch, 1.4 to 4.2 MN after the release |
| what the controllers have to know | the standing shape, and the load's coming hours or a planned minute ahead | the whole launch ahead, the release minutes ahead | the same |
| Held still within 1 m by lines: line | 4.0 kg/m, standing loaded | 7.0 kg/m, slack until the sled comes | 182 kg/m |
| force on the cable all the time | the lines' standing pull of 26 N/m and their own weight of 35 N/m | the lines' own weight, 60 N/m | the lines' own weight, 1,580 N/m (1.7% of the casing's own 95,000 N/m) |
| what the controllers have to know | where the load is | where the sled is and how hard it pulls now | the same |

The last row is a real difference for a launch that goes to plan. A ring that carries a launch with its cable has to know the whole launch ahead. A ring that is held still by lines in a zone at the sled has to know only where the sled is and how hard it pulls at that moment, which the tracks under the sled measure.

It is not a difference that saves a launch that leaves its plan. Part D ran the unplanned release with lines in a zone at the sled: with a zone of 1,000 km or 400 km the gap is lost as it is without lines, and only a zone of about 100 km keeps the gap error near 20 mm. The lines hold the ring's long shapes. The release is a step at one place, and the part of a step that is shorter than the zone goes into the pair whatever the lines do.

## Part D. A launch that does not go to plan

Paul, 17 November: track failure mostly means an unplanned release. "Before the sled arrives at a failed coil, the sled can be released on an unplanned trajectory." And 9 October, on the casing and the cable: "This is a hard and fast, unnegotiable rule and there cannot even be close calls."

This part puts the two side by side. The gap of Chapter 7 is 100 mm, so a gap error of 100 mm is contact, and the 15 mm line is the one the brief set. The result, said once before the detail: **on the present cable a release that was not planned loses the gap, in both models, whatever the bearing's law, and whether or not the controllers are told at once.** A loss of the motor's power does not. So the safe answer to a fault is to cut the motor and keep the spacecraft on, and the release needs notice. The detail follows, and the addition of 13 December at the end takes up whether this belongs to the present cable.

### 1. An unplanned release at 10, 20 and 29 km/s

**At the sled (SIM, fine model, log `partD1f_unplanned_release_fine_model.txt`).** The design sled runs over the fine stretch with the plan of a sled that keeps its spacecraft, and lets the spacecraft go. Until the controllers know, the tracks pull as if the spacecraft were there. From then on the support is commanded for what is on the track, and the casing that was moved in the gap for a spacecraft that did not come is brought back with the tracks' rated pull. Largest change of the gap on the stretch:

| Release at | Pull that goes | Corner the cable no longer gets | After 0.5 s | 1 s | 2 s | 5 s | Over 15 mm beyond the planned movement at | Contact (100 mm) at |
|---|---|---|---|---|---|---|---|---|
| 10 km/s | 38 MN | 1.03 microradians | 7.9 mm | 13.9 | 22.6 | 42.9 | 1.4 s | 14.6 s |
| 20 km/s | 258 MN | 2.85 | 35.9 mm | 62.1 | 100 | 190 | 0.32 s | 2.0 s |
| 29 km/s | 576 MN | 3.65 | 62.0 mm | 107 | 172 | 326 | 0.21 s | 0.92 s |

- **The gap is lost within a second at 29 km/s and within two seconds at 20 km/s.** At 10 km/s it takes 15 seconds.
- **How soon the controllers learn of it changes almost nothing.** Told at once, after 0.1 s or after 1 s, the figures are the same to a few millimeters after the first half second. In the first tenth of a second the late cases show 27 mm against 19 mm, which is the tracks still pulling for a spacecraft that has gone.
- **Why (FORMULA T3).** The cable that passes the sled after the release is turned less than the plan says, by the pull over D. The pair cannot carry that change away as a wave (T1). With the law as it is, the casing copies two thirds of what the cable then does, and the gap gets the last third: 45 mm for each second at 29 km/s by formula, 27 at 20 km/s, 6 at 10 km/s, with about 60 mm on top at once from the law's riding brake. The runs show just that.
- **No setting of the law holds it.** At 29 km/s, told at once: riding brake off, contact at 1.44 s. Riding brake a third, 1.20 s. Casing copies half in place of two thirds, 0.88 s. Casing copies more (1 / 1.3), 0.94 s. Riding brake off and casing copies more, 1.80 s, the best of them. A bearing three times stiffer could not be run (the model is not stable at that stiffness).
- T3 gives a floor that no law of the bearing alone can get under: the casing's own inertia has to make up what a plan would have leaned into. It is of the order of 9 mm for each second at 29 km/s. The law of round 33 is five to seven times above that floor, and the floor itself is past 15 mm in two seconds.

**On the ring (SIM, 720 masses, logs `partD0_states.txt`, `partD1_unplanned_release_on_the_ring.txt`).** The planned heavy launch runs up to the event (gap error away from the sled 2.65 mm so far, line stations 0.26 MN), then the spacecraft is let go. "Told" means the plan is put right from that moment as in T4. Largest gap error anywhere on the ring, mm:

| Release at | Controllers | 0 to 10 s after | 10 to 60 s | 1 to 5 min | 5 to 15 min | Line stations |
|---|---|---|---|---|---|---|
| 10 km/s (38 MN) | not told | 15.8 | 219 | 495 | 504 | 25 MN |
| | told at once | 1.9 | 55 | 491 | 722 | 13.5 MN |
| | told 1 s late | 2.9 | 53 | 499 | 729 | 13.6 MN |
| | told 10 s late | 15.8 | 136 | 543 | 779 | 13.7 MN |
| 20 km/s (258 MN) | not told | 98 | 786 | 2,069 | 2,185 | 52 MN |
| | told at once | 4.6 | 228 | 2,168 | over 3 m, run stopped | 20 MN |
| | told 1 s late | 18.9 | 247 | 2,207 | over 3 m | 19 MN |
| 29 km/s (576 MN) | not told | 239 | 1,281 | over 3 m | | 28 MN |
| | told at once | 8.6 | 389 | over 3 m | | 15 MN |
| | told 1 s late | 51 | 447 | over 3 m | | 14.5 MN |
| | told 10 s late | 239 | 1,689 | over 3 m | | 13 MN |

- **The gap is lost at all three speeds, told or not.** Telling the controllers at once buys the first ten seconds (2 to 9 mm in place of 16 to 239 mm) and halves the pull at the line stations. It does not save the minute after.
- **Away from the sled and at the sled alike.** After the first ten seconds the largest error is away from the sled in every case. The ring model spreads the sled's push over 185 km and cannot show the first second at the sled. The fine model above shows that part, and it is lost sooner.
- **The line stations pull 13 to 52 MN.** A station of five 15 mm lines is built for 11.3 MN (round 34). So the stations are over their rating too.
- **What the ring could not have done before it was told (T4).** A planned release at 29 km/s would have had the off-center shape leaning by 25 m, the oval by 5.2 m, five waves by 1.6 m, twelve by 0.68 m, twenty by 0.25 m, and all shapes of more than 20 waves by 2.8 m together. At 20 km/s these are 9.7 m, 3.8 m, 1.3 m, 0.37 m, 0.15 m and 1.6 m, and at 10 km/s 9.8 m, 2.5 m, 0.38 m, 0.09 m, 0.03 m and 0.38 m. The lines can supply the force to take out the first twenty. The shapes above twenty the lines do not reach, and that part, 0.4 to 2.8 m, has to go through the gap. That is the loss.

### 2. The motor's power is lost and the sled coasts with the spacecraft on (SIM, 720 masses, log `partD2_power_lost.txt`)

The power goes at 20 km/s. The sled coasts with the spacecraft on it for 5 or 20 minutes and is then braked with the spacecraft on it at the motor's 416 GW. Largest gap error anywhere on the ring, mm:

| Controllers | 0 to 10 s after | 10 to 60 s | 1 to 5 min | 5 to 15 min | 15 to 30 min | Line stations |
|---|---|---|---|---|---|---|
| told at once | 4.7 | 4.8 | 8.3 | 15.9 | 11.9 | 1.4 MN |
| told 10 s late | 4.7 | 5.1 | 8.4 | 18.2 | 15.2 | 1.4 MN |
| told 60 s late | 4.7 | 6.5 | 38 | 54 | 52 | 1.5 MN |
| not told | 4.7 | 6.5 | 94 | 545 | 545 | 38 MN |

(5 minutes of coasting. With 20 minutes the figures are the same to 0.5 mm.)

- **A loss of power is no event for the gap if the controllers are told within about ten seconds.** The gap error stays at 5 mm for the first minute and reaches 16 to 18 mm on this coarse ring, where the planned launch itself shows 5 mm at that speed. The line stations stay at 1.4 MN.
- **Why this is so different from a release.** Nothing jumps. The sled's pull depends on its mass and its speed, and at the moment the power goes both are what they were. What changes is the course from then on, and that is a slow change that the plan can follow once it is told. The shapes of more than 20 waves are short by 5 mm in all, against 1.6 m for the release at the same speed.
- **Told a minute late it is 54 mm, and never told it is half a meter.** So the controllers have to learn of it within seconds, which the motor's own current tells them.
- Whether the sled then coasts 5 minutes or 20 makes no difference.

### 3. What holds the gap when the launch leaves its plan

**A new plan from that moment was tried first, as the brief asked (T4).** It is what "told" means in every table of this part. Working it out is fast: one launch's plan for the ring of 720 masses takes 75 s on this laptop with no care for speed, and the correction for a change takes less, since it is the same sums for the difference of two pushes. The real controllers could hold corrections ready for a release at every second of the launch. So time to make the plan is not the limit. What limits it is T3: no plan that starts at the release can do what a plan known ahead does, on this cable.

**Notice (SIM, logs `partD3_notice_and_zone.txt`, `partD4_zone_told_step_only_long_notice.txt`).** The release at 29 km/s, told ahead by a stated time. Largest gap error anywhere on the ring, mm:

| Told ahead by | From the telling to a minute before | Last minute before | First 5 min after | 5 to 30 min after | Line stations |
|---|---|---|---|---|---|
| 10 s | | 14 | over 3 m | | 15 MN |
| 1 min | | 271 | over 3 m | | 17 MN |
| 5 min | | 993 | 1,691 | 1,712 | 27 MN |
| 10 min | | 615 | 627 | 497 | 14 MN |
| 15 min | 244 | 219 to 230 | 209 to 219 | 133 to 143 | 7.8 to 10.8 MN |
| 20 min | 98 | 54 to 62 | 48 to 59 | 66 to 68 | 6.2 to 8.3 MN |
| 30 min | 26 | 39 to 40 | 34 to 35 | 30 to 31 | 3.8 to 4.5 MN |
| 45 min | 20 | 36 to 37 | 30 to 31 | 22 to 23 | 1.7 to 2.1 MN |
| 60 min | 19 | 37 | 32 | 23 | 1.5 MN |
| 90 min | 20 | 37 | 31 | 23 | 1.4 MN |

(From 15 minutes on, each row holds two runs, with the growing part of the shortfall taken out over 300 s and over 3,000 s. They differ little.)

- **With 45 minutes of notice an early release is a planned release.** The figures then stop changing, and they are at the level of the planned release on this ring of 720 masses (22 to 29 mm away from the sled in item 2 of Part B, which comes down to 3.6 to 9 mm on the finer rings). The line stations are at 1.4 to 2 MN, as in the planned release.
- **30 minutes is nearly as good.** 20 minutes is not (up to 98 mm), and anything under 15 minutes loses the gap.
- **Short notice is worse than none in the minutes before the release.** Told a few minutes ahead, the plan tries to make up in minutes a lean that takes most of an hour, and that takes more force than the gap can pass. Notice has to be long or it should not be acted on.
- **Why 45 minutes.** The plan leans into a release in every shape at that shape's own rate of growth, and the long shapes grow slowly: the off-center shape by e in 1,000 s, the oval in 680 s. With 45 minutes the off-center shape is short by 1.7 m of its 25 m and every shape above 12 waves by under a millimeter.

**Lines in a zone at the sled (SIM, same logs).** Lines that pull down in a zone at the sled with the sled's whole outward pull, as in round 34 Part C item 3. The lines follow the sled as it really is, so they let go when the spacecraft goes. The release at 29 km/s, largest gap error anywhere on the ring, mm:

| Zone | Controllers | 0 to 10 s | 10 to 60 s | 1 to 5 min | 5 to 15 min | Shapes over 20 waves short by |
|---|---|---|---|---|---|---|
| none | told at once | 8.6 | 389 | over 3 m | | 2.8 m |
| 1,000 km | not told | 172 | 801 | 1,385 | 1,371 | |
| 1,000 km | told at once | 6.2 | 315 | 1,760 | 1,847 | 1.8 m |
| 400 km | not told | 51 | 206 | 295 | 296 | |
| 400 km | told at once | 2.1 | 94 | 375 | 378 | 0.43 m |
| 100 km | not told | 3.7 | 14.3 | 19.6 | 19.9 | |
| 100 km | told at once | 0.3 | 6.9 | 24.8 | 24.9 | 0.029 m |

- **Lines in a zone help only if the zone is short.** With lines the casing never felt the sled's pull as a force at one place, so there is less of a step when it goes. But the pair still felt everything that is shorter than the zone. A zone of 1,000 km takes a third off the step and the gap is lost. A zone of 100 km takes 99% off and the gap error is 20 to 25 mm on this ring.
- **A zone of 100 km is not a zone the lines of Part G can make.** It is the 0.1 m column of Part G's table: 1,800 kg of line for each meter of ring for the cargo launch and 70 kg/m for the fast Mars launch, 10 to 260 times the book's anchor system.

**A step in the pull and nothing else (SIM, same log).** To separate the step from the change of course, mass leaves the sled and the motor holds the planned course:

| What leaves | Step | Controllers | 0 to 10 s | 10 to 60 s | 1 to 5 min | 5 to 15 min |
|---|---|---|---|---|---|---|
| 5,000 t at 29 km/s | 576 MN | told at once | 8.6 | 389 | over 3 m | |
| 500 t at 29 km/s | 58 MN | not told | 25 | 128 | 360 | 368 |
| 500 t at 29 km/s | 58 MN | told at once | 5.2 | 39 | 363 | 513 |
| 5,000 t at 10 km/s | 38 MN | told at once | 1.9 | 53 | 497 | 708 |

- **It is the step that loses the gap, and the loss is in proportion to it.** The figures with the course kept are the same as with the empty sled braked (item 1). A tenth of the spacecraft at 29 km/s gives a tenth of the gap error.
- **By that proportion, the step that stays under 15 mm on this ring is 1 to 2 MN.** That is about 15 t leaving the sled at 29 km/s, 35 t at 20 km/s, or 100 t at 10 km/s. Anything heavier that leaves the sled without notice is past the line.

D_ADDITION_PENDING

C_PENDING

E_PENDING

F_PENDING

END_PENDING
