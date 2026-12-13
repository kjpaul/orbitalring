# Round 35: the gap at the sled with the plan in it, the release, and a launch that does not go to plan

December 2026. Report only: nothing here is written into the book. Brief: `Vol_III/Claude_Code_instructions_round35_sled_with_the_plan_and_release_2026-12-12.md` (Parts A to G), with the addition of 13 December from the book session (other cables, the casing copying fully, the safe answer to a failed stretch of track). Tool: `tools/round35_plan.py`. Derivations: `docs/round35_derivations_2026-12.md` (T1 to T12). Logs: `runs/round35_logs/`.

Every result is marked SIM (a run of a particle model), FORMULA (worked out, with its derivation) or ASSUMED.

## The plain answer

Paul, there are two answers, and the second one needs your ruling.

**1. Is the gap held at the sled and behind it through the heaviest launch and its release? Yes, when the launch goes to plan.**

- **At the sled and behind it (SIM).** With the planned movement of the casing and the cable together given to the bearing as its reference, the fine model with the real sled holds the gap to 0.05 mm at the spacecraft, 0.002 mm along the sled and 0.003 mm from 100 to 600 km behind it, at 30 km/s. The 0.1 to 0.3 m that rounds 33 and 34 lost behind the sled is gone. Nine tenths of it was the push being switched on inside the model, and the rest was a reference made for a cable alone.
- **The release (SIM).** The planned release of the 5,000 t spacecraft at 30 km/s passes with 0.9 mm at the sled in the fine model and 1.8 to 2.6 mm around the ring on the finest ring model. The figure is 1 to 2.5 mm. Round 34's 29 mm and 8.7 mm were the ring model's spacing.
- **No new hardware.** The tracks pull 318 of their 574 kN/m. The LIMs' hold along the ring stays inside 1.605 N/m at no cost to the gap, and a hold half as hard keeps them a fifth below it. The line stations pull 1.3 MN.
- **What the controllers have to be given (SIM).** The sled's mass to half a percent, an hour before it comes onto the ring. A plan that is read by where the sled is and not by a clock. Tracks under the sled that are timed to a millisecond, which is 30 m at the top speed. And the motor's push along the ring, which has to be in the plan.
- **A day of launches (SIM).** Nothing builds up over five heavy launches one after another. The first launch of a day holds the gap to 2 mm away from the sled. From the second launch on, the lines as they are assumed here (48 stations, 41 s late, braking the mean radius) leave 8 to 15 mm through the launch and 11 to 20 mm around each release, on the ring of 1,440 masses. That is over the 15 mm line around two releases in five. It rises and falls with the lines' pull and not with the sled. Four times as many stations bring it down to 4 to 10 mm and 8 to 15 mm. The brake on the mean radius that pulls least at the stations is the weakest one that works with late lines: 50 N s/m^2, with 2.5 MN at a station.

**2. What happens when a launch does not go to plan? On the present ring a spacecraft that is let go without notice loses the gap. Your statements of 9 October and 17 November cannot both stand on this ring.**

- **The result (SIM, both models).** After an unplanned release the casing meets the cable within 0.9 s at 29 km/s, 2 s at 20 km/s and 15 s at 10 km/s at the sled, and around the ring the gap is lost within minutes at all three speeds. Telling the controllers at once does not save it. No setting of the bearing's law saves it. Lines in a zone at the sled save it only if the zone is 100 km long, which takes 10 to 260 times the book's anchor system.
- **Why (FORMULA T1).** With the gap held, the casing and the cable move as one, and on the present cable that pair cannot carry a wave. A change in the sled's pull cannot run off along the ring. The ring has to lean into it before it happens, and the lean takes 30 to 45 minutes to build. The casing weighs 12,000 kg/m, and the pair would carry waves only with a casing lighter than 9,530 kg/m.
- **It is the present cable, not the release and not the law (SIM, the addition of 13 December).** On the cable 1% above the edge (151,259 kg/m) the same release makes no contact in either model: 6 mm at the sled, and 17 to 69 mm around the ring with round 33's lines, which are too small for it. On the cable at the edge the gap is kept at the sled and lost around the ring. On the present cable, telling the casing to copy the cable fully for 10, 30 or 60 s does not save it.
- **What is safe on the present cable (SIM and FORMULA).** Do not release. A dead stretch of the motor is coasted across and the launch goes on: 100 km of dead motor costs 5 m/s. If the whole motor is lost, keep the spacecraft on the sled and tell the controllers within ten seconds. The sled can then coast as long as wanted. It is braked to a stop with the spacecraft on, which needs no notice, or the spacecraft is let go at a moment that is set at least 30 minutes ahead.
- **One part of the launch has no safe answer in these runs.** In the last 25 minutes before the planned release of the heaviest launch the ring is already leaning into that release. If the whole motor is lost then, the gap is lost whatever the sled does next. In those minutes the launch has to be finished, and the motor has to give at least 93% of its planned push.
- **Two cases the models cannot reach.** A failed rail under the sled: the sled is there within one lap, 26 minutes at 29 km/s, and cannot stop, so it has to be able to cross the failed section. A dead stretch of the ring's own bearing: the answer turns on the casing's stiffness, which the book does not give.

**3. Your statement of 12 December on the anchor lines is right for every launch class but the two heaviest (FORMULA, and one SIM).** I found no error in round 34's physics, and timing is not what limits the lines. But round 34's sizes were for the wrong question. With the zone chosen for a casing that stays within a meter, and with the real tapered line (0.151 kg of line for each newton, which is the book's trolley line), holding the ring still takes 1.8 to 7.0 kg of line for each meter of ring from a transfer to geosynchronous orbit up to a fast Mars launch. The book's anchor system is about 5 kg/m. The crewed limit takes 27 kg/m and the 30 km/s cargo launch 182 kg/m. Holding only the mean radius takes 0.2 to 4.3 kg/m for every launch. The lines do not change the gap, which the cable holds without them, and they do not help when a launch leaves its plan.

**4. Smaller results.** The track's own periods of 25 m and 500 m do not matter (0.1 to 0.2 mm). A coil that misses its commanded pull under the spacecraft costs 25 mm at 30 km/s, once, at that place. The motor's push along the ring changes nothing in the gap when it is in the plan, and it goes into the cable and not into the reaction lines during the launch (22 m more mean radius at the release).

The detail follows in the brief's order of work: A, B, G, D, C, E, F.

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
| Ring | 7.7 km (5,760) | 0.33 mm | 0.32 mm |
| Fine straight model, real sled and bearing | 20 m | 0.05 mm at the spacecraft, 0.003 to 0.02 mm from 30 to 600 km behind | |

- **They agree in the sense that the ring model's figure goes toward the fine model's as its masses get closer.** Near the sled each halving of the spacing takes the ring's figure down by a factor of about three (9.3, 3.1, 0.83, 0.33 mm). Away from the sled it does the same down to 0.3 mm and stays there on the finest ring. I take that 0.3 mm to be the line stations' small pull at single places during the launch (Part B item 2). It was not separated out. Round 34's "2 to 4 mm near the sled" was the 15 km ring's figure with the minutes of the release in it. Up to ten minutes before the release the same ring gives 0.8 mm near the sled and 0.3 mm away from it.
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

### 2. The ring model's figure at the release, settled (SIM, logs `partB2_release_on_the_ring.txt`, `partB2s_after_the_release.txt`, `partB2x_finest_ring.txt`)

The heavy launch on the ring as in round 34 Part A, run to 20 minutes after the release, on rings of 720, 1,440, 2,880 and 5,760 masses. Largest gap error away from the sled (near the sled in brackets), mm:

| Ring | Launch up to 10 min before the release | 10 to 1 min before | Within a minute of it | 1 to 10 min after | 10 to 20 min after | Line stations |
|---|---|---|---|---|---|---|
| 720 masses (62 km), round 34's reading of the plan | 2.65 (9.33) | 22.25 (8.18) | 29.18 (37.95) | 21.92 (6.06) | 15.04 (5.80) | 1.43 MN |
| 720, release on the plan's grid | 2.65 (9.33) | 22.25 (8.18) | 29.40 (37.96) | 23.08 (6.12) | 16.08 (6.29) | 1.43 MN |
| 1,440 (31 km) | 0.98 (3.09) | 6.27 (2.25) | 8.79 (10.83) | 8.23 (4.23) | 7.18 (3.97) | 1.38 MN |
| 2,880 (15 km) | 0.33 (0.83) | 2.28 (0.69) | 3.59 (3.16) | 6.45 (3.57) | 5.85 (3.54) | 1.34 MN |
| 5,760 (7.7 km) | 0.32 (0.33) | 1.24 (0.35) | 2.55 (1.84) | 6.29 (3.44) | 6.06 (3.53) | 1.34 MN |

**What is left after the release on the fine ring is the line stations, not the release.** On the ring of 2,880 masses the figure is larger in the 20 minutes after the release (6.5 mm) than at it (3.6 mm). It rises and falls with the pull of the 48 line stations, which brake the swing of the mean radius, each with its whole pull at one place. The plan has that brake as an even pull around the ring. The same run with the stations changed:

| 2,880 masses | Within a minute of the release | 1 to 10 min after | 10 to 20 min after | Line stations |
|---|---|---|---|---|
| 48 stations (as above) | 3.59 (3.16) | 6.45 (3.57) | 5.85 (3.54) | 1.34 MN |
| The same lines at 192 stations | 3.18 (3.14) | 3.76 (0.55) | 2.64 (1.35) | 0.33 MN |
| 48 stations, each pull spread over 370 km of ring | 3.28 (3.19) | 4.04 (0.64) | 2.94 (1.36) | 1.34 MN |
| No brake on the mean radius, in the plan and on the ring | 3.21 (3.15) | 3.76 (0.54) | 2.58 (1.39) | 0.04 MN |
| Brake of 100 N s/m^2 in place of 30 | 4.61 (3.25) | 12.71 (10.24) | 12.19 (9.81) | 3.68 MN |

So 2.7 mm of the 6.5 mm is the casing dipping at 48 single places where a station pulls 1.3 MN. With the same pull at 192 places, or spread over 370 km by a force spreader, it is gone. This is a point for the lines' design and for the plan, which could carry each station's pull as what it is. It is taken up in Part E, where the same pull decides the brake's setting.

**The final figure.** The figure at the release falls with the ring's spacing: 29.4, 8.8, 3.6 and 2.6 mm away from the sled on the four rings, and 38.0, 10.8, 3.2 and 1.8 mm near it. The first two halvings of the spacing each take it down by a factor of three. The last one takes it down by a factor of 1.4 away from the sled and 1.7 near it, so the ring model is settling. Carried on from the last three rings it ends at about 2.3 mm away from the sled and 1.6 mm near it. About 0.4 mm of that is the 48 stations' part (the table above: 3.59 against 3.21 mm with no brake).

The fine straight model, which has the real sled and bearing, gives 0.9 mm at the sled and behind it for the same release (item 1). The two models bracket the answer:

**The gap error at the planned release of the heaviest launch is 1 to 2.5 mm. Round 34's 29 mm and 8.7 mm were the ring model's spacing.**

- Reading the plan correctly through the release (setup, point 4) changed the figure by 0.2 mm. It was not the cause.
- The LIMs' limit does not matter to it (item 3).
- In the ten minutes before the release the figure is 2.3 mm on the 2,880 ring and 1.2 mm on the 5,760 ring.
- After the release the finest ring shows the same 6.3 mm as the 2,880 ring. That part does not fall with the spacing, because it is the stations' pull at single places (the table above).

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

### 4. One run of the ring: the fast Mars launch with the lines of item 3 (SIM, 720 masses, log `partG4_mars_with_zone_lines.txt`)

The fast Mars launch (5,000 t to 12.0 km/s in space, 127 MN of pull at the release) on the ring, three ways: with no lines against the sled, with lines that pull down with the sled's whole outward pull in a zone of 2,754 km (7.0 kg/m of line, casing within 1 m inside its circle), and in a zone of 5,508 km (3.5 kg/m, within 1 m to either side). The holding lines of round 33 are there in all three, 40.8 s late and with their brake on the mean radius at 100 N s/m^2, as in round 34's runs with a zone.

The ring's shape at the release (m):

| | Mean radius | Off-center | Oval | 3 waves | 4 waves | 5 waves |
|---|---|---|---|---|---|---|
| Before the launch, loaded sled standing (all three) | -3.3 | 11.4 | 5.8 | 2.9 | 1.6 | 1.1 |
| No lines against the sled | +3.7 | 6.9 | 2.9 | 1.0 | 0.8 | 0.6 |
| Zone of 2,754 km | +1.1 | 0.4 | 0.4 | 0.1 | 0.2 | 0.2 |
| Zone of 5,508 km | +1.1 | 0.4 | 0.4 | 0.1 | 0.4 | 0.3 |

The gap error away from the sled (near it in brackets), mm:

| | Launch up to 10 min before the release | 10 to 1 min before | Within a minute of it | 1 to 10 min after | 10 to 20 min after | Line stations |
|---|---|---|---|---|---|---|
| No lines against the sled | 2.5 (9.4) | 4.5 (3.0) | 5.4 (8.0) | 4.6 (4.3) | 4.9 (4.4) | 1.03 MN |
| Zone of 2,754 km | 2.5 (9.4) | 4.0 (2.5) | 5.3 (8.8) | 3.7 (3.4) | 3.3 (5.1) | 0.42 MN |
| Zone of 5,508 km | 2.5 (9.4) | 3.9 (2.4) | 5.1 (8.5) | 3.6 (3.2) | 3.3 (5.1) | 0.42 MN |

- **The lines do what item 3 says.** At the release every long shape of the ring is within half a meter of the circle and the mean radius is 1.1 m out, where the cable alone lets the off-center shape stand 6.9 m out and the mean radius 3.7 m. The formula's "within 1 m" is what the run shows.
- **The lines pull only while the sled pulls outward.** For the first 909 s of this launch the sled is slower than orbital speed and presses down, with 81 MN at the start. Lines cannot push, so the cable carries that part as it does a standing spacecraft, and the ring starts the launch in the standing sled's shape (11 m off center). It comes to its circle as the sled gets weightless and the lines keep it there.
- **The gap does not care.** The gap error is the same with and without the lines, to a few tenths of a millimeter at the release (these are the 720-mass ring's figures, which Part B item 2 shows fall with the spacing). The holding stations pull 0.4 MN in place of 1.0 MN.
- **What it asks of the lines.** In the zone of 2,754 km the lines pull 46 N for each meter of ring at the release, and a place on the ring is in the zone for 240 s. A line that is sized for just that pull goes through its whole swing in that time and takes in 11.7 km at its top, at 97 m/s. On the book's 6 kg/m of line the same pull is 116% of the rating. With the zone of 5,508 km it is 23 N/m, 480 s, 49 m/s, and 58% of the rating of the book's lines. The reeling power at the release is about 6 GW for the shorter zone and 3 GW for the longer one.

So for the fast Mars launch the book's anchor system can hold the ring still within a meter to either side, at a little over half its rating, if its lines are free for that and can be reeled at about 50 m/s.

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

This part puts the two side by side. The gap of Chapter 7 is 100 mm, so a gap error of 100 mm is contact, and the 15 mm line is the one the brief set. The result, said once before the detail: **on the present cable a release that was not planned loses the gap, in both models, whatever the bearing's law, and whether or not the controllers are told at once.** A loss of the motor's power does not, as long as the planned release is more than about 35 minutes away. So the safe answer to a fault is to keep the spacecraft on the sled, and any change to the release needs 30 to 45 minutes of notice. The detail follows. The addition of 13 December, item 4 of this part, takes up whether the loss belongs to the present cable (it does) and what the safe answer to a failed stretch of track is.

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
- **This is at 20 km/s, 102 minutes before the planned release.** It is not so late in the launch. Cut 12 minutes before the planned release, at 29 km/s, the same loss of power loses the gap, because the ring is then already leaning into a release that will not come as planned (item 4, case 2).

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

- **With 45 minutes of notice an early release is a planned release.** The figures then stop changing, and they are at the level of the planned release on this ring of 720 masses (22 to 29 mm away from the sled in item 2 of Part B, which comes down to 2.6 to 9 mm on the finer rings). The line stations are at 1.4 to 2 MN, as in the planned release.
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

### 4. The addition of 13 December: other cables, a casing that copies fully, and the safe answer to a failed stretch of track

The book session asked three things after reading items 1 to 3. Does a casing that copies the cable fully keep the gap where the two-thirds law loses it, on the ring with the cable 1% above the edge and on the ring at the edge? On the present cable, what if the casing is told to copy fully for the first 10, 30 or 60 s? And what is the safe answer to a failed stretch of track ahead of the sled?

The short answers.

- **On the cable 1% above the edge the release is survived: there is no contact in either model at any of the three speeds.** At the sled the gap error is 6 mm. Around the ring it reaches 17 to 69 mm over the following minutes, which is past the 15 mm line, and the line stations are asked for up to 40 MN.
- **On the cable at the edge the gap is kept at the sled and lost around the ring within one to three minutes. On the present cable it is lost in both.**
- So the loss at the sled within a second is a property of the present cable with the present casing. It is not a property of the release, and the two-thirds law is not the cause. The loss around the ring over minutes belongs to any ring whose shapes grow, and the present ring and the ring at the edge are both of that kind.
- **Copying fully for a while does not save the present cable.** It keeps the gap inside 15 mm for 15 to 20 s at 10 km/s and not at all at 20 or 29 km/s, and the gap is lost within two seconds of the two-thirds law coming back.
- **The safe answer on the present cable is not to release.** A dead stretch of the motor is coasted across and the launch goes on. If the whole motor is lost, the spacecraft stays on the sled and the controllers are told within ten seconds. The sled is then braked to a stop with the spacecraft on, which needs no notice, or the spacecraft is let go at a moment that is set at least 30 minutes ahead. This holds while the planned release is more than about 35 minutes away. In the last 25 minutes before the planned release of the heaviest launch nothing that was run holds the gap if the whole motor is lost, and the launch has to be finished.

#### (1) The same release on the two heavier cables

**What decides it (FORMULA T10).** With the gap held, the casing and the cable move as one, and whether that pair can carry a wave depends on the sign of m_c m_k v^2 - (m_c + m_k) T.

| Cable (round 33 Part B) | Cable, kg/m | Tension | The pair, gap held | The pair carries waves if the casing is lighter than |
|---|---|---|---|---|
| Present | 103,569 | 683 GN | no wave: every shape grows or dies at 1,172 m/s times its wavenumber | 9,529 kg/m |
| At the edge | 125,691 | 846 GN | at the edge itself: 12 m/s times the wavenumber | 12,000 kg/m |
| 1% above the edge | 151,259 | 1,034 GN | two waves, at 7,031 and 9,160 m/s over the casing | 14,870 kg/m |

"The edge" of round 33 turns out to be exactly the cable for which the 12,000 kg/m casing is the critical one. On a cable that carries waves, a pull that stops at a moment nobody planned has a bounded answer that starts at that moment: the change runs off along the ring as two fronts, and the casing and the cable go together. On the present cable there is no such answer. The only bounded answer there starts before the release (T2), which is the plan.

**At the sled (SIM, fine model, log `partD5f_other_cables_and_full_copy_fine_model.txt`).** The release of item 1, the controllers told at once. "Copies fully" is the arrangement of round 33 Part B4: the casing copies the whole of what the cable does, with no riding brake. "Told" means the law's reference from the release on is the old plan plus the pair's own answer to the loss of the pull (T10). "Told nothing" means the casing only copies the cable as the gap sensors see it, averaged over the length named. Largest change of the gap on the stretch, mm:

| Cable | Law | Release at | First 0.1 s | 0.1 to 1 s | 1 to 9 s | Over 15 mm beyond the planned movement at | Contact at | Tracks' largest pull |
|---|---|---|---|---|---|---|---|---|
| Present | two-thirds law (item 1) | 29 km/s | 16 | 106 | 326 | 0.2 s | 0.92 s | 577 kN/m |
| 1% above the edge | two-thirds law, old plan kept | 29 km/s | 19 | 74 | 314 | 0.33 s | 1.55 s | 656 |
| 1% above the edge | two-thirds law, told | 29 km/s | 19 | 7.2 | 5.9 | never | never | 637 |
| 1% above the edge | copies fully, told | 10 km/s | 2.5 | 0.4 | 0.3 | never | never | 267 |
| | | 20 km/s | 10.6 | 3.2 | 2.5 | never | never | 562 |
| | | 29 km/s | 19.2 | 7.2 | 5.9 | never | never | 622 |
| 1% above the edge | copies fully, told nothing, averaged over 5 km | 10 km/s | 2.5 | 4.7 | 7.2 | never | never | 277 |
| | | 20 km/s | 10.5 | 19.6 | 30.2 | 1.75 s | never | 585 |
| | | 29 km/s | 19.0 | 32.8 | 50.4 | 0.82 s | never | 649 |
| 1% above the edge | copies fully, told nothing, averaged over 2 km | 29 km/s | 19.1 | 18.0 | 20.1 | never | never | 634 |
| | averaged over 1 km | 29 km/s | 19.2 | 9.8 | 9.8 | never | never | 629 |
| At the edge | copies fully, told | 10 km/s | 2.5 | 0.5 | 0.4 | never | never | 666 |
| | | 20 km/s | 10.6 | 3.9 | 3.0 | never | never | 1,420 |
| | | 29 km/s | 19.2 | 8.7 | 7.1 | never | never | 1,097 |
| At the edge | copies fully, told nothing, averaged over 5 km | 10 km/s | 2.5 | 5.6 | 9.2 | never | never | 278 |
| | | 20 km/s | 10.5 | 23.6 | 38.7 | 1.06 s | never | 588 |
| | | 29 km/s | 18.9 | 39.4 | 64.6 | 0.58 s | never | 653 |
| At the edge | copies fully, told nothing, averaged over 2 km | 29 km/s | 19.0 | 22.1 | 25.7 | never | never | 635 |
| | averaged over 1 km | 29 km/s | 19.1 | 12.5 | 12.5 | never | never | 629 |

(The first 0.1 s holds the casing's planned movement in the gap under the spacecraft, 14.7 mm at 29 km/s, 9.3 mm at 20 and 2.5 mm at 10. What is over that is the release.)

- **Yes: on both heavier cables the gap is kept.** With the controllers told, the release at 29 km/s adds 4.5 mm to the planned movement in the first tenth of a second, while the tracks ahead still pull for a spacecraft that does not come. After that the gap error is 6 to 9 mm, at the two fronts that run off along the ring, and it stays there. The runs were carried to 60 s on a coarser grid: 5.8 mm on the cable 1% above the edge and 7.0 mm on the cable at the edge at the end, with the casing by then 5.5 m and 6.8 m off the path of the old plan and the cable with it.
- **It is the cable that does it, not the copying.** On the cable 1% above the edge the two-thirds law holds the gap just as well, if it is told (5.9 mm). And the two-thirds law that keeps the old plan loses the gap there too, in 1.55 s. What the release needs is a reference that the pair can follow from the moment of the release, and only a cable on which the pair carries waves has one.
- **A casing that copies fully and is told nothing keeps the gap too, if it copies finely enough.** Averaged over 5 km, as round 33 had it, the casing misses the corner that the cable keeps at the place of release: 50 mm on the one cable and 65 mm on the other at 29 km/s, steady, over the 15 mm line and short of contact. Averaged over 1 km it is 10 to 13 mm. So on these cables the gap sensors alone are enough, with no word from the controllers at all, if the casing copies shapes down to about a kilometer.
- **At the edge the tracks are over their rating when told.** The told reference on the cable at the edge asks the tracks for 1,100 to 1,400 kN/m, about twice the 574 kN/m of a compensation pair, because the two fronts of T10 run at nearly the same speed there and the corners between them are sharp. Told nothing and averaged over 1 km, the same cable keeps the gap with 629 kN/m. On the cable 1% above the edge the tracks pull 560 to 650 kN/m in every case, at their rating or a tenth over it.

**On the ring (SIM, 720 masses, log `partD5_other_cables_and_full_copy_on_the_ring.txt`).** The two rings of round 33 Part B4, the casing copying the cable fully in every shape, each with its own plan of the heavy launch. The planned launch itself runs up to the event with a gap error of 1.6 mm away from the sled on the ring 1% above the edge and 3.9 mm on the ring at the edge (present ring: 2.65 mm). Then the spacecraft is let go. Largest gap error anywhere on the ring, mm:

| Ring | Release at | Controllers | 0 to 10 s after | 10 to 60 s | 1 to 5 min | 5 to 15 min | 15 to 30 min | Over 15 mm after | Contact after | Line stations |
|---|---|---|---|---|---|---|---|---|---|---|
| Present, two-thirds law (item 1) | 10 km/s | told at once | 1.9 | 55 | 491 | 722 | | | | 13.5 MN |
| | 20 km/s | told at once | 4.6 | 228 | 2,168 | over 3 m | | | | 20 |
| | 29 km/s | told at once | 8.6 | 389 | over 3 m | | | | | 15 |
| 1% above the edge, copies fully | 10 km/s | told at once | 1.1 | 2.5 | 8.1 | 17.4 | 17.3 | 12 min | never | 11.4 |
| | 20 km/s | told at once | 3.1 | 10.8 | 20.9 | 38.4 | 38.0 | 91 s | never | 21.3 |
| | 29 km/s | told at once | 4.4 | 18.8 | 36.9 | 68.8 | 68.2 | 44 s | never | 40.2 |
| | 29 km/s | not told | 140 | 500 | 947 | 955 | 913 | 3 s | 9 s | 40.8 |
| | 29 km/s | told 10 s late | 140 | 869 | 1,271 | 1,017 | 805 | 3 s | 9 s | 40.7 |
| At the edge, copies fully | 10 km/s | told at once | 1.2 | 17.6 | 157 | 199 | 140 | 55 s | 182 s | 12.7 |
| | 20 km/s | told at once | 3.5 | 77 | 665 | 849 | 597 | 23 s | 71 s | 25.0 |
| | 29 km/s | told at once | 21.7 | 135 | 1,137 | 1,423 | 1,008 | before it | 52 s | 46.3 |

- **1% above the edge: the release itself is not seen, and there is no contact at any speed.** In the first ten seconds the gap error is what it was before the release (4.4 mm at 29 km/s). Over the next quarter of an hour it climbs to 17, 38 and 69 mm at 10, 20 and 29 km/s and stays there to the end of the run. That is past the 15 mm line at all three speeds, and at 29 km/s it leaves 31 mm of the 100 mm.
- **What makes those minutes is the ring's twelve longest shapes and the lines that pull them.** On this ring every shape of 13 waves and more is a wave, needs no lean ahead, and is short by nothing after the release. The twelve longest shapes still grow on the ring, by e in 10 to 40 minutes, as they do on the present ring. A planned release would have had them leaning: the off-center shape by 18 m and the shape of twelve waves by 4.9 m at 29 km/s. The plan that is put right at the release (T4) asks the lines to take that out over 300 s. The lines as they are follow over about half an hour, with the off-center shape up to 18 m off that plan, and the 48 stations pull up to 40 MN each meanwhile, three and a half times what a station is built for (21 MN at 20 km/s, 11 MN at 10 km/s). The gap error rises and falls with that pull: 30 mm while the stations pull 6 MN, 69 mm at 40 MN, 41 mm when it is back to 18 MN. Part B item 2 found that a station's pull at one place costs gap. I did not run this release with the pull spread over more stations or taken out more slowly, so how far below 69 mm a better arrangement of the lines would bring it is not known.
- **The controllers still have to be told at once.** Not told, or told ten seconds late, the same ring loses the gap in nine seconds. In the ring model "told" includes the tracks stopping their pull for a spacecraft that has gone, which the tracks under the sled know by themselves. A casing that copies the cable does not need the rest in the first seconds (the fine model above), but the lines do: they hold the ring to the old plan until they are told.
- **At the edge the gap is lost around the ring, in one to three minutes.** At the sled this cable does as well as the heavier one. Around the ring it does not, because at the edge every shape of the ring still grows, by e in about nine minutes, so every shape would have needed a lean. The shapes of more than 20 waves, which the lines do not reach, are short by 7.5 m together at 29 km/s, against 2.8 m on the present ring and nothing on the ring 1% above the edge. The planned launch itself is at 22 mm on this ring by 29 km/s. The edge is not a place to be.

**So, to the question.** A casing that copies fully does keep the gap where the two-thirds law loses it, on a cable heavy enough for the pair to carry waves. On the cable 1% above the edge the release is no longer a loss of the ring. It is a hard event that the lines of round 33 are too small for at 20 and 29 km/s. The cable at the edge is not heavy enough. And the copying is not what does it: on the present cable the same law does not hold (next item), and on the heavier cable the two-thirds law holds too when it is told. The loss is a property of the present cable with the present 12,000 kg/m casing. By T10 the same would be true the other way round: on the present cable the pair carries waves with a casing lighter than 9,529 kg/m. That was not run.

#### (2) The present cable, the casing told to copy the cable fully for 10, 30 or 60 s

From the moment the controllers are told, which is at once, the casing copies the cable fully. After the stated time the two-thirds law is back, about the path on which the cable was found at that moment and carried on at the rate it then had.

**At the sled (SIM, fine model, same log as above).** Largest change of the gap on the stretch up to each time after the release, mm:

| Release at | Copies fully for | 1 s | 5 s | 10 s | 12 s | 15 s | 20 s | 30 s | 40 s | 60 s | Over 15 mm beyond the planned movement at | Contact at |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 10 km/s | 10 s | 6.7 | 11.8 | 12.1 | 66 | 214 | 350 | | | | 11.0 s | 12.6 s |
| | 30 s | 6.7 | 11.8 | 12.1 | 12.1 | 13.2 | 17.4 | 33 | 1,370 | | 20.0 s | 31.3 s |
| | 60 s | 6.7 | 11.8 | 12.1 | 12.1 | 13.2 | 17.4 | 33 | 66 | 267 | 20.0 s | 46.1 s |
| 20 km/s | 10 s | 28.6 | 49.8 | 51.3 | 290 | 941 | 1,483 | | | | 0.70 s | 11.1 s |
| | 30 s | 28.6 | 49.8 | 51.3 | 51.3 | 56.5 | 76 | 145 | over 3 m | | 0.70 s | 24.3 s |
| | 60 s | 28.6 | 49.8 | 51.3 | 51.3 | 56.5 | 76 | 145 | 284 | 1,155 | 0.70 s | 24.3 s |
| 29 km/s | 10 s | 48.5 | 84.0 | 86.5 | 492 | 1,604 | 2,493 | | | | 0.40 s | 10.9 s |
| | 30 s | 48.5 | 84.0 | 86.5 | 86.5 | 95 | 129 | 246 | | | 0.40 s | 15.9 s |
| | 60 s | 48.5 | 84.0 | 86.5 | 86.5 | 95 | 129 | 246 | 482 | 1,955 | 0.40 s | 15.9 s |
| 29 km/s, two-thirds law throughout (item 1) | | 107 | 326 | | | | | | | | 0.21 s | 0.92 s |

- **While the casing copies fully the gap opens by a fixed amount and holds there for about ten seconds:** 12 mm at 10 km/s, 51 mm at 20 km/s, 86.5 mm at 29 km/s. That amount is the corner which the cable keeps at the place of release and which a casing that copies the cable over 5 km cannot follow (T10). At 29 km/s it leaves 13.5 mm of the gap.
- **Then it grows again, with the copying still on.** At 29 km/s the gap error is 129 mm at 20 s and 246 mm at 30 s, so contact comes at 16 s. At 20 km/s contact comes at 24 s and at 10 km/s at 46 s. This is the growing motion of T1. With the gap held, every shape of the pair grows at 1,172 m/s times its wavenumber on this cable, a shape of 50 km by e in 7 s and one of 500 km in 68 s. The release leaves a little of every shape, the casing follows the cable into it (23 m off the old path a minute after a release at 29 km/s), and what the copying misses grows in the same proportion. I take that to be the cause, because the times fit and because copying more finely brings it on sooner, as the next point shows. I did not separate it out by a run.
- **Copying more finely does not help.** With the casing copying the cable over 2 km in place of 5 km the gap opens by 34 mm in place of 84 mm in the first five seconds at 29 km/s, and is at 51 mm and climbing at 8 s. Over 1 km it is 19 mm for two seconds, 36 mm at 5 s and contact at 7.9 s. The shorter shapes that the casing then copies are the ones that grow fastest.
- **When the two-thirds law comes back the gap is lost within two seconds, at every speed.** Two seconds after the change it is 66 mm at 10 km/s, 290 mm at 20 km/s and 492 mm at 29 km/s. The two-thirds law shows a third of its reference's error in the gap (T1). By then the cable is 0.2 to 1.4 m off the old plan and moving off faster every second, and no reference taken from where the cable is found stays right. Holding the found path still in place of carrying it on at its rate gives 617 mm, and keeping the riding brake on through the copying gives contact at 1.3 s. Copying for only 1 s or 3 s gives contact at 1.9 s and 4.0 s.

**On the ring (SIM, 720 masses, same log as the ring runs above).** The plan while the casing copies is the path the pair then takes by itself, with the growing part left to grow. After it the two-thirds law is back and the growing part is taken out as in T4. Largest gap error anywhere on the ring, mm:

| Release at | Copies fully for | 0 to 10 s after | 10 to 60 s | 1 to 5 min | 5 to 15 min | Over 15 mm after | Over 100 mm after |
|---|---|---|---|---|---|---|---|
| 10 km/s | 10 s | 1.9 | 42 | 498 | 749 | 41 s | 92 s |
| | 30 s | 1.9 | 17.0 | 513 | 806 | 57 s | 105 s |
| | 60 s | 1.9 | 3.7 | 534 | 901 | 85 s | 126 s |
| 20 km/s | 10 s | 4.7 | 175 | 2,207 | over 3 m | 25 s | 47 s |
| | 30 s | 4.7 | 72 | 2,274 | over 3 m | 47 s | 66 s |
| | 60 s | 4.7 | 16.8 | 2,352 | over 3 m | 58 s | 91 s |
| 29 km/s | 10 s | 6.0 | 297 | over 3 m | | 22 s | 39 s |
| | 30 s | 6.0 | 121 | over 3 m | | 29 s | 59 s |
| | 60 s | 6.0 | 30 | over 3 m | | 29 s | 87 s |
| | 300 s | 6.0 | 30 | 573 | over 3 m | 29 s | 155 s |
| | the whole run | 6.0 | 30 | 573 | over 3 m | 29 s | 155 s |
| 29 km/s, two-thirds law, told at once (item 1) | | 8.6 | 389 | over 3 m | | | |

- **The ring model says the same.** While the casing copies fully the gap error away from the sled stays small for the first minute (3.7 mm at 10 km/s, 17 mm at 20 km/s, 30 mm at 29 km/s, where the two-thirds law shows 55, 228 and 389 mm). The ring model cannot see the corner at the sled, which the fine model puts at 12, 51 and 86 mm on top.
- **It delays the loss by about as long as the copying lasts, and no longer.** With the two-thirds law back, the gap error passes 100 mm 30 to 80 seconds later. With the copying kept on for the whole run it passes 100 mm at 155 s all the same, because the pair with the gap held is the thing that grows.
- **So for the present cable the answer to item (2) is no.** Copying fully for 10, 30 or 60 s keeps the gap inside the 15 mm line only at 10 km/s, for 15 to 20 seconds. At 20 and 29 km/s the gap is past the line in under a second and past contact in 24 and 16 seconds, and there is no good moment to hand back to the two-thirds law.

#### (3) The safe answer to a failed stretch of track ahead of the sled, on the present cable

**What is fixed before any run (FORMULA T11).**

- The sled cannot stop short of the failed stretch. Braked at the motor's 416 GW with the spacecraft on, it takes 87 minutes and one and a half laps of the ring to stop from 20 km/s, and 3 hours and four and a half laps from 29 km/s. Coasting, it is back at the same place every 26 minutes at 29 km/s, 37 minutes at 20 km/s and 74 minutes at 10 km/s.
- A release needs 30 to 45 minutes of notice (item 3), which is longer than a lap at 20 km/s and above.
- So whatever is decided, the sled crosses the failed stretch with the spacecraft on it, at least once. The answer depends on what has failed, and there are four cases.

**Case 1. A stretch of the motor's stator is dead and the rest of the motor works: coast across it and go on with the launch (FORMULA; SIM of Part C).** At 29 km/s the motor pushes with 14 MN. Over 100 km of dead stator the sled is without that push for 3.4 s and ends 5 m/s slower. From then on it falls behind its plan by 5 m every second, 3.5 km in the 12 minutes that are left, which is a tenth of a second. The pull that goes at the release is then 0.2 MN smaller than planned, where Part D item 3 put the limit at 1 to 2 MN, and Part C found that a plan read by where the sled is does not see a sled that is a second late. So a dead stretch of stator is no event. By the same figures the sled can lose its push over 700 km of track in the last minutes of the launch before the release is 1.5 MN off its plan. No release, no cut, and nothing for the controllers to do but know where the sled is.

**Case 2. The motor is lost altogether (SIM, 720 masses, logs `partD2_power_lost.txt`, `partD6_coast_then_brake_or_release.txt`, `partD7_cut_before_the_planned_release.txt`).** The sled coasts with the spacecraft on it and the controllers are told at once. It is then either braked to a stop with the spacecraft on it after 5 minutes, or it lets the spacecraft go after a stated time of coasting, a moment the controllers have known since the cut. Largest gap error anywhere on the ring, mm:

| Motor cut at | Before the planned release | Braked with the spacecraft on: first 5 min after the cut | the braking | Stations | Let go after coasting for | the coasting | within a minute of letting go | after it | Stations |
|---|---|---|---|---|---|---|---|---|---|
| 20 km/s | 102 min | 8.3 | 15.9 | 1.4 MN | 45 min | 17.2 | 21.6 | 10.6 | 1.7 MN |
| | | | | | 30 min | 13.2 | 24.3 | 13.2 | 1.9 |
| | | | | | 15 min | 148 | 134 | 112 | 5.7 |
| 25 km/s | 56 min | 7.4 | 10.4 | 0.7 | 56 min, to the planned moment | 16.4 | 30.3 | 16.5 | 1.3 |
| 27 km/s | 35 min | 8.0 | 11.1 | 2.0 | 35 min, to the planned moment | 19.2 | 33.6 | 18.2 | 1.7 |
| 28 km/s | 24 min | 27 | 53 | 5.8 | 24 min, to the planned moment | 89 | 46 | 53 | 2.5 |
| 29 km/s | 12 min | 212 | 431 | 10.3 | 12 min, to the planned moment | 359 | 346 | 306 | 4.4 |
| | | | | | 30 min | 430 | 252 | 257 | 12.7 |
| | | | | | 45 min | 432 | 136 | 182 | 11.1 |
| | | | | | 60 min | 430 | 143 | 128 | 10.3 |
| 29.5 km/s | 6 min | 805 | 1,433 | 22.5 | 6 min, to the planned moment | 236 | 299 | 330 | 3.5 |

(For scale: the planned launch on this ring of 720 masses shows 5 mm at 20 km/s, 22 mm in its last ten minutes and 29 mm at its release, which Part B item 2 brings down to 1 to 2.5 mm on the finer rings. Told 10 s late, the braking after a cut at 20 km/s shows 18 mm in place of 16 mm.)

- **With the planned release still more than about 35 minutes away, a lost motor is safe.** Cut at 20, 25 or 27 km/s, the gap error stays at 7 to 9 mm in the first five minutes. Braking to a stop with the spacecraft on needs no notice at all and shows 10 to 16 mm on this ring, with the stations at 0.7 to 2 MN. The sled stops 1.5 to 2.7 hours after the cut.
- **Letting the spacecraft go is safe from 30 minutes after the cut.** Let go 30 or 45 minutes after a cut at 20 km/s, or at the planned moment after a cut at 25 or 27 km/s, the release shows 22 to 34 mm on this ring. That is the level of a planned release on this ring (29 mm). Let go after 15 minutes the gap is lost (148 mm).
- **The sled does not have to be braked or emptied at once.** It coasts for as long as wanted. Coasting for 5 or for 20 minutes made no difference in item 2, and nothing in the coasting itself changes with time. That matters because a motor that is lost cannot brake either.
- **In the last 25 minutes before the planned release nothing that was run is safe.** Cut at 28 km/s, 24 minutes before the release, the gap error is 27 to 89 mm: past the 15 mm line and short of contact. Cut at 29 km/s or 29.5 km/s, 12 and 6 minutes before, it is 200 to 1,400 mm whatever is done afterward: braked, let go at the planned moment, or let go later.
- **Why.** By then the ring is leaning into the release, and the lean is made for one place, one moment and one pull. A sled that coasts from 29 km/s is 360 km short of the planned place of release at the planned moment, and its spacecraft pulls 42 MN less than planned. Taking the planned release away at 12 minutes' notice is the same kind of change as making one at 12 minutes' notice (item 3: 615 mm with 10 minutes), with the sign turned.
- **So the last 25 to 35 minutes of the heaviest launch are committed.** In that time the launch has to be finished as planned. From 28 to 30 km/s the sled gains 2 km/s. Part C found that a pull at the release which is 1% off its plan adds 22 mm. 1% of the pull is 150 m/s in the speed, so the motor may fall short by 7% of its push over those minutes at the very most (FORMULA from Part C's SIM). One option was not run: the plan read by where the coasting sled is, with the spacecraft let go at the planned place. By Part C's figures for a pull that is 3.5% to 7% off its plan it would be past the line as well, but that is my estimate and not a result.

**Case 3. A rail that carries the sled has failed (not in any model of this round).** The sled reaches the place within one lap, which is 26 minutes at 29 km/s. That is less than the notice a release needs, and the sled cannot stop. So on the present cable there are two ways only. Either the sled can cross a failed section of rail with the spacecraft on it, or the spacecraft is let go without notice and the gap is lost (item 1). An unplanned release is harmless only within 100 to 190 m/s of the orbital velocity, where the spacecraft pulls less than 1 to 2 MN either way (FORMULA: 10.6 kN for each m/s there). I cannot say whether a sled of 10 km can cross a failed section of rail. The rails are not designed in the book and are not in these models. What this round can say is what it means for the book: with the present cable, the rails have to be built so that one failed section can be crossed, because the ring cannot take the other way out.

**Case 4. A stretch of the ring's own levitation track is dead (SIM, fine model, log `partA5_dead_stretch.txt`; FORMULA T12).** This is not the mass driver's track but the bearing under it. A stretch of 20, 100 or 500 m that gives no force at all between the casing and the cable, with a plan that knows nothing of it:

| Sled over the casing | Kick from the spacecraft | Kick from the sled's own 10 km | Past 15 mm after the sled's front arrives | Gap error when the spacecraft arrives | 0.1 s later |
|---|---|---|---|---|---|
| 10 km/s | 0.32 m/s | 0.34 m/s | 0.31 s | 162 mm | 223 mm |
| 20 km/s | 1.07 m/s | 1.13 m/s | 0.12 s | 271 mm | 468 mm |
| 29 km/s | 1.65 m/s | 1.74 m/s | 0.08 s | 288 mm | 592 mm |
| 29 km/s, empty sled | | 1.74 m/s | 0.08 s | 275 mm | 438 mm |

(The length of the dead stretch makes no difference in this model: 20, 100 and 500 m give the same figures to 3 mm.)

- **In this model a dead stretch of the bearing is lost to the sled itself, before the spacecraft gets there, and an empty sled does the same.** So letting the spacecraft go would not help here even if the ring could take it.
- **But this model cannot answer the question, and I do not know the answer.** Its casing has no stiffness of its own, so nothing but the track holds a piece of casing in place. A real stretch of 20 m with a dead track already has to hang its own weight on its neighbors with no sled anywhere near, 95 kN for each meter and 1.9 MN in all. The sled adds 60 kN/m for a third of a second, 1.2 MN on those 20 m, which is less than the casing's own weight there. The spacecraft adds 4.6 MN/m for 4 milliseconds, 93 MN on those 20 m, a kick of 1.65 m/s. To stop that within 50 mm the neighbors have to hold the piece with about 13 MN (FORMULA). Whether the casing's structure does that is not known. The book gives the casing no stiffness, and Section 7.7's protection is that the bearing has no single failure which leaves a stretch dead.
- A coil that only misses its commanded pull, with the law still acting, costs 25 mm at 30 km/s, 15 mm at 20 km/s and 4 mm at 10 km/s (Part A item 4). That is the case the models do cover.

**Put plainly.**

| What has failed | What to do | Notice | Shown by |
|---|---|---|---|
| A stretch of the motor's stator | Coast across it and go on with the launch | none | FORMULA, and Part C's SIM for a sled that is a little late and a little slow |
| The whole motor, with the planned release more than 35 min away | Keep the spacecraft on. Tell the controllers within 10 s. Then brake to a stop with the spacecraft on, or coast and let it go | none for the braking; 30 min at least, better 45, for letting go | SIM (720 masses) |
| The whole motor, in the last 25 min before the planned release | Nothing that was run holds the gap. The motor has to deliver at least 93% of its planned push over those minutes | | SIM (720 masses), FORMULA |
| A rail under the sled | The sled has to be able to cross it. Otherwise the gap is lost | | not in the models |
| A stretch of the ring's own bearing | Not answered. It turns on the casing's stiffness | | model without stiffness: lost |

**Against Paul's statement of 17 November.** "Before the sled arrives at a failed coil, the sled can be released on an unplanned trajectory." On the present cable, with the present casing, that release is itself what the rule of 9 October forbids: the casing meets the cable within a second at 29 km/s and within 15 seconds at 10 km/s. The two statements cannot both stand on this ring. Three things would let them. A heavier cable, on which the pair carries waves (the cable 1% above the edge, 151,259 kg/m: no contact, with lines larger than round 33's). A casing lighter than 9,530 kg/m on the present cable, by formula only. Or a track and a motor that do not need the unplanned release: a sled that can cross a failed section, and a motor that cannot be lost as a whole in the last half hour.

## Part C. A plan that is wrong: mass and timing

The plan is worked out for a sled of a stated mass that starts at a stated moment. What if the sled is heavier, or late?

### On the ring (SIM, 720 masses, log `partC_plan_corrected.txt`)

The heavy launch with a sled and spacecraft that weigh more than planned (the motor holds the planned course, so the pull is larger by that share), or with the whole launch running late. "Fixed": the controllers keep the plan. "Corrected": the plan is put right as in T4 from the moment named, or its clock is tied to where the sled is. Largest gap error away from the sled (near it in brackets), mm:

| | Launch up to 10 min before the release | 10 to 1 min before | Within a minute of it | 1 to 10 min after | 10 to 20 min after | Line stations |
|---|---|---|---|---|---|---|
| Plan exact | 2.7 (9.3) | 22.3 (8.2) | 29.4 (38.0) | 23.1 (6.1) | 16.1 (6.3) | 1.43 MN |
| 0.1% heavier, fixed | 2.4 (8.8) | 22.1 (7.3) | 29.4 (37.3) | 23.4 (6.3) | 14.4 (7.3) | 1.41 |
| 0.1% heavier, corrected when the weight is on | 2.8 (9.2) | 22.2 (8.2) | 29.4 (37.9) | 23.1 (6.1) | 16.2 (6.4) | 1.43 |
| 1% heavier, fixed | 6.9 (8.0) | 21.0 (8.2) | 29.3 (31.6) | 44.9 (9.6) | 32.9 (17.9) | 1.68 |
| 1% heavier, corrected when the weight is on | 19.5 (12.2) | 21.5 (8.6) | 29.3 (37.6) | 23.3 (8.4) | 17.8 (7.7) | 1.42 |
| 1% heavier, corrected at the start of the launch | 19.1 (13.3) | 23.1 (7.9) | 30.2 (38.9) | 23.5 (10.7) | 17.4 (6.5) | 1.42 |
| 1% heavier, corrected 10 min before the release | 6.9 (8.0) | 44.4 (13.6) | 55.7 (37.7) | 58.9 (40.6) | 46.9 (44.5) | 1.71 |
| 5% heavier, fixed | 39.6 (47.7) | 43.3 (47.4) | 73.2 (46.0) | 190 (38.5) | 157 (87.5) | 2.97 |
| 5% heavier, corrected when the weight is on | 98.0 (43.6) | 27.6 (13.0) | 28.8 (36.7) | 27.9 (24.0) | 28.2 (14.7) | 1.54 |
| 0.01 s late, fixed | 2.8 (9.3) | 22.3 (8.1) | 29.0 (38.0) | 21.5 (6.0) | 14.8 (5.7) | 1.43 |
| 0.1 s late, fixed | 4.5 (9.3) | 22.4 (9.2) | 28.4 (38.7) | 23.0 (6.1) | 15.7 (8.1) | 1.43 |
| 0.1 s late, plan's clock tied to the sled | 2.7 (9.3) | 22.2 (8.2) | 28.7 (37.9) | 19.4 (6.0) | 16.7 (6.1) | 1.44 |
| 1 s late, fixed | 34.2 (58.8) | 34.9 (63.5) | 61.5 (70.8) | 80.9 (33.5) | 68.1 (62.6) | 1.66 |
| 1 s late, plan's clock tied to the sled | 4.1 (11.1) | 21.8 (8.2) | 28.5 (37.2) | 23.3 (6.1) | 22.1 (8.6) | 1.45 |

The first row is this ring's own figure for an exact plan (Part B item 2: it falls to 1 to 2.5 mm as the ring gets finer). What a wrong plan adds is the difference from that row.

**Mass.**

- **0.1% is not seen.** Every figure is the exact plan's to within a millimeter or two.
- **1% with the plan kept adds 4 mm in the launch and 22 mm after the release.** The release is where it shows, because the pull that goes is 1% larger than the plan leans for. 5% adds 37 mm in the launch and 170 mm after the release: the gap is lost.
- **Correcting the plan late costs as much as it saves.** Put right when the weight has come on, or at the start of the launch, a 1% error is gone from the release on (the figures are the exact plan's again). But the correction itself shows 19 mm early in the launch, and 98 mm for 5%. The plan has by then leaned for an hour for the wrong weight, and the lean has to be made up (T4). Corrected ten minutes before the release it is worse than leaving it: 56 mm.
- **So the mass has to be known to about half a percent before the plan starts to lean**, which is an hour or more before the sled's weight comes onto the ring. That is 50 t in 10,250 t. Weighing the loaded sled before it goes onto the launch track gives that. The tracks can weigh it again as it stands, but a correction at that point of more than a few tenths of a percent costs more than it saves.

**Timing.**

- **0.01 s late is not seen and 0.1 s adds 2 mm.** 1 s with the plan's clock kept loses the gap (34 to 81 mm, more near the sled).
- **Tying the plan's clock to where the sled is cures it.** The plan is then read by the sled's place along the ring in place of by the time. With that, a launch 1 s late shows 4 mm in the launch and the exact plan's figures at the release. This costs nothing, since the tracks know where the sled is to a coil.
- **So on the ring the start of the launch has to be on time to a few tenths of a second if the clock is fixed, and to no better than a few seconds if the plan follows the sled.** (A sled that is late by many seconds leaves the plan's lean ahead of it for that long. That was not run.) The fine model below is stricter about the fixed clock.

### At the sled (SIM, fine model, log `partCf_wrong_plan_fine_model.txt`; FORMULA T1)

The pass of Part A item 1 on a stretch of 640 km with a plan that is wrong and is not corrected. Largest gap error off the plan, mm:

| 30 km/s unless noted | At the spacecraft | Along the sled | 0 to 10 km behind | 30 to 60 km | 60 to 100 km | 100 to 250 km | 250 to 600 km |
|---|---|---|---|---|---|---|---|
| Plan exact | 0.05 | 0.002 | 0.05 | 0.007 | 0.005 | 0.003 | 0.003 |
| 0.1% heavier than planned | 0.06 | 0.02 | 0.10 | 0.29 | 0.40 | 0.79 | 1.7 |
| 1% heavier | 0.22 | 0.17 | 0.92 | 2.9 | 4.0 | 7.9 | 16.7 |
| 5% heavier | 1.1 | 0.87 | 4.6 | 14.5 | 20.1 | 39.7 | 83.5 |
| 1% heavier, 10 km/s | 0.05 | 0.04 | 0.20 | 0.62 | 0.91 | 2.0 | 2.0 |
| Law's reference 0.01 s late, tracks follow the sled | 2.2 | 0.9 | 2.2 | 1.2 | 0.9 | 0.8 | 0.8 |
| Reference 0.1 s late | 15.5 | 7.8 | 21.1 | 12.3 | 9.2 | 8.1 | 7.8 |
| Reference 0.1 s late, 10 km/s | 1.3 | 0.7 | 1.8 | 0.8 | 0.7 | 0.7 | 0.7 |
| Reference 1 s late | 29 | 14 | 93 | 159 | 103 | 84 | 78 |
| Tracks' commanded zone and reference both 0.2 ms late | 1.7 | 0.03 | 1.6 | 0.15 | 0.02 | 0.000 | 0.000 |
| Both 1 ms late | 8.2 | 0.13 | 7.9 | 0.74 | 0.10 | 0.000 | 0.000 |
| Both 3 ms late | 24 | 0.38 | 23 | 2.3 | 0.29 | 0.000 | 0.000 |

- **A sled that is heavier than the plan says turns the path more than the reference has it, and the error grows with the distance behind the sled.** By formula it is 0.025 mm of gap for each kilometer behind the sled and each percent at 30 km/s (a third of the reference's error, T1), and the run shows that: 1% is 0.2 mm at the spacecraft and 17 mm at 600 km. So the sled itself does not mind a wrong mass. The ring behind it does, and how far the error really grows there is the ring model's figure above.
- **A reference on a clock that is 0.1 s off shows 16 to 21 mm at the sled at 30 km/s.** That is past the 15 mm line, and it is stricter than the ring model's figure, which cannot see the sled. By formula the reference's corner is V t away from the sled's, 76 mm of gap for each second at 30 km/s far behind the sled. At 10 km/s the same 0.1 s is under 2 mm.
- **The tracks under the sled have to be timed to the sled within about a millisecond.** If the commanded zone itself is 1 ms off (30 m at 30 km/s), the spacecraft's kick and the tracks' pull do not meet and the gap error at the spacecraft is 8 mm. 3 ms is 24 mm. Section 7.7 has the tracks commanded from where the sled is, which gives this. It is a figure for the sensing of the sled's place: 30 m at the top speed.

### What Part C asks for

| What | Has to be known to | Where that comes from |
|---|---|---|
| Mass of the loaded sled | 0.5% (50 t), an hour or more before the weight comes onto the ring | 22 mm more after the release for 1% with the plan kept; a late correction costs 19 mm for 1% |
| Start of the launch, if the plan runs on a clock | 0.05 s | 16 to 21 mm at the sled for 0.1 s at 30 km/s |
| Start of the launch, if the plan is read by where the sled is | a few seconds | 1 s late then shows 4 mm on the ring |
| Place of the sled, for the tracks under it | 30 m at 30 km/s (1 ms) | 8 mm at the spacecraft for 1 ms |

## Part E. A day on the finer ring (SIM, logs `partE_a_day_on_a_finer_ring.txt`, `partE2_a_day_with_192_stations.txt`)

Round 34's day, as far as the machine allows on the finer rings. Six spacecraft of 5,000 t stand at even places. Heavy launches start from the same place 3.43 hours apart, which is seven a day, each while the sled before it is still being braked. The lines are 40.8 s late, as spools on the ground make them. Three launches were run on rings of 720, 1,440 and 2,880 masses, and five on the ring of 1,440.

### Which brake on the mean radius pulls least at the stations (720 masses)

| Brake on the mean radius | Stations' largest pull, launches 1 / 2 / 3 | Gap error away from sleds and spacecraft around each release | Mean radius off its plan |
|---|---|---|---|
| 50 N s/m^2 | 2.51 / 2.47 / 2.47 MN | 24 / 30 / 26 mm | 0.18 / 0.36 / 0.29 m |
| 70 | 3.25 / 3.22 / 3.18 | 24 / 30 / 26 | 0.23 / 0.43 / 0.39 |
| 100 (round 34) | 4.24 / 4.22 / 4.14 | 24 / 30 / 27 | 0.29 / 0.50 / 0.49 |
| 150 | 5.60 / 5.60 / 5.44 | 26 / 32 / 30 | 0.37 / 0.55 / 0.55 |

- **The weakest brake above the limit pulls least: 2.5 MN at 50 N s/m^2,** 22% of what a station of five 15 mm lines is built for, against 4.2 MN at round 34's 100. The pull goes up a little slower than the brake.
- **The weaker brake is also the better one for the ring.** The mean radius stays closer to its plan with 50 than with 150, and the gap figures are the same or a little better.
- **At 50 the mean radius does not drift in three launches** (0.18, 0.36, 0.29 m off its plan). Round 34's drift with a brake of 30 showed by the fourth launch. So 50 holds in what was run, but it is only a fifth above the limit of 41 N s/m^2, and a full day at 50 was not run. I would set it at 50 to 70.

### The level on the finer rings (brake 70 N s/m^2)

Largest gap error away from the sleds and the spacecraft, mm:

| Ring | Launch | Its launch up to 10 min before its release | Around its release | From then to the next start | Stations |
|---|---|---|---|---|---|
| 720 masses (62 km) | 1 | 3.2 | 24.1 | 20.5 | 3.25 MN |
| | 2 | 19.3 | 29.9 | 24.6 | 3.22 |
| | 3 | 22.8 | 26.3 | 27.6 | 3.18 |
| 1,440 (31 km) | 1 | 1.8 | 12.6 | 11.1 | 3.18 |
| | 2 | 9.5 | 20.2 | 16.5 | 3.14 |
| | 3 | 14.6 | 17.1 | 19.0 | 3.10 |
| 2,880 (15 km) | 1 | 1.6 | 10.5 | 9.5 | 3.09 |
| | 2 | 7.7 | 19.8 | 17.3 | 3.07 |
| | 3 | 14.8 | 16.6 | 17.6 | 3.03 |

The same runs by quarter hours on the ring of 2,880 masses, with the stations' pull under each row. Each launch takes 190 minutes and the next one starts 16 minutes after its release, so the last two columns hold the release:

| | 0 to 15 min | 15 to 30 | 30 to 45 | 45 to 90 | 90 to 135 | 135 to 180 | 180 to 195 | 195 to 206 |
|---|---|---|---|---|---|---|---|---|
| Launch 1, gap error, mm | 2 | 1 | 1 | 1 | 1 | 1 | 8 | 11 |
| stations, MN | 0.6 | 0.4 | 0.3 | 0.4 | 0.3 | 0.3 | 1.8 | 3.1 |
| Launch 2, gap error | 8 | 7 | 4 | 4 | 4 | 3 | 16 | 20 |
| stations | 2.3 | 1.9 | 1.0 | 0.9 | 0.8 | 0.5 | 1.8 | 3.1 |
| Launch 3, gap error | 15 | 11 | 8 | 8 | 7 | 6 | 15 | 18 |
| stations | 2.4 | 1.9 | 1.0 | 0.9 | 0.8 | 0.5 | 1.7 | 3.0 |

- **The first launch of the day gives the level of Part B: 1.6 mm through the launch.** Its release shows 10.5 mm on this ring where Part B item 2 has 3.6 to 6.5 mm. The difference is the brake. With 70 N s/m^2 the stations pull 3.1 MN where Part B's 30 N s/m^2 pulls 1.3 MN, and Part B item 2 found that a station's pull at one place costs about 2.4 mm of gap for each MN.
- **From the second launch on the level is 3 to 15 mm through the launch and 17 to 20 mm around the release, and that is no longer the ring's spacing.** The 15 mm is in the first quarter hour of a launch, when the stations are still braking the mean radius after the release before. The rings of 1,440 and 2,880 masses give the same figures for the second and third launches (20.2 and 19.8 mm, 17.1 and 16.6 mm). So this is what the model's physics gives with these lines, and it is over the 15 mm line for about half an hour around each release.
- **It follows the stations' pull.** The gap error is largest in the half hour in which the stations brake the mean radius with 2 to 3 MN, and it falls off through the next launch as their pull does.
### Five launches, and the same lines at 192 stations (1,440 masses, brake 70 N s/m^2)

Three launches could not say whether the level had stopped climbing, so the day was run on to five launches. It was run twice: with the 48 stations, and with the same lines and the same law at 192 stations, so that each station pulls a quarter as much. Largest gap error away from the sleds and the spacecraft, mm, with the figure near them in brackets:

| Stations | Launch | Its launch up to 10 min before its release | Around its release | From then to the next start | Stations' largest pull |
|---|---|---|---|---|---|
| 48 | 1 | 1.8 (3.5) | 12.6 (11.1) | 11.1 (11.1) | 3.18 MN |
| | 2 | 9.5 (8.2) | 20.2 (19.2) | 16.5 (17.5) | 3.14 |
| | 3 | 14.6 (11.5) | 16.9 (19.7) | 19.0 (18.2) | 3.17 |
| | 4 | 12.5 (11.8) | 11.2 (12.7) | 10.3 (9.9) | 3.15 |
| | 5 | 8.3 (8.7) | 14.2 (13.7) | 13.2 (14.1) | 3.07 |
| 192 | 1 | 1.4 (2.9) | 8.3 (11.0) | 4.5 (6.3) | 0.80 |
| | 2 | 4.5 (4.8) | 15.0 (13.3) | 11.0 (13.3) | 0.79 |
| | 3 | 9.5 (8.0) | 12.7 (12.6) | 12.7 (13.2) | 0.79 |
| | 4 | 8.7 (7.5) | 7.8 (12.0) | 4.0 (6.7) | 0.79 |
| | 5 | 4.2 (5.7) | 10.4 (12.2) | 7.4 (8.8) | 0.77 |

The first three launches with 48 stations repeat the run of three launches above to within 0.3 mm. The LIMs are at their 1.605 N/m in every launch, and the mean radius is off its plan by the same 0.23 to 0.43 m with 48 and with 192 stations, because the lines' pull in all is the same.

- **The level does not go on climbing.** With 48 stations it is highest in the second and third launches and comes down in the fourth and fifth. From the second launch on it stays between 8 and 15 mm through the launch and between 11 and 20 mm around the release. It has not come to one figure that repeats in five launches. I do not know why it swings from launch to launch.
- **It is over the 15 mm line around two of the five releases with 48 stations** (20.2 and 16.9 mm), and between the launches after them (16.5 and 19.0 mm).
- **Four times as many stations lower it, and do not remove it.** With 192 stations the gap error is a quarter to a third lower around the releases (8 to 15 mm from the second launch on) and a third to 60% lower between the launches (4 to 13 mm). Through the launches it is 4 to 10 mm. One release is at 15.0 mm and the rest are under the line.
- **What is left with 192 stations is not taken apart.** A station's pull of 0.8 MN at one place explains about 2 mm of it by Part B's 2.4 mm for each MN. For the first release, the 8.3 mm is about what this ring's own spacing gives at a planned release (8.8 mm in Part B item 2, where the finer rings give 3.6 and 2.6 mm). For the later launches, 192 stations on a finer ring would say how much is the spacing. That run was not made: it is about three hours of computing for three launches on the ring of 2,880 masses.

So Part E gives the level that round 34 could not. It is about 2 mm through the first launch of a day. From the second launch on, with the 48 stations as they are, it is 8 to 15 mm through the launch and 11 to 20 mm around the release, and it does not build up over five launches. With 192 stations it is 4 to 10 mm and 8 to 15 mm. The gap error rises and falls with the lines' brake on the mean radius. A part of it is the pull that each station puts on the casing at one place, and what the rest is these runs do not say.

## Part F. The motor's push along the ring (FORMULA T9; SIM, 720 masses, log `partF_motor_push_along_the_ring.txt`)

The motor pushes the sled eastward with 83.3 MN up to 5 km/s and with 416 GW over its speed after that, and the brake of the empty sled pushes the other way. The casing gets the same push westward. Section 11.6 has the casing pass the push along its own length, so in the run every meter of casing is pushed with (push) / (circumference). The launch is round 34 Part A's, on the ring of 720 masses. The reaction lines are not in the run, for the reason given in the third point below.

Largest gap error away from the sled (near the sled in brackets), mm:

| | Launch up to 10 min before the release | 10 to 1 min before | Within a minute of it | 1 to 10 min after | 10 to 20 min after | Line stations | LIMs give at the most | Casing slides along the ring |
|---|---|---|---|---|---|---|---|---|
| No push along the ring (round 34) | 2.65 (9.33) | 22.3 (8.2) | 29.4 (38.0) | 23.1 (6.1) | 16.1 (6.3) | 1.43 MN | 1.605 N/m, at the release only | 6.5 m |
| Push along the ring, in the plan | 3.75 (9.33) | 22.4 (8.2) | 29.7 (38.2) | 23.0 (6.4) | 16.2 (6.5) | 1.59 MN | 1.605 N/m, also for the first 10 min | 53 m |
| Push in the plan, LIMs allowed 5 N/m | 2.71 (9.33) | 22.4 (8.2) | 29.7 (38.2) | 23.3 (6.2) | 15.7 (6.7) | 1.44 MN | 2.40 N/m | 16 m |
| Push along the ring, not in the plan | 10.7 (14.3) | 25.4 (14.3) | 35.8 (40.2) | 24.8 (10.6) | 16.1 (9.6) | 8.9 MN | 1.605 N/m | 53 m |

- **The gap: nothing changes, if the push is in the plan.** At the release the figures are the same to 0.3 mm. In the launch the gap error is 3.75 mm in place of 2.65 mm, and that 1.1 mm is the LIMs being at their limit in the first ten minutes: with the LIMs allowed more it is 2.71 mm.
- **The push has to be in the plan.** Left out of the plan it costs 8 mm in the launch and 6 mm at the release on this ring, and the line stations pull 8.9 MN in place of 1.4 MN, most of what a station is built for. The reason is the mean radius, which is then 10 m off the plan (next point). Putting the push in the plan costs nothing. It is known as well as the outward pull is.
- **The LIMs' hold along the ring: the push asks for more than the LIMs give, for the first ten minutes.** 83.3 MN over the circumference is 1.87 N/m, and the LIMs give 1.605 N/m. For the 615 s in which the motor pushes with its full thrust the LIMs are at their limit and the casing slides 20 m westward. Through the whole launch it slides 53 m, against 6.5 m without the push. With LIMs that could give 2.4 N/m it would be 16 m. Nothing in the gap depends on this slide.
- **The reaction lines take almost none of the push during the launch, and the cable takes it.** The reaction lines of Section 11.6 are a spring of 14,400 N for each meter that the casing moves along the ring. A slide of 53 m is 0.76 MN, under 1% of the push (FORMULA). The LIMs hold the casing in its place, so they pass the push to the cable, and the cable runs faster by (impulse) / (cable's mass): 0.067 m/s at the release. A cable that runs faster presses outward more, and the mean radius at the release is +61.4 m in place of +39.1 m. T9 gives 22 m, and the run gives 22.2 m. After the sled has been braked the cable keeps 0.032 m/s, the share of the spacecraft that has left, and the mean radius swings about a level 10 m higher than before (-1.7 to +19.0 m in place of -11.0 to +6.9 m; T9: 11 m).
- **Over a day the push has to go to the ground all the same (FORMULA).** Each heavy launch leaves 1.5e11 N s in the ring, the momentum of 5,000 t at 30 km/s. Seven a day are 12 MN on the average. If that stays in the cable, the cable gains 0.22 m/s and the mean radius 77 m a day. If the reaction lines take it, the casing has to stand 0.85 km from its rest place along the ring (12 MN over 14,400 N/m), and the LIMs have to let it go there. Neither was run. Section 11.6 has the casing swing 3.0 km along the ring under one launch with the lines alone holding it, and a ring whose LIMs hold the casing in place, as in rounds 33 to 35, does not do that. Which of the two the design means, and how the LIMs hand the push over to the lines, is for the book.

## What is not shown, in order of weight

1. **A way to keep the gap through an unplanned release on the present cable.** None was found with the hardware the book has: not a law of the bearing, not telling the controllers at once, not copying the cable fully for a while, not lines in a zone that the lines of Part G can make. What was not tried: a casing lighter than 9,530 kg/m (FORMULA only), the heavier cable with lines sized for it, and anything that is new hardware, which the brief ruled out.
2. **The last 25 minutes before the planned release with the whole motor lost.** Nothing that was run holds the gap there. One option was not run: the plan read by where the coasting sled is, with the spacecraft let go at the planned place. A motor that loses part of its push was not run either, so the 7% is by formula from Part C's runs.
3. **A failed rail under the sled and a dead stretch of the ring's bearing.** No model of this round has rails, and none has a casing with stiffness or weight. Both cases turn on those.
4. **Every ring run of Part D is on the ring of 720 masses.** That ring shows 22 to 29 mm of its own at a planned release, which the finer rings bring down to 1 to 2.5 mm. The losses of Part D are hundreds of millimeters and meters and do not depend on it. The safe cases are quoted at this ring's own level (10 to 34 mm) and were not run on a finer ring, and the thresholds (30 to 45 minutes of notice, 35 minutes before the planned release, a step of 1 to 2 MN) could move on one. I do not know which way.
5. **A day of launches with the lines as they are.** Part E gives 11 to 20 mm around each release from the second launch on, with 48 stations and a brake of 70 N s/m^2, and 8 to 15 mm with 192 stations. Not run: 192 stations on a ring finer than 1,440 masses, which would say how much of the 8 to 15 mm is that ring's spacing; more than five launches; a whole day with a brake of 50 N s/m^2; lines that are not late. Why the level swings from launch to launch is not known.
6. **The unplanned release on the heavier cable, around the ring.** No contact, but 69 mm and 40 MN at the stations at 29 km/s, on the ring of 720 masses with round 33's lines. Not run: more stations, a slower take-out, a finer ring.
7. **Where the motor's push along the ring goes over a day.** In the runs the cable takes it. How it gets to the ground through the reaction lines, with the LIMs holding the casing, was not run.
8. **One model with both the sled and the whole ring.** The 1 to 2.5 mm at the planned release comes from two models that each lack something. The fine model has the real sled on 400 km for a few seconds. The ring model has the whole ring for hours and a sled that is a push spread over 185 km.
9. **The bearing's own delays.** The fine model has the tracks commanded 75 ms ahead and a law that acts at once. Sensor and coil delays are not in it, and it could not be run with a bearing three times stiffer.
10. **Smaller gaps.** A sled that is late by many seconds with the plan read by its place was not run. The crewed and the fast Mars launch were run on the ring only, not in the fine model. Why the gap error grows after ten seconds of full copying on the present cable was reasoned from T1 and not separated by a run. Whether the book's lines are free to be reeled at 50 to 100 m/s for a launch is for the book.

## Every assumed figure, and what its sweep showed

Figures taken from the book (the ring's masses, speeds and tension, the 100 mm gap, the tracks' 574 kN/m, the sled of 10 km with the spacecraft on its last 124 m, the tracks commanded 75 ms ahead, 83.3 MN and 416 GW, the lines' 12.5 GPa, the LIMs' 1.605 N/m) are not listed. The 15 mm line is the brief's.

| Assumed | Value | Swept | What the sweep showed |
|---|---|---|---|
| The bearing's law (round 33): stiffness of the gap | 1e7 N/m^2 | 3e6 | No change in Part A. 3e7 could not be run (the fine model is not stable there) |
| Share of the cable's movement that the casing copies | two thirds | half, 1 / 1.3, all of it | Unplanned release on the present cable: contact at 0.88 to 1.8 s in place of 0.92 s with any share and riding brake; copying all of it holds the gap open by 12 to 86 mm for 10 s and then loses it (Part D item 4) |
| Riding brake of the law | round 33's | off, a third | In the same range |
| Length over which a casing that copies fully averages the cable | 5 km (round 33) | 2 km, 1 km | Heavier cables: 50 to 65 mm, 20 to 26 mm, 10 to 13 mm. Present cable: shorter is worse after a few seconds |
| Push of the sled in the ring model spread over | 185 km (round 34) | not swept here | The ring's spacing was swept instead: 62, 31, 15 and 8 km (Part B item 2) |
| Loaded sled comes onto the ring over | 30 min, then stands 10 min (round 34: 3 h) | not swept | The first minutes of each launch carry what is left of it (9 mm near the sled on the 720 ring, 0.8 mm on the 2,880 ring) |
| Line stations | 48, each of five 15 mm lines, 40.8 s late | 192 stations; pull spread over 370 km; not late | 48 single places cost 2.4 mm of gap for each MN a station pulls (Part B item 2). Over a day of launches 192 stations lower the gap error by a quarter to a half (Part E) |
| Lines' brake on the mean radius | 30 N s/m^2 in Parts A to D, 70 in Part E | 0, 50, 70, 100, 150 | Stations pull 1.3 MN at 30, 2.5 at 50, 3.2 at 70, 4.2 at 100, 5.6 at 150; with late lines it has to be over 41 |
| Lines' spring on the first 20 shapes | 1 N/m^2 (round 33) | not swept | It decides how fast the lines bring the ring back after an unplanned change (Part D item 4) |
| LIMs' hold along the ring | 0.1 N/m^2 and 69 N s/m^2 (round 33) | a half, a quarter, a tenth; limit of 5 N/m | Gap unchanged; LIMs at 1.28, 0.82, 0.62 N/m; casing slides 11, 19, 32 m (Part B item 3) |
| Time over which a plan that is put right takes out the growing part | 300 s or the shape's own growth time | 3,000 s | Little difference with notice of 15 min or more (Part D item 3) |
| Mass at a LIM site | 5 t and 20 t more on 20 m every 500 m | both | 0.36 and 1.4 mm at the spacecraft if the plan does not know of it |
| Support that a LIM site lacks | half or all of the commanded pull on 20 m, law still acting | both | 12.5 and 25 mm at 30 km/s |
| Coasting before the sled is braked | 5 min | 20 min | No difference (Part D item 2) |
| How an unplanned release is made | the whole pull goes at one moment | a tenth of the spacecraft | Loss in proportion to the step |
| Casing moved in the gap for a spacecraft that did not come | brought back with the tracks' rated pull | not swept | It sets the first 0.1 s (19 against 15 mm) |
| Limit on the casing's movement for the lines of Part G | 1 m | 0.1 to 30 m, and 1 m to either side | Line needed goes as one over the limit |
| Working stress of a line | 12.5 GPa (book) | 10, 15, 20 GPa | 0.214, 0.116, 0.079 kg for each N in place of 0.151 |
| Spacecraft and sled in the table by launch class | 5,000 t on 5,250 t for every class, as the mass driver simulation has it | not swept | Line needed goes with the square of the pull |
| The two heavier cables | round 33 Part B's figures (125,691 and 151,259 kg/m) with the present 12,000 kg/m casing | these two | Part D item 4 |
| A motion counts as growing in the plan of the heavier rings | above 1e-4 per second | 1e-7 (the present ring's value) | With 1e-7 the plan of the heavier ring is wrong from the start (it treats waves as growing motions) |

## Book checks (reported, not edited)

1. **Section 10.1, "A Failure of the Track".** The book says that if a section of the track fails "the spacecraft is released at once, on a path that was not planned", and that in simulation this "leaves 70 mm of the 100 mm gap at 30 km/s". This round does not support that. In the fine model of this round the gap has changed by 30 mm a fifth of a second after the release at 29 km/s, and it goes on from there: the gap is closed 0.9 s after a release at 29 km/s and 2 s after one at 20 km/s, and around the ring it is lost within minutes at all three speeds (Part D item 1). The paragraph needs Paul's ruling on Part D before it is rewritten. Part D item 4 has what could stand in its place.
2. **The same passage, "so the track does not need the same margins".** While the answer to a track fault is a release at once, a track fault is a fault of the levitation gap on the present cable. The sentence holds only if the sled can cross a failed section with the spacecraft on it.
3. **The same passage, a break under the sled ahead of the spacecraft.** The book leaves open whether the spacecraft clears the pieces. This round adds that the release is not open to the ring in either case, at any speed more than 100 to 190 m/s from the orbital velocity.
4. **Paul's statements of 9 October and 17 November.** They cannot both stand on the present ring (Part D item 4, end). This is for Paul and not for an edit.
5. **Chapter 10, the launch itself.** The book has no statement that the last part of a heavy launch is committed. This round finds that the ring leans into the planned release for 30 to 45 minutes before it, and that in the last 25 minutes of the heaviest launch the release can be neither moved nor cancelled (Part D item 4, case 2).
6. **Chapter 7, "A launch with nothing wrong moves the casing by up to 13 mm" (also Sections 7.7 and 7.8) and Table 7.6 (12.6 mm, 398 kN/m at 30 km/s).** The fine model with the plan gives 15.3 mm at 30 km/s, as round 33 already reported, with the tracks at 318 kN/m for the pair. Not new, still open.
7. **Chapter 7, the control of the gap.** The book has the control system predict the gap "from the loads it knows are coming". This round says what that has to hold: the planned movement of the casing and the cable together as the law's reference (the path of a cable alone costs 0.25 mm for each kilometer behind the sled), the casing's own share of the commanded pull (6.5% at 30 km/s), the sled's mass to 0.5% an hour before it comes onto the ring, the plan read by the sled's place and not by a clock, the tracks under the sled timed to 1 ms, and the motor's push along the ring. None of it is new hardware.
8. **Chapter 16 and the casing's mass.** With the gap held, the casing and the cable together carry no wave, because the casing weighs 12,000 kg/m and the limit for this cable is 9,530 kg/m (T1). A casing that is halved together with its cable (Section 16.6: 6,000 kg/m on 55,917 kg/m) is on the same side of the limit by the same margin (FORMULA T10: the test quantity is 1.26 times its limit against 1.23), so the lighter casing of Section 16.6 changes nothing here. The book does not have this property, and Part D turns on it.
9. **Table 10.1 and launch times.** The mass driver simulation carries 5,000 t on a 5,250 t sled for every release velocity, so the times and pulls of Part G's table (22.8 minutes and 57.5 MN for the transfer to geosynchronous orbit, 32 minutes and 127 MN for a fast Mars launch) are for that mass. A lighter spacecraft in those classes pulls less in proportion, and the lines go with the square.
10. **Chapter 11, the trolley line.** The slow tapered line of T6 that is 15 mm at the ring comes to 145 t with this round's constants, against the book's 148 t. The 2% is the gravity along the line. No change asked.
11. **Chapter 11, "about 5 kg for each meter of ring", and the launch.** Section 11.6 says the lines are far thicker than one launch needs. That is right for the push along the ring. For the pull outward the book has no figure, and Part G item 3 has the table: 0.2 to 4.3 kg/m holds the mean radius for every launch, 1.8 to 7.0 kg/m holds the ring still within a meter up to a fast Mars launch, and the crewed limit and the 30 km/s cargo launch need 27 and 182 kg/m for that.
12. **Section 11.6, the push along the ring.** The book has the casing swing 3.0 km along the ring against the reaction lines under one launch. With the LIMs holding the casing in its place, as in rounds 33 to 35, the casing slides 53 m, the reaction lines take under 1% of the push during the launch, and the cable takes the rest: it runs 0.067 m/s faster at the release and the mean radius is 22 m larger (Part F). The two pictures have to be made one, and the book needs to say how the 12 MN that seven heavy launches a day leave on the average gets to the ground.
13. **Section 10.1 and Chapter 7, "seven such launches fit in a day".** Part E: with the lines late and at 48 stations each release leaves the stations braking the mean radius with 2.5 to 3 MN for the next half hour, into the start of the next launch. Over five launches the gap error away from the sleds is 2 mm through the first launch of a day, and from the second launch on 8 to 15 mm through a launch and 11 to 20 mm around a release (4 to 10 and 8 to 15 mm with 192 stations). At the spacing of seven launches a day nothing builds up in five launches. A figure for the gap through a day of launches should wait for the layout of the lines.
14. **Section 10.2.** Still as round 34 reported: it uses the wave speed of a cable at rest.

## Files

- Report: `docs/round35_sled_with_the_plan_and_release_2026-12.md` (this file).
- Derivations: `docs/round35_derivations_2026-12.md`, T1 to T12.
- Tool: `tools/round35_plan.py` (`python tools/round35_plan.py <part>`; parts A1, A4, A5, B1, B2, B2s, B2x, B34, C, Cf, D0 to D7, D1f, D5f, E, E2, F, G1, G2, G4). `tools/round34_launch.py` got one optional argument (`grow_tol` in `plan_single`), with its default unchanged. No default of an existing tool was changed.
- Logs: `runs/round35_logs/`, one text file for each part, named in the section headings above.
