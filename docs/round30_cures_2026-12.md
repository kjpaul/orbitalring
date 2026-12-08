# Round 30: Paul's cures for the ring's shapes (December 2026)

Brief: `Vol_III/Claude_Code_instructions_round30_cures_2026-12-08.md`.
Tool: `tools/round30_cures.py` (about 16 minutes for all parts; a part can be run by itself, for example `python tools/round30_cures.py B F`). Logs: `runs/round30_logs/`, one text file and one JSON file for each part.
No default was changed. No earlier tool or log was edited. Nothing was written into `Vol_III`. The book is not changed by this report, and nothing here is a design for it.

Every result is marked:

- **[SIM]** simulated in time with round 27's lumped masses (the full forces, not the small-motion equations). This round adds holds, loads and a tension-only cable to it by subclassing.
- **[MODAL]** simulated in time with the equations of small motions, every shape stepped together, with true delays and loads that move. New in this round.
- **[FLAT-T]** the same on a straight strip, for the near field of a load. New in this round.
- **[LIN]** from a formula: the roots of the equations of small motions, one shape at a time (rounds 27 and 28's, and round 29's own, which agree).
- **[formula]** worked by hand or from a closed expression.
- **[ASSUMED]** a figure or a property that the book does not give. Each is swept, and the sweeps are listed near the end.
- **[BOOK]** read from the book's chapters and not computed here. **[unverified]** and **[SPECULATIVE]** mean what they say.

"Shape m" means m waves around the ring. Shape 1 holds the plain shift. The wavelength of shape m is 44,473 km / m.

## The plain answer

**With Paul's ideas, is there a combination that steadies every shape from the shortest that grows to the whole ring?**

In the equations, yes. One was found in which no shape grows, from the shift down to waves of 22 m [LIN, 144 shapes], and it holds in the time simulations as far as each of them reaches [SIM to shape 16; MODAL to 64,000 waves]. It uses three of Paul's ideas: the vertical anchor lines, the compensation tracks as the actuator, and loads placed so that their standing shapes cancel. It is not the book's bearing with things added. It changes what the bearing is for.

The combination:

1. **The casing's joints carry load along the ring.** With joints that slide freely, nothing found in any round holds the ring, and the lines cannot even hold the shift.
2. **Shapes 1 to 5: the bearing holds the gap, and worked vertical lines hold the casing.** The lines need a stiffness of 17 to 333 MN for each meter, shape by shape. A spool on the ground can do it: the hold stands the 41 s a pull takes to climb a line, with 9 s to spare.
3. **Shapes 6 and up: the bearing does not hold the gap.** It carries the casing's weight as a force and no more. The casing is held softly to a place that is measured from outside the ring. For shapes 6 to 100 that hold comes from lines worked at the ring (a winch at the top of the line, no delay). For the shorter shapes it comes through the compensation tracks, with round 28's damper that rides with the cable.
4. **Loads are placed evenly**, so that the place the casing has to be held to stays close to a circle.

With the lines worked from the ground only, shapes 6 to 64 are left growing over 2.6 to 7.5 days if the magnets' standing push follows the casing's curve, and not at all if it follows each body's own. Which the real magnets do is still not known.

**What it does not do.** "No shape grows" is not the same as "the ring can be used." Three things stand between them.

- **A launch.** The design launch moves the cable by 37 m in the even swelling, 53 m in shapes 1 to 5, 17 m in shapes 6 to 25, 3.8 m in shapes 26 to 100, 0.6 m in shapes 101 to 250 and 0.24 m in shapes 251 to 1,000 [MODAL]. Where the gap is free and the casing is held to a fixed place, the gap would have to take all of that. The gap is 0.1 m. So the casing's place has to be commanded along the cable's path, planned ahead for the whole ring, and the plan has to be right to about 2 parts in 1,000. Paul's reading that the mass driver is the smaller matter does not hold in this model. It is the largest disturbance found.
- **The pre-bend cannot take out the turn.** A command ahead of a load and a correction behind it can keep the gap within about 15 mm on the way, as the book says. They cannot leave the cable on its old path. The load turns the cable's path by (the load) / (m v² − T), and no force between the cable and the casing changes that, because it is the load's momentum [formula, confirmed by FLAT-T to three digits].
- **Nothing damps shapes 6 to 212.** In the combination those shapes neither grow nor die. An hour after the sled has stopped, a single design launch has left 14 m in shapes 6 to 25 and 2 m in shapes 26 to 100. A damper for them is open in the equations [LIN only].

**What it adds to the book's hardware** (the list with numbers is at the end):

- Worked vertical lines all around the ring, with spools or winches. To ride a design launch while holding the design circle they would be asked for 2.4 GN of pull in all, about as much as 1,050 of the book's 100 t trolley lines stand with.
- Casing joints that carry about 1e11 N along the ring for motions of seconds to hours.
- A bearing that is commanded as a force, with the support magnets' own stiffness cancelled to about one part in a million for shapes 6 to 100, and a new rule for the gap protection.
- Sensors on the casing every 1 to 3 km (15,000 to 44,000 places) that give its place against the Earth or the stars to millimeters, twenty times a second, no older than 10 ms.
- A plan of the cable's path for every launch, for the whole ring.

**What is still not shown.**

- Anything in the lumped-mass simulation beyond shape 16. The shapes between 16 and 64,000 waves rest on the equations of small motions, as formulas and as a time simulation of the same equations.
- The magnets. Whether a real attractive bearing can be run as a pure force, and which curve its standing push follows.
- The joints, the sensors, the winches, and the heat in compensation coils that would now run all the time.
- A launch with the plan in the loop. This round gives what the plan has to supply and what an error in it costs. It does not simulate a plan that is wrong in a realistic way.
- The lines as real lines (their own waves, sag and spacing), the uneven field, the Moon and the Sun with the holds in place, and any motion out of the plane.
- A hold by the LIMs, and a damper for the middle shapes, in any time simulation. Both are formulas only.

**The other questions, in one line each.**

- *The compensation tracks as a travelling actuator (Part A):* they can carry round 28's law. The force is tiny against their rating (159 N/m for a 10 mm wave, of 574 kN/m). The limit is the gap, and the casing's joints.
- *Vertical anchor lines (Part B):* yes for shapes 1 to 5, from the ground or from the ring, if the casing carries load along its length. Not otherwise.
- *Staggered factories (Part C):* Paul is right about the standing shape. Six equal loads placed evenly leave 3.3 m and no shift, where one leaves 7.5 m and a 9.3 m shift. Placement does nothing for the growth.
- *More tension (Part E):* it costs a fifth more cable or 15 MN of thrust for a year, and it buys little once Parts A and B are in place.
- *The cable that cannot push (Part F):* it still runs away on day 0. Round 29's doubt is answered by simulation.

## The models and their checks

| Check | Result |
|---|---|
| Round 29's equations against round 28's LIN, six cases from shape 1 to 16,000 [formula, two separate writings] | Growth rates agree to 0.1 % or better (for example 0.16595 and 0.16610 1/s at 1,000 waves). |
| MODAL against the roots with a delay, shapes 1 to 5 under the lines' hold | Where a shape grows the two agree to a few percent: 7.83e-4 against 7.73e-4 1/s at shape 5 with 60 s. |
| MODAL against SIM, a 5,000 t load switched on, 20 minutes [simulated two ways] | Shapes 1 to 4: 0.0 %. Shape 6: 0.2 %. Shape 8: 0.6 %. Shape 12: 3.1 %. Shape 16: 9.0 % (199 masses lose accuracy there). |
| MODAL against SIM, the first 15 minutes of the design launch (the sled reaches 6,936 m/s) | Shapes 1 to 4: 0.0 %. Shape 6: 0.1 %. Shape 8: 0.4 %. Shape 12: 2.0 %. Shape 16: 5.8 %. |
| FLAT-T against the formula for the cable's turn behind a load | 8.14e-6 radian both, at 30 km/s. 6.18e-6 both at 20 km/s. |
| The launch's own figures | Release at 190 min after 5.0 laps, as the book has it. |

One thing was learned about SIM on the way. A load set on a single lumped mass does not work in it. Its bearing carries only the smooth shapes (up to 16 waves), and the one mass sinks by kilometers. Loads have to be spread over the shapes the masses carry. Both models were given the same spread load in the checks above.

## Part A. The compensation tracks as a travelling actuator

### A0. The tracks and the law

[BOOK, Chapter 7] Two load compensation tracks pull the casing up and two lift compensation tracks pull it down. Each track is rated at 287 kN/m, so a pair gives 574 kN/m, and the design launch uses 398 kN/m at 30 km/s. The coils are 25 m long, the current comes up in 10 ms, and the leads are sized for pulses.

The law is round 28's, as round 29 restated it:

F = − k_a × (the casing's move outward from its place) − c_a × (its rate) + η × (the cable's sideways rate as seen riding on the cable),

with k_a = 10.8 N/m², c_a = 504 N s/m², η = 1e11 N s × (wavenumber)² between 6.3 km and 209 km, the whole law fading below 6.3 km, and nothing left on the gap. F pushes the casing outward and the cable inward. Two pairs that can each only pull give a force of either sign.

### A1. Does it steady the ring, with a delay, and with the joints locked and free?

e-fold time of the fastest growth, by shape [LIN; the delay in its Padé form]:

| The law, with | 6 | 16 | 64 | 100 | 250 | 1,000 | 4,000 | 7,000 | 16,000 | 64,000 |
|---|---|---|---|---|---|---|---|---|---|---|
| Joints locked (3.53e11 N), no delay | 3.3 d | 5.0 d | 7.5 d | none | none | none | none | none | none | none |
| Joints locked, 10 ms (a coil's rise) | 3.3 d | 5.0 d | 7.5 d | none | none | none | none | none | none | none |
| Joints locked, 30 ms | 3.3 d | 5.0 d | 7.5 d | none | none | none | none | none | none | 13.8 d |
| Joints locked, 100 ms | 3.3 d | 4.9 d | 7.5 d | none | none | none | none | none | 11.1 min | 22.4 d |
| Joints locked, standing push along each body's own curve | none | none | none | none | none | none | none | none | none | none |
| Joints free to slide, no delay or 10 ms | 75 min | 28 min | 7.4 min | 4.8 min | 2.1 min | 43 s | 16 s | 12 s | 9.7 s | 31 s |
| Joints that carry 1e10 N, 10 ms | 3.3 d | 5.0 d | 7.5 d | none | none | none | none | none | none | none |

[MODAL, the true delay, time step 1 ms, 240 s] A wave 10 mm high was set on the cable under a casing that sits in its place.

| Shape | Wavelength | Joints locked, 10 ms: the wave after 240 s | Largest force | Largest gap change | Casing's largest move | Joints free, 10 ms |
|---|---|---|---|---|---|---|
| 100 | 445 km | 7.4 mm (it is not damped here) | 0.0 N/m | 10.0 mm | 0.0 mm | not yet moved |
| 250 | 178 km | 9.3 mm | 0.0 N/m | 10.0 mm | 0.1 mm | not yet moved |
| 1,000 | 44.5 km | 0.86 mm | 6.0 N/m | 10.2 mm | 2.4 mm | the casing has slid 127 mm |
| 4,000 | 11.1 km | 0.00 mm | 144 N/m | 26.6 mm | 26.3 mm | run away |
| 7,000 | 6.4 km | 0.01 mm | 159 N/m | 18.4 mm | 16.5 mm | run away |
| 16,000 | 2.8 km | 3.3 mm | 21 N/m | 10.0 mm | 0.2 mm | run away |
| 64,000 | 695 m | 9.9 mm (the law has faded) | 0.0 N/m | 10.0 mm | 0.0 mm | not yet moved |

With no delay the figures are the same to the last digit shown. With 100 ms nothing runs away in the four minutes; the 11-minute growth that LIN finds at 16,000 waves has not had time to show.

So:

- **Joints locked: yes, from 100 waves (445 km) down to the law's short limit, with the coils' 10 ms.** Between 6 and 44 km the wave dies away in the time simulation as the roots say. Shapes 6 to 64 are left growing over days, or not at all, by the direction of the magnets' standing push.
- **Joints free: no, at any shape.** The casing slides along the tilted cable (B5).
- **Within the ratings: easily, as to force.** At the most 159 N/m is asked for a wave 10 mm high. The 574 kN/m of a pair would be reached only by a wave 36 m high. The limit is the gap.
- **Not covered by the ratings:** the coils and their leads are sized for the pulses of a launch. This law runs all the time, at a small force. [not assessed: the heat]

### A2. How much cable motion the ring can stand

Round 29's floor says that any motion of the short shapes that does not grow needs the gap to swing by at least 0.206 m for each meter the cable moves, whatever the law. That floor is for a casing still tied to the cable. The law of A1 does not tie the casing. It leaves the casing in its place, so the whole of the cable's wave is in the gap, and while the wave is being damped the casing's own move adds to it: up to 2.7 m of gap for each meter of wave [MODAL, A1].

| Gap that may be used | Cable motion by the floor [formula] | By the law as set [MODAL] |
|---|---|---|
| The whole 100 mm | 486 mm | 38 mm |
| 87 mm (100 mm less the 13 mm a launch is planned to use) | 422 mm | 33 mm |
| 15 mm (where the book's protection acts today) | 73 mm | 6 mm |

What stays inside it, for the shapes whose gap is free (6 and up):

| Disturbance | Cable motion in those shapes | Inside? |
|---|---|---|
| A 5,000 t load standing on the casing | 4.8 m at the most, standing [LIN, C3] | It is constant. It goes into the place the casing is held to, if the shape is known. |
| Six such loads placed evenly | 3.3 m, standing [LIN] | The same. |
| The uneven field | Standing. Round 27 found 34 m, 20 m and 8 m in shapes 2, 3 and 4 with no holds, and those are shapes whose gap is held. Its part in shapes 6 and up was not worked out. | It is constant, so it goes into the place the casing is held to. The size is not known here. |
| The Moon and the Sun | Under 1 m, in shape 2 [round 27b] | The gap is held at shape 2. |
| The design launch | 17 m, 3.8 m, 0.6 m and 0.24 m in the four bands from shape 6 to 1,000 [MODAL, D2] | No. Only if the casing's place is planned along the cable's path to about 2 parts in 1,000. |
| A launch of a tenth of the mass | A tenth of that | No. The plan has to be right to about 2 parts in 100. |
| What one design launch leaves, an hour after the sled stops | 14 m, 2.2 m, 0.43 m, 0.01 m | No. Nothing damps shapes 6 to 212. |
| A wave from any fault | | Only while it is under 38 mm, or 100 mm where there is no damper. |

### A3. A pre-bend ahead of a load and a correction behind it

**What no command can change** [formula]. The tracks push the cable and the casing against each other. Whatever they do ahead of a load and behind it, the casing has to end where it began and at rest, or the gap is lost. Then every meter of casing has been given, in all, the load's own push and nothing more, and every meter of cable that has passed has been given the same push in all, at the speed it passes. That fixes how far the cable's path is turned:

- turn = (the load) / (m_cable × (speed of the cable past the load)² − T), if the casing stays in its place and only the cable turns;
- turn = (the load) / (m_cable × (that speed)² + m_casing × (the load's speed over the casing)² − T), if the casing rides away with the cable.

It also fixes where the turned path points from: the middle of the load. A pre-bend and a correction can shape what the gap does on the way. They cannot take the turn out.

For the load that stands (5,000 t, 39.6 MN) the turn is 5.3e-6 radian. It is the corner of the standing shape in Part C. For the design launch:

| Sled's speed | Push, sled and spacecraft | Cable past the sled | Turn, casing in its place | Turn, casing riding | The path moves outward at the casing's place at |
|---|---|---|---|---|---|
| 0 | −81 MN | 8,847 m/s | −1.09e-5 | −1.09e-5 | 0 |
| 1,000 m/s | −78 MN | 9,847 | −8.4e-6 | −8.4e-6 | −0.008 m/s |
| 5,000 | −37 MN | 13,847 | −2.0e-6 | −1.9e-6 | −0.010 |
| 10,000 | +79 MN | 18,847 | +2.2e-6 | +2.1e-6 | +0.021 |
| 20,000 | +528 MN | 28,847 | +6.2e-6 | +5.9e-6 | +0.117 |
| 30,000 | +1,267 MN | 38,847 | +8.1e-6 | +7.6e-6 | +0.228 |

At 30 km/s the cable leaves the sled moving outward at about a quarter of a meter a second as the casing sees it. A casing brought back to where it stood would lose its 100 mm of gap in under half a second. So after the spacecraft the casing has to be left riding with the cable. That is the book's own plan read correctly: it brings the casing back to the cable, not to where it stood.

**The commands, simulated** [FLAT-T: a straight strip 410 km long, 50 m between points, the sled passing at a fixed speed]. "Planned pull" is the book's scheme (Section 7.7): the tracks pass the sled's own push to the cable all along the sled, and spread the spacecraft's push over a zone 75 ms long centered on it.

| Speed | Bearing | Gap changes on the way | Cable's slope behind; the formula | Gap behind the sled at the end of the run |
|---|---|---|---|---|
| 30 km/s | holds the gap (1e7 N/m²), no planned pull | 62 mm | 8.8e-6; 7.6e-6 | 46 mm after 1.5 s |
| 30 km/s | holds the gap, planned pull | 15 mm | 7.9e-6; 7.6e-6 | 9 mm after 1.5 s |
| 30 km/s | gap free, casing held to its place, planned pull | 42 mm | 8.14e-6; 8.14e-6 | 285 mm after 2.0 s |
| 20 km/s | gap free, planned pull | 32 mm | 6.18e-6; 6.18e-6 | 215 mm after 2.0 s |
| 1 km/s | gap free, planned pull | 43 mm | −8.36e-6; −8.36e-6 | 292 mm after 22.5 s |

- With the planned pull and the gap free, the casing itself moves 15 mm under the spacecraft at 30 km/s. The book has 13 mm, with its own shape of pull. The pull is 340 kN/m of the 574 kN/m the pair is rated for. [swept] A zone of 38 ms moves the casing 7 mm and asks 614 kN/m, over the rating; a zone of 150 ms moves it 31 mm and asks 202 kN/m.
- So the pre-bend does what the book says for the casing on the way.
- **What is left** is the turn, to the formula's last digit. With the gap free and the casing held to its place, the gap opens steadily behind the sled as the turned cable leaves: 0.3 m within 2 s. With the gap held, the casing rides with the cable, and the growth of round 28 starts in the wake: followed for 6 s at 30 km/s, the gap's change behind the sled passes 15 mm after 1.9 s and 100 mm after 5.8 s.

Either way the near field does not close. With the gap free the casing has to be commanded along the turned path (Part D). With the gap held the ring runs away.

### A4. What has to be measured, how finely, and from where

[From the law's own figures]

- **The casing's place across the ring, against something that is not the cable.** An error in it is a move of the casing of the same size, and that comes off the gap. So a few millimeters. The law reaches down to 6.3 km, so the place is needed every 1 to 3 km along the ring (15,000 to 44,000 places). Its fastest part is the cable's wave at 6.3 km, which passes at 11,415 m/s: 1.8 Hz. So about twenty readings a second, each no older than the 10 ms the law stands. The rate of the casing's move is needed as well.
- **The cable's place:** the casing's place plus the gap. The gap sensors give the second part.
- **The cable's slope along the ring,** to form its rate as the cable itself sees it: (rate at a fixed place) + 8,847 m/s × (slope). A slope taken from two places 1 km apart that are each wrong by 1 mm is wrong by 1e-6, which the law reads as a sideways speed of 12.5 mm/s. A wave 10 mm high at 11 km has 50 mm/s. So millimeters again, and it is the difference between neighbors that counts.
- **The standing shape.** The place the casing is held to has to follow the cable's own standing shape (meters from each standing load, tens of meters from the uneven field) without being tied to the gap. Round 28 found that centering the gap over 12 days does no harm and over 3 hours does.
- **For a launch,** the cable's path ahead of time, around the whole ring (Part D).

From where. The gap sensors cannot give any of it. Lines to the ground cannot give it between themselves (B7). What can is a sensor of the casing's own motion at each place, an accelerometer, for the fast part, tied down over minutes by a measure of place against the Earth or the stars for the slow part. Lofstrom reached the same for the launch loop (round 28, D1).

Whether such a measure exists at this accuracy was not established in this round. A search was read as summaries only, and the papers were not opened. By those summaries, the difference in place between two nearby satellites is found to about a millimeter from the carrier phase of navigation signals, after the fact (the TanDEM-X pair), and a low satellite's own place is found on board in real time to centimeters or decimeters. If that holds, the differences between neighbors that the law needs are within reach and the absolute place to millimeters in real time is not. [unverified]

For shapes 1 to 5 the lines' hold needs far less: the casing's place to about a tenth of a meter, every 100 km or so, a few times a minute.

## Part B. Vertical anchor lines for the long shapes

### B0. The line

The line is round 23's vertical line as round 27 worked it: a pull of 100 t at the ground, 147.5 t of line, 700 km long, top pull 2,255 kN. For each meter of line taken in at the ground the top pull rises 87.87 N. A line ten times heavier has ten times each. [round 27, from round 9's elastic hanging line; not recomputed]

- Worked from the ground: a spool at the anchorage. The change of pull reaches the ring after the stretch wave has climbed the line, 41 s. [formula]
- Worked from the ring: a winch at the top of the line, on the casing. It acts at once. The line travel is the same. The winch and its store of line then ride on the casing. [ASSUMED: no delay; the machine is not designed here]

A line only pulls. It holds a shape by pulling harder where the casing is high and easing where it is low, so it needs a standing pull to ease from.

### B1. How stiff the hold must be

[LIN] The gap is held for these shapes, so the casing takes the cable with it. The threshold is round 27's "steady in every case": the least stiffness of the lines, added up over the ring, for which the ring's stiffness as the turning ground sees it is positive. In MN for each meter the casing moves:

| Casing along its length | Shape 1 | 2 | 3 | 4 | 5 | 6 | 8 |
|---|---|---|---|---|---|---|---|
| Joints free to slide | cannot | cannot | cannot | cannot | cannot | cannot | cannot |
| 1e10 N | 47.5 | 67.3 | 100.2 | 146.3 | 205.6 | 278.1 | 462.6 |
| 1e11 N | 11.4 | 31.1 | 64.1 | 110.2 | 169.5 | 242.0 | 426.5 |
| 3.53e11 N (round 28's figure) | 8.5 | 28.2 | 61.2 | 107.3 | 166.6 | 239.1 | 423.6 |
| 1e13 N | 7.4 | 27.1 | 60.1 | 106.2 | 165.5 | 238.0 | 422.5 |

From shape 3 up the threshold is close to (m v² − T) × (waves)² / (radius)² × (the ring's length), which is 6.59 MN/m × (waves)². That is the 7,423 GN of the "hypersonic stiffness". It is what the lines have to out-pull.

### B2. A set of worked lines for shapes 1 to 5

[formula, from B1 and the line's figures] The hold is set at twice the threshold, shape by shape [ASSUMED, swept in B3]: 16.9, 56.5, 122.4, 214.6 and 333.2 MN/m. The control sorts the casing's move into shapes 1 to 5 and gives each its own stiffness. For each meter of amplitude of shape 5, at the line where the shape is highest:

| The set | Line mass for each meter of ring | Standing pull for each meter of ring | Change of pull at a line | Of its own top pull | Line taken in or let out | Largest shape 5 it can hold |
|---|---|---|---|---|---|---|
| 445 lines, 100 km apart | 1.5 kg/m | 23 N/m | 749 kN | 33 % | 8.5 km | 3 m |
| 1,779 lines, 25 km apart | 5.9 kg/m | 90 N/m | 187 kN | 8.3 % | 2.1 km | 12 m |
| 3,558 lines, 12.5 km apart | 11.8 kg/m | 180 N/m | 94 kN | 4.2 % | 1.1 km | 24 m |
| 445 lines, ten times heavier | 14.7 kg/m | 226 N/m | 749 kN | 3.3 % | 853 m | 30 m |
| 3,558 lines, ten times heavier | 118 kg/m | 1,804 N/m (1.9 % of the casing's weight) | 94 kN | 0.4 % | 107 m | 241 m |

For shape 1 the same sets need 38 kN (445 lines) or 4.8 kN (3,558 lines) for each meter, and 434 m down to 5 m of line.

- The line travel for each meter depends only on the total mass of line. For shape 5, 1 km of line for each meter takes 13 kg of line on each meter of ring, and 100 m for each meter takes 126 kg/m.
- "Largest shape 5 it can hold" is where the line that eases most goes slack.
- The standing pull is weight the cable has to carry. It lowers the cable's tension by 0.7 GN for each 100 N/m.
- How many and how far apart: shape 5 is 8,900 km long, so even 445 lines put 89 lines to a wave. The number is set by the pull and the travel, not by the spacing.

**What a launch asks of them.** If the lines hold the design circle through a design launch, they are asked for up to 53 N for each meter of ring [MODAL, D2], which is 2.4 GN in all. That is 667 kN at each of 3,558 lines (30 % of a 100 t line's top pull, 7.6 km of line), or 5.3 MN at each of 445 lines, which is more than twice what such a line stands with. To ease by 2.4 GN the set needs that much standing pull: about 1,050 of the 100 t lines, 3.5 kg of line for each meter of ring, at the least. If the lines' place is planned along the launch's path as the casing's has to be, they carry only what the plan gets wrong.

### B3. The delay the hold stands

[LIN roots] Shapes 1 to 5, gap held (1e7 N/m²), casing 3.53e11 N along its length. The lines' pull is late by the delay and goes through a filter with a corner at 0.1 rad/s [ASSUMED, swept]. "Holds" means no motion grows faster than 3e-6 1/s.

| Hold (× threshold) | Damping term | 0 s | 20 s | 41 s | 50 s | 60 s | 90 s |
|---|---|---|---|---|---|---|---|
| 1.2 | 30 s | holds | shape 5: 104 min | 19 min | 15 min | 12 min | 7.6 min |
| 1.2 | 100 s | holds | holds | holds | 2.5 h | 68 min | 11 min |
| 2.0 | 30 s | holds | 69 min | 14 min | 10 min | 8.2 min | 5.6 min |
| **2.0** | **100 s** | **holds** | **holds** | **holds** | **38 min** | **22 min** | **6.9 min** |
| 2.0 | 300 s | holds | holds | 9.1 min | 4.8 min | 3.7 min | 2.9 min |
| 3.0 | 100 s | holds | holds | 40 min | 11 min | 7.9 min | 4.7 min |

In every failing case it is shape 5 that grows first.

[MODAL, the true delay, the hold as set] Growth rates of shapes 1 to 5: with no delay and with 41 s every shape dies away. With 60 s shape 5 grows with an e-fold time of 21.3 minutes (the roots: 21.6).

So a spool on the ground holds shapes 1 to 5 with the hold as set, and a delay of 50 s does not. The margin is 9 s, and the filter a real hold needs is part of it. [swept] With the filter's corner at 0.02 or 0.05 rad/s the hold fails at 41 s; at 0.1 and 0.2 it holds; at 0.5 it fails.

One thing turned up under the 3e-6 line. The filtered pull still reaches the casing's own bounce on the bearing's spring a little, and that bounce grows with e-fold times of 756, 227, 105, 60 and 38 days at shapes 1 to 5. A damper across the gap for these shapes (1e3 N s/m², [ASSUMED, swept from 1e2 to 1e5]) removes it, and the combination carries one.

### B4. The hold in the time simulation

[SIM, 99 masses] Shapes 1 to 5 started together at 1 m in the cable and the casing. Casing 3.53e11 N along its length. The casing's amplitude in each shape, in meters:

| Case | After | Shape 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| No lines | 60 min | 6.6 | 147 | 406 | 800 | 1,390 |
| Lines worked from the ring | 60 min | 0.84 | 0.41 | 0.26 | 0.12 | 0.050 |
| | 240 min | 0.41 | 0.083 | 0.023 | 0.001 | 0.001 |
| Lines worked from the ground (41 s) | 60 min | 0.83 | 0.60 | 0.47 | 0.27 | 0.16 |
| | 240 min | 0.41 | 0.22 | 0.074 | 0.006 | 0.029 |
| A delay of 90 s | 60 min | 0.84 | 0.97 | 1.4 | 4.3 | 657, and the run stops |
| From the ring, casing's joints free | 240 min | 7.7 | 5.5 | 5.3 | 4.7 | 4.2, all growing |

For that 1 m release the lines are asked for at most 17.3 N for each meter of ring. With 3,558 lines ten times heavier that is 216 kN at a line (1.0 % of its top pull), 246 m of line, and 11 m/s of line at the fastest. The fastest moment is the release itself.

So the lumped-mass simulation confirms the hold, from the ring and from the ground, and confirms that it fails with a long delay and with free joints.

### B5. The casing's joints free to slide

[LIN] With the joints free the casing passes nothing along the ring. A stretch of casing on a cable that the shape has tilted is pulled along the ring by its own weight, 95,021 N for each meter and each unit of slope, and slides downhill. Vertical lines do not touch that. With the combination otherwise in place:

| What holds the casing along the ring | 1 | 5 | 16 | 64 | 250 | 1,000 | 4,000 | 16,000 |
|---|---|---|---|---|---|---|---|---|
| Joints locked, 3.53e11 N | none | none | none | none | none | none | none | none |
| Joints free, nothing | 63 min | 55 min | 28 min | 7.4 min | 2.1 min | 43 s | 16 s | 9.7 s |
| Joints free, the LIMs hold its place, 1 N/m² and 30 N s/m² | none | none | none | none | 28 min | 47 s | 16 s | 9.8 s |
| The same, 100 N/m² and 300 N s/m² | none | none | 103 d | none | none | none | 30 s | 16 s |
| Joints that carry 1e9 N | 63 min | 72 min | none | none | none | none | 73 s | none |
| Joints that carry 1e10 N | 72 min | none | none | none | none | none | none | none |
| Joints that carry 1e11 N | none | none | none | none | none | none | none | none |

- The LIMs can hold the casing's place along the ring for the long shapes and not for the short ones. They have 4.92 N/m, which holds the casing only on slopes under 5.2e-5: 367 m of amplitude at shape 1, 73 m at shape 5, 3.7 m at 100 waves, 0.37 m at 1,000 waves and 23 mm at 16,000 waves. [from the book's thrust figure; the LIMs as machines are not modeled]
- A casing that carries load along its length does it at every shape. 1e10 N is enough for shapes 3 and up. The hold of shapes 1 and 2 by vertical lines wants 1e11 N.

So with the joints free, vertical lines cannot hold the long shapes, and nothing in the book's hardware holds the short ones. The joints have to carry load along the ring for motions of seconds to hours, whatever they do over a day. A joint that gives slowly with the daily cycle and resists anything faster would serve both. [SPECULATIVE; not modeled]

### B6. The lines beside the LIMs sliding the casing along the ring

[LIN; the LIM figures are round 28's least-force law, recomputed and reproduced]

| Shape | Lines: stiffness | Pull for 1 m, each meter of ring | Delay stood | LIMs: thrust for 1 m | Casing slides | Largest amplitude within 4.92 N/m | Delay stood |
|---|---|---|---|---|---|---|---|
| 1 | 16.9 MN/m | 0.38 N/m | 60 s | 0.70 N/m | 59 m | 7.0 m | 300 s |
| 2 | 56.5 | 1.27 | 60 s | 2.11 | 54 m | 2.3 m | 120 s |
| 3 | 122.4 | 2.75 | 50 s | 3.81 | 52 m | 1.3 m | 120 s |
| 4 | 214.6 | 4.83 | 41 s | 6.02 | 51 m | 0.82 m | 120 s |
| 5 | 333.2 | 7.49 | 41 s | 8.89 | 52 m | 0.55 m | 120 s |
| 8 | 847.2 | 19.1 | 20 s | 22.8 | 59 m | 0.22 m | 60 s |

The two are different tools.

- The lines push on the ring from outside, hold the gap, and need the casing to carry load along its length. Their pull is small for each meter of ring and large at each line.
- The LIMs push the cable and the casing against each other along the ring. They hold a shape by sliding the casing tens of meters along the cable, which works only if the casing is free to slide that far. Their law here is the best case: it knows every position and speed of the shape.
- The LIMs run out of thrust at 7 m of shape 1 and at half a meter of shape 5. The design launch moves shapes 1 to 5 by 53 m. So the LIMs cannot hold these shapes through a launch, and the lines can only with far more line than the book has.
- A hold by LIMs has not been put through SIM in any round. [LIN only]

### B7. Can the same lines give the measurement of the casing's place?

[formula] Not by themselves. A line is a spring of 85.49 N/m between the ground and the casing, with a top pull of 2,255 kN. To see the casing move 1 mm from the line's own pull, the pull would have to be read to 0.085 N, which is 4 parts in 100 million. The line also stretches with its temperature and swings in the wind of the lower atmosphere, and its news of the top is 41 s old at the ground. [not computed: the line's thermal stretch and swing]

What the lines do give is a place for a ranging station. Every anchorage sits under its line's top, 700 km below it, on bedrock whose place is known, and a range takes 2.3 ms each way. The accuracy of such a range was not taken from a source. [unverified]

For shapes 1 to 5 the need is modest. The hold is 0.4 to 7.5 N/m for each meter of error, so an error of 0.1 m asks the lines for 0.04 to 0.75 N/m they need not give. For the shapes of Part A's law the casing's place has to be known every few kilometers to millimeters, and lines 12.5 to 100 km apart cannot give that between themselves.

## Part C. Fixed loads and where they are put

All of Part C is [LIN statics] unless marked: the place where the forces cancel, with the casing carrying 3.53e11 N along its length and the bearing holding the gap. None of these shapes is held unless the holds of Parts A and B are in place.

### C0. One load

The book's 5,000 t standing on 124 m of casing is 39.6 MN. It gives a shift of 9.3 m, and in shapes 2 and up 7.5 m outward at the load, 2.0 m outward at the far side, and 2.7 m inward at 70° from the load. Round 29 found 9.3 m and 7.5 m. The whole ring also sits 1.24 m lower for each such load.

The cable's move outward around the ring from one load, shapes 2 and up:

| Angle from the load | 0° | 5° | 10° | 20° | 30° | 45° | 60° | 90° | 120° | 150° | 180° |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Meters | 7.48 | 5.91 | 4.49 | 2.08 | 0.21 | −1.66 | −2.57 | −2.28 | −0.51 | 1.25 | 1.96 |

The shape is a corner at the load, 5.3e-6 radian, with the rest of the ring bent to meet it.

[swept] With the casing at 1e10 N along its length the shift is 1.7 m and the move at the load 4.9 m; at 1e11 N, 7.0 m and 7.1 m; at 1e13 N, 10.7 m and 7.6 m. The bearing's spring (1e5 to 1e9 N/m²) changes nothing. With the joints free there is no balance at all.

### C1. Equal loads placed evenly, and unevenly

N loads of 39.6 MN each. "Departure" is the largest move of the cable from its circle, outward or inward, from shapes 2 and up. "Shift" is shape 1.

| N | Placed evenly: departure | Shift | All within a quarter of the ring: departure | Shift | At random, 20 draws: departure, middle and worst | Shift, middle and worst | The ring sits lower by |
|---|---|---|---|---|---|---|---|
| 1 | 7.5 m | 9.3 m | 7.5 m | 9.3 m | 7.5; 7.5 m | 9.3; 9.3 m | 1.2 m |
| 2 | 9.4 m | 0 | 5.8 m | 17.3 m | 7.6; 12.1 m | 16.9; 18.6 m | 2.5 m |
| 3 | 6.5 m | 0 | 7.9 m | 25.5 m | 10.6; 16.3 m | 16.6; 25.6 m | 3.7 m |
| 6 | 3.3 m | 0 | 12.7 m | 50.6 m | 12.4; 21.8 m | 18.7; 45.8 m | 7.5 m |
| 12 | 1.6 m | 0 | 24.5 m | 101 m | 17.3; 26.3 m | 31.4; 78.6 m | 14.9 m |
| 24 | 0.82 m | 0 | 48.5 m | 202 m | 19.4; 42.7 m | 43.0; 125 m | 29.8 m |

- Placed evenly, N loads leave only the shapes whose number of waves is N, 2N, 3N and so on. The shift is gone from N = 2 on.
- Two loads opposite each other are worse than one for the departure (9.4 m against 7.5 m), because they press the ring oval and the oval is the softest shape after the shift. From three loads up the departure falls, and from six up it falls as 1/N: the ring becomes a polygon of N corners.
- Placed badly, the departure and the shift grow with the number of loads.
- The even part does not cancel. It is 1.24 m lower for each load, however they are placed.

### C2. A rule for placing loads, and how far off it a load can sit

Write each load as its weight F_j at its angle φ_j around the ring. For each number of waves m the loads add up to S_m = the sum of F_j exp(−i m φ_j). Shape m of the standing shape is S_m times the ring's softness at m waves.

- S_1 = 0: the loads' center of weight is at the Earth's center. No shift.
- S_2 = 0: they do not press the ring oval. And so on, as far up as the loads allow.

Equal loads placed evenly make S_m = 0 for every m that is not a multiple of N. Unequal loads can be placed to do the same for m = 1, 2 and 3.

The ring's softness, the amplitude of shape m for S_m = 1 MN:

| m | 1 | 2 | 3 | 4 | 6 | 8 | 12 | 24 | 100 |
|---|---|---|---|---|---|---|---|---|---|
| Meters | 0.236 | 0.071 | 0.033 | 0.019 | 0.0084 | 0.0047 | 0.0021 | 0.00053 | 0.00003 |

How far off. Six loads placed evenly (departure 3.27 m, no shift), then one of them moved along the ring:

| Moved by | Departure | Shift |
|---|---|---|
| 10 km | 3.28 m | 0.013 m |
| 100 km | 3.33 m | 0.13 m |
| 1,000 km | 3.80 m | 1.3 m |
| 3,000 km | 5.22 m | 3.9 m |

One of the six 10 % heavier: departure 4.0 m, shift 0.93 m. One of the six missing: departure 5.8 m, shift 9.3 m.

So a load moved 100 km from its even place costs about 0.13 m of shift, and the cost rises in proportion. A load that is missing, or one extra, costs what one load alone costs. The weights matter as much as the places. The rule has to be kept while the loads are being built and whenever one is moved or emptied, not only at the end.

### C3. What placement does for the control, and what it does not

**It does not change the growth.** A standing load is a constant on the right-hand side of the ring's equations. The roots are the same, and so are the e-fold times, with one load or with twenty-four placed well. (A load is also mass that rides on the casing. One 5,000 t load is 0.11 kg for each meter of ring when spread around it. A few change nothing; thousands would change the casing's mass. [not modeled])

**It changes what the holds carry all the time,** if they are set to hold the design circle:

- One load, with the lines holding shapes 1 to 5: the shapes rest at 9.3, 2.8, 1.3, 0.74 and 0.48 m, and the lines pull with up to 3.6 N/m more or less than their standing pull. That is 356 kN at a line with 445 lines and 45 kN with 3,558.
- Six loads placed evenly: shapes 1 to 5 are not pressed at all.

**It changes how far the casing's place has to be set off the circle** for the shapes whose gap is free. With the holds in place the cable's standing shape under one load moves 4.8 m at the most; under six placed evenly, 3.3 m. The casing has to be told that shape and held to it. A smaller shape is a smaller thing to get wrong.

The alternative to placing loads well is to let the holds rest about the loaded ring's own shape, as round 27 proposed for the uneven field. Then a badly placed load costs nothing steady, and what matters is only that the shape is known.

## Part D. The mass driver

### D0. The launch and its loads

[BOOK figures] A 5,000 t spacecraft on a 5,250 t sled 10 km long. Thrust 83.3 MN to 4,994 m/s (615 s), then 416 GW to 30 km/s over the casing. Release comes at 11,395 s (190 min) after 222,266 km (5.0 laps), as the book has it. Then the empty sled is braked at the same power for 97 minutes more and stops 7.6 laps from its start.

The push on the casing along the radius is (mass) × ((speed in space)² / radius − g): downward while the sled is slower than orbital speed, upward after.

| Sled's speed | Sled | Spacecraft |
|---|---|---|
| At rest | −42 MN | −40 MN |
| 5 km/s | −19 | −18 |
| 6,988 m/s | 0 | 0 |
| 10 km/s | +40 | +38 |
| 20 km/s | +270 | +258 |
| 30 km/s | +649 | +618 |

For scale, the casing's whole weight on the cable is 4.2e12 N. The push at 30 km/s, taken as spread around the ring, is 28.5 N on each meter, 0.03 % of the casing's weight. It is small. The ring's long shapes are soft, and that is what makes the answer large.

[ASSUMED] The motor's push along the ring (83.3 MN at the most) goes to the ground through the force spreader cable and the reaction lines (Section 11.6) and is left out, except in one run below.

### D2. The launch with the holds in place

[MODAL, shapes 0 to 1,000: wavelengths of 44 km and longer] The holds are the combination, with the lines worked from the ring. Where the gap is held the sled's push is put on the casing and reaches the cable through the bearing. Where the gap is free the compensation tracks are taken to pass the push to the cable as it comes (the book's scheme), so that the casing stays in its place and the cable moves under it. [ASSUMED]

The largest move of the cable around the ring from where it was:

| When | Sled's speed | Even swelling | Shapes 1 to 5 | 6 to 25 | 26 to 100 | 101 to 250 | 251 to 1,000 | Lines' pull, shapes 1 to 5 |
|---|---|---|---|---|---|---|---|---|
| 10 min | 4,876 m/s | −2.1 m | 9.6 m | 11.4 m | 1.5 m | 0.31 m | 0.083 m | 21 N/m |
| 40 min | 13,096 | 9.2 | 23.2 | 9.2 | 1.6 | 0.30 | 0.030 | 23 |
| 95 min | 20,922 | 15.9 | 25.6 | 7.8 | 1.5 | 0.27 | 0.024 | 35 |
| 20 min before release | 28,337 | 36.4 | 39.2 | 5.8 | 1.3 | 0.24 | 0.027 | 53 |
| At release | 29,980 | 36.1 | 28.0 | 8.8 | 1.4 | 0.23 | 0.028 | 51 |
| 20 min after release | 26,628 | −0.4 | 20.9 | 12.3 | 2.2 | 0.40 | 0.069 | 20 |
| Sled stopped | 0 | −6.9 | 15.5 | 11.8 | 2.0 | 0.36 | 0.026 | 19 |
| An hour after | 0 | 0.7 | 4.9 | 13.6 | 1.9 | 0.36 | 0.010 | 4.9 |
| **The largest in the run** | | **36.8 m** | **53.2 m** | **17.5 m** | **3.8 m** | **0.61 m** | **0.24 m** | **53 N/m** |
| The gap's largest change | | 0 | 0 | 17.4 m | 3.8 m | 0.61 m | 1.2 m | |

Reading it:

- **The whole ring swells and shrinks** by 37 m, and shapes 1 to 5 move 53 m. The casing goes with the cable there and the gap does not change. 37 m is 5 parts in a million of the ring's radius. By itself it harms nothing.
- **Where the gap is free the gap has to take what the cable does:** 17 m in shapes 6 to 25, 3.8 m in shapes 26 to 100, 0.6 m in shapes 101 to 250. In shapes 251 to 1,000 the cable moves 0.24 m and the gap changes by 1.2 m, because the riding damper there pushes the casing about as it works on the cable's forced motion. The gap is 0.1 m. So a casing held to a fixed place does not survive a launch in any shape that was modeled.
- **The gap's case is the casing's motion.** In shapes 1 to 5 the casing moves with the cable, 53 m. In the shapes whose gap is free it moves 0.03 m or less in shapes 6 to 250, and up to 1.3 m in shapes 251 to 1,000, where the riding damper acts.
- **What is left after the launch.** With the sled stopped the cable still moves by 15 m, 16 m, 3.8 m, 0.57 m and 0.08 m in the five bands from shapes 1 to 5 down to 251 to 1,000. An hour later it is 6.5 m, 14 m, 2.2 m, 0.43 m and 0.01 m. The lines take shapes 1 to 5 down slowly. The riding damper takes out shapes 213 and up. Shapes 6 to 212 keep what the launch gave them, and the book plans seven to fourteen launches a day.

**The way out the book already has is the plan.** The sled's place, speed and mass are known, so the cable's path is known ahead, and the casing's place can be commanded along it. The force for that is small: the casing weighs 12 t a meter and the path moves by meters in minutes. What it costs is knowledge.

- The plan has to cover the whole ring, not the 2,250 m around the spacecraft, and the whole launch, the braking and the hours after.
- What the plan gets wrong stays in the gap. The cable moves 23 m in all in the shapes whose gap is free (the bands' largest values added, so an upper figure). A plan that is right to 1 part in 100 leaves about 230 mm in the gap. One that is right to 1 in 1,000 leaves 23 mm. [from the run, scaled: the equations are linear]
- The gap's parts change at up to 0.10 m/s in shapes 6 to 25, 0.05 m/s in shapes 26 to 100 and 0.03 m/s in the shorter bands.

[swept] The same launch with other holds, shapes 0 to 250. The largest move of the cable in each band, in meters:

| Holds | Even | 1 to 5 | 6 to 25 | 26 to 100 | 101 to 250 | Lines' pull |
|---|---|---|---|---|---|---|
| As above | 36.8 | 53.2 | 17.5 | 3.8 | 0.61 | 53 N/m |
| Lines worked from the ground (41 s); round 28's law from shape 6 up | 36.8 | 59.1 | 16.4 | 3.8 | 0.61 | 60 |
| The lines' hold at 3 × threshold | 36.8 | 57.0 | 17.5 | 3.8 | 0.61 | 89 |
| The gap held up to shape 8 | 36.8 | 53.2 | 9.9 | 3.8 | 0.61 | 53 |
| The motor's push along the ring put on the casing under the sled as well | 35.5 | 61.2 | 17.5 | 3.8 | 0.61 | 65 |
| A launch of a tenth of the mass, the same speeds | 3.7 | 5.3 | 1.7 | 0.38 | 0.061 | 5.3 |

The moves scale with the mass launched. They do not depend much on which hold is used. They are the cable's own answer to the push.

### D3. The launch without the control

[MODAL] The book's bearing: the gap held at every shape (spring 1e7 N/m²), no lines, no law. The launch starts from a ring at rest in its balance and is itself the disturbance. "Goes wrong" is taken as the moment the force the bearing has to give to keep the casing with the cable first differs from the casing's weight by a set amount anywhere on the ring [ASSUMED measures].

| Shapes in the model | A tenth of the casing's weight (9.5 kN/m) | The weight (95 kN/m) | The tracks' rating (574 kN/m) | The ring's departure from its circle by then |
|---|---|---|---|---|
| 0 to 100 | 368 s | 525 s | 645 s | 4.8 km |
| 0 to 400 | 65 s | 104 s | 133 s | 323 m |
| 0 to 1,000 | 20 s | 37 s | 49 s | 58 m |

The more shapes the model carries, the sooner it goes wrong, because the shorter shapes grow faster. With shapes down to 44 km it is well under a minute after the sled starts to move. The shapes shorter than 44 km are not in this run. A3 follows the same thing on a strip near the sled down to 100 m: at 30 km/s the gap behind the sled is off by 15 mm after 1.9 s. So the real figure is seconds, and it is set by the bearing, not by the launch. A ring that is not launching goes the same way from any disturbance.

## Part E. The tension the ring lacks

### E1. What would close the gap, and what each costs

[formula; the sizing is the book's own quadratic in `ring_altitude.py`, called with arguments]

The ring has 683.0 GN. The edge of the test is 841.7 GN. The 158.7 GN between them is the rise from 527 km to 700 km: the ring carries the angular momentum of the orbit it was built on, and that is short of a free orbit's at 700 km by 92.1 m/s on every kilogram.

**1. Angular momentum from outside during the spin-up, the cable as it is.**

- The ring is given the 92.1 m/s it lacks: an impulse along the ring of 4.73e14 N s in all. Over the 362 days of the deployment that is 15.1 MN, or 0.34 N on each meter.
- The cable then runs at 8,434 m/s in place of 8,331, and its tension is 861 GN: the edge, not past it. The same cable is at 15.8 GPa in place of 12.5, a factor of 1.59 under its 25 GPa in place of 2.0. It stretches 3.15 % in place of 2.5 %, so the ring would have to be built 44 km lower, at 484 km, to end at 700 km.
- By thrusters on the casing [figures of round 27b's table, from the THOR Drive manuscript; none is simulated or measured]: 4.8 million tonnes of propellant and 989 GW for the 362 days at the 2 kV point, or 1.5 million tonnes and 2,669 GW at the 20 kV point. The deployment's own LIMs draw 1,067 GW at the most.
- By lines to the ground that carry load along the ring during the spin-up: 15.1 MN is 1.7 % of what the 3,558 reaction lines are built to take along the ring. **This is against Paul's ruling that the ring is not attached to the Earth before the deployment ends. It is listed and not designed.**

**2. A ring that ends at the radius it was built at.**

- This is the October 2026 quadratic. It sits on the edge for every stress, casing, hardware, altitude and direction (round 28, C2).
- Cable 125,691 kg/m in place of 103,569 (21 % more), at 8,270 m/s, tension 845.6 GN. Ring mass 6.12 Gt in place of 5.14. Deployment energy 18.8 EJ in place of 19.2.
- The catch is the cable's stretch. A cable under 12.5 GPa is 2.5 % longer than at rest. If the radius is not to rise, the cable has to be made that much longer on the way: paid out or spliced in under load, 1,112 km of it, or put in already stretched. The book's cable rises because it stretches. [not designed; how is not known here]

**3. A different cable.**

- A stiffer material brings the ring toward the edge and never past it: margin 0.811 at 500 GPa, 0.897 at 1,000 GPa, 0.946 at 2,000 GPa.
- A lower stress does not help (0.827 at 5 GPa, 0.788 at 25), nor does a lighter casing, resized (0.766 at 3,000 kg/m).
- Past the edge takes more than a free orbit's momentum, and only the outside can give that.

### E2. What more tension buys, alone and with Parts A and B

[LIN] e-fold time of the fastest growth. "The ring on the edge" is the October 2026 ring.

| The ring, and what holds it | 1 | 2 | 5 | 8 | 16 | 64 | 250 | 1,000 | 4,000 | 16,000 |
|---|---|---|---|---|---|---|---|---|---|---|
| The book's ring, the book's bearing (1e7 N/m²) | 16.5 min | 11.2 min | 8.7 min | 7.5 min | 5.2 min | 93 s | 24 s | 6.0 s | 1.4 s | 257 ms |
| The ring on the edge, the same bearing | 16.7 min | 11.4 min | 9.5 min | 9.3 min | 9.1 min | 9.1 min | 8.3 min | 76 s | 4.8 s | 320 ms |
| The ring on the edge, the gap held rigidly | 16.8 min | 11.5 min | 9.5 min | 9.3 min | 9.1 min | 9.1 min | 9.1 min | 10.0 min | none | none |
| The book's ring, lines for 1 to 5, the book's bearing above | none | none | none | 7.5 min | 5.2 min | 93 s | 24 s | 6.0 s | 1.4 s | 257 ms |
| The ring on the edge, the same | none | none | none | 9.3 min | 9.1 min | 9.1 min | 8.3 min | 76 s | 4.8 s | 320 ms |
| The book's ring, the combination | none | none | none | none | none | none | none | none | none | none |
| The ring on the edge, the combination | none | none | none | none | none | none | none | none | none | none |

- The lines' thresholds for shapes 1 to 5 on the edge are 10, 33, 73, 128 and 199 MN/m, against 8, 28, 61, 107 and 167 for the book's ring. More tension does not lower what the lines have to do. The thresholds follow (m v² − T), which for the heavier cable is larger.
- With the gap held rigidly, more tension stops the growth of the shapes shorter than about 10 km and slows the longer ones from seconds to about 9 minutes. With a real bearing, which gives, the short shapes grow in seconds again.
- With the combination nothing grows on either ring, and the tension is not what does it. Where the gap is free the tie that makes the growth is gone. Where the lines hold they hold the same.

So more tension is not a cure by itself and adds little to the others. What it would give is time: if the bearing's law fails and the gap is held again, the long and middle shapes grow in minutes and not seconds, where the bearing is stiff enough. That is worth something as a fallback and costs a fifth more cable.

## Part F. The cable that cannot push

[SIM] Round 27's lumped masses, with the cable's springs changed so that a spring pulls when it is longer than its rest length and does nothing when it is shorter. The casing's pieces are free along the ring, as in round 27b. The states are those of the design run of the deployment. The start is the whole ring moved off-center as a plain shift. The table gives how far the casing's circle is off-center, in meters. "Both ways" is round 27b's cable, which can push.

| Day | Tension | Start | Cable | 20 min | 40 min | 60 min | 80 min | 100 min | 120 min | e-fold, last 40 min | Slack share at 40, 80, 120 min |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | 0 | 1 m | both ways | 1.56 | 6.42 | 22.1 | 65.9 | 193 | 586 | 18.3 min | |
| 0 | 0 | 1 m | tension only | 1.57 | 5.44 | 17.3 | 53.0 | 189 | 843 | 14.5 min | 0.49, 0.55, 0.33 |
| 0 | 0 | 100 m | tension only | 158 | 505 | 1,533 | 4,801 | 18,180 | 92,050 | 13.5 min | 0.51, 0.63, 0.24 |
| 2 | 9.0 MN | 1 m | tension only | 1.56 | 6.41 | 22.2 | 65.0 | 179 | 502 | 19.6 min | 0.00, 0.41, 0.59 |
| 5 | 64 MN | 1 m | tension only | 1.55 | 6.38 | 22.1 | 66.1 | 195 | 568 | 18.6 min | 0.00, 0.12, 0.45 |
| 5 | 64 MN | 100 m | tension only | 155 | 548 | 1,765 | 5,370 | 18,670 | 85,960 | 14.4 min | 0.47, 0.59, 0.29 |
| 10 | 331 MN | 1 m | tension only | 1.54 | 6.34 | 22.1 | 66.4 | 196 | 594 | 18.3 min | 0.00, 0.00, 0.22 |
| 20 | 2.19 GN | 1 m | tension only | 1.51 | 6.21 | 22.0 | 67.2 | 200 | 605 | 18.2 min | 0.00, 0.00, 0.00 |
| 20 | 2.19 GN | 100 m | tension only | 151 | 621 | 2,202 | 6,712 | 19,160 | 53,180 | 19.3 min | 0.00, 0.31, 0.57 |

On every day the cable that can push gives the same row as day 0's first to within 3 % (18.2 to 18.3 minutes).

Checks on day 0 [SIM]:

- With no springs along the cable at all, every mass a satellite tied to the casing only across the gap: 1, 1.6, 3.7, 6.3, 8.4, 9.8, 11.4 m at the same times. It drifts. It does not run away.
- Tension only with 99 masses in place of 49: 843 m becomes 838 m at 120 min. With the bearing's spring at 1e5 in place of 1e3: 834 m.
- Shape 2 started at 1 m, after 60 min: 114 m both ways, 78 m tension only. Shape 8: 1,290 m and 1,130 m.

What the runs show. On day 0 the cable has no tension. For the first ten minutes or so the whole cable is slack and the ring moves as free satellites do: it drifts. The drift takes up the slack on part of the ring. From then on a third to three quarters of the cable is taut, the taut part pulls as a hoop does, and the shift runs away. Once it is running away it grows faster than the cable that can push, not slower.

**So round 29's doubt is answered. A cable that cannot push still runs away on day 0.** It starts a little later, and that is all the difference. From day 5 on, a 1 m shift does not slacken the cable in the first hour, and the two cables are the same until the shift is hundreds of meters. Round 27b's 17.9 minutes for day 0 is not the tension-only cable's rate, but the tension-only cable's is no slower.

[Limits] The slack cable here is pieces that pass no force. A real slack cable inside a casing with a 100 mm gap would buckle sideways and touch. That is not modeled.

## The combination, shape by shape

### S1. Every shape from the whole ring to the shortest

[LIN] e-fold time of the fastest growth.

| What holds the ring | 1 | 5 | 6 | 8 | 16 | 64 | 100 | 250 | 1,000 | 4,000 | 16,000 | 64,000 | 1,000,000 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| The book's bearing alone (it holds the gap at every shape) | 16.5 min | 8.7 min | 8.3 min | 7.5 min | 5.2 min | 93 s | 60 s | 24 s | 6.0 s | 1.4 s | 257 ms | none | none |
| **The combination, lines worked from the ring** | none | none | none | none | none | none | none | none | none | none | none | none | none |
| The same, the standing push along each body's own curve | none | none | none | none | none | none | none | none | none | none | none | none | none |
| The combination, lines worked from the ground (41 s) | none | none | 3.3 d | 2.7 d | 5.0 d | 7.5 d | none | none | none | none | none | none | none |
| The same, the standing push along each body's own curve | none | none | none | none | none | none | none | none | none | none | none | none | none |
| The combination (ring), the casing's joints free to slide | 62 min | 54 min | 75 min | 56 min | 28 min | 7.2 min | 4.7 min | 2.1 min | 43 s | 16 s | 9.7 s | 31 s | 11.7 min |
| The combination (ring), the law 30 ms late in place of 10 | none | none | none | none | none | none | none | none | none | none | none | 13.8 d | none |
| The combination (ring), 100 N/m² of spring left on the gap above shape 5 | none | none | 4.3 min | 4.3 min | 4.2 min | 3.3 min | 58 s | 13.9 min | none | none | none | none | none |
| The combination (ring), 1 N/m² left on the gap above shape 5 | none | none | 16.5 h | 10.6 h | 9.8 h | 27.9 h | none | none | none | none | none | none | none |

"None" means that nothing grows faster than 1e-7 1/s, an e-fold time of 116 days. Over 144 shapes from 1 wave to 2 million (22 m), the fastest growth found with the lines worked from the ring is none. With the lines worked from the ground it is 2.6 days, at shape 9.

Three things to read from it.

- **With the lines worked from the ring, no shape grows,** whichever curve the magnets' standing push follows.
- **With the lines worked from the ground,** shapes 6 to 64 are left to round 28's law, and they grow over days if the push follows the casing's curve.
- **The spring left on the gap is the hard figure.** With 1 N/m² left on the gap above shape 5, shapes 6 to 64 grow in half a day. With 100 N/m² they grow in minutes. The support magnets' own stiffness is about 1.0e6 N/m² (round 28, from an earlier log). So it has to be cancelled to one part in a million at the long end, and kept so.

[swept] The combination's own figures, lines worked from the ring. "Ok" means that no shape of the 144 grows.

| Figure | Values |
|---|---|
| Hold of the casing to its place, shapes 6 to 100 (N/m²; N s/m²) | 0.3; 84: grows in 8.1 d at shape 6. 1; 153: 20 d. 3; 266: 100 d. **10.8; 504: ok.** 30; 840: 5.0 min at shape 96. 100; 1,534: 41 s at shape 96. 10.8 with no damping: 2.4 min at shape 96. |
| The shortest shape the lines act on | 5: 2.6 d at shape 9. 16: 3.4 d at shape 32. 50: 4.8 d at shape 51. **100: ok.** 150: 41.5 d at shape 138. 250: 35 d at shape 151. |
| The shapes whose gap is held | 1 to 2: 12 min at shape 3. 1 to 3: 14.5 min at shape 4. **1 to 5: ok.** 1 to 8: ok. 1 to 12: ok. |
| Bearing's spring where the gap is held | 1e5, 1e6, **1e7**, 1e8 N/m²: all ok. |
| Damper across the gap where it is held | 0: 38.5 d at shape 5. 1e2, **1e3**, 1e5 N s/m²: ok. |
| The lines' hold of shapes 1 to 5 | 1.2 × threshold with 100 s, 2 × with 30 s, **2 × with 100 s**, 2 × with 300 s, 4 × with 100 s: all ok. |

The hold of the casing for shapes 6 to 100 has a narrow window. Too soft, and the slow growth of round 28's law comes back. Too stiff, with the filter the lines' pull goes through, and the shapes near 100 waves run away in minutes. The damping in it is needed. The gap has to be held up to shape 5 and no fewer.

**A damper for the middle shapes** [LIN only; not in the launch runs]. In the combination nothing takes the cable's waves out between shapes 6 and 212. Round 28's riding damper was carried up to shape 6, as a plain force for each m/s of the cable's sideways rate as the cable sees it, with the lines worked from the ring:

| Damper | Does any shape grow? | The cable's own waves die away in, at shapes 6, 8, 16, 50, 100, 212 |
|---|---|---|
| 10 N s/m² | no | 10 h, 6.9 h, 6.0 h, 5.8 h, 5.8 h, 110 min |
| 100 N s/m² | no | 65 min, 42 min, 36 min, 35 min, 35 min, 29 min |
| 1,000 N s/m² | no | 3.2 h, 34 min, 3.7 min, 3.5 min, 3.5 min, 3.4 min |

So such a damper is open in the equations. It pushes on the casing with the same force, the casing's hold has to take that, and so it costs gap as round 28's does. How much was not worked out.

### S2. The combination in the time simulation

[SIM, 199 masses, shapes up to 16] Shapes 1, 3, 6, 8, 12 and 16 started together at 1 m in the cable and the casing.

- **The book's bearing, no lines:** after 30 minutes the shapes stand at 1.3, 19, 59, 105, 313 and 1,000 m. Every shape runs away.
- **The combination, lines worked from the ring:** after 3 hours the casing is at 0.26 m in shape 1, 0.024 m in shape 3, and 2 to 8 mm in shapes 6 to 16. The cable in shapes 6 to 16 swings between 1 and 7 m for the three hours and does not run away. All of that swing is in the gap (16 m at the most in this run), which is the point of Part D: the simulation shows that nothing grows, not that the gap is kept.

That is LIN's answer in a model that was written separately: where the lines hold and the gap is held, the motion dies; where the gap is free, nothing grows and nothing damps it. It covers shapes up to 16 only.

## What each part of the combination adds to the book's hardware

Not designed. Each line says what the equations ask for.

**The lines.**

- Vertical anchor lines all around the ring, worked as a set by one control that sorts the casing's move into shapes 1 to 5.
- A spool at each anchorage, or a winch at the top of each line. From the ground the hold has 9 s of margin on delay; from the ring it has no delay and the winch rides on the casing.
- For shapes 6 to 100 the hold of the casing to its place needs the lines worked from the ring, or else those shapes are left to round 28's law and may grow over days.
- Size: for a 1 m release of all five shapes, 17 N for each meter of ring. To hold the design circle through a design launch, 53 N for each meter, 2.4 GN in all, which needs at least 3.5 kg of line for each meter of ring and line travel of kilometers. The book's anchor system is about 5 kg for each meter of ring and has no spools.
- Their standing pull is weight on the cable: 0.7 GN of tension for each 100 N/m.

**The casing.**

- Joints that carry 1e11 N or more along the ring for motions of seconds to hours.

**The bearing.**

- For shapes 1 to 5: it holds the gap as the book has it, with a damper across the gap. This needs the gap sorted into ring-wide shapes, so the gap sensors all around the ring have to be read together.
- For shapes 6 and up: a force that is commanded, not a gap that is held. The support magnets' own stiffness (about −1.0e6 N/m²) has to be cancelled to about 1 N/m² for shapes 6 to 100 and to about 100 N/m² near 1,000 waves (S1, the last two rows).
- The law of A1 through the compensation tracks, running all the time, within 10 ms.
- A different rule for the gap protection, which today goes back to holding the gap (round 28, B5).

**The sensing.**

- The casing's place across the ring against the Earth or the stars, every 1 to 3 km, to millimeters, twenty times a second, no older than 10 ms; and the difference between neighbors to a millimeter.
- For the lines: the casing's place to a tenth of a meter every 100 km, a few times a minute.

**The plan.**

- For every launch, the cable's path around the whole ring through the launch, the braking and the hours after, right to about 2 parts in 1,000 for the design launch.
- The standing shape under the loads and the uneven field, known and set into the place the casing is held to.

**Open in the equations and not part of the combination.**

- A damper for shapes 6 to 212 (S1).
- More tension as a fallback (E2).

## Assumed figures and how they were swept

| Figure | Value | Sweep and where |
|---|---|---|
| Casing along its length | 3.53e11 N (round 28's) | 0, 1e9, 1e10, 1e11, 1e12, 1e13 (B1, B5, C0, A1) |
| The shapes whose gap is held | 1 to 5 | 1 to 2, 3, 8, 12 (S1); 8 in the launch (D2) |
| Bearing's spring where the gap is held | 1e7 N/m² | 1e5 to 1e8 (S1); 1e3 and 1e5 in SIM |
| Damper across the gap where it is held | 1e3 N s/m² | 0, 1e2, 1e5 (S1) |
| The lines' hold | 2 × threshold | 1.2, 3, 4 (B3, S1, D2) |
| Its damping term | 100 s | 30, 300 s (B3, S1) |
| Its filter | 0.1 rad/s | 0.02 to 0.5 (B3) |
| Its delay | 0 or 41 s | 0 to 90 s (B3, B4) |
| Hold of the casing to its place, shapes 6 to 100 | 10.8 N/m², 504 N s/m² | 0.3 to 100 N/m², and no damping (S1) |
| The shortest shape the lines act on | 100 | 5, 16, 50, 150, 250 (S1) |
| Round 28's law | its own figures | swept in round 28; its delay here 0 to 100 ms (A1) |
| Spring left on the gap above shape 5 | 0 | 1 and 100 N/m² (S1) |
| Direction of the bearing's standing push | along the casing's curve | both (A1, S1) |
| The line set | | six sets (B2) |
| The LIMs' hold of the casing's place | | 0.1 to 100 N/m² (B5) |
| The compensation zone | 75 ms (the book's) | 38 and 150 ms (A3) |
| Where the sled's push goes where the gap is free | to the cable | not swept: on the casing it would throw the casing |
| The motor's push along the ring | to the ground | put on the casing (D2) |
| The launch's mass | the design launch | a tenth (D2) |
| The measures of "goes wrong" | 9.5, 95, 574 kN/m | all three shown (D3) |
| Loads: number, placing, size | 5,000 t each | 1 to 24, four ways of placing, one heavier, one missing (C1, C2) |
| Tension-only cable: masses, bearing spring, size of the start | 49, 1e3, 1 m | 99, 1e5, 100 m (F) |
| "Growing" means a rate above | 1e-7 1/s (116 days) | 3e-6 in the delay table of B3, as said there |

## Where this round differs from rounds 27 to 29, or adds

1. **A load on one lumped mass.** SIM cannot take it; the load has to be spread over the shapes the masses carry. Rounds 27 and 28 did not put point loads into SIM, so nothing of theirs is affected.
2. **Round 29's Doubt 1** (the cable at no tension) is settled by simulation: it still runs away.
3. **Round 28's law with an outside hold.** Round 28 held the casing to its place through the bearing. Holding it from outside, by lines worked at the ring, removes the growth over days at shapes 6 to 64 that round 28's law leaves.
4. **Round 29's cure B** (more tension) is confirmed as buying little.
5. **Round 29's finding on a moving load** is carried to the whole ring: the turn of the cable's path adds up to tens of meters over a launch.
6. **The lines' hold and the bearing's bounce.** A delayed and filtered hold from outside slowly drives the casing's bounce on the bearing's spring. A damper across the gap for the held shapes removes it. Round 27 took the bearing as rigid in its delay runs and did not see this.

## What the model leaves out

- Motion out of the plane.
- The magnets. The bearing is a spring where the gap is held and a commanded force where it is not.
- The lines as lines: their own waves, sag, swing and spacing. They are a pull spread evenly along the ring that answers the casing's move, late by one delay.
- The winch and the spool as machines, and the power to work them.
- The joints, beyond a stiffness along the ring.
- The uneven field, the Moon and the Sun with the holds in place.
- A plan for a launch that is wrong in a realistic way, and the handover between launching and not launching.
- The shapes shorter than 44 km in the launch on the ring. The strip of A3 covers them near the sled for a few seconds.
- The heat in compensation coils that run all the time.
- Bending in SIM and in the launch on the strip beyond round 28's figures.
- A slack cable that buckles and touches.

## Sources

No paper was opened in this round. The physics rests on rounds 27 to 29, whose sources are listed in their reports, and on the book's Chapters 7, 10 and 11, which were read for the figures.

Search results read as summaries only, for A4 (the papers were not opened; nothing in this report depends on them):

- [Precise determination of the baseline between the TerraSAR-X and TanDEM-X satellites (abstract)](https://ui.adsabs.harvard.edu/abs/2008cosp...37.1562K/abstract)
- [DLR record on TanDEM-X baseline determination](https://elib.dlr.de/73970/)
- [Real-time onboard orbit determination of a low satellite with navigation signals, GPS Solutions 2021](https://link.springer.com/content/pdf/10.1007/s10291-021-01198-9.pdf)
- [GPS World, orbit determination of low satellites with real-time corrections](https://www.gpsworld.com/innovation-orbit-determination-of-leo-satellites-with-real-time-corrections/)
