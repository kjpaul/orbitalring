# Round 32: a factory on the ring, from first principles (2026-12-09)

Report only. Nothing was written to the book. The models are new code (`tools/round32_sim.py`), written for this round from Newton's second law: point masses, springs, gravity and the bearing's force, stepped forward in time. Nothing was imported from the tools of rounds 26 to 31 and nothing was taken from the launch loop literature. The runs are in `tools/round32_factory.py`, the logs in `runs/round32_logs/`, the figures in `docs/round32_figures/`, and every formula that is used for a check is derived in `docs/round32_derivations_2026-12.md`.

Each result below is marked SIM (simulated in time), FORMULA (derived in the derivations file) or ASSUMED.

## The plain answer

**How does the ring carry a factory?** With its hoop, and it has plenty to spare. A 5,000 t spacecraft on the casing turns the cable's path at that place by 5.3 millionths of a radian (SIM). After the load the cable runs on inward, by 8 m at the most, 3,200 km after the load, and then comes back: the path closes on itself around the Earth in a new shape, between 8 m inside and 6 m outside the old circle (SIM, with the hold described below; figure `figC_factory_on_the_ring.png`), and the tension falls by about 1 MN out of 683,000 MN (SIM). At the load nothing comes near a limit: the track bows 13 mm over 10 km against the 41 cm it is allowed, the bearing pushes with 412 kN/m against the support tracks' cap of 491 kN/m, and the cable's stress changes by 2 parts in a million. Your picture of the load being taken by the 12,200 kg/m of spare tension is right in that sense. One spacecraft uses 9 millionths of it.

**What does it take?** The ring has to keep its shape while it does this, and with a bearing that simply holds the gap it does not (SIM, Parts A and B). The reason is simple and it does not come from anybody's paper. Add Newton's law for a meter of cable to Newton's law for the meter of casing that rides on it, and the bearing's force drops out. What is left says: **cable and casing locked together move as one body at the ring's momentum velocity, 7,412 m/s, and that is 92 m/s less than the orbital velocity at 700 km, 7,504 m/s.** The cable alone is far above orbital velocity and holds its shape. The locked pair is below it, and a bend in the pair grows. In terms of tension the same condition reads T >= 842 GN, and the book has 683 GN.

In the simulation three things together made the ring keep its shape for three days, with one load, with six, and with the two stations of Section 3.2 (SIM, Parts C and D):

1. **A bearing that does not copy every move of the cable.** The casing follows the cable's shape smoothed over a length, at two thirds of its sideways movement, with the damping on the following error. The other way to the same end is 1.3% more angular momentum in the ring (a cable at 8,434 m/s or more, 862 GN), after which the casing may follow fully.
2. **Vertical anchor lines with spools as an active hold for the long shapes** (off-center, oval, up to 20 waves around the ring), at 48 stations, with a brake that rides along with the travelling shape.
3. **The LIMs holding each stretch of casing in its place along the ring**, with 0.5 to 0.8 N/m of their 1.6 N/m.

**What is not shown.** Three things, and they matter:

- The ring model has masses 62 km apart, so its bearing law smooths over 200 km. With that the largest gap error is 62 to 145 mm, outside the limit. It is a product of the smoothing, in two parts: the law does not quite follow a standing shape of several meters (this part goes with the square of the smoothing length and is 400 times smaller at 10 km), and it rounds off the corner at the load (FORMULA: 0.4 x turn x smoothing length, 21 mm at 10 km and 11 mm at 5 km). The fine straight model was not run with the law in this round, so a gap inside 15 mm is not demonstrated.
- A spacecraft put on at once, instead of over a day, lost the gap in 1.2 hours in the ring model (SIM).
- The hold asks the line stations for 15 to 26 MN of change in pull with one load (9 MN with six at even places). A station of five trolley lines carries 11.3 MN in all.

So: the ring can carry a factory, the cable and the tension are not the problem, and the downward force does have a solution in the simulation. The solution is not free. It is a control law for the bearing, lines that work, and LIMs that hold, and its gap at the load still has to be shown with a fine model.

## Part A. A string, a moving string, and a rider

### Steps 1 and 2: the string (SIM, checked against FORMULA D1 and D2)

A string of 103,569 kg/m under 683.0 GN between two eyelets 20 km apart, masses 10 m apart, with the 39.6 MN load over 124 m at mid-span. Figure `figA1_string_shapes.png`.

| Speed, m/s | m v^2 - T, GN | Position at the load, m | Formula | 5 km ahead of the load, m | 5 km after it, m | Turn of the path, microradians | Formula |
|---|---|---|---|---|---|---|---|
| 0 | -683.0 | -0.2899 | -0.2890 | -0.1459 | -0.1456 | +57.98 | +57.98 |
| 1,000 | -579.4 | -0.3406 | -0.3407 | -0.1630 | -0.1797 | +68.19 | +68.34 |
| 2,000 | -268.7 | -0.7272 | -0.7345 | -0.3300 | -0.4016 | +146.1 | +147.4 |
| 2,400 | -86.4 | -2.2470 | -2.2834 | -0.9967 | -1.2617 | +452.7 | +458.1 |
| 2,700 | +72.0 | -0.0109 | -0.0085 | 0.0000 | -2.7624 | -551.7 | -549.9 |
| 4,000 | +974.1 | -0.0007 | -0.0006 | 0.0000 | -0.2033 | -40.65 | -40.65 |
| 8,847 | +7,423.3 | -0.0001 | -0.0001 | 0.0000 | -0.0267 | -5.335 | -5.335 |

A positive turn is the string pulled back up after the load (a sag). A negative turn is the path sent downward and left there. The slow cases near 2,568 m/s take longest to settle and are 1 to 2% short of the formula when the run ends.

- **At rest** the string is the guitar string: a sag on both sides, 0.29 m at the load, held by the tension.
- **Running below 2,568 m/s** (the speed of a bend along the string) it still sags on both sides, but more: the tension that pulls it back is in effect T - m v^2. At 2,400 m/s the sag is nearly eight times the sag at rest.
- **Running above 2,568 m/s** the string arrives straight (0.00000 m ahead of the load at every speed), is turned at the load, and leaves straight on the new line. The tension does not pull it back. At 8,847 m/s the turn is 5.335 microradians, the formula's value to four figures, and the dip under the load itself is 0.11 mm on masses 10 m apart (formula 0.08 mm). That dip is the book's "less than a fifth of a millimeter". It is the bend across the load, and it is right. What the book's string model leaves out is the turn: 5 km past the load the cable is 27 mm below its old line, and it keeps going.

### Step 3: the rider (SIM, checked against FORMULA D3 and D4)

A casing of 12,000 kg/m that does not run and has no tension, riding on the running cable through a spring bearing, in a straight box with no ends, started from a random shape of 1 micrometer. Bearing stiffness 1e4 to 1e7 N/m for each meter and each meter of gap (ASSUMED, three decades), tensions 683, 842 and 1,000 GN, the seven speeds. Log `partA_step3_rider.txt`, figure `figA3_rider_shapes.png`.

The 84 runs of the box sort into three kinds (SIM; the growth is set beside FORMULA D4 for the same spring):

| Cable speed | T = 683 GN | T = 842 GN | T = 1,000 GN |
|---|---|---|---|
| 0 to 2,400 m/s | keeps its shape | keeps | keeps |
| 2,700 m/s | grows (bend speed 2,568 m/s) | keeps (bend speed 2,851 m/s) | keeps (3,107 m/s) |
| 4,000 m/s | grows | grows | grows |
| 8,847 m/s | grows | grows | grows |

- **Below the bend speed of the string the pair keeps its shape**, at every stiffness. The random start spreads out and stays about twice its first size.
- **Above the bend speed the pair with a spring bearing always has a band of wavelengths that grows**, whatever the tension. At 4,000 m/s the rates are 0.08 to 3.6 /s, at wavelengths from 0.2 to 10 km depending on the stiffness, and they match the formula within 3% in all twelve runs (for example 1.112 /s simulated against 1.147 at 1e6 N/m2 and 683 GN). This band is the casing bouncing on the bearing's spring in step with the slower of the cable's two bends. It is there even where the condition for an exactly held gap is met (4,000 m/s is far below the 7,969 m/s that 683 GN allows).
- **At 8,847 m/s it grows at all three tensions.** At 1,000 GN: 0.186, 0.591, 1.857 and 6.016 /s for the four stiffnesses against 0.193, 0.612, 1.934 and 6.121 from the formula. At 683 GN the shape was 33,000 times larger after 66 s at the softest spring and grew at 6.57 /s (formula 6.67) at the stiffest.
- The stiffer the spring, the shorter the wavelength that grows fastest and the faster it grows. No stiffness in the four decades holds the shape, and a damper on the gap does not help (Part B).
- The pair's sideways momentum stays at zero to 1e-7 kg m/s in every run. In the quiet runs the energy account is at the rounding of the totals.

**Between eyelets, with the spacecraft on the casing** (SIM; 30 km between eyelets, casing over the middle 24 km, spring 1e6 N/m2, the load put on over 5 s, 40 s). Up to 2,400 m/s at every tension, and at 2,700 m/s for 842 and 1,000 GN, the pair takes the load as the string did: a sag of 0.2 to 2.8 m with the gap error between 0.2 and 2.5 mm. (At 2,400 m/s the 40 s were not enough for the sag to reach its final form: a bend moves upstream at only 168 m/s there. The figure shows it on its way.) The lower half of the figure shows the casing at 8,847 m/s: quiet up to the load, and after the load a wave that grows as it runs downstream, the same for all three tensions. At 4,000 and 8,847 m/s the casing left the cable at every tension, with the load (after 13 to 18 s) and without it (a random shape of 0.1 mm grew to tens of meters in 20 s). At 2,700 m/s and 683 GN the quiet stretch kept its shape for the 20 s, because the growth is swept out of the far end, and the loaded one did not. The energy account holds in the runs that keep their shape; in the runs that blew up it does not (worst case 6.3 times the work done, not broken out by run), since by then the shapes are tens of meters and the step no longer follows them.

So statement 2 of the brief is right for the cable and not for the pair, and the tension that would make a locked pair hold (842 GN) is not enough by itself when the lock is a spring: the bearing's law has to be right as well (Part D).

## Part B. The ring

**Checks with known answers** (log `partB1_checks.txt`, formulas D5 to D7): free masses in orbit return to their start after one period (5,926.38 s) within 4.2 m of 44,473 km at a step of 0.5 s, and the error falls by four when the step is halved; a stiff hoop at rest, moved 1 m off-center, follows cosh(t sqrt(g/2R)) to five figures (44.9276 m after 6,000 s); the cable alone breathes with a period of 2,304.25 s against the formula's 2,304.43 s. Energy and angular momentum are kept to 1e-15 of their size. **The tension:** started on the circle at the book's speeds, the balance of one cable mass asks for 682.93 GN and a strain of 2.4997%. The book has 683.0 GN and 2.5%.

**The quiet ring with a spring bearing** (SIM, log `partB2_quiet_ring_spring_bearing.txt`): 720 masses in each body, 61.8 km apart, bearing stiffness 100 to 100,000 N/m per meter per meter of gap (ASSUMED), with and without a damper on the gap, started as a circle, 1 m off-center, as an oval of 1 m, and with a ripple of 1 mm. Every one of the 35 runs ends with the casing on the cable, between 4.5 and 21 minutes after the start. Started as a perfect circle, the growth starts from rounding errors of a billionth of a meter. What wins is always the shortest ripple the masses can hold: about 250 km with 720 masses and 128 km with twice the masses, which is what a growth in proportion to 1/wavelength must do. A ripple seeded at 445 km grew at 0.0163 /s in the simulation against 0.0166 /s from the formula for an exactly held gap; halving the step and doubling the masses gave the same. The energy of the growing ripple comes out of the cable's run: total energy and angular momentum stay constant to rounding while it grows.

**Shortest wavelength:** the ring's masses hold a ripple well from about 8 masses a wave, 494 km with 720 masses and 247 km with 1,440. Shorter shapes were studied on the straight stretch of Part A (masses 4 to 100 m apart), where the ring's curve and the change of gravity along the stretch are left out; at the ends the cable is fed in straight, or the box has no ends.

## Part D, step 4: what makes the ring keep its shape

Taken before Part C, as the instructions say, because the quiet ring does not keep its shape. Each run starts with every shape from 1 to 40 waves at 0.1 mm and lasts 3 hours. The numbers are growth per 1,000 s; negative means the shape dies away. Log `partD4_what_holds_the_shape.txt`, figure `figD4_what_holds_the_shape.png`.

| Tools | 1 | 2 | 3 | 4 | 6 | 8 | 12 | 16 | 24 | 40 | Gap error |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Spring bearing alone | -0.77 | 0.14 | 0.81 | 1.23 | 1.30 | 1.35 | 1.81 | 2.47 | 3.98 | 7.56 | touches at 8 min |
| Following law alone | 1.04 | 1.47 | 1.61 | 1.65 | 1.60 | 1.44 | 0.30 | -0.03 | -0.04 | -0.10 | over 1 m at 101 min |
| Law + lines, brake fixed to the ground | -0.44 | 0.26 | 0.60 | 0.70 | 1.18 | 1.52 | 1.99 | 2.26 | 2.29 | 1.35 | over 1 m at 62 min |
| Law + lines, no brake | -0.02 | 0.49 | 0.16 | -0.05 | 0.01 | 0.00 | -0.02 | -0.02 | -0.05 | -0.08 | 1.4 mm |
| Law + lines with the riding brake | -0.10 | 0.41 | 0.16 | -0.16 | -0.27 | -0.24 | -0.28 | -0.19 | -0.05 | -0.08 | 0.8 mm |
| **The held ring: law + lines + LIM hold** | -0.03 | -0.18 | -0.23 | -0.26 | -0.26 | -0.31 | -0.38 | -0.37 | -0.05 | -0.07 | 0.7 mm |
| Held ring with the cable at 8,480 m/s | -0.03 | -0.18 | -0.23 | -0.28 | -0.26 | -0.31 | -0.38 | -0.36 | -0.04 | -0.05 | 0.4 mm |

The held ring gave the same figures with twice the masses and with half the step.

What each tool adds:

- **The following law** (FORMULA D9, then SIM). The casing is asked to stand at 1/1.5 of the cable's shape smoothed over a length, a spring and a damper act on the error, and the gap opens a little in proportion to how fast the shape passes an observer riding along at 8,213 m/s. It stops the growth of every shape shorter than about 2,800 km (16 waves and up). The casing may copy at most 79% of the cable's sideways movement (FORMULA); 67% was used. Three details decided whether it worked: the smoothing (so that the bearing does not answer the cable's short ripples), the damper on the error and not on the gap's rate (a damper between cable and casing feeds the bend that travels slower than the cable; this showed in every scan), and the casing's knowledge of its own shape, which the law needs and a gap sensor alone does not give [SPECULATIVE as hardware: inertial and survey measurement of the casing's shape to millimeters]. Used in the ring runs: stiffness 3e4 N/m2, smoothing 200 km, tau 3 s. For a real bearing the scan of FORMULA D9 gives no growth with 1e7 N/m2 and a smoothing of 10 km.
- **More angular momentum instead.** With the cable at 8,480 m/s (momentum velocity 7,546 m/s, tension 943 GN) the casing may follow the smoothed cable fully. The long shapes grow exactly as before (the last row but one of an earlier scan: 1.06, 1.47, 1.61 for shapes 1 to 3), so the faster cable replaces only the "two thirds", not the lines and not the smoothing.
- **The long shapes** (1 to about 12 waves) grow with any bearing at an e-fold of 10 to 16 minutes, because nothing ties the ring to the Earth: off-center 1.04 per 1,000 s (doubling in 11 minutes), oval 1.47. This is gravity, not the bearing. **Vertical anchor lines with spools** stop it: the pull of each station changes in proportion to the casing's height there, 2 N/m for each meter of ring and each meter of height in the held ring, for shapes up to 20 waves, at 48 stations. A brake in the lines that is fixed to the ground makes every shape grow faster. A brake that rides along with the shape at 7,928 m/s (the controller knows the shape all around the ring) damps them.
- **The casing's place along the ring.** With the lines on, the oval still grew (e-fold 35 minutes). A shape that stands nearly still on the casing lets the casing slide downhill along the cable into the low places, which makes them lower. A hold along the ring by the LIMs of 0.1 N/m for each meter of slide ended it. Joints that carry load ended it for the oval and moved it to shape 3, so the LIM hold is the tool.

## Part C. The factory

The held ring, 720 masses, three days. The load is mass on one casing mass, and the bearing's commanded support rises with it. Log `partC_factory_on_held_ring.txt`, figure `figC_factory_on_the_ring.png`.

| Load, put on over a day | Off-center | Oval | Shape 3 | Shape 6 | Mean radius | Tension | Gap error, last 6 h | Line station | LIMs |
|---|---|---|---|---|---|---|---|---|---|
| One spacecraft, 39.6 MN | 0.98 m | 1.29 m | 2.58 m | 0.50 m | -0.33 m | -1.3 MN | 82 mm | 14.7 MN | 0.46 N/m |
| Station 20,000 kg/m x 1 km, 63.3 MN | 1.57 m | 2.06 m | 4.13 m | 0.80 m | -0.52 m | -2.1 MN | 132 mm | 23.5 MN | 0.74 N/m |
| Station 100,000 kg/m x 100 m, 69.7 MN | 1.72 m | 2.27 m | 4.55 m | 0.88 m | -0.57 m | -2.3 MN | 145 mm | 25.9 MN | 0.81 N/m |
| Six spacecraft at even places | 0.00 | 0.00 | 0.00 | 2.99 m | -1.96 m | -7.8 MN | 62 mm | 8.9 MN | 0.31 N/m |
| Spacecraft and equal counterweight opposite | 0.00 | 2.58 m | 0.00 | 1.00 m | -0.65 m | -2.6 MN | 90 mm | 16.7 MN | 0.51 N/m |
| One spacecraft, cable at 8,480 m/s | 0.98 m | 1.29 m | 2.59 m | 0.50 m | -0.32 m | -1.3 MN | 80 mm | 14.7 MN | 0.46 N/m |
| One spacecraft put on at once | stopped after 1.2 h: gap error over 1 m | | | | | | | 15.7 MN | 0.49 N/m |

1. **Is there a shape in which the ring stands with the load on it?** Yes (SIM). Over the last 6 hours of the three days every shape is constant to a millimeter (off-center 0.979 to 0.979 m). The columns of the table are the sizes of the separate shapes; added up, the casing with one spacecraft stands between 7.95 m inside the old circle (26 degrees of the ring after the load, in the cable's direction of travel) and 5.99 m outside it (72 degrees after the load), with a corner at the load. The 1 km station: 12.7 m inside to 9.6 m outside. The 100 m station: 14.0 and 10.5 m. Six spacecraft: 4.65 m inside between the loads to 2.22 m outside at each load. At the load (FORMULA D2 and D8, the turn itself SIM in Part A): turn 5.3 microradians, dip across the load 0.09 mm, push on the bearing 412 kN/m for the spacecraft and 158 kN/m for the 1 km station, both inside the support tracks' cap of 491 kN/m. The station of 100,000 kg/m over 100 m asks for 792 kN/m, which is 88 t on a meter against the allowance of 50 t: it has to stand on at least 176 m.
2. **What changes in the cable.** Tension: -1.3 MN for one spacecraft and -7.8 MN for six, beside 683,000 MN. The spacecraft spread around the ring is 0.112 kg/m, beside the 12,200 kg/m that would use the tension up. Path: the turn at the load and the new shape. Speed: the ring shrinks 0.33 m, and by its angular momentum the cable runs 0.0004 m/s faster (FORMULA). Part of the load is taken by the lines in this arrangement, which is why the tension falls less than F / 2 pi = 6.3 MN.
3. **Does the standing shape matter?** Not to the cable's stress (2 parts in a million). Not to the track: 13 mm of bow over 10 km at the turn (FORMULA, turn x length / 4), and the long shapes bow a sled's length by micrometers. To the gap it matters only through the bearing's law, see the plain answer: 62 to 145 mm in the ring model (with one load the largest error is 64 degrees after the load, where the shape swings from inside to outside; with six it is at a load), expected 11 to 21 mm with a smoothing of 5 to 10 km, not demonstrated.
4. **Does it stay?** For three days, yes, in every run where the load came on over a day. Put on at once, no.

Energy and momentum in these runs: after the work of the bearing, the lines, the LIMs and the arriving mass is counted, 2e5 to 2e6 J are left over, of 1.3e20 J in the ring.

## Part D. The tools

1. **Compensation tracks ahead of and behind the load** (FORMULA D8, log `partD1_patterns.txt`; the turn SIM in Part A, the truss figures not simulated). The casing is held up by the bearing alone, so whatever pattern the six tracks make, the total push on the cable equals the load and acts at the load's center. The turn of the cable's path is the total push divided by m v^2 - T. No pattern takes the turn out and none moves it. A pattern can only reshape the path inside its own length, and the truss pays: spreading the spacecraft over 250 m lowers the push on the bearing from 412 to 253 kN/m and asks the truss for 6.2e8 N m, which bends a truss of EI = 2e12 N m2 (ASSUMED) by 1.7 m. To keep that inside 15 mm the truss needs 2e14 N m2. An up-pull of 200 kN/m over 250 m ahead and behind, with the middle carrying the difference, asks for 7.8e9 N m and changes nothing past the pattern. The smallest change of the gap and the least disturbance come from the plain pattern: support right under the load.
2. **Placement** (SIM, table above). Equal loads at even places remove every shape that does not repeat with them: six spacecraft leave no off-center, oval or three-cornered shape, only shape 6 (2.99 m) and a smaller ring (-1.96 m), and the lines' pull drops from 14.7 to 8.9 MN. A counterweight opposite removes the off-center shape and doubles the oval. What a standing load leaves in the cable is a turn, not a wave, so a second load cannot cancel it: two downward loads turn the path twice (FORMULA). The runs with 2, 3, 12 and 24 loads, unequal loads and two loads close together were not made.
3. **The rest of the hardware.** Used: the gap's set point (inside the law), the LIMs (hold along the ring), vertical lines with spools. Tried and found wanting: reaction lines as they are (their 14,400 N/m for the whole ring is 3e-4 N/m for each meter and each meter, thirty times softer than the weakest hold along the ring that was tried, 0.01, and a softer one was not tried), a deeper truss (FORMULA D3 with the truss added: it steadies only shapes shorter than about 22 m at EI = 2e12; holding a 1 km shape would need 4e15 N m2). Not tried: the mass driver's sleds as movable mass.

## Part E. The answers

Paul's statements:

1. *"The load should not even affect the cable until the 12,000 kg/m initial tension is removed."* **Right in part.** Right: the hoop's spare tension carries the load, and one spacecraft uses 9 millionths of it (SIM, Part C). Not right: the cable is affected from the first tonne. Its path turns at the load (SIM, Part A) and the ring takes a new shape. And the spare tension is not what runs out first. The locked pair loses its hold on its shape below 842 GN, and the book's 683 GN is already below it.
2. *"The cable has excess velocity, so every meter of it wants to fly outward on a tangential trajectory and a local deflection downward does not change that."* **Right for the cable. Not right for cable and casing locked together.** The cable alone, at 8,331 m/s against an orbital 7,504 m/s, runs straight through a load and keeps its shape (SIM, Part A step 2). The pair with the gap held moves as one at 7,412 m/s, below orbital velocity, and its bends grow (SIM, Parts A step 3 and B).
3. *"The orbital ring really is like a guitar string, the tension pulls in both directions and that tension works directly against the deflection."* **Right up to 2,568 m/s, not right at 8,847 m/s.** Below the bend speed the string sags on both sides and the tension pulls back (SIM). Above it the bend is on the downstream side only and the tension does not pull it back (SIM). What meets the load there is the cable's momentum, 7,423 GN, which keeps the turn small. It does not return the path.
4. *Masses placed so that waves cancel; compensation tracks ahead of and behind the load.* **Placement: right in part.** Even placement cancels the long shapes and eases the lines (SIM). It cannot cancel a turn with another load. **Tracks ahead and behind: not right** as a way to take out or move the turn (FORMULA D8); they can spread it at the truss's cost.

The earlier rounds' statements:

- a. *A bend grows when the bearing holds the gap, at every wavelength the bearing can follow.* **Right, for a bearing that holds the gap exactly or by a spring, with the book's figures** (SIM: every stiffness over three decades, growth within 3% of the formula). It is not true of every bearing: with the following law the shapes of 16 waves and more do not grow (SIM), and the cause, a momentum velocity below orbital velocity, can also be removed at the source.
- b. *Under a load the cable's path is turned by load / (m v^2 - T), on the downstream side only, and is not pulled back.* **Right** (SIM: 5.335 microradians, 0.00000 m upstream). On the ring the path is not pulled back by the string either; it closes around the Earth in a new shape.
- c. *A 5,000 t load moves the ring by meters, not millimeters.* **Right around the ring.** Eight meters inside to six outside with the lines holding (SIM). At the load itself the numbers are millimeters and less, and the cable, its stress and the track's straightness do not feel the meters. The bearing's law does, through the gap.

## Part F. The earlier rounds

Read last, as a digest of `docs/round27*.md` to `round31*.md` made by a helper after the runs of Parts A to D were set and the verdicts above were drafted. Two disclosures: while looking for file formats I saw three lines of the handoff notes and the chapter map about rounds 27 and 28 (the 10.9 minute doubling and the margin 0.811); my own figures were already computed.

Where this round agrees with them:

- The condition T >= 841.7 GN with mu = 10,754 kg/m, the margin 683.0 / 841.7 = 0.811, the growth of k x 1,171 m/s (here k x 1,173 m/s from the same formula with 682.93 GN, and within 3% in the particle runs), the momentum velocity 7,412.2 against 7,504.3 m/s, and the October 2026 design point sitting exactly on the edge. This round reached them without the launch loop papers and without any paper: they follow from adding two of Newton's equations. Rounds 28 and 29 are right on this.
- The turn of load / (m v^2 - T), downstream only: the same 5.3 microradians.
- The long shapes: round 27 gives the off-center shift an e-fold of 15.7 minutes, the oval 11.2 and shape 3 9.9. This round: 16.0, 11.3 and 10.4 minutes with the following law in place. Agreed.
- More tension alone buys little (round 30): agreed. It removes the need for the "two thirds" and nothing else.
- A damper fixed to the casing destabilises (round 28): agreed, and the same holds for a brake fixed to the ground.
- Free joints let a shape grow (round 29): agreed, as the casing sliding downhill, cured here by the LIMs.

Where it differs:

- **Round 28: "no law that holds the gap steadies the ring", with a gap that would have to swing 1.6 to 1.9 times the amplitude.** This round finds a law that steadies every shape shorter than 2,800 km with a gap that swings one third of the cable's sideways movement (FORMULA D9: at least 21%; SIM). I judge this round right for the short and middle shapes, because the particle runs show it and twice the masses and half the step change nothing. The two statements may not be about the same thing: for the long shapes (round 28's 9 to 70 m of gap per meter for shapes 1 to 5) this round agrees that the gap cannot do it, and uses lines.
- **The size of the standing shape.** Rounds 28 to 30 give 9.3 m off-center and 1.3 m less radius for 5,000 t, for the ring standing free at its balance point. This round has an off-center part of 0.98 m and 0.33 m less radius, and 8 m inside to 6 m outside in all, because its lines hold the ring to its circle and carry part of the load. The size is the same order. Both are right for their own case. The free figure is the shape the ring would take if the lines' reference were let follow it.
- **Which tools hold the long shapes.** Round 31 uses the LIMs for shapes 1 to 12 and the gap's set point above. This round uses lines for shapes 1 to 20 and the LIMs only along the ring. Both stay inside 1.6 N/m. This round's lines ask for more pull than five trolley lines give. I cannot say which is better from these runs.
- **A load put on at once.** Round 31 reports a planned launch inside 3.5 mm of gap. This round's arrangement lost the gap with a spacecraft put on at once. The models differ (round 31 plans ahead for the load's path; this round's law waits for the gap to return), and this round's coarse smoothing is the likely cause. Not settled here.

## Checks

- Energy and momentum: accounted for in every model. The work of the bearing's pair of forces, of the loads, the lines, the LIMs and the guide is added up with the scheme's exact rule, and what is left over is at rounding in the ring's checks (1e-15 of the ring's energy) and 1e-6 of the load's work on the string at rest. On the fast string 0.3 to 0.4% of the load's work is left over, and at 2,700 m/s 29%: there the guide at the far end takes the cable back to the axis from 2.8 m off it, and the guide's pull along the cable is not in the model.
- Half the time step and twice the masses: the string (Part A), the seeded ripple (Part B), the quiet ring (same time to touch with half the step; sooner with twice the masses, as a growth in 1/wavelength must), and the held ring (identical growth table).
- One error of method was found and removed on the way: forces that depend on speed must use the speed at the end of the step, or the cable's curved path shows up as a false sideways speed of 0.4 m/s. The step now predicts it.

## Where the round stopped

Not done: the fine straight model with the following law at the load (the gap inside 15 mm), a spacecraft arriving or leaving at once with a short smoothing, the lines' reference following the standing shape (to bring the pulls inside 11.3 MN), placement with 2, 3, 12 and 24 loads and with two loads close together, runs longer than three days, and the sleds as movable mass. The three-day runs took two and a half hours of computing, which is where the session went.

## What this means for the book [for Paul to rule on, nothing changed]

- Sections 3.2 and 16.2 ("hypersonic stiffness", "deflects by less than a fifth of a millimeter", "for local mass the cable's stiffness is effectively unlimited"): the 0.09 mm is the bend across the load and is right. The statement that the cable holds its place is not: it is turned, and the turn is carried around the ring.
- The ring's own figure v_mom = 7,412.2 m/s is the figure that decides whether the locked pair holds its shape. The rising quadratic of November put it below the orbital velocity by construction, since a ring raised from a lower orbit by its own motors keeps the angular momentum of the lower orbit. The reaction lines are the book's tool for adding angular momentum from the ground [SPECULATIVE: 4.7e14 N s are missing, about two weeks of the lines' full rated pull].
- Chapter 7 says the gap "is held by the active control system" and gives no law. The law is where the ring's shape is won or lost.
