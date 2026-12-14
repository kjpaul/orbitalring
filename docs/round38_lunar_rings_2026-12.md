# Round 38: the lunar rings

Report for Paul, 14 December 2026. Brief: `Vol_III/Claude_Code_instructions_round38_lunar_rings_2026-12-14.md`. Tool: `tools/round38_lunar_rings.py`. Formulas: `docs/round38_derivations_2026-12.md` (W1 to W9). Logs: `runs/round38_logs/`. Nothing in `Vol_III` was edited.

## The plain answer

**The repository's `lunar/` model is a track on the ground, not a ring.** It has the Moon's surface radius, rails in place of a bearing, no cable and no casing. I added a height above the surface to it as a new case, and its results on the ground are unchanged, line for line. The rings themselves are sized here for the first time.

**Paul's design statements, checked:**

| Statement | Verdict |
|---|---|
| Many rings in any great circle plane | Holds. One addition: on a steel ring over the poles the sideways force on the bearing is a fifth of the casing's weight, because the steel cable is so heavy. |
| The 30 km/s ring needs to be on the equator | Holds, for the launch's geometry. Only an equatorial ring keeps its direction in space, and it is within 1.5 degrees of the ecliptic. The Moon's rotation is not the reason: it is 0.016 g on the sled. |
| The 30 km/s ring needs to be built of CNT | Does not hold as a matter of strength. Steel or titanium carries the load. CNT makes the ring 264 Mt in place of 2,740 or 4,650 Mt, which is reason enough. |
| An early ring built up from the surface | A ring on towers works and is far lighter than a ring built in orbit, but it stays a few kilometers up. A ring cannot be raised from the ground to 50 km. |
| Later rings 50 to 100 km up, with room for station keeping | Holds for steel and titanium, with 30 km to spare. A CNT ring at 12.5 GPa cannot be at 50 km: it needs 54 to 57 km at the least. |
| Solar on the ring or on the ground, far less power than the Earth ring | Holds. Half a gigawatt deploys a light ring in a year, against 603 GW for the Earth ring. |
| 30 km/s on a lunar ring at much higher g, to find the limits | Holds. It is 51.2 g. A quarter-scale launch on the Moon reproduces every load of the Earth ring's design launch at once. |

**The main findings, in the brief's order:**

1. **The rings (Part A).** A steel cable weighs 34 times its casing and a titanium cable 19 times, where the Earth ring's weighs 8.6 times. A steel ring with a 1,000 kg/m casing is 388 Mt; with the Earth ring's 12,000 kg/m casing it is 4,653 Mt, nearly the Earth ring's 5,140 Mt. The book's "near 0.6 GPa" is the right stress, but it was scaled from a cable of CNT's density, and steel is 4.6 times as dense. The cable stretches 0.3% (steel) or 0.5% (titanium), so the ring is built 5 or 9 km below its height. The deployment takes 0.016 to 0.19 EJ, against 19.18 EJ.

2. **The least height.** The highest ground on the equator is 8.2 km, and anywhere on the Moon 10.8 km. The Moon's uneven gravity moves a ring by a few hundred meters. Steel and titanium rings clear the ground from 15 to 22 km up.

3. **Built from the surface (Part B).** On towers the Moon takes the casing's momentum, so the cable can be as light as the casing: a thirtieth of the orbital ring's cable. The best great circle found needs supports 3 km high as a mean and 7 km at the most. The equator is one of the worst, 7 km as a mean and 12 km at the most.

4. **The shape (Part C).** A lunar ring is short of orbital velocity by 2.5 m/s (steel) or 4.3 m/s (titanium), against 92 m/s, and its cable has 90% of the tension a bulge needs, against 81%. Its shift off-center doubles in about 15 minutes, against 11. It needs the same two cures as the Earth ring. Its vertical lines can be steel.

5. **The mass driver (Part E).** The book session's arithmetic is right. What limits a launch on a lunar ring is the casing and its bearing, not the cable. A 12,000 kg/m casing with the Earth ring's own bearing carries the quarter-scale launch at 30 km/s (1,250 t on a 2.5 km sled), in round 35's fine model with the gap held to 0.1 mm. It does not carry the full design mass at 51 g.

6. **The power for the tests (Part F).** The 500 MW polar power ring takes a 50 t craft to 14.6 km/s in 9 hours and to 30 km/s in a day and a half. 10 GW does the quarter-scale launch in 32 hours. 200 GW holds back only a full 10 km sled.

7. **What a lunar ring launches (Part G).** The book session's figures are right: 7.9, 15.4 and 30.9 km/s of hyperbolic excess at 3 g, 12 g and 51 g, and 60.7 km/s around the Sun at best.

8. **A failure (Part H).** The casing falls on the ring's ground track in 4 to 6 minutes. A steel cable stays at the Moon and comes down along the track over days to months. A CNT cable leaves the Moon, and at the worst time of the month about 2.5% of it, 3 Mt, reaches the Earth a day and a half later.

**Three things for Paul to rule on.**

- Whether the book keeps "steel or titanium" for the early rings with their true mass (34 and 19 kg of cable for each kilogram of casing), or names a ring on towers as the early ring.
- What the 30 km/s ring is sized for. I sized it for the quarter-scale launch with a 12,000 kg/m casing.
- What the book says about a failure of the CNT lunar ring, now that its cable is found to leave the Moon.

## How this round was done

One tool, `tools/round38_lunar_rings.py`, with the formulas worked out in `docs/round38_derivations_2026-12.md` (W1 to W9). Logs are in `runs/round38_logs/`. Every figure is marked in one of three ways.

- **SIM** is a run: a launch by `lsm_simulation.py`, the sled's pass in round 35's fine model, or a path of a craft or a piece of cable worked forward in time.
- **LIN** is round 33's linear model of the ring's shapes, with the Moon's figures put in.
- **FORMULA** is worked out by hand in the derivations file.

Nothing of a launch's thrust or profile is assumed. The speeds, times and thrusts come from `lsm_simulation.py`, run as it stands with the ring's radius, gravity, casing speed and length set to the lunar ring's.

Two sets of data were fetched for this round from NASA's Planetary Data System and are now in the repository's `data` folder: the Moon's shape from the laser altimeter on the Lunar Reconnaissance Orbiter, at 4 points to a degree, and the Moon's gravity field from Lunar Prospector to degree 165 (model LP165P).

## What the repository's lunar model is

**It is a track on the ground, as its own header says. It is not a ring.**

- `lunar/` models a mass driver laid around the Moon's equator on the surface. Its radius is the Moon's own, 1,737.4 km, and its track is the 10,917 km of the equator. The sled is held down by rails, and the code says "no magnetic bearings needed". It has no cable, no casing and no altitude.
- **Its 200 GW grid** is the power limit on the launch. The code's own note for it reads: "A 100 m wide strip of panels running the full 10,917 km circumference generates ~200 GW at lunar noon."
- **Its sled** is 10 km long at 400 kg/m (the Earth ring's is 525 kg/m), with 40 kg/m of rail guides in place of the bearing, and it carries the same 5,000 t spacecraft. Its motor is an older one than the Earth ring's present motor: 75 MN and 375 GW, where `lsm_simulation.py` has 83.3 MN and 416.5 GW.
- **Its rail load** is the mass on a meter times (v^2 / R - g) with the surface's radius and gravity. The Moon's own turning is left out.
- Nothing else in the repository used it, except round 37's hand formulas for a ring 50 km up.

**What had to change for a ring, and what I changed.** The radius and the gravity have to be those of the ring's height, and the track's length with them. I added a setting for that, `--altitude_km=N`. With no setting the height is zero and every figure of the model is what it was: I ran the default case and a second case before and after the change, and the two outputs are the same line for line. With `--altitude_km=50` the model is a ring 50 km up: radius 1,787.4 km, gravity 1.533 m/s2, track 11,231 km, orbital velocity 1,656 m/s.

That makes `lunar/` a launch on a ring at a height. It does not make it a ring. It still has no cable, no casing, no bearing, and its motor is the older one. So for the launches of this round I used `lsm_simulation.py`, which has the book's motor, with the lunar ring's radius and gravity. For the ring itself I used the Earth ring's sizing and the ring models of rounds 33 and 35.

## Part A. The lunar rings, sized

Logs: `partA_rings.txt` and `partA2_terrain_and_gravity.txt`. The sizing is FORMULA W1: the Earth ring's own quadratic (`ring_altitude.cable_mass_structural`) with the Moon's gravity and rotation. The deployment times are FORMULA W2 and are not a simulation.

### The plain answer

**A lunar ring of steel or titanium works, but its cable is far heavier than the book's sentence suggests.** The steel cable weighs 34 times its casing and the titanium cable 19 times, where the Earth ring's CNT cable weighs 8.6 times its casing. A steel ring with the Earth ring's 12,000 kg/m casing is 4,650 million tonnes, nearly the mass of the Earth ring itself. With a light casing of 1,000 kg/m it is 390 million tonnes.

### The sizes

The book gives no figures for steel or titanium beyond "near 0.6 GPa". I took both at a working stress of 0.6 GPa, steel at 7,850 kg/m3 and 200 GPa, titanium at 4,430 kg/m3 and 114 GPa (assumed, handbook figures). The plates on the cable are taken in proportion to the weight they carry, 0.17 kg for each kilogram of casing (assumed).

**Ring 50 km above the Moon.** Radius 1,787.4 km, circumference 11,231 km, gravity 1.535 m/s2, orbital velocity 1,656.2 m/s. The casing turns with the Moon at 4.76 m/s.

| Cable | Casing | Cable with plates | Cable for each kg of casing | Cable speed | Tension | Stretch | Built at | Rise | Cable's side | Whole ring | Deployment energy |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Steel | 1,000 kg/m | 33,526 kg/m | 33.5 | 1,703 m/s | 2.55 GN | 0.30% | 44.7 km | 5.4 km | 2.06 m | 388 Mt | 0.016 EJ |
| Steel | 3,000 kg/m | 100,578 kg/m | 33.5 | 1,703 m/s | 7.65 GN | 0.30% | 44.7 km | 5.4 km | 3.57 m | 1,163 Mt | 0.048 EJ |
| Steel | 12,000 kg/m | 402,313 kg/m | 33.5 | 1,703 m/s | 30.6 GN | 0.30% | 44.7 km | 5.4 km | 7.14 m | 4,653 Mt | 0.191 EJ |
| Titanium | 1,000 kg/m | 19,328 kg/m | 19.3 | 1,738 m/s | 2.59 GN | 0.53% | 40.6 km | 9.4 km | 2.08 m | 228 Mt | 0.016 EJ |
| Titanium | 3,000 kg/m | 57,984 kg/m | 19.3 | 1,738 m/s | 7.78 GN | 0.53% | 40.6 km | 9.4 km | 3.60 m | 685 Mt | 0.049 EJ |
| Titanium | 12,000 kg/m | 231,936 kg/m | 19.3 | 1,738 m/s | 31.1 GN | 0.53% | 40.6 km | 9.4 km | 7.20 m | 2,740 Mt | 0.196 EJ |

**Ring 100 km above the Moon.** Radius 1,837.4 km, circumference 11,545 km, gravity 1.452 m/s2, orbital velocity 1,633.5 m/s.

| Cable | Casing | Cable with plates | Cable for each kg of casing | Cable speed | Tension | Built at | Rise | Whole ring | Deployment energy |
|---|---|---|---|---|---|---|---|---|---|
| Steel | 1,000 kg/m | 32,735 kg/m | 32.7 | 1,681 m/s | 2.49 GN | 94.5 km | 5.5 km | 390 Mt | 0.016 EJ |
| Steel | 12,000 kg/m | 392,820 kg/m | 32.7 | 1,681 m/s | 29.9 GN | 94.5 km | 5.5 km | 4,674 Mt | 0.192 EJ |
| Titanium | 1,000 kg/m | 18,882 kg/m | 18.9 | 1,716 m/s | 2.53 GN | 90.4 km | 9.6 km | 230 Mt | 0.016 EJ |
| Titanium | 12,000 kg/m | 226,583 kg/m | 18.9 | 1,716 m/s | 30.4 GN | 90.4 km | 9.6 km | 2,754 Mt | 0.196 EJ |
| CNT, for comparison | 1,000 kg/m | 905 kg/m | 0.91 | 3,401 m/s | 5.39 GN | 55.2 km | 44.8 km | 22 Mt | 0.033 EJ |
| CNT, for comparison | 12,000 kg/m | 10,864 kg/m | 0.91 | 3,401 m/s | 64.7 GN | 55.2 km | 44.8 km | 264 Mt | 0.391 EJ |

The rows for 3,000 kg/m at 100 km are in the log. The height makes little difference. The Earth ring for comparison: casing 12,000 kg/m, cable 103,569 kg/m, 8,331 m/s, 683 GN, 2.5% stretch, 5,140 Mt, 19.18 EJ.

### Why the steel cable is so heavy

The LIMs only move momentum between the casing and the cable. The casing starts at orbital velocity and ends at rest, and all of its momentum goes into the cable. That leaves the cable with a tension of about the casing's mass times the square of the orbital velocity, whatever the cable is made of. On the Moon that is 2.74 GN for each 1,000 kg/m of casing. The cable then has to have the section to carry it, and its mass for each kilogram of casing comes to about (density) x (orbital velocity)^2 / (stress): 34.9 for steel and 19.7 for titanium at 0.6 GPa, and 0.36 for CNT at 12.5 GPa.

The book's "near 0.6 GPa" is 12.5 GPa x (1,657 / 7,504)^2 = 0.59 GPa. That is the stress in a lunar cable that has CNT's density and the Earth ring's share of cable to casing. Steel is 4.6 times as dense, so at 0.6 GPa it needs 4.6 times the share. The stress is right, and steel can carry it. What the sentence leaves out is the mass. It is a book check.

What the working stress does (50 km, casing 1,000 kg/m):

| Cable | Cable with plates | Rise | Whole ring |
|---|---|---|---|
| Steel at 0.3 GPa | 66,126 kg/m | 2.7 km | 754 Mt |
| Steel at 0.6 GPa | 33,526 kg/m | 5.4 km | 388 Mt |
| Steel at 1.0 GPa | 20,474 kg/m | 8.9 km | 241 Mt |
| Titanium at 0.3 GPa | 37,759 kg/m | 4.7 km | 435 Mt |
| Titanium at 0.6 GPa | 19,328 kg/m | 9.4 km | 228 Mt |
| Titanium at 0.8 GPa | 14,711 kg/m | 12.5 km | 176 Mt |
| CNT at 3 GPa | 2,355 kg/m | 10.7 km | 38 Mt |
| CNT at 12.5 GPa | 919 kg/m | 43.6 km | 22 Mt |

With no plates on the cable the steel ring is 386 Mt in place of 388. With the cable running the way the Moon turns it is 384 Mt.

### The deployment, the LIMs and the solar power

The deployment energy is small, 0.016 EJ for a casing of 1,000 kg/m and 0.19 EJ for 12,000 kg/m, against the Earth ring's 19.18 EJ. The book's "about a twentieth of the energy for each kilogram, and a quarter as long" is right.

I did not run the deployment simulation, which has the Earth built into it. The times below take the Earth ring's LIM sites as they are (two LIMs a site, 1.23 kN each at the most, 12 MW a site) at other spacings. The cable passes a lunar LIM at 1.7 km/s at the most, where the Earth ring's passes at 8.8 km/s, so a site never draws more than 4.2 MW and the thrust sets the time.

| Cable | Casing | A site every | Sites | LIMs | Days | Mean power | On each meter of ring | Panel on the ring | Panel on the ground |
|---|---|---|---|---|---|---|---|---|---|
| Steel | 1,000 kg/m | 500 m | 22,461 | 44,922 | 3.9 | 47.2 GW | 4,200 W | 34 m2/m | 39 m2/m |
| Steel | 1,000 kg/m | 5 km | 2,246 | 4,492 | 39 | 4.7 GW | 420 W | 3.4 m2/m | 3.9 m2/m |
| Steel | 1,000 kg/m | 50 km | 225 | 449 | 391 | 0.47 GW | 42 W | 0.34 m2/m | 0.39 m2/m |
| Steel | 3,000 kg/m | 5 km | 2,246 | 4,492 | 117 | 4.7 GW | 420 W | 3.4 m2/m | 3.9 m2/m |
| Steel | 12,000 kg/m | 500 m | 22,461 | 44,922 | 47 | 47.2 GW | 4,200 W | 34 m2/m | 39 m2/m |
| Steel | 12,000 kg/m | 5 km | 2,246 | 4,492 | 470 | 4.7 GW | 420 W | 3.4 m2/m | 3.9 m2/m |

Titanium is within 2% of steel in every column. The Earth ring has 88,946 sites, takes 368 days and draws 603 GW as a mean.

The mean power depends on the spacing of the sites and not on the casing: more casing takes longer at the same power. So a lunar ring with a casing of 1,000 kg/m can be deployed in about a year with 225 sites and half a gigawatt, or in 39 days with 2,246 sites and 4.7 GW. A ring with the Earth ring's casing takes 470 days with 2,246 sites.

**The solar power.** The panel figures are for 25% of 1,361 W/m2 (assumed). A ring 50 km up always has 57.5% of its length in sunlight, and the ground under it has half. Panels a third of a meter to 4 m wide along the ring are enough, on the ring or on the ground under it, against the Earth ring's 41 to 83 m on each side. On the ground the power has to come up 50 km of line to the ring. Paul's statement holds: far less has to be built onto a lunar ring before it can be deployed.

### How low a ring can be

**The terrain.** Along the equator the highest ground is 8.2 km above the Moon's mean sphere, at 219.7 degrees east, and the mean is 0.7 km. The highest point on the Moon is 10.8 km, at 5.4 north, 201.4 east, and a ring in a plane tilted 6 degrees to the equator passes over it. The altimeter's grid has a point every 7.6 km and smooths the sharpest peaks by a few hundred meters.

**The uneven gravity.** The Moon's gravity is far lumpier than the Earth's. Along the equator at 50 km it changes by up to 1.9 mm/s2, which is 0.12% of gravity there. For a ring in orbit before its deployment, with no tension in it (FORMULA W3 on the gravity model):

| Great circle | Height | Highest ground | Largest uneven pull | Standing pull on the whole ring | A stiff ring balances off-center by | Pieces pushed in and out by |
|---|---|---|---|---|---|---|
| The equator | 15 km | 8,190 m | 3.2 mm/s2 | 0.093 mm/s2 | 203 m | 111 m |
| The equator | 45 km | 8,190 m | 2.0 mm/s2 | 0.102 mm/s2 | 236 m | 64 m |
| The equator | 50 km | 8,190 m | 1.9 mm/s2 | 0.102 mm/s2 | 239 m | 59 m |
| The equator | 100 km | 8,190 m | 1.3 mm/s2 | 0.097 mm/s2 | 246 m | 41 m |
| Through the poles, 0 and 180 E | 50 km | 6,087 m | 1.7 mm/s2 | 0.046 mm/s2 | 108 m | 122 m |
| Through the poles, 90 and 270 E | 50 km | 4,761 m | 1.7 mm/s2 | 0.066 mm/s2 | 153 m | 70 m |
| Tilted 45 degrees | 50 km | 6,353 m | 2.1 mm/s2 | 0.045 mm/s2 | 105 m | 93 m |
| Tilted 6.68 degrees | 50 km | 7,777 m | 1.8 mm/s2 | 0.135 mm/s2 | 314 m | 74 m |

So the uneven gravity moves a ring by a few hundred meters, not by kilometers. The off-center place is where a stiff ring would balance, and it is not a stable place: a ring off-center is pulled further off (Part C), so holding it is an active control, as round 27b found for the Earth ring's build.

**The least height.** The ring is built in orbit at its build radius and rises by its stretch. So it is the build orbit that has to clear the ground. I took 2 km of room above the highest ground for station keeping, which is about five times the movements in the table (assumed).

| Cable | Great circle | Built at | The ring then stands at |
|---|---|---|---|
| Steel at 0.6 GPa | The equator | 10.2 km | 15.4 km |
| Steel at 0.6 GPa | Any plane | 12.8 km | 18.0 km |
| Steel at 1.0 GPa | Any plane | 12.8 km | 21.5 km |
| Titanium at 0.6 GPa | Any plane | 12.8 km | 22.0 km |
| CNT at 6 GPa | Any plane | 12.8 km | 33.8 km |
| CNT at 12.5 GPa | The equator | 10.2 km | 53.9 km |
| CNT at 12.5 GPa | Any plane | 12.8 km | 56.5 km |

A steel or titanium ring clears the ground from about 15 to 22 km. At 50 km its build orbit is at 41 to 45 km, with more than 30 km to spare. Paul's "50 km to 100 km, whatever makes sense" has room in hand for steel and titanium.

**A CNT ring at 12.5 GPa cannot be 50 km up.** Its cable stretches 2.5%, which is 43.6 km of radius at the Moon, and its build orbit for a 50 km ring would be 6.4 km up, below the mountains. It needs 54 to 57 km at the least. I sized it at 100 km, built at 55 km.

## Part B. Built up from the surface

Log: `partB_from_the_surface.txt`. FORMULA W4 on the terrain data.

### The plain answer

**"Built up from the surface" can mean three things. Two of them work, and neither gives a ring at 50 km.**

1. **A track on the ground with no cable.** This is what `lunar/` models. It works to any speed, and it is a level viaduct, not a track that follows the ground.
2. **A ring on towers, with its cable brought to speed there.** It works, and it is a much lighter ring than one built in orbit. It stays at the height of its towers, a few kilometers up.
3. **A ring raised from the ground to 50 km.** It does not work. A ring can rise only by its cable's stretch, which is 5 km for steel and 9 km for titanium.

### The terrain a ring on the ground has to cross

A ring is a circle of one radius, and the ground is not. A level ring has to stand at least as high as the highest ground on its great circle, on supports everywhere else. I searched 3,601 great circles (FORMULA on the altimeter's grid):

| Great circle | Tilt to the equator | Highest ground | Mean ground | Lowest ground | Mean height of the supports | Tallest support |
|---|---|---|---|---|---|---|
| The equator | 0 | 8,190 m | 742 m | -3,970 m | 7.4 km | 12.2 km |
| The lowest circle found (pole at 21 N, 9 E) | 69 degrees | 2,797 m | -273 m | -4,196 m | 3.1 km | 7.0 km |
| The circle with the least range | 66 degrees | 3,300 m | -250 m | -3,199 m | 3.6 km | 6.5 km |
| The highest circle found | 6 degrees | 10,493 m | 787 m | -4,027 m | 9.7 km | 14.5 km |

So on the best circle the ring stands 3 km above the ground as a mean and 7 km at the most. On the equator it is 7 km as a mean and 12 km at the most. The equator is one of the worst circles for a ring on the ground, because it crosses the far side's highlands.

### A ring on towers

The casing stands on towers at one radius. The cable is spun up inside it by the LIMs, which push against a casing that is fixed to the Moon. The Moon takes the reaction.

**This removes what makes the orbital ring heavy.** In orbit the cable has to take up the casing's momentum, and that sets its tension and its mass (Part A). On towers it does not. Only the force balance ties the cable to the casing, and a light cable at its working stress simply runs faster. At 9 km up, for a casing of 1,000 kg/m:

| Cable | Cable's mass | Cable speed | Tension | Weight on the towers before it is spun up |
|---|---|---|---|---|
| Steel, as light as the casing | 1,000 kg/m | 2,386 m/s | 0.08 GN | 3.2 kN/m |
| Steel, 5 times the casing | 5,000 kg/m | 1,856 m/s | 0.38 GN | 9.6 kN/m |
| Steel, as the orbital ring of Part A | 33,500 kg/m | 1,723 m/s | 2.56 GN | 55.5 kN/m |

The orbital velocity there is 1,676 m/s. A steel cable as light as its casing carries it at 2.4 km/s with a thirtieth of the mass.

**The price is the shape.** A light cable has far less tension than the cable and casing need to hold their own shape (Part C: 5.6 GN for this one, against the 0.08 GN it has). On towers that does not matter, because the ground holds the casing at every tower. The towers are then part of the ring for good, as tension ties once the cable carries the casing.

**The towers.** For steel towers at 250 MPa (assumed; buckling not checked), as columns of even stress:

| Great circle | Mean tower | Light ring (cable and casing 1,000 kg/m each) | Casing 1,000 kg/m with Part A's steel cable | Casing 12,000 kg/m with a cable as light |
|---|---|---|---|---|
| The equator | 7.4 km | 920 kg of tower for each meter of ring | 15,900 kg/m | 11,100 kg/m |
| The lowest circle | 3.1 km | 340 kg/m | 5,800 kg/m | 4,100 kg/m |

A steel column at that stress could stand 20 km on the Moon before its own weight used up its strength, so towers of 7 to 12 km are within what the material allows. Whether they can be built and braced is not shown here.

**It stays a low ring.** The cable can lift the casing off its towers only by stretching: 5.2 km for steel and 9.2 km for titanium at 0.6 GPa. To reach 50 km the ring's length would have to grow by 314 km while the cable runs.

### A track on the ground

With no cable, the sled is held down by its rails against (v^2 / R - g). At the surface the outward acceleration is 3.0 g at 7.4 km/s, 12.3 g at 14.6 km/s and 52.7 g at 30 km/s, and a 50 t load on a meter pulls up on the rails with 1,510, 6,120 and 26,100 kN/m. The ground can carry that.

What a ground track cannot do is follow the ground. At 14.6 km/s a bend of 1 m over 10 km is 17 m/s2. So a fast ground track is a level viaduct on the same towers as the ring. The difference between the two is whether a cable carries the load or the towers do. On a ground track the towers and their footings carry the sled's whole pull into the ground, 6,100 kN on each meter under a 50 t load at 14.6 km/s.

## Part C. The shape of a lunar ring

Log: `partC_shape.txt`. FORMULA W5 for the shortfall and the tension. LIN for the growth times: round 33's linear model of the ring's shapes (`round33_modes.RingModes`) with the Moon's figures. Its own tension agrees with the sizing's to four figures for every ring.

### The plain answer

**A lunar ring has the same fault as the Earth ring, in a milder form, and needs the same two cures.** It is short of orbital velocity by half of its cable's stretch. Its cable has less tension than a bulge needs. Its shift off-center doubles in about 15 minutes, against the Earth ring's 11. Its short bulges grow 5 to 13 times more slowly than the Earth ring's.

### The shortfall and the tension for the shape

| Ring | Orbital velocity | Momentum velocity | Shortfall | Cable tension | Tension that would keep a bulge from growing | Share |
|---|---|---|---|---|---|---|
| Steel, 50 km, casing 1,000 kg/m | 1,656.2 m/s | 1,653.7 m/s | 2.5 m/s | 2.55 GN | 2.83 GN | 0.900 |
| Steel, 50 km, casing 12,000 kg/m | 1,656.2 m/s | 1,653.7 m/s | 2.5 m/s | 30.6 GN | 34.0 GN | 0.900 |
| Titanium, 50 km, casing 1,000 kg/m | 1,656.2 m/s | 1,651.9 m/s | 4.3 m/s | 2.59 GN | 2.89 GN | 0.899 |
| CNT, 100 km, casing 1,000 kg/m | 1,633.5 m/s | 1,613.5 m/s | 20.0 m/s | 5.39 GN | 5.51 GN | 0.978 |
| The Earth ring | 7,504.3 m/s | 7,412.2 m/s | 92.1 m/s | 683 GN | 842 GN | 0.811 |

The last column is the tension the cable has over the tension the shape needs. Every lunar ring is under 1, as the Earth ring is, because every cable stretches. The lunar rings are nearer to 1.

**How fast a short bulge grows.** With the gap held, a bulge of wavelength W grows by e in W / (2 pi b), where b is 91 m/s for the steel rings, 120 m/s for titanium and 255 m/s for CNT. The Earth ring's b is 1,172 m/s. A bulge 100 km long grows by e in 176 s on the steel ring and in 14 s on the Earth ring.

### The whole-ring shapes with the gap held stiffly

Time to grow by e, in minutes (LIN). Shape 1 is the shift off-center, shape 2 the oval.

| Ring | 1 | 2 | 3 | 4 | 6 | 12 | 20 | 100 |
|---|---|---|---|---|---|---|---|---|
| Steel, 50 km | 21.3 | 13.2 | 11.7 | 11.1 | 10.6 | 9.8 | 8.8 | 3.1 |
| Titanium, 50 km | 20.7 | 13.1 | 11.6 | 11.0 | 10.4 | 9.4 | 8.0 | 2.4 |
| CNT, 100 km | 14.7 | 11.0 | 10.6 | 10.3 | 9.6 | 7.4 | 5.3 | 1.2 |
| The Earth ring | 15.7 | 11.2 | 9.9 | 9.2 | 8.3 | 6.2 | 4.4 | 1.0 |

The casing's mass makes no difference to these. The Earth ring's row is round 27's (15.7, 11.2 and 9.9 minutes), which checks the model.

The long shapes grow at nearly the same pace on the Moon as on the Earth. The reason is that they are driven by gravity, not by the cable: nothing ties a ring to the center of the body it circles. A stiff hoop off-center grows by e in the square root of 2 over the orbit's rate, which is 25.4 minutes at the Moon and 22.2 minutes at the Earth. The orbit's rate is nearly the same for both, because a low orbit takes 1.9 hours around the Moon and 1.6 hours around the Earth.

### What holds the shape

The same two things as on the Earth ring (Section 3.8): a levitation control that does not make the casing copy every move of the cable, and stations of vertical lines for the long shapes.

I put the Earth ring's hold of round 33 on the lunar rings as it stands (LIN): the casing follows two thirds of the smoothed cable, vertical lines act on the shapes of up to 20 waves, and the LIMs hold the casing along the ring. Its gains are forces for each meter of movement, so I also scaled them with the ring's mass.

| Ring | Hold | Fastest shape left grows by e in |
|---|---|---|
| The Earth ring | As it is | 229 days |
| Steel, casing 1,000 kg/m | As on the Earth ring | 29 days |
| Steel, casing 1,000 or 12,000 kg/m | Gains in proportion to the ring's mass | 16 days |
| Steel, casing 1,000 or 12,000 kg/m | The same, with the smoothing cut from 200 km to 50 km | 218 days |
| Steel, casing 12,000 kg/m | As on the Earth ring, gains not scaled | 0.4 hours |
| Titanium, casing 1,000 kg/m | Gains in proportion, smoothing 50 km | 208 days |
| CNT, casing 1,000 kg/m | As on the Earth ring | 2 days |
| CNT, casing 1,000 or 12,000 kg/m | Gains in proportion, either smoothing | 2 hours |

So the steel and titanium rings are held about as well as the Earth ring by the same hold, once its gains go with the ring's mass and its smoothing with the ring's size. The CNT ring is not held by this hold as it stands: it is a light ring with a fast cable, and the gains that suit it are not the Earth ring's scaled by mass. A law has to be made for each ring. I did not make one, and none of this was run in time.

**The lines are easy on the Moon.** A line of even section carries only its own weight when it is as long as its working stress over its density and gravity. On the Moon that is 48 km for steel at 0.6 GPa, 86 km for titanium, 253 km for the carbon fiber of Chapter 12, and 4,650 km for CNT. So the 50 to 100 km lines of a lunar ring can be steel with some taper, or any fiber with none. The Earth ring's 700 km lines need CNT.

## Part D. Any great circle

Log: `partD_any_great_circle.txt`. FORMULA W6: the book's Equations 2.7 and 2.8 with the Moon's rate of 2.66 x 10^-6 rad/s. (The brief names Equation 2.8 for the cable. In the book, Equation 2.7 is the cable's and Equation 2.8 is the sled's.)

### The plain answer

**Paul's statement holds: the Moon's slow rotation allows rings in any plane. One thing has to be added to the book: on a steel ring over the poles the sideways force is a fifth of the casing's weight, not negligible.**

### The cable

A ring in a tilted plane is held over the same ground, so its plane has to turn with the Moon once in 27.3 days. The cable is a gyroscope and has to be pushed sideways to turn. The push is largest at the two points furthest from the equator.

The sideways acceleration is small: 0.0088 m/s2 at the most, for a ring over the poles, against 0.541 m/s2 for the Earth ring at 30 degrees. But the force is that acceleration times the mass of the whole ring, and the steel ring is heavy.

| Ring | Ring's mass | Tilted 5 degrees | Tilted 30 degrees | Tilted 60 degrees | Over the poles |
|---|---|---|---|---|---|
| Steel, casing 1,000 kg/m | 34,526 kg/m | 26 N/m, 1.7% | 152 N/m, 9.9% | 263 N/m, 17.2% | 304 N/m, 19.8% |
| Steel, casing 12,000 kg/m | 414,313 kg/m | 318 N/m, 1.7% | 1,824 N/m, 9.9% | 3,159 N/m, 17.2% | 3,647 N/m, 19.8% |
| Titanium, casing 1,000 kg/m | 20,328 kg/m | 16 N/m, 1.0% | 89 N/m, 5.8% | 155 N/m, 10.1% | 179 N/m, 11.6% |
| CNT, casing 1,000 kg/m | 1,905 kg/m | 1.4 N/m, 0.1% | 8 N/m, 0.6% | 14 N/m, 1.0% | 16 N/m, 1.1% |
| The Earth ring at 30 degrees | 115,569 kg/m | | 62,466 N/m, 66% | | |

The percentage is the sideways force against the casing's weight on its bearing. The Earth ring's row reproduces Table 2.1.

So a steel ring over the poles asks its bearing and its lines for a steady sideways force of a fifth of the casing's weight. That is a real load for the sideways guidance, though far from the 66% that keeps the Earth ring on its equator. On a CNT ring it is 1%. On the equator it is zero for any ring.

### A sled

At the same points a sled moving at V is pushed sideways with twice the Moon's rate times V:

| Speed | Sideways, over the poles | Share of the outward acceleration | On 10,250 t over the poles | The Earth ring at 30 degrees |
|---|---|---|---|---|
| 7.4 km/s | 0.039 m/s2 | 0.14% | 0.40 MN | 0.54 m/s2 |
| 14.6 km/s | 0.078 m/s2 | 0.07% | 0.80 MN | 1.07 m/s2 |
| 30 km/s | 0.160 m/s2 | 0.03% | 1.64 MN | 2.19 m/s2 |

The book session's figures are right: 0.16 m/s2, which is 0.016 g, and 1.6 MN on 10,250 t against 5,147 MN outward. So the Moon's rotation is not what puts the 30 km/s ring on the equator. Part G gives the reason that does hold.

### How two rings cross, and what limits their number

Two great circles cross at two opposite points, so two rings have to pass one above the other there.

- **Each ring has its own height.** The rings move by hundreds of meters before they are held (Part A) and less after. A kilometer or two between rings is ample, and between 20 and 100 km there is room for tens of rings.
- **Lines.** A ring's vertical lines hang straight down, so at a crossing the lines of the upper ring would pass through the lower ring. The upper ring has no station of lines there.
- **Terrain.** Each great circle has its own. The highest ground on any circle is 10.8 km, and on the lowest circle found it is 2.8 km.
- **A failure.** The released cable of a steel or titanium ring climbs from the ring's height to 190 to 610 km and comes back (Part H). So a broken ring is a threat to every ring above it until its pieces are brought down, and to none below it.
- **The sideways force.** Steel rings in tilted planes carry the load of the table above. CNT rings do not.

None of these limits the number of rings in the way the Earth's rotation limits the Earth to one plane.

## Part E. The mass driver on a lunar ring, and the 30 km/s ring

Logs: `partE_mass_driver.txt` (the launches are SIM, the ring table FORMULA W7) and `partE2_fine_model_on_lunar_rings.txt` (SIM).

### The plain answer

- **The book session's arithmetic is right.** At 30 km/s on the 50 km ring the felt acceleration is 502.1 m/s2, 51.2 g. The design launch's 10,250 t would pull with 5,147 MN. A quarter of that mass pulls with 1,287 MN, the Earth ring's 1,267 MN.
- **A quarter-scale launch on the Moon is the Earth ring's design launch in every load at once.** A 1,250 t craft on a 2.5 km sled at 30 km/s gives nearly the same pull on the ring (1,287 against 1,267 MN) and nearly the same load on a meter of rail under the craft (6,540 against 6,245 kN/m). The bare sled gives each meter of casing the same kick. That is the test the lunar 30 km/s ring should be sized for.
- **"The 30 km/s ring has to be built of CNT" does not hold as a statement about strength.** No load of the launch asks for CNT. A steel or titanium ring with a 12,000 kg/m casing carries the quarter-scale launch, with the tension of its cable up by under 1%. What CNT changes is the size of the ring: 264 Mt in place of 2,740 Mt (titanium) or 4,650 Mt (steel). A steel ring that can take that launch weighs nearly as much as the whole Earth ring. That is a good reason for CNT, and it is a reason of mass and cost.
- **What limits a launch on a lunar ring is the casing and its bearing, not the cable.** The casing's mass sets how hard the spacecraft's pull kicks it. The compensation tracks have to answer the bare sled, which pulls four times as hard on each meter at 30 km/s on the Moon as on the Earth.
- **A cable's stiffness against a load does not depend on its material or speed.** The book session's point that a slow cable "gives far less stiffness for each kilogram" is not right, though its formula is. See below.
- **"On the equator" holds, for the reason of Part G and not for the Moon's rotation.**

### The launches

SIM: `lsm_simulation.py` as it stands, at the radius and gravity of the ring 50 km above the Moon. The motor is the Earth ring's: 8.33 kN on each meter of sled up to 5 km/s, then 41.6 MW on each meter, with the acceleration held to 1 g.

| Test | Speed | Time | Laps | Peak thrust | Peak power | Felt | Outward pull on the ring | Under the craft (on 100 m) | Under the bare sled | Energy |
|---|---|---|---|---|---|---|---|---|---|---|
| The design mass: 5,000 t on the 10 km sled | 14.6 km/s | 48.8 min | 2.3 | 83.3 MN | 416.5 GW | 12.0 g | 1,207 MN | 5,952 kN/m | 61.8 kN/m | 1,092 TJ |
| The design mass | 30 km/s | 189.7 min | 19.8 | 83.3 MN | 416.5 GW | 51.2 g | 5,147 MN | 25,371 kN/m | 263.6 kN/m | 4,612 TJ |
| A quarter: 1,250 t on a 2.5 km sled | 14.6 km/s | 48.9 min | 2.3 | 20.8 MN | 104.1 GW | 12.0 g | 302 MN | 1,534 kN/m | 61.8 kN/m | 273 TJ |
| A quarter | 30 km/s | 189.8 min | 19.8 | 20.8 MN | 104.1 GW | 51.2 g | 1,287 MN | 6,540 kN/m | 263.6 kN/m | 1,153 TJ |
| Round 37's 1,190 t on the 10 km sled | 14.6 km/s | 33.1 min | 1.5 | 63.2 MN | 416.5 GW | 12.0 g | 759 MN | 1,464 kN/m | 61.8 kN/m | 686 TJ |
| Round 37's 1,190 t on the 10 km sled | 30 km/s | 121.6 min | 12.5 | 63.2 MN | 416.5 GW | 51.2 g | 3,234 MN | 6,239 kN/m | 263.6 kN/m | 2,898 TJ |
| 500 t on a 2 km sled | 30 km/s | 144.2 min | 15.0 | 15.2 MN | 83.3 GW | 51.2 g | 778 MN | 2,774 kN/m | 263.6 kN/m | 698 TJ |
| 50 t on a 200 m sled | 14.6 km/s | 38.2 min | 1.8 | 1.5 MN | 8.2 GW | 12.0 g | 18 MN | 121 kN/m | 61.8 kN/m | 17 TJ |
| 50 t on a 200 m sled | 30 km/s | 146.3 min | 15.2 | 1.5 MN | 8.2 GW | 51.2 g | 78 MN | 515 kN/m | 263.6 kN/m | 70 TJ |
| The Earth ring's design launch | 30 km/s | 189.7 min | 5.0 | 83.3 MN | 416.5 GW | 12.6 g | 1,267 MN | 6,245 kN/m | 64.9 kN/m | 4,612 TJ |

A launch to 30 km/s takes the same time on the Moon as on the Earth and goes four times as many laps, because the ring is a quarter as long.

**Where this round agrees with round 37, and where it adds to it.** Round 37 found that 1,190 t on 100 m of the 10 km sled at 30 km/s on the lunar ring loads the rail under the craft as the Earth ring's design launch does. That is confirmed: 6,239 kN/m against 6,245. What round 37 did not look at is the bare sled. On the Moon at 30 km/s every meter of the sled pulls with 263.6 kN, four times the Earth ring's 64.9 kN, and with the full 10 km sled it does so for the same third of a second. The quarter-scale test has a sled a quarter as long, so the casing gets the Earth ring's own kick from it. I did not size the sled's bearing again. Round 37's finding stands that its kind of bearing spends two thirds of its pull on its own magnets at 51 g.

### What a ring has to be to carry a launch

**The pass in round 35's fine model, on lunar rings (SIM).** This is `round35_plan.pass_case` as it stands, with the cable, casing, tension, speeds and gravity of a lunar ring in place of the Earth ring's. The first row puts the Earth ring through the same door and gives round 35's own figures back.

| Ring | Test | Craft's push | Turn of the path | Planned movement of the casing in the gap | Pull of the compensation tracks | Gap error at the craft |
|---|---|---|---|---|---|---|
| The Earth ring | The design launch, 30 km/s | 618 MN | 7.6 microradians | 15.3 mm | 318.5 kN/m | 0.05 mm |
| Steel, casing 12,000 kg/m | A quarter, 30 km/s | 628 MN | 3.1 | 15.5 mm | 529 kN/m | 0.06 mm |
| Titanium, casing 12,000 kg/m | A quarter, 30 km/s | 628 MN | 5.3 | 15.5 mm | 520 kN/m | 0.06 mm |
| CNT, casing 12,000 kg/m | A quarter, 30 km/s | 611 MN | 54.8 | 15.1 mm | 279 kN/m | 0.09 mm |
| Steel, casing 12,000 kg/m | The design mass, 14.6 km/s | 589 MN | 11.0 | 28.1 mm | 587 kN/m | 0.05 mm |
| CNT, casing 12,000 kg/m | The design mass, 14.6 km/s | 573 MN | 195 | 27.3 mm | 338 kN/m | 0.19 mm |
| Steel, casing 12,000 kg/m | The design mass, 30 km/s | 2,511 MN | 12.4 | 62.1 mm | 1,348 kN/m | 0.22 mm |
| Titanium, casing 12,000 kg/m | The design mass, 30 km/s | 2,511 MN | 21.1 | 62.1 mm | 1,322 kN/m | 0.22 mm |
| CNT, casing 12,000 kg/m | The design mass, 30 km/s | 2,443 MN | 219 | 60.4 mm | 732 kN/m | 0.28 mm |

The Earth ring's compensation tracks are rated at 574 kN/m for the pair, and its gap is 100 mm. A run at half the time step gives the same figures to 0.2%. The model has no curve and no lines, and its bearing law was made for the Earth ring. Casings of 1,000 kg/m did not run cleanly in it and are not shown.

What the table says:

1. **The plan holds on every lunar ring.** The gap stays within 0.3 mm of the plan in every case.
2. **The quarter-scale launch at 30 km/s fits a 12,000 kg/m casing with the Earth ring's own bearing.** The casing's planned movement is the Earth ring's 15 mm. The tracks pull 279 kN/m on the CNT ring and 520 to 529 kN/m on steel and titanium, inside the 574 kN/m rating.
3. **A heavy cable makes the tracks work harder, not less.** The tracks pass to the cable only the cable's share of the sled's pull, and the casing's own inertia takes the rest. On the heavy steel ring the share is 97%. On the CNT ring, whose cable is lighter than its casing, it is 53%. The Earth ring's is 93.5%.
4. **The design mass at 14.6 km/s (12 g) is at the edge:** 587 kN/m on steel, just over the rating, and 338 kN/m on CNT, with 28 mm of planned movement.
5. **The design mass at 30 km/s (51 g) is beyond a 12,000 kg/m casing with this bearing:** the tracks would have to pull 732 to 1,348 kN/m, and the casing's planned movement is 60 mm of the 100 mm gap.

**The four things that set what a ring can carry (FORMULA W7):**

- **The casing's mass.** The spacecraft's pull leaves a meter of casing with (craft mass) x (felt acceleration) / (speed x casing mass). The craft's length drops out. For the Earth ring's own 1.7 m/s, a casing may carry 103 t of craft for each 1,000 kg/m at 30 km/s on the Moon, and 214 t at 14.6 km/s. So a casing of 1,000 kg/m takes craft of 100 to 200 t, and a casing of 12,000 kg/m takes the quarter-scale launch. The full 5,000 t at 30 km/s would want a casing of 48,000 kg/m.
- **The bare sled.** It leaves the casing with 525 x (felt acceleration) x (sled length) / (speed x casing mass) before the tracks answer. At 30 km/s on the Moon a 10 km sled gives a 12,000 kg/m casing 7.3 m/s, four times the Earth ring's 1.8 m/s. A 2.5 km sled gives 1.8 m/s.
- **The turn of the path.** It is the pull over D = m_cable (V + v)^2 + m_casing V^2 - T. At 30 km/s nearly all of D is the ring's mass times the square of the sled's own speed, so a heavy ring turns less. The turn sets how far the ring's shape moves during a launch. A turn of 55 microradians on the CNT ring is about 100 m at the ring's radius, where the Earth ring moves 23 to 39 m (Table 3.2). I did not run the whole lunar ring through a launch.
- **The tension.** With no launch line holding the ring, the pull adds (pull) / 2 pi to the cable's tension. For casings of 12,000 kg/m that is 0.3 to 0.7% for the quarter-scale launch and 1.3 to 2.7% for the design mass at 30 km/s. For a steel ring with a casing of 1,000 kg/m the design mass at 30 km/s would add 32%.

The full table for six rings and ten tests is in `partE_mass_driver.txt`.

### The stiffness of a cable

The book's Equation 3.12 gives the turn of the path under a parked load as the load over (rotor mass x speed past the casing squared, less the tension). The book session reads from it that a cable at 1.7 km/s "gives far less stiffness for each kilogram than the Earth ring's at 8.8 km/s".

The formula is right, and that reading of it is not. The force balance that sizes the cable says that (rotor mass) x (cable speed)^2 less the tension is equal to the weight of a meter of the whole ring times the radius (formula W7). So the stiffness against a parked load is the ring's weight on a meter times its radius, whatever the cable is made of and however fast it runs. A fast cable is not stiffer for its weight. It is lighter for the casing it carries.

Two limits the book session gave are right: a cable at 12.5 GPa that carries nothing cannot run faster than 3,177 m/s on the Moon, and the CNT cables sized here run at 3,400 m/s with their casing. Steel at 0.6 GPa: 1,679 m/s bare and 1,703 m/s with its casing.

### The 30 km/s ring, sized

For the quarter-scale launch (1,250 t on a 2.5 km sled, 1,287 MN, 51 g), with a casing of 12,000 kg/m:

| | CNT at 12.5 GPa | Titanium at 0.6 GPa | Steel at 0.6 GPa |
|---|---|---|---|
| Height | 100 km (55 km at the least) | 50 km | 50 km |
| Built at | 55.2 km | 40.6 km | 44.7 km |
| Cable with plates | 10,864 kg/m | 231,936 kg/m | 402,313 kg/m |
| Cable speed | 3,401 m/s | 1,738 m/s | 1,703 m/s |
| Tension | 64.7 GN | 31.1 GN | 30.6 GN |
| Whole ring | 264 Mt | 2,740 Mt | 4,653 Mt |
| Deployment energy | 0.39 EJ | 0.20 EJ | 0.19 EJ |
| Tracks' pull in the quarter-scale launch | 279 kN/m | 520 kN/m | 529 kN/m |
| Turn of the path | 54.8 microradians | 5.3 | 3.1 |
| Rise of tension with no launch line | 0.3% | 0.7% | 0.7% |

The CNT ring is 264 Mt, a twentieth of the Earth ring, and it launches the Earth ring's design loads at 51 g. For the full design mass at 30 km/s the casing would be about 48,000 kg/m and the CNT ring about 1,060 Mt, with tracks rated for four times the Earth ring's pull. I did not run that.

## Part F. The power for the tests

Log: `partF_power_for_tests.txt`. SIM where the launch model reaches the speed within its 20 hours (`lsm_simulation.py` at the lunar ring's radius, with its power limit set to the grid). FORMULA W7b for the longer ones, which the shorter ones check: the two agree to about a percent where both exist. Losses in the motor and the bearing are not counted, so these are the least times.

**The plain answer.** The grid sets how long a test takes, not whether it can be done, because a sled on a ring can go round as many times as it needs. But the times and the laps get long quickly.

| Grid | Test | To 7.4 km/s (3 g) | To 14.6 km/s (12 g) | To 30 km/s (51 g) |
|---|---|---|---|---|
| 100 MW, the first phase of the polar power ring | 50 t on a 200 m sled | 11.9 hours, 19 laps | 46 hours, 143 laps | 8.1 days, 1,240 laps |
| 100 MW | 500 t on a 2 km sled | 5.0 days | 19 days | 81 days |
| 100 MW | A quarter of the design mass | 8.2 days | 32 days | 134 days |
| 500 MW, the polar power ring | 50 t on a 200 m sled | 2.4 hours, 4 laps | 9.2 hours, 29 laps | 39 hours, 248 laps |
| 500 MW | 500 t on a 2 km sled | 24 hours, 38 laps | 3.8 days, 286 laps | 16 days, 2,480 laps |
| 500 MW | A quarter of the design mass | 39 hours | 6.3 days | 27 days |
| 500 MW | The design mass | 6.6 days | 25 days | 107 days |
| 10 GW | 50 t on a 200 m sled | 13 minutes | 38 minutes | 2.4 hours, 15 laps |
| 10 GW | 500 t on a 2 km sled | 72 minutes | 4.6 hours | 19 hours, 124 laps |
| 10 GW | A quarter of the design mass | 2.0 hours | 7.6 hours | 32 hours, 205 laps |
| 10 GW | The design mass | 7.9 hours | 30 hours | 5.3 days, 821 laps |
| 200 GW | 50 t on a 200 m sled | 13 minutes | 38 minutes | 2.4 hours |
| 200 GW | 500 t on a 2 km sled | 13 minutes | 38 minutes | 2.4 hours |
| 200 GW | A quarter of the design mass | 17 minutes | 49 minutes | 3.2 hours, 20 laps |
| 200 GW | The design mass | 26 minutes | 94 minutes | 6.4 hours, 41 laps |

The energy a test takes is the sled's kinetic energy: 4 to 70 TJ for the 50 t craft on its sled, 71 to 1,153 TJ for the quarter of the design mass, and 283 to 4,612 TJ for the design mass.

What each grid allows:

- **500 MW, the polar power ring of Section 19.4.** A 50 t craft on a 200 m sled reaches 14.6 km/s in 9 hours and 30 km/s in a day and a half. That is enough to test the motor, the sled, the bearing and the release at full speed and full g with a small load. Anything with a kilometer of sled takes days to weeks. The 100 MW first phase does the 50 t test to 3 g in half a day.
- **10 GW.** The quarter-scale launch, which is the Earth ring's design launch in its loads, reaches 30 km/s in 32 hours. With a short sled the motor itself is the limit, 8.3 GW for 200 m.
- **200 GW, the figure of `lunar/`.** The quarter-scale launch takes 3.2 hours, the same as at full power, because its motor draws 104 GW at the most. Only the full 10 km sled, which can draw 416 GW, is held back: 6.4 hours in place of 3.2.

A test that takes days goes round the ring hundreds or thousands of times. The sled's bearing, the rail and the casing's bearing see every lap. Whether they can run that long at speed is one of the things the tests are for.

One point for Section 19.4: the polar power ring is at a pole, and the 30 km/s ring is on the equator, a quarter of the Moon away. The power has to be carried there or made there. I have not sized that line.

## Part G. What a lunar ring launches

Log: `partG_what_it_launches.txt`. FORMULA W8 for the two-body figures. SIM for the check: a craft released from the ring and followed for up to 40 days with the Earth and the Moon both pulling, in the plane of the Moon's orbit.

### The plain answer

**The book session's figures are right: about 8 km/s at 3 g, 15 km/s at 12 g and 31 km/s at 30 km/s.** The run with both bodies pulling agrees with the two-body figures to 0.02 km/s.

| Felt at release | Speed over the casing | Leaving the Moon | Leaving the Earth and the Moon, released with the Moon's motion | Released against it | Run with both bodies, best release point | Worst release point |
|---|---|---|---|---|---|---|
| 3 g | 7.43 km/s | 7.06 km/s | 7.96 km/s | 5.86 km/s | 7.94 km/s | 5.87 km/s |
| 12 g | 14.59 km/s | 14.41 km/s | 15.37 km/s | 13.31 km/s | 15.35 km/s | 13.32 km/s |
| 51 g | 30.00 km/s | 29.91 km/s | 30.90 km/s | 28.85 km/s | 30.89 km/s | 28.87 km/s |

The book's 7.4 and 14.6 km/s give the same to 0.03 km/s. The lunar escape velocity at the ring is 2.34 km/s, and the Earth's at the Moon's distance is 1.44 km/s.

**Where on the ring to release.** The best point is on the side of the Moon away from the Earth, where the sled is moving the way the Moon moves. The worst is on the side facing the Earth, where the sled moves against the Moon, and it gives 2 km/s less.

**Against Table 10.1.**

| | Felt | Hyperbolic excess |
|---|---|---|
| Earth ring, crewed limit | 3.0 g | 12.3 km/s |
| Lunar ring | 3 g | 7.9 km/s |
| Earth ring, cargo at 30 km/s | 12.6 g | 28.6 km/s |
| Lunar ring | 12 g | 15.4 km/s |
| Lunar ring at 30 km/s | 51 g | 30.9 km/s |

For the same felt acceleration the lunar ring gives about two thirds of the Earth ring's excess at 3 g and about half at 12 g. A fast transit to Mars needs 5.6 km/s, so the lunar ring does it at 3 g. To match the Earth ring's 28.6 km/s the lunar ring has to launch at 51 g, which no crew and little cargo can take.

**Around the Sun.** With the three velocities in line, a release at 30 km/s leaves at 30.9 km/s relative to the Earth and 60.7 km/s around the Sun, against the Earth ring's 28.6 + 29.8 = 58.4 km/s. The book session's figures are right. The gain over the Earth ring is 2.3 km/s, at four times the g.

### Why the equator

Part D found that the Moon's rotation does not put the 30 km/s ring on the equator. The geometry of the launch does.

- **The plane.** The lunar equator is 1.54 degrees from the ecliptic and 6.68 degrees from the plane of the Moon's orbit. A release in the equator's plane loses 0.04% of the Earth's velocity and 0.7% of the Moon's to those angles, which is nothing.
- **It keeps its direction.** Only an equatorial ring's plane stays fixed in space. The plane of a ring tilted by an angle to the equator is carried around the Moon's axis once a month, so its launches point up to that angle out of the ecliptic, in a direction that turns with the month. A ring over the poles launches into the ecliptic only twice a month.
- **The three velocities line up once a month,** when the Moon is moving with the Earth, which is at full Moon, for a release on the far side of the ring.

So Paul's second reason is the one that holds. His first, that the Moon's rotation may matter at 30 km/s, does not: it is 0.016 g.

## Part H. A failure on the Moon

Log: `partH_broken_cable.txt`. FORMULA W9 for the energies and the two-body orbits. SIM for where the pieces go.

### The plain answer

**A broken lunar ring is far smaller than the Earth ring's Chapter 4, but two things in the book's picture of it need changing.**

- **The casing falls on the ground under the ring within four to six minutes.** A base must not be under a ring.
- **A steel or titanium cable stays at the Moon and comes down along the ring's track over days to months.**
- **A CNT cable does not stay at the Moon. It leaves, and at the worst time of the month about 2.5% of it reaches the Earth a day and a half later.** The book's sentence that a lunar failure "costs hardware and time" holds for steel and titanium. For the CNT ring it does not hold without more work.

### The energy

| Ring | Cable's energy of motion | Energy set free if the cable meets the casing | For each kilogram of casing |
|---|---|---|---|
| Steel, 50 km, casing 1,000 kg/m | 5.5 x 10^17 J | 1.4 GJ/m, 1.6 x 10^16 J | 1.4 MJ |
| Steel, 50 km, casing 12,000 kg/m | 6.6 x 10^18 J | 17 GJ/m, 1.9 x 10^17 J | 1.4 MJ |
| CNT, 100 km, casing 1,000 kg/m | 6.0 x 10^16 J | 2.8 GJ/m, 3.2 x 10^16 J | 2.8 MJ |
| CNT, 100 km, casing 12,000 kg/m | 7.3 x 10^17 J | 33 GJ/m, 3.8 x 10^17 J | 2.8 MJ |
| The Earth ring | 1.6 x 10^20 J | 421 GJ/m, 1.87 x 10^19 J | 35 MJ |

With the Earth ring's casing, a lunar ring sets free a fiftieth to a hundredth of the Earth ring's collision energy. For each kilogram of casing it is 1.4 to 2.8 MJ, less than the 4.2 MJ of a kilogram of TNT, where the Earth ring's is 35 MJ.

### The casing

With the cable gone nothing holds the casing, and there is no air to slow it.

| Ring's height | Time to the ground | Speed at the ground | Under a casing of 1,000 kg/m | Under a casing of 12,000 kg/m |
|---|---|---|---|---|
| 50 km | 254 s, 4.2 minutes | 397 m/s | 19 kg of TNT on each meter | 226 kg of TNT on each meter, 2.5 Mt in all |
| 100 km | 368 s, 6.1 minutes | 554 m/s | 37 kg of TNT on each meter | 440 kg of TNT on each meter, 5.1 Mt in all |
| The Earth ring, 700 km | 410 s | 3,600 m/s | | 18 t of TNT on each meter |

It comes down on the ring's own ground track, all the way around, with four to six minutes of warning. Anything built under the ring is under this. The stations of vertical lines and the feet of the launch lines are under the ring by their nature. A base should be to one side, and the ring's width of ground kept clear.

### Where the cable goes

A piece of cable keeps its speed and height at the moment it is let go (FORMULA).

| Cable | Speed | Lunar escape velocity there | Where it goes |
|---|---|---|---|
| Steel, 50 km | 1,703 m/s | 2,342 m/s | Around the Moon, between 50 km and 268 km, once in 2.1 hours |
| Steel, with the recoil of the break (15 m/s) | 1,688 to 1,718 m/s | | Between 50 km and 194 to 346 km |
| Titanium, 50 km | 1,738 m/s | 2,342 m/s | Between 50 km and 450 km (307 to 607 km with its recoil of 27 m/s) |
| CNT, 100 km | 3,401 m/s | 2,310 m/s | It leaves the Moon at 2.5 km/s (1.9 to 3.1 km/s with its recoil of 429 m/s) |

**The steel pieces come down (SIM).** The Moon's gravity is uneven enough to change these orbits quickly. I followed six pieces for 180 days in the plane of the equator, with the gravity model to degree 100 and the equator's terrain:

| Let go at | Piece | Result | Lowest point reached |
|---|---|---|---|
| 0 E | As it ran | Still up after 180 days | 47 km |
| 90 E | As it ran | Still up after 180 days | 27 km |
| 180 E | As it ran | Still up after 180 days | 1.6 km |
| 270 E | As it ran | Still up after 180 days | 12 km |
| 0 E | The slow half | Still up after 180 days | 47 km |
| 180 E | The slow half | Meets the ground after 11.2 days, at 15 E, at 1,734 m/s | |

So the low points of the pieces move down by tens of kilometers within months, and some pieces reach the ground within days. They come down along the ring's own great circle, at 1.7 km/s and nearly level. Six pieces are too few for a count, and the motion out of the equator's plane is left out. What the run shows is that the pieces do not stay up, and that where each one falls depends on where it was let go.

That is the second reason to keep a base out from under the ring. It also means a broken ring clears itself in time, which the Earth ring's cable at 700 km does not.

**The CNT pieces leave, and some reach the Earth (SIM).** A CNT cable runs at 3.4 km/s, above the Moon's escape velocity of 2.3 km/s. I let go a piece every degree around the ring and followed each for 120 days with the Earth and the Moon both pulling, in the plane of the Moon's orbit:

| Pieces | Speed | Meet the Earth | Leave the Earth and the Moon | Still in orbit after 120 days | Fall back on the Moon |
|---|---|---|---|---|---|
| As the cable ran | 3,401 m/s | 9 of 360 (2.5%), after 1.5 days | 351 | 0 | 0 |
| The fast half of a break | 3,830 m/s | 7 of 360, after 1.3 days | 353 | 0 | 0 |
| The slow half of a break | 2,972 m/s | 13 of 360, after 2 days | 270 | 59 | 18 |

The direction the cable runs makes no difference. The pieces that meet the Earth arrive at 11.2 km/s. The cable of the CNT ring with a 12,000 kg/m casing is 125 Mt, and 2.5% of it is 3.1 Mt, with the energy of 47 Mt of TNT.

This is the worst time of the month. The plane of the lunar equator passes up to 44,700 km from the Earth's center, so for part of each month the pieces of an equatorial ring go above or below the Earth. I have not worked out for how much of the month, or what 3 Mt of CNT does in the Earth's upper air. Chapter 4 puts the threshold for a nuclear winter at 50 Mt of soot, and takes 1 to 30% of the mass of such pieces as soot, so 3 Mt of cable is under it. The rest of the cable goes into orbit around the Sun, and the slow half leaves 59 pieces in 360 in orbit around the Earth.

So the CNT ring is the one lunar ring whose failure is not only the Moon's. It needs what the Earth ring has: cutting charges, and a study of where the pieces go.

## What was not run, and what is not shown

1. **The deployment of a lunar ring in time.** The deployment simulation has the Earth built in. The times are the LIMs' thrust and power worked by hand (W2).
2. **A lunar ring run in time as a whole ring.** The shape figures are from the linear model. The particle model of rounds 32 to 36 takes the Moon's figures, but I did not run it. So the ring's shape during a launch, the stations of lines and the launch lines on the Moon are not shown.
3. **A hold made for the lunar rings.** The Earth ring's hold was put on them with its gains scaled. The CNT ring is not held by it as it stands.
4. **The station keeping of the ring during its build.** Part A gives how far the uneven gravity moves the ring. The control that holds it is not designed (round 27b found none that was easy for the Earth).
5. **The fine model with a light casing.** It did not run cleanly for 1,000 kg/m.
6. **The full design mass at 30 km/s on a ring sized for it** (a casing of about 48,000 kg/m).
7. **The towers** as structures: buckling, bracing, footings.
8. **The sled's bearing.** Not sized again (round 37).
9. **The steel pieces out of the equator's plane,** and more than six of them. The gravity model is Lunar Prospector's to degree 100; the newer and finer GRAIL models were not used.
10. **The CNT pieces out of the plane of the Moon's orbit,** for how much of the month they can reach the Earth, and what they do in the Earth's air.
11. **Terrain finer than the grid.** The altimeter's grid has a point every 7.6 km and its highest point is 10,504 m, where the mission's highest point is 10,786 m.
12. **The line that carries power from a pole to an equatorial ring.**
13. **The three velocities in three dimensions.** The run for the hyperbolic excess is in one plane.
14. **The Moon's own turning in `lunar/`.** The new height setting takes the speed as the speed in space. `lsm_simulation.py`, which the launches of this round use, adds the casing's 4.8 m/s.

## Every assumed figure, with its sweep

| Assumed figure | Value used | Sweep, and what it does |
|---|---|---|
| Steel: density, modulus, working stress | 7,850 kg/m3, 200 GPa, 0.6 GPa | 0.3 and 1.0 GPa: the ring is 754 or 241 Mt in place of 388 Mt (casing 1,000 kg/m). |
| Titanium: density, modulus, working stress | 4,430 kg/m3, 114 GPa, 0.6 GPa | 0.3 and 0.8 GPa: 435 or 176 Mt in place of 228 Mt. |
| CNT | The book's: 1,700 kg/m3, 500 GPa, 12.5 GPa | 6 and 3 GPa: the ring can then be built for 34 km and lower. |
| Plates on the cable | 0.17 kg for each kg of casing | None: 386 Mt in place of 388 Mt. |
| The cable runs against the Moon's turning | As the Earth ring's | With it: 384 Mt in place of 388 Mt. |
| Casing | 1,000, 3,000 and 12,000 kg/m | Everything of the ring goes in proportion. |
| The LIM sites | The Earth ring's: 2 LIMs, 1.23 kN each, 12 MW a site | Spacings of 0.5, 5 and 50 km. |
| Panels | 25% of 1,361 W/m2, flat | Not swept. |
| Room for station keeping | 2 km above the highest ground | Not swept. It moves the least height one for one. |
| Towers | Steel at 250 MPa, columns of even stress | Not swept. |
| The craft rests on | 100 m (Part E's table), 124 m (the fine model) | As round 37. |
| The tests | 5,000 t on 10 km; 1,250 t on 2.5 km; 1,190 t on 10 km; 500 t on 2 km; 50 t on 200 m | All five in the tables. |
| The bearing of the casing | The Earth ring's: 574 kN/m for a pair of compensation tracks, 100 mm gap, round 35's law | Not swept. |
| The hold of the ring's shapes | The Earth ring's of round 33 | Gains as they are and scaled with the ring's mass; smoothing 200 and 50 km. |
| Gravity model | LP165P, degree 165 for the ring, degree 100 for the pieces | Not swept. |
| The Moon's orbit | A circle at 384,399 km, 1,024.5 m/s | The mean speed is 1,022 m/s. |
| The Earth around the Sun | 29.78 km/s | Not swept. |
| The angles of the lunar equator | 1.54 degrees to the ecliptic, 6.68 degrees to the Moon's orbit | Literature figures. |

## Book checks (reported, nothing edited)

1. **Section 17.2, "near 0.6 GPa, which high-strength steel or a titanium alloy can carry. A lunar ring does not need carbon nanotube at all."** The stress is right and steel can carry it. The sentence should also give the mass: at 0.6 GPa a steel cable is 34 times its casing and a titanium cable 19 times, against 8.6 for the Earth ring. Table 17.1's "about 0.6 GPa" has the same gap. Chapter 1 already says that a steel cable for the Earth ring "would need about fifty times the mass per meter".
2. **Section 17.2, "Next to an Earth ring that needs carbon nanotube, a lunar ring of titanium or steel is a much smaller project".** True for a light casing: 228 to 388 Mt for 1,000 kg/m. With the Earth ring's 12,000 kg/m casing a steel lunar ring is 4,653 Mt, against 5,140 Mt.
3. **Section 17.2, "the Coriolis loads ... are negligible at the Moon".** The acceleration is negligible (0.0088 m/s2 at the most). On a steel ring over the poles the force is 304 N/m for a casing of 1,000 kg/m, a fifth of the casing's weight, because the force goes with the whole ring's mass. On a CNT ring it is 1%.
4. **Section 17.2, "its surface moves at only about 4.6 m/s".** Right for the surface (4.62 m/s). The casing 50 km up moves at 4.76 m/s.
5. **Section 17.2, "An early ring might be built up from the surface."** It can stand on towers and be brought to speed there, and it then stays a few kilometers up. It cannot be raised to 50 km. The book could say which is meant.
6. **Section 17.2, "50 to 100 km up, where there is room to hold a ring clear of the mountains".** Right, with figures now: the highest ground is 10.8 km, and a steel ring clears it from 18 km. The CNT ring of the same section cannot be at 50 km.
7. **Section 17.2, "each kilogram of it takes about a twentieth of the energy, and the ring is a quarter as long".** Right. The deployment energy is 0.016 EJ for a casing of 1,000 kg/m and 0.19 EJ for 12,000 kg/m, against 19.18 EJ.
8. **Section 17.2, "A launch at 30 km/s loads a ring far more heavily than steel or titanium can carry, so that ring is built of carbon nanotube".** Not supported. The launch adds under 1% to the cable's tension for the quarter-scale launch and under 3% for the full design mass, on any of the three cables. The reason for CNT is the mass of the ring: 264 Mt against 2,740 or 4,653 Mt.
9. **Section 17.2, "On the equator the rotation of the Moon also puts no load across the track, although at the Moon that load is small on any ring."** Right for the sled (0.016 g at 30 km/s). See check 3 for the cable.
10. **Section 17.2, the equator "within 1.5 degrees" of the ecliptic and "within 7 degrees" of the Moon's orbit, "about 61 km/s around the Sun, against about 58 km/s".** Right: 60.7 against 58.4 km/s.
11. **Section 17.2, "a hyperbolic excess near 7 km/s at 3 g and 14 km/s at 12 g" on leaving the Moon, and "about 15 km/s" and "about 8 km/s" on leaving the Earth and the Moon.** Right: 7.06 and 14.41, then 7.94 and 15.35 km/s.
12. **Section 17.2 and Section 10.1, "A failure there costs hardware and time. The Moon has no air and no biosphere to protect."** Holds for steel and titanium rings. A CNT cable runs at 3.4 km/s, above the lunar escape velocity, and in the worst alignment 2.5% of it reaches the Earth. The CNT ring needs its own failure study.
13. **Section 10.1, "A lunar ring follows, about 50 km up and made of steel or titanium".** Stands, with the mass of check 1.
14. **Section 10.1, "at the same speed everything on it is pressed outward about four times as hard. At 30 km/s that is about 51 g".** Right: 51.2 g, 4.06 times.
15. **Section 10.1, "with small test loads".** Now has figures. For the Earth ring's own kick to the casing, the craft may weigh 103 t for each 1,000 kg/m of casing at 30 km/s. The quarter-scale launch (1,250 t on a 2.5 km sled) reproduces every load of the Earth ring's design launch on a 12,000 kg/m casing.
16. **Chapter 3, the "Hypersonic Stiffness" box and Equation 3.12.** The formula is right. By the force balance that sizes the cable, the momentum flux of the cable less its tension is the weight of a meter of the whole ring times the radius, so it does not depend on the cable's speed or material. The name and the sentence "eleven times the static tension" could mislead a reader into thinking the speed is what gives the stiffness. Found on the way.
17. **Section 19.4, "a first phase nearer 100 MW, which is enough to run the lunar mass driver of Chapter 17".** Right for small loads: 100 MW takes a 50 t craft on a 200 m sled to 7.4 km/s in 12 hours. The polar ring is at a pole and the 30 km/s ring on the equator; the book does not say how the power gets there.
18. **Section 19.5.** The order (small mass driver, larger ones, then the rings) stands. A ring on towers could be named between the ground track and the orbital rings.
19. **The brief names Equation 2.8 for the cable.** In the book Equation 2.7 is the cable's sideways acceleration and Equation 2.8 the sled's.

## Files

- `docs/round38_lunar_rings_2026-12.md`: this report.
- `docs/round38_derivations_2026-12.md`: the formulas W1 to W9.
- `tools/round38_lunar_rings.py`: the tool. `python tools/round38_lunar_rings.py` runs every part in order.
- `lunar/lunar_config.py`, `lunar/lunar_simulation.py`: the new setting `--altitude_km=N`. With none, the results are unchanged.
- `data/lola_ldem_4.img.gz`, `data/lunar_gravity_jgl165p1.sha.gz`: the Moon's shape and gravity, with their source in `data/README.md`.
- `runs/round38_logs/`: `partA_rings.txt`, `partA2_terrain_and_gravity.txt`, `partB_from_the_surface.txt`, `partC_shape.txt`, `partD_any_great_circle.txt`, `partE_mass_driver.txt`, `partE2_fine_model_on_lunar_rings.txt`, `partF_power_for_tests.txt`, `partG_what_it_launches.txt`, `partH_broken_cable.txt`, and the launches in `md/`. `runs/` is not tracked, as in the rounds before.
