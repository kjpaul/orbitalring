# Round 46: the formulas behind the fast lunar ring's failure study

These are the formulas that `tools/round46_lunar_failure.py` uses, U1 to U9. The report is `round46_fast_lunar_ring_failure_2026-12.md`. Figures marked SIM in the report come from a run. Figures marked FORMULA come from this file, or from round 38's file `round38_derivations_2026-12.md` (W1 to W9) where that is named. The outside figures are in `runs/round46_logs/lookup_notes.md`.

Looked-up constants (JPL Horizons): GM of the Earth 3.98600435436 x 10^14 m3/s2, of the Moon 4.902800066 x 10^12, of the Sun 1.3271244004193938 x 10^20; the Earth's equatorial radius 6,378.137 km and rotation 7.292115 x 10^-5 rad/s; the Moon's radius 1,737.4 km. The lunar equator is 1.543 degrees from the ecliptic.

## U1. The Moon's orbit: three point masses from a looked-up start

The Sun, the Earth and the Moon are three point masses. Each pulls on the other two:

    d2 r_i / dt2 = sum over j of GM_j (r_j - r_i) / |r_j - r_i|^3.

The start is the state that JPL Horizons gives for 15 December 2026, 00:00 TDB: the Moon and the Sun from the Earth's center, position and velocity, in the ecliptic of J2000. The tool moves these to the common center of the three and works them forward in steps of 2 hours with the 8th-order Runge-Kutta formula of Dormand and Prince (the coefficients are scipy's own table, `scipy.integrate._ivp.dop853_coefficients`). It keeps the position, velocity and acceleration of the Moon and of the Sun from the Earth's center at every 2 hour node. Between nodes the tool reads them with the quintic polynomial that matches all three at both ends:

    p(x) = H0 p0 + H1 h v0 + H2 h^2 a0 + H3 h^2 a1 + H4 h v1 + H5 p1,   x from 0 to 1 across the step h,
    H0 = 1 - 10 x^3 + 15 x^4 - 6 x^5,          H5 = 1 - H0,
    H1 = x - 6 x^3 + 8 x^4 - 3 x^5,            H4 = -4 x^3 + 7 x^4 - 3 x^5,
    H2 = (x^2 - 3 x^3 + 3 x^4 - x^5) / 2,      H3 = (x^3 - 2 x^4 + x^5) / 2.

**What it leaves out.** The planets, the Earth's and the Moon's shapes, the tides, relativity. So the Moon of this run is not the real Moon to the kilometer. It is a Moon that starts where the real one is and then moves under the Earth and the Sun alone. The checks in the report show how far it drifts from Horizons' Moon (which has all of those) and that its month, its nodes, its apsides, its inclination and its range of distances are the real ones.

**Why this and not a series.** An analytic lunar theory cut to a few terms would need its table of terms looked up and typed in, and would be right only as far as it was carried. This way needs one looked-up state, and the run gives the Sun's large effects on the Moon's orbit (the turning of the nodes in 18.6 years, of the apsides in 8.85 years, the changes of eccentricity and inclination) by itself.

## U2. The Moon's own axes: Cassini's laws

The Moon's orientation is taken from Cassini's three laws: it turns at the mean rate of its orbit; its equator is tilted to the ecliptic by a fixed angle I (1.543 degrees, looked up); and the place where its equator rises through the ecliptic is opposite to the place where its orbit does.

From the run of U1 the tool takes the ecliptic as the plane of the Earth's orbit in the run (unit vectors e1, e2 in it and k across it), and fits two straight lines in time: the Moon's mean longitude L(t) to its true longitude, and the mean node O(t) to the node of its orbit at each moment. With F = L - O:

    n = -(cos O, sin O, 0)                          where the equator rises through the ecliptic
    z = (-sin I sin O, sin I cos O, cos I)          the Moon's north pole
    x = cos F n + sin F (z cross n)                 to the mean Earth: 0 N, 0 E on the Moon
    y = z cross x                                   to 90 E

(components along e1, e2, k). The Moon turns about z at the rate dL/dt. The Earth then wanders about the point 0 N, 0 E as the real one does, because the Moon's distance and speed along its orbit change (the libration in longitude) and because its orbit is tilted 6.7 degrees to its equator (the libration in latitude).

**What it leaves out.** The small real swings of the Moon about this state (the physical librations; a search summary of a page on Cassini's laws that I did not open gives about 100 seconds of arc, UNVERIFIED), and the slow change of the fitted rates. The check against Horizons, which has them, is within 0.041 degrees.

## U3. A piece under the three bodies

A piece has no mass of its own. Seen from the Earth's center, with m and s the positions of the Moon and the Sun from the Earth's center (U1):

    d2 x / dt2 = - GM_E x / |x|^3
                 + GM_M [ (m - x) / |m - x|^3 - m / |m|^3 ]
                 + GM_S [ (s - x) / |s - x|^3 - s / |s|^3 ].

The second term in each bracket is there because the Earth's center is itself pulled by the Moon and the Sun.

**Each piece has its own clock.** A piece near the Moon needs steps of a minute or two, and a piece far out needs steps of hours. The tool gives every piece a step that follows how hard it is being pulled. It steps in a variable s, with

    dt / ds = g,     g = 1 / sqrt( GM_E / |x|^3 + GM_M / |x - m|^3 + GM_S / |x - s|^3 + 1 / T_cap^2 ).

For a piece in a circular orbit about one body, g is the time in which it goes through one radian, so a step of ds is ds radians of its orbit wherever it is. T_cap = 400,000 s keeps a step under ds x 4.6 days for a piece far from everything, so that the Moon's monthly pull on the Earth is still followed. (In the follows of 100 years T_cap is 2,000,000 s, a step of at most 2.3 days.) The steps are fixed in s (ds = 0.1, with 0.05 as a check), again with the 8th-order Dormand-Prince formula. The time t is carried as one more unknown.

**The Jacobi constant.** If the Earth and the Moon move on circles about their common center at the rate n, and the Sun is left out, a piece keeps

    J = |V|^2 / 2 - n (X V_y - Y V_x) - GM_E / r_E - GM_M / r_M,

where X and V are its position and velocity from the common center in axes that do not turn. The check of the integrator uses this in round 38's own model, which is that case.

## U4. The three tests

For every piece the tool keeps the nearest distance to the Earth's center that it reaches. Between two steps a piece may pass its low point about the Earth; the tool sees this as a change of sign of x . v from negative to positive, and takes the low point from the two-body formula at that moment:

    q = (h^2 / GM_E) / (1 + e),     h = |x cross v|,     e = sqrt(1 + 2 E h^2 / GM_E^2),     E = v^2 / 2 - GM_E / |x|.

This is used only when the piece is within 150,000 km of the Earth's center. So close to the Earth the Moon and the Sun change the path very little within one step. Further out the formula is not used, and the distance at the ends of the steps is taken as it is. The limit matters: a piece that has just left the Moon against the Moon's motion can be nearly at rest about the Earth while the Moon still holds it, and the two-body formula would then give it a low point at the Earth's center that it never reaches. (The first runs of this round had no such limit, and gave false meetings with the Earth for pieces that barely leave the Moon. Check 8 of the report, item 7 of the log, guards against it.) The same is done for the Moon with GM_M, within 20,000 km of the Moon's center.

1. **Meets the Earth or its air:** the nearest distance is under 6,378.137 + 120 km (round 38's own figure for the air). The piece's flight ends there, and its speed at that height is sqrt(v^2 - 2 GM_E / |x| + 2 GM_E / (R_E + 120 km)).
2. **Passes through the space of the Earth's satellites and elevators:** the nearest distance is under the geosynchronous radius, (GM_E / w_E^2)^(1/3) = 42,164 km, or under the radius of the elevator's upper end, 6,378 + 82,000 = 88,378 km (the book's Table 13.3). Both are counted as spheres about the Earth's center, which is the strict reading. A piece that meets the Earth is counted in these too.
3. **Left in orbit around the Earth:** at the end of the time for which it was followed the piece is not down on the Earth or the Moon, has not gone beyond 3 million km from the Earth (twice the 1.5 million km within which the Earth can hold anything against the Sun), and is not within 70,000 km of the Moon (the Moon's own space reaches 54,000 to 68,000 km, U6).

A piece that falls back on the Moon ends there (its low point about the Moon is under 1,737.4 km). A piece beyond 3 million km is counted as having left the Earth and the Moon.

**How long.** One year for the ring as the book has it (Part A) and for the slower cable's limit (Part B item 1); 200 days for the maps of planes; 120 days for a sled or load. A year is 13 of the Moon's months, and a piece that is still near the Earth after it is in an orbit that the Moon does not clear quickly. What becomes of those is followed for 20 years more, and what becomes of pieces that left is followed for 100 years (report, Part B item 5).

## U5. What is let go, and how

**A piece of cable** at the place P on the ring (a unit vector in the Moon's axes; the ring is the great circle with pole p, at radius r) is at m + r P. Its velocity is the Moon's, plus the cable's speed v_c along the ring, t = -(p cross P) for a cable that runs against the Moon's turn, plus the part of the Moon's turn that is across the ring's plane (the ring's plane turns with the Moon; at most 4.9 m/s):

    v = v_Moon + v_c t + ((w z cross r P) . p) p.

A piece thrown out of the plane by the angle d has v_c (cos d t + sin d p) in place of v_c t.

**The spread of a break (round 38, the book's Equation 4.3).** When a cable under the stress s parts, each side draws back along the cable at s / (rho c), c = sqrt(E / rho). For CNT at 12.5 GPa that is 429 m/s, so one half moves at v_c - 429 and the other at v_c + 429 m/s. For a cable at a lower stress it is less in proportion.

**Cutting charges.** A length cut free at both ends keeps the cable's speed; its two ends draw in toward its middle. So cuts do not change where the lengths go. A charge does throw its own debris. For a slab of explosive of mass C between two plates of mass M each, the plates leave at

    V = sqrt(2E) / sqrt(2 M / C + 1/3)      (Gurney; sqrt(2E) is 2.44 km/s for TNT and 2.97 km/s for HMX, looked up),

and that is added to the cable's own speed in every direction.

**A sled or a load** that leaves the track at V over the casing has V t + w z cross r P about the Moon, with t either way round.

**The casing** has only w z cross r P, 4.9 m/s at the most, and falls. **The cable and casing together**, if the cable meets the casing and they go on as one, move at (m_c v_c - m_k v_g) / (m_c + m_k), which by the sizing (round 38, W1, statement 3) is the momentum velocity of the orbit the ring was built in. A light body struck squarely by a much heavier one that moves at v can leave at up to 2 v.

## U6. The speed below which nothing leaves the Moon

Take the Earth and the Moon on circles a apart, turning at n = sqrt((GM_E + GM_M) / a^3). In the axes that turn with them, with the common center at the origin, a piece keeps

    C = |v_turn|^2 / 2 + Phi,     Phi = - GM_E / r_E - GM_M / r_M - n^2 (x^2 + y^2) / 2,

where v_turn is its velocity in those axes. Since |v_turn|^2 cannot be negative, a piece can never be where Phi is above its C. Around the Moon the surfaces of equal Phi are closed. They first open at the point L1 on the line to the Earth, where d Phi / dx = 0 between the two bodies; the tool finds it by solving that equation. A piece near the Moon with C below Phi(L1) can therefore never leave the space around the Moon, however long it is followed.

A piece of a cable that runs at v_c about the Moon (in axes that do not turn) has, in the turning axes, the speed v_c + n r if it runs against the Moon's orbit and v_c - n r if it runs with it (r is the ring's radius). So the limit is

    v_c < sqrt( 2 (Phi(L1) - Phi_ring) ) - n r      against the orbit,
    v_c < sqrt( 2 (Phi(L1) - Phi_ring) ) + n r      with it,

with Phi_ring the highest value of Phi on the ring. A rough form of it: v_limit^2 is about 2 GM_M / r - 3 GM_M / r_H, with r_H the distance of L1, about 58,000 km. It is about 60 m/s under the two-body escape velocity sqrt(2 GM_M / r).

**What it leaves out.** The Moon's orbit is not a circle, and the Sun pulls. The tool works the limit at the Moon's mean, least and greatest distance and takes the least. The runs of Part B item 1b then test it with the real orbit and the Sun.

With the spread of a break counted, the cable's own speed has to be under the limit by its recoil: v_c + s / (rho c) < v_limit.

## U7. A fast load, and what a ring launches

**Where a fast load goes.** A load much faster than the Moon's escape velocity leaves on a nearly straight line that lies in the ring's plane. The ring's plane passes the Earth's center at the distance

    D |e . p|,

with D the Moon's distance, e the unit vector from the Moon to the Earth and p the ring's pole. A straight path in the plane can come within R of the Earth's center only if D |e . p| < R, which is to say only while the Earth stands within asin(R / D) of the ring's plane as seen from the Moon: 0.97 degrees for the Earth and its air, 6.3 degrees for the geosynchronous distance and 13.3 degrees for the elevators' height, at 384,400 km. The Earth's pull bends slower loads inward and widens these angles; the runs give by how much.

**How the Earth gathers in a slow piece.** Once a piece is clear of the Moon it moves around the Earth with some speed u at the Moon's distance D. Split u into the part along the line to the Earth and the part across it, u_t. The piece keeps its angular momentum D u_t and its energy, so its nearest distance q to the Earth's center obeys D u_t = q sqrt(u^2 - 2 GM_E / D + 2 GM_E / q). It comes within R of the center if

    u_t < (R / D) sqrt( u^2 + 2 GM_E (1 / R - 1 / D) ).

For u of 1 to 2 km/s at 384,400 km that is 190 m/s for the Earth and its air, 460 to 500 m/s for the geosynchronous distance and 650 to 760 m/s for the elevators' height. So what counts for a slow piece is only how small its speed across the line to the Earth is, and three things follow. A piece of cable that leaves the Moon at 2 km/s can be aimed 5 degrees off the Earth and still meet it, which is why the Earth's 6.8 degrees of wandering north and south of the lunar equator gives no safe time. A piece that leaves the Moon against the Moon's motion at about the Moon's own 1.02 km/s is left with almost no speed around the Earth, and falls to it from any ring whose plane holds the Moon's direction of motion. And a piece that leaves the Moon more than about 0.76 km/s faster or slower than that, across the line to the Earth, stays outside all three distances on its first pass.

**What a ring launches.** A load released at V over the casing at the radius r leaves the Moon with v_1 = sqrt(V^2 - 2 GM_M / r), in a direction d that lies in the ring's plane; every direction in the plane can be had by the choice of the release point. About the Earth it then moves at u = v_Moon + v_1 d, and it leaves the Earth with v_2 = sqrt(|u|^2 - 2 GM_E / D) along u. Around the Sun it moves at

    v_Sun = v_Earth + v_2 u / |u|.

The tool takes v_Moon, v_Earth and the Moon's axes from U1 and U2 at each time, tries 720 directions in the ring's plane, and keeps the largest |v_Sun| and the tilt of that orbit to the Earth's (from the direction of r_Earth cross v_Sun). This is round 38's W8 as vectors in three dimensions.

**What it leaves out.** The Moon bends a load's path as it leaves, so the direction d is not the direction of the track at the release point. The formula does not need that, because it asks only that d lie in the ring's plane. The Earth's bending of the path, a fraction of a degree at 30 km/s, is left out. The run that checks the formula has both.

## U8. The pieces that stay at the Moon

Followed from the Moon's center, with d the piece's position from it:

    d2 d / dt2 = - GM_M d / |d|^3 + grad T(d, t)
                 + GM_E [ (e - d) / |e - d|^3 - e / |e|^3 ]
                 + GM_S [ (s' - d) / |s' - d|^3 - s' / |s'|^3 ],

with e and s' the Earth and the Sun from the Moon's center. T is the uneven part of the Moon's potential, which turns with the Moon: round 38's sum of the harmonics of the model LP165P from degree 2 to degree 100 (W3 of round 38), with the same recursion for the Legendre functions and its derivative for the pull toward the north. The tool works T and the three components of its gradient once, on a grid in the Moon's axes: every half degree of latitude within 20 degrees of the equator, every half degree of longitude, and 110 heights from 12 km under the mean sphere to 12,000 km above it (every 4 km up to 120 km, wider above). A piece reads the grid by straight-line interpolation in all three. The Earth and the Sun are read from U1 once at the start of each step and carried through the step (the Earth by its velocity and acceleration, the Sun by its velocity).

**The ground.** The terrain is round 38's grid from the laser altimeter, four points to a degree. Whenever a piece is within 25 km of the mean sphere, the tool lays a cubic through the two ends of the step, reads 16 points along it, and takes the piece as down at the first of them that is under the terrain. It keeps the place, the time, the speed past the ground (the Moon's turn taken off) and the angle below level.

**The constant of the motion.** With the Moon alone, turning at w about z, a piece keeps |v|^2 / 2 - GM_M / |d| - T - w (d cross v) . z. The check uses it.

**What it leaves out.** The gravity above degree 100 and beyond 20 degrees from the equator (a piece that goes there gets the Moon as a point while it is there; the kept runs give the furthest that any piece went from the equator's plane). Terrain finer than the grid. And the largest thing: a piece is a point. A real piece of cable has a length, it may hang or tumble, and its ends are tens of kilometers from its middle. Round 38's and the book's Chapter 4 treat that for the Earth; nothing here does for the Moon.

## U9. The slower cable

Round 38's sizing (W1) has the cable end at

    v_c = v_mom + m_k (v_mom + v_g) / m_c,

because the cable takes up the casing's momentum. With v_g small this is v_c = v_mom (1 + m_k / m_c), and v_mom is close to the orbital velocity. So the cable's speed is set by one thing, how much cable there is for each kilogram of casing:

    m_c / m_k = v_mom / (v_c - v_mom).

The material does not come into it. A cable that is to run at 2.15 km/s at 100 km, where v_mom is 1.63 km/s, has to be 3.1 times its casing. The tension it then has to carry follows from the force balance (W1, statement 1), and the working stress is that tension over the cable's section. The tool gets all of it from round 38's `body_ring` with CNT's density and stiffness and a lower working stress, and finds the stress for a wanted speed by bisection.

The loads of a launch on the heavier cable are round 38's W7 with the new figures: the turn of the path is the pull over D = m_c (V + v)^2 + m_k V^2 - T, the share of the pull that the tracks pass to the cable is 1 - m_k V^2 / D, and the tension rises by pull / 2 pi with no launch line.

If the whole cable came down along the equator, each meter of ground would get m_c (L_ring / L_ground) v^2 / 2 of energy.

## The checks

The tool's part CHK runs these before anything else, and its log is `runs/round46_logs/partCHK_checks.txt`. The report gives them in full. In short:

| What is checked | Against | Result |
|---|---|---|
| U1, the Moon's place | JPL Horizons (DE441) at four later dates | 13 km off after 1 year, 259 km after 18.6 years |
| U1, the Moon's orbit | Looked-up month, nodal and apsidal periods, distances, speeds, inclination | Month 27.3217 days; nodes 6,794 days (6,798.38); apsides 3,233 days (3,231.50); 356,424 to 406,707 km; inclination 5.155 degrees (5.145) |
| U1, the reading between nodes | A 1 hour step from the node | 0.05 mm at the most |
| U2, the Moon's axes | Horizons' sub-Earth point on 122 days of 2027 and 2036 | Within 0.041 degrees |
| U2, the librations | Looked up: 7 deg 54 min and 6 deg 50 min | 8.06 and 6.84 degrees at the most in 40 years |
| U3, a two-body orbit | Kepler's equation, 20 times round | 0.0007 m, energy to 4 parts in 10^13 (ds 0.1) |
| U3, a piece that leaves | The closed form of a hyperbola | Speed to 0.0001 m/s, direction to 0.00001 degrees |
| U3, the Moon's escape velocity | sqrt(2 GM / r) = 2,310.1 m/s | 0.999 of it turns back where the formula says, 1.001 of it leaves at the formula's speed |
| U3 and U4, round 38 Part H in its own model | Round 38's kept pieces, one by one | 360 of 360 the same in each of four cases: 9, 7 and 13 of 360 meet the Earth, 59 of the slow half in orbit |
| U3, the Jacobi constant in that model | It should not change | 0.6 m2/s2 of 3 million at ds 0.1; 0.002 at ds 0.05 |
| U4, the low point near the Moon | A body at rest at the Moon's distance takes pi sqrt(r^3 / 8 GM) = 4.85 days to fall to the Earth | Of 720 pieces let go at 2,310 m/s, none is counted as meeting the Earth within 30 days |
| U8, the grid of the Moon's gravity | Round 38's sum of the harmonics at 3,000 points | Off by 0.5% of the pull's size (1.3% below 60 km) |
| U8, the constant of the motion | It should not change | 101 m2/s2 in 20 days at ds 0.1, 11 at ds 0.05, beside 147 m2/s2 of uneven potential |
| U6, the limit | The runs of Part B item 1b | No piece left below the formula's limit in any run |
| U7, the best launch | A load flown from the ring past 3 million km | 61.24 km/s by the formula, 61.29 by the run |
