# Round 51: the formulas behind the long pieces of a broken lunar cable

These are the formulas that `tools/round51_chain.py`, `tools/round51_lunar_cable.py` and `tools/round51_parts.py` use, K1 to K11. The report is `round51_lunar_cable_long_pieces_2026-12.md`. Figures marked SIM in the report come from a run, figures marked FORMULA from this file or from round 46's (U1 to U9) and round 38's (W1 to W9) where those are named. Outside sources are in `runs/round51_logs/lookup_notes.md`, by item.

The Moon, the Earth, the Sun, the Moon's axes, its uneven gravity, its terrain, the limit at L1 and the three tests are round 46's and are used by import, unchanged (U1, U2, U4, U6, U8).

## K1. A piece is a chain

A piece of length L is a row of masses with links between them. Each link has the natural length l and carries half of its mass, m l / 2, to each of its two ends (m is the cable's mass on a meter, with its plates). A link of present length s pulls with

    T = (E A / l) (s - l) + k_d ds/dt     when s > l and the sum is positive,
    T = 0                                 otherwise.

E A is the cable's stiffness (its modulus times its section, without the plates). A link never pushes, because a cable goes slack and folds. A link whose T passes the cable's strength times its section parts, and stays parted. The chain has no bending stiffness.

Each mass is also pulled by the Moon as a point, the Moon's uneven part, the Earth and the Sun, as in U8.

## K2. The two steps

The links need a short step, because a wave runs through one in l / c seconds, c = sqrt(E A / m). The bodies pull so evenly that a longer step does for them. So the pull of the bodies is put on every H = 8 s as a kick, half before and half after, and between the kicks the links are worked in short steps h of at most 2 s and at most half of l / c (drift, pull, drift). Without links this is the ordinary leapfrog, which keeps an orbit's size over any number of turns. It does not lean on round 46's integrator, so the comparison with round 46's pieces (report, check 1) is a check of both.

The ground is looked at after every short step, the Jacobi constant and the speed at every kick.

## K3. The damping

k_d = z E A / c, with z = 0.1. The chain's shortest wave, two links long, then dies in a few swings, and a wave of length W loses the share 2 pi^2 z l / W of its height in one period, so the long ones hardly feel it. Looked up (item 8): the loss factor of steel cable is 0.010 to 0.022 along its length, of carbon nanotube fiber 0.028 to 0.045, of one yarn 0.185. None of these was measured on waves minutes long. The check runs have z a fifth as large and five times as large. The damping also has a second use: without any, the step h of K2 feeds energy into a chain that goes slack and snaps taut again and again (25 kJ/kg in two days for a 300 km piece). Half the step stops that, and so does z = 0.1 or 0.02 at the step of the runs (report, Part E).

## K4. A softer cable for the short pieces

The pull in a short piece is tiny beside what its cable can carry (K6), so its stretch does not matter. To save time E A is divided by 10 for pieces of 304 km, by 30 at 100 km, by 60 at 60 km, by 100 at 30 km, by 200 at 20 km and by 400 at 10 km (CNT; for steel and titanium, whose wave speed is a third of CNT's, by a tenth of that, and never less than 1). The pull that stands in a turning piece is not changed by this. The peak of a jerk goes with sqrt(E A) and comes out too low in these runs, so the check runs have the same pieces at the true stiffness.

## K5. How the cable leaves

**The relief.** When a cable under the pull T parts, the loss of tension runs along it at c and the cable behind it moves at

    u = T / (m c)     (the book's Equation 4.3 without the plates: stress / (density x wave speed)).

One half then runs at v + u, the other at v - u. The relief is round the ring after C / 2c, C being the ring's length.

**With the casing gone.** The cable runs faster than an orbit, by design. On each meter it pushes outward with m (v^2 / r - g). In the whole ring that is held by the casing's weight and by T / r. If the casing lets go, only the cable is left to hold it. A cable still on its circle then has to carry

    T = m (v^2 - g r),

which is more than it carried with its casing on. So the tension that the break takes away comes back as soon as the cable has left the casing, for as long as the piece is a large part of the ring.

**With the casing held on.** If the levitation does not let go, cable and casing move outward together at T / (r (m + m_k)) once the tension has gone (m_k is the casing's mass on a meter), and the levitation has to carry m_k times g plus that.

**The start of the runs.** The whole cable is started on its circle, stretched as it runs, with one link cut and no casing. All other pieces are started as the relief leaves them: no tension, at their natural length, moving along the ring at v + u (the half ahead of the break) or v - u (the half behind it). The moment at which the casing lets go, and what the cable does to it, are not modeled.

## K6. A straight piece that turns

A straight piece of length L whose middle is at the distance r from the Moon's center, turning in space at the rate w:

    the pull at its middle, when it points at the Moon:   T = (w^2 + 2 GM / r^3) m L^2 / 8,
    the same on a circular orbit, hanging still (w^2 = GM / r^3):   T = (3/8) m (GM / r^3) L^2.

The second is the looked-up form (item 2). The first, with the Earth ring's cable at its low point, gives Section 4.4's 47 GN.

**Why a piece turns over and does not hang.** On the ring every mass moves along the circle at v, so a piece let go turns in space once for every lap of the ring, w_0 = v / r. That is also the rate at which its orbit turns around the Moon at that moment. As the piece rises, its orbit slows to a small fraction of that, and nothing slows the piece's own turning: gravity's hold on it falls with the cube of the distance. A piece hangs only if its turning against the vertical stays within what gravity's pull can stop, which on a circular orbit of rate n is sqrt(3) n at the vertical (from the looked-up swing equation, item 1: angle'' = -3 n^2 sin cos). Far out on these orbits n is a tenth of w_0 or less. So the piece goes right round, again and again, about (its orbit's period) x w_0 / 2 pi times on each orbit. At each low point gravity's pull on it is strong for a few minutes, and it speeds the turning up or slows it down, by which way the piece points at that moment.

**The second method.** A stiff straight rod in the plane of its orbit, pulled along its whole length by one body (24 Gauss points), its middle and its angle worked by scipy's solve_ivp. It has no links, no steps of K2 and no code of the chain.

## K7. What the ground does

A mass is down when it is under the terrain. Two bounds are run.

**The ground takes the end that touches it and lets the rest go (the main case).** The two links of the mass are cut. The reason: an end that the ground stops pulls on the rest of the cable, or is pushed into by it, with the stress rho c V, where V is the speed along the cable at which the rest goes on. At 2 km/s that is 58 GPa for CNT and 79 GPa for steel, beyond their strengths of 25 and 1.9 GPa. So where the rest is moving away from the caught end it tears off at once (for CNT at anything over 860 m/s along the cable, for steel over 47 m/s). Where the rest is moving into the ground the front is destroyed as it arrives, and a cable cannot push on what is behind it. Impact physics has the same picture for a long rod (item 10, Walters and Segletes 1991): the front is eaten away while the rear moves on. A stiff rod of high strength is slowed while that happens. A cable, which folds when it is pushed, is not.

**The ground holds what touches it (the other bound).** The mass stays where it landed and turns with the Moon, and its links go on pulling until they pass the cable's strength. These runs have the cable at its true stiffness (K4 not used), because the jerk on the caught end is what decides whether it tears off. No ground can hold a cable with hundreds of giganewtons at once. The truth for a piece that comes down flat, over many kilometers at once, lies between the two.

Looked up and NOT FOUND: a long rod or a cable meeting rock or regolith at 2 km/s at a low angle.

## K8. What a mass in a piece can reach

Round 46's limit says that nothing leaves the Moon whose Jacobi constant C is under the value at L1. That is for a free body. In a piece the links carry energy from one mass to another. What they cannot change is the mean over the whole piece (with the stretch in the links counted): the links' pulls are equal and opposite, so the work that one mass loses another gains, and the tidal pulls of the Earth, on circles, keep C for every mass by itself. So a whole piece that starts under the gate can never pass it, and a part of it can, at the expense of the rest.

A mass at the distance s from the middle of a piece that turns at w has, when it is outermost and moves ahead, at the low point r_p where the middle runs at v_p,

    gain = v_p w s + w^2 s^2 / 2 + GM (1 / r_p - 1 / (r_p + s)),

which for s well under r_p is s (v_p w + g) + w^2 s^2 / 2. The speed by which it beats the middle is w s: for w_0 = 0.0012 rad/s, 60 m/s at the end of a 100 km piece and 580 m/s at the end of a 1,000 km piece.

Three things can set that mass free with its gain: the piece parts by its own pull, the piece parts at a weak place, or the ground takes the other end. The third needs no weakness. When the ground eats the lower part of a turning piece, what is left is the part that was moving ahead, and its mean is above the mean of the whole.

**In the runs** C is worked for every mass at every kick, with the Earth at its distance of the moment, the Earth and the Moon taken as on circles at that distance, and set against the gate for that distance (round 46's `jacobi_limit`). "Could leave" in the report is the share of the cable that ever stands above its gate. The Moon's real orbit is not a circle, so C changes a little for a free body too. The runs with points show by how much.

"Best as" is the speed against the Moon's orbit at the ring's height with the same C: (v_best + n r)^2 = (v_limit + n r)^2 + 2 (C - gate).

## K9. When another ring is struck

A ring in another plane crosses the broken ring's plane at two opposite points, at its own height. Near those points it runs across the plane (exactly so for a ring over the poles). Between two looks, 8 s apart, a link of a piece sweeps a four-cornered patch of the plane. The ring is struck if the point (its height, its longitude) is inside a patch. The patches are drawn in the radius and the longitude, with the radius taken from the Moon's center, so that a piece a little north or south of the plane still meets a ring that runs north and south. The crossing places are fixed to the Moon, every 5 degrees, so there are 36 pairs.

A ring in the same plane as the broken one is struck if a link passes through its height at the moment when it passes through the plane: the same test with the radius and the height off the plane as the two directions.

Neither the struck ring nor the piece is changed by the strike in the runs.

## K10. What a strike does

No collision was modeled. Three figures:

- **The crosswise blow that breaks a cable at once** (Smith, looked up, item 6): V = c_0 sqrt(2 e sqrt(e (1 + e)) - e^2), with e the stretch at which the cable breaks and c_0 = sqrt(E / rho). The source says that it always puts the speed too high. It is for a small blunt body against a yarn.
- **A jerk along the cable** that breaks it: strength / (rho c_0).
- **The energy where two cables overlap:** the masses M_a and M_b of the two overlapping stretches and the speed v between them give v^2 M_a M_b / (2 (M_a + M_b)). It stands beside the work that breaks a kilogram by pulling, strength^2 / (2 E rho).

## K11. The fast ring at 50 km

Round 46's `jacobi_limit` gives the limit at 50 km, the least over the Moon's least, mean and greatest distance. The lead case's fast half runs 25 m/s under its limit at 100 km. Round 46's `sigma_for` finds the working stress at which the fast half runs that much under the limit at 50 km, and round 38's `body_ring` gives the rest.

## How long a piece may be

The best mass's C against the gate, for pieces of 10 to 962 km, less what points reach by themselves, is taken as a power of the length between two neighboring runs. The length at which the sum is zero is the longest piece of which nothing ever stands above the gate. It is a figure read from runs of a given length in time, and not a proof.
