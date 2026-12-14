# Round 38: the formulas behind the lunar rings

These are the formulas that `tools/round38_lunar_rings.py` uses, W1 to W9. The report is `round38_lunar_rings_2026-12.md`. Figures marked SIM in the report come from a run. Figures marked LIN come from round 33's linear model of the ring's shapes. Figures marked FORMULA come from this file.

The Moon: GM = 4.902801 x 10^12 m3/s2 (the constant of the gravity model LP165P), radius R_M = 1,737.4 km, one turn in 27.3217 days, so w = 2.6617 x 10^-6 rad/s.

## W1. The sizing of a ring at any body

The book's sizing (Chapter 3, `ring_altitude.cable_mass_structural`) has three statements.

1. **Force balance at the ring's radius r.** The cable of mass m_c on a meter runs at v_c. Its tension T supplies what gravity does not, less what the casing hangs on it: T = m_c (v_c^2 - g r) - m_k g_net r, with g = GM / r^2 and g_net the casing's weight for each kilogram.
2. **Strength.** T = s m_s / rho, where m_s is the structural part of the cable, s the working stress and rho the density. The cable also carries plates, m_c = m_s + m_hw.
3. **Momentum.** The LIMs only move momentum between cable and casing. The ring is built at the radius r_0 = r / (1 + s / E), in orbit, and keeps that orbit's angular momentum. At r that is the momentum velocity v_mom = sqrt(GM r_0) / r. The casing ends at the ground's speed v_g = w r, so the cable ends at v_c = v_mom + m_k (v_mom + v_g) / m_c for a cable that runs against the body's rotation.

Together they are a quadratic for m_s, which the repository's function solves for any g, r, rho, s and v_mom. The tool passes the Moon's.

**A useful limit.** When the cable is much heavier than the casing, v_c is close to the orbital velocity v_o, and the balance gives T close to m_k v_o^2. The cable for each kilogram of casing is then about rho v_o^2 / s. At the Moon, 50 km up, v_o^2 = 2.743 x 10^6 m2/s2, so the share is 34.9 for steel at 0.6 GPa, 19.7 for titanium at 0.6 GPa and 0.36 for CNT at 12.5 GPa. For the Earth ring it is 7.66. (The last two are not in the limit, and the quadratic gives 0.92 and 8.63.)

The book's "near 0.6 GPa" for the Moon is 12.5 GPa x (1,657 / 7,504)^2. That scaling keeps the density and the share of cable to casing of the Earth ring. A steel cable at 0.6 GPa is 4.6 times as dense as CNT, so it needs 4.6 times that share.

**The felt acceleration.** A mass that rides the casing at V over it feels a = (V + v_g)^2 / r - g outward. For a felt acceleration a the speed is V = sqrt((a + g) r) - v_g.

**The fastest cable.** A cable that carries nothing has T = m_c (v^2 - g r), so its stress is rho (v^2 - g r) and it cannot run faster than sqrt(s / rho + g r). On the Moon that is 3,177 m/s for CNT at 12.5 GPa and 1,679 m/s for steel at 0.6 GPa.

## W2. The deployment

The energy is `ring_altitude.deployment_energy` with the Moon's GM: the change of kinetic energy of cable and casing from the build orbit, the potential energy of the rise, and the elastic energy of the cable.

The time is not simulated. The LIMs have to take the casing's speed away, m_k (v_build + v_g) of impulse on each meter, with a thrust of 2 x 1.23 kN at each site (the peak of one LIM in the Earth ring's design run). With a site every d meters the time is m_k (v_build + v_g) d / 2,460 N. The energy also has to be supplied, which with 12 MW a site takes (energy on a meter) x d / 12 MW. The time is the longer of the two. On the Moon the cable passes the LIMs at 1.7 km/s at the most, where the Earth ring's passes at 8.8 km/s, so the sites never reach their power and the thrust sets the time.

## W3. The Moon's uneven gravity on a ring

The gravity model gives the potential's anomaly T(r, latitude, longitude) as a sum of spherical harmonics from degree 2 to 165. Along a great circle at radius r, with s the angle along the circle, the tool forms the radial pull a_r = dT/dr (outward positive) and the pull along the circle a_s = (1/r) dT/ds.

**The standing pull on the whole ring.** The mean of the pull's vector around the circle, for each kilogram of ring: a_1 = mean of (a_r cos s - a_s sin s, a_r sin s + a_s cos s). Only the part of the field with one wave around the circle contributes.

**Where a stiff ring would balance.** A stiff ring whose center is d from the Moon's is pulled further off by gravity with M n^2 d / 2, where n^2 = GM / r^3 (round 26 has the same for the Earth). The standing pull M a_1 is cancelled where d = 2 a_1 / n^2. That place is not a stable one.

**How far the pieces are pushed.** Before the deployment the ring is a ring of pieces in orbit. A piece meets a part of the field with m waves around the circle at the frequency m n. With x outward and y along the orbit, its small motions obey x'' - 2 n y' - 3 n^2 x = a_r and y'' + 2 n x' = a_s. For forcing as exp(i m n t) these give

    x = (a_r - (2 i / m) a_s) / (n^2 (1 - m^2))      for m of 2 and more.

The tool sums this over m. One wave around the circle (m = 1) is the off-center shift above.

## W4. A ring built on the ground

If the casing stands on supports that are fixed to the Moon, the LIMs push against the Moon, and statement 3 of W1 falls away. What is left is the force balance and the strength:

    v^2 = g r + (m_k g r + T) / m_c,      T = s m_s / rho.

A light cable at its working stress then runs faster. With m_c = m_k and steel at 0.6 GPa it runs at 2,386 m/s. It can lift off its supports only by its own stretch, (s / E) r.

A column of even stress that carries the mass m at its top over a height H has the mass m (exp(rho g H / s) - 1).

## W5. The shortfall, the tension for the shape, and the growth of a bend

The ring as a whole moves at v_mom, and an orbit at r would need v_o. With r_0 = r / (1 + e), v_mom = v_o / sqrt(1 + e), so the shortfall is about v_o e / 2, half of the cable's stretch e.

With the gap held, a bend of the cable and casing obeys M y_tt + 2 m_c v y_xt + (m_c v^2 - T) y_xx = 0 (round 32, D3), with v the cable's speed past the casing. It carries waves only if T (m_c + m_k) > m_c m_k v^2. Otherwise a bend of wavenumber k rides the ring at a = m_c v / M and grows at the rate b k, with

    b = sqrt(m_c m_k v^2 - M T) / M      (round 35, T1).

The book's Equation 3.13 is the same test: T_shape = T + M (v_o^2 - v_mom^2).

The whole-ring shapes need gravity and the ring's curve as well. The tool takes them from `round33_modes.RingModes`, which takes GM and the radius as arguments.

## W6. A ring in a tilted plane

The casing is held over the same ground, so the plane of a ring tilted by i to the equator has to turn about the Moon's axis at w. Seen from space this is a ring of mass M on a meter moving at v_mom whose plane is turned at the rate w sin i. Each meter needs the sideways acceleration 2 w v_mom sin i at the points furthest from the equator, and none at the crossings (the book's Equation 2.7). The force on a meter is M times that.

A sled moving at V along the ring needs 2 w V sin i sideways at the same points (Equation 2.8).

## W7. What a ring has to be to carry a launch

**The turn of the path at a moving sled.** The plan of round 35 has the cable and casing follow one path under the sled. In the frame of a sled that moves at V over the casing, the cable passes at V + v and the casing at V, and the path obeys D Y'' = -(the sled's pull on a meter), with

    D = m_c (V + v)^2 + m_k V^2 - T.

The path turns by (pull) / D. For the Earth ring at 30 km/s D = 1.664 x 10^14 N and the turn is 7.6 microradians, as in Table 3.2.

**The stiffness for a load at rest does not depend on the cable.** For V = 0, D = m_c v^2 - T. From the force balance of W1, with the casing nearly at rest, m_c v_c^2 - T = (m_c + m_k) g r. So the stiffness against a parked load is the weight of a meter of ring times the radius, plus the small term m_c (v^2 - v_c^2) from the casing's own motion. It is the same for any cable material and any cable speed. A fast cable buys a lighter ring, not a stiffer one for its weight.

**The casing's share.** The compensation tracks pass to the cable the share 1 - m_k V^2 / D of the sled's pull, and the casing's own inertia takes the rest (round 35, T1). A ring with a light cable passes less.

**What the pull leaves the casing with.** The spacecraft of mass m_s on the length L passes a point in L / V and pulls with m_s a / L on each meter, so it leaves a meter of casing with the speed m_s a / (V m_k). The length drops out. The bare sled of length L_sled gives 525 a L_sled / (V m_k) before anything answers it.

**The tension.** A pull F that goes round the ring acts as F / (2 pi r) on each meter as a mean, and a ring under an even outward load q carries q r more tension. So the tension rises by F / (2 pi) if no line holds the ring.

**W7b. A launch on a limited supply.** The motor pushes with F_0 (8,329 N on each meter of sled, or 1 g on the whole mass if that is less) until it draws the supply's power P at v_1 = P / F_0. From there the power is P. The time to the speed v is m v_1 / F_0 + m (v^2 - v_1^2) / (2 P), and the distance m v_1^2 / (2 F_0) + m (v^3 - v_1^3) / (3 P). P is the smaller of the grid and the motor's own 41.6 MW on each meter of sled.

## W8. The hyperbolic excess, two-body

A craft released at V over the casing moves at V + v_g at the radius r. It leaves the Moon with v_1 = sqrt((V + v_g)^2 - 2 GM / r). If that is along the Moon's motion, its speed about the Earth is v_M + v_1 at the Moon's distance d, and it leaves the Earth with sqrt((v_M + v_1)^2 - 2 GM_E / d). The run with both bodies pulling (the Earth and the Moon on circles about their common center, in one plane) checks this.

## W9. A broken cable

**Energy.** The cable's kinetic energy on a meter is m_c v_c^2 / 2. If the bearing fails and the cable meets the casing, what is set free is mu v^2 / 2 with the reduced mass mu = m_c m_k / (m_c + m_k) and v the speed past the casing (the book's Equation 4.2).

**The casing.** It falls from r to the surface with no air: its speed at the ground is sqrt(2 GM (1/R_M - 1/r)), and the time is the integral of dr over that speed taken from r.

**A piece of cable** keeps its speed v_c and its radius r at the moment it is let go. If v_c^2 < 2 GM / r it stays on an orbit with one apsis at r and the other at 2 a - r, a = -GM / (v_c^2 - 2 GM / r). Otherwise it leaves with sqrt(v_c^2 - 2 GM / r). The two halves of a broken cable also recoil along the cable at s / (rho c), with c = sqrt(E / rho) (the book's Equation 4.3).

The runs of the pieces (SIM) use, for the steel pieces, the gravity model in the plane of the equator to degree 100 and the terrain of the equator, and for the CNT pieces the Earth and the Moon on circles about their common center.
