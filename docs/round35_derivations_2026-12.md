# Round 35: the formulas used for checks and for choosing settings, derived (2026-12-12)

Companion to `round35_sled_with_the_plan_and_release_2026-12.md`. It continues `round32_derivations_2026-12.md` (D1 to D9), `round33_derivations_2026-12.md` (R1 to R11) and `round34_derivations_2026-12.md` (S1 to S9) and uses the same symbols. Every formula is derived here from Newton's second law, Hooke's law and the conservation of momentum. Nothing is taken from the launch loop literature or from rounds 26 to 31. The particle simulations do not use these formulas for their motion. The simulated controllers use T1, T2 and T4 as their reference, which is what a real controller would do with a model of the ring, and the particle runs then test the result.

Symbols: m_c = 103,569 kg/m (cable with hardware), m_k = 12,000 kg/m (casing), M = m_c + m_k, v = 8,847 m/s (cable past the casing), T = 683 GN, R = 7,078,137 m, C = 44,473 km, g = 7.956 m/s^2. The sled runs at V over the casing against the cable, so it passes the cable at U = V + v. D = m_c U^2 + m_k V^2 - T (S1). For the lines: E = 500 GPa, rho = 1,700 kg/m^3, L = 700 km, working stress 12.5 GPa.

## T1. The cable and the casing as a pair on a straight stretch

**The equation.** S1: with the gap held, a meter of the pair obeys

    m_c (d/dt + v d/dx)^2 y + m_k d2y/dt2 = T d2y/dx2 - C(x, t),

y the movement toward the Earth's side counted as in the model (x along the cable's travel, C the commanded support for each meter, which is what the tracks pass to the cable).

**The pair cannot carry a wave.** Try a wave y = exp(i k (x - c t)). The equation gives m_c (c - v)^2 + m_k c^2 = T, so

    c = (m_c v +- sqrt(M T - m_c m_k v^2)) / M.

With the book's figures M T = 7.89e16 and m_c m_k v^2 = 9.73e16. The root is of a negative number. So there is no real speed: c = a +- i b with

    a = m_c v / M = 7,928 m/s,        b = sqrt(m_c m_k v^2 - M T) / M = 1,172 m/s.

Every shape of the pair travels with the cable at 7,928 m/s over the casing, and it either grows or dies at the rate b k, k its wavenumber. The time to grow by e is the wavelength divided by 2 pi b: 136 s for 1,000 km, 14 s for 100 km, 1.4 s for 10 km, 0.14 s for 1 km. This is round 32's growing motion and S2's "17 for each 1,000 s at 100 waves" (100 waves around the ring are k = 1.41e-5 /m, and b k = 0.0166 /s). It is the same condition as "the momentum velocity is below the orbital velocity".

The root would be real, and the pair would carry waves, if the casing weighed less than

    m_k < m_c T / (m_c v^2 - T) = 9,530 kg/m.

It weighs 12,000 kg/m. A cable at a lower working stress does not change this much: at 5 GPa (round 34 Part E's figures) the limit is 9,840 kg/m.

**What follows from "no wave".** An equation of this kind has no answer that starts from rest at the moment a push changes and stays small. Either the answer is known ahead and leans in before the change (S2, T2), or the casing and the cable part for a while (T3). There is no third way with the gap held. Everything in Parts B, C and D of the report comes from this one fact.

**The shape that travels with the sled.** Let the commanded support travel with the sled, C = C(xi), xi = x - x_sled(t), the sled moving toward falling x at V. Then d/dt = V d/dxi and the equation is

    D Y'' = -C(xi),        D = m_c (V + v)^2 + m_k V^2 - T.

This holds whatever the kind of the equation. With nothing ahead of the sled (the cable arrives straight) the path is Y = 0 ahead and, behind the sled, a straight line that leaves the old one at the corner (the sled's whole push) / D. This is S1's corner, now with the sled's real shape: the spacecraft's push spread over the commanded zone, and the sled's own 525 kg/m over its 10 km. Any straight line in x and t can be added to Y, because a straight line is a path that the pair, the cable alone and the casing alone all keep. On the ring the plan near the sled is this shape plus such a line (the ring's long shapes look straight over a few hundred kilometers).

**The casing's share of the support (S3).** For the casing to follow Y the bearing has to give it m_k d2Y/dt2 = m_k V^2 Y'' = -(m_k V^2 / D) C on top of what carries the sled's push. So the commanded support is

    C (1 - m_k V^2 / D) = C (m_c U^2 - T) / D.

At 30 km/s that is 93.5% of C. The other 6.5% of the sled's pull turns the casing itself.

**The casing's planned movement in the gap** is round 33's: m_k V^2 G'' = C - Q, Q the sled's push where it really acts. For the spacecraft at 30 km/s it is 15.3 mm.

**What the law does with a wrong reference.** Round 33's law for the fine model has gam = 1.5. For a slow, long departure of the cable from the reference by e, the law's balance is (cable - reference) - gam (casing - reference) = 0, so the casing goes 1 / gam = 2/3 of the way and the gap changes by

    gap = -(gam - 1) / gam x e = -e / 3.

So a reference that is wrong by e shows as e / 3 in the gap. And because the casing copies only 2/3, it counts as 8,000 kg/m in the pair's equation, which is below the 9,530 kg/m limit: with this law the departures from the reference do travel as waves, at 7,256 and 9,170 m/s over the casing. That is how the law keeps the pair stable, and it is also why the law cannot hold the gap when the reference is wrong.

Check (Part A): round 33's reference was the path of a cable alone, whose corner is F / (m_c U^2 - T): 8.142 microradians at 30 km/s against the pair's 7.614. The difference of 0.53 microradians over 100 km is 53 mm of reference, a third of which is 18 mm. The run with that reference shows 13 to 24 mm at 30 to 100 km behind the sled.

## T2. A pull that stops at a known moment

The spacecraft is let go at t = 0 at the place x_r. The commanded support that belonged to it, f(x + V t), is gone from then on. The pair's path is the steady path of the loaded sled plus c(x, t), the answer to the loss:

    m_c (d/dt + v d/dx)^2 c + m_k d2c/dt2 - T d2c/dx2 = f(x + V t) for t > 0, and 0 before.

Take one wavenumber k: c = c_k(t) exp(i k x), f = f_k exp(i k x) exp(i k V t). The left side becomes M c_k'' + 2 i k m_c v c_k' - k^2 (m_c v^2 - T) c_k. Its own motions are exp(s t) with s = (-i a +- b) k (T1): s_+ grows, s_- dies.

- After the release the shape that travels with the missing pull is c_k = P exp(i k V t), P = -f_k / (k^2 D). The dying motion may be added: c_k = P exp(i k V t) + A_- exp(s_- t).
- Before the release nothing pushes. The dying motion would have had to be infinite earlier, so only the growing one is there: c_k = A_+ exp(s_+ t).
- c_k and its rate are continuous at t = 0: A_+ = P + A_- and s_+ A_+ = i k V P + s_- A_-. So

      A_+ = P (i k V - s_-) / (s_+ - s_-),        A_- = P (i k V - s_+) / (s_+ - s_-).

This is the one answer that stays bounded, the straight stretch's form of S2. It is the plan of a release.

**How large the lean is.** s_+ - s_- = 2 b k and |i k V - s_-| is about (V + a) k, so

    |A_+| = |P| (V + a) / (2 b) = 16.2 |P| at 30 km/s.

At each wavelength the plan has moved the pair, by the moment of release, 16 times as far as the release will change the steady shape at that wavelength. The lean of a wavelength starts about (wavelength) / (2 pi b) before the release and sits a |t| ahead of the place of release, on the side the cable comes from. It runs in with the cable and arrives at the place of release at the moment of release. This is the "wave that runs toward the sled from ahead" of round 34 Part A. Summed over the wavelengths it is a shape like x ln|x|: 30 seconds before the release its slope over the 1,000 km ahead of the sled is 16.2 x (618 MN / D) / pi x ln(a few) = 2e-5 to 4e-5, which is round 34's 29 m over 1,000 km.

**The even part** (k = 0) is the whole pair's acceleration after the release, (mean of f) / M. On a ring it is the mean radius (S4).

**Tracks that do not pull where no spacecraft will pass.** The commanded zone reaches 1.1 km ahead of the spacecraft at 30 km/s. At a planned release the tracks ahead of the place of release are simply not commanded for the spacecraft, and the tracks behind it finish their pull. So the support that is really commanded, C_act, differs from the one the path was worked out with, C_ref, for 75 ms around the release and within 1.4 km of it. Write the casing's path as (path + p) and the cable's as (path + e). With the commanded support C_act + m_k d2(path)/dt2 the casing's equation gives m_k d2p/dt2 = C_act - Q and the cable's gives

    m_c (d/dt + v d/dx)^2 e - T d2e/dx2 = -(C_act - C_ref).

So e is the answer of a cable alone to the difference, which is causal and can be worked out ahead (the tool does it with a second cable, as round 33 worked out its reference). Both p and e are part of the plan. At 30 km/s e is up to 7 mm for a fraction of a second.

## T3. A change that is not known ahead

**The condition.** Let the sled's push change at t = 0 by F(x, t) that nobody planned, and let the gap change by g(x, t) (casing minus cable), with c the cable's departure from the old plan. The pair's equation is now

    [the pair's operator] c = F - m_k d2g/dt2.

For one wavenumber, with the Laplace transform in time (a bar), and g and its rate zero at t = 0:

    M (s - s_+) (s - s_-) c_bar = F_bar(s) - m_k s^2 g_bar(s).

c stays bounded only if the right side is zero at s = s_+, where the left side is zero:

    m_k s_+^2 g_bar(s_+) = F_bar(s_+).

This holds for any law of the bearing. It says: the part of the change that a plan would have leaned into has to be made up by the casing's own inertia moving through the gap, weighted over a time of about 1 / (b k). If something outside pushes on the pair as well (lines), its force stands beside m_k d2g/dt2 on the right.

**How much gap that takes.** For a spacecraft's pull F_c that goes at t = 0 and would have travelled on at V: F_bar(s_+) = F_c / (s_+ - i k V), of size F_c / (k sqrt(b^2 + (V + a)^2)). And |g_bar(s_+)| is at most (largest |g_k|) / (b k). So

    largest |g_k| >= F_c b / (m_k k^2 (a^2 + b^2) sqrt(b^2 + (V + a)^2)).

A corner of q radians has the size q / k^2 at wavenumber k. So at every wavelength the gap has to hold as much as a corner of

    q_gap = F_c b / (m_k (a^2 + b^2) sqrt(b^2 + (V + a)^2))

has: 2.4e-5 rad at 29 km/s (F_c = 576 MN), 1.3e-5 at 20 km/s (258 MN), 2.6e-6 at 10 km/s (38 MN). The release changes the corner of the path itself by dq = F_c / D = 3.6e-6 at 29 km/s. A wavelength needs its share about (wavelength) / (2 pi b) after the release. After a time t the wavelengths up to 2 pi b t have needed theirs, and added up at one place that is of the order of

    q_gap b t / pi = 9 mm for each second at 29 km/s, 5 mm/s at 20 km/s, 1 mm/s at 10 km/s.

This is a floor for any bearing law that uses the bearing alone. It is an estimate of order, not a sharp figure: the bound is sharp for each wavelength, the sum over wavelengths is not. For the ring's shapes of n waves the same bound is q_gap R / (pi n^2): 53 m / n^2 at 29 km/s, which is 120 mm for the shape of 21 waves alone, the first that the lines of round 33 do not reach.

**What the law of round 33 does.** With the law as it is and the old reference kept, the cable's departure travels as the two waves of T1 at 7,256 and 9,170 m/s. Between the sled and the slower wave the cable's path is the old one turned by dq' = F_c / (m_c U^2 + (m_k / gam) V^2 - T), so its departure grows as dq' (V + 7,256 m/s) t at the slower wave's front, and the gap is a third of it:

    29 km/s: 3.73e-6 x 36,256 / 3 = 45 mm/s;   20 km/s: 27 mm/s;   10 km/s: 6 mm/s.

On top of that the law's riding brake (tau = 1 s) rides with the cable at 8.2 km/s, and a shape that travels with the sled the other way is braked by it: that adds tau (V + u) (2/3 dq') / gam to the gap at once, about 60 mm at 29 km/s. The run (Part D) shows 62 mm after half a second and 326 mm after 5 s at 29 km/s. So the law of round 33 is five to seven times above the floor, and the floor itself is past 15 mm in two seconds.

## T4. Putting the plan right from a known moment

The controllers hold the plan of the launch as it was meant to go, with the push f_old(t). At t_k they learn that the push is f_new(t) (from a moment t_e on, before or after t_k). For each shape n let z_b(t) be the bounded answer of S2 to f_new - f_old, written along the shape's six motions: z_b = sum of q_j(t) times the motion j. The motions that die are worked out forward from t_e (where the difference begins), the one that grows backward from the end.

Up to t_k the ring was held to the old plan. So at t_k it is short of (old plan + z_b) by z_b(t_k) itself. The new reference from t_k on is

    old plan + z_b(t) - sum over the dying motions of q_j(t_k) exp(s_j (t - t_k)) - (growing motion) q_+(t_k) d(t - t_k),

with d(0) = 1 and d'(0) = s_+, so that the reference and its rate do not jump. The dying part is a motion the pair makes by itself: it costs nothing. The growing part cannot be left to itself. The tool takes it out as d(tau) = (1 + (growth + nu) tau) exp(-nu tau) (times the motion's own turning), nu the larger of the growth rate and 1 / (300 s). That part of the reference is not a motion the pair makes by itself. The force for it has to come from outside the pair: from the lines for the shapes they reach (up to 20 waves), and from the gap for the others, which is T3.

q_+(t_k) is "what the ring could not have done before it was told". If the controllers are told ahead of the change (t_k before t_e), q_+(t_k) = q_+(t_e) exp(-growth x (t_e - t_k)): every shape whose growth time is short against the notice is planned in full, and only the slow, long shapes are left short. That is why notice helps and why it has to be minutes: the shape of 21 waves grows by e in 290 s.

For a launch that only runs late the tool does not use this. It reads the old plan by where the sled is in place of by the clock, which is exact as long as the sled's course along the ring is the planned one.

## T5. The least line that holds the ring against the sled

A line pulls with its tension. Its tension is its cross-section times its stress, and the stress may swing between nothing and the working stress. That is so whether the pull is made slowly by stretch or at once by a reel at the top (S5: the wave regime gives force = (wave resistance) x (reel speed) = cross-section x (stress change), the same limit). So for the pull that has to reach the ground through a line, the line cannot be less than (pull) / (stress swing). Timing and foreknowledge decide when and where a line pulls. They do not let it pull harder.

What timing and place can do is choose how much pull has to go down which lines. Lines that pull down with F / Z for each meter over a zone Z centered on the sled leave a dip F Z / (8 D) (S1). For the casing to stay within X of its circle:

    Z = 8 D X / F,        pull for each meter of ring = F / Z = F^2 / (8 D X).

Every meter of ring needs lines for that pull, because the sled passes every place. Any other spread of the same total pull along the ring has a higher peak for the same dip, so the even zone is the least. If the casing may be X to either side of the circle the zone is twice as long and the lines half as heavy. Nothing else lowers it: the pair's own inertia is already used (it is what allows the zone to be longer than the sled), and a pull made earlier or later than the sled's own pull moves the pair in the meantime by the same rule.

So the single fact that sets the size: **a line can pull no harder than its cross-section times its working stress, and to keep the ring within a distance X of its circle the sled's whole pull has to go down the lines that are within 4 D X / F of the sled at that moment.** For the heaviest launch and X = 1 m that is 525 km to either side. The line needed goes as the square of the launch's pull, so it falls fast for the ordinary launches (T7).

## T6. The line that carries its own weight and a swing of pull

A line that turns with the Earth, from the ground (z = 0) to the ring (z = L), feels the net gravity g(z) = GM / r^2 - W_E^2 r, r = R_E + z, W_E the Earth's turning rate. Let its cross-section be A(z) and its tension T_l(z). Each piece carries the tension below it and its own weight: dT_l/dz = rho g(z) A(z).

**Slow swing** (longer than the 81.6 s the wave takes there and back). The change of tension is the same all along the line. The line is at its largest pull when the ground end carries T_min + S (S the swing, T_min what is kept there when the line is eased). The lightest line has the working stress sigma everywhere at that moment: A sigma = T_l, so dT_l/dz = rho g T_l / sigma and

    T_l(z) = (T_min + S) exp(rho Phi(z) / sigma),        Phi(z) = integral of g from 0 to z.

Phi(L) = 6.15e6 J/kg, rho Phi / sigma = 0.837, so the line is 2.31 times as thick at the ring as at the ground. Its mass is rho x integral of A dz = 0.1511 kg for each N of (T_min + S). With the line slack at the ground when eased (T_min = 0) that is **0.151 kg for each newton of swing**, 1.59 times the 0.0952 kg/N of an even line whose weight is not counted (round 34's tables). This is the book's trolley line: 15 mm at the ring gives 10 mm at the ground, 0.96 MN and 145 t (the book: 100 t at its lower end, 148 t). While it is eased the line still hangs on the casing with its own weight, 1.31 N for each N of swing.

An even line would carry rho Phi(L) = 10.46 GPa at its top from its own weight, so only 2.04 GPa would be left for a swing: 0.585 kg/N. The taper is worth a factor of 3.9.

The reel at the top takes in the line's whole change of stretch, S x integral of dz / (E A) = 11.7 km for the full swing.

**Fast swing** (a pull that comes and goes in less than 81.6 s, a wave). The line stands at its eased tension T_s(z) (its own weight on T_min), and the pull runs down it as a wave. In a line whose cross-section changes slowly a wave keeps its power, (force)^2 / (A sqrt(E rho)), so its force falls as sqrt(A) on the way down into the thin end, and its stress rises as 1 / sqrt(A). The lightest line has sigma A(z) = T_s(z) + S sqrt(A(z) / A(L)) everywhere. Solved from the ground up (the tool does it by bisection on A(L)): **0.109 kg for each newton of swing** with the line slack when eased, top 3.7 times the ground. This counts no wave that the taper sends back (the taper is gradual against the wave's length for the shortest pulls only), so it is a lower figure, and the slow line's 0.151 kg/N is safe for any timing.

## T7. Lines by launch class

For a launch that lets go at V over the casing with the mass m on the sled: F = m ((V + 516 m/s)^2 / R - g), D from S1.

- Lines that hold the mean radius alone carry F spread around the ring: F / C for each meter, 0.151 kg/N x F / C of line.
- Lines that hold the casing within X of its circle: T5.

The line needed goes as F^2 / D. F rises with the square of the speed and D with the square of U = V + v, so F^2 / D rises steeply with the release speed: the lines for the 30 km/s launch are 6.8 times those for the crewed limit and 26 times those for the fast Mars launch (the table in the report has the figures, with the mass and the launch times from the mass driver simulation).

The reel: a zone of length Z passes a place in Z / V. A line that is sized for just that pull goes through its whole swing and back in that time, so its top moves 11.7 km in Z / 2V. A line that is n times thicker than the pull needs moves 1/n of that.

## T8. A track that repeats, and the cable's waves

Let some property of the track repeat every p meters (a coil, a LIM site), so that the force the cable gets from a pattern that travels with the sled is the pattern times (1 + e cos(2 pi x / p)). A part of the pattern of wavelength L_s travels toward falling x at V, so at a fixed place it turns at V / L_s. Cut up by the track's period it also acts as a force of wavenumber 1/p - 1/L_s (in turns for each meter) at that same rate, and that force travels the other way, with the cable, at

    w = (V / L_s) / (1/p - 1/L_s).

It is in step with a wave of the cable if w is one of the cable's wave speeds over the casing, v - c to v + c (6,279 to 11,415 m/s; these waves are too short for the casing to copy). So

    L_s = p (V + w) / w,        and the cable wave it feeds is p (V + w) / V long.

At 30 km/s: L_s = 3.6 p to 5.8 p. For the 25 m coils that is 90 to 145 m of pattern. The commanded zone is 2,250 m long with ends of 300 m and has next to nothing at 100 m, and the spacecraft's own 124 m act on the casing, not on the cable. For the 500 m of a LIM site it is 1.8 to 2.9 km of pattern, where the zone does have content (it is 2,250 m long), and the cable wave is 600 to 690 m long.

How large: the pattern meets a given wave for (zone length) / (V + w) = 58 ms. A force f for each meter in step with a wave of turning rate W for a time t_i leaves the amplitude f t_i / (2 m_c W). With W = 2 pi x 2,568 m/s / 650 m = 25 /s and f = 5 kN/m (a tenth of the zone's pull, at the share the zone has at that wavelength) that is 0.06 mm. The runs of Part A item 4 give the measured figures.

## T9. The motor's push along the ring

The motor pushes the sled eastward with m dV/dt: 83.3 MN up to 5 km/s, then 416 GW / V. The casing gets the same push westward. If the casing passes it along its own length (Section 11.6), every meter of casing feels (push) / C: 1.87 N/m at the most, against the 1.605 N/m of the LIMs' hold.

If nothing else takes it, the LIMs' hold passes it to the cable, and the cable runs faster by (impulse) / (m_c C). The impulse up to the release is (m_craft + m_sled) x V = 3.1e11 N s: 0.067 m/s. A cable that runs faster by dv presses outward more by 2 m_c v_c dv / R (S8): 16 N/m, which is 22 m more mean radius at the release (1.379 m for each N/m, S2). The braking gives back the empty sled's share, and 0.032 m/s and 11 m stay until the cable's speed is brought back.

## T10. A cable on which the pair carries waves (the addition of 13 December)

**Which cables.** T1's test for any cable is the sign of

    q = m_c m_k v^2 - (m_c + m_k) T.

With q above zero the pair carries no wave and its motions grow or die at sqrt(q) / M times the wavenumber (the present cable: 1,172 m/s). With q below zero the pair carries two waves, at a - s and a + s over the casing, s = sqrt(-q) / M. The same test read for the casing: the pair carries waves when the casing is lighter than m_c T / (m_c v^2 - T).

| Cable (round 33 Part B1) | m_c, kg/m | v over the casing, m/s | T, GN | a, m/s | Pair | Casing has to be lighter than, kg/m |
|---|---|---|---|---|---|---|
| Present | 103,569 | 8,846.9 | 683.0 | 7,928 | no wave, grows at 1,172 m/s x wavenumber | 9,529 |
| At the edge | 125,691 | 8,786.1 | 845.6 | 8,020 | at the edge: 12 m/s to the growing side | 12,000 |
| 1% above the edge | 151,259 | 8,737.7 | 1,033.7 | 8,095 | waves at 7,031 and 9,160 m/s | 14,870 |

"The edge" of round 33 is exactly the cable for which a 12,000 kg/m casing is the critical one.

**The answer to a pull that goes at a moment nobody planned.** On a cable with two wave speeds w1 = a - s and w2 = a + s the pair's equation is M (d/dt + w1 d/dx)(d/dt + w2 d/dx) y = (push), and D = M (V + w1)(V + w2). A pull F_c that travelled at V against the cable and goes at t = 0 leaves, against the old plan, a triangle:

- nothing ahead of the sled and nothing beyond the fast front at w2 t;
- from the sled back to the slow front at w1 t a straight rise with the slope dq = F_c / D (the corner the spacecraft no longer makes);
- at the slow front the peak, dq (V + w1) t;
- from there a straight fall to nothing at the fast front, with the slope dq (V + w1) / (w2 - w1).

The corners at the two fronts are dq (V + w2) / (w2 - w1) and dq (V + w1) / (w2 - w1). No knowledge ahead is needed: this is the pair's own answer, and with the gap held the casing and the cable make it together. On the cable 1% above the edge at 29 km/s: dq = 2.56 microradians, the peak grows by 92 mm for each second (5.5 m after a minute, 55 m after ten), and the corners at the fronts are 17.9 and 16.9 times dq, 46 and 43 microradians. The fronts are 2.1 km apart after one second.

As the cable comes down to the edge, w2 - w1 goes to zero and the corners at the fronts grow without limit: the triangle becomes a ridge of the same height on a base that gets no wider. At the edge itself the pair has no answer that a casing can follow. So "above the edge" has to be above by enough that the two fronts part: the corners are (V + a) / (2 s) times dq, and s is 1,064 m/s at 1% above the edge.

In the tool this answer is `PairStep(causal=True)` (the same sums as T2 with the growing motion taken off: P exp(ikV t) + A- exp(s- t) - A+ exp(s+ t)), and it is the law's reference from the moment the controllers know.

**A casing that copies fully and is told nothing.** The law copies the cable smoothed over 5 km. What is sharper than that the casing does not copy, so at that scale the cable moves as a cable alone, with its own waves at v - c_T and v + c_T (c_T = sqrt(T / m_c), 2.6 km/s). Cable that passes the sled after the release is not turned, and where it meets the cable that was turned the cable alone makes corners of

    dq (V + v) / (2 c_T)

at its two fronts: 27 microradians on the present cable at 29 km/s, 19 on the cable 1% above the edge. A corner of that size against its own 5 km average is 0.4 x 5 km x the corner: 54 mm and 37 mm. So copying alone, with nothing told, leaves a gap error of that order at the cable's fronts on any cable.

## T11. Notice, the lap of the sled, and the step that needs none

**Notice (from T4).** A release that the controllers are told of a time t_n ahead leaves the ring short of the plan, in each shape, by that shape's part times exp(-growth x t_n). The long shapes grow slowly (the off-center shape by e in 1,000 s, the oval one in 680 s, 12 waves in 370 s), so the notice has to be several times 1,000 s for all of them to be planned. Part D finds 30 to 45 minutes.

**The lap.** The casing is 44,473 km around. A sled at 29 km/s over the casing passes every place on it every 25.6 minutes, at 20 km/s every 37 minutes, at 10 km/s every 74 minutes. A fault at one place on the track is never more than one lap ahead of the sled.

**The step that needs no notice.** The ring's answer is in proportion to the step in the pull, so the runs of Part D with steps of 38 to 576 MN give the size of step that stays under a given gap error by proportion.

**A release that is taken away.** The same holds with the sign turned. Before a planned release the ring leans into it, in each shape by that shape's part times exp(-growth x time left). If the release is then cancelled or moved with a time t_n left, the ring has to give back a lean that it has already made, and it is off the new plan by the same exp(-growth x t_n) share. So cancelling a planned release needs the same 30 to 45 minutes of notice as making one. The runs of Part D item 4 show it: a motor that is lost 12 minutes before the planned release loses the gap whatever the sled then does.

**Stopping.** Braked at the power P, a sled of mass m takes m v^2 / (2 P) to stop from v and travels m v^3 / (3 P): with the spacecraft on (10,250 t) and 416 GW that is 82 minutes and 64,000 km from 20 km/s and 173 minutes and 199,000 km from 29 km/s, plus 5 minutes and 1,500 km at the thrust's limit below 5 km/s. That is 1.5 and 4.5 laps of the ring.

**A dead stretch of the motor.** At the speed V the motor pushes with P / V. A stretch of length L without it takes L / V and leaves the sled slower by P L / (m V^2): 4.8 m/s for 100 km at 29 km/s. The spacecraft's pull changes by 2 m_craft (V + 516 m/s) / R for each m/s: 43 kN at 30 km/s over the casing (10.6 kN at the orbital velocity). So 100 km of dead motor changes the pull at the release by 0.2 MN.

## T12. A stretch of track that gives no force

A piece of casing that the spacecraft passes is pulled outward by the spacecraft with the impulse F_c / V for each meter (the pull F_c is spread over the spacecraft's length l for the time l / V). The tracks give the same impulse back. Where they give nothing, the piece of casing is left with the speed

    F_c / (V m_k) = 1.65 m/s at 29 km/s, 1.07 m/s at 20 km/s, 0.32 m/s at 10 km/s

toward the outside, against the cable. The sled's own 10 km give the same piece (525 kg/m x 10 km x the outward acceleration) / (V m_k) before the spacecraft arrives: 1.74, 1.13 and 0.34 m/s. Nothing in the pair holds that piece but the track that has failed and the casing's own stiffness as a tube, which the book does not give and the models do not have.

For scale, on a dead stretch of 20 m: the casing's own weight there is 95 kN/m x 20 m = 1.9 MN, which the neighbors have to carry with no sled near. The sled's own 10 km add 60 kN/m for 0.35 s, 1.2 MN. The spacecraft adds 576 MN / 124 m = 4.6 MN/m for 4.3 ms, 93 MN. The 240 t of casing leave with 1.65 m/s and 0.33 MJ, and a hold that stops them within the distance x pulls with 2 x 0.33 MJ / x at its peak: 13 MN for 50 mm.
