# Round 32: the formulas used for checks, derived (2026-12-09)

Companion to `round32_factory_first_principles_2026-12.md`. Every formula that the round uses to check a simulation is derived here from Newton's second law. Nothing is taken from the launch loop literature or from rounds 26 to 31. The simulations do not use these formulas. They move point masses with the full forces, and the formulas are set beside the results afterwards.

Symbols: m_c = 103,569 kg/m (cable with hardware), m_k = 12,000 kg/m (casing), M = m_c + m_k, v = 8,847 m/s (cable past the casing), T = tension, y = sideways position, x = distance along the cable's travel, t = time.

## D1. The string at rest under a load (Part A, step 1)

A short piece of string of length dx is pulled by the tension at both ends. If the string's slope is y', the sideways part of the pull is T y' at one end and T (y' + y'' dx) at the other, so the net sideways force is T y'' dx. With a load q (N/m, downward) and nothing moving, T y'' = q. Between the eyelets and the load q = 0, so the string is straight there. Under an evenly spread load it is a parabola. For a load F spread over a length a at mid-span of a span L, with y = 0 at both ends, the sag at the middle is

    y_mid = (F / 4T) (L - a/2).

The slope changes across the load by F / T in total. For F = 39.6 MN, T = 683.0 GN, L = 20 km, a = 124 m: 0.2890 m and 58.0 microradians.

## D2. The string running through the load (Part A, step 2)

Now every piece of string also runs along x at speed v. Follow one piece of mass m dx. Its sideways position is y(x(t), t), so its sideways acceleration is (d/dt + v d/dx)^2 y. Newton's second law for the piece:

    m (d/dt + v d/dx)^2 y = T y'' - q.

When the shape no longer changes in time (d/dt = 0) this is (m v^2 - T) y'' = -q.

- Below v = sqrt(T/m) = 2,568 m/s the bracket is negative and the equation is that of D1 with the tension T - m v^2 in place of T. The string sags on both sides and the tension pulls it back, but with less and less force as v rises. The sag grows by T / (T - m v^2).
- Above 2,568 m/s the bracket is positive. A bend moves along the string at v + c and v - c (c = 2,568 m/s), both downstream, so nothing that happens at the load can reach the string ahead of it. The string arrives straight. Across the load its slope changes by

      turn = -F / (m v^2 - T),

  and after the load it is straight again, on the new line. It is not pulled back. At 8,847 m/s, m v^2 - T = 7,423 GN and the turn is 5.335 microradians. Under the load itself the path is a parabola with a dip of F a / (8 (m v^2 - T)) = 0.08 mm.

In words: a slow string answers a load with its tension, from both sides. A fast string answers with its momentum: the load has to turn the stream of cable, and the stream is heavy and fast, so the turn is small. But a turned stream stays turned.

## D3. The cable and the casing with the gap held exactly (Part A, step 3)

The casing has mass m_k for each meter, does not run, and has no tension. Let f be the bearing's force on the casing (upward), which acts downward on the cable:

    cable:   m_c (d/dt + v d/dx)^2 y_c = T y_c'' - f
    casing:  m_k d2y_k/dt2 = f.

If the gap is held exactly, y_c = y_k = y. Add the two equations and f drops out:

    M y_tt + 2 m_c v y_xt + (m_c v^2 - T) y_xx = 0.

Try a bend y = exp(i (k x - w t)): M w^2 - 2 m_c v k w + (m_c v^2 - T) k^2 = 0, so

    w = k [ m_c v +- sqrt( M T - m_c m_k v^2 ) ] / M.

If M T >= m_c m_k v^2 both values are real and the bend travels without growing. If not, one value has a positive imaginary part and the bend grows at the rate

    rate = k sqrt( m_c m_k v^2 - M T ) / M        (k = 2 pi / wavelength).

The condition to keep the shape is therefore T >= mu v^2 with mu = m_c m_k / (m_c + m_k) = 10,754 kg/m. At 8,847 m/s that is 841.7 GN. The book's tension is 683.0 GN.

**The same condition in the book's own terms.** Seen by an observer who moves along at U = m_c v / M (7,928 m/s relative to the casing), the equation above becomes M y_tt = (T - mu v^2) y_xx: the pair behaves as one string of mass M and tension T - mu v^2. On the ring the tension is fixed by the balance of the hoop, T = m_c v_c^2 + m_k v_k^2 - M g R (speeds in space, gravity g at radius R). Split the kinetic terms into the motion of the pair's mean (the momentum velocity v_mom = (m_c v_c - m_k v_k) / M, the two bodies running opposite ways) and the motion relative to it: m_c v_c^2 + m_k v_k^2 = M v_mom^2 + mu v^2. Hence

    T - mu v^2 = M (v_mom^2 - g R) = M (v_mom^2 - v_orbit^2).

The pair with an exactly held gap keeps its shape if and only if its momentum velocity is at least the orbital velocity. The book's figures: v_mom = 7,412.2 m/s, v_orbit = 7,504.3 m/s, so T - mu v^2 = -159 GN. The cable alone is far above orbital velocity (8,331 m/s) and holds its shape. The pair locked together moves as one body at 7,412 m/s, which is below orbital velocity, and a body below orbital velocity falls.

With a truss of bending stiffness EI in the casing, the casing's equation gains -EI y'''' and the condition becomes T + EI k^2 >= mu v^2. The truss alone therefore steadies only the bends with EI k^2 >= 159 GN: shorter than 22 m for EI = 2e12 N m^2, and 4e15 N m^2 would be needed at 1 km.

The figures that would meet the condition exactly, with nothing else changed: a cable speed of 8,434 m/s (tension 862 GN, 15.8 GPa in the present cable), or a casing of 10,673 kg/m at the present cable speed, or the design point with the momentum velocity equal to the circular velocity (the October 2026 design point in the README: 125,691 kg/m, 8,270 m/s, 845.6 GN, 67.65 m^2).

## D4. The pair with a spring bearing (Part A, step 3, and Part B)

With f = kb (y_c - y_k) + cb d/dt (y_c - y_k) and a bend exp(i (k x - w t)), write A = m_c (w - v k)^2 - T k^2, B = m_k w^2, K = kb - i w cb. The two equations give A Y_c = K (Y_c - Y_k) and -B Y_k = K (Y_c - Y_k), so

    K (A + B) = A B,

a polynomial of degree four in w for each k. Its roots are found numerically (`pair_roots` in the tool) and their largest imaginary part is the growth rate that the tables set beside the simulation. For K very large it gives D3. For a bearing law of the more general kind f = b y_c - a y_k the same steps give a A + b B = A B; this is the equation that was used to look for a law that holds (Part D.4), before the law was tried in the particle models.

## D5. Masses in orbit (Part B, step 1)

For one mass under GM / r^2 the energy for each kilogram, v^2/2 - GM/r, is constant, and for a closed orbit it equals -GM / (2a), a the half of the orbit's long axis. So 1/a = 2/r - v^2/GM. Kepler's third law (from the same equation of motion): period = 2 pi sqrt(a^3 / GM). On the circle at 700 km: 5,926.38 s.

## D6. A stiff hoop at rest around the Earth (Part B, step 1)

A hoop of radius R whose center is a distance d from the Earth's center, in its own plane. A piece at angle phi is at distance s with s^2 = R^2 + d^2 + 2 R d cos(phi). Its potential energy is -GM dm / s. Expand 1/s to second order in d/R and average over phi: the first-order term averages to zero, and the mean of 1/s is (1/R)(1 + d^2 / (4 R^2)). The hoop's energy is -(GM m / R)(1 + d^2 / 4R^2), which falls as d grows: the force on the hoop is GM m d / (2 R^3), away from the center. So d'' = (g / 2R) d and d grows as cosh(t sqrt(g / 2R)). At 700 km the rate is 7.497e-4 /s, an e-fold in 1,334 s.

## D7. The cable alone as a spinning hoop: its breathing (Part B, step 1)

All pieces move in and out together, radius r(t). Each piece keeps its angular momentum, so its speed along the hoop is v R / r. Its outward acceleration is r'' = (v R / r)^2 / r - GM / r^2 - (tension) / (m r), the tension being EA (2 pi r - L0) / L0 with L0 the unstretched length. Take small changes about r = R: the first term gives -3 v^2 / R^2, gravity +2 g / R, and the tension -(EA (1 + strain) / (m R^2)) and a term that cancels against the balance at R. So

    omega^2 = 3 v^2 / R^2 - 2 g / R + EA (1 + strain) / (m R^2),

a period of 2,304.4 s for the cable alone at the book's speed.

## D8. The statics of a pattern of pull near a load (Part D, step 1)

Cable: from D2 with the bearing's push f(x) on the cable in place of q, y_c'' = -f / (m_c v^2 - T). Integrate once: the total turn is the total push divided by m_c v^2 - T, whatever the pattern. Integrate twice: far past the pattern the path is the straight line through the pattern's center of push.

Casing: it is held up by the bearing alone. In a steady state the sum of the forces on it is zero, so the total push equals the load, and the sum of the turning moments is zero, so the center of the push is the center of the load. Between the load w(x) and the push f(x) the truss carries the difference as a beam, EI y'''' = f - w, with the bending moment the second integral of f - w.

So no pattern of the six tracks can change the turn or move it. A pattern can only reshape the path inside its own length, at the cost of bending moment in the truss.

## D9. The following law (Part D, step 4)

The law is f = (K + C d/dt) e with e = S[y_c] - gam y_k - tau S[(d/dt + u d/dx) y_k], S a smoothing over a length lf. For a bend exp(i (k x - w t)) the smoothing multiplies by H = exp(-(k lf)^2 / 2), and with D4's notation

    b = (K - i w C) H,     a = (K - i w C) gam - i K tau H (w - u k),     a A + b B = A B.

For a very stiff hold and long bends (H = 1) this is (gam - i tau (w - u k)) A + B = 0. Without tau it is D3 with the cable's mass and tension multiplied by gam, so the pair keeps its shape if gam >= m_k (m_c v^2 - T) / (m_c T) = 1.259: the casing may copy at most 79% of the cable's sideways movement. The tau term then adds a damping of tau m_k w^2 / (2 gam (gam m_c + m_k)) to both travelling bends, when u is chosen as gam m_c v / (gam m_c + m_k). The roots of the full equation were scanned from 20 m to 44,000 km before the law was put into the particle models; the particle runs are the test.
