# Round 33: the formulas used for checks and for choosing settings, derived (2026-12-09)

Companion to `round33_factory_open_points_2026-12.md`. It continues `round32_derivations_2026-12.md` (D1 to D9) and uses the same symbols. Every formula is derived here from Newton's second law, Hooke's law for the cable's stretch, and the conservation of angular momentum. Nothing is taken from the launch loop literature or from rounds 26 to 31. The particle simulations do not use these formulas for their motion. Two of them are used by the simulated controllers (the standing shape of R3 as the reference, and the standing stiffness of R3 for the sign of the lines' trim), which is what a real controller would do with a model of the ring; the particle runs then test the result.

Symbols: m_c = 103,569 kg/m (cable with hardware), m_k = 12,000 kg/m (casing), M = m_c + m_k, R = 7,078,137 m, v_c = 8,330.8 m/s (cable in space, retrograde), v_k = 516.1 m/s (casing in space, with the Earth), v = v_c + v_k = 8,847 m/s, T = tension, EA = 500 GPa x 54.64 m^2, g = GM / R^2 = 7.956 m/s^2, w = m_k (g - v_k^2 / R) = 95.0 kN/m (the casing's weight on the bearing).

## R1. The ring's small motions, one shape at a time

**The cable.** Follow one piece of cable. Let a be its angle on the undisturbed ring at time zero, so that undisturbed it sits at radius R and angle a + W_c t, with W_c = v_c / R. Disturbed, it sits at radius R + x(a, t) and angle a + W_c t + y(a, t) / R. So x is its movement along the radius and y its movement along the ring, both in meters. A prime means d/da.

Newton's second law in polar coordinates, for a mass m: m (r'' - r (angle rate)^2) = force along the radius, and m (r angle'' + 2 r' angle') = force along the ring. To first order in x and y the left sides are

    along the radius:  x'' - W_c^2 x - 2 W_c dy/dt - R W_c^2
    along the ring:    y'' + 2 W_c dx/dt

(here the two dots are time derivatives following the piece). Gravity along the radius is -GM / r^2 = -g + 2 g x / R.

The tension. The piece between a and a + da has the length sqrt(x'^2 + (R + x)^2 (1 + y'/R)^2) da = (R + x + y') da to first order. Its unstretched length is R_0 da. So the tension is T = T_0 + EA_1 (x + y') / R, with EA_1 = EA R / R_0 = EA (1 + strain). The unit vector along the cable is (x'/R) along the radius and 1 along the ring. The net force on the piece is d/da of (tension x that unit vector), and the unit vectors turn with the angle (the radial one turns into the one along the ring at the rate 1 + y'/R, the other into minus the radial one). To first order, for each unit of a:

    along the radius:  -T_0 - EA_1 (x + y') / R + T_0 (x'' - y') / R
    along the ring:    EA_1 (x' + y'') / R + T_0 x' / R.

The terms of order zero give the hoop's balance, m_c R (W_c^2 R - g) = T_0 + w R, which is the tension the simulation finds (682.93 GN).

The bearing pushes the cable inward with the casing's weight w for each meter of casing, and with the change f of the law's force. Where the cable is stretched along the ring (y' > 0) there is less cable under each meter of casing, and where the casing is bunched (y_k' < 0) there is more casing over it, so each unit of a also feels -w (y' - y_k'). The bearing's force stands square to the cable's surface, so where the cable's surface slopes (x' not zero) the casing's weight has a part along the ring: + w x' / R x R on the cable and the opposite on the casing.

**The casing** goes the other way round at W_k = v_k / R, has no tension and no stiffness along itself (sliding joints), and feels the bearing's force, the lines' force f_L (along the radius) and the LIMs' force f_M (along the ring, equal and opposite on the cable):

    along the radius:  m_k (x_k'' - W_k^2 x_k + 2 W_k dy_k/dt - 2 g x_k / R) = f + f_L
    along the ring:    m_k (y_k'' - 2 W_k dx_k/dt) = -w x' / R - f_M.

**One shape.** Seen from the casing, a shape with n waves is the real part of X exp(i n p), p the angle along the cable's travel. The cable passes the casing at W_r = v / R, so "following a piece of cable" is d/dt + i n W_r acting on X. This gives, for each n, four linear equations of second order for (X_c, Y_c, X_k, Y_k), plus one equation of first order for each state of a controller (a reference that moves slowly, a delay). `round33_modes.py` writes them as a matrix and takes its eigenvalues: the real part of each is a rate of growth, the imaginary part a rate of turning.

**Checks.** (1) Cable alone, n = 0: the two equations give w^2 = 3 W_c^2 - 2 g / R + EA_1 / (m_c R^2), which is D7; period 2,304.43 s. (2) Round 32's table of simulated growth rates, tool by tool: the formula gives 1.05, 1.47, 1.61, 1.65, 1.60, 1.44, 1.11, 0.29 per 1,000 s for the following law alone at 1, 2, 3, 4, 6, 8, 10, 12 waves, and the particle runs of round 32 gave 1.04, 1.47, 1.61, 1.65, 1.60, 1.44, 1.11, 0.30. With the lines and a brake fixed to the ground: 1.18, 1.52, 1.79, 2.00, 2.27, 2.36, 2.30, 1.89, 1.37 at 6 to 40 waves against 1.18, 1.52, 1.79, 1.99, 2.26, 2.35, 2.29, 1.87, 1.35. (3) The standing shapes of round 32's loaded ring: off-center 0.979 m, oval 1.288 m, shape 3 2.578 m, shape 6 0.501 m from the formula against 0.98, 1.29, 2.58, 0.50 m simulated.

**The room for the lines' figures.** The same eigenvalues, taken for a row of springs, brakes and reference times of the lines, give the room in which every shape dies (report, Part C item 5). For each shape the reference follows with the gain g_n of R3. The lines' delay is in the matrix as a chain of all-pass sections, and the shift of the measured shape as a turn of the command by n x 7,928 m/s x delay / R. The particle ring was then run for 2 days at six of these settings, and it shows the same slow growths at the same rates: +0.008, +0.003 and +0.005 per 1,000 s for the shape of one wave with the brake halved, the spring doubled and the reference following over 3 hours, against the same three figures from the formula (log `partC6_lines_figures_with_delay.txt`). Every shape also has one motion at n x 1.0733e-3 rad/s that the lines hardly touch. Over the settings tried its rate is between -9e-6 and +2e-7 per second. In the arrangement it is between -4e-7 and -1e-8 per second for the shapes of 1 to 20 waves, so there it dies, with a time constant of a month to three years. It is left out of the search for the room. I have not identified this motion.

## R2. The hoop's balance, the cable's stretch, and the ring topped up from the ground

Take one radian of the ring. It holds the cable mass u_c and the casing mass u_k (these do not change when the ring grows). At radius r, with the cable at speed v_c and the casing at v_k, the outward and inward forces on the radian balance:

    (u_c v_c^2 + u_k v_k^2) / r - (u_c + u_k) GM / r^2 = T.

The cable is slack at the radius r_0 at which it was built, and its tension follows its stretch: T = EA (r / r_0 - 1). So tension and radius are tied: the ring cannot stand at 700 km with any other stress than 12.5 GPa if the cable was built for 2.5% of stretch there.

The angular momentum of the radian, counted positive in the cable's direction, is L = r (u_c v_c - u_k v_k).

*Built slack and spun up on its own momentum.* On the build orbit both bodies move at the circular speed, so L = (u_c + u_k) sqrt(GM r_0), and nothing changes L while only the LIMs push. The LIMs slow the casing and speed the cable. At any casing speed, the balance and L give r and v_c. The moment of attaching is when v_k equals the ground's speed at that radius, v_k = W_E r.

*Topped up.* From then on the lines hold the casing at v_k = W_E r, and the LIMs push the cable. The push on the casing goes down the reaction lines to the ground. For each radius r the stretch gives T, the balance gives v_c, and L follows. The angular momentum that has come from the ground is L(r) - L(built). The force along the ring that the lines carry is the rate of that, divided by r.

*The edge.* With the momentum velocity v_mom = (u_c v_c - u_k v_k) / (u_c + u_k), D3 says the locked pair keeps its shape if v_mom is at least the orbital velocity sqrt(GM / r). For a given cable the end of the topping up is the radius where that holds.

## R3. Where the ring stands under a standing push, and the sign of its stiffness

Set all time derivatives of R1 to zero, hold the gap (X_k = X_c), and push on the casing with 1 N/m as cos(n p). The four equations give the standing shape S_n (m for each N/m). For n = 1 and more, S_n is negative: the ring stands outward where it is pushed inward. This is the turn of D2 again. A cable faster than its own bend speed answers a push with its momentum, and around a closed ring the turned path comes back higher at the load. Numbers: S_1 = -5.43, S_2 = -1.58, S_3 = -0.72, S_4 = -0.41, S_6 = -0.18 m for each N/m. As a stiffness (1 / S_n): -0.184, -0.634, -1.38, -2.43, -5.43 N/m^2, close to -(0.150 n^2 + 0.034).

For n = 0 (the whole ring a little larger or smaller) the cable keeps its angular momentum, so its speed changes with the radius, and the result is the cable's breathing stiffness less a small part from the casing: 1 / S_0 = m_c w_b^2 - m_k (W_k^2 + 2 g / R) = +0.73 N/m^2, with w_b from R1 check (1). This one is positive: pushed inward everywhere, the ring gets smaller.

A point load W at one place is W / (2 pi R) for n = 0 and W / (pi R) cos(n p) for every n from 1 up. For the 5,000 t spacecraft (39.6 MN): 0.89 and 1.78 N/m. The standing shape with no lines is then: mean radius -1.2 m, off-center 9.7 m, oval 2.8 m, shape 3 1.3 m, shape 4 0.73 m, and so on as 11.6 m / n^2, all with their crest at the load.

**The corner at the load, and the casing's slide.** A row of shapes A cos(n p) / n^2 adds up to A (pi^2 / 6 - pi p / 2 + p^2 / 4) for p between 0 and 2 pi, whose slope jumps by pi A at p = 0. Along the ring that is a corner of pi A / R. For many waves the stiffness is c n^2 with c = 0.14997 N/m^2 (from the matrix), so A = W / (pi R c) and the corner is W / (c R^2) = 5.27 microradians for the spacecraft. The straight string of D2 gives W / (m v^2 - T) = 5.33 microradians, which is c = (m v^2 - T) / R^2 = 0.14817. The difference is the casing sliding along the ring. Where the cable's path is tilted by x' / R, the bearing's push on the casing (its weight w_k = 95.0 kN/m) has a part w_k x' / R along the ring. The LIMs' hold k_M (0.1 N/m for each meter and each meter of slide, ASSUMED in round 32) lets the casing slide by Y = w_k x' / (k_M R). A casing that has slid by Y is bunched up by -Y' / R, so its weight for each meter changes by w_k Y' / R = w_k^2 x'' / (k_M R^2). That is a stiffness of w_k^2 / (k_M R^2) = 0.0018 N/m^2 for each n^2, which is the difference. Check with the matrix: doubling the casing's mass makes the extra four times larger, and it is 627.5 m_k^2 against g_net^2 / k_M = 626.8.

**Lines whose reference finds the standing shape.** Let the ring's own stiffness for a shape be kappa (the 1 / S_n above), let the lines pull with -k (u - ref), and let u_eq be where the ring stands without lines. Standing balance: kappa (u - u_eq) = -k (u - ref), so u - ref = kappa (u_eq - ref) / (kappa + k). If the reference is moved by d(ref)/dt = g (u - ref) / t_l, then d(ref)/dt = g kappa / (kappa + k) x (u_eq - ref) / t_l, and the reference goes to u_eq (where the lines pull nothing) when g kappa / (kappa + k) is positive. With g = 1 + k / kappa that factor is exactly 1. For the shapes with kappa negative and smaller than k, g is negative: the reference has to be moved against the error, as one moves the hand under a balanced stick. The runs limit g to between -1 and 1.

**The brake has to ride on the departure from the reference.** The lines' brake pulls with -c (du/dt + u_r du/ds), the rate of the shape as seen by someone who rides along at u_r = 7,928 m/s. A shape that stands still on the casing has du/dt = 0, but du/ds is not zero, so a brake that works on the whole shape pulls on the standing shape for ever. For the off-center shape of one spacecraft (9.9 m) that is c u_r x 9.9 / R = 100 x 7,928 x 1.4e-6 = 1.1 N/m, and with the oval and the next shapes about 2 N/m near the load: 2 MN on a station that stands for 927 km of ring. The first runs of this round had exactly that (2.2 MN at each station after 60 hours, and not falling). The brake therefore works on u - ref. When the reference has found the standing shape, the brake and the spring of the lines both pull nothing. The growth rates of the shapes are the same with either brake (formula and SIM), because a growing shape is a departure from the reference in both.

## R4. The lines: how long a change of pull takes to climb, and what a winch at the top feels

A line is a string under tension that can also carry a wave of stretch. Take a piece of line of length dz, cross-section A, density rho, stiffness E. If s(z, t) is its movement along itself, the strain is ds/dz, the force E A ds/dz, and Newton's law for the piece is rho A d2s/dt2 = E A d2s/dz2. This is the wave equation with speed c = sqrt(E / rho). For the book's spun CNT yarn, E = 500 GPa and rho = 1,700 kg/m^3: c = 17,150 m/s. A change of pull made at the ground reaches the top of a 700 km line after 700 / 17.15 = 40.8 s.

A wave that moves along the line has force = Z x (speed of the line's material), with Z = A sqrt(E rho), because force = E A ds/dz and for a travelling wave ds/dz = (ds/dt) / c. So a winch at the top that reels in at speed u raises the pull at the top at once by Z u, without waiting for the ground: for a 15 mm line, A = 1.77e-4 m^2 and Z = 5,150 N s/m. After 81.6 s the wave has been to the ground and back, and in the long run the pull rises as (E A / L) x (length reeled in), E A / L = 126 N/m for the 15 mm line. A spool on the ground has no such first answer at the top: its wave has to climb first.

The reeling that a change of pull dF takes is therefore large, because the line is long and already stretched by 2.5% (17.5 km): slowly, dF x L / (E A), which is 7.9 km for 1 MN on a 15 mm line; quickly, a speed of dF / Z, 19 m/s for 0.1 MN made at once.

## R5. The gap that the following law leaves when its reference is flat

Past a load the cable's path is the straight line y_c = -q x (q the turn of D2, x the distance after the load). The law of D9 is at rest when its error is zero: S[y_c] = gam y_k + tau u S[dy_k/dx]. With y_k = a x + b this gives a = -q / gam and b = tau u q / gam^2, so the gap error is

    y_k - y_c = q x (1 - 1 / gam) + tau u q / gam^2.

The first part is the casing following only 1 / gam of the cable's standing shape: it grows with the distance, 1.78 mm for each kilometer for the spacecraft with gam = 1.5. The second part is the law's rate term seeing a standing slope as a passing one: 19.5 mm for tau = 1 s and u = 8,213 m/s. Neither depends on the smoothing length. Only the rounding of the corner at the load does (D9: about 0.4 q l_f). All three vanish when the reference of the law is the standing shape itself, because the law then sees no shape at all. That is the correction to round 32's reading of its own 62 to 145 mm, which it put down to the smoothing length; on the ring the first two parts are the larger ones.

## R6. A load that travels: the kick, the planned movement, the turn

A sled of mass m' for each meter, moving at v_s in space around the ring, needs the inward force m' v_s^2 / R to stay on its circle and gets m' g from gravity. The rest it takes from the casing: its push on the casing, toward the Earth, is m' (g - v_s^2 / R) for each meter. Below the orbital velocity it presses down, above it it pulls outward.

A piece of casing of length dx is under a load of length a moving at V for the time a / V. The impulse it gets is (F / a) dx (a / V) = F dx / V: for each meter, F / V, whatever the load's length. If nothing balances it, the casing is left moving at F / (V m_k).

*The planned movement* (Section 7.7 of the book). A pull F / Z spread over a zone of length Z that travels with the sled gives each meter the same impulse F / V, spread over the time Z / V. With the zone centered on the load, the casing first drifts for the time Z / 2V under the pull alone and is then kicked back. Its largest movement is half x (F / (Z m_k)) x (Z / 2V)^2 = F Z / (8 m_k V^2), and it ends where it started.

*The cable under a travelling push.* The cable sees the push pass at the speed U = V + v (the sled runs against the cable). Seen from the load, the cable streams through at U and D2 applies with U in place of v: the path is turned by F / (m_c U^2 - T), and each piece of cable leaves with the sideways speed F / (m_c U) (its share of the impulse, F / U for each meter of cable, divided by its mass).

*After the pass.* Every piece of cable that has been under the sled is left moving sideways at w = F_all / (m_c U), F_all the push of the whole sled. If the sled has run over a stretch of track of length s, the pieces that met it fill a length of cable L_c = s (1 + v / V), because the cable travels the other way meanwhile. A string that is given the sideways speed w over a length L_c answers with two waves that run out of that length at the bend speed c, one each way along the cable. Until the waves from its two ends have met, the middle of the length keeps moving at w, so it ends displaced by w L_c / (2 c). For the short stretch of the test runs (22 km of track at 30 km/s: L_c = 28.5 km, w = 0.31 m/s, c = 2,568 m/s) this is 1.7 m. The casing has to go with the cable through all of it.

*A whole launch.* The sled's push on the ring over a launch is the sum of m (g - v_s^2 / R) dt. Chapter 10 gives the launch: 10,250 t, 416 GW for most of the time, 190 minutes, five laps. At constant power P the speed over the casing obeys v^2 = 2 P t / m, which gives 30.4 km/s after 190 minutes, so the two figures of the book agree. Then the sum of v_s^2 dt is P t^2 / m plus the small part from the casing's own 516 m/s, together 5.5e12 m^2/s, and the push summed over the launch is m (g t - 5.5e12 / R) = 1.025e7 x (9.07e4 - 7.78e5) = -7.0e12 N s. The sign is outward. At the end of the launch the pull is 1.27e9 N, which is 32 times the weight of the standing spacecraft. Spread evenly around the ring, that last pull is 28 N/m, and the standing answer of R3 for an even push (1 / 0.73 m for each N/m) is a ring 39 m larger in radius. This is an estimate of size only. The pull is not even, it travels, and the ring's answer to it was not simulated in this round.

## R7. The speeds of the waves in the cable, and the time a push takes to cross it

- Sideways (a bend travelling along the cable): sqrt(T / m_c) = 2,568 m/s (D2).
- Stretch along the cable: from R1 with only y, m_c y'' = EA_1 d2y/ds2, speed sqrt(EA_1 / m_c) = 16,444 m/s for the cable with its hardware (the hardware adds mass and no stiffness), and sqrt(E / rho) = 17,150 m/s for the bare CNT, which is the book's figure.
- Through the cross-section: sqrt(E_across / rho), with E_across the stiffness of the cable across its fibers. The book gives no figure for it, so no speed is given here.

A push on one face of a cable of thickness h reaches the far face after h / c_across. Until then the far side has not moved, and the cable does not act as one piece. A model that moves each cross-section as one piece is good when h / c_across is short beside the time the push lasts on that piece of cable, a / U.

## R8. Heat from a swing of strain

A material with loss factor eta that is strained back and forth with amplitude e_a turns, in each full swing, the share 2 pi eta of the largest elastic energy of the swing into heat. For a meter of cable that energy is (1/2) EA e_a^2, so the heat of one full swing is pi eta EA e_a^2 for each meter. (This is the definition of the loss factor: energy lost in one cycle divided by 2 pi times the peak stored energy.) Only the part of the strain that swings counts. The 2.5% that the cable carries all the time stores energy and loses none.

The same loss damps a wave. A wave of stretch of frequency w (seen by the material) loses the share 2 pi eta of its energy in each cycle, so its amplitude dies at the rate eta w / 2.

## R9. News along the casing by bending

A beam of bending stiffness EI and mass m_k for each meter obeys m_k d2y/dt2 = -EI d4y/dx4 (the truss term of D3). A wave exp(i (k x - w t)) has w = k^2 sqrt(EI / m_k), so its crests move at k sqrt(EI / m_k) and its energy at twice that. Short waves are fast and long ones slow: the news of a load of length a (waves about 2a long) travels at about (2 pi / a) sqrt(EI / m_k).

## R10. Measuring a shape that travels, now and then

The shapes that the lines have to brake travel around the ring with the cable-and-casing pair, at close to the momentum velocity u = 7,928 m/s past the casing. Seen from the casing, a shape of n waves is A exp(i n (p + u t / R)), with an amplitude A that changes slowly. Its rate at a fixed place is i n (u / R) times itself, which is large: for 20 waves the shape turns through a full circle in 280 s.

The riding brake pulls with -c (du/dt + u du/ds), the rate of the shape as seen by someone riding with it. For a shape that only travels, the two terms cancel and the brake pulls nothing. It pulls only on the slow change of A, which is what has to be damped.

If the shape is measured every T seconds and the rate is taken as the difference of two measurements divided by T, the two terms no longer cancel. Two samples of a turning quantity that are an angle f = n u T / R apart give a rate that is too small by sin(f/2) / (f/2) and late by half the angle. For 20 waves and T = 30 s, f = 0.67 radian. The brake then pulls with a large force that is wrong in phase, and the shapes grow (SIM, Part C.3).

The cure costs nothing in hardware. Before the difference is taken, each measurement is turned back by the angle the shape has travelled since a fixed time, n u t / R. In that frame the quantity is A, which is slow, and the difference of two samples is a fair rate of A. Between measurements the last A is turned forward again by the same rule. The part of the shape that stands still on the casing (the standing shape under the loads, which is the lines' reference) is taken out before the turning and put back after it, because it does not travel.

## R11. The time step

The law of the bearing asks for a force K tau on each unit of rate of the following error. On the coarse ring that is 3e4 N/m^2 x 3 s = 9e4 N s/m^2 on a casing of 12,000 kg/m, a rate constant of 7.5 per second. A simulation that steps forward explicitly is stable only while the step times such a constant stays below about one, and the ring runs do blow up with steps of 0.12 s and more (they are steady at 0.10 s and give the same growth table at 0.04, 0.08 and 0.10 s). This is a limit of the arithmetic, not of the ring.
