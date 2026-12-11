# Round 34: the formulas used for checks and for choosing settings, derived (2026-12-11)

Companion to `round34_launch_and_pauls_tools_2026-12.md`. It continues `round32_derivations_2026-12.md` (D1 to D9) and `round33_derivations_2026-12.md` (R1 to R11) and uses the same symbols. Every formula is derived here from Newton's second law, Hooke's law, and the conservation of momentum and angular momentum. Nothing is taken from the launch loop literature or from rounds 26 to 31. The particle simulations do not use these formulas for their motion. The simulated controllers use S2 and S3 (the planned movement as their reference), which is what a real controller would do with a model of the ring, and the particle runs then test the result.

Symbols: m_c = 103,569 kg/m (cable with hardware), m_k = 12,000 kg/m (casing), M = m_c + m_k, R = 7,078,137 m, C = 2 pi R = 44,473 km, v_c = 8,330.8 m/s (cable in space, westward), v_k = 516.1 m/s (casing in space, eastward), v = v_c + v_k = 8,847 m/s (cable past the casing), T = 683 GN, EA = 500 GPa x 54.64 m^2, g = 7.956 m/s^2, W_c = v_c / R, W_k = v_k / R. The sled runs eastward at V over the casing, so it passes the cable at U = V + v. For the lines: E = 500 GPa, rho = 1,700 kg/m^3, L = 700 km, working stress 12.5 GPa (Chapter 11).

## S1. A push that travels along the ring

**The push.** A sled of mass m at speed V over the casing moves at V + v_k in space. To stay on its circle it needs the inward force m (V + v_k)^2 / R, and gravity gives it m g. The rest comes from the casing. So the sled's push on the casing along the radius, counted outward, is

    F = m ((V + v_k)^2 / R - g).

It is negative (weight) below V = 6,988 m/s and positive (a pull outward) above. For Chapter 10's heavy launch (10,250 t) it is -81.2 MN at rest and +1,267 MN at 30 km/s. When the spacecraft is let go the mass falls to the sled's 5,250 t and the pull to 649 MN.

**The launch in time.** Chapter 10: the motor's 83.3 MN until the power reaches 416 GW, which is at V_1 = 416 GW / 83.3 MN = 4,994 m/s after 615 s, then 416 GW. At constant power P, m V dV/dt = P, so V^2 = V_1^2 + 2 P (t - t_1) / m: 30 km/s after 11,395 s (189.9 min), and the distance is the sum of V dt = V_1^2 / 2a + m (V^3 - V_1^3) / 3P = 222,266 km (5.00 laps). Both are the book's figures. The braking of the empty sled is the same with the sign of P turned and m = 5,250 t: 5,522 s at 416 GW down to 4,994 m/s, then 315 s at 83.3 MN, 5,837 s in all.

**The impulse.** The sum of F dt over the launch is 6.63e12 N s outward, and over the braking 1.74e12 N s more (the empty sled still pulls with 649 MN when the braking starts). Round 33's 7.0e12 N s took 416 GW from the start and left the braking out.

**The corner.** Let a push F (N, outward) travel at V over the casing while the cable runs the other way at v, with the gap held so that casing and cable move together along the radius. Take a short stretch near the push, where the ring is nearly straight, and let y(x, t) be the outward movement, x along the casing eastward. A piece of casing stays at its x, so its acceleration is d2y/dt2. A piece of cable moves at -v, so its acceleration is (d/dt - v d/dx)^2 y. The cable's tension pulls with T d2y/dx2. Newton's law for a meter of the pair:

    m_c (d/dt - v d/dx)^2 y + m_k d2y/dt2 = T d2y/dx2 + F delta(x - V t).

Look for the shape that travels with the push, y = Y(x - V t). Then d/dt = -V d/dx and

    (m_c (V + v)^2 + m_k V^2 - T) Y'' = F delta.

So the path has a corner at the push of

    q = F / (m_c U^2 + m_k V^2 - T),        U = V + v.

With V = 0 this is D2's corner under a standing load, F / (m_c v^2 - T). Every wave of the pair runs with the cable, westward (R1), and the sled runs eastward, so nothing is ahead of the sled: Y = 0 ahead and Y = q x (distance behind) behind. Behind the sled each piece of casing moves outward at q V and each piece of cable at q U. Numbers at the end of the heavy launch: m_c U^2 = 1.563e14 N, m_k V^2 = 1.08e13 N, q = 7.61 microradians, casing 0.23 m/s, cable 0.30 m/s. This is the "0.31 m/s that does not come back" of round 33's straight stretch. On the closed ring it does not go on for ever: S2.

**The impulse for each meter of track** is F / V whatever the sled's length (R6): 42,230 N s at the end of the heavy launch. Check with the corner: the casing takes m_k q V and the cable passes at U / V meters for each meter of track and takes m_c q U each, together q (m_c U^2 + m_k V^2) / V = (F + q T) / V. The casing's own share is m_k V^2 / (m_c U^2 + m_k V^2) = 6.5% at 30 km/s.

**A pull spread over a zone.** If lines pull the casing down with F / Z for each meter over a length Z centered on the sled, then Y'' = -(F / Z) / D inside the zone and jumps by F / D at the sled, with D = m_c U^2 + m_k V^2 - T. The solution that is zero and flat outside the zone is Y = -(F / 2 Z D) (Z/2 - |x|)^2: a dip of

    F Z / (8 D)

at the sled, and nothing left behind. At the end of the heavy launch: 0.095 m for 100 km, 0.38 m for 400 km, 0.95 m for 1,000 km. (The book session's hand figure wrote M U^2 for D, which is 5% larger.)

## S2. The planned movement of the ring

**The equations with the gap held.** R1 gives four equations for each shape n: the cable's radial and along-the-ring movement, and the casing's. Add the two radial equations with X_c = X_k = X. The bearing's force acts on both with opposite signs and drops out. What is left is three equations of second order for X (radial, both bodies), Y_c (cable along the ring) and Y_k (casing along the ring), with the sled's push f_n(t) on the right of the first. `round34_launch.py` (`reduced_matrix`) builds them from the same rows as round 33's matrix. Check: with all rates zero they give the standing shapes of R3 to seven figures.

**The push in shapes.** A push F at the angle a along the casing is F / (2 pi R) for n = 0 and (F / pi R) exp(i n a) for every n from 1 up. A sled that moves makes a(t) run, so shape n is pushed at the frequency n V / R.

**What each shape can do by itself.** For each n the three equations have six motions (log of the first test, and Part E):

- Two belong to the pair moving along the radius. They travel westward with the cable at about 7,928 m/s over the casing. One dies and one grows, at the same rate: 1.0 per 1,000 s at one wave, 2.7 at 12, 17 at 100. The growing one is round 32's finding (the momentum velocity is below the orbital velocity). The lines and the following law are there to hold it.
- Two are waves of stretch in the cable. Along the cable they run at 16,444 m/s (R7), so over the casing they run at 16,444 + 8,847 = 25,290 m/s westward and 16,444 - 8,847 = 7,597 m/s eastward. They hardly die (time constants of a day to years). The eastward one is the "motion at n x 1.0733e-3 rad/s that I have not identified" of round 33's R1: 7,597 m/s / R = 1.0733e-3 rad/s. It moves the casing along the radius by millimeters to two centimeters only.
- Two are the casing sliding along the ring against the LIMs' hold. They die in about 6 minutes.

**The answer that stays bounded.** A linear system with a growing motion has many answers to the same push. They differ by any amount of the growing motion. Only one of them stays bounded for all time. It is found by splitting the answer along the six motions (the eigenvectors of the matrix). For each motion with rate s (growth if the real part is positive) the size q obeys dq/dt = s q + b f_n(t). For a motion that dies, q is worked out forward in time from the standing value before the launch. For the motion that grows, q is worked out backward in time from the standing value after the sled has stopped: q(t) = -(the sum over later times t' of exp(s (t - t')) b f_n(t') dt'). This needs the push to be known ahead, which it is for a launch. The ring is then asked to follow this bounded answer, and the lines only have to hold it there.

The bounded answer anticipates. Before a sudden change of the push (the release) the growing motion is already being moved toward the value it has to have afterward. With the release at t_r, the growing motion's size just before it is the value that fits the empty sled, not the loaded one. So in the last minutes before the release the planned shape differs from the shape that simply travels with the sled, by several meters in the long shapes. This is the same thing as moving the hand under a balanced stick before the stick is pushed.

**The mean radius (n = 0)** has no growing motion. It is worked out forward. The cable keeps its angular momentum, so its speed changes as the radius changes. The two along-the-ring equations add up to: m_c dY_c/dt + m_k dY_k/dt + 2 (m_c W_c - m_k W_k) X stays constant. At rest the casing does not slide (the LIMs hold it), so the cable's drift is -2 (W_c - m_k W_k / m_c) X. Put into the radial equation this gives the standing answer to an even push of 1 N/m: 1.3786 m. Round 33's R3 gave 1 / 0.729 = 1.3708 m. The difference of 0.56% is the term 4 W_c W_k m_k: when the ring grows, the casing needs angular momentum to keep up with the Earth, the LIMs give it from the cable, and the cable slows a little more. Round 33's 30-day run confirms the new figure: with the lines' weak spring pulling toward round 33's figure the mean radius stood at -1.2225 m under one spacecraft, and (0.729 x 1.2268 + 1 x 1.220) / 1.729 = 1.2229 m.

**Check of the whole plan.** For a push that travels at a fixed speed, once everything that dies has died, shape n is (i n V / R - A_n)^-1 b F / (pi R), with A_n the matrix of the three equations. The plan of the launch agrees with this at the times when the sled's speed changes slowly (log of the first test: 16.62 against 16.55 m for one wave and 3.627 against 3.628 m for two at 21.5 km/s). The particle ring follows the plan to four figures (Part A).

## S3. What the controllers are given

From the plan the controllers get three things for each place on the casing and each moment.

1. **The reference shape** X(place, t), and its rate. The following law of round 32 holds the casing to this shape as round 33's law held it to the standing shape. The law's rate terms are counted from the reference's own rate. Without that, the law reads the planned movement as an error.
2. **The commanded support.** The casing's radial equation (R1) is m_k (X'' - W_k^2 X + 2 W_k dY_k/dt - 2 g X / R) = (bearing's change of force) + (outside forces). So for the casing to move as planned under the sled's push P(place, t) the bearing has to give m_k X'' - m_k (W_k^2 + 2 g / R) X - P for each meter. The last term is Section 7.7's rule: the tracks pass the sled's push to the cable. The first is the casing's own share of the kick (6.5% at 30 km/s). The term with dY_k/dt is left out (below 0.1 N/m).
3. **The lines' reference.** The lines pull with a weak spring and the riding brake on the departure of the shape from the plan, for the shapes of 1 to 20 waves. When the ring is on its plan they pull nothing. For the mean radius the brake acts on the casing's own rate, with c_0 = 30 N s/m^2 (ASSUMED, swept 10 to 300 by formula; 100 in the last run of Part F, see S4), and the plan is worked out with that brake in it. Without a brake on the mean radius the ring would go on breathing after every release.

## S4. The mean radius under a launch

The standing answer of S2, 1.3786 m for each N/m, times the sled's pull spread around the ring: 1,267 MN / C = 28.5 N/m gives +39.3 m at the release. The cable's tension changes by its stretch, EA (1 + strain) / R = 3.956 MN for each meter of radius: +155 MN, 0.023% of 683 GN, 2.8 MPa.

The ring breathes about this answer with the period 2 pi sqrt(M x 1.3786 m^2/N) = 2,508 s (42 min). A launch changes its pull over hours, so the ring follows it closely. The release takes 618 MN off at once, 13.9 N/m. The mean radius then swings about its new answer (20 m lower) with 19 m to either side, and the swing dies with the lines' brake on it: time constant 2 M / c_0 = 2.1 hours for 30 N s/m^2.

**The brake has to be stronger than the lines are late.** The lines also pull on the mean radius with their weak spring, -k (X - reference), k = 1 N/m^2. If that pull arrives late by d (40.8 s for spools on the ground), it is -k X(t - d), which for a slow swing is -k X + k d dX/dt. The second part pushes with the swing: it is a brake of the wrong sign, of size k d = 41 N s/m^2. So the brake on the mean radius has to be more than k d, or the swing grows. With c_0 = 30 N s/m^2 and late lines the net is -11 N s/m^2 and the swing grows with a time constant of 2 M / 11 = 5.9 hours. The first day run of Part F shows that growth (0.14 m after the first launch, 1.9 m after the seventh), and the second, with round 33's 100 N s/m^2, does not have it.

## S5. A line with a reel at each end

R4: a line carries a wave of stretch at c = sqrt(E / rho) = 17,150 m/s, and in a wave that travels one way the force is Z times the speed of the line's material, Z = A sqrt(E rho). In stress: sqrt(E rho) = 2.915e7 Pa for each m/s. So 1 GPa goes with 34.3 m/s and 12.5 GPa with 429 m/s.

Write the movement of the line's material as a wave going up, g(t - z / c), plus a wave going down, h(t + z / c), both as speeds, upward positive. The tension change is Z (h - g): where the material moves up into an upper part that has not yet moved, the line is squeezed, and the other way round.

*The top* is on the casing with a reel that takes line in at u_m, so g + h = u_m there (the casing's own speed is left out here). The tension change at the top is Z (h - g) = Z (u_m - 2 g).

- A reel at the top, nothing yet from the ground (g = 0): the pull at the top rises at once by Z u_m. No wait.
- The top fixed (u_m = 0) and a wave g sent up from the ground: the pull at the top changes by -2 Z g. The wave doubles where it turns back.

*The ground end* at speed u_g: g + h = u_g there, with h the wave that arrives from the top, 40.8 s after it left.

- Fixed (u_g = 0): g = -h. The whole wave goes back up. The line rings with the period 4 L / c = 163 s, and in the long run it is a spring E A / L.
- Giving way at the wave's own speed (u_g = h, so g = 0): nothing goes back up. The ground takes the force Z h while the wave lasts. This end is a brake of strength Z about the standing pull. It cannot hold a steady extra pull: a steady extra pull F makes it give line at F / Z for ever.
- A reel on the ground run ahead of time: it takes line in at w for a time, which sends up g = -w. After 40.8 s the pull at the fixed top rises by 2 Z w. The wave comes back to the ground after 81.6 s, and the reel pays the same line out again to take it up. So the same pull at the casing takes half the reel speed of a reel at the top, a quarter of the power (the wave's power is Z w^2), and no hardware at the top. It has to be planned 40.8 s ahead, which a launch allows.

*The impulse.* The line's own momentum is the same before and after, so the ground gets exactly the impulse the casing gave, later. With a reel at the top and a ground end that gives way, the impulse is Z times the length the top took in, and the ground has it 40.8 s later. The line ends shifted upward by that length.

`LineChain` in the tool is a line of 1,400 masses and springs under Newton's law. It gives these figures (log `partC1_what_a_line_can_do.txt`): 0.177 MN at once for 34.3 m/s on a 15 mm line, 0.354 MN every 81.6 s with the ground fixed, the whole impulse at the ground 40.8 s late with the brake, and the doubled pull from the ground reel.

## S6. The force spreader cable as the reel, as a mass, and the lines as springs

A hanger of length h is a spring E A / h with a travel time h / c of 6 to 58 ms for 100 to 1,000 m. For any pull that lasts a tenth of a second or more it is a plain spring. Its actuator moves (stress change) / E x h: 0.6 m for 1 GPa on 300 m.

The hanger pulls the casing down and the force spreader cable up with the same force. Let the anchor lines that end on a meter of the force spreader cable have the cross-section a (m^2 for each meter of ring). Their wave resistance is a sqrt(E rho). The force spreader cable has only 4 kg on a meter, so within a fraction of a second it moves up at

    u = (pull for each meter) / (a sqrt(E rho)) = (stress swing in the lines) / sqrt(E rho),

the speed of a reel at the top of the lines. The force spreader cable is that reel. While the pull lasts it rises by u times the time. Summed over a pass: rise = (impulse for each meter) / (a sqrt(E rho)). In line mass for each meter of ring, mu = rho a L, the wave resistance is mu c / L = 0.0245 N s/m^2 for each kg/m.

*A mass in the force spreader cable* of m_f for each meter, with no lines: an impulse I throws it up at I / m_f. Gravity (7.92 m/s^2 on the casing's side of the hangers) stops it after a rise of I^2 / (2 g m_f^2) and brings it back after 2 I / (g m_f). When it is back the hangers carry its weight again and have to stop it: the casing gets the impulse I after all. Over the whole flight the hangers' pull adds up to the weight times the time, as if the mass had never moved.

*The lines as springs.* A pull that lasts longer than 81.6 s is carried by the stretch of the lines. For a pull f for each meter and a stress swing s, the lines are mu = rho L f / s for each meter and their top moves, or their reels take in, (s / E) L: 17.5 km for 12.5 GPa.

## S7. The mass of the lines

An even line that is swung through the stress s carries s A, so for each newton it weighs rho L / s: 0.0952 kg for 12.5 GPa, 0.595 kg for 2 GPa, 1.19 kg for 1 GPa. This is the hand figures' way of counting, and the tables use it.

A real line also carries itself. An even line from the ring to the ground has 10.5 GPa at its top from its own weight (Equation 11.1 of the book), which leaves 2 GPa of the 12.5 GPa for a swing. The book's tapered trolley line weighs 148 t and holds 0.98 MN at its lower end, 0.151 kg for each newton. I have not worked out the best taper for a line that has to carry a fast swing. A wave that runs down a line that gets thinner grows in stress, so the taper that is best for a standing load is not the best for a wave. The figures of the "12.5 GPa" columns are therefore a lower bound, and I take the real line as about twice that. This factor of two is an estimate, not a derivation.

## S8. The LIMs slow the cable

A meter of cable at speed v_c on the circle of radius R needs the inward force m_c v_c^2 / R. If the cable runs slower by dv it needs 2 m_c v_c dv / R less, and that much less is carried by the tension and so by the ring's radius. To take off the sled's pull spread around the ring, F / C for each meter:

    dv = F R / (2 m_c v_c C) = 9.223e-11 m/s for each newton.

For 1,267 MN: 0.1169 m/s. The thrust on the cable is its mass times the rate, (m_c C) d(dv)/dt = (R / 2 v_c) dF/dt. At constant power dF/dt = 2 m (V + v_k) (dV/dt) / R = 2 P (V + v_k) / (R V), close to 2 P / R = 117.5 kN/s whatever the sled's mass. So the thrust is close to P / v_c = 49.9 MN through the launch. The cable's tension falls by 2 m_c v_c dv = F R / C = 202 MN at the end.

The casing's share of the LIMs' push has to go to the ground along the ring, down the reaction lines.

## S9. The ring model's masses and a push that moves over them

The ring model's cable and casing are chains of masses 62 km apart. Two things follow for a push that moves, and neither belongs to the real ring.

*The chain cannot carry a short push.* A chain cannot carry a wave shorter than two of its masses, and its waves of a few masses' length travel slower than the real cable's. A push that sits at one point of the casing and moves along it shakes these short waves, and they stay behind the sled as a ripple from mass to mass: up to 200 mm in the first test with a point push at 3 km/s.

*The sled crosses the casing's masses in step.* The casing takes the push at its masses only. A smooth push with the wavenumber k that moves at V, sampled at masses d apart, also acts as a push with the wavenumber k - 2 pi / d at the same frequency k V. That copy travels westward at V k / (2 pi / d - k). The cable's own short waves travel westward over the casing at v - c to v + c, 6,280 to 11,400 m/s. So at 30 km/s the copy keeps step with the cable's waves for k / (2 pi / d - k) = 0.21 to 0.38, which is waves of 3.6 to 5.8 masses (shapes of 125 to 200 waves around the ring), and it pumps them. The run of Part A with the push spread over 93 km shows exactly these: a ripple in the gap of shapes 156 to 210, growing from 15 km/s up to 140 mm at 30 km/s, in the cable only, with the casing on its plan to 5 mm. The real casing is not a row of masses 62 km apart, so this is the model's own figure. (A real track does have a period, the 25 m of a compensation coil and the 500 m of a LIM site. Whether a sled that crosses those in step with a wave in the cable matters is a question for the fine model, and it was not looked at.)

*The cure in the model* is to spread the push along the ring so that it has little content at those wavelengths. A bell curve of standard width s has the share exp(-(k s)^2 / 2) at wavenumber k. For shapes of 150 waves that is 0.14 at s = 93 km and 0.0005 at s = 185 km. The test with a pull of 1.1 GN at 28 km/s gives a gap error away from the sled of 30 to 55 mm at 93 km and 2 to 4 mm at 185 km. For the second figure the pulls of the line stations are spread the same way, because a station's pull at one casing mass shakes the chain as a point push does. With four times as many masses (15 km apart) and the same 185 km the figures fall further: 0.44 mm through the heavy launch and 4.6 mm at the release, against 2.6 and 29 mm at 62 km (Part A item 4). All ring runs of this round therefore spread the sled's push, the standing loads and the line stations' pulls as bell curves of 185 km standard width. This does not change any impulse, the mean radius, or any shape longer than about 1,200 km. What happens within a few hundred kilometers of the sled is the fine model's business (20 m masses), and the ring model's "gap near the sled" is not a figure for the ring.
