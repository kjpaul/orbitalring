# Round 40: the formulas behind the report

For `docs/round40_sled_rail_options_2026-12.md`. Tool: `tools/round40_sled_rail_options.py`. Each formula has a number, X1 to X9, and the report names the one that a figure comes from. Round 37's formulas, V1 to V9, are in `docs/round37_derivations_2026-12.md` and are used as they stand.

Symbols used throughout:

- a is the outward acceleration that the sled feels at the release, (v + v_casing)^2 / R - g (round 37, V1). It is 123.6 m/s2 at 30 km/s over the casing.
- a_0 is the weight on a kilogram at rest on the casing, 7.918 m/s2.
- p is the pull of a magnet on each square meter of track at its requirement (from the field runs).
- mu is the mass of the magnets on each square meter of track.
- L is the length the spacecraft rests on, M its mass, u the sled's speed over the casing.

## X1. The sled that a bearing makes

Under the spacecraft a meter of track carries the craft's share M / L, the sled's own 355 kg, and the magnets. The 355 kg/m is the book's 525 kg/m less the 110 kg/m it allows for bearing and the 60 kg/m for cryostats (`lsm_config.py`).

The main magnets, of width W, hold everything outward at the release. The hooked magnets, of width W_i, carry everything at rest. Each set has to carry the other set as well:

    p W   = (M / L + 355 + mu (W + W_i)) a
    p W_i = (M / L + 355 + mu (W + W_i)) a_0

These are two linear equations in W and W_i (round 37's V5). Along the rest of the sled the same two equations hold with M = 0.

The magnets under the spacecraft are taken over L + 40 m, the 20 m beyond each end being the length over which the field comes up and goes down (round 37, Part D).

The sled's mass is then 355 kg on each of its 10,000 m, the magnets under the spacecraft, and the magnets along the rest.

The rail is W wide. Its mass on a meter of ring is W times the rail's mass on a square meter, with 10% for fixings.

The impulse that one pass gives a meter of rail under the spacecraft is the outward force of everything concentrated there, times the time it takes to pass:

    J = (M + (magnets under the craft, over what the rest of the sled carries)) a / u

The casing's kick is J over the casing's mass on a meter. The craft's own part, M a / u, does not depend on L.

## X2. The heaviest craft on a rail of a given width

A rail of width W holds p W on each meter. At a release with the outward acceleration a, everything on a meter can be at most p W / a. At rest everything on a meter can be at most p W_max / a_0, where W_max is the width of rail that the hooked magnets can grip. I took 0.9 m of the 1 m center track.

The smaller of the two is the limit. From it come off the sled's 355 kg/m and the magnets that are needed, mu (W_used + W_i), with W_used = m a / p and W_i = m a_0 / p for the mass m on a meter. What is left, times L, is the craft.

Below about 16 km/s the weight at rest is the limit. Above it the pull at the release is.

The fastest release of a given craft on a given rail is found by halving the interval of speed until the heaviest craft equals it.

## X3. Windings with no iron over a thin rail

The field runs give the pull on a square meter of track, p, and the largest field in the winding, B, for a current in each coil side. The sizing follows round 37's rules:

- The tape carries half of its critical current at the field B. The number of tapes in a coil side is the ampere-turns over that current.
- The tape may fill half of the winding's room, which is 0.6 of the pitch wide and 2 gaps deep.
- The pull with 1.4 times the current has to be at least 1.25 times p, and the tape has to stay under its critical current there.
- The magnets weigh the tape, the same again for cryostat and formers, and 15% for carriers. There is no iron on the sled.

The width follows from p W = (M / L + 355 + mu W) a. The rail is W wide and as thick as the run had it.

## X4. The rail as a plate between webs

A strip of rail of thickness t spans the distance s between two webs of the deck and is pulled with the pressure p. Taken as a strip that rests freely on the webs:

- Largest bending moment on a meter of strip: p s^2 / 8.
- Largest stress: 6 times that over t^2, which is 0.75 p s^2 / t^2.
- Sag at the middle: 5 p s^4 / (384 D) with D = E t^3 / 12, which is 5 p s^4 / (32 E t^3).
- First frequency: (pi / 2 s^2) sqrt(D / (rho t)) = (pi / 2 s^2) sqrt(E t^2 / (12 rho)).

A stack of sheets that stand across the track bends this way in the plane of each sheet, so each sheet works as a beam of depth t. The modulus is taken as 95% of steel's 200 GPa for the stacking.

Along the ring the stack is a pile of separate sheets and carries no pull.

## X5. What a magnet does when its gap changes

Round 37 (V6) found that a magnet whose pull grows as the gap closes runs away from its place, and that the gap error grows by e in

    tau = sqrt(g / (k a))

where g is the gap and k is the change of pull, in percent, for a 1% change of gap. The mass does not come into it when all of the carried mass moves with the magnet. If only the share f of the mass moves with it, tau is shorter by sqrt(f).

The field runs of this round give k three ways, for the carried magnet at its working point:

- With the current in the winding held.
- With the winding closed on itself, so that the flux through it is held.
- With the flux that reaches the rail held. This is read from the same runs: at each gap, the current is found at which the mean field at the rail is the working value, and the pull at that current is the pull at held flux.

The third is small, because a pull is the field squared over the area it crosses, and the field's pattern at the rail hardly changes with the gap.

## X6. The steering winding on the pole tips

A copper winding around the tip of each pole links the flux that goes from that pole to the rail. Write b for that flux over its working value, and x for the gap over the design gap.

**Its current.** The ampere-turns across the gap are B g / mu_0, with B the field at the pole face. If the gap changes and the flux is to stay, the ampere-turns across the gap change by B times the change of gap over mu_0, and the tip winding has to supply them. If the flux at the rail changes at a fixed gap, the flux that leaks from pole to pole across the slot changes the other way, because the main winding holds the sum of the two. That costs ampere-turns as well. Together, in units of the working gap's ampere-turns:

    f_s = (b x - 1) + c_l (b - 1) - (1 + c_l) (s - 1)

c_l is how much harder it is to push flux out of the leak than through the gap. It is read from the field runs: with the main winding's flux held and no tip winding, f_s = 0, so c_l = (b x - 1) / (1 - b) at each gap of the runs. s is the main winding's flux over its working value, which is 1 unless its supply changes it.

**Its voltage.** A winding obeys voltage = resistance times current plus the rate of change of its flux. For one turn and one meter of track:

    phi_0 db/dt = v - R' F_s

R' is the resistance of one turn on a meter of track, 2 rho / A for copper of section A (out along the track and back). phi_0 is the working flux of one pole on a meter of track. Dividing by R' and the working gap's ampere-turns gives the form the run uses, db/dt = (u - f_s) / tau_c, with tau_c = phi_0 / (R' F_ref).

Two things follow from that equation.

- With no voltage change, the flux b cannot jump. If the gap jumps, f_s jumps instead: the current follows the gap at once, with no sensor.
- A shorted winding (v = 0) loses its extra flux in tau_c / (1 + c_l). An amplifier that adds the share eta of R' F_s from the winding's own measured current stretches that to tau_c / ((1 + c_l)(1 - eta)).

**Its size.** The winding is rated for the ampere-turns of one tenth of the gap, F_max = 0.1 B g / mu_0, at 5 A/mm2. The copper for one millimeter of gap change is B (1 mm) / (mu_0 J), the same at every gap.

**The pull.** The pull over its working value is read from the field runs' table at the gap x and the flux b.

## X7. The control law and the run

The magnet's height z over its design line, in units of the gap, obeys

    d2z/dt2 = (a / g) (load - F)

where F is the pull over the working pull and "load" is 1 unless a test changes it. The gap is x = 1 + z - r, with r the rail's height under the magnet.

The control computes, from measurements that are late by tau_d:

    F_wanted = 1 + (g / a) (w_o^2 (x - 1) + 2 zeta w_o dz/dt + k_i (integral of (x - 1)))

- w_o is 2 pi times 4 Hz at a 20 mm gap and goes as one over the root of the gap. zeta is 1.0. k_i is w_o^3 / 20. A stronger integral, w_o^3 / 4, made the gap swing 1.6 to 1.8 times the rail's wave near the spring's frequency, so it was lowered.
- dz/dt is the magnet's own speed toward and away from the casing, from its accelerometer. It is not the rate of change of the gap. A damper on the gap's rate would pass every wave of the rail to the craft as a force.
- The flux wanted, b_c, is the one that gives F_wanted at the measured gap, from the table.
- The voltage is u = eta f_s + K_b tau_c (b_c - b), with K_b = 250 /s and eta = 0.9.

The main winding's supply moves s so that the tip winding's steady current goes to zero in about half a second, and no faster than 5% a second.

The spring has to be stiffer than what the magnet has left of its own pull toward the rail. With the flux at the rail held that is the 0.03% of X5, and the part of the copper's resistive voltage that is not made up adds about 0.01%. In the law's units the spring is w_o^2 g / a, which is 0.10 at 4 Hz and a 20 mm gap.

Waves in the rail are r = A sin(2 pi u t / W), with A reduced by the mean over the 2 m length of one magnet unit. A joint is a step in r that passes in 2 m / u.

The run steps all of this in time with a step of 25 microseconds. The control acts every 0.1 ms.

What the law does to a wave of the rail follows from the equations. Far below w_o the magnet follows the rail and the gap does not change. Far above w_o the magnet does not move, the gap takes the whole wave, the flux stays, and the tip winding's current is the wave over the gap.

## X8. Heat in the tape when the flux is changed

A thin strip of superconductor of width w and critical current I_c, in a field that swings across it with the amplitude B_a, loses on each meter and each cycle

    Q = w I_c B_a g(x),   g(x) = (2 / x) ln cosh x - tanh x,   x = B_a / B_c,   B_c = mu_0 I_c / (pi w)

This is the strip formula of Brandt and Indenbom (Physical Review B 48, 12893, 1993), for a tape alone. A tape inside a stack is partly shielded by its neighbors, so the figure is on the high side. The tape here also carries a steady current, which the formula does not count. It is an estimate.

The field swing at the tape is taken as the mean field in the slot times the swing of the flux, and the swing of the flux is half the swing of the pull.

## X9. Leaving the Earth and the Sun

All two-body.

**Leaving the Earth.** A craft released at v in space at the ring's radius has the excess

    v_inf = sqrt(v^2 - v_esc^2),   v_esc = sqrt(2) x 7,504.3 m/s = 10,612.7 m/s

**Around the Sun.** Released so that the excess is along the Earth's motion, the craft's speed around the Sun is V_E + v_inf, with V_E = 29.78 km/s for the Earth on a circle. If the excess makes the angle theta with the Earth's motion it is sqrt(V_E^2 + v_inf^2 + 2 V_E v_inf cos theta).

A ring over the equator releases in the plane of the equator. That plane holds the direction of the Earth's motion at the two solstices. At an equinox the Earth's motion is 23.44 degrees out of it.

**Leaving the Sun.** The escape velocity from the Sun at the Earth's distance is sqrt(2) V_E = 42.12 km/s. The excess on leaving the solar system is sqrt(v^2 - 42.12^2) when the speed around the Sun, v, is above that.

**The flight.** The craft starts at r_1 = 1 AU with the radial speed v_r and the transverse speed v_t. Its energy is eps = v^2 / 2 - mu / r_1 and its angular momentum h = r_1 v_t. At the planet's distance r_2 the transverse speed is h / r_2 and the speed is sqrt(2 (eps + mu / r_2)). The time is from Kepler's equation:

- For eps < 0, with a = -mu / (2 eps) and e = sqrt(1 + 2 eps h^2 / mu^2): cos E = (1 - r / a) / e, and t = sqrt(a^3 / mu) (E - e sin E).
- For eps > 0: cosh H = (1 - r / a) / e, and t = sqrt((-a)^3 / mu) (e sinh H - H).

The flight time is t at r_2 less t at r_1.

**Arriving.** The planet moves on a circle at sqrt(mu / r_2). The excess on arriving is the craft's velocity less the planet's, as vectors.

**Titan.** The craft falls from far off to Titan's distance from Saturn, where its speed against Saturn is sqrt(v_inf^2 + 2 GM_Saturn / r_Titan). Titan moves at sqrt(GM_Saturn / r_Titan). The craft meets Titan between the difference and the sum of the two, depending on which side of Saturn Titan is. At Titan's surface level its speed is larger by Titan's own pull: sqrt(v^2 + v_esc,Titan^2).

**The check with two bodies pulling.** The craft is released from the ring in the plane of the Earth's orbit, at 72 points around the ring, and its path is stepped with the Sun and the Earth both pulling, the Earth on a circle. After 40 days its energy around the Sun, with the Earth's pull at that distance taken off, is turned back into a speed at 1 AU.
