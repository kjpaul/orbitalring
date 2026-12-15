# Round 41 derivations: the LIM's thrust at speed

Formulas W1 to W8 for `docs/round41_lim_thrust_at_speed_2026-12.md`. Tool: `tools/round41_lim_thrust.py`. New setting: thrust model 4 in `lim_physics.py`, which reads `data/lim_plate_field_round41.json`.

Symbols: x is along the ring, y across the plate's width w, z through its thickness d. tau_p is the pole pitch (100 m), k = pi / tau_p. v is the plate's speed past the casing, v_s the slip speed (the wave's speed less the plate's), omega_s = k v_s. B0 is the size of the wave's field at the plate, through its wide face. rho is the plate's resistivity.

## W1. The model's loop (`lim_physics.calc_thrust_model1`)

The model takes one loop of plate for each pole pitch:

    EMF = (4 / pi) v_s B0 w_coil
    R = rho tau_p / (d w_coil)
    L = (mu0 tau_p / pi) ln(tau_p / w_coil)
    I = EMF / sqrt(R^2 + (omega_s L)^2),   heat = I^2 R for each pole pitch,   thrust = heat / v_s

With w_coil = 2 m, d = 0.2 m, rho = 7.11 x 10^-7 ohm m at 250 K: R = 1.78 x 10^-4 ohm, L = 1.56 x 10^-4 H, L / R = 0.88 s. The thrust is largest where omega_s L = R, at a slip of 36 m/s.

Three things in it do not fit a plate that is narrow against the pole pitch:

- **The resistance.** rho tau_p / (d w) is one bar as wide as the plate and a pole pitch long. A loop goes out along one half of the width and comes back along the other: two bars of half the width, 4 rho tau_p / (d w).
- **The inductance.** (mu0 / pi) ln(D / r) for each meter is a pair of wires of radius r a distance D apart. The model puts D = tau_p and r = w. The two bars of the loop are about w / 2 apart and about w / 4 in half-width, which gives a logarithm near 1 where the model has ln(50) = 3.9.
- **The width.** The loop is as wide as the coil, 2.0 m. The plate is 1.2 m (`lim_config.W_PLATE`, Table 9.1).

## W2. The plate in cross-section

**Why a slice can be solved alone.** The wave is 200 m long and the plate 1.2 m wide. The currents that a field through the wide face drives run along the plate, in one direction on one half of the width and back on the other, and they turn around over a length of the order of the width. So away from the ends of a LIM, a slice of the plate sees a field that is the same along x over many widths, and its currents are those of an endless bar in a field B(t) that is even along its length.

**Filaments.** The half y > 0 of the cross-section is cut into filaments (40 by 6). Filament i at (y_i, z_i) carries I_i, and its mirror at (-y_i, z_i) carries -I_i. With the vector potential of the field, A_x = -B y, and of the currents:

    R_i I_i + sum_j M_ij dI_j/dt = y_i dB/dt
    R_i = rho / (area of a filament),   M_ij = (mu0 / 2 pi) ln( r(i, mirror of j) / r(i, j) )

M_ij is the mutual inductance for each meter of the pair i with the pair j. For i = j the distance r(i, i) is the filament's own geometric mean distance, 0.2235 (a + b).

**Modes.** With u = sqrt(R) I the equations are S du/dt + u = R^(-1/2) y dB/dt, S = R^(-1/2) M R^(-1/2), which is symmetric. Its eigenvalues are times tau_n and its eigenvectors the modes. Each mode obeys

    tau_n dq_n/dt + q_n = c_n dB/dt,     c_n = (mode n) . (y / sqrt(R))

The slice's magnetic moment for each meter is m = -2 sum_n c_n q_n, and its heat 2 sum_n q_n^2 (the 2 is the mirror half). The weights g_n = 2 c_n^2 add up to the slow answer of the whole bar.

**Two limits that the cut has to give.**

- Slow: m = -(sum g_n) dB/dt with sum g_n = d w^3 / (12 rho). This is the classic loss of a strip in a changing field, sigma omega^2 B^2 w^2 / 24 for each cubic meter. The cut gives it to 0.02%.
- Fast and thin: a sudden field B leaves m = -(sum g_n / tau_n) B, and for a flat plate that lets no flux through this is pi w^2 / (4 mu0), the same as the added mass of a flat plate in a stream. A cut of a plate 3 mm thick gives it to 0.7%.

**Result for the plate as built** (1.2 m by 0.2 m, 7.11 x 10^-7 ohm m): tau_1 = 43.5 ms with 94% of the weight, then 13.0 ms (4%), 6.4 ms. tau_1 = 0.1025 mu0 d w / rho.

## W3. An endless wave

A slice at rest in the plate sees B = B0 cos(phase - omega_s t). Each mode gives the heat (1/2) g_n omega_s^2 B0^2 / (1 + omega_s^2 tau_n^2), and the thrust is the heat over the slip speed:

    thrust for each meter of plate = (k B0^2 / 2) sum_n g_n omega_s / (1 + omega_s^2 tau_n^2)

At small slip this is d w^3 k^2 v_s B0^2 / (24 rho). It is largest near omega_s tau_1 = 1.

The model's loop at small slip gives (16 / pi^2) d w^3 v_s B0^2 / (rho tau_p^2) = 1.62 d w^3 v_s B0^2 / (rho tau_p^2), where the line above is (pi^2 / 24) = 0.41 of the same: the model is 3.9 times high for the same width, by its resistance.

## W4. The plate carried through the sites

**What a slice sees.** A LIM is l long, and there is one every s. Inside a LIM the field is B0 W(x) cos(k x - omega t), with W = 1 inside and falling to 0 over a length r at each end. A slice at x = v t sees

    B(t) = B0 W(v t) cos(phase0 - omega_s t)

The plate rides nearly with the wave, so the cosine changes slowly (once in 5.4 s at the design slip), and W chops it: on for l / v, off for (s - l) / v.

**The force.** A slice with moment m in a field that changes along x is pushed with m dB/dx for each meter, where dB/dx is taken along x with the wave held still:

    dB/dx = B0 [ W'(x) cos(...) - k W sin(...) ]

The second term is the wave's push inside a LIM. The first is at the ends of a LIM.

**The ends are an eddy brake.** When a slice runs into a LIM's field, currents start in it that keep the flux out, and the field's edge pushes back on them. When it leaves, currents start that keep the flux in, and the edge pulls back. Both drag. For one mode, with a sudden edge and a field B at the slice, the two ends of every site drag with

    (g / tau) B^2 (1 - a)(1 - b) / (1 - a b),     a = exp(-t_on / tau),  b = exp(-t_off / tau)

and B^2 is B0^2 / 2 on the mean. If the currents die fast against the time under a LIM (a, b near 0) this is (g / tau) B^2, and the sum of g / tau over the modes depends only on the plate's shape (W2): it is about the field's energy over the plate's width. If the currents outlast the gap (a, b near 1) it goes to (g / tau^2) B^2 l (s - l) / (s v) and is small.

**Stepping.** The tool carries eight slices, evenly spread in the wave's phase, through site after site. Time is cut so that B at a slice changes in a straight line within a step, and for such a step the modes, the force and the heat have exact formulas. The start is thrown away (eight of the longest times), and the mean is taken over whole sites.

**Splitting the net force.** Energy: the heat in the plate is (push inside) x v_s - (force of the ends) x v. With the net force F and the heat H from the run: inside = (H + F v) / (v + v_s), ends = F - inside.

**Checks.** With no gaps the run gives W3 exactly. The stepped run agrees with the closed formula for sudden edges and slow slip to 10% (the formula leaves out what the run has). The energy balance is how the first version's mistake was found.

**What it leaves out.** The field's shape across the plate and at a LIM's ends in three dimensions; the part of a three-pole-pitch winding's field that does not travel; everything near the plate that conducts; the plate's temperature across its section.

## W5. Another resistivity, and the table

With rho changed to rho', every tau_n and every g_n is multiplied by rho / rho'. Going through the equations of W2 and W4 with time stretched by the same factor:

    thrust(rho'; v, v_s) = thrust(rho; v rho / rho', v_s rho / rho')
    heat(rho'; v, v_s)   = (rho' / rho) heat(rho; v rho / rho', v_s rho / rho')

So one table, made for rho = 7.5 x 10^-7 ohm m, serves every temperature and every plate of the same size. `data/lim_plate_field_round41.json` holds thrust and heat for each meter of plate and each T^2, on 44 speeds from 0 to 600 km/s and 33 slip speeds from 0.5 m/s to 30 km/s, for LIMs of 300, 350, 400 and 500 m in every 500 m. Thrust model 4 reads it with straight lines in the logarithms. A direct run for aluminium agrees with the table read by this rule to all the digits printed.

## W6. Duncan's circuit carried over to the plate

Duncan (1983) gives a single short stator of length D over a secondary with the time constant T. With Q = (D / v) / T:

- the secondary's current builds up along the stator as 1 - exp(-t / T), so on the mean it is 1 - f(Q) of its settled value, f(Q) = (1 - exp(-Q)) / Q;
- the currents that start at the entry and at the exit are lost as heat, I_m^2 R_2 f(Q).

Take one mode of the plate, one site, and a slice that arrives with no current. W4 then gives: the mean of the mode's answer to the slip over the site is 1 - f(Q) of its settled value, and the heat of the entry and exit currents is (g / tau) B^2 (1 - exp(-Q)) for each site, which has Duncan's form. As a drag, in units of the settled thrust of the site:

    (1 - exp(-Q)) (1 + omega_s^2 tau^2) / (k omega_s tau D)

So Duncan's circuit is W4 with one mode, one site and no memory. His paper was not read; the formulas are as later papers restate them.

## W7. Sites in step

The wave of site n is a piece of one wave around the ring: phase k x - omega t at every site. Sites are 5 pole pitches apart, so neighbours are 180 degrees apart electrically. 88,946 sites times 2.5 wave lengths is a whole number. One radian of phase is 1 / omega of time and 1 / k of place: 3.6 ms and 32 m at 44 Hz.

## W8. What the LIMs have, and the brake

The largest force of a LIM at the end of the deployment is its thrust at the coil's 100 kV (104.8 A with 165 turns), at the best slip inside the controller's 5 to 200 m/s. For braking the wave is slower than the plate (v_s negative): the push inside a site turns around and the ends still drag, so a braking LIM has more.

Section 11.6's brake is round 39's formula Y1 (`round36_push.push_plan`) with the LIMs' limit for each meter of ring set to the smaller of the two.

## References

- J. Duncan, "Linear induction motor-equivalent-circuit model", IEE Proceedings B (Electric Power Applications) 130(1), 51-57 (1983). Not read. Its formulas are taken from:
- Zare Bazghaleh, Naghashan, Mahmoudimanesh and Meshkatoddini, "Effective Design Parameters on the End Effect in Single-Sided Linear Induction Motors", World Academy of Science, Engineering and Technology, International Journal of Electrical and Computer Engineering 4(4), 701-706 (2010);
- Satvati and Vaez-Zadeh, "End-Effect Compensation in Linear Induction Motor Drives", Journal of Power Electronics 11(5), 697 (2011);
- Heidari and others, "A Modified Dynamic Model of Single-Sided Linear Induction Motors Considering Longitudinal and Transversal Effects", Electronics 10(8), 933 (2021).
- S. Yamamura, Theory of Linear Induction Motors, Wiley, 1972 (2nd edition 1979). Not read; quoted through Amiri and Mendrela, "Induction Motors with Rotor Helical Motion", in Induction Motors: Modelling and Control, IntechOpen, 2012.
- M. Poloujadoff, The Theory of Linear Induction Machinery, Clarendon Press, 1980. Not read.
- I. Boldea and S. A. Nasar, Linear Motion Electromagnetic Devices, Taylor and Francis, 2001. Not read; quoted through Shiri and Shoulaie, Journal of Electrical Engineering and Technology 8(3), 581-587 (2013).
- Zhang, Luo, Liu, Zhuang and Ma, "Analysis of the traction forces of two adjacent linear induction motors", Scientific Reports 14, 26760 (2024).

First names are left out where the lookup did not give them.
