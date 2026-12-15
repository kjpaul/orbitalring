# Round 44 derivations: the fed floor with its lengths closed, the heat in its tape, its cold, its gap in time, and the release

Formulas R1 to R7 for `docs/round44_fed_floor_cold_and_release_2026-12.md`. Tool: `tools/round44_fed_floor.py`. Every figure in the report that is marked FORMULA comes from one of these, or from rounds 42 and 43 (Z1 to Z9, Q1 to Q9), worked on figures that a run, the book or a cited source gives. Sources are numbered as in the report.

Symbols: x is along the track, y across it, z toward the sled. g is the gap between the face of the sled's winding and the face of the track's. A "row" is a set of windings whose coil sides run along the track, with a pole every tau across it; k = n pi / tau for its n-th wave, n odd. K is a wave's sheet current (A/m). mu0 is 4 pi x 10^-7.

## R1. Two rows, the energy, and a track that is closed on itself

**The pull and the shared energy** are round 43's Q1: for each wave and each square meter

    p_n = (mu0 / 4) K_s K_t exp(-k g),      W_shared = sum of p_n / k

**A correction to round 43.** A sheet K cos(k y) makes a field of size mu0 K / 2 on each of its two sides, the same at every y, dying out as exp(-k |z|). Its energy for each square meter is

    W_own = 2 x (mu0 K / 2)^2 / (2 mu0) x 1 / (2 k) = mu0 K^2 / (8 k)

The same follows from half the current times its own vector potential, mu0 K / (2 k). Round 43's tool has 4 where the 8 belongs (`Pair.energy`), so every stored energy of round 43 is twice too large, and its share kappa (Q4) is half of what it should be. Round 44's tool takes half of `Pair.energy` (`self_energy`). The run in time of R2 confirms the corrected value: a closed winding's current dips by 1 / (1 + kappa) of itself to within 4%.

**A closed length.** A length of the track's conductor is charged to the current I_0 with no sled near, and then closed on itself. With no resistance its flux stays what it was: L I_t + M I_s = L I_0, where I_s is the sled's current, L the length's own inductance and M(g) the mutual one. So under the craft

    I_t = I_0 - (M / L) I_s

Write kappa = M I_s / (L I_t): the current the sled takes off, over the current left. For a square meter, kappa = W_shared / (2 W_own) with W_own at the current left. The length is charged to I_0 = (1 + kappa) I_t.

**The pull against the gap.** The pull is I_s I_t |dM/dg|. For one wave M goes as exp(-k g). With x = exp(-k dg) for a gap opened by dg, and the pull at dg = 0 as the unit:

    pull(dg) = x (1 + kappa - kappa x)
    d(pull)/d(dg) at 0 = k (kappa - 1)

So with kappa above 1 the pull grows as the gap opens, and the gap holds itself, with the stiffness k (kappa - 1) times the load. With the current held by a supply the factor is -k (round 43's Q3). The pull has a largest value where x = (1 + kappa) / (2 kappa):

    largest pull = (1 + kappa)^2 / (4 kappa)

A load above that is not held. The tool sums the waves and reads the stiffness and the largest pull from the curve.

**Across the track.** With the sled moved dy across the track each wave's M has the factor cos(k dy). The current left changes only as dy squared, so to first order the force across the track is what it is with the current held: back toward the middle with k times the pull while the track pulls, off the middle while it pushes.

**Both ways at once.** This does not break Earnshaw's theorem [1]. The theorem is for fixed currents and magnets. A closed superconducting loop changes its current as the sled moves.

**The charge for a load.** For a share s of the design load (minus when the track pushes) with the gap opened by dg, in units of the design's working current: the current under the craft is s / (pull at dg with held current), and the charge is that plus kappa times W_shared(dg) / W_shared(0). The charge keeps one sign through the whole launch.

**A length that the craft only partly covers** shares one current along itself. If the craft covers the fraction f of it, the sled takes kappa f off, so the covered part carries more than a fully covered length and pulls harder. Averaged over a length's passing at each end of the craft the extra pull is kappa L_c / (4 L) of the load at the most, for lengths L_c under a craft of length L.

**Sizing.** The load fixes the product of the two sides' ampere-turns, and kappa fixes their ratio. The tape on each side is sized for the root of 1.25 more current than the working one (so that the pair can give 1.25 times the load), at half of its limit at the field it then lies in. The track's tape is sized for the worse of two states: charged with no craft (the larger current, its own field alone), and under the craft.

**The forces between coil sides** are those of long parallel currents, mu0 I_1 I_2 / (2 pi d) for each meter, summed over filaments that fill each coil side's section.

## R2. The winding's cross-section as bundles of tape

**The model.** One coil side is cut into bundles. A bundle is a stack of tapes, face to face, 12 mm wide and 10 mm high. Each bundle is cut into elements across the tape's width. The current of an element flows along the track only. Its vector potential at another element is that of a long straight current, summed with the images that repeat the coil side every pole pitch with the sign turned:

    A = -(mu0 I / 2 pi) ln | tan( pi (zeta - zeta') / (2 tau) ) |,     zeta = y + i z

An element's own inductance and its neighbours' are means over points spread through it, with the geometric mean radius 0.2235 (a + b) of the piece around each point. The matrix of these is checked to be positive.

**The material.** Each element holds the superconductor of its tapes and their copper side by side. The superconductor follows the usual power law, E = E_c (I / I_c)^n with E_c = 10^-4 V/m and n = 25 [ASSUMED; measured tapes at 77 K have 18 to above 30, [17]]. The copper is a plain resistance.

**The equations.** Along the track, for each element, E = -dA/dt + U_b, where A is the sum of the elements' own potentials and the sled's, and U_b is one voltage for all the tapes of a bundle's layer. The current of each layer is tied to the length's one current i_t (the bundles are joined in series). For a closed length the voltages add up to nothing; for a held one i_t is fixed. The sled's potential is that of its sheets (R1), brought on over 16 g / v as the craft's front passes and taken off at the tail. The equations are stepped with the backward Euler rule and solved at each step by Newton's method, every line scaled to its own size.

**Checks (Part B item 1).** One tape by itself in a field across it against Brandt and Indenbom's strip [3]: 1.02 for a slow swing. The winding with its superconductor taken out and a sudden front: the copper's heat against the energy of the currents that keep the field out of every tape: 0.99.

**What it cannot do.** While a bundle keeps the field out, the field enters it by a fraction of a millimeter at its edges, far less than an element's width. The run then shows no heat in the superconductor. That heat is taken from R3.

## R3. The heat in the superconductor, and in a metal sheet

**A slab** of half width a with the critical current density J_c, in a field along its faces that swings by B_a each way [4]:

    Q = 2 B_a^3 / (3 mu0 B_p)                   for each cubic meter and cycle, B_a below B_p
    Q = (B_p / 3 mu0) (6 B_a - 4 B_p)           above,      B_p = mu0 J_c a

A stack of tapes in a field across their faces is such a slab [9], with J_c the tape's critical current over the tape's width times the room one tape takes in the stack.

**One bundle by itself** is about as high as it is wide, and the field crowds in at its corners. A run of one bundle (R2, 24 elements across by 6 high, and 40 by 8) gives 4.9 to 8.9 times the slab's heat for swings of 0.5 to 0.08 of B_p. The report multiplies the slab formula by that ratio.

**The swing at a bundle** is half the change of the field across its tapes between "charged, no craft" and "under the craft". That change has two parts that largely cancel in a closed length: the sled's field coming on, and the winding's own field falling as its current dips.

**A tape that carries a steady current** in a swinging field also shows a resistance once the swing passes a threshold, B_th = B_p (1 - i) for the share i of its critical current [8]. The report flags where that is passed and does not add the heat.

**The tape's copper** in a field across it that changes at the rate dB/dt loses (dB/dt)^2 w^2 / (12 rho) for each cubic meter [10]. In the run it is small while the superconductor screens.

**A launch.** One pass leaves q(v) on a meter, at the room and load the sled has at the speed v. A launch leaves the sum over its passes, which for a place taken at random is the integral of q along the launch's distance, over the ring's length.

**A continuous metal sheet near the sled's magnets.** If its currents last longer than the front takes to pass, it keeps the normal field out at first. The currents that do that are the sled's image: for a wave with the normal field B_n at the sheet, a sheet current 2 B_n / mu0, with the energy

    W = mu0 K^2 / (8 k) = B_n^2 / (2 mu0 k)        for each square meter

That energy is left in the sheet as heat, once for the front and once for the tail. A thin sheet's currents die in mu0 t / (2 rho k).

## R4. The cold

**A plant** takes W watts of work for each watt it removes at T: (T_sink - T) / T, over the share of that ideal figure it reaches. The repository's rule (`lim_config.py`) is a share of 5% against a sink at 400 K. Looked-up plants reach 21% at 20 K [11], 40% at 40 K [12] and 25 to 40% near 70 K [13, 14].

**Insulation.** Heat through many-layer insulation is taken as measured on the LHC [15]: 1 W/m2 from 300 K to a wall at 50 to 75 K, and 0.05 W/m2 from that wall to the cold.

**A support** of section A and length L leaks (A / L) times the sum of its conductivity over the temperatures it spans [16]. Its section is the load over its working stress.

**Leads.** A pair of leads for the current I leaks at the least 2 x 45 W for each kiloampere to 77 K [18].

**The margin of a tape.** A tape that carries I at the field B begins to share its current with its copper at the temperature T_s where its critical current has fallen to I. The heat that takes it there is the sum of its heat capacity from T to T_s.

## R5. The gap in time

**The body.** The craft's 240 m is one stiff body of mass m on each meter. Its gap z at the middle and its tilt theta follow

    M z'' = load - sum of p(x') dx',      J theta'' = - sum of p(x') x' dx'

**The pull at each place** is the held-current pull at the gap there, times the current of the length under that place. For closed lengths of L_c, each length's current is its charge less kappa times the sled's flux through it, which is summed over the part of the craft that covers it (R1). For held lengths it is the current that was set.

**The trimming.** The track is told the mean gap under the craft. It adds to the charge of the lengths ahead, in proportion to the gap's rate, the amount that would give the sled's bounce half of critical damping. A length's charge is fixed a set time before the craft's nose reaches it and is not touched while the craft is over it. For held lengths the track sets the current against the gap and its rate, for a closed loop twice as fast as the gap runs away.

**The floor's waves** are sines of a set height and length under the moving craft.

## R6. The lift and the hand-over

For each meter under the craft, with s the distance the magnets sit toward the Earth from the ladders' middle line:

    m s'' = weight - floor's push(s, t) - ladders' push(v, s) - damper

The floor's push is its share of the weight, set by the track, times how the pull of held currents grows as the gap closes by s (R1). The ladders' push and drag are round 42's circuit model at the speed v and the offset s. The speed is the launch's own. What a pass leaves in a meter of ladder is the drag times the craft's 240 m.

## R7. A release that is not as planned

Round 35's `release_case` is run with the same plan and reference and with what the craft's hold really does given by its own time and share: the craft's push on the casing is multiplied by the share still held. A release spread over T has the plan made for it: the reference is the mean of round 35's reference over starts spread through T, and the tracks' command on the casing the craft passes falls as the share held falls.

**By adding.** The model is a sum of parts while nothing is at a limit. Write E_p for the gap error of the planned run and E_f for the run in which the plan runs and the hold stays shut, at the same moments. Then a craft that is heavier by the share x gives E_p + x (E_p - E_f), and a hold that lets go only the share f gives E_f + f (E_p - E_f). A release in n equal parts a time apart gives the mean of E_p shifted by those times (round 43's Q8).

**Lines and spools** are round 43's Q8: for a pull that falls evenly from F over T, the line paid out is a T^2 / 6, the work F a T^2 / 24 and the peak power (2 / 27) F a T.

## References

Numbered as in the report.
