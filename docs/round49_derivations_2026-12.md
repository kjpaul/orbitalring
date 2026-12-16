# Round 49 derivations: the reaction plate seen from above

Formulas V1 to V9 for `docs/round49_lim_plate_independent_check_2026-12.md`. Solver: `tools/round49_plate.py`. Runs and parts: `tools/round49_lim_check.py`, `tools/round49_parts.py`.

Symbols: x is along the ring, y across the plate's width w, z through its thickness d. tau_p is the pole pitch, k0 = pi / tau_p. v is the plate's speed past the casing, v_s the slip speed (the wave's speed less the plate's), omega = k0 (v + v_s) the frequency of the coils. rho is the plate's resistivity.

## V1. Stacked sheets

The plate is cut through its thickness into nz sheets. In each sheet the current is free to turn in the plane of the sheet. It is written with a stream function psi(x, y), which is zero at both edges of the plate:

    K_x = d psi / dy,     K_y = - d psi / dx

so no current is lost and none crosses an edge. Current from one sheet to the next is left out. The grid is finer at the edges and at the faces (1 cm and 5 mm, 24 by 8 cells for the tables).

Round 41 solved a slice in cross-section with currents along x only, and stepped it in time. Here the currents turn, and there is no time stepping.

## V2. One wave at a time

The coils stand still on the casing and all carry current of the frequency omega. So their field, as seen from the casing, is a sum of waves exp(i (omega t - k x)) with fixed sizes, k positive or negative. The plate runs through them at v and feels each at the frequency

    w' = omega - k v

For the main wave, k = k0, this is the slip frequency k0 v_s. For every other k it is large: those are the ends of the LIMs and of the coils, which the plate runs into.

For each k, with psi(y) in every sheet:

    (R + i w' L) psi = - i w' Phi

- L is the sheets' own inductance. Two currents that vary as exp(-i k x) act on each other through mu0 K0(|k| r) / (2 pi), where K0 is the modified Bessel function and r their distance in the cross-section. For K_y there is a factor k^2. For small k this is the mu0 ln(1 / r) / (2 pi) of long straight currents, which is round 41's.
- R is the sheets' resistance, for K_x and K_y.
- Phi is the flux of the stator (V5).

L and R are symmetric, so each k has modes with times tau_n(k) and drives c_n(k):

    heat for each meter:   P_k = (1/2) sum over n of |c_n|^2 w'^2 / (1 + w'^2 tau_n^2)
    force for each meter:  F_k = P_k k / w'

The second line is the energy of a wave: a wave of speed omega / k that pushes with F_k gives F_k omega / k, of which F_k v moves the plate and the rest is heat. Sums over k give the mean force and heat.

## V3. Another resistivity

With rho changed to rho', every tau_n and every |c_n|^2 is multiplied by r = rho / rho'. Every w' is a speed times a wave number. So

    force(rho'; v, v_s) = force(rho; r v, r v_s)
    heat(rho'; v, v_s)  = heat(rho; r v, r v_s) / r

One table for each geometry serves every temperature. For a plate in two layers the scaling takes the good conductor's change with temperature for both layers, which is a small error because the good conductor carries nearly all of the current.

## V4. The checks

1. A slow field: the heat has to be d w^3 (dB/dt)^2 / (12 rho) for each meter (textbook). 40,500 against 40,506.
2. A thin strip with no iron: the slowest mode has to last mu0 a d / (2 pi rho 0.63852), a being half of the width (Brandt 1995). In units of mu0 a d / (2 pi rho) that is 1.5661. The solver gives 1.5656.
3. A sheet much wider than the wave is long: every wave has to die in mu0 d / (2 rho k). Within 0.9% for a sheet 20 waves wide.
4. A still coil over a wide thin sheet that runs past: the drag from 0.3 to 10 times the characteristic speed 2 rho / (mu0 d), against the double integral for an endless sheet. Within 1.1%.
5. A measurement: a magnet held at and over the edge of an aluminum strip (Mulcahy and others 1992). See the report, Part A5.

## V5. The coils

A coil is a set of turns. A turn of half-width a, from x1 to x2, is a stream function of I inside its rectangle. Its wave at k is I times the integral of exp(i k x) from x1 to x2, over the length of the repeat. Its flux in the plate comes through the same kernel as V2: the two sides at y = +a and -a, and the cross currents between them.

Coil j of a LIM begins at j tau_p / 3, is one pole pitch long, and lags the coil before it by 60 degrees (R+, B-, G+, R-, B+, G-, the order of Figure 9.1). A LIM of n pole pitches has 3 n such coils, so the first coil begins and the last coil ends 2/3 of a pole pitch beyond the "n pole pitches".

The turns lie side by side in a sheet 165 x 4.06 mm = 0.670 m wide. The middle turn is 2.0 m wide and 100 m long (the tape length in `lim_config.py` is 2 (2 + 100) m a turn).

- **Sharp ends:** the sheet turns the corner flat, so the turns' ends lie over 0.670 m of the ring.
- **Spread ends:** the turns' ends are laid out evenly over tau_p / 3. The inner turns are shorter and the outer turns longer, and the length of tape is the same. Each coil's field then rises and falls over 33 m, where the next coil's does the opposite.

Why this matters. A coil's field ends where its end turns are. The plate that runs across that line has currents started in it, and the line pushes back on them. If the currents die between one line and the next, every line drags with (g / tau) times the mean square of the step in the field (round 41, W4). With the field of one coil set B1:

    the wave:  1.91 B1;  its best push over a LIM:   k0 x 300 m x (1.91 B1)^2 / 4 = 8.6 B1^2     (times g / tau)
    the steps: 4 for each phase, of 1, 2, 2, 1 B1:    3 x (1 + 4 + 4 + 1) / 2     = 15 B1^2      (times g / tau)

The factor g / tau is the same for both and the plate's metal does not appear in the ratio. So at the speeds where the currents die between two coil ends (33 m) but not within one (about 1 m), the sharp ends drag with more than the wave's best push. This is a limit and not a run: it takes every step as sudden, and the plate as bare when it meets the next one. The solver has the whole case. The titanium aluminide plate stays below zero from 3 m/s to above 1,000 m/s at any slip up to 200 m/s. The aluminum plate stays just above zero, 68 N at 8 m/s.

## V6. The sites

Site n stands at n S and its coils carry a phase of their own. In step, the phase is - k0 S n: the wave of every site is a piece of one wave. With S = 500 m that is 2.5 cycles a site, so two sites make one repeat. A row with sites out of step is solved as a repeat of 40 or 80 sites.

## V7. The standard factor for a narrow secondary

A sheet of thickness d and width w between two iron faces a distance g apart, in an even field B0, no wider than the field. The sheet's own field is even across the gap, so psi obeys

    psi'' - alpha^2 psi = i w' d B0 / rho,    alpha^2 = k^2 + i w' mu0 d / (rho g)

with psi = 0 at both edges. The heat for each meter is

    P = (1/2) w'^2 (d / rho) B0^2 Re[ (w / alpha^2) (1 - tanh(alpha w / 2) / (alpha w / 2)) ]

This is Bolton's case with a secondary no wider than the stator. With the sheet's own field left out (alpha = k) the bracket is Russell and Norsworthy's factor, 1 - tanh(x) / x with x = k w / 2, which for a narrow plate is x^2 / 3 and gives d w^3 k^2 v_s B0^2 / (24 rho), the same small-slip thrust as V2 and as round 41's W3.

With no iron there is no g. The slowest mode between iron faces lasts mu0 d w^2 / (pi^2 rho g). The g that gives the plate's own time is then a fitted figure, and the report uses it only to show that the factor's shape agrees.

## V8. A plate cut into lengths

In a slow even field the current of a flat plate obeys the equation of the torsion of a bar with the plate's outline. A rectangle L by w (L > w) keeps the share

    1 - (192 w / (pi^5 L)) x sum over odd n of tanh(n pi L / (2 w)) / n^5   =   1 - 0.630 w / L   for L > 2 w

of the answer of an endless strip (textbook, Saint-Venant). It is for small slip. The plate's own field makes the currents turn within about the same length.

## V9. The cold load of a hot cable

`lim_simulation.py` works the heat that leaks into the bearing's cold coils as 5 W/m2 x (T_cable^4 - 77.4^4) / (T_ref^4 - 77.4^4), over 2,000 m2 a site. It passes the cable's own temperature as T_ref, so the ratio is 1 and the leak is 10 kW at every temperature. `lim_config.py` gives the 5 W/m2 as the figure at 300 K. With T_ref = 300 K the leak is 10 kW at 300 K, 17.5 kW at 345 K, 31.7 kW at 400 K and 77.5 kW at 500 K, and each kilowatt asks for 83 kW of compressor (the tool's 5% of Carnot, from 77.4 K to 400 K). The runs marked "corrected cold load" have this in, so the plant takes its share of the site's 12 MW.

## References

In the report.
