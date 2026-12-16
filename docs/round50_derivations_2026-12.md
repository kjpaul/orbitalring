# Round 50 derivations: the measured tapes, the field's direction at the tape, and the ladder at a larger margin

Formulas M1 to M12 for `docs/round50_ladder_margin_2026-12.md`. Tools: `tools/tapes_measured.py` (M1 to M6) and `tools/round50_ladder_margin.py` (M7 to M12). Every figure in the report that is marked FORMULA comes from one of these or from a formula of rounds 42 to 45 that is named where it is used (Z3 to Z5 of round 42, L1 to L8 and V2 of round 45). Sources are numbered as in the report.

Symbols. T is the tape's temperature, B the size of the field at the tape, a the field's angle in the database's convention: the angle between the field and the normal of the tape's wide face, so that 0 degrees is the field across the tape and 90 degrees is the field along its face. The current always flows across the field. Ic/w is the critical current for each centimeter of the tape's width, at 1 microvolt on a centimeter. mu0 is 4 pi x 10^-7.

## M1. The measured data, and how it is read between its points

**The data.** Each dataset of the database [1] is one sample, measured at set temperatures (every 2.5 K or 5 K), set fields (0, 0.01, 0.015, 0.02, 0.03, 0.05, 0.07, 0.1, 0.15, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 5, 7 and 8 T for most) and set angles (every 5 degrees, closer near the peak, from 0 to 240 degrees for most). The module keeps the column Ic/w of each dataset's `All data.xlsx` at its set temperature, set field and set angle. Where a point was measured more than once, it keeps the mean.

**Lowest over the angles.** At each measured temperature and field, the least of the measured values over all the measured angles. This is what the database's own "Minimum Ic" files hold, and the module's value agrees with them to 0.2%.

**At a stated angle.** The angle is reduced to 0 to 180 degrees, since turning the field around changes nothing. The value is read on straight lines between the measured angles of 0 to 180 degrees.

**Between fields.** Between two measured fields B1 and B2, both above zero, on a straight line in log Ic against log B:

    Ic(B) = exp( (1 - w) ln Ic(B1) + w ln Ic(B2) ),    w = ln(B / B1) / ln(B2 / B1)

Between zero field and the first measured field, on a straight line in Ic against B.

**Between temperatures.** Between two measured temperatures T1 and T2, on a straight line in log Ic against T. This is the form that Senatore and others [3] find for three of their four tapes (their equation 3, Ic falling as exp(-T / T*)). For the Theva tape they find exp(-(T / T*)^1.5) instead. Over a step of 2.5 K the two forms differ by less than the repeats do.

**Outside.** No value is given above the largest measured field, below the lowest or above the highest measured temperature, across a gap of more than 10 K, or at a temperature and field where the sample has no full sweep of angles. The function returns nan there.

## M2. Beyond the measured field

Nothing in the database is above 8 T. The published high-field measurements of these tapes are near 20 K (and at 4.2 K). So beyond a sample's largest measured field B8, and only for temperatures from 17.5 to 22.5 K, the module gives

    Ic(B, a) = Ic(B8, a) x F(B) / F(B8)

Ic(B8, a) is measured on the sample. F is a curve of current against field that comes from somewhere else, and only its fall matters, not its height. So the sample's own level and its own dependence on the angle at B8 are kept, and the fall with field is borrowed.

| Tape | source | F | from |
|---|---|---|---|
| Theva AP | 'lower' | Ic/w of Theva SE-003 with the field across the tape, 5 to 19 T at 20 K, measured on the full width | [3], Figure 3(d), read from the figure (M6) |
| Theva AP | 'design' | the engineering current density of the maker's 20 K curve for its tape with artificial pinning, 5 to 30 T | [5], slide 5, read from the figure (M6) and smoothed |
| SuperPower HM | both | the model of M4, angle by angle: F depends on the angle here | [4], Tables 2 and 3 |
| Faraday Factory | 'lower' | a power law through the model of M4 for the paper's Faraday Factory tape at 7.5 T (294 A on 4 mm across the tape) and that tape's measured 120 A at 19 T: Ic goes as B to the power -0.96 | [4], Tables 1 and 3 |
| Faraday Factory, SuperOx YBCO | 'design' | the current density without the copper of SuperOx 337-R with the field across the tape, 5 to 19 T at 20 K | [3], Figure 9(b), read from the figure |

**What is assumed in it.** For every tape but SuperPower HM the same fall is taken at every angle. For the Theva tape the paper's own lowest value over the angles falls more slowly with field than its value across the tape (its ratio to the value across the tape rises from 0.73 at 9 T to 0.86 at 18 T), so the 'lower' figure for the lowest angle is on the low side. The maker's curve is labeled for the field along c. That the fall at 20 K holds 2.5 K to either side is assumed.

**The smoothing of the maker's curve.** The points read from the slide carry about 2% of scatter each (one pixel). From 5 to 19 T a parabola in ln B is fitted to ln Je by least squares, and the curve is that parabola. From 19 T on it is joined to the points read at 20, 25 and 30 T.

**The old rule ('slope').** Beyond B8, the slope between the sample's last two measured fields on a log-log plot. This is the rule of round 42's `Tape42`. It is an assumption, not a measurement, and it is used only where no published curve exists: at 30 K and above.

## M3. Current density from current on a width

A tape of the thickness t that carries Ic/w on each centimeter of its width has, over its whole section,

    Je = (Ic/w) / t        for example 1,300 A/cm on 70 micrometers: 130 A/mm / 0.070 mm = 1,857 A/mm2

The maker's slides [5][6] give Je for a tape "70 um" thick in all (50 um of substrate and 10 um of copper around it). The thickness of the database's own sample is not in its dataset, so 70 um is ASSUMED for it wherever A/mm2 are compared.

"Without the copper" (the papers' non-Cu Jc) divides by the tape's section less its copper. For SE-003 the paper's Figures 3(d) and 9(b) agree if that thickness is 0.0500 mm: 743, 682 and 636 A/cm against 1,487, 1,370 and 1,276 A/mm2 at 6, 7 and 8 T. The text's 300 A/cm and "approximately 600 A/mm2" at 18 T say the same.

## M4. The model of Babouche and others

The paper's equations 1 and 2 [4], with theta the paper's angle (0 is the field along the tape's face, 90 across it), so theta = 90 degrees - a:

    I_L(theta) = I0L / (pi G_L) x 1 / ( cos^2(theta - theta_L) + sin^2(theta - theta_L) / G_L^2 )
    I_G(theta) = I0G / (sqrt(2 pi) G_G) x 1 / cos^2(theta - theta_G) x exp( - tan^2(theta - theta_G) / (2 G_G^2) )
    Ic(theta) = sum of the Lorentzian terms I_L and the Gaussian terms I_G

Each amplitude I0 is a share of the tape's own critical current at 77 K in self field. G is the term's sharpness and theta_L, theta_G its center (0 and 90 degrees, give or take 3). Below 40 K the paper uses two Lorentzian terms and one Gaussian term.

**Where the parameters are tabulated.** At 20 K: for 7.5 T (Table 3, all three tapes) and for 19 T (Table 2, the Shanghai Superconductor tape and the SuperPower tape). At 5 K for 14 T and at 55 K for 10 T. Between 7.5 T and 19 T at 20 K the module takes each parameter on a straight line in the field. The paper joins its own points the same way ("interpolated as linear functions of magnetic field and temperature"), but it has points at 10, 12 and 16 T as well, in its Figures 8 to 10, and those were not read. Outside 7.5 to 19 T at 20 K, and away from the two other tabulated points, the function returns nan.

**Check.** At 20 K and 19 T with the field across the tape the model gives 5.29 times the 77 K current for the SuperPower tape and 0.891 for the Shanghai Superconductor tape: 312 A and 152 A on 4 mm. The paper's Table 1 has 268 A and 136 A, measured on the full width at Geneva. The model is fitted to the Tohoku microbridges, and the paper gives the mean difference between the two laboratories at 20 K as 12% and 7% for these two tapes. So the model times the 77 K current overstates Table 1 by 16% and 12%. For that reason the module uses the model only as a ratio (M2).

## M5. Hilton's form for the Theva tape's angles, as Senatore and others give it

Their equations 1 and 2 [3], with theta the angle between the field and the crystal's ab-plane:

    Ic(B, theta) = Ic(B, 90) + [ Ic(B, 0) - Ic(B, 90) ] x ( w f(w, theta) - 1 ) / ( w - 1 )
    f(w, theta) = [ w^2 sin^2(theta) + cos^2(theta) ]^(-1/2)

w is the "peak sharpness": 1.74 at 20 K and 12 T for SE-003. For a Theva tape the ab-plane is tilted 30 degrees from the tape's face, so the field across the tape is at theta = 120 degrees. The module does not use this form. It is used once, as a check of the figures read: with the highest and lowest values read from Figure 5(b) at 12 T (1,331 and 398 A/cm) it gives 519 A/cm at 120 degrees, and Figure 3(d) has 492 A/cm measured there. That is 5% apart. The paper's own marker at 120 degrees in Figure 5(b) lies under its fitted curve by about that much.

## M6. Reading a figure

**The axes.** The pixel positions of the labeled tick marks are found (dark runs that leave the frame). A straight line is fitted to pixel position against the logarithm of the labeled value, or against the value for a linear axis. The ticks' distances from that line are the calibration's error, and are given in the lookup file for each figure (0.7 pixel at the most).

**A marker.** Three ways were used, each named where a figure is quoted.

- A triangle marker in Figure 3(d) of [3]: an equilateral triangle's outline (or the filled triangle) is drawn at a trial place and size, and moved in steps of an eighth of a pixel until it covers the most pixels of the series' color and the fewest others. The data point is taken at the triangle's centroid.
- A filled marker with nothing near it (Figure 9(b) of [3], the March slide [6]): the centroid of the pixels of the series' color inside a round window, with the window moved onto the centroid until it stays.
- A band of overlapping markers (the October slide [5]): in the pixel column at the wanted field, the middle of the run of the series' color.

**A vector curve** (the inset of the October slide): the page's drawing commands hold the curve's points. The axes are the page's own gridlines. No pixels are involved.

**The check.** Each reading is tried on a value that the same source states in words. Figure 3(d): 304.0 and 894.5 A/cm read where the text has 300 and 880. The October slide: 2,960, 2,053 and 1,557 A/mm2 read where the text has 3,000, 2,000 and 1,550. Figure 9(b): 1,247 A/mm2 read at 19 T for SuperOx 337-R, whose 590 A/cm in the text is 1,247 A/mm2 on 47.3 um.

## M7. The magnets for a margin

Round 42's `fin_design()` as it stands (its formulas Z3 to Z5), with its ratio set to the margin m for the call:

- The ladders' greatest push goes as the square of the magnets' ampere-turns. With L1 the greatest push for 10^6 ampere-turns and q the load on each meter, the magnets carry NI = 10^6 x sqrt( m q / (n L1) ) for n walls.
- The tape works at half of its limit at the largest field in its winding: n_tape = NI / (0.5 x Ic12(B_peak)), with Ic12 the limit of 12 mm of tape.
- The tape fills half of the winding, which is twice as wide in the magnet's plane as it is thick: area = n_tape x 12 mm x 0.08 mm / 0.5.
- The magnets' mass on each meter is the tape's, times 2 for formers and cryostats and 1.15 for carriers.
- The load q includes the magnets themselves, so the four steps are repeated until they agree.

The rest of the sled's magnets are sized the same way for the sled's own 355 kg on each meter, on the same tape and at the same margin.

## M8. How the tape lies in the winding, and the field at it

**How it lies.** A magnet's winding is a flat coil in the plane of the wall's face: two long bars along the track and two upright bars, wound around the axis that points through the wall (y). A coated conductor bends easily only about its width. So in such a coil the tape's width lies along the coil's axis, y, and its face looks along the coil's radius: along the wall's height (z) on a long bar, and along the track (x) on an upright bar. The winding's section is w_m wide along the radius and w_y thick along the axis, with w_m = 2 w_y in round 42's sizing. The carried winding is 79 mm by 39 mm: 1,625 turns in all, about 490 side by side along the radius in each of three pancakes of 12 mm that stack along y.

**The field of one long bar on itself.** A long straight bar of the section a (along z) by b (along y) with the current density J has, at the middle of its wide face (y = b/2, z = 0), a field that runs along that face, in z:

    B_z = (mu0 J / 2 pi) x integral over the section of (y0 - y') / ( (y0 - y')^2 + z'^2 )
        = (mu0 J / 2 pi) x [ (a/2) ln(1 + 4 b^2 / a^2) + 2 b atan( a / (2 b) ) ]

Along z is along the coil's radius, which is the tape's normal. So on the winding's two wide faces the field is ACROSS the tape. For the Theva AP winding of 89 mm by 45 mm with 1.21 MA-turns this formula gives 6.1 T, and the tool's sum over the whole magnet and the facing row has 5.7 to 7.7 T there, 20 to 34 degrees off the normal.

**Where the field is largest.** Not there. The flux of the whole coil goes through its opening, along the axis y, and it is densest at the winding's inner edge, half way through its thickness. That is where the largest field is (10.6 T in the same winding), and it runs along y, which is along the tape's face. This is the same as in any wound coil: the turns next to the opening see the largest field, and they see it edge on. So a winding has two places to watch: the inner edge, with the largest field along the tape, and the wide faces, with a smaller field across the tape. Which one sets the tape's limit depends on how much the tape minds the field's direction (M9).

**In the tool.** `winding_field()` repeats the geometry of round 42's `magnet_peak()` (the same filaments, the same seven magnets to each side, the same facing row) and keeps the field's three parts at each of the 210 places that `magnet_peak()` looks at. Its largest size is `magnet_peak()`'s figure to the last digit. At each place, with B_perp the part along the tape's normal, B_par the part along its width and B_along the part along the current:

    size = sqrt(B_perp^2 + B_par^2 + B_along^2),    a = atan( |B_par| / |B_perp| )

The part along the current pushes on nothing, but it is counted in the size, on the safe side.

## M9. The tape's limit with the field's real direction

    I_real = least, over the places in the winding, of  min( Ic12(B, a), Ic12(B, 180 - a) )

Both a and 180 - a are taken because a Theva tape is not the same on the two sides of its normal, and both signs occur in one winding. The place that sets the limit need not be the place of the largest field.

**Sizing with it.** Round 42's `fin_design()` asks the tape only for its limit at the largest field. So the sizing is repeated with the tape's lowest-angle curve multiplied by a number k, and k is set to I_real / Ic12_lowest(B_peak) of the winding that comes out, until k changes by less than 0.4%. At the end the tape carries half of I_real.

## M10. The wall for taller magnets

Round 45's L5: a strip of glass laminate of the thickness t, held at its foot and free at the top, of the free height h between the deck and the lower rail, buckles under P_cr = pi^2 E t^3 / (12 (2 h)^2) on each meter. With twice the peak load in hand, and W the weight on each meter under the spacecraft below the orbital velocity, n walls, and f the factor by which the load peaks along the track:

    t = [ 2 f (W / n) x 12 (2 h)^2 / (pi^2 E) ]^(1/3)

Round 42's layout has the magnets' lower edge 0.175 m above the deck (the lower rail at 0.30 m, the rails 0.25 m apart, the magnets 0.5 m high). For magnets of the height h_m, with the rails h_c = h_m / 2 apart, the same 0.175 m is kept [ASSUMED], so

    h = 0.175 m + h_m / 2 - h_c / 2          0.300 m for 0.5 m magnets, 0.375 m for 0.8 m magnets

and the wall is h + h_c high. The wall is also sized for the pull at the release, at a quarter of the glass's strength, and the thicker of the two is taken. E = 44 GPa, 1,100 MPa and 1,900 kg/m3 are round 45's looked-up figures.

## M11. The field that the ladder puts back on the tape

Round 45 Part D item 2: a rail that carries the peak current I, at the distance d from the nearest tape, adds at the most

    B = mu0 I / (2 pi d)

to the field the tape works in. d is the distance from the ladder's plane to the face of the winding. The other rail's current is opposite and takes some of it off; that is not counted.

## M12. The hydrogen for a row

Round 45's V2 through its `heat_in()`, with its looked-up figures [round 44's C3, C11, C18, C19]: 1.2 W/m2 through the insulation with no shield, 1.0 W/m2 from 300 K to a shield at nitrogen's temperature and 0.05 W/m2 from that shield to 20 K; straps of glass and epoxy at 275 MPa, 0.30 m long. Two things change with the row. The straps are sized for the row's margin times its load. The cryostat's wall is counted from the row's own winding: for n walls, with the winding w_m by w_y and the magnet l_m by h_m to the middle of its winding,

    wall = 2 n x [ 2 (w_m + w_y) + 8 x 20 mm ] x 2 (l_m + h_m) / tau      m2 on each meter of sled

Boiled mass = heat x (launch time + braking time) / latent heat, with 446.07 kJ/kg for parahydrogen and 199.18 kJ/kg for nitrogen (round 45's F1 and F2).
