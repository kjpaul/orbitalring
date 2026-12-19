# Round 58 derivations: the short coil by model 1, the power, and the losses in the tape's copper

18 December 2026. For `docs/round58_ring_lim_short_coil_model1_and_power_2026-12.md`. Tools: `tools/round58_lim.py`, `tools/round58_parts.py`, `tools/round58_copper.py`. They stand on round 56's (`tools/round56_*.py`, derivations Y1 to Y10). `lim_config.py`, `lim_physics.py` and `lim_simulation.py` are not changed.

Symbols: τ pole pitch; w coil width; d plate thickness; ρ resistivity; N turns; I coil current (peak); f supply frequency; v the plate's speed past the casing; v_s slip speed; L_LIM the LIM's length.

## Z1. What the three older models do with the pole pitch

**Model 1** (`lim_physics.calc_thrust_model1`, Section 9.2 of the book). Each pole of the wave drives one loop of current in the plate. With B the wave's field at the plate:

- EMF = (4/π) v_s B w
- R = ρ τ / (d_eff w), with d_eff the smaller of the plate's thickness and the skin depth
- L = (μ0 τ / π) ln(τ / w), X = 2π f_slip L with f_slip = v_s / (2τ), so X = μ0 v_s ln(τ / w)
- F = (L_LIM / τ) × EMF² R / (R² + X²) / v_s

B does not depend on τ. Three things follow.

1. **The slip of most thrust** is where R = X: v_s* = ρ τ / (μ0 d w ln(τ / w)). For Table 9.1's plate at 300 K: 38.5 m/s at 100 m, 14.9 m/s at 25 m, 10.3 m/s at 12.5 m, 8.2 m/s at 5 m. Check against a search over the slip with the tool's own function (`partA4_model1_and_pitch.txt`): 38.5, 14.8, 10.2 and 8.3 m/s.
2. **The most thrust for an ampere** is F* = (L_LIM / τ)(8/π²) B² w² / (μ0 ln(τ / w)), which goes as 1 / (τ ln(τ / w)). From 100 m to 12.5 m that is (100 × 3.912) / (12.5 × 1.833) = 17.1 times. Check: the tool's function gives 366 N and 6,247 N at 100 A, which is 17.07 times.
3. **At low slip** F goes as 1/τ²: 64 times from 100 m to 12.5 m. Check: 38 N and 2,346 N at 2 m/s of slip, 62 times.

Model 1 has the LIM's length only as the count of poles L_LIM / τ. It has no term for the plate's speed past the casing, for the coils' ends, or for the time a piece of plate spends under a LIM.

**The voltage** (`calc_coil_voltage`): V = 2π f N B_coil A_coil with B_coil = μ0 N I / w and A_coil = τ w, so V = 2π f μ0 N² I τ. With f = (v + v_s) / (2τ) this is V = π μ0 N² I (v + v_s): the pole pitch drops out. At 9,047 m/s of wave, 100 kV is 102.8 A at every pitch. A coil that pushes more for each ampere needs less current, so less voltage.

**Model 2** (`calc_thrust_model2`): F = F_max × 2sG / (1 + (sG)²), with G = ω_slip μ0 σ d τ / π and ω_slip = π v_s / τ, so G = μ0 σ d v_s: no pole pitch. F_max = B² A_LIM / (2 μ0) has none either. **Model 3** (`calc_thrust_model3`): F = s × F_max: none. Check: the tool's functions give the same thrust at every pitch for slips up to 100 m/s (`partA4_model1_and_pitch.txt`). In the runs the pitch reaches models 2 and 3 only through the frequency: the tape's hysteresis goes as f, eight times more at 12.5 m at the same current, and it is paid from the site's power.

## Z2. A held thrust, and a further loss in the coils' cold, put in from outside

The tool has no setting for either. `round58_lim.simulate` wraps four functions of `lim_physics` in the run's own process, before `lim_simulation.main()` is called.

**Held thrust F_h.** Every model's thrust goes as I². When `calc_thrust` returns F > F_h for the controller's current I, the coil is taken to carry I × k with k = √(F_h / F). `calc_thrust` returns the thrust at that current, and `calc_plate_heat`, `calc_hysteresis_power` and `calc_coil_voltage` are called with the same current (the voltage, which is linear in I, is multiplied by k). The site's power, the plate's temperature and the cold load then follow the smaller current. The controller's own current is left to the controller; the coil's current is read back from the recorded voltage, I = V / (2π f μ0 N² τ). The search for the slip of most thrust (`optimal_slip_speed`) is not held.

In the least-time calculation (`round58_lim.Model58.best`): where the most thrust inside the limits is above F_h, the thrust is F_h, at the slip that draws the least site power among the slips that can give it.

**Further loss.** P_cu = c × I² × f² watts in one LIM (Z4) is added to what `calc_hysteresis_power` returns. It therefore goes into the cold load, the compressors' power, the cold radiator and the LIM's draw, as the hysteresis does. In the least-time calculation it is added in `Model58.state` the same way.

Check that nothing else moved: Table 9.1 put in as a set and run by model 1 gives 368.0 days and 401 N, as the book's design with nothing put in (`partA_model1_short_coil.txt`).

## Z3. The panel's width for a site power

Chapter 8: the panels give 291 W/m² around the clock, and a site has 500 m of ring. Width = P / (500 m × 291 W/m²). 12 MW: 82.5 m (the book's "about 83 m"). 58 MW: 399 m (the book's 400 m gives 58.1 MW).

## Z4. Eddy loss in the tape's normal metal, field through the face, no shielding

A flat strip of width w, with normal layers of thickness d_i and resistivity ρ_i, in a field through its face B(t) = B sin(2π f t), even over the width. By Faraday's law the electric field along the tape at x from its middle is E = x dB/dt. The layers are thin and lie on each other, so they see the same E. Power on each meter:

P = Σ (d_i / ρ_i) ∫ E² dx, averaged over a cycle = G (2π f B)² / 2 × w³ / 12 = **π² f² B² w³ G / 6**, with G = Σ d_i / ρ_i.

The currents' own field is neglected. That holds while μ0 G w f is small: 1.26 × 10⁻⁶ × 14,188 × 0.003 × 362 = 0.019.

Layers taken (lookups [N1] to [N6]): copper 2 × 10 µm at 0.156 × 10⁻⁸ ohm m, silver 2 × 1.5 µm at 0.226 × 10⁻⁸, substrate 50 µm at 1.24 × 10⁻⁶. G = 12,821 + 1,327 + 40 = 14,188 S. The copper is 90% of it.

## Z5. The same with the superconductor's shielding

The superconducting layer keeps the field out of the middle of the tape. Brandt and Indenbom's strip (half-width a = w/2, critical current I_c, B_c = μ0 I_c / (π w)), field raised from zero to B_a: no flux inside |x| < b = a / cosh(B_a / B_c), and for b < |x| < a

B(x) = B_c artanh( √(x² − b²) / (c |x|) ), c = tanh(B_a / B_c).

Differentiating with s = B_a / B_c gives ∂B/∂B_a = |x| / √(x² − b²) for |x| > b and zero inside. The flux between the middle and x therefore changes at the rate √(x² − b²) dB_a/dt, and that is E. So E = √(x² − b²) |dB_a/dt| outside the flux front and zero inside.

In a cycle of amplitude B, after each turning point the profile is the frozen one less twice the virgin profile at half the change, so the same expression holds with b = a / cosh( B (1 − cos θ) / (2 B_c) ), θ the phase since the turning point.

∫ E² dx over the width = 2 (dB_a/dt)² (a³/3 − a b² + 2b³/3) = (unshielded) × (1 − 3β² + 2β³), β = b/a.

**P = (π² f² B² w³ G / 6) × (2/π) ∫₀^π sin²θ (1 − 3β² + 2β³) dθ.**

The factor is 1.2 × 10⁻⁵ at B = 0.1 B_c, 0.065 at B = B_c, 0.54 at 3 B_c, 0.91 at 10 B_c and 0.997 at 100 B_c, so Z4 is its limit at high field. For the 3 mm tape at 70 K with no field, I_c = 223 A and B_c = 30 mT.

What this leaves out: the tape's own transport current (which moves the flux fronts; the coil's rule holds every tape to half its critical current or less), and the plate's field at the coils. The copper's loss lies between Z5 and Z4.

## Z6. Field along the face

Each slab of thickness d_s in a field B along its face: P = π² f² B² w d_s³ / (6 ρ) on each meter. For 10 µm of copper it is 10⁻⁵ of Z4 at the same field.

## Z7. The two tapes of a turn

The two tapes lie face to face, their superconducting layers h = 80 µm apart, and are joined at the coil's ends. The loop between them links only a field along the face. Its inductance is μ0 h / w = 3.4 × 10⁻⁸ H on each meter. A coil of 165 turns of 29 m is 4.8 km: 1.6 × 10⁻⁴ H. With joints of 10⁻⁷ ohm [ASSUMED] the loop's time is 1,600 s, far longer than a cycle. So the loop keeps a changing field out by a current ΔI = B w / μ0, which adds to one tape and subtracts from the other, and the heat in the joints is ΔI² × 2 × 10⁻⁷ ohm.

In the tool's winding (one side of a coil alone, the two tapes of each turn with the same current) the field between the two tapes is zero by symmetry, so ΔI = 0. If another coil's side lay face to face on this one, its field along the face would be μ0 I / (2p), p = 4.06 mm from turn to turn, and ΔI = I w / (2p) = 0.37 I. The heat stays at microwatts to milliwatts. The current no longer divides evenly.

## Z8. The inverter's harmonics

The unshielded loss (Z4) goes as the mean square of dB/dt, which is the mean square of dI/dt = V_coil / L_coil. For a sine of peak V the mean square of the voltage is V²/2. A two-level inverter with no filter puts ±V_dc/2 on the coil at every moment: mean square V_dc²/4. With m = V / (V_dc/2) ≤ 1 the loss is 2 / m² times the sine's. A converter of n levels switches between neighboring levels V_step apart; the mean square of the ripple is about V_step²/6, and with V = (n − 1) V_step / 2 that adds (4/3) / (n − 1)² of the sine's: 33% for 3 levels, 8% for 5, 2% for 9. With the shielding of Z5 the rule is not the same; [M50] gives up to 90% more loss in the normal metal for a third harmonic of 5%.

## Checks

| Check | Result |
|---|---|
| Table 9.1 as a set by model 1 against the book's design with nothing put in | 368.0 days and 401 N both |
| The book's design by model 1 at 8, 12, 16, 20, 24 MW, the tool as it is, against Table 9.4 (536, 368, 339, 337, 337) | 536.4, 368.0, 338.7, 337.3, 337.3 days |
| Model 1's slip of most thrust by Z1 against a search with the tool's function | 38.5, 23.4, 14.9, 10.3, 8.2 m/s against 38.5, 23.3, 14.8, 10.2, 8.3 |
| Model 1's most thrust, 12.5 m over 100 m, by Z1 against the tool's function | 17.1 against 17.07 |
| The long runs of the book's design at 16 and 24 MW against Table 9.4's 339 and 337 days | 338.7 and 337.3 |
| Z5's factor at high field | 0.997 at 100 B_c |
| Z4 for one tape in 10 mT at 362 Hz, against summing E² over the width and the cycle by numbers | 0.008258 W on each meter both ways |
| Z5's E = √(x² − b²) dB/dt, against differences of Brandt and Indenbom's field at 10, 30 and 90 mT | Within 1.7% of the half-width, at the flux front, where the field has a kink |
| Four long runs with a held thrust at 36 and 48 MW | Stopped by the tool's own check of the site's power; reported as such |
| Round 56's long runs of sets A and B read again by this round's tool | 403.9 and 422.6 days |
| `tests/test_reference_values.py` before and after | 32 passed, 11 skipped |
