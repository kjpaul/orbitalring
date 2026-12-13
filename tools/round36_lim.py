#!/usr/bin/env python3
"""
Round 36: the operating point of one LIM site after the deployment, at the full relative
speed between cable and casing (8,846.9 m/s), for a thrust that is asked for.

Everything physical is computed by the repository's own functions (lim_physics.py,
lim_hysteresis.py through lim_config.py) with lim_config.py's parameters.  Three things
could not be imported, because lim_simulation.py has them inline in its run loop and not
as functions, and are restated here line for line:
  1. the slip rule of SLIP_RULE "optimal" (lim_simulation.py lines 345 to 351 and 370 to
     371): the slip speed is the plate's thrust-optimal slip speed, found by
     lim_physics.optimal_slip_speed for the cable temperature rounded to 2 K;
  2. the order of the calls that make the operating point (lines 381 to 461);
  3. the power sum (lines 465 to 466): p_lim = (p_thrust + p_eddy + p_hyst) / LIM_EFF,
     site_power = (LIMS_PER_SITE * p_lim + p_cryo) / INV_EFF.

What the simulation does not have, and what this file does about it:
  - a thrust set point.  The simulation always runs at the largest current its limits
    allow.  Here the coil current is solved so that the model's thrust equals the thrust
    asked for, at the slip speed of rule 1 (the slip the simulation holds at the end of
    the deployment, and the one that needs the least current for a given thrust).
  - braking.  lim_physics.calc_thrust returns 0 for a slip frequency of zero or less and
    calc_eddy_loss_from_thrust returns 0 for a slip speed of zero or less.  The model has
    no notion of braking or of power returned.  With braking=True this file uses the
    mirror image of the motoring point (the wave slower than the plate by the same slip
    speed, the same thrust for the same current with the sign turned, the same plate
    heat) and returns the power through the same two efficiency factors.  That mirror is
    an assumption of this file [ASSUMED], not a result of the repository's model.
  - a plate temperature with a heat capacity.  The model's cable temperature is a steady
    radiation balance.  burst_heat() gives the energy from the model's powers, and a
    temperature rise from the model's plate mass and specific heat with no heat leaving
    the plates; that last division is this file's arithmetic, not a model function.

Two configurations are printed:
  "default"  lim_config.py as it stands (208 turns, 8 MW per site);
  "design"   lim_config.configure(N_TURNS=165, MAX_SITE_POWER=12e6), the book's
             deployment (run_all.py, LIM_DESIGN) and the run that the figure 1.605 N/m
             (71.4 MN around the ring) was read from.

Run: python tools/round36_lim.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import lim_config as cfg
import lim_physics as phys

V_REL_FULL = 8846.9                      # m/s, cable against casing after the deployment
CONFIGS = {
    "default": dict(N_TURNS=cfg.N_TURNS, MAX_SITE_POWER=cfg.MAX_SITE_POWER),
    "design": dict(N_TURNS=165, MAX_SITE_POWER=12e6),
}
THRUSTS = (50.0, 100.0, 227.0, 350.0, 500.0, 803.0, 1000.0, 1356.0)   # N per site


def use_config(name):
    """Set lim_config to one of CONFIGS ("default" or "design") and return the name."""
    cfg.configure(**CONFIGS[name])
    return name


def _check_mode():
    """Stop if lim_config is not in the thermal mode this file restates (eddy heat to the cable, two-node model)."""
    if not cfg.EDDY_HEAT_TO_CABLE or cfg.WARM_THERMAL_MODEL != "two_node":
        raise SystemExit("round36_lim.py restates the default thermal mode only (EDDY_HEAT_TO_CABLE, two_node)")


def _cable_temperature(p_eddy_lim):
    """The model's steady cable and wall temperatures (K) with p_eddy_lim (W) of plate heat per LIM at every site of the ring."""
    return phys.calc_two_node_thermal(
        p_eddy_lim, cfg.LIMS_PER_SITE, cfg.LIM_SITES, cfg.CABLE_EMISSIVITY, cfg.CABLE_RADIATING_AREA_PER_M,
        cfg.CASING_WALL_EMISSIVITY, cfg.WARM_RADIATOR_AREA_PER_M, cfg.WARM_RADIATOR_EMISSIVITY, cfg.Q_ABSORBED_PER_M)


def _slip_speed(temp_K, v_rel, params):
    """The slip speed (m/s) of SLIP_RULE "optimal" when a limit binds, as lim_simulation.py lines 345 to 351 and 370 to 371 set it."""
    t_key = round(temp_K / 2.0)
    v_opt = phys.optimal_slip_speed(2.0 * t_key, params, cfg.V_SLIP_MIN, cfg.V_SLIP_MAX, cfg.THRUST_MODEL)
    s = max(1e-4, min(cfg.SLIP_RATIO_NORMAL, v_opt / max(v_rel + v_opt, 1.0)))
    v_slip = (s / (1.0 - s)) * max(v_rel, 0.0)
    return max(cfg.V_SLIP_MIN, min(cfg.V_SLIP_MAX, v_slip))


def lim_point(thrust_site, v_rel=V_REL_FULL, braking=False, temp_K=None):
    """The operating point of ONE SITE (all its LIMs together) at a thrust of thrust_site newtons between casing and cable.

    thrust_site  N per site, the size of the thrust (positive for motoring and for braking)
    v_rel        m/s, cable against casing
    braking      False: the LIMs push the cable faster against the casing (the deployment's direction).
                 True: they slow it.  The repository's model has no braking; see the module text [ASSUMED].
    temp_K       None: the plate is at the model's steady cable temperature for this thrust held at every site.
                 A number: the plate is held at that temperature (a short burst from a known state).

    Returns a dict.  Powers in W, per site unless the key says per LIM.  p_elec_site_W is the electrical power the site
    draws; negative means power returned.  limits_exceeded lists the model's limits that this point breaks."""
    _check_mode()
    params = cfg.get_physics_params()
    n = cfg.LIMS_PER_SITE
    f_lim = abs(thrust_site) / n
    sign = -1.0 if braking else 1.0

    # the slip, the current and the plate heat, repeated until the steady cable temperature agrees with them
    temp = temp_K if temp_K is not None else _cable_temperature(0.0)[0]
    v_slip = i_peak = p_eddy = 0.0
    for _ in range(40):
        v_slip = _slip_speed(temp, v_rel, params)
        v_wave = v_rel + sign * v_slip
        f_slip = phys.calc_slip_frequency(v_slip, cfg.TAU_P)
        f_supply = phys.calc_supply_frequency(v_wave, cfg.TAU_P)
        f_ref = phys.calc_thrust(f_slip, f_supply, 100.0, temp, params, cfg.THRUST_MODEL)     # N per LIM at 100 A
        i_peak = 100.0 * (f_lim / f_ref) ** 0.5 if f_lim > 0 else 0.0                          # the thrust goes as the current squared
        p_eddy = phys.calc_eddy_loss_from_thrust(v_slip, f_lim)                                # W per LIM, thrust x slip speed
        if temp_K is not None:
            break
        temp_new = _cable_temperature(p_eddy)[0]
        if abs(temp_new - temp) < 1e-3:
            temp = temp_new
            break
        temp = temp_new
    thrust_check = phys.calc_thrust(f_slip, f_supply, i_peak, temp, params, cfg.THRUST_MODEL)
    t_cable, t_wall = _cable_temperature(p_eddy)

    b_plate = phys.calc_b_field_at_plate(i_peak, cfg.N_TURNS, cfg.W_COIL, cfg.GAP)
    b_coil = phys.calc_b_field_in_coil(i_peak, cfg.N_TURNS, cfg.W_COIL)
    volts = phys.calc_coil_voltage(i_peak, f_supply, b_coil, cfg.A_COIL, cfg.N_TURNS)
    p_hyst = phys.calc_hysteresis_power(f_supply, i_peak, params, cfg.NORRIS_HYSTERESIS, cfg.HYSTERESIS_MODEL) if i_peak > 0 else 0.0
    p_thrust = phys.calc_thrust_power(f_lim, v_rel)                                            # W per LIM
    delta_pass = phys.calc_cable_local_temperature(p_eddy, v_rel, cfg.L_ACTIVE, cfg.LIM_SPACING, cfg.PLATE_DENSITY,
                                                   cfg.T_PLATE, cfg.W_PLATE, cfg.PLATE_CP)

    # the cold side: the hysteresis of the windings, the leak through the coils' insulation, the levitation coils' share
    # (the simulation passes the cable temperature as its own reference, so that share is 5 W/m2 x area at any temperature)
    q_lev = phys.calc_levitation_coil_heat(temp, cfg.LEV_COIL_AREA_PER_SITE, cfg.LEV_COIL_MLI_HEAT_FLUX_REF, temp)
    q_cold = phys.calc_cryo_heat_load(p_eddy, p_hyst, n, cfg.Q_ABSORBED_PER_SITE, True, cfg.Q_COIL_ENVIRONMENT, q_lev)
    q_standing = phys.calc_cryo_heat_load(0.0, 0.0, n, cfg.Q_ABSORBED_PER_SITE, True, cfg.Q_COIL_ENVIRONMENT, q_lev)
    cop = phys.calc_cryo_cop(cfg.T_LN2_BOIL, cfg.T_RADIATOR_HOT, cfg.CRYO_EFF)
    p_cryo = phys.calc_cryo_power(q_cold, cfg.T_LN2_BOIL, cfg.T_RADIATOR_HOT, cfg.CRYO_EFF)
    p_cryo_standing = phys.calc_cryo_power(q_standing, cfg.T_LN2_BOIL, cfg.T_RADIATOR_HOT, cfg.CRYO_EFF)

    if not braking:
        # lim_simulation.py lines 465 and 466
        p_lim = (p_thrust + p_eddy + p_hyst) / cfg.LIM_EFF
        p_site = (n * p_lim + p_cryo) / cfg.INV_EFF
        loss_lim_eff = n * p_lim * (1.0 - cfg.LIM_EFF)
        loss_inv = p_site * (1.0 - cfg.INV_EFF)
    else:
        # [ASSUMED] the mirror: the plate heat comes out of the mechanical power, the hysteresis out of what is left,
        # and the two efficiency factors apply to the power on its way back; the cryo plant draws as before
        p_lim = -(p_thrust - p_eddy - p_hyst) * cfg.LIM_EFF
        p_back = -n * p_lim * cfg.INV_EFF
        p_site = p_cryo / cfg.INV_EFF - p_back
        loss_lim_eff = n * (p_thrust - p_eddy - p_hyst) * (1.0 - cfg.LIM_EFF)
        loss_inv = -n * p_lim * (1.0 - cfg.INV_EFF) + p_cryo * (1.0 / cfg.INV_EFF - 1.0)

    limits = []
    if i_peak > cfg.I_TARGET * (1 + 1e-9):
        limits.append("current %.1f A over the cap %.1f A" % (i_peak, cfg.I_TARGET))
    if volts > cfg.VOLTS_MAX * (1 + 1e-9):
        limits.append("voltage %.1f kV over %.0f kV" % (volts / 1e3, cfg.VOLTS_MAX / 1e3))
    if abs(p_site) > cfg.MAX_SITE_POWER * (1 + 1e-9):
        limits.append("site power %.2f MW over %.0f MW" % (abs(p_site) / 1e6, cfg.MAX_SITE_POWER / 1e6))
    if t_cable + delta_pass > cfg.T_MAX_PLATE:
        limits.append("plate %.0f K over %.0f K" % (t_cable + delta_pass, cfg.T_MAX_PLATE))
    notes = []
    q_table = params.get("q_table")
    if q_table is not None and i_peak > q_table["I"][-1]:
        notes.append("hysteresis table ends at %.0f A, extrapolated as the current squared" % q_table["I"][-1])
    if abs(thrust_check - f_lim) > 1e-6 * max(f_lim, 1.0):
        notes.append("thrust not met: model gives %.3f N per LIM" % thrust_check)

    return dict(
        mode="braking" if braking else "motoring", thrust_site_N=abs(thrust_site), thrust_per_m_N=abs(thrust_site) / cfg.LIM_SPACING,
        thrust_per_lim_N=f_lim, lims_per_site=n, v_rel_m_s=v_rel,
        v_slip_m_s=v_slip, slip_ratio=phys.calc_slip_ratio(v_slip, v_rel), f_slip_Hz=f_slip, f_supply_Hz=f_supply,
        v_wave_m_s=v_wave, i_coil_A=i_peak, volts_V=volts, b_plate_T=b_plate, b_coil_T=b_coil,
        p_mech_W=n * p_thrust, p_eddy_plate_W=n * p_eddy, p_hyst_cold_W=n * p_hyst,
        q_cold_total_W=q_cold, q_cold_standing_W=q_standing, cryo_cop=cop,
        p_cryo_W=p_cryo, p_cryo_standing_W=p_cryo_standing, p_cryo_for_hyst_W=p_cryo - p_cryo_standing,
        loss_lim_eff_W=loss_lim_eff, loss_inverter_W=loss_inv, p_lim_elec_W=p_lim, p_elec_site_W=p_site,
        t_cable_steady_K=t_cable, t_wall_steady_K=t_wall, t_plate_used_K=temp, dT_one_pass_K=delta_pass,
        limits_exceeded=limits, notes=notes)


def max_thrust_site(v_rel=V_REL_FULL, braking=False):
    """The largest thrust per site (N) at v_rel that breaks none of the model's limits, by bisection on lim_point, and the
    limit that the next newton breaks.  The slip is the rule's; a different slip could move a power-limited figure a little."""
    lo, hi = 0.0, 1.0
    while not lim_point(hi, v_rel, braking)["limits_exceeded"]:
        lo, hi = hi, 2.0 * hi
        if hi > 1e7:
            return hi, "none found"
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if lim_point(mid, v_rel, braking)["limits_exceeded"]:
            hi = mid
        else:
            lo = mid
    return lo, "; ".join(lim_point(hi * 1.001, v_rel, braking)["limits_exceeded"])


def burst_heat(thrust_site, seconds, v_rel=V_REL_FULL, braking=False):
    """The heat of a burst of thrust_site newtons per site for `seconds` seconds, from the model's powers at that point.

    From the model: the energy into the reaction plates and into the cold windings (J per site), the compressor energy for
    the cold part at the model's COP, the steady cable temperature the model would give if the thrust were held for ever at
    every site, and the rise of the plate in one pass under a LIM.
    This file's own arithmetic [ASSUMED]: dT_plate_no_loss_K, the plate energy over the mass and specific heat of the
    reaction plates in one site spacing (2 x N_PLATES_PER_SIDE x M_LIM_PLATE x LIM_SPACING, PLATE_CP), with no heat
    radiated and none passed to the cable.  The model has no heat capacity for the cable itself.
    The plate is taken at the steady temperature of zero thrust, the state before the burst."""
    t0 = _cable_temperature(0.0)[0]
    pt = lim_point(thrust_site, v_rel, braking, temp_K=t0)
    steady = lim_point(thrust_site, v_rel, braking)
    m_plates = 2 * cfg.N_PLATES_PER_SIDE * cfg.M_LIM_PLATE * cfg.LIM_SPACING
    e_plate = pt["p_eddy_plate_W"] * seconds
    e_hyst = pt["p_hyst_cold_W"] * seconds
    return dict(
        thrust_site_N=abs(thrust_site), seconds=seconds, mode=pt["mode"],
        e_plate_J=e_plate, e_stator_hyst_J=e_hyst, e_compressor_for_hyst_J=e_hyst / pt["cryo_cop"],
        e_mech_J=pt["p_mech_W"] * seconds, e_elec_site_J=pt["p_elec_site_W"] * seconds,
        plate_mass_per_site_kg=m_plates, plate_cp_J_kgK=cfg.PLATE_CP,
        dT_plate_no_loss_K=e_plate / (m_plates * cfg.PLATE_CP),
        t_cable_before_K=t0, t_cable_steady_if_held_K=steady["t_cable_steady_K"], dT_one_pass_K=pt["dT_one_pass_K"],
        limits_exceeded=pt["limits_exceeded"])


def _row(p):
    """One line of the table for the point p."""
    lim = "; ".join(p["limits_exceeded"] + p["notes"]) or "-"
    return ("%-8s %7.0f %6.3f %7.1f %7.1f %6.1f %6.3f %6.2f %8.0f %8.2f %8.0f %7.2f %8.1f %7.1f %7.0f %7.0f %8.3f %6.1f  %s"
            % (p["mode"], p["thrust_site_N"], p["thrust_per_m_N"], p["i_coil_A"], p["volts_V"] / 1e3, p["v_slip_m_s"],
               p["f_slip_Hz"], p["f_supply_Hz"], p["p_mech_W"] / 1e3, p["p_eddy_plate_W"] / 1e3, p["p_hyst_cold_W"],
               p["q_cold_total_W"] / 1e3, p["p_cryo_W"] / 1e3, p["p_cryo_for_hyst_W"] / 1e3, p["loss_lim_eff_W"] / 1e3,
               p["loss_inverter_W"] / 1e3, p["p_elec_site_W"] / 1e6, p["t_cable_steady_K"], lim))


HEAD = ("%-8s %7s %6s %7s %7s %6s %6s %6s %8s %8s %8s %7s %8s %7s %7s %7s %8s %6s  %s"
        % ("mode", "N/site", "N/m", "I A", "kV", "slip", "f_slip", "f_sup", "mech kW", "plate kW", "hyst W", "cold kW",
           "cryo kW", "of hyst", "LIMeff", "inv kW", "elec MW", "T_cab", "limits exceeded"))


def print_config(name):
    """Print the configuration, the largest thrust at full speed, the table and the burst examples for one configuration."""
    use_config(name)
    c = cfg
    ring_m = c.LIM_SITES * c.LIM_SPACING
    print("=" * 150)
    print("CONFIGURATION %s: N_TURNS %d, MAX_SITE_POWER %.0f MW, LIMS_PER_SITE %d, LIM_SITES %d, LIM_SPACING %.0f m, VOLTS_MAX %.0f kV, "
          "I_TARGET %.1f A (I_C %.1f A), T_MAX_PLATE %.0f K" % (name, c.N_TURNS, c.MAX_SITE_POWER / 1e6, c.LIMS_PER_SITE, c.LIM_SITES,
                                                             c.LIM_SPACING, c.VOLTS_MAX / 1e3, c.I_TARGET, c.I_C, c.T_MAX_PLATE))
    print("  thrust model %d, slip rule %s, hysteresis model %s, plate %s %.0f mm, LIM_EFF %.2f, INV_EFF %.2f, cryo COP %.5f (%.1f K to %.0f K at %.0f%% of Carnot)"
          % (c.THRUST_MODEL, c.SLIP_RULE, c.HYSTERESIS_MODEL, c.PLATE_MATERIAL, c.T_PLATE * 1e3, c.LIM_EFF, c.INV_EFF,
             phys.calc_cryo_cop(c.T_LN2_BOIL, c.T_RADIATOR_HOT, c.CRYO_EFF), c.T_LN2_BOIL, c.T_RADIATOR_HOT, c.CRYO_EFF * 100))
    for braking in (False, True):
        f, why = max_thrust_site(V_REL_FULL, braking)
        p = lim_point(f, V_REL_FULL, braking)
        print("  largest thrust at %.1f m/s, %s: %.1f N per site (%.1f N per LIM) = %.3f N/m = %.2f MN around the ring; current %.1f A, %.1f kV, "
              "site power %.3f MW; the next limit: %s" % (V_REL_FULL, p["mode"], f, f / c.LIMS_PER_SITE, f / c.LIM_SPACING,
                                                        f * c.LIM_SITES / 1e6, p["i_coil_A"], p["volts_V"] / 1e3, p["p_elec_site_W"] / 1e6, why))
    # what the thrust would be if the current cap were the only limit (the voltage and the power set aside)
    p0 = lim_point(100.0, V_REL_FULL)
    f_cap = 100.0 * (c.I_TARGET / p0["i_coil_A"]) ** 2
    pc = lim_point(f_cap, V_REL_FULL)
    print("  at the current cap %.1f A alone: %.0f N per site = %.2f N/m = %.1f MN; that point needs %.0f kV and %.1f MW per site"
          % (c.I_TARGET, f_cap, f_cap / c.LIM_SPACING, f_cap * c.LIM_SITES / 1e6, pc["volts_V"] / 1e3, pc["p_elec_site_W"] / 1e6))
    print("  standing load with no thrust: cold load %.2f kW per site, compressor %.1f kW, site draw %.3f MW; steady cable temperature %.1f K"
          % (p0["q_cold_standing_W"] / 1e3, p0["p_cryo_standing_W"] / 1e3, lim_point(0.0)["p_elec_site_W"] / 1e6, _cable_temperature(0.0)[0]))
    print()
    print("  Per site at v_rel %.1f m/s (ring length used for N/m: site spacing %.0f m; %d sites x %.0f m = %.0f km)" % (V_REL_FULL, c.LIM_SPACING, c.LIM_SITES, c.LIM_SPACING, ring_m / 1e3))
    print("  " + HEAD)
    for braking in (False, True):
        for f in THRUSTS:
            print("  " + _row(lim_point(f, V_REL_FULL, braking)))
    print("  columns: slip m/s; f_slip, f_sup Hz; mech = thrust x v_rel; plate = eddy heat in the reaction plates; hyst = hysteresis in the cold windings;")
    print("  cold = all heat the cryo plant lifts (hysteresis + coil leak + levitation coil share); cryo = compressor power for it; of hyst = the part of")
    print("  the compressor power that the hysteresis adds; LIMeff, inv = the model's blanket 5 and 10 percent losses (kW), which it sends nowhere as heat;")
    print("  elec = electrical power the site draws (negative: returned); T_cab = the model's steady cable temperature (K) with every site at this thrust.")
    print("  braking rows are this file's mirror of the motoring point [ASSUMED]; the repository's model has no braking.")
    print()
    print("  Bursts (plate taken at the zero-thrust steady temperature; dT no loss = plate energy / (plate mass in 500 m x cp), this file's arithmetic):")
    print("  %-34s %9s %12s %12s %14s %12s %12s %14s  %s" % ("burst", "N/site", "plate MJ", "stator MJ", "compressor MJ", "dT no loss K", "dT 1 pass K", "steady T if held", "limits exceeded"))
    for label, total, secs in (("71 MN around the ring, 600 s", 71e6, 600.0), ("803 N per site, 600 s", 803.0 * c.LIM_SITES, 600.0),
                               ("20 MN around the ring, 3 hours", 20e6, 10800.0)):
        b = burst_heat(total / c.LIM_SITES, secs)
        print("  %-34s %9.1f %12.3f %12.4f %14.2f %12.4f %12.2e %12.1f K    %s"
              % (label, b["thrust_site_N"], b["e_plate_J"] / 1e6, b["e_stator_hyst_J"] / 1e6, b["e_compressor_for_hyst_J"] / 1e6,
                 b["dT_plate_no_loss_K"], b["dT_one_pass_K"], b["t_cable_steady_if_held_K"], "; ".join(b["limits_exceeded"]) or "-"))
    print("  plate mass in one site spacing %.0f kg (2 x %d plate(s) x %.0f kg/m x %.0f m), cp %.0f J/kg K"
          % (2 * c.N_PLATES_PER_SIDE * c.M_LIM_PLATE * c.LIM_SPACING, c.N_PLATES_PER_SIDE, c.M_LIM_PLATE, c.LIM_SPACING, c.PLATE_CP))
    print()


def print_max_table():
    """The largest thrust at full speed for the turns and site powers the repository's runs use, and the limit that sets it."""
    print("=" * 150)
    print("LARGEST THRUST AT %.1f m/s, MOTORING, BY TURNS AND SITE POWER CAP (the slip of the rule; no limit of the model exceeded)" % V_REL_FULL)
    print("  %7s %8s %10s %8s %8s %8s %8s %9s  %s" % ("N_TURNS", "cap MW", "N/site", "N/m", "MN ring", "I A", "kV", "site MW", "the limit that sets it"))
    for n_turns, p_cap in ((208, 8e6), (208, 12e6), (165, 8e6), (165, 12e6), (165, 16e6)):
        cfg.configure(N_TURNS=n_turns, MAX_SITE_POWER=p_cap)
        f, why = max_thrust_site(V_REL_FULL)
        p = lim_point(f, V_REL_FULL)
        print("  %7d %8.0f %10.1f %8.3f %8.2f %8.1f %8.1f %9.3f  %s" % (n_turns, p_cap / 1e6, f, f / cfg.LIM_SPACING, f * cfg.LIM_SITES / 1e6,
                                                                    p["i_coil_A"], p["volts_V"] / 1e3, p["p_elec_site_W"] / 1e6, why))
    print()


def print_check():
    """Set this file's point beside the last line of the design run's log (165 turns, 12 MW, rising radius)."""
    use_config("design")
    p = lim_point(2 * 401.21988788741226, 8846.962875722178)
    print("=" * 150)
    print("CHECK against the end of runs/rising_radius_design_165/ch9_optimal/L2_N165_P12MW (rising_radius_summary.json and the log's 'final' row):")
    print("  thrust per LIM 401.22 N at v_rel 8,846.96 m/s set here; then this file against the log:")
    for label, mine, theirs in (
            ("coil current A", p["i_coil_A"], 104.73183876166785), ("coil voltage kV", p["volts_V"] / 1e3, 99.99999999947261),
            ("slip speed m/s", p["v_slip_m_s"], 36.7), ("supply frequency Hz", p["f_supply_Hz"], 44.41847568701594),
            ("slip percent", p["slip_ratio"] * 100, 0.41348063942332414), ("plate eddy heat per LIM kW", p["p_eddy_plate_W"] / 2e3, 14.74),
            ("hysteresis per LIM kW", p["p_hyst_cold_W"] / 2e3, 2.89), ("thrust power per LIM MW", p["p_mech_W"] / 2e6, 3.55),
            ("cryo power per site MW", p["p_cryo_W"] / 1e6, 1.7271846210986128), ("site power MW", p["p_elec_site_W"] / 1e6, 10.26342539269138),
            ("total thrust MN", p["thrust_site_N"] * cfg.LIM_SITES / 1e6, 71.3738), ("thrust N/m", p["thrust_per_m_N"], 71.3738e6 / 44473246.4)):
        print("    %-28s %12.4f   log %12.4f" % (label, mine, theirs))
    print()


def print_doubts():
    """Print the model's own numbers that bear on whether its thrust formula applies at full speed."""
    use_config("design")
    c = cfg
    p = lim_point(803.0, V_REL_FULL)
    t_under = c.L_ACTIVE / V_REL_FULL                         # the time lim_physics.calc_cable_local_temperature uses
    rho = phys.calc_resistivity(p["t_plate_used_K"], c.PLATE_RHO_293K, c.PLATE_ALPHA, c.PLATE_MATERIAL)
    d_eff = phys.calc_effective_plate_depth(p["f_slip_Hz"], p["t_plate_used_K"], c.T_PLATE, c.PLATE_RHO_293K, c.PLATE_ALPHA,
                                            c.PLATE_MATERIAL, c.V_SLIP_MIN, c.TAU_P)
    r_loop = rho * c.TAU_P / (d_eff * c.W_COIL)               # the loop resistance as written inside calc_thrust_model1 (copied, it is not a function)
    l_loop = phys.calc_loop_inductance(c.TAU_P, c.W_COIL)
    l_coil = phys.MU0 * c.N_TURNS ** 2 * c.TAU_P              # volts / (omega I) of calc_coil_voltage with calc_b_field_in_coil
    print("=" * 150)
    print("NUMBERS THAT BEAR ON THE MODEL AT FULL SPEED (design configuration, 803 N per site):")
    print("  a piece of plate is under one LIM (%.0f m) for %.4f s; the slip period is %.2f s (slip frequency %.4f Hz), so it sees %.4f of a slip cycle;"
          % (c.L_ACTIVE, t_under, 1 / p["f_slip_Hz"], p["f_slip_Hz"], t_under * p["f_slip_Hz"]))
    print("  the eddy loop of thrust model 1 has R %.3e ohm and L %.3e H, L/R = %.2f s, %.0f times the time under the LIM;"
          % (r_loop, l_loop, l_loop / r_loop, l_loop / r_loop / t_under))
    print("  model 1 is a steady alternating-current formula in the slip frequency alone, with no term for the plate entering and leaving the LIM.")
    print("  the coil voltage of the model is omega x N x (mu0 N I / w) x (tau_p x w): the coil's own flux, %.3f H per coil here; at %.2f Hz and %.1f A that is %.1f kV."
          % (l_coil, p["f_supply_Hz"], p["i_coil_A"], 2 * 3.141592653589793 * p["f_supply_Hz"] * l_coil * p["i_coil_A"] / 1e3))
    print("  the simulation's controller moves the current by at most 0.1 A per second and the slip with a 15 day time constant (lim_simulation.py lines 289 to 291).")
    print()


def main():
    """Print the configurations' tables, the check against the design run's log, and the numbers behind the doubts."""
    for name in ("default", "design"):
        print_config(name)
    print_max_table()
    print_check()
    print_doubts()
    use_config("default")


if __name__ == "__main__":
    main()
