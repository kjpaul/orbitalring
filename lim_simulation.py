#!/usr/bin/env python3
"""
Linear induction motor deployment of the ring: months of decelerating the cable against the casing with LIM sites around the ring, with the power, thermal and current limits.
Book: Orbital Ring Engineering, Volume I: Chapter 3 (deployment time; Section 3.1, the prograde comparison), Chapter 9 (named, with its command lines), Chapter 8 (demand).
Run: python lim_simulation.py [options, see --help]; the 16 MW case is in run_all.py
Environment: ORBITAL_RING_ALT_KM, ORBITAL_RING_CABLE, ORBITAL_RING_HW_KGM (the ring, through ring_altitude.py); ORBITAL_RING_OUT (output folder, default runs)

LIM Deployment Simulation - Main simulation loop and plotting

This is the main entry point for the orbital ring deployment simulation.

Usage:
    python lim_simulation.py [--model=N] [--thermal=cable|cryo] [graph_options]
    
    --model=1  Narrow plate eddy current (default)
    --model=2  Goodness factor model (Laithwaite)
    --model=3  Slip × pressure (theoretical maximum)
    --model=4  The plate by a field calculation with the coils as they are wound (round 55; reads data/lim_field_tables/, made by
               tools/lim_field_table.py for the plate and the coil of lim_config.py)
    
    --thermal=cable  Eddy heat goes to cable
    --thermal=cryo   Eddy heat goes to cryogenic system (default)

    --rising-radius  (or ORBITAL_RING_RISING=1) the ring's radius as a state variable: built unstressed at r0 = R / (1 + sigma/E),
                     angular momentum conserved, the anchors hold the casing in the final tensioning (rising_radius.py, 2026-11-06)

Reference: "Orbital Ring Engineering" by Paul G de Jong
"""

import sys
import datetime
import math
import matplotlib.pyplot as plt

try:
    import tabulate
    HAS_TABULATE = True
except ImportError:
    HAS_TABULATE = False
    print("Warning: tabulate not installed. Tables will be simplified.")

# Import configuration and physics modules
import lim_config as cfg
import ring_altitude as ring
import lim_physics as phys
import rising_radius as rrad


# =============================================================================
# DATA COLLECTION
# =============================================================================

data_current = []
data_voltage = []
data_v_slip = []
data_slip_ratio = []
data_f_slip = []
data_thrust = []
data_thrust_power = []
data_v_rel = []
data_b_field = []
data_p_eddy = []
data_skin_depth_eff = []
data_skin_depth_calc = []
data_p_cryo = []
data_p_hyst = []
data_p_heat = []
data_p_lim = []
data_p_site = []
data_temp_plate = []
data_E_site = []
data_E_total = []
data_cable_temp = []
data_radiator_width = []
data_q_cryo_cold = []
data_wall_temp = []
data_warm_rad_width = []
# Deployment tension (Chapter 3, 2026-10-23): time in days, speeds in the launch frame, tension, casing net weight,
# cable excess force and cable stress, sampled with the other lists; the initial state is the first entry.
data_time = []
data_v_cable = []
data_v_casing = []
data_tension = []
data_casing_weight = []
data_cable_excess = []
data_stress = []


def clear_data():
    """Clear all data lists for a fresh run."""
    global data_current, data_voltage, data_v_slip, data_slip_ratio, data_f_slip
    global data_thrust, data_thrust_power, data_v_rel, data_b_field, data_p_eddy
    global data_skin_depth_eff, data_skin_depth_calc, data_p_cryo, data_p_hyst
    global data_p_heat, data_p_lim, data_p_site, data_temp_plate
    global data_E_site, data_E_total, data_cable_temp, data_radiator_width, data_q_cryo_cold
    global data_wall_temp, data_warm_rad_width
    global data_time, data_v_cable, data_v_casing, data_tension, data_casing_weight, data_cable_excess, data_stress
    
    data_current = []
    data_voltage = []
    data_v_slip = []
    data_slip_ratio = []
    data_f_slip = []
    data_thrust = []
    data_thrust_power = []
    data_v_rel = []
    data_b_field = []
    data_p_eddy = []
    data_skin_depth_eff = []
    data_skin_depth_calc = []
    data_p_cryo = []
    data_p_hyst = []
    data_p_heat = []
    data_p_lim = []
    data_p_site = []
    data_temp_plate = []
    data_E_site = []
    data_E_total = []
    data_cable_temp = []
    data_radiator_width = []
    data_q_cryo_cold = []
    data_wall_temp = []
    data_warm_rad_width = []
    data_time = []; data_v_cable = []; data_v_casing = []; data_tension = []; data_casing_weight = []; data_cable_excess = []; data_stress = []


# =============================================================================
# UTILITY FUNCTIONS
# =============================================================================

def make_month_ticks(data_list, total_time):
    """Generate x-axis tick positions and labels in months."""
    months = total_time / cfg.MONTH
    num_ticks = int(months) + 1
    n_points = len(data_list)
    
    tick_positions = [n_points * i / max(months, 1) for i in range(num_ticks)]
    tick_labels = [str(i) for i in range(num_ticks)]
    return tick_positions, tick_labels


# =============================================================================
# MAIN SIMULATION LOOP
# =============================================================================

def deployment_tension(v_cable, v_casing):
    """Cable tension, casing net weight, cable excess force and cable stress from the two speeds (launch frame, m/s):
    radial force balance per meter with both bodies at the ring radius (Chapter 3, Equation 3.5 with the casing at its
    current speed): T = m_rotor (v_c^2 - v_o^2) - m_load (g r - v_L^2).  Returns N/m-of-ring-tension (N), N/m, N/m, Pa."""
    g, r, v_o = ring.G_LOCAL, ring.R_ORBIT, cfg.V_ORBIT
    T = cfg.M_CABLE_M * (v_cable**2 - v_o**2) - cfg.M_LOAD_M * (g * r - v_casing**2)
    W = cfg.M_LOAD_M * (g - v_casing**2 / r)
    F = cfg.M_CABLE_M * (v_cable**2 / r - g)
    stress = T / (cfg.M_CABLE_STRUCTURAL / ring.RHO_CNT)
    return T, W, F, stress


def deployment_tension_closed_form(v_casing):
    """The closed form T = m_load (1 + k) x^2, x = v_o - v_L the casing's slowdown, k = m_load / m_rotor (section 2 of the
    2026-10-23 task file); equal to deployment_tension() when momentum is conserved."""
    x = cfg.V_ORBIT - v_casing
    return cfg.M_LOAD_M * (1.0 + cfg.M_LOAD_M / cfg.M_CABLE_M) * x * x


def run_deployment_simulation(v_slip_init, i_peak_init, thrust_model=1, eddy_to_cable=True, quick_mode=False, m_load=0.0, rising_radius=False):
    """Run the deployment simulation.
    
    Args:
        v_slip_init: Initial slip velocity (m/s)
        i_peak_init: Initial peak current (A)
        thrust_model: 1, 2, or 3
        eddy_to_cable: If True, eddy heat stays in cable
        quick_mode: If True, use larger time steps for faster execution
        rising_radius: If True, the ring's radius is a state variable (rising_radius.py); the LIM model is unchanged
    
    Returns:
        (param_string, success, total_time)
    """
    clear_data()
    
    # Time step configuration
    if quick_mode:
        dt1 = 10      # First day: 10s instead of 1s
        dt2 = 100     # Main phase: 100s instead of 10s
        dt3 = 500     # Late phase: 500s instead of 50s
        skip = cfg.SKIP_QUICK     # 50: collect data more frequently for smoother plots
    else:
        dt1 = cfg.DT1
        dt2 = cfg.DT2
        dt3 = cfg.DT3
        skip = cfg.SKIP
    
    # Get physics parameters
    params = cfg.get_physics_params()

    # Calculate cable mass if m_load > 999 kg/m
    if m_load > 999:
        cfg.M_CABLE_STRUCTURAL = ring.cable_mass_structural(m_load, cfg.M_HARDWARE)   # the quadratic of ring_altitude (its momentum constraint; the same as lim_physics.calc_cable_mass under ORBITAL_RING_QUADRATIC=fixed)
        cfg.M_LOAD_M = m_load
    else:
        """Session proofing"""
        cfg.M_CABLE_STRUCTURAL = cfg.M_CABLE_STRUCTURAL_DEFAULT
        cfg.M_LOAD_M = cfg.M_LOAD_M_DEFAULT

    cfg.M_CABLE_M = cfg.M_CABLE_STRUCTURAL + cfg.M_HARDWARE
    cfg.M_CABLE_TOTAL = cfg.M_CABLE_M * cfg.L_RING
    cfg.M_LOAD_TOTAL = cfg.M_LOAD_M * cfg.L_RING
    print(f"Cable mass M_CABLE_M={cfg.M_CABLE_M:.0f} kg/m for M_LOAD_M={cfg.M_LOAD_M:.0f} kg/m")

    # Rising radius (2026-11-06): the kinematics object, None in the default fixed-radius run
    rising = None
    if rising_radius:
        at_design = (cfg.M_LOAD_M == ring.M_LOAD_M and cfg.M_CABLE_STRUCTURAL == ring.M_CABLE_STRUCTURAL)
        rising = rrad.RisingRing(cfg.M_CABLE_M, cfg.M_LOAD_M, cfg.M_CABLE_STRUCTURAL, cfg.LIM_SITES, cfg.LIMS_PER_SITE, cfg.SIGMA_CABLE,
                                 v_cable_design=ring.V_CABLE if at_design else None, tension_design=ring.CABLE_TENSION if at_design else None)
        rising.print_build()

    # Print configuration
    print(f"VOLTS_MAX: {cfg.VOLTS_MAX/1000:.0f} kV")
    if cfg.SLIP_RULE == "both":
        print(f"SLIP_RULE: {cfg.SLIP_RULE} (the slip falls toward the reduced value at the voltage limit as at the power cap)")
    elif cfg.SLIP_RULE == "optimal":
        print(f"SLIP_RULE: {cfg.SLIP_RULE} (at the voltage limit or the power cap the slip goes to the plate's thrust-optimal slip speed, "
              f"{phys.optimal_slip_speed(300.0, cfg.get_physics_params(), cfg.V_SLIP_MIN, cfg.V_SLIP_MAX, thrust_model):.1f} m/s at 300 K, instead of the fixed {cfg.SLIP_RATIO_REDUCED*100:.1f} percent)")
    elif cfg.SLIP_RULE == "best":
        print("SLIP_RULE: best (the slip goes to the plate's thrust-optimal slip speed at all times)")
    v_slip_opt_cache = {}
    print(f"THRUST_MODEL: {thrust_model}", end=" ")
    model_names = {
        1: "(Narrow plate eddy current - geometry corrected)",
        2: "(Goodness factor - Laithwaite)",
        3: "(Slip × pressure - theoretical maximum)",
        4: "(The plate by a field calculation with the coils as they are wound, round 55)"
    }
    print(model_names.get(thrust_model, "(Unknown)"))
    if thrust_model == 4:
        print(f"  table {params['field_case']['name']}")
    print(f"T_PLATE: {cfg.T_PLATE * 1000:.1f} mm")
    print(f"EDDY_HEAT_TO_CABLE: {eddy_to_cable}")
    if eddy_to_cable:
        print(f"  → Eddy current heat stays in cable (equilibrium temperature mode)")
        if cfg.WARM_THERMAL_MODEL == "two_node":
            print(f"  → Two-node model: cable → casing wall → external radiators (thermosyphon)")
            print(f"  → Cable radiating area: {cfg.CABLE_RADIATING_AREA_PER_M:.1f} m²/m")
            print(f"  → External warm radiator: {cfg.WARM_RADIATOR_AREA_PER_M:.2f} m²/m (ε={cfg.WARM_RADIATOR_EMISSIVITY})")
        else:
            print(f"  → Legacy model: cable radiates to space (effective area = {cfg.CABLE_SURFACE_AREA_PER_M} m²/m)")
    else:
        print("  → Eddy current heat goes to cryogenic system")

    # Initialize max/min tracking
    max_min = {
        "volts_max": [0, 0, "", 0],
        "current_max": [0, 0, "", 0],
        "v_slip_max": [0, 0, "", 0],
        "p_cryo_max": [0, 0, "", 0],
        "p_eddy_max": [0, 0, "", 0],
        "p_hyst_max": [0, 0, "", 0],
        "p_heat_max": [0, 0, "", 0],
        "f_slip_max": [0, 0, "", 0],
        "f_supply_max": [0, 0, "", 0],
        "b_field_max": [0, 0, "", 0],
        "thrust_max": [0, 0, "", 0],
        "p_thrust_max": [0, 0, "", 0],
        "delta_t_max": [0, 0, "", 0],
        "plate_t_max": [0, 0, "", 0],
        "lim_power_max": [0, 0, "", 0],
        "site_power_max": [0, 0, "", 0],
        "cable_temp_max": [0, 0, "", 0],
        "radiator_width_max": [0, 0, "", 0],
        "q_cryo_cold_max": [0, 0, "", 0],
        "wall_temp_max": [0, 0, "", 0],
        "warm_rad_width_max": [0, 0, "", 0],
    }
    exit_msg = "PASSED"

    # Initialize state
    dt = dt1
    v_cable = cfg.V_ORBIT if rising is None else rising.v0
    v_casing = cfg.V_ORBIT if rising is None else rising.v0
    time = 0
    v_slip = v_slip_init
    i_peak = i_peak_init
    plate_temp = 70.0
    cable_temp = 70.0
    wall_temp = 70.0
    heatsink_area = 0

    # Controller state
    v_slip_cmd = v_slip
    i_peak_prev = i_peak
    site_power = 0.0
    volts = 0.0

    # Controller tuning
    CTRL_TAU = 15 * cfg.DAY
    DV_SLIP_MAX = 0.0001
    DI_MAX = 0.1
    if cfg.SLIP_RULE == "best":                               # round 55: this rule follows the plate within hours
        CTRL_TAU = 0.05 * cfg.DAY
        DV_SLIP_MAX = 0.01
    stall_mark = (0.0, 0.0)                                   # model 4 (round 55): the time and the relative speed of the last look for a stall

    # Energy accumulators
    E_site = 0.0
    E_total = 0.0

    # Deployment tension tracking (Chapter 3): the initial state, then every step
    T0, W0, F0, S0 = deployment_tension(v_cable, v_casing) if rising is None else rising.forces()
    data_time.append(0.0); data_v_cable.append(v_cable); data_v_casing.append(v_casing)
    data_tension.append(T0); data_casing_weight.append(W0); data_cable_excess.append(F0); data_stress.append(S0)
    T_prev, W_prev = T0, W0
    bcl = None
    if getattr(cfg, "BEARING_COLD_LOAD", ""):                # the bearing's cold load from the run's own weight series (round 9)
        import bearing_cold_load as _bcl
        bcl = _bcl.BearingColdLoad(cfg.BEARING_COLD_LOAD)
        print(f"Bearing cold load from {cfg.BEARING_COLD_LOAD}: the pump moves {bcl.rate_pump:.3f} A per day")
    dT_max = (0.0, 0.0); dW_max = (0.0, 0.0)              # peak rise rates (per second) and when
    T_diff_rel_max = 0.0; T_diff_abs_max = 0.0            # simulated against the closed form
    t_zero = None; t_stress = None                        # casing through zero speed; stress first at SIGMA_CABLE
    T_marks = {}                                          # tension and casing weight after 1, 10, 30, 100 days

    # Tracking
    sample_time = 0
    power_track = []
    month_count = 0

    param_str = f"τp={cfg.TAU_P}m, N={cfg.N_TURNS}, Gap={cfg.GAP*1000:.0f}mm, Spacing={cfg.LIM_SPACING:.0f}m, HTS width={cfg.HTS_TAPE_WIDTH_MM:.0f}mm, I_max={cfg.I_TARGET:.0f}A"

    # Print configuration
    print_parameters()
    print(f"Using Thrust Model {thrust_model}")
    print(f"Thermal Mode: {'cable' if eddy_to_cable else 'cryo'}")
    if quick_mode:
        print("Quick Mode: ENABLED (larger time steps, reduced accuracy)")


    # Main loop
    while (v_casing > cfg.V_GROUND_STATIONARY) if rising is None else rising.running():
        
        # Controller iterations for self-consistency
        for _ in range(10):
            v_rel = phys.calc_relative_velocity(v_cable, v_casing)

            # Predictive power control: the slip target falls from SLIP_RATIO_NORMAL to SLIP_RATIO_REDUCED as the site's margin
            # to its limit closes.  SLIP_RULE "both" (2026-11-07) counts the margin to the coil voltage limit as well as to the
            # power cap; "power" (the October rule) counts the power cap alone, so that a coil held at the voltage limit by its
            # current kept the normal slip while the power margin was wide, and with it less thrust per ampere.
            power_margin = 1.0 - (site_power / cfg.MAX_SITE_POWER)
            if cfg.SLIP_RULE in ("both", "optimal"):
                power_margin = min(power_margin, 1.0 - volts / cfg.VOLTS_MAX)
            MARGIN_COMFORTABLE = 0.15
            MARGIN_TIGHT = 0.05
            # the slip the rule lowers toward when a limit binds: the fixed SLIP_RATIO_REDUCED (power, both), or the plate's thrust-optimal
            # slip speed over the relative speed ("optimal", 2026-11-14; the speed is found for the plate's temperature, cached per 2 K)
            s_reduced = cfg.SLIP_RATIO_REDUCED
            if cfg.SLIP_RULE in ("optimal", "best"):
                t_key = round((cable_temp if eddy_to_cable else plate_temp) / 2.0)
                if thrust_model == 4:
                    # model 4 (round 41): the best slip speed depends on the plate's speed past the casing as well
                    t_key = (t_key, round(20.0 * math.log10(max(v_rel, 1.0))))
                    if t_key not in v_slip_opt_cache:
                        v_slip_opt_cache[t_key] = phys.optimal_slip_speed(2.0 * t_key[0], params, cfg.V_SLIP_MIN, cfg.V_SLIP_MAX, thrust_model, v_rel=max(v_rel, 1.0))
                elif t_key not in v_slip_opt_cache:
                    v_slip_opt_cache[t_key] = phys.optimal_slip_speed(2.0 * t_key, params, cfg.V_SLIP_MIN, cfg.V_SLIP_MAX, thrust_model)
                v_slip_opt = v_slip_opt_cache[t_key]
                s_reduced = max(1e-4, min(cfg.SLIP_RATIO_NORMAL, v_slip_opt / max(v_rel + v_slip_opt, 1.0)))

            if power_margin >= MARGIN_COMFORTABLE:
                s_target = cfg.SLIP_RATIO_NORMAL
            elif power_margin <= MARGIN_TIGHT:
                s_target = s_reduced
            else:
                t = (power_margin - MARGIN_TIGHT) / (MARGIN_COMFORTABLE - MARGIN_TIGHT)
                s_target = s_reduced + t * (cfg.SLIP_RATIO_NORMAL - s_reduced)

            # Current headroom factor
            current_ratio = i_peak / cfg.I_TARGET
            if current_ratio < 0.7:
                blend = min(1.0, max(0.0, (0.7 - current_ratio) / 0.2))
                s_target = s_target + blend * (s_reduced - s_target)

            if cfg.SLIP_RULE == "best":
                s_target = v_slip_opt / max(v_rel + v_slip_opt, 1e-6)
            s_target = max(1e-6, min(0.999, s_target))

            # Calculate target slip velocity
            v_slip_target = (s_target / (1.0 - s_target)) * max(v_rel, 0.0)
            v_slip_target = max(cfg.V_SLIP_MIN, min(cfg.V_SLIP_MAX, v_slip_target))

            # Smooth actuator response
            alpha = 1.0 - math.exp(-dt / max(CTRL_TAU, 1e-9))
            v_slip_cmd = v_slip_cmd + alpha * (v_slip_target - v_slip_cmd)
            max_step = DV_SLIP_MAX * dt
            v_slip_cmd = max(v_slip - max_step, min(v_slip + max_step, v_slip_cmd))
            v_slip = v_slip_cmd

            # Calculate operating point
            v_wave = v_rel + v_slip
            slip = phys.calc_slip_ratio(v_slip, v_rel)
            f_slip = phys.calc_slip_frequency(v_slip, cfg.TAU_P)
            f_supply = phys.calc_supply_frequency(v_wave, cfg.TAU_P)

            b_plate = phys.calc_b_field_at_plate(i_peak, cfg.N_TURNS, cfg.W_COIL, cfg.GAP)
            b_coil = phys.calc_b_field_in_coil(i_peak, cfg.N_TURNS, cfg.W_COIL)

            # Use cable temp for thrust calculation when eddy heat goes to cable
            calc_temp = cable_temp if eddy_to_cable else plate_temp
            thrust = phys.calc_thrust(f_slip, f_supply, i_peak, calc_temp, params, thrust_model)
            p_thrust = phys.calc_thrust_power(thrust, v_rel)

            volts = phys.calc_coil_voltage(i_peak, f_supply, b_coil, cfg.A_COIL, cfg.N_TURNS)

            p_eddy = phys.calc_plate_heat(f_slip, f_supply, i_peak, calc_temp, params, thrust_model, thrust, v_slip)
            p_hyst = phys.calc_hysteresis_power(f_supply, i_peak, params, cfg.NORRIS_HYSTERESIS, getattr(cfg, "HYSTERESIS_MODEL", None))
            p_heat = p_eddy + p_hyst

            # Temperature calculations depend on thermal mode
            if eddy_to_cable:
                if cfg.WARM_THERMAL_MODEL == "two_node":
                    cable_temp, wall_temp = phys.calc_two_node_thermal(
                        p_eddy, cfg.LIMS_PER_SITE, cfg.LIM_SITES,
                        cfg.CABLE_EMISSIVITY, cfg.CABLE_RADIATING_AREA_PER_M,
                        cfg.CASING_WALL_EMISSIVITY, cfg.WARM_RADIATOR_AREA_PER_M,
                        cfg.WARM_RADIATOR_EMISSIVITY, cfg.Q_ABSORBED_PER_M
                    )
                else:
                    # Legacy single-node model
                    cable_temp = phys.calc_cable_equilibrium_temperature(
                        p_eddy, cfg.LIMS_PER_SITE, cfg.LIM_SITES,
                        cfg.CABLE_EMISSIVITY, cfg.CABLE_SURFACE_AREA_PER_M,
                        cfg.Q_ABSORBED_PER_M
                    )
                    wall_temp = cable_temp  # Legacy: no separate wall temp
                
                temp_plate_avg = cable_temp
                delta_temp = phys.calc_cable_local_temperature(
                    p_eddy, v_rel, cfg.L_ACTIVE, cfg.LIM_SPACING,
                    cfg.PLATE_DENSITY, cfg.T_PLATE, cfg.W_PLATE, cfg.PLATE_CP
                )
                plate_temp = temp_plate_avg + delta_temp
            else:
                temp_plate_avg = phys.calc_plate_temperature(
                    v_rel, p_eddy, cfg.L_ACTIVE, cfg.LIM_SPACING,
                    cfg.A_LIM, cfg.PLATE_EM, cfg.EM_HEATSINK, cfg.T_LN2_BOIL
                )
                volume = phys.calc_plate_eddy_volume(
                    f_slip, plate_temp, cfg.W_COIL, cfg.L_ACTIVE, cfg.T_PLATE,
                    cfg.PLATE_RHO_293K, cfg.PLATE_ALPHA, cfg.PLATE_MATERIAL, cfg.V_SLIP_MIN
                )
                delta_temp = phys.calc_plate_temp_rise(
                    v_rel, p_eddy, cfg.L_ACTIVE, volume, cfg.PLATE_DENSITY, cfg.PLATE_CP
                )
                plate_temp = temp_plate_avg + delta_temp
                cable_temp = plate_temp
                wall_temp = plate_temp  # In cryo mode, no separate wall tracking

            # Calculate levitation coil heat load (from warm cable to cold lev coils)
            q_lev_coil = phys.calc_levitation_coil_heat(
                cable_temp, cfg.LEV_COIL_AREA_PER_SITE,
                cfg.LEV_COIL_MLI_HEAT_FLUX_REF, cfg.LEV_COIL_T_REF or calc_temp
            )

            # Calculate cryogenic heat load based on thermal mode
            q_cryo_cold = phys.calc_cryo_heat_load(
                p_eddy, p_hyst, cfg.LIMS_PER_SITE, cfg.Q_ABSORBED_PER_SITE,
                eddy_to_cable, cfg.Q_COIL_ENVIRONMENT + (bcl.update(time, W_prev) if bcl else 0.0), q_lev_coil
            )

            # Calculate radiator width
            radiator_width = phys.calc_radiator_width(
                q_cryo_cold, cfg.T_LN2_SUPPLY, cfg.T_RADIATOR_HOT,
                cfg.CRYO_EFF, cfg.EM_HEATSINK, cfg.HEATSINK_LENGTH
            )

            if v_rel > 0:
                p_cryo = phys.calc_cryo_power(
                    q_cryo_cold, cfg.T_LN2_BOIL, cfg.T_RADIATOR_HOT, cfg.CRYO_EFF
                )
            else:
                p_cryo = 0.0

            p_lim = (p_thrust + p_eddy + p_hyst) / max(cfg.LIM_EFF, 1e-6)
            site_power = (cfg.LIMS_PER_SITE * p_lim + p_cryo) / max(cfg.INV_EFF, 1e-6)

            # Enforce limits
            changed = False

            if volts > cfg.VOLTS_MAX:
                scale = cfg.VOLTS_MAX / max(volts, 1.0)
                i_peak = max(cfg.I_MIN, i_peak * max(0.0, min(1.0, scale)))
                changed = True

            if temp_plate_avg > cfg.T_MAX_PLATE or (temp_plate_avg + delta_temp) > cfg.T_MAX_PLATE:
                i_peak = max(cfg.I_MIN, i_peak * 0.95)
                v_slip = max(cfg.V_SLIP_MIN, v_slip * 0.95)
                changed = True

            if site_power > cfg.MAX_SITE_POWER:
                scale = math.sqrt(cfg.MAX_SITE_POWER / max(site_power, 1.0))
                i_new = max(cfg.I_MIN, i_peak * max(0.0, min(1.0, scale)))
                if i_new < i_peak:
                    i_peak = i_new
                    changed = True
                if i_peak <= cfg.I_MIN * 1.0001 and v_slip > cfg.V_SLIP_MIN:
                    v_slip = max(cfg.V_SLIP_MIN, v_slip * 0.95)
                    changed = True

            # Current slew limit
            i_step = DI_MAX * dt
            i_peak = max(i_peak_prev - i_step, min(i_peak_prev + i_step, i_peak))
            i_peak_prev = i_peak

            heatsink_area = phys.calc_heatsink_area_required(
                p_heat, plate_temp, cfg.T_LN2_BOIL, cfg.PLATE_EM, cfg.EM_HEATSINK
            )
            min_cryo_area = phys.calc_radiative_heat_transfer(
                plate_temp, cfg.LIM_SPACING * cfg.W_COIL, cfg.T_LN2_BOIL,
                cfg.PLATE_EM, cfg.EM_HEATSINK
            )

            # Ramp up if under limits
            if (not changed and i_peak < cfg.I_TARGET
                and site_power < cfg.POWER_HEADROOM * cfg.MAX_SITE_POWER
                and volts < cfg.POWER_HEADROOM * cfg.VOLTS_MAX
                and temp_plate_avg < cfg.POWER_HEADROOM * cfg.T_MAX_PLATE):
                i_peak = min(cfg.I_TARGET, i_peak * cfg.CURRENT_UPRATE)
                changed = True

            if not changed:
                break

        # Apply acceleration
        if rising is None:
            v_cable = phys.calc_cable_velocity(v_cable, thrust, dt, cfg.LIM_SITES, cfg.M_CABLE_TOTAL)
            v_casing = phys.calc_casing_velocity(v_casing, thrust, dt, cfg.LIM_SITES, cfg.M_LOAD_TOTAL)
        else:                                                 # angular momentum moved by the total thrust; the radius re-solved
            v_cable, v_casing = rising.step(thrust * cfg.LIM_SITES * cfg.LIMS_PER_SITE, dt, time + dt, v_rel)

        # Deployment tension at this step (Chapter 3, 2026-10-23)
        if rising is None:
            T_sim, W_casing, F_excess, stress_c = deployment_tension(v_cable, v_casing)
            T_cf = deployment_tension_closed_form(v_casing)
            T_diff_abs_max = max(T_diff_abs_max, abs(T_sim - T_cf))
            if T_cf > 1e6:
                T_diff_rel_max = max(T_diff_rel_max, abs(T_sim - T_cf) / T_cf)
        else:
            T_sim, W_casing, F_excess, stress_c = rising.forces()
        if (T_sim - T_prev) / dt > dT_max[0]:
            dT_max = ((T_sim - T_prev) / dt, time + dt)
        if (W_casing - W_prev) / dt > dW_max[0]:
            dW_max = ((W_casing - W_prev) / dt, time + dt)
        T_prev, W_prev = T_sim, W_casing
        if t_zero is None and v_casing <= 0.0:
            t_zero = time + dt
        if t_stress is None and stress_c >= cfg.SIGMA_CABLE:
            t_stress = time + dt
        for d_mark in (1, 10, 30, 100):
            if d_mark not in T_marks and time + dt >= d_mark * cfg.DAY:
                T_marks[d_mark] = (T_sim, W_casing, v_casing)

        # Accumulate energy
        E_site += p_thrust * cfg.LIMS_PER_SITE * dt
        E_total += p_thrust * cfg.LIM_SITES * cfg.LIMS_PER_SITE * dt

        # Startup ramp
        if time < cfg.HR:
            if (temp_plate_avg < cfg.T_MAX_PLATE * 0.8
                and volts < cfg.VOLTS_MAX * 0.8
                and site_power < cfg.MAX_SITE_POWER * 0.8):
                i_peak += (cfg.I_TARGET - i_peak) * 0.01

        # Data collection
        skin_eff = phys.calc_effective_plate_depth(
            f_slip, plate_temp, cfg.T_PLATE, cfg.PLATE_RHO_293K,
            cfg.PLATE_ALPHA, cfg.PLATE_MATERIAL, cfg.V_SLIP_MIN, cfg.TAU_P
        )
        skin_calc = phys.calc_skin_depth(
            f_slip, plate_temp, cfg.PLATE_RHO_293K, cfg.PLATE_ALPHA, 
            cfg.PLATE_MATERIAL, cfg.V_SLIP_MIN, cfg.TAU_P
        )

        if time > sample_time and time < cfg.SAMPLE_TIME_MAX:
            sample_time += skip
            data_current.append(i_peak)
            data_voltage.append(volts)
            data_v_slip.append(v_slip)
            data_slip_ratio.append(slip * 100)
            data_f_slip.append(f_slip)
            data_thrust.append(thrust * 2)
            data_thrust_power.append(p_thrust * 2)
            data_v_rel.append(v_rel)
            data_b_field.append(b_plate)
            data_p_eddy.append(p_eddy * 2)
            data_skin_depth_eff.append(skin_eff * 1000)
            data_skin_depth_calc.append(skin_calc * 1000)
            data_p_cryo.append(p_cryo)
            data_p_hyst.append(p_hyst * 2)
            data_p_heat.append(p_heat * 2)
            data_p_lim.append(p_lim)
            data_p_site.append(site_power)
            data_temp_plate.append(temp_plate_avg)
            data_E_site.append(E_site)
            data_E_total.append(E_total)
            data_cable_temp.append(cable_temp)
            data_radiator_width.append(radiator_width)
            data_q_cryo_cold.append(q_cryo_cold)
            data_wall_temp.append(wall_temp)
            data_time.append((time + dt) / cfg.DAY); data_v_cable.append(v_cable); data_v_casing.append(v_casing)
            data_tension.append(T_sim); data_casing_weight.append(W_casing); data_cable_excess.append(F_excess); data_stress.append(stress_c)
            if rising is not None:
                rising.sample((time + dt) / cfg.DAY, volts, i_peak, site_power, thrust, p_cryo)
            # Warm-loop heat load per meter (two-node model)
            if cfg.WARM_THERMAL_MODEL == "two_node" and eddy_to_cable:
                p_eddy_total_ring = p_eddy * cfg.LIMS_PER_SITE * cfg.LIM_SITES
                q_warm_per_m = p_eddy_total_ring / phys.L_RING + cfg.Q_ABSORBED_PER_M
            else:
                q_warm_per_m = 0.0
            data_warm_rad_width.append(q_warm_per_m)

        # Monthly progress display
        if time > month_count * cfg.MONTH:
            progress = phys.calc_deployment_progress(v_casing) if rising is None else rising.progress()
            if month_count == 0:
                print("\nMonth | Progress | Voltage | Current | Thrust | Site Power | Cryo Rad W | T_cable | T_wall" + (" | Altitude | Tension | Phase" if rising else ""))
                print("-" * (95 if rising is None else 125))
            print(f"{month_count:5} | {progress:6.1f}% | {volts:7.0f} V | {i_peak:5.1f} A | {thrust:6.0f} N | {site_power/1e6:5.2f} MW | {radiator_width:6.2f} m    | {cable_temp:5.1f} K | {wall_temp:5.1f} K"
                  + (f" | {rising.altitude_km:6.1f} km | {rising.T/1e9:6.1f} GN | {min(rising.phase, 2)}" if rising else ""))

            power_track.append([
                f"{month_count} mth", f"{round(v_casing, 1)} m/s", f"{round(i_peak, 1)} A",
                f"{round(volts/1e3, 2)} kV", f"{round(v_slip, 1)} m/s", f"{round(slip*100, 1)}%",
                f"{round(f_supply, 1)} Hz", f"{round(p_eddy/1e3, 2)} kW", f"{round(p_hyst/1e3, 2)} kW",
                f"{round(thrust, 1)} N", f"{round(p_thrust/1e6, 3)} MW",
                f"{round(p_cryo/1e6, 3)} MW", f"{round(site_power/1e6, 3)} MW"
            ])
            month_count += 1

        # Model 4's thrust can be zero or less: a run that has gained less than 1 m/s in 60 days has no end (round 55)
        if thrust_model == 4 and time - stall_mark[0] >= 60 * cfg.DAY:
            if v_rel - stall_mark[1] < 1.0:
                exit_msg = f"STALLED at {v_rel:.1f} m/s past the casing after {time/cfg.DAY:.0f} days"
                print(f"\n{exit_msg}: thrust {thrust:.1f} N a LIM, {i_peak:.1f} A, slip {v_slip:.1f} m/s, heat in a plate {p_eddy/1e3:.1f} kW")
                return (exit_msg, False, time)
            stall_mark = (time, v_rel)

        # Check for failures
        if volts > cfg.VOLTS_MAX * 1.1:
            exit_msg = f"FAIL over voltage limit: {volts:.0f} V"
            print(f"\nFAILURE: Voltage exceeded limit ({volts:.0f} V)")
            return (exit_msg, False, time)

        if site_power > cfg.MAX_SITE_POWER * 1.1:
            exit_msg = f"FAIL max site power exceeded: {site_power:.0f} W"
            print(f"\nFAILURE: Site power exceeded limit ({site_power/1e6:.1f} MW)")
            return (exit_msg, False, time)

        if cfg.TAU_P * cfg.PITCH_COUNT > cfg.LIM_SPACING:
            exit_msg = f"FAIL LIM longer than spacing"
            print(f"\nFAILURE: LIM length ({cfg.TAU_P * cfg.PITCH_COUNT}m) > spacing ({cfg.LIM_SPACING}m)")
            return (exit_msg, False, time)

        # Collect min-max data
        if v_rel != 0 and time > cfg.DAY:
            if max_min["volts_max"][3] < volts:
                max_min["volts_max"] = [round(volts, 2), time, "V", volts]
            if max_min["current_max"][3] < i_peak:
                max_min["current_max"] = [round(i_peak, 2), time, "A", i_peak]
            if max_min["v_slip_max"][3] < v_slip:
                max_min["v_slip_max"] = [round(v_slip, 6), time, "m/s", v_slip]
            if max_min["f_slip_max"][3] < f_slip:
                max_min["f_slip_max"] = [round(f_slip, 6), time, "Hz", f_slip]
            if max_min["f_supply_max"][3] < f_supply:
                max_min["f_supply_max"] = [round(f_supply, 6), time, "Hz", f_supply]
            if max_min["b_field_max"][3] < b_plate:
                max_min["b_field_max"] = [round(b_plate*1e3, 6), time, "mT", b_plate]
            if max_min["thrust_max"][3] < thrust:
                max_min["thrust_max"] = [round(thrust, 2), time, "N", thrust]
            if max_min["p_thrust_max"][3] < p_thrust:
                max_min["p_thrust_max"] = [round(p_thrust/1e6, 3), time, "MW", p_thrust]
            if max_min["p_eddy_max"][3] < p_eddy:
                max_min["p_eddy_max"] = [round(p_eddy/1e3, 2), time, "kW", p_eddy]
            if max_min["p_hyst_max"][3] < p_hyst:
                max_min["p_hyst_max"] = [round(p_hyst/1e3, 2), time, "kW", p_hyst]
            if max_min["p_heat_max"][3] < p_heat:
                max_min["p_heat_max"] = [round(p_heat/1e3, 2), time, "kW", p_heat]
            if max_min["plate_t_max"][3] < temp_plate_avg:
                max_min["plate_t_max"] = [round(temp_plate_avg, 2), time, "K", temp_plate_avg]
            if max_min["delta_t_max"][3] < delta_temp:
                max_min["delta_t_max"] = [round(delta_temp, 6), time, "K", delta_temp]
            if max_min["lim_power_max"][3] < p_lim:
                max_min["lim_power_max"] = [round(p_lim/1e6, 3), time, "MW", p_lim]
            if max_min["site_power_max"][3] < site_power:
                max_min["site_power_max"] = [round(site_power/1e6, 3), time, "MW", site_power]
            if max_min["p_cryo_max"][3] < p_cryo:
                max_min["p_cryo_max"] = [round(p_cryo/1e6, 2), time, "MW", p_cryo]
            if max_min["cable_temp_max"][3] < cable_temp:
                max_min["cable_temp_max"] = [round(cable_temp, 2), time, "K", cable_temp]
            if max_min["radiator_width_max"][3] < radiator_width:
                max_min["radiator_width_max"] = [round(radiator_width, 2), time, "m", radiator_width]
            if max_min["q_cryo_cold_max"][3] < q_cryo_cold:
                max_min["q_cryo_cold_max"] = [round(q_cryo_cold/1e3, 2), time, "kW", q_cryo_cold]
            if max_min["wall_temp_max"][3] < wall_temp:
                max_min["wall_temp_max"] = [round(wall_temp, 2), time, "K", wall_temp]
            # Track the warm-loop heat load per meter (useful for radiator sizing)
            if eddy_to_cable and cfg.WARM_THERMAL_MODEL == "two_node":
                _q_eddy_ring = p_eddy * cfg.LIMS_PER_SITE * cfg.LIM_SITES / phys.L_RING
                _q_warm_total = _q_eddy_ring + cfg.Q_ABSORBED_PER_M
                if max_min["warm_rad_width_max"][3] < _q_warm_total:
                    max_min["warm_rad_width_max"] = [round(_q_warm_total, 1), time, "W/m", _q_warm_total]

        # Time stepping
        if time < cfg.DAY:
            dt = dt1
        elif time < cfg.SAMPLE_TIME_MAX:
            dt = dt2
        else:
            dt = dt3

        time += dt

        if time > 100 * cfg.YR:
            print("\nWARNING: Deployment time exceeded 100 years")
            break

    # Final entry in power track
    power_track.append([
        "final", f"{round(v_casing, 1)} m/s", f"{round(i_peak, 1)} A",
        f"{round(volts/1e3, 2)} kV", f"{round(v_slip, 1)} m/s", f"{round(slip*100, 1)}%",
        f"{round(f_supply, 1)} Hz", f"{round(p_eddy/1e3, 2)} kW", f"{round(p_hyst/1e3, 2)} kW",
        f"{round(thrust, 1)} N", f"{round(p_thrust/1e6, 3)} MW",
        f"{round(p_cryo/1e6, 3)} MW", f"{round(site_power/1e6, 3)} MW"
    ])

    # Sanity check for KE
    if rising is None:
        ke_cable = phys.get_ke(cfg.M_CABLE_M, cfg.V_ORBIT, v_cable)
        ke_load = phys.get_ke(cfg.M_LOAD_M, cfg.V_ORBIT, v_casing)
        ke_added = ke_cable + ke_load
    else:
        ke_added = rising.lim_work_required()                 # the mechanical energy change less the Earth's work
    ke_diff = ke_added - E_total

    # Final results
    print("\n" + "=" * 70)
    print("DEPLOYMENT COMPLETE")
    print("=" * 70)
    print(f"Deployment time: {time/cfg.DAY:.1f} days ({time/cfg.YR:.2f} years)")
    print(f"Final cable velocity: {v_cable:.2f} m/s")
    print(f"Final casing velocity: {v_casing:.2f} m/s")
    print(f"Energy per site: {E_site/1e12:.6f} TJ")
    print(f"Total energy delivered: {E_total/1e18:.8f} EJ")
    print(f"Total energy from 1/2 m v^2: {ke_added/1e18:.8f} EJ" if rising is None else
          f"Total energy from the mechanical energy change less the Earth's work: {ke_added/1e18:.8f} EJ")
    print(f"These values differ by: {ke_diff/1e18:.10f} EJ")
    print(f"\nThermal Mode: {'Cable absorbs eddy heat' if eddy_to_cable else 'Cryo handles all heat'}")
    if eddy_to_cable and cfg.WARM_THERMAL_MODEL == "two_node":
        print(f"Thermal Model: Two-node (cable → wall → external radiators)")
    elif eddy_to_cable:
        print(f"Thermal Model: Legacy single-node")
    print(f"Max cable temperature: {max_min['cable_temp_max'][0]:.1f} K")
    print(f"Max wall temperature: {max_min['wall_temp_max'][0]:.1f} K")
    print(f"Max cryo radiator width: {max_min['radiator_width_max'][0]:.2f} m")
    print(f"Max cryo cold-side load: {max_min['q_cryo_cold_max'][0]:.1f} kW")
    print("=" * 70)

    # Print max/min data
    print("\n" + "-" * 70)
    for key, value in max_min.items():
        if value[1] < 60:
            t = f"{value[1]:8.2f} seconds"
        elif value[1] < cfg.HR:
            t = f"{value[1]/60:8.2f} minutes"
        elif value[1] < cfg.DAY:
            t = f"{value[1]/cfg.HR:8.2f} hours"
        elif value[1] < cfg.MONTH:
            t = f"{value[1]/cfg.DAY:8.2f} days"
        elif value[1] < cfg.YR:
            t = f"{value[1]/cfg.MONTH:8.2f} months"
        else:
            t = f"{value[1]/cfg.YR:8.2f} years"
        print(f"\t{key:18} {value[0]:18.2f} {value[2]:8} {t}")
    print("-" * 70)

    # Print power track table
    if HAS_TABULATE:
        print("\n")
        print(tabulate.tabulate(power_track, headers=[
            "Time", "V_Shell", "Amps", "Volts", "V_Slip", "Slip",
            "F_Supply", "Eddy", "Hyst", "Thrust", "P_Thrust", "Cryo Power", "Site Power"
        ]))
    
    print("-" * 70)
    print(f"Cable: M_CABLE_M={cfg.M_CABLE_STRUCTURAL/1000:.2f} tonne/m and M_CABLE_M={cfg.M_CABLE_M/1000:.2f} tonne/m with M_LOAD_M={cfg.M_LOAD_M/1000:.2f} tonne/m")
    print("-" * 70)

    # Deployment tension (Chapter 3, task of 2026-10-23): the final state joins the sampled series, then the report
    T_end, W_end, F_end, S_end = deployment_tension(v_cable, v_casing) if rising is None else rising.forces()
    data_time.append(time / cfg.DAY); data_v_cable.append(v_cable); data_v_casing.append(v_casing)
    data_tension.append(T_end); data_casing_weight.append(W_end); data_cable_excess.append(F_end); data_stress.append(S_end)
    if bcl is not None:
        bcl.write(ring.OUT_DIR)
        print(f"Bearing cold load: {bcl.events}")
    if rising is not None:                                    # the rising-radius report and files replace the fixed-radius tension block
        rising.sample(time / cfg.DAY, volts, i_peak, site_power, thrust, p_cryo)
        extra = dict(N_TURNS=cfg.N_TURNS, LIMS_PER_SITE=cfg.LIMS_PER_SITE, N_PLATES_PER_SIDE=cfg.N_PLATES_PER_SIDE, MAX_SITE_POWER=cfg.MAX_SITE_POWER,
                     VOLTS_MAX=cfg.VOLTS_MAX, I_TARGET=cfg.I_TARGET, SLIP_RULE=cfg.SLIP_RULE, M_HARDWARE_kg_m=cfg.M_HARDWARE, M_CABLE_M_kg_m=cfg.M_CABLE_M,
                     M_CABLE_STRUCTURAL_kg_m=cfg.M_CABLE_STRUCTURAL, L_HTS_LIM_m=cfg.L_HTS_LIM, L_HTS_SITE_m=cfg.L_HTS_LIM * cfg.LIMS_PER_SITE,
                     COIL_SURFACE_AREA_PER_SITE_m2=cfg.COIL_SURFACE_AREA_PER_SITE, M_LIM_PLATE_kg_m=cfg.M_LIM_PLATE, retrograde=ring.RETROGRADE,
                     site_power_max_MW=max_min["site_power_max"][3] / 1e6, plate_t_max_K=max_min["plate_t_max"][3], cable_temp_max_K=max_min["cable_temp_max"][3],
                     wall_temp_max_K=max_min["wall_temp_max"][3], p_cryo_max_MW=max_min["p_cryo_max"][3] / 1e6, p_cryo_max_day=max_min["p_cryo_max"][1] / cfg.DAY,
                     p_hyst_max_kW=max_min["p_hyst_max"][3] / 1e3, p_eddy_max_kW=max_min["p_eddy_max"][3] / 1e3, q_cryo_cold_max_kW=max_min["q_cryo_cold_max"][3] / 1e3,
                     radiator_width_max_m=max_min["radiator_width_max"][3], thrust_max_N=max_min["thrust_max"][3], thrust_max_day=max_min["thrust_max"][1] / cfg.DAY,
                     volts_max_V=max_min["volts_max"][3], volts_max_day=max_min["volts_max"][1] / cfg.DAY, current_max_A=max_min["current_max"][3],
                     final_volts_V=volts, final_current_A=i_peak, final_site_power_MW=site_power / 1e6, final_thrust_N=thrust, final_p_cryo_MW=p_cryo / 1e6,
                     final_slip_pct=slip * 100, final_f_supply_Hz=f_supply, E_site_TJ=E_site / 1e12)
        rising.report(E_total, time, (data_time, data_v_cable, data_v_casing, data_tension, data_casing_weight, data_cable_excess, data_stress), extra=extra)
        return (param_str, True, time)
    import numpy as _np
    import csv as _csv
    import os as _os
    xs = _np.array([cfg.V_ORBIT - v for v in data_v_casing])         # the casing's slowdown, rising through the run
    A_cable = cfg.M_CABLE_STRUCTURAL / ring.RHO_CNT
    print("\n" + "=" * 70)
    print("DEPLOYMENT TENSION (Chapter 3): radial force balance with both bodies at the ring radius")
    print("=" * 70)
    print(f"T = m_rotor (v_c^2 - v_o^2) - m_load (g r - v_L^2), speeds in the launch frame; m_rotor {cfg.M_CABLE_M:,.0f} kg/m (cable with hardware),")
    print(f"m_load {cfg.M_LOAD_M:,.0f} kg/m, v_o {cfg.V_ORBIT:,.1f} m/s, g {ring.G_LOCAL:.3f} m/s^2, r {ring.R_ORBIT:,.0f} m, cable area {A_cable:.2f} m^2; cable {'retrograde' if ring.RETROGRADE else 'prograde'}.")
    print(f"Casing net weight m_load (g - v_L^2 / r); cable excess force m_rotor (v_c^2 / r - g); their difference is T / r.")
    print(f"{'casing slowdown x':>18} {'casing speed v_L':>17} {'cable speed v_c':>16} {'tension':>10} {'closed form':>12} {'casing weight':>14} {'cable excess':>13} {'stress':>8} {'time':>10}")
    marks = [0.0, 1000.0, 3000.0, 5000.0, cfg.V_ORBIT, cfg.V_ORBIT - cfg.V_GROUND_STATIONARY]
    for xm in marks:
        if xm > xs[-1] + 0.5:                                   # a prograde casing never reaches zero speed: skip that mark
            continue
        xm = min(xm, xs[-1])
        vL = cfg.V_ORBIT - xm
        vc = float(_np.interp(xm, xs, data_v_cable)); T = float(_np.interp(xm, xs, data_tension)); W = float(_np.interp(xm, xs, data_casing_weight))
        F = float(_np.interp(xm, xs, data_cable_excess)); St = float(_np.interp(xm, xs, data_stress)); td = float(_np.interp(xm, xs, data_time))
        direction = "westward" if (vL > 0) == ring.RETROGRADE else "eastward"
        if abs(vL) < 0.5:
            direction = ""
        print(f"{xm:14,.0f} m/s {abs(vL):9,.0f} m/s {direction:>8} {vc:12,.0f} m/s {T/1e9:8.1f} GN {deployment_tension_closed_form(vL)/1e9:9.1f} GN {W/1e3:10.1f} kN/m {F/1e3:9.1f} kN/m {St/1e9:5.2f} GPa {td:7.1f} d")
    print(f"Closed form T = m_load (1 + k) x^2 against the simulated tension at every step: largest relative difference {T_diff_rel_max:.2e} (where T > 1 MN),")
    print(f"largest absolute difference {T_diff_abs_max:.3e} N; momentum is conserved in the code, so they agree to round-off.")
    if t_zero is not None:
        print(f"Casing through zero speed at {t_zero/cfg.DAY:.1f} days ({t_zero/time*100:.1f} % of the deployment time); tension there {float(_np.interp(cfg.V_ORBIT, xs, data_tension))/1e9:.1f} GN.")
    else:
        print("The casing does not pass through zero speed (prograde cable: it slows from orbital speed to the ground-synchronous speed in the same direction).")
    print(f"Stress reaches {cfg.SIGMA_CABLE/1e9:.1f} GPa at {(t_stress or time)/cfg.DAY:.1f} days" + (" (the final step; the loop ends when the casing reaches the ground-synchronous speed)." if t_stress is None or t_stress >= time - 2 * dt else f", before the end at {time/cfg.DAY:.1f} days.") + f"  Final stress {S_end/1e9:.3f} GPa, final tension {T_end/1e9:.1f} GN.")
    print(f"Peak rise of the tension {dT_max[0]*cfg.DAY/1e9:.2f} GN per day at {dT_max[1]/cfg.DAY:.1f} days; peak rise of the casing's net weight {dW_max[0]*cfg.DAY/1e3:.3f} kN/m per day at {dW_max[1]/cfg.DAY:.1f} days.")
    for d_mark in sorted(T_marks):
        Tm, Wm, vm = T_marks[d_mark]
        print(f"  after {d_mark:3d} day(s): tension {Tm/1e9:7.2f} GN, casing net weight {Wm/1e3:6.2f} kN/m, casing slowdown {cfg.V_ORBIT - vm:8.1f} m/s")
    csv_path = _os.path.join(ring.out_dir(), "lim_deployment_tension.csv")
    with open(csv_path, "w", newline="") as fh:
        wr = _csv.writer(fh)
        wr.writerow(["time_days", "v_cable_m_s", "v_casing_m_s", "tension_GN", "casing_net_weight_kN_m", "cable_excess_kN_m", "stress_GPa"])
        stride = max(1, len(data_time) // 4000)                   # about 4,000 rows: every stride-th sample, the first and the last
        rows = list(zip(data_time, data_v_cable, data_v_casing, data_tension, data_casing_weight, data_cable_excess, data_stress))
        for row in rows[::stride] + ([rows[-1]] if (len(rows) - 1) % stride else []):
            wr.writerow([f"{row[0]:.5f}", f"{row[1]:.3f}", f"{row[2]:.3f}", f"{row[3]/1e9:.6f}", f"{row[4]/1e3:.5f}", f"{row[5]/1e3:.5f}", f"{row[6]/1e9:.6f}"])
    print(f"Time series ({len(data_time)} points computed; every {stride}th written with the initial and final states) in {_os.path.basename(csv_path)} in the output folder.")
    print("=" * 70)
    """
        cfg.M_CABLE_STRUCTURAL = ring.cable_mass_structural(m_load, cfg.M_HARDWARE)   # the quadratic of ring_altitude (its momentum constraint; the same as lim_physics.calc_cable_mass under ORBITAL_RING_QUADRATIC=fixed)
        cfg.M_LOAD_M = m_load
        cfg.M_CABLE_M = cfg.M_CABLE_STRUCTURAL + cfg.M_HARDWARE
        cfg.M_CABLE_TOTAL = cfg.M_CABLE_M * cfg.L_RING
        cfg.M_LOAD_TOTAL = cfg.M_LOAD_M * cfg.L_RING
    """

    # Write to file
    if cfg.WRITE_FILE:
        try:
            import os
            with open(os.path.join(ring.out_dir(), f"_orbital_ring_model{thrust_model}.txt"), "a") as file:
                timestamp = datetime.datetime.now()
                file.write(f"\n{'+'*70}\nTimestamp: {timestamp}\n")
                file.write(f"Deployment time: {time/cfg.DAY:.1f} days ({time/cfg.YR:.2f} years)\n")
                file.write(f"Thermal Mode: {'Cable' if eddy_to_cable else 'Cryo'}\n")
                file.write(f"Max cable temp: {max_min['cable_temp_max'][0]:.1f} K\n")
                file.write(f"Max radiator width: {max_min['radiator_width_max'][0]:.2f} m\n")
        except Exception as e:
            print(f"Warning: Could not write to file: {e}")

    return (param_str, True, time)


# =============================================================================
# PLOTTING FUNCTIONS
# =============================================================================

def format_value_with_prefix(value, unit):
    """Format a value with appropriate SI prefix."""
    fmt = ".3f"
    if abs(value) > 1e18:
        prefix = "E"
        value = value / 1e18
    elif abs(value) > 1e15:
        prefix = "P"
        value = value / 1e15
    elif abs(value) > 1e12:
        prefix = "T"
        value = value / 1e12
    elif abs(value) > 1e9:
        prefix = "G"
        value = value / 1e9
    elif abs(value) > 1e6:
        prefix = "M"
        value = value / 1e6
    elif abs(value) > 1e3 and unit != "mm":
        prefix = "k"
        value = value / 1e3
    else:
        prefix = ""
    
    if abs(value) > 100:
        fmt = ".1f"
    elif abs(value) > 10:
        fmt = ".2f"
    
    return f"{value:{fmt}} {prefix}{unit}".strip()


def annotate_peak_value(data, unit, color):
    """Add annotation showing peak value on plot."""
    if not data:
        return
    
    peak_val = max(data)
    peak_idx = data.index(peak_val)
    
    label = format_value_with_prefix(peak_val, unit)
    
    # Position annotation above the peak point
    plt.annotate(
        f"Peak: {label}", 
        xy=(peak_idx, peak_val), 
        xytext=(-50, -60),
        textcoords="offset points", 
        fontsize=16, 
        ha="left",
        color=color,
        bbox=dict(boxstyle="round,pad=0.3", fc="white", alpha=0.8, ec=color, lw=1),
        arrowprops=dict(arrowstyle="->", color=color, lw=1.5)
    )


def annotate_final_value(data, unit=""):
    """Add annotation showing final value on plot."""
    if not data:
        return
    
    x = len(data)
    y = data[-1]
    label = format_value_with_prefix(y, unit)
    
    plt.annotate(
        f"Final: {label}", 
        xy=(x, data[-1]), 
        xytext=(-50, 13),
        textcoords="offset points", 
        fontsize=16, 
        ha="left",
        bbox=dict(boxstyle="round,pad=0.3", fc="white", alpha=0.8, lw=1)
    )


def plot_results(show_graphs, param_str, total_time, thrust_model=1, eddy_to_cable=False):
    """Generate requested plots.
    
    Plots are saved to GRAPH_OUTPUT_DIR with numbered filenames if SAVE_GRAPHS is True.
    Otherwise, plots are displayed interactively.
    """
    import os
    
    # Ordered list of plots with numbering for consistent file naming
    plots_ordered = [
        ("current", data_current, "Current", "A", "blue"),
        ("volts", data_voltage, "Voltage", "V", "red"),
        ("v_slip", data_v_slip, "Slip Velocity", "m/s", "green"),
        ("slip", data_slip_ratio, "Slip Ratio", "%", "#56B4E9"),
        ("f_slip", data_f_slip, "Slip Frequency", "Hz", "orange"),
        ("v_rel", data_v_rel, "Relative Velocity", "m/s", "olive"),
        ("b_peak", data_b_field, "Magnetic Field", "T", "brown"),
        ("thrust", data_thrust, "Thrust per site", "N", "purple"),
        ("p_thrust", data_thrust_power, "Thrust Power per site", "W", "navy"),
        ("p_eddy", data_p_eddy, "Eddy Current Losses per site", "W", "darkblue"),
        ("hyst", data_p_hyst, "Hysteresis Losses per site", "W", "#CC79A7"),
        ("p_heat", data_p_heat, "Heat Losses per site", "W", "#D55E00"),
        ("lim_power", data_p_lim, "LIM Power", "W", "teal"),
        ("power", data_p_site, "Site Power", "W", "darkslategray"),
        ("cryo", data_p_cryo, "Cryogenic Power per site", "W", "#009E73"),
        ("q_cryo", data_q_cryo_cold, "Cryo Cold-Side Heat Load", "W", "#0072B2"),
        ("plate_temp", data_temp_plate, "Plate Temperature", "K", "#E69F00"),
        ("cable_temp", data_cable_temp, "Cable Equilibrium Temperature", "K", "red"),
        ("wall_temp", data_wall_temp, "Casing Wall Temperature", "K", "#CC0000"),
        ("radiator_width", data_radiator_width, "Required Cryo Radiator Width", "m", "blue"),
        ("warm_rad_width", data_warm_rad_width, "Warm-Loop Heat Load per Meter", "W/m", "#0066CC"),
        ("skin", data_skin_depth_eff, "Effective Skin Depth", "mm", "magenta"),
        ("skin_calc", data_skin_depth_calc, "Calculated Skin Depth", "mm", "darkmagenta"),
        ("ke_site", data_E_site, "Site Kinetic Energy", "J", "green"),
        ("ke_all", data_E_total, "Total Kinetic Energy", "J", "darkgreen"),
    ]

    # Build model info string
    model_names = {
        1: "Narrow Plate",
        2: "Goodness Factor", 
        3: "Slip × Pressure"
    }
    thermal_mode = "Cable" if eddy_to_cable else "Cryo"
    model_str = f"Model {thrust_model} ({model_names.get(thrust_model, 'Unknown')}), Thermal: {thermal_mode}, N: {cfg.N_TURNS}"
    
    time_str = f"{total_time/cfg.MONTH:.1f} months"

    # Create output directory if saving graphs
    if cfg.SAVE_GRAPHS:
        os.makedirs(cfg.GRAPH_OUTPUT_DIR, exist_ok=True)
        print(f"\nSaving graphs to: {cfg.GRAPH_OUTPUT_DIR}/")

    plot_number = 0
    for name, data, label, unit, color in plots_ordered:
        if name in show_graphs or "all" in show_graphs:
            if not data:
                continue
            
            plot_number += 1
            tick_pos, tick_labels = make_month_ticks(data, total_time)

            # Use configured figure size for print quality
            fig = plt.figure(figsize=(cfg.GRAPH_WIDTH_INCHES, cfg.GRAPH_HEIGHT_INCHES))
            
            plt.scatter(range(len(data)), data, c=color, s=2)  # Slightly larger dots for print
            plt.ylabel(f"{label} ({unit})", fontsize=16)
            
            # Title includes model info
            if "fulldata" in show_graphs:
                plt.title(f"{label} | {param_str}", fontsize=12)
                plt.xlabel(f"Time {time_str} — {model_str}", fontsize=14)
            elif "clean" in show_graphs:
                plt.title(f"{label}", fontsize=18)
                plt.xlabel("Time {time_str}", fontsize=14)
            else:
                plt.title(f"{label} | {cfg.PLATE_MATERIAL} ({cfg.HTS_TAPE_LAYERS}x{cfg.W_TAPE*1000:.0f} mm HTS @ {cfg.MAX_SITE_POWER/1e6:.0f} MW)", fontsize=14)
                plt.xlabel(f"Time {time_str} — {model_str}", fontsize=14)
        
            plt.xticks(tick_pos, tick_labels, fontsize=12)
            plt.yticks(fontsize=12)
            
            # Add peak and final value annotations
            annotate_peak_value(data, unit, color)
            annotate_final_value(data, unit)
            
            plt.grid(True, alpha=0.3)
            plt.tight_layout()
            
            # Save or show
            if cfg.SAVE_GRAPHS:
                filename = f"{plot_number:02d}-{name}.{cfg.GRAPH_FORMAT}"
                filepath = os.path.join(cfg.GRAPH_OUTPUT_DIR, filename)
                plt.savefig(filepath, dpi=cfg.GRAPH_DPI, bbox_inches='tight', 
                           facecolor='white', edgecolor='none')
                print(f"  Saved: {filename}")
                plt.close(fig)
            else:
                plt.show()
    
    if cfg.SAVE_GRAPHS and plot_number > 0:
        print(f"\nSaved {plot_number} graphs at {cfg.GRAPH_DPI} DPI ({cfg.GRAPH_WIDTH_INCHES}\" × {cfg.GRAPH_HEIGHT_INCHES}\")")

def print_parameters():
        # =============================================================================
    # SECTION 6: DISPLAY DICTIONARY
    # =============================================================================

    cable_area = phys.calc_cable_area(cfg.M_LOAD_M, cfg.M_HARDWARE)
    cable_side = phys.calc_cable_side(cfg.M_LOAD_M, cfg.M_HARDWARE)

    PARAM_DISPLAY = {
        "N_TURNS             #": cfg.N_TURNS,
        "TAU_P               m": cfg.TAU_P,
        "W_COIL              m": cfg.W_COIL,
        "SLIP_RATIO_NORMAL   %": cfg.SLIP_RATIO_NORMAL * 100,
        "SLIP_RATIO_REDUCED  %": cfg.SLIP_RATIO_REDUCED * 100,
        "GAP                mm": cfg.GAP * 1000,
        "HTS_TAPE_WIDTH     mm": cfg.HTS_TAPE_WIDTH_MM,
        "HTS_TAPE_LAYERS     #": cfg.HTS_TAPE_LAYERS,
        "I_C                 A": round(cfg.I_C),
        "I_PEAK              A": round(cfg.I_PEAK),
        "I_TARGET            A": round(cfg.I_TARGET),
        "V_SLIP_MAX        m/s": cfg.V_SLIP_MAX,
        "V_SLIP_MIN        m/s": cfg.V_SLIP_MIN,
        "N_PLATES_PER_SIDE   #": cfg.N_PLATES_PER_SIDE,
        "LIMS_PER_SITE       #": cfg.LIMS_PER_SITE,
        "PITCH_COUNT         #": cfg.PITCH_COUNT,
        "LIM_SPACING         m": cfg.LIM_SPACING,
        "LIM_SITES           #": cfg.LIM_SITES,
        "THRUST_EFFICIENCY   %": cfg.THRUST_EFFICIENCY * 100,
        "VOLTS_MAX          kV": cfg.VOLTS_MAX / 1000,
        "MAX_SITE_POWER     MW": cfg.MAX_SITE_POWER / 1e6,
        "T_PLATE            mm": cfg.T_PLATE * 1000,
        "NORRIS_HYSTERESIS    ": cfg.NORRIS_HYSTERESIS,
        "HYSTERESIS_MODEL     ": getattr(cfg, "HYSTERESIS_MODEL", "book"),
        "EDDY_HEAT_TO_CABLE   ": cfg.EDDY_HEAT_TO_CABLE,
        "WARM_THERMAL_MODEL    ": cfg.WARM_THERMAL_MODEL,
        "M_CABLE_STRUCT   kg/m": cfg.M_CABLE_STRUCTURAL,
        "M_HARDWARE       kg/m": cfg.M_HARDWARE,
        "M_CABLE_TOTAL    kg/m": cfg.M_CABLE_M,
        "M_LOAD           kg/m": cfg.M_LOAD_M,
        "CABLE AREA        m^2": cable_area,
        "CABLE SIDE L        m": cable_side,
    }
    """Display current parameter configuration."""
    streq = "="*70
    print(f"\n{streq}")
    print("SIMULATION PARAMETERS")
    print(streq)
    print(f"  {'PLATE_MATERIAL':24} {cfg.PLATE_MATERIAL:>12}")
    print(f"  {'EDDY_HEAT_TO_CABLE':24} {str(cfg.EDDY_HEAT_TO_CABLE):>12}")
    for key, value in PARAM_DISPLAY.items():
        if isinstance(value, bool):
            print(f"  {key:24} {str(value):>12}")
        elif isinstance(value, str):
            print(f"  {key:24} {value:>12}")
        else:
            print(f"  {key:24} {value:>12.2f}")
    print(f"{streq}\n")

# =============================================================================
# MAIN ENTRY POINT
# =============================================================================

def main():
    """Main entry point."""
    thrust_model = cfg.THRUST_MODEL
    eddy_to_cable = cfg.EDDY_HEAT_TO_CABLE
    quick_mode = False
    show_graphs = []
    new_load_mass = 0.0
    import os as _os
    rising_radius = _os.environ.get("ORBITAL_RING_RISING", "0") not in ("", "0", "false", "False", "no")

    if len(sys.argv) > 1:
        if "--help" in sys.argv or "-h" in sys.argv:
            print(__doc__)
            print("""
Graph Options:
  all          Show all graphs
  current      Coil current (A)
  volts        Induced voltage (V)
  v_slip       Slip velocity (m/s)
  slip         Slip ratio (%)
  f_slip       Slip frequency (Hz)
  v_rel        Relative velocity (m/s)
  b_peak       Magnetic field at plate (T)
  thrust       Thrust force per site (N)
  p_thrust     Thrust power per site (W)
  p_eddy       Eddy current losses per site (W)
  hyst         Hysteresis losses per site (W)
  p_heat       Total heat losses per site (W)
  lim_power    LIM power (W)
  power        Total site power (W)
  cryo         Cryogenic power per site (W)
  q_cryo       Cryo cold-side heat load (W)
  plate_temp   Reaction plate temperature (K)
  cable_temp   Cable equilibrium temperature (K)
  wall_temp    Casing wall temperature (K)
  radiator_width  Required cryo radiator width (m)
  warm_rad_width  Warm-loop heat load per meter (W/m)
  skin         Effective skin depth (mm)
  skin_calc    Calculated skin depth (mm)
  ke_site      Site kinetic energy (J)
  ke_all       Total kinetic energy (J)

Output Options:
  --save       Save graphs to files (default: use SAVE_GRAPHS in config)
  --show       Display graphs interactively (overrides --save)
  --outdir=    Set output directory (default: ./graphs)
  --dpi=       Set resolution (default: 300)
  fulldata     Show parameter list in title bar
  clean        Only show the title and axis labels

Other Options:
  --rising-radius  The ring's radius as a state variable (rising_radius.py); also ORBITAL_RING_RISING=1
  --model=N    Select thrust model (1, 2, 3 or 4)
  --thermal=   Select thermal mode (cable or cryo)
  --quick      Fast test run (larger time steps, less accuracy)
  --m_load=    Change load and cable mass in simulation (m_load > 999)

Examples:
  python lim_simulation.py --model=1 thrust power fulldata
  python lim_simulation.py --save all clean
  python lim_simulation.py --show --thermal=cable thrust power
  python lim_simulation.py --outdir=./book_figures --dpi=600 all
  python lim_simulation.py --quick thrust power
  python lim_simulation.py --m_load=50000                   
            """)
            return

        for arg in sys.argv[1:]:
            if arg.startswith("--model="):
                try:
                    model = int(arg.split("=")[1])
                    if model in [1, 2, 3, 4]:
                        thrust_model = model
                    else:
                        print(f"Invalid model {model}, using default (1)")
                except ValueError:
                    print(f"Invalid model argument: {arg}")
            elif arg.startswith("--m_load="):
                value = float(arg.split("=")[1])
                if value > 999:
                    new_load_mass = value
                else:
                    print(f"m_load must be a number > 999: [{value}] is not valid.")
            elif arg.startswith("--thermal="):
                mode = arg.split("=")[1].lower()
                if mode == "cable":
                    eddy_to_cable = True
                elif mode == "cryo":
                    eddy_to_cable = False
                else:
                    print(f"Invalid thermal mode {mode}, using default (cryo)")
            elif arg == "--quick":
                quick_mode = True
            elif arg == "--rising-radius":
                rising_radius = True
            elif arg == "--save":
                cfg.SAVE_GRAPHS = True
            elif arg == "--show":
                cfg.SAVE_GRAPHS = False
            elif arg.startswith("--outdir="):
                cfg.GRAPH_OUTPUT_DIR = arg.split("=")[1]
            elif arg.startswith("--dpi="):
                try:
                    cfg.GRAPH_DPI = int(arg.split("=")[1])
                except ValueError:
                    print(f"Invalid DPI value: {arg}")
            else:
                show_graphs.append(arg)

    # Run simulation
    v_slip = cfg.V_SLIP_MAX
    i_peak = cfg.I_MIN

    param_str, success, total_time = run_deployment_simulation(
        v_slip, i_peak, thrust_model, eddy_to_cable, quick_mode, new_load_mass, rising_radius
    )

    # Plot results if requested
    if success and show_graphs:
        plot_results(show_graphs, param_str, total_time, thrust_model, eddy_to_cable)


if __name__ == "__main__":
    main()
