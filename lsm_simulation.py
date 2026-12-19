#!/usr/bin/env python3
"""
Linear synchronous motor mass driver launch along the ring: laps, time, power and acceleration to the launch speed.
Book: Orbital Ring Engineering, Volume I: Chapter 10 (189.7 min, 4.99 laps, 416 GW, 12.6 g); Chapter 7 (the sled speed profile the bearing scripts import).
Run: python lsm_simulation.py [--v_launch=..] [see --help]
Environment: ORBITAL_RING_ALT_KM, ORBITAL_RING_CABLE, ORBITAL_RING_HW_KGM (the ring, through ring_altitude.py); ORBITAL_RING_OUT (output folder, default runs)

LSM Mass Driver Simulation - Main simulation loop and plotting

This simulates an LSM (Linear Synchronous Motor) mass driver launching a
10 km sled with a 5,000-tonne spacecraft from rest to target velocity on
an orbital ring at the design altitude set in ring_altitude.py (700 km).

Key differences from LIM:
  - No slip (synchronous operation)
  - No eddy current losses (no sled heating)
  - Load angle delta is the control variable (not slip velocity)
  - No thermal limit on the sled

The stator (lsm_config.py, switch ORBITAL_RING_LSM_STATOR or --stator=):
  - ruled (the default): 6 m pole pitch, 17 turns, 2,088 A, 14,190 coils facing the sled.  The thrust is that of the
    winding's current sheet, (1/2) K1 B_sled sin(delta) x area.  Up to 5 km/s the thrust is the limit.  Above it the
    power is held at the rating of the stator and its supply by lowering the sled's field as (5 km/s / v)^0.4 and the
    coil current as (5 km/s / v)^0.6.  The coil's terminal voltage is the back-EMF and the coil's inductive voltage
    added as phasors; it stays under the 100 kV limit to the end of the launch.  The heat in the stator's tape is the
    hysteresis on the strip model, the eddy loss in the tape's metal and the loss of the soldered layers.
  - table96: the 130 m stator of the earlier Table 9.6, N=50 turns, the back-EMF held at 100 kV above 5 km/s by
    lowering the sled's field.  Kept for the record; prints what the script printed before round 13.

Usage:
    python lsm_simulation.py [options] [graph keywords]

Options:
  --v_launch=N      Target velocity in m/s
  --accel=N         Maximum acceleration in g (default: 1.0)
  --mass=N          Spacecraft mass in tonnes (default: 5000)
  --B_sled=N        Sled DC field in T (default: 0.10)
  --stator=NAME     ruled (default) or table96, the 130 m stator of the earlier Table 9.6
  --winding-share=N The winding's share of the flat coil's thrust for the same current (ruled stator; default: 1.0, the book)
  --tau_p=N         Pole pitch in m (table96 stator only; default: 130)
  --N_stator=N      Stator turns (table96 stator only; default: 50)
  --adjustable-B    Allow controller to reduce B_sled [default]
  --sled-length=N   Sled length in m (default: 10000)
  --sled-kg-per-m=N Sled hardware on each meter of its length in kg (default: 525)
  --sled-extra-t=N  Mass on the sled that is not spread along it, in tonnes: the bearing's magnets under the
                    spacecraft (default: 0).  It is launched with the sled and stays on it in the braking run.
  --crew            Crew launch mode (15 km/s, 3g limit)
  --cargo           Cargo launch mode (30 km/s, 13g limit) [default]
  --g-limit=N       Override g-load limit (in g)
  --p_hvdc_max=N    HVDC power limit in watts (default: 666e9)
  --no_power_limit  Disable HVDC power limit entirely
  --brake           After the release, brake the empty sled to rest with the LSM as a generator
  --brake-accel=N   Cap the braking deceleration at N g (default: no cap, the motor's limits only)
  --quick           Use 1-second timesteps
  --save-csv        Export time-series data

Graph keywords:
  combined          12-panel combined plot
  all               All individual plots
  velocity, accel, thrust, power, delta, frequency, voltage, bfield, gload
  hysteresis, radiator_width, E_hyst

The felt load (round 20, 2026-11-18): the stator is on the casing, so v here is the sled's speed over the casing.  The
casing turns with the Earth at lsm_config.V_CASING_SPACE (516 m/s at 700 km) and the sled is launched eastward, so the
centrifugal term is taken at the speed in space, v + V_CASING_SPACE.

The g-load limit (round 21, 2026-11-18): the limit (3 g for a crew, --g-limit) acts on the net outward load alone, the
centrifugal term less gravity, as Table 10.1's note and Section 10.2 word it.  It does not throttle the thrust: the
launch ends where the outward load reaches the limit.  The acceleration along the track has its own cap (--accel).
The "Peak g-load" that is printed and plotted is still the vector sum of the two, for the record.

The braking run (--brake, round 20): after the release the stator's field is shifted so that the sled's poles lead it
(the load angle is -60 degrees), the force on the empty sled reverses and the power goes back to the HVDC lines.  The
limits are those of the launch: the coil current up to 5 km/s (83.29 MN), the stator's power above it (416.47 GW, by
the same split between the sled's field and the coil current), the 100 kV coil limit and the HVDC limit.  It starts at
the release with no pause.  The spacecraft's g-load limit does not apply to the empty sled; the frame's does
(lsm_config.G_FRAME_MAX).  Inverter losses are not modelled, in the launch or in the braking.  The braking's series
are kept in brake_* and brake_result; the data_* series of the launch are not changed by it.

Reference: "Orbital Ring Engineering" by Paul G de Jong
"""

import sys
import math
import csv
import os

# Ensure UTF-8 output on Windows (τ_p, etc.)
if hasattr(sys.stdout, 'reconfigure'):
    sys.stdout.reconfigure(encoding='utf-8', errors='replace')

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

# Import configuration and physics modules
import os as _os
for _a in sys.argv[1:]:
    if _a.startswith("--stator=") and __name__ == "__main__":
        _os.environ["ORBITAL_RING_LSM_STATOR"] = _a.split("=", 1)[1]     # the switch is read when lsm_config is imported
import lsm_config as cfg
import lsm_physics as phys

# =============================================================================
# DATA COLLECTION
# =============================================================================

# Time-series data arrays
data_t = []
data_v = []
data_x = []
data_a = []
data_F = []
data_P_mech = []
data_I_stator = []
data_B_stator = []
data_B_sled = []
data_delta = []
data_f_supply = []
data_V_coil = []
data_a_centrifugal = []
data_a_radial_net = []
data_a_occupant_g = []
data_KE = []
data_x_fraction = []
data_P_hysteresis = []
data_E_hyst_cumulative = []
data_radiator_width = []


# the braking run (round 20): its own series, so that the launch's data_* arrays stay as they were
brake_t = []
brake_v = []
brake_x = []
brake_F = []
brake_P_mech = []
brake_V_coil = []
brake_P_heat = []
brake_g = []
brake_result = {}
launch_result = {}


def clear_data():
    """Clear all data arrays for a fresh run."""
    global brake_t, brake_v, brake_x, brake_F, brake_P_mech, brake_V_coil, brake_P_heat, brake_g, brake_result, launch_result
    brake_t = []; brake_v = []; brake_x = []; brake_F = []; brake_P_mech = []; brake_V_coil = []; brake_P_heat = []; brake_g = []
    brake_result = {}; launch_result = {}
    global data_t, data_v, data_x, data_a, data_F, data_P_mech
    global data_I_stator, data_B_stator, data_B_sled, data_delta
    global data_f_supply, data_V_coil, data_a_centrifugal
    global data_a_radial_net, data_a_occupant_g, data_KE, data_x_fraction
    global data_P_hysteresis, data_E_hyst_cumulative, data_radiator_width

    data_t = []
    data_v = []
    data_x = []
    data_a = []
    data_F = []
    data_P_mech = []
    data_I_stator = []
    data_B_stator = []
    data_B_sled = []
    data_delta = []
    data_f_supply = []
    data_V_coil = []
    data_a_centrifugal = []
    data_a_radial_net = []
    data_a_occupant_g = []
    data_KE = []
    data_x_fraction = []
    data_P_hysteresis = []
    data_E_hyst_cumulative = []
    data_radiator_width = []


# =============================================================================
# MAIN SIMULATION LOOP
# =============================================================================

def run_lsm_simulation(quick_mode=False, brake=False):
    """Run the LSM mass driver simulation.

    Args:
        quick_mode: If True, use larger timesteps (1 s instead of 0.1 s)
        brake: If True, brake the empty sled to rest after the release (run_lsm_braking)

    Returns:
        success: True if simulation completed successfully
    """
    clear_data()

    # Get physics parameters
    params = cfg.get_physics_params()

    # Time step
    dt = cfg.DT_QUICK if quick_mode else cfg.DT

    print("\n" + "=" * 80)
    print("LSM MASS DRIVER SIMULATION")
    print("=" * 80)
    print_parameters()

    # Initialize state
    t = 0.0
    v = 0.0  # Start from rest
    x = 0.0  # Distance traveled
    KE = 0.0
    E_hyst_cum = 0.0

    # Controller state
    I_stator = cfg.I_TARGET
    B_sled = cfg.B_SLED_NOMINAL
    delta = 0.0
    F = 0.0
    a = 0.0

    # Target acceleration (in m/s²)
    a_target = cfg.A_MAX_G * cfg.G_0

    # Max/min tracking
    max_values = {
        'thrust': 0.0,
        'power': 0.0,
        'current': 0.0,
        'voltage': 0.0,
        'frequency': 0.0,
        'delta': 0.0,
        'g_load': 0.0,
        'hysteresis': 0.0,
        'radiator_width': 0.0,
        'emf': 0.0,
        'inductive': 0.0,
    }
    E_heat_parts = [0.0, 0.0, 0.0]       # the ruled stator: hysteresis, eddy, soldered layers (J)
    stator_power_limited = False

    # Flags
    voltage_limited = False
    thrust_limited = False
    g_load_limited = False
    g_load_engage_v = None  # velocity at which g-load limiting first engages
    power_limited = False
    power_limit_engage_v = None  # velocity at which HVDC power limit first engages

    print("\nStarting simulation...")
    print(f"Launch mode: {cfg.LAUNCH_MODE} (v_target={cfg.V_LAUNCH/1000:.0f} km/s, g_limit={cfg.G_LOAD_MAX:.1f}g)")
    print(f"Target velocity: {cfg.V_LAUNCH:,.0f} m/s")
    print(f"Target acceleration: {cfg.A_MAX_G:.2f} g = {a_target:.3f} m/s²")
    print(f"G-load limit: {cfg.G_LOAD_MAX:.1f} g")
    print(f"Total mass: {cfg.M_TOTAL:,.0f} kg")
    print("Stator: Air-core")
    print(f"B_sled adjustable: {cfg.B_SLED_ADJUSTABLE}")
    if cfg.P_HVDC_MAX is not None:
        print(f"HVDC power limit: {cfg.P_HVDC_MAX/1e9:.1f} GW")
    else:
        print("HVDC power limit: None (disabled)")
    print(f"Timestep: {dt} s")
    print()

    step_count = 0
    next_report_time = 600.0  # Report every 10 minutes

    # Determine effective parameters for current architecture
    tau_p_eff = cfg.TAU_P
    n_units_eff = cfg.N_UNITS
    A_active_eff = cfg.A_ACTIVE_TOTAL
    active_length_eff = cfg.N_UNITS * cfg.N_POLES_PER_UNIT * cfg.TAU_P
    # round 57: a winding that links the share cfg.WINDING_SHARE of the flat coil's flux reaches the stator's power at V_CORNER / share
    v_corner_eff = cfg.V_CORNER / cfg.WINDING_SHARE if cfg.STATOR == "ruled" else None
    stator_table_eff = dict(cfg.STATOR_TABLE, v_corner=v_corner_eff) if cfg.STATOR == "ruled" else None

    # Main simulation loop
    while v < cfg.V_LAUNCH:

        if cfg.STATOR == "ruled":
            # The ruled stator.  Up to the corner speed the thrust is the limit; above it the sled's field and the
            # coil current are lowered together, which holds the power at the rating of the stator and its supply.
            f_supply = phys.calc_frequency(v, tau_p_eff)
            s_lim = 1.0 if v <= v_corner_eff else v_corner_eff / v
            if s_lim < 1.0:
                stator_power_limited = True
            B_sled = cfg.B_SLED_NOMINAL * s_lim**cfg.ALPHA_SLED
            I_stator = cfg.I_PEAK * s_lim**(1.0 - cfg.ALPHA_SLED)
            K1 = phys.calc_sheet_current_full_pitch(cfg.N_STATOR, I_stator, cfg.COILS_Q, tau_p_eff, cfg.K_W)
            B_stator = phys.MU0 * K1                      # Equation 10.2's stator field; the sheet's own field is half of it
            F_avail = cfg.WINDING_SHARE * phys.calc_thrust_current_sheet(K1, B_sled, cfg.DELTA_MAX, A_active_eff)
            F_desired = cfg.M_TOTAL * a_target
            if F_desired >= F_avail:
                thrust_limited = True
                F = F_avail
                delta = cfg.DELTA_MAX
            else:
                F = F_desired
                delta = math.asin(F_desired * math.sin(cfg.DELTA_MAX) / F_avail)
            a = F / cfg.M_TOTAL
            # the coil's voltage: back-EMF, inductive voltage (self and mutual), and their phasor sum at the terminals
            E_coil = cfg.WINDING_SHARE * phys.calc_EMF(cfg.N_STATOR, v, B_sled, cfg.W_COIL, cfg.K_W)
            X_I = 2.0 * math.pi * f_supply * cfg.L_COIL * I_stator
            V_coil = phys.calc_coil_voltage(E_coil, X_I, delta)
            max_values['emf'] = max(max_values['emf'], E_coil)
            max_values['inductive'] = max(max_values['inductive'], X_I)
            if max(V_coil, E_coil) > cfg.V_COIL_LIMIT:
                voltage_limited = True
        else:
            # Controller: adjust current to achieve desired thrust
            for _ in range(5):
                # Calculate supply frequency (synchronous)
                f_supply = phys.calc_frequency(v, tau_p_eff)

                # Calculate back-EMF
                V_coil = phys.calc_EMF(cfg.N_STATOR, v, B_sled, cfg.W_COIL)

                # Check voltage limit
                if V_coil > cfg.V_COIL_LIMIT:
                    voltage_limited = True
                    if cfg.B_SLED_ADJUSTABLE:
                        # Reduce B_sled to meet voltage limit
                        B_sled = phys.calc_max_B_sled_for_voltage(
                            cfg.V_COIL_LIMIT, cfg.N_STATOR, v, cfg.W_COIL
                        )
                        V_coil = cfg.V_COIL_LIMIT
                    else:
                        print(f"\nVoltage limit reached at v = {v:.1f} m/s")
                        print(f"Cannot achieve target velocity without adjustable B_sled")
                        break

                # Calculate stator field
                B_stator = phys.calc_B_stator(
                    I_stator, cfg.N_STATOR, cfg.W_COIL, cfg.G_GAP
                )

                # Desired thrust for target acceleration
                F_desired = cfg.M_TOTAL * a_target

                # Calculate required load angle for desired thrust
                delta, limited = phys.calc_delta_for_thrust(
                    F_desired, B_stator, B_sled, A_active_eff, cfg.DELTA_MAX
                )

                if limited:
                    thrust_limited = True
                    if I_stator < cfg.I_PEAK:
                        I_stator = min(cfg.I_PEAK, I_stator * 1.1)
                        continue
                    else:
                        F = phys.calc_thrust(B_stator, B_sled, cfg.DELTA_MAX, A_active_eff)
                        a = F / cfg.M_TOTAL
                        break
                else:
                    F = F_desired
                    a = a_target

                    if delta < cfg.DELTA_TARGET and I_stator > cfg.I_TARGET:
                        I_stator = max(cfg.I_TARGET, I_stator * 0.95)
                    break

            # Exit if voltage limit hit without adjustable B
            if V_coil > cfg.V_COIL_LIMIT and not cfg.B_SLED_ADJUSTABLE:
                break

        # G-load limiting
        # the centrifugal term is taken at the sled's speed in space, its speed over the casing plus the casing's own
        a_radial_net = phys.calc_net_radial_acceleration(v + cfg.V_CASING_SPACE, cfg.R_ORBIT, cfg.G_250)
        a_total_g = math.sqrt(a**2 + a_radial_net**2) / cfg.G_0

        # the limit is on the net outward load alone (round 21); the thrust is not throttled for it
        if a_radial_net > cfg.G_LOAD_MAX * cfg.G_0:
            g_load_limited = True
            if g_load_engage_v is None:
                g_load_engage_v = v
            print(f"\nNet outward load exceeds {cfg.G_LOAD_MAX:.1f}g at v={v/1000:.2f} km/s over the casing")
            print(f"Maximum achievable velocity for this g-limit reached.")
            break

        # Calculate power
        P_mech = phys.calc_power_mechanical(F, v)

        # HVDC power limit — throttle thrust if power would exceed grid capacity
        if cfg.P_HVDC_MAX is not None and P_mech > cfg.P_HVDC_MAX and v > 0:
            power_limited = True
            if power_limit_engage_v is None:
                power_limit_engage_v = v
            F = cfg.P_HVDC_MAX / v
            a = F / cfg.M_TOTAL
            P_mech = cfg.P_HVDC_MAX
            # Recompute g-load after power throttle
            a_total_g = math.sqrt(a**2 + a_radial_net**2) / cfg.G_0

        # HTS hysteresis losses and radiator width
        # Build params with current effective pitch for hysteresis calc
        if cfg.STATOR == "ruled":
            # the strip model's table, with the eddy loss in the tape's metal and the soldered layers
            _parts = phys.calc_stator_heat_strip(v, stator_table_eff, active_length_eff, cfg.N_LIM_SIDES)
            P_hyst = sum(_parts)
            for _k in range(3):
                E_heat_parts[_k] += _parts[_k] * dt
        else:
            hyst_params = dict(params)
            hyst_params['tau_p'] = tau_p_eff
            P_hyst = phys.calc_hysteresis_power(f_supply, I_stator, hyst_params,
                                                n_units_eff)
        E_hyst_cum += P_hyst * dt
        radiator_w = phys.calc_radiator_width(P_hyst, active_length_eff)

        # Calculate g-loads
        a_centrifugal = phys.calc_centrifugal_acceleration(v + cfg.V_CASING_SPACE, cfg.R_ORBIT)
        a_occupant_g = a_total_g

        # Update velocity and position
        v_new = v + a * dt
        x_new = x + v * dt

        # Update kinetic energy
        KE = phys.calc_kinetic_energy(cfg.M_TOTAL, v_new)

        # Track maximums
        max_values['thrust'] = max(max_values['thrust'], F)
        max_values['power'] = max(max_values['power'], P_mech)
        max_values['current'] = max(max_values['current'], I_stator)
        max_values['voltage'] = max(max_values['voltage'], V_coil)
        max_values['frequency'] = max(max_values['frequency'], f_supply)
        max_values['delta'] = max(max_values['delta'], delta)
        max_values['g_load'] = max(max_values['g_load'], a_occupant_g)
        max_values['hysteresis'] = max(max_values['hysteresis'], P_hyst)
        max_values['radiator_width'] = max(max_values['radiator_width'], radiator_w)

        # Data collection
        data_t.append(t)
        data_v.append(v)
        data_x.append(x)
        data_a.append(a)
        data_F.append(F)
        data_P_mech.append(P_mech)
        data_I_stator.append(I_stator)
        data_B_stator.append(B_stator)
        data_B_sled.append(B_sled)
        data_delta.append(delta)
        data_f_supply.append(f_supply)
        data_V_coil.append(V_coil)
        data_a_centrifugal.append(a_centrifugal)
        data_a_radial_net.append(a_radial_net)
        data_a_occupant_g.append(a_occupant_g)
        data_KE.append(KE)
        data_x_fraction.append(x / cfg.L_RING)
        data_P_hysteresis.append(P_hyst)
        data_E_hyst_cumulative.append(E_hyst_cum)
        data_radiator_width.append(radiator_w)

        # Update state
        v = v_new
        x = x_new
        t += dt
        step_count += 1

        # Periodic reporting
        if t >= next_report_time:
            minutes = t / 60.0
            km = x / 1000.0
            g_lim_str = " G-LIM" if (a_total_g >= cfg.G_LOAD_MAX * 0.99) else ""
            print(f"t = {minutes:7.1f} min | v = {v:8.1f} m/s | x = {km:10.1f} km | "
                  f"F = {F/1e6:6.2f} MN | P = {P_mech/1e9:6.2f} GW | "
                  f"I = {I_stator:6.1f} A | delta = {math.degrees(delta):5.1f} deg | "
                  f"g = {a_occupant_g:.3f}{g_lim_str}")
            next_report_time += 600.0

        # Safety check
        if t > 72000:
            print("\nSimulation time exceeded 20 hours - stopping")
            break

    # Final report
    total_time_min = t / 60.0
    total_time_hr = t / 3600.0
    total_distance_km = x / 1000.0
    fraction_of_ring = x / cfg.L_RING

    print("\n" + "=" * 80)
    print("SIMULATION COMPLETE")
    print("=" * 80)
    print(f"Launch mode:          {cfg.LAUNCH_MODE}")
    print(f"Final velocity:       {v:,.1f} m/s")
    print(f"Target velocity:      {cfg.V_LAUNCH:,.1f} m/s")
    print(f"Achievement:          {100 * v / cfg.V_LAUNCH:.1f}%")
    print(f"Total time:           {total_time_min:.1f} minutes ({total_time_hr:.2f} hours)")
    print(f"Distance traveled:    {total_distance_km:,.1f} km")
    print(f"Fraction of ring:     {fraction_of_ring:.1%}")
    print(f"Final KE:             {KE/1e12:.3f} TJ")
    print()
    print(f"Peak thrust:          {max_values['thrust']/1e6:.2f} MN")
    print(f"Peak power:           {max_values['power']/1e9:.2f} GW")
    print(f"Peak frequency:       {max_values['frequency']:.1f} Hz")
    print(f"Peak voltage:         {max_values['voltage']/1e3:.1f} kV")
    print(f"Peak current:         {max_values['current']:.1f} A")
    print(f"Peak load angle:      {math.degrees(max_values['delta']):.1f} deg")
    print(f"Peak g-load:          {max_values['g_load']:.3f} g")
    _a_out = phys.calc_net_radial_acceleration(v + cfg.V_CASING_SPACE, cfg.R_ORBIT, cfg.G_250)
    print(f"Release in space:     {v + cfg.V_CASING_SPACE:,.1f} m/s (the casing's own {cfg.V_CASING_SPACE:.1f} m/s added)")
    print(f"Net outward there:    {_a_out / cfg.G_0:.3f} g")
    print()
    if cfg.STATOR == "ruled":
        print(f"Peak back-EMF:        {max_values['emf']/1e3:.1f} kV")
        print(f"Peak inductive volts: {max_values['inductive']/1e3:.1f} kV")
        print()
        print(f"Stator tape heat:     {E_hyst_cum:.3e} J  ({E_hyst_cum/KE*100:.4f}% of the launch's energy)")
        print(f"  hysteresis:         {E_heat_parts[0]:.3e} J")
        print(f"  eddy, tape metal:   {E_heat_parts[1]:.3e} J")
        print(f"  soldered layers:    {E_heat_parts[2]:.3e} J")
        print(f"Peak stator heat:     {max_values['hysteresis']/1e6:.1f} MW  ({max_values['hysteresis']/(cfg.L_SLED/500.0)/1e3:,.0f} kW per 500 m site)")
        print()
        print(f"Power limited:        {stator_power_limited} (above {v_corner_eff/1000:.1f} km/s, at {cfg.P_STATOR_MAX/1e9:.2f} GW)")
    else:
        print(f"Total HTS hysteresis: {E_hyst_cum:.3e} J  ({E_hyst_cum/3.6e6:.1f} kWh)")
        print(f"Peak HTS hysteresis:  {max_values['hysteresis']/1e3:.2f} kW")
        print(f"Peak radiator width:  {max_values['radiator_width']:.4f} m")
        print()
    print(f"Voltage limited:      {voltage_limited}")
    print(f"Thrust limited:       {thrust_limited}")
    print(f"G-load limited:       {g_load_limited}", end="")
    if g_load_engage_v is not None:
        print(f" (engaged at {g_load_engage_v/1000:.2f} km/s)")
    else:
        print()
    if power_limited:
        print(f"HVDC power limit:     {cfg.P_HVDC_MAX/1e9:.1f} GW (engaged at {power_limit_engage_v/1000:.2f} km/s)")
    else:
        if cfg.P_HVDC_MAX is None:
            print("HVDC power limit:     None (disabled)")
        else:
            print(f"HVDC power limit:     {cfg.P_HVDC_MAX/1e9:.1f} GW (not reached)")

    print("=" * 80)

    success = (v >= cfg.V_LAUNCH * 0.99)
    launch_result.update(t=t, v=v, x=x, v_space=v + cfg.V_CASING_SPACE, a_out_g=_a_out / cfg.G_0, g_peak=max_values['g_load'],
                         E_heat=E_hyst_cum, E_heat_parts=list(E_heat_parts), g_load_limited=g_load_limited, g_load_engage_v=g_load_engage_v, KE=KE)
    if brake:
        run_lsm_braking(v, x0=x, t0=t, quick_mode=quick_mode)
    return success


def run_lsm_braking(v0, x0=0.0, t0=0.0, quick_mode=False):
    """Brake the empty sled from v0 (m/s over the casing) to rest with the LSM as a generator.

    The stator's field is shifted so that the sled's poles lead it: the load angle is -DELTA_MAX and the force of the
    current sheet reverses.  Its size is the launch's at the same speed: the coil current's limit up to the corner
    speed, and above it the stator's power, held by the same split between the sled's field and the coil current.  The
    coil's terminal voltage has the same size as in the launch at the same speed (the phasor sum does not depend on the
    sign of the load angle).  The heat in the stator's tape is the launch's at the same speed.  Fills brake_* and
    brake_result.  t and x run on from the release (t0, x0).
    """
    if cfg.STATOR != "ruled":
        print("\nBraking run: only for the ruled stator.  Not run.")
        return None
    dt = cfg.DT_QUICK if quick_mode else cfg.DT
    m = cfg.M_SLED_HARDWARE
    tau_p = cfg.TAU_P
    A_active = cfg.A_ACTIVE_TOTAL
    active_length = cfg.N_UNITS * cfg.N_POLES_PER_UNIT * cfg.TAU_P
    v_corner_eff = cfg.V_CORNER / cfg.WINDING_SHARE          # round 57: where this winding reaches the stator's power (5 km/s for the flat coil)
    stator_table_eff = dict(cfg.STATOR_TABLE, v_corner=v_corner_eff)
    t = t0; v = v0; x = x0
    E_mech = 0.0; E_heat = 0.0; heat_parts = [0.0, 0.0, 0.0]; impulse = 0.0
    mx = dict(thrust=0.0, power=0.0, voltage=0.0, emf=0.0, g_load=0.0, decel=0.0)
    voltage_limited = False; frame_limited = False; hvdc_limited = False; cap_limited = False
    t_corner = None
    while v > 0.0:
        f_supply = phys.calc_frequency(v, tau_p)
        s_lim = 1.0 if v <= v_corner_eff else v_corner_eff / v
        if s_lim >= 1.0 and t_corner is None:
            t_corner = t - t0
        B_sled = cfg.B_SLED_NOMINAL * s_lim**cfg.ALPHA_SLED
        I_stator = cfg.I_PEAK * s_lim**(1.0 - cfg.ALPHA_SLED)
        K1 = phys.calc_sheet_current_full_pitch(cfg.N_STATOR, I_stator, cfg.COILS_Q, tau_p, cfg.K_W)
        F_avail = cfg.WINDING_SHARE * phys.calc_thrust_current_sheet(K1, B_sled, cfg.DELTA_MAX, A_active)
        F = F_avail                                   # the size of the braking force; it acts against the motion
        delta = -cfg.DELTA_MAX                        # the sled's poles lead the stator's field
        if cfg.A_BRAKE_MAX_G is not None and F > m * cfg.A_BRAKE_MAX_G * cfg.G_0:
            cap_limited = True
            F = m * cfg.A_BRAKE_MAX_G * cfg.G_0
            delta = -math.asin(F * math.sin(cfg.DELTA_MAX) / F_avail)
        a = F / m
        E_coil = cfg.WINDING_SHARE * phys.calc_EMF(cfg.N_STATOR, v, B_sled, cfg.W_COIL, cfg.K_W)
        X_I = 2.0 * math.pi * f_supply * cfg.L_COIL * I_stator
        V_coil = phys.calc_coil_voltage(E_coil, X_I, abs(delta))
        if max(V_coil, E_coil) > cfg.V_COIL_LIMIT:
            voltage_limited = True
        # the empty sled's frame: the vector sum of the net outward acceleration (speed in space) and the deceleration
        a_radial_net = phys.calc_net_radial_acceleration(v + cfg.V_CASING_SPACE, cfg.R_ORBIT, cfg.G_250)
        a_total_g = math.sqrt(a**2 + a_radial_net**2) / cfg.G_0
        if a_total_g > cfg.G_FRAME_MAX:
            frame_limited = True
            a_sq = (cfg.G_FRAME_MAX * cfg.G_0)**2 - a_radial_net**2
            if a_sq <= 0:
                print(f"\nBraking run: the outward load alone exceeds the frame's {cfg.G_FRAME_MAX:.1f} g at {v/1000:.2f} km/s.  Stopped.")
                break
            a = min(a, math.sqrt(a_sq)); F = a * m
            a_total_g = math.sqrt(a**2 + a_radial_net**2) / cfg.G_0
        P_mech = F * v
        if cfg.P_HVDC_MAX is not None and P_mech > cfg.P_HVDC_MAX:
            hvdc_limited = True
            F = cfg.P_HVDC_MAX / v; a = F / m; P_mech = cfg.P_HVDC_MAX
        if a * dt > v:                                # the last step brings the sled just to rest
            a = v / dt; F = a * m; P_mech = F * v
        parts = phys.calc_stator_heat_strip(v, stator_table_eff, active_length, cfg.N_LIM_SIDES)
        P_heat = sum(parts)
        for k in range(3):
            heat_parts[k] += parts[k] * dt
        E_heat += P_heat * dt
        v_new = v - a * dt
        E_mech += 0.5 * m * (v * v - v_new * v_new)   # the kinetic energy the sled gives up in this step
        impulse += F * dt
        mx['thrust'] = max(mx['thrust'], F); mx['power'] = max(mx['power'], P_mech); mx['voltage'] = max(mx['voltage'], V_coil)
        mx['emf'] = max(mx['emf'], E_coil); mx['g_load'] = max(mx['g_load'], a_total_g); mx['decel'] = max(mx['decel'], a)
        brake_t.append(t); brake_v.append(v); brake_x.append(x); brake_F.append(F); brake_P_mech.append(P_mech)
        brake_V_coil.append(V_coil); brake_P_heat.append(P_heat); brake_g.append(a_total_g)
        x += v * dt; v = v_new; t += dt
        if v < 1e-9:
            v = 0.0
        if t - t0 > 72000:
            print("\nBraking run exceeded 20 hours - stopping")
            break
    dur = t - t0
    brake_result.update(v0=v0, m_sled=m, duration_s=dur, distance_m=x - x0, t_end=t, x_end=x, v_end=v, impulse=impulse,
                        E_mech=E_mech, E_heat=E_heat, E_heat_parts=heat_parts, E_returned=E_mech - E_heat,
                        F_peak=mx['thrust'], F_first=brake_F[0] if brake_F else 0.0, P_peak=mx['power'], V_peak=mx['voltage'], emf_peak=mx['emf'],
                        g_peak=mx['g_load'], decel_peak_g=mx['decel'] / cfg.G_0, t_corner_s=t_corner,
                        voltage_limited=voltage_limited, frame_limited=frame_limited, hvdc_limited=hvdc_limited, cap_limited=cap_limited)
    print("\n" + "=" * 80)
    print("BRAKING THE SLED (the LSM as a generator, from the release, no pause)")
    print("=" * 80)
    print(f"Sled mass:            {m:,.0f} kg")
    print(f"Speed at the start:   {v0:,.1f} m/s over the casing")
    print(f"Braking time:         {dur/60:.1f} minutes ({dur:,.1f} s)")
    print(f"Distance:             {(x - x0)/1000:,.1f} km ({(x - x0)/cfg.L_RING:.2f} laps)")
    print(f"Peak braking force:   {mx['thrust']/1e6:.2f} MN (at the start {brake_result['F_first']/1e6:.2f} MN)")
    print(f"Peak deceleration:    {mx['decel']/cfg.G_0:.3f} g")
    print(f"Peak power returned:  {mx['power']/1e9:.2f} GW (mechanical, at the sled)")
    print(f"Peak coil voltage:    {mx['voltage']/1e3:.1f} kV (back-EMF {mx['emf']/1e3:.1f} kV)")
    print(f"Peak load on frame:   {mx['g_load']:.3f} g (limit {cfg.G_FRAME_MAX:.1f} g)")
    if t_corner is not None:
        print(f"Power-limited for:    {t_corner/60:.1f} minutes, until the sled is down to {v_corner_eff/1000:.1f} km/s")
    print(f"Impulse given back:   {impulse:.4e} N s")
    print(f"Energy given up:      {E_mech/1e12:.1f} TJ")
    print(f"Stator tape heat:     {E_heat:.3e} J  ({E_heat/E_mech*100:.4f}% of it)")
    print(f"  hysteresis:         {heat_parts[0]:.3e} J")
    print(f"  eddy, tape metal:   {heat_parts[1]:.3e} J")
    print(f"  soldered layers:    {heat_parts[2]:.3e} J")
    if launch_result.get('E_heat'):
        print(f"  against the launch: {E_heat/launch_result['E_heat']:.3f} of the heat the launch left")
    print(f"Returned at the coils:{(E_mech - E_heat)/1e12:9.1f} TJ (inverter losses are not modelled)")
    print(f"Limits met:           voltage {voltage_limited}, frame load {frame_limited}, HVDC {hvdc_limited}, deceleration cap {cap_limited}")
    print("=" * 80)
    return brake_result


# =============================================================================
# PARAMETER DISPLAY
# =============================================================================

def print_parameters():
    """Display configuration parameters."""
    derived = cfg.calc_derived()

    print(f"\nConfiguration:")
    print(f"  Launch mode:            {cfg.LAUNCH_MODE}")
    if cfg.STATOR == "ruled":
        print("  Stator:                 the ruled 6 m stator (ORBITAL_RING_LSM_STATOR=table96 gives the old 130 m one)")
    print(f"  Pole pitch:             {cfg.TAU_P:.1f} m")
    print(f"  Stator turns:           {cfg.N_STATOR}")
    if cfg.STATOR == "ruled":
        print(f"  Coil tape:              {cfg.TAPE_WIDTH_MM:.0f} mm, {cfg.N_HTS_LAYERS} layers on edge, {cfg.STATOR_TABLE['tape_current']:.1f} A per tape")
        print(f"  Coil current (peak):    {cfg.I_PEAK:.1f} A")
        print(f"  Coils per phase per pole pitch, each side: {cfg.COILS_Q:.3f}")
        print(f"  Coils facing the sled:  {cfg.N_LIM_SIDES * 3 * cfg.COILS_Q * derived['n_units']:,.0f}")
        print(f"  Winding factor:         {cfg.K_W:.4f}")
        if cfg.WINDING_SHARE != 1.0:
            print(f"  Winding's share:        {cfg.WINDING_SHARE:.4f} of the flat coil's thrust for the same current (round 57; the book's coil is 1)")
        print(f"  Coil inductance:        {cfg.L_COIL*1e3:.3f} mH (self and mutual)")
        print(f"  Tape:                   {cfg.STATOR_TABLE['tape_kg_per_m_ring']:.2f} kg per meter of ring (turn {cfg.STATOR_TABLE['turn_length']:.0f} m)")
        print(f"  Above {cfg.V_CORNER/1000:.1f} km/s:         sled field as s^{cfg.ALPHA_SLED:.1f}, coil current as s^{1-cfg.ALPHA_SLED:.1f}, s = {cfg.V_CORNER/1000:.0f} km/s / v; power held at {cfg.P_STATOR_MAX/1e9:.2f} GW")
    print(f"  Air gap:                {cfg.G_GAP * 1000:.1f} mm")
    print(f"  Coil height:            {cfg.W_COIL:.2f} m")
    print("  Stator type:            Air-core")
    print(f"  Voltage limit:          {cfg.V_COIL_LIMIT / 1000:.0f} kV")
    print()
    print(f"  Sled length:            {cfg.L_SLED:,.0f} m")
    print(f"  Repeating unit length:  {derived['L_unit']:.1f} m")
    print(f"  Active fraction:        {derived['f_active']:.1%}")
    print(f"  Number of units:        {derived['n_units']}")
    print(f"  Total active area:      {derived['A_active_total']:,.1f} m²")
    print()
    print(f"  B_sled (nominal):       {cfg.B_SLED_NOMINAL:.3f} T")
    print(f"  B_sled adjustable:      {cfg.B_SLED_ADJUSTABLE}")
    print()
    print(f"  Sled hardware mass:     {derived['M_sled_hardware']:,.0f} kg")
    if cfg.M_SLED_PER_M != 525 or cfg.M_SLED_EXTRA:
        print(f"    of which:             {cfg.M_SLED_PER_M:,.1f} kg on each meter of {cfg.L_SLED:,.0f} m, and {cfg.M_SLED_EXTRA:,.0f} kg under the spacecraft")
    print(f"  Spacecraft mass:        {cfg.M_SPACECRAFT:,.0f} kg")
    print(f"  Total mass:             {derived['M_total']:,.0f} kg")
    print()
    print(f"  Target velocity:        {cfg.V_LAUNCH:,.0f} m/s")
    print(f"  Max acceleration:       {cfg.A_MAX_G:.2f} g")
    print(f"  G-load limit:           {cfg.G_LOAD_MAX:.1f} g")
    print(f"  Target KE:              {derived['KE_target'] / 1e12:.3f} TJ")
    print(f"  Max supply frequency:   {derived['f_max_supply']:.1f} Hz")
    if cfg.P_HVDC_MAX is not None:
        print(f"  HVDC power limit:       {cfg.P_HVDC_MAX/1e9:.1f} GW")
    else:
        print("  HVDC power limit:       None (disabled)")
    print()


# =============================================================================
# PLOTTING FUNCTIONS
# =============================================================================

def _param_subtitle():
    """Build parameter subtitle string from current config."""
    return (f"({cfg.LAUNCH_MODE}, "
            f"\u03c4\u209a: {cfg.TAU_P:.0f} m, N: {cfg.N_STATOR}, "
            f"{cfg.N_HTS_LAYERS}\u00d7{cfg.TAPE_WIDTH_MM:.0f} mm HTS, "
            f"m: {cfg.M_SPACECRAFT/1000:,.0f} t, "
            f"v: {cfg.V_LAUNCH/1000:.1f} km/s)")


def _time_axis(data_t):
    """Choose time unit (minutes or hours) based on duration."""
    if not data_t:
        return data_t, "Time (min)"
    t_total_min = data_t[-1] / 60.0
    if t_total_min > 120:
        return [t / 3600 for t in data_t], "Time (hr)"
    else:
        return [t / 60 for t in data_t], "Time (min)"


def plot_combined():
    """Create a 12-panel combined plot."""
    fig = plt.figure(figsize=(16, 16))
    gs = gridspec.GridSpec(4, 3, hspace=0.3, wspace=0.3)

    tx, t_label = _time_axis(data_t)

    # 1. Velocity
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.plot(tx, [v / 1000 for v in data_v], 'b-', linewidth=1)
    ax1.set_ylabel('Velocity (km/s)')
    ax1.set_xlabel(t_label)
    ax1.grid(True, alpha=0.3)
    ax1.set_title('Velocity')

    # 2. Acceleration
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.plot(tx, [a / cfg.G_0 for a in data_a], 'r-', linewidth=1)
    ax2.set_ylabel('Acceleration (g)')
    ax2.set_xlabel(t_label)
    ax2.grid(True, alpha=0.3)
    ax2.set_title('Acceleration')

    # 3. Thrust
    ax3 = fig.add_subplot(gs[0, 2])
    ax3.plot(tx, [F / 1e6 for F in data_F], 'purple', linewidth=1)
    ax3.set_ylabel('Thrust (MN)')
    ax3.set_xlabel(t_label)
    ax3.grid(True, alpha=0.3)
    ax3.set_title('Thrust')

    # 4. Power
    ax4 = fig.add_subplot(gs[1, 0])
    ax4.plot(tx, [P / 1e9 for P in data_P_mech], 'green', linewidth=1)
    ax4.set_ylabel('Power (GW)')
    ax4.set_xlabel(t_label)
    ax4.grid(True, alpha=0.3)
    ax4.set_title('Mechanical Power')

    # 5. Load angle
    ax5 = fig.add_subplot(gs[1, 1])
    ax5.plot(tx, [math.degrees(d) for d in data_delta], 'orange', linewidth=1)
    ax5.set_ylabel('Load Angle (deg)')
    ax5.set_xlabel(t_label)
    ax5.grid(True, alpha=0.3)
    ax5.set_title('Load Angle delta')

    # 6. Supply frequency
    ax6 = fig.add_subplot(gs[1, 2])
    ax6.plot(tx, data_f_supply, 'brown', linewidth=1)
    ax6.set_ylabel('Frequency (Hz)')
    ax6.set_xlabel(t_label)
    ax6.grid(True, alpha=0.3)
    ax6.set_title('Supply Frequency')

    # 7. Current and Voltage (dual axis)
    ax7 = fig.add_subplot(gs[2, 0])
    ax7_twin = ax7.twinx()
    ax7.plot(tx, data_I_stator, 'b-', linewidth=1, label='Current')
    ax7_twin.plot(tx, [V / 1000 for V in data_V_coil], 'r-', linewidth=1, label='Voltage')
    ax7.set_ylabel('Current (A)', color='b')
    ax7_twin.set_ylabel('Voltage (kV)', color='r')
    ax7.set_xlabel(t_label)
    ax7.grid(True, alpha=0.3)
    ax7.set_title('Stator Current & Coil Voltage')

    # 8. Magnetic fields
    ax8 = fig.add_subplot(gs[2, 1])
    ax8.plot(tx, data_B_stator, 'b-', linewidth=1, label='B_stator')
    ax8.plot(tx, data_B_sled, 'r--', linewidth=1, label='B_sled')
    ax8.set_ylabel('Magnetic Field (T)')
    ax8.set_xlabel(t_label)
    ax8.legend()
    ax8.grid(True, alpha=0.3)
    ax8.set_title('Magnetic Fields')

    # 9. Occupant g-load
    ax9 = fig.add_subplot(gs[2, 2])
    ax9.plot(tx, data_a_occupant_g, 'darkred', linewidth=1)
    ax9.axhline(cfg.G_LOAD_MAX, color='red', ls='--', alpha=0.5, lw=1,
                label=f'{cfg.G_LOAD_MAX:.0f}g limit')
    ax9.set_ylabel('G-load (g)')
    ax9.set_xlabel(t_label)
    ax9.legend()
    ax9.grid(True, alpha=0.3)
    ax9.set_title('Occupant G-Load')

    # 10. HTS Hysteresis Power
    ax10 = fig.add_subplot(gs[3, 0])
    ax10.plot(tx, [P / 1000 for P in data_P_hysteresis], '#CC79A7', linewidth=1)
    ax10.set_ylabel('HTS Hyst (kW)')
    ax10.set_xlabel(t_label)
    ax10.grid(True, alpha=0.3)
    ax10.set_title('HTS Hysteresis Power')

    # 11. Radiator Width
    ax11 = fig.add_subplot(gs[3, 1])
    ax11.plot(tx, data_radiator_width, '#0072B2', linewidth=1)
    ax11.set_ylabel('Radiator Width (m)')
    ax11.set_xlabel(t_label)
    ax11.grid(True, alpha=0.3)
    ax11.set_title('Cryo Radiator Width')

    # 12. Cumulative Hysteresis Energy
    ax12 = fig.add_subplot(gs[3, 2])
    ax12.plot(tx, [E / 3.6e6 for E in data_E_hyst_cumulative], '#009E73', linewidth=1)
    ax12.set_ylabel('Energy (kWh)')
    ax12.set_xlabel(t_label)
    ax12.grid(True, alpha=0.3)
    ax12.set_title('Cumulative Hysteresis Energy')

    # Overall title
    fig.suptitle(f"LSM Mass Driver Launch Profile\n{_param_subtitle()}",
                 fontsize=14, fontweight='bold')

    if cfg.SAVE_GRAPHS:
        os.makedirs(cfg.GRAPH_OUTPUT_DIR, exist_ok=True)
        filepath = os.path.join(cfg.GRAPH_OUTPUT_DIR, f"lsm_combined.{cfg.GRAPH_FORMAT}")
        plt.savefig(filepath, dpi=cfg.GRAPH_DPI, bbox_inches='tight')
        print(f"Saved combined plot: {filepath}")
        plt.close(fig)
    else:
        plt.show()


def plot_individual(keyword):
    """Create individual plot based on keyword."""
    tx, t_label = _time_axis(data_t)

    plots = {
        'velocity': (data_v, 'Velocity (m/s)', 'Velocity', 'blue', lambda y: y),
        'accel': (data_a, 'Acceleration (g)', 'Acceleration', 'red', lambda y: y / cfg.G_0),
        'thrust': (data_F, 'Thrust (MN)', 'Thrust', 'purple', lambda y: y / 1e6),
        'power': (data_P_mech, 'Power (GW)', 'Mechanical Power', 'green', lambda y: y / 1e9),
        'delta': (data_delta, 'Load Angle (deg)', 'Load Angle delta', 'orange', lambda y: math.degrees(y)),
        'frequency': (data_f_supply, 'Frequency (Hz)', 'Supply Frequency', 'brown', lambda y: y),
        'voltage': (data_V_coil, 'Voltage (kV)', 'Coil Voltage', 'red', lambda y: y / 1000),
        'current': (data_I_stator, 'Current (A)', 'Stator Current', 'blue', lambda y: y),
        'bfield': (data_B_stator, 'Magnetic Field (T)', 'Stator Field', 'navy', lambda y: y),
        'gload': (data_a_occupant_g, 'G-load (g)', 'Occupant G-Load', 'darkred', lambda y: y),
        'hysteresis': (data_P_hysteresis, 'HTS Hyst (kW)', 'HTS Hysteresis Power', '#CC79A7', lambda y: y / 1000),
        'radiator_width': (data_radiator_width, 'Radiator Width (m)', 'Cryo Radiator Width', '#0072B2', lambda y: y),
        'E_hyst': (data_E_hyst_cumulative, 'Hyst Energy (kWh)', 'Cumulative Hysteresis Energy', '#009E73', lambda y: y / 3.6e6),
    }

    if keyword not in plots:
        print(f"Unknown plot keyword: {keyword}")
        return

    data, ylabel, title, color, transform = plots[keyword]
    y_plot = [transform(y) for y in data]

    fig, ax = plt.subplots(figsize=(cfg.GRAPH_WIDTH_INCHES, cfg.GRAPH_HEIGHT_INCHES))
    ax.plot(tx, y_plot, color=color, linewidth=1.5)
    ax.set_xlabel(t_label, fontsize=12)
    ax.set_ylabel(ylabel, fontsize=12)
    ax.set_title(f"{title}\n{_param_subtitle()}", fontsize=12, fontweight='bold')
    ax.grid(True, alpha=0.3)

    if cfg.SAVE_GRAPHS:
        os.makedirs(cfg.GRAPH_OUTPUT_DIR, exist_ok=True)
        filepath = os.path.join(cfg.GRAPH_OUTPUT_DIR, f"lsm_{keyword}.{cfg.GRAPH_FORMAT}")
        plt.savefig(filepath, dpi=cfg.GRAPH_DPI, bbox_inches='tight')
        print(f"Saved plot: {filepath}")
        plt.close(fig)
    else:
        plt.show()


def save_csv():
    """Export time-series data to CSV."""
    os.makedirs(cfg.GRAPH_OUTPUT_DIR, exist_ok=True)
    filepath = os.path.join(cfg.GRAPH_OUTPUT_DIR, "lsm_data.csv")

    with open(filepath, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow([
            't (s)', 'v (m/s)', 'x (m)', 'a (m/s^2)', 'F (N)', 'P_mech (W)',
            'I_stator (A)', 'B_stator (T)', 'B_sled (T)', 'delta (rad)',
            'f_supply (Hz)', 'V_coil (V)', 'a_centrifugal (m/s^2)',
            'a_radial_net (m/s^2)', 'a_occupant_g (g)', 'KE (J)', 'x_fraction',
            'P_hysteresis (W)', 'E_hyst_cumulative (J)', 'radiator_width (m)'
        ])

        for i in range(len(data_t)):
            writer.writerow([
                data_t[i], data_v[i], data_x[i], data_a[i], data_F[i], data_P_mech[i],
                data_I_stator[i], data_B_stator[i], data_B_sled[i], data_delta[i],
                data_f_supply[i], data_V_coil[i], data_a_centrifugal[i],
                data_a_radial_net[i], data_a_occupant_g[i], data_KE[i], data_x_fraction[i],
                data_P_hysteresis[i], data_E_hyst_cumulative[i], data_radiator_width[i]
            ])

    print(f"Saved CSV data: {filepath}")


# =============================================================================
# COMMAND-LINE INTERFACE
# =============================================================================

def main():
    """Main entry point with command-line argument parsing."""
    quick_mode = False
    brake_flag = False
    save_csv_flag = False
    plot_keywords = []

    # Parse arguments
    if len(sys.argv) > 1:
        if "--help" in sys.argv or "-h" in sys.argv:
            print(__doc__)
            return

        for arg in sys.argv[1:]:
            if arg == "--quick":
                quick_mode = True
            elif arg == "--brake":
                brake_flag = True
            elif arg.startswith("--brake-accel="):
                cfg.A_BRAKE_MAX_G = float(arg.split("=")[1])
            elif arg == "--save-csv":
                save_csv_flag = True
            elif arg == "--crew":
                cfg.LAUNCH_MODE = "crew"
            elif arg == "--cargo":
                cfg.LAUNCH_MODE = "cargo"
            elif arg.startswith("--g-limit="):
                cfg.G_LOAD_MAX = float(arg.split("=")[1])
            elif arg.startswith("--v_launch="):
                cfg.V_LAUNCH = float(arg.split("=")[1])
            elif arg.startswith("--accel="):
                cfg.A_MAX_G = float(arg.split("=")[1])
            elif arg.startswith("--mass="):
                cfg.M_SPACECRAFT = float(arg.split("=")[1]) * 1000
            elif arg.startswith("--B_sled="):
                cfg.B_SLED_NOMINAL = float(arg.split("=")[1])
            elif arg.startswith("--tau_p="):
                cfg.TAU_P = float(arg.split("=")[1])
            elif arg.startswith("--N_stator="):
                cfg.N_STATOR = int(arg.split("=")[1])
            elif arg.startswith("--stator="):
                pass                                   # read before lsm_config was imported (top of this file)
            elif arg.startswith("--winding-share="):
                cfg.WINDING_SHARE = float(arg.split("=")[1])
            elif arg == "--adjustable-B":
                cfg.B_SLED_ADJUSTABLE = True
            elif arg.startswith("--sled-length="):
                cfg.L_SLED = float(arg.split("=")[1])
            elif arg.startswith("--sled-kg-per-m="):
                cfg.M_SLED_PER_M = float(arg.split("=")[1])
            elif arg.startswith("--sled-extra-t="):
                cfg.M_SLED_EXTRA = float(arg.split("=")[1]) * 1000
            elif arg.startswith("--p_hvdc_max="):
                cfg.P_HVDC_MAX = float(arg.split("=")[1])
            elif arg == "--no_power_limit":
                cfg.P_HVDC_MAX = None
            else:
                plot_keywords.append(arg)

    # Apply launch mode (sets V_LAUNCH and G_LOAD_MAX unless overridden)
    # Only apply if V_LAUNCH wasn't explicitly set via --v_launch
    if not any(a.startswith("--v_launch=") for a in sys.argv[1:]):
        cfg.apply_launch_mode()

    # Recalculate derived parameters
    cfg.calc_derived()

    # Run simulation
    success = run_lsm_simulation(quick_mode, brake=brake_flag)

    # Save CSV if requested
    if save_csv_flag:
        save_csv()

    # Generate plots
    if plot_keywords:
        if "combined" in plot_keywords:
            plot_combined()
        if "all" in plot_keywords:
            for kw in ['velocity', 'accel', 'thrust', 'power', 'delta',
                      'frequency', 'voltage', 'current', 'bfield', 'gload',
                      'hysteresis', 'radiator_width', 'E_hyst']:
                plot_individual(kw)
        else:
            for kw in plot_keywords:
                if kw != "combined":
                    plot_individual(kw)


if __name__ == "__main__":
    main()
