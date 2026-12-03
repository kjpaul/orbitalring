#!/usr/bin/env python3
"""
A check of the solar model of power_physics.py against a direct calculation: three effects the model leaves out or simplifies.
Book: Orbital Ring Engineering, Volume I: Chapter 8 (291 W/m2, the ring-mounted panels at 700 km) and Chapter 12 (293 W/m2, the
suspended array at 600 km).  Report only: this tool changes nothing in power_physics.py or power_config.py.
Run: python tools/ch08_solar_model_check.py
Environment: ORBITAL_RING_ALT_KM, ORBITAL_RING_CABLE, ORBITAL_RING_HW_KGM (the ring, through ring_altitude.py).  The tool sets
ORBITAL_RING_ARRAY_OFFSET_KM itself for the two cases (0 and 100 km) when it asks the repository's model for its own average.

The model (power_physics.py): a bifacial panel, the outward face lit by S0 cos(phi) for |phi| < 90 degrees, the inward face by
the reflected light A S0 (R_E / r)^2 (1 + cos phi) / 2, the sum times the cell efficiency and the coating factor; the Sun in the
plane of the ring.  phi is the angle around the ring from the point under the Sun.

The three effects:
1. Direct sunlight on the inward face.  Between phi = 90 degrees and the edge of the Earth's shadow, 180 - asin(R_E / r), the Sun
   is below the panel's horizon but not behind the Earth, and it lights the inward face with S0 |cos phi|.  The model has zero.
2. The reflected light.  In place of the phase law, an integration over the part of the Earth the panel sees: a Lambertian sphere
   of one albedo, each surface element lit by S0 times the cosine of its solar zenith angle, the panel facing straight down.
   A surface element at the angle gamma from the point under the panel and the azimuth psi sends to the panel
       dE = (A S0 mu0 / pi) cos(theta_e) cos(theta_p) / d^2 dA,     dA = R_E^2 sin(gamma) dgamma dpsi,
   with d^2 = r^2 + R_E^2 - 2 r R_E cos(gamma), cos(theta_e) = (r cos gamma - R_E) / d, cos(theta_p) = (r - R_E cos gamma) / d,
   and mu0 the cosine of the element's solar zenith angle (zero on the night side); gamma runs to acos(R_E / r), the horizon.
3. The seasons.  The ring is equatorial, so the Sun stands at its declination delta out of the ring's plane:
   sin(delta) = sin(23.44 deg) sin(lambda), lambda the Sun's longitude, taken uniform over the year.  The direct light on either
   face goes as cos(delta), the shadow's edge moves (a panel is in the shadow when it is behind the Earth, cos(phi) cos(delta) < 0,
   and nearer the Sun-Earth line than R_E), and the reflected light is integrated with the Sun where it is.  For the model's own
   phase law the phase angle is taken as the angle between the Sun and the panel seen from the Earth's center, whose cosine is
   cos(phi) cos(delta).

What the Lambertian Earth of one albedo leaves out is said at the end of the output.
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))   # the repository root, for the imports below
import math
import os
import subprocess
import sys

import numpy as np

import ring_altitude as ring
import power_config as cfg

S0 = cfg.SOLAR_CONSTANT
ALB = cfg.EARTH_ALBEDO
R_E = cfg.R_EARTH
ETA = cfg.CELL_EFFICIENCY * cfg.AR_BOOST * cfg.PANEL_PACKING      # light to electricity, as panel_electrical_output() has it
OBLIQUITY = math.radians(23.44)                                    # the tilt of the Earth's axis (typed; not in the repository)
N_PHI, N_GAMMA, N_PSI, N_LAMBDA = 1440, 240, 240, 12                # midpoint rule; half the ring and a quarter of the year by symmetry
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def repository_average(offset_km):
    """The model's own average, asked of power_physics.py in a fresh process with the array offset set."""
    code = "import power_physics as p, power_config as c; r = p.compute_ring_power_profile(1.0); print(c.R_ORBIT, r['p_avg_per_m2'], r['p_peak_per_m2'])"
    env = dict(os.environ, ORBITAL_RING_ARRAY_OFFSET_KM=str(offset_km))
    out = subprocess.run([sys.executable, "-c", code], cwd=HERE, env=env, capture_output=True, text=True).stdout.split()
    return float(out[-3]), float(out[-2]), float(out[-1])


def lit(phi, delta, r):
    """The sunlit share of each cell of the phi grid, 1 before the Earth's shadow and 0 inside it.  A panel is in the shadow (a
    cylinder of radius R_E behind the Earth) when cos(phi) cos(delta) < -sqrt(1 - (R_E / r)^2); the cell that holds the edge gets
    the share of its width that is lit, so that the average does not depend on where the edge falls in the grid."""
    x = math.sqrt(1.0 - (R_E / r) ** 2) / math.cos(delta)
    if x >= 1.0:
        return np.ones(len(phi))                       # the Sun is so far out of the plane that the ring is never in the shadow
    edge = math.acos(-x)
    dphi = math.pi / len(phi)
    return np.clip((edge - (phi - dphi / 2.0)) / dphi, 0.0, 1.0)


def reflected_integrated(phi, delta, r):
    """The reflected light on the inward face (W/m2) at each phi, by the integration over the visible cap of a Lambertian Earth."""
    g_max = math.acos(R_E / r)
    g = (np.arange(N_GAMMA) + 0.5) * g_max / N_GAMMA
    psi = (np.arange(N_PSI) + 0.5) * 2.0 * math.pi / N_PSI
    G, PSI = np.meshgrid(g, psi, indexing="ij")
    d2 = r * r + R_E * R_E - 2.0 * r * R_E * np.cos(G)
    kernel = (r * np.cos(G) - R_E) * (r - R_E * np.cos(G)) / d2 ** 2 * R_E ** 2 * np.sin(G) * (g_max / N_GAMMA) * (2.0 * math.pi / N_PSI)
    cg, sg_cpsi, sg_spsi = np.cos(G), np.sin(G) * np.cos(PSI), np.sin(G) * np.sin(PSI)
    out = np.empty(len(phi))
    cd, sd = math.cos(delta), math.sin(delta)
    for k, p in enumerate(phi):
        mu0 = cd * (cg * math.cos(p) - sg_cpsi * math.sin(p)) + sd * sg_spsi      # cosine of the element's solar zenith angle
        out[k] = ALB * S0 / math.pi * float(np.sum(np.clip(mu0, 0.0, None) * kernel))
    return out


def averages(r, delta):
    """Electrical output averaged around the ring (W/m2) for the model and the three variants, with the Sun at declination delta.
    Returns a dict, and the profiles at delta for the callers that want them."""
    phi = (np.arange(N_PHI) + 0.5) * math.pi / N_PHI                       # half the ring; the other half is its mirror image
    cd = math.cos(delta)
    cphi = np.cos(phi)
    direct_out = S0 * cd * np.clip(cphi, 0.0, None)                         # the outward face
    direct_in = S0 * cd * np.clip(-cphi, 0.0, None) * lit(phi, delta, r)    # the inward face, between 90 degrees and the shadow
    peak = ALB * S0 * (R_E / r) ** 2
    refl_model = peak * 0.5 * (1.0 + cphi * cd)                             # the model's phase law (cos of the phase angle = cos phi cos delta)
    refl_int = reflected_integrated(phi, delta, r)
    prof = dict(phi=phi, direct_out=direct_out, direct_in=direct_in, refl_model=refl_model, refl_int=refl_int)
    avg = dict(model=ETA * float(np.mean(direct_out + refl_model)),
               with_inward=ETA * float(np.mean(direct_out + direct_in + refl_model)),
               with_integration=ETA * float(np.mean(direct_out + refl_int)),
               both=ETA * float(np.mean(direct_out + direct_in + refl_int)),
               light_direct_out=float(np.mean(direct_out)), light_direct_in=float(np.mean(direct_in)),
               light_refl_model=float(np.mean(refl_model)), light_refl_int=float(np.mean(refl_int)))
    return avg, prof


def yearly(r):
    """The averages over a year: the Sun's longitude uniform, sin(delta) = sin(obliquity) sin(lambda); a quarter of the year by symmetry."""
    lam = (np.arange(N_LAMBDA) + 0.5) * (math.pi / 2.0) / N_LAMBDA
    acc, cos_mean = None, 0.0
    for l_ in lam:
        delta = math.asin(math.sin(OBLIQUITY) * math.sin(l_))
        a, _ = averages(r, delta)
        cos_mean += math.cos(delta) / N_LAMBDA
        acc = a if acc is None else {k: acc[k] + a[k] for k in a}
    return {k: v / N_LAMBDA for k, v in acc.items()}, cos_mean


def flow_at_width(prof, key_sets, r_ring, site_power):
    """For the report on what would move: the panel width that matches site_power per 500 m site, and the peak flow around the
    ring with that width, for a profile made of the named light terms.  The ring's own radius and length, as power_physics has them."""
    light = sum(prof[k] for k in key_sets)
    elec = ETA * light                                                       # W/m2 on half the ring, phi from 0 to 180 degrees
    avg = float(np.mean(elec))
    demand_m = round(cfg.L_RING / cfg.LIM_SPACING) * site_power / cfg.L_RING
    width = demand_m / avg
    net = elec * width - demand_m                                            # W per meter of ring
    dphi = math.pi / N_PHI
    flow = np.cumsum(net) * r_ring * dphi                                    # from the point under the Sun outward; zero there by symmetry
    k = int(np.argmax(np.abs(flow)))
    return avg, width, abs(float(flow[k])), math.degrees(prof["phi"][k] + dphi / 2.0)


def main():
    print("=" * 110)
    print("A CHECK OF THE SOLAR MODEL OF power_physics.py (report only; no default is changed)")
    print("=" * 110)
    print(f"Constants of the repository: S0 {S0:.0f} W/m2, albedo {ALB:.2f}, Earth radius {R_E / 1e3:,.0f} km, cell efficiency {cfg.CELL_EFFICIENCY:.2f},"
          f" coating factor {cfg.AR_BOOST:.4f}; light to electricity {ETA:.5f}.")
    print(f"Typed here: the obliquity {math.degrees(OBLIQUITY):.2f} degrees.  Grid: {N_PHI} points on half the ring, {N_GAMMA} x {N_PSI} on the visible cap,"
          f" {N_LAMBDA} points on a quarter of the year.")
    cases = [(0.0, "ring-mounted panels (Chapter 8)"), (100.0, "suspended array (Chapter 12)")]
    results = {}
    for offset, label in cases:
        r_repo, avg_repo, peak_repo = repository_average(offset)
        r = R_E + ring.ALTITUDE - offset * 1e3
        print()
        print("-" * 110)
        print(f"Array at {(r - R_E) / 1e3:,.0f} km (ring at {ring.ALTITUDE / 1e3:,.0f} km, array offset {offset:.0f} km): {label}")
        print("-" * 110)
        print(f"  radius {r / 1e3:,.0f} km (power_config with this offset: {r_repo / 1e3:,.0f} km); the Earth's shadow begins at"
              f" {180.0 - math.degrees(math.asin(R_E / r)):.2f} degrees; the horizon is {math.degrees(math.acos(R_E / r)):.2f} degrees of arc from the point under the panel.")
        eq, prof = averages(r, 0.0)
        yr, cos_mean = yearly(r)
        sol, _ = averages(r, OBLIQUITY)
        print(f"  The model's average from power_physics.py itself: {avg_repo:.2f} W/m2 (peak {peak_repo:.1f}); this tool's copy of the model: {eq['model']:.2f} W/m2.")
        closed = S0 / math.pi * (1.0 - R_E / r)
        print(f"\n  Light on the panel averaged around the ring, Sun in the ring's plane (W/m2 of light):")
        print(f"    direct, outward face                         {eq['light_direct_out']:8.2f}   (S0 / pi = {S0 / math.pi:.2f})")
        print(f"    direct, inward face, 90 degrees to the shadow {eq['light_direct_in']:7.2f}   ((S0 / pi)(1 - R_E / r) = {closed:.2f}); as electricity {ETA * eq['light_direct_in']:.2f}")
        print(f"    reflected, the model's phase law             {eq['light_refl_model']:8.2f}")
        print(f"    reflected, the integration                   {eq['light_refl_int']:8.2f}")
        peak = ALB * S0 * (R_E / r) ** 2
        print(f"\n  The reflected light at points around the ring (W/m2 of light):")
        print(f"    {'phi deg':>8} {'phase law':>10} {'integration':>12}")
        for deg in (0, 30, 60, 90, 100, 110, 120, 150, 180):
            p = np.array([math.radians(deg) if deg else 1e-9])
            print(f"    {deg:8d} {peak * 0.5 * (1.0 + math.cos(math.radians(deg))):10.1f} {float(reflected_integrated(p, 0.0, r)[0]):12.1f}")
        print(f"\n  Electrical output averaged around the ring (W/m2):")
        print(f"    {'':50} {'equinox':>9} {'solstice':>9} {'year':>9}")
        rows = [("the model", "model"), ("with the direct sunlight on the inward face", "with_inward"),
                ("with the reflected light from the integration", "with_integration"), ("the two together", "both")]
        for name, key in rows:
            print(f"    {name:50} {eq[key]:9.2f} {sol[key]:9.2f} {yr[key]:9.2f}")
        print(f"    (mean of cos(delta) over the year {cos_mean:.4f}; at the solstices {math.cos(OBLIQUITY):.4f})")
        results[offset] = dict(eq=eq, yr=yr, sol=sol, prof=prof, r=r, avg_repo=avg_repo)

    # ---- what would move
    print()
    print("-" * 110)
    print("What would move if the model were changed (nothing is changed here)")
    print("-" * 110)
    res = results[0.0]
    r_ring = R_E + ring.ALTITUDE
    print("  Chapter 8, the ring-mounted panels at 12 MW per site (Sun in the ring's plane):")
    print(f"    {'profile':50} {'average':>9} {'width':>9} {'peak flow':>10} {'at':>8}")
    print(f"    {'':50} {'W/m2':>9} {'m':>9} {'GW':>10} {'deg':>8}")
    for name, keys in (("the model", ("direct_out", "refl_model")), ("with the direct sunlight on the inward face", ("direct_out", "direct_in", "refl_model")),
                       ("with the reflected light from the integration", ("direct_out", "refl_int")), ("the two together", ("direct_out", "direct_in", "refl_int"))):
        avg, width, peak_flow, at = flow_at_width(res["prof"], keys, r_ring, 12e6)
        print(f"    {name:50} {avg:9.2f} {width:9.2f} {peak_flow / 1e9:10.1f} {at:8.1f}")
    print("    The width is the demand over the average; the year's average would widen it by the ratio in the table above.")
    print("    Everything sized from the average or the flow follows: the panel area per site, the HVDC conductor area and mass,")
    print("    Equation 8.2's expanded power, the noon and dawn outputs quoted in Chapter 8, and Figure 8.1.")
    res12 = results[100.0]
    print(f"  Chapter 12, the suspended array: its average is {res12['avg_repo']:.2f} W/m2 in the model; the two effects together give {res12['eq']['both']:.2f}")
    print(f"    at the equinoxes and {res12['yr']['both']:.2f} over the year.  The array's width, area and mass for a given power (Table 12.1) scale with the inverse.")

    print()
    print("-" * 110)
    print("What a Lambertian Earth of one albedo leaves out (general knowledge, not checked against a source here: UNVERIFIED)")
    print("-" * 110)
    print("  1. The real Earth reflects more at grazing angles of the Sun (clouds and haze scatter forward, the sea has a glint), so")
    print("     near the terminator, where the panel at 90 degrees looks, the integration is likely too low.")
    print("  2. The albedo is not one number.  0.30 is close to the global mean; the tropical oceans under an equatorial ring are")
    print("     darker than that under clear sky and brighter under cloud, so the value under the ring varies by place and by day.")
    print("  3. The integration has no atmosphere: no twilight and no refraction.  Both add a little light past the terminator.")
    print("  4. The model gives the inward face the same efficiency as the outward face.  A bifacial cell's rear face is usually")
    print("     somewhat less efficient, which lowers both the reflected term and the inward direct term, in the model and here.")
    print("  5. The shadow is taken as a sharp cylinder; the penumbra is a fraction of a degree of the ring and is left out.")
    print("=" * 110)


if __name__ == "__main__":
    main()
