#!/usr/bin/env python3
"""
Round 26 (8 December 2026): Section 11.6 with no vertical lines in the hold, and a study of what holds the ring in its own plane.
Brief: Vol_III/Claude_Code_instructions_round26_no_vertical_lines_2026-12-08.md.   Book: Orbital Ring Engineering, Volume III, Chapter 11
(Section 11.6, Table 11.3, the summary), Chapter 19 (Table 19.2), Chapter 17 (Section 17.6).

Part A.  Round 25's method (tools/round25_f2_rows.py) with the number of guide lines set to zero and nothing else changed.  Layout F2's
         reaction lines are read from round 24's log and not changed.  The launches, the braking and the casing's integrator are round 20's ;
         the crewed launch is round 21's call ; the lines are round 9's model.  Old against new for every number the book prints, then
         the one-way layout with no vertical lines, and the reaction lines re-sized to the whole 6.37 kg/m (a side row).
Part B.  A study.  The force on the whole ring when it sits off-center in the plane of the equator, what the lines give back
         (round 9's elastic hanging line with its top raised), and the standing push of the Earth's own field (EGM2008).

Nothing here changes a default.  Rounds 20 to 25 and their logs are read and not edited.

Run from Python/orbitalring:  python tools/round26_no_vertical_lines.py          (about 2 minutes)
Log: runs/round26_logs/round26_no_vertical_lines.txt and .json ; the simulation's own printing for each run: runs/round26_logs/lsm_<case>.txt
"""
import ast, contextlib, gzip, io, json, math, os, sys, time

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import numpy as np
from scipy.optimize import brentq, root
import ring_altitude as R

T_START = time.time()
LOG_DIR = os.path.join(ROOT, "runs", "round26_logs"); os.makedirs(LOG_DIR, exist_ok=True)
_buf = io.StringIO()
def P(s=""):
    print(s); _buf.write(s + "\n"); sys.stdout.flush()
OUT = {}
def jl(*p): return json.load(open(os.path.join(ROOT, "runs", *p), encoding="utf-8"))
L20 = jl("round20_logs", "round20_brake_felt_pods.json"); L21 = jl("round21_logs", "round21_crew_limit.json"); L24 = jl("round24_logs", "round24_layout_f.json"); L23 = jl("round23_logs", "round23_reaction_vs_guide.json")
O25 = jl("round25_logs", "round25_f2_rows.json")

# ---------------------------------------------------------------------------------------------------------------------
# layout F2's reaction lines from round 24's log ; the guide lines set to zero
Y = next(y for y in L24["layouts"] if y["key"] == "F2-100")
s = Y["s"]; k_line = Y["k_line"]; F_BUILT = Y["F_kN"]*1e3; n_lines = Y["n_react_lines"]; n_pairs = n_lines/2
N_GUIDE_OLD = Y["n_guide_lines"]; K_G = L23["guide"]["k_p_round"]; K_OLD25 = Y["hold"]
n_guide = 0.0
K = n_lines*k_line
assert abs(K - Y["hold_react"]) < 1e-6 and abs(K_OLD25 - K - N_GUIDE_OLD*K_G) < 1e-6

# round 20's launch, braking and integrator
src20 = open(os.path.join(HERE, "round20_brake_felt_pods.py"), encoding="utf-8").read(); cut = src20.index('P("Round 20.'); assert cut > 0
g20 = {"__name__": "round20_prefix", "__file__": os.path.join(HERE, "round20_brake_felt_pods.py")}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src20[:cut], "round20_brake_felt_pods.py (prefix)", "exec"), g20)
g20["LOG_DIR"] = LOG_DIR
lsm_run = g20["lsm_run"]; cfg = g20["cfg"]; e1 = g20["e1"]; e2 = g20["e2"]
M_CAS = g20["M_CAS"]; F_LIM = g20["F_LIM"]; Lr = g20["Lr"]; rebin = g20["rebin"]; swing_once = g20["swing_once"]; swing_daily = g20["swing_daily"]; undamped = g20["undamped"]
C = 2*math.sqrt(K*M_CAS); OM = math.sqrt(K/M_CAS); PERIOD = 2*math.pi/OM
F_LAUNCH = 83.29e6

P("Round 26.  Section 11.6 with no vertical lines in the hold ; what holds the ring in its own plane.")
P("\n" + "#"*118 + "\nPART A.  Round 25's rows on the hold of the reaction lines alone\n" + "#"*118)
P("Layout F2's reaction lines from round 24's log, unchanged: %.1f lines in opposed pairs every 25 km, each %.4f times the design line, %.3f t, built for %.2f kN along the ring, %.4f N/m."
  % (n_lines, s, Y["mass_t"], F_BUILT/1e3, k_line))
P("Guide lines: none (rounds 24 and 25 had %.1f at %.4f N/m, %.1f N/m of the hold)." % (N_GUIDE_OLD, K_G, N_GUIDE_OLD*K_G))
P("Hold %.1f N/m (was %.1f) ; casing %.4e kg ; period %.0f s, %.2f h (was %.0f s, %.2f h) ; LIMs damping at the critical rate %.3e N s/m, limited to %.1f MN."
  % (K, K_OLD25, M_CAS, PERIOD, PERIOD/3600, O25["layout"]["period_s"], O25["layout"]["period_s"]/3600, C, F_LIM/1e6))

def runs_of(c):
    """The two pushes of one launch on the casing, in 10 s steps: sled not braked, and braked (the braking pushes the casing the other way)."""
    Fl = c["F"]; Fb = c["FB"]
    return {"not braked": (rebin(Fl, 0.1, 10.0), float(Fl.sum()*0.1), len(Fl)*0.1), "braked": (rebin(np.concatenate((Fl, -Fb)), 0.1, 10.0), float(Fl.sum()*0.1 - Fb.sum()*0.1), (len(Fl) + len(Fb))*0.1)}

def once_rows(c, tag):
    res = {}
    for nm, (F10, J, dur) in runs_of(c).items():
        o = swing_once(F10, 10.0, C, k=K); u = undamped(F10, 10.0, k=K)
        o.update(push_s=dur, impulse=J, undamped_max=u["x_max"], undamped_after=u["amp_after"], undamped_during=u["x_max_during"], sudden=J/M_CAS/OM, line_dF_kN=k_line*o["x_max"]/1e3,
                 lean_deg=math.degrees(math.atan(o["x_max"]/R.ALTITUDE)), rot_deg=360*o["x_max"]/Lr)
        res[nm] = o; old = O25[tag][nm]
        P("   %-10s: push lasts %.0f s (%.1f min), net impulse %.4e N s, %.4f m/s on the casing.  LIMs damping: farthest %.0f m (was %.0f), %.2f h after the launch begins (was %.2f) ; within 1 %% of that after %.1f h (was %.1f) ; LIMs' peak push %.2f MN of %.1f (was %.2f)."
          % (nm, dur, dur/60, J, J/M_CAS, o["x_max"], old["x_max"], o["peak_h"], old["peak_h"], o["die_h"], old["die_h"], o["F_lim_MN"], F_LIM/1e6, old["F_lim_MN"]))
        P("   %s  No damping: farthest %.0f m, left swinging %.0f m (was %.0f) ; a sudden push of the same impulse: %.0f m (was %.0f).  A reaction line's pull changes by %.2f kN, %.2f %% of %.1f kN (was %.2f kN)."
          % (" "*10, u["x_max"], u["amp_after"], old["undamped_after"], o["sudden"], old["sudden"], o["line_dF_kN"], 100*o["line_dF_kN"]*1e3/F_BUILT, F_BUILT/1e3, old["line_dF_kN"]))
    OUT[tag] = res
    return res

# =====================================================================================================================
P("\n" + "="*118 + "\nA1. The design launch (lsm_simulation.py --brake), with nothing to damp it and with the LIMs damping\n" + "="*118)
with contextlib.redirect_stdout(io.StringIO()): D = lsm_run("design_brake")
d20 = L20["design"]
assert abs(D["dur"] - d20["dur"]) < 1e-6 and abs(D["impulse"] - d20["impulse"]) < 1.0 and abs(D["brake"]["duration_s"] - d20["brake"]["duration_s"]) < 1e-6 and abs(D["brake"]["impulse"] - d20["brake"]["impulse"]) < 1.0
P("   The launch: %.1f minutes, peak %.2f MN, impulse %.4e N s ; the braking %.1f minutes from the release, impulse given back %.4e N s.  The same as round 20's log to the last digit."
  % (D["dur"]/60, D["F_peak"]/1e6, D["impulse"], D["brake"]["duration_s"]/60, D["brake"]["impulse"]))
rD = once_rows(D, "design")
P("   Sudden-push arithmetic as the chapter prints it: %.4f m/s x %.0f s / 2 pi = %.0f m." % (D["impulse"]/M_CAS, PERIOD, D["impulse"]/M_CAS*PERIOD/(2*math.pi)))

# =====================================================================================================================
P("\n" + "="*118 + "\nA2. The crewed launch at the 3 g limit and the return of ten empty pods, LIMs damping\n" + "="*118)
Rr = cfg.R_ORBIT; v_rot = cfg.V_CASING_SPACE
v3_space = math.sqrt((3*cfg.G_0 + cfg.G_250)*Rr); v3_cas = v3_space - v_rot
with contextlib.redirect_stdout(io.StringIO()): Cw = lsm_run("crewed", V_LAUNCH=v3_cas, G_LOAD_MAX=3.0)
c21 = L21["crewed"]
assert abs(Cw["dur"] - c21["dur"]) < 1e-6 and abs(Cw["impulse"] - c21["impulse"]) < 1.0 and abs(Cw["brake"]["impulse"] - c21["brake"]["impulse"]) < 1.0
P("   The crewed launch (round 21's call: --v_launch=%.1f --g-limit=3 --brake): %.2f minutes, impulse %.4e N s ; braking of its sled %.2f minutes, impulse given back %.4e N s.  The same as round 21's log."
  % (v3_cas, Cw["dur"]/60, Cw["impulse"], Cw["brake"]["duration_s"]/60, Cw["brake"]["impulse"]))
rC = once_rows(Cw, "crewed")
rates = e1.load_rates(); T_sh = rates["T"]
d4 = e1.descent(4000.0, 1000.0); _p, _e, tot = e1.dose_per_descent(rates, d4); x_sh = e1.shield_for(T_sh, tot, 2.0)
rows = e2.arrangements(); mag = dict(min([r for r in rows if r["kind"] == "facing pair"], key=lambda r: r["kg_per_N"]))
gp = e2.size_pod2(100, x_sh, mag); m_empty = gp["m"] - gp["m_pax"]
assert abs(m_empty - L20["pod"]["m_empty"]) < 1e-6
r_a = e1.r_geo; v_h = math.sqrt(e1.GM*(2/Rr - 2/(Rr + r_a))); v_h_cas = v_h - v_rot
with contextlib.redirect_stdout(io.StringIO()): Pd = lsm_run("pod_10", M_SPACECRAFT=10*m_empty, V_LAUNCH=v_h_cas, A_MAX_G=2.0, A_BRAKE_MAX_G=None)
p20 = L20["pod_10"]
assert abs(Pd["dur"] - p20["dur"]) < 1e-6 and abs(Pd["impulse"] - p20["impulse"]) < 1.0 and abs(Pd["brake"]["impulse"] - p20["brake"]["impulse"]) < 1.0
P("\n   Ten empty pods (round 20's call: %.2f t each on the 5,250 t sled, --v_launch=%.1f --accel=2 --brake): %.2f minutes, impulse %.4e N s ; braking %.2f minutes, impulse given back %.4e N s.  The same as round 20's log."
  % (m_empty/1e3, v_h_cas, Pd["dur"]/60, Pd["impulse"], Pd["brake"]["duration_s"]/60, Pd["brake"]["impulse"]))
rP = once_rows(Pd, "pod_10")
P("  (%.0f s so far)" % (time.time() - T_START))

# =====================================================================================================================
P("\n" + "="*118 + "\nA3. Traffic\n" + "="*118)
RD = runs_of(D); daily = {}
P("   launches | sled       | mean push  | under way at once | the casing sits at (was) | swings about it (was) | farthest | LIMs' push: peak, mean")
for N in (7, 14):
    for nm in ("braked", "not braked"):
        F10, J, dur = RD[nm]
        o = swing_daily(F10, 10.0, N, C, False, k=K, J_exact=J); daily[(N, nm)] = o; old = O25["daily"]["%d %s" % (N, nm)]
        P("   %2d a day | %-10s | %6.3f MN  | %4.2f              | %7.1f m (%7.1f)      | %6.1f m (%6.1f)     | %6.0f m | %5.1f, %5.1f MN" % (N, nm, o["mean_push_MN"], o["overlap"], o["x_mean"], old["x_mean"], o["swing"], old["swing"], o["x_max"], o["F_lim_peak_MN"], o["F_lim_mean_MN"]))
        assert abs(o["x_mean"] - o["mean_push_MN"]*1e6/K) < 0.01*o["x_mean"]
P("   The offset is the mean push divided by the hold.")
OUT["daily"] = {"%d %s" % k: v for k, v in daily.items()}

# ---- round 9's line model, as it stands (taken by ast, as rounds 23 and 25 take it)
SRC9 = open(os.path.join(HERE, "round9_lines_array.py"), encoding="utf-8").read()
WANT_F = {"geff", "pot", "dia", "potv", "hang", "spring"}
WANT_A = {"mu", "RE", "W_E", "RHO", "S_OP", "S_BR", "S75", "E_CNT", "h_r", "h_a", "L", "La", "r_top", "dP_g", "TAPER", "NQ", "r_mid", "dr", "r_edge", "EXPO_mid", "EXPO_edge"}
ns = dict(np=np, math=math, R=R, root=root, brentq=brentq, P=lambda s="": None); got = set()
for node in ast.parse(SRC9).body:
    if isinstance(node, ast.FunctionDef) and node.name in WANT_F:
        exec(compile(ast.Module(body=[node], type_ignores=[]), "round9_lines_array.py", "exec"), ns); got.add(node.name)
    elif isinstance(node, ast.Assign) and all(isinstance(t, ast.Name) and t.id in WANT_A for t in node.targets):
        exec(compile(ast.Module(body=[node], type_ignores=[]), "round9_lines_array.py", "exec"), ns); got.update(t.id for t in node.targets)
assert got == WANT_F | WANT_A
hang = ns["hang"]; spring = ns["spring"]; geff = ns["geff"]
mu = ns["mu"]; RE = ns["RE"]; W_E = ns["W_E"]; RHO = ns["RHO"]; S_OP = ns["S_OP"]; E_CNT = ns["E_CNT"]; r_top = ns["r_top"]; r_mid = ns["r_mid"]; dr9 = ns["dr"]; EXPO_mid = ns["EXPO_mid"]
L9 = jl("round9_logs", "round9_lines_array.json")["reaction"]; B9 = L9["cases"]["B. anchorage 404 km away (700 tan 30)"]
F1 = F_LAUNCH/(Lr/50e3); assert abs(F1 - B9["F"]) < 1e-6 and abs(s*F1 - F_BUILT) < 1e-6
cd9 = hang(F1, B9["beta_g"], want_path=True)
places = [("one design launch, at the farthest", rD["not braked"]["x_max"])]
for N in (7, 14):
    o = daily[(N, "braked")]; places += [("%d braked a day, at the offset" % N, o["x_mean"]), ("%d braked a day, offset and swing" % N, o["x_mean"] + o["swing"])]
for N in (7, 14):
    o = daily[(N, "not braked")]; places += [("%d unbraked a day, at the offset" % N, o["x_mean"]), ("%d unbraked a day, offset and swing" % N, o["x_mean"] + o["swing"])]
xs_all = sorted(set(x for _, x in places))
tp, _ = spring(cd9, [0.0] + xs_all, say=False); tn, _ = spring(cd9, [0.0] + [-x for x in xs_all], say=False)
tab = {r[0]: r[1:] for r in tp}; tab.update({r[0]: r[1:] for r in tn})
assert all(v[0] is not None for v in tab.values())
H0, Tg0, bg0, Tt0 = tab[0.0]
assert abs(H0 - F1) < 1e-3*F1
slack = L23["both"]["slack"]
P("\n   The two lines of a pair, round 9's elastic line solved at the casing's place and scaled by %.4f.  With no traffic each line pulls %.2f kN along the ring," % (s, s*H0/1e3))
P("   %.1f kN at its top and %.1f kN at the ground, %.2f deg from the vertical at the ground.  'Tighter' is the line whose anchorage the casing has moved away from." % (s*Tt0/1e3, s*Tg0/1e3, bg0))
P("   the casing's place                    | m (was)           | tighter line: pull along the ring | of %.1f kN | top tension, of working | slacker line: pull | of %.1f kN | top tension, of working | the pair's net pull | all pairs  | the mean push" % (F_BUILT/1e3, F_BUILT/1e3))
pulls = {}
for nm, x in places:
    Hp, Tgp, bgp, Ttp = tab[x]; Hm, Tgm, bgm, Ttm = tab[-x]
    net = s*(Hp - Hm); tot = n_pairs*net; mp = None
    for N in (7, 14):
        for sl in ("braked", "not braked"):
            if nm.startswith("%d %s a day" % (N, "unbraked" if sl == "not braked" else "braked")): mp = daily[(N, sl)]["mean_push_MN"]
    pulls[nm] = dict(x=x, tight_kN=s*Hp/1e3, tight_dkN=s*(Hp - H0)/1e3, tight_share=Hp/H0, tight_top=Ttp/Tt0, slack_kN=s*Hm/1e3, slack_dkN=s*(Hm - H0)/1e3, slack_share=Hm/H0, slack_top=Ttm/Tt0, net_kN=net/1e3, all_MN=tot/1e6, mean_push_MN=mp, linear_kN=k_line*x/1e3)
    P("   %-37s | %7.1f (%7.1f) |  %7.2f kN (+%.2f)                | %6.2f %%    | %6.2f %%                | %7.2f kN (%.2f) | %6.2f %%    | %6.2f %%                | %6.2f kN           | %6.3f MN  | %s"
      % (nm, x, O25["pulls"][nm]["x"], s*Hp/1e3, s*(Hp - H0)/1e3, 100*Hp/H0, 100*Ttp/Tt0, s*Hm/1e3, s*(Hm - H0)/1e3, 100*Hm/H0, 100*Ttm/Tt0, net/1e3, tot/1e6, ("%.3f MN" % mp) if (mp and "swing" not in nm) else ""))
P("   The integrator holds the casing with the straight-line hold %.1f N/m.  The pairs solved at the offset give back the mean push to within %.2f %% (last two columns), so the offsets stand."
  % (K, max(100*abs(v["all_MN"]/v["mean_push_MN"] - 1) for nm, v in pulls.items() if v["mean_push_MN"] and "swing" not in nm)))
xw = max(x for _, x in places)
P("   Slack: a line of this shape lies down at the ground when the casing has moved %.1f km toward its anchorage (round 23).  The largest place here is %.2f km, where the slacker line still pulls %.1f %% of its %.1f kN."
  % (-slack["x_last"]/1e3, xw/1e3, 100*tab[-xw][0]/H0, F_BUILT/1e3))
OUT["pulls"] = pulls; OUT["no_traffic"] = dict(H_kN=s*H0/1e3, T_top_kN=s*Tt0/1e3, T_g_kN=s*Tg0/1e3, beta_g=bg0)

# =====================================================================================================================
P("\n" + "="*118 + "\nA4. The lean and the rotation after the design launch ; four launches at once ; the momentum left in the cable\n" + "="*118)
for nm in ("not braked", "braked"):
    o = rD[nm]
    P("   sled %-10s: the casing's farthest place %.1f m.  A line 700 km high would lean by atan(%.1f / 700,000) = %.4f deg.  The casing as a rigid body turns 360 x %.1f / %.0f = %.5f deg." % (nm, o["x_max"], o["x_max"], o["lean_deg"], o["x_max"], Lr, o["rot_deg"]))
x1 = rD["not braked"]["x_max"]
P("   A reaction line at the ground is %.3f deg from the vertical at rest, %.3f deg in the tighter line and %.3f deg in the slacker line at %.0f m.  Its pull changes by %+.2f kN in the tighter line and %+.2f kN in the slacker (straight-line figure %.2f kN)."
  % (bg0, tab[x1][2], tab[-x1][2], x1, s*(tab[x1][0] - H0)/1e3, s*(tab[-x1][0] - H0)/1e3, k_line*x1/1e3))
four = 4*F_LAUNCH/n_lines
P("   Four design launches at once: 4 x %.2f MN / %.1f lines = %.2f kN along the ring on each line (one launch: %.2f kN), against the %.2f kN it is built for.  Thrust and the number of lines only ; the hold is not in it."
  % (F_LAUNCH/1e6, n_lines, four/1e3, four/4e3, F_BUILT/1e3))
M_CABLE = R.M_CABLE_M*Lr; J_br = RD["braked"][1]; dv1 = J_br/M_CABLE
P("   Momentum left in the cable if the LIMs take the whole of a braked design launch: %.4e N s / (%.1f kg/m x %.0f m) = %.4f m/s ; at seven a day for 365.25 days %.1f m/s.  Impulse and the cable's mass only ; the hold is not in it."
  % (J_br, R.M_CABLE_M, Lr, dv1, dv1*7*365.25))
OUT["four"] = dict(per_line_kN=four/1e3, one_kN=four/4e3, built_kN=F_BUILT/1e3); OUT["momentum"] = dict(dv=dv1, year=dv1*7*365.25, J=J_br, M_cable=M_CABLE)
OUT["layout"] = dict(K=K, K_old=K_OLD25, s=s, k_line=k_line, F_built_kN=F_BUILT/1e3, n_lines=n_lines, n_guide=n_guide, period_s=PERIOD, period_old_s=O25["layout"]["period_s"], c_crit=C, M_CAS=M_CAS, F_LIM_MN=F_LIM/1e6)

# =====================================================================================================================
P("\n" + "="*118 + "\nA5. Old against new: every number of Section 11.6, Table 11.3, the Chapter 11 summary and Table 19.2\n" + "="*118)
o25 = O25; od = o25["design"]; CMP = []
def row(what, book, old, new, fmt, unit=""):
    so = fmt % old; sn = fmt % new; exact = abs(new - old) <= 1e-9*max(1.0, abs(old))
    CMP.append(dict(what=what, book=book, old=old, new=new, p_old=so + unit, p_new=sn + unit, same_to_the_last_digit=exact))
    P("   %-78s | %-22s | %-14s | %-14s | %s" % (what, book, so + unit, sn + unit, "the hold is not in it" if exact else ("moves" if so != sn else "moves below the digits shown")))
P("   %-78s | %-22s | %-14s | %-14s |" % ("", "the book prints", "old (round 25)", "new (round 26)"))
row("Hold along the ring", "15,200 N/m", K_OLD25, K, "%.0f", " N/m")
row("Period of the swing", "37,200 s", o25["layout"]["period_s"], PERIOD, "%.0f", " s")
row("Period of the swing", "about 10.3 hours", o25["layout"]["period_s"]/3600, PERIOD/3600, "%.2f", " h")
row("Sudden push of the design launch's impulse, nothing to damp it", "3.4 km", od["not braked"]["sudden"]/1e3, rD["not braked"]["sudden"]/1e3, "%.2f", " km")
row("Simulated design launch, undamped, sled not braked", "2.9 km", od["not braked"]["undamped_after"]/1e3, rD["not braked"]["undamped_after"]/1e3, "%.2f", " km")
row("Simulated design launch, undamped, sled braked", "3.8 km", od["braked"]["undamped_after"]/1e3, rD["braked"]["undamped_after"]/1e3, "%.2f", " km")
row("LIMs damping at the critical rate: how far out, not braked", "1.0 km", od["not braked"]["x_max"]/1e3, rD["not braked"]["x_max"]/1e3, "%.3f", " km")
row("LIMs damping at the critical rate: how far out, braked", "1.0 km", od["braked"]["x_max"]/1e3, rD["braked"]["x_max"]/1e3, "%.3f", " km")
row("Time when the casing is farthest out, not braked", "3.3 hours", od["not braked"]["peak_h"], rD["not braked"]["peak_h"], "%.2f", " h")
row("Time when the casing is farthest out, braked", "(3.3 hours)", od["braked"]["peak_h"], rD["braked"]["peak_h"], "%.2f", " h")
row("Back within 1 % of its place, not braked", "14 hours", od["not braked"]["die_h"], rD["not braked"]["die_h"], "%.1f", " h")
row("Back within 1 % of its place, braked", "15 hours", od["braked"]["die_h"], rD["braked"]["die_h"], "%.1f", " h")
row("LIM push, of the %.0f MN they have, not braked" % (F_LIM/1e6), "28 MN", od["not braked"]["F_lim_MN"], rD["not braked"]["F_lim_MN"], "%.2f", " MN")
row("LIM push with the braking", "40 MN", od["braked"]["F_lim_MN"], rD["braked"]["F_lim_MN"], "%.2f", " MN")
row("Lean of a 700 km line at that swing", "0.09 deg", od["not braked"]["lean_deg"], rD["not braked"]["lean_deg"], "%.4f", " deg")
row("Change in a reaction line's pull at that swing (straight-line figure)", "4.2 kN", od["not braked"]["line_dF_kN"], rD["not braked"]["line_dF_kN"], "%.2f", " kN")
row("  the same, of the 245 kN", "1.7 %", 100*od["not braked"]["line_dF_kN"]*1e3/F_BUILT, 100*rD["not braked"]["line_dF_kN"]*1e3/F_BUILT, "%.2f", " %")
row("Rotation of the casing", "0.0085 deg", od["not braked"]["rot_deg"], rD["not braked"]["rot_deg"], "%.5f", " deg")
row("Crewed launch at the 3 g limit: length of the push", "56 minutes", o25["crewed"]["not braked"]["push_s"]/60, rC["not braked"]["push_s"]/60, "%.1f", " min")
row("Crewed launch: swing", "0.65 km", o25["crewed"]["not braked"]["x_max"], rC["not braked"]["x_max"], "%.0f", " m")
row("Crewed launch: swing with the sled braked", "0.5 km", o25["crewed"]["braked"]["x_max"], rC["braked"]["x_max"], "%.0f", " m")
row("Return of ten empty pods: length of the push", "13 minutes", o25["pod_10"]["not braked"]["push_s"]/60, rP["not braked"]["push_s"]/60, "%.1f", " min")
row("Ten empty pods: swing", "0.2 km", o25["pod_10"]["not braked"]["x_max"], rP["not braked"]["x_max"], "%.0f", " m")
row("Ten empty pods: swing with the sled braked", "70 m", o25["pod_10"]["braked"]["x_max"], rP["braked"]["x_max"], "%.0f", " m")
row("Four design launches at once, along the ring on each line", "94 kN (of 245)", four/1e3, four/1e3, "%.1f", " kN")
row("Seven braked design launches a day: mean push", "12.2 MN", o25["daily"]["7 braked"]["mean_push_MN"], daily[(7, "braked")]["mean_push_MN"], "%.2f", " MN")
row("Seven braked a day: where the casing sits", "0.8 km", o25["daily"]["7 braked"]["x_mean"], daily[(7, "braked")]["x_mean"], "%.0f", " m")
row("Seven braked a day: swing about that point", "78 m", o25["daily"]["7 braked"]["swing"], daily[(7, "braked")]["swing"], "%.0f", " m")
row("Fourteen braked a day: where the casing sits", "1.6 km", o25["daily"]["14 braked"]["x_mean"], daily[(14, "braked")]["x_mean"], "%.0f", " m")
row("Fourteen braked a day: swing about that point", "(not printed)", o25["daily"]["14 braked"]["swing"], daily[(14, "braked")]["swing"], "%.0f", " m")
row("Seven unbraked a day: where the casing sits", "1.6 km", o25["daily"]["7 not braked"]["x_mean"], daily[(7, "not braked")]["x_mean"], "%.0f", " m")
row("Seven unbraked a day: swing", "103 m", o25["daily"]["7 not braked"]["swing"], daily[(7, "not braked")]["swing"], "%.0f", " m")
H0o = o25["no_traffic"]["H_kN"]
for N, bk in ((7, "3.2 kN, 1.3 %"), (14, "6.6 kN, 2.7 %")):
    nm = "%d braked a day, at the offset" % N; a = o25["pulls"][nm]; b = pulls[nm]
    row("Change in the tighter line's pull at %d braked a day (elastic line)" % N, bk.split(",")[0], a["tight_kN"] - H0o, b["tight_dkN"], "%.2f", " kN")
    row("  the same, of the 245 kN", bk.split(",")[1].strip(), 100*(a["tight_share"] - 1), 100*(b["tight_share"] - 1), "%.2f", " %")
    row("  the slacker line's change at %d braked a day" % N, "(not printed)", a["slack_kN"] - H0o, b["slack_dkN"], "%.2f", " kN")
a = o25["pulls"]["14 braked a day, at the offset"]; b = pulls["14 braked a day, at the offset"]
row("Fourteen a day: the tighter line's top tension above the working stress, at the offset", "1.4 %", 100*(a["tight_top"] - 1), 100*(b["tight_top"] - 1), "%.2f", " %")
row("Fourteen a day: the slacker line's pull, of its design pull, at the offset", "97 %", 100*a["slack_share"], 100*b["slack_share"], "%.1f", " %")
a = o25["pulls"]["14 braked a day, offset and swing"]; b = pulls["14 braked a day, offset and swing"]
row("  the same two at the offset and the swing: tighter line's top tension", "1.4 %", 100*(a["tight_top"] - 1), 100*(b["tight_top"] - 1), "%.2f", " %")
row("  slacker line's pull", "97 %", 100*a["slack_share"], 100*b["slack_share"], "%.1f", " %")
row("Momentum left in the cable for each braked design launch", "0.033 m/s", dv1, dv1, "%.4f", " m/s")
row("  in a year at seven a day", "83 m/s", dv1*7*365.25, dv1*7*365.25, "%.1f", " m/s")
OUT["compare"] = CMP
P("   'The hold is not in it' marks the rows that come out the same to the last digit: they are set by the thrust, the impulse, the number of lines or the cable's mass.")
P("   The mean push of a day's traffic is one of them.")

# =====================================================================================================================
P("\n" + "="*118 + "\nA6. The one-way layout with no vertical lines\n" + "="*118)
TAB = {float(k): v for k, v in L23["both"]["table"].items()}; xs_t = np.array(sorted(TAB)); H_t = np.array([TAB[x]["H"] for x in xs_t]); k_t = np.array([TAB[x]["k"] for x in xs_t])
def rest(guides_per_line, kg):
    f = lambda x: float(np.interp(x, xs_t, H_t)) + guides_per_line*kg*x
    if f(xs_t[0]) > 0: return None
    return brentq(f, xs_t[0], 0.0)
xa = rest(2.0, K_G); yA = next(y for y in L24["layouts"] if y["key"] == "A")
assert xa is not None and abs(xa - yA["rest_m"]) < 1e-6
P("   One reaction line every 50 km, all leaning the same way, each built for its design shape (round 23's table of the line's pull against the casing's place, round 9's elastic line).")
P("   Check, the book's case with two guide lines every 50 km as pendulums (%.4f N/m each): the casing rests %.1f km toward the anchorages, the lines at %.1f %% of their design pull.  Round 24's figure, reproduced (the book's 19 km)."
  % (K_G, -xa/1e3, 100*float(np.interp(xa, xs_t, H_t))/F1))
x0 = rest(0.0, K_G)
P("   With no vertical lines the casing rests where the reaction lines' pull along the ring is zero.  In the hanging-line model that place does not exist:")
P("   the pull falls as the casing moves toward the anchorages, to %.1f %% of the design pull at %.1f km, the last place in round 23's table, and to %.1f %% at %.1f km, where the line is %.1f deg from the vertical at the ground,"
  % (100*H_t[0]/F1, -xs_t[0]/1e3, 100*slack["H"]/F1, -slack["x_last"]/1e3, slack["beta_g"]))
P("   that is, it lies down at its anchorage.  At %.1f km no hanging shape is found and the model ends.  The pull is still not zero there, so the model gives no resting place: %s."
  % (-slack["x_fail"]/1e3, "none found" if x0 is None else "%.1f km" % (-x0/1e3)))
P("   What it does say: such a layout is dragged at least %.0f km toward the anchorages, with the lines' lower ends on the ground.  What happens after that needs a line that lies along the ground, which round 9's model does not have."
  % (-slack["x_last"]/1e3))
P("   One row for scale: to hold the casing at 18.7 km the old layout's guide lines pulled back with %.1f kN at each anchor point ; the reaction line's own stiffness there is %.3f N/m."
  % (2*K_G*(-xa)/1e3, float(np.interp(xa, xs_t, k_t))))
OUT["one_way"] = dict(with_two_guides_km=-xa/1e3, with_none=None if x0 is None else -x0/1e3, last_table_km=-xs_t[0]/1e3, last_table_share=H_t[0]/F1, lies_down_km=-slack["x_last"]/1e3, lies_down_share=slack["H"]/F1, lies_down_beta_g=slack["beta_g"], no_shape_km=-slack["x_fail"]/1e3)

# =====================================================================================================================
P("\n" + "="*118 + ("\nA7. A side row: the reaction lines re-sized to the whole %.2f kg/m\n" % L24["KGM_BOOK"]) + "="*118)
KGM = L24["KGM_BOOK"]; m_r = Y["mass_t"]/s; kr = k_line/s
s2 = KGM*Lr/1e3/(n_lines*m_r); K2 = n_lines*s2*kr; C2 = 2*math.sqrt(K2*M_CAS); PER2 = 2*math.pi*math.sqrt(M_CAS/K2)
RULE = 0.1*95.0e3*30.0; npar = math.ceil(s2 - 1e-9)
side = dict(s=s2, mass_t=s2*m_r, d_g=Y["d_g"]*math.sqrt(s2/s), d_top=Y["d_top"]*math.sqrt(s2/s), F_kN=s2*F1/1e3, T_g_kN=Y["T_g_kN"]*s2/s, T_top_kN=Y["T_top_kN"]*s2/s, V_top_kN=Y["V_top_kN"]*s2/s, k_line=s2*kr, hold=K2, period_s=PER2,
            kgm=n_lines*s2*m_r*1e3/Lr, all_t=n_lines*s2*m_r, parallel=npar, d_each=Y["d_g"]/math.sqrt(s)*math.sqrt(s2/npar))
side["once"] = {nm: swing_once(RD[nm][0], 10.0, C2, k=K2) for nm in ("not braked", "braked")}
side["daily"] = {N: swing_daily(RD["braked"][0], 10.0, N, C2, False, k=K2, J_exact=RD["braked"][1]) for N in (7, 14)}
P("   what                                   | the present lines (kept)     | re-sized to %.2f kg/m" % KGM)
for nm, a, b in (("times the design line", "%.4f" % s, "%.4f" % s2), ("mass of one line", "%.2f t" % Y["mass_t"], "%.2f t" % side["mass_t"]), ("diameter at the ground", "%.2f mm" % Y["d_g"], "%.2f mm" % side["d_g"]),
                 ("diameter at the top", "%.2f mm" % Y["d_top"], "%.2f mm" % side["d_top"]), ("by the chapter's rule", "%d lines of %.2f mm" % (Y["parallel"], Y["d_each"]), "%d lines of %.2f mm" % (npar, side["d_each"])),
                 ("pull along the ring", "%.2f kN" % (F_BUILT/1e3), "%.2f kN" % side["F_kN"]), ("tension at the ground", "%.1f kN" % Y["T_g_kN"], "%.1f kN" % side["T_g_kN"]),
                 ("tension at the top", "%.1f kN" % Y["T_top_kN"], "%.1f kN" % side["T_top_kN"]), ("  times the rule's %.0f kN" % (RULE/1e3), "%.2f" % (Y["T_top_kN"]*1e3/RULE), "%.2f" % (side["T_top_kN"]*1e3/RULE)),
                 ("N/m for each line", "%.4f" % k_line, "%.4f" % side["k_line"]),
                 ("hold along the ring", "%.0f N/m" % K, "%.0f N/m" % K2), ("period", "%.0f s, %.2f h" % (PERIOD, PERIOD/3600), "%.0f s, %.2f h" % (PER2, PER2/3600)),
                 ("lines for each meter of ring", "%.3f kg/m" % (n_lines*Y["mass_t"]*1e3/Lr), "%.3f kg/m" % side["kgm"]), ("all the lines", "%.0f t" % (n_lines*Y["mass_t"]), "%.0f t" % side["all_t"]),
                 ("design launch, LIMs damping: farthest", "%.0f m (braked %.0f)" % (rD["not braked"]["x_max"], rD["braked"]["x_max"]), "%.0f m (braked %.0f)" % (side["once"]["not braked"]["x_max"], side["once"]["braked"]["x_max"])),
                 ("seven braked a day: the casing sits at", "%.0f m" % daily[(7, "braked")]["x_mean"], "%.0f m" % side["daily"][7]["x_mean"]), ("fourteen braked a day", "%.0f m" % daily[(14, "braked")]["x_mean"], "%.0f m" % side["daily"][14]["x_mean"])):
    P("   %-38s | %-28s | %s" % (nm, a, b))
P("   The freed mass is the 445 guide lines' %.3f kg/m (%.0f t).  Put into the reaction lines it makes each %.1f %% heavier and the hold %.1f %% larger than the hold of the present lines alone, and %.1f %% larger than the old %.0f N/m."
  % (KGM - n_lines*Y["mass_t"]*1e3/Lr, N_GUIDE_OLD*L23["guide"]["mass_t"], 100*(s2/s - 1), 100*(K2/K - 1), 100*(K2/K_OLD25 - 1), K_OLD25))
OUT["resized"] = side
P("  (%.0f s so far)" % (time.time() - T_START))

# =====================================================================================================================
P("\n" + "#"*118 + "\nPART B.  A study: what holds the ring in its own plane\n" + "#"*118)
GM = R.GM; a_r = R.R_ORBIT; m_c = R.M_CABLE_M; M_s = R.M_LOAD_M; M_RING = (m_c + M_s)*Lr
# EGM2008 to degree 360 (the file of the sideways-hold study)
Cc = {}; Sc = {}; GM_E = A_E = None
with gzip.open(os.path.join(ROOT, "data", "egm2008_to_degree_360.gfc.gz"), "rt", encoding="utf-8") as fh:
    for l in fh:
        p = l.split()
        if not p: continue
        if p[0] == "earth_gravity_constant": GM_E = float(p[1])
        elif p[0] == "radius": A_E = float(p[1])
        elif p[0] == "gfc":
            n, m = int(p[1]), int(p[2]); Cc[(n, m)] = float(p[3].replace("d", "e").replace("D", "e")); Sc[(n, m)] = float(p[4].replace("d", "e").replace("D", "e"))
NMAX = max(n for n, m in Cc); J2 = -math.sqrt(5.0)*Cc[(2, 0)]
n2 = GM/a_r**3; eps = 1.5*J2*(A_E/a_r)**2

P("\n" + "="*118 + "\nB1. The force that grows when the whole ring sits off-center\n" + "="*118)
P("""Model.  The cable and the casing together as one circle of radius a = %.0f km with the same mass on every meter, %.1f + %.0f = %.1f kg/m, %.4e kg in all.
The Earth pulls each kilogram toward its center with g(rho) at the distance rho.  The circle is moved, without turning or changing shape, by d in the plane of
the equator.  A point of the circle at the angle theta from the direction of the shift is then at rho = a + d cos(theta) from the Earth's center, to first order,
and the direction to the Earth's center has turned by (d / a) sin(theta).  Two things change the pull on that point:
    its size:       - g'(a) d cos(theta) along the outward radius        (farther from the Earth, pulled less)
    its direction:  - (g / a) d sin(theta) along the circle, toward the side the ring moved to
Taken along the shift and averaged around the circle (cos^2 and sin^2 both average 1/2), the force on each kilogram is
    f = (1/2) ( - g'(a) - g(a) / a ) d .
For g = GM / rho^2 this is (1/2) (GM / a^3) d, in the direction of the shift: the force grows with the shift, so the place at the center is not stable.
With the Earth's flattening in the plane of the equator, g = (GM / rho^2)(1 + (3/2) J2 (R_E / rho)^2), it is (1/2)(GM / a^3)(1 + 3 eps) d, eps = (3/2) J2 (R_E / a)^2 = %.3e."""
  % (a_r/1e3, m_c, M_s, m_c + M_s, M_RING, eps))
c_g = 0.5*n2*(1 + 3*eps); K_GRAV = M_RING*c_g
def g_of(rho, j2=True): return GM/rho**2*(1 + (1.5*J2*(A_E/rho)**2 if j2 else 0.0))
def summed(d, j2=True, N=7200):
    th = (np.arange(N) + 0.5)*2*math.pi/N; x = a_r*np.cos(th) + d; y = a_r*np.sin(th); rho = np.hypot(x, y)
    return float((-g_of(rho, j2)*x/rho).mean())
P("GM / a^3 = %.6e /s2 (the square of the orbital rate at the ring, %.4e rad/s).  J2 = %.6e from EGM2008." % (n2, math.sqrt(n2), J2))
P("  check by adding up the pull around the moved circle (7,200 points), force on each kilogram along the shift, divided by the shift:")
chk = {}
for d in (1.0, 100.0, 1e4, 1e5):
    f0 = summed(d, False)/d; f1 = summed(d, True)/d; chk[d] = dict(point=f0, j2=f1)
    P("     shift %8.0f m: point-mass Earth %.6e /s2 (formula %.6e) ; with J2 %.6e /s2 (formula %.6e)" % (d, f0, 0.5*n2, f1, c_g))
assert abs(chk[100.0]["point"]/(0.5*n2) - 1) < 1e-5 and abs(chk[100.0]["j2"]/c_g - 1) < 1e-5
P("  The force on the whole ring: %.4e kg x %.6e /s2 = %.4e N for each meter of shift, %.3f MN/m.  Of it the cable %.3f MN/m and the casing %.3f MN/m." % (M_RING, c_g, K_GRAV, K_GRAV/1e6, m_c*Lr*c_g/1e6, M_s*Lr*c_g/1e6))
P("  Around the ring it is a load of (m + M)(GM / a^3) d cos(theta) = %.4f N on each meter for each meter of shift, outward on the side the ring moved to and inward on the other."  % ((m_c + M_s)*n2))
P("""Does the moving cable change it?  Not the force.  Gravity acts on mass where the mass is, whatever its speed, so the sum above holds for the cable as long as the cable's
mass stays even around the circle.  It does: the cable is a closed loop that does not stretch to speak of, so the same length of it lies on every meter of the circle.
(A ring of loose particles would bunch up where it runs slower and the answer would be different.)  The part of the pull that acts along the cable is carried by a change
of its tension around the ring, m (GM / a^2)(d / a) cos(theta) = %.3f N for each meter of shift, against %.1f GN: a change of strain of %.1e.
The motion is not in the equation of the shift either.  If the circle moves by d(t) without turning, a piece of the cable is at d(t) + a e(theta0 + v t / a).  Its acceleration is
d'' plus the same turn toward the center of the circle that it had before, which the tension and the bearing already supply.  So no term with the cable's speed times d' appears:
    (m + M) L d'' = (the gravity term above) - (what the lines give back).
This is a derivation, not a simulation.  The repository has no model of the ring moving in its own plane.  It was not checked against the literature (Breakwell 1981 and Birch 1982 treat the question ; neither was opened here)."""
  % (m_c*GM/a_r**2/a_r, R.CABLE_TENSION/1e9, m_c*GM/a_r**2/a_r/(R.CABLE_TENSION/0.025)))
OUT["B1"] = dict(n2=n2, eps=eps, J2=J2, c_g=c_g, M_ring=M_RING, K_grav=K_GRAV, K_grav_cable=m_c*Lr*c_g, K_grav_casing=M_s*Lr*c_g, load_per_m=(m_c + M_s)*n2, check={str(k): v for k, v in chk.items()})

# ---------------------------------------------------------------------------------------------------------------------
P("\n" + "="*118 + "\nB2. What the lines give back\n" + "="*118)
P("""Round 9's elastic hanging line (the equations of its function spring, written out again here because that function moves the top along the ring only): the line is built
for its design shape at 12.5 GPa, modulus 500 GPa, and its top is put x meters along the ring and z meters above the design place.  The two unknowns, the tension at the ground
and the line's moment about the Earth's center, are found for each place.  H is the pull along the ring at the top and V the pull toward the Earth's center.""")
LAMD = 1 + S_OP/E_CNT
def make(cd):
    r_e, ph_e, s_e, T_e = cd["path"]; s0_e = s_e/LAMD
    return dict(s0=s0_e, T=T_e, L0=s0_e[-1], Tg0=cd["T_g"], K0=cd["K"], phi0=cd["phi_top"])
def shoot(ln, Tg, Kk, n=4000):
    s0_e = ln["s0"]; T_e = ln["T"]; h = ln["L0"]/n
    def f(s0, y):
        r, ph, T = y; td = float(np.interp(s0, s0_e, T_e)); sb = Kk/(r*T)
        if abs(sb) >= 1.0: sb = math.copysign(0.999999, sb)
        cb = math.sqrt(1 - sb*sb); lam = 1 + (S_OP/E_CNT)*T/td
        return np.array([lam*cb, lam*sb/r, RHO*(td/S_OP)*LAMD*(mu/r**2 - W_E*W_E*r)*cb])
    y = np.array([RE, 0.0, Tg]); s0 = 0.0
    for i in range(n):
        k1 = f(s0, y); k2 = f(s0 + h/2, y + h/2*k1); k3 = f(s0 + h/2, y + h/2*k2); k4 = f(s0 + h, y + h*k3)
        y = y + h/6*(k1 + 2*k2 + 2*k3 + k4); s0 += h
    return y
def top(ln, x, z):
    def res(u):
        y = shoot(ln, u[0]*ln["Tg0"], u[1]*ln["K0"]); return [(y[0] - r_top - z)/1e3, (y[1] - ln["phi0"] - x/r_top)*r_top/1e3]
    sol = root(res, [1.0, 1.0], method="hybr", tol=1e-11); assert sol.success and max(abs(v) for v in res(sol.x)) < 1e-6, (x, z)
    Tg = sol.x[0]*ln["Tg0"]; Kk = sol.x[1]*ln["K0"]; y = shoot(ln, Tg, Kk); H = Kk/(r_top + z)
    return dict(H=H, V=math.sqrt(y[2]**2 - H**2), T_top=y[2], T_g=Tg)
def stiff(ln, h=100.0):
    o = top(ln, 0.0, 0.0); xp = top(ln, h, 0.0); xm = top(ln, -h, 0.0); zp = top(ln, 0.0, h); zm = top(ln, 0.0, -h)
    return dict(H=o["H"], V=o["V"], T_top=o["T_top"], T_g=o["T_g"], kxx=(xp["H"] - xm["H"])/(2*h), kzx=(xp["V"] - xm["V"])/(2*h), kxz=(zp["H"] - zm["H"])/(2*h), kzz=(zp["V"] - zm["V"])/(2*h),
                dT_top_dz=(zp["T_top"] - zm["T_top"])/(2*h), dT_g_dz=(zp["T_g"] - zm["T_g"])/(2*h), h=h)
lnR = make(cd9); kR = stiff(lnR); kR1k = stiff(lnR, 1000.0)
assert abs(kR["kxx"] - kr) < 2e-4*kr, (kR["kxx"], kr)
P("  The design reaction line (anchorage %.1f km, %.3f kN along the ring).  Check: its stiffness along the ring here %.4f N/m ; round 9's and round 23's figure %.4f." % (cd9["ground_km"], F1/1e3, kR["kxx"], kr))
P("     for each meter its top rises: the pull toward the Earth rises by %.4f N (with steps of 1 km: %.4f) ; the pull along the ring changes by %+.4f N ; the tension at the top by %+.4f N, at the ground by %+.4f N"
  % (kR["kzz"], kR1k["kzz"], kR["kxz"], kR["dT_top_dz"], kR["dT_g_dz"]))
P("     for each meter its top moves along the ring, away from the anchorage: the pull along the ring rises by %.4f N ; the pull toward the Earth changes by %+.4f N" % (kR["kxx"], kR["kzx"]))
kv = s*kR["kzz"]; Vr = s*kR["V"]
P("  Layout F2's line is %.4f of it: top %.1f kN, of it %.1f kN toward the Earth and %.2f kN along the ring.  For each meter its top rises its downward pull rises by %.3f N (%.2e of the %.1f kN) ; along the ring %.4f N/m."
  % (s, s*kR["T_top"]/1e3, Vr/1e3, s*kR["H"]/1e3, kv, kv/Vr, Vr/1e3, k_line))
# the old vertical guide line
g0 = geff(0); T_g100 = 100e3*g0
bG = brentq(lambda b: hang(T_g100*RE*math.sin(math.radians(b))/r_top, b)["ground_km"] - 1.0, 0.001, 5.0, xtol=1e-12)
cG = hang(T_g100*RE*math.sin(math.radians(bG))/r_top, bG, want_path=True); lnG = make(cG); kG = stiff(lnG)
kv_series = E_CNT*LAMD/S_OP/float((1/(T_g100*EXPO_mid)).sum()*dr9)
P("  The old vertical guide line (100 t at the tip, %.1f kN at the top), in the same model with its foot 1 km along the ring from under its top (as round 23 did):" % (kG["T_top"]/1e3))
P("     for each meter its top rises its downward pull rises by %.3f N ; along the ring %.4f N/m (round 23: %.4f).  A straight line that only stretches, E / (the sum of ds / A): %.3f N/m." % (kG["kzz"], kG["kxx"], K_G, kv_series))
P("""  The restoring force of all the lines for a shift d of the whole ring.  At the angle theta the casing rises by d cos(theta) and moves along the ring by d sin(theta).
  A pair gives back 2 k_v d cos(theta) toward the Earth and 2 k_x d sin(theta) along the ring ; the cross terms of its two lines are equal and opposite and cancel.
  The standing downward pull V of every line also turns with the direction to the Earth's center, by (d / a) sin(theta), as the weight does.  Summed along the shift:
      K_lines = (n / 2)(k_v + k_x) + n V / (2 a) .""")
def k_plane(n, kv_, kx_, V_): return dict(vertical=n*kv_/2, along=n*kx_/2, turn=n*V_/(2*a_r), total=n*(kv_ + kx_)/2 + n*V_/(2*a_r))
KR = k_plane(n_lines, kv, k_line, Vr); KG = k_plane(N_GUIDE_OLD, kG["kzz"], kG["kxx"], kG["V"])
P("  lines                                      | number  | k_v each   | k_x each   | V each     | from the rise | from the move along the ring | from the turn of V | all        | of the %.3f MN/m that grows" % (K_GRAV/1e6))
for nm, n, kv_, kx_, V_, Kp in (("reaction lines of layout F2 (kept)", n_lines, kv, k_line, Vr, KR), ("the old vertical lines, one every 100 km", N_GUIDE_OLD, kG["kzz"], kG["kxx"], kG["V"], KG)):
    P("  %-42s | %7.1f | %6.3f N/m | %6.4f N/m | %7.1f kN | %8.0f N/m  | %8.0f N/m                 | %6.0f N/m         | %6.0f N/m | %.2f %%" % (nm, n, kv_, kx_, V_/1e3, Kp["vertical"], Kp["along"], Kp["turn"], Kp["total"], 100*Kp["total"]/K_GRAV))
P("  Both together (the old layout): %.0f N/m, %.2f %%." % (KR["total"] + KG["total"], 100*(KR["total"] + KG["total"])/K_GRAV))
OUT["B2"] = dict(design_line=kR, design_line_1km=kR1k, k_v_line=kv, V_line=Vr, guide=kG, guide_series=kv_series, reaction=KR, old_vertical=KG)

# ---------------------------------------------------------------------------------------------------------------------
P("\n" + "="*118 + "\nB3. The two compared\n" + "="*118)
net = K_GRAV - KR["total"]; rate = math.sqrt(net/M_RING); rate0 = math.sqrt(c_g)
P("  Gravity pushes the shifted ring on with %.3f MN for each meter.  The reaction lines pull it back with %.3f MN for each meter, %.1f %% of that.  The lines alone do not hold the ring in its plane."
  % (K_GRAV/1e6, KR["total"]/1e6, 100*KR["total"]/K_GRAV))
P("  The old vertical lines would have added %.3f MN/m (%.1f %%).  Taking them out changes little here: the ring was not held in its plane with them either." % (KG["total"]/1e6, 100*KG["total"]/K_GRAV))
P("  How fast the shift grows if nothing else acts [from the equation of B1, not simulated]: d'' = (%.4e - %.4e) d /s2, so d grows as exp(t / %.0f s): it doubles every %.1f minutes."
  % (c_g, KR["total"]/M_RING, 1/rate, math.log(2)/rate/60))
P("     With no lines at all: exp(t / %.0f s), doubling every %.1f minutes.  A shift of 1 m becomes 1 km in %.1f hours." % (1/rate0, math.log(2)/rate0/60, math.log(1000)/rate/3600))
P("  What would hold it.")
P("  (i) The LIMs and the bearing cannot.  They act between the cable and the casing, so their forces add to zero on the ring as a whole.  Only something outside the ring can move its center:")
P("      the Earth's gravity, the lines, or mass thrown off (a launch).")
dV0 = 2*net/n_lines
P("  (ii) The lines, with their pull changed from the spools.  A change of each line's downward pull that goes as cos(theta) around the ring, dV at the two ends of the shift's line, gives n dV / 2 along the shift.")
P("      To cancel the %.3f MN/m that the lines' own give-back leaves, dV = 2 x %.4e / %.1f = %.0f N for each meter of shift, %.3f %% of a line's %.1f kN downward pull."
  % (net/1e6, net, n_lines, dV0, 100*dV0/Vr, Vr/1e3))
P("      A line gains %.3f N for each meter its top is pulled down, so in line taken in or let out that is %.0f m for each meter of shift, at the lines at the two ends, less elsewhere as cos(theta)." % (kv, dV0/kv))
P("      shift held | force on the ring | change of pull at the ends of the shift's line | of the %.1f kN | line taken in or let out there" % (Vr/1e3))
hold = {}
for d in (1.0, 5.0, 10.0, 50.0, 100.0, 1000.0):
    hold[d] = dict(force_MN=net*d/1e6, dV_kN=dV0*d/1e3, share=dV0*d/Vr, reel_km=dV0*d/kv/1e3)
    P("      %7.0f m  | %9.2f MN      | %8.2f kN                                    | %7.2f %%      | %.2f km" % (d, net*d/1e6, dV0*d/1e3, 100*dV0*d/Vr, dV0*d/kv/1e3))
P("      The working stress leaves no room upward (the lines stand at 12.5 GPa), so the change would have to be a letting-off on one side with the lines built a little heavier, or a small one.")
P("      This is arithmetic on the line's stiffness.  No control loop was modeled: the sensing of the shift, the rate of the spools and the lines' own swing (sound takes minutes to run up a line) are not in it.")
P("  (iii) Not computed: any other means (thrusters on the casing, a change of the ring's mass around its length, the timing of launches).  The repository has no model for them.")
OUT["B3"] = dict(net=net, efold_s=1/rate, double_min=math.log(2)/rate/60, efold_free_s=1/rate0, double_free_min=math.log(2)/rate0/60, dV_per_m=dV0, dV_share_per_m=dV0/Vr, reel_m_per_m=dV0/kv, hold={str(k): v for k, v in hold.items()})

# ---------------------------------------------------------------------------------------------------------------------
P("\n" + "="*118 + "\nB4. Found on the way: the Earth's own field pushes the ring off-center, and where it balances\n" + "="*118)
P("""The uneven part of the Earth's field (EGM2008) pulls on the ring unevenly around the equator.  Summed around the whole ring the pulls leave a net force in the plane
of the equator, fixed to the Earth.  Only the terms of order 1 survive the sum.  For the potential term (GM / r)(R / r)^n P_n1(0) (C_n1 cos(lambda) + S_n1 sin(lambda)) the
radial pull is -(n + 1) f P (C cos + S sin) and the eastward pull f P (-C sin + S cos), f = (GM / r^2)(R / r)^n.  Along the direction of longitude 0 the mean around the ring is
(-(n + 1) + 1) f P C / 2 = -n f P_n1(0) C_n1 / 2, and along 90 E the same with S_n1.  P_n1(0) is zero for even n.""")
def pbar(nmax, x):
    """Fully normalized associated Legendre functions, the standard forward recursions (as in round24_layout_f.py and ch11_sideways_hold.py)."""
    Pm = np.zeros((nmax + 2, nmax + 2)); u = math.sqrt(1 - x*x)
    Pm[0, 0] = 1.0; Pm[1, 1] = math.sqrt(3.0)*u
    for n in range(2, nmax + 1): Pm[n, n] = u*math.sqrt((2*n + 1)/(2.0*n))*Pm[n - 1, n - 1]
    for m in range(0, nmax + 1):
        for n in range(m + 1, nmax + 1):
            a = math.sqrt((4.0*n*n - 1)/(n*n - m*m)); b = math.sqrt(((n - 1.0)**2 - m*m)/(4.0*(n - 1)**2 - 1)) if n - 1 > m else 0.0
            Pm[n, m] = a*(x*Pm[n - 1, m] - b*(Pm[n - 2, m] if n >= 2 else 0.0))
    return Pm
P0 = pbar(NMAX, 0.0)
def net_accel(nmax):
    ax = ay = 0.0
    for n in range(2, nmax + 1):
        f = (GM_E/a_r**2)*(A_E/a_r)**n; ax += -n*f*P0[n, 1]*Cc[(n, 1)]/2; ay += -n*f*P0[n, 1]*Sc[(n, 1)]/2
    return ax, ay
# check of the averaging on a grid, all orders, to degree 12
lam = np.radians(np.arange(0.0, 360.0, 0.25)); gr = np.zeros_like(lam); ge = np.zeros_like(lam)
for n in range(2, 13):
    f = (GM_E/a_r**2)*(A_E/a_r)**n
    for m in range(0, n + 1):
        gr += -(n + 1)*f*P0[n, m]*(Cc[(n, m)]*np.cos(m*lam) + Sc[(n, m)]*np.sin(m*lam)); ge += f*P0[n, m]*m*(-Cc[(n, m)]*np.sin(m*lam) + Sc[(n, m)]*np.cos(m*lam))
gx = float((gr*np.cos(lam) - ge*np.sin(lam)).mean()); gy = float((gr*np.sin(lam) + ge*np.cos(lam)).mean()); a12 = net_accel(12)
assert abs(gx - a12[0]) < 1e-12 and abs(gy - a12[1]) < 1e-12
P("  check: all terms to degree 12 added up on a grid around the ring and averaged: %.6e, %.6e m/s2 ; the order-1 formula: %.6e, %.6e." % (gx, gy, a12[0], a12[1]))
P("  to degree | net pull on each kilogram: toward 0 E, toward 90 E | size        | toward longitude | on the whole ring | on the casing alone")
egm = {}
for nmax in (3, 5, 12, 36, 120, 360):
    ax, ay = net_accel(nmax); aa = math.hypot(ax, ay); lon = math.degrees(math.atan2(ay, ax)) % 360
    egm[nmax] = dict(ax=ax, ay=ay, a=aa, lon=lon, F_ring_MN=aa*M_RING/1e6, F_casing_MN=aa*M_s*Lr/1e6)
    P("  %9d | %+.5e, %+.5e m/s2                 | %.5e | %6.2f deg E     | %8.2f MN       | %7.2f MN" % (nmax, ax, ay, aa, lon, aa*M_RING/1e6, aa*M_s*Lr/1e6))
E = egm[NMAX]; W2 = R.OMEGA_SIDEREAL**2
d_free = E["a"]/(c_g + W2); d_lines = E["a"]*M_RING/(K_GRAV + M_RING*W2 - KR["total"])
P("  The sum has settled by degree 12 (the terms fall as (%.4f)^n, and only odd degrees of order 1 count)." % (A_E/a_r))
P("  The net force is %.1f MN on the whole ring, toward %.1f deg E, standing still in the Earth's frame.  For scale: the design launch pushes with %.2f MN and the LIMs have %.1f MN." % (E["F_ring_MN"], E["lon"], F_LAUNCH/1e6, F_LIM/1e6))
P("  [Statics only, not simulated] The ring is in balance where the push of B1 cancels it: its center %.1f m from the Earth's center, toward %.1f deg E (the side away from the net pull), turning with the Earth."
  % (d_lines, (E["lon"] + 180) % 360))
P("     ( d = F / (K_grav + M w^2 - K_lines) ; the w^2 term, the Earth's turning, is %.2f %% of the gravity term ; with no lines %.1f m. )" % (100*W2/c_g, d_free))
P("  That balance is the unstable one of B3.  A hold that keeps the ring there needs no steady force ; a hold that kept it centered on the Earth would have to carry the %.0f MN all the time." % E["F_ring_MN"])
P("  Not computed: how the cable and the casing share this force through the bearing, and the ring's change of shape under the same terms (the higher orders bend it ; this section is the rigid shift only).")
OUT["B4"] = dict(by_degree=egm, nmax=NMAX, d_balance_m=d_lines, d_balance_no_lines_m=d_free, lon_balance=(E["lon"] + 180) % 360, w2_share=W2/c_g)

P("""
What the repository cannot show (Part B).
  - The motion.  There is no model of the ring moving in its own plane: cable, casing, bearing and lines in time.  The growth time above comes from one equation for a rigid shift.
    It would take a time simulation of the cable and the casing in the plane of the equator with the bearing, the lines and the Earth's field to confirm it, and the modes that bend the ring
    (two or more waves around it) were not looked at.
  - The control.  Nothing in the repository models a spool that changes a line's pull on command, so the figures of B3 (ii) are forces and lengths, not a design.
  - The literature.  Breakwell (1981, 'Stability of an Orbiting Ring') and Birch (1982, 'Orbital Ring Systems and Jacob's Ladders') were not opened.  [unverified against them]""")

def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items() if not isinstance(v, np.ndarray)}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)): return float(o)
    if isinstance(o, np.bool_): return bool(o)
    return o
P("\n(%.0f s)" % (time.time() - T_START))
with open(os.path.join(LOG_DIR, "round26_no_vertical_lines.txt"), "w", encoding="utf-8") as fh: fh.write(_buf.getvalue())
with open(os.path.join(LOG_DIR, "round26_no_vertical_lines.json"), "w", encoding="utf-8") as fh: json.dump(clean(OUT), fh, indent=1)
print("log written: runs/round26_logs/round26_no_vertical_lines.txt and .json")
