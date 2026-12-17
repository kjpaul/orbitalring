#!/usr/bin/env python3
"""
Round 52: the sled as a body, compiled.  Imported by tools/round52_carried_sled.py; not run by itself.
Book: Orbital Ring Engineering, Volume III: Chapters 7 and 10 (a study; no default is changed, the book is not edited).

The equations are round 48's (its P1 to P9, tools/round48_loading_place.py, body_run): a chain of pieces that bend against
each other, each with its frame, its magnets on their carrier, its place across the track and the ladder's current under it.
Added here (derivations, N1 to N5):
  the spacecraft's stretch anywhere along the sled (Paul: the rear);
  the motor's own sideways force with either sign: it pulls the sled to its walls (round 43's Q5 below 90 degrees) or pushes
  it to the middle (above 90 degrees);
  stretches of stator that are dead, fixed to the casing, so that they run along under the sled;
  waves in the ladders' walls and in the stators' line;
  a ladder that holds across the track (its own circuit, its own damper);
  a push across the track by the floor, if its pattern can be moved.
Needs numba (the Python in runs/round51_logs/_venv has it).  With no numba it runs as plain Python, hundreds of times slower.
"""
import math

import numpy as np

try:
    from numba import njit
except ImportError:                                  # plain Python
    def njit(*a, **k):
        if a and callable(a[0]):
            return a[0]
        return lambda f: f

NREC = 20
REC = ('t', 'v', 'x', 'share', 'z_zone', 'zc_zone', 'zc_zone_max', 'zc_rest_max', 'pitch', 'y_zone', 'y_rest', 'yaw', 'lad_share', 'floor_share', 'drag', 'fc_zone', 'fc_rest', 'f_lim', 'y_rms', 'p_lad')
NBIG = 22
BIG = ('zc_zone', 'zc_rest', 'z_out', 'z_in', 'y_zone', 'y_rest', 'pitch', 'yaw', 'f_floor', 'f_lad_zone', 'f_lad_rest', 'f_side_floor', 'f_side_mot', 'f_ctrl_zone', 'f_ctrl_rest', 'f_side_lad', 'drag', 'need_zone', 'need_rest',
       'rel_zone', 'rel_rest', 'cut')


@njit(cache=True, nogil=True, fastmath=False)
def run(N, ds, s, zone, m_f, m_c, k2, c2, kinf, Dp, kap, tauc, zf_h, G, GP, KY, nzf, RT, ST, w0, a0, EIz, EIy, eta, r0, r1, rigid_rr, rigid_M, rigid_J,
        Tg, ng, hg, t0, dt, steps, every, x_lo, x_hi, tau, z_rest, w_pad, mu_pad, carriers,
        kmot, Kp, Kd, nd, nb, sensor, e_lim, f_stat, L_sled, dead0, dead1, dead_per, wz_A, wz_k, wz_p, wy_A, wy_k, wy_p,
        ky_inf, ky_tau, ky_D, floor_gain, push_f, push_t0, push_t1, off_t, floor_err, lose_t, lose_s, room, stop_touch, t_meas, lateral,
        z, vz, zc, vzc, y, vy, ar, ai, br, bi, rec, big, heat, hx0, hdx, nh, snap_t, snap):
    """Tg: the launch's series on an even grid of hg seconds from t0: columns v, x, F, gE (toward the Earth), share, control on.
    Returns (steps done, when a wall was touched, when the magnets were lost, records written)."""
    ybuf = np.zeros((nd, N)); vbuf = np.zeros((nd, N))
    for q in range(nd):
        for i in range(N):
            ybuf[q, i] = y[i]; vbuf[q, i] = vy[i]
    fz = np.zeros(N); fc_ = np.zeros(N); fy = np.zeros(N); want = np.zeros(N); fctl = np.zeros(N); Moz = np.zeros(N + 2); Moy = np.zeros(N + 2); Mvz = np.zeros(N + 2); Mvy = np.zeros(N + 2)
    ny = len(wy_A); nz = len(wz_A)
    sz = np.zeros(nz); cz = np.zeros(nz); sy = np.zeros(ny); cy = np.zeros(ny); rzc = np.cos(wz_k * ds); rzs = np.sin(wz_k * ds); ryc = np.cos(wy_k * ds); rys = np.sin(wy_k * ds)
    touched = -1e30; lost = -1e30; nrec = 0
    rigid = r1 > r0
    ids2 = 1.0 / (ds * ds)
    keep = 1.0
    n_zone = 0
    for i in range(N):
        n_zone += zone[i]
    iz0 = 0
    while iz0 < N - 1 and zone[iz0] == 0:
        iz0 += 1
    iz1 = N - 1
    while iz1 > 0 and zone[iz1] == 0:
        iz1 -= 1
    tc2 = np.ones(2); cE = np.zeros((2, 4))
    for i in range(N):
        tc2[zone[i]] = tauc[i]
    nsnap = 0
    acc_p = np.zeros(N); acp = np.zeros(N); imf = np.zeros(N)                          # for the damper: what the frame does there, and one over the mass it stands for
    for i in range(N):
        imf[i] = 1.0 / m_f[i]
    if rigid:
        for i in range(r0, r1):
            imf[i] = (r1 - r0) / rigid_M[0]
    for i in range(N):                                        # the carriers' first acceleration is not known: start the speeds where they are
        acc_p[i] = 0.0
    for it in range(steps + 1):
        tm = t0 + it * dt
        u = (tm - t0) / hg
        ig = int(u)
        if ig > ng - 2:
            ig = ng - 2
        fr = u - ig
        vs = Tg[ig, 0] + (Tg[ig + 1, 0] - Tg[ig, 0]) * fr
        xs = Tg[ig, 1] + (Tg[ig + 1, 1] - Tg[ig, 1]) * fr
        Fs = Tg[ig, 2] + (Tg[ig + 1, 2] - Tg[ig, 2]) * fr
        gE = Tg[ig, 3] + (Tg[ig + 1, 3] - Tg[ig, 3]) * fr
        sh = Tg[ig, 4] + (Tg[ig + 1, 4] - Tg[ig, 4]) * fr
        ctrl_on = Tg[ig, 5] > 0.5 and tm < off_t
        om = math.pi * vs / tau
        fast = om * dt > 2.5
        if tm >= lose_t:
            keep = 1.0 - lose_s
        stat = it % 10 == 0
        do_rec = it % every == 0
        meas = stat and tm >= t_meas
        # ---- bending
        if N >= 3:
            for i in range(1, N - 1):
                Moz[i + 1] = EIz * (z[i - 1] - 2 * z[i] + z[i + 1]) * ids2
                Moy[i + 1] = EIy * (y[i - 1] - 2 * y[i] + y[i + 1]) * ids2
                Mvz[i + 1] = EIz * (vz[i - 1] - 2 * vz[i] + vz[i + 1]) * ids2
                Mvy[i + 1] = EIy * (vy[i - 1] - 2 * vy[i] + vy[i + 1]) * ids2
        # ---- the control reads the sled a moment late, as the mean over each stretch
        slot = it % nd
        if lateral:
            f_lim = f_stat if abs(Fs) < 1.0 else e_lim * abs(Fs) / L_sled
            q = 0
            while q < N:
                e = min(q + nb, N)
                my = 0.0; mv = 0.0
                for i in range(q, e):
                    my += ybuf[slot, i]; mv += vbuf[slot, i]
                my /= (e - q); mv /= (e - q)
                for i in range(q, e):
                    want[i] = -(Kp[i] * my + Kd[i] * mv)
                q = e
            for i in range(N):
                ybuf[slot, i] = y[i]; vbuf[slot, i] = vy[i]
        hd = 0.5 * dt
        for q in range(2):                                        # the ladder's circuit over HALF a step, for each of the two sets of magnets
            lr = -1.0 / tc2[q]; li = om
            ee = math.exp(lr * hd); Er = ee * math.cos(li * hd); Ei = ee * math.sin(li * hd)
            nr = Er - 1.0; ni = Ei; den = lr * lr + li * li
            cE[q, 0] = Er; cE[q, 1] = Ei; cE[q, 2] = (nr * lr + ni * li) / den; cE[q, 3] = (ni * lr - nr * li) / den
        drag = 0.0; pl = 0.0; fl_z = 0.0; ff_z = 0.0; fcz = 0.0; fcr = 0.0
        for q in range(nz):
            sz[q] = math.sin(wz_k[q] * (xs + s[0]) + wz_p[q]); cz[q] = math.cos(wz_k[q] * (xs + s[0]) + wz_p[q])
        for q in range(ny):
            sy[q] = math.sin(wy_k[q] * (xs + s[0]) + wy_p[q]); cy[q] = math.cos(wy_k[q] * (xs + s[0]) + wy_p[q])
        for i in range(N):
            X = xs + s[i]
            hz = 0.0; hy = 0.0; vhz = 0.0
            for q in range(nz):                                   # the waves, turned on from one piece to the next
                hz += wz_A[q] * sz[q]; vhz += wz_A[q] * wz_k[q] * vs * cz[q]
                t_ = sz[q] * rzc[q] + cz[q] * rzs[q]; cz[q] = cz[q] * rzc[q] - sz[q] * rzs[q]; sz[q] = t_
            for q in range(ny):
                hy += wy_A[q] * sy[q]
                t_ = sy[q] * ryc[q] + cy[q] * rys[q]; cy[q] = cy[q] * ryc[q] - sy[q] * rys[q]; sy[q] = t_
            yi = y[i] - hy
            # the floor
            f_floor = 0.0; f_sfl = 0.0
            shi = sh if (X >= x_lo and X <= x_hi) else 0.0
            if shi > 0.0:
                # the sums over the floor's waves, from a table of 1 mm steps (as round 48)
                qz = (min(max(z[i], -0.0999), 0.0899) + 0.1) / 1e-3; jz = int(qz); qz -= jz
                qy = (min(max(y[i], -0.0599), 0.0599) + 0.06) / 1e-3; jy = int(qy); qy -= jy
                iq = zone[i]
                R = (RT[iq, jz, jy] * (1 - qy) + RT[iq, jz, jy + 1] * qy) * (1 - qz) + (RT[iq, jz + 1, jy] * (1 - qy) + RT[iq, jz + 1, jy + 1] * qy) * qz
                S = (ST[iq, jz, jy] * (1 - qy) + ST[iq, jz, jy + 1] * qy) * (1 - qz) + (ST[iq, jz + 1, jy] * (1 - qy) + ST[iq, jz + 1, jy + 1] * qy) * qz
                cur = 1.0 + floor_err * zone[i]
                f_floor = shi * cur * w0[i] * R; f_sfl = shi * cur * w0[i] * S
            # the ladder
            zq = (zc[i] if carriers else z[i]) - hz
            vq = (vzc[i] if carriers else vz[i]) - vhz
            # N2: places are known at the step's moment t, speeds and the ladder's current half a step before it.  The speed is
            # carried to t with the last step's acceleration; the current goes to t and on to half a step after it, its source
            # taken a quarter step before and after t.  So every force is the force at t (second order in the step).
            vq += hd * (acc_p[i] if carriers else 0.0)
            iq = zone[i]
            Er = cE[iq, 0]; Ei = cE[iq, 1]; cr = cE[iq, 2]; ci = cE[iq, 3]
            g_ = 0.0; gp = 0.0; a_r = 0.0; a_i = 0.0; j = 0; fj = 0.0
            for half in range(1 if fast else 2):
                zh = zq if fast else zq + (0.25 if half == 1 else -0.25) * dt * vq
                az = abs(zh)
                if az > (nzf - 1) * zf_h - 1e-9:
                    az = (nzf - 1) * zf_h - 1e-9
                jh = int(az / zf_h); fh = az / zf_h - jh
                gh = G[iq, jh] + (G[iq, jh + 1] - G[iq, jh]) * fh
                ph = GP[iq, jh] + (GP[iq, jh + 1] - GP[iq, jh]) * fh
                if zh < 0:
                    gh = -gh
                fr_ = -ph * vq; fi_ = om * gh
                if fast:
                    # many turns of the current in one step: its settled value with the first correction for a moving magnet
                    wr = 1.0 / tc2[iq]; den = wr * wr + om * om          # 1 / (1/tc - i om) = (wr + i om) / den
                    gv = ph * vq
                    q_r = -gv + om * om * gv / den; q_i = om * gh - om * gv * wr / den
                    a_r = (wr * q_r - om * q_i) / den; a_i = (wr * q_i + om * q_r) / den
                    ar[i] = a_r; ai[i] = a_i
                else:
                    n_r = Er * ar[i] - Ei * ai[i] + cr * fr_ - ci * fi_
                    n_i = Er * ai[i] + Ei * ar[i] + cr * fi_ + ci * fr_
                    ar[i] = n_r; ai[i] = n_i
                    if half == 0:
                        a_r = n_r; a_i = n_i
            az = abs(zq)
            if az > (nzf - 1) * zf_h - 1e-9:
                az = (nzf - 1) * zf_h - 1e-9
            j = int(az / zf_h); fj = az / zf_h - j
            g_ = G[iq, j] + (G[iq, j + 1] - G[iq, j]) * fj
            gp = GP[iq, j] + (GP[iq, j + 1] - GP[iq, j]) * fj
            if zq < 0:
                g_ = -g_
            kk = kinf[i] * (keep if zone[i] else 1.0)
            f_lad = kk * a_r * gp
            p_heat = Dp[i] * (keep if zone[i] else 1.0) * (a_r * a_r + a_i * a_i)
            # the ladder's hold between a wall's two faces, from its own curve (it is not a square law for tall magnets)
            kyl = kap[i] * (keep if zone[i] else 1.0) * (-a_r if zq >= 0 else a_r) * (KY[iq, j] + (KY[iq, j + 1] - KY[iq, j]) * fj)
            # the rests
            pen = z[i] - z_rest
            f_pad = 0.0
            mt = m_f[i] + m_c[i]
            if pen > 0 and z_rest < 1.0:
                f_pad = max(mt * w_pad * w_pad * pen + 2 * mt * w_pad * vz[i], 0.0)
            bz = 0.0; by = 0.0
            if N >= 3:
                bz = -(Moz[i] - 2 * Moz[i + 1] + Moz[i + 2]) * ids2 - eta * (Mvz[i] - 2 * Mvz[i + 1] + Mvz[i + 2]) * ids2
                by = -(Moy[i] - 2 * Moy[i + 1] + Moy[i + 2]) * ids2 - eta * (Mvy[i] - 2 * Mvy[i + 1] + Mvy[i + 2]) * ids2
            # toward and away from the floor
            if carriers:
                f2 = k2[i] * (zc[i] - z[i])
                ac = gE + (f_lad - f2) / m_c[i]
                af = gE + (-f_floor - f_pad + f2 + bz) / m_f[i]
                u_ = vzc[i] - vz[i]
                fac = 0.5 * dt * c2[i] * (imf[i] + 1.0 / m_c[i])
                afd = acp[i] if (rigid and i >= r0 and i < r1) else af
                # the damper with the mean of the speeds half a step before and after
                J = c2[i] * (u_ + 0.5 * dt * (ac - afd)) / (1 + fac)
                fz[i] = (af * m_f[i] + J); fc_[i] = ac - J / m_c[i]; acc_p[i] = fc_[i]
            else:
                fz[i] = mt * gE - f_floor - f_pad + f_lad + bz
            # across the track
            if lateral:
                alive = 1.0
                if dead1 > dead0:
                    Xd = X
                    if dead_per > 0.0:
                        Xd = X - dead_per * math.floor(X / dead_per)
                    if Xd >= dead0 and Xd < dead1:
                        alive = 0.0
                fm = kmot * abs(Fs) * yi * alive
                wa = want[i]
                fcn = 0.0
                if ctrl_on:
                    fcn = min(max(wa, -f_lim), f_lim) * alive
                fg = 0.0
                if floor_gain > 0.0 and shi > 0.0:              # the floor's pattern moved by control: up to floor_gain of the weight it carries
                    cap = floor_gain * shi * w0[i]
                    fg = min(max(wa - fcn, -cap), cap)
                fctl[i] = fcn
                # the ladder that holds across the track
                fyl = 0.0
                if ky_inf[i] > 0.0:
                    lr = -1.0 / ky_tau
                    ee = math.exp(lr * dt); Er = ee * math.cos(om * dt); Ei = ee * math.sin(om * dt)
                    den = lr * lr + om * om
                    nr = Er - 1.0; cr = (nr * lr + Ei * om) / den; ci = (Ei * lr - nr * om) / den
                    fr_ = -vy[i]; fi_ = om * yi
                    if fast:
                        wr = 1.0 / ky_tau; den = wr * wr + om * om; gv = vy[i]
                        q_r = -gv + om * om * gv / den; q_i = om * yi - om * gv * wr / den
                        b_r = (wr * q_r - om * q_i) / den; b_i = (wr * q_i + om * q_r) / den
                    else:
                        b_r = Er * br[i] - Ei * bi[i] + cr * fr_ - ci * fi_
                        b_i = Er * bi[i] + Ei * br[i] + cr * fi_ + ci * fr_
                    br[i] = b_r; bi[i] = b_i
                    fyl = ky_inf[i] * b_r
                    p_heat += ky_D[i] * (b_r * b_r + b_i * b_i)
                fric = -mu_pad * f_pad * math.tanh(vy[i] / 0.005) if f_pad > 0 else 0.0
                fp = push_f if (zone[i] and tm >= push_t0 and tm < push_t1) else 0.0
                fy[i] = f_sfl + fm - kyl * yi + fcn + fg + fyl + fric + fp + by
                if stat:
                    if abs(f_sfl) > big[11]:
                        big[11] = abs(f_sfl)
                    if abs(fm) > big[12]:
                        big[12] = abs(fm)
                    if abs(kyl * yi) > big[15]:
                        big[15] = abs(kyl * yi)
                    if zone[i]:
                        fcz = max(fcz, abs(fcn))
                        if ctrl_on and abs(wa) > big[17]:
                            big[17] = abs(wa)
                    else:
                        fcr = max(fcr, abs(fcn))
                        if ctrl_on and abs(wa) > big[18]:
                            big[18] = abs(wa)
            pl += p_heat * ds
            if zone[i]:
                fl_z += -f_lad * ds; ff_z += f_floor * ds
            if meas:
                if f_floor > big[8]:
                    big[8] = f_floor
                if zone[i]:
                    big[9] = max(big[9], abs(f_lad)); big[0] = max(big[0], abs(zq)) if vs > 0 else big[0]
                    big[19] = max(big[19], abs(zc[i] - z[i]))
                else:
                    big[10] = max(big[10], abs(f_lad)); big[1] = max(big[1], abs(zq)) if vs > 0 else big[1]
                    big[20] = max(big[20], abs(zc[i] - z[i]))
                big[2] = max(big[2], -z[i]); big[3] = max(big[3], z[i])
            if nh > 0:
                fx = (X - hx0) / hdx
                jx = int(fx)
                if jx >= 0 and jx < nh - 1:
                    e_ = p_heat * dt * ds / hdx
                    heat[jx] += e_ * (1 - (fx - jx)); heat[jx + 1] += e_ * (fx - jx)
        # ---- the stiff stretch
        if rigid:
            F0 = 0.0; F1 = 0.0; H0 = 0.0; H1 = 0.0
            for i in range(r0, r1):
                q = i - r0
                F0 += fz[i]; F1 += fz[i] * rigid_rr[q]; H0 += fy[i]; H1 += fy[i] * rigid_rr[q]
            for i in range(r0, r1):
                q = i - r0
                acz = F0 / rigid_M[0] + F1 / rigid_J[0] * rigid_rr[q]
                fz[i] = acz * (m_f[i] if carriers else m_f[i] + m_c[i]); acp[i] = acz
                # across the track the carriers move with the frame
                acy = H0 / rigid_M[1] + H1 / rigid_J[1] * rigid_rr[q]
                fy[i] = acy * (m_f[i] + m_c[i])
        # ---- step
        mxz = 0.0; mxr = 0.0; mxy = 0.0; mxq = 0.0; ss = 0.0
        for i in range(N):
            if carriers:
                vz[i] += fz[i] / m_f[i] * dt; vzc[i] += fc_[i] * dt
                z[i] += vz[i] * dt; zc[i] += vzc[i] * dt
                q = abs(zc[i])
            else:
                vz[i] += fz[i] / (m_f[i] + m_c[i]) * dt; z[i] += vz[i] * dt
                q = abs(z[i])
            if lateral:
                vy[i] += fy[i] / (m_f[i] + m_c[i]) * dt; y[i] += vy[i] * dt
                if abs(vy[i]) < 1e-150:
                    vy[i] = 0.0
                if abs(y[i]) < 1e-150:
                    y[i] = 0.0
            if zone[i]:
                mxz = max(mxz, q); mxy = max(mxy, abs(y[i]))
            else:
                mxr = max(mxr, q); mxq = max(mxq, abs(y[i]))
            ss += y[i] * y[i]
        if vs > 0.5:
            drag = pl / vs
        if mxy > big[4]:                                          # across the track: at any time
            big[4] = mxy
        if mxq > big[5]:
            big[5] = mxq
        if stat:
            big[13] = max(big[13], fcz); big[14] = max(big[14], fcr)
        if tm >= t_meas:
            if stat:
                big[6] = max(big[6], abs(z[iz1] - z[iz0])); big[7] = max(big[7], abs(y[iz1] - y[iz0]))
                big[16] = max(big[16], drag)
        if do_rec and nrec < rec.shape[0]:
            zm = 0.0; zcm = 0.0; wz = 0.0
            for i in range(iz0, iz1 + 1):
                zm += z[i]; zcm += zc[i]; wz += w0[i] / a0 * gE * ds
            r = rec[nrec]
            r[0] = tm; r[1] = vs; r[2] = xs; r[3] = sh; r[4] = zm / n_zone; r[5] = zcm / n_zone; r[6] = mxz; r[7] = mxr; r[8] = z[iz1] - z[iz0]; r[9] = mxy; r[10] = mxq; r[11] = y[iz1] - y[iz0]
            r[12] = fl_z / wz if wz != 0 else 0.0; r[13] = ff_z / wz if wz != 0 else 0.0; r[14] = drag; r[15] = fcz; r[16] = fcr
            r[17] = (f_stat if abs(Fs) < 1.0 else e_lim * abs(Fs) / L_sled) if lateral else 0.0; r[18] = math.sqrt(ss / N); r[19] = pl
            nrec += 1
        if nsnap < len(snap_t) and tm >= snap_t[nsnap]:
            for i in range(N):
                snap[nsnap, 0, i] = z[i]; snap[nsnap, 1, i] = zc[i]; snap[nsnap, 2, i] = y[i]
            nsnap += 1
        if lateral and touched < -1e29 and max(mxy, mxq) >= room:
            touched = tm
            if stop_touch:
                return it, touched, lost, nrec
        if max(mxz, mxr) > (nzf - 1) * zf_h - 0.005 or not (max(mxz, mxr, mxy, mxq) < 10.0):
            lost = tm
            return it, touched, lost, nrec
    return steps, touched, lost, nrec


def floor_table(M):
    """The floor's push and its push off the middle, over the weight, on a grid of 1 mm (sums over its waves: round 48's P6)."""
    if 'RTST' not in M:                                   # made whole before it is kept: several runs may share a chain
        zg = -0.1 + np.arange(192) * 1e-3; yg = -0.06 + np.arange(122) * 1e-3
        R = np.zeros((2, zg.size, yg.size)); S = np.zeros_like(R)
        for q in range(2):
            for k_, w_ in zip(M['fk'], M['fw'][q]):
                if w_:
                    R[q] += w_ * np.exp(k_ * zg)[:, None] * np.cos(k_ * yg)[None, :]; S[q] += w_ * np.exp(k_ * zg)[:, None] * np.sin(k_ * yg)[None, :]
        M['RTST'] = (R, S)
    return M['RTST']


def body(M, t, v, x, F, anet, share, t0, t_end, dt=5e-4, rec=0.05, ctrl=True, on=None, kmot_sign=1.0, kp=3.0, zeta=0.7, delay=0.005, l_ctrl=100.0, e_max=None, f_stat=None, kmot=None, x_lo=-1e9, x_hi=1e9,
         y0=0.0, y_noise=0.0, push=None, off_t=1e30, floor_err=0.0, lose=None, dead=None, dead_per=0.0, waves_z=(), waves_y=(), room=0.05, stop_touch=True, t_meas=0.0, lateral=True, z_start=None, zc_start=None,
         a_start=None, state=None, eta=None, heat_dx=0.0, snaps=(), flat=None, floor_gain=0.0, damp=True, z_rest=0.060, w_pad=60.0, mu_pad=0.3, kp_abs=None, kd_abs=None):
    """One run.  M: the chain (round52_carried_sled.chain).  t, v, x, F: the series; anet(v) the outward acceleration.
    share(t, v): the floor's share.  kmot: the motor's own side force for each newton of thrust, each meter off the middle and
    each meter of sled; kmot_sign +1 pulls the sled to its walls, -1 pushes it to the middle, 0 neither.
    dead: (from, to) along the casing where the stator gives nothing; dead_per: the same again every so many meters.
    flat: (stiffness for each meter at full speed, the circuit's time, heat factor) of a ladder that holds across the track.
    floor_gain: the floor may push sideways, by control, with up to this share of the weight it carries."""
    N = M['N']
    t = np.asarray(t, float); v = np.asarray(v, float); x = np.asarray(x, float); F = np.asarray(F, float)
    hg = 0.005
    ng = int(math.ceil((t_end - t0) / hg)) + 3
    tg = t0 + np.arange(ng) * hg
    vg = np.where(tg >= t[0], np.interp(tg, t, v), 0.0 if M.get('rest_before', True) else v[0])
    xg = np.where(tg >= t[0], np.interp(tg, t, x), x[0])
    Fg = np.where(tg >= t[0], np.interp(tg, t, F), 0.0)
    if on is None:
        on = lambda t_, v_: np.full(np.shape(t_), ctrl)
    Tg = np.stack([vg, xg, Fg, -np.asarray(anet(vg)), np.array([share(a, b) for a, b in zip(tg, vg)]), np.asarray(on(tg, vg), float)], axis=1)
    k_floor = M['w0'] * M['fstiff']
    km = M['kmot'] if kmot is None else kmot
    k_off = k_floor + abs(km) * M['F_pk']
    Kp = kp * k_off if kp_abs is None else np.ones(N) * np.asarray(kp_abs, float)
    Kd = 2 * zeta * np.sqrt(np.maximum(Kp - k_off, 0.1 * Kp) * (M['m_f'] + M['m_c'])) if kd_abs is None else np.ones(N) * np.asarray(kd_abs, float)
    nd = max(1, int(round(delay / dt)))
    nb = max(1, int(round(l_ctrl / M['ds'])))
    if M['rigid'] is not None:
        r0, r1 = M['rigid']
        mr = M['m_f'][r0:r1]; mt = (M['m_f'] + M['m_c'])[r0:r1]
        ss = M['s'][r0:r1]
        rr = ss - float((ss * mr).sum() / mr.sum())
        RM = np.array([mr.sum(), mt.sum()]); RJ = np.array([(mr * rr * rr).sum(), (mt * rr * rr).sum()])
    else:
        r0 = r1 = 0; rr = np.zeros(1); RM = np.ones(2); RJ = np.ones(2)
    z = np.full(N, z_rest + M['a0'] / w_pad ** 2) if z_start is None else np.array(z_start, float) * np.ones(N)
    zc = z + M['m_c'] * M['a0'] / M['k2'] if zc_start is None else np.array(zc_start, float) * np.ones(N)
    vz = np.zeros(N); vzc = np.zeros(N); y = np.full(N, float(y0)); vy = np.zeros(N)
    a = np.zeros(N, complex) if a_start is None else np.array(a_start, complex) * np.ones(N)
    if state is not None:
        z, vz, zc, vzc = (np.array(state[q], float) for q in ('z', 'vz', 'zc', 'vzc'))
        y = np.array(state['y'], float) + float(y0); vy = np.array(state['vy'], float); a = np.array(state['ar']) + 1j * np.array(state['ai'])
    if y_noise:
        y = y + y_noise * np.random.default_rng(3).standard_normal(N)
    ar, ai = a.real.copy(), a.imag.copy()
    steps = int(round((t_end - t0) / dt)); every = max(1, int(round(rec / dt)))
    R = np.zeros((steps // every + 2, NREC)); big = np.zeros(NBIG)
    if heat_dx > 0:
        hx0 = xg[0] - 5 * heat_dx; nh = int((xg[-1] - xg[0] + M['L']) / heat_dx) + 12
    else:
        hx0, nh = 0.0, 0
    heat = np.zeros(max(nh, 1))
    wz = np.array([[A, 2 * math.pi / lam, ph] for A, lam, ph in waves_z], float).reshape(-1, 3); wy = np.array([[A, 2 * math.pi / lam, ph] for A, lam, ph in waves_y], float).reshape(-1, 3)
    kyi = np.zeros(N); kyD = np.zeros(N); kyt = 1.0
    if flat is not None:
        kyi = np.ones(N) * flat[0]; kyt = float(flat[1]); kyD = np.ones(N) * flat[2]
    snap_t = np.array(sorted(snaps), float); snap = np.zeros((max(1, len(snap_t)), 3, N))
    br = np.zeros(N); bi = np.zeros(N)
    pf, p0, p1 = (0.0, 0.0, 0.0) if push is None else (push[0] / (M['ds'] * M['zone'].sum()), push[1], push[1] + push[2])
    d0, d1 = (0.0, 0.0) if dead is None else dead
    n, touched, lost, nrec = run(
        N, M['ds'], M['s'], M['zone'], M['m_f'], M['m_c'], M['k2'], M['c2'] * (1.0 if damp else 0.0), M['kinf'], M['Dp'], M['kap'], M['tauc'], M['zf_h'], M['G'], M['GP'], M['KY'], M['G'].shape[1], *floor_table(M), M['w0'], M['a0'],
        M['EIz'], M['EIy'], M['eta'] if eta is None else eta, r0, r1, rr, RM, RJ, Tg, ng, hg, float(t0), dt, steps, every, float(x_lo), float(x_hi), M['tau'], z_rest, w_pad, mu_pad, True,
        kmot_sign * km, Kp, Kd, nd, nb, 0, M['e_lim'] if e_max is None else math.sin(e_max), M['f_stat'] if f_stat is None else f_stat, M['L'], float(d0), float(d1), float(dead_per),
        wz[:, 0].copy(), wz[:, 1].copy(), wz[:, 2].copy(), wy[:, 0].copy(), wy[:, 1].copy(), wy[:, 2].copy(),
        kyi, kyt, kyD, floor_gain, pf, p0, p1, off_t, floor_err, 1e30 if lose is None else lose[0], 0.0 if lose is None else lose[1], room, stop_touch, t_meas, lateral,
        z, vz, zc, vzc, y, vy, ar, ai, br, bi, R, big, heat, hx0, float(heat_dx) if heat_dx > 0 else 1.0, nh, snap_t, snap)
    out = dict(big=dict(zip(BIG, big.tolist())), touched=None if touched < -1e29 else float(touched), lost=None if lost < -1e29 else float(lost), t_last=float(t0 + n * dt), rec=R[:nrec], Kp=(float(Kp.min()), float(Kp.max())), Kd=(float(Kd.min()), float(Kd.max())),
               state=dict(z=z, vz=vz, zc=zc, vzc=vzc, y=y, vy=vy, ar=ar, ai=ai), dt=dt)
    if nh > 0:
        k = int(np.argmax(heat)); out.update(heat=heat / M['cv'], heat_x0=hx0, heat_dx=heat_dx, heat_K=float(heat.max() / M['cv']), heat_X=float(hx0 + k * heat_dx))
    if len(snap_t):
        out['snap'] = snap
    return out


def col(r, name):
    return r['rec'][:, REC.index(name)]


def doubling(tt, yy, lo, hi):
    """The doubling time of a movement that grows: a straight line through log |y| between two sizes (round 48's P9)."""
    yy = np.abs(np.asarray(yy)); tt = np.asarray(tt)
    ok = (yy > lo) & (yy < hi)
    if ok.sum() < 4:
        return None
    k1 = int(np.argmax(ok)); k2 = len(ok) - 1 - int(np.argmax(ok[::-1]))
    sl = np.polyfit(tt[k1:k2 + 1], np.log(np.maximum(yy[k1:k2 + 1], 1e-30)), 1)[0]
    return math.log(2.0) / sl if sl > 0 else None
