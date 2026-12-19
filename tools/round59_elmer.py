#!/usr/bin/env python3
"""
Round 59, Part C: the bench rig's LIM over its strip by a finite-element solver that shares nothing with the four thrust models (Elmer, free).
Book: Orbital Ring Engineering, Volume I: Chapter 9 (a study of tests; nothing is changed).
Run: python tools/round59_elmer.py TEST                     a coarse case, to see that the chain works
     python tools/round59_elmer.py RUN                      the cases of the report (logs in runs/round59_logs/partC_elmer.txt)
Environment: ELMER_HOME (default C:/Program Files/Elmer 9.0-Release), OMP_NUM_THREADS

What is solved (docs/round59_derivations_2026-12.md, T7): Maxwell's equations without the displacement current, in three dimensions, for currents of one
frequency in the coils (Elmer's WhitneyAVHarmonicSolver: the vector potential on the edges of hexahedra, the electric potential at the nodes of the strip).
The strip is one long bar through the whole mesh; it stands still, or runs along x at a set speed, which Elmer takes as a term sigma v x B ("Lorentz velocity").
The coils are flat rectangles with their turns in a band, three to a pole, each one pole long, the next one a third of a pole on and 60 degrees later; their
current is given as a current density in a thin layer.  Half of the rig is meshed (y >= 0), with the field held parallel to the middle plane.
This file writes the mesh itself (Elmer's own mesh format, a box of hexahedra) and the solver's input file, runs ElmerSolver, and reads the push on the strip and its heat.
"""
import json
import math
import os
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, 'tools'))
import numpy as np

LOGS = os.path.join(ROOT, 'runs', 'round59_logs')
WORK = os.path.join(LOGS, 'elmer')
ELMER = os.environ.get('ELMER_HOME', 'C:/Program Files/Elmer 9.0-Release')
MU0 = 4e-7 * math.pi


def planes(marks, sizes, grow=1.35):
    """node planes along one axis: `marks` are places that must be planes, `sizes` the cell size wanted in each interval (None: grow away from the neighbors)"""
    out = [marks[0]]
    for a, b, h in zip(marks[:-1], marks[1:], sizes):
        if h is not None:
            n = max(1, int(round((b - a) / h)))
            out += list(a + (b - a) * (np.arange(n) + 1) / n)
        else:
            out.append(b)
    out = np.array(out)
    # the intervals with None: fill with cells that grow from the finer neighbor
    res = [out[0]]
    for i in range(1, len(out)):
        a, b = res[-1], out[i]
        if (b - a) > 1e-12 and any(abs(b - m) < 1e-12 for m in marks) and sizes[[k for k, m in enumerate(marks[1:]) if abs(b - m) < 1e-12][0]] is None:
            k = [k for k, m in enumerate(marks[1:]) if abs(b - m) < 1e-12][0]
            left = sizes[k - 1] if k > 0 and sizes[k - 1] is not None else None
            right = sizes[k + 1] if k + 1 < len(sizes) and sizes[k + 1] is not None else None
            if left is not None and right is None:          # grows to the right
                h = left; x = a
                while True:
                    h *= grow
                    if x + 1.6 * h >= b:
                        break
                    x += h; res.append(x)
                res.append(b)
            elif right is not None and left is None:        # grows to the left
                h = right; x = b; pts = []
                while True:
                    h *= grow
                    if x - 1.6 * h <= a:
                        break
                    x -= h; pts.append(x)
                res += pts[::-1] + [b]
            else:
                res.append(b)
        else:
            res.append(b)
    return np.array(res)


def write_mesh(d, xs, ys, zs, body_of):
    """a box of hexahedra in Elmer's mesh format; body_of(xc, yc, zc) gives the body of a cell; boundary 1 is the plane y = ys[0], boundary 2 all the other outer faces"""
    nx, ny, nz = len(xs), len(ys), len(zs)
    nid = lambda i, j, k: 1 + i + nx * (j + ny * k)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, 'mesh.nodes'), 'w') as f:
        for k in range(nz):
            for j in range(ny):
                for i in range(nx):
                    f.write('%d -1 %.9g %.9g %.9g\n' % (nid(i, j, k), xs[i], ys[j], zs[k]))
    ne = 0; el = {}; count = {}
    with open(os.path.join(d, 'mesh.elements'), 'w') as f:
        for k in range(nz - 1):
            for j in range(ny - 1):
                for i in range(nx - 1):
                    ne += 1; el[(i, j, k)] = ne
                    b = body_of(0.5 * (xs[i] + xs[i + 1]), 0.5 * (ys[j] + ys[j + 1]), 0.5 * (zs[k] + zs[k + 1])); count[b] = count.get(b, 0) + 1
                    f.write('%d %d 808 %d %d %d %d %d %d %d %d\n' % (ne, b, nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k), nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1)))
    nb = 0
    with open(os.path.join(d, 'mesh.boundary'), 'w') as f:
        def quad(bc, parent, a, b, c, e):
            nonlocal nb
            nb += 1; f.write('%d %d %d 0 404 %d %d %d %d\n' % (nb, bc, parent, a, b, c, e))
        for k in range(nz - 1):
            for i in range(nx - 1):
                quad(1, el[(i, 0, k)], nid(i, 0, k), nid(i + 1, 0, k), nid(i + 1, 0, k + 1), nid(i, 0, k + 1))
                quad(2, el[(i, ny - 2, k)], nid(i, ny - 1, k), nid(i + 1, ny - 1, k), nid(i + 1, ny - 1, k + 1), nid(i, ny - 1, k + 1))
        for k in range(nz - 1):
            for j in range(ny - 1):
                quad(2, el[(0, j, k)], nid(0, j, k), nid(0, j + 1, k), nid(0, j + 1, k + 1), nid(0, j, k + 1))
                quad(2, el[(nx - 2, j, k)], nid(nx - 1, j, k), nid(nx - 1, j + 1, k), nid(nx - 1, j + 1, k + 1), nid(nx - 1, j, k + 1))
        for j in range(ny - 1):
            for i in range(nx - 1):
                quad(2, el[(i, j, 0)], nid(i, j, 0), nid(i + 1, j, 0), nid(i + 1, j + 1, 0), nid(i, j + 1, 0))
                quad(2, el[(i, j, nz - 2)], nid(i, j, nz - 1), nid(i + 1, j, nz - 1), nid(i + 1, j + 1, nz - 1), nid(i, j + 1, nz - 1))
    with open(os.path.join(d, 'mesh.header'), 'w') as f:
        f.write('%d %d %d\n2\n808 %d\n404 %d\n' % (nx * ny * nz, ne, nb, ne, nb))
    return ne, count


VTU = '''Solver 4
  Exec Solver = After All
  Equation = "out"
  Procedure = "ResultOutputSolve" "ResultOutputSolver"
  Output File Name = "fields"
  Vtu Format = Logical True
  Ascii Output = Logical True
  Discontinuous Bodies = Logical True
  Save Geometry Ids = Logical True
  Save Elemental Fields = Logical True
End

'''

SIF = '''! Round 59, Part C: written by tools/round59_elmer.py
$ function psi(x,y,j) { d = x - j*%(tau).9g/3 + %(band).9g/2; d2 = j*%(tau).9g/3 + %(tau).9g + %(band).9g/2 - x; d3 = %(a).9g + %(band).9g/2 - abs(y); if (d2 < d) { d = d2 }; if (d3 < d) { d = d3 }; d = d/%(band).9g; if (d < 0) { d = 0 }; if (d > 1) { d = 1 }; _psi = d }
$ function kx(x,y,j) { e = 1e-5; _kx = (psi(x,y+e,j) - psi(x,y-e,j)) / (2*e) * %(ni).9g / %(hc).9g }
$ function ky(x,y,j) { e = 1e-5; _ky = -(psi(x+e,y,j) - psi(x-e,y,j)) / (2*e) * %(ni).9g / %(hc).9g }
$ function jxr(X) { s = 0; for(j=0:%(nc1)d) { s = s + kx(X(0),X(1),j) * cos(j*pi/3) }; _jxr = s }
$ function jxi(X) { s = 0; for(j=0:%(nc1)d) { s = s - kx(X(0),X(1),j) * sin(j*pi/3) }; _jxi = s }
$ function jyr(X) { s = 0; for(j=0:%(nc1)d) { s = s + ky(X(0),X(1),j) * cos(j*pi/3) }; _jyr = s }
$ function jyi(X) { s = 0; for(j=0:%(nc1)d) { s = s - ky(X(0),X(1),j) * sin(j*pi/3) }; _jyi = s }

Header
  CHECK KEYWORDS Warn
  Mesh DB "." "."
  Results Directory "."
End

Simulation
  Max Output Level = 5
  Coordinate System = Cartesian 3D
  Simulation Type = Steady
  Steady State Max Iterations = 1
  Angular Frequency = %(omega).9g
End

Constants
  Permittivity of Vacuum = 8.8542e-12
  Permeability of Vacuum = 1.25663706e-6
End

Body 1
  Name = "air"
  Equation = 1
  Material = 1
End
Body 2
  Name = "strip"
  Equation = 1
  Material = 2
  in strip = Logical True
%(bf_strip)s
End
Body 3
  Name = "coils"
  Equation = 1
  Material = 1
  Body Force = 1
End

Material 1
  Relative Permeability = 1.0
  Relative Permittivity = 1.0
  Electric Conductivity = 0.0
End
Material 2
  Relative Permeability = 1.0
  Relative Permittivity = 1.0
  Electric Conductivity = %(sigma).9g
End

Equation 1
  Active Solvers(2) = 1 2
End

Body Force 1
  Current Density 1 = Variable Coordinate
    Real MATC "jxr(tx)"
  Current Density 2 = Variable Coordinate
    Real MATC "jyr(tx)"
  Current Density Im 1 = Variable Coordinate
    Real MATC "jxi(tx)"
  Current Density Im 2 = Variable Coordinate
    Real MATC "jyi(tx)"
End
Body Force 2
  Lorentz Velocity 1 = Real %(v).9g
  Lorentz Velocity 2 = Real 0.0
  Lorentz Velocity 3 = Real 0.0
End

Component 1
  Name = String "strip"
  Master Bodies(1) = Integer 2
  Calculate Magnetic Force = Logical True
End

Solver 1
  Equation = "MGDynamics"
  Variable = "AV[AV re:1 AV im:1]"
  Procedure = "MagnetoDynamics" "WhitneyAVHarmonicSolver"
  Fix Input Current Density = Logical True
  Linear System Symmetric = %(sym)s
  Linear System Solver = "Iterative"
  Linear System Preconditioning = None
  Linear System Residual Output = 100
  Linear System Max Iterations = %(maxit)d
  Linear System Iterative Method = %(method)s
  BicgStabl Polynomial Degree = 4
  Linear System GCR Restart = 200
  Linear System Convergence Tolerance = %(tol).3g
  Linear System Abort Not Converged = False
  Steady State Convergence Tolerance = 1e-9
End
Solver 2
  Equation = "MGDynamicsCalc"
  Procedure = "MagnetoDynamics" "MagnetoDynamicsCalcFields"
  Linear System Symmetric = True
  Potential Variable = String "AV"
  Calculate Current Density = Logical True
  Calculate Magnetic Field Strength = Logical True
  Calculate Joule Heating = Logical True
  Calculate JxB = Logical True
  Calculate Nodal Forces = Logical True
  Calculate Elemental Fields = Logical True
  Calculate Nodal Fields = Logical True
  Steady State Convergence Tolerance = 0
  Linear System Solver = "Iterative"
  Linear System Preconditioning = None
  Linear System Residual Output = 0
  Linear System Max Iterations = 5000
  Linear System Iterative Method = CG
  Linear System Convergence Tolerance = 1.0e-8
End
Solver 3
  Exec Solver = After All
  Equation = "save"
  Procedure = "SaveData" "SaveScalars"
  Filename = "scalars.dat"
  Save Component Results = Logical True
  Variable 1 = joule heating
  Operator 1 = body int
  Mask Name 1 = String "in strip"
  Variable 2 = jxb re 1
  Operator 2 = body int
  Mask Name 2 = String "in strip"
  Variable 3 = jxb im 1
  Operator 3 = body int
  Mask Name 3 = String "in strip"
  Variable 4 = nodal force 1
  Operator 4 = body sum
  Mask Name 4 = String "in strip"
  Variable 5 = joule heating
  Operator 5 = int
End
%(vtu)s
Boundary Condition 1
  Target Boundaries(2) = 1 2
  AV re {e} = Real 0.0
  AV im {e} = Real 0.0
End
'''


def build(name, tau=0.5, poles=3, a=0.1, band=0.06, turns=40, amps=100.0, gap=0.02, w=0.12, t=0.03, rho=3.99e-8, f=15.0, v=0.0, hx=0.0167, hy=0.01, hz=0.005, hc=0.006, margin=1.2, down=None, tol=1e-7, maxit=20000, vtu=False, ymax=0.7, zmax=0.6, full=False, jfix_bc=False):
    """writes one case; returns its folder"""
    d = os.path.join(WORK, name); ncoil = 3 * poles
    x_end = (ncoil - 1) * tau / 3 + tau
    down = margin if down is None else down
    xs = planes([-margin, -0.06, x_end + 0.06, x_end + down], [None, hx, None])
    ys = planes([0.0, w / 2, a - band / 2, a + band / 2, a + band / 2 + 0.03, a + ymax], [hy, hy, hy, hy, None])
    if full:                                              # the whole rig, with no middle plane through the coils
        ys = np.concatenate([-ys[::-1][:-1], ys])
    zc = t + gap
    zs = planes([-zmax, 0.0, t, zc - hc / 2, zc + hc / 2, zc + hc / 2 + 0.02, zc + zmax], [None, hz, hz, hc, hz, None])

    def body(xc, yc, zc_):
        yc = abs(yc)
        if 0.0 < zc_ < t and yc < w / 2:
            return 2
        if zc - hc / 2 < zc_ < zc + hc / 2 and yc < a + band / 2 + 0.03 and -0.06 < xc < x_end + 0.06:
            return 3
        return 1
    ne, count = write_mesh(d, xs, ys, zs, body)
    moving = abs(v) > 0
    sif = SIF % dict(tau=tau, a=a, band=band, ni=turns * amps, hc=hc, nc1=ncoil - 1, omega=2 * math.pi * f, sigma=1.0 / rho, v=v, bf_strip='  Body Force = 2' if moving else '',
                     sym='False' if moving else 'True', method='BiCGStabl' if moving else 'GCR', tol=tol, maxit=maxit, vtu=VTU if vtu else '')
    if jfix_bc and not full:                              # the coils' current passes through the middle plane: the solver's fix of the given current is told so
        sif = sif.replace("Boundary Condition 1\n  Target Boundaries(2) = 1 2\n  AV re {e} = Real 0.0\n  AV im {e} = Real 0.0\nEnd", "Boundary Condition 1\n  Target Boundaries(1) = 1\n  AV re {e} = Real 0.0\n  AV im {e} = Real 0.0\n  Jfix = Real 0.0\nEnd\nBoundary Condition 2\n  Target Boundaries(1) = 2\n  AV re {e} = Real 0.0\n  AV im {e} = Real 0.0\nEnd")
        assert 'Jfix = Real 0.0' in sif
    open(os.path.join(d, 'case.sif'), 'w').write(sif)
    open(os.path.join(d, 'ELMERSOLVER_STARTINFO'), 'w').write('case.sif\n')
    json.dump(dict(name=name, tau=tau, poles=poles, a=a, band=band, turns=turns, amps=amps, gap=gap, w=w, t=t, rho=rho, f=f, v=v, margin=margin, down=down, full=full, jfix_bc=jfix_bc, cells=ne, bodies=count, nx=len(xs), ny=len(ys), nz=len(zs), hx=hx, hy=hy, hz=hz), open(os.path.join(d, 'case.json'), 'w'), indent=1)
    return d


def run(d, timeout=7200):
    if os.path.exists(os.path.join(d, 'result.json')):
        return json.load(open(os.path.join(d, 'result.json')))
    env = dict(os.environ, ELMER_HOME=ELMER, PATH=os.path.join(ELMER, 'bin') + os.pathsep + os.path.join(ELMER, 'lib') + os.pathsep + os.environ['PATH'], OMP_NUM_THREADS=os.environ.get('OMP_NUM_THREADS', '4'))
    t0 = time.time()
    with open(os.path.join(d, 'solver.log'), 'w') as f:
        try:
            subprocess.run([os.path.join(ELMER, 'bin', 'ElmerSolver.exe')], cwd=d, env=env, stdout=f, stderr=subprocess.STDOUT, timeout=timeout)
        except subprocess.TimeoutExpired:
            f.write('\nSTOPPED after %d s\n' % timeout)
    res = read(d); res['seconds'] = time.time() - t0
    if res.get('ok'):
        json.dump(res, open(os.path.join(d, 'result.json'), 'w'), indent=1)
    return res


def read(d):
    """the scalars of a finished case; the mesh is half of the rig, so the push and the heat are doubled"""
    p = os.path.join(d, 'scalars.dat'); names = os.path.join(d, 'scalars.dat.names')
    log = open(os.path.join(d, 'solver.log'), errors='replace').read() if os.path.exists(os.path.join(d, 'solver.log')) else ''
    out = dict(ok=False, case=json.load(open(os.path.join(d, 'case.json'))))
    if not os.path.exists(p):
        out['why'] = log[-600:]; return out
    vals = [float(x) for x in open(p).read().split()]
    lab = [ln.split(':', 1)[1].strip() for ln in open(names).read().split('\n') if ln.strip() and ln.strip()[0].isdigit()]
    sc = dict(zip(lab, vals)); out['scalars'] = sc; out['ok'] = True
    k = 1 if out['case'].get('full') else 2
    out['thrust_N'] = k * sc.get('component 1: res: magnetic force 1', float('nan')); out['thrust_jxb_N'] = k * sc.get('body int: jxb re 1 mask in strip', float('nan'))
    out['heat_W'] = k * sc.get('body int: joule heating mask in strip', float('nan')); out['lift_N'] = k * sc.get('component 1: res: magnetic force 3', float('nan'))
    its = [ln for ln in log.split('\n') if ln.strip().startswith(('gcrz:', 'bicgstabl:')) or 'gcrz' in ln[:12]]
    out['last_residual_line'] = its[-1].strip() if its else ''
    out['converged'] = 'ALL DONE' in log
    return out


def one(kw):
    d = build(**kw)
    r = run(d, kw.pop('_timeout', 14400) if '_timeout' in kw else 14400)
    return kw, r


def many(cases, at_once=3):
    from multiprocessing.pool import ThreadPool
    with ThreadPool(at_once) as p:
        return p.map(one, cases)


MESH = dict(medium=dict(hx=0.025, hy=0.012, hz=0.0075), fine=dict(hx=0.0167, hy=0.01, hz=0.005), coarse=dict(hx=0.05, hy=0.02, hz=0.01))


def part_rest(mesh='medium', freqs=(3.0, 15.0, 30.0), at_once=3):
    cases = [dict(name='rest_%s_%gHz' % (mesh, f), f=f, margin=0.7, **MESH[mesh]) for f in freqs]
    for kw, r in many(cases, at_once):
        print('%-22s %7d cells | thrust %8.3f N (J x B: %8.3f) | heat %8.1f W | lift %8.2f N | %6.0f s | %s | %s' % (kw['name'], r['case']['cells'], r.get('thrust_N', float('nan')), r.get('thrust_jxb_N', float('nan')), r.get('heat_W', float('nan')), r.get('lift_N', float('nan')), r.get('seconds', 0), 'done' if r.get('converged') else 'NOT DONE', r.get('last_residual_line', '')[:60]), flush=True)


if __name__ == '__main__':
    a = sys.argv[1:]
    if a and a[0] == 'TEST':
        d = build('test', hx=0.0834, hy=0.03, hz=0.015, margin=0.5, f=15.0, tol=1e-6)
        import shutil
        [os.remove(os.path.join(d, q)) for q in ('result.json', 'scalars.dat') if os.path.exists(os.path.join(d, q))]
        print(json.load(open(os.path.join(d, 'case.json'))))
        r = run(d, 1800); print(json.dumps(r, indent=1)[:3000])
    elif a and a[0] == 'REST':
        part_rest(a[1] if len(a) > 1 else 'medium', tuple(float(q) for q in a[2:]) or (3.0, 15.0, 30.0))
