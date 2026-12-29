#!/usr/bin/env python3
"""
find_loops.py --- NON-RIGOROUS: the two return loops to X in the Python model, i.e. the initial guesses
t0 (and the slopes dg0) used in src/prep/shoot_loops.cpp.

X is centred at xa = W(sigma0), sigma0 = 0.809, on the unstable manifold W^u(p_*) (arc parameter sigma, see
model_2_unstable_manifold.py), with the unstable direction ua = dW/dsigma. For m = 7 and m = 8 steps of P-hat (= P^2,
i.e. 14 and 16 crossings of S*) we solve
    g_m(t) = ua . (P-hat^m(W(sigma0 + t)) - xa) / |ua|^2 = 0
(the same function as in shoot_loops.cpp, but in the Python model): the point W(sigma0 + t*) returns to X after m
steps of P-hat, exactly in the direction ua. The two loops start on opposite sides of xa and stretch by g_m'(t*).
Usage: python3 find_loops.py [wu965.npz] [sigma0]
Copyright (C) 2026 Anna Gierzkiewicz. Licensed under the GNU GPL v3 (see LICENSE).
"""
import sys, numpy as np
from model_common import flowS, load_wu
fn = sys.argv[1] if len(sys.argv) > 1 else 'wu965.npz'
s0 = float(sys.argv[2]) if len(sys.argv) > 2 else 0.809
W, sg, Wof = load_wu(fn)
xa = Wof(s0)[0]; ua = (Wof(s0 + 1e-4)[0] - Wof(s0 - 1e-4)[0]) / 2e-4; uu = ua @ ua

def gfun(ts, m):
    Y, _ = flowS(Wof(s0 + np.asarray(ts)), 2 * m)
    return (Y - xa) @ ua / uu

for m in (7, 8):
    # scan for sign changes of g_m near sigma0
    ts = np.linspace(-1.2e-4, 1.2e-4, 49); gs = gfun(ts, m)
    roots = []
    for i in np.where(np.sign(gs[:-1]) != np.sign(gs[1:]))[0]:
        a, b, ga, gb = ts[i], ts[i + 1], gs[i], gs[i + 1]
        for _ in range(40):                                   # secant / regula falsi
            c = b - gb * (b - a) / (gb - ga); gc = gfun([c], m)[0]
            if abs(gc) < 1e-13: break
            if np.sign(gc) == np.sign(ga): a, ga = c, gc
            else: b, gb = c, gc
        dg = (gfun([c + 1e-8], m)[0] - gfun([c - 1e-8], m)[0]) / 2e-8
        roots.append((c, dg))
    for c, dg in roots:
        print(f'm = {m} P-hat steps: t* = sigma - sigma0 = {c:.4e}, slope dg/dt = {dg:.1f}')
