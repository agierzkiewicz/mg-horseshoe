#!/usr/bin/env python3
"""
make_initial_guess.py --- initial guesses xa.txt, ua.txt for shoot_loops (NON-RIGOROUS preparation step).

xa is the point of the unstable manifold W^u(p_*) of the fixed point p_* of the Poincare map P on the section
S* = {3x(0) - x(-tau) = 1.8} (original equation, tau = 2) at the arc parameter sigma = 0.809, and ua = dW/dsigma there
(central difference, step 1e-4). The manifold is read from wu965.npz: W[k] are the segments x on [-2, 0]
(401 samples, Heun scheme with h = 0.005), sg[k] their parameter sigma along W^u (increasing).
W(sigma) is the linear interpolation between neighbouring samples.

Both vectors are written in the (p,n)-representation of capdDDEs for the rescaled equation y(s) = x(2s) (delay 1):
index 0 is y(0) = x(0); for j = 1..p the block of n+1 numbers is the Taylor jet of y at s = -j/p,
y^{[k]} = 2^k x^{[k]} (Taylor coefficients x^{[k]} = x^{(k)}/k!, obtained by a least-squares polynomial of degree 7
fitted to the samples with |t - t_j| < 0.12).

This is a self-contained version of the original script mkX.py (which used a helper from a temporary directory).
Usage: python3 make_initial_guess.py [path/to/wu965.npz] [sigma]
Copyright (C) 2026 Anna Gierzkiewicz. Licensed under the GNU GPL v3 (see LICENSE).
"""
import sys, numpy as np
fn = sys.argv[1] if len(sys.argv) > 1 else 'wu965.npz'
x0 = float(sys.argv[2]) if len(sys.argv) > 2 else 0.809
p, n, ds, tau = 128, 4, 1e-4, 2.0
D = np.load(fn); W, sg = D['W'], D['sg']; d = W.shape[1] - 1

def Wof(s):
    k = np.searchsorted(sg, s); a = (s - sg[k-1]) / (sg[k] - sg[k-1])
    return (1 - a) * W[k-1] + a * W[k]

tg = np.linspace(-tau, 0.0, d + 1)
segs = {'xa': Wof(x0), 'ua': (Wof(x0 + ds) - Wof(x0 - ds)) / (2 * ds)}
for name, v in segs.items():
    out = [v[-1]]
    for j in range(1, p + 1):
        t0 = -j * tau / p; m = np.abs(tg - t0) < 0.12
        c = np.polyfit(tg[m] - t0, v[m], 7)[::-1]
        out += [c[k] * tau**k for k in range(n + 1)]
    out = np.array(out)
    with open(f'{name}.txt', 'w') as fh:
        fh.write(f'{len(out)}\n' + '\n'.join('%.17g' % a for a in out) + '\n')
    print(name, len(out), out[:3])
