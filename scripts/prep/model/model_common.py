"""
model_common.py --- NON-RIGOROUS Python model of the Mackey--Glass equation used to find the sets of the proof.

x'(t) = -x(t) + 2 x(t-2) / (1 + x(t-2)^n), n = 9.65 (original time, tau = 2), integrated with the Heun scheme with
step h = 0.005; a state is the segment x on [-tau, 0], stored as d+1 = 401 samples.
flowS(Phi, K) returns, for every row of Phi, the segment at the K-th upward crossing of the section
S* = {3x(0) - x(-tau) = 1.8} (after time tmin), with linear interpolation of the crossing, and the crossing time.
The map P (first return to S*) has exactly one crossing per cycle on the attractor; P-hat (first crossing after
5 delays, used in the proof) equals P^2 there.
This is a cleaned-up version of the original scripts geo2.py and onsec.py (same scheme and parameters).
Copyright (C) 2026 Anna Gierzkiewicz. Licensed under the GNU GPL v3 (see LICENSE).
"""
import numpy as np
n_exp = 9.65; tau = 2.0; h = 0.005; d = int(round(tau / h))

def g(z): return 2 * z / (1 + z**n_exp)

def flowS(Phi, K, tmin=0.5, tmax=None):
    B = Phi.shape[0]; tmax = tmax or 8.0 * K + 12; M = int(tmax / h)
    X = np.empty((B, M + d + 1)); X[:, :d + 1] = Phi
    cnt = np.zeros(B, int); done = np.zeros(B, bool); out = np.full_like(Phi, np.nan); T = np.full(B, np.nan)
    sp = 3 * X[:, d] - X[:, 0] - 1.8
    for i in range(d, M + d):
        k1 = g(X[:, i - d]) - X[:, i]; xp = X[:, i] + h * k1; k2 = g(X[:, i - d + 1]) - xp
        X[:, i + 1] = X[:, i] + 0.5 * h * (k1 + k2)
        sn = 3 * X[:, i + 1] - X[:, i + 1 - d] - 1.8
        if (i + 1 - d) * h > tmin:
            for b in np.where((~done) & (sp < 0) & (sn >= 0))[0]:
                cnt[b] += 1
                if cnt[b] == K:
                    t_ = sp[b] / (sp[b] - sn[b]); j = np.arange(d + 1)
                    out[b] = (1 - t_) * X[b, i - d + j] + t_ * X[b, i - d + j + 1]; T[b] = (i - d + t_) * h; done[b] = True
            if done.all(): break
        sp = sn
    return out, T

def load_wu(fn='wu965.npz'):
    """unstable manifold W^u(p_*) on S*: segments W[k] with arc parameter sg[k] (increasing), W(sigma) by linear interpolation"""
    D = np.load(fn); W, sg = D['W'], D['sg']
    def Wof(s):
        s = np.atleast_1d(s); k = np.searchsorted(sg, s); a = ((s - sg[k - 1]) / (sg[k] - sg[k - 1]))[:, None]
        return (1 - a) * W[k - 1] + a * W[k]
    return W, sg, Wof
