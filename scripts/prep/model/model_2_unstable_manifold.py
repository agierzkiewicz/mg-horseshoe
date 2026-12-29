#!/usr/bin/env python3
"""model_2_unstable_manifold.py --- NON-RIGOROUS: the fixed point p_* of P on S* (Newton, T = 5.2658, multipliers
-2.04, 0.024 +- 0.187i) and its one-dimensional unstable manifold W^u(p_*), parametrised by sigma with
P(W(sigma)) = W(lambda sigma) (fundamental domain of 300 points on each side, 28 iterates of P).
Input: att965.npz. Output: fix965S.npz (phi, u, lam, J), wu965.npz (W: segments, sg: sigma, increasing), wu965.png.
Original script: hs2.py. Copyright (C) 2026 Anna Gierzkiewicz. GNU GPL v3."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from model_common import flowS, d
At = np.load('att965.npz'); A = At['A']; m = At['m']; Vt = At['Vt']
def newtonS(phi, K, it=10):
    for _ in range(it):
        F_, T_ = flowS(phi[None], K); r = F_[0] - phi; e = np.abs(r).max()
        if e < 1e-11: break
        Fb, _ = flowS(np.vstack([phi] + [phi + 1e-7 * v for v in np.eye(d + 1)]), K); J = (Fb[1:] - Fb[0]).T / 1e-7
        phi = phi + np.linalg.lstsq(J - np.eye(d + 1), -r, rcond=None)[0]
    Fb, _ = flowS(np.vstack([phi] + [phi + 1e-7 * v for v in np.eye(d + 1)]), K); J = (Fb[1:] - Fb[0]).T / 1e-7
    return phi, T_[0], J, e
Pa, _ = flowS(A[:400], 1); e = np.abs(Pa - A[:400]).max(1); k = int(np.nanargmin(e))   # closest return
phi, T, J, err = newtonS(A[k], 1); w, V = np.linalg.eig(J); o = np.argsort(-abs(w)); w = w[o]; V = V[:, o]
lam = np.real(w[0]); u = np.real(V[:, 0]); u /= np.linalg.norm(u)
print('fixed point on S*: T', T, 'err', err, 'multipliers', np.round(w[:3], 4))
np.savez('fix965S.npz', phi=phi, u=u, lam=lam, J=J)
s0 = 1e-6; ns = 300
S = s0 * np.geomspace(1, abs(lam), ns, endpoint=False)
P = np.vstack([phi + s * u for s in S] + [phi - s * u for s in S]); sig = np.concatenate([S, -S])
allP = [P]; allsig = [sig]
for k in range(28):
    P, _ = flowS(P, 1); sig = sig * lam; allP.append(P); allsig.append(sig)
W = np.vstack(allP); sg = np.concatenate(allsig); ok = np.isfinite(W[:, 0]); W = W[ok]; sg = sg[ok]
o = np.argsort(sg); W = W[o]; sg = sg[o]
np.savez('wu965.npz', W=W, sg=sg)
pr = (W - m) @ Vt[:3].T; A3 = (A - m) @ Vt[:3].T
fig, ax = plt.subplots(1, 2, figsize=(11, 4.3))
ax[0].plot(A3[:, 0], A3[:, 1], '.', color='0.8', ms=1)
sc = ax[0].scatter(pr[:, 0], pr[:, 1], c=np.sign(sg) * np.log10(np.abs(sg) / 1e-7), s=2, cmap='coolwarm'); plt.colorbar(sc, ax=ax[0])
ax[0].set_title('W^u (colour: sign log10|sigma|) on the attractor')
ax[1].plot(np.sign(sg) * np.log10(np.abs(sg)), pr[:, 0], '.', ms=1); ax[1].set_xlabel('sign log10|sigma|'); ax[1].set_ylabel('p')
plt.tight_layout(); plt.savefig('wu965.png', dpi=120)
