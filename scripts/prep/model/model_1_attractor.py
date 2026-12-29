#!/usr/bin/env python3
"""model_1_attractor.py --- NON-RIGOROUS: points of the attractor on the section S* (40 trajectories x 64 returns)
and their principal directions. Output: att965.npz (A: points, m: mean, Vt: principal directions), att965.png.
Original script: hs1.py (now with a fixed random seed). Copyright (C) 2026 Anna Gierzkiewicz. GNU GPL v3."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from model_common import flowS, d
rng = np.random.default_rng(965)
x0 = np.full((1, d + 1), 0.5); x0, _ = flowS(x0, 40)
B = 40; P = np.repeat(x0, B, 0) + rng.standard_normal((B, 1)) * 1e-3
pts = []; times = []
for k in range(70):
    P, T = flowS(P, 1)
    if k > 5: pts.append(P.copy()); times.append(T.copy())
A = np.vstack(pts); T = np.concatenate(times); A = A[np.isfinite(A[:, 0])]
print('attractor points', len(A), ' return times', np.nanmin(T), np.nanmax(T))
m = A.mean(0); U, S, Vt = np.linalg.svd(A - m, full_matrices=False); print('spreads', np.round(S[:6] / np.sqrt(len(A)), 4))
np.savez('att965.npz', A=A, m=m, Vt=Vt[:10])
p = (A - m) @ Vt[0]; q = (A - m) @ Vt[1]; q2 = (A - m) @ Vt[2]
fig, ax = plt.subplots(1, 2, figsize=(11, 4.3))
ax[0].plot(p, q, '.', ms=1); ax[0].set_xlabel('p'); ax[0].set_ylabel('q1'); ax[0].set_title('attractor on S*, n = 9.65')
ax[1].plot(p, q2, '.', ms=1); ax[1].set_xlabel('p'); ax[1].set_ylabel('q2')
plt.tight_layout(); plt.savefig('att965.png', dpi=120)
