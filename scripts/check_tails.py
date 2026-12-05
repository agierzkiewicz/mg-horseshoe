#!/usr/bin/env python3
"""
Condition (CC1) of Lemma 26 in [Szczelina, Zgliczynski, FoCM 24 (2024)] for WHOLE sets:
the tail of the image of every piece and of both edges (not only of the pieces whose image meets
the slab of the target) lies strictly inside the tail Xi of the target box.

Reads img_*.txt (written by phat_image) and state_graph.npz in the current directory.
Usage:  python3 check_tails.py [--pieces 50]
Copyright (C) 2026 Anna Gierzkiewicz. Licensed under the GNU GPL v3 (see LICENSE).
"""
import sys
import numpy as np

p, nn = 128, 4; M = 1 + p * (nn + 1)
pieces = int(sys.argv[sys.argv.index('--pieces') + 1]) if '--pieces' in sys.argv else 50
XI = np.load('state_graph.npz', allow_pickle=True)['XI'].item()
A = [f'A{j}' for j in range(1, 7)]; B = [f'B{j}' for j in range(1, 8)]
SUCC = {'X': ['A1', 'B1']}
for L in (A, B):
    for i in range(len(L)): SUCC[L[i]] = [L[i + 1]] if i + 1 < len(L) else ['X']
worst = 0; ok = True
for src, dsts in SUCC.items():
    for dst in dsts:
        m = 0
        for tag in [f'piece_{i}' for i in range(pieces)] + ['left', 'right']:
            d = np.loadtxt(f'img_{src}_{tag}__{dst}.txt', skiprows=1)
            xi = d[M:M + p]; m = max(m, (np.maximum(abs(xi[:, 0]), abs(xi[:, 1])) / XI[dst]).max())
        print(f'{src} -> {dst}: max |tail of image| / Xi_target = {m:.4f}'); worst = max(worst, m); ok &= m < 1
print(f'(CC1) for whole sets: {"OK" if ok else "NOT SATISFIED"}, worst ratio {worst:.4f}')
sys.exit(0 if ok else 2)
