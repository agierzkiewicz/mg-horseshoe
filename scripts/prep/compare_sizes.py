#!/usr/bin/env python3
"""compare_sizes.py --- compares the sizes w_B, r_B, Xi_B found by the iteration of verify_graph.py (current directory)
with the reference sizes of the proof (directory given as the argument, default data/sizes of the repository).
The sizes are 1.1 x the hulls of rigorous enclosures, so small differences are expected when the enclosures are
computed by a different version of the code; the proof uses exactly the reference sizes.
Copyright (C) 2026 Anna Gierzkiewicz. Licensed under the GNU GPL v3 (see LICENSE)."""
import sys, os, numpy as np
ref = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), '..', '..', 'data', 'sizes')
BOXES = ['X'] + [f'A{j}' for j in range(1, 7)] + [f'B{j}' for j in range(1, 8)]
def lv(f):
    t = open(f).read().split(); return np.array([float(x) for x in t[1:1 + int(t[0])]])
for k in ('w', 'r', 'Xi'):
    worst = 0.0
    for b in BOXES:
        new, old = lv(f'{k}_{b}.txt'), lv(os.path.join(ref, f'{k}_{b}.txt')); nz = old != 0
        e = np.abs(new[nz] / old[nz] - 1).max() if nz.any() else float(np.abs(new).max()); worst = max(worst, e)
    print(f'{k}: largest relative difference to the reference sizes {worst:.2e}')
