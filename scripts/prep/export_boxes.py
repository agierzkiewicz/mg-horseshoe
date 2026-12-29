#!/usr/bin/env python3
"""
export_boxes.py --- NON-RIGOROUS preparation step: writes the data files that define the 14 sets
(the content of data/boxes.tar.xz):
    xbar_<B>.txt   centre (X_center.txt, chain0_j.txt for A_j, chain1_j.txt for B_j; from shoot_loops),
    C2_<B>.txt     coordinate matrix (from coords.py, coords_hs2.npz),
    s_<B>.txt      section vector (sopt_<B>.txt, from sections.py),
    c_<B>.txt      section value c_B = s_B . xbar_B.
Run in the directory with the outputs of the previous steps; with --compare DIR it also compares the files with
those in DIR (e.g. the unpacked data/boxes.tar.xz).
Copyright (C) 2026 Anna Gierzkiewicz. Licensed under the GNU GPL v3 (see LICENSE).
"""
import argparse, os, numpy as np
ap = argparse.ArgumentParser(); ap.add_argument('--compare', default=None); a = ap.parse_args()
BOXES = ['X'] + [f'A{j}' for j in range(1, 7)] + [f'B{j}' for j in range(1, 8)]
PTS = {'X': 'X_center', **{f'A{j}': f'chain0_{j}' for j in range(1, 7)}, **{f'B{j}': f'chain1_{j}' for j in range(1, 8)}}
def lv(f):
    t = open(f).read().split(); return np.array([float(x) for x in t[1:1 + int(t[0])]])
def wv(f, v): open(f, 'w').write(f'{len(v)}\n' + '\n'.join('%.17g' % x for x in v) + '\n')
C2 = np.load('coords_hs2.npz')
for b in BOXES:
    x = lv(PTS[b] + '.txt'); s = lv(f'sopt_{b}.txt'); C = C2[b]
    wv(f'xbar_{b}.txt', x); wv(f's_{b}.txt', s); wv(f'c_{b}.txt', [s @ x])
    with open(f'C2_{b}.txt', 'w') as fh:
        fh.write(f'{C.shape[0]} {C.shape[1]}\n')
        for row in C: fh.write(' '.join('%.17g' % v for v in row) + '\n')
if a.compare:
    def lm(f):
        with open(f) as fh: r, c = map(int, fh.readline().split()); return np.loadtxt(fh).reshape(r, c)
    worst = {}
    for b in BOXES:
        for k, load in (('xbar', lv), ('s', lv), ('c', lv), ('C2', lm)):
            new, old = load(f'{k}_{b}.txt'), load(os.path.join(a.compare, f'{k}_{b}.txt'))
            e = float(np.abs(new - old).max() / max(np.abs(old).max(), 1e-300)); worst[k] = max(worst.get(k, 0), e)
    print('largest relative difference to', a.compare, ':', {k: f'{v:.1e}' for k, v in worst.items()})
