#!/usr/bin/env python3
"""
Driver of the computer-assisted proof: checks the 15 covering relations of the graph

    X => A1 => A2 => ... => A6 => X      (loop A, 7 steps of P-hat)
    X => B1 => B2 => ... => B7 => X      (loop B, 8 steps of P-hat)

for the Mackey-Glass equation (beta = 2, gamma = 1, tau = 2, n = 9.65).

All rigorous computations are done by the C++ program ./phat_image (src/phat_image.cpp);
this script only runs it in parallel and COMPARES the interval enclosures it writes:

  for every edge SRC => DST (assumptions of Lemma 26 in Szczelina, Zgliczynski, FoCM 24 (2024), u = 1):
   (CC3) pieces of SRC whose image meets the slab |z1| <= w_DST have the stable part of the image
         strictly inside the stable radii of DST: |z_j| < r_DST,j for j >= 2;
         (pieces whose image lies outside the slab cannot meet the entry set of DST);
   (CC1) the tail of the image of those pieces lies strictly inside the tail Xi_DST
         (for ALL pieces and edges this is checked by check_tails.py);
   (CC2) the images of the edges z1 = -w and z1 = +w lie on opposite sides of the slab |z1| <= w_DST;
   and P-hat is well defined (first transversal upward crossing after time 5) on every piece and edge
   (files chk_*.txt written by phat_image start with "OK");
  plus the disjointness of A1 and B1.

Modes:
  default   : iterate the stable radii r and tails Xi until they are self-consistent
              (r := grow * hull of images), then verify;
  --cont    : as above, starting from state_graph.npz;
  --verify  : no iteration, take r and Xi from state_graph.npz and verify (this is the proof run).

Requires in the current directory: ./phat_image, the files coords_B.bin written by ./prepare_coords and
xbar_B, C2_B, s_B, c_B for all boxes B (data/boxes.tar.xz.part*); with --verify/--cont also state_graph.npz (data/sizes/).
Usage:  OPENBLAS_NUM_THREADS=1 python3 -u verify_graph.py --pieces 50 --jobs 32 --verify
Copyright (C) 2026 Anna Gierzkiewicz. Licensed under the GNU GPL v3 (see LICENSE).
"""
import argparse, os, subprocess, sys, json
import numpy as np
from concurrent.futures import ThreadPoolExecutor

ap = argparse.ArgumentParser()
ap.add_argument('--p', type=int, default=128)
ap.add_argument('--n', type=int, default=4)
ap.add_argument('--wX', type=float, default=2.6e-5, help='half-width of X in the unstable direction')
ap.add_argument('--w1', type=float, default=1.0e-5, help='half-width of A1 and B1')
ap.add_argument('--R', type=float, default=2e-7, help='initial stable radius (first iteration only)')
ap.add_argument('--fac', type=str, default='1,1,0.1,3e-3,1e-4', help='initial radii by jet order (first iteration only)')
ap.add_argument('--Xi0', type=float, default=110.0, help='initial tail bound (first iteration only)')
ap.add_argument('--pieces', type=int, default=50)
ap.add_argument('--iters', type=int, default=10)
ap.add_argument('--grow', type=float, default=1.1)
ap.add_argument('--jobs', type=int, default=os.cpu_count())
ap.add_argument('--bin', type=str, default='./phat_image')
ap.add_argument('--cont', action='store_true')
ap.add_argument('--verify', action='store_true')
ap.add_argument('--check-only', action='store_true',
                help='do not run phat_image; check the img_*/chk_* files already present (implies --verify)')
a = ap.parse_args()
if a.check_only: a.verify = True

p, n = a.p, a.n; M = 1 + p * (n + 1); fac = [float(x) for x in a.fac.split(',')]
A = [f'A{j}' for j in range(1, 7)]; B = [f'B{j}' for j in range(1, 8)]
BOXES = ['X'] + A + B
SUCC = {'X': ['A1', 'B1']}
for L in (A, B):
    for i in range(len(L)): SUCC[L[i]] = [L[i + 1]] if i + 1 < len(L) else ['X']
PRED = {b: [s for s in BOXES if b in SUCC[s]] for b in BOXES}

# Half-widths in the unstable direction: w_{k+1} = lambda_k w_k / c with a common margin c per loop.
# lambda_k are the (non-rigorous) stretching factors along the loops; they only DEFINE the sets.
LAM = {'A': [5.062, 3.606, 3.935, 4.107, 4.055, 3.671], 'B': [5.062, 3.606, 3.939, 4.126, 4.138, 4.061, 3.672]}
w = {'X': a.wX}
for L, names in (('A', A), ('B', B)):
    lam = LAM[L]; tot = np.prod(lam) * a.w1 / a.wX; c = tot ** (1 / len(lam))
    w[names[0]] = a.w1
    for i in range(1, len(names)): w[names[i]] = lam[i - 1] * w[names[i - 1]] / c
    print(f'loop {L}: margin per step c = {c:.3f}')

ordk = np.array([0] + [q for j in range(p) for q in range(n + 1)])
def column_orders(b):
    C = np.loadtxt(f'C2_{b}.txt', skiprows=1)
    return np.array([0, 0] + [ordk[int(np.argmax(np.abs(C[:, j])))] for j in range(2, M)])

def write_inputs(b, r, xi):
    open(f'w_{b}.txt', 'w').write(f'1\n{w[b]:.17g}\n')
    open(f'r_{b}.txt', 'w').write(f'{M}\n' + '\n'.join('%.17g' % v for v in r) + '\n')
    open(f'Xi_{b}.txt', 'w').write(f'{p}\n' + '\n'.join('%.17g' % v for v in xi) + '\n')

def fname(src, tag, dst): return f'img_{src}_{tag}__{dst}.txt'
def run(job):
    src, mode, i = job
    tag = f'piece_{i}' if mode == 'piece' else mode
    if a.check_only:
        out = {}
        for d in SUCC[src]:
            f = fname(src, tag, d)
            if not os.path.exists(f): return job, None, f'missing file {f}'
            dat = np.loadtxt(f, skiprows=1); out[d] = (dat[:M], dat[M:M + p])
        return job, out, None
    for d in SUCC[src]:
        for f in (fname(src, tag, d), f'chk_{src}_{tag}__{d}.txt'):
            if os.path.exists(f): os.remove(f)
    args = [a.bin, src, mode] + ([str(i), str(a.pieces)] if mode == 'piece' else []) + ['--'] + SUCC[src]
    res = subprocess.run(args, capture_output=True, text=True)
    out = {}
    for d in SUCC[src]:
        f = fname(src, tag, d)
        if not os.path.exists(f): return job, None, res.stderr[-600:]
        dat = np.loadtxt(f, skiprows=1); out[d] = (dat[:M], dat[M:M + p])
    return job, out, None

def run_all(jobs):
    out = {}
    with ThreadPoolExecutor(a.jobs) as ex:
        for job, img, err in ex.map(run, jobs):
            if img is None: print('ERROR in', job, ':', err); sys.exit(1)
            out[job] = img
    return out

def slab_hull(res, src, dst):
    """hull (abs) of the stable part and the tail over the pieces of src whose image meets the u-slab of dst"""
    S = np.zeros(M); T = np.zeros(p); hit = 0
    for i in range(a.pieces):
        im, xi = res[(src, 'piece', i)][dst]
        if im[1, 1] < -w[dst] or im[1, 0] > w[dst]: continue
        hit += 1
        S = np.maximum(S, np.maximum(np.abs(im[:, 0]), np.abs(im[:, 1])))
        T = np.maximum(T, np.maximum(np.abs(xi[:, 0]), np.abs(xi[:, 1])))
    return S, T, hit

if not a.check_only:
    missing = [b for b in BOXES if not os.path.exists(f'coords_{b}.bin')]
    if missing:
        print('missing coords_*.bin for', missing, '-- run ./prepare_coords first'); sys.exit(1)
if a.cont or a.verify:
    St = np.load('state_graph.npz', allow_pickle=True); R = St['R'].item(); XI = St['XI'].item()
else:
    R, XI = {}, {}
    for b in BOXES:
        o = column_orders(b); r = np.array([a.R * fac[q] for q in o]); r[0] = r[1] = 0.0
        R[b] = r; XI[b] = np.full(p, a.Xi0)
print('w =', {b: f'{w[b]:.2e}' for b in BOXES}, flush=True)

for it in range(0 if a.verify else a.iters):
    for b in BOXES: write_inputs(b, R[b], XI[b])
    res = run_all([(b, 'piece', i) for b in BOXES for i in range(a.pieces)])
    ok = True; newR = {}; newXI = {}
    for dst in BOXES:
        Sm = np.zeros(M); Tm = np.zeros(p)
        for src in PRED[dst]:
            S, T, hit = slab_hull(res, src, dst); Sm = np.maximum(Sm, S); Tm = np.maximum(Tm, T)
            rs = (S[2:] / R[dst][2:]).max(); rx = (T / XI[dst]).max()
            print(f'it{it} {src}->{dst}: pieces in slab {hit}, stable part {rs:.3f}, tail {rx:.3f}', flush=True)
            ok &= rs < 1 and rx < 1
        newR[dst] = a.grow * Sm; newR[dst][0] = newR[dst][1] = 0.0; newXI[dst] = a.grow * Tm
    np.savez('state_graph.npz', R=R, XI=XI, w=w)
    if ok: print('Sizes self-consistent in iteration', it, flush=True); break
    R, XI = newR, newXI

# ----------------------------------------------------------------------------- verification
if not a.check_only:
    for b in BOXES: write_inputs(b, R[b], XI[b])
res = run_all([(b, 'piece', i) for b in BOXES for i in range(a.pieces)] + [(b, m, 0) for b in BOXES for m in ('left', 'right')])
allok = True; report = {}
for src in BOXES:
    for dst in SUCC[src]:
        S, T, hit = slab_hull(res, src, dst)
        stab = bool(np.all(S[2:] < R[dst][2:])); tail = bool(np.all(T < XI[dst]))
        Lm = res[(src, 'left', 0)][dst][0]; Rm = res[(src, 'right', 0)][dst][0]
        edge = bool((Lm[1, 1] < -w[dst] and Rm[1, 0] > w[dst]) or (Lm[1, 0] > w[dst] and Rm[1, 1] < -w[dst]))
        inslab = [i for i in range(a.pieces) if not (res[(src, 'piece', i)][dst][0][1, 1] < -w[dst] or res[(src, 'piece', i)][dst][0][1, 0] > w[dst])]
        print(f'{src} => {dst}: stable {stab}, tail {tail}, edges {edge}   '
              f'(left u in [{Lm[1,0]:.3e},{Lm[1,1]:.3e}], right u in [{Rm[1,0]:.3e},{Rm[1,1]:.3e}], w={w[dst]:.3e}, '
              f'pieces in slab {hit}: {inslab[0] if inslab else "-"}..{inslab[-1] if inslab else "-"})', flush=True)
        report[f'{src}->{dst}'] = dict(stable=stab, tail=tail, edges=edge, pieces_in_slab=inslab,
                                       stable_ratio=float((S[2:] / R[dst][2:]).max()), tail_ratio=float((T / XI[dst]).max()),
                                       left_u=[float(Lm[1, 0]), float(Lm[1, 1])], right_u=[float(Rm[1, 0]), float(Rm[1, 1])], w_dst=w[dst])
        allok &= stab and tail and edge
# rigorous checks that P-hat is well defined (first upward crossing after (n+1)tau, transversal) on every piece and edge
bad = []
for src in BOXES:
    tags = [f'piece_{i}' for i in range(a.pieces)] + ['left', 'right']
    for dst in SUCC[src]:
        for tg in tags:
            f = f'chk_{src}_{tg}__{dst}.txt'
            line = open(f).read().strip() if os.path.exists(f) else 'MISSING'
            if not line.startswith('OK'): bad.append((src, tg, dst, line))
print(f'section crossings (P-hat well defined, transversal crossing): {"OK" if not bad else "ERRORS: " + str(len(bad))}', flush=True)
for b in bad[:10]: print('   ', b)
allok &= not bad
if a.check_only:
    f = 'disjoint_A1_B1.txt'
    line = open(f).read().strip() if os.path.exists(f) else 'MISSING'
    print('disjointness of A1 and B1 (from file):', line, flush=True); djok = line.startswith('DISJOINT')
else:
    dj = subprocess.run([a.bin, 'A1', 'disjoint', '--', 'B1'], capture_output=True, text=True)
    print('disjointness of A1 and B1:', dj.stderr.strip().split('\n')[-1], flush=True); djok = dj.returncode == 0
allok &= djok
report['sections_ok'] = not bad; report['A1_B1_disjoint'] = djok; report['all_ok'] = bool(allok)
json.dump(report, open('verify_graph.json', 'w'), indent=1)
print('ALL COVERING RELATIONS IN THE GRAPH VERIFIED' if allok else 'Not all conditions satisfied -- see above.')
sys.exit(0 if allok else 2)
