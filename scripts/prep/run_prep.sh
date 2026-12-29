#!/usr/bin/env bash
# run_prep.sh --- reproduces the NON-RIGOROUS preparation of the 14 sets (data/boxes.tar.xz and data/sizes/)
# in a fresh working directory, and compares the result with the data of the proof.
#   usage: scripts/prep/run_prep.sh [WORKDIR] [JOBS] [--model] [--no-sizes] [--prep-bin DIR] [--regen-guess]
#   --model : recompute the Python model of the attractor (attractor, unstable manifold, 1D map) instead of
#             unpacking the saved model data data/model.tar.xz.part* (the recomputed model agrees with the saved
#             one only up to about 1e-8, so the sets then agree with data/ only approximately);
#   --no-sizes: stop after step 5 (no rigorous computations);
#   --prep-bin DIR: take prep_shoot_loops, prep_jacobians, prep_jacobians_opt from DIR (e.g. the static reference
#             binaries of the Zenodo record) instead of building them. The Newton shooting of step 3 is sensitive to
#             the last bits of the floating-point arithmetic (compiler, libm): a different build may converge to
#             other branches of the loops. The reference binaries reproduce data/ bit-exactly;
#   --regen-guess: use the initial guesses xa.txt, ua.txt computed by make_initial_guess.py on this machine instead of
#             the reference ones (data/prep/). The least-squares fit of the jets is ill-conditioned: other versions of
#             NumPy/LAPACK give differences up to ~1e-7 in the high-order coefficients, enough to send the shooting
#             to other loops.
# Steps (see README, "Preparation of the sets"):
#   1. Python model: attractor on S*, fixed point p_* and W^u(p_*), 1D map        (scripts/prep/model/)
#   2. initial guesses xa, ua at sigma = 0.809 and the two loops in the model      (make_initial_guess.py, find_loops.py)
#   3. Newton shooting of the two loops in the (p,n)-representation               (src/prep/shoot_loops.cpp)
#   4. monodromies along the loops, time-optimal sections                          (src/prep/jacobians.cpp, sections.py)
#   5. derivatives for the optimal sections, coordinate matrices, data files       (src/prep/jacobians_opt.cpp, coords.py, export_boxes.py)
#   6. sizes w, r, Xi: iteration with rigorous enclosures, then the verification  (src/prepare_coords.cpp, scripts/verify_graph.py)
# Time: steps 1-5 take a few minutes; step 6 runs phat_image about 3 x 700 + 780 times (about 8 s each), i.e. about
# 15 minutes on 32 threads.
# Copyright (C) 2026 Anna Gierzkiewicz. Licensed under the GNU GPL v3 (see LICENSE).
set -euo pipefail
REPO="$(cd "$(dirname "$0")/../.." && pwd)"; P="$REPO/scripts/prep"
MODEL=0; SIZES=1; REGEN=0; PREPBIN=""; ARGS=(); NEXT=""
for x in "$@"; do
  if [ "$NEXT" = prepbin ]; then PREPBIN="$(cd "$x" && pwd)"; NEXT=""; continue; fi
  case "$x" in --model) MODEL=1;; --no-sizes) SIZES=0;; --regen-guess) REGEN=1;; --prep-bin) NEXT=prepbin;; *) ARGS+=("$x");; esac
done
WORK="${ARGS[0]:-prep_run}"; JOBS="${ARGS[1]:-$(nproc)}"
if [ $SIZES = 1 ]; then make -C "$REPO" all; fi
if [ -n "$PREPBIN" ]; then PB="$PREPBIN"; else make -C "$REPO" prep; PB="$REPO/bin"; fi
mkdir -p "$WORK/ref"; cd "$WORK"
cat "$REPO"/data/boxes.tar.xz.part* | tar xJf - -C ref        # reference data of the proof, for comparison
export PYTHONPATH="$P/model${PYTHONPATH:+:$PYTHONPATH}" OPENBLAS_NUM_THREADS=1

echo "== 1. Python model of the attractor"
if [ $MODEL = 1 ]; then
  python3 "$P/model/model_1_attractor.py"; python3 "$P/model/model_2_unstable_manifold.py"; python3 "$P/model/model_3_map1d.py"
else
  cat "$REPO"/data/model.tar.xz.part* | tar xJf - && sha256sum -c --quiet "$REPO/data/model.SHA256SUMS"
fi
python3 "$P/model/model_4_horseshoe1d.py"; python3 "$P/model/model_5_short_orbits.py" > short_orbits.txt

echo "== 2. initial guesses at sigma = 0.809 and the two loops in the model"
python3 "$P/make_initial_guess.py" wu965.npz 0.809
if [ $REGEN = 0 ]; then
  python3 - "$REPO/data/prep" <<'PY'
import sys, os, numpy as np
lv = lambda f: np.array([float(x) for x in open(f).read().split()[1:]])
for n in ('xa', 'ua'):
    print(f'{n}: recomputed vs reference (data/prep): max |diff| = {np.abs(lv(n + ".txt") - lv(os.path.join(sys.argv[1], n + ".txt"))).max():.2e}')
PY
  cp "$REPO/data/prep/xa.txt" "$REPO/data/prep/ua.txt" .   # the reference initial guesses (see --regen-guess)
fi
python3 "$P/model/find_loops.py" wu965.npz 0.809

echo "== 3. Newton shooting of the loops (shoot_loops)"
"$PB/prep_shoot_loops" | tee shoot_loops.log

echo "== 4. monodromies along the loops ($JOBS parallel jobs) and time-optimal sections"
printf '%s\n' X_center chain0_{0..6} chain1_{0..7} | xargs -P "$JOBS" -n 1 "$PB/prep_jacobians" > jacobians.log
python3 "$P/sections.py" | tee sections.log

echo "== 5. derivatives for the optimal sections, coordinates, data files"
printf '%s\n' chain0_{0..6} chain1_{0..7} | xargs -P "$JOBS" -n 1 "$PB/prep_jacobians_opt" | grep -v '^req' | tee jacobians_opt.log
python3 "$P/coords.py" | tee coords.log
python3 "$P/export_boxes.py" --compare ref | tee export.log

[ $SIZES = 1 ] || { echo "== stopped after step 5 (--no-sizes)"; exit 0; }
echo "== 6. sizes of the sets: iteration with rigorous enclosures and verification"
cp "$REPO/bin/prepare_coords" "$REPO/bin/phat_image" .
./prepare_coords > prepare_coords.log
python3 -u "$REPO/scripts/verify_graph.py" --pieces 50 --iters 10 --jobs "$JOBS" | tee sizes_log.txt
python3 "$P/compare_sizes.py" "$REPO/data/sizes" | tee compare_sizes.log
echo "== done: the data files (xbar_B, C2_B, s_B, c_B, w_B, r_B, Xi_B) are in $WORK"
