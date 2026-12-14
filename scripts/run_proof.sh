#!/usr/bin/env bash
# Runs the whole computer-assisted proof in a fresh working directory.
#   usage: scripts/run_proof.sh [WORKDIR] [JOBS]
# Time: about 15 minutes on 32 threads (about 8 s per run of phat_image with one target on one core).
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
WORK="${1:-run}"; JOBS="${2:-$(nproc)}"
make -C "$REPO" all
mkdir -p "$WORK"; cd "$WORK"
echo "== unpacking data";  cat "$REPO"/data/boxes.tar.xz.part* | tar xJf -
cp "$REPO"/data/sizes/* .
cp "$REPO/bin/prepare_coords" "$REPO/bin/phat_image" "$REPO/bin/disjoint" "$REPO/bin/human_check" "$REPO/bin/human_check_matrix" "$REPO/bin/check_positivity" .
echo "== checking data integrity"; sha256sum -c --quiet "$REPO/data/SHA256SUMS"
echo "== coordinates of the boxes with rigorous inverses (once, about 1 min)"
./prepare_coords
echo "== all functions in the boxes are positive (the equation is considered on nonnegative functions)"
./check_positivity | tee positivity_log.txt
echo "== covering relations (15 edges x 52 pieces/edges), sections, disjointness of A1, B1 and of the return domains in X"
OPENBLAS_NUM_THREADS=1 python3 -u "$REPO/scripts/verify_graph.py" --pieces 50 --jobs "$JOBS" --verify | tee verify_log.txt
echo "== (CC1) for all pieces and edges"
python3 "$REPO/scripts/check_tails.py" | tee check_tails_log.txt
echo "== pairwise disjointness of all boxes"
./disjoint | tee disjoint_all.txt
