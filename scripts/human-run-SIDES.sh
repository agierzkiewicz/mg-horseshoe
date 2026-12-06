#!/bin/bash
REPO="$(cd "$(dirname "$0")/.." && pwd)"
WORK="${1:-run}"; JOBS="${2:-$(nproc)}"
SCRIPT_DIR="$REPO/scripts"
mkdir -p "$WORK"; cd "$WORK"
echo "Working in `pwd`..."

grep 'left' $SCRIPT_DIR/human-jobs.txt | xargs -I{} -P $JOBS bash -c " {} && echo '{} done'" | tee HUMAN_verify_log_SIDES_left.txt
grep 'right' $SCRIPT_DIR/human-jobs.txt | xargs -I{} -P $JOBS bash -c " {} && echo '{} done'" | tee HUMAN_verify_log_SIDES_right.txt

egrep "(subset)|(supset)|(unknown)|(FAIL)" HUMAN_verify_log_SIDES_left.txt && echo "PROOF FAILED! Failed test are above!"
egrep "(subset)|(supset)|(unknown)|(FAIL)" HUMAN_verify_log_SIDES_right.txt && echo "PROOF FAILED! Failed test are above!"