#!/bin/sh
# Re-run every script and save its output under results/.
# Usage: ./reproduce.sh /path/to/SPHINCS-Parameters [python]
# The sampling scripts use fixed seeds and two worker processes each, so their output is
# reproducible; independent scripts are run side by side.
set -u
REPO=${1:?usage: ./reproduce.sh /path/to/SPHINCS-Parameters [python]}
PY=${2:-python3}
cd "$(dirname "$0")"
export SPHINCS_PARAMETERS="$REPO"
mkdir -p results

run() {  # run <output name> <script> [args...]
    out=results/$1.txt; shift
    if "$PY" "$@" >"$out" 2>&1; then echo "ok    $out"; else echo "FAIL  $out"; fi
}

# exact counter against brute force; offset schedules (Section 4)
run ring_selftest ring.py &
run mult mult.py &

# coverage count against sampling (Sections 4 and 5.4)
run val5 val5.py &
run val6 val6.py &

# figures quoted in Section 6
run final_nums final_nums.py &

# joint searches (Section 6).  The ring curves do not depend on the budget, so the 2x and 8x
# runs reuse the cache written by the 1x run.
(
    run ring_opt_1x ring_opt.py "$REPO" 1.0
    REUSE=1 run ring_opt_2x ring_opt.py "$REPO" 2.0 &
    REUSE=1 run ring_opt_8x ring_opt.py "$REPO" 8.0 &
    wait
) &
for f in 1 2 8; do
    run shrincs_search2_${f}x shrincs_search2.py "$REPO" $f.0 &
done
run shrincs_search_1x shrincs_search.py "$REPO" 1.0 &
run shrincs_search_2x shrincs_search.py "$REPO" 2.0 &
wait

# development checks: cost-model cross-checks, earlier variants (a chain per edge, other
# offset schedules), truncation checks, depth codes, steered sampling
run validate validate.py &
run check check.py &
run compare_bgs compare.py bgs 0 &
run ring_exact ring_exact.py &
run envelope envelope.py &
run chk_win chk_win.py &
run chk_win2 chk_win2.py &
run chk_win3 chk_win3.py &
run codes codes.py &
run val2 val2.py &
run val3 val3.py &
run val4 val4.py &
run ring_mc ring_mc.py &
run ring_is ring_is.py &
run conv conv.py &
run val_exact val_exact.py &
wait
