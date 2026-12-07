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
    if "$PY" "$@" >"$out" 2>&1; then
        echo "ok    $out"
    else
        echo "FAIL  $out"
        return 1
    fi
}

pids=
status=0
start() {
    run "$@" &
    pids="$pids $!"
}

wait_for_runs() {
    for pid in $pids; do
        wait "$pid" || status=1
    done
    pids=
}

# exact counter against brute force; offset schedules (Section 4)
start ring_selftest ring.py
start mult mult.py

# coverage count against sampling (Sections 4 and 5.4)
start val5 val5.py
start val6 val6.py

# figures quoted in Section 6
start final_nums final_nums.py

# joint searches (Section 6).  The ring curves do not depend on the budget, so the 2x and 8x
# runs reuse the cache written by the 1x run.
run ring_opt_1x ring_opt.py "$REPO" 1.0 &
cache_pid=$!
for f in 1 2 8; do
    start shrincs_search2_${f}x shrincs_search2.py "$REPO" $f.0
done
start shrincs_search_1x shrincs_search.py "$REPO" 1.0
start shrincs_search_2x shrincs_search.py "$REPO" 2.0
if wait "$cache_pid"; then
    REUSE=1 start ring_opt_2x ring_opt.py "$REPO" 2.0
    REUSE=1 start ring_opt_8x ring_opt.py "$REPO" 8.0
else
    echo "SKIP  ring_opt_2x and ring_opt_8x (ring_opt_1x failed)"
    status=1
fi
wait_for_runs

# development checks: cost-model cross-checks, earlier variants (a chain per edge, other
# offset schedules), truncation checks, depth codes, steered sampling
start validate validate.py
start check check.py
start compare_bgs compare.py bgs 0
start ring_exact ring_exact.py
start envelope envelope.py
start chk_win chk_win.py
start chk_win2 chk_win2.py
start chk_win3 chk_win3.py
start codes codes.py
start val2 val2.py
start val3 val3.py
start val4 val4.py
start ring_mc ring_mc.py
start ring_is ring_is.py
start conv conv.py
start val_exact val_exact.py
wait_for_runs
exit "$status"
