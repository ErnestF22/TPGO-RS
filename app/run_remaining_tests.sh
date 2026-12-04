#!/usr/bin/env bash
# Remaining C++ tests for the TAC paper, all with 50 starts per instance:
#   0) wait until the n = 6, 7, 8 jobs (n6_only / n7_only / n8_only) have finished
#   1) n = 5: rerun ALPS (lsom) and PRISM (ssom_mm) with 50 starts -> results_n5_rerun50/
#   2) n = 9, 10, 11, 12: all four methods, one background job per n -> results_meeting50_n<N>/
#
# Run from the som repository root:
#   nohup bash app/run_remaining_tests.sh > remaining_tests.out 2>&1 &
# Progress: tail remaining_tests.out

set -u
cd "$(dirname "$0")/.."
REPO="$PWD"
NTESTS=50
DATA="$REPO/matlab/data/ssom_testdata_noisy"

exe_of() {  # method key -> executable name
    if [ "$1" = lsom ]; then echo run_lsom_tests; else echo "run_ssom_tests_${1#ssom_}"; fi
}

run_method() {  # $1 method, $2 dataset folder, $3 results folder
    local exe; exe=$(exe_of "$1")
    mkdir -p "$3/$1"
    echo "[$(date '+%F %T')] start $1 on $(basename "$2")"
    (cd "$REPO/build" && ./"$exe" -cfg "../cfg/$exe.cfg" -in "$2/" -numTestsPerInstance "$NTESTS" \
        -resultsBasePath "$3/$1/" > "$3/$1.log" 2>&1)
    echo "[$(date '+%F %T')] end   $1 on $(basename "$2") (exit code $?, $(ls "$3/$1" | wc -l) instances)"
}

# 0) wait for the n = 6, 7, 8 jobs
while pgrep -f "n[678]_only" > /dev/null; do
    echo "[$(date '+%F %T')] waiting for the n = 6, 7, 8 jobs to finish..."
    sleep 300
done

# 1) n = 5, ALPS and PRISM
echo "[$(date '+%F %T')] === n = 5 (ALPS, PRISM), $NTESTS starts ==="
for m in lsom ssom_mm; do
    run_method "$m" "$DATA/n5_only" "$REPO/results_n5_rerun50"
done

# 2) n = 9..12, all methods, one job per n
echo "[$(date '+%F %T')] === n = 9, 10, 11, 12 (all methods), $NTESTS starts ==="
for N in 9 10 11 12; do
    mkdir -p "$DATA/n${N}_only"
    ln -sf "$DATA"/harder/tdata_n${N}_* "$DATA/n${N}_only/"
    (
        for m in lsom ssom_mm ssom_icp ssom_procrustes; do
            run_method "$m" "$DATA/n${N}_only" "$REPO/results_meeting50_n${N}"
        done
    ) &
done
wait
echo "[$(date '+%F %T')] === all done ==="
