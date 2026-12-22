#!/bin/bash
# Submits the scenarios around the calibrated point (scenarios.py), from the home directory:
#
#   cd ~ && bash CPlantBox/experimental/myc/sa_setup/slurm/submit_scenarios.sh          # 60 h and 120 h
#   cd ~ && bash CPlantBox/experimental/myc/sa_setup/slurm/submit_scenarios.sh 60       # only one window
#
# Per window: one array (13 scenarios x 16 seeds), then the evaluation (also if some runs failed).
# The 120 h runs get a lower priority, so the 60 h results come first.
# Runtime at the calibrated point (validation runs): 60 h median 3 h, max. 5 h; 120 h median 7 h, max. 15 h. Dense colonies
# (no or weak anastomosis, more branching) take longer. Aborted at the time limit? Resubmit when no scenario job is running
# any more: finished runs are skipped.
# Environment: MAXPAR (concurrent runs per window, 104), SIMTIME_60, SIMTIME_120, SIMMEM_60, SIMMEM_120, SA_DIR, SA_OUT

set -euo pipefail
JOBS="$(cd "$(dirname "$0")" && pwd)"
export SA_DIR="${SA_DIR:-$HOME/CPlantBox/experimental/myc/sa_setup}"
LAST=207          # 13 scenarios x 16 seeds - 1 (scenarios.py --count)
mkdir -p slurmOut slurmErr

for H in "${@:-60 120}"; do for h in $H; do
    case "$h" in
        60)  T="${SIMTIME_60:-24:00:00}";  M="${SIMMEM_60:-8G}";   NICE=0 ;;
        120) T="${SIMTIME_120:-72:00:00}"; M="${SIMMEM_120:-16G}"; NICE=100 ;;
        *) echo "window $h: only 60 or 120" >&2; exit 1 ;;
    esac
    A=$(sbatch --parsable --array="0-$LAST%${MAXPAR:-104}" --time="$T" --mem="$M" --nice="$NICE" \
        --export=ALL,HOURS="$h" "$JOBS/scenario.sbatch")
    E=$(sbatch --parsable --dependency=afterany:"$A" --cpus-per-task=13 --mem=32G "$JOBS/sa_run.sbatch" scenarios.py --evaluate)
    echo "$h h: runs job $A, evaluation job $E  ->  slurmOut/sa_run-$E.out"
done; done
echo "Results: ${SA_OUT:-$HOME/sa_output}/calibration/ridge/scenarios/"
echo "Interim state at any time: sbatch --cpus-per-task=13 --mem=32G $JOBS/sa_run.sbatch scenarios.py --evaluate"
