#!/bin/bash
#
# Root efficiency: new (as Oyarte Galvez et al. 2025) vs. former definition, dx 0.01 / 0.005, seeds of the Phase 0 dx runs.
# From the home directory:
#
#   bash CPlantBox/experimental/myc/sa_setup/slurm/root_eff_compare.sbatch
#
# submits the array (one seed and dx per task) and the summary as a dependent job -> slurmOut/sa_reff-*.out,
# results in ~/root_eff_check (summary.csv). Nothing in runs/ or results/.
#
#SBATCH --job-name=sa_reff
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --partition=cpu256
#SBATCH --time=8:00:00           # 60 h after t*, dx 0.005 included
#SBATCH --mem=6G
#SBATCH --output=./slurmOut/sa_reff-%A_%a.out
#SBATCH --error=./slurmErr/sa_reff-%A_%a.err

set -euo pipefail
SA_DIR="${SA_DIR:-$HOME/CPlantBox/experimental/myc/sa_setup}"

if [[ -z "${SLURM_JOB_ID:-}" ]]; then      # called with bash: submit
    mkdir -p slurmOut slurmErr
    N=$(cd "$SA_DIR" && source "$HOME/cpbenv/bin/activate" && python3 -c "import root_eff_compare as r; print(r.N_SEEDS * len(r.DX))")
    A=$(sbatch --parsable --array=0-$((N - 1)) --export=ALL,SA_DIR="$SA_DIR" "$0")
    S=$(sbatch --parsable --dependency=afterany:$A --job-name=sa_reff_sum --time=0:10:00 --mem=1G \
        --output=./slurmOut/sa_reff_sum-%j.out --error=./slurmErr/sa_reff_sum-%j.err \
        --export=ALL,SA_DIR="$SA_DIR",SUMMARY=1 "$0")
    echo "root efficiency comparison: array $A ($N tasks), summary job $S -> slurmOut/sa_reff_sum-$S.out"
    exit 0
fi

source "$HOME/cpbenv/bin/activate"
cd "$SA_DIR"
export MPLBACKEND=Agg
if [[ "${SUMMARY:-0}" == 1 ]]; then
    python3 root_eff_compare.py --summary
else
    python3 root_eff_compare.py "$SLURM_ARRAY_TASK_ID"
fi
