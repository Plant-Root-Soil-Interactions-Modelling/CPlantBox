#!/bin/bash
#
# One scenario run per array task (scenarios.py --task), submitted by submit_scenarios.sh from the home directory.
# Time and memory are set there per window.
#
#SBATCH --job-name=sa_scen
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --partition=cpu256
#SBATCH --time=24:00:00
#SBATCH --mem=8G
#SBATCH --output=./slurmOut/sa_scen-%A_%a.out
#SBATCH --error=./slurmErr/sa_scen-%A_%a.err

set -euo pipefail
source "$HOME/cpbenv/bin/activate"
cd "${SA_DIR:-$HOME/CPlantBox/experimental/myc/sa_setup}"
export MPLBACKEND=Agg
export PYTHONUNBUFFERED=1

python3 scenarios.py --task "$SLURM_ARRAY_TASK_ID" --hours "$HOURS"
