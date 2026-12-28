#!/bin/bash
#SBATCH --job-name=ic-score
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=02:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=3
#SBATCH --array=0-49
#SBATCH --output=/ibex/scratch/projects/c2014/hohndor/pfp-adjust-rh/out/investigate-complex/logs/%x_%A_%a.log
# Stage 2 gated on the DeepGO-SE score alone (>= 0.15), 50 timeset organisms.
set -euo pipefail
source /ibex/scratch/projects/c2014/hohndor/pfp-adjust-rh/todo-reruns-20261031/investigate-complex/env.sh
T=${TAXA[$SLURM_ARRAY_TASK_ID]}
cd $IC
$PY -u variants_score.py --code $CODE --go $RES/go-basic.obo --accepted $ACCEPTED --predictor deepgo-se --taxon $T \
  --out $OI/variants_score015 --dense-floor 0.15 --variants score_prefer,score_hard --workers 3 --time-limit 120
echo DONE
