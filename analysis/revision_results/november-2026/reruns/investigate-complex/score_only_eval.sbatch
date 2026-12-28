#!/bin/bash
#SBATCH --job-name=ic-score-eval
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=02:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=2
#SBATCH --output=/ibex/scratch/projects/c2014/hohndor/pfp-adjust-rh/out/investigate-complex/logs/%x_%j.log
set -euo pipefail
source /ibex/scratch/projects/c2014/hohndor/pfp-adjust-rh/todo-reruns-20261031/investigate-complex/env.sh
V=$OI/variants_score015; p=deepgo-se
[ $(ls $V/$p/*.json.gz | wc -l) -eq 50 ]
mkdir -p $OI/membership
for v in score_prefer score_hard; do
  [ $(ls $V/$p/$v | wc -l) -eq 50 ]
  $PY $CODE/analysis/complex_validation/validate_stage2.py --stage1_dir $ACCEPTED/$p/cc/stage1 --stage2_dir $V/$p/$v \
    --subunit_index $CPIDX --protein-id-map $IDMAP --go $RES/go-basic.obo --threshold 0.3 --label "$p $v" \
    --output_file $OI/membership/variants_score015_${p}_$v.json > /dev/null
done
cd $IC
$PY eval_variants.py --code $CODE --go $RES/go-basic.obo --accepted $ACCEPTED --cp_index $CPIDX --uniprot_dir $OI/uniprot_index \
  --idmap $IDMAP --vdir $V --taxa $(IFS=,; echo "${TAXA[*]}") --out $OI/eval_variants_score015.json > /dev/null
echo VALIDATED
