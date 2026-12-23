#!/bin/bash
# Forced photometry (scripts/phot1084full/forced_full.py, same code as the paper catalogue) on the injected tiles,
# so the fakes' output magnitudes are the catalogue's own (mag_f158_best), then merge per run and re-analyse.
# Usage (repo root, after run.sh): bash scripts/completeness1084/run_forced_inj.sh
set -e
cd "$(dirname "$0")/../.."
source ~/env.sh >/dev/null 2>&1; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084
M=$R/mosaics_full_satjump_20261212
CAT=${CAT:-$R/mosaic_phot/full_20261217/forced/full1084_forced_5band.parquet}
OUT=${OUT:-$R/mosaic_phot/completeness_20261218}
EP=notes/figures/depth1084_stack; FIG=${FIG:-notes/figures/completeness1084}
LIST=$OUT/forced_tasks.txt; : > $LIST
for RUN in $OUT/run*; do
  mkdir -p $RUN/mroot $RUN/forced
  for d in $M/filter_*; do                      # F158 = injected copy, other bands = the real mosaics
    b=$(basename $d); [ -e $RUN/mroot/$b ] && continue
    if [ $b = filter_F158_n213 ]; then ln -s $RUN/filter_F158_n213 $RUN/mroot/$b; else ln -s $d $RUN/mroot/$b; fi
  done
  for T in $(python -c "import pandas as pd;print(' '.join(sorted(pd.read_csv('$RUN/truth.csv').tile.unique())))"); do
    echo "$RUN $T" >> $LIST
  done
done
N=$(wc -l < $LIST)
DEP=${1:+--dependency=afterok:$1}
J1=$(sbatch --parsable $DEP --array=1-$N%40 --partition=$PARTITION --ntasks=1 --cpus-per-task=2 --mem=24G --time=1:30:00 \
     -J finj1084 -o _runs/compl1084/forced-%A_%a.out \
     --wrap "set -- \$(sed -n \${SLURM_ARRAY_TASK_ID}p $LIST); RUN=\$1; T=\$2; \
             python scripts/phot1084full/forced_full.py \$RUN/mroot \$RUN/out/01084/mosaic_phot/filter_F158_n213 $EP $M/exptime_maps \$RUN/forced --tile \$T")
J2=$(sbatch --parsable --dependency=afterany:$J1 --partition=$PARTITION --ntasks=1 --cpus-per-task=4 --mem=64G --time=1:00:00 \
     -J ainj1084 -o _runs/compl1084/ana2-%j.out \
     --wrap "for RUN in $OUT/run*; do python scripts/phot1084full/merge_full.py \$RUN/forced $EP/stpsf_ee.json; done && \
             python scripts/completeness1084/analyse.py $OUT $CAT $M/exptime_maps $EP/paper_depth_table_v2.csv $FIG $M")
echo "forced array $J1 ($N tasks), merge+analysis $J2"
