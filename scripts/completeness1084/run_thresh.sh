#!/bin/bash
# Detection-threshold scan: roman-phot on the injected tiles (run1, 13 000 fakes) and on negated original tiles (false
# detections) for several --det-sigma / --det-sigma-extended / --snr-threshold settings. Then thresh_analyse.py.
# Usage (repo root, after run.sh): bash scripts/completeness1084/run_thresh.sh
set -e
cd "$(dirname "$0")/../.."
source ~/env.sh >/dev/null 2>&1; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084
M=$R/mosaics_full_satjump_20261212
OUT=$R/mosaic_phot/completeness_20261218; FIG=notes/figures/completeness1084
TILES=$(python -c "import pandas as pd;print(','.join(sorted(pd.read_csv('$OUT/run1/truth.csv').tile.unique())))")
NEG=$OUT/neg; mkdir -p $NEG
if [ -f $NEG/done ]; then J0=""; else
J0=$(sbatch --parsable --partition=$PARTITION --ntasks=1 --cpus-per-task=4 --mem=16G --time=1:00:00 -J neg1084 \
     -o _runs/compl1084/neg-%j.out --wrap "python scripts/completeness1084/make_neg.py $M $NEG --tiles $TILES && touch $NEG/done"); fi
JOBS=""
for SET in ${SETS:-"5,5" "3.5,5" "2.5,5" "2,5" "1.5,5" "2,3"}; do
  SET=${SET/,/ }
  read DS SN <<< "$SET"; TAG=ds${DS}_snr${SN}
  for KIND in run1 neg; do
    D=$OUT/$KIND; mkdir -p $D/thr/$TAG
    printf '[paths]\noutput_root = %s/thr/%s/\n' $D $TAG > $D/thr/$TAG/config.ini
    DEP=""; [ $KIND = neg ] && [ -n "$J0" ] && DEP="--dependency=afterok:$J0"
    J=$(sbatch --parsable $DEP --partition=$PARTITION --ntasks=1 --cpus-per-task=36 --mem=170G --time=3:00:00 \
        -J thr_${KIND}_$TAG -o _runs/compl1084/thr_${KIND}_${TAG}-%j.out \
        --wrap "roman-phot --config $D/thr/$TAG/config.ini --mosaic-dir $D/filter_F158_n213 --mosaic-tiles $TILES --workers 26 \
                --det-sigma $DS --det-sigma-extended $DS --snr-threshold $SN")
    JOBS="$JOBS:$J"
  done
done
J2=$(sbatch --parsable --dependency=afterany$JOBS --partition=$PARTITION --ntasks=1 --cpus-per-task=4 --mem=48G --time=1:00:00 \
     -J thrana1084 -o _runs/compl1084/thrana-%j.out \
     --wrap "python scripts/completeness1084/thresh_analyse.py $OUT $M/exptime_maps notes/figures/depth1084_stack/paper_depth_table_v2.csv $FIG")
echo "neg $J0, scan jobs$JOBS, analysis $J2"
