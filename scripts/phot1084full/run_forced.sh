#!/bin/bash
# 1084 full-field forced photometry chain: forced array (one task per F158 tile) -> merge -> figures.
# Usage (repo root): bash scripts/phot1084full/run_forced.sh [DEPENDENCY_JOBID]
#   env DET, OUT, FIG override the detection folder, output folder and figure folder (default: the 2026-12-17 run).
#   DEPENDENCY_JOBID = the F158 detection job (roman-phot --mosaic-dir), if still running.
set -e
cd "$(dirname "$0")/../.."
source ~/env.sh >/dev/null 2>&1; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084
M=$R/mosaics_full_satjump_20261212
DET=${DET:-$R/mosaic_phot/full_20261217/01084/mosaic_phot/filter_F158_n213}
OUT=${OUT:-$R/mosaic_phot/full_20261217/forced}
EP=notes/figures/depth1084_stack                       # stellar ePSFs (v2) + stpsf_ee.json
FIG=${FIG:-notes/figures/phot1084full}
mkdir -p _runs/full1084phot $FIG $OUT
NT=$(ls $M/filter_F158_n213/tiles/*.fits | wc -l)
DEP=${1:+--dependency=afterok:$1}
J1=$(sbatch --parsable $DEP --array=1-$NT%40 --partition=$PARTITION --ntasks=1 --cpus-per-task=2 --mem=32G --time=2:00:00 \
     -J forced1084full -o _runs/full1084phot/forced-%A_%a.out \
     --wrap "python scripts/phot1084full/forced_full.py $M $DET $EP $M/exptime_maps $OUT --task \$SLURM_ARRAY_TASK_ID")
J2=$(sbatch --parsable --dependency=afterany:$J1 --partition=$PARTITION --ntasks=1 --cpus-per-task=4 --mem=120G --time=2:00:00 \
     -J merge1084full -o _runs/full1084phot/merge-%j.out \
     --wrap "python scripts/phot1084full/merge_full.py $OUT $EP/stpsf_ee.json && \
             python scripts/phot1084full/plots_full.py $OUT/full1084_forced_5band.parquet $OUT/full_tiles_calibration.csv \
               $EP/paper_depth_table_v2.csv $M/exptime_maps $FIG")
echo "forced array $J1 ($NT tiles), merge+plots $J2"
