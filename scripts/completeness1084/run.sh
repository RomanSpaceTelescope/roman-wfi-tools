#!/bin/bash
# 1084 F158 injection-recovery chain: per seed, inject fakes into ~26 depth-stratified tiles and rerun roman-phot
# detection (same options as job 96354), then match + analyse all seeds.
# Usage (repo root): [SEEDS="1 2"] [OUT=dir] [CAT=catalogue] [DETARGS="--det-sigma 2 --det-sigma-extended 2 --snr-threshold 3"] \
#   [FIG=dir] bash scripts/completeness1084/run.sh   (DETARGS empty = roman-phot defaults, the first run of 2026-12-18)
set -e
cd "$(dirname "$0")/../.."
source ~/env.sh >/dev/null 2>&1; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084
M=$R/mosaics_full_satjump_20261212
CAT=${CAT:-$R/mosaic_phot/full_20261217/forced/full1084_forced_5band.parquet}
OUT=${OUT:-$R/mosaic_phot/completeness_20261218}
EP=notes/figures/depth1084_stack; FIG=${FIG:-notes/figures/completeness1084}
mkdir -p _runs/compl1084 $OUT $FIG
TILES=$(python scripts/completeness1084/select_tiles.py $CAT)
NT=$(echo $TILES | tr ',' '\n' | wc -l)
JOBS=""
for S in ${SEEDS:-1 2}; do
  RUN=$OUT/run$S; mkdir -p $RUN
  printf '[paths]\noutput_root = %s/out/\n' $RUN > $RUN/config.ini
  J=$(sbatch --parsable --partition=$PARTITION --ntasks=1 --cpus-per-task=36 --mem=170G --time=4:00:00 \
      -J inj1084_$S -o _runs/compl1084/inj$S-%j.out \
      --wrap "python scripts/completeness1084/inject.py $M $CAT $EP $RUN --tiles $TILES --seed $S --n 500 && \
              roman-phot --config $RUN/config.ini --mosaic-dir $RUN/filter_F158_n213 --mosaic-tiles $TILES --workers $NT $DETARGS")
  JOBS="$JOBS:$J"; echo "seed $S -> job $J"
done
[ -n "$NOANA" ] && { echo "seeds$JOBS (no analysis)"; exit 0; }
J2=$(sbatch --parsable --dependency=afterany$JOBS --partition=$PARTITION --ntasks=1 --cpus-per-task=4 --mem=64G --time=1:00:00 \
     -J ana1084c -o _runs/compl1084/ana-%j.out \
     --wrap "python scripts/completeness1084/analyse.py $OUT $CAT $M/exptime_maps $EP/paper_depth_table_v2.csv $FIG $M")
echo "analysis $J2 (tiles: $TILES)"
