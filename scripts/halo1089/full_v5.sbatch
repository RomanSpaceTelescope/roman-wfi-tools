#!/bin/bash
#SBATCH -J mos1089v5
#SBATCH -p mem-bigger-st
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=600G
#SBATCH --time=168:00:00
#SBATCH --array=0-3
#SBATCH -o /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/analysis/halo_full_ep9p2/slurm-%A_%a.out
# 1089 EP9 P2 full mosaics with every bright-star halo removed (roman_halo, stars >= 50 sat px)
# and v5 halo-free STPSF cores for stars >= 5000 sat px (notes/mosaic1089_holes_bright_stars_2026-12-20.md).
# One filter per task. All L2 work happens on the node's /scratch and is deleted at the end;
# only the CSVs, the v5-filled L2 (~25 files/filter) and the mosaic are kept.
# Mosaic = production options of array 98894 except --sky overlap, inputs via --l2-replace.
set -euo pipefail
cd /home/mrizzo/roman-mast-tools
source ~/env.sh
export MAST_API_TOKEN="$(cat mast_api_token.txt)"
FILTERS=(F062 F106 F184 F213)
F=${FILTERS[$SLURM_ARRAY_TASK_ID]}
OUT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/analysis/halo_full_ep9p2/$F
S=/scratch/$USER/halo1089_${SLURM_ARRAY_JOB_ID}_$F
mkdir -p $OUT $S
trap 'rm -rf $S' EXIT
echo "$(date -u) $F on $(hostname), scratch $S, STPSF_PATH=${STPSF_PATH:-unset}"; df -h /scratch | tail -1

# 1. all L2 of the filter (~1500 x 209 MB)
roman-asdf --program 1089 --execution-plan 9 --pass 2 --optical-element $F \
  --output-root $S/raw --workers 8
# 2. halo + spike removal for every star >= 50 saturated px (cores -> DO_NOT_USE)
python scripts/halo1089/halo_l2.py $S/raw $S/halo --min-sat 50 --workers 14
cp $S/halo/halo_stars.csv $OUT/
rm -rf $S/halo/models
# 3. group fluxes of the stars >= 5000 sat px (only the CSV is used)
PYTHONPATH=scripts/halo1089 python scripts/halo1089/stpsf_core_v2.py $S/raw $S/halo $S/v2 \
  --min-sat 5000 --fov 1201 --r-model 3
cp $S/v2/stpsf_core_v2.csv $OUT/
rm -rf $S/raw $S/v2
# 4. v5 cores (files without such a star = symlinks to the halo-subtracted ones)
PYTHONPATH=scripts/halo1089 python scripts/halo1089/stpsf_core_v5.py $S/halo $OUT/stpsf_core_v2.csv \
  $S/v5 --fov 1201
mkdir -p $OUT/v5_l2
find $S/v5 -maxdepth 1 -type f -name 'r*_cal.asdf' -exec cp {} $OUT/v5_l2/ \;
cp $S/v5/*.csv $OUT/ 2>/dev/null || true
echo "$(date -u) L2 ready: $(ls $S/v5/r*_cal.asdf | wc -l) files, $(ls $OUT/v5_l2 | wc -l) with v5 cores"; df -h /scratch | tail -1
# 5. mosaic
mkdir -p $S/mosaic
roman-mosaic --program 1089 --execution-plan 9 --pass 2 --group-by filter --optical-element $F \
  --l2-replace $S/v5 --destripe --sky overlap \
  --grid-from roman-grids/p01089_ep9p2_full.json --max-mpix 11000 \
  --scratch-dir $S/mosaic --out-dir s3-nexus/01089/mosaics/ep9_pass2_full_v5
echo "$(date -u) DONE $F"
