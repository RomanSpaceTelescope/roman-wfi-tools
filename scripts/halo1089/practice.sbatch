#!/bin/bash
#SBATCH -J halo1089
#SBATCH -p cpun-2xlg
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=150G
#SBATCH --time=08:00:00
#SBATCH -o /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/analysis/halo_practice/slurm-%j.out
# Practice: remove bright-star halos from L2 BEFORE stacking, 1089 EP9 P2 F106,
# star at RA 316.234 Dec +43.926 (91k saturated px on SCA 17).
# Four 10'x10' mosaics on the production grid: {raw, halo} x {overlap-gain, overlap}.
set -euo pipefail
cd /home/mrizzo/roman-mast-tools
source ~/env.sh
export MAST_API_TOKEN="$(cat mast_api_token.txt)"
OUT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/analysis/halo_practice
RAW=$OUT/raw; HALO=$OUT/halo_l2
mkdir -p $RAW $HALO
# 1. local L2 (only the SCAs within ~10' of the star)
dl() { roman-asdf --program 1089 --execution-plan 9 --pass 2 --observation 2 \
        --visit $1 --scas $2 --output-root $RAW --workers 8; }
dl 20 4,5,7,8,9
dl 21 6,9
dl 22 15,18
dl 23 13,14,15,16,17,18
# 2. halo-subtracted copies
python scripts/halo1089/halo_l2.py $RAW $HALO --min-sat 50 --workers 12
# 3. mosaics (same flags as production array 98894, cropped with --near/--box)
COMMON="--program 1089 --execution-plan 9 --pass 2 --group-by filter --optical-element F106 \
  --destripe --grid-from roman-grids/p01089_ep9p2_full.json --near 316.234 43.926 --box 10 10 \
  --scratch-dir /tmp"
for src in raw halo; do
  d=$RAW; [ $src = halo ] && d=$HALO
  for sky in overlap-gain overlap; do
    roman-mosaic $COMMON --l2-dir $d --sky $sky --out-dir $OUT/mosaic_${src}_${sky}
  done
done
echo DONE
