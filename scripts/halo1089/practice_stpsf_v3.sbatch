#!/bin/bash
#SBATCH -J halo1089v3
#SBATCH -p cpun-2xlg
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=150G
#SBATCH --time=04:00:00
#SBATCH -o /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/analysis/halo_practice/slurm-%j.out
# Practice step 2: STPSF cores in the halo-subtracted L2 (stars >= 5000 sat px), then mosaics.
set -euo pipefail
cd /home/mrizzo/roman-mast-tools
source ~/env.sh
export MAST_API_TOKEN="$(cat mast_api_token.txt)"
OUT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/analysis/halo_practice
echo "STPSF_PATH=${STPSF_PATH:-unset}"
PYTHONPATH=scripts/halo1089 python scripts/halo1089/stpsf_core_v3.py $OUT/raw $OUT/halo_l2 $OUT/halo_stpsf3_l2 --min-sat 5000 --fov 1201
COMMON="--program 1089 --execution-plan 9 --pass 2 --group-by filter --optical-element F106 \
  --destripe --grid-from roman-grids/p01089_ep9p2_full.json --near 316.234 43.926 --box 10 10 \
  --scratch-dir /tmp"
for sky in overlap; do
  roman-mosaic $COMMON --l2-dir $OUT/halo_stpsf3_l2 --sky $sky --out-dir $OUT/mosaic_halostpsf3_${sky}
done
echo DONE
