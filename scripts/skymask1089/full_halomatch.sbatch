#!/bin/bash
#SBATCH -J mos1089hm
#SBATCH -p mem-bigger-st
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=600G
#SBATCH --time=168:00:00
#SBATCH --array=0-3
#SBATCH -o /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/analysis/halomatch_full_ep9p2/slurm-%A_%a.out
# 1089 EP9 P2 full mosaics, MAST L2 as-is (no star correction), plain --sky overlap with
# bright stars masked out of the fit, star-holding inputs left out of their halo zones where
# clean inputs cover the sky, and the rest overlap-matched (notes/skymask_stars_1089_2026-12-22.md).
# Same node / scratch as scripts/halo1089/full_v5.sbatch (job 103213). One filter per task.
set -euo pipefail
cd /home/mrizzo/roman-mast-tools
source ~/env.sh
export MAST_API_TOKEN="$(cat mast_api_token.txt)"
FILTERS=(F062 F106 F184 F213)
F=${FILTERS[$SLURM_ARRAY_TASK_ID]}
S=/scratch/$USER/halomatch1089_${SLURM_ARRAY_JOB_ID}_$F
mkdir -p $S/mosaic
trap 'rm -rf $S' EXIT
echo "$(date -u) $F on $(hostname), scratch $S"; df -h /scratch | tail -1
roman-mosaic --program 1089 --execution-plan 9 --pass 2 --group-by filter --optical-element $F \
  --destripe --sky overlap --sky-mask-stars 50 \
  --halo-exclude --halo-exclude-factor 3.5 --halo-match \
  --grid-from roman-grids/p01089_ep9p2_full.json --max-mpix 11000 \
  --scratch-dir $S/mosaic --out-dir s3-nexus/01089/mosaics/ep9_pass2_full_halomatch
echo "$(date -u) DONE $F"
