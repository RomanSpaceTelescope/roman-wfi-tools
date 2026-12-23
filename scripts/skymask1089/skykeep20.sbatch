#!/bin/bash
#SBATCH -p mem-big-st
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=200G
#SBATCH --time=48:00:00
#SBATCH --array=0-3
#SBATCH -J skykeep1089
#SBATCH -o /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/analysis/skymask_pilot/skykeep20-%A_%a.out
# 1089 EP9 P2: --sky keep pilot, 20x20 arcmin (10 arcmin radius) at 21:01:59.979 +44:47:34.60, 4 filters (2026-12-23).
cd /home/mrizzo/roman-mast-tools
source ~/env.sh
F=(F062 F106 F184 F213); f=${F[$SLURM_ARRAY_TASK_ID]}
S=/tmp/skykeep_${SLURM_ARRAY_JOB_ID}_${f}; mkdir -p $S
roman-mosaic --program 1089 --execution-plan 9 --pass 2 --group-by filter --optical-element $f \
  --destripe --sky keep \
  --grid-from roman-grids/p01089_ep9p2_full.json \
  --near 315.4999125 44.7929444 --box 20 20 --workers 16 --scratch-dir $S \
  --out-dir /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/mosaics/skykeep_pilot20/keep && ok=DONE || ok=FAILED
rm -rf $S; echo "$(date) $ok $f"
