#!/bin/bash
#SBATCH -p mem-big-st
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=400G
#SBATCH --time=48:00:00
#SBATCH --array=0-3
#SBATCH -J hm40_1089
#SBATCH -o /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/analysis/skymask_pilot/pilot40-%A_%a.out
# 1089 EP9 P2: 40'x40' (20' radius) round the 91k-px star, 4 filters, halo-match v2
# (sky-level blocks only, gain clamped to [0.8,1.25] else offset-only), 2026-12-23.
cd /home/mrizzo/roman-mast-tools
source ~/env.sh
F=(F062 F106 F184 F213); f=${F[$SLURM_ARRAY_TASK_ID]}
S=/tmp/hm40_${SLURM_ARRAY_JOB_ID}_${f}; mkdir -p $S
roman-mosaic --program 1089 --execution-plan 9 --pass 2 --group-by filter --optical-element $f \
  --destripe --sky overlap --sky-mask-stars 50 --halo-exclude --halo-exclude-factor 3.5 --halo-match \
  --grid-from roman-grids/p01089_ep9p2_full.json \
  --near 316.2334583 43.9270028 --box 40 40 --workers 16 --scratch-dir $S \
  --out-dir /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/mosaics/skymask_pilot40/hmv2 && ok=DONE || ok=FAILED
rm -rf $S; echo "$(date) $ok $f"
