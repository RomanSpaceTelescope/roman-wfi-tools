#!/bin/bash
#SBATCH --job-name=vega-lsf2
#SBATCH --partition=mem-lg
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=2:00:00
#SBATCH --array=0-14
#SBATCH --output=_runs/vega1085/lsf2_%A_%a.out
# one task per (filter, SCA): F106/F129/F158/F184/F213 × WFI01/09/17 (passes 9-18, local L2)
cd /home/mrizzo/roman-mast-tools
source ~/env.sh
F=(F106 F106 F106 F129 F129 F129 F158 F158 F158 F184 F184 F184 F213 F213 F213); S=(1 9 17 1 9 17 1 9 17 1 9 17 1 9 17)
python scripts/vega1085/stpsf_lsf.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01085/analysis/vega_grating/lsf ${F[$SLURM_ARRAY_TASK_ID]} ${S[$SLURM_ARRAY_TASK_ID]}
