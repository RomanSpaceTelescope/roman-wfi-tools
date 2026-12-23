#!/bin/bash
#SBATCH --job-name=vega-fetchL
#SBATCH --partition=mem-lg
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=1:00:00
#SBATCH --array=0-11
#SBATCH --output=_runs/vega1085/fetchL_%A_%a.out
cd /home/mrizzo/roman-mast-tools
python scripts/vega1085/fetch_local.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01085/l2 /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01085/analysis/vega_grating/cache $SLURM_ARRAY_TASK_ID 12
