#!/bin/bash
#SBATCH --job-name=dl1084cand
#SBATCH --partition=cpu-lg
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=_runs/dl1084cand-%j.out
cd /home/mrizzo/roman-mast-tools
source ~/env.sh; conda activate roman-mast-tools 2>/dev/null || source activate roman-mast-tools
python scripts/supermosaic1084/download_l2.py notes/candidates_p1084_supermosaic_2026-12-22.csv \
  /home/mrizzo/roman-mast-tools/s3-nexus/01084/l2 --workers 8
