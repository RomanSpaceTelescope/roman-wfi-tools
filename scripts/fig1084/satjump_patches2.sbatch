#!/bin/bash
#SBATCH --job-name=fig1084sj2
#SBATCH --time=02:00:00
#SBATCH --mem=28G
#SBATCH --partition=mem-int
#SBATCH --cpus-per-task=2
#SBATCH --output=scripts/fig1084/satjump2-%j.out
cd /home/mrizzo/roman-mast-tools
source ~/env.sh; conda activate roman-mast-tools
S=s3-nexus/01084/mosaics_full_satjump_20261212; FIG_DIR=$S/filter_F158_n213
MOS=$S/ LABS="F087_n12 F106_n24 F129_n48 F158_n213 F184_n108" python scripts/fig1084/patch_nexp.py | tee $FIG_DIR/cutout_nexp_pcpatches.txt
python scripts/fig1084/patch_depth_map.py
