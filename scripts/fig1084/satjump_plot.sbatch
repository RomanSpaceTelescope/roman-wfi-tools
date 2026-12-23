#!/bin/bash
#SBATCH --job-name=fig1084pl
#SBATCH --time=01:00:00
#SBATCH --mem=28G
#SBATCH --partition=mem-int
#SBATCH --cpus-per-task=2
#SBATCH --output=scripts/fig1084/satjumpplot-%j.out
cd /home/mrizzo/roman-mast-tools
source ~/env.sh
D=s3-nexus/01084/mosaics_full_satjump_20261212/filter_F158_n213
FIG_DIR=$D python scripts/fig1084/f158_mosaic_figure.py plot --cache $D/F158_figure_bin8.npz --out $D/F158_figure_footprint_bin8_pcpatches.pdf --ra-range 17.48633 17.73033
