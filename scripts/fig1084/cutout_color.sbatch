#!/bin/bash
#SBATCH --job-name=fig1084cc
#SBATCH --time=01:00:00
#SBATCH --mem=28G
#SBATCH --partition=mem-int
#SBATCH --cpus-per-task=2
#SBATCH --output=scripts/fig1084/cutoutcolor-%j.out
cd /home/mrizzo/roman-mast-tools
source ~/env.sh
O=s3-nexus/01084/mosaics_full_satjump_20261212/color_png
for b in 1 2; do python scripts/fig1084/cutout_color_figure.py --box $b --out $O/patch${b}_figure_mpl; done
