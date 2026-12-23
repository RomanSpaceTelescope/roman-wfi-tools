#!/bin/bash
#SBATCH -J bkg1089plotsca2d
#SBATCH -p cpun-2xlg
#SBATCH -N 1 -n 1 -c 2
#SBATCH --mem=32G
#SBATCH -t 00:30:00
#SBATCH -o _runs/bkg1089plotsca2_%j.out
source ~/env.sh; conda activate roman-mast-tools 2>/dev/null
cd /home/mrizzo/roman-mast-tools
python -I scripts/bkg1089/plot_bkg.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/mosaics/ep9_pass1_sky_sca2d_gain_f100 notes/figures/bkg1089/bkg_largescale_ep9p1_sca2d.png
