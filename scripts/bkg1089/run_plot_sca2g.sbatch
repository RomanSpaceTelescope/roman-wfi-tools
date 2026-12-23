#!/bin/bash
#SBATCH -J bkg1089plotsca2g
#SBATCH -p cpun-2xlg
#SBATCH -N 1 -n 1 -c 2
#SBATCH --mem=32G
#SBATCH -t 00:30:00
#SBATCH -o _runs/bkg1089plotsca2_%j.out
source ~/env.sh; conda activate roman-mast-tools 2>/dev/null
cd /home/mrizzo/roman-mast-tools
python -I scripts/bkg1089/plot_bkg.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/mosaics/ep9_pass1_sca2g_crop_pat notes/figures/bkg1089/bkg_largescale_ep9p1_sca2g.png
