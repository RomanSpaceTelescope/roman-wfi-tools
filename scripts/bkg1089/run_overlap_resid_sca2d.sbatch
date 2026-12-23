#!/bin/bash
#SBATCH -J ovres1089
#SBATCH -p cpun-2xlg
#SBATCH -N 1 -n 1 -c 1
#SBATCH --mem=8G
#SBATCH -t 00:15:00
#SBATCH -o _runs/ovres1089_%j.out
source ~/env.sh; conda activate roman-mast-tools 2>/dev/null
cd /home/mrizzo/roman-mast-tools
python -I scripts/bkg1089/overlap_resid.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/mosaics/ep9_pass1_sky_sca2d_gain_f100 notes/figures/bkg1089/overlap_resid_sca2d.png
