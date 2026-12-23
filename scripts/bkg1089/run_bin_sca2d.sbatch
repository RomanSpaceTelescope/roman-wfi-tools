#!/bin/bash
#SBATCH -J bin1089sca2d
#SBATCH -p cpun-2xlg
#SBATCH -N 1 -n 1 -c 5
#SBATCH --mem=32G
#SBATCH -t 01:00:00
#SBATCH -o _runs/bin1089sca2_%j.out
source ~/env.sh; conda activate roman-mast-tools 2>/dev/null
cd /home/mrizzo/roman-mast-tools
D=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/mosaics/ep9_pass1_sky_sca2d_gain_f100

for F in F062 F087 F106 F158 F184; do python -I scripts/bkg1089/bin_mosaic.py $D/filter_${F}_n04 8 & done; wait
