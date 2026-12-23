#!/bin/bash
#SBATCH -J hand1089
#SBATCH -p cpun-2xlg
#SBATCH -N 1 -n 1 -c 2
#SBATCH --mem=32G
#SBATCH -t 01:00:00
#SBATCH -o _runs/hand1089_%j.out
source ~/env.sh; conda activate roman-mast-tools 2>/dev/null
cd /home/mrizzo/roman-mast-tools
python -I scripts/bkg1089/hand_offsets.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/mosaics/ep9_pass1_sky_sca2b notes/figures/bkg1089/hand "$@"
