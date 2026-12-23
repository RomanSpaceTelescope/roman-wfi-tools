#!/bin/bash
#SBATCH -J p1089ep9p2z
#SBATCH -p mem-big-st
#SBATCH -N 1 -n 1 -c 8
#SBATCH --mem=300G
#SBATCH -t 12:00:00
#SBATCH -o _runs/p1089ep9p2z_%j.out
source ~/env.sh; conda activate roman-mast-tools 2>/dev/null
cd /home/mrizzo/roman-mast-tools
D=s3-nexus/01089/mosaics/ep9_pass2_full_gain; J=$D/p1089_northamerica_mosaic_color.json
# roman-zoom pyramid only (html), Pixel Clarity colours, USM sigma 15 px x1; no bin-1 PNG
roman-zoom --color-json $J $D --usm 15,1 --format html --name p1089_ep9_pass2_full_gain_color_usm15 --out-dir $D/zoom_usm15
