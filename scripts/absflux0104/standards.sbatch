#!/bin/bash
#SBATCH --job-name=absflux0104-std
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=02:00:00
source ~/env.sh; cd ~/roman-mast-tools
python -I notes/work_absflux/standards.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01009/reproc_0104_20261222 /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/analysis/absflux/calspec /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/analysis/absflux_0104 --threads 16
