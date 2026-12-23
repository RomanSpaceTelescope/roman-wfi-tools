#!/bin/bash
# one (cell, filter) per SLURM_ARRAY_TASK_ID; see notes/depth1084_paper_depths_2026-12-17.md
L=("261p72x38y70 F087" "261p72x37y67 F106" "261p72x37y67 F129" "261p72x37y67 F184" "261p72x37y67 F158")
set -- ${L[$SLURM_ARRAY_TASK_ID]}
python -I scripts/depth1084_stack/compare_cell.py $1 $2 notes/figures/depth1084_stack
