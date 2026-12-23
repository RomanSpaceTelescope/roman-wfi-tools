#!/bin/bash
# block depth QA v2, one filter per SLURM_ARRAY_TASK_ID (needs the cells_array.sh outputs)
M=s3-nexus/01084/mosaics_deep1deg2_satjump_20261211; D=notes/figures/depth1084_stack
L=("F087_n12 261p72x38y70" "F106_n24 261p72x37y67" "F129_n48 261p72x37y67" "F158_n213 261p72x37y67" "F184_n108 261p72x37y67")
set -- ${L[$SLURM_ARRAY_TASK_ID]}; F=${1%%_*}
python -I scripts/depth1084_stack/qa_blocks_v2.py $M/filter_$1 $D/compare_$2_$F.json $D/epsf_$2_$F.npz $D/stpsf_ee.json $M/qa_v2
