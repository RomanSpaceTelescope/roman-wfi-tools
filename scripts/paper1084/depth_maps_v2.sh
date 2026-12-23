#!/bin/bash
# v2 depth maps (aperture + PSF) of the full mosaics from paper_depth_table_v2.csv laws
set -e
MF=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/mosaics_full_satjump_20261212; D=notes/figures/depth1084_stack
for L in F087_n12 F106_n24 F129_n48 F158_n213 F184_n108; do F=${L%%_*}
  for K in ap psf; do
    LAW=$(python -I -c "import pandas as p; r=p.read_csv('$D/paper_depth_table_v2.csv').set_index('filter').loc['$F']; print(f\"{r['m5_1h_$K']},{r['slope_$K']}\")")
    O=$MF/depth_v2; [ $K = psf ] && O=$MF/depth_v2_psf
    python scripts/depth1084/depth_contours_t.py $MF/exptime_maps/exptime_filter_${L}_bin8.fits none none $F $O --law $LAW
  done
done
