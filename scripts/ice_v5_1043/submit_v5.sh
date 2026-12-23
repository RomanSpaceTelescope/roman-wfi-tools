#!/bin/bash
# 1043: flat fix (CRDS flat_ref/flat_k) x SED-based ice factor (v5 variants; v3/v4 on one flat for comparison)
# -> roman-ice-public apply -> roman-trend -> score.  Run from repo root.
set -euo pipefail
source ~/env.sh >/dev/null 2>&1 || true
export MAST_API_TOKEN="$(cat mast_api_token.txt)"
N=s3-nexus/01043/reproc_nozp_noflat_20261207/01043
CAT=$N/catalog_ice; R=$N/analysis/ice_public; T=$R/trends; O=$R/v5_bosz; L=$O/logs; mkdir -p $L
KEYS=$R/v4boszqe_noS0/factors/factors.parquet
SEDS=s3-nexus/01043/analysis/ice_public/model_seds/full/01043_seds.npz
FF=$N/analysis/flat_medians/flatfix_factors/factors.parquet
STARS=s3-nexus/01043/analysis/ice_public/snapshot/stars.csv
TOPT="--flux aper_dumo --drop-exposures F062:1:EP3 --sources $STARS --cell 1024 --cog-correct --cog-radius 10 --segments auto"
sb() { sbatch --parsable --chdir="$PWD" --output="$L/%x-%j.out" --export=ALL "$@"; }
TRS=""
chain() {   # name factors_dir column
  local AP TR
  AP=$(sb -p cpun-2xlg -c 2 --mem=120G -t 03:00:00 -J ap-$1 ${4:+--dependency=afterok:$4} --wrap \
     "roman-ice-public apply $CAT --factors $2 --column $3 --out-dir $N/icecorr_$1")
  TR=$(sb -p cpun-2xlg -c 8 --mem=170G -t 06:00:00 -J tr-$1 --dependency=afterok:$AP --wrap \
     "roman-trend $N/icecorr_$1 $TOPT --out-dir $T/R1_$1_flatfix_aper_dumo_cog10_auto")
  echo "$1: apply $AP trend $TR"; TRS="$TRS:$TR"
}
for spec in v5:constrained v5:free v5.1-rcs:constrained; do
  V=${spec%%:*}; NU=${spec##*:}; NAME=${V}_${NU}; D=$O/$NAME
  A=$(sb -p cpu-lg -c 2 --mem=55G -t 01:00:00 -J f-$NAME --array=1-18 --wrap \
     "python -I scripts/ice_v5_1043/v5_factors.py run --version $V --nuisance $NU --keys $KEYS --seds $SEDS --sca \$SLURM_ARRAY_TASK_ID --out $D")
  M=$(sb -p cpun-2xlg -c 2 --mem=120G -t 01:00:00 -J m-$NAME --dependency=afterok:$A --wrap \
     "python -I scripts/ice_v5_1043/v5_factors.py merge --out $D --flatfix $FF")
  echo "$NAME factors $A merge $M"; chain $NAME $D ice_flat $M
done
for V in v3 v4; do      # v3/v4 on one flat: their factor x flat fix, same merge code
  D=$O/${V}_flatfix; mkdir -p $D
  M=$(sb -p cpun-2xlg -c 2 --mem=120G -t 01:00:00 -J m-$V --wrap "python -I - <<'PY'
import pandas as pd
k=['roman_source_id','exp_label','x','y']
f=pd.read_parquet('$R/${V}boszqe_noS0/factors/factors.parquet',columns=k+['factor'])
ff=pd.read_parquet('$FF',columns=k+['factor']).rename(columns={'factor':'flatfix'})
f=f.merge(ff,on=k); f['ice_flat']=f.factor*f.flatfix; f.to_parquet('$D/factors.parquet',index=False); print(len(f))
PY")
  chain ${V}boszqe_noS0 $D ice_flat $M
done
RUNS="R0f=$T/R0f_factor_aper_dumo_cog10_auto"
for n in v5_constrained v5_free v5.1-rcs_constrained v3boszqe_noS0 v4boszqe_noS0; do RUNS="$RUNS R1_${n}_flatfix=$T/R1_${n}_flatfix_aper_dumo_cog10_auto"; done
S=$(sb -p cpu-lg -c 4 --mem=55G -t 02:00:00 -J v5score --dependency=afterok$TRS --wrap \
   "roman-ice-public score $RUNS --out-dir $R/score_v5_flatfix")
echo "score $S"
