"""Remove the CRDS ice renormalisation (ice_norm in each roman_wfi_flat) from the 1009 standards.

python -I scripts/absflux0104/strip_ice.py DET FLAT_MEDIANS OUT_DET

Same recipe as 1084 (notes/ice_v5_1043_flatfix_2026-12-21.md): L2 flux ∝ S·P/ice_norm, so the
ice-free flux is flux × ice_norm, i.e. mag − 2.5 log10(ice_norm). The flat of each exposure is the
CRDS file for (SCA, filter) with the latest useafter ≤ exp_start. Adds columns flat, ice_norm and
<col>_noice for every dmag_* column.
"""
import sys
import numpy as np, pandas as pd

det, flats, out = sys.argv[1:4]
d = pd.read_csv(det); fl = pd.read_csv(flats, parse_dates=['useafter']).sort_values('useafter')
d['t'] = pd.to_datetime(d.exp_start); d['sca_i'] = d.sca.round().astype('Int64')
parts = []
for (s, f), g in d[d.sca_i.notna()].groupby(['sca_i', 'filter']):
    ff = fl[(fl.sca == s) & (fl['filter'] == f)][['useafter', 'file', 'ice_norm']]
    parts.append(pd.merge_asof(g.sort_values('t'), ff, left_on='t', right_on='useafter', direction='backward'))
r = pd.concat(parts).rename(columns={'file': 'flat'})
assert r.ice_norm.notna().all(), r[r.ice_norm.isna()][['exp_label', 'sca']]
for c in [c for c in r.columns if c.startswith('dmag_')]:
    r[c + '_noice'] = r[c] - 2.5 * np.log10(r.ice_norm)
r.drop(columns=['t', 'sca_i', 'useafter']).to_csv(out, index=False)
print(len(r), 'rows; flats used:', r.flat.nunique())
print(r.groupby('filter').ice_norm.describe()[['min', '50%', 'max']].round(4).to_string())
x = r[r.exp_label.str.startswith('0100902001001001001_0001_f213') & (r.sca == 1)]
print('check (expect flat_0482):', x[['exp_label', 'flat', 'ice_norm']].to_string(index=False))
