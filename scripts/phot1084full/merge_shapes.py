"""Add adaptive-moment shapes and quality columns to the 1084 forced catalogue -> <name>_v2.parquet (the input is kept).

New columns:
  ad_sig_maj, ad_sig_min, ad_theta : adaptive second moments in F158 (px, PSF included; deg counterclockwise from +x)
  ad_size = sqrt(σ_maj σ_min), ad_q = σ_min / σ_maj
  psf_size_tile : median ad_size of the tile's stars (F158 < 23.5); band median where a tile has < 5 stars
  resolved      : ad_size > 1.3 × psf_size_tile (wider than the PSF; any class)
  streak        : ad_q < 0.2 and ad_sig_maj > 2 × psf_size_tile (thin features along spikes / trails; few real galaxies)
  new_vs_default: no detection of the default roman-phot setting (det-sigma 5 / SNR 5, the 2026-12-17 catalogue) within 2 px
  conf_other    : forced PSF SNR > 2 in at least one of F106, F129, F184 (NaN where none of them covers)
Usage: python merge_shapes.py CATALOG.parquet SHAPES_DIR DEFAULT_CATALOG.parquet"""
import sys, glob, json, numpy as np, pandas as pd
from scipy.spatial import cKDTree
CAT, SD, OLD = sys.argv[1:4]
c = pd.read_parquet(CAT)
sh = pd.concat([pd.read_parquet(p) for p in sorted(glob.glob(f'{SD}/shapes_x*.parquet'))], ignore_index=True)
info = pd.DataFrame([json.load(open(p)) for p in glob.glob(f'{SD}/shapes_x*.json')])
print(len(sh), 'shapes,', len(info), 'tiles', flush=True)
c = c.drop(columns=[k for k in ('ad_sig_maj', 'ad_sig_min', 'ad_theta') if k in c]).merge(sh, on='id', how='left')
c['ad_size'] = np.sqrt(c.ad_sig_maj * c.ad_sig_min); c['ad_q'] = c.ad_sig_min / c.ad_sig_maj
med = np.nanmedian(info.psf_size.astype(float)); ps = info.set_index('tile').psf_size.astype(float).fillna(med)
c['psf_size_tile'] = c.tile.map(ps).fillna(med).astype(float)
c['resolved'] = c.ad_size > 1.3 * c.psf_size_tile
c['streak'] = (c.ad_q < 0.2) & (c.ad_sig_maj > 2 * c.psf_size_tile)
o = pd.read_parquet(OLD, columns=['x_mosaic', 'y_mosaic'])
c['new_vs_default'] = cKDTree(o.values).query(c[['x_mosaic', 'y_mosaic']].values)[0] > 2
snr = c[['snr_f106_psf', 'snr_f129_psf', 'snr_f184_psf']]
c['conf_other'] = (snr > 2).any(axis=1).where(snr.notna().any(axis=1))
outp = CAT.replace('.parquet', '_v2.parquet'); c.to_parquet(outp, index=False)
s = dict(n=len(c), shape_ok=float(c.ad_size.notna().mean()), psf_size_median_px=float(med),
         resolved=float(c.resolved.mean()), streak=int(c.streak.sum()), new_vs_default=int(c.new_vs_default.sum()),
         resolved_by_class={k: float(g.resolved.mean()) for k, g in c.groupby('det_class')},
         star_flag_resolved=float(c.resolved[c.star].mean()),
         streak_new_frac=float(c.new_vs_default[c.streak].mean()) if c.streak.any() else None)
json.dump(s, open(outp.replace('.parquet', '_summary.json'), 'w'), indent=1); print(json.dumps(s, indent=1)); print('wrote', outp)
