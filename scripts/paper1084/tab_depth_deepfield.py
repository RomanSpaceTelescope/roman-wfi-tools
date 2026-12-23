"""Table 4 (tab:depth) statistics inside the deep field = smoothed F158 aperture depth >= THR (Fig. 5 contour).

python scripts/paper1084/tab_depth_deepfield.py MOSAICS_FULL LAW_CSV OUT_CSV [THR=27.5]
Same recipe as scripts/depth1084_stack/paper_depths_v2.py (law applied to the bin-8 exposure-time map, t >= 290 s),
only the pixel set changes: full-field maps restricted to the mask instead of the 1 deg^2 box.
"""
import glob, sys, json
import numpy as np, pandas as pd
from astropy.io import fits
mf, law, out = sys.argv[1:4]; thr = float(sys.argv[4]) if len(sys.argv) > 4 else 27.5
B8 = (8 * 0.11 / 3600) ** 2
L = pd.read_csv(law).set_index("filter")
D = fits.getdata(f"{mf}/depth_v2/depth5_F158_bin8.fits")
mask = np.isfinite(D) & (D >= thr)
fits.writeto(f"{mf}/depth_v2/deepfield_mask_F158ap_ge{thr}.fits", mask.astype(np.uint8),
             fits.getheader(f"{mf}/depth_v2/depth5_F158_bin8.fits"), overwrite=True)
rows = [dict(filter="mask", area_deg2=round(mask.sum() * B8, 3))]
for f in L.index:
    T = fits.getdata(glob.glob(f"{mf}/exptime_maps/exptime_filter_{f}_n*_bin8.fits")[0])
    assert T.shape == mask.shape, (f, T.shape, mask.shape)
    sel = mask & np.isfinite(T) & (T >= 290); tm = T[sel] / 3600
    r = dict(filter=f, area_deg2=round(tm.size * B8, 3), cover_frac=round(tm.size / mask.sum(), 3),
             t_med_h=round(np.median(tm), 2), t_995_h=round(np.percentile(tm, 99.5), 2))
    for k in ("ap", "psf"):
        dm = L.loc[f, f"m5_1h_{k}"] + L.loc[f, f"slope_{k}"] * np.log10(tm)
        r.update({f"{k}_med": round(np.median(dm), 2), f"{k}_16": round(np.percentile(dm, 16), 2),
                  f"{k}_84": round(np.percentile(dm, 84), 2), f"{k}_deep1pc": round(np.percentile(dm, 99), 2)})
    rows.append(r)
pd.DataFrame(rows).to_csv(out, index=False); print(pd.DataFrame(rows).to_string())
