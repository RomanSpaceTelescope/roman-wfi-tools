"""Pick cutout centres for the catalogue figure where every visible source is in the catalogue.
For candidate centres (150 px lattice) in tiles with F158 > 10 h, all three bands covered:
  * unmatched = peaks of the F158 image smoothed with a σ = 1.5 px Gaussian, > 6σ above the sky, more than 3 px from every
    catalogue position (any class, including sources centred outside the box);
  * edge = catalogue sources brighter than F158 = 23 or with σ_maj > 6 px whose centre is outside the box but within 3σ_maj of it;
  * big  = galaxies with σ_maj > 10 px inside (they dominate the panel);
  * spread = number of 1-mag bins (21–29) with a galaxy, n_gal.
Keep unmatched = 0, edge = 0, big = 0, no star brighter than F158 = 20 within 300 px; rank by spread then n_gal.
Writes a CSV of the best 12 (x, y, scores) and prints the top 2 as --centres.
Usage: python pick_cutouts.py MOSAIC_ROOT V2_CAT OUT.csv [--size 20]"""
import sys, argparse, numpy as np, pandas as pd
from astropy.io import fits
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
ap = argparse.ArgumentParser(); [ap.add_argument(k) for k in ('mosaic', 'cat', 'out')]; ap.add_argument('--size', type=float, default=20.0)
a = ap.parse_args(); TS = 4096; H = int(round(a.size / 0.11 / 2))
c = pd.read_parquet(a.cat, columns=['x_mosaic', 'y_mosaic', 'class_v2', 'det_class', 'mag_f158_best', 'semimajor_axis', 'ad_sig_maj',
                                    'texp_f158', 'nexp_f106', 'nexp_f184', 'streak'])
c['smaj'] = np.where(c.det_class == 'extended', c.semimajor_axis, c.ad_sig_maj)
tree = cKDTree(c[['x_mosaic', 'y_mosaic']].values)
bright = c[(c.class_v2.isin(['star', 'bright_star'])) & (c.mag_f158_best < 20)][['x_mosaic', 'y_mosaic']].values; bt = cKDTree(bright)
deep = c[(c.texp_f158 > 10 * 3600) & (c.nexp_f106 > 0) & (c.nexp_f184 > 0)]
tiles = deep.assign(t=(deep.x_mosaic // TS).astype(int) * 100 + (deep.y_mosaic // TS).astype(int)).t.value_counts()
tiles = [t for t, n in tiles.items() if n > 3000]
rows = []
for t in tiles:
    tx, ty = (t // 100) * TS, (t % 100) * TS; name = f'x{t // 100:02d}y{t % 100:02d}'
    with fits.open(f'{a.mosaic}/filter_F158_n213/tiles/filter_F158_n213_{name}.fits', memmap=True) as h:
        img = h[0].data.astype(float); ne = h['NEXP'].data
    v = img[::9, ::9][np.isfinite(img[::9, ::9])]
    for _ in range(4):
        m, sd = np.median(v), 1.4826 * np.median(np.abs(v - np.median(v))); v = v[np.abs(v - m) < 3 * sd]
    sm = ndi.gaussian_filter(np.nan_to_num(img - m), 1.5); ssd = 1.4826 * np.median(np.abs(sm[::9, ::9]))
    pk = (sm == ndi.maximum_filter(sm, 5)) & (sm > 6 * ssd)
    for x in range(tx + 300, tx + TS - 300, 150):
        for y in range(ty + 300, ty + TS - 300, 150):
            if (ne[y - ty - H:y - ty + H, x - tx - H:x - tx + H] <= 0).any(): continue
            if len(bright) and bt.query([x, y])[0] < 300: continue
            py, px = np.nonzero(pk[y - ty - H + 3:y - ty + H - 3, x - tx - H + 3:x - tx + H - 3])
            px = px + x - H + 3; py = py + y - H + 3
            d, _ = tree.query(np.column_stack([px, py])) if len(px) else (np.array([]), None)
            unm = int((d > 3).sum())
            box = c.iloc[tree.query_ball_point([x, y], 1.6 * H)]
            inside = (np.abs(box.x_mosaic - x) < H) & (np.abs(box.y_mosaic - y) < H)
            dx = np.maximum(np.abs(box.x_mosaic - x) - H, 0); dy = np.maximum(np.abs(box.y_mosaic - y) - H, 0)
            edge = int((~inside & ((box.mag_f158_best < 23) | (box.smaj > 6)) & (np.hypot(dx, dy) < 3 * box.smaj.fillna(1))).sum())
            gal = box[inside & (box.class_v2 == 'galaxy') & ~box.streak.fillna(False)]
            big = int((gal.smaj > 10).sum())
            spread = len(np.unique(np.clip(np.floor(gal.mag_f158_best.dropna()), 21, 29)))
            rows.append(dict(tile=name, x=x, y=y, unmatched=unm, edge=edge, big=big, spread=spread, n_gal=len(gal),
                             n_compact=int((inside & (box.class_v2 == 'compact')).sum()), n_streak=int((inside & box.streak.fillna(False)).sum()),
                             t_h=float(box.texp_f158[inside].median() / 3600)))
    print(name, len(rows), flush=True)
r = pd.DataFrame(rows)
g = r[(r.unmatched == 0) & (r.edge == 0) & (r.big == 0) & (r.n_streak == 0)].sort_values(['spread', 'n_gal'], ascending=False)
print(f'{len(r)} candidates, {len(g)} clean'); print(g.head(12).to_string())
# the top 2 from different tiles
best = g.drop_duplicates('tile').head(2)
g.head(12).to_csv(a.out, index=False)
print('--centres', ';'.join(f'{x},{y}' for x, y in zip(best.x, best.y)))
