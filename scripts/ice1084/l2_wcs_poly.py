"""Per 1084 L2: a cubic sky -> science-pixel polynomial (fitted to the gwcs on a 21 x 21 grid), the
exposure mid time, the CRDS flat file.  Shard k of n (SLURM array), then merge.

python -I l2_wcs_poly.py run   L2_DIR OUT --shard K --nshard N
python -I l2_wcs_poly.py merge OUT
"""
import sys, os, glob, re, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')


def design(u, v):
    return np.stack([np.ones_like(u), u, v, u * u, u * v, v * v, u ** 3, u * u * v, u * v * v, v ** 3], 1)


def tan(ra, dec, ra0, dec0):
    ra, dec, ra0, dec0 = map(np.radians, (ra, dec, ra0, dec0))
    c = np.sin(dec) * np.sin(dec0) + np.cos(dec) * np.cos(dec0) * np.cos(ra - ra0)
    xi = np.cos(dec) * np.sin(ra - ra0) / c
    eta = (np.sin(dec) * np.cos(dec0) - np.cos(dec) * np.sin(dec0) * np.cos(ra - ra0)) / c
    return np.degrees(xi) * 3600, np.degrees(eta) * 3600          # arcsec


def one(f):
    import asdf
    from astropy.time import Time
    with asdf.open(f, lazy_load=True, memmap=True) as a:
        me = a['roman']['meta']; w = me['wcs']
        g = np.linspace(0, 4087, 21); xx, yy = np.meshgrid(g, g); xx, yy = xx.ravel(), yy.ravel()
        ra, dec = w(xx, yy)
        ra0, dec0 = w(2043.5, 2043.5)
        u, v = tan(ra, dec, ra0, dec0)
        D = design(u / 1000, v / 1000)
        cx, *_ = np.linalg.lstsq(D, xx, rcond=None); cy, *_ = np.linalg.lstsq(D, yy, rcond=None)
        res = float(np.hypot(D @ cx - xx, D @ cy - yy).max())
        e = me['exposure']
        t0, t1 = Time(e['start_time']), Time(e['end_time'])
        m = re.match(r'r(\d{19})_(\d{4})_wfi(\d\d)_(f\d+)_cal', os.path.basename(f))
        return dict(file=os.path.basename(f), visit_id=m[1], exposure=int(m[2]), sca=int(m[3]),
                    filter=m[4].upper(), t_mid=(t0 + (t1 - t0) / 2).isot, ra0=float(ra0), dec0=float(dec0),
                    flat=os.path.basename(me['ref_file']['flat']), crds=me['ref_file']['crds']['context'],
                    fit_res_px=res, ra_min=float(ra.min()), ra_max=float(ra.max()),
                    dec_min=float(dec.min()), dec_max=float(dec.max()),
                    **{f'cx{i}': c for i, c in enumerate(cx)}, **{f'cy{i}': c for i, c in enumerate(cy)})


if __name__ == '__main__':
    cmd, out = sys.argv[1], sys.argv[-1] if sys.argv[1] == 'merge' else sys.argv[3]
    if cmd == 'merge':
        t = pd.concat([pd.read_parquet(p) for p in sorted(glob.glob(f'{out}/parts/*.parquet'))], ignore_index=True)
        t.to_parquet(f'{out}/l2_wcs_poly.parquet', index=False)
        print(len(t), 'L2; fit residual max', round(float(t.fit_res_px.max()), 4), 'px; contexts', t.crds.unique())
        sys.exit()
    l2 = sys.argv[2]; k = int(sys.argv[sys.argv.index('--shard') + 1]); n = int(sys.argv[sys.argv.index('--nshard') + 1])
    files = sorted(glob.glob(f'{l2}/r01084*_cal.asdf'))[k::n]
    rows = []
    for i, f in enumerate(files):
        try:
            rows.append(one(f))
        except Exception as ex:
            print('FAIL', f, ex, flush=True)
    os.makedirs(f'{out}/parts', exist_ok=True)
    pd.DataFrame(rows).to_parquet(f'{out}/parts/shard{k:03d}.parquet', index=False)
    print(f'shard {k}: {len(rows)} / {len(files)}')
