"""Halo-subtracted copies of L2 _cal.asdf files, for roman-mosaic --l2-dir.

    python scripts/halo1089/halo_l2.py IN_DIR OUT_DIR [--extent 60 --r-max 3000]

For every r*_cal.asdf in IN_DIR (recursive): run roman_halo.remove_halos on
data/dq, write data - model to OUT_DIR/<same name>. Core pixels (inside the
modelled inner radius, NaN in CLEAN) get data = 0 and DQ |= DO_NOT_USE, so the
mosaic takes them from other exposures or leaves them to --clean's core fill.
The halo model also goes to OUT_DIR/models/<tag>_halo.fits (MODEL, MASK) for
the diagnostics, and halo_stars.csv collects every modelled star.
"""
import argparse, csv, glob, os, sys, time
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..'))
import roman_halo

DO_NOT_USE = 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('in_dir'); ap.add_argument('out_dir')
    ap.add_argument('--extent', type=float, default=60.0)
    ap.add_argument('--r-max', type=float, default=3000.0)
    ap.add_argument('--min-sat', type=int, default=4)
    ap.add_argument('--workers', type=int, default=1)
    a = ap.parse_args()
    import roman_datamodels as rdm
    from astropy.io import fits
    os.makedirs(os.path.join(a.out_dir, 'models'), exist_ok=True)
    files = sorted(glob.glob(os.path.join(a.in_dir, '**', 'r*_cal.asdf'), recursive=True))
    print(f'{len(files)} L2 files', flush=True)
    cfg = dict(extent=a.extent, r_max=a.r_max, min_sat=a.min_sat)
    todo = [f for f in files if not os.path.exists(os.path.join(a.out_dir, os.path.basename(f)))]
    from concurrent.futures import ProcessPoolExecutor
    rows = []
    with ProcessPoolExecutor(a.workers) as ex:
        for r in ex.map(one, todo, [a.out_dir] * len(todo), [cfg] * len(todo)):
            rows += r
    write_rows(a.out_dir, rows)


def one(f, out_dir, cfg):
    import roman_datamodels as rdm
    from astropy.io import fits
    rows = []
    if True:
        name = os.path.basename(f)
        out = os.path.join(out_dir, name)
        t0 = time.time()
        dm = rdm.open(f)
        data = np.array(dm.data, np.float32)
        dq = np.array(dm.dq, np.uint32)
        res = roman_halo.remove_halos(data, dq, cfg)
        core = ~np.isfinite(res['clean']) & np.isfinite(data)
        clean = np.where(core, 0.0, res['clean']).astype(np.float32)
        dm.data = clean
        dm.dq = (dq | np.where(core, DO_NOT_USE, 0)).astype(dq.dtype)
        dm.save(out)
        dm.close()
        tag = name.replace('_cal.asdf', '')
        fits.HDUList([fits.PrimaryHDU(),
                      fits.ImageHDU(res['model'], name='MODEL'),
                      fits.ImageHDU(res['mask'], name='MASK')]).writeto(
            os.path.join(out_dir, 'models', f'{tag}_halo.fits'), overwrite=True)
        for s in res['stars']:
            if s is None:
                continue
            rows.append(dict(file=name, star=s['star'], x=round(s['x'], 2), y=round(s['y'], 2),
                             n_sat=s['n_sat'], r_in=s.get('r_in'), r_cap=s.get('r_cap'),
                             r_halo=s.get('r_halo')))
        print(f'{name}: {sum(s is not None for s in res["stars"])} stars, '
              f'{core.sum()} core px, max model {res["model"].max():.1f} DN/s, '
              f'{time.time() - t0:.0f} s', flush=True)
    return rows


def write_rows(out_dir, rows):
    if rows:
        p = os.path.join(out_dir, 'halo_stars.csv')
        new = not os.path.exists(p)
        with open(p, 'a', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            if new:
                w.writeheader()
            w.writerows(rows)


if __name__ == '__main__':
    main()
