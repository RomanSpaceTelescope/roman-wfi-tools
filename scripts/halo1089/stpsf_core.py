"""Replace big saturated cores by a scaled STPSF model, image by image (after halo_l2.py).

    python scripts/halo1089/stpsf_core.py RAW_DIR HALO_DIR OUT_DIR [--min-sat 5000] [--fov 1201]

For each star in HALO_DIR/halo_stars.csv with n_sat >= --min-sat:
  1. STPSF for that filter, SCA (WFI{NN}) and detector position, detector-sampled (DET_DIST),
     --fov px square, oversample 2, shifted to the star's sub-pixel centre.
  2. Flux = median of (raw - sky) / PSF on the ring r_in .. r_in + max(20, 0.3 r_in) of good raw
     pixels (the first unsaturated wing). A median of ratios is robust to spikes and neighbours.
  3. OUT = halo-subtracted image + flux * PSF * w, where w = 1 inside r_in and tapers smoothly
     to 0 at 1.5 r_in: the empirical halo stays removed, the core is a real-looking PSF core
     (spikes at this exposure's angle). Filled core pixels: DO_NOT_USE/SATURATED cleared,
     JUMP_DET set (tie-break class, as roman_clean: a real pixel in any other exposure wins).
Files without such a star are linked unchanged. Writes OUT_DIR/stpsf_core.csv.
THE FILLED CORE IS A MODEL: display only, no photometry.
"""
import argparse, csv, glob, os, sys, time
import numpy as np

SATURATED, DO_NOT_USE, JUMP_DET = 2, 1, 4


def stpsf_image(filt, sca, x, y, fov):
    import stpsf
    w = stpsf.roman.WFI()
    w.filter = filt.upper(); w.detector = f'WFI{sca:02d}'
    w.detector_position = (float(np.clip(x, 4, 4083)), float(np.clip(y, 4, 4083)))
    h = w.calc_psf(fov_pixels=fov, oversample=2)
    ext = 'DET_DIST' if 'DET_DIST' in [e.name for e in h] else 'DET_SAMP'
    return h[ext].data.astype(np.float64)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('raw_dir'); ap.add_argument('halo_dir'); ap.add_argument('out_dir')
    ap.add_argument('--min-sat', type=int, default=5000)
    ap.add_argument('--fov', type=int, default=1201)
    a = ap.parse_args()
    import roman_datamodels as rdm
    from scipy.ndimage import shift as ndshift
    os.makedirs(a.out_dir, exist_ok=True)
    stars = {}
    with open(os.path.join(a.halo_dir, 'halo_stars.csv')) as fh:
        for r in csv.DictReader(fh):
            if int(r['n_sat']) >= a.min_sat and r['r_in'] not in ('', 'None'):
                stars.setdefault(r['file'], []).append(r)
    raw = {os.path.basename(p): p for p in glob.glob(os.path.join(a.raw_dir, '**', 'r*_cal.asdf'), recursive=True)}
    rows = []
    for name in sorted(glob.glob(os.path.join(a.halo_dir, 'r*_cal.asdf'))):
        name = os.path.basename(name)
        out = os.path.join(a.out_dir, name)
        if os.path.exists(out):
            continue
        if name not in stars:
            os.symlink(os.path.abspath(os.path.join(a.halo_dir, name)), out)
            continue
        t0 = time.time()
        filt = name.split('_')[3]; sca = int(name.split('_')[2][3:])
        dr = rdm.open(raw[name]); d0 = np.array(dr.data, np.float64); dq0 = np.array(dr.dq, np.uint32); dr.close()
        dm = rdm.open(os.path.join(a.halo_dir, name))
        data = np.array(dm.data, np.float32); dq = np.array(dm.dq, np.uint32)
        good0 = np.isfinite(d0) & ((dq0 & (SATURATED | DO_NOT_USE)) == 0)
        sky = float(np.median(d0[good0][::50]))
        H = a.fov // 2
        for s in stars[name]:
            x, y, r_in = float(s['x']), float(s['y']), float(s['r_in'])
            P = stpsf_image(filt, sca, x, y, a.fov)
            cy, cx = np.unravel_index(np.argmax(P), P.shape)
            # put the PSF peak at the star's sub-pixel centre in a window [y0:y0+fov, x0:x0+fov]
            ix, iy = int(round(x)), int(round(y))
            P = ndshift(P, (H - cy + (y - iy), H - cx + (x - ix)), order=1, mode='constant')
            ya, xa = iy - H, ix - H
            y1, y2 = max(0, ya), min(4088, ya + a.fov); x1, x2 = max(0, xa), min(4088, xa + a.fov)
            Pw = P[y1 - ya:y2 - ya, x1 - xa:x2 - xa]
            Y, X = np.mgrid[y1:y2, x1:x2]; r = np.hypot(X - x, Y - y)
            ring = (r >= r_in) & (r < r_in + max(20.0, 0.3 * r_in)) & good0[y1:y2, x1:x2] & (Pw > 0)
            ratio = (d0[y1:y2, x1:x2][ring] - sky) / Pw[ring]
            flux = float(np.median(ratio)) if ring.sum() > 50 else np.nan
            if not np.isfinite(flux) or flux <= 0:
                rows.append(dict(file=name, x=x, y=y, n_sat=s['n_sat'], r_in=r_in, flux=flux, ok=False)); continue
            t = np.clip((r - r_in) / (0.5 * r_in), 0, 1); w = 1 - t * t * (3 - 2 * t)
            core = r < r_in
            sub = data[y1:y2, x1:x2]
            sub[core] = 0.0                      # halo_l2 put 0 there
            sub += (flux * Pw * w).astype(np.float32)
            q = dq[y1:y2, x1:x2]
            q[core] = (q[core] & ~np.uint32(SATURATED | DO_NOT_USE)) | np.uint32(JUMP_DET)
            # ring scatter of the model fit (how well STPSF's wing shape matches the data)
            mad = float(1.4826 * np.median(np.abs(ratio / flux - 1)))
            rows.append(dict(file=name, x=x, y=y, n_sat=s['n_sat'], r_in=r_in, flux=flux,
                             ring_px=int(ring.sum()), ring_mad=round(mad, 3), ok=True))
            print(f'{name}: star ({x:.0f},{y:.0f}) n_sat {s["n_sat"]} r_in {r_in:.0f} flux {flux:.4g} '
                  f'ring MAD {mad:.2f}', flush=True)
        dm.data = data; dm.dq = dq; dm.save(out); dm.close()
        print(f'{name}: {time.time() - t0:.0f} s', flush=True)
    if rows:
        with open(os.path.join(a.out_dir, 'stpsf_core.csv'), 'w', newline='') as fh:
            wr = csv.DictWriter(fh, fieldnames=sorted({k for r in rows for k in r})); wr.writeheader(); wr.writerows(rows)


if __name__ == '__main__':
    main()
