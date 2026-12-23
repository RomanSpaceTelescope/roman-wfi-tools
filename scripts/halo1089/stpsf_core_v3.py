"""v3: STPSF only inside the saturated core, joined to the star's own halo model at r_in.
v2 (stpsf_core_v2.py) put STPSF out to 3 r_in on top of halo-subtracted data: a disc edge at 3 r_in
and a profile 2x off (STPSF has no scattered light). v3 instead, per image and star:
  OUT = halo-subtracted data + HALO MODEL (the star's empirical light, halo_l2/models/*_halo.fits)
        + inside r_in: k * STPSF, with k fitted so k*STPSF = halo model on the ring r_in..1.2 r_in
          (continuity, not a fit to data), blended (smoothstep) from STPSF to halo model over r_in..1.3 r_in.
Outside the blend this is the raw image with the halo replaced by its smooth model: no edge.
Use with --sky overlap (the halo is back in, it breaks overlap-gain).  DISPLAY ONLY.

    python scripts/halo1089/stpsf_core_v3.py RAW_DIR HALO_DIR OUT_DIR [--min-sat 5000] [--fov 1201]
"""
import argparse, csv, glob, os
import numpy as np
from astropy.io import fits
from stpsf_core_v2 import stpsf_image, place, SATURATED, DO_NOT_USE, JUMP_DET


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('raw_dir'); ap.add_argument('halo_dir'); ap.add_argument('out_dir')
    ap.add_argument('--min-sat', type=int, default=5000)
    ap.add_argument('--fov', type=int, default=1201)
    a = ap.parse_args()
    import roman_datamodels as rdm
    os.makedirs(a.out_dir, exist_ok=True)
    stars = {}
    with open(os.path.join(a.halo_dir, 'halo_stars.csv')) as fh:
        for r in csv.DictReader(fh):
            if int(r['n_sat']) >= a.min_sat and r['r_in'] not in ('', 'None'):
                stars.setdefault(r['file'], []).append(r)
    rows = []
    for path in sorted(glob.glob(os.path.join(a.halo_dir, 'r*_cal.asdf'))):
        name = os.path.basename(path); out = os.path.join(a.out_dir, name)
        if os.path.exists(out):
            continue
        mpath = os.path.join(a.halo_dir, 'models', name.replace('_cal.asdf', '_halo.fits'))
        if not os.path.exists(mpath):          # no halo was modelled: unchanged
            os.symlink(os.path.abspath(path), out); continue
        H = fits.getdata(mpath, 'MODEL').astype(np.float32); H[~np.isfinite(H)] = 0
        dm = rdm.open(path); data = np.array(dm.data, np.float32); dq = np.array(dm.dq, np.uint32)
        good = np.isfinite(data)
        data[good] += H[good]                  # put the star's smooth light back
        filt = name.split('_')[3]; sca = int(name.split('_')[2][3:])
        for s in stars.get(name, []):
            x, y, r_in = float(s['x']), float(s['y']), float(s['r_in'])
            Pw, (y1, y2, x1, x2) = place(stpsf_image(filt, sca, x, y, a.fov), x, y, a.fov)
            Y, X = np.mgrid[y1:y2, x1:x2]; rr = np.hypot(X - x, Y - y)
            Hs = H[y1:y2, x1:x2]
            ring = (rr >= r_in) & (rr < 1.2 * r_in) & (Pw > 0) & (Hs > 0)
            if ring.sum() < 50:
                print(f'{name}: star {s["star"]}: no halo model on the ring, skipped', flush=True); continue
            k = float(np.median(Hs[ring] / Pw[ring]))
            t = np.clip((rr - r_in) / (0.3 * r_in), 0, 1); w = 1 - t * t * (3 - 2 * t)   # 1 in core -> 0 at 1.3 r_in
            sub = data[y1:y2, x1:x2]
            core = rr < r_in
            sub[core] = 0.0
            sub[core] += (k * Pw[core]).astype(np.float32)
            bl = (~core) & (w > 0) & np.isfinite(sub)
            sub[bl] += (w[bl] * (k * Pw[bl] - Hs[bl])).astype(np.float32)   # STPSF -> halo model
            q = dq[y1:y2, x1:x2]
            q[core] = (q[core] & ~np.uint32(SATURATED | DO_NOT_USE)) | np.uint32(JUMP_DET)
            rows.append(dict(file=name, star=s['star'], x=x, y=y, r_in=r_in, n_sat=s['n_sat'], k=k,
                             ring_scatter=round(float(1.4826 * np.median(np.abs(k * Pw[ring] / Hs[ring] - 1))), 3)))
            print(f'{name}: star {s["star"]} r_in {r_in:.0f} k {k:.4g}', flush=True)
        dm.data = data; dm.dq = dq; dm.save(out); dm.close()
        print(f'{name}: written', flush=True)
    if rows:
        with open(os.path.join(a.out_dir, 'stpsf_core_v3.csv'), 'w', newline='') as fh:
            wr = csv.DictWriter(fh, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)


if __name__ == '__main__':
    main()
