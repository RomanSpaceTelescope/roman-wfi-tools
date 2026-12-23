"""v5 (from v4): one fill radius per star = smallest r_in of its group, model faded over
0.4-1 of it; pixels between that and the image's own r_in (saturated here) = local sky, JUMP_DET
(real pixels of other exposures win); local sky added (median of halo-subtracted ring r_in..1.2 r_in).
v4 docstring follows.
v4: fill saturated cores with a HALO-FREE STPSF star, so the image stays halo-subtracted.
v2 added STPSF out to 3 r_in: its own wings made a synthetic halo. v3 put the real halo back. v4:
  model = F * (STPSF - its smooth radial halo), the radial halo = azimuthal median of STPSF in
          radial bins, faded in from 0 at r < 8 px to 1 at r > 20 px (the PSF core stays, the halo
          goes, spikes stay because a median ignores them), then the whole model faded to 0
          from 0.8 r_in to r_in (outside r_in the data are halo AND spike subtracted by roman_halo).
  F  = the group flux of each star (median over its images) from v2's stpsf_core_v2.csv.
  OUT = halo-subtracted data, core r < r_in replaced by the model.  DISPLAY ONLY.

    python scripts/halo1089/stpsf_core_v4.py HALO_DIR V2_CSV OUT_DIR [--fov 1201]
"""
import argparse, csv, glob, os
import numpy as np
from stpsf_core_v2 import stpsf_image, place, SATURATED, DO_NOT_USE, JUMP_DET


def halo_free(Pw, rr):
    edges = np.arange(0, rr.max() + 2, 2.0)
    idx = np.digitize(rr.ravel(), edges) - 1
    prof = np.zeros(len(edges))
    for i in np.unique(idx):
        prof[i] = np.median(Pw.ravel()[idx == i])
    smooth = np.interp(rr, edges + 1.0, prof)
    s = np.clip((rr - 8) / 12, 0, 1)
    return Pw - s * smooth


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('halo_dir'); ap.add_argument('v2_csv'); ap.add_argument('out_dir')
    ap.add_argument('--fov', type=int, default=1201)
    a = ap.parse_args()
    import roman_datamodels as rdm
    os.makedirs(a.out_dir, exist_ok=True)
    stars = {}; rmin = {}
    with open(a.v2_csv) as fh:
        for r in csv.DictReader(fh):
            stars.setdefault(r['file'], []).append(r)
            rmin[r['group']] = min(rmin.get(r['group'], 1e9), float(r['r_in']))
    rows = []
    for path in sorted(glob.glob(os.path.join(a.halo_dir, 'r*_cal.asdf'))):
        name = os.path.basename(path); out = os.path.join(a.out_dir, name)
        if os.path.exists(out):
            continue
        if name not in stars:
            os.symlink(os.path.abspath(path), out); continue
        dm = rdm.open(path); data = np.array(dm.data, np.float32); dq = np.array(dm.dq, np.uint32)
        filt = name.split('_')[3]; sca = int(name.split('_')[2][3:])
        for s in stars[name]:
            x, y, r_in, F = float(s['x']), float(s['y']), float(s['r_in']), float(s['flux_used'])
            if not np.isfinite(F):
                continue
            Pw, (y1, y2, x1, x2) = place(stpsf_image(filt, sca, x, y, a.fov), x, y, a.fov)
            Y, X = np.mgrid[y1:y2, x1:x2]; rr = np.hypot(X - x, Y - y)
            M = F * halo_free(Pw, rr)
            r_use = rmin[s['group']]
            t = np.clip((rr - 0.4 * r_use) / (0.6 * r_use), 0, 1); w = 1 - t * t * (3 - 2 * t)
            core = rr < r_in
            sub = data[y1:y2, x1:x2]
            ring = (rr >= r_in) & (rr < 1.2 * r_in) & np.isfinite(sub) & ((dq[y1:y2, x1:x2] & (SATURATED | DO_NOT_USE)) == 0)
            sky = float(np.median(sub[ring])) if ring.sum() > 50 else 0.0
            sub[core] = (sky + M[core] * w[core]).astype(np.float32)
            q = dq[y1:y2, x1:x2]
            q[core] = (q[core] & ~np.uint32(SATURATED | DO_NOT_USE)) | np.uint32(JUMP_DET)
            rows.append(dict(file=name, star=s['star'], x=x, y=y, r_in=r_in, r_use=r_use, sky=sky, flux_used=F,
                             model_at_r_in=float(np.median(M[(rr > 0.95 * r_in) & core]))))
            print(f'{name}: star {s["star"]} ({x:.0f},{y:.0f}) r_in {r_in:.0f} F {F:.3g} '
                  f'r_use {r_use:.0f} sky {sky:.3g} halo-free model at r_in {rows[-1]["model_at_r_in"]:.3g} DN/s', flush=True)
        dm.data = data; dm.dq = dq; dm.save(out); dm.close()
    if rows:
        with open(os.path.join(a.out_dir, 'stpsf_core_v5.csv'), 'w', newline='') as fh:
            wr = csv.DictWriter(fh, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)


if __name__ == '__main__':
    main()
