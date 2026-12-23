"""Per-source flat-strip x ice factor of one 1084 mosaic (epoch or deep), one SCA per task.

For every used input i of the mosaic (visit, exposure, SCA; weight w_i from mosaic_inputs.csv) and every
catalogue source inside it:
    F_i = P_v5(source SED, SCA, x_i, y_i, t_i) / ice_norm_i
        P_v5      : car-190 v5.1-rcs (constrained) band response relative to no ice, gray included
        ice_norm_i: CRDS flat's ice renormalisation (flat = P x L x ice_norm, L2 flux ~ 1/ice_norm)
The mosaic flux of a source is sum w_i S F_i / sum w_i, so  S = flux / <F>,  <F> = sum w F / sum w.
Parts hold the sums (sum w, sum wF, sum wP, sum w/ice, n) per source; merge adds the 18 SCAs.

SED: log F_nu linear in log lambda with the source's local slope at the band, from the deep v2 r5 fluxes
(neighbouring bands with S/N > 5; else a fit to all such bands; else flat F_nu); slope clipped to +-5.

python -I factors1084.py run   --task K --tasks TASKS.txt --wcs W.parquet --cat V2.parquet --flats FLATS.csv --out OUT
python -I factors1084.py merge --mosaic-key KEY --out OUT
"""
import argparse, os, sys, glob, json, time, importlib
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from l2_wcs_poly import design, tan

ROOT = '/mnt/smdc-rom-com-ops/rrn-ops/activities/car-190-rcs-spectro-trending/ice_response_model'
BANDS = ['F087', 'F106', 'F129', 'F158', 'F184']
LAM = np.array([869., 1056., 1293., 1577., 1842.])          # nm, approximate band centres


def load_v5(version):
    d = os.path.join(ROOT, version); sys.path.insert(0, d)
    rel = importlib.import_module('ice_response.release'); ph = importlib.import_module('ice_response.photometry')
    gr = importlib.import_module('ice_response.grid')
    m = rel.open_release(version, nuisance='constrained', extrapolate='allow')
    return m, ph.BandTool(m), gr


def slopes(cat, band):
    """d log10 F_nu / d log10 lambda at `band` per source."""
    F = np.stack([cat[f'flux_{b.lower()}_r5'].to_numpy(float) for b in BANDS], 1)
    E = np.stack([cat[f'flux_{b.lower()}_r5_err'].to_numpy(float) for b in BANDS], 1)
    ok = np.isfinite(F) & np.isfinite(E) & (F > 5 * E) & (F > 0)
    lf = np.where(ok, np.log10(np.where(F > 0, F, 1)), np.nan); ll = np.log10(LAM)
    j = BANDS.index(band)
    lo, hi = max(j - 1, 0), min(j + 1, 4)
    s = (lf[:, hi] - lf[:, lo]) / (ll[hi] - ll[lo])
    bad = ~np.isfinite(s)
    if bad.any():                                    # fit all good bands
        x = np.where(ok, ll[None, :], np.nan); y = lf
        n = ok.sum(1); xm = np.nanmean(x, 1); ym = np.nanmean(y, 1)
        with np.errstate(invalid='ignore', divide='ignore'):
            sf = np.nansum((x - xm[:, None]) * (y - ym[:, None]), 1) / np.nansum((x - xm[:, None]) ** 2, 1)
        s[bad] = np.where(n[bad] >= 2, sf[bad], 0.0)
    return np.clip(np.nan_to_num(s), -5, 5)


def run(a):
    task = open(a.tasks).read().split()[a.task]          # "<mosaic_dir>:<sca>"
    mdir, sca = task.rsplit(':', 1); sca = int(sca)
    key = mdir.rstrip('/').replace('/', '_').split('mrizzo_01084_')[-1]
    band = [b for b in BANDS if f'filter_{b}_' in mdir][0]
    inp = pd.read_csv(f'{mdir}/mosaic_inputs.csv', dtype={'visit_id': str})
    inp = inp[inp.used.astype(bool) & (inp.in_sca == sca)]
    w = pd.read_parquet(a.wcs); w = w[(w.sca == sca) & (w['filter'] == band)]
    inp = inp.merge(w, on=['visit_id', 'exposure'], how='left', validate='1:1')
    assert inp.file.notna().all(), f'{inp.file.isna().sum()} inputs without an L2'
    fl = pd.read_csv(a.flats); fl = fl[(fl.sca == sca) & (fl['filter'] == band)].set_index('file').ice_norm
    inp['ice_norm'] = inp.flat.map(fl)
    assert inp.ice_norm.notna().all(), 'flat not in flat_medians: ' + str(inp.flat[inp.ice_norm.isna()].unique())
    cat = pd.read_parquet(a.cat, columns=['id', 'ra', 'dec'] + [f'flux_{b.lower()}_r5{e}' for b in BANDS for e in ('', '_err')])
    slope = slopes(cat, band)
    m, bt, gr = load_v5(a.version)
    ea = bt.effective_area(sca); lo, hi = ea.support(band)
    lam = bt.lam[(bt.lam >= lo) & (bt.lam <= hi)]; A = ea.at(band, lam); ll = np.log10(lam / LAM[BANDS.index(band)])
    ra, dec = cat.ra.to_numpy(), cat.dec.to_numpy()
    N = len(cat); acc = {k: np.zeros(N) for k in ('sw', 'swF', 'swP', 'swI', 'swPf', 'n')}
    t0 = time.time(); nbad = 0
    for _, r in inp.iterrows():
        dra = 0.02 / np.cos(np.radians(r.dec0))
        k = np.flatnonzero((ra > r.ra_min - dra) & (ra < r.ra_max + dra) & (dec > r.dec_min - 0.02) & (dec < r.dec_max + 0.02))
        u, v = tan(ra[k], dec[k], r.ra0, r.dec0); D = design(u / 1000, v / 1000)
        x = D @ r[[f'cx{i}' for i in range(10)]].to_numpy(float); y = D @ r[[f'cy{i}' for i in range(10)]].to_numpy(float)
        on = (x >= 0) & (x <= 4087) & (y >= 0) & (y <= 4087); k, x, y = k[on], x[on], y[on]
        if not k.size:
            continue
        xf, yf = gr.science_to_full(x, y)
        rep = m.native.reportable[m.superpixel(np.full(x.size, sca), xf, yf)]     # model's own quality mask
        nbad += int((~rep).sum()); k, x, y, xf, yf = k[rep], x[rep], y[rep], xf[rep], yf[rep]
        if not k.size:
            continue
        Wt = 10.0 ** (slope[k, None] * ll[None, :]) / lam[None, :] * A[None, :]   # photons x area
        Wf = (A / lam)[None, :]
        P = np.empty(k.size); Pf = np.empty(k.size)
        for c in range(0, k.size, 20000):
            s = slice(c, c + 20000)
            R = m.response(np.full(x[s].size, sca), xf[s], yf[s], [r.t_mid], lam, gray=True)[:, 0, :]
            P[s] = (R * Wt[s]).sum(1) / Wt[s].sum(1); Pf[s] = (R * Wf).sum(1) / Wf.sum(1)
        wi = r.weight
        np.add.at(acc['sw'], k, wi); np.add.at(acc['swF'], k, wi * P / r.ice_norm); np.add.at(acc['swP'], k, wi * P)
        np.add.at(acc['swI'], k, wi / r.ice_norm); np.add.at(acc['swPf'], k, wi * Pf); np.add.at(acc['n'], k, 1)
    hit = acc['n'] > 0
    o = pd.DataFrame({'id': cat.id.to_numpy()[hit], **{k: v[hit] for k, v in acc.items()}})
    o['slope'] = slope[hit]
    os.makedirs(f'{a.out}/{key}/parts', exist_ok=True)
    o.to_parquet(f'{a.out}/{key}/parts/sca{sca:02d}.parquet', index=False)
    json.dump(dict(mosaic=mdir, band=band, version=a.version, n_inputs=len(inp),
                   n_unreportable=nbad, ice_norm=sorted(inp.ice_norm.round(5).unique().tolist()), flats=sorted(inp.flat.unique())),
              open(f'{a.out}/{key}/parts/sca{sca:02d}.json', 'w'), indent=1)
    print(f'{key} SCA {sca}: {len(inp)} inputs, {hit.sum()} sources, {nbad} unreportable contributions dropped, {time.time() - t0:.0f} s', flush=True)


def merge(a):
    d = f'{a.out}/{a.mosaic_key}'
    t = pd.concat([pd.read_parquet(p) for p in sorted(glob.glob(f'{d}/parts/sca*.parquet'))])
    g = t.groupby('id').sum(numeric_only=True)
    sl = t.groupby('id').slope.first()
    o = pd.DataFrame({'F': g.swF / g.sw, 'P': g.swP / g.sw, 'inv_ice_norm': g.swI / g.sw,
                      'P_flat_sed': g.swPf / g.sw, 'n_inputs': g.n.astype(int), 'slope': sl}).reset_index()
    o['dmag'] = 2.5 * np.log10(o.F)               # corrected mag = mag + dmag
    o.to_parquet(f'{d}/factors.parquet', index=False)
    print(a.mosaic_key, len(o), 'sources; dmag median', round(float(o.dmag.median()), 4),
          'p5/p95', np.round(o.dmag.quantile([.05, .95]).to_numpy(), 4))


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('cmd', choices=['run', 'merge'])
    p.add_argument('--task', type=int); p.add_argument('--tasks'); p.add_argument('--wcs'); p.add_argument('--cat')
    p.add_argument('--flats'); p.add_argument('--version', default='v5.1-rcs'); p.add_argument('--mosaic-key')
    p.add_argument('--out', required=True)
    a = p.parse_args(); run(a) if a.cmd == 'run' else merge(a)
