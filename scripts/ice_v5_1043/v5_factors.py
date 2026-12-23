"""SED-based v5 ice factors for every 1043 detection of one SCA (or merge the parts).

Uses the car-190 release's OWN library (ice_response/: reader, effective areas, frames),
loaded from the release folder, and our per-star BOSZ SEDs (roman-seds npz, logfnu on lam_um).

  factor   = sum_l w_il P_il / sum_l w_il      (P = response relative to no ice, gray included)
  w_il     = N_l(star i) * A_l(filter, SCA)    (photons per nm x SCA-mean effective area)
  factor_flat_sed: same with a flat-F_nu SED (SED sensitivity check)

Detections (keys, x, y, t_mid) = the v4 factor table of the reprocessing, so v3/v4/v5 are
evaluated on exactly the same 19.0 M detections.

python -I v5_factors.py run   --version v5 --keys V4FACTORS --seds SEDS --sca N --out DIR
python -I v5_factors.py merge --out DIR
"""
import argparse, glob, importlib, json, os, sys, time
import numpy as np
import pandas as pd

ROOT = '/mnt/smdc-rom-com-ops/rrn-ops/activities/car-190-rcs-spectro-trending/ice_response_model'


def load_lib(version):
    d = os.path.join(ROOT, version)
    sys.path.insert(0, d)
    for k in [k for k in sys.modules if k == 'ice_response' or k.startswith('ice_response.')]:
        sys.modules.pop(k)
    lib = {n: importlib.import_module(f'ice_response.{n}') for n in ('release', 'photometry', 'grid')}
    assert os.path.dirname(lib['release'].__file__).startswith(d), lib['release'].__file__
    return lib, d


def sed_table(path):
    z = np.load(path, allow_pickle=True)
    lf = z['logfnu'].astype(float)
    x = np.arange(lf.shape[1])
    for i in np.flatnonzero((~np.isfinite(lf)).any(1)):        # fill template gaps along lambda
        ok = np.isfinite(lf[i])
        lf[i] = np.interp(x, x[ok], lf[i, ok]) if ok.any() else 0.0
    idx = {s: i for i, s in enumerate(z['roman_source_id'])}
    return z['lam_um'] * 1e3, lf, idx, np.nanmedian(lf, 0)


def run(a):
    lib, d = load_lib(a.version)
    m = lib['release'].open_release(a.version, nuisance=a.nuisance, extrapolate='allow')
    bt = lib['photometry'].BandTool(m)
    ea = bt.effective_area(a.sca)
    lam_sed, lf, idx, lf_med = sed_table(a.seds)
    k = pd.read_parquet(a.keys, columns=['roman_source_id', 'exp_label', 'filter', 'sca', 'x', 'y', 't_mid'],
                        filters=[('sca', '==', a.sca)])
    print(f'[v5] {a.version}/{a.nuisance} SCA {a.sca}: {len(k)} detections, '
          f'{k.exp_label.nunique()} exposures', flush=True)
    lo_m, hi_m = bt.lam[0], bt.lam[-1]
    out = []
    t0 = time.time()
    for (filt, lab), g in k.groupby(['filter', 'exp_label'], sort=True):
        F = filt.upper()
        lo, hi = ea.support(F)
        lam = bt.lam[(bt.lam >= max(lo, lo_m)) & (bt.lam <= min(hi, hi_m))]
        A = ea.at(F, lam)
        rows = np.array([idx.get(s, -1) for s in g.roman_source_id])
        L = np.where(rows[:, None] >= 0, lf[np.maximum(rows, 0)], lf_med[None, :])
        xl, xs = np.log(lam), np.log(lam_sed)
        logf = np.array([np.interp(xl, xs, r) for r in L])
        logf -= logf[:, [lam.size // 2]]
        nph = 10.0 ** logf / lam[None, :]                  # photons / nm  ~  F_nu / lambda
        W = nph * A[None, :]
        Wf = (1.0 / lam * A)[None, :].repeat(len(g), 0)
        xf, yf = lib['grid'].science_to_full(g.x.to_numpy(), g.y.to_numpy())
        s = g.sca.to_numpy()
        t = g.t_mid.to_numpy().astype(str)
        P = m.response(s, xf, yf, [t[0]], lam, gray=True)[:, 0, :]       # one time per exposure
        f = np.sum(W * P, 1) / np.sum(W, 1)
        ff = np.sum(Wf * P, 1) / np.sum(Wf, 1)
        dnm = m.thickness(s, xf, yf, [t[0]])[:, 0]
        o = g[['roman_source_id', 'exp_label', 'filter', 'sca', 'x', 'y']].copy()
        o['factor'] = f; o['factor_flat_sed'] = ff; o['d_nm'] = dnm
        o['sed'] = np.where(rows >= 0, 'star', 'median')
        out.append(o)
    o = pd.concat(out, ignore_index=True)
    last = getattr(m.native, 't_last_utc', None) if hasattr(m, 'native') else None
    os.makedirs(os.path.join(a.out, 'parts'), exist_ok=True)
    o.to_parquet(os.path.join(a.out, 'parts', f'sca{a.sca:02d}.parquet'), index=False)
    print(f'[v5] done {time.time() - t0:.0f} s; NaN {np.isnan(o.factor).mean():.4f}; '
          f'factor median {np.nanmedian(o.factor):.4f}', flush=True)
    with open(os.path.join(a.out, 'factors.json'), 'w') as fh:
        json.dump(dict(version=a.version, nuisance=a.nuisance, release_dir=d, keys=a.keys,
                       seds=a.seds, t_last=str(last)), fh, indent=1)


def merge(a):
    parts = sorted(glob.glob(os.path.join(a.out, 'parts', 'sca*.parquet')))
    assert len(parts) == 18, f'{len(parts)} parts'
    o = pd.concat([pd.read_parquet(p) for p in parts], ignore_index=True)
    if a.flatfix:          # step 1 x step 2 in one column: apply divides flux by it
        k = ['roman_source_id', 'exp_label', 'x', 'y']
        ff = pd.read_parquet(a.flatfix, columns=k + ['factor']).rename(columns={'factor': 'flatfix'})
        n0 = len(o); o = o.merge(ff, on=k, how='inner')
        print(f'[v5] flat-fix joined {len(o)} of {n0}')
        o['ice_flat'] = o['factor'] * o['flatfix']
    o.to_parquet(os.path.join(a.out, 'factors.parquet'), index=False)
    print(f'[v5] merged {len(o)} detections, NaN {np.isnan(o.factor).mean():.4f}')


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('cmd', choices=['run', 'merge'])
    p.add_argument('--version', default='v5'); p.add_argument('--nuisance', default='constrained')
    p.add_argument('--keys'); p.add_argument('--seds'); p.add_argument('--sca', type=int)
    p.add_argument('--out', required=True); p.add_argument('--flatfix')
    a = p.parse_args()
    run(a) if a.cmd == 'run' else merge(a)
