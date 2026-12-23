"""Delta-ice correction of the 1009 standards with car-190 v5.1-rcs, to a reference time.

python -I scripts/absflux0104/delta_ice.py DET_NOICE CALSPEC_DIR OUT_DET [--tref 2026-10-29T12:00:00]

For each detection (standard, SCA, x, y, filter, t = exp_start):
  P(t) = sum_lam R(SCA, x, y, t, lam) W(lam) / sum W,  W = F_lam(CALSPEC model) * lam * A(filter, SCA)
  R = v5.1-rcs constrained band response relative to no ice, gray included.
delta = P(t) / P(tref). On top of the stripped ice_norm (dmag_*_noice):
  dmag_*_dice = dmag_*_noice + 2.5 log10(delta)   (flux / delta: brought to the ice state at tref)
Also writes P_t, P_ref, delta, and dmag_*_v5 = dmag_noice + 2.5 log10 P(t) (all ice removed, 'no-ice' level).
"""
import argparse, os, sys, glob, importlib, re
import numpy as np, pandas as pd
from astropy.io import fits

ROOT = '/mnt/smdc-rom-com-ops/rrn-ops/activities/car-190-rcs-spectro-trending/ice_response_model'
ap = argparse.ArgumentParser(); ap.add_argument('det'); ap.add_argument('calspec'); ap.add_argument('out')
ap.add_argument('--tref', default='2026-10-29T12:00:00'); ap.add_argument('--version', default='v5.1-rcs')
a = ap.parse_args()
sys.path.insert(0, os.path.join(ROOT, a.version))
rel = importlib.import_module('ice_response.release'); ph = importlib.import_module('ice_response.photometry')
gr = importlib.import_module('ice_response.grid')
m = rel.open_release(a.version, nuisance='constrained', extrapolate='allow'); bt = ph.BandTool(m)

norm = lambda s: re.sub(r'[^a-z0-9]', '', s.lower())
sed = {}
for f in glob.glob(os.path.join(a.calspec, '*_mod_*.fits')):
    d = fits.getdata(f, 1); sed[norm(os.path.basename(f).split('_mod_')[0])] = (d['WAVELENGTH'] / 10.0, d['FLUX'])

d = pd.read_csv(a.det)
d = d[d.sca.notna() & d.x.notna()].copy()
out = []
for (st, f, s), g in d.groupby(['standard', 'filter', 'sca']):
    s = int(s); wl, fl = sed[norm(st)]
    ea = bt.effective_area(s); lo, hi = ea.support(f)
    lam = bt.lam[(bt.lam >= lo) & (bt.lam <= hi)]
    W = np.interp(lam, wl, fl) * lam * ea.at(f, lam)
    xf, yf = gr.science_to_full(g.x.to_numpy() - 1, g.y.to_numpy() - 1)   # roman-phot x, y are 1-based
    n = len(g); sc = np.full(n, s)
    tt = list(pd.to_datetime(g.exp_start).dt.strftime('%Y-%m-%dT%H:%M:%S'))
    Pt = np.array([(m.response(sc[i:i+1], xf[i:i+1], yf[i:i+1], [tt[i]], lam, gray=True)[0, 0] * W).sum() / W.sum() for i in range(n)])
    Pr = (m.response(sc, xf, yf, [a.tref], lam, gray=True)[:, 0, :] * W).sum(1) / W.sum()
    rep = m.native.reportable[m.superpixel(sc, xf, yf)]
    g = g.assign(P_t=Pt, P_ref=Pr, delta=Pt / Pr, reportable=rep); out.append(g)
    print(st, f, s, n, f'delta {np.median(Pt/Pr):.4f}  P_t {np.median(Pt):.4f}', flush=True)
r = pd.concat(out)
for c in [c for c in r.columns if c.endswith('_noice')]:
    b = c[:-6]
    r[b + '_dice'] = r[c] + 2.5 * np.log10(r.delta)
    r[b + '_v5'] = r[c] + 2.5 * np.log10(r.P_t)
r.to_csv(a.out, index=False); print(len(r), 'rows ->', a.out)
