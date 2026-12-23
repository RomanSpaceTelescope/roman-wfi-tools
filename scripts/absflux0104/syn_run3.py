"""Synthetic AB mags of the CALSPEC standards with two throughput sets, per filter x SCA.

python -I scripts/absflux0104/syn_run3.py CALSPEC_DIR DET_DICE OUT_PREFIX
  stpsf : $STPSF_PATH/WFI/filters/WFI<nn>/<F>_throughput.fits (pre-flight; what standards.py used)
  run3  : car-190 throughput/run3proto_20261201 (TVAC2 run-3 bandpass x flight QE2a v3 x OTA x pupil)
m_AB = -2.5 log10( ∫ F_nu A/λ dλ / ∫ 3631 Jy A/λ dλ ) (photon counting). Writes OUT_syn.csv and
OUT_det.csv with dmag_*_run3 = dmag_* + syn_stpsf - syn_run3, both from this script (data unchanged, new prediction).
"""
import sys, os, glob, re
import numpy as np, pandas as pd
from astropy.io import fits
from astropy.table import Table
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_ice
R3 = '/mnt/smdc-rom-com-ops/rrn-ops/activities/car-190-rcs-spectro-trending/ice_response_model/throughput/run3proto_20261201'
FILT = ['F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213']
cdir, det, out = sys.argv[1:4]
norm = lambda s: re.sub(r'[^a-z0-9]', '', s.lower())
spec = {}
for f in glob.glob(f'{cdir}/*_mod_*.fits'):
    w = fits.getdata(f, 1); lam = w['WAVELENGTH'] / 1e4; spec[norm(os.path.basename(f).split('_mod_')[0])] = (lam, w['FLUX'] * (lam * 1e4) ** 2 / 2.998e18)
grid = np.arange(0.40, 2.60, 0.0005)

def syn(lam_t, T, lam_s, fnu):
    t = np.interp(grid, lam_t, T, left=0, right=0); fn = np.interp(grid, lam_s, fnu)
    return -2.5 * np.log10(np.trapezoid(fn * t / grid, grid) / np.trapezoid(3631e-23 * t / grid, grid))

d = pd.read_csv(det); rows = []
for s in range(1, 19):
    r3 = Table.read(glob.glob(f'{R3}/*SCA{s:02d}_*.ecsv')[0])
    for f in FILT:
        ls, Ts = roman_ice.throughput(f, s)
        for st in d.standard.unique():
            lam, fnu = spec[norm(st)]
            rows.append(dict(standard=st, filter=f, sca=s, syn_stpsf=syn(ls, Ts, lam, fnu),
                             syn_run3=syn(np.asarray(r3['Wave'], float), np.asarray(r3[f], float), lam, fnu)))
S = pd.DataFrame(rows); S.to_csv(out + '_syn.csv', index=False)
m = d.merge(S, on=['standard', 'filter', 'sca'], how='left')
print('check: my stpsf syn - standards.py syn_model, mmag: median %.2f, max |.| %.2f' %
      (1e3 * np.nanmedian(m.syn_stpsf - m.syn_model), 1e3 * np.nanmax(abs(m.syn_stpsf - m.syn_model))))
for c in ['dmag_model_dumo', 'dmag_model_dumo_noice', 'dmag_model_dumo_dice']:
    m[c + '_run3'] = m[c] + m.syn_stpsf - m.syn_run3
m.to_csv(out + '_det.csv', index=False)
x = S.assign(dd=1e3 * (S.syn_run3 - S.syn_stpsf)).groupby(['filter', 'standard']).dd.median().unstack(0).round(1)
print('syn_run3 - syn_stpsf [mmag], median over SCAs:'); print(x[FILT].to_string())
