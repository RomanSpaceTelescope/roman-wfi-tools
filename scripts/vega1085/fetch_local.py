"""1085 Vega, passes 9-18 (F106/F129/F158/F184/F213, reduced locally L1 -> L2):
cache data+dq of Vega's SCA exactly as fetch.py does, but from local _cal.asdf.
Usage: python fetch_local.py L2_ROOT CACHE_DIR [TASK NTASK]
L2_ROOT/<exp_label>/r<visit>_0001_wfiNN_<filt>_cal.asdf (roman-l1-batch layout)."""
import os, sys, glob, json, re, numpy as np
import asdf
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_psf_grating as g


class Local:
    def __init__(self, paths):
        self.paths = paths

    def read_product(self, fn):
        return asdf.open(self.paths[fn], lazy_load=True, memmap=False)


l2, cache = sys.argv[1:3]
task, ntask = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (0, 1)
os.makedirs(cache, exist_ok=True)
files = sorted(glob.glob(os.path.join(l2, '01085030[01][0-9]*', '*_cal.asdf')))
files = [f for f in files if 9 <= int(re.search(r'r01085030(\d\d)', f).group(1)) <= 18]
paths = {os.path.basename(f): f for f in files}
m = Local(paths)
for i, fp in enumerate(files):
    if i % ntask != task:
        continue
    fn = os.path.basename(fp)
    mt = re.match(r'r(\d{19})_0001_wfi(\d\d)_(f\d{3})_cal\.asdf', fn)
    vis, sca, filt_l = mt.group(1), int(mt.group(2)), mt.group(3)
    out = os.path.join(cache, f'{vis}_{filt_l}.json')
    if os.path.exists(out):
        continue
    data, dq, filt = g.read_arrays(m, fn)
    st = g.find_saturated(dq)
    nsat = st[0][2] if st else 0
    print(fn, 'nsat', nsat, flush=True)
    if nsat > 2000:
        base = os.path.join(cache, f'{vis}_{filt_l}_wfi{sca:02d}')
        np.save(base + '_data.npy', data); np.save(base + '_dq.npy', dq)
        json.dump({'visit': vis, 'filter': filt, 'sca': sca, 'y': st[0][0], 'x': st[0][1],
                   'n_sat': nsat, 'file': fn, 'source': 'local L2 (romancal 1.2.0, roman_0104)'},
                  open(out, 'w'))
    else:
        print(fn, 'Vega NOT on this SCA (n_sat <= 2000)', flush=True)
