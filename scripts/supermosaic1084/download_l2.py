"""Download the 18 _cal.asdf of each candidate exposure into one l2/ folder
and write the per-exposure path mapping back into the candidates CSV.

python scripts/supermosaic1084/download_l2.py CSV DEST [--workers N] [--map-only]
"""
import argparse, os, re, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_mast, roman_asdf

ap = argparse.ArgumentParser()
ap.add_argument('csv'); ap.add_argument('dest')
ap.add_argument('--workers', type=int, default=8)
ap.add_argument('--map-only', action='store_true')
a = ap.parse_args()
d = pd.read_csv(a.csv, dtype={'visit_id': str})
plan = []
for fs in d.fileSetName:
    for s in range(1, 19):
        fn = re.sub(r'_wfi\d\d_', f'_wfi{s:02d}_', fs) + '_cal.asdf'
        plan.append((fn, os.path.join(a.dest, fn)))
print(f'{len(d)} exposures, {len(plan)} files', flush=True)
if not a.map_only:
    rows = roman_asdf.download_files(roman_mast.connect(), plan, workers=a.workers)
    st = pd.DataFrame(rows); print(st.state.value_counts(), flush=True)
    st.to_csv(os.path.splitext(a.csv)[0] + '_download_log.csv', index=False)
# mapping: one column per exposure with the l2 file pattern + count on disk
d['l2_dir'] = a.dest
d['l2_pattern'] = [os.path.join(a.dest, re.sub(r'_wfi\d\d_', '_wfi??_', fs) + '_cal.asdf') for fs in d.fileSetName]
d['l2_files'] = [';'.join(os.path.join(a.dest, re.sub(r'_wfi\d\d_', f'_wfi{s:02d}_', fs) + '_cal.asdf') for s in range(1, 19)) for fs in d.fileSetName]
d['l2_n_on_disk'] = [sum(os.path.exists(p) for p in f.split(';')) for f in d.l2_files]
d.to_csv(a.csv, index=False)
print('n_on_disk counts:', d.l2_n_on_disk.value_counts().to_dict())
