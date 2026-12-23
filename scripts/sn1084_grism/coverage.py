"""Which grism exposures (1033, 1088) cover each 1084 SN candidate, and when, versus the alert detections.
usage: python -I coverage.py alerts.csv GRISM_FOOTPRINTS.csv GRISM_META_DIR OUT_STEM"""
import sys, pandas as pd, numpy as np
from matplotlib.path import Path
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
a = pd.read_csv(sys.argv[1]); f = pd.read_csv(sys.argv[2], dtype={'visit_id': str})
meta = pd.concat([pd.read_csv(f'{sys.argv[3]}/{p}_GRISM.csv', dtype={'visit_id': str}) for p in (1033, 1088)])
meta = meta.set_index(['visit_id', 'exposure'])
polys = [(r, Path([(r[f'ra{i}'], r[f'dec{i}']) for i in range(4)])) for _, r in f.iterrows()]
rows = []
for _, s in a.iterrows():
    for r, p in polys:
        if p.contains_point((s.ra, s.dec)):
            m = meta.loc[(r.visit_id, r.exposure)]
            rows.append(dict(name=s['name'], ra=s.ra, dec=s.dec, program=r.program, visit_id=r.visit_id, exposure=r.exposure,
                             sca=r.sca, t=m.exposure_start_time[:19], texp=m.exposure_time))
c = pd.DataFrame(rows); c['t'] = pd.to_datetime(c.t); c.to_csv(sys.argv[4] + '_exposures.csv', index=False)
a['first'] = pd.to_datetime(a.first_seen); a['last'] = pd.to_datetime(a.last_detection)
summ = []
for n, g in c.groupby('name'):
    al = a[a['name'] == n].iloc[0]
    for pr, gg in g.groupby('program'):
        after = gg[gg.t >= al['first']]
        summ.append(dict(name=n, program=pr, n_exp=len(gg), tot_s=gg.texp.sum(), scas=sorted(gg.sca.unique()),
                         n_after_first_seen=len(after), s_after=after.texp.sum()))
S = pd.DataFrame(summ); S.to_csv(sys.argv[4] + '_summary.csv', index=False); print(S.to_string())
fig, ax = plt.subplots(figsize=(10, 5.5))
order = list(a.sort_values('first')['name'])
for i, n in enumerate(order):
    al = a[a['name'] == n].iloc[0]; ax.plot([al['first'], al['last']], [i, i], lw=6, color='C3', alpha=.7, solid_capstyle='butt')
    g = c[c.name == n]
    for pr, col in ((1088, 'C0'), (1033, 'C2')):
        gg = g[g.program == pr]; ax.plot(gg.t, [i] * len(gg), '|', ms=14, color=col, mew=1.5)
ax.set_yticks(range(len(order))); ax.set_yticklabels(order); ax.invert_yaxis()
ax.plot([], [], lw=6, color='C3', alpha=.7, label='alert detections'); ax.plot([], [], '|', color='C0', label='1088 grism (190 s)'); ax.plot([], [], '|', color='C2', label='1033 grism (98 s)')
ax.legend(loc='upper left'); ax.set_xlabel('date (2026)'); fig.autofmt_xdate(); fig.tight_layout(); fig.savefig(sys.argv[4] + '_timeline.png', dpi=140)
