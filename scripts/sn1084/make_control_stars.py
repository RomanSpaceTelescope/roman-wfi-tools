"""Nearest N unsaturated field stars per alert, as an alerts-like CSV (same first_seen so the same epochs are template).
Usage: make_control_stars.py ALERTS DEEP_PARQUET OUT.csv [N=6]. Sources: flag 0, F158 PSF mag 23-25.5 (matches the hosts; bright stars give residuals 100x the SN flux), >5" from the alert."""
import sys, numpy as np, pandas as pd, pyarrow.parquet as pq
al = pd.read_csv(sys.argv[1]); N = int(sys.argv[4]) if len(sys.argv) > 4 else 6
d = pq.read_table(sys.argv[2], columns=['id', 'ra', 'dec', 'class_v2', 'flag', 'mag_f158_psf'],
                  filters=[('dec', '>', al.dec.min() - .05), ('dec', '<', al.dec.max() + .05)]).to_pandas()
d = d[(d.flag == 0) & d.mag_f158_psf.between(23, 25.5)]   # same brightness as the candidates' hosts; any class
out = []
for a in al.itertuples():
    r = 3600 * np.hypot((d.ra - a.ra) * np.cos(np.radians(a.dec)), d.dec - a.dec)
    s = d[r > 5].assign(r=r[r > 5]).nsmallest(N, 'r')
    for i, q in enumerate(s.itertuples()):
        out.append(dict(name=f'{a.name}_s{i}', ra=q.ra, dec=q.dec, filters='-', first_seen=a.first_seen, last_detection=a.last_detection,
                        max_snr=0, peak_mag=q.mag_f158_psf, lc_real_bogus='-', lc_p_real=0, cnn_max=0, best_class='control star',
                        best_class_p=0, host_z=np.nan, page='-', parent=a.name, sep_arcsec=q.r))
pd.DataFrame(out).to_csv(sys.argv[3], index=False)
print(len(out), 'control stars; median distance', np.median([o['sep_arcsec'] for o in out]), '"')
