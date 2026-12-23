"""Control sample for sn_lc_cutouts.py: 30 random deep v2 galaxies (F158 22.5-25, flag 0) inside the alerts' area,
written as an alerts-like CSV (first_seen = 2026-11-06 so every epoch before day 35 is template)."""
import sys, numpy as np, pandas as pd, pyarrow.parquet as pq
al = pd.read_csv(sys.argv[1]); out = sys.argv[3]
d = pq.read_table(sys.argv[2], columns=['id', 'ra', 'dec', 'class_v2', 'flag', 'mag_f158_psf'],
                  filters=[('dec', '>', al.dec.min()), ('dec', '<', al.dec.max()), ('ra', '>', al.ra.min()), ('ra', '<', al.ra.max())]).to_pandas()
d = d[(d.class_v2 == 'galaxy') & (d.flag == 0) & d.mag_f158_psf.between(22.5, 25)].sample(30, random_state=1)
pd.DataFrame(dict(name=[f'CTL{i:02d}' for i in range(30)], ra=d.ra.values, dec=d.dec.values, filters='-', first_seen='2026-11-06',
                  last_detection='2026-11-06 00:00', max_snr=0, peak_mag=0.0, lc_real_bogus='-', lc_p_real=0, cnn_max=0,
                  best_class='control', best_class_p=0, host_z=np.nan, page='-')).to_csv(out, index=False)
