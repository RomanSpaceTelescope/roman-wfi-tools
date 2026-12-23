"""LaTeX table of the alert candidates: position, peak AB (aperture, ice-corrected difference flux), band, peak day.
Peak = highest-flux epoch of any band with snr >= 3; a candidate whose peak is the last epoch of its band is marked
as a lower limit on brightness (still rising). Usage: python make_table.py LC_DIFF_CSV MATCHES_CSV OUT.tex"""
import sys, numpy as np, pandas as pd
from astropy.coordinates import SkyCoord; import astropy.units as u
from astropy.time import Time
l = pd.read_csv(sys.argv[1]); m = pd.read_csv(sys.argv[2]); T0 = Time('2026-10-01').mjd
rows = []
for a in m.itertuples():
    g = l[(l.name == a.name) & ~l.in_template & (l.snr >= 3)]
    last = l[l.name == a.name].groupby('band').day.max()
    if not len(g):
        rows.append((a, None)); continue
    r = g.loc[g.flux_uJy.idxmax()]
    rows.append((a, r, r.day >= last[r.band] - 0.5, g.band.nunique()))
def tex(a, r):
    c = SkyCoord(a.ra * u.deg, a.dec * u.deg)
    pos = f"{c.ra.to_string(u.hour, sep=':', precision=2, pad=True)} & {c.dec.to_string(u.deg, sep=':', precision=1, alwayssign=True, pad=True)}"
    if r is None:
        return f"{a.name} & {pos} & -- & -- & -- & -- \\\\"
    r, rising, nb = r[1], r[2], r[3]
    ab = 23.9 - 2.5 * np.log10(r.flux_uJy); eab = 1.0857 * r.err_uJy / r.flux_uJy
    mjd = T0 + r.day
    return (f"{a.name} & {pos} & {r.band.upper()} & ${'>' if rising else ''}{ab:.2f}\\pm{eab:.2f}$ & "
            f"{r.day:.1f}{'$^{\\dagger}$' if rising else ''} & {mjd:.1f} \\\\")
body = "\n".join(tex(a, r) for a, *r in [(x[0], x) for x in rows]) if False else "\n".join(
    tex(x[0], x if x[1] is not None else None) for x in rows)
open(sys.argv[3], 'w').write(r"""\begin{table}
\centering
\caption{PID 1084 transient candidates from \texttt{alerts.csv}. Peak AB magnitude is the brightest difference-image
aperture measurement (r\,=\,0.33\arcsec, aperture-corrected, ice-corrected) in any filter with S/N\,$\geq$\,3; the
epoch is in days since 2026-10-01 and MJD. $^{\dagger}$\,Still rising at the last epoch of that filter (day 61): the
magnitude is a lower limit on the peak brightness and the epoch is the last observation, not the peak.}
\label{tab:sn1084}
\begin{tabular}{lcccccc}
\hline\hline
Name & RA (J2000) & Dec (J2000) & Filter & Peak AB & Day & MJD \\
\hline
""".replace("Dec (J2000) & Filter", "Dec (J2000) & Filter") + body + "\n\\hline\n\\end{tabular}\n\\end{table}\n")
