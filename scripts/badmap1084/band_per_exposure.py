"""Per WFI10 L2 exposure: fraction of pixels > sky + 5 sigma (robust) in the top/left
edge band vs the interior, plus observation start. Which exposures carry the band?"""
import sys, glob, os, numpy as np, asdf
for p in sorted(glob.glob(os.path.join(sys.argv[1], '*wfi10_*_cal.asdf'))):
    with asdf.open(p, lazy_load=True) as af:
        m = af['roman']['meta']; d = np.array(af['roman']['data'], np.float32); dq = np.array(af['roman']['dq'])
        t = str(m['exposure']['start_time']); f = m['instrument']['optical_element']
    d[(dq & 1) > 0] = np.nan
    v = d - np.nanmedian(d[200:3900, 200:3900]); s = 1.4826 * np.nanmedian(np.abs(v[200:3900:5, 200:3900:5]))
    hot = v > 5 * s
    top, left, inner = hot[3990:4065, 140:4000], hot[140:3990, 35:140], hot[200:3900, 200:3900]
    print(f'{os.path.basename(p)[:30]} {f} {t[:19]} top {100*np.nanmean(top):5.2f} left {100*np.nanmean(left):5.2f} inner {100*np.nanmean(inner):5.2f}', flush=True)
