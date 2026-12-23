"""WFI10 hot-pixel maps (roman-clean badmap --hot-sigma 5) for F106 and F158:
where the pixels are, edge profiles, overlap."""
import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
plt.rcParams['font.family'] = 'serif'
B = sys.argv[1]; out = sys.argv[2]
m = {f: fits.getdata(f'{B}/{f}/badpixels_10.fits').astype(bool) for f in ('f106', 'f158')}
lo = {f: fits.getdata(f'{B}/{f}/minimage_10.fits') for f in ('f106', 'f158')}
fig, ax = plt.subplots(2, 3, figsize=(15, 9))
for i, f in enumerate(('f106', 'f158')):
    v = lo[f] - np.nanmedian(lo[f]); s = 1.4826 * np.nanmedian(np.abs(v))
    ax[i, 0].imshow(v / s, origin='lower', vmin=-3, vmax=8, cmap='gray'); ax[i, 0].set_title(f'{f.upper()} minimum image (σ units)')
    y, x = np.nonzero(m[f]); ax[i, 1].plot(x, y, ',', color='C3'); ax[i, 1].set_xlim(0, 4088); ax[i, 1].set_ylim(0, 4088)
    ax[i, 1].set_aspect('equal'); ax[i, 1].set_title(f'{f.upper()} masked: {m[f].sum()} px')
    ax[i, 2].plot(100 * m[f].mean(axis=1), label='per row (vs y)'); ax[i, 2].plot(100 * m[f].mean(axis=0), label='per column (vs x)')
    ax[i, 2].set_yscale('log'); ax[i, 2].set_xlabel('detector pixel'); ax[i, 2].set_ylabel('% masked'); ax[i, 2].legend()
both = (m['f106'] & m['f158']).sum()
fig.suptitle(f'WFI10, 1084: hot pixels > 5σ in the minimum image. In both maps: {both}', fontsize=14)
fig.tight_layout(); fig.savefig(out, dpi=110)
for f in m:
    a = m[f]; band = np.zeros_like(a); band[3990:4065, :] = True; band[:, 35:140] = True
    print(f, 'band %.2f %%' % (100 * a[band].mean()), 'interior %.4f %%' % (100 * a[200:3900, 200:3900].mean()))
print('overlap', both)
