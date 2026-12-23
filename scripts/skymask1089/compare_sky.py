"""Money plot: sky modes (overlap / match / keep, with and without --halo-exclude x2.5), 20' box round the 1089 star."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
plt.rcParams['font.family'] = 'serif'
R = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/mosaics/skymask_pilot'
MODES = [('nomask', '--sky overlap'), ('halo25', 'overlap + halo-exclude x2.5'),
         ('keep', '--sky keep'), ('match', '--sky match'), ('matchhalo', 'match + halo-exclude x2.5')]
fig, ax = plt.subplots(2, 5, figsize=(25, 10.5))
for i, f in enumerate(['F062', 'F106']):
    ref = fits.getdata(f'{R}/nomask/filter_{f}_n84/filter_{f}_n84_bin2.fits')
    s = 1.4826 * np.nanmedian(np.abs(ref - np.nanmedian(ref)))
    for j, (m, t) in enumerate(MODES):
        im = fits.getdata(f'{R}/{m}/filter_{f}_n84/filter_{f}_n84_bin2.fits')
        med = np.nanmedian(im)
        ax[i, j].imshow(np.arcsinh((im - med) / s), origin='lower', cmap='gray', vmin=-3, vmax=25)
        ax[i, j].set_title(f'{f}  {t}'); ax[i, j].set_xticks([]); ax[i, j].set_yticks([])
        print(f, m, 'median', round(float(med), 4))
fig.suptitle('1089 EP9 P2, 20′×20′ round 21:04:56.4 +43:55:45 (bin 2, MAST L2, no star correction; same stretch per filter about each median)')
fig.tight_layout(); fig.savefig('notes/figures/skymask1089_skymodes.png', dpi=90)
