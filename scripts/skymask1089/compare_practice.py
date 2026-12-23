"""Money plot: 3 bright 1089 stars, --sky overlap vs x3.5 halo-exclude + halo-match, F062/F106, 25' boxes."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
plt.rcParams['font.family'] = 'serif'
R = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/mosaics/skymask_practice'
stars, filts = ['orig', 'A', 'B'], ['F062', 'F106']
fig, ax = plt.subplots(3, 4, figsize=(20, 15.5))
for i, st in enumerate(stars):
    for k, f in enumerate(filts):
        ref = fits.getdata(f'{R}/{st}/base/filter_{f}_n84/filter_{f}_n84_bin2.fits')
        med = np.nanmedian(ref); s = 1.4826 * np.nanmedian(np.abs(ref - med))
        for j, m in enumerate(('base', 'match35')):
            im = fits.getdata(f'{R}/{st}/{m}/filter_{f}_n84/filter_{f}_n84_bin2.fits')
            a = ax[i, 2 * k + j]
            a.imshow(np.arcsinh((im - np.nanmedian(im)) / s), origin='lower', cmap='gray', vmin=-3, vmax=25)
            a.set_title(f'star {st}  {f}  ' + ('--sky overlap' if m == 'base' else 'x3.5 + halo-match'))
            a.set_xticks([]); a.set_yticks([])
fig.suptitle('1089 EP9 P2: bright stars, 25′×25′ boxes, bin 2, MAST L2 as-is (no star correction)')
fig.tight_layout(); fig.savefig('notes/figures/skymask1089_practice.png', dpi=80)
