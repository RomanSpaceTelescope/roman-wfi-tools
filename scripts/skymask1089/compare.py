"""Money plot: --sky overlap without/with --sky-mask-stars, 20' box round the 1089 star."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
plt.rcParams['font.family'] = 'serif'
R = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/mosaics/skymask_pilot'
MODES = ('nomask', 'halo', 'halo25')
fig, ax = plt.subplots(2, 4, figsize=(20, 10))
for i, f in enumerate(['F062', 'F106']):
    im = {m: fits.getdata(f'{R}/{m}/filter_{f}_n84/filter_{f}_n84_bin2.fits') for m in MODES}
    med = np.nanmedian(im['nomask']); s = 1.4826 * np.nanmedian(np.abs(im['nomask'] - med))
    for j, m in enumerate(MODES):
        a = ax[i, j]; a.imshow(np.arcsinh((im[m] - med) / s), origin='lower', cmap='gray', vmin=-3, vmax=25)
        a.set_title(f'{f}  --sky overlap {dict(nomask='(no mask)', mask='+ sky mask', halo='+ halo-exclude x1', halo25='+ halo-exclude x2.5')[m]}')
        a.set_xticks([]); a.set_yticks([])
    d = im['halo25'] - im['nomask']
    a = ax[i, 3]; h = a.imshow(d, origin='lower', cmap='RdBu_r', vmin=-10 * s, vmax=10 * s)
    a.set_title(f'{f}  x2.5 − no mask (±10σ sky = ±{10*s:.3f} MJy/sr)'); a.set_xticks([]); a.set_yticks([])
    plt.colorbar(h, ax=a, fraction=0.046)
    print(f, 'sky σ', s, 'diff p1/p99', np.nanpercentile(d, [1, 99]))
fig.suptitle('1089 EP9 P2, 20′×20′ round 21:04:56.4 +43:55:45 (bin 2, MAST L2, no star correction)')
fig.tight_layout(); fig.savefig('notes/figures/skymask1089_pilot.png', dpi=100)
