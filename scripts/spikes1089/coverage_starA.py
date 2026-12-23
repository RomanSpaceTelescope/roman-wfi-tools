"""NEXP coverage + image round star A (1089 EP9 P2 halomatch mosaics), 4 filters."""
import glob, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits; from astropy.wcs import WCS
plt.rcParams['font.family'] = 'serif'
RA, DE, H = 315.6008, 44.7910, 1300          # Gaia star A; half-size in mosaic px
root = 's3-nexus/01089/mosaics/ep9_pass2_full_halomatch'
fig, ax = plt.subplots(2, 4, figsize=(18, 9.4))
for j, F in enumerate(['F062', 'F106', 'F184', 'F213']):
    img = np.full((2*H, 2*H), np.nan, np.float32); nx = np.zeros((2*H, 2*H), np.int16)
    for f in glob.glob(f'{root}/filter_{F}_n84/tiles/*.fits'):
        hd = fits.getheader(f); w = WCS(hd); x, y = w.world_to_pixel_values(RA, DE)
        x, y = int(round(float(x))), int(round(float(y)))
        y0, y1, x0, x1 = max(0, y-H), min(hd['NAXIS2'], y+H), max(0, x-H), min(hd['NAXIS1'], x+H)
        if y0 >= y1 or x0 >= x1: continue
        with fits.open(f, memmap=True) as h:
            sl = (slice(y0-(y-H), y1-(y-H)), slice(x0-(x-H), x1-(x-H)))
            img[sl] = h[0].data[y0:y1, x0:x1]; nx[sl] = h['NEXP'].data[y0:y1, x0:x1]
    sky = np.nanmedian(img); s = 1.4826*np.nanmedian(np.abs(img-sky))
    ext = [-H*0.11/60*0+(-H), H, -H, H]
    ax[0, j].imshow(np.arcsinh((img-sky)/s/3), origin='lower', cmap='gray', vmin=-1, vmax=6)
    im = ax[1, j].imshow(nx, origin='lower', cmap='viridis', vmin=0, vmax=max(1, np.percentile(nx, 99.5)))
    ax[1, j].contour(nx, levels=np.arange(0.5, nx.max()+1), colors='w', linewidths=0.3)
    plt.colorbar(im, ax=ax[1, j], fraction=0.046, label='NEXP')
    ax[0, j].set_title(f'{F} image'); ax[1, j].set_title(f'{F} coverage (inputs per pixel)')
    for a in ax[:, j]: a.plot(H, H, '+r', ms=12); a.set_xticks([]); a.set_yticks([])
fig.suptitle(f'1089 EP9 P2 halomatch mosaics round 21:02:24.2 +44:47:27.5 (G=4.95), {2*H} px = {2*H*0.11/60:.1f}′ wide')
fig.savefig('notes/figures/spikes1089_starA_coverage.png', dpi=90, bbox_inches='tight')
