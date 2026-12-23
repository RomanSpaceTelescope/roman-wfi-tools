"""Which exposures cover each direction around the bright star? -> notes/figures/halo1089/star_coverage.png"""
import glob, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import roman_datamodels as rdm
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
B = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/analysis/halo_practice/halo_l2'
RA, DEC = 316.2326, 43.9277
th = np.radians(np.arange(0, 360, 2)); radii = [5, 10, 20, 40, 80]
fig, axs = plt.subplots(1, 2, figsize=(13, 5.5)); cov = np.zeros((len(radii), th.size), int)
for p in sorted(glob.glob(f'{B}/r*_cal.asdf')):
    m = rdm.open(p); w = m.meta.wcs; tag = p.split('/')[-1][16:30]
    hit_any = False
    for i, r in enumerate(radii):
        ra = RA + r / 3600 * np.cos(th) / np.cos(np.radians(DEC)); de = DEC + r / 3600 * np.sin(th)
        x, y = w.invert(ra, de); ok = np.isfinite(x) & (x > 0) & (x < 4087) & (y > 0) & (y < 4087)
        cov[i] += ok
        if i == 2 and ok.any():
            axs[0].plot(np.degrees(th[ok]), np.full(ok.sum(), len(axs[0].lines)), '.', ms=3, label=tag)
    m.close()
axs[0].set_xlabel('position angle on the sky (deg, from +RA)'); axs[0].set_ylabel('exposure (one row each)')
axs[0].set_title('directions seen at 20″ from the star, per L2'); axs[0].legend(fontsize=6, ncol=2)
for i, r in enumerate(radii):
    axs[1].plot(np.degrees(th), cov[i], label=f'{r}″')
axs[1].set_xlabel('position angle (deg)'); axs[1].set_ylabel('number of exposures'); axs[1].legend()
axs[1].set_title('exposures covering each direction')
fig.tight_layout(); fig.savefig('notes/figures/halo1089/star_coverage.png', dpi=110)
print(cov.min(1), cov.max(1))
