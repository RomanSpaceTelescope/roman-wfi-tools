# 1084 F158: eschlafly `f158_v2` skycells vs our `mosaics_full_satjump_20261212` (2026-12-21)

Written for: whoever is judging which F158 stack to trust.

```
f158_v2 skycell (romancal MosaicPipeline, 5000² @0.055", asdf)
   -> mean-bin 8x8 (625²)  ----\
our filter_F158_n213_bin8.fits -> reproject_interp onto same grid --> diff, fits
```
Commands: `sbatch -p mem-med -c 4 --mem=48G --wrap "python -I scripts/cmp1084_l3/compare.py"` (job 103292) and `fit.py` (103293).
Skycell WCS rebuilt from `wcsinfo` (centre ra/dec, orientation, pixel_scale); corners match `s_region` to <1e-3 deg
(gwcs in the env cannot read these files, so asdf is opened raw and arrays read from blocks).
Figures: `notes/figures/cmp1084_l3/skycell_grid_bin8.png`, `flux_scatter_bin8.png`.

| quantity (9 skycells, all agree) | result |
|---|---|
| registration | sub-pixel at 0.44" (stars/galaxies line up in all 9) |
| sky level (MJy/sr, ~0.119) | theirs − ours = −0.004…+0.001 (−3 %…+1 %), varies N→S with skycell y |
| diff gradient | +0.002 MJy/sr per skycell height in y in all 9 (a common large-scale ramp), dx ≈ ±0.001 |
| source flux slope (theirs vs ours, sources 0.01–0.5 above sky) | 0.84–0.91, mean ≈ 0.87 |
| saturated stars | theirs lower; spikes/halos show in the diff |

Reading: same pixels and astrometry; MAST-style sky is lower by up to 3 % in the south and has an extra
y-gradient; their point/extended source fluxes are ~13 % lower than ours. Likely causes (not tested): our zp
table + L-flat/ice factors vs romancal flux scale, and sky matching (offset_file). Bin 8 slope is a
blurred estimate; a bin-1 cutout comparison would separate flux scale from aperture/PSF effects.
