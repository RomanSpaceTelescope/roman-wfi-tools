# Mosaics without the stars: `roman-remove-stars`

In a crowded field the stars hide the nebula, and they decide the automatic
limits. This tool makes a second copy of a mosaic with the stars, their halos
and their spikes taken out, so the colours of a composite can be set on what
is left. It is for looking, not for measuring.

```bash
# every mosaic in a folder → <out-dir>_nostars/<label>/, same layout and names
roman-remove-stars <out-dir>
# one or a few mosaics, somewhere else
roman-remove-stars <F062 dir> <F106 dir> <F184 dir> --out-dir nostars
# a plain 2-D FITS image → picture_nostars.fits
roman-remove-stars picture.fits
```

## Use it to set colours

1. `roman-remove-stars` on the folder that holds the filters.
2. Open the `<label>_hips` folders of `<out-dir>_nostars` in Pixel Clarity,
   set the colours, and export them (see
   [pixel-clarity-colour.md](../workflows/pixel-clarity-colour.md)).
3. `roman-zoom --color-json color.json <out-dir>` puts them on the original
   mosaics, stars included. The folder names are the same, so the file fits
   both sets.

## Options

| Option | What it does |
| --- | --- |
| `--out-dir DIR` | Parent of the new folders. Default: the input's parent + `_nostars` |
| `--nsigma N` | Faint stars are removed down to N sigma (default 5) |
| `--blank-radius PX` | A star whose unusable core is wider than this radius leaves a blank disk; smaller cores are filled (default 100 px = 11″; 0 = fill everything) |
| `--no-noise` | Leave the filled pixels smooth. By default they get noise like their neighbours', so they do not show |
| `--no-hips`, `--no-png` | Skip these products |
| `--overwrite` | Replace an earlier result. A folder this tool did not make is never replaced |

## What you get

The same folder as the original: `tiles/`, the binned FITS, the PNG, the HiPS
and the CSVs, with the same names. The differences:

- **SCI** has no stars. ERR and NEXP are copied as they are.
- **STARMASK**, a new extension of every tile: 0 = as observed (a bright
  star's halo may have been subtracted), 1 = a star was here and the pixel is
  filled, 2 = left blank.
- `removed_stars.csv`: the bright stars, with the radius of the core, the
  halo and the spikes in pixels, and whether the core was filled or left blank.
- The header says `STARSOUT = T`.

## How it works

1. **Bright stars**, brightest first. The average brightness of each ring
   around the star is its halo, and is subtracted. Narrow streaks that point at the star
   are its spikes: they are masked. The core, where the light is too uneven
   to subtract, is masked too.
2. **Faint stars** get a disk, as large as the star's light reaches above the
   noise.
3. **Filling.** A masked pixel gets the average of the good pixels around it,
   from as near as there are enough of them, plus noise.

Only objects much broader than a star are kept. Blended stars look like small
galaxies, so when in doubt an object is removed.

## Things to know

- **A lot of a crowded field is filled.** See the example below: a quarter of
  the pixels in F062, almost two thirds in F184. Nebula detail smaller than a
  star's disk is lost there.
- **Small bright nebula features go too**: compact knots, thin bright ridges
  and filaments look like stars or spikes. In a very crowded field only the
  broad glow is left, and its brightest part can come out about 15 % too faint
  (part of that is star light that belongs out).
- **Close to a very bright star the nebula is flattened.** Slow changes of
  brightness cannot be told from the star's own uneven halo.
- **What stays:** stars cut by the edge of the mosaic, faint ends of some
  spikes, and stars below the limit.
- **Many galaxies go too.** In a two-exposure F087 mosaic of program 1062, 99 %
  or more of the stars were removed, but also 70-80 % of the clear galaxies
  lost more than half their light: small ones vanish, large ones can lose
  their centre. Do not use the result to judge the colours of galaxies.
- **The size of a blank disk differs between filters**, so its rim is coloured
  in a composite (the rings in the figure). With `requireAll` on in the colour
  file, a pixel missing in any filter is left blank instead.
- Existing seams in the mosaic are easier to see without the stars.

## Example: program 1089, execution plan 9, pass 2

A 12 arcminute mosaic of 84 exposures (6547 x 6548 px) with about 570 stars
per square arcminute, and in the middle a star that saturates a disk of over
1000 px.

![Three filters with one colour-settings file: original and starless](../img/remove_stars_1089.jpg)

F062, F106 and F184 as blue, green and red, very steep limits. The limits were
taken from the starless mosaics; the same file is used on both sides.

| Filter | Filled | Blank | Peaks above 10 sigma in 1200 x 1200 px, before → after | Time |
| --- | --- | --- | --- | --- |
| F062 | 22 % | 2 % | 881 → 0 | 36 s |
| F106 | 42 % | 4 % | 1755 → 1 | 61 s |
| F184 | 56 % | 7 % | 1946 → 1 | 82 s |

Filled pixels have the same scatter as observed ones to 8 %, and the same
level to 0.03 of the noise. A run takes up to 2.6 GB of memory; the whole
mosaic is kept in scratch files in TMPDIR (5 bytes per pixel).

## Two other fields

Checked after the method was fixed, with the default options:

| Field | Stars | Peaks above 10 sigma, before → after | Filled or blank | Time |
| --- | --- | --- | --- | --- |
| 1062 F087, 2 exposures: few stars, many galaxies | 243 bright | 170 → 15 in 1200 x 1200 px (what is left: mostly galaxies) | not measured | 0.3 min for 32 Mpx |
| 1059 F146, 6 exposures: bright nebula, extremely crowded | 20,622 bright, 160,974 faint | 2944 → 0 in 1200 x 1200 px | 87 % | 3.9 min for 63 Mpx |

The time goes with the number of bright stars: about 10 ms each.
