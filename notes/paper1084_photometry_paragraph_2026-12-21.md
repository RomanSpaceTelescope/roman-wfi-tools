# 1084 paper: photometry paragraph (2026-12-21)

Request: read the latest 1084 photometry notes and draft a paper paragraph. No commands run besides reading notes.

Sources: notes/phot1084_full_forced_2026-12-17.md, notes/completeness1084_injection_2026-12-18.md,
notes/catalog1084_v2_shapes_2026-12-18.md, notes/epoch1084_forced_2026-12-18.md, notes/ice_v5_1043_flatfix_2026-12-21.md.

```mermaid
flowchart LR
  A[notes 12-17 .. 12-21] --> B[pick numbers for the final v2 catalogue] --> C[paragraph below]
```

## Draft

We detect sources on the F158 mosaic and measure them in all five filters at the same positions (forced photometry), using the 0.11″ grid that is common to all bands. Detection uses a 2σ threshold on the smoothed image and keeps sources with S/N > 3. This gives 1.70 million sources over 2.05 deg². We tested completeness by injecting fake sources into the real mosaic tiles (26 tiles, 1000 fakes each). The 50 % completeness limit for point sources runs from 26.7 to 28.7 AB as exposure time increases. It sits 0.2–0.4 mag brighter than the local 5σ PSF-fit depth. In negated images, pure-noise detections make up less than 0.1 % of the catalogue. In every band we measure fluxes in circular apertures (r = 0.33″, 0.55″ and 1.1″), with a PSF fit using a stellar ePSF placed at the sub-pixel position of the source, and in a Kron ellipse that is defined in F158 and used unchanged in the other bands. Aperture corrections out to 1.1″ are measured on bright stars in each tile. Beyond 1.1″, the correction comes from STPSF encircled energy. For stars, PSF and aperture totals agree to 0.00 ± 0.01 mag between F158 = 20 and 24. Because the mosaic noise is correlated, the pipeline errors underestimate the aperture-flux scatter. We therefore calibrate the errors for each tile, band and method from random empty apertures. Aperture errors need factors of 1.0–2.9 relative to the pipeline errors, while PSF-fit errors need none. Tests on injected galaxies show that our k = 2.5 Kron magnitudes miss 0.115 mag of light (NMAD 0.03), at every depth. We correct all Kron fluxes by this amount. In deep coadds, a point/extended split based on detection morphology is not a star/galaxy split: most "point" sources are compact, resolved galaxies. We therefore classify sources from adaptive-moment sizes measured in F158 (PSF σ = 0.094″), together with concentration and F129−F184 colour, into stars, galaxies and unresolved compact sources. We also flag fragments of diffraction spikes and satellite trails. The same forced measurement is repeated on mosaics of each of the 24 filter epochs. After correcting for the ice-dependent flat-field normalisation, the epoch-to-epoch rms of non-saturated stars is 0.6, 1.2 and 0.3 mmag in F129, F158 and F184 (before correction: 25, 11 and 9 mmag).

## Second request: paragraph on the roman-mosaic tiles

Inserted as a CLAUDE DRAFT at the top of `\section{Data products}` in DeepField1084/main.tex (backup:
DeepField1084/writing_log_main_before_tiles_2026-12-21.tex.bak). Facts from notes/mosaic_1084_full_satjump_2026-12-12.md,
docs/reference/stacks-and-mosaics.md, and the header of `01084/mosaics_full_satjump_20261212/filter_F158_n213/tiles/filter_F158_n213_x05y18.fits`
(PRIMARY MJy/sr, ERR, NEXP int16; MOSNX/MOSNY 89300/80276, MOSX0/MOSY0, NCOMBINE 213, NINPUTS 3834). Tile counts by `ls tiles | wc -l`
(F158 163 entries = 162 tiles + 1). `du -sh` F158 tiles = 26 GB.

```mermaid
flowchart LR
  G[one grid, 405 exposures] --> T[4096² tiles xNNyMM] --> F[SCI MJy/sr + ERR + NEXP] --> R[release + bin8 + HiPS + input tables]
```
