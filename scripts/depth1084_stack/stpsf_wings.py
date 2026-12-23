"""Encircled energy of the STPSF model per filter: EE(r)/EE(6") at r = 0.33", 0.55", 1.1" (WFI01 centre).
python -I scripts/depth1084_stack/stpsf_wings.py OUT.json"""
import json, sys, numpy as np, stpsf
from photutils.aperture import CircularAperture, aperture_photometry
out = {}
w = stpsf.roman.WFI(); w.detector = "WFI01"
for f in ["F087", "F106", "F129", "F158", "F184"]:
    w.filter = f
    psf = w.calc_psf(fov_arcsec=12.0, oversample=4)
    d = psf["DET_SAMP"].data; sc = psf["DET_SAMP"].header["PIXELSCL"]; c = (d.shape[1] - 1) / 2, (d.shape[0] - 1) / 2
    ee = lambda r: float(aperture_photometry(d, CircularAperture([c], r / sc))["aperture_sum"][0])
    tot = ee(5.9)
    out[f] = {f"EE_{r}": ee(r) / tot for r in (0.33, 0.55, 1.1)}
    print(f, out[f], flush=True)
json.dump(out, open(sys.argv[1], "w"), indent=1)
