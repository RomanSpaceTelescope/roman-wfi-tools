"""Synthetic check of roman_mosaic._solve_edge_common: the pattern common to
all SCAs (invisible to overlaps for a one-pitch 2x2 dither) is recovered
from the jumps at input edges; a bright smooth blob (the 'Helix') is kept."""
import numpy as np
import roman_mosaic as rm
from test_sky_surface_sca import make


def test_edge_common_recovered():
    items, true, terms, shape = make(seed=2)
    common = np.array([0.03, -0.02, 0.01, 0.0, 0.0])   # u, v, u², uv, v²
    common = np.array([{(1, 0): .03, (0, 1): -.02, (1, 1): .01, (2, 0): .02, (0, 2): .015}.get(t, 0.0)
                       for t in terms])
    for it in items:
        nb = it['val'].shape[0]
        v, u = np.mgrid[0:nb, 0:nb]
        uu, vv = 2 * (u + .5) / nb - 1, 2 * (v + .5) / nb - 1
        it['val'] = it['val'] + (rm._surface_basis(terms, uu, vv)
                                 @ common).astype(np.float32)
    pairs = rm._overlap_pairs(items)
    g = np.ones(len(items))
    o, coef, t, info = rm._solve_surface(items, pairs, g, 2, shape, per='sca')
    C, ei = rm._solve_edge_common(items, g, o, coef, terms)
    trm = np.mean([true[s] for s in true], 0)       # true common = planted + mean
    want = common + trm
    print('terms', terms, '\nfit ', np.round(C, 4), '\nwant', np.round(want, 4),
          '\n', ei)
    for k, (a, b) in enumerate(terms):
        assert abs(C[k] - want[k]) < 0.003, (terms[k], C[k], want[k])


if __name__ == '__main__':
    test_edge_common_recovered()
