"""Synthetic check of roman_mosaic._solve_surface(per='sca'): a pattern fixed
to each detector, 4 exposures dithered by one SCA width (as 1089 EP9 P1),
a bright sky blob common to all exposures (cancels) and random offsets."""
import numpy as np
import roman_mosaic as rm


def make(seed=1, nb=40, noise=0.005):
    rng = np.random.default_rng(seed)
    ny = nx = 6 * nb
    Y, X = np.mgrid[0:ny, 0:nx]
    sky = 0.5 + 0.8 * np.exp(-((X - nx / 2) ** 2 + (Y - ny / 2) ** 2) / (2 * (nb * .8) ** 2))
    terms = rm._surface_terms(2)
    true = {s: rng.normal(0, 0.02, len(terms)) for s in range(1, 10)}
    items = []
    for e, (dy, dx) in enumerate([(0, 0), (0, nb), (nb, nb), (nb, 0)], 1):
        for s in range(1, 10):
            r, c = divmod(s - 1, 3)
            by, bx = nb // 2 + r * nb + dy, nb // 2 + c * nb + dx
            v, u = np.mgrid[0:nb, 0:nb]
            uu, vv = 2 * (u + .5) / nb - 1, 2 * (v + .5) / nb - 1
            T = rm._surface_basis(terms, uu, vv) @ true[s]
            val = (sky[by:by + nb, bx:bx + nb] + T + rng.normal(0, 0.01)
                   + rng.normal(0, noise, (nb, nb))).astype(np.float32)
            items.append(dict(row=dict(in_sca=s, visit_id='v', exposure=e),
                              by=by, bx=bx, val=val))
    return items, true, terms, (ny * rm.OVERLAP_BIN, nx * rm.OVERLAP_BIN)


def test_sca_surface_recovered():
    items, true, terms, shape = make()
    pairs = rm._overlap_pairs(items)
    g = np.ones(len(items))
    o, coef, t, info = rm._solve_surface(items, pairs, g, 2, shape, per='sca')
    # a pattern common to all SCAs is a gauge here (dither = SCA pitch puts
    # both SCAs of an overlap at the same local coordinates): compare the
    # SCA-to-SCA differences only
    tr = np.array([true[s] for s in range(1, 10)])
    fi = np.array([coef[s] for s in range(1, 10)])
    tr -= tr.mean(0)
    fi -= fi.mean(0)
    err = np.abs(fi - tr).max()
    print(f"blocks MAD {info['dispersion_before']:.4f} -> {info['mad']:.4f}; "
          f"max coef error {err:.4f} (coefs σ 0.02)")
    assert info['mad'] < 0.3 * info['dispersion_before']
    assert err < 0.003
    # exposure mode cannot do it
    _, _, _, ie = rm._solve_surface(items, pairs, g, 2, shape)
    print(f"exposure mode: MAD {ie['mad']:.4f}")
    assert ie['mad'] > 2 * info['mad']


if __name__ == '__main__':
    test_sca_surface_recovered()
