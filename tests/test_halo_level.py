"""Synthetic check of roman_halo_level (--halo-level): one bright star with a
round halo in every input, and a lobed glow with dark rays in the one input
that holds it well inside. The glow's input must be found, stay out of the
covered sky, and fill the uncovered sky at the common halo level."""
import types

import numpy as np
import pytest
from astropy.wcs import WCS

import roman_halo_level as hl

N, B = 1400, 8
STAR = (700.0, 760.0)
SKY = 0.3


def _grid():
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval, w.wcs.crpix = [316.2, 43.9], [N / 2, N / 2]
    w.wcs.cdelt = [-0.11 / 3600, 0.11 / 3600]
    return types.SimpleNamespace(
        wcs=w, nx=N, ny=N,
        to_pixel=lambda ra, dec: w.wcs_world2pix(np.asarray(ra, float),
                                                 np.asarray(dec, float), 0))


def _truth():
    y, x = np.mgrid[0:N, 0:N].astype(np.float32)
    r = np.hypot(x - STAR[0], y - STAR[1])
    img = SKY + 3000.0 / (r + 20) ** 1.6
    rng = np.random.default_rng(1)
    for a, b in rng.uniform(20, N - 20, (150, 2)):
        img += 4 * np.exp(-((x - a) ** 2 + (y - b) ** 2) / 8)
    return img.astype(np.float32), x, y, r


def _scene(tmp_path, seed=0):
    """Clean inputs left, right and top; the gap (y < 500, 450 < x < 950) and
    the star are seen by the input with the glow. The top one has the star at
    its edge."""
    grid, (img, x, y, r) = _grid(), _truth()
    th = np.arctan2(y - STAR[1], x - STAR[0])
    glow = (SKY * 4 * np.exp(-(r / 420) ** 2) * (1.3 + np.sin(3 * th))
            + 0.4 / (1 + np.exp((r - 380) / 12)))       # an arc's edge, ~50 px wide
    glow = glow * np.where(np.abs(np.sin(20 * th)) < 0.04, 0.6, 1)
    ra, dec = grid.wcs.wcs_pix2world([STAR[0]], [STAR[1]], 0)
    star = lambda n: np.array([[ra[0], dec[0], n]])      # noqa: E731
    rng = np.random.default_rng(seed)
    boxes = [(0, N, 0, 450, None, 0), (0, N, 950, N, None, 0),
             (500, N, 300, 1100, star(2000.), 0),
             (0, 1000, 250, 1150, star(9000.), glow)]
    acc = types.SimpleNamespace(
        grid=grid, flush=lambda: None,
        **{k: np.zeros((N, N), np.float32) for k in ('sum_wd', 'sum_w', 'sum_w2v')},
        nexp=np.zeros((N, N), np.int16))
    items = []
    for k, (y0, y1, x0, x1, st, extra) in enumerate(boxes):
        ys, xs = slice(y0, y1), slice(x0, x1)
        A = (img + extra)[ys, xs] + rng.normal(0, .01, (y1 - y0, x1 - x0))
        A = A.astype(np.float32)
        P = np.ones_like(A)
        if st is not None and st[0, 2] > 5000:
            # saturated cores (tiny weight): the star's, and one in the gap
            P[(r < 40)[ys, xs] | (np.hypot(x - 700, y - 300) < 12)[ys, xs]] = 0.01
            A *= P
        path = str(tmp_path / f'{k}.npy')
        np.save(path, np.stack([A, P, P * 1e-4]))
        w = 2.0 + k
        acc.sum_wd[ys, xs] += w * A
        acc.sum_w[ys, xs] += w * P
        A = A / P
        acc.sum_w2v[ys, xs] += w * w * 1e-4
        acc.nexp[ys, xs] += 1
        by0, bx0 = y0 // B, x0 // B
        pad = np.full(((-(-y1 // B) - by0) * B, (-(-x1 // B) - bx0) * B), np.nan, np.float32)
        pad[y0 - by0 * B:y1 - by0 * B, x0 - bx0 * B:x1 - bx0 * B] = A
        val = pad.reshape(pad.shape[0] // B, B, -1, B).mean(axis=(1, 3))
        items.append(dict(path=path, ys=ys, xs=xs, w=w, by=by0, bx=bx0, val=val,
                          g=1.0, o=0.0, stars=st,
                          row=dict(visit_id='0108909002001002023', exposure=k + 1,
                                   in_sca=17)))
    return grid, img, r, acc, types.SimpleNamespace(items=items)


def _mosaic(acc):
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(acc.nexp > 0, acc.sum_wd / acc.sum_w, np.nan)


def test_glow_found_and_leveled(tmp_path):
    grid, img, r, acc, store = _scene(tmp_path)
    before = _mosaic(acc)
    rows = hl.find_glow(store, grid, B, min_sat=5000)
    act = {x['exposure']: x['action'] for x in rows}
    assert act == {3: 'keep', 4: 'level'}, rows
    s = hl.apply(store, acc)
    new = _mosaic(acc)
    gap = np.zeros((N, N), bool)
    gap[20:480, 470:930] = True
    print('gap median error', np.median((before - img)[gap]), '->',
          np.median((new - img)[gap]))
    assert s['n_level'] == 1 and s['mpix_leveled'] > 0.2
    assert np.isfinite(new).all()       # the saturated cores too
    assert abs(np.median((new - img)[295:306, 695:706])) < 0.05
    assert np.median((before - img)[gap]) > 0.3
    assert abs(np.median((new - img)[gap])) < 0.02
    # the smooth level is right all over the gap, not only on average
    m, *_ = hl._block_median((new - img)[20:480, 470:930], 20, 470, 32)
    assert np.nanpercentile(np.abs(m), 95) < 0.05
    # stars in the gap keep their contrast
    pk = gap & (img - SKY - 3000.0 / (r + 20) ** 1.6 > 3)
    assert abs(np.median((new - img)[pk])) < 0.1
    # where others cover the sky, only they are left
    y, x = 700, 350
    assert acc.nexp[y, x] == 2 and abs(new[y, x] - img[y, x]) < 0.05


def test_table_overrules(tmp_path):
    grid, img, r, acc, store = _scene(tmp_path)
    rows = hl.find_glow(store, grid, B, min_sat=5000)
    for it in store.items:
        it.pop('halo', None)
    from roman_mosaic import _write_csv
    for x in rows:
        x['action'] = 'drop' if x['action'] == 'level' else x['action']
    _write_csv(tmp_path / hl.HALO_CSV, rows)
    table = hl.read_table(str(tmp_path))
    rows = hl.find_glow(store, grid, B, min_sat=5000, table=table)
    assert [x['source'] for x in rows if x['exposure'] == 4] == ['table']
    hl.apply(store, acc)
    assert acc.nexp[200, 700] == 0                       # a hole, as asked
    assert acc.sum_w[200, 700] == 0 and acc.sum_wd[200, 700] == 0


def test_table_keep_leaves_sums_alone(tmp_path):
    grid, img, r, acc, store = _scene(tmp_path)
    t = [dict(ra=x['ra'], dec=x['dec'], visit_id=x['visit_id'],
              exposure=x['exposure'], in_sca='WFI17', action='keep')
         for x in hl.find_glow(store, grid, B, min_sat=5000)]
    for it in store.items:
        it.pop('halo', None)
    was = acc.sum_wd.copy()
    hl.find_glow(store, grid, B, min_sat=5000, table=t)
    assert hl.apply(store, acc)['n_level'] == 0
    assert np.array_equal(was, acc.sum_wd)


def test_bad_table(tmp_path):
    p = tmp_path / 't.csv'
    p.write_text('ra,dec,visit_id,exposure,in_sca,action\n'
                 '1,2,0108909002001002023,1,17,remove\n')
    with pytest.raises(ValueError, match='line 2.*remove'):
        hl.read_table(str(p))


def _fan_scene(tmp_path):
    """Two inputs hold a star of 1500 saturated px; a third ends 200 px above
    it and has a fan of its light."""
    n, star = 3400, (1700.0, 500.0)
    w = _grid().wcs
    grid = types.SimpleNamespace(
        wcs=w, nx=n, ny=n, to_pixel=lambda ra, dec: w.wcs_world2pix(
            np.asarray(ra, float), np.asarray(dec, float), 0))
    y, x = np.mgrid[0:n, 0:n].astype(np.float32)
    r = np.hypot(x - star[0], y - star[1])
    img = SKY + 60.0 / (r + 20) ** 1.6
    fan = (3 * SKY * np.exp(-(r - 200) / 150)
           * np.exp(-(np.arctan2(x - star[0], y - star[1]) / 0.7) ** 2))
    ra, dec = w.wcs_pix2world([star[0]], [star[1]], 0)
    st = np.array([[ra[0], dec[0], 1500.]])
    rng = np.random.default_rng(3)
    acc = types.SimpleNamespace(
        grid=grid, flush=lambda: None,
        **{k: np.zeros((n, n), np.float32) for k in ('sum_wd', 'sum_w', 'sum_w2v')},
        nexp=np.zeros((n, n), np.int16))
    items = []
    for k, (y0, s, extra) in enumerate([(0, st, 0), (0, st, 0), (704, None, fan)]):
        A = ((img + extra)[y0:] + rng.normal(0, .01, (n - y0, n))).astype(np.float32)
        P = np.ones_like(A)
        np.save(tmp_path / f'{k}.npy', np.stack([A, P, P * 1e-4]))
        ys, xs = slice(y0, n), slice(0, n)
        for q, v in (('sum_wd', A), ('sum_w', P), ('sum_w2v', P * 1e-4)):
            getattr(acc, q)[ys, xs] += v
        acc.nexp[ys, xs] += 1
        items.append(dict(
            path=str(tmp_path / f'{k}.npy'), ys=ys, xs=xs, w=1.0, by=y0 // B, bx=0,
            val=A.reshape(A.shape[0] // B, B, -1, B).mean(axis=(1, 3)), g=1.0, o=0.0,
            stars=s, row=dict(visit_id='0108909002001002023', exposure=k + 1, in_sca=16)))
    return img, r, acc, types.SimpleNamespace(items=items), grid


def test_fan_is_cut(tmp_path):
    img, r, acc, store, grid = _fan_scene(tmp_path)
    rows = hl.find_glow(store, grid, B, min_sat=5000)
    assert [(x['exposure'], x['action']) for x in rows] == [(3, 'cut')]
    hl.mask_fit(store, B)
    assert np.isnan(store.items[2]['val'][0, 1700 // B])
    assert np.isfinite(store.items[2]['val'][-1]).all()
    before, s = _mosaic(acc), hl.apply(store, acc)
    new = _mosaic(acc)
    z = np.s_[704:760, 1650:1750]
    assert s['n_cut'] == 1 and np.isfinite(new).all()
    assert np.median((before - img)[z]) > 0.2
    assert abs(np.median((new - img)[z])) < 0.01
    # no edge where the cut fades out, and nothing touched far away
    m, *_ = hl._block_median(new - img, 0, 0, 32)
    assert np.nanmax(np.abs(m)) < 0.03
    assert (acc.nexp[3000:] == 3).all()


def test_cut_row_by_hand(tmp_path):
    img, r, acc, store, grid = _fan_scene(tmp_path)
    head = 'ra,dec,visit_id,exposure,in_sca,action,radius_arcsec\n'
    ra, dec = grid.wcs.wcs_pix2world([[1000, 2000]], 0)[0]
    p = tmp_path / 't.csv'
    p.write_text(head + f'{ra},{dec},0108909002001002023,1,16,cut,\n')
    with pytest.raises(ValueError, match='line 2.*radius_arcsec'):
        hl.read_table(str(p))
    p.write_text(head + f'{ra},{dec},0108909002001002023,1,16,cut,11\n')
    hl.find_glow(store, grid, B, table=hl.read_table(str(p)))
    hl.apply(store, acc)
    assert acc.nexp[2000, 1000] == 2 and acc.nexp[2000, 1200] == 3
