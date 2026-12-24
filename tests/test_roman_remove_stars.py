"""roman-remove-stars on a synthetic field where the truth is known: a smooth
nebula with noise, faint stars, bright ones with halo and spikes, a giant with
a dead core, a guide star with a square hole, and a galaxy."""

import os

import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS

import roman_remove_stars as rs

NOISE = 0.02
N = 1500
GIANT, BRIGHT, GUIDE, GALAXY = (1000, 900), (400, 1100), (350, 420), (1180, 330)


def _star(yy, xx, x, y, amp):
    """`amp` at 5 px: sharp core, r^-3.3 wings, 8 spikes."""
    dx, dy = xx - x, yy - y
    r = np.hypot(dx, dy)
    out = 200 * amp * np.exp(-(r / 1.4) ** 2 / 2) + amp * (1 + (r / 5) ** 2) ** -1.65 * 2 ** 1.65
    for a in np.arange(4) * np.pi / 4 + 0.2:
        across = np.abs(-dx * np.sin(a) + dy * np.cos(a))
        out += 1.5 * amp * np.exp(-(across / 1.5) ** 2 / 2) / (1 + (r / 12) ** 2)
    return out


@pytest.fixture(scope='module')
def field():
    rng = np.random.default_rng(3)
    yy, xx = np.mgrid[:N, :N].astype(np.float32)
    sky = 0.4 + 0.15 * np.sin(xx / 210) * np.cos(yy / 170)
    truth = sky + rng.normal(0, NOISE, sky.shape)
    dx, dy = xx - GALAXY[0], yy - GALAXY[1]
    galaxy = 3 * np.exp(-np.hypot(dx, dy * 1.4) / 9)
    img = truth + galaxy
    faint = []
    for _ in range(500):
        x, y = rng.uniform(5, N - 5, 2)
        amp = NOISE * 10 ** rng.uniform(-1, 0.8)
        faint.append((x, y))
        c = np.s_[max(int(y) - 60, 0):int(y) + 60, max(int(x) - 60, 0):int(x) + 60]
        img[c] += _star(yy[c], xx[c], x, y, amp)
    for (x, y), amp in ((GIANT, 3000), (BRIGHT, 20), (GUIDE, 4)):
        img += _star(yy, xx, x, y, amp)
    # a saturated core reads garbage; the guide window reads nothing
    r = np.hypot(xx - GIANT[0], yy - GIANT[1])
    img[r < 60] = rng.uniform(50, 150, (r < 60).sum())
    img[GUIDE[1] - 8:GUIDE[1] + 8, GUIDE[0] - 8:GUIDE[0] + 8] = np.nan
    img[:, :6] = np.nan                                 # outside the mosaic
    return img.astype(np.float32), sky.astype(np.float32), faint


def _run(img, **kw):
    out = img.copy()
    r = rs.Remover(out, np.zeros(out.shape, np.uint8), rs.Config(**kw)).run()
    return out, r


@pytest.fixture(scope='module')
def result(field):
    return _run(field[0], blank_radius=80)


def _around(xy, r):
    yy, xx = np.ogrid[:N, :N]
    return np.hypot(xx - xy[0], yy - xy[1]) < r


def test_the_nebula_is_left(field, result):
    d = result[0] - field[1]
    d[_around(GALAXY, 60) | _around(GIANT, 200)] = np.nan
    q = d[np.isfinite(d)]
    assert abs(np.median(q)) < 0.5 * NOISE            # the wings of 500 stars
    assert 1.48 * np.median(np.abs(q - np.median(q))) < 1.15 * NOISE
    assert np.mean(np.abs(q) > 6 * NOISE) < 5e-5      # no star left standing
    assert np.mean(np.abs(field[0] - field[1])[np.isfinite(d)] > 6 * NOISE) > 0.03


def test_next_to_the_giant_only_the_nebula_is_off(field, result):
    """There the nebula is flattened, but none of the 3000 x brighter star
    is left."""
    d = (result[0] - field[1])[_around(GIANT, 200)]
    assert np.nanmax(np.abs(d)) < 0.3 + 6 * NOISE     # the nebula's own range


@pytest.mark.parametrize('xy', [BRIGHT, GUIDE])
def test_bright_stars_are_filled(field, result, xy):
    m = _around(xy, 40)
    d = (result[0] - field[1])[m]
    assert np.isfinite(d).all()                         # the guide window too
    assert abs(d.mean()) < 1.5 * NOISE
    assert 0.5 * NOISE < d.std() < 2 * NOISE            # noise, but not a star
    assert (result[1].mask(np.s_[:, :])[_around(xy, 8)] == rs.FILLED).all()


def test_the_giant_leaves_a_blank_disk(field, result):
    mask = result[1].mask(np.s_[:, :])
    assert np.isnan(result[0][_around(GIANT, 60)]).all()
    assert (mask[_around(GIANT, 60)] == rs.BLANK).all()
    y, x = np.nonzero(mask == rs.BLANK)
    assert abs(x.mean() - GIANT[0]) < 3 and abs(y.mean() - GIANT[1]) < 3
    row = [r for r in result[1].rows() if r['core'] == 'blank']
    assert len(row) == 1 and np.hypot(row[0]['x'] - GIANT[0], row[0]['y'] - GIANT[1]) < 4


def test_the_galaxy_stays(field, result):
    m = _around(GALAXY, 6)
    assert np.allclose(result[0][m], field[0][m], atol=3 * NOISE)


def test_untouched_pixels_far_from_bright_stars(field, result):
    """Where the mask says 0 only a bright star's halo has been taken off."""
    m = (result[1].mask(np.s_[:, :]) == 0) & np.isfinite(field[0])
    for xy, r in ((GIANT, 900), (BRIGHT, 400), (GUIDE, 300)):
        m &= ~_around(xy, r)
    assert m.sum() > 10_000
    same = field[0][m] == result[0][m]
    assert same.mean() > 0.8            # the rest: halos of mid-bright stars


def test_no_data_stays_no_data(field, result):
    assert np.isnan(result[0][:, :6]).all()
    assert (result[1].mask(np.s_[:, :6]) == 0).all()


def test_blocks_leave_no_trace(field, result, monkeypatch):
    monkeypatch.setattr(rs, 'BLOCK', 512)
    monkeypatch.setattr(rs._blocks, '__defaults__', (512,))
    small, _ = _run(field[0], blank_radius=80)
    d = small - result[0]
    assert 1.48 * np.nanmedian(np.abs(d)) < 0.5 * NOISE
    seam = np.nanmedian(small[:, 512] - small[:, 511])
    assert abs(seam) < 0.3 * NOISE


def test_same_seed_same_picture(field, result):
    again, _ = _run(field[0], blank_radius=80)
    assert np.array_equal(again, result[0], equal_nan=True)


def test_blank_radius_zero_fills_everything(field):
    out, r = _run(field[0], blank_radius=0, noise=False)
    assert np.isfinite(out[_around(GIANT, 60)]).all()
    assert not (r.mask(np.s_[:, :]) == rs.BLANK).any()


def test_empty_sky_is_left_alone():
    img = np.random.default_rng(1).normal(1, .1, (600, 600)).astype(np.float32)
    out, r = _run(img)
    assert r.stars == [] and (out == img).mean() > 0.995


def _mosaic(root, img, tile=1024):
    w = WCS(naxis=2)
    w.wcs.ctype = 'RA---TAN', 'DEC--TAN'
    w.wcs.crval = 316.2, 43.9
    w.wcs.crpix = N / 2, N / 2
    w.wcs.cdelt = -0.11 / 3600, 0.11 / 3600
    os.makedirs(root / 'tiles')
    for ty, y in enumerate(range(0, N, tile)):
        for tx, x in enumerate(range(0, N, tile)):
            c = np.s_[y:y + tile, x:x + tile]
            h = w.to_header()
            h['CRPIX1'] -= x
            h['CRPIX2'] -= y
            h.update(MOSX0=x, MOSY0=y, MOSNX=N, MOSNY=N, MOSLABEL=root.name,
                     FILTER='F106', BUNIT='MJy/sr')
            sci = img[c]
            fits.HDUList([
                fits.PrimaryHDU(),
                fits.CompImageHDU(sci, h, name='SCI', compression_type='RICE_1'),
                fits.CompImageHDU(np.full(sci.shape, .02, np.float32), name='ERR'),
                fits.CompImageHDU(np.full(sci.shape, 3, np.int16), name='NEXP'),
            ]).writeto(root / 'tiles' / f'{root.name}_x{tx:02d}y{ty:02d}.fits.fz')
    (root / 'mosaic_members.csv').write_text('exposure,visit_id\n1,0108909002001001001\n')


def test_folder(field, tmp_path, monkeypatch):
    monkeypatch.setenv('ROMAN_CMDLOG', '0')
    src = tmp_path / 'mosaics' / 'filter_F106_n3'
    src.mkdir(parents=True)
    _mosaic(src, field[0])
    assert rs.main([str(tmp_path / 'mosaics')]) == 0
    out = tmp_path / 'mosaics_nostars' / 'filter_F106_n3'
    names = lambda p: sorted(q.name for q in (p / 'tiles').iterdir())
    assert names(out) == names(src)
    assert (out / 'mosaic_members.csv').read_text() == (src / 'mosaic_members.csv').read_text()
    assert (out / 'filter_F106_n3_hips' / 'properties').exists()
    assert list(out.glob('*.png')) and (out / 'removed_stars.csv').exists()
    f = 'filter_F106_n3_x01y00.fits.fz'
    with fits.open(src / 'tiles' / f) as a, fits.open(out / 'tiles' / f) as b:
        assert [h.name for h in b] == [h.name for h in a] + ['STARMASK']
        assert b['SCI'].header['STARSOUT'] is True and 'STARSOUT' not in a['SCI'].header
        for k in ('CRPIX1', 'CRVAL1', 'MOSX0', 'MOSLABEL', 'FILTER'):
            assert a['SCI'].header[k] == b['SCI'].header[k]
        assert np.array_equal(a['ERR'].data, b['ERR'].data)
        assert set(np.unique(b['STARMASK'].data)) <= {0, 1, 2}
        assert np.nanmax(b['SCI'].data) < np.nanmax(a['SCI'].data)
    # a second run does not overwrite, unless told to; nor does it run on itself
    assert rs.main([str(src), '--no-hips', '--no-png']) == 1
    assert rs.main([str(src), '--no-hips', '--no-png', '--overwrite']) == 0
    assert not list(out.glob('*.png'))
    assert rs.main([str(out)]) == 1


def test_never_replaces_a_folder_it_did_not_make(field, tmp_path):
    src = tmp_path / 'm' / 'a'
    src.mkdir(parents=True)
    _mosaic(src, field[0])
    other = tmp_path / 'other'
    other.mkdir()
    (other / 'precious.txt').write_text('x')
    with pytest.raises(FileExistsError):
        rs.remove_from_mosaic(src, other, overwrite=True)
    assert (other / 'precious.txt').exists()


def test_plain_fits(field, tmp_path):
    p = tmp_path / 'picture.fits'
    fits.PrimaryHDU(field[0]).writeto(p)
    out = rs.remove_from_fits(str(p))
    assert os.path.basename(out) == 'picture_nostars.fits'
    with fits.open(out) as h:
        assert h[0].data.shape == (N, N) and h['STARMASK'].data.max() >= 1
