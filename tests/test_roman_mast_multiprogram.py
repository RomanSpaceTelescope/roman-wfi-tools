"""Mixed-program selection: --program N,M, --exposure-list, --mix-programs."""
from types import SimpleNamespace

from astropy.table import Table

import roman_mast as rm
from roman_fits import _group_exposures


def test_parse_programs():
    assert rm._parse_programs('1084') == 1084
    assert rm._parse_programs('1084, 1035,1084') == (1035, 1084)


def _res():
    names = [f'r{v}_{e}_wfi{s:02d}_f158' for v, e in
             [('0108401001001001001', '0001'), ('0103504001001001001', '0001'),
              ('0103504001001001001', '0002')] for s in (1, 2)]
    t = Table({'fileSetName': names, 'visit_id': [n[1:20] for n in names],
               'detector': ['WFI01', 'WFI02'] * 3, 'optical_element': ['F158'] * 6})
    f = Table({'filename': [n + '_cal.asdf' for n in names]})
    return rm.DataResults(search={}, data_level=2, results=t, products=None,
                          filtered=f, missions=None, kind_names=['cal'])


def test_exposure_list_csv(tmp_path):
    p = tmp_path / 'c.csv'
    p.write_text('fileSetName,use\n'
                 'r0103504001001001001_0001_wfi01_f158,True\n'
                 'r0103504001001001001_0002_wfi01_f158,False\n')
    keys = rm.read_exposure_list(str(p))
    assert keys == {'r0103504001001001001_0001'}
    res = rm._keep_exposures(_res(), set(keys))
    assert len(res.results) == 2 and len(res.filtered) == 2
    res = rm._keep_exposures(_res(), set(keys), keep_other_programs=True)
    assert res.n_exposures == 2        # 1084 kept whole + the listed 1035 one


def test_exposure_list_text(tmp_path):
    p = tmp_path / 'l.txt'
    p.write_text('# extras\n/x/r0103504001001001001_0002_wfi07_f158_cal.asdf\n')
    assert rm.read_exposure_list(str(p)) == {'r0103504001001001001_0002'}


def test_dither_mix_programs():
    exps = [SimpleNamespace(program=p, optical_element='F158', ra=None, dec=None, ra_v1=264.0,
                            dec_v1=73.0, pa_v3=264.0) for p in (1084, 1035)]
    assert len(_group_exposures(exps, ['dither'])) == 2
    g = _group_exposures(exps, ['dither'], mix_programs=True)
    assert len(g) == 1 and g[0][0] == 'filter_F158_dither01'
