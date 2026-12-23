"""Shared filter list and plot settings for the PID 1085 Vega grating scripts.

Passes 5-8, 19-20 (F062, F087, F146) came as MAST L2; passes 9-18 (F106, F129,
F158, F184, F213) were reduced locally L1 -> L2 (romancal 1.2.0, roman_0104,
_runs/l1-vega1085-20261217T193454Z). Set VEGA_FILTERS=F062,F087,F146 to rerun
on a subset (e.g. to reproduce the 2026-12-11 figures).
"""
import os

ALL_FILTERS = ('F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213')
FILTERS = tuple(os.environ['VEGA_FILTERS'].upper().split(',')) if os.environ.get('VEGA_FILTERS') else ALL_FILTERS
FEATS = 'AB'
# colours ordered by wavelength (F146 is the wide filter: kept red as before)
FC = {'F062': '#4060c0', 'F087': '#30a060', 'F106': '#1fa0a0', 'F129': '#90a020',
      'F146': '#c04040', 'F158': '#e08a20', 'F184': '#a0306a', 'F213': '#5a3a20'}
# arms whose in-band streak is saturated (no usable spectrum / contrast)
SAT = {('F062', 'A')}
CASES_ALL = [(f, ft) for f in FILTERS for ft in FEATS]
CASES = [c for c in CASES_ALL if c not in SAT]
WIDE = {'F146'}
NC = min(4, len(FILTERS))           # columns in filter-grid figures
NROW = -(-len(FILTERS) // NC)       # filter rows

# Vega's H lines, vacuum µm (Balmer, Paschen, Brackett)
LINES = {'Hα': 0.65646, 'P11': 0.88642, 'P10': 0.90174, 'P9': 0.92315, 'Pε': 0.95486,
         'Pδ': 1.00521, 'Pγ': 1.09411, 'Pβ': 1.28216,
         'Br13': 1.61137, 'Br12': 1.64117, 'Br11': 1.68111, 'Br10': 1.73669, 'Pα': 1.87561, 'Brγ': 2.16612}


def ylim_hi(f):
    return 2.6 if f in WIDE else 1.8


def fax(ax, i, j):
    """Axis for feature row i (0 = A, 1 = B) and filter j in a (2·NROW, NC) grid."""
    return ax[2 * (j // NC) + i, j % NC]


def grid_size(w=5.3, h=4.2):
    return (w * NC, h * 2 * NROW)


def is_sat(f, feat):
    return (f, feat) in SAT
