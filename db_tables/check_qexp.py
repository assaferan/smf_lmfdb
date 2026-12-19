"""
Compare the db with a stage-2 file of qexp_batch (PREFIX.json), read-only: the coefficients of every
orbit of the file, the number of smf_qexp_reduction rows at its levels, and the qexp_* columns of
its smf_hecke_nf rows.  Independent of load_qexp (run it after a load, or on a 'replace' run of
qexp_batch to see what the current code would change).  Exit code 1 if anything differs.

    sage -python -m smf_lmfdb.db_tables.check_qexp PREFIX.json
"""
import json
import sys

from lmfdb import db

QEXP_COLS = ['qexp_prec', 'qexp_order_index', 'qexp_order_numerators', 'qexp_order_denominators', 'qexp_ideal_index', 'qexp_ideal']
NORM_COL = 'qexp_normalization'


def normalization_of(r):
    """As load_qexp.normalization_of (kept here so that this check stays independent of the loader)."""
    if r.get(NORM_COL):
        return r[NORM_COL]
    if r['qexp_ideal_index'] is None:
        return 'rational'
    return 'unconditional' if len(r['qexp_order_denominators']) == 1 else 'GRH'


def ints(v):
    return [[int(x) for x in row] for row in v] if v else None


def flat(v):
    return [int(x) for x in v] if v else None


def coeff_ints(c):
    """A stored coefficient as ints: a list (scalar weight) or a list of lists (j > 0)."""
    return [coeff_ints(x) for x in c] if isinstance(c, list) and c and isinstance(c[0], list) else [int(x) for x in c]


def main(fname):
    D = json.load(open(fname))
    C, R, H = db.smf_qexp_coeffs, db.smf_qexp_reduction, db.smf_hecke_nf
    key = lambda r: (r['hecke_orbit_code'], tuple(r['qf_legendre']), tuple(r['qf_tag']))
    codes = sorted({r['hecke_orbit_code'] for r in D['coeffs']})
    label = {r['hecke_orbit_code']: r['label'] for r in db.smf_newforms.search({'hecke_orbit_code': {'$in': codes}}, ['hecke_orbit_code', 'label'])}
    coeff_bad = []
    for c in codes:
        new = {key(r): r['coeff'] for r in D['coeffs'] if r['hecke_orbit_code'] == c}
        got = {key(r): coeff_ints(r['coeff']) for r in C.search({'hecke_orbit_code': c}, ['hecke_orbit_code', 'qf_legendre', 'qf_tag', 'coeff'])}
        if new != got:
            coeff_bad.append(label.get(c, c))
    levels = sorted({r['level'] for r in D['reduction']})
    nred = R.count({'level': {'$in': levels}}) if levels else 0
    print("orbits", len(codes), "coeff mismatches", len(coeff_bad), coeff_bad,
          "| reduction rows at the file's levels", nred, "file", len(D['reduction']))
    # keyed by hecke_orbit_code (older stage files without it: from the label)
    for r in D['hecke_nf']:
        if 'hecke_orbit_code' not in r:
            r['hecke_orbit_code'] = H.lucky({'label': r['label']}, 'hecke_orbit_code')
    hcodes = [int(r['hecke_orbit_code']) for r in D['hecke_nf'] if r['hecke_orbit_code'] is not None]
    cols = QEXP_COLS + ([NORM_COL] if NORM_COL in H.search_cols else [])
    got = {int(r['hecke_orbit_code']): r for r in H.search({'hecke_orbit_code': {'$in': hcodes}}, ['hecke_orbit_code'] + cols)}
    g = lambda r: got.get(int(r['hecke_orbit_code'])) if r['hecke_orbit_code'] is not None else None
    hb = [label.get(r['hecke_orbit_code'], r.get('label')) for r in D['hecke_nf'] if g(r) is None
          or [g(r).get(k) for k in ('qexp_prec', 'qexp_order_index', 'qexp_ideal_index')] != [r['qexp_prec'], r['qexp_order_index'], r['qexp_ideal_index']]
          or ints(g(r).get('qexp_order_numerators')) != r['qexp_order_numerators']
          or flat(g(r).get('qexp_order_denominators')) != r['qexp_order_denominators']
          or ints(g(r).get('qexp_ideal')) != r['qexp_ideal']
          or (NORM_COL in cols and g(r).get(NORM_COL) != normalization_of(r))]
    print("hecke_nf rows", len(got), "of", len(D['hecke_nf']), "mismatches", hb)
    print("totals: reduction", R.count(), "coeffs", C.count(), "hecke_nf with qexp_prec", H.count({'qexp_prec': {'$exists': True}}))
    return 1 if coeff_bad or hb or nred != len(D['reduction']) else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1]))
