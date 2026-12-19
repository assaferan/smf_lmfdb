"""
Add the column qexp_normalization to smf_hecke_nf and fill it for the orbits with stored Fourier
coefficients (qexp_prec not NULL):

  'rational'       qexp_ideal_index NULL: the coefficients are only scaled to coprime integer
                   coordinates in the Hecke ring (unique up to sign), as the Hecke field has no known
                   maximal order or its class group was not computed within the budget;
  'unconditional'  Hecke field Q;
  'GRH'            Hecke field of degree > 1: the normalization by the ideal of the coefficients
                   uses the unit group and the class group from PARI's bnfinit without bnfcertify
                   (qexp_from_eigenforms.qexp_normalization), so it assumes GRH.

The rule is that of qexp_from_eigenforms.qexp_normalization, which qexp_batch and qexp_vector
write for new orbits, and of load_qexp.normalization_of for older stage files.

Dry run (default): the counts, a check against qexp_order_denominators, and PREFIX.txt (the
update file keyed by hecke_orbit_code).  --apply: adds the column (or updates its description),
loads the file with update_from_file, and reads every row back.

    sage -python -m smf_lmfdb.db_tables.add_qexp_normalization [--datafile PREFIX] [--apply]
"""
import argparse
from collections import Counter

from lmfdb import db

COL = 'qexp_normalization'
DESC = ("How the stored Fourier coefficients of this orbit (smf_qexp_coeffs) are normalized: "
        "'unconditional' (Hecke field Q, unique up to sign); "
        "'GRH' (Hecke field of degree > 1: the coefficients generate O' or the integral ideal of least "
        "index in their class, reduced by units of O', with the class group and units computed by PARI "
        "without certification, so this normalization assumes GRH); "
        "'rational' (only scaled to coprime integer coordinates in the Hecke ring, unique up to sign; "
        "qexp_order_index and qexp_ideal_index are NULL).  NULL if no coefficients are stored")


def value(r):
    if r.get('qexp_ideal_index') is None:
        return 'rational'
    return 'unconditional' if len(r['field_poly']) == 2 else 'GRH'


def rows():
    out = []
    for r in db.smf_hecke_nf.search({'qexp_prec': {'$exists': True}},
                                    ['label', 'hecke_orbit_code', 'field_poly', 'qexp_ideal_index', 'qexp_order_index',
                                     'qexp_order_denominators']):
        v = value(r)
        # consistency: one order denominator exactly over Q; the two indices NULL together
        assert (r.get('qexp_order_index') is None) == (r.get('qexp_ideal_index') is None), r['label']
        assert (len(r['qexp_order_denominators']) == 1) == (len(r['field_poly']) == 2), r['label']
        out.append({'hecke_orbit_code': int(r['hecke_orbit_code']), COL: v, 'label': r['label']})
    return out


def main(apply=False, datafile='smf_qexp_normalization'):
    H = db.smf_hecke_nf
    R = rows()
    cnt = Counter(r[COL] for r in R)
    present = COL in H.search_cols
    print("smf_hecke_nf rows with coefficients: %d; %s; column present: %s" % (len(R), dict(cnt), present))
    print("rational:", sorted(r['label'] for r in R if r[COL] == 'rational'))
    if present:
        old = {int(r['hecke_orbit_code']): r.get(COL) for r in H.search({'qexp_prec': {'$exists': True}}, ['hecke_orbit_code', COL])}
        print("rows whose stored value would change:", sum(1 for r in R if old.get(r['hecke_orbit_code']) != r[COL]))
    fname = datafile + '.txt'
    with open(fname, 'w') as F:
        F.write("hecke_orbit_code|%s\nbigint|text\n\n" % COL)
        for r in R:
            F.write("%d|%s\n" % (r['hecke_orbit_code'], r[COL]))
    print("wrote %s (%d rows)" % (fname, len(R)))
    if not apply:
        print("dry run; pass --apply to write")
        return
    if not present:
        H.add_column(COL, 'text', description=DESC)
    elif H.column_description(COL) != DESC:
        H.column_description(COL, DESC)
    H.update_from_file(fname, label_col='hecke_orbit_code')
    got = {int(r['hecke_orbit_code']): r.get(COL) for r in H.search({'qexp_prec': {'$exists': True}}, ['hecke_orbit_code', COL])}
    bad = [r['label'] for r in R if got.get(r['hecke_orbit_code']) != r[COL]]
    others = H.count({COL: {'$exists': True}}) - len(R)
    print("read back %d rows, %d mismatches; rows without coefficients that have a value: %d" % (len(R), len(bad), others))
    assert not bad and not others, (bad[:10], others)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--datafile", default="smf_qexp_normalization")
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    main(apply=args.apply, datafile=args.datafile)
