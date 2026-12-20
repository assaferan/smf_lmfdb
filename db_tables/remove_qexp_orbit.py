"""
Remove the stored Fourier coefficients of newform orbits found to be wrong (e.g. 2.K.70.4.2.a.b: an
old form of the other Fricke sign, matched on one rational eigenvalue): their smf_qexp_coeffs and
smf_qexp_short rows, their qexp_* columns of smf_hecke_nf (set to NULL), and the smf_qexp_reduction
rows of their levels that no other orbit with coefficients uses (classes only these orbits have).

    sage -python -m smf_lmfdb.db_tables.remove_qexp_orbit LABEL [LABEL ...] [--datafile PREFIX] [--apply]

Dry run (default): what would be removed, and PREFIX_backup.json with every row and value removed
(written in the dry run too, so it can be checked).  --apply: writes the backup again, then
deletes and nulls, and checks that nothing of the orbits remains.  Not one transaction: restore
from the backup if a step fails.
"""
import argparse
import json

from lmfdb import db

QEXP_COLS = ['qexp_prec', 'qexp_order_index', 'qexp_order_numerators', 'qexp_order_denominators',
             'qexp_ideal_index', 'qexp_ideal', 'qexp_normalization']
key = lambda r: (tuple(int(x) for x in r['qf_legendre']), tuple(int(x) for x in r['qf_tag']))


def plan(labels):
    H, C, S, R = db.smf_hecke_nf, db.smf_qexp_coeffs, db.smf_qexp_short, db.smf_qexp_reduction
    cols = [c for c in QEXP_COLS if c in H.search_cols]
    out = {'orbits': [], 'reduction': []}
    by_level = {}
    for label in labels:
        h = H.lucky({'label': label}, ['label', 'hecke_orbit_code', 'level'] + cols)
        assert h is not None, "%s: no smf_hecke_nf row" % label
        c = int(h['hecke_orbit_code'])
        coeffs = list(C.search({'hecke_orbit_code': c}, ['hecke_orbit_code', 'qf_legendre', 'qf_tag', 'coeff']))
        short = list(S.search({'hecke_orbit_code': c}, ['hecke_orbit_code', 'index', 'qf', 'coeff', 'trace']))
        out['orbits'].append({'label': label, 'hecke_orbit_code': c, 'level': h['level'],
                              'hecke_nf': {col: h.get(col) for col in cols}, 'coeffs': coeffs, 'short': short})
        by_level.setdefault(h['level'], set()).add(c)
    for N, codes in by_level.items():
        # the classes of the other orbits at this level with coefficients
        others = [int(r['hecke_orbit_code']) for r in H.search({'level': N, 'qexp_prec': {'$exists': True}}, ['hecke_orbit_code'])
                  if int(r['hecke_orbit_code']) not in codes]
        used = set()
        for c in others:
            used |= {key(r) for r in C.search({'hecke_orbit_code': c}, ['qf_legendre', 'qf_tag'])}
        mine = set()
        for o in out['orbits']:
            if o['level'] == N:
                mine |= {key(r) for r in o['coeffs']}
        only = mine - used
        rows = [r for r in R.search({'level': N, 'family': 'K'}, ['level', 'family', 'index', 'is_minimal', 'qf_legendre', 'qf_tag', 'qf_orbit_rep'])
                if key(r) in only]
        out['reduction'] += rows
        print("level %d: %d other orbits with coefficients; reduction rows used only by the removed orbits: %d"
              % (N, len(others), len(rows)))
    return out, cols


def main(labels, apply=False, datafile='smf_remove_qexp'):
    out, cols = plan(labels)
    for o in out['orbits']:
        print("%s (code %d): smf_qexp_coeffs rows %d, smf_qexp_short rows %d, smf_hecke_nf fields to NULL: %s"
              % (o['label'], o['hecke_orbit_code'], len(o['coeffs']), len(o['short']),
                 {c: v for c, v in o['hecke_nf'].items() if c in ('qexp_prec', 'qexp_order_index', 'qexp_ideal_index', 'qexp_normalization')}))
    bk = datafile + '_backup.json'
    json.dump(out, open(bk, 'w'), default=str)
    print("backup written:", bk)
    if not apply:
        print("dry run; pass --apply to remove")
        return
    H, C, S, R = db.smf_hecke_nf, db.smf_qexp_coeffs, db.smf_qexp_short, db.smf_qexp_reduction
    n0 = (C.count(), S.count(), R.count())
    for o in out['orbits']:
        c = o['hecke_orbit_code']
        C.delete({'hecke_orbit_code': c})
        S.delete({'hecke_orbit_code': c})
        H.upsert({'hecke_orbit_code': c}, {col: None for col in cols})
    for r in out['reduction']:
        R.delete({'level': r['level'], 'family': r['family'], 'qf_legendre': r['qf_legendre'], 'qf_tag': r['qf_tag']})
    print("coeffs %d -> %d, short %d -> %d, reduction %d -> %d" % (n0[0], C.count(), n0[1], S.count(), n0[2], R.count()))
    for o in out['orbits']:
        c = o['hecke_orbit_code']
        h = H.lucky({'hecke_orbit_code': c}, cols)
        left = [col for col in cols if (h or {}).get(col) is not None]
        assert not C.exists({'hecke_orbit_code': c}) and not S.exists({'hecke_orbit_code': c}) and not left, (o['label'], left)
    print("checked: nothing of the orbits remains")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("labels", nargs="+")
    parser.add_argument("--datafile", default="smf_remove_qexp")
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    main(args.labels, apply=args.apply, datafile=args.datafile)
