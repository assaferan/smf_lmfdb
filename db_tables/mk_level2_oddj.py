"""
Build the smf_newspaces rows of odd j at level 2 for the families P (Gamma[2]) and S (Gamma_0(2)), over
the range of the stored level 2 rows (3 <= k <= 20; there j is even, <= 20, so here j odd, <= 19).
These spaces are 0 (fill_odd_j_zero).  Each row is the stored level 1 row of odd j of the family (its
columns, and which of them are NULL) with the level columns of a stored level 2 row of the family, and
the weight columns (label, weight, hecke_orbit_code, Nk2; analytic_conductor only if the stored level 2
rows have it, and they have not) computed as for the stored rows: the formulas are checked by regenerating them for every stored level 2 row of P and S.
Read-only; writes PREFIX.json for fill_odd_j_zero --new.
    sage -python -m smf_lmfdb.db_tables.mk_level2_oddj [--datafile PREFIX]
"""
import argparse
import json

import mpmath as mp
from lmfdb import db

mp.mp.prec = 53
LEVEL_COLS = ['level', 'level_primes', 'level_radical', 'level_is_prime', 'level_is_prime_power', 'level_is_square',
              'level_is_squarefree', 'level_is_powerful', 'level_is_prime_square', 'char_values']


def weight_cols(fam, N, k, j):
    nus = [mp.mpf(2 * k + j - 3) / 2, mp.mpf(j + 1) / 2]
    return {'label': '2.%s.%d.%d.%d.a' % (fam, N, k, j), 'weight': [k, j],
            'hecke_orbit_code': (j << 40) | (k << 32) | (N << 16) | (ord(fam) << 8) | 2,
            'Nk2': N * ((2 * k + j - 3) * (j + 1)) ** 2,
            'analytic_conductor': float(N * mp.fprod([(mp.exp(mp.digamma(mp.mpf(0.5) + nu)) / (2 * mp.pi)) ** 2 for nu in nus]))}


def main(datafile):
    t = db.smf_newspaces
    print("connected to", db.conn.info.host)
    out = []
    for fam in ('P', 'S'):
        stored = list(t.search({'family': fam, 'level': 2, 'degree': 2}, 3))
        # the stored level 2 rows of P and S have no analytic_conductor: follow them
        no_ac = all(s.get('analytic_conductor') is None for s in stored)
        bad = 0
        for s in stored:
            for c, v in weight_cols(fam, 2, *s['weight']).items():
                if c == 'analytic_conductor' and no_ac:
                    continue
                w = s.get(c)
                ok = abs(v - w) <= 1e-9 * abs(w) if c == 'analytic_conductor' and w is not None else v == w
                bad += not ok
        print("%s: %d stored level 2 rows, regenerated weight columns: %d mismatches" % (fam, len(stored), bad))
        assert stored and not bad
        tmpl = t.lucky({'family': fam, 'level': 1, 'degree': 2, 'weight': [3, 1]}, 3)
        assert tmpl, fam
        lev = stored[0]
        assert all(all(s.get(c) == lev.get(c) for c in LEVEL_COLS) for s in stored), fam
        have = {tuple(s['weight']) for s in stored}
        for k in range(3, 21):
            for j in range(1, 20, 2):
                assert (k, j) not in have
                r = {c: v for c, v in tmpl.items() if c != 'id'}
                r.update({c: lev.get(c) for c in LEVEL_COLS})
                r.update(weight_cols(fam, 2, k, j))
                if no_ac:
                    r['analytic_conductor'] = None
                out.append(r)
    labels = [r['label'] for r in out]
    assert not t.count({'label': {'$in': labels}})
    with open(datafile + '.json', 'w') as F:
        json.dump(out, F, default=int)   # sage Integers from the db
    print("wrote %s.json: %d rows" % (datafile, len(out)))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument('--datafile', default='level2_oddj')
    main(ap.parse_args().datafile)
