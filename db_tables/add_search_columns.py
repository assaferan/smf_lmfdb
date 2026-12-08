"""
Columns of smf_newforms and smf_newspaces that the classical tables have and the search pages use
(mf_newforms, mf_newspaces), computed from data the tables already hold:

  analytic_conductor     both    N prod_nu (exp(psi(1/2 + nu)) / (2 pi))^2 over the shifts nu of
                                 Gamma_C(s + nu) of a spin L-function of weight (k, j):
                                 nu = (2k + j - 3)/2, (j + 1)/2 (Hodge types (0, 2k+j-3),
                                 (k-2, k+j-1)); as for classical newspaces it depends on the
                                 space only.  NULL where the level is not the conductor: family
                                 P at level 2, family S at level > 1; and for k + j/2 <= 1.  Checked against the 13
                                 Siegel L-functions of lfunc_lfunctions.
  level_is_powerful      both    every prime dividing N divides it twice (N = 1 included)
  level_is_prime_square  both    N = p^2
  hecke_ring_index       newforms   the product of hecke_ring_index_factorization (numeric)

    sage -python -m smf_lmfdb.db_tables.add_search_columns PREFIX [--apply]

Dry run: PREFIX_{newforms,newspaces}.txt (update_from_file format) and a summary.  --apply: adds
the columns that are missing (with their descriptions), loads the files, and reads every value back.
"""
import sys
from collections import Counter

from lmfdb import db
from sage.all import RealField, ZZ, factor, prod, psi

R = RealField(80)

DESC = {
    'analytic_conductor': 'analytic conductor of a spin L-function of this level and weight: N prod_nu (exp(psi(1/2+nu))/(2 pi))^2, nu = (2k+j-3)/2, (j+1)/2; NULL where the level is not the conductor (family P at level 2, family S at level > 1) and for k + j/2 <= 1',
    'level_is_powerful': 'whether the level is powerful (every prime dividing it divides it at least twice; 1 is powerful)',
    'level_is_prime_square': 'whether the level is the square of a prime',
    'hecke_ring_index': 'index of the coefficient ring in the maximal order of the coefficient field (the product of hecke_ring_index_factorization)',
}
TYPES = {'analytic_conductor': 'double precision', 'level_is_powerful': 'boolean', 'level_is_prime_square': 'boolean',
         'hecke_ring_index': 'numeric'}
COLS = {'smf_newforms': ['analytic_conductor', 'level_is_powerful', 'level_is_prime_square', 'hecke_ring_index'],
        'smf_newspaces': ['analytic_conductor', 'level_is_powerful', 'level_is_prime_square']}


def analytic_conductor(family, N, k, j):
    if not (family == 'K' or N == 1):
        return None
    nus = [R(2 * k + j - 3) / 2, R(j + 1) / 2]
    if min(nus) <= -0.5:          # k + j/2 <= 1: no spin L-function (psi has a pole at 0, -1, ...)
        return None
    return float(N * prod((psi(R(0.5) + nu).exp() / (2 * R.pi()))**2 for nu in nus))


def level_flags(N):
    f = factor(ZZ(N))
    return all(e >= 2 for _, e in f), (len(f) == 1 and f[0][1] == 2)


def values(table, r):
    k, j = r['weight']
    powerful, psq = level_flags(r['level'])
    out = {'analytic_conductor': analytic_conductor(r['family'], r['level'], k, j),
           'level_is_powerful': powerful, 'level_is_prime_square': psq}
    if table == 'smf_newforms':
        fa = r.get('hecke_ring_index_factorization')
        out['hecke_ring_index'] = None if fa is None else int(prod((ZZ(p)**int(e) for p, e in fa), ZZ(1)))
    return out


def fmt(v):
    if v is None:
        return r'\N'
    if isinstance(v, bool):
        return 't' if v else 'f'
    return repr(v) if isinstance(v, float) else str(v)


def main(prefix, apply):
    data = {}
    for t, cols in COLS.items():
        proj = ['label', 'family', 'level', 'weight'] + (['hecke_ring_index_factorization'] if t == 'smf_newforms' else [])
        rows = [(r['label'], values(t, r)) for r in db[t].search({}, proj)]
        data[t] = rows
        fn = '%s_%s.txt' % (prefix, t)
        with open(fn, 'w') as f:
            f.write('label|' + '|'.join(cols) + '\n')
            f.write('text|' + '|'.join(TYPES[c] for c in cols) + '\n\n')
            for l, v in rows:
                f.write(l + '|' + '|'.join(fmt(v[c]) for c in cols) + '\n')
        print(t, len(rows), 'rows;', {c: dict(Counter('null' if v[c] is None else (v[c] if isinstance(v[c], bool) else 'value') for _, v in rows)) for c in cols})
        print('  missing columns:', [c for c in cols if c not in db[t].search_cols], '; e.g.', rows[0])
    if not apply:
        print('dry run: nothing written')
        return
    for t, cols in COLS.items():
        T = db[t]
        for c in cols:
            if c not in T.search_cols:
                T.add_column(c, TYPES[c], description=DESC[c])
        T.update_from_file('%s_%s.txt' % (prefix, t), label_col='label')
        got = {r['label']: r for r in T.search({}, ['label'] + cols)}
        bad = [l for l, v in data[t] if any((got[l].get(c) is None) != (v[c] is None)
                                           or (v[c] is not None and (abs(float(got[l][c]) - v[c]) > 1e-9 * abs(v[c]) if c == 'analytic_conductor' else got[l][c] != v[c]))
                                           for c in cols)]
        print(t, 'read back:', len(data[t]) - len(bad), 'of', len(data[t]), bad[:5])


if __name__ == '__main__':
    main(sys.argv[1], '--apply' in sys.argv)
