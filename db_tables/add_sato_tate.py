"""
The Sato-Tate group of every row of smf_newforms, and the column sato_tate_group.

The group of a form is that of its Arthur parameter with the Arthur SL(2) forgotten: the
group controlling the joint distribution of the unitarised Satake parameters of its
tempered constituents, a subgroup of USp(4) of the motivic weight w = 2k + j - 3 (odd).
Labels are those of lmfdb/sato_tate_groups (w.4.X.n.ia; see st4_data there).

  G  generic: USp(4), w.4.A.1.1a.  A form with f (x) chi_D = f for a quadratic character
     chi_D (a self-twist, so lambda_p = 0 at the inert p, in every embedding) is induced
     from Q(sqrt D): N(SU(2)xSU(2)), w.4.B.2.1a.  The candidates are the forms whose traces
     vanish at every good inert prime for some D made of the primes dividing 2N; the
     eigenvalues of smf_hecke_nf decide.  Most candidates are inner twists
     (f (x) chi_D = sigma(f) for a Galois conjugate sigma: only the trace vanishes) and are
     generic.  A self-twist gets its group only if its source is in HILBERT_SOURCES (a
     Hilbert newform over Q(sqrt D), D > 0, Johnson-Leung--Roberts); else it is unconfirmed.
     A candidate without eigenvalues in smf_hecke_nf is unconfirmed too.
  Y  L(f, s) L(g, s - k + 2): SU(2)xSU(2), w.4.B.1.1a; N(U(1))xSU(2), w.4.C.2.1a, if
     exactly one of f, g has CM.
  P  zeta(s-k+1) zeta(s-k+2) L(f, s): SU(2) x {1}, w.4.G.1.1a; N(U(1)) x {1}, w.4.H.2.1a
     if f has CM.
  Q  L(h, s) L(h, s-k+2): the diagonal SU(2) in SU(2)xSU(2), which is SU(2)_2, w.4.E.1.1a
     (E_1); the diagonal N(U(1)), w.4.F.2.1c (C_{2,1}), if h has CM.
  F  the trivial group, w.4.I.1.1a.

The letters G, H, I (and the use of these groups for non-tempered representations) are a
proposal that the maintainers of the Sato-Tate group data have not agreed to yet (LMFDB/lmfdb
#7300, which serves their pages).  The types P, Q and F are written with these provisional
groups; if the decision differs, rerun this script with the agreed labels, or set them to NULL.  All characters are trivial (char_order 1); the script stops
otherwise.

Dry run: writes PREFIX.json (label -> group, type, status, note), PREFIX.txt (the
update_from_file file of the rows to write) and prints a summary.
--apply: saves the affected rows (id, label, current value) to BACKUP (a JSON file that must
not exist yet), adds the column (text, nullable) if it is missing, loads PREFIX.txt and reads
every row back.

    sage -python -m smf_lmfdb.db_tables.add_sato_tate [--datafile PREFIX] [--apply --backup BACKUP]
"""
import argparse
import json
import os
from collections import Counter
from itertools import combinations

from lmfdb import db
from sage.all import ZZ, fundamental_discriminant, kronecker_symbol, prime_range, prod

from smf_lmfdb.db_tables.fix_sk_traces import write_update_file

COL = 'sato_tate_group'
DESC = ('Label of the Sato-Tate group (a subgroup of USp(4) of weight 2k+j-3, see the Sato-Tate group pages): that of '
        'the Arthur parameter with the Arthur SL(2) forgotten; for the types P, Q and F (non-tempered) the groups '
        'are provisional; NULL where not known')
WRITE_TYPES = ('G', 'Y', 'P', 'Q', 'F')

# Sources of the self-twists of type G, found with Magma (HilbertCuspForms of weight [2,4] over
# Q(sqrt D), level of norm N/D^2): the unique newform F of the space has
# lambda_p = a_P(F) + a_Pbar(F) at every split p < 100 (an exact embedding of the coefficient
# fields), no a_P + a_Pbar = 0 there (F has no CM), and it is not a base change (its weight is
# not parallel).  The ideal is one of the two conjugate ideals of that norm (the conjugate form
# lives on the other), given by generators, w the second basis element of the ring of integers in
# Magma (w = (1+sqrt D)/2 for D = 5, 13, 17, w = sqrt 2 for D = 8).  Not in hmf_forms, which has
# parallel weight 2 only.
HILBERT_SOURCES = {
    '2.K.275.3.0.a.d': (5, 11, '(11, 2w+3)'),
    '2.K.475.3.0.a.i': (5, 19, '(19, 2w+8)'),
    '2.K.725.3.0.a.i': (5, 29, '(29, 2w+17)'),
    '2.K.775.3.0.a.h': (5, 31, '(31, 2w+5)'),
    '2.K.448.3.0.a.r': (8, 7, '(7, w+4)'),
    '2.K.896.3.0.a.be': (8, 14, '(-7w, -4w-2)'),
    '2.K.507.3.0.a.g': (13, 3, '(3, 2w+4)'),
    '2.K.578.3.0.a.i': (17, 2, '(2, w+2)'),
}

NF_COLS = ['id', 'label', 'level', 'weight', 'aut_rep_type', 'family', 'dim', 'char_order', 'related_objects', 'trace_lambda_p']


def motivic_weight(weight):
    k, j = weight
    return 2*k + j - 3


def classical_labels(row):
    """ the mf_newforms labels of the classical forms of a lift """
    return ['.'.join(o.split('/')[-4:]) for o in row.get('related_objects') or []]


def candidate_discs(row):
    """ the fundamental discriminants D, made of primes dividing 2N, with trace lambda_p = 0 at
    every good prime p inert in Q(sqrt D) (at least three of them) """
    N = row['level']
    vals = {p: t for p, t in zip(prime_range(10**4), row['trace_lambda_p'] or []) if t is not None and N % p}
    if sum(1 for t in vals.values() if t == 0) < 3:
        return []
    bad = ZZ(2*N).prime_factors()
    Ds = set()
    for n in range(len(bad) + 1):
        for S in combinations(bad, n):
            m = prod(S, ZZ(1))
            for s in [1, -1]:
                D = fundamental_discriminant(s*m)
                if D != 1:
                    Ds.add(int(D))
    hits = []
    for D in sorted(Ds, key=abs):
        inert = [p for p in vals if kronecker_symbol(D, p) == -1]
        if len(inert) >= 3 and all(vals[p] == 0 for p in inert):
            hits.append(D)
    return hits


def embedding_test(label, level, D):
    """ 'self-twist' if lambda_p = 0 (in the field) at every good inert prime with an eigenvalue,
    'inner twist' if it is not 0 at one of them, 'no eigenvalues' without smf_hecke_nf data """
    r = db.smf_hecke_nf.lucky({'label': label}, ['lambda_p'])
    if not r or not r.get('lambda_p'):
        return 'no eigenvalues'
    inert = [v for p, v in zip(prime_range(10**4), r['lambda_p'])
             if level % p and kronecker_symbol(D, p) == -1 and v is not None]
    if not inert:
        return 'no eigenvalues'
    return 'self-twist' if all(all(c == 0 for c in v) for v in inert) else 'inner twist'


def group(w, key):
    return '%d.4.%s' % (w, key)


def conjugate_pair(row, orbit):
    """ True if the lift's spin traces are the traces of one classical Hecke orbit {f, f^sigma} of
    dimension 2 without inner twists, at every prime where both are known (at least 10) """
    if not orbit or orbit['dim'] != 2 or orbit['inner_twist_count'] != 1:
        return False
    lam, tr = row.get('trace_lambda_p') or [], orbit.get('traces') or []
    ps = [p for p in prime_range(10**4)[:len(lam)] if p <= len(tr)]
    return len(ps) >= 10 and all(lam[i] == tr[p - 1] for i, p in enumerate(ps))


def classify(rows, cm, orbits=None):
    """ label -> {'group', 'type', 'status', 'note'}; status is 'write', 'proposal' or 'unconfirmed'.
    orbits: classical label -> {'dim', 'inner_twist_count', 'traces'} for the single sources of Yoshida lifts """
    orbits = orbits or {}
    out = {}
    for r in rows:
        t, w = r['aut_rep_type'], motivic_weight(r['weight'])
        assert w % 2 == 1, r['label']
        if r['char_order'] != 1:
            raise NotImplementedError("%s has a character of order %s" % (r['label'], r['char_order']))
        rec = {'type': t, 'group': None, 'status': 'write' if t in WRITE_TYPES else 'proposal', 'note': ''}
        srcs = classical_labels(r)
        if t == 'G':
            rec['group'] = group(w, 'A.1.1a')
            if not r.get('trace_lambda_p'):
                rec.update(group=None, status='unconfirmed', note='no traces')
            for D in candidate_discs(r):
                test = embedding_test(r['label'], r['level'], D)
                if test == 'inner twist':
                    rec['note'] = 'inner twist by chi_%d, not a self-twist' % D
                elif test == 'self-twist' and r['label'] in HILBERT_SOURCES and HILBERT_SOURCES[r['label']][0] == D:
                    D_, n, ideal = HILBERT_SOURCES[r['label']]
                    rec.update(group=group(w, 'B.2.1a'),
                               note='self-twist by chi_%d: Hilbert newform of weight [2,4] over Q(sqrt %d), level %s of norm %d' % (D, D, ideal, n))
                    break
                else:
                    rec.update(group=None, status='unconfirmed', note='%s for chi_%d; source not confirmed' % (test, D))
                    break
        elif t == 'Y' and len(srcs) == 1 and not cm[srcs[0]] and conjugate_pair(r, orbits.get(srcs[0])):
            # e.g. the Gamma[2] lifts 2.P.2.2.16.a.a and 2.P.2.2.20.a.a of weight (2, j): the source is
            # the orbit 4.18.a.a (4.22.a.a) of dimension 2, L = L(f, s) L(f^sigma, s), and f^sigma is not
            # a twist of f, so the group is SU(2)xSU(2) as for two sources
            rec.update(group=group(w, 'B.1.1a'), note='sources f, f^sigma in the orbit %s' % srcs[0])
        elif t == 'Y' and len(srcs) != 2:
            rec.update(group=None, status='unconfirmed', note='Yoshida lift with %d source forms: %s' % (len(srcs), srcs))
        elif t == 'Y':
            ncm = sum(bool(cm[s]) for s in srcs)
            if ncm == 0:
                rec['group'] = group(w, 'B.1.1a')
            elif ncm == 1:
                rec.update(group=group(w, 'C.2.1a'), note='CM: %s' % [s for s in srcs if cm[s]])
            else:
                rec.update(group=None, status='unconfirmed', note='both f and g have CM: not handled')
        elif t == 'P':
            assert len(srcs) == 1, r['label']
            rec['group'] = group(w, 'H.2.1a' if cm[srcs[0]] else 'G.1.1a')
            if cm[srcs[0]]:
                rec['note'] = 'f = %s has CM' % srcs[0]
        elif t == 'Q':
            assert len(srcs) == 1, r['label']
            rec['group'] = group(w, 'F.2.1c' if cm[srcs[0]] else 'E.1.1a')
            if cm[srcs[0]]:
                rec['note'] = 'h = %s has CM' % srcs[0]
        elif t == 'F':
            rec['group'] = group(w, 'I.1.1a')
        else:
            raise ValueError("%s: unknown type %s" % (r['label'], t))
        out[r['label']] = rec
    return out


def main(datafile='smf_sato_tate', apply=False, backup=None):
    table = db.smf_newforms
    rows = list(table.search({}, NF_COLS))
    labels = sorted({s for r in rows for s in classical_labels(r)})
    cm = {f['label']: f['is_cm'] for f in db.mf_newforms.search({'label': {'$in': labels}}, ['label', 'is_cm'])}
    assert len(cm) == len(labels), "classical forms not found: %s" % sorted(set(labels) - set(cm))[:5]
    single = sorted({classical_labels(r)[0] for r in rows if r['aut_rep_type'] == 'Y' and len(classical_labels(r)) == 1})
    orbits = {f['label']: f for f in db.mf_newforms.search({'label': {'$in': single}}, ['label', 'dim', 'inner_twist_count', 'traces'])}
    res = classify(rows, cm, orbits)

    summary = Counter((v['type'], v['group'].split('.', 2)[2] if v['group'] else None, v['status']) for v in res.values())
    print("%d rows of smf_newforms; column present: %s" % (len(rows), COL in table.search_cols))
    for key, n in sorted(summary.items(), key=str):
        print("  type %s  group w.4.%s  %s: %d" % (key[0], key[1], key[2], n))
    print("  G forms by note:")
    for note, n in sorted(Counter(v['note'].split(' by ')[0].split(':')[0] for v in res.values() if v['type'] == 'G').items()):
        print("    %s: %d" % (note or 'generic', n))
    for label, v in sorted(res.items()):
        if v['type'] == 'G' and v['note'] and 'inner twist' not in v['note']:
            print("    %s  %s  %s" % (label, v['group'], v['note']))
    with open(datafile + '.json', 'w') as F:
        json.dump(res, F, indent=0, sort_keys=True)
    print("wrote %s.json" % datafile)

    ids = {r['label']: r['id'] for r in rows}
    updates = [{'id': ids[label], 'label': label, COL: v['group']} for label, v in sorted(res.items())
               if v['status'] == 'write' and v['group']]
    fname = datafile + '.txt'
    with open(fname, 'w') as F:
        F.write("id|%s\nbigint|text\n\n" % COL)
        for u in updates:
            F.write("%d|%s\n" % (u['id'], u[COL]))
    print("wrote %s (%d rows to write, types %s)" % (fname, len(updates), "/".join(WRITE_TYPES)))
    if not apply:
        print("dry run; pass --apply --backup FILE to write")
        return

    if not backup:
        raise ValueError("--apply needs --backup")
    if os.path.exists(backup):
        raise ValueError("%s exists; not overwriting a backup" % backup)
    present = COL in table.search_cols
    cur = {r['id']: r.get(COL) for r in table.search({}, ['id', COL] if present else ['id'])}
    with open(backup, 'w') as F:
        json.dump({'table': table.search_table, 'column': COL, 'column_present': present,
                   'rows': [{'id': u['id'], 'label': u['label'], COL: cur.get(u['id'])} for u in updates]}, F)
    print("backed up %d rows to %s" % (len(updates), backup))
    if not present:
        table.add_column(COL, 'text', description=DESC)
    elif table.column_description(COL) != DESC:
        table.column_description(COL, DESC)
    write_update_file(fname, table, 'id', updates, [COL])
    table.update_from_file(fname, label_col='id')

    want = {u['id']: u[COL] for u in updates}
    got = {r['id']: r.get(COL) for r in table.search({}, ['id', COL])}
    bad = [i for i in got if got[i] != want.get(i)]
    print("%s: read back %d rows (%d set, %d NULL), %d mismatches"
          % (table.search_table, len(got), sum(v is not None for v in got.values()), sum(v is None for v in got.values()), len(bad)))
    assert not bad, bad[:10]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--datafile", default="smf_sato_tate")
    parser.add_argument("--apply", action="store_true")
    parser.add_argument("--backup", help="JSON file for the rows to be written (must not exist)")
    args = parser.parse_args()
    main(datafile=args.datafile, apply=args.apply, backup=args.backup)
