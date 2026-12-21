"""
The eigenforms of Gamma_0(2) (family S, level 2) from the stored ones of Gamma[2] (family P, level 2).

Gamma[2] is normal in Gamma_0(2), and Gamma_0(2)/Gamma[2] is the Siegel parabolic subgroup of
Sp(4, F_2) = S_6, of index 15, whose permutation character is s[6] + s[4,2] + s[2,2,2]
(Dimension_formulas/old_dims.py).  So M_{k,j}(Gamma_0(2)) is the Gamma_0(2)-invariant part of
M_{k,j}(Gamma[2]), and an eigensystem (at the odd primes) of Gamma[2] occurs in M_{k,j}(Gamma_0(2))
once for each copy of s[4,2] or s[2,2,2] in its S_6-isotypic part (s[6] is level 1, old).  Its
Hecke eigenvalues at odd p, field, Hecke ring and L-function are those of the Gamma[2] row.

The multiplicities at Gamma_0(2), per type of the stored Gamma[2] rows (only new eigensystems are
stored at level 2, so the level 1 ones are not in the plan; they are the old part):
- G: the number of pieces s[4,2], s[2,2,2] in which the eigensystem occurs, from the
  CovariantsBinarySextics input (data/level2_hecke/J_K.json, as add_gamma2_forms reads it); a space
  with G rows and no input file is not derivable.
- P (Saito-Kurokawa, Bergstrom-Faber-van der Geer Conj. 7.6 = Hecke_Eigenvalues/Gamma2_lifts): k even,
  f of level 2 with w_2 = +1 in s[4,2], -1 in s[2,2,2]: 1; k odd (s[1^6], s[5,1], s[3^2]): 0.
- Y (Yoshida, Conj. 7.4): (f, g) of level 2 with equal signs in s[2,2,2]: 1; opposite signs (s[1^6])
  and level 4 (s[2,1^4]): 0.  P and Y are also checked against the pieces of the input, if any.
- Q (Klingen Eisenstein series of h of weight k + j): h of level 2: 2, h of level 4: 0, as the
  boundary gives dim E_Q(Gamma_0(2)) = 2 dim S_{k+j}(Gamma_0(2)) = 4 d_1 + 2 d_2.
- F: 0 (the Siegel Eisenstein series of Gamma_0(2) are old).

Checks, per space 2.S.2.k.j.a: the sum of multiplicity * dim is new_eis_Q_dim, new_eis_F_dim (per
type) and new_cusp_dim (G + P + Y: the type split of the cusp dimensions of S is not stored, and
is set here: new_cusp_X_dim, and cusp_X_dim = new + the stored old_cusp_X_dim); every stored G row
of the Gamma[2] space is an input eigensystem, and every input eigensystem without a stored row is
of level 1 (gamma2_level1.match_level1).  Only spaces whose Gamma[2] space is complete (num_forms
set) are planned: no partly populated spaces.

The rows: a copy of the Gamma[2] rows (smf_newforms, smf_hecke_nf, smf_hecke_cc, smf_hecke_traces),
with family S, the multiplicity above, and the labels and orbit codes of the S space (numbered as
the stored level 2 rows: the scheme before the type labels, common_populate.old_numbering).
Atkin-Lehner: Gamma_0(2) has an Atkin-Lehner involution at 2, whose eigenvalue the Gamma[2] data
does not give: atkin_lehner_eigenvals, atkin_lehner_string and fricke_eigenval are left NULL.
The prime 2: Gamma_0(2) has a Hecke operator T(2), and the Gamma[2] rows of the lifts carry the
unramified formula at 2 (a_2(f) + 2^(k-1) + 2^(k-2) for P), which need not be its eigenvalue on the
Gamma_0(2)-invariant vector.  So every entry at p = 2 and at even n is NULL in the copies, as in the
stored G rows: index 0 of the lambda_p arrays, the even n of traces and an, the rows of
smf_hecke_traces with n even, and trace_hash and qexp_display.
smf_newspaces: num_forms, traces (sum of multiplicity * traces, gamma2_level1.space_traces) and the
cusp type columns; smf_hecke_newspace_traces: the rows of the space traces.

Usage (from the lmfdb root):
    sage -python -m smf_lmfdb.db_tables.add_gamma0_2_from_gamma2 --data DIR [--datafile PREFIX] [--maxk 20]   # dry run
    ... --apply

--apply needs the host grace; it re-runs every check, inserts the rows, updates smf_newspaces with
update_from_file (undo: reload_revert, or table.update with the values of the backup table if
reload_revert fails to log) and reads everything back.  To undo the inserts, delete the
rows of PREFIX_newforms.json by label and the others by hecke_orbit_code.
"""
import argparse
import json
import os
import sys
from collections import Counter, defaultdict

from sage.all import ZZ

from lmfdb import db
from smf_lmfdb.db_tables.common_populate import old_numbering
from smf_lmfdb.db_tables.fix_sk_traces import write_update_file
from smf_lmfdb.db_tables.fix_sk_invalid_lifts import jsonable as _jsonable


def jsonable(x):
    """fix_sk_invalid_lifts.jsonable, but a Python float stays a float: smf_hecke_cc holds float8 columns
    (embedding roots, error bounds, normalized eigenvalues), which int() would truncate."""
    if isinstance(x, (list, tuple)):
        return [jsonable(y) for y in x]
    if isinstance(x, dict):
        return {k: jsonable(v) for k, v in x.items()}
    if isinstance(x, float):
        return x
    return _jsonable(x)
from smf_lmfdb.db_tables.add_gamma2_forms import Orbit, PRIMES
from smf_lmfdb.db_tables.gamma2_level1 import level1_forms, match_level1, space_traces

G0_PIECES = ('4,2', '2,2,2')          # the S_6 irreducibles with a Gamma_0(2)-invariant vector, s[6] apart
HOLO = 'ModularForm/GL2/Q/holomorphic/'
AL_COLS = ['atkin_lehner_eigenvals', 'atkin_lehner_string', 'fricke_eigenval']
TYPE_COL = {'G': 'cusp_G_dim', 'P': 'cusp_P_dim', 'Y': 'cusp_Y_dim', 'F': 'eis_F_dim', 'Q': 'eis_Q_dim'}
SPACE_COLS = ['num_forms', 'traces', 'cusp_G_dim', 'cusp_P_dim', 'cusp_Y_dim',
              'new_cusp_G_dim', 'new_cusp_P_dim', 'new_cusp_Y_dim']
EIS_COLS = ['eis_dim', 'new_eis_dim', 'old_eis_dim', 'eis_F_dim', 'new_eis_F_dim', 'old_eis_F_dim',
            'eis_Q_dim', 'new_eis_Q_dim', 'old_eis_Q_dim']
FILL_COLS = EIS_COLS + ['total_dim', 'new_total_dim', 'old_total_dim']


def classical(url):
    """(level, label, Atkin-Lehner sign at 2 or None) of a classical newform from its URL."""
    assert url.startswith(HOLO), url
    label = '.'.join(url[len(HOLO):].split('/'))
    f = db.mf_newforms.lucky({'label': label}, ['level', 'atkin_lehner_string'])
    assert f, url
    s = f.get('atkin_lehner_string')
    return f['level'], label, (None if not s else (1 if s == '+' else -1))


def lift_mult(r, k):
    """The multiplicity at Gamma_0(2) of a stored lift or Eisenstein row of Gamma[2]."""
    T = r['aut_rep_type']
    if T == 'F':
        return 0
    cl = [classical(u) for u in r['related_objects']]
    if T == 'Q':
        (N, _, _), = cl
        assert N in (2, 4), (r['label'], N)
        return 2 if N == 2 else 0
    if T == 'P':
        (N, _, _), = cl
        assert N in ((2,) if k % 2 == 0 else (2, 4)), (r['label'], N)
        return 1 if k % 2 == 0 else 0
    if T == 'Y':
        (N1, _, s1), (N2, _, s2) = cl
        assert N1 == N2 and N1 in (2, 4), (r['label'], cl)
        return 1 if (N1 == 2 and s1 == s2) else 0
    raise ValueError((r['label'], T))


def input_groups(fname):
    """{odd traces of lambda_p: (is_lift, [pieces])} of the eigensystems of the input file."""
    d = json.load(open(fname))
    groups = defaultdict(list)
    for lam, P in d['pieces'].items():
        for o in P['orbits']:
            orb = Orbit(d, lam, P['irrep_dim'], o)
            groups[(orb.is_lift, orb.key())].append(orb)
    out = {}
    for (is_lift, _), os_ in groups.items():
        o = os_[0]
        tr = tuple(int(o.tr(o.lp[p])) for p in PRIMES[1:])
        assert tr not in out, (fname, tr[:3])
        out[tr] = {'is_lift': is_lift, 'pieces': [x.lam for x in os_], 'dim': o.degree,
                   'mult_P': sum(x.irrep_dim for x in os_)}
    return out


def odd_tr(r):
    return tuple(int(x) for x in r['trace_lambda_p'][1:len(PRIMES)])


def find(inp, tr):
    """The input eigensystem whose odd traces start with tr (the stored rows have p < 100 or p < 200)."""
    c = [k for k in inp if k[:len(tr)] == tr]
    assert len(c) <= 1, ('several input eigensystems', tr[:3])
    return c[0] if c else None


def plan_space(P, S, data_dir):
    lab, (k, j) = S['label'], S['weight']
    rep = {'space': lab, 'from': P['label']}
    stored = list(db.smf_newforms.search({'space_label': P['label']}))
    assert len(stored) == (P.get('num_forms') or 0), lab
    fname = os.path.join(data_dir, '%d_%d.json' % (j, k)) if data_dir else None
    inp = input_groups(fname) if fname and os.path.exists(fname) else None
    rep['input'] = fname if inp is not None else None
    forms, used = [], set()
    for r in stored:
        T = r['aut_rep_type']
        key = find(inp, odd_tr(r)) if inp is not None else None
        g = inp[key] if key is not None else None
        if T == 'G':
            if inp is None:
                return None, dict(rep, not_derivable='G rows and no input file')
            assert g and not g['is_lift'] and g['dim'] == r['dim'], (r['label'], 'no input eigensystem')
            assert g['mult_P'] == r['multiplicity'], (r['label'], g['mult_P'], r['multiplicity'])
            m = sum(1 for x in g['pieces'] if x in G0_PIECES)
        else:
            m = lift_mult(r, k)
            if g is not None and T in 'PY':
                m2 = sum(1 for x in g['pieces'] if x in G0_PIECES)
                assert g['is_lift'] and m == m2, (r['label'], m, m2, g['pieces'])
        if g is not None:
            used.add(key)
        if m:
            forms.append((r, m))
    # input eigensystems without a stored row: of level 1
    if inp is not None:
        L1 = level1_forms(k, j)
        for tr, g in inp.items():
            if tr in used:
                continue
            f = match_level1([None] + list(tr), g['dim'], 'P' if g['is_lift'] else 'G', L1, '%s %s' % (lab, g['pieces']))
            assert f, "%s: input eigensystem %s (pieces %s) is neither stored nor of level 1" % (lab, tr[:3], g['pieces'])
    # dimensions
    new = Counter()
    for r, m in forms:
        new[r['aut_rep_type']] += m * r['dim']
    cusp = new['G'] + new['P'] + new['Y']
    eis_fill = {}
    if S.get('new_eis_Q_dim') is None or S.get('new_eis_F_dim') is None:
        # k < 5: the Eisenstein dimensions of Gamma_0(p) are not stored.  If M_{k,j}(Gamma[2]) has no
        # Eisenstein series, neither has its Gamma_0(2)-invariant part, and they are 0.
        if P.get('eis_dim') != 0:
            return None, dict(rep, not_derivable='Eisenstein dimensions NULL and Gamma[2] eis_dim %s' % P.get('eis_dim'))
        assert not new['F'] and not new['Q'], lab
        for c in EIS_COLS:
            assert S.get(c) in (None, 0), (lab, c, S.get(c))
            eis_fill[c] = 0
        S = dict(S, **eis_fill)
        for c in ('total_dim', 'new_total_dim', 'old_total_dim'):
            base = c.replace('total', 'cusp')
            assert S.get(base) is not None, (lab, base)
            if S.get(c) is None:
                eis_fill[c] = S[base]
            assert S.get(c) in (None, S[base]), (lab, c)
    chk = {'new_cusp_dim': (S.get('new_cusp_dim'), cusp), 'new_eis_Q_dim': (S.get('new_eis_Q_dim'), new['Q']),
           'new_eis_F_dim': (S.get('new_eis_F_dim') or 0, new['F'])}
    rep['dim_check'] = chk
    bad = {c: v for c, v in chk.items() if v[0] != v[1]}
    if bad:
        return None, dict(rep, dim_mismatch=bad)
    upd = {'label': lab}
    upd.update(eis_fill)
    rep['eis_filled'] = eis_fill
    for T in 'GPY':
        c = TYPE_COL[T]
        old = S.get('old_' + c)
        assert old is not None, (lab, 'old_' + c)
        upd['new_' + c] = new[T]
        upd[c] = new[T] + old
    assert upd['cusp_G_dim'] + upd['cusp_P_dim'] + upd['cusp_Y_dim'] == S['cusp_dim'], (lab, upd, S['cusp_dim'])
    # the rows
    rows = []
    for r, m in forms:
        x = {c: v for c, v in r.items() if c != 'id' and c not in AL_COLS}
        x.update({'family': 'S', 'space_label': lab, 'multiplicity': m, 'from_label': r['label'],
                  'from_code': r['hecke_orbit_code']})
        rows.append(drop_2(x, 'smf_newforms'))
    num = old_numbering(rows, k, j) if rows else {}
    for x in rows:
        x['label'], x['hecke_orbit'], x['hecke_orbit_code'] = num[x['label']]
    upd['num_forms'], upd['traces'] = space_traces(rows) if rows else (0, None)
    if not rows:
        upd['traces'] = None
    rep['forms'] = [(x['from_label'], x['label'], x['aut_rep_type'], x['dim'], x['multiplicity']) for x in rows]
    return (rows, upd), rep


P2_LISTS = ['trace_lambda_p', 'trace_lambda_p_square', 'trace_lambda_p_square_0', 'trace_lambda_p_square_1',
            'trace_lambda_p_square_2', 'trace_display', 'lambda_p', 'lambda_p_square', 'lambda_p_square_0',
            'lambda_p_square_1', 'lambda_p_square_2', 'lambda_p_normalized', 'lambda_p_square_normalized']


def drop_2(x, table):
    """NULL the entries of row x at p = 2 and at even n (see the docstring)."""
    for c in P2_LISTS:
        if x.get(c):
            # smf_hecke_cc holds 2-dimensional float8 arrays: keep the shape ([NULL, NULL] at p = 2)
            first = [None] * len(x[c][0]) if table == 'smf_hecke_cc' and isinstance(x[c][0], list) else None
            x[c] = [first] + list(x[c][1:])
    if table == 'smf_newforms':
        if x.get('traces'):
            x['traces'] = [t if n % 2 else None for n, t in enumerate(x['traces'], 1)]
        x['trace_hash'] = None
        x['qexp_display'] = None
    if table == 'smf_hecke_nf' and x.get('an'):
        x['an'] = [t if n % 2 else 'NULL' for n, t in enumerate(x['an'], 1)]
    return x


def uniform(rows):
    """The rows with one set of keys (psycodict returns a row without its NULL columns; insert_many
    needs the same keys in every row): a missing key is None."""
    keys = set().union(*rows) if rows else set()
    return [dict({c: None for c in keys}, **r) for r in rows]


def copy_rows(table, rows, key='hecke_orbit_code', relabel=False):
    """The rows of table of the Gamma[2] orbits, with the S code (and family, label)."""
    out = []
    cols = db[table].search_cols
    for x in rows:
        for h in db[table].search({key: x['from_code']}):
            h = {c: v for c, v in h.items() if c != 'id'}
            h['hecke_orbit_code'] = x['hecke_orbit_code']
            if 'family' in cols:
                h['family'] = 'S'
            if 'hecke_orbit' in cols:
                h['hecke_orbit'] = x['hecke_orbit']
            if 'label' in h:
                assert h['label'].startswith(x['from_label']), (table, h['label'])
                h['label'] = x['label'] + h['label'][len(x['from_label']):]
            if table == 'smf_hecke_traces' and h['n'] % 2 == 0:
                continue
            out.append(drop_2(h, table))
    return out


def main(data_dir, base='gamma0_2', maxk=20, apply=False):
    Ps = {tuple(s['weight']): s for s in db.smf_newspaces.search({'family': 'P', 'level': 2}) if s['weight'][0] <= maxk}
    Ss = {tuple(s['weight']): s for s in db.smf_newspaces.search({'family': 'S', 'level': 2}) if s['weight'][0] <= maxk}
    summary, skipped, newforms, spaces = [], [], [], []
    for w in sorted(Ss):
        S, P = Ss[w], Ps.get(w)
        if S.get('num_forms') is not None:
            skipped.append((S['label'], 'already has forms'))
            continue
        if P is None or (P.get('num_forms') is None and (P.get('new_cusp_dim') or P.get('new_eis_dim'))):
            skipped.append((S['label'], 'Gamma[2] space not complete'))
            continue
        plan, rep = plan_space(P, S, data_dir)
        summary.append(rep)
        if plan is None:
            sys.stderr.write("%s: NOT planned: %s\n" % (S['label'], rep.get('not_derivable') or rep.get('dim_mismatch')))
            continue
        rows, upd = plan
        newforms += rows
        spaces.append(upd)
        sys.stderr.write("%s: %d forms %s, dims ok\n" % (S['label'], len(rows), dict(Counter(x['aut_rep_type'] for x in rows))))
    hnf = copy_rows('smf_hecke_nf', newforms)
    cc = copy_rows('smf_hecke_cc', newforms)
    ht = copy_rows('smf_hecke_traces', newforms)
    nst = []
    for u in spaces:
        S = [s for s in Ss.values() if s['label'] == u['label']][0]
        nst += [{'hecke_orbit_code': S['hecke_orbit_code'], 'n': n, 'trace_an': t}
                for n, t in enumerate(u['traces'] or [], 1) if t is not None]
    nf = [{c: v for c, v in x.items() if c not in ('from_label', 'from_code')} for x in newforms]
    labels, codes = [x['label'] for x in nf], [x['hecke_orbit_code'] for x in nf]
    assert len(set(labels)) == len(labels) and len(set(codes)) == len(codes)
    clash = {t: db[t].count({'hecke_orbit_code': {'$in': codes}}) if codes else 0
             for t in ('smf_newforms', 'smf_hecke_nf', 'smf_hecke_cc', 'smf_hecke_traces')}
    clash['smf_hecke_newspace_traces'] = db.smf_hecke_newspace_traces.count(
        {'hecke_orbit_code': {'$in': list({r['hecke_orbit_code'] for r in nst})}}) if nst else 0
    assert not any(clash.values()), clash
    for t, rows in (('smf_newforms', nf), ('smf_hecke_nf', hnf), ('smf_hecke_cc', cc), ('smf_hecke_traces', ht),
                    ('smf_hecke_newspace_traces', nst)):
        extra = set().union(*rows) - set(db[t].search_cols) - set(getattr(db[t], 'extra_cols', None) or []) if rows else set()
        assert not extra, (t, extra)
    print("planned %d spaces (%d not planned, %d skipped)" % (len(spaces), len(summary) - len(spaces), len(skipped)))
    for rep in summary:
        if 'not_derivable' in rep or 'dim_mismatch' in rep:
            print("   NOT planned:", rep['space'], rep.get('not_derivable') or rep.get('dim_mismatch'))
    for x in skipped:
        print("   skipped:", x)
    print("rows: smf_newforms %d %s, smf_hecke_nf %d, smf_hecke_cc %d, smf_hecke_traces %d, smf_hecke_newspace_traces %d; "
          "smf_newspaces updates %d" % (len(nf), dict(Counter(x['aut_rep_type'] for x in nf)), len(hnf), len(cc), len(ht),
                                         len(nst), len(spaces)))
    for name, rows in (('newforms', nf), ('hecke_nf', hnf), ('hecke_cc', cc), ('hecke_traces', ht), ('newspace_traces', nst)):
        with open('%s_%s.json' % (base, name), 'w') as F:
            json.dump(jsonable(rows), F)
    if spaces:
        cols = SPACE_COLS + [c for c in FILL_COLS if any(c in u for u in spaces)]
        # One update file has one column set; a space that does not change a column gets its stored
        # value there (not NULL), so the file is correct whether or not update_from_file is in place.
        for u in spaces:
            S = [s for s in Ss.values() if s['label'] == u['label']][0]
            for c in cols:
                if c not in u:
                    u[c] = S.get(c)
        write_update_file(base + '_newspaces_update.txt', db.smf_newspaces, 'label', spaces, cols)
    with open(base + '_summary.json', 'w') as F:
        json.dump(jsonable({'spaces': summary, 'skipped': skipped}), F, indent=1)
    print("wrote %s_{newforms,hecke_nf,hecke_cc,hecke_traces,newspace_traces,summary}.json, %s_newspaces_update.txt" % (base, base))
    if not apply:
        print("dry run; pass --apply to write")
        return
    assert db.conn.info.host == 'grace', db.conn.info.host
    # the rows first, the spaces last: a failure leaves no space whose num_forms counts rows not there
    db.smf_newforms.insert_many(uniform(jsonable(nf)))
    db.smf_hecke_nf.insert_many(uniform(jsonable(hnf)))
    db.smf_hecke_cc.insert_many(uniform(jsonable(cc)))
    db.smf_hecke_traces.insert_many(uniform(ht))
    db.smf_hecke_newspace_traces.insert_many(uniform(nst))
    db.smf_newspaces.update_from_file(base + '_newspaces_update.txt', label_col='label')
    bad = 0
    for x in nf:
        got = db.smf_newforms.lucky({'label': x['label']})
        bad += any(jsonable(got.get(c)) != jsonable(v) for c, v in x.items())
    for u in spaces:
        got = db.smf_newspaces.lucky({'label': u['label']}, cols)
        bad += any(jsonable(got.get(c)) != jsonable(u[c]) for c in cols if u[c] is not None)
    for x in cc:
        got = db.smf_hecke_cc.lucky({'label': x['label']})
        bad += got is None or any(jsonable(got.get(c)) != jsonable(v) for c, v in x.items())
    counts = {t: (db[t].count({'hecke_orbit_code': {'$in': codes}}), n)
              for t, n in (('smf_hecke_nf', len(hnf)), ('smf_hecke_cc', len(cc)), ('smf_hecke_traces', len(ht)))}
    print("read back: %d mismatching rows; (stored, expected) %s" % (bad, counts))
    assert not bad and all(a == b for a, b in counts.values())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--data", required=True, help="the directory data/level2_hecke (J_K.json)")
    parser.add_argument("--datafile", default="gamma0_2", help="prefix for the output files")
    parser.add_argument("--maxk", type=int, default=20)
    parser.add_argument("--apply", action="store_true", help="write to the database")
    args = parser.parse_args()
    main(args.data, args.datafile, maxk=args.maxk, apply=args.apply)
