"""
Add the spaces 2.P.2.2.j.a (Gamma[2], weight (2, j), j even, j <= JMAX) and their lifts.

No space of family P, level 2 and k = 2 is stored, though three of its forms are
(2.P.2.2.{12,18,20}.a.a, the s[1^6] Yoshida lifts).  The cusp part is
Clery-van der Geer (arXiv:1709.01748): Thm 1.1 gives its Yoshida lifts (with their
S_6 multiplicities; Hecke_Eigenvalues/Gamma2_lifts.py, eigensystems), Prop. 1.5
gives S_{j,2}(Gamma[2]) = 0 for j < 12, and Conj. 1.2 says that the lifts span it.
So cusp_dim = cusp_Y_dim is the dimension of the lifts, proved for j < 12 and
conjectural for j >= 12.  The level-1 part is 0 (S_{j,2}(Gamma_2) = 0 for j <= 52,
Thm 1.3, and M_{j,2}(Gamma_2) = S_{j,2}(Gamma_2)), so every dimension is new.

The non-cusp part E_{j,2}(Gamma[2]) is known only for j <= 4; there is no dimension
formula for M_{j,2}(Gamma[2]) in general (Bergstrom-Clery, arXiv:2309.04388, Sec. 5):
  j = 0: the Siegel-Eisenstein series, s[2^3], of dimension 5 (S_2(Gamma[2]) = 0);
  j = 2: M_{2,2}(Gamma[2]) = 0 (Clery-van der Geer-Grushevsky, arXiv:1306.6018, Thm 22.1);
  j = 4: M_{4,2}(Gamma[2]) = s[2,1^4], of dimension 5, and S_{4,2} = 0 (ibid., Thm 23.1,
         Prop. 23.2): Klingen-Eisenstein series;
  j >= 6: unknown: the eis and total dimensions are NULL.
dims_proved is True for j <= 4 and False for j >= 6.

The Eisenstein forms (j = 0, 4; Hecke_Eigenvalues/Gamma2_lifts.eigensystems, which says why the
formulas hold at k = 2 although the series do not converge): one orbit each, of multiplicity 5,
  2.P.2.2.0.F.a.a (old label 2.P.2.2.0.a.a): type F, spin L-function zeta(s)^2 zeta(s-1)^2, lambda_p = 2(1 + p);
  2.P.2.2.4.Q.a.a (old label 2.P.2.2.4.a.a): type Q of h = 4.6.a.a, L(h, s)^2, lambda_p = 2 a_p(h);
with their smf_hecke_nf rows, built as the Q rows of level 2 (Gamma2_lifts.klingen_eisenstein).
At k = 2 the stored T_0(p^2), T_1(p^2), T_2(p^2) are scaled (Gamma2_lifts.K2_SCALE): p, p, 1 for
j = 4, as the Yoshida lifts of k = 2; p, p^2, p^2 for j = 0 (T_1(p^2) has denominator p^2 there).
The site (web_newform.hecke_scale) states the scaling for aut_rep_type Y only: it must be told
about F and Q of weight k = 2, with T_1 scaled by p^2 for j = 0.

For j > 0 the lifts go through add_level2_lifts.space_plan: new rows for the lifts
not stored, and the stored ones relabelled and refreshed (--refresh) as there.
num_forms is set where the forms fill the space (j <= 4), else NULL.

The new space rows are written to PREFIX_newspaces.json, the forms as in
add_level2_lifts, and PREFIX_label_map.json ({type label: [old label, old code, type code]}
for every orbit of the spaces).

Labels.  The rows carry the type labels (2.P.2.2.j.Y.a.x, common_populate.number_by_type and
make_orbit_code with the type), the stored ones included.  --old-labels: the labels and codes
of the scheme before the type labels (add_level2_lifts.space_plan: types F, Q, P, Y, G, then
(dim, trace_lambda_p)), for a load ahead of relabel_by_type, which then moves them to the type
labels of the map.  --apply refuses a scheme other than that of the stored smf_newforms rows.

Usage (from the lmfdb root, with write access to the db):
    sage -python -m smf_lmfdb.db_tables.add_level2_weight2 [--datafile PREFIX] [--refresh COLS] [--old-labels]          # dry run
    sage -python -m smf_lmfdb.db_tables.add_level2_weight2 [--datafile PREFIX] [--refresh COLS] [--old-labels] --apply

The rows keyed by the code of a stored form that moves (with --old-labels 2.P.2.2.20.a.a -> .a.b,
whose old code goes to the new lift of 4.22.a.a; with the type labels every stored form) follow it:
smf_hecke_cc (label f.c.e, hecke_orbit_code, hecke_orbit, one update per row) and smf_qexp_coeffs,
smf_qexp_short (hecke_orbit_code), the largest new orbit first, so that a code is free before it
is taken.  The dry run lists these moves and checks that every target code is free once the earlier
moves are done; it writes them, with the rows they change, to PREFIX_moves.json (undo: the moves
in reverse).  --apply makes them after the relabel of smf_newforms and smf_hecke_nf, and reads back.

The new forms (the lifts and the two Eisenstein series) need smf_hecke_cc rows:
add_hecke_cc append --newforms-json PREFIX_newforms.json --hecke-nf-json PREFIX_hecke_nf.json --all
makes them from the files (dry run; it skips a new form whose code still has the rows of the stored
form that moves, as 2.P.2.2.20.a.a with --old-labels).  After --apply, append with --labels from
the database: the moves have freed those codes.

After --apply, run fill_trace_tables.py, which adds the new forms to smf_hecke_traces and
smf_hecke_newspace_traces (the trace search pages).  It is needed even for the stored
forms: with --old-labels the relabel gives hecke_orbit_code X = 1 of 2.P.2.2.20 to the new
lift of 4.22.a.a with its conjugate, and the old form (now .b) gets a new one; with the
type labels every stored code changes (type bits).
"""
import argparse
import json
from collections import Counter

from lmfdb import db
from smf_lmfdb.db_tables.common_populate import common_entry_values, entry_add_common_columns, make_space_label, number_by_type
from smf_lmfdb.db_tables.fix_sk_invalid_lifts import jsonable
from smf_lmfdb.db_tables.fix_sk_traces import write_update_file
from smf_lmfdb.db_tables.add_search_columns import level_flags
from smf_lmfdb.db_tables.add_level2_lifts import DIM_COLS, make_orbit_code, nulls, space_plan
from smf_lmfdb.Hecke_Eigenvalues.Gamma2_lifts import check_sum, eigensystems, save_polredabs_cache

K = 2
LEVEL = 2
JMAX = 20
# old_dim = 0 needs S_{j,2}(Gamma_2) = 0, proved for j <= 52 (Clery-van der Geer, Thm 1.3)
JMAX_LEVEL1 = 52
TYPES = ['eis_F', 'eis_Q', 'cusp_P', 'cusp_Y', 'cusp_G']
# the Eisenstein dimensions, where known
EIS = {0: {'eis_F': 5, 'eis_Q': 0}, 2: {'eis_F': 0, 'eis_Q': 0}, 4: {'eis_F': 0, 'eis_Q': 5}}


def space_row(j, cols):
    E = eigensystems(K, j)
    sums = check_sum(E)
    assert set(sums) <= {'F', 'Q', 'Y'}, (j, sums)
    d = {t: 0 for t in TYPES}
    d['cusp_Y'] = int(sums.get('Y', 0))
    if j < 12:
        assert d['cusp_Y'] == 0, "j = %d: lifts of dimension %d, but S_{j,2}(Gamma[2]) = 0 (Prop. 1.5)" % (j, d['cusp_Y'])
    d.update(EIS.get(j, {'eis_F': None, 'eis_Q': None}))
    # the Eisenstein eigensystems are those of the known E_{j,2}(Gamma[2]), and fill it
    for t in 'FQ':
        assert int(sums.get(t, 0)) == (d['eis_' + t] or 0), "j = %d: %s eigensystems of dimension %s, eis_%s_dim %s" % (j, t, sums.get(t, 0), t, d['eis_' + t])
    e = common_entry_values(K, j, LEVEL, 'P')
    e = entry_add_common_columns(e, {'id': None})
    e['label'] = make_space_label(e)
    e['hecke_orbit_code'] = make_orbit_code(2, 'P', LEVEL, K, j, 1, 1)
    for t, v in d.items():
        e[t + '_dim'] = e['new_' + t + '_dim'] = v
        e['old_' + t + '_dim'] = 0
    for part, ts in (('eis', TYPES[:2]), ('cusp', TYPES[2:]), ('total', TYPES)):
        known = all(d[t] is not None for t in ts)
        e[part + '_dim'] = e['new_' + part + '_dim'] = sum(d[t] for t in ts) if known else None
        e['old_' + part + '_dim'] = 0
    e['dims_proved'] = j in EIS
    e.update(zip(('level_is_powerful', 'level_is_prime_square'), level_flags(LEVEL)))
    e['num_forms'] = None
    return E, {c: nulls(e.get(c)) for c in cols}


def label_scheme(label):
    """'type' for 2.F.N.k.j.T.c.x, 'old' for 2.F.N.k.j.c.x"""
    return {8: 'type', 7: 'old'}[len(label.split('.'))]


def type_relabel(new_rows, new_evs, upd, upd_ev, stored, label_map):
    """Move the rows of one space from the labels of space_plan (the scheme before the type labels)
    to the type labels, in place; label_map gets {type label: [old label, old code, type code]}."""
    by_id = {r['id']: r for r in stored}
    forms = [dict(r) for r in new_rows]
    for u in upd:
        f = dict(by_id[u['id']])
        f.update(u)
        forms.append(f)
    if not forms:
        return
    new = number_by_type(forms)
    for f in forms:
        label_map[new[f['label']][0]] = [f['label'], int(f['hecke_orbit_code']), int(new[f['label']][2])]
    for r in new_rows + upd:
        r['label'], r['hecke_orbit'], r['hecke_orbit_code'] = new[r['label']]
    for r in new_evs + upd_ev:
        r['label'], _, r['hecke_orbit_code'] = new[r['label']]


CC_FOLLOW = ('smf_hecke_cc',)
QEXP_FOLLOW = ('smf_qexp_coeffs', 'smf_qexp_short')


def code_moves(upd, stored):
    """The rows keyed by the code of a relabelled stored form, and the writes that make them follow it.
    Returns (moves, ops, backup): moves [old label, old code, new label, new code, new hecke_orbit], the
    largest new orbit first; ops (table, query, changes) for smf_hecke_cc and ('recode ' + table,
    {'hecke_orbit_code': old, 'count': n}, {'hecke_orbit_code': new}) for the q-expansion tables."""
    by_id = {r['id']: r for r in stored}
    moves = []
    for u in upd:
        old = by_id[u['id']]
        if old['hecke_orbit_code'] != u['hecke_orbit_code']:
            moves.append([old['label'], int(old['hecke_orbit_code']), u['label'], int(u['hecke_orbit_code']), int(u['hecke_orbit'])])
    moves.sort(key=lambda m: (m[4], m[2]), reverse=True)
    ops, backup = [], {'smf_hecke_cc': [], 'qexp_counts': []}
    for ol, oc, nl, nc, no in moves:
        for t in CC_FOLLOW:
            for c in db[t].search({'hecke_orbit_code': oc}):
                assert c['label'].startswith(ol + '.'), (t, c['label'], ol)
                backup[t].append(c)
                ops.append((t, {'label': c['label']}, {'label': nl + c['label'][len(ol):], 'hecke_orbit_code': nc, 'hecke_orbit': no}))
        for t in QEXP_FOLLOW:
            n = db[t].count({'hecke_orbit_code': oc})
            if n:
                backup['qexp_counts'].append([t, oc, nc, n])
                ops.append(('recode ' + t, {'hecke_orbit_code': oc, 'count': n}, {'hecke_orbit_code': nc}))
    # every target code free once the earlier moves are done
    moved = set()
    for ol, oc, nl, nc, no in moves:
        for t in CC_FOLLOW + QEXP_FOLLOW:
            assert nc in moved or not db[t].exists({'hecke_orbit_code': nc}), "%s: code %s of %s is taken" % (t, nc, nl)
        moved.add(oc)
    return moves, ops, backup


def run_moves(ops):
    for t, q, v in ops:
        if t.startswith('recode '):
            table = db[t.split()[1]]
            assert table.count({'hecke_orbit_code': q['hecke_orbit_code']}) == q['count'], (t, q)
            assert table.count({'hecke_orbit_code': v['hecke_orbit_code']}) == 0, (t, v)
            table.update({'hecke_orbit_code': q['hecke_orbit_code']}, v, restat=False)
        else:
            assert db[t].count(q) == 1, (t, q)
            assert db[t].count({'label': v['label']}) == 0, (t, v['label'])
            db[t].update(q, v, restat=False)
    for t in CC_FOLLOW + QEXP_FOLLOW:
        db[t].stats.refresh_stats(total=False)
    final = {}
    for t, q, v in ops:
        if t.startswith('recode '):
            final[(t.split()[1], v['hecke_orbit_code'])] = q['count']
        else:
            r = db[t].lucky({'label': v['label']})
            assert r is not None and all(r[c] == x for c, x in v.items()), (t, v['label'])
    for (t, code), n in final.items():
        assert db[t].count({'hecke_orbit_code': code}) == n, (t, code, n)


def main(apply=False, datafile=None, refresh=(), jmax=JMAX, old_labels=False):
    base = datafile or "smf_level2_weight2"
    ns_cols = [c for c in db.smf_newspaces.search_cols if c != 'id']
    has_proved = 'dims_proved' in ns_cols
    if not has_proved:
        print("smf_newspaces has no column dims_proved yet: it is in the files, and --apply needs it")
        ns_cols.append('dims_proved')
    nf_cols = sorted(c for c in db.smf_newforms.search_cols if c != 'id') + ['id']
    hnf_cols = sorted(c for c in db.smf_hecke_nf.search_cols if c != 'id')
    stored_spaces = set(db.smf_newspaces.search({'level': LEVEL, 'family': 'P', 'weight': {'$in': [[K, j] for j in range(0, jmax + 1, 2)]}}, 'label'))
    assert not stored_spaces, "spaces already stored: %s" % sorted(stored_spaces)
    stored = list(db.smf_newforms.search({'level': LEVEL, 'family': 'P', 'space_label': {'$like': '2.P.2.2.%'}},
                                         [c for c in nf_cols if c in db.smf_newforms.search_cols or c == 'id']))
    hnf = {h['hecke_orbit_code']: h for h in db.smf_hecke_nf.search(
        {'hecke_orbit_code': {'$in': [r['hecke_orbit_code'] for r in stored]}}, ['id'] + hnf_cols)}
    scheme = 'old' if old_labels else 'type'
    stored_scheme = label_scheme(db.smf_newforms.lucky({}, 'label'))
    if stored_scheme != scheme:
        print("the stored smf_newforms rows have the %s labels, these the %s labels: --apply refuses them" % (stored_scheme, scheme))
    spaces, new_rows, new_evs, upd, upd_ev, diffs = [], [], [], [], [], Counter()
    label_map = {}
    for j in range(0, jmax + 1, 2):
        E, s = space_row(j, ns_cols)
        mine = [r for r in stored if r['space_label'] == s['label']]
        rows = []
        if E or mine:
            # space_plan checks the dimensions of the eigensystems (F, Q, Y)
            # the columns the stored rows got since (add_search_columns, add_sato_tate): the level
            # flags of N = 2, and the stored sato_tate_group (Gamma2_lifts makes none)
            flags = dict(zip(('level_is_powerful', 'level_is_prime_square'), level_flags(LEVEL)))
            nr, ne, u, ue, d = space_plan(s, mine, hnf, nf_cols, hnf_cols, set(refresh),
                                          extra=flags, keep=('sato_tate_group',))
            save_polredabs_cache()
            if old_labels:
                for r in nr + u:
                    label_map[r['label']] = [r['label'], int(r['hecke_orbit_code']), int(r['hecke_orbit_code'])]
            else:
                type_relabel(nr, ne, u, ue, mine, label_map)
            new_rows += nr
            new_evs += ne
            upd += u
            upd_ev += ue
            diffs += d
            rows = nr + u
        if s['total_dim'] is not None:
            s['num_forms'] = len(rows)
        spaces.append(s)
        print("%s: total %s (eis %s = F %s + Q %s, cusp %d = Y %d), dims_proved %s, num_forms %s; %d new forms, %d stored; %s"
              % (s['label'], s['total_dim'], s['eis_dim'], s['eis_F_dim'], s['eis_Q_dim'], s['cusp_dim'], s['cusp_Y_dim'], s['dims_proved'], s['num_forms'],
                 len(rows) - len(mine), len(mine),
                 ', '.join("mult %d x %s" % (m, '+'.join(x['label'].split('.')[-1] if isinstance(x, dict) and 'label' in x else '?'
                                                        for x in data[1:])) for _, m, data in E) or 'no lifts'))
    print("%d new spaces, %d new smf_newforms rows, %d new smf_hecke_nf rows; %d stored rows updated (%d smf_hecke_nf)"
          % (len(spaces), len(new_rows), len(new_evs), len(upd), len(upd_ev)))
    if diffs:
        print("stored rows that differ from their regeneration, by (type, column):", dict(diffs))
    for u in upd:
        old = next(r for r in stored if r['id'] == u['id'])
        if (u['label'], u['hecke_orbit_code']) != (old['label'], old['hecke_orbit_code']):
            print("stored %s (code %s) -> %s (code %s)" % (old['label'], old['hecke_orbit_code'], u['label'], u['hecke_orbit_code']))
    moves, move_ops, move_backup = code_moves(upd, stored)
    for t, q, v in move_ops:
        print("move", t, q, v)
    print("%d stored forms change code: %d smf_hecke_cc rows and the q-expansions of %d codes follow"
          % (len(moves), len(move_backup['smf_hecke_cc']), len(move_backup['qexp_counts'])))
    with open("%s_moves.json" % base, 'w') as F:
        json.dump(jsonable({'moves': moves, 'ops': move_ops, 'backup': move_backup}), F, default=str)
    for name, data in (('newspaces', spaces), ('newforms', new_rows), ('hecke_nf', new_evs), ('newforms_update', upd),
                       ('hecke_nf_update', upd_ev), ('label_map', label_map)):
        with open("%s_%s.json" % (base, name), 'w') as F:
            json.dump(jsonable(data), F)
    print("%s labels; wrote %s_{newspaces,newforms,hecke_nf,newforms_update,hecke_nf_update,label_map}.json" % (scheme, base))
    if not apply:
        print("dry run; pass --apply to write")
        return
    assert db.conn.info.host == 'grace', "--apply needs the production host grace, not %s" % db.conn.info.host
    assert has_proved, "add the column first: db.smf_newspaces.add_column('dims_proved', 'boolean')"
    assert stored_scheme == scheme, "the stored rows have the %s labels: run %s --old-labels" % (stored_scheme, 'without' if old_labels else 'with')
    upd_cols = sorted({c for u in upd for c in u} - {'id'})
    for u in upd:
        for c in upd_cols:
            u.setdefault(c, None)
    ev_cols = sorted({c for u in upd_ev for c in u} - {'id'})
    for u in upd_ev:
        for c in ev_cols:
            u.setdefault(c, None)
    # update_from_file builds replacement tables (undo with reload_revert); relabel first.
    if upd:
        write_update_file(base + "_newforms_update.txt", db.smf_newforms, 'id', upd, upd_cols)
        db.smf_newforms.update_from_file(base + "_newforms_update.txt", label_col='id')
    if upd_ev:
        write_update_file(base + "_hecke_nf_update.txt", db.smf_hecke_nf, 'id', upd_ev, ev_cols)
        db.smf_hecke_nf.update_from_file(base + "_hecke_nf_update.txt", label_col='id')
    # the cc and q-expansion rows of the stored forms follow their codes (undo: PREFIX_moves.json)
    run_moves(move_ops)
    # the new rows: delete them by label to undo
    db.smf_newspaces.insert_many(jsonable(spaces))
    if new_rows:
        db.smf_newforms.insert_many(jsonable([{c: v for c, v in r.items() if c != 'id'} for r in new_rows]))
    if new_evs:
        db.smf_hecke_nf.insert_many(jsonable(new_evs))
    for t in (db.smf_newspaces, db.smf_newforms, db.smf_hecke_nf):
        t.stats.refresh_stats(total=False)
    print("inserted; now add_hecke_cc append --labels (the new forms) and fill_trace_tables --apply")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--apply", action="store_true", help="write to the database")
    parser.add_argument("--datafile", help="prefix for the output files (default: ./smf_level2_weight2)")
    parser.add_argument("--refresh", help="as in add_level2_lifts")
    parser.add_argument("--old-labels", action="store_true",
                        help="label the orbits as before the type labels (2.P.2.2.j.a.x, codes without type bits), "
                             "for a load ahead of relabel_by_type")
    parser.add_argument("--jmax", type=int, default=JMAX, help="largest j (default %d, at most %d)" % (JMAX, JMAX_LEVEL1))
    args = parser.parse_args()
    if args.jmax > JMAX_LEVEL1:
        parser.error("--jmax %d: the level-1 part is taken to be 0, but S_{j,2}(Gamma_2) = 0 is proved "
                     "only for j <= %d (Clery-van der Geer, arXiv:1709.01748, Thm 1.3)" % (args.jmax, JMAX_LEVEL1))
    main(apply=args.apply, datafile=args.datafile, refresh=args.refresh.split(',') if args.refresh else (),
         jmax=args.jmax, old_labels=args.old_labels)
