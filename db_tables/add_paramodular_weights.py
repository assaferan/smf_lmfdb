"""
Add the paramodular newforms of a weight (k, j) from omf5_data (hecke_evs_4_0, hecke_evs_3_2;
for (3, 0), which smf_newforms_populate loaded, only at levels given explicitly): the forms of type G of omf5_data and, for j = 0, the
Saito-Kurokawa lifts, as smf_newforms_populate and smf_hecke_nf_populate make them for
(3, 0), into the spaces 2.K.N.k.j.a.

A level is done only if the whole space is filled (no partly populated spaces):
  - the new G dimension of omf5_data is the space's new_cusp_G_dim;
  - the Saito-Kurokawa lifts have dimension new_cusp_P_dim, and their Atkin-Lehner
    signs the dimensions of Saito_Kurokawa_new_lift_dim;
  - the forms have dimension new_cusp_dim (new_cusp_Y_dim is 0);
and then the space gets what smf_newspaces_populate gives the spaces of (3, 0): num_forms,
ALdims_G, ALdims_P, ALdims and the traces of the Hecke eigenvalues of each type
(Hecke_Eigenvalues_Traces_paramodular).  Otherwise the level is skipped and listed.

Labels.  By default the rows get the labels by type (common_populate.number_by_type,
2.K.N.k.j.T.c.x).  With --old-labels they get the labels and codes of the scheme before the type
labels (common_populate.old_numbering, 2.K.N.k.j.c.x, the code without type bits), as the rows
stored before relabel_by_type: a load ahead of the relabel must use them, since relabel_by_type
maps every stored row and refuses new codes equal to old ones.  PREFIX_label_map.json gives
{type label: [old label, old code, type code]} for every orbit of each level that is loaded,
with the label and code it has in the database after the load (kept, for a stored orbit).  Every row gets multiplicity 1,
as the stored paramodular rows.

Stored levels.  A level whose forms are all stored is left as it is ('already stored, checked'),
since its rows have data omf5_data does not (values at the bad primes, T(p^2) for p <= 29,
q-expansions).  The stored forms are matched with the regenerated ones by type, dimension and
the traces of T(p) at the good primes p < 100 (labels are not compared, so that this works in
both schemes); each stored form must match exactly one regenerated form.  The stored labels must
be in the scheme asked for (old with --old-labels, by type without), or the level is skipped.
A level with some of its forms stored is skipped, unless --complete: then only the missing
orbits are added, numbered after the stored ones (after the largest stored hecke_orbit of the
space with --old-labels, of the type otherwise), so that no stored row changes label, code or
any column.  The space gets num_forms and the other columns below; in a list column a value
the regenerated list lacks (NULL, such as the Saito-Kurokawa sums at p | N) keeps the stored
value, and a level where a stored value differs from a regenerated one is skipped.  Every
skipped level is listed with its reason; none raises.

Levels without a space.  Skipped ('no space'), unless --create-spaces: then at a non-powerful
level N > 1 the smf_newspaces row is built as the stored rows of weight (3, 0) at such
levels (build_space_row: smf_newspaces_populate.create_entries and entry_add_columns, with the
columns added later: analytic_conductor, level_is_powerful, level_is_prime_square, dims_proved
False at a non-squarefree level and NULL at a squarefree one, as stored; traces NULL), checked
like a stored space, written to PREFIX_spaces.json and inserted before the forms.  At a
squarefree level the dimensions are the formula's, checked against omf5_data.  The old G dimension is the sum over the proper divisors M of num_level_raise(M, N)
times the new G dimension at M: from omf5_data, from the stored space 2.K.1.k.j.a at M = 1, and
from --powerful-g-dims FILE (json {"k,j": {"M": dim}}, e.g. paramodular_powerful_G_dims.json) at
a powerful M > 1, where omf5_data has only empty placeholder files.  A level with a divisor whose
value is unknown is skipped with the reason, as one where omf5_data's Saito-Kurokawa forms
(type P) do not have the dimension new_cusp_P_dim.

Powerful levels N > 1 (omf5_data has only a '[]' placeholder file: no lattice there).  The row is
created only when --powerful-g-dims gives the new G dimension 0 at N itself: the space holds the
Saito-Kurokawa lifts (j = 0) and nothing else, its forms come from the classical newforms alone,
and omf5_data's P dimension is not compared (the placeholder has none).  The space's trace lists
have the lengths of --trace-lengths (default 25,4: p < 100 and p^2 for p <= 7, as the stored
rows of (3, 0)), since the placeholder gives none.  Any other powerful level is skipped.

The values at the primes dividing the level are not in omf5_data: they stay NULL, for
add_bad_primes.py --weight K,J --types P,G.

The rows are written to PREFIX_newforms.json, PREFIX_hecke_nf.json, PREFIX_spaces.json (the new
spaces) and PREFIX_updates.json (the changes to stored rows and to the spaces), the num_forms to PREFIX_num_forms.json and the
labels to PREFIX_label_map.json.

Usage (from the lmfdb root, with write access to the db):
    sage -python -m smf_lmfdb.db_tables.add_paramodular_weights --weight K,J [--old-labels] [--complete] [--datafile PREFIX] [N ...]   # dry run
    sage -python -m smf_lmfdb.db_tables.add_paramodular_weights --weight K,J [--old-labels] [--complete] [--datafile PREFIX] [N ...] --apply
    ... --create-spaces --powerful-g-dims smf_lmfdb/db_tables/paramodular_powerful_G_dims.json [N ...]
Without levels, every level of the weight's folder of omf5_data (not for (3, 0)).

After --apply, run fill_trace_tables.py, which adds the new forms to smf_hecke_traces and
smf_hecke_newspace_traces (the trace search pages).
"""
import argparse
import json
import os
import re

from lmfdb import db
from smf_lmfdb.db_tables.common_populate import (common_entry_values, fill_nulls, MAX_RING_DEGREE, number_by_type,
                                                 old_numbering, type_sort_key, base_26, make_orbit_code,
                                                 newform_label)
from smf_lmfdb.db_tables.fix_sk_invalid_lifts import jsonable
from smf_lmfdb.db_tables.add_level2_lifts import nulls
from smf_lmfdb.db_tables import smf_newforms_populate, smf_hecke_nf_populate, smf_newspaces_populate
from smf_lmfdb.db_tables.add_search_columns import analytic_conductor, level_flags
from smf_lmfdb.Hecke_Eigenvalues.paramodular.Hecke_Eigenvalues_paramodular import (
    Hecke_Eigenforms_paramodular, Hecke_Eigenvalues_paramodular_G, Hecke_Eigenvalues_Traces_paramodular,
    al_str_to_num, num_forms_paramodular, parse_omf5, weight_folder)
from smf_lmfdb.Hecke_Eigenvalues.paramodular.Hecke_Eigenvalues_Saito_Kurokawa import SK_all_evs
from smf_lmfdb.Dimension_formulas.paramodular.DimensionFormulas import (Saito_Kurokawa_new_lift_dim, cmf_ALdims_index,
                                                                        smf_dims_paramodular)
from sage.all import ZZ, divisors, is_squarefree, prime_range


def levels_of(k, j):
    folder = os.path.join(weight_folder(k, j), 'data')
    pat = re.compile(r'hecke_ev_%d_%d_(\d+)\.dat$' % (k, j))
    return sorted(int(m.group(1)) for m in map(pat.match, os.listdir(folder)) if m)


def ring_basis(e):
    """As common_populate.write_data: an explicit basis for the power basis; None above MAX_RING_DEGREE."""
    if 'hecke_ring_numerators' in e:
        return e
    d = len(e['field_poly']) - 1
    if e.get('hecke_ring_power_basis') or d == 1:
        ident = [[int(r == c) for c in range(d)] for r in range(d)]
        e['hecke_ring_power_basis'] = False
        e['hecke_ring_numerators'] = e['hecke_ring_inverse_numerators'] = ident
        e['hecke_ring_denominators'] = e['hecke_ring_inverse_denominators'] = [1] * d
        return e
    if d > MAX_RING_DEGREE:
        return None
    raise ValueError("%s: an smf_hecke_nf entry without a Hecke ring basis" % e.get('label'))


def level_rows(k, j, N):
    """(smf_newforms rows, smf_hecke_nf rows) of the level, with the populate code's labels (the
    hecke_nf row of a newform has its label); label_level gives them their labels."""
    nf_types = db.smf_newforms.col_type
    hnf_types = db.smf_hecke_nf.col_type
    entry = common_entry_values(k, j, N, 'K')
    forms = Hecke_Eigenforms_paramodular(k, j, N)
    rows = []
    for i, f in enumerate(forms, 1):
        e = entry.copy()
        e.update(f)
        e = smf_newforms_populate.entry_add_columns(e, {'id': None, 'num_forms': i})
        e['multiplicity'] = 1
        e = fill_nulls(e, db.smf_newforms)
        rows.append({c: nulls(e.get(c)) for c in nf_types if c != 'id'})
    # the entries in the order of the forms: the G orbits (Hecke_Eigenvalues_paramodular_G keeps
    # the order of parse_omf5), then each Saito-Kurokawa lift from its classical form (SK_all_evs
    # skips a form without an mf_hecke_nf row, so Hecke_Eigenvalues_PM_SK_all_evs would shift them)
    evs = Hecke_Eigenvalues_paramodular_G(k, j, N)
    nG = sum(1 for f in forms if f['aut_rep_type'] == 'G')
    assert len(evs) == nG and all(f['aut_rep_type'] == 'G' for f in forms[:nG]), N
    for f in forms[nG:]:
        assert f['aut_rep_type'] == 'P' and len(f['related_objects']) == 1, N
        cmf = '.'.join(f['related_objects'][0].split('/')[-4:])
        ev = SK_all_evs(k, {'label': cmf})
        assert len(ev) <= 1, cmf
        evs.append(ev[0] if ev else None)
    hrows = []
    for i, ev in enumerate(evs, 1):
        if ev is None:
            continue
        e = entry.copy()
        e.update(ev)
        e = ring_basis(e)
        if e is None:
            continue
        e = smf_hecke_nf_populate.entry_add_columns(e, {'id': None, 'num_forms': i})
        e = fill_nulls(e, db.smf_hecke_nf)
        r = {c: (e.get(c) if c == 'an' else nulls(e.get(c))) for c in hnf_types if c != 'id'}
        # the newform of the same number
        f = rows[i - 1]
        assert r['label'] == f['label'] and r['field_poly'] == f['field_poly'], (N, i)
        hrows.append(r)
    return rows, hrows


def relabel(rows, hrows, mapping):
    """Give the rows (and the hecke_nf rows of the same orbits) the labels of mapping
    {populate label: (label, hecke_orbit, hecke_orbit_code)}; the rows not in it are dropped."""
    rows = [f for f in rows if f['label'] in mapping]
    hrows = [r for r in hrows if r['label'] in mapping]
    for f in rows:
        f['label'], f['hecke_orbit'], f['hecke_orbit_code'] = mapping[f['label']]
    for r in hrows:
        r['label'], _, r['hecke_orbit_code'] = mapping[r['label']]
    return rows, hrows


GOOD_PRIMES = prime_range(100)


def label_scheme(label):
    """'old' for 2.K.N.k.j.c.x, 'type' for 2.K.N.k.j.T.c.x."""
    return {7: 'old', 8: 'type'}.get(len(label.split('.')))


def match_stored(stored, rows, N):
    """{stored label: index in rows} matching each stored form with the one regenerated form of its
    type and dimension whose traces of T(p) at the good primes p < 100 are the stored ones (a NULL
    regenerated trace matches anything, as at p | N), or (None, reason)."""
    out = {}
    for s in sorted(stored, key=lambda s: s['label']):
        hits = [i for i, r in enumerate(rows)
                if r['aut_rep_type'] == s['aut_rep_type'] and int(r['dim']) == int(s['dim'])
                and all(i_p >= len(r['trace_lambda_p'] or []) or r['trace_lambda_p'][i_p] is None
                        or (i_p < len(s['trace_lambda_p'] or []) and same(r['trace_lambda_p'][i_p], s['trace_lambda_p'][i_p]))
                        for i_p, p in enumerate(GOOD_PRIMES) if N % p)]
        if len(hits) != 1:
            return None, '%s matches %d regenerated forms' % (s['label'], len(hits))
        if hits[0] in out.values():
            return None, '%s and another stored form match the same regenerated form' % s['label']
        out[s['label']] = hits[0]
    return out, None


def completion_numbering(stored, missing, k, j, old_labels):
    """{populate label: (label, hecke_orbit, hecke_orbit_code)} for the missing orbits of a partly
    stored space, numbered after the stored ones so that no stored label or code changes: with
    old_labels after the largest stored hecke_orbit of the space, in the order of old_numbering;
    otherwise after the largest stored hecke_orbit of each type, in the order of number_by_type."""
    out = {}
    if old_labels:
        X = max(int(s['hecke_orbit']) for s in stored)
        for f in sorted(missing, key=lambda f: (type_sort_key(f), f['aut_rep_type'])):
            X += 1
            out[f['label']] = ('%s.%s' % (f['space_label'], base_26(X)), X,
                               make_orbit_code(f['degree'], f['family'], f['level'], k, j, f['char_orbit_index'], X))
    else:
        for T in sorted({f['aut_rep_type'] for f in missing}):
            X = max([int(s['hecke_orbit']) for s in stored if s['aut_rep_type'] == T] + [0])
            for f in sorted((f for f in missing if f['aut_rep_type'] == T), key=type_sort_key):
                X += 1
                out[f['label']] = (newform_label(f['space_label'], T, X), X,
                                   make_orbit_code(f['degree'], f['family'], f['level'], k, j, f['char_orbit_index'], X, T))
    taken_labels = {s['label'] for s in stored}
    taken_codes = {int(s['hecke_orbit_code']) for s in stored}
    assert not any(v[0] in taken_labels or int(v[2]) in taken_codes for v in out.values()), \
        "a new label or code is a stored one"
    return out


def level_label_map(rows, new, old, mapping, old_labels, matched=None, stored=()):
    """{type label: [old label, old code, type code]} for the orbits of a level, as they are in the
    database after the load: a stored orbit (matched: {stored label: index in rows}) with its stored
    label and code, a new one with the label and code it is written with (mapping).  With
    old_labels the type label and code are those number_by_type gives (new), which relabel_by_type
    will give; without, the written ones are type labels, and the old ones come from old_numbering."""
    by_index = {i: s for s in stored for lab, i in (matched or {}).items() if s['label'] == lab}
    out = {}
    for i, f in enumerate(rows):
        t = f['label']
        if i in by_index:
            written = (by_index[i]['label'], int(by_index[i]['hecke_orbit_code']))
        elif t in mapping:
            written = (mapping[t][0], int(mapping[t][2]))
        else:
            continue
        if old_labels:
            out[new[t][0]] = [written[0], written[1], int(new[t][2])]
        else:
            out[written[0]] = [old[t][0], int(old[t][2]), written[1]]
    return out


def merge_space_lists(space_set, sp):
    """space_set with, in each list column, the stored value kept where the regenerated one is NULL;
    (None, reason) if a stored value differs from a regenerated one."""
    out = dict(space_set)
    for c, v in space_set.items():
        old = sp.get(c)
        if not (isinstance(v, list) and isinstance(old, list)):
            continue
        if len(v) != len(old):
            return None, '%s: %d regenerated values, %d stored' % (c, len(v), len(old))
        merged = []
        for i, (x, y) in enumerate(zip(v, old)):
            if x is None:
                merged.append(y)
            elif y is None or same(x, y):
                merged.append(x)
            else:
                return None, '%s[%d]: regenerated %s, stored %s' % (c, i, x, y)
        out[c] = merged
    return out, None


def same(a, b):
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
    if a is None or b is None:
        return a is None and b is None
    try:
        return float(a) == float(b) and int(a) == int(b)
    except (TypeError, ValueError, OverflowError):
        return str(a) == str(b)


class SkipLevel(Exception):
    """A level whose space row cannot be built; the message is the reason."""


def is_powerful(N):
    """Every prime dividing N divides it twice (1 is powerful), as add_search_columns.level_flags."""
    return level_flags(N)[0]


def load_powerful_g_dims(fname):
    """{(k, j): {M: new G dimension}} from a json file {"k,j": {"M": dim}}; keys starting with '_'
    are comments.  Only powerful M > 1."""
    if not fname:
        return {}
    with open(fname) as F:
        data = json.load(F)
    out = {}
    for w, dims in data.items():
        if w.startswith('_'):
            continue
        k, j = map(int, w.split(','))
        out[(k, j)] = {}
        for M, d in dims.items():
            if M.startswith('_'):
                continue
            M, d = int(M), int(d)
            assert M > 1 and is_powerful(M) and d >= 0, (fname, w, M, d)
            out[(k, j)][M] = d
    return out


def omf5_G_dim(k, j, M):
    """The dimension of the forms of type G of omf5_data at level M (num_forms_paramodular's
    dim_G_forms, without its database query).  A missing file raises (parse_omf5), never 0."""
    return sum(len(f['field_poly']) - 1 for f in parse_omf5(k, j, M) if f['aut_rep_type'] == 'G')


def new_G_dim(k, j, M, powerful_g):
    """The new G dimension at a level M dividing the level of a space:
      - M = 1: new_cusp_G_dim of the stored space 2.K.1.k.j.a (level 1 dimensions are theorems;
        omf5_data has no file for level 1 of the weights other than (3, 0));
      - M > 1 powerful: from powerful_g (--powerful-g-dims).  omf5_data has '[]' placeholder files
        at the powerful levels (no lattice there), which would parse as 0: they are never read;
      - otherwise: omf5_data (a missing file is a SkipLevel).
    Raises SkipLevel when the value is unknown."""
    if M == 1:
        r = db.smf_newspaces.lucky({'label': '2.K.1.%d.%d.a' % (k, j)}, ['new_cusp_G_dim'])
        if r is None or r.get('new_cusp_G_dim') is None:
            raise SkipLevel('no stored new_cusp_G_dim of 2.K.1.%d.%d.a for the old forms from level 1' % (k, j))
        return int(r['new_cusp_G_dim'])
    if is_powerful(M):
        d = powerful_g.get((k, j), {}).get(M)
        if d is None:
            raise SkipLevel('the new G dimension at the powerful divisor %d is not in --powerful-g-dims for (%d,%d)'
                            % (M, k, j))
        return d
    try:
        return omf5_G_dim(k, j, M)
    except FileNotFoundError:
        # omf5_data writes no file at some small levels (2, 3) of the higher weights: use the stored
        # new_cusp_G_dim of 2.K.M.k.j.a when the space is stored (pw64 staging patch)
        r = db.smf_newspaces.lucky({'label': '2.K.%d.%d.%d.a' % (M, k, j)}, ['new_cusp_G_dim'])
        if r is None or r.get('new_cusp_G_dim') is None:
            raise SkipLevel('no omf5_data file for the divisor %d' % M)
        print('    divisor %d: no omf5_data file, stored new_cusp_G_dim %d of 2.K.%d.%d.%d.a used' % (M, r['new_cusp_G_dim'], M, k, j))
        return int(r['new_cusp_G_dim'])


def count_old_G(k, j, N, powerful_g):
    """smf_newspaces_populate.count_old_G_forms with new_G_dim: the sum over the proper divisors M
    of N of num_level_raise(M, N) * newG(M), the oldforms of type G in K(N)."""
    return sum(smf_newspaces_populate.num_level_raise(M, N) * new_G_dim(k, j, M, powerful_g)
               for M in divisors(N) if M != N)


def powerful_lifts_only(k, j, N, powerful_g):
    """At a powerful level N > 1: return True if --powerful-g-dims gives the new G dimension 0 at N
    (a space of lifts only) and omf5_data has no G form there; False if it gives d > 0 and omf5_data
    has new G forms of total dimension d at N (the forms of the cyclic sublattice genera, written
    into omf5_data's file at N in place of the placeholder); raise SkipLevel otherwise."""
    d = powerful_g.get((k, j), {}).get(N)
    if d is None:
        raise SkipLevel('a powerful level whose new G dimension is not in --powerful-g-dims for (%d,%d)' % (k, j))
    have = sum(f['dim'] for f in parse_omf5(k, j, N) if f['aut_rep_type'] == 'G')
    if have != d:
        raise SkipLevel('omf5_data has G forms of dimension %d at the powerful level, --powerful-g-dims gives %d'
                        % (have, d))
    return d == 0


def build_space_row(k, j, N, powerful_g, num_ps=None):
    """The smf_newspaces row 2.K.N.k.j.a (without id) as the stored rows of (3, 0) are made:
    smf_newspaces_populate.create_entries (smf_dims_paramodular; the traces of each type from
    omf5_data and the Saito-Kurokawa lifts; num_forms; ALdims_G, ALdims_P, ALdims; at a
    non-squarefree level the G dimensions from omf5_data, the old ones from count_old_G) and its
    entry_add_columns, then the columns later scripts added: analytic_conductor, level_is_powerful,
    level_is_prime_square (add_search_columns) and dims_proved False at a square-divisible level
    (mark_square_levels_conjectural).  traces (the trace form) stays NULL: add_search_columns takes
    it from smf_hecke_newspace_traces (fill_trace_tables), after add_bad_primes.  At a squarefree
    level the dimensions are the formula's, checked against omf5_data.  num_ps: the lengths of the
    trace lists where omf5_data has no form (Hecke_Eigenvalues_Traces_paramodular).  Raises SkipLevel."""
    entry = smf_dims_paramodular(k, j, N)
    traces, dim_G_new, al_dims_G = Hecke_Eigenvalues_Traces_paramodular(k, j, N, num_ps)
    entry.update(traces)
    entry['num_forms'], _ = num_forms_paramodular(k, j, N)
    entry['ALdims_G'] = [int(x) for x in al_dims_G]
    entry['ALdims_P'] = [0] * len(al_dims_G)
    for d in divisors(N):
        if j == 0 and is_squarefree(d):
            entry['ALdims_P'][cmf_ALdims_index(d, N)] = int(Saito_Kurokawa_new_lift_dim(k, N, al=d))
    entry['ALdims'] = [x + y for x, y in zip(entry['ALdims_G'], entry['ALdims_P'])]
    old_G = count_old_G(k, j, N, powerful_g)
    if not is_squarefree(N):
        entry['new_cusp_G_dim'] = dim_G_new
        entry['old_cusp_G_dim'] = old_G
        entry['cusp_G_dim'] = old_G + dim_G_new
        entry['cusp_dim'] = entry['cusp_G_dim'] + entry['cusp_P_dim']
        entry['new_cusp_dim'] = dim_G_new + entry['new_cusp_P_dim']
        entry['old_cusp_dim'] = entry['cusp_dim'] - entry['new_cusp_dim']
        assert min(entry['old_cusp_G_dim'], entry['old_cusp_dim'], entry['cusp_G_dim']) >= 0, N
    else:
        if entry['new_cusp_G_dim'] != dim_G_new:
            raise SkipLevel('omf5_data new G dimension %d, the formula %s' % (dim_G_new, entry['new_cusp_G_dim']))
        if entry['old_cusp_G_dim'] != old_G:
            raise SkipLevel('old G dimension %d from the divisors, the formula %s' % (old_G, entry['old_cusp_G_dim']))
    e = smf_newspaces_populate.entry_add_columns(entry, {'id': None})
    e['level_is_powerful'], e['level_is_prime_square'] = level_flags(N)
    e['analytic_conductor'] = analytic_conductor('K', N, k, j)
    e['dims_proved'] = None if is_squarefree(N) else False
    e['traces'] = None
    cols = db.smf_newspaces.col_type
    extra = set(e) - set(cols)
    assert not extra, (N, extra)
    e = fill_nulls(e, db.smf_newspaces)
    return {c: nulls(e.get(c)) for c in cols if c != 'id'}


def omf5_type_dims(k, j, N):
    """{type: dimension} of the forms of omf5_data at level N (G, P, Y, O)."""
    out = {}
    for f in parse_omf5(k, j, N):
        out[f['aut_rep_type']] = out.get(f['aut_rep_type'], 0) + len(f['field_poly']) - 1
    return out


def plan_level(k, j, N, old_labels=False, complete=False, label_map=None, create_spaces=False, powerful_g=None,
               trace_lengths=None):
    label = '2.K.%d.%d.%d.a' % (N, k, j)
    sp = db.smf_newspaces.lucky({'label': label}, ['id'] + list(db.smf_newspaces.search_cols))
    new_space = None
    num_ps = None
    if sp is None:
        if not create_spaces:
            return None, 'no space'
        if N == 1:
            return None, 'no space, not created: level 1 (add_level1_scalar.py)'
        powerful = is_powerful(N)
        try:
            if powerful:
                if powerful_lifts_only(k, j, N, powerful_g or {}):
                    num_ps = trace_lengths
            new_space = build_space_row(k, j, N, powerful_g or {}, num_ps)
        except SkipLevel as e:
            return None, 'no space, not created: %s' % e
        sp = dict(new_space, id=None)
        # omf5_data's own Saito-Kurokawa forms against the formula (the P forms loaded are made from
        # the classical forms, as the formula); a powerful level's placeholder file has none
        o = omf5_type_dims(k, j, N)
        if not powerful and o.get('P', 0) != (sp.get('new_cusp_P_dim') or 0):
            return None, ('no space, not created: omf5_data has Saito-Kurokawa dimension %d, new_cusp_P_dim %s'
                          % (o.get('P', 0), sp.get('new_cusp_P_dim')))
    rows, hrows = level_rows(k, j, N)
    dims = {t: sum(r['dim'] for r in rows if r['aut_rep_type'] == t) for t in 'GP'}
    if dims['G'] != sp.get('new_cusp_G_dim'):
        return None, 'G dimension %d, new_cusp_G_dim %s' % (dims['G'], sp.get('new_cusp_G_dim'))
    if dims['P'] != (sp.get('new_cusp_P_dim') or 0):
        return None, 'Saito-Kurokawa dimension %d, new_cusp_P_dim %s' % (dims['P'], sp.get('new_cusp_P_dim'))
    if sp.get('new_cusp_Y_dim'):
        return None, 'new_cusp_Y_dim %s' % sp.get('new_cusp_Y_dim')
    if dims['G'] + dims['P'] != sp.get('new_cusp_dim'):
        return None, 'dimension %d, new_cusp_dim %s' % (dims['G'] + dims['P'], sp.get('new_cusp_dim'))
    # the space columns, as smf_newspaces_populate
    traces, dim_G_new, al_dims_G = Hecke_Eigenvalues_Traces_paramodular(k, j, N, num_ps)
    assert dim_G_new == dims['G']
    al_dims_P = [0] * len(al_dims_G)
    for d in divisors(N):
        if j == 0 and is_squarefree(d):
            al_dims_P[cmf_ALdims_index(d, N)] = int(Saito_Kurokawa_new_lift_dim(k, N, al=d))
    al_rows_P = [0] * len(al_dims_G)
    for r in rows:
        if r['aut_rep_type'] == 'P':
            al_rows_P[cmf_ALdims_index(al_str_to_num(r['atkin_lehner_string'], N), N)] += r['dim']
    if al_rows_P != al_dims_P:
        return None, 'Saito-Kurokawa Atkin-Lehner dimensions %s, Saito_Kurokawa_new_lift_dim %s' % (al_rows_P, al_dims_P)
    space_set = {c: nulls(v) for c, v in traces.items()}
    space_set.update({'num_forms': len(rows), 'ALdims_G': [int(x) for x in al_dims_G], 'ALdims_P': al_dims_P,
                      'ALdims': [int(x) + y for x, y in zip(al_dims_G, al_dims_P)]})
    # the labels: by type, or the old scheme, and the map between them
    new = number_by_type([dict(f, weight=[k, j]) for f in rows])
    old = old_numbering(rows, k, j)
    mapping = old if old_labels else new
    stored = list(db.smf_newforms.search({'space_label': label},
                                         ['id', 'label', 'aut_rep_type', 'dim', 'trace_lambda_p', 'hecke_orbit',
                                          'hecke_orbit_code']))
    if stored:
        want = 'old' if old_labels else 'type'
        schemes = {label_scheme(r['label']) for r in stored}
        if schemes != {want}:
            return None, ('stored labels are in the scheme %s, not %s: run %s --old-labels'
                          % ('/'.join(sorted(map(str, schemes))), want, 'with' if want == 'type' else 'without'))
        matched, why = match_stored(stored, rows, N)
        if matched is None:
            return None, 'stored forms are not the regenerated ones: ' + why
        if len(matched) == len(rows):
            return None, 'already stored, checked'
        if not complete:
            return None, 'partly stored (%d of %d orbits): --complete adds the missing ones' % (len(matched), len(rows))
        done = set(matched.values())
        missing = [f for i, f in enumerate(rows) if i not in done]
        mapping = completion_numbering(stored, missing, k, j, old_labels)
        space_set, why = merge_space_lists(space_set, sp)
        if space_set is None:
            return None, 'stored space columns differ from the regenerated ones: ' + why
    else:
        matched = {}
    space_set = {c: v for c, v in space_set.items() if not same(v, sp.get(c))}
    if new_space is not None and space_set:
        # the built row has the columns of the forms already: anything else is a bug
        return None, 'no space, not created: the built row differs from the forms in %s' % sorted(space_set)
    # only for a level that is loaded: the labels and codes as written (or kept, for a stored orbit)
    if label_map is not None:
        label_map.update(level_label_map(rows, new, old, mapping, old_labels, matched, stored))
    new_rows, new_h = relabel(rows, hrows, mapping)
    updates = []
    if space_set:
        updates.append({'table': 'smf_newspaces', 'id': sp['id'], 'label': label, 'set': space_set})
    return {'space': label, 'new': new_rows, 'new_h': new_h, 'updates': updates, 'num_forms': len(rows),
            'stored_num_forms': sp.get('num_forms'), 'dims': dims, 'stored': len(stored),
            'new_space': new_space}, None


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--weight', required=True, help='k,j')
    ap.add_argument('--datafile', default='smf_paramodular_weights')
    ap.add_argument('--old-labels', action='store_true',
                    help='the labels and codes before the type labels (a load ahead of relabel_by_type)')
    ap.add_argument('--complete', action='store_true',
                    help='at a partly stored level, add only the missing orbits')
    ap.add_argument('--create-spaces', action='store_true',
                    help='at a non-powerful level N > 1 without a space row, build the row and insert it (at a squarefree level the dimensions are the formula\'s, checked against omf5_data)')
    ap.add_argument('--powerful-g-dims', metavar='FILE',
                    help='json {"k,j": {"M": new G dimension}} at the powerful levels M > 1 (for --create-spaces)')
    ap.add_argument('--trace-lengths', default='25,4', metavar='NP,NP2',
                    help='lengths of the trace lists of a space created at a powerful level (default 25,4)')
    ap.add_argument('--apply', action='store_true')
    ap.add_argument('levels', nargs='*', type=int)
    a = ap.parse_args()
    k, j = map(int, a.weight.split(','))
    assert weight_folder(k, j) or ((k, j) == (3, 0) and a.levels), \
        "no omf5_data folder for the weight %s (for 3,0 give the levels)" % a.weight
    powerful_g = load_powerful_g_dims(a.powerful_g_dims)
    np_, np2 = map(int, a.trace_lengths.split(','))
    trace_lengths = {'lambda_p': np_, 'lambda_p_square': np2}
    if a.create_spaces:
        print("new G dimensions at the powerful levels for (%d,%d): %s"
              % (k, j, sorted(powerful_g.get((k, j), {}).items()) or 'none given'))
    levels = a.levels or levels_of(k, j)
    plans, skipped, label_map = [], {}, {}
    for N in levels:
        plan, why = plan_level(k, j, N, a.old_labels, a.complete, label_map, a.create_spaces, powerful_g,
                               trace_lengths)
        if plan is None:
            skipped[N] = why
            if why != 'no space':
                print("level %d: %s" % (N, why if why.startswith('already') else 'SKIPPED, ' + why), flush=True)
            continue
        plans.append(plan)
        print("%s%s: %d new forms (%d hecke_nf, %d stored), dims %s, space columns %s, num_forms %s -> %d"
              % (plan['space'], ' (new space)' if plan['new_space'] else '', len(plan['new']), len(plan['new_h']),
                 plan['stored'], plan['dims'], sorted(c for u in plan['updates'] for c in u['set']),
                 plan['stored_num_forms'], plan['num_forms']), flush=True)
        s = plan['new_space']
        if s:
            print("    new space: new G %s, old G %s, P new %s old %s, cusp %s (new %s, old %s), num_forms %s, ALdims %s"
                  % (s['new_cusp_G_dim'], s['old_cusp_G_dim'], s['new_cusp_P_dim'], s['old_cusp_P_dim'],
                     s['cusp_dim'], s['new_cusp_dim'], s['old_cusp_dim'], s['num_forms'], s['ALdims']), flush=True)
    new = [r for p in plans for r in p['new']]
    new_h = [r for p in plans for r in p['new_h']]
    updates = [u for p in plans for u in p['updates']]
    spaces = [jsonable(p['new_space']) for p in plans if p['new_space']]
    num_forms = {p['space']: p['num_forms'] for p in plans}
    print("weight (%d,%d): %d levels, %d new smf_newspaces rows, %d new smf_newforms rows, %d new smf_hecke_nf rows, "
          "%d updates, num_forms in %d spaces; %d levels without a space, %d skipped"
          % (k, j, len(plans), len(spaces), len(new), len(new_h), len(updates), len(num_forms),
             sum(1 for w in skipped.values() if w == 'no space'),
             sum(1 for w in skipped.values() if w not in ('no space', 'already stored, checked'))))
    print("labels: %s" % ('old (before the type labels)' if a.old_labels else 'by type'))
    for name, data in (('newforms', new), ('hecke_nf', new_h), ('updates', updates), ('num_forms', num_forms),
                       ('label_map', label_map), ('skipped', skipped)):
        with open('%s_%s.json' % (a.datafile, name), 'w') as F:
            json.dump(jsonable(data), F)
    with open('%s_spaces.json' % a.datafile, 'w') as F:
        json.dump(spaces, F)
    if spaces:
        labels = [r['label'] for r in spaces]
        codes = [r['hecke_orbit_code'] for r in spaces]
        assert not db.smf_newspaces.count({'label': {'$in': labels}}), "a new space label is stored"
        assert not db.smf_newspaces.count({'hecke_orbit_code': {'$in': codes}}), "a new space code is stored"
    if not a.apply:
        print("dry run; pass --apply to write")
        return
    # the new spaces first (every row with the same keys); delete them by label to undo
    if spaces:
        db.smf_newspaces.insert_many(spaces, restat=False)
    for u in updates:
        db[u['table']].update({'id': u['id']}, jsonable(u['set']), restat=False)
    # the new rows: delete them by label to undo
    if new:
        db.smf_newforms.insert_many(jsonable(new), restat=False)
    if new_h:
        db.smf_hecke_nf.insert_many(jsonable(new_h), restat=False)
    for t in (db.smf_newforms, db.smf_hecke_nf, db.smf_newspaces):
        t.stats.refresh_stats(total=False)
    print("written")


if __name__ == '__main__':
    main()
