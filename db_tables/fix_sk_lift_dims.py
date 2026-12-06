"""
Correct the dimensions of the Saito-Kurokawa (Gritsenko) lifts in the paramodular
newspaces of non-squarefree level.

cusp_P_dim was sum_{M | N} dim S^{new,-}_{2k-2}(M): each classical newform of level M | N
counted once.  The lifts are the image of J^cusp_{k,N} under the Gritsenko lift, and by
Skoruppa-Zagier a newform of level M occurs in J^cusp_{k,N} once for each d with
d^2 | N/M (the index-raising operators U_d), so the count was short whenever N is not
squarefree: 2.K.52.3.0.a has 3 lifts (13.4.a.a twice and 52.4.a.a, say), not 2.
Saito_Kurokawa_lift_dim now has the multiplicity; it equals weilrep's
JacobiForms(N).cusp_forms_dimension(k) for k = 3, 4 and every N <= 200.

The new lifts are old, so new_cusp_P_dim, num_forms, ALdims_P (new lifts only) and the
traces cusp_P_lambda_p (lifts of newforms of level N) do not change.  The columns
rewritten are cusp_P_dim and old_cusp_P_dim, and, where they are stored, cusp_dim (the G
and Y dimensions plus the new cusp_P_dim) and old_cusp_dim.

Before writing anything it checks that the stored cusp_dim is cusp_G_dim + cusp_P_dim +
cusp_Y_dim, that the stored old_cusp_P_dim is cusp_P_dim - new_cusp_P_dim, and that no
lift dimension goes down.

Usage (from the lmfdb root, with write access to the db):
    sage -python -m smf_lmfdb.db_tables.fix_sk_lift_dims [--datafile PREFIX]          # dry run
    sage -python -m smf_lmfdb.db_tables.fix_sk_lift_dims [--datafile PREFIX] --apply
"""
import argparse
import os
from collections import Counter

from lmfdb import db
from smf_lmfdb.Dimension_formulas.paramodular.DimensionFormulas import CMF_SPACES, Saito_Kurokawa_lift_dim
from smf_lmfdb.db_tables.fix_sk_traces import write_update_file

COLS = ['label', 'level', 'weight', 'cusp_dim', 'cusp_P_dim', 'new_cusp_P_dim', 'old_cusp_P_dim',
        'cusp_G_dim', 'cusp_Y_dim', 'new_cusp_dim', 'old_cusp_dim']


def main(apply=False, datafile=None):
    spaces = [{c: s.get(c) for c in COLS}
              for s in db.smf_newspaces.search({'family': 'K'}, COLS, silent=True)]
    spaces = [s for s in spaces if s['weight'][1] == 0 and s['weight'][0] >= 3]
    # the classical spaces in one query, for Saito_Kurokawa_lift_dim
    for f in db.mf_newspaces.search({'char_orbit_index': 1, 'weight': {'$in': sorted({2*s['weight'][0] - 2 for s in spaces})}},
                                    ['weight', 'level', 'dim', 'plus_dim', 'ALdims'], silent=True):
        CMF_SPACES[(f['weight'], f['level'])] = {'dim': f['dim'], 'plus_dim': f.get('plus_dim'), 'ALdims': f.get('ALdims')}
    stats = Counter()
    rows = []
    for s in spaces:
        k, N = s['weight'][0], s['level']
        P = int(Saito_Kurokawa_lift_dim(k, N))
        assert s['old_cusp_P_dim'] == s['cusp_P_dim'] - s['new_cusp_P_dim'], s['label']
        if P == s['cusp_P_dim']:
            stats['unchanged'] += 1
            continue
        assert P > s['cusp_P_dim'], s['label']
        row = {'label': s['label'], 'cusp_P_dim': P, 'old_cusp_P_dim': P - s['new_cusp_P_dim']}
        if s['cusp_dim'] is not None:
            assert s['cusp_dim'] == s['cusp_G_dim'] + s['cusp_P_dim'] + (s['cusp_Y_dim'] or 0), s['label']
            row['cusp_dim'] = s['cusp_dim'] + P - s['cusp_P_dim']
            assert s['new_cusp_dim'] is not None, s['label']
            row['old_cusp_dim'] = row['cusp_dim'] - s['new_cusp_dim']
            stats['cusp_P_dim and cusp_dim'] += 1
        else:
            stats['cusp_P_dim only (cusp_dim not stored)'] += 1
        rows.append(row)
    print(dict(stats))
    for x in rows[:3]:
        print("   ", x)
    if not rows:
        print("nothing to correct")
        return
    fname = (datafile or "smf_sk_lift_dims_fix") + "_newspaces.txt"
    for cols in (['cusp_P_dim', 'old_cusp_P_dim', 'cusp_dim', 'old_cusp_dim'], ['cusp_P_dim', 'old_cusp_P_dim']):
        part = [r for r in rows if set(r) == set(['label'] + cols)]
        if part:
            write_update_file(fname if len(cols) == 4 else fname.replace('.txt', '_P.txt'), db.smf_newspaces, 'label', part, cols)
    if not apply:
        print("dry run; pass --apply to write")
        return
    # update_from_file builds a replacement table; undo with db.smf_newspaces.reload_revert().
    for f in (fname, fname.replace('.txt', '_P.txt')):
        if os.path.exists(f):
            db.smf_newspaces.update_from_file(f, label_col='label')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--apply", action="store_true", help="write the corrections to the database")
    parser.add_argument("--datafile", help="prefix for the update files (default: ./smf_sk_lift_dims_fix)")
    args = parser.parse_args()
    main(apply=args.apply, datafile=args.datafile)
