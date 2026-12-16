"""
Mark the dimensions of the paramodular spaces at square-divisible levels as conjectural.

For K(N) with p^2 | N for some p, the stored dimensions of type (G) come from orthogonal
modular forms on quinary lattices through a conjectural correspondence (completeness and
soundness of the transfer at the primes p with v_p(N) >= 2: the main conjecture of the note
assaferan/paramodular-powerful, with its local statements (C) and (S)); for levels with every exponent even no
lattice sees the forms at all, and Jacobi restriction gives only evidence.  The lifts are
proved, but the totals are not, so dims_proved is set to False on every such space
(family K).  At 121 and 169 the non-lift dimensions are proved lower bounds only.

Every square-divisible space in the database is of family K and weight (3, 0) (928 spaces,
levels 8 to 2499, December 2026); the script selects by level, not by weight.

Usage (from the lmfdb root, with write access to the db):
    sage -python -m smf_lmfdb.db_tables.mark_square_levels_conjectural PREFIX           # dry run
    sage -python -m smf_lmfdb.db_tables.mark_square_levels_conjectural PREFIX --apply

PREFIX_labels.json lists the spaces changed with their previous dims_proved (to revert:
set it back, e.g. db.smf_newspaces.update({'label': {'$in': labels}}, {'dims_proved': None})).
"""
import argparse
import json
from collections import Counter

from lmfdb import db
from sage.all import ZZ


def square_divisible(N):
    return any(e >= 2 for _, e in ZZ(N).factor())


def plan():
    rows = []
    for r in db.smf_newspaces.search({'family': 'K'}, ['label', 'level', 'weight', 'dims_proved']):
        if square_divisible(r['level']) and r.get('dims_proved') is not False:
            rows.append(r)
    return rows


def main(prefix, apply=False):
    assert 'dims_proved' in db.smf_newspaces.search_cols, "no column dims_proved"
    rows = plan()
    print(len(rows), "spaces to mark; weights", dict(Counter(tuple(r['weight']) for r in rows)),
          "previous values", dict(Counter(r.get('dims_proved') for r in rows)),
          "levels %s..%s" % (min(r['level'] for r in rows), max(r['level'] for r in rows)) if rows else "")
    with open(prefix + '_labels.json', 'w') as f:
        json.dump([[r['label'], r.get('dims_proved')] for r in rows], f)
    if not apply:
        print("dry run; pass --apply to write")
        return
    labels = [r['label'] for r in rows]
    db.smf_newspaces.update({'label': {'$in': labels}}, {'dims_proved': False}, resort=False)
    back = Counter(r.get('dims_proved') for r in db.smf_newspaces.search({'label': {'$in': labels}}, ['label', 'dims_proved']))
    assert back == Counter({False: len(labels)}), back
    print("applied and read back:", len(labels), "spaces now have dims_proved = False")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("prefix")
    parser.add_argument("--apply", action="store_true", help="write to the database")
    a = parser.parse_args()
    main(a.prefix, a.apply)
