"""
Write the rows of add_higher_degree.py (degree 3 and 4, level 1) to the database.  NOT RUN: the
user approves production writes separately.

    sage -python -m smf_lmfdb.db_tables.apply_higher_degree [--datafile PREFIX]            # checks only
    sage -python -m smf_lmfdb.db_tables.apply_higher_degree [--datafile PREFIX] --apply    # writes

Reads PREFIX_{newspaces,newforms,hecke_nf,hecke_cc,hecke_traces,hecke_newspace_traces}.json
(default PREFIX ./smf_deg34).  Refuses unless the host is grace, no row of these labels or
hecke_orbit_codes is stored in any of the six tables, and every column of the files is a column
of its table (smf_newforms.arthur_parameter excepted: it is created, jsonb, if missing).
--apply:
  1. smf_newforms.add_column('arthur_parameter', 'jsonb') if it does not exist;
  2. insert_many (restat=False) into smf_newspaces, smf_newforms, smf_hecke_nf, smf_hecke_cc,
     smf_hecke_traces, smf_hecke_newspace_traces;
  3. refresh the statistics of the six tables and count the rows back by label / code.
Undo: delete the rows of the labels (smf_newspaces, smf_newforms, smf_hecke_nf, smf_hecke_cc) and
of the hecke_orbit_codes (smf_hecke_traces, smf_hecke_newspace_traces) of the files, then
db.smf_newforms.drop_column('arthur_parameter') if it was created here.
"""
import argparse
import json

from lmfdb import db

TABLES = ['newspaces', 'newforms', 'hecke_nf', 'hecke_cc', 'hecke_traces', 'hecke_newspace_traces']
LABELLED = ['newspaces', 'newforms', 'hecke_nf', 'hecke_cc']
NEW_COLUMN = 'arthur_parameter'
NEW_COLUMN_DESC = ("Arthur parameter (standard, for SO(2n+1)) of a lift of degree n > 2: list of [piece, d], piece a "
                   "classical newform label N.k.a.x (2-dimensional), 'sym2:N.k.a.x' (its symmetric square) or '1' "
                   "(trivial), d the dimension of the representation of SL(2); NULL in degree 2")


def load(base):
    return {t: json.load(open('%s_%s.json' % (base, t))) for t in TABLES}


def codes(rows):
    return sorted(set(r['hecke_orbit_code'] for r in rows))


def preflight(rows):
    problems = []
    for t in TABLES:
        T = db['smf_' + t]
        cols = set(T.search_cols)
        for r in rows[t]:
            extra = set(r) - cols - ({NEW_COLUMN} if t == 'newforms' else set())
            if extra:
                problems.append('smf_%s: unknown columns %s' % (t, sorted(extra)))
                break
        if t in LABELLED:
            n = T.count({'label': {'$in': [r['label'] for r in rows[t]]}})
            if n:
                problems.append('smf_%s: %d rows with these labels stored' % (t, n))
        c = codes(rows[t])
        if c:
            n = T.count({'hecke_orbit_code': {'$in': c}})
            if n:
                problems.append('smf_%s: %d rows with these hecke_orbit_codes stored' % (t, n))
    return problems


def main(base, apply=False):
    rows = load(base)
    print("rows:", {t: len(v) for t, v in rows.items()})
    problems = preflight(rows)
    print("preflight problems:", problems or 'none')
    if not apply:
        print("checks only; pass --apply to write")
        return
    assert not problems, problems
    assert db.conn.info.host == 'grace', "--apply needs the production host grace, not %s" % db.conn.info.host
    created = False
    if NEW_COLUMN not in db.smf_newforms.search_cols:
        db.smf_newforms.add_column(NEW_COLUMN, 'jsonb', description=NEW_COLUMN_DESC)
        created = True
        print("created smf_newforms.%s" % NEW_COLUMN)
    for t in TABLES:
        if rows[t]:
            db['smf_' + t].insert_many(rows[t], restat=False)
            print("inserted %d rows into smf_%s" % (len(rows[t]), t), flush=True)
    for t in TABLES:
        db['smf_' + t].stats.refresh_stats(total=False)
    got = {}
    for t in TABLES:
        T = db['smf_' + t]
        if t in LABELLED:
            got[t] = T.count({'label': {'$in': [r['label'] for r in rows[t]]}})
        else:
            got[t] = T.count({'hecke_orbit_code': {'$in': codes(rows[t])}}) if rows[t] else 0
    want = {t: len(rows[t]) for t in TABLES}
    assert got == want, (got, want)
    print("read back %s; column created: %s" % (got, created))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument('--datafile', default='smf_deg34', help="prefix of the files of add_higher_degree.py")
    parser.add_argument('--apply', action='store_true', help="write to the database (needs the user's approval)")
    a = parser.parse_args()
    main(a.datafile, a.apply)
