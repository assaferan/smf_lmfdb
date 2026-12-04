"""
List, and with --apply drop, the backup tables (_oldN) that reloads leave behind for smf_hecke_nf,
smf_qexp_coeffs and smf_qexp_short (cleanup_from_reload), checking that the live row counts do not
change.  Exit code 1 if a count changes or a backup remains after --apply.

    sage -python -m smf_lmfdb.db_tables.cleanup_qexp_backups [--apply]
"""
import sys

from lmfdb import db
from psycopg import sql

TABLES = ('smf_hecke_nf', 'smf_qexp_coeffs', 'smf_qexp_short')


def backups():
    cur = db._execute(sql.SQL("SELECT tablename FROM pg_tables WHERE tablename ~ %s ORDER BY tablename"),
                      ["^(%s)_old" % "|".join(TABLES)])
    return [r[0] for r in cur]


def main(apply):
    print("backups:", backups(), flush=True)
    if not apply:
        return 0
    ok = True
    for t in TABLES:
        n = db[t].count()
        db[t].cleanup_from_reload()
        m = db[t].count()
        ok &= n == m
        print(t, "rows", n, "->", m, flush=True)
    left = backups()
    print("remaining backups:", left, flush=True)
    return 0 if ok and not left else 1


if __name__ == '__main__':
    sys.exit(main('--apply' in sys.argv))
