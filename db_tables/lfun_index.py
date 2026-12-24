"""
The last part i of the L-function labels d-N-q.k-x-y-i of a batch (sweep_lfun_rows.sh OUTDIR).

lfunc_rows.py writes i = 0 unless given --index. The L-functions of one level and weight share
the rest of the label (the prelabel), so a level with several targets gets the same label
several times, and load_lfunctions refuses the batch. As in the rest of the LMFDB, the
L-functions with the same prelabel are numbered 0, 1, ... in the order of their first positive
zero (then the second, and so on). Prints "<name> <index>" for every OUTDIR/<name>/rows/rows.json
whose label does not have its index yet; sweep_lfun_rows.sh rebuilds those rows with --index.

    python3 lfun_index.py OUTDIR

Only the batch is numbered: load_lfunctions' dry run refuses a label already in the database, so
a batch whose prelabels already have rows there must be numbered by hand. A whole level goes
into one batch (sweep_lfun.py takes the levels the sweep has finished), which avoids that.
"""
import glob
import json
import os
import sys
from collections import defaultdict


def index_changes(outdir):
    groups = defaultdict(list)
    for path in sorted(glob.glob(os.path.join(outdir, '*', 'rows', 'rows.json'))):
        name = path.split(os.sep)[-3]
        row = json.load(open(path))['lfunc_lfunctions'][0]
        zeros = tuple(float(z) for z in row['positive_zeros'])
        groups[row['prelabel']].append((zeros, name, row['index']))
    out = []
    for pre, rows in groups.items():
        rows.sort()
        zs = [z for z, _, _ in rows]
        assert len(set(zs)) == len(zs), "%s: two L-functions with the same zeros" % pre
        out += [(name, i) for i, (_, name, cur) in enumerate(rows) if cur != i]
    return out


if __name__ == '__main__':
    for name, i in index_changes(sys.argv[1]):
        print(name, i)
