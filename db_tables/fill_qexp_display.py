"""
Fill smf_newforms.qexp_display, the start of the q-expansion shown in the search results (as
mf_newforms.qexp_display for classical modular forms), from the short Fourier coefficients in
smf_qexp_short.

For a newform of degree 2 and scalar weight (k, 0) whose coefficients are stored, qexp_display is
the TeX of the terms q_1 q_2^N and q_1^2 q_2^N, each with its Laurent polynomial in q_12, cut after
the first term past 100 characters, followed by "+ \\cdots".  The text is made by the q-expansion
printing of the newform page (WebNewform._qexp_zpoly, _qexp_pow and _qexp_join of
lmfdb.siegel_modular_forms.web_newform), with the abbreviation threshold of the search results,
so the search results and the newform page write the coefficients in the same way.
Vector-valued forms (j > 0) and forms without stored coefficients keep qexp_display NULL.

Run it from the lmfdb root after each load of smf_qexp_short:

    sage -python -m smf_lmfdb.db_tables.fill_qexp_display PREFIX [--apply]

Dry run: PREFIX_newforms.txt (update_from_file format) with the forms whose qexp_display would
change, PREFIX_backup.json with the current non-NULL values of the column, and a summary.  A form
whose stored value is not what would be written is listed (and overwritten with --apply).
--apply (on grace only): loads the file and reads every value back.
"""
import json
import sys
from collections import Counter, defaultdict

from lmfdb import db
from lmfdb.siegel_modular_forms.web_newform import WebNewform
from psycodict.encoding import copy_dumps

BATCH = 100


class SearchQexp(WebNewform):
    """The q-expansion printing of WebNewform for one smf_newforms row, without the queries of
    WebNewform.__init__: the data are those of the row, of its smf_hecke_nf row and of its
    stored short coefficients {(n, r, m): coeff} (the coefficient of q_1^n q_12^r q_2^(N m))."""
    QEXP_ZTHRESH = 50
    SEARCH_BUDGET = 100

    def __init__(self, row, hecke, short):
        self.label = row['label']
        self.level = row['level']
        self.weight = row['weight']
        self.dim = row['dim']
        self.degree = row['degree']
        self.higher_degree = False
        self.field_poly_is_cyclotomic = row.get('field_poly_is_cyclotomic')
        self.field_poly_root_of_unity = row.get('field_poly_root_of_unity')
        self.hecke_ring_cyclotomic_generator = hecke.get('hecke_ring_cyclotomic_generator')
        self.hecke_ring_power_basis = hecke.get('hecke_ring_power_basis')
        self.qexp_converted = False
        self.single_generator = self.hecke_ring_power_basis or (self.dim == 2)
        self.fourier_order_index = hecke.get('qexp_order_index')
        self.fourier_order = list(zip(hecke.get('qexp_order_numerators') or [], hecke.get('qexp_order_denominators') or []))
        self._short_qexp = short

    def search_display(self):
        """TeX of the first terms of F, q_1 q_2^N then q_1^2 q_2^N, cut at SEARCH_BUDGET characters"""
        N = self.level
        terms = []
        for n, m in [(1, 1), (2, 1)]:
            if not any(key[0] == n and key[2] == m for key in self._short_qexp):
                break
            z = self._qexp_zpoly(n, m)
            if z:
                terms.append(('+', z + self._qexp_pow('q_1', n) + self._qexp_pow('q_2', N * m)))
                if len(self._qexp_join(terms)) > self.SEARCH_BUDGET:
                    break
        if not terms:
            return None
        return self._qexp_join(terms) + r' + \cdots'


ROW_COLS = ['label', 'level', 'weight', 'dim', 'degree', 'hecke_orbit_code',
            'field_poly_is_cyclotomic', 'field_poly_root_of_unity', 'qexp_display']
HECKE_COLS = ['hecke_orbit_code', 'hecke_ring_cyclotomic_generator', 'hecke_ring_power_basis',
              'qexp_order_index', 'qexp_order_numerators', 'qexp_order_denominators']


def displays(rows):
    """{label: qexp_display} for rows of smf_newforms of degree 2 and weight (k, 0)"""
    code = {r['hecke_orbit_code']: r for r in rows}
    short = defaultdict(dict)
    # a(n, r, m) with trace n + N m <= N + 2: the terms q_1 q_2^N and q_1^2 q_2^N
    for s in db.smf_qexp_short.search({'$or': [{'hecke_orbit_code': c, 'trace': {'$lte': r['level'] + 2}}
                                               for c, r in code.items()]},
                                      ['hecke_orbit_code', 'qf', 'coeff']):
        N = code[s['hecke_orbit_code']]['level']
        short[s['hecke_orbit_code']][(s['qf'][0], s['qf'][1], s['qf'][2] // N)] = s['coeff']
    if not short:
        return {}
    hecke = {h['hecke_orbit_code']: h for h in db.smf_hecke_nf.search(
        {'hecke_orbit_code': {'$in': list(short)}}, HECKE_COLS)}
    out = {}
    for c, A in short.items():
        disp = SearchQexp(code[c], hecke.get(c, {}), A).search_display()
        if disp:
            out[code[c]['label']] = disp
    return out


def plan():
    with_coeffs = set(db.smf_qexp_coeffs.distinct('hecke_orbit_code'))
    rows = [r for r in db.smf_newforms.search({'degree': 2}, ROW_COLS)]
    stored = {r['label']: r['qexp_display'] for r in rows if r.get('qexp_display') is not None}
    todo = [r for r in rows if r.get('hecke_orbit_code') in with_coeffs]
    kinds = Counter('j=0' if list(r['weight'])[1] == 0 else 'j>0' for r in todo)
    todo = [r for r in todo if list(r['weight'])[1] == 0]
    new = {}
    for i in range(0, len(todo), BATCH):
        new.update(displays(todo[i:i + BATCH]))
    no_display = sorted(r['label'] for r in todo if r['label'] not in new)
    out = sorted((lab, d) for lab, d in new.items() if stored.get(lab) != d)
    differ = sorted(lab for lab in new if lab in stored and stored[lab] != new[lab])
    return rows, stored, kinds, new, no_display, out, differ


def main(prefix, apply):
    if apply:
        host = db.conn.info.host
        assert host == 'grace', 'writes go to grace only, not %s' % host
    rows, stored, kinds, new, no_display, out, differ = plan()
    print('smf_newforms of degree 2:', len(rows), '; non-NULL qexp_display now:', len(stored),
          '; forms with stored coefficients', dict(kinds), '; displays made:', len(new),
          '; j=0 forms with coefficients but no display:', len(no_display), no_display[:5],
          '; rows to write:', len(out), '; stored values that differ:', len(differ), differ[:5])
    lens = sorted(len(d) for d in new.values())
    if lens:
        print('display length: min', lens[0], 'median', lens[len(lens) // 2], 'max', lens[-1])
    bk = '%s_backup.json' % prefix
    with open(bk, 'w') as f:
        json.dump(stored, f)
    fn = '%s_newforms.txt' % prefix
    with open(fn, 'w') as f:
        f.write('label|qexp_display\ntext|text\n\n')
        for lab, d in out:
            f.write('%s|%s\n' % (lab, copy_dumps(d, 'text')))
    if not apply:
        print('dry run: nothing written;', fn, bk)
        return
    if not out:
        print('nothing to write')
        return
    T = db.smf_newforms
    T.update_from_file(fn, label_col='label')
    got = {r['label']: r['qexp_display'] for r in T.search({'label': {'$in': [l for l, _ in out]}}, ['label', 'qexp_display'])}
    bad = [l for l, d in out if got.get(l) != d]
    print('read back:', len(out) - len(bad), 'of', len(out), bad[:5], '; forms with a qexp_display:',
          T.count({'qexp_display': {'$exists': True}}))


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    main(args[0], '--apply' in sys.argv)
