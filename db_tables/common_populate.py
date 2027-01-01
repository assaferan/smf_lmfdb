from smf_lmfdb.db_tables.common_create_table import FAMILY_DICT
from sage.all import prime_range, is_prime, is_prime_power, is_square, is_squarefree, prime_divisors, radical

from lmfdb import db

# smf_hecke_nf stores the Hecke ring and eigenvalues of the orbits of degree <= MAX_RING_DEGREE only, as mf_hecke_nf
MAX_RING_DEGREE = 20

MAX_P = 199
MAX_P_SQUARE = 13

def dict_to_json(d):
    return ("{" + ",".join(['"' + str(k) + '" : ' + str(d[k]) for k in d.keys()]) + "}").replace("'NULL'", "NULL")

def entry_to_text(val, col_type):
    if (type(val) == dict) and (col_type == 'jsonb'):
        return dict_to_json(val)
    if (type(val) == list) and (col_type[-2:] == "[]"):
        #if (type(val[0]) == list):
        #    return str(val).replace("'NULL'", '"NULL"')
        if (len(val) > 0) and all([type(v) == str for v in val]):
             return '{' + ','.join(val) + '}'
        return str(val).replace('[','{').replace(']','}').replace("'NULL'", "NULL")
    return str(val).replace("'NULL'", '"NULL"')

def make_space_label(e, label=True):
    last_key = 'char_orbit'
    if label:
        last_key += '_label'
    else:
        last_key += '_index'
    return '.'.join([str(x) for x in [e['degree'], e['family'], e['level']] + list(e['weight']) +[e[last_key]]])

# Newform labels carry the automorphic type before the character orbit, as the Eisenstein labels
# N.k.E.c.x of classical modular forms: 2.K.N.k.j.T.c.x.  Within a type the orbits are ordered by
# dimension, then lexicographically by the traces of the Dirichlet coefficients (classical
# newforms: dimension, then the traces of a_n).  2.K.N.k.j.T.c is the newspace of type T, and
# 2.K.N.k.j.c the whole newspace.
# Degree 2 cusp forms: general, Yoshida, Saito-Kurokawa; Eisenstein: Klingen, Siegel; degree > 2
# (level 1, add_higher_degree): Ikeda and Miyawaki lifts, e.g. 4.K.1.8.0.I.a.a.  Append only: the
# place of a type is in the hecke_orbit_code (bits 4-7), and the site (web_newform.AUT_TYPES) has
# the same order.
TYPES = ('G', 'Y', 'P', 'Q', 'F', 'I', 'M')


def type_index(T):
    return TYPES.index(T) + 1


def make_orbit_code(g, F, N, k, j, i, X, T=None):
    """64-bit code of the newform orbit X of type T (bits 4-7: 1 + its place in TYPES), or with
    T = None of the newspace (X = 1).  g < 16."""
    assert g < 16 and X <= 128
    return g + ((type_index(T) if T else 0) << 4) + (ord(F) << 8) + (N << 16) + (k << 32) + (j << 40) + ((i - 1) << 48) + ((X - 1) << 56)


def type_space_label(space_label, T):
    """2.K.N.k.j.c -> 2.K.N.k.j.T.c"""
    parts = space_label.split('.')
    return '.'.join(parts[:-1] + [T, parts[-1]])


def newform_label(space_label, T, X):
    return type_space_label(space_label, T) + '.' + base_26(X)


def type_sort_key(f):
    """Dimension, then the traces of the Dirichlet coefficients (traces; trace_lambda_p if there are
    none).  None and 'NULL' entries count as 0."""
    tr = f.get('traces') or f.get('trace_lambda_p') or []
    return (int(f['dim']), tuple(0 if x in (None, 'NULL') else int(x) for x in tr))


def number_by_type(forms):
    """forms: newform rows (space_label, aut_rep_type, dim, traces, degree, family, level, weight,
    char_orbit_index, and their current label).  Returns {current label: (label, hecke_orbit,
    hecke_orbit_code)} with the orbits of each type numbered by type_sort_key; raises if two orbits
    of one type have the same key."""
    groups = {}
    for f in forms:
        assert f['aut_rep_type'] in TYPES, "%s: automorphic type %r is none of %s" % (f['label'], f['aut_rep_type'], TYPES)
        groups.setdefault((f['space_label'], f['aut_rep_type']), []).append(f)
    out = {}
    for (space, T), fs in groups.items():
        fs = sorted(fs, key=type_sort_key)
        keys = [type_sort_key(f) for f in fs]
        assert len(set(keys)) == len(keys), "%s: two orbits of type %s with the same dimension and traces" % (space, T)
        for X, f in enumerate(fs, 1):
            w = f['weight']
            out[f['label']] = (newform_label(space, T, X), X,
                               make_orbit_code(f['degree'], f['family'], f['level'], w[0], w[1], f['char_orbit_index'], X, T))
    return out


def old_numbering(rows, k, j):
    """{current label: (label, hecke_orbit, hecke_orbit_code)} in the scheme before the type labels
    (2.K.N.k.j.c.x, code without type bits), for newform rows of one space of weight (k, j): the
    orbits of the space numbered together by (type_sort_key, aut_rep_type), so the numbering
    depends only on the rows."""
    fs = sorted(rows, key=lambda f: (type_sort_key(f), f['aut_rep_type']))
    keys = [(type_sort_key(f), f['aut_rep_type']) for f in fs]
    assert len(set(keys)) == len(keys), "%s: two orbits with the same type, dimension and traces" % rows[0]['space_label']
    out = {}
    for X, f in enumerate(fs, 1):
        out[f['label']] = ('%s.%s' % (f['space_label'], base_26(X)), X,
                           make_orbit_code(f['degree'], f['family'], f['level'], k, j, f['char_orbit_index'], X))
    return out


def base_26(index):
    res = index - 1
    letter = chr(ord('a') + (res % 26))
    ret = letter
    res //= 26
    while (res > 0):
        letter = chr(ord('a') + (res % 26))
        ret = letter + ret
        res //= 26
    return ret

# TODO - the generating functions should return that to us
def char_order(char_orbit_index):
    # right now just working for Fabien's code (index = 0 or 1)
    return char_orbit_index

def conrey_indexes(char_orbit_index):
    # right now just working for Fabien's code (index = 1 or 2)
    return [2*char_orbit_index-1]

def common_entry_values(k,j,N,F):
    entry = {}
    entry['degree'] = 2
    entry['family'] = F
    entry['weight'] = [k,j]
    entry['weight_parity'] = (-1)**j
    entry['char_orbit_index'] = 1
    entry['level'] = N
    entry['Nk2'] = N * (2*k+j-2)**2
    return entry

def Nk2(level, weight):
    """N(2k+j-3)^2(j+1)^2 for the level N and the weight (k, j), the analogue of Nk^2 for classical
    forms: the analytic conductor of the spin L-function is about N(2k+j-3)^2(j+1)^2 / (256 pi^4)
    (its gamma factors are Gamma_C(s + (2k+j-3)/2) Gamma_C(s + (j+1)/2))"""
    k, j = (int(x) for x in weight)
    return int(level) * (2 * k + j - 3)**2 * (j + 1)**2

def entry_add_common_columns(e, ext_data):
    e['char_conductor'] = 1
    e['prim_orbit_index'] = e['char_orbit_index']
    e['char_orbit_label'] = base_26(e['char_orbit_index'])
    e['char_order'] = char_order(e['char_orbit_index'])
    # In our cases the degree is always 1
    e['char_degree'] = 1
    e['conrey_indexes'] = conrey_indexes(e['char_orbit_index'])
    e['id'] = ext_data['id']
    e['level_radical'] = radical(e['level'])
    e['Nk2'] = Nk2(e['level'], e['weight'])
    e['char_parity'] = 3-2*e['char_orbit_index']
    e['char_is_minimal'] = True
    e['char_is_real'] = True
    # TODO - replace that by [1, 1, [], []], now that we know how to uploda json data
    e['char_values'] = "NULL"
    e['level_is_prime'] = is_prime(e['level'])
    e['level_is_prime_power'] = is_prime_power(e['level'])
    e['level_is_square'] = is_square(e['level'])
    e['level_is_squarefree'] = is_squarefree(e['level'])
    e['level_primes'] = prime_divisors(e['level'])
    return e

def fill_nulls(entry, table):
    for field_name in table.col_type.keys():
        if entry.get(field_name) is None:
            entry[field_name]= 'NULL'
    return entry

def write_entry(entry, folder):
    fname = "smf_lmfdb/db_tables/data/" + folder + "/" + str(entry['id']);
    f = open(fname, 'w');
    f.write(str(entry));
    f.close();
    return

def write_data_plain(table, entries, entry_postprocess, aux_fname, folder):
    keys = [k for k in table.col_type.keys()]
    types = [table.col_type[k] for k in keys]
    column_names = '|'.join(keys)
    column_types = '|'.join(types)
    e_data = []
    for i,e in enumerate(entries):
        e = entry_postprocess(e, {'id' : i})
        e = fill_nulls(e, table)
        write_entry(e, folder)
        e_datum = '|'.join([entry_to_text(e[k], table.col_type[k]) for k in keys])
        e_data.append(e_datum)
    write_data = "\n".join([column_names, column_types, ""] + e_data)
    f = open(aux_fname, "w")
    f.write(write_data)
    f.close()
    return

def write_data(table, entries, entry_postprocess, aux_fname, folder):
    keys = [k for k in table.col_type.keys()]
    types = [table.col_type[k] for k in keys]
    column_names = '|'.join(keys)
    column_types = '|'.join(types)
    e_data = []
    space_num_forms = {}
    triple_entries = []
    for e in entries:
        if e['level'] == 1:
            families = FAMILY_DICT.values()
        else:
            families = [e['family']]
        for family in families:
            e['family'] = family
            triple_entries.append(e.copy())
            
    for i,e in enumerate(triple_entries):
        space_label = make_space_label(e, False)
        space_num_forms[space_label] = space_num_forms.get(space_label,0) + 1
        if ('hecke_ring_numerators' in keys) and ('hecke_ring_numerators' not in e):
            # mf_hecke_nf leaves the numerators NULL for the power basis; skipping these
            # entries left 1451 orbits without an smf_hecke_nf row (add_missing_hecke_nf).
            # Give the basis explicitly, as the stored rows of family K do.
            if e.get('hecke_ring_power_basis') or len(e.get('field_poly', [])) == 2:
                d = len(e['field_poly']) - 1
                ident = [[int(i == j) for j in range(d)] for i in range(d)]
                e['hecke_ring_power_basis'] = False
                e['hecke_ring_numerators'] = e['hecke_ring_inverse_numerators'] = ident
                e['hecke_ring_denominators'] = e['hecke_ring_inverse_denominators'] = [1] * d
            elif len(e.get('field_poly', [])) - 1 > MAX_RING_DEGREE:
                # no Hecke ring is stored for an orbit of degree > MAX_RING_DEGREE (as in mf_hecke_nf)
                continue
            else:
                raise ValueError("%s: an smf_hecke_nf entry without a Hecke ring basis" % space_label)
        e = entry_postprocess(e, {'id' : i,
                                  'num_forms' : space_num_forms[space_label]})
        e = fill_nulls(e, table)
        write_entry(e, folder)
        e_datum = '|'.join([entry_to_text(e[k], table.col_type[k]) for k in keys])
        e_data.append(e_datum)
    write_data = "\n".join([column_names, column_types, ""] + e_data)
    f = open(aux_fname, "w")
    f.write(write_data)
    f.close()
    return

def table_reload_plain(table, entries, entry_postprocess, aux_fname, folder):
    write_data_plain(table, entries, entry_postprocess, aux_fname, folder)
    table.reload(aux_fname, null="NULL")
    table.cleanup_from_reload()
    return

def table_reload(table, entries, entry_postprocess, aux_fname, folder):
    write_data(table, entries, entry_postprocess, aux_fname, folder)
    table.reload(aux_fname, null="NULL")
    table.cleanup_from_reload()
    return

def get_hecke(func,deg,hecke_type,j,k,e,prime_bound=MAX_P+1):
    prime_bound = prime_bound**(1/deg)
    vals = func(k,j,e)['lambda_' + hecke_type]
    return [vals[p] for p in prime_range(prime_bound)]

def write_data_from_files(table, aux_fname, folder):
    keys = [k for k in table.col_type.keys()]
    types = [table.col_type[k] for k in keys]
    column_names = '|'.join(keys)
    column_types = '|'.join(types)
    e_data = []
    for i in range(table.count()):
        f = open(folder + str(i))
        e = eval(f.read())
        f.close()
        e_datum = '|'.join([entry_to_text(e[k], table.col_type[k]) for k in keys])
        e_data.append(e_datum)
    write_data = "\n".join([column_names, column_types, ""] + e_data)
    f = open(aux_fname, "w")
    f.write(write_data)
    f.close()
    return
