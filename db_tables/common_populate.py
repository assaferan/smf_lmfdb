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
    """N(2k+j-2)^2(j+2)^2 for the level N and the weight (k, j), the analogue of Nk^2 for classical
    forms. The spin L-function has gamma factors Gamma_C(s + mu_1) Gamma_C(s + mu_2) with
    2 mu_1 = 2k+j-3 (the motivic weight) and 2 mu_2 = j+1; as for classical forms, where Nk^2 uses
    k = (k - 1) + 1, each 2 mu is shifted by 1, and Nk2 / (16 (2 pi)^4) tracks the analytic
    conductor N prod exp(2 psi(1 + mu)) / (2 pi)^2 to within about 10%. Weight (3, 0) gives 64 N."""
    k, j = (int(x) for x in weight)
    return int(level) * (2 * k + j - 2)**2 * (j + 2)**2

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
