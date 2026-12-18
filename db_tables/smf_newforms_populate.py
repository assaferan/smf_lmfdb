from functools import reduce
from sage.all import (nth_prime, is_square, prime_divisors)

from smf_lmfdb.db_tables.common_create_table import FAMILY_DICT
from smf_lmfdb.db_tables.common_populate import make_space_label, entry_add_common_columns, table_reload, get_hecke, common_entry_values, base_26, MAX_P, write_data_from_files, fill_nulls
from smf_lmfdb.db_tables.sage_functions import Hecke_Eigenforms_Siegel_Eisenstein, Hecke_Eigenforms_Klingen_Eisenstein, Hecke_Eigenforms_Saito_Kurokawa, Hecke_Eigenforms_Yoshida, Get_All_Hecke_Eigenvalues_Up_To, Get_All_Dirichlet_Coeffs_Up_To
# from smf_lmfdb.qExpansions.qexp_display import get_qexp_display_F20G, get_qexp_display_E4, get_qexp_display_E6, get_qexp_display_Chi10, get_qexp_display_Chi12
from smf_lmfdb.Hecke_Eigenvalues.paramodular.Hecke_Eigenvalues_paramodular import Hecke_Eigenforms_paramodular

from lmfdb import db

from smf_lmfdb.db_tables.common_populate import make_orbit_code  # noqa: E402,F401  (with T=None: the codes without type)

def entry_add_columns(e, ext_data):
    e = entry_add_common_columns(e, ext_data)
    e['space_label'] = make_space_label(e)
    e['hecke_orbit'] = ext_data['num_forms']
    e['label'] = e['space_label'] + '.' + base_26(e['hecke_orbit'])
    e['hecke_orbit_code'] = make_orbit_code(e['degree'], e['family'], e['level'], e['weight'][0], e['weight'][1], e['char_orbit_index'], e['hecke_orbit'])
    # for now we don't populate these fields
    e['trace_hash'] = 'NULL'
    e['analytic_rank'] = 'NULL'
    e['analytic_rank_proved'] = False
    if 'qexp_display' not in e:
        e['qexp_display'] = 'NULL'
    e['embedded_related_objects'] = []
    # sometimes we just have q-expansions and no hecke eigenvalues
    if ('trace_lambda_p_square' in e) and (e['trace_lambda_p_square'] != 'NULL'):
        max_p = min(MAX_P, nth_prime(len(e['trace_lambda_p'])))
        # Do we want that, or do we prefer not to touch it?
        # These are needed to get the Dirichlet coefficients at bad primes?
        if 'atkin_lehner_eigenvals' not in e:
            bad_ps = prime_divisors(e['level'])
            e['atkin_lehner_eigenvals'] = [[p,1] for p in bad_ps]
            e['atkin_lehner_string'] = ''.join(['+' for p in bad_ps])
        eps = { al[0] : al[1] for al in e['atkin_lehner_eigenvals'] } 
        e['trace_display'] = e['trace_lambda_p'][:4]
        # trace_lambda_p_square holds traces of T(p^2): the forms from omf5_data,
        # which stores T(p,2), are converted by Hecke_Eigenforms_paramodular
        ap2 = e['trace_lambda_p_square']
        # The Saito-Kurokawa lifts come with their traces (Get_All_Dirichlet_Coeffs_Up_To
        # multiplies traces, which is right only for orbits of dimension 1)
        if 'traces' not in e:
            e['traces'] = Get_All_Dirichlet_Coeffs_Up_To(max_p+1, e['trace_lambda_p'], ap2, e['weight'], e['level'], eps)
    
        e['fricke_eigenval'] = reduce(lambda x,y:x*y, [x[1] for x in e['atkin_lehner_eigenvals']], 1)
    return e

def write_temp_entry(entry, folder, ext_data, table):
    if entry['level'] == 1:
        families = FAMILY_DICT.values()
    else:
        families = [entry['family']]
    num_entries = 0
    for family in families:
        entry['family'] = family
        e = entry.copy()
        e = entry_add_columns(e, ext_data)
        e['id'] += num_entries
        e = fill_nulls(e, table)
        fname = "smf_lmfdb/db_tables/data/" + folder + "/" + str(e['id'])
        f = open(fname, 'w')
        f.write(str(e))
        f.close()
        num_entries += 1
    return num_entries

def create_entries(triple_list, folder, table):
    space_num_forms = {}
    entries = []
    idx = 0
    level12_done = set()
    for triple in triple_list:
        print("creating newform entry for triple", triple)
        k,j,N = triple
        if (j % 2 == 1) or (k == 1):
            continue
        # right now we only have implemented forms for full level
        # for paramodular we stop at 1000 at the moment
        if (not is_square(N)) and (N < 1000):
            if (((k == 3) and (j == 0)) or
                ((k == 3) and (j == 2) and (N == 19)) or
                ((k == 4) and (j == 0) and (N == 31))):
                entry = common_entry_values(k,j,N, 'K')
                forms = Hecke_Eigenforms_paramodular(k,j,N)
                # we now sort when we read the files
                # forms = sorted(forms, key=lambda f : [f['dim']] + f['trace_lambda_p'])
                for f in forms:
                    entry_sub = entry.copy()
                    entry_sub.update(f)
                    entries.append(entry_sub)
                    space_label = make_space_label(entry_sub, False)
                    space_num_forms[space_label] = space_num_forms.get(space_label,0) + 1
                    idx += write_temp_entry(entry_sub, folder,  {'id' : idx, 'num_forms' : space_num_forms[space_label]}, table)
            continue
                
        # the level-1 and level-2 forms depend only on (k, j): make them once per weight
        if (k, j) in level12_done:
            continue
        level12_done.add((k, j))
        for e in [0,1]:
            entry = common_entry_values(k,j,e+1, 'P')
            sub_funcs = {'eis_F' : Hecke_Eigenforms_Siegel_Eisenstein,
                         'eis_Q' : Hecke_Eigenforms_Klingen_Eisenstein,
                         'cusp_P': Hecke_Eigenforms_Saito_Kurokawa,
                         'cusp_Y': Hecke_Eigenforms_Yoshida}
            for sub in sub_funcs.keys():
                forms = sub_funcs[sub](k,j,e)
                for f in forms:
                    entry_sub = entry.copy()
                    entry_sub.update(f)
                    # skipping it at the moment to decrease loading time
                    # adding several qexpansions for demonstration purposes
                    # if (j == 0) and (N == 1) and (sub == 'eis_F'):
                    #    if (k == 4):
                    #        entry_sub['qexp_display'] = get_qexp_display_E4()
                    #    if (k == 6):
                    #        entry_sub['qexp_display'] = get_qexp_display_E6()
                    # if (j == 0) and (N == 1) and (sub == 'cusp_P'):
                    #    if (k == 10):
                    #        entry_sub['qexp_display'] = get_qexp_display_Chi10()
                    #    if (k == 12):
                    #        entry_sub['qexp_display'] = get_qexp_display_Chi12()
                    entries.append(entry_sub)
                    space_label = make_space_label(entry_sub, False)
                    space_num_forms[space_label] = space_num_forms.get(space_label,0) + 1
                    write_temp_entry(entry_sub, folder,  {'id' : idx, 'num_forms' : space_num_forms[space_label]}, table)
                    idx += 1
        # adding for demonstration a single function
        if (k == 20) and (j == 0):
            entry = common_entry_values(k,j,N, 'P')
            entry['is_cuspidal'] = True
            entry['aut_rep_type'] = 'G'
            # entry['qexp_display'] = get_qexp_display_F20G()
            entry['dim'] = 1
            entry['nf_label'] = '1.1.1.1'
            entry['hecke_ring_index'] = 1
            entry['field_poly_is_cyclotomic'] = False
            entry['field_poly_root_of_unity'] = 0
            entry['related_objects'] = []
            entry['field_poly_is_real_cyclotomic'] = False
            entry['hecke_ring_index_proved'] = True
            entry['hecke_ring_generator_nbound'] = 1
            entry['field_disc'] = 1
            entry['field_disc_factorization'] = []
            entry['field_poly'] = [0,1]
            entry['hecke_ring_index_factorization'] = []
            entry['relative_dim'] = 1
            entry['is_polredabs'] = True
            entry['trace_lambda_p'] = [-840960,346935960,-5232247240500,2617414076964400,1427823701421564744,-83773835478688698980,14156088476175218899620,146957560176221097673720,-7159245922546757692913520,1055528218470800414110149180,4031470549468367403585068224,-154882657977740251483442365940,1126683124934949617518831346964,74572686686194644813168430600,-13773335595379978013820602730720,29292488702536161643591933657260,521943213201995351655113144025960,896978197899858751399574623768444,-2921787486641381474027809454434280,-10040723756183052209438026581108816,35758360743202050929441049170653780,-162246739774459334098015102062271520,-206892964328868666394961575845492360,680395062782220767996769753143492340,2332265955650189235208550925056957380]
            entries.append(entry)
            space_label = make_space_label(entry, False)
            space_num_forms[space_label] = space_num_forms.get(space_label,0) + 1
            write_temp_entry(entry, folder, {'id' : idx, 'num_forms' : space_num_forms[space_label]}, table)
            idx += 1
    return entries

def populate_smf_newforms(triple_list):
    table = db.smf_newforms
    aux_fname = "smf_lmfdb/db_tables/smf_newforms_table.dat"
    entries = create_entries(triple_list, "newforms", table)
    table_reload(table, entries, entry_add_columns, aux_fname, "newforms")
    return

def update_yoshida(idx, forms_folder, space_num_forms):
    form_file = open(forms_folder + str(idx))
    form_data = eval(form_file.read())
    form_file.close()
    # Changing Yoshida to be Siegel
    if (form_data['family'] == 'K') and (form_data['aut_rep_type'] == 'Y'):
        form_data['family'] = 'S'
        form_data['space_label'] = make_space_label(form_data)
        
    space_num_forms[form_data['space_label']] = space_num_forms.get(form_data['space_label'],0)+1
    form_data['hecke_orbit'] = space_num_forms[form_data['space_label']]
    ret = {'old_label' : form_data['label'], 'old_orbit_code' : form_data['hecke_orbit_code']}
    form_data['label'] = form_data['space_label'] + '.' + base_26(form_data['hecke_orbit'])
    form_data['hecke_orbit_code'] = make_orbit_code(form_data['degree'], form_data['family'], form_data['level'], form_data['weight'][0], form_data['weight'][1], form_data['char_orbit_index'], form_data['hecke_orbit'])
    ret.update({'new_label' : form_data['label'], 'new_orbit_code' : form_data['hecke_orbit_code']})
    form_file = open(forms_folder + str(idx), "w")
    form_file.write(str(form_data))
    form_file.close()
    return ret, space_num_forms

def update_all_yoshida(forms_folder):
    table = db.smf_newforms
    aux_fname = "smf_lmfdb/db_tables/smf_newforms_table.dat"
    space_num_forms = {}
    track_changes = []
    for idx in range(table.count()):
        print("updating Yoshida lifts for idx =  ", idx, "out of ", table.count())
        yosh, space_num_forms = update_yoshida(idx, forms_folder, space_num_forms)
        track_changes.append(yosh)
    label_dict = {t['old_label'] : t['new_label'] for t in track_changes}
    orbit_code_dict = {t['old_orbit_code'] : t['new_orbit_code'] for t in track_changes}
    write_data_from_files(table, aux_fname, forms_folder)
    table.reload(aux_fname, null="NULL")
    return label_dict, orbit_code_dict
