from sage.all import (is_square, prime_divisors, nth_prime)
from smf_lmfdb.db_tables.common_populate import make_space_label, table_reload, get_hecke, common_entry_values, base_26, MAX_P, MAX_P_SQUARE, write_data_from_files
from smf_lmfdb.db_tables.smf_newforms_populate import make_orbit_code
from smf_lmfdb.db_tables.sage_functions import Hecke_Eigenvalues_Siegel_Eisenstein, Hecke_Eigenvalues_Klingen_Eisenstein, Hecke_Eigenvalues_Saito_Kurokawa, Hecke_Eigenvalues_Yoshida, Get_All_Hecke_Eigenvalues_Up_To, Get_All_Dirichlet_Coeffs_Up_To
from smf_lmfdb.db_tables.nf_elt import get_nf_basis, nf_lists_to_elements, nf_elts_to_lists
# from smf_lmfdb.qExpansions.qexp_display import get_qexp_F20G, get_qexp_E4, get_qexp_E6, get_qexp_Chi10, get_qexp_Chi12
from smf_lmfdb.Hecke_Eigenvalues.paramodular.Hecke_Eigenvalues_paramodular import Hecke_Eigenvalues_paramodular

from lmfdb import db

def entry_add_columns(e, ext_data):
    e['id'] = ext_data['id']
    e['char_orbit_label'] = base_26(e['char_orbit_index'])
    space_label = make_space_label(e)
    dummy = e.pop('char_orbit_label')
    hecke_orbit = ext_data['num_forms']
    e['label'] = space_label + '.' + base_26(hecke_orbit)
    e['hecke_orbit_code'] = make_orbit_code(e['degree'], e['family'], e['level'], e['weight'][0], e['weight'][1], e['char_orbit_index'], hecke_orbit)
    # smf_hecke_nf has no Atkin-Lehner column; we only need the signs for the bad Euler factors
    al_eigenvals = e.pop('atkin_lehner_eigenvals', None)
    # sometimes we don't have the Hecke eigenvalues
    # the Saito-Kurokawa lifts come with their Dirichlet coefficients
    if ('lambda_p_square' in e) and (e['lambda_p_square'] != 'NULL') and ('an' not in e):
        basis, inv_basis = get_nf_basis(e, False)
        #e['an'] = nf_elts_to_lists(Get_All_Hecke_Eigenvalues_Up_To(e['maxp']+1, nf_lists_to_elements(e['lambda_p'], basis),
        bad_ps = prime_divisors(e['level'])
        if al_eigenvals is not None:
            eps = { p : ev for p, ev in al_eigenvals }
        else:
            # !! No Atkin-Lehner data: this is a guess, not the actual signs !!
            eps = { p : 1 for p in bad_ps }
            if len(bad_ps) > 0:
                eps[max(bad_ps)] = -1
        e['an'] = nf_elts_to_lists(Get_All_Dirichlet_Coeffs_Up_To(e['maxp']+1, nf_lists_to_elements(e['lambda_p'], basis),
                                                                   nf_lists_to_elements(e['lambda_p_square'], basis), e['weight'], e['level'], eps),
                                   inv_basis)
    return e

def create_entries(triple_list):
    entries = []
    level12_done = set()
    for triple in triple_list:
        k,j,N = triple
        if (j % 2 == 1) or (k == 1):
            continue
        # at the moment we stop at 1000 for paramodulars
        if (not is_square(N)) and (N < 1000):
            if (((k == 3) and (j == 0)) or
                ((k == 3) and (j == 2) and (N == 19)) or
                ((k == 4) and (j == 0) and (N == 31))):
                entry = common_entry_values(k,j,N,'K')
                evs = Hecke_Eigenvalues_paramodular(k,j,N)
                for ev in evs:
                    entry_sub = entry.copy()
                    entry_sub.update(ev)
                    entries.append(entry_sub)
            continue
        # right now we only have implemented forms for full level in the principal series case
        # the level-1 and level-2 forms depend only on (k, j): make them once per weight
        if (k, j) in level12_done:
            continue
        level12_done.add((k, j))
        for e in [0,1]:
            entry = common_entry_values(k,j,e+1,'P')
            sub_funcs = {'eis_F' : Hecke_Eigenvalues_Siegel_Eisenstein,
                         'eis_Q' : Hecke_Eigenvalues_Klingen_Eisenstein,
                         'cusp_P' : Hecke_Eigenvalues_Saito_Kurokawa,
                         'cusp_Y' : Hecke_Eigenvalues_Yoshida}
            for sub in sub_funcs.keys():
                evs = sub_funcs[sub](k,j,e)
                for ev in evs:
                    entry_sub = entry.copy()
                    entry_sub.update(ev)
                    # skipping q-expansions for now to decrease loading time
                    # if (j == 0) and (N == 1) and (sub == 'eis_F') and (e == 0):
                    #     if (k == 4):
                    #         entry_sub['qexp'] = get_qexp_E4()
                    #    if (k == 6):
                    #        entry_sub['qexp'] = get_qexp_E6()
                    # if (j == 0) and (N == 1) and (sub == 'cusp_P') and (e == 0):
                    #    if (k == 10):
                    #        entry_sub['qexp'] = get_qexp_Chi10()
                    #    if (k == 12):
                    #        entry_sub['qexp'] = get_qexp_Chi12()
                    entries.append(entry_sub)
        if (k == 20) and (j == 0):
            entry = common_entry_values(k,j,N,'P')
            entry['hecke_ring_rank'] = 1
            entry['hecke_ring_power_basis'] = True
            entry['hecke_ring_cyclotomic_generator'] = 0
            entry['field_poly'] = [0,1]
            # entry['qexp'] = get_qexp_F20G()
            # lambda_p for the primes 2, ..., 97, as coordinate vectors in the basis 1
            lambda_p = [-840960,346935960,-5232247240500,2617414076964400,1427823701421564744,-83773835478688698980,14156088476175218899620,146957560176221097673720,-7159245922546757692913520,1055528218470800414110149180,4031470549468367403585068224,-154882657977740251483442365940,1126683124934949617518831346964,74572686686194644813168430600,-13773335595379978013820602730720,29292488702536161643591933657260,521943213201995351655113144025960,896978197899858751399574623768444,-2921787486641381474027809454434280,-10040723756183052209438026581108816,35758360743202050929441049170653780,-162246739774459334098015102062271520,-206892964328868666394961575845492360,680395062782220767996769753143492340,2332265955650189235208550925056957380]
            entry['lambda_p'] = [[x] for x in lambda_p]
            entry['maxp'] = nth_prime(len(lambda_p))
            entries.append(entry)
    return entries

def populate_smf_hecke_nf(triple_list):
    table = db.smf_hecke_nf
    aux_fname = "smf_lmfdb/db_tables/smf_hecke_nf_table.dat"
    entries = create_entries(triple_list)
    table_reload(table, entries, entry_add_columns, aux_fname, "hecke_nf")
    return

def update_labels_and_codes(idx, hecke_nf_folder, label_dict, orbit_code_dict):
    hecke_nf_file = open(hecke_nf_folder + str(idx))
    hecke_nf_data = eval(hecke_nf_file.read())
    hecke_nf_file.close()
    hecke_nf_data['label'] = label_dict[hecke_nf_data['label']]
    hecke_nf_data['hecke_orbit_code'] = orbit_code_dict[hecke_nf_data['hecke_orbit_code']]
    hecke_nf_data['family'] = hecke_nf_data['label'].split('.')[1]
    # Verifying we are not way off...
    assert str(hecke_nf_data['level']) == hecke_nf_data['label'].split('.')[2]
    hecke_nf_file = open(hecke_nf_folder + str(idx), "w")
    hecke_nf_file.write(str(hecke_nf_data))
    hecke_nf_file.close()
    return

def update_all_labels_and_codes(hecke_nf_folder, label_dict, orbit_code_dict):
    table = db.smf_hecke_nf
    aux_fname = "smf_lmfdb/db_tables/smf_hecke_nf_table.dat"
    for idx in range(table.count()):
        print("updating labels and codes for idx =  ", idx, "out of ", table.count())
        update_labels_and_codes(idx, hecke_nf_folder, label_dict, orbit_code_dict)
    write_data_from_files(table, aux_fname, hecke_nf_folder)
    table.reload(aux_fname, null="NULL")
    return
