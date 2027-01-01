# import pickle
import json
import os
from sage.all import (Matrix, ZZ, gcd, is_prime, NumberField, nth_prime, pari, PolynomialRing, prime_divisors, prime_range, QQ, primes_first_n, sqrt, factor, floor, divisors, is_squarefree, prod)
from smf_lmfdb.db_tables.common_create_table import SUBSPACE_TYPES, HECKE_TYPES
from smf_lmfdb.db_tables.common_populate import MAX_P
from smf_lmfdb.db_tables.nf_elt import get_nf_basis, nf_elts_to_lists, nf_lists_to_elements
from smf_lmfdb.Dimension_formulas.paramodular.DimensionFormulas import Saito_Kurokawa_lift_dim, cmf_ALdims_index
from smf_lmfdb.Hecke_Eigenvalues.paramodular.omf5_squares import orbit_T_p_square_traces, T_p_square_elements, mu
from smf_lmfdb.Hecke_Eigenvalues.paramodular.Hecke_Eigenvalues_Saito_Kurokawa import Hecke_Eigenvalues_PM_SK_all_evs, Hecke_Eigenvalues_PM_SK_all_forms, Hecke_Eigenvalues_PM_SK_new_num_forms, Hecke_Traces_Eigenvalues_Saito_Kurokawa

from lmfdb import db

OMF5_DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "omf5_data")

def weight_folder(k, j):
    '''omf5_data's folder for the weight (k, j) other than (3, 0) (hecke_evs_4_0, hecke_evs_3_2), or None.'''
    folder = os.path.join(OMF5_DATA, "hecke_evs_%d_%d" % (k, j))
    return folder if (k, j) != (3, 0) and os.path.isdir(folder) else None

def parse_omf5(k,j,N):
    if (k == 3) and (j == 0):
        folder = "smf_lmfdb/Hecke_Eigenvalues/paramodular/omf5_data/hecke_evs_3_0/data/"
        fname = folder + "hecke_ev_%d_%d_%d.dat" %(k,j,N)
    elif weight_folder(k, j):
        fname = os.path.join(weight_folder(k, j), "data", "hecke_ev_%d_%d_%d.dat" % (k, j, N))
    else:
        weight_str = str(k) + "_" + str(j)
        folder = "smf_lmfdb/Eigenforms_Weight" + weight_str + "_omf/"
        fname = folder + "hecke_ev_" + weight_str + "_" + str(N) + ".dat"
    fl = open(fname)
    r = fl.read()
    fl.close()
    # handling long numbers
    for num in range(10):
      r = r.replace(str(num) + "L", str(num))
    forms = eval(r)
    for f in forms:
        f['dim'] = len(f['field_poly'])-1
        # Both fields must give the paramodular Atkin-Lehner signs. Older
        # omf5_data files filled atkin_lehner_eigenvals from the spinor-character
        # conductor instead, so refuse data where the two disagree.
        expected = al_str_to_eigenvals(f['atkin_lehner_string'], N)
        if sorted(f['atkin_lehner_eigenvals']) != expected:
            raise ValueError("%s: atkin_lehner_eigenvals %s disagree with atkin_lehner_string %r"
                             % (fname, f['atkin_lehner_eigenvals'], f['atkin_lehner_string']))
    forms = sorted(forms, key=lambda f : [f['dim']] + f['trace_lambda_p'])
    return forms

FIELDS = "smf_lmfdb/Hecke_Eigenvalues/paramodular/omf5_data/hecke_evs_3_0/fields.json"
_fields = {}

def field_record(N, field_poly, k=3, j=0):
    '''
    The record of omf5_data's hecke_evs_3_0/fields.json (or the fields.json of the weight's
    folder): field_disc, field_disc_factorization, polredabs, and hecke_ring_disc_factorization
    (the certificate they come from); None if the field has no record.  The records cover the
    orbits of dimension 14-20, and those of dimension 1-13 in the weights other than (3,0).
    '''
    if (k, j) not in _fields:
        fname = FIELDS if (k, j) == (3, 0) else os.path.join(weight_folder(k, j), "fields.json")
        with open(fname) as f:
            _fields[(k, j)] = {(r['level'], tuple(r['field_poly'])): r for r in json.load(f)}
    return _fields[(k, j)].get((N, tuple(int(c) for c in field_poly)))

def al_str_to_num(al_str, N):
    ps = prime_divisors(N)
    return prod([ps[i] for i in range(len(al_str)) if al_str[i] == '-'])

def al_str_to_eigenvals(al_str, N):
    ps = prime_divisors(N)
    if len(al_str) != len(ps):
        raise ValueError("Atkin-Lehner string %r does not match the primes %s of N = %s"
                         % (al_str, ps, N))
    return [[int(p), -1 if s == '-' else 1] for p, s in zip(ps, al_str)]

def Hecke_Eigenvalues_Traces_paramodular(k,j,N,num_ps=None):
    """
    Return traces of the Hecke eigenvalues on each of the spaces of paramodular forms

    The lists have the lengths of omf5_data's lists at the level; num_ps ({'lambda_p': n,
    'lambda_p_square': m}) gives them where omf5_data has no form (a placeholder file).
    """
    forms = parse_omf5(k,j,N)
    hecke_types = ['lambda_' + suff for suff in ['p', 'p_square']]
    if num_ps is None or forms:
        num_ps = { ht : max([0] + [len(f['trace_'+ht]) for f in forms]) for ht in hecke_types}
    aut_types = {'F' : 'eis_F', 'Q' : 'eis_Q', 'P' : 'cusp_P', 'Y' : 'cusp_Y', 'G' : 'cusp_G'}
    traces = { aut_types[aut] + '_' + ht : [0 for t in range(num_ps[ht])]
               for aut in aut_types for ht in hecke_types}
    # indexed like mf_newspaces.ALdims, by sign vectors (cmf_ALdims_index), which the space pages read
    new_cusp_G_dim = 0
    al_dims_G = [0 for d in divisors(N) if is_squarefree(d)]
    for f in forms:
        if f['aut_rep_type'] != 'G':
            continue
        f_dim = len(f['field_poly'])-1
        new_cusp_G_dim += f_dim
        al_dims_G[cmf_ALdims_index(al_str_to_num(f['atkin_lehner_string'], N), N)] += f_dim
        # omf5_data has T(p,2) where the database has T(p^2)
        f_traces = {'lambda_p': f['trace_lambda_p'],
                    'lambda_p_square': orbit_T_p_square_traces(f, N, k, j)[0]}
        for ht in hecke_types:
            for i in range(len(f_traces[ht])):
                if type(f_traces[ht][i]) == str:
                    traces[aut_types[f['aut_rep_type']] + '_' + ht][i] = 'NULL'
                elif type(traces[aut_types[f['aut_rep_type']] + '_' + ht][i]) != str:
                    traces[aut_types[f['aut_rep_type']] + '_' + ht][i] += f_traces[ht][i]

    traces_P = Hecke_Traces_Eigenvalues_Saito_Kurokawa(k,j,N)
    
    for ht in hecke_types:
        k = aut_types['P'] + '_' + ht
        ps = prime_range(nth_prime(num_ps[ht]+1))
        for i in range(len(traces[k])):
            # 'NULL' at p | N (SK_orbit_traces): the space sum is NULL there, for add_bad_primes.py
            v = traces_P[ht][ps[i]]
            traces[k][i] = 'NULL' if 'NULL' in (v, traces[k][i]) else traces[k][i] + v
    
    return traces, new_cusp_G_dim, al_dims_G

def num_forms_paramodular(k,j,N):
    forms = parse_omf5(k,j,N)
    num_G_forms = len([f for f in forms if f['aut_rep_type'] == 'G'])
    dim_G_forms = sum([len(f['field_poly'])-1 for f in forms
                       if f['aut_rep_type'] == 'G'])
    num_P_forms = Hecke_Eigenvalues_PM_SK_new_num_forms(k,j,N)
    return num_P_forms + num_G_forms, dim_G_forms

def orbit_dirichlet_traces(orbit, k, j, N, sum_sq=None, tp2=None):
    """
    The `traces` of an omf5 orbit: traces over the orbit of the Dirichlet
    coefficients a_n of the spinor L-function, 'NULL' at n not prime to N.

    For an orbit of dimension > 1 these are not determined by the traces of the
    Hecke eigenvalues (a_{mn} = a_m a_n and the Euler factor hold at each
    embedding, not for traces), so they are computed at each embedding from the
    eigenvalue coordinates.  Without coordinates only a_1 = dim, a_p and, given the
    traces tp2 of T(p^2) (orbit_T_p_square_traces), a_{p^2} = T(p^2) + p^(mu-1)
    are known.
    """
    # imported here: sage_functions loads the .sage modules at import time
    from smf_lmfdb.db_tables.sage_functions import Get_All_Dirichlet_Coeffs_Up_To, T_p_square_from_T_p_2
    prec = min(MAX_P, nth_prime(len(orbit['trace_lambda_p']))) + 1
    if orbit.get('lambda_p') and orbit.get('lambda_p_square'):
        basis, _ = get_nf_basis(orbit, False)
        ap = nf_lists_to_elements(orbit['lambda_p'], basis)
        bp2 = nf_lists_to_elements(orbit['lambda_p_square'], basis)  # omf5_data stores T(p,2)
        eps = { p : e for p, e in orbit['atkin_lehner_eigenvals'] }
        an = Get_All_Dirichlet_Coeffs_Up_To(prec, ap, T_p_square_from_T_p_2(ap, bp2, (k,j)), (k,j), N, eps)
        traces = ['NULL' if a == 'NULL' else ZZ(a.trace()) for a in an]
    else:
        primes = prime_range(prec + 1)
        traces = [orbit['dim'] if n == 1 else (orbit['trace_lambda_p'][primes.index(n)] if is_prime(n) else 'NULL')
                  for n in range(1, prec + 1)]
        for i, t in enumerate(tp2 or []):
            p = primes[i]
            if t != 'NULL' and p**2 <= prec:
                traces[p**2 - 1] = t + orbit['dim']*p**(mu(k, j) - 1)
    return ['NULL' if gcd(n, N) != 1 else t for n, t in enumerate(traces, 1)]

def Hecke_Eigenforms_paramodular(k,j,N):
    '''
    Returns a list of dictionaries.
    Each dictionary is a newform orbit, meant to be uploaded to smf_newforms
    '''
    forms = parse_omf5(k,j,N)
    Qx = PolynomialRing(QQ, name="x")
    x = Qx.gens()[0]

    forms = [f for f in forms if f['aut_rep_type'] == 'G']
    for orbit in forms:
        # if we have not saved the eigenvalues
        orbit['is_cuspidal'] = True
        orbit['dim'] = len(orbit['field_poly']) - 1
        orbit['is_polredabs'] = False
        # For now, all our fields are absolute. Change that in the future
        orbit['relative_dim'] = orbit['dim']
        pol = Qx([int(c) for c in orbit['field_poly']])
        orbit['field_poly_is_cyclotomic'] = pol.is_cyclotomic()
        # !! TODO - check if that actually happens to be true
        orbit['field_poly_is_real_cyclotomic'] = False
        orbit['field_poly_root_of_unity'] = pol.is_cyclotomic(certificate=True)
        # the field of fields.json if it has a record: polredabs has to factor the discriminant
        # of the field_poly, which ran for over 12 hours on an orbit of dimension <= 13 (degree 12,
        # weight (4,2), level 106)
        r = field_record(N, orbit['field_poly'], k, j) if 'hecke_ring_index' in orbit and orbit['dim'] <= 20 else None
        if ('hecke_ring_index' in orbit) and (orbit['dim'] <= 13) and r is None:
            pol = Qx(pari(pol).polredbest().polredabs())
            F = NumberField(pol, name = "a")
            coeffs = [int(c) for c in pol.coefficients(sparse=False)]
            orbit['nf_label'] = db.nf_fields.lucky({'coeffs' : coeffs}, 'label')
            orbit['field_disc'] = F.disc()
            orbit['field_disc_factorization'] = [list(fac) for fac in F.disc().factor()]
            if F.disc() < 0:
                orbit['field_disc_factorization'] = [[-1,1]] + orbit['field_disc_factorization']
        elif ('hecke_ring_index' in orbit) and (orbit['dim'] <= 20):
            # the discriminant of the field_poly (hundreds of digits) is not factored; the
            # field comes from omf5_data's hecke_evs_3_0/fields.json, which omf5_data's
            # verify_fields.py checks from a factorization of the discriminant of the Hecke ring
            assert r is not None, (N, orbit['field_poly'])
            if r.get('hecke_ring_disc_factored') is False:
                # disc(H) is not fully factored (a cofactor, possibly composite, is left): the
                # field discriminant and polredabs are unknown, and the data file's
                # hecke_ring_index is only a lower bound.  NULL, as add_level1_cbs.py does.
                orbit.update({'nf_label': None, 'field_disc': None, 'field_disc_factorization': None,
                              'is_polredabs': None, 'hecke_ring_index': None,
                              'hecke_ring_index_factorization': None})
            else:
                orbit['nf_label'] = db.nf_fields.lucky({'coeffs' : r['polredabs']}, 'label')
                orbit['field_disc'] = ZZ(r['field_disc'])
                orbit['field_disc_factorization'] = [[ZZ(p), e] for p, e in r['field_disc_factorization']]
        if ('hecke_ring_index' in orbit) and (orbit['dim'] <= 20) and orbit['hecke_ring_index'] is not None:
            orbit['hecke_ring_index_factorization'] = [list(fac) for fac in
                                                       factor(orbit['hecke_ring_index'])]
        orbit['hecke_ring_index_proved'] = False
        if 'related_objects' not in orbit:
            orbit['related_objects'] = []
            
        # omf5_data has T(p,2) where the database has T(p^2)
        tp2, sum_sq = orbit_T_p_square_traces(orbit, N, k, j)
        if orbit['dim'] > 1:
            orbit['traces'] = orbit_dirichlet_traces(orbit, k, j, N, sum_sq, tp2)
        orbit['trace_lambda_p_square'] = tp2

        # for field_name in ['hecke_ring', 'lambda_p', 'lambda_p_square']:
        for field_name in ['lambda_p', 'lambda_p_square']:
            if field_name in orbit:
                dummy = orbit.pop(field_name)

    P_forms = Hecke_Eigenvalues_PM_SK_all_forms(k,j,N)
    forms += P_forms
                
    return forms


def Hecke_Eigenvalues_paramodular(k,j,N):
    '''
    Returns a list of dictionaries.
    Each dictionary is an entry for the Hecke eigenvalues over a number field db,
    meant to be uploaded to smf_hecke_nf
    '''
    evs = Hecke_Eigenvalues_paramodular_G(k,j,N)
    evs_P = Hecke_Eigenvalues_PM_SK_all_evs(k,j,N)
    evs += evs_P

    return evs


def Hecke_Eigenvalues_paramodular_G(k,j,N):
    '''
    The entries of Hecke_Eigenvalues_paramodular for the non-lifts (type G), which
    come from omf5_data alone (no database queries).
    '''
    evs = parse_omf5(k,j,N)
    Qx = PolynomialRing(QQ, name="x")
    x = Qx.gens()[0]

    # we will only use those for which we have a representation of the hecke ring
    evs = [ev for ev in evs if ev['aut_rep_type'] == 'G']
    
    for ev in evs:
        F = NumberField(Qx(ev['field_poly']), name = "nu")
        nu = F.gen(0)
        
        if 'hecke_ring_numerators' in ev:
            ev['hecke_ring_cyclotomic_generator'] = 0
            ev['hecke_ring_rank'] = F.degree()
            ev['maxp'] = nth_prime(len(ev['trace_lambda_p']))
            ev['maxp_square'] = nth_prime(len(ev['trace_lambda_p_square']))
            # omf5_data has T(p,2) where the database has T(p^2), converted at each embedding
            ev['trace_lambda_p_square'] = orbit_T_p_square_traces(ev, N, k, j)[0]
            if ev.get('lambda_p') and ev.get('lambda_p_square'):
                basis, inv_basis = get_nf_basis(ev)
                elts = T_p_square_elements(ev, k, j)
                ev['lambda_p_square'] = nf_elts_to_lists(['NULL' if e is None else e for e in elts], inv_basis)

        # keep atkin_lehner_eigenvals: smf_hecke_nf_populate needs the signs for
        # the bad Euler factors, and drops the field before writing the row
        for field_name in ['atkin_lehner_string',
                           'aut_rep_type',
                           # 'hecke_ring',
                           'hecke_ring_index',
                           'hecke_ring_generator_nbound']:
            if field_name in ev:
                dummy = ev.pop(field_name)

    return evs
