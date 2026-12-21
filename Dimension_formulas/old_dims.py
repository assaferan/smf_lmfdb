"""
The old part, from level 1, of the spaces of degree 2 and level > 1 whose level 1 subspace is known.

As for classical modular forms, a form is old when it comes from a lower level; for the two families
below the only lower level is 1, so the old part of a space is spanned by the level 1 eigensystems
(Saito-Kurokawa lifts P, forms of general type G, Siegel Eisenstein series F, Klingen Eisenstein
series Q; there are no Yoshida lifts at level 1), each occurring a fixed number of times, according
to its type.  Everything else is new; in particular the paramodular newforms of level p (local types
IIa, Vb, ...) are new in S_{k,j}(Gamma_0(p)), as the newforms of Gamma[2] of local type other than
I and IIb are new in S_{k,j}(Gamma[2]).

Gamma_0(p), p prime (family S).  The number of copies of a level 1 eigensystem is the dimension of
the vectors of its local component at p fixed by the Siegel congruence subgroup P1 (Schmidt, J. Math.
Soc. Japan 57 (2005), Table 3 = Roberts-Schmidt, Table A.15): 4 for an unramified representation of
type I (G, and Q: the Klingen Eisenstein series of a level 1 cusp form), 3 for one of type IIb (P,
and F).  The Eisenstein count agrees with the boundary: for p prime and k >= 5,
dim E_{k,j}(Gamma_0(p)) = 3 [j = 0, k even] + 2 dim S_{k+j}(Gamma_0(p)) (Satake: three 0-dimensional
and two 1-dimensional cusps), and dim S_{k+j}(Gamma_0(p)) = 2 dim S_{k+j}(1) + dim S_{k+j}^new(p).

Gamma[2] (family P, level 2).  Gamma_0(2)/Gamma[2] and Sp(4, Z)/Gamma[2] = Sp(4, F_2) = S_6: a level
1 eigensystem spans in S_{k,j}(Gamma[2]) the permutation module of Sp(4, F_2) on the cosets of the
Borel subgroup (type I: 720/16 = 45 copies) or of the Siegel parabolic (type IIb: 720/48 = 15
copies).  These agree with the eigensystems found in the Hecke data of Gamma[2] (gamma2_level1): an
SK lift in s[6] + s[4,2] + s[2,2,2] (1 + 9 + 5), the weight (20, 0) non-lift in
s[6] + s[5,1] + 2 s[4,2] + s[3,2,1] + s[2,2,2] (1 + 5 + 18 + 16 + 5), Klingen Eisenstein series 45,
Siegel Eisenstein series 15.  Restricted to Gamma_0(2) (the invariants of s[6], s[4,2], s[2,2,2])
they give back 4 and 3.
"""

# the number of copies of a level 1 eigensystem of each type
GAMMA0P_MULT = {'G': 4, 'P': 3, 'Y': 0, 'F': 3, 'Q': 4}
GAMMA2_MULT = {'G': 45, 'P': 15, 'Y': 0, 'F': 15, 'Q': 45}

TYPE_COL = {'G': 'cusp_G_dim', 'P': 'cusp_P_dim', 'Y': 'cusp_Y_dim', 'F': 'eis_F_dim', 'Q': 'eis_Q_dim'}
CUSP_TYPES, EIS_TYPES = 'GPY', 'FQ'


def old_dims(level1, mult):
    """
    The old_*_dim columns of a space from the dimensions of the level 1 space of the same weight
    (a dict with the columns cusp_G_dim, cusp_P_dim, cusp_Y_dim, eis_F_dim, eis_Q_dim) and the
    multiplicities mult (GAMMA0P_MULT or GAMMA2_MULT).
    """
    assert not level1.get('cusp_Y_dim'), "no Yoshida lifts at level 1"
    out = {'old_' + TYPE_COL[T]: int(mult[T] * (level1.get(TYPE_COL[T]) or 0)) for T in TYPE_COL}
    out['old_cusp_dim'] = sum(out['old_' + TYPE_COL[T]] for T in CUSP_TYPES)
    out['old_eis_dim'] = sum(out['old_' + TYPE_COL[T]] for T in EIS_TYPES)
    out['old_total_dim'] = out['old_cusp_dim'] + out['old_eis_dim']
    return out


def new_dims(entry, old):
    """new_X = X - old_X for every X with both known (X = total_dim, cusp_dim, eis_F_dim, ...);
    asserts that none is negative."""
    out = {}
    for c, o in old.items():
        X = c[len('old_'):]
        if entry.get(X) is not None:
            out['new_' + X] = int(entry[X] - o)
            assert out['new_' + X] >= 0, "%s: %s = %s < old %s" % (entry.get('label'), X, entry[X], o)
    return out
