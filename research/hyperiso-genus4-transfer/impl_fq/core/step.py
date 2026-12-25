"""step.py -- the STANDARD-KERNEL level-4 isogeny step (period halving tau -> tau/2).

Formulas EXACTLY as validated over C (impl_m5/RESULTS.md Secs. 1-3, theta_core.py,
t2_compose.py; independently spot-checked in RESEARCH_NOTE Sec. 25):

  (DUP)  V'2[al][bpr] = sum_eps (-1)^{bpr.(al^eps)} * a_eps * a_{al^eps}
         (a_eps = V[eps][0]: the FIRST-KIND constants = second characteristic ZERO,
          i.e. Vfull[eps][k4=0] = V16[eps][0]; NOT any other lift).
         At bpr = 0 this is the level-2 Hadamard relation b^2 = (1/16) H (Ha)^2
         (21(d)) -- checked in tests as an EXACT algebraic identity between the two
         implementations.
  (M)   Mval[al][bpr] = sum_eps V16[al^eps][bpr] * V16[eps][bpr]
         (k4(bpr) = lift of bpr with digits 0/1 themselves, i.e. the V16 column bpr;
          impl_m5's optional phase (-1)^{eps.bpr} is VACUOUS on genuine states -- on
          odd-vanishing states phase and no-phase agree exactly; both provided).
         V'[al][0] * V'[al][bpr] = Mval[al][bpr].
  anchors: the codomain level-2 null point b_al = V'[al][0] satisfies b_al^2 = V'2[al][0]
         (2 sign choices each -- 16 square roots; the ONLY sign problem per step).
         All other 120 signs are intrinsic: V'[al][bpr] = Mval[al][bpr] / b_al on the
         even support (bpr perpendicular to al); odd support = 0.

SEMANTIC VALIDATION STATUS: (DUP)/(M) hold on genuine ppav states; over F_q they are
validated here only as code paths (shapes/determinism/identities) -- full semantic
validation happens at integration against the C pipeline. Validated EXACTLY here:
the (DUP)@{bpr=0} == Hadamard-b^2 identity, the phase-vacuousness identity on
odd-vanishing states, and lift-consistency of all outputs.
"""

from theta_maps import (N2, N4, popc, dot_parity, parity, sgn, hadamard,
                        V16_from_Q, Q_from_V16, lift_V, is_lift_consistent)


# ---------------------------------------------------------------- inputs from the state
def a_from_V16(V16):
    """a_eps = V[eps, k4 = 0]: first-kind (second characteristic zero)."""
    return [V16[eps][0] for eps in range(N2)]


# ---------------------------------------------------------------- (DUP)
def dup_Vp2(a):
    """V'2[al][bpr] = sum_eps (-1)^{bpr.(al^eps)} a_eps a_{al^eps}   (16x16)."""
    out = [[None] * N2 for _ in range(N2)]
    for al in range(N2):
        for bpr in range(N2):
            s = 0
            for eps in range(N2):
                s = s + sgn(a[eps] * a[al ^ eps], -1 if dot_parity(bpr, al ^ eps) else 1)
            out[al][bpr] = s
    return out


def dup_col0(a):
    """D[al] = V'2[al][0] = sum_eps a_eps a_{al^eps}  (the 16 anchor squares)."""
    return [sum(a[eps] * a[al ^ eps] for eps in range(N2)) for al in range(N2)]


def hadamard_b2(a, inv16):
    """Level-2 Hadamard relation (21(d)): b2[al] = (1/16) sum_chi (-1)^{al.chi} ((Ha)_chi)^2,
    (Ha)_chi = sum_eps (-1)^{chi.eps} a_eps.  Must equal dup_col0(a) EXACTLY (tested)."""
    Ha = hadamard(a)
    Ha2 = [Ha[chi] * Ha[chi] for chi in range(N2)]
    Hb2 = hadamard(Ha2)
    return [Hb2[al] * inv16 for al in range(N2)]


# ---------------------------------------------------------------- (M)
def M_block(V16, phase=False):
    """Mval[al][bpr] = sum_eps V16[al^eps][bpr] * V16[eps][bpr]   (16x16).
    phase=True adds the vacuous factor (-1)^{eps.bpr} of impl_m5's M_block."""
    out = [[None] * N2 for _ in range(N2)]
    for al in range(N2):
        for bpr in range(N2):
            s = 0
            for eps in range(N2):
                term = V16[al ^ eps][bpr] * V16[eps][bpr]
                if phase and dot_parity(eps, bpr):
                    term = -term
                s = s + term
            out[al][bpr] = s
    return out


# ---------------------------------------------------------------- anchors and V'
def make_anchors(F, Vp2, signs=None):
    """Explicit anchor values b_al from sign choices: b_al = signs[al] * sqrt(Vp2[al][0]).
    F = Fq2Field.  signs: list of 16 ints +-1 (default all +1).  Raises if an anchor
    square is a non-square in F_{q^2} (would mean the state is not a genuine codomain)."""
    if signs is None:
        signs = [1] * N2
    out = []
    for al in range(N2):
        D = Vp2[al][0]
        r = F.sqrt(D)
        if r is None:
            raise ValueError("anchor square Vp2[%d][0] is a non-square in F_{q^2}" % al)
        out.append(sgn(r, signs[al]))
    return out


def resolve_anchors(Vp2, Mval, anchors, check=True):
    """V' from the 16 anchors: V'16[al][bpr] = Mval[al][bpr]/b_al on the even support
    (dot(al,bpr) = 0), 0 on the odd support.  anchors: 16 scalars with
    anchors[al]^2 == Vp2[al][0] (each anchor has 2 sign choices from its square root;
    the block consistency then forces the rest of the block).  ValueError if an anchor
    square mismatches (check=True; set check=False for floating-point cross-checks
    against C ground truth, where sqrt round trips are not bit-exact)."""
    if check:
        for al in range(N2):
            if anchors[al] * anchors[al] != Vp2[al][0]:
                raise ValueError("anchor %d squared does not equal Vp2[%d][0]" % (al, al))
    zero = Mval[0][0] * 0            # additive zero of the scalar type
    Vp16 = [[None] * N2 for _ in range(N2)]
    for al in range(N2):
        b = anchors[al]
        for bpr in range(N2):
            if parity(al, bpr):
                Vp16[al][bpr] = zero
            else:
                Vp16[al][bpr] = Mval[al][bpr] / b
    return Vp16


def check_step_consistency(V16, inv16):
    """Internal consistency M[al,bpr]^2 == D[al] * V'2[al,bpr] (impl_m5, 2.3e-15 over C).
    SEMANTIC: holds on genuine ppav states only.  Returns (ok, worst) where worst is
    the first mismatching (al,bpr) -- a diagnostic for integration, not a unit test."""
    a = a_from_V16(V16)
    D = dup_col0(a)
    Vp2 = dup_Vp2(a)
    M = M_block(V16)
    for al in range(N2):
        for bpr in range(N2):
            if M[al][bpr] * M[al][bpr] != D[al] * Vp2[al][bpr]:
                return False, (al, bpr)
    return True, None


# ---------------------------------------------------------------- full standard step
def step_standard(Q, anchors, inv16, check_anchors=True):
    """Q (domain level-4 null, 256) -> codomain Q' (256), standard kernel.
    Pipeline: D1 -> a -> (DUP) Vp2, D -> (M) Mval -> resolve anchors -> V'16 -> (D2) Q'.
    anchors: 16 scalars with anchors[al]^2 == Vp2[al][0] (see make_anchors).
    Returns a dict with every intermediate (for the walk driver / debugging)."""
    V16 = V16_from_Q(Q, inv16)
    a = a_from_V16(V16)
    Vp2 = dup_Vp2(a)
    D = [Vp2[al][0] for al in range(N2)]
    Mval = M_block(V16)
    Vp16 = resolve_anchors(Vp2, Mval, anchors, check=check_anchors)
    Qp = Q_from_V16(Vp16)
    return {"V16": V16, "a": a, "Vp2": Vp2, "D": D, "M": Mval,
            "anchors": anchors, "Vp16": Vp16, "Qp": Qp}
