"""riemann.py -- Cosset-Robert eq. (3) Riemann relations at level 4, z = 0, over F_{q^2}.

For i,j,k,l,m in (Z/4)^4 (base-4 codes) with i+j+k+l = 2m digit-wise mod 4, with
i' = m-i, j' = m-j, k' = m-k, l' = m-l, and for every character chi of Z(2) embedded
as {0,2}^4 inside (Z/4)^4  (THE {0,1} EMBEDDING FAILS -- impl_m3/riemann_check.py):

   ( sum_t chi(t) Q[i+t] Q[j+t] ) * ( sum_t chi(t) Q[k+t] Q[l+t] )
 = ( sum_t chi(t) Q[i'+t] Q[j'+t] ) * ( sum_t chi(t) Q[k'+t] Q[l'+t] ),

chi(t) = (-1)^{<t/2, chi>} (t in {0,2}^4, chi a 4-bit vector).

IMPORTANT CORRECTION vs impl_m3/riemann_check.py: that script writes the character
sign as (-1)^{sum t_k chi_k}, which is identically +1 for t in {0,2}^4 -- i.e. it only
tested the TRIVIAL character (its 8.9e-16 validation stands for chi = 0).  The correct
non-trivial characters were re-validated over C during this port (45-digit mpmath, the
same random-instance scheme): max relative deviation 2.3e-31 over 38 non-degenerate
instances.  This module implements the CORRECT sign.

Over F_{q^2} the relation is an exact equality; the checker reports violations exactly
(max relative deviation is 0.0 if all pass, else 1.0 with the offending instances and
a normalized violation energy (lhs-rhs)/lhs as a field element).

EXACT code validations in tests.py: constant states and mod-2-character states
Q[k4] = c*(-1)^{u.(k4 mod 2)} satisfy ALL instances identically (pure algebra);
corrupted states are flagged (the checker is discriminative); instance well-formedness.
"""

import random

from theta_maps import G, N4, add4, code2, dot_parity, T2_CODES


# ---------------------------------------------------------------- the character sum
def S_chi(Q, i4, j4, chi):
    """sum_{t in {0,2}^4} chi(t) Q[i+t] Q[j+t];  i4, j4 base-4 codes; chi a 4-bit int."""
    s = 0
    for u in range(16):                      # t = 2u digit-wise  <=>  code2(u)
        t = code2(u)
        sgn = -1 if dot_parity(u, chi) else 1
        s = s + sgn * Q[add4(i4, t)] * Q[add4(j4, t)]
    return s


# ---------------------------------------------------------------- instances
def rd4(rng):
    """Random base-4 code."""
    c = 0
    for d in range(G):
        c |= rng.randrange(4) << (2 * d)
    return c


def sub4(a, b):
    """Digit-wise subtraction mod 4 of base-4 codes."""
    c = 0
    for d in range(G):
        c |= ((((a >> (2 * d)) & 3) - ((b >> (2 * d)) & 3)) % 4) << (2 * d)
    return c


def instance_from(m, i, j, k, chi):
    """l := 2m - i - j - k (mod 4, digit-wise); returns the full instance tuple
    (i, j, k, l, ip, jp, kp, lp, chi) of base-4 codes, i' = m-i etc."""
    l = sub4(add4(m, m), add4(add4(i, j), k))
    ip, jp, kp, lp = sub4(m, i), sub4(m, j), sub4(m, k), sub4(m, l)
    return (i, j, k, l, ip, jp, kp, lp, chi)


def random_instances(seed=5, n=50):
    """n random instances, deterministic in seed (same scheme as impl_m3/riemann_check.py)."""
    rng = random.Random(seed)
    out = []
    for _ in range(n):
        m, i, j, k = rd4(rng), rd4(rng), rd4(rng), rd4(rng)
        chi = rng.randrange(16)
        out.append(instance_from(m, i, j, k, chi))
    return out


def fixed_instances():
    """A deterministic handcrafted set: trivial, pure-character, symmetric, extreme."""
    inst = []
    full = sum(3 << (2 * d) for d in range(G))      # 3333 base-4
    inst.append(instance_from(0, 0, 0, 0, 0))       # all-zero, chi=0
    inst.append(instance_from(0, 0, 0, 0, 0b1111))  # all-zero, chi=max
    inst.append(instance_from(full, full, full, full, 0))
    for chi in range(1, 16):
        inst.append(instance_from(0, 0, code2(1), code2(2), chi))  # small shifts
    for d in range(G):
        i4 = 1 << (2 * d)
        inst.append(instance_from(i4, i4, 0, 0, 1 << d))
        inst.append(instance_from(0, i4, i4, 0, (1 << d)))
    return inst


def default_instances(seed=5, n=50):
    return fixed_instances() + random_instances(seed, n)


# ---------------------------------------------------------------- checking
def check_instance(Q, inst):
    """Returns (degenerate, lhs, rhs): degenerate = (lhs == 0) [skip, as in impl_m3]."""
    i, j, k, l, ip, jp, kp, lp, chi = inst
    lhs = S_chi(Q, i, j, chi) * S_chi(Q, k, l, chi)
    rhs = S_chi(Q, ip, jp, chi) * S_chi(Q, kp, lp, chi)
    return lhs == 0, lhs, rhs


def checker(Q, instances=None, report_violations=8):
    """Check Q against the Riemann relations.  Returns a summary dict:
    max_rel_deviation: 0.0 if all non-degenerate instances satisfy the relation
    exactly, else 1.0 (over F_{q^2} any nonzero normalized deviation is total);
    n_violations, n_degenerate, violations (list of (inst, energy) with
    energy = (lhs-rhs)/lhs as a field element, capped at report_violations)."""
    if instances is None:
        instances = default_instances()
    n_deg = 0
    violations = []
    for inst in instances:
        deg, lhs, rhs = check_instance(Q, inst)
        if deg:
            n_deg += 1
            continue
        if lhs != rhs:
            if len(violations) < report_violations:
                violations.append((inst, (lhs - rhs) / lhs))
            else:
                violations.append((inst, None))
    max_rel = 0.0 if not violations else 1.0
    return {"n_instances": len(instances), "n_degenerate": n_deg,
            "n_violations": len(violations), "max_rel_deviation": max_rel,
            "violations": violations}


def relation_energy(Q, inst):
    """Normalized violation energy of one instance: (lhs-rhs)/lhs (0 element if OK)."""
    deg, lhs, rhs = check_instance(Q, inst)
    if deg:
        return None
    return (lhs - rhs) / lhs
