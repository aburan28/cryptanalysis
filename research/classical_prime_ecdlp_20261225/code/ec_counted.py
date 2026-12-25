#!/usr/bin/env python3
"""Exact charged affine short-Weierstrass EC arithmetic and arms.

Every F_p operation is counted at the point it is performed.  No group-level
oracle shortcut is charged as a field operation.  Points are affine tuples
(x, y) or None for the identity O.
"""
from math import isqrt

FIELDS = [
    "fp_mul", "fp_sqr", "fp_add", "fp_sub", "fp_neg", "fp_inv",
    "point_add", "point_dbl", "point_cmp", "scalar_mul",
    "table_insert", "table_probe", "hash_probe",
    "poly_mul", "poly_op", "memory_field_words", "memory_meta_words",
]


class Counters:
    __slots__ = tuple(FIELDS) + ("peak_table_entries",)

    def __init__(self):
        for f in FIELDS:
            setattr(self, f, 0)
        self.peak_table_entries = 0

    def snapshot(self):
        return {f: getattr(self, f) for f in FIELDS} | {
            "peak_table_entries": self.peak_table_entries
        }

    def delta(self, before):
        now = self.snapshot()
        out = {}
        for k, v in now.items():
            out[k] = v - before.get(k, 0) if k != "peak_table_entries" else v
        return out


class Curve:
    __slots__ = ("p", "a", "b", "G", "Q", "r", "c")

    def __init__(self, p, a, b, G, Q, r, counters=None):
        self.p, self.a, self.b = int(p), int(a), int(b)
        self.G = (int(G[0]), int(G[1]))
        self.Q = (int(Q[0]), int(Q[1]))
        self.r = int(r)
        self.c = counters if counters is not None else Counters()

    # ---- charged field operations ----
    def add(self, x, y):
        self.c.fp_add += 1
        return (x + y) % self.p

    def sub(self, x, y):
        self.c.fp_sub += 1
        return (x - y) % self.p

    def neg(self, x):
        self.c.fp_neg += 1
        return (-x) % self.p

    def mul(self, x, y):
        self.c.fp_mul += 1
        return (x * y) % self.p

    def sqr(self, x):
        self.c.fp_sqr += 1
        return (x * x) % self.p

    def inv(self, x):
        self.c.fp_inv += 1
        return pow(x, -1, self.p)

    # ---- group law (affine, charged) ----
    def point_neg(self, P):
        if P is None:
            return None
        return (P[0], self.neg(P[1]))

    def point_add(self, P, Q):
        c = self.c
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        c.point_cmp += 1
        if x1 == x2:
            c.point_cmp += 1
            if (y1 + y2) % self.p == 0:
                c.point_add += 1
                return None
            # doubling formula
            c.point_dbl += 1
            num = self.add(self.mul(3, self.sqr(x1)), self.a)
            den = self.add(y1, y1)
            lam = self.mul(num, self.inv(den))
        else:
            c.point_add += 1
            lam = self.mul(self.sub(y2, y1), self.inv(self.sub(x2, x1)))
        x3 = self.sub(self.sub(self.sqr(lam), x1), x2)
        y3 = self.sub(self.mul(lam, self.sub(x1, x3)), y1)
        return (x3, y3)

    def scalar_mul(self, k, P):
        c = self.c
        c.scalar_mul += 1
        k = int(k)
        if k < 0:
            k = -k
            P = self.point_neg(P)
        R = None
        A = P
        while k:
            if k & 1:
                R = self.point_add(R, A)
            k >>= 1
            if k:
                A = self.point_add(A, A)
        return R

    def eq(self, P, Q):
        if P is None or Q is None:
            return P is Q or P is None and Q is None
        self.c.point_cmp += 1
        return P[0] == Q[0] and P[1] == Q[1]

    def x_key(self, P):
        return None if P is None else P[0]


def new_counters():
    return Counters()


def charged_from_snapshot(s, inv_weight=16):
    """Declared charged pricing model C = mul + sqr + w_inv*inv.

    Point operations are charged through the field counters; this sum never
    adds a second group-level charge.
    """
    return s["fp_mul"] + s["fp_sqr"] + inv_weight * s["fp_inv"]


# ---------------------------------------------------------------------------
# Reference baselines (banned as candidate solvers; run only as matched controls)
# ---------------------------------------------------------------------------
def bsgs(curve, max_giants=None):
    """Matched BSGS using x-only baby table and external verify.

    Input is only curve.G, curve.Q, curve.r.  Returns dict with scalar, verified,
    counters and work breakdown.
    """
    c = curve.c
    r = curve.r
    m = isqrt(r - 1) + 1  # ceil(sqrt(r))
    table = {}
    cur = None  # [0]G
    c.table_insert += 1
    table[None] = 0
    for j in range(1, m):
        cur = curve.point_add(cur, curve.G)
        key = cur[0]
        c.table_insert += 1
        if key not in table:
            table[key] = j
    c.peak_table_entries = max(c.peak_table_entries, len(table))
    c.memory_field_words = max(c.memory_field_words, len(table))
    c.memory_meta_words = max(c.memory_meta_words, len(table))
    # step = [m]G
    step = curve.scalar_mul(m, curve.G)
    neg_step = curve.point_neg(step)
    i_max = (r - 1) // m
    if max_giants is not None:
        i_max = min(i_max, max_giants)
    R = curve.Q
    found = None
    giants = 0
    for i in range(i_max + 1):
        giants += 1
        key = None if R is None else R[0]
        c.table_probe += 1
        c.hash_probe += 1
        if key in table:
            j = table[key]
            # x equal => R = +[j]G or R = -[j]G
            for sgn in (1, -1):
                d = (i * m + sgn * j) % r
                if d == 0:
                    continue
                v = curve.scalar_mul(d, curve.G)
                if curve.eq(v, curve.Q):
                    found = d
                    break
            if found is not None:
                break
        R = curve.point_add(R, neg_step)
    return {
        "solver": "BSGS",
        "scalar": found,
        "verified": found is not None,
        "m": m,
        "baby_steps": m - 1,
        "giants": giants,
        "table_entries": len(table),
        "counters": c.snapshot(),
    }


_MASK64 = (1 << 64) - 1


def splitmix64(state):
    """Charged deterministic PRNG step (counted as one hash probe by caller)."""
    state = (state + 0x9E3779B97F4A7C15) & _MASK64
    z = state
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & _MASK64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & _MASK64
    return state, (z ^ (z >> 31)) & _MASK64


def pollard_rho(curve, n_rule=4, max_steps_per_variant=0):
    """Matched Pollard rho (r-adding random walk with x-keyed collision table).

    Four public deterministic SplitMix64-derived large increment points
    [a_i]G + [b_i]Q are precomputed with charged scalar multiplication.  The
    walk chooses a rule by a charged SplitMix64 stream independent of the
    secret; x-collisions solve both sign forms modulo r and verify [d]G=Q.
    Degenerate/capped variants restart with the next deterministic stream.
    This is a reference baseline only.
    """
    c = curve.c
    r = curve.r
    m = isqrt(r)
    if max_steps_per_variant <= 0:
        max_steps_per_variant = 12 * m + 1000
    # Public deterministic setup seed (never a secret).
    setup_state = (0xC1A5D1F0E0D0C0B0 ^ (r & _MASK64)) & _MASK64
    inc = []
    step_points = []
    for _ in range(n_rule):
        setup_state, z1 = splitmix64(setup_state)
        setup_state, z2 = splitmix64(setup_state)
        c.hash_probe += 2
        aa = z1 % r
        bb = z2 % r
        inc.append((aa, bb))
        P = None
        if aa:
            P = curve.scalar_mul(aa, curve.G)
        if bb:
            P2 = curve.scalar_mul(bb, curve.Q)
            P = P2 if P is None else curve.point_add(P, P2)
        step_points.append(P)
    c.memory_field_words = max(c.memory_field_words, 2 * n_rule)
    total_steps = 0
    variant = 0
    while variant < 32:
        # Start at [1+variant]G; relation a = 1+variant, b = 0.
        a0 = 1 + variant
        X = curve.scalar_mul(a0, curve.G)
        a, b = a0 % r, 0
        seen = {}
        key = X[0] if X is not None else None
        seen[key] = (a, b)
        c.table_insert += 1
        c.peak_table_entries = max(c.peak_table_entries, len(seen))
        c.memory_field_words = max(c.memory_field_words, len(seen))
        c.memory_meta_words = max(c.memory_meta_words, 2 * len(seen))
        rstate = (0xF00D5EEDCAFEBABE ^ ((variant + 1) * 0x9E3779B97F4A7C15) ^ (r & _MASK64)) & _MASK64
        for _step in range(max_steps_per_variant):
            rstate, z = splitmix64(rstate)
            c.hash_probe += 1
            rule = z % n_rule
            aa, bb = inc[rule]
            X = curve.point_add(X, step_points[rule])
            a = (a + aa) % r
            b = (b + bb) % r
            total_steps += 1
            key = X[0] if X is not None else None
            c.table_probe += 1
            if key in seen:
                a_old, b_old = seen[key]
                # x equal: new point equals old or -old.  Solve both sign forms
                # (a + b d) = sgn*(a_old + b_old d) mod r and verify.
                for sgn in (1, -1):
                    coef = (b - sgn * b_old) % r
                    rhs = (sgn * a_old - a) % r
                    if coef == 0:
                        continue
                    d = (rhs * pow(coef, -1, r)) % r
                    if d == 0:
                        continue
                    v = curve.scalar_mul(d, curve.G)
                    if curve.eq(v, curve.Q):
                        return {
                            "solver": "pollard_rho",
                            "scalar": d,
                            "verified": True,
                            "variants": variant + 1,
                            "steps": total_steps,
                            "table_entries": len(seen),
                            "counters": c.snapshot(),
                        }
                # Degenerate relation: restart a new deterministic variant.
                break
            seen[key] = (a, b)
            c.table_insert += 1
            c.peak_table_entries = max(c.peak_table_entries, len(seen))
            c.memory_field_words = max(c.memory_field_words, len(seen))
            c.memory_meta_words = max(c.memory_meta_words, 2 * len(seen))
        variant += 1
    return {
        "solver": "pollard_rho",
        "scalar": None,
        "verified": False,
        "variants": variant,
        "steps": total_steps,
        "table_entries": 0,
        "counters": c.snapshot(),
    }


def direct_recurrence_scan(curve, max_point_adds=2_000_000):
    """Allowed non-birthday surface scan: P_{d+1}=P_d+G, check x(P_d)=x(Q).

    O(r) time, O(1) space.  This is a control/cliff arm, not a competitive
    candidate.  Stops as censored if max_point_adds is reached.
    """
    c = curve.c
    r = curve.r
    cur = None
    adds = 0
    found = None
    Qx = curve.Q[0]
    for d in range(1, r):
        cur = curve.point_add(cur, curve.G)
        adds += 1
        # charge point comparison (x only)
        c.point_cmp += 1
        if cur is not None and cur[0] == Qx:
            cand = d if cur == curve.Q else (r - d)
            # independent verification
            v = curve.scalar_mul(cand, curve.G)
            if curve.eq(v, curve.Q):
                found = cand
                break
        if adds >= max_point_adds:
            break
    return {
        "solver": "direct_recurrence_scan",
        "scalar": found,
        "verified": found is not None,
        "censored": found is None,
        "point_adds": adds,
        "cap_point_adds": max_point_adds,
        "scalar_memory_field_words": 2,
        "counters": c.snapshot(),
    }


def bm_linear_complexity(curve, L, target_Q=True):
    """Berlekamp-Massey linear complexity of 2L x-coordinates.

    Sequence is x(Q + dG) if target_Q else x((d+1)G), d=0..2L-1.  Returns the
    linear complexity and charged counters.  Full value L certifies the LxL
    Hankel matrix built from the sequence is nonsingular.
    """
    c = curve.c
    p = curve.p
    N = 2 * L
    seq = []
    if target_Q:
        P = curve.Q
        G = curve.G
    else:
        P = curve.scalar_mul(2, curve.G)
        G = curve.G
    for _ in range(N):
        key = 0 if P is None else P[0]
        seq.append(key)
        P = curve.point_add(P, G)
    # Berlekamp-Massey over F_p, all field ops charged.
    C = [0] * (N + 2)
    B = [0] * (N + 2)
    C[0] = B[0] = 1
    Lc = 0
    m = 1
    b = 1
    for n in range(N):
        d = seq[n]
        for i in range(1, Lc + 1):
            d = (d + C[i] * seq[n - i]) % p
            c.fp_mul += 1
            c.fp_add += 1
        if d == 0:
            m += 1
            continue
        T = C[:]
        coef = (d * pow(b, -1, p)) % p
        c.fp_mul += 1
        c.fp_inv += 1
        for j in range(m, N + 1):
            if B[j - m]:
                C[j] = (C[j] - coef * B[j - m]) % p
                c.fp_mul += 1
                c.fp_sub += 1
        if 2 * Lc <= n:
            Lc = n + 1 - Lc
            B = T
            b = d
            m = 1
        else:
            m += 1
    return {
        "solver": "hankel_bm_probe",
        "L": L,
        "sequence_terms": N,
        "linear_complexity": Lc,
        "full_rank_L": bool(Lc == L),
        "counters": c.snapshot(),
    }


def verify_scalar(curve, d):
    return curve.eq(curve.scalar_mul(d, curve.G), curve.Q)
