"""tests.py -- unit + validation tests for the genus-4 finite-field core.

EXACT (linear-algebra / combinatorial) validations in F_{q^2}: marked [EXACT].
These must hold with zero deviation -- any failure is a bug.
BONUS semantic cross-checks over C (numpy theta series, the impl_m3/impl_m5 ground
truth): marked [C].  They validate the FORMULA TRANSCRIPTION (index conventions,
phases, lift rules) to ~1e-12; the F_q semantics (genuine ppav states over F_{q^2})
still await integration (walk driver + sign solver).

Run:  python3 tests.py
"""
import random
import sys
import traceback

import field as fld
import theta_maps as tm
import step as st
import schottky as sch
import riemann as ri
import thomae as th
import structure as sr

QS = (3, 7, 11, 19, 43)
QS_BIG = (127,)


# ===================================================================== field
def t_field_axioms():
    # [EXACT]
    for q in QS + QS_BIG:
        F = fld.Fq2Field(q)
        rng = random.Random(1000 + q)
        for _ in range(60):
            a, b, c = F.rand(rng), F.rand(rng), F.rand(rng)
            assert a + b == b + a and a * b == b * a
            assert (a + b) + c == a + (b + c)
            assert (a * b) * c == a * (b * c)
            assert a * (b + c) == a * b + a * c
            assert a + F.zero == a and a * F.one == a
            assert F.inv16 * F.from_int(16) == F.one and F.inv2 * F.from_int(2) == F.one
            if a:
                assert a * a.inverse() == F.one and a / a == F.one
            assert F.i * F.i == -F.one
            # base field embedded
            x, y = F.from_int(rng.randrange(q)), F.from_int(rng.randrange(q))
            assert (x * y).y == 0 and (x + y).y == 0
            assert x.conj() == x and x.norm() == (x.x * x.x) % q
            # Frobenius: (x + y i)^q = x - y i
            assert (a ** q) == a.conj()
        # pow laws
        a = F.rand(random.Random(q))
        assert (a ** 3) * (a ** 5) == a ** 8 and a ** 0 == F.one and (a ** (-1)) * a == F.one
    return True


def t_sqrt_roundtrip():
    # [EXACT]
    for q in QS:
        F = fld.Fq2Field(q)
        rng = random.Random(2000 + q)
        for _ in range(80):
            r = F.rand(rng)
            if r.is_zero():
                continue
            x = r * r
            assert F.is_square(x)
            s = F.sqrt(x)
            assert s is not None and s * s == x
            assert sorted(F.all_sqrt(x), key=repr) == sorted([s, -s], key=repr)
            # Euler criterion consistency
            a = F.rand(rng)
            assert F.is_square(a) == ((a ** (F.N // 2)) == F.one or a.is_zero())
        assert F.sqrt(F.zero) == F.zero and F.all_sqrt(F.zero) == [F.zero]
        assert F.sqrt(-F.one) is not None and F.sqrt(-F.one) in (F.i, -F.i)  # -1 = i^2
    return True


def t_fourth_roots():
    # [EXACT]
    for q in QS:
        F = fld.Fq2Field(q)
        rng = random.Random(3000 + q)
        for _ in range(60):
            r = F.rand(rng)
            if r.is_zero():
                continue
            x = r ** 4
            assert F.is_fourth_power(x)
            roots = F.all_roots4(x)
            assert len(roots) == 4 and len(set(roots)) == 4
            for z in roots:
                assert z ** 4 == x
            # roots are s * mu_4 with s = roots[0]
            s = roots[0]
            assert set(roots) == {s, s * F.i, -s, -s * F.i}
            assert F.fourth_root(x) ** 4 == x
        for _ in range(60):
            x = F.rand(rng)
            roots = F.all_roots4(x)
            if x.is_zero():
                assert roots == [F.zero]
            else:
                assert len(roots) in (0, 4)
                assert (len(roots) == 4) == F.is_fourth_power(x)
                for z in roots:
                    assert z ** 4 == x
    return True


def t_q11_base_field_fourth_powers():
    # [EXACT] every element of F_q is a fourth power in F_{q^2} (ord | q-1 | (q^2-1)/4)
    for q in QS:
        F = fld.Fq2Field(q)
        for a in range(q):
            x = F.from_int(a)
            assert F.is_fourth_power(x), (q, a)
            assert any(z ** 4 == x for z in F.all_roots4(x)), (q, a)
    return True


def t_zeta8_canonical():
    # [EXACT]
    for q in QS:
        F = fld.Fq2Field(q)
        z = F.zeta8()
        assert z ** 8 == F.one
        assert len({z ** e for e in range(8)}) == 8          # order exactly 8
        assert z ** 4 == -F.one
        assert (z ** 2) * (z ** 2) == -F.one                 # z^2 = +-i
        assert F.i ** 2 == -F.one and len({F.i ** e for e in range(4)}) == 4
        for e1 in range(8):
            for e2 in range(8):
                assert F.zeta8_pow(e1) * F.zeta8_pow(e2) == F.zeta8_pow(e1 + e2)
    return True


# ===================================================================== theta_maps
def _rand_V16(F, rng, odd_zero=False):
    return [[F.rand(rng) if not (odd_zero and tm.parity(al, be)) else F.zero
             for be in range(16)] for al in range(16)]


def t_d1_d2_roundtrip():
    # [EXACT] D1(D2(V16)) = V16 for ALL 16x16 arrays (pure linear algebra in F_{q^2})
    for q in (3, 11, 19, 43):
        F = fld.Fq2Field(q)
        rng = random.Random(4000 + q)
        for _ in range(4):
            V16 = _rand_V16(F, rng)
            Q = tm.Q_from_V16(V16)
            assert len(Q) == 256
            V16b = tm.V16_from_Q(Q, F.inv16)
            assert V16b == V16, "D1 o D2 != id on the fundamental grid (q=%d)" % q
    return True


def t_d1_lift_consistency():
    # [EXACT] D1 output is lift-consistent for ANY Q; lift_V/project_V roundtrip
    for q in (11, 19):
        F = fld.Fq2Field(q)
        rng = random.Random(5000 + q)
        for _ in range(3):
            Q = [F.rand(rng) for _ in range(256)]
            Vf = tm.Vfull_from_Q(Q, F.inv16)
            assert tm.is_lift_consistent(Vf)
            assert tm.project_V(Vf) == tm.V16_from_Q(Q, F.inv16)
            assert tm.Q_from_Vfull(Vf) == tm.Q_from_Vfull(tm.lift_V(tm.project_V(Vf)))
            # lift rule itself
            V16 = tm.project_V(Vf)
            Vf2 = tm.lift_V(V16)
            assert all(Vf[al][k] == Vf2[al][k] for al in range(16) for k in range(256))
    return True


def t_control_nonconsistent():
    # [EXACT] control: a non-lift-consistent 16x256 array is NOT reproduced
    F = fld.Fq2Field(11)
    rng = random.Random(6000)
    for _ in range(5):
        Vf = [[F.rand(rng) for _ in range(256)] for _ in range(16)]
        assert not tm.is_lift_consistent(Vf)
        Q = tm.Q_from_Vfull(Vf)
        assert tm.project_V(tm.Vfull_from_Q(Q, F.inv16)) != tm.project_V(Vf)
    return True


def t_hadamard16():
    # [EXACT] H.H = 16 I, H symmetric, H[c][e] = (-1)^{c.e}
    for c in range(16):
        for j in range(16):
            assert sum(tm.H16[c][e] * tm.H16[e][j] for e in range(16)) == (16 if c == j else 0)
    assert all(tm.H16[c][e] == tm.H16[e][c] for c in range(16) for e in range(16))
    assert all(tm.H16[c][e] == (-1) ** tm.popc(c & e) for c in range(16) for e in range(16))
    # counts: 136 even, 120 odd characteristics
    assert len(tm.EVEN_CHARS) == 136 and len(tm.ODD_CHARS) == 120
    return True


# ===================================================================== step
def t_dup0_eq_hadamard():
    # [EXACT] (DUP) at betap=0 == level-2 Hadamard relation b^2 = (1/16) H (Ha)^2
    # (the demanded algebraic identity between the two implementations, random a)
    for q in (3, 11, 19, 43):
        F = fld.Fq2Field(q)
        rng = random.Random(7000 + q)
        for _ in range(6):
            a = [F.rand(rng) for _ in range(16)]
            D = st.dup_col0(a)
            b2 = st.hadamard_b2(a, F.inv16)
            assert D == b2, "(DUP)@0 != Hadamard b^2 (q=%d)" % q
            # and the full (DUP) column-0 agreement via dup_Vp2
            Vp2 = st.dup_Vp2(a)
            assert [Vp2[al][0] for al in range(16)] == D
            # shape / determinism
            assert st.dup_Vp2(a) == Vp2
    return True


def t_m_phase_vacuous():
    # [EXACT] on odd-vanishing states, phase and no-phase (M) agree identically
    for q in (11, 19):
        F = fld.Fq2Field(q)
        rng = random.Random(8000 + q)
        for _ in range(4):
            V16 = _rand_V16(F, rng, odd_zero=True)
            assert st.M_block(V16, phase=False) == st.M_block(V16, phase=True)
    return True


def t_resolve_anchors():
    # [EXACT] code paths: construction, sign structure, rejection of bad anchors
    F = fld.Fq2Field(11)
    rng = random.Random(9000)
    for _ in range(4):
        Vp16 = _rand_V16(F, rng, odd_zero=True)
        b = [Vp16[al][0] for al in range(16)]
        assert all(b[al] != F.zero for al in range(16))
        Vp2 = [[Vp16[al][be] * Vp16[al][be] for be in range(16)] for al in range(16)]
        Mval = [[F.rand(rng) for be in range(16)] for al in range(16)]
        for al in range(16):
            Mval[al][0] = b[al] * b[al]          # consistency at betap = 0
        Vp = st.resolve_anchors(Vp2, Mval, b)
        assert all(Vp[al][0] == b[al] for al in range(16))
        assert all(Vp[al][be] == Mval[al][be] / b[al]
                   for al in range(16) for be in range(16) if tm.parity(al, be) == 0)
        assert all(Vp[al][be] == F.zero
                   for al in range(16) for be in range(16) if tm.parity(al, be) == 1)
        # determinism + flipped anchor sign flips exactly that block row
        assert st.resolve_anchors(Vp2, Mval, b) == Vp
        b2 = list(b); b2[5] = -b2[5]
        Vp2_ = st.resolve_anchors(Vp2, Mval, b2)
        for al in range(16):
            for be in range(16):
                expect = Vp[al][be] if al != 5 else -Vp[al][be]
                assert Vp2_[al][be] == expect
        # bad anchors rejected
        b3 = list(b); b3[3] = b3[3] + b3[3]
        try:
            st.resolve_anchors(Vp2, Mval, b3)
            raise AssertionError("bad anchor accepted")
        except ValueError:
            pass
    return True


def t_step_pipeline():
    # [EXACT] full pipeline code path + determinism.  Domain state built with a
    # CONSTANT first-kind column a = t(1,..,1): then D[al] = 16 t^2 = (4t)^2 is a
    # square for every al, so anchors exist and step_standard runs end to end.
    for q in (11, 19):
        F = fld.Fq2Field(q)
        rng = random.Random(9500 + q)
        inv16 = F.inv16
        t = F.rand(rng)
        while t == F.zero:
            t = F.rand(rng)
        V16 = _rand_V16(F, rng)
        for al in range(16):
            V16[al][0] = t
        Q = tm.Q_from_V16(V16)
        anchors = [F.from_int(4 % q) * t for _ in range(16)]
        res1 = st.step_standard(Q, anchors, inv16)
        res2 = st.step_standard(Q, anchors, inv16)
        assert res1 == res2                                        # determinism
        assert len(res1["Qp"]) == 256
        # D[al] = (4t)^2, Vp2 supported on the bpr=0 column only (16 t^2 [bpr=0])
        assert all(res1["D"][al] == (F.from_int(4 % q) * t) ** 2 for al in range(16))
        for al in range(16):
            for be in range(16):
                expect = (F.from_int(16 % q) * t * t) if be == 0 else F.zero
                assert res1["Vp2"][al][be] == expect
        # anchors column reproduced: M[al][0] = 16 t^2, V'[al][0] = M/b = 4t
        assert all(res1["Vp16"][al][0] == anchors[al] for al in range(16))
        # Q' is the D2 lift of V'16 (odd support zero)
        assert res1["Qp"] == tm.Q_from_V16(res1["Vp16"])
        assert all(res1["Vp16"][al][be] == F.zero
                   for al in range(16) for be in range(16) if tm.parity(al, be))
        # mixed anchor signs also run, flipping block rows
        anchors_m = list(anchors)
        anchors_m[2] = -anchors_m[2]
        res_m = st.step_standard(Q, anchors_m, inv16)
        for al in range(16):
            for be in range(16):
                expect = res1["Vp16"][al][be] if al != 2 else -res1["Vp16"][al][be]
                assert res_m["Vp16"][al][be] == expect
    return True


# ===================================================================== schottky
def t_cosets_structure():
    # [EXACT] the transcribed CKS data: 24 distinct even chars, 3 disjoint cosets
    # of 8, azygetic triple
    assert len(set(sch.ALL24)) == 24
    assert all(sch.char_parity(c) == 0 for c in sch.ALL24)
    assert [len(cs) for cs in sch.COSETS] == [8, 8, 8]
    s = set()
    for cs in sch.COSETS:
        assert not (s & set(cs))
        s |= set(cs)
    m123 = sch.char_add(sch.char_add(sch.m[0], sch.m[1]), sch.m[2])
    assert sch.e_sign(sch.m[0]) * sch.e_sign(sch.m[1]) * sch.e_sign(sch.m[2]) * sch.e_sign(m123) == -1
    # every coset characteristic is an EVEN (al, be) pair present in the state grid
    for c in sch.ALL24:
        assert c in set(tm.EVEN_CHARS)
    return True


def t_J_identity_alternate():
    # [EXACT] polynomial identity: J = 2(pi1^2+pi2^2+pi3^2) - (pi1+pi2+pi3)^2
    for q in (11, 19):
        F = fld.Fq2Field(q)
        rng = random.Random(10000 + q)
        for _ in range(5):
            V16 = _rand_V16(F, rng)
            J, p1, p2, p3 = sch.J_of(V16)
            alt = (p1 * p1 + p2 * p2 + p3 * p3) * F.from_int(2) - (p1 + p2 + p3) * (p1 + p2 + p3)
            assert J == alt
    return True


def t_J_zero_patterns():
    # [EXACT] code-path zeros: pi1 = 0, pi2 = pi3 (the (1,1,2)-decomposable pattern)
    # gives J = 0 identically; all-cosets-zero gives J = 0
    for q in (11, 19):
        F = fld.Fq2Field(q)
        rng = random.Random(11000 + q)
        c = F.rand(rng)
        V16 = _rand_V16(F, rng)
        for c24 in sch.ALL24:
            V16[c24[0]][c24[1]] = F.zero if c24 in sch.COSETS[0] else c
        J, p1, p2, p3 = sch.J_of(V16)
        assert p1 == F.zero and p2 == p3 and J == F.zero
        V16b = _rand_V16(F, rng)
        for c24 in sch.ALL24:
            V16b[c24[0]][c24[1]] = F.zero
        Jb, _, _, _ = sch.J_of(V16b)
        assert Jb == F.zero
        # random generic state: J is a well-defined field element (code path)
        Jc, _, _, _ = sch.J_of(_rand_V16(F, rng))
        assert isinstance(Jc, fld.Fq2)
    return True


def t_mumford_poor_report():
    # [EXACT] vanishing report counts and exact identification
    F = fld.Fq2Field(11)
    rng = random.Random(12000)
    V16 = _rand_V16(F, rng)
    n_even, n_van, van = sch.mumford_poor_report(V16)
    assert n_even == 136 and n_van == 0
    forced = [(1, 2), (5, 5), (15, 15)]
    for (al, be) in forced:
        assert tm.parity(al, be) == 0
        V16[al][be] = F.zero
    n_even, n_van, van = sch.mumford_poor_report(V16)
    assert n_van == 3 and set(van) == set(forced)
    return True


# ===================================================================== riemann
def t_instances_wellformed():
    # [EXACT] i+j+k+l = 2m, i' = m-i etc. (recovered as i+i' = j+j' = k+k' = l+l' = m)
    inst = ri.default_instances()
    assert len(inst) >= 60 and len(ri.random_instances(5, 50)) == 50
    assert ri.default_instances() == inst                    # deterministic
    for (i, j, k, l, ip, jp, kp, lp, chi) in inst:
        ms = set()
        for a, ap in ((i, ip), (j, jp), (k, kp), (l, lp)):
            m = ri.add4(a, ap)                                # a + (m - a) = m mod 4
            ms.add(m)
        assert len(ms) == 1
        m = ms.pop()
        assert ri.add4(ri.add4(ri.add4(i, j), k), l) == ri.add4(m, m)   # = 2m
        assert 0 <= chi < 16
    return True


def t_riemann_exact_families():
    # [EXACT] constant states and mod-2-character states satisfy ALL instances
    # identically (pure algebra; includes the non-trivial chi code paths)
    for q in (11, 19):
        F = fld.Fq2Field(q)
        rng = random.Random(13000 + q)
        inst = ri.default_instances()
        for c in (F.one, -F.one, F.rand(rng), F.zero):
            Q = [c] * 256
            s = ri.checker(Q, inst)
            assert s["n_violations"] == 0, (q, c, s["violations"][:1])
        for u in range(16):
            for c in (F.one, F.rand(rng)):
                Q = [c if not tm.dot_parity(u, tm.bpr_of(k4)) else -c for k4 in range(256)]
                s = ri.checker(Q, inst)
                assert s["n_violations"] == 0, (q, u, s["violations"][:1])
    return True


def t_riemann_corruption():
    # [EXACT] the checker is discriminative: corrupting one index that enters only
    # the LHS of a non-degenerate instance changes that LHS by a nonzero amount,
    # so the instance MUST be flagged (guaranteed, not probabilistic)
    F = fld.Fq2Field(11)
    rng = random.Random(14000)
    inst = ri.default_instances()
    flagged = 0
    for trial in range(5):
        c = F.rand(rng)
        while c == F.zero:
            c = F.rand(rng)
        Q = [c] * 256
        assert ri.checker(Q, inst)["n_violations"] == 0
        done = False
        for ins in inst:
            deg, lhs, rhs = ri.check_instance(Q, ins)
            if deg:
                continue                       # lhs == 0: skip, as in impl_m3
            i, j, k, l, ip, jp, kp, lp, chi = ins
            lhs_idx, rhs_idx = set(), set()
            for u in range(16):
                t = tm.code2(u)
                for a4, b4 in ((i, ip), (j, jp), (k, kp), (l, lp)):
                    lhs_idx.add(ri.add4(a4, t))
                    rhs_idx.add(ri.add4(b4, t))
            for k4 in sorted(lhs_idx - rhs_idx):
                Qc = list(Q)
                Qc[k4] = Qc[k4] + c
                s = ri.checker(Qc, inst)
                if s["n_violations"] > 0 and s["max_rel_deviation"] == 1.0:
                    e = next((en for (_, en) in s["violations"] if en is not None), None)
                    assert e is not None and e != F.zero
                    flagged += 1
                    done = True
                    break
            if done:
                break
        assert done, "no corruption detected in trial %d" % trial
    assert flagged == 5
    return True


def t_S_symmetry():
    # [EXACT] S(i,j,chi) = S(j,i,chi) (symmetric in the pair), on random Q
    F = fld.Fq2Field(11)
    rng = random.Random(15000)
    Q = [F.rand(rng) for _ in range(256)]
    inst = ri.random_instances(7, 20)
    for (i, j, k, l, ip, jp, kp, lp, chi) in inst:
        assert ri.S_chi(Q, i, j, chi) == ri.S_chi(Q, j, i, chi)
        assert ri.S_chi(Q, ip, jp, chi) == ri.S_chi(Q, jp, ip, chi)
    return True


# ===================================================================== thomae
_PUBLISHED_VANISHING = [  # dictionary_g4.py output, printed LSB-first -> converted to ints
    ("1010", "1110"), ("1011", "1110"), ("1001", "1101"), ("1011", "1101"),
    ("1001", "1011"), ("1101", "1011"), ("0101", "0111"), ("1101", "0111"),
    ("1010", "1111"), ("0101", "1111")]
_PUBLISHED_VANISHING_INT = [(int(a[::-1], 2), int(b[::-1], 2)) for (a, b) in _PUBLISHED_VANISHING]


def t_dictionary_combinatorics():
    # [EXACT] the transcribed dictionary: U, property (5), census, vanishing list,
    # first-kind T sets
    assert th.U == frozenset([1, 3, 5, 7, th.INF])
    cnt = th.property5_check()
    assert cnt == 256, cnt       # all 256 even-subset classes of {1..9}
    assert len(th.VANISHING_EVEN) == 10 and len(th.NONVANISHING_EVEN) == 126
    assert set(th.VANISHING_EVEN) == set(_PUBLISHED_VANISHING_INT), \
        sorted(th.VANISHING_EVEN)
    for eps in range(16):
        m = th.un_xy(eps, 0)
        T, van = th.PARTITIONS[m]
        assert not van and (T - {th.INF}) == th.first_kind_T(eps)
        x, y = th.xy(m)
        assert x == eps and y == 0
    # coord is a bijection even-subsets-of-{1..9} <-> 256 codes; parity matches
    assert len(th.COORD) == 256
    for S, m in th.COORD.items():
        assert len(S) % 2 == 0 and th.elt(m) == S
    return True


def t_thomae_W_vs_level2():
    # [EXACT] W(eps) * D(eps) = (-1)^{inv} * Delta_total for the 16 first-kind eps
    # (ties the Guardia form to the impl_m3 level-2 Thomae form), random branch points
    for q in (11, 19, 43):
        F = fld.Fq2Field(q)
        rng = random.Random(16000 + q)
        vals = rng.sample(range(q), 9)
        branch = [F.from_int(v) for v in vals]
        tab = th.thomae_table(branch)
        dlt = th.delta_total(branch)
        for eps in range(16):
            T4 = th.first_kind_T(eps)
            e_char = (eps, 0)
            W = tab["by_char"][e_char]["W"]
            assert W is not None and not tab["by_char"][e_char]["vanishing"]
            D = th.D_cross(branch, T4)
            sgn = th.inversion_sign(T4)
            assert W * D == (dlt if sgn == 1 else -dlt), (q, eps)
    return True


def t_thomae_table():
    # [EXACT] table structure: 126 nonzero (W != 0), 10 vanishing even, all 120 odd
    # flagged, partition<->characteristic bijection, distinctness enforced
    for q in (11, 19):
        F = fld.Fq2Field(q)
        rng = random.Random(17000 + q)
        vals = rng.sample(range(q), 9)
        branch = [F.from_int(v) for v in vals]
        tab = th.thomae_table(branch)
        assert tab["n_nonzero"] == 126 and tab["n_vanishing_even"] == 10
        assert len(tab["by_partition"]) == 126
        nonzero_chars = set()
        for (al, be), rec in tab["by_char"].items():
            if tm.parity(al, be) == 1:
                assert rec["vanishing"] and rec["W"] is None
            elif (al, be) in set(th.VANISHING_EVEN):
                assert rec["vanishing"] and rec["W"] is None
            else:
                assert not rec["vanishing"] and rec["W"] is not None and rec["W"] != F.zero
                assert len(rec["T"]) == 5 and th.INF in rec["T"]
                nonzero_chars.add((al, be))
                assert tab["by_partition"][rec["T"]] == (al, be)
        assert len(nonzero_chars) == 126
        # determinism
        assert th.thomae_table(branch) == tab
    # non-distinct branch points rejected
    F = fld.Fq2Field(11)
    try:
        th.thomae_table([F.from_int(v) for v in (0, 1, 2, 3, 4, 5, 6, 7, 7)])
        raise AssertionError("accepted non-distinct branch points")
    except ValueError:
        pass
    return True


# ===================================================================== structure
_PUBLISHED_HISTOGRAM = {0: 1, 1: 1, 2: 10, 3: 56, 4: 182, 5: 426, 6: 642,
                        7: 630, 8: 318, 9: 28, 10: 1}


def t_bfs_coverage():
    # [EXACT] 2295 Lagrangians; the 14 generators reach ALL of them; histogram and
    # K1 word match the validated impl_m4 run
    lags = sr.all_lagrangians()
    assert len(lags) == 2295, len(lags)
    bfs = sr.StructureBFS.get()
    assert bfs.coverage() == 2295
    assert set(bfs.word) == lags
    assert bfs.maxlen == 10, bfs.maxlen
    assert bfs.histogram == _PUBLISHED_HISTOGRAM, bfs.histogram
    assert bfs.kernel_word(sr.L1) == (0,)          # K1 by S alone
    assert sr.L0 in bfs.word and bfs.kernel_word(sr.L0) == ()
    # every kernel: maximal isotropic, 16 elements, contains 0
    for L in lags:
        assert len(L) == 16 and 0 in L
        for p in L:
            for qq2 in L:
                assert sr._omega(p, qq2) == 0
    return True


def t_gen_remaps():
    # [EXACT] each generator: bijection of the 256 canonical characteristics,
    # parity preserved
    for g in sr.GEN:
        assert sr.gen_remap_is_bijection(g), g.name
    # kappa exponents live in Z/8
    for g in sr.GEN:
        for al in range(16):
            for be in range(16):
                (_, _), e = g.rule(al, be)
                assert 0 <= e < 8
    return True


def t_S_first_kind():
    # [EXACT] kappa(S, (delta;0)) = 1 and S maps (delta;0) -> (0;delta) for all 16
    # delta -- the T3 anchor of impl_m4 (a'_delta = kappa * c_delta with kappa = 1)
    for d in range(16):
        (ta, tb), e = sr.rule_S(d, 0)
        assert (ta, tb) == (0, d) and e == 0, (d, (ta, tb), e)
    return True


def t_gamma24_reconciliation():
    # [EXACT] Dartois Thm 12 / Remark 18 vs the classical T_B rule (impl_m4/t2_bfs
    # part (a), validated to 1.1e-15 over C): for beta in the Gamma(2,4) part the
    # T_B action on the first-kind block is DIAGONAL:
    #     theta[d/2;0](0|tau+beta) = zeta8^{-<d|beta d>} theta[d/2;0](0|tau)
    def quad(d, B):
        i = [(d >> k) & 1 for k in range(4)]
        return (i[0] * (B[0][0] * i[0] + B[0][1] * i[1] + B[0][2] * i[2] + B[0][3] * i[3])
                + i[1] * (B[1][0] * i[0] + B[1][1] * i[1] + B[1][2] * i[2] + B[1][3] * i[3])
                + i[2] * (B[2][0] * i[0] + B[2][1] * i[1] + B[2][2] * i[2] + B[2][3] * i[3])
                + i[3] * (B[3][0] * i[0] + B[3][1] * i[1] + B[3][2] * i[2] + B[3][3] * i[3]))
    E = lambda i, j: tuple(tuple(1 if (a == i and b == j) else 0 for b in range(4))
                           for a in range(4))
    cases = [
        ("beta = 2(E12+E21)", tuple(tuple(2 * E(0, 1)[a][b] + 2 * E(1, 0)[a][b]
                                           for b in range(4)) for a in range(4))),
        ("beta = 4 E11", tuple(tuple(4 * E(0, 0)[a][b] for b in range(4)) for a in range(4))),
        ("beta = 2(E13+E31)+4E22", tuple(tuple(2 * E(0, 2)[a][b] + 2 * E(2, 0)[a][b]
                                               + 4 * E(1, 1)[a][b]
                                               for b in range(4)) for a in range(4))),
    ]
    for label, B in cases:
        rule = sr.make_rule_TB(B)
        for d in range(16):
            (ta, tb), e = rule(d, 0)
            assert (ta, tb) == (d, 0), (label, d, (ta, tb))       # diagonal
            assert e == (-quad(d, B)) % 8, (label, d, e, (-quad(d, B)) % 8)
    return True


def t_inverse_pairs():
    # [EXACT] F_{T_B} o F_{T_-B} = id and F_{D_L} o F_{D_{L^-1}} = id on ALL states;
    # F_S o F_S = id on the EVEN support.  On the 120 odd characteristics
    # kappa(S,.) is EMPIRICALLY UNDETERMINED (odd constants vanish identically, so
    # impl_m4's table validation covers only the 136 even ones) and our closed form
    # extends it so that F_S^2 = -1 there -- documented convention, irrelevant on
    # genuine states (odd entries are 0) and never leaking into even entries
    # (all remaps preserve parity).
    F = fld.Fq2Field(11)
    rng = random.Random(18000)
    V16 = _rand_V16(F, rng)
    Bs = [sr._Tdiag(0), sr._Tsym(0, 1), sr._Tsym(2, 3),
          tuple(tuple(2 * (1 if (a == 0 and b == 1) or (a == 1 and b == 0) else 0)
                      for b in range(4)) for a in range(4))]
    for B in Bs:
        V2 = sr.apply_op_state(sr.apply_op_state(V16, ("T", B), F),
                               sr.invert_op(("T", B)), F)
        assert V2 == V16, B
    for L in (sr._L_shear, sr._L_swap):
        V2 = sr.apply_op_state(sr.apply_op_state(V16, ("D", L), F),
                               sr.invert_op(("D", L)), F)
        assert V2 == V16
    # inverses of all T/D generator ops are exact on arbitrary states
    for g in sr.GEN:
        if g.op[0] in ("T", "D"):
            V2 = sr.apply_op_state(sr.apply_op_state(V16, g.op, F), sr.invert_op(g.op), F)
            assert V2 == V16, g.name
    # F_S o F_S: +1 on even support, -1 on odd support (the documented convention)
    V2 = sr.apply_op_state(sr.apply_op_state(V16, ("S", None), F), ("S", None), F)
    for al in range(16):
        for be in range(16):
            if tm.parity(al, be) == 0:
                assert V2[al][be] == V16[al][be]
            else:
                assert V2[al][be] == -V16[al][be]
    # hence exactly the identity on odd-vanishing (genuine-like) states
    V16o = _rand_V16(F, rng, odd_zero=True)
    V2o = sr.apply_op_state(sr.apply_op_state(V16o, ("S", None), F), ("S", None), F)
    assert V2o == V16o
    return True


def t_word_composition():
    # [EXACT] sequential state application == composed closed-form rule; word then
    # inverted word = identity; on random BFS words (arbitrary kernels), over
    # odd-vanishing (genuine-like) states so the undetermined odd-support kappa(S)
    # convention never enters
    F = fld.Fq2Field(11)
    rng = random.Random(19000)
    bfs = sr.StructureBFS.get()
    lags = sorted(bfs.word, key=repr)
    picked = [lags[i] for i in (0, 1, 2, 3, len(lags) // 2, len(lags) - 1)]
    for L in picked:
        word = bfs.kernel_word(L)
        ops = [sr.GEN[g].op for g in word]
        assert len(word) >= 1
        V16 = _rand_V16(F, rng, odd_zero=True)
        Vseq = sr.apply_state_word(V16, ops, F)
        Vcomp = sr.apply_composed_state(V16, ops, F)
        assert Vseq == Vcomp                                     # homomorphism exact
        # undo: word then inverted word = identity state
        Vback = sr.apply_state_word(Vseq, sr.invert_word(word), F)
        assert Vback == V16
        # parity of entries preserved throughout (odd stay zero)
        assert all(Vseq[al][be] == F.zero
                   for al in range(16) for be in range(16) if tm.parity(al, be))
    # the word of every kernel maps L0's standardization correctly: gamma.L0 = L
    for L in (picked[1], picked[3]):
        word = bfs.kernel_word(L)
        Lc = sr.L0
        for g in word:
            Lc = sr.act_lag(sr.GEN[g].M2, Lc)
        assert Lc == L
    return True


# ===================================================================== [C] semantic cross-checks
def _complex_theta_helpers():
    import numpy as np
    import itertools

    def sample_tau(seed):
        r = np.random.default_rng(seed)
        A = r.uniform(-0.35, 0.35, (4, 4))
        X = (A + A.T) / 2
        return X + 1j * np.diag(r.uniform(2.0, 3.2, 4))

    def theta22(tau, N=8):
        grid = np.array(list(itertools.product(range(-N, N + 1), repeat=4)), float)
        Qg = np.einsum('ni,ij,nj->n', grid, tau, grid)
        out = np.zeros((16, 16), complex)
        for al in range(16):
            a = np.array([(al >> i) & 1 for i in range(4)], float) / 2
            w = tau @ a
            c0 = a @ w
            e = np.exp(1j * np.pi * (Qg + 2.0 * (grid @ w) + c0))
            for be in range(16):
                b = np.array([(be >> i) & 1 for i in range(4)], float) / 2
                out[al][be] = np.sum(e * np.exp(2j * np.pi * (grid @ b))) * np.exp(2j * np.pi * (a @ b))
        return out

    def lvl4_null(tau, N=12):
        t4 = tau / 4
        grid = np.array(list(itertools.product(range(-N, N + 1), repeat=4)), float)
        Qg = np.einsum('ni,ij,nj->n', grid, t4, grid)
        e = np.exp(1j * np.pi * Qg)
        out = np.empty(4 ** 4, complex)
        for k4 in range(256):
            c = np.array([(k4 >> (2 * i)) & 3 for i in range(4)], float) / 4
            out[k4] = np.sum(e * np.exp(2j * np.pi * (grid @ c)))
        return out

    return sample_tau, theta22, lvl4_null


def _dev(x, y):
    import numpy as np
    x = np.asarray(x, complex).ravel()
    y = np.asarray(y, complex).ravel()
    big = np.abs(y) > 1e-8 * np.max(np.abs(y))
    return np.max(np.abs(x[big] - y[big])) / np.max(np.abs(y))


def t_complex_D1_D2():
    # [C] transcription of (D1)/(D2) validated against direct theta series
    try:
        import numpy  # noqa
    except ImportError:
        print("     (numpy unavailable -- skipped)")
        return True
    sample_tau, theta22, lvl4_null = _complex_theta_helpers()
    inv16 = 1 / 16
    worst = 0.0
    for seed in (71, 72):
        tau = sample_tau(seed)
        Q_dir = lvl4_null(tau)
        V_dir = theta22(tau)
        V16 = tm.V16_from_Q(list(Q_dir), inv16)
        worst = max(worst, _dev([[V16[al][be] for be in range(16)] for al in range(16)], V_dir))
        Q_back = tm.Q_from_V16([[complex(V_dir[al][be]) for be in range(16)] for al in range(16)])
        worst = max(worst, _dev(Q_back, Q_dir))
    assert worst < 1e-12, worst
    return True


def t_complex_DUP_M():
    # [C] transcription of (DUP)/(M) validated against direct codomain series at tau/2
    try:
        import numpy  # noqa
    except ImportError:
        print("     (numpy unavailable -- skipped)")
        return True
    sample_tau, theta22, lvl4_null = _complex_theta_helpers()
    inv16 = 1 / 16
    worst = 0.0
    for seed in (81, 82):
        tau = sample_tau(seed)
        V_dir = theta22(tau)
        Vp_dir = theta22(tau / 2)
        a = [complex(V_dir[al][0]) for al in range(16)]
        Vp2 = st.dup_Vp2(a)
        worst = max(worst, _dev([[Vp2[al][be] for be in range(16)] for al in range(16)],
                                [[Vp_dir[al][be] ** 2 for be in range(16)] for al in range(16)]))
        M = st.M_block([[complex(V_dir[al][be]) for be in range(16)] for al in range(16)])
        prod = [[Vp_dir[al][0] * Vp_dir[al][be] for be in range(16)] for al in range(16)]
        worst = max(worst, _dev([[M[al][be] for be in range(16)] for al in range(16)], prod))
    assert worst < 1e-12, worst
    return True


def t_complex_full_step():
    # [C] the full standard step Q -> V -> (DUP,M) -> anchors -> V' -> Q' against the
    # direct codomain level-4 null at tau/8 (impl_m5/t2_compose, <= 4.5e-15 there)
    try:
        import numpy  # noqa
    except ImportError:
        print("     (numpy unavailable -- skipped)")
        return True
    sample_tau, theta22, lvl4_null = _complex_theta_helpers()
    inv16 = 1 / 16
    worst = 0.0
    for seed in (91, 92, 93):
        tau = sample_tau(seed)
        Q = list(lvl4_null(tau, N=11))
        Vp_dir = theta22(tau / 2)
        anchors = [complex(Vp_dir[al][0]) for al in range(16)]     # the true anchor values
        res = st.step_standard(Q, anchors, inv16, check_anchors=False)  # floats: no exact check
        Qp_dir = lvl4_null(tau / 2, N=13)
        worst = max(worst, _dev(res["Qp"], Qp_dir))
        worst = max(worst, _dev([[res["Vp16"][al][be] for be in range(16)] for al in range(16)],
                                Vp_dir))
    assert worst < 1e-11, worst
    return True


# ===================================================================== runner
TESTS = [
    ("field.axioms", t_field_axioms),
    ("field.sqrt_roundtrip", t_sqrt_roundtrip),
    ("field.fourth_roots", t_fourth_roots),
    ("field.q_all_base_field_fourth_powers", t_q11_base_field_fourth_powers),
    ("field.zeta8_canonical", t_zeta8_canonical),
    ("theta_maps.d1d2_roundtrip [EXACT]", t_d1_d2_roundtrip),
    ("theta_maps.d1_lift_consistency [EXACT]", t_d1_lift_consistency),
    ("theta_maps.control_nonconsistent [EXACT]", t_control_nonconsistent),
    ("theta_maps.hadamard16 [EXACT]", t_hadamard16),
    ("step.dup0_eq_hadamard_b2 [EXACT]", t_dup0_eq_hadamard),
    ("step.m_phase_vacuous [EXACT]", t_m_phase_vacuous),
    ("step.resolve_anchors [EXACT]", t_resolve_anchors),
    ("step.pipeline_determinism [EXACT]", t_step_pipeline),
    ("schottky.cosets_structure [EXACT]", t_cosets_structure),
    ("schottky.J_alternate_identity [EXACT]", t_J_identity_alternate),
    ("schottky.J_zero_patterns [EXACT]", t_J_zero_patterns),
    ("schottky.mumford_poor_report [EXACT]", t_mumford_poor_report),
    ("riemann.instances_wellformed [EXACT]", t_instances_wellformed),
    ("riemann.exact_families_pass [EXACT]", t_riemann_exact_families),
    ("riemann.corruption_flagged [EXACT]", t_riemann_corruption),
    ("riemann.S_symmetry [EXACT]", t_S_symmetry),
    ("thomae.dictionary_combinatorics [EXACT]", t_dictionary_combinatorics),
    ("thomae.W_vs_level2_D [EXACT]", t_thomae_W_vs_level2),
    ("thomae.table_structure [EXACT]", t_thomae_table),
    ("structure.bfs_coverage_2295 [EXACT]", t_bfs_coverage),
    ("structure.gen_remaps [EXACT]", t_gen_remaps),
    ("structure.S_first_kind_kappa1 [EXACT]", t_S_first_kind),
    ("structure.gamma24_reconciliation [EXACT]", t_gamma24_reconciliation),
    ("structure.inverse_pairs [EXACT]", t_inverse_pairs),
    ("structure.word_composition [EXACT]", t_word_composition),
    ("[C] theta_maps.D1_D2_vs_series", t_complex_D1_D2),
    ("[C] step.DUP_M_vs_series", t_complex_DUP_M),
    ("[C] step.full_composition_vs_series", t_complex_full_step),
]


def main():
    npass = nfail = 0
    for name, fn in TESTS:
        try:
            fn()
            print("PASS  %s" % name)
            npass += 1
        except Exception:
            print("FAIL  %s" % name)
            traceback.print_exc()
            nfail += 1
    print("\n%d passed, %d failed, %d total" % (npass, nfail, len(TESTS)))
    return 0 if nfail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
