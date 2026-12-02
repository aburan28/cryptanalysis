"""Port of magma_src/signs.m (Hanselman-Pieper-Schiavone).

Uses Riemann's theta relations to correct the signs of the genus-3 theta
constants that were lost when taking square roots in Farkas' lemma.

All indices are 0-based in this file (Magma uses 1-based).
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gf2
from g4theta import even_chars, TCharToIndex


def Jmat(n, upper_only=False):
    Z = gf2.zeros(n, n)
    I = gf2.identity(n)
    if upper_only:
        return gf2.block_matrix([[Z, I], [Z, Z]])
    return gf2.block_matrix([[Z, I], [I, Z]])


def chartoInt(cha):
    """Magma chartoInt (g=3); identical to TCharToIndex for g=3."""
    return TCharToIndex(cha, 3)


def _pos1(v):
    for i, x in enumerate(v):
        if x == 1:
            return i + 1
    return 0


def _bil(a, b, M):
    return sum(a[i] * M[i][j] * b[j] for i in range(len(a)) for j in range(len(a)))


def preloop():
    Jm = Jmat(3)
    J1 = Jmat(3, upper_only=True)
    # Magma's EvenThetaCharacteristics(3) appears to be ordered lexicographically
    # by (a1,a2,a3,b1,b2,b3); this is what makes the relation combinatorics of
    # preloop/correct_signs consistent (see STATUS.md).
    chars = sorted(even_chars(3), key=lambda c: tuple(list(c[0]) + list(c[1])))
    nch = len(chars)              # 36
    W = [[(k >> (5 - i)) & 1 for i in range(6)] for k in range(64)]

    # 22 x 36 matrix A of quadratic relations
    A = [[1] * nch]
    for k in range(21):
        T = [[0] * 6 for _ in range(6)]
        idx = 0
        for i in range(6):
            for j in range(i, 6):
                T[i][j] = 1 if idx == k else 0
                idx += 1
        row = []
        for cha in chars:
            ve = list(cha[0]) + list(cha[1])
            row.append(sum(ve[i] * T[i][j] * ve[j] for i in range(6) for j in range(6)) % 2)
        A.append(row)
    Ech, _ = gf2.echelon_with_transform(A)
    pivots = []
    for j in range(21):
        idxs = [i for i in range(nch) if Ech[j][i] == 1]
        if not idxs:
            raise ValueError("signs.preloop: zero row in echelon form")
        pivots.append(idxs[0])          # 0-based
    pivotscompl = [i for i in range(nch) if i not in pivots]
    Tchars = [[list(chars[i][0]) + list(chars[i][1])] for i in pivots]
    Tcompl = [list(chars[i][0]) + list(chars[i][1]) for i in pivotscompl]
    Tset = [t[0] for t in Tchars]

    bs = []
    for b1 in W:
        for b2 in W:
            if sum(b1) == 0 or sum(b2) == 0:
                continue
            if _bil(b1, b2, Jm) % 2 != 0:
                continue
            p1, p2 = _pos1(b1), _pos1(b2)
            if not (p1 < p2):
                continue
            if b1[p2 - 1] != 0:
                continue
            if _bil(b1, b1, J1) != _bil(b2, b2, J1):
                continue
            bs.append([b1, b2])
    N = len(bs)

    cs = []
    for (b1, b2) in bs:
        q1 = _bil(b1, b1, J1)
        q2 = _bil(b2, b2, J1)
        lst = []
        for cha in chars:
            ve = list(cha[0]) + list(cha[1])
            if _bil(b1, ve, Jm) == q1 and _bil(b2, ve, Jm) == q2:
                lst.append(ve)
        cs.append(lst)

    rep = []
    for i in range(N):
        p1, p2 = _pos1(bs[i][0]), _pos1(bs[i][1])
        rep.append([v for v in cs[i] if v[p1 - 1] == 0 and v[p2 - 1] == 0])

    cosets = []
    for i in range(N):
        row = []
        for j in range(3):
            base = rep[i][j]
            row.append([base,
                        [(base[k] + bs[i][0][k]) % 2 for k in range(6)],
                        [(base[k] + bs[i][1][k]) % 2 for k in range(6)],
                        [(base[k] + bs[i][0][k] + bs[i][1][k]) % 2 for k in range(6)]])
        cosets.append(row)

    def all_in_T(lst):
        return all(c in Tset for c in lst)

    S1 = [i for i in range(N) if all_in_T(cosets[i][0])]
    S2 = [i for i in range(N) if all_in_T(cosets[i][1])]
    S3 = [i for i in range(N) if all_in_T(cosets[i][2])]

    def ind_row(lst):
        return [1 if any(c == tc for c in lst) else 0 for tc in Tcompl]

    A1 = [[ind_row(cosets[i][1]), ind_row(cosets[i][2])] for i in S1]
    A2 = [[ind_row(cosets[i][0]), ind_row(cosets[i][2])] for i in S2]
    A3 = [[ind_row(cosets[i][0]), ind_row(cosets[i][1])] for i in S3]
    Ai = A1 + A2 + A3
    Si = S1 + S2 + S3

    As = [row[:] for row in A1[0]]
    i = 1
    lst = [Si[0]]
    listcoind = [1]
    while gf2.rank(As) < 15:
        VJ = As + [row[:] for row in Ai[i]]
        if gf2.rank(VJ) > gf2.rank(As):
            As = VJ
            lst.append(Si[i])
            if i < len(S1):
                listcoind.append(1)
            elif i < len(S1) + len(S2):
                listcoind.append(2)
            else:
                listcoind.append(3)
        i += 1
    usedbs = [bs[i] for i in lst]
    usedrep = [rep[i] for i in lst]
    return As, usedbs, usedrep, listcoind, Tcompl, bs, rep


def correct_signs(thetas):
    """thetas: list of length 64 (genus 3), 0-based Magma indexing."""
    X, bs, rep, coind, Tcompl, _, _ = preloop()
    N = len(bs)
    J1 = Jmat(3, upper_only=True)

    # cosets in Z^6 (the 4th element of the coset uses MINUS)
    cosets = []
    for i in range(N):
        row = []
        for j in range(3):
            base = list(rep[i][j])
            b1, b2 = bs[i][0], bs[i][1]
            row.append([base,
                        [base[k] - b1[k] for k in range(6)],
                        [base[k] - b2[k] for k in range(6)],
                        [base[k] - b1[k] - b2[k] for k in range(6)]])
        cosets.append(row)

    # cosets4[i][j][nu][mu] = cosets[i][j][nu] - combinations of b1,b2
    cosets4 = []
    for i in range(N):
        b1, b2 = bs[i][0], bs[i][1]
        row = []
        for j in range(3):
            lst = []
            for nu in range(4):
                v = cosets[i][j][nu]
                lst.append([v,
                            [v[k] - b1[k] for k in range(6)],
                            [v[k] - b2[k] for k in range(6)],
                            [v[k] - b1[k] - b2[k] for k in range(6)]])
            row.append(lst)
        cosets4.append(row)

    carry = [[[[[cosets4[i][j][nu][mu][k] // 2 for k in range(6)]
                for mu in range(4)] for nu in range(4)] for j in range(3)]
             for i in range(N)]

    vec = []
    for i in range(N):
        coindi = coind[i]                  # 1-based
        compl = [j for j in range(3) if j != coindi - 1]
        coeff = []
        for j in range(3):
            s = 0
            for mu in range(4):
                exp = 0
                for xi in range(4):
                    exp += sum(cosets4[i][j][xi][mu][k] * J1[k][l] * carry[i][j][xi][mu][l]
                               for k in range(6) for l in range(6))
                s += (-1) ** exp
            coeff.append(s)
        if rep[i][0] == [0, 0, 0, 0, 0, 0]:
            coeff[0] -= 8
        sigsposs = [[coeff[j]] * 4 for j in range(3)]
        sigsposs[compl[0]][1] *= -1
        sigsposs[compl[1]][2] *= -1
        sigsposs[compl[0]][3] *= -1
        sigsposs[compl[1]][3] *= -1
        charsInt = [[chartoInt([cosets[i][j][xi][0:3], cosets[i][j][xi][3:6]])
                     for xi in range(4)] for j in range(3)]
        thetarel = []
        for nu in range(4):
            s = 0
            for j in range(3):
                prod = 1
                for xi in range(4):
                    prod *= thetas[charsInt[j][xi] - 1]
                s += sigsposs[j][nu] * prod
            thetarel.append(abs(s))
        ind = min(range(4), key=lambda k: thetarel[k])
        # Magma Intseq(n, 2, 2) is least-significant-bit first
        vec.extend([ind & 1, (ind >> 1) & 1])

    sol = gf2.solve([row[:] for row in X], vec)
    if sol is None:
        raise ValueError("correct_signs: system has no solution")
    out = list(thetas)
    for j in range(len(Tcompl)):
        indi = chartoInt([Tcompl[j][0:3], Tcompl[j][3:6]])
        out[indi - 1] *= (-1) ** sol[j]
    return out
