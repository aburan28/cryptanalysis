"""Systematic sigma search, part 1: enumerate the stabiliser O^-(6,2) of the even
characteristic set inside Sp_6(2) (order 51840).

Matrices are 6-tuples of 6-bit row masks (rows of a GF(2) matrix acting on the
column vector of a characteristic a1 a2 a3 b1 b2 b3, a = bits 3..5).
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def matmul(A, B):
    out = []
    for r in A:
        acc = 0
        b = 0
        rr = r
        while rr:
            if rr & 1:
                acc ^= B[b]
            rr >>= 1
            b += 1
        out.append(acc)
    return tuple(out)


def act(M, v):
    out = 0
    for i in range(6):
        if (M[i] & v).bit_count() % 2:
            out |= 1 << i
    return out


def inverse(M, N=6):
    rows = [M[i] | (1 << (N + i)) for i in range(N)]
    for c in range(N):
        p = None
        for i in range(c, N):
            if (rows[i] >> c) & 1:
                p = i
                break
        if p is None:
            raise ValueError("singular")
        rows[c], rows[p] = rows[p], rows[c]
        for i in range(N):
            if i != c and ((rows[i] >> c) & 1):
                rows[i] ^= rows[c]
    return tuple((rows[i] >> N) & ((1 << N) - 1) for i in range(N))


def transpose3(A):
    """Transpose of a 3x3 GF(2) matrix given by rows."""
    return tuple(sum(((A[j] >> i) & 1) << j for j in range(3)) for i in range(3))


def generators():
    """Generators of the stabiliser of the even characteristics.

    Convention: the characteristic (a1,a2,a3,b1,b2,b3) is the bit vector
    with coordinate k = bit k, so a = bits 0-2, b = bits 3-5 and the parity is
    q = a.b = popcount((v & 7) & (v >> 3)) mod 2.
    """
    gens = []
    # [[A,0],[0,A^{-T}]]
    for A in [(0b011, 0b010, 0b100), (0b010, 0b001, 0b100)]:
        AiT = transpose3(inverse(A, 3))
        gens.append(tuple(A[i] for i in range(3)) + tuple(AiT[i] << 3 for i in range(3)))
    # [[I,B],[0,I]]: (a,b) -> (a, b+Ba);  [[I,0],[B,I]]: (a,b) -> (a+Bb, b)
    for b12, b13, b23 in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
        B = [b12 << 1 | b13 << 2, b12 << 0 | b23 << 2, b13 << 0 | b23 << 1]
        M1 = tuple(1 << i for i in range(3)) + \
             tuple((1 << (3 + i)) | B[i] for i in range(3))
        M2 = tuple((1 << i) | (B[i] << 3) for i in range(3)) + \
             tuple(1 << (3 + i) for i in range(3))
        gens.append(M1)
        gens.append(M2)
    # swap a <-> b
    gens.append((1 << 3, 1 << 4, 1 << 5, 1 << 0, 1 << 1, 1 << 2))
    return gens


def even_set():
    return [v for v in range(64) if bin((v & 7) & (v >> 3)).count("1") % 2 == 0]


def orbit(gens, maxsize=200000):
    identity = tuple(1 << i for i in range(6))
    seen = {identity}
    frontier = [identity]
    while frontier:
        nxt = []
        for M in frontier:
            for g in gens:
                N = matmul(g, M)
                if N not in seen:
                    seen.add(N)
                    nxt.append(N)
                    if len(seen) > maxsize:
                        return seen
        frontier = nxt
    return seen


if __name__ == "__main__":
    import time
    gens = generators()
    ev = set(even_set())
    for g in gens:
        assert all(act(g, v) in ev for v in ev)
    print("generators preserve the even set:", len(gens))
    t = time.time()
    G = orbit(gens)
    print("orbit size:", len(G), " time %.1f s" % (time.time() - t))
