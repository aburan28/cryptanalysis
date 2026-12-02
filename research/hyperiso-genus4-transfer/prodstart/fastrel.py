"""fastrel.py -- vectorised (numpy) evaluation of the C-R quartic relations over F_{q^2}.

A state is an array Q of shape (N, 256, 2) of int64 (x,y) pairs mod p, meaning x + y*i with
i^2 = -1 (the impl_fq/core field model).
"""
import sys
import numpy as np

sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_fq/core")
import theta_maps as T
import riemann as R


class RelEval:
    def __init__(self, p, instances):
        self.p = p
        self.inst = instances
        self.idx = []
        self.sgn = []
        for (i, j, k, l, ip, jp, kp, lp, chi) in instances:
            Is = []
            for (u, v) in ((i, j), (k, l), (ip, jp), (kp, lp)):
                Iu = np.array([T.add4(u, T.code2(t)) for t in range(16)], dtype=np.int64)
                Ju = np.array([T.add4(v, T.code2(t)) for t in range(16)], dtype=np.int64)
                sg = np.array([-1 if T.dot_parity(t, chi) else 1 for t in range(16)], dtype=np.int64)
                Is.append((Iu, Ju, sg))
            self.idx.append(Is)

    def Svals(self, Q, iu, ju, sg):
        p = self.p
        A = Q[:, iu, :]              # (N,16,2)
        B = Q[:, ju, :]
        x = (A[..., 0] * B[..., 0] - A[..., 1] * B[..., 1]) % p
        y = (A[..., 0] * B[..., 1] + A[..., 1] * B[..., 0]) % p
        x = (x * sg) % p
        y = (y * sg) % p
        return np.stack([x.sum(axis=1) % p, y.sum(axis=1) % p], axis=-1)   # (N,2)

    def violations(self, Q):
        """Q: (N,256,2) -> (N,) number of violated instances (degenerate lhs==0 skipped)."""
        p = self.p
        n = Q.shape[0]
        nv = np.zeros(n, dtype=np.int64)
        for Is in self.idx:
            S1 = self.Svals(Q, *Is[0])
            S2 = self.Svals(Q, *Is[1])
            S3 = self.Svals(Q, *Is[2])
            S4 = self.Svals(Q, *Is[3])
            # products
            def mul(A, B):
                x = (A[:, 0] * B[:, 0] - A[:, 1] * B[:, 1]) % p
                y = (A[:, 0] * B[:, 1] + A[:, 1] * B[:, 0]) % p
                return np.stack([x, y], axis=-1)
            lhs = mul(S1, S2)
            rhs = mul(S3, S4)
            deg = (lhs[:, 0] == 0) & (lhs[:, 1] == 0)
            bad = ((lhs[:, 0] != rhs[:, 0]) | (lhs[:, 1] != rhs[:, 1])) & (~deg)
            nv += bad
        return nv
