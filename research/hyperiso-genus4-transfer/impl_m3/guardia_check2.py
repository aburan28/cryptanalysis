# precision of the match + replication on curve 2
import numpy as np, itertools, json
def run(jsonfile):
    d = json.load(open(jsonfile))
    tau = np.array([[complex(s.replace(" ","").replace("+-","-")) for s in row] for row in d["omega"]])
    a = d["a"]
    def theta(c, N=12):
        av = np.array([(c[0]>>i)&1 for i in range(4)], dtype=float)/2.0
        bv = np.array([(c[1]>>i)&1 for i in range(4)], dtype=float)/2.0
        grid = np.array(list(itertools.product(range(-N,N+1), repeat=4)), dtype=float)
        Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
        w = tau @ av; c0 = av @ (tau @ av)
        q = Q + 2.0*(grid @ w) + c0
        return np.sum(np.exp(2j*np.pi*(grid @ bv + av @ bv)) * np.exp(1j*np.pi*q))
    even_chars = [(mp,mpp) for mp in range(16) for mpp in range(16) if bin(mp&mpp).count('1')%2==0]
    vals = sorted(abs(theta(c))**8 for c in even_chars)
    nz = [v for v in vals if v > 1e-50*vals[-1]]
    def V(S):
        r = 1
        for i in range(len(S)):
            for j in range(i+1, len(S)): r *= (S[i]-S[j])
        return abs(r)
    prods = sorted((V([a[i] for i in S4]) * V([a[i] for i in [k for k in range(9) if k not in S4]]))**2
                   for S4 in itertools.combinations(range(9), 4))
    rat = np.array([nz[k]/prods[k] for k in range(126)])
    print("%s: nonzero %d ; ratio spread (max-min)/mean = %.3e ; mean ratio = %.6e" % (
        jsonfile, len(nz), (rat.max()-rat.min())/rat.mean(), rat.mean()))
run("g4_data.json")
run("g4b_data.json")
