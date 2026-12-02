"""Search for the symplectic twist sigma relating the Farkas labelling of the
Prym theta constants to the standard genus-3 labelling.

Usage:  sage --python sigma_search.py

The theta relations (port/relations.py) give a necessary condition: a genuine
theta structure admits a sign assignment (rank 29 => 7-dim Heisenberg kernel).
The identity sigma fails; random parity-preserving sigma in Sp_6(2) are tried
until one passes.  Found e.g.

  sigma = [[0,0,0,0,1,0],[0,0,0,1,1,0],[0,0,0,0,0,1],
           [1,1,0,0,0,0],[1,0,0,0,0,0],[0,0,1,0,0,0]]

which makes 105/105 relations hold at 1e-80 with the trivial sign solution.
However ~3% of random sigma pass (40 out of 1224), giving many different
moduli, so the relations alone do not pin sigma (see STATUS.md).
"""
import sys, random
sys.path.insert(0, '/Volumes/SSD990/llm/tmp/opencode/hyperiso/hps/port')
import numpy as np, mpmath, gf2, relations as rel, driver as rr, numeric as nm
from g4theta import theta_constants, TCharToIndex, acb_to_mpc, even_chars
mpmath.mp.dps=100
Pi=rr.load_Pi()
Pi1=[r[:4] for r in Pi]; Pi2=[r[4:] for r in Pi]
PiJ=[Pi2[i]+Pi1[i] for i in range(4)]
A=[r[:4] for r in PiJ]; B=[r[4:] for r in PiJ]
tau=nm.mul(nm.inv(A),B)
th=theta_constants(tau,dps=100)
thetas=[None]+[acb_to_mpc(th[i]) for i in range(1,257)]
g3=rr.farkas_g3(thetas)
chars=sorted(even_chars(3), key=lambda c: tuple(list(c[0])+list(c[1])))
vals=np.array([complex(g3[TCharToIndex(c)]) for c in chars])
bs,co=rel.load_coeffs()
idx=rel.char_index()
# precompute block cosets as index arrays and coefficients
blocks=[]
for (b1,b2,reps),c in zip(bs,co):
    blocks.append(([[idx[ch] for ch in reps[j]] for j in range(3)], c))
print("blocks:",len(blocks))
def consistent(vals, want_sol=False):
    rows=[]; rhs=[]
    for (cos, c) in blocks:
        P=[vals[cos[0][0]]*vals[cos[0][1]]*vals[cos[0][2]]*vals[cos[0][3]],
           vals[cos[1][0]]*vals[cos[1][1]]*vals[cos[1][2]]*vals[cos[1][3]],
           vals[cos[2][0]]*vals[cos[2][1]]*vals[cos[2][2]]*vals[cos[2][3]]]
        sc=max(abs(p) for p in P)
        if sc==0: return False
        best=None
        for s1 in (1,-1):
            for s2 in (1,-1):
                tot=abs(c[0]*P[0]+c[1]*s1*P[1]+c[2]*s2*P[2])
                if best is None or tot<best[0]: best=(tot,s1,s2)
        if best[0]>1e-8*sc: return False
        s=[1,best[1],best[2]]
        for j in range(3):
            mask=0
            for ch in cos[j]: mask |= 1<<ch
            rows.append((mask, 0 if s[j]==1 else 1))
    # GF(2) consistency with bitsets
    piv={}
    for mask,b in rows:
        while mask:
            h=mask.bit_length()-1
            if h in piv:
                pm,pb=piv[h]; mask^=pm; b^=pb
            else:
                piv[h]=(mask,b); break
        else:
            if b: return False
    return True
# sanity
print("genuine identity consistent:", consistent(vals))
J=gf2.block_matrix([[gf2.zeros(3,3),gf2.identity(3)],[gf2.identity(3),gf2.zeros(3,3)]])
def rand_symp(rng):
    while True:
        M=gf2.identity(6)
        for _ in range(rng.randint(1,4)):
            kind=rng.randint(0,2)
            if kind==0:
                while True:
                    A=[[rng.randint(0,1) for _ in range(3)] for _ in range(3)]
                    try: Ai=gf2.inv(A); break
                    except Exception: pass
                g=gf2.block_matrix([[A,gf2.zeros(3,3)],[gf2.zeros(3,3),gf2.transpose(Ai)]])
            elif kind==1:
                Bm=[[0]*3 for _ in range(3)]
                for i in range(3):
                    for j in range(i,3):
                        x=rng.randint(0,1); Bm[i][j]=x; Bm[j][i]=x
                g=gf2.block_matrix([[gf2.identity(3),Bm],[gf2.zeros(3,3),gf2.identity(3)]])
            else:
                g=gf2.block_matrix([[gf2.zeros(3,3),gf2.identity(3)],[gf2.identity(3),gf2.zeros(3,3)]])
            M=gf2.matmul(M,g)
        if gf2.matmul(gf2.matmul(gf2.transpose(M),J),M)!=J: continue
        # sigma must preserve the even characteristics
        ok=True
        for c in chars:
            cc=list(c[0])+list(c[1])
            v=[sum(M[t][k]*cc[k] for k in range(6))%2 for t in range(6)]
            if tuple(v) not in idx: ok=False; break
        if ok: return M
rng=random.Random(int(11))
# permutation of characteristics under sigma
def permute_sigma(sigma, vals):
    out=np.zeros(36,dtype=complex)
    for i,c in enumerate(chars):
        cc=list(c[0])+list(c[1])
        v=[sum(sigma[t][k]*cc[k] for k in range(6))%2 for t in range(6)]
        j=idx[tuple(v)]
        out[j]=vals[i]
    return out
found=[]
tested=0
for t in range(4000):
    sigma=rand_symp(rng)
    v2=permute_sigma(sigma, vals)
    tested+=1
    if consistent(v2):
        found.append(sigma)
        print("FOUND sigma at trial",t)
        for row in sigma: print("   ",row)
        break
print("tested:",tested,"found:",len(found))
