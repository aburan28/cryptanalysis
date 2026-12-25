exec(open("flip_test2.py").read().split("cands = []")[0])
import sys; sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_fq/core")
# my Q0 is indexed by TUPLES (product order); the agent's checker indexes by base-4 codes k4 (digit i = coord i)
def enc(b): return sum(b[k]*4**k for k in range(4))
Qcode = [None]*256
for b in it.product(range(4), repeat=4): Qcode[enc(b)] = complex(Q0[b])
import riemann as R
insts = R.random_instances(5, 200) + R.fixed_instances()
# evaluate with complex scalars
def S(Q, i4, j4, chi): return R.S_chi(Q, i4, j4, chi)
worst = 0; nused = 0
for (i,j,k,l,ip,jp,kp,lp,chi) in insts:
    lhs = S(Qcode,i,j,chi)*S(Qcode,k,l,chi); rhs = S(Qcode,ip,jp,chi)*S(Qcode,kp,lp,chi)
    if abs(lhs) > 1e-6 and abs(rhs) > 1e-6:
        nused += 1; worst = max(worst, abs(lhs-rhs)/abs(lhs))
print("agent's checker (its own instances) on my true Q: %d non-degenerate instances, max deviation %.2e" % (nused, worst))
# nontrivial chi only
worst = 0; nused = 0
for (i,j,k,l,ip,jp,kp,lp,chi) in insts:
    if chi == 0: continue
    lhs = S(Qcode,i,j,chi)*S(Qcode,k,l,chi); rhs = S(Qcode,ip,jp,chi)*S(Qcode,kp,lp,chi)
    if abs(lhs) > 1e-6 and abs(rhs) > 1e-6:
        nused += 1; worst = max(worst, abs(lhs-rhs)/abs(lhs))
print("   nontrivial-chi only: %d used, max deviation %.2e" % (nused, worst))
# now MY S2 on the same instances, converting codes to tuples
def digs(c): return tuple((c//(4**k))%4 for k in range(4))
def S2(Q, i, j, chi):
    tot = 0j
    for t in T2:
        sgn = (-1)**sum((t[k]//2)*((chi>>k)&1) for k in range(4))
        ii = tuple((i[k]+t[k])%4 for k in range(4)); jj = tuple((j[k]+t[k])%4 for k in range(4))
        tot += sgn*Q[ii]*Q[jj]
    return tot
worst = 0; nused = 0
for (i,j,k,l,ip,jp,kp,lp,chi) in insts:
    if chi == 0: continue
    lhs = S2(Q0,digs(i),digs(j),chi)*S2(Q0,digs(k),digs(l),chi); rhs = S2(Q0,digs(ip),digs(jp),chi)*S2(Q0,digs(kp),digs(lp),chi)
    if abs(lhs) > 1e-6 and abs(rhs) > 1e-6:
        nused += 1; worst = max(worst, abs(lhs-rhs)/abs(lhs))
print("my S2 on the agent's nontrivial instances: %d used, max deviation %.2e" % (nused, worst))
