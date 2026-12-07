exec(open("flip_test2.py").read().split("cands = []")[0])
import sys; sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_fq/core")
import riemann as R
rngI = np.random.default_rng(11)
def enc(b): return sum(b[k]*4**k for k in range(4))
Qcode = [None]*256
for b in it.product(range(4), repeat=4): Qcode[enc(b)] = complex(Q0[b])
bad = 0
for trial in range(400):
    m = tuple(int(x) for x in rngI.integers(0,4,4)); i = tuple(int(x) for x in rngI.integers(0,4,4))
    j = tuple(int(x) for x in rngI.integers(0,4,4)); k = tuple(int(x) for x in rngI.integers(0,4,4))
    l = tuple((2*m[dd]-i[dd]-j[dd]-k[dd])%4 for dd in range(4))
    chi = tuple(int(x) for x in rngI.integers(0,2,4))
    chi_int = sum(chi[dd]*2**dd for dd in range(4))
    # agent's checker
    inst = R.instance_from(enc(m), enc(i), enc(j), enc(k), chi_int)
    (I,J,K,L,IP,JP,KP,LP,C) = inst
    lhs_a = R.S_chi(Qcode,I,J,C)*R.S_chi(Qcode,K,L,C); rhs_a = R.S_chi(Qcode,IP,JP,C)*R.S_chi(Qcode,KP,LP,C)
    # my tuple version
    ip = tuple((m[dd]-i[dd])%4 for dd in range(4)); jp = tuple((m[dd]-j[dd])%4 for dd in range(4))
    kp = tuple((m[dd]-k[dd])%4 for dd in range(4)); lp = tuple((m[dd]-l[dd])%4 for dd in range(4))
    if (enc(l), enc(ip), enc(jp), enc(kp), enc(lp)) != (L, IP, JP, KP, LP):
        bad += 1
        if bad <= 3: print("instance mismatch: mine l,ip,jp,kp,lp =", (enc(l),enc(ip),enc(jp),enc(kp),enc(lp)), " agent's =", (L,IP,JP,KP,LP))
print("instances differing between my generator and the agent's:", bad, "/400")
# evaluate the agent's on a few nontrivial instances directly
worst = 0; n = 0
for trial in range(400):
    m = tuple(int(x) for x in rngI.integers(0,4,4)); i = tuple(int(x) for x in rngI.integers(0,4,4))
    j = tuple(int(x) for x in rngI.integers(0,4,4)); k = tuple(int(x) for x in rngI.integers(0,4,4))
    chi = tuple(int(x) for x in rngI.integers(0,2,4))
    if not any(chi): continue
    chi_int = sum(chi[dd]*2**dd for dd in range(4))
    I,J,K,L,IP,JP,KP,LP,C = R.instance_from(enc(m), enc(i), enc(j), enc(k), chi_int)
    lhs = R.S_chi(Qcode,I,J,C)*R.S_chi(Qcode,K,L,C); rhs = R.S_chi(Qcode,IP,JP,C)*R.S_chi(Qcode,KP,LP,C)
    if abs(lhs) > 1e-6 and abs(rhs) > 1e-6:
        n += 1; worst = max(worst, abs(lhs-rhs)/abs(lhs))
print("agent's checker on fresh nontrivial instances: %d used, deviation %.2e" % (n, worst))
