"""row_relations.py -- are there nontrivial relation instances whose four pairs all lie in ONE row
(bpr = const)?  If yes, the phase problem would decompose row-by-row (16 subproblems of size 4^16).

An instance (i,j,k,l,m,chi) has all four pair-sums in row b iff bpr(i)=bpr(j)=bpr(k)=bpr(l)=b and
the primed indices also have bpr b, i.e. bpr(m) = 0.  Constraint: i+j+k+l = 2m digit-wise; since
bpr(2m) = 0 this only needs the digit sums to be even.
"""
import sys, itertools
sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_fq/core")
import field, theta_maps as T, riemann as R

P = 19
F = field.Fq2Field(P)
tr = __import__("pickle").load(open("/Volumes/SSD990/llm/tmp/opencode/hyperiso/prodstart/truths_p%d.pkl" % P, "rb"))
Q = tr["Q"]
add4, sub4 = T.add4, R.sub4

def even_digits(x):
    return all(((x >> (2 * k)) & 3) % 2 == 0 for k in range(4))

def half_digits(x):
    c = 0
    for k in range(4):
        c |= (((x >> (2 * k)) & 3) // 2) << (2 * k)
    return c

found = []
for b in range(16):
    for ui in range(16):
        i = T.k4_of(b, ui)
        for uj in range(16):
            j = T.k4_of(b, uj)
            for uk in range(16):
                k = T.k4_of(b, uk)
                for ul in range(16):
                    l = T.k4_of(b, ul)
                    s = add4(add4(i, j), add4(k, l))
                    if not even_digits(s):
                        continue
                    m = half_digits(s)
                    if T.bpr_of(m) != 0:
                        continue
                    if add4(add4(m, m), 0) != s:
                        continue
                    found.append((i, j, k, l, m))
    if b == 0:
        print("row b=0: %d instances with all four pairs in the row" % len(found))
print("total single-row instances:", len(found))

# how many are non-trivial?  test on the true state and on random phase states
import random
rng = random.Random(3)
def state_from_phases(kk):
    i4 = F.i
    pairs = None
    # rebuild V16 from Q is not needed: use Q directly via phases on the true Q?  We test the
    # relation on Q directly.
    return Q

# nontriviality test: evaluate on truth and on a few "randomised" Q (random entry remultiplication)
def nviol_single(insts, Qv):
    nv = 0
    for (i, j, k, l, m) in insts:
        for chi in range(16):
            inst = R.instance_from(m, i, j, k, chi)
            deg, lhs, rhs = R.check_instance(Qv, inst)
            if deg:
                continue
            if lhs != rhs:
                nv += 1
    return nv

sub = found[:400]
print("sample of %d single-row instances: violations on the truth = %d"
      % (len(sub), nviol_single(sub, Q)))
# random Q with the same support magnitudes but random phases
import copy
for trial in range(3):
    Qr = [F.elt(rng.randrange(P), rng.randrange(P)) for _ in range(256)]
    print("   random Q: violations = %d / %d" % (nviol_single(sub, Qr), len(sub) * 16))
