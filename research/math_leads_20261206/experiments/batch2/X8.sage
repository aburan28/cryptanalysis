# X8: cyclic [31,21] code predicate: additive closure screen
import random, time
R.<x> = GF(2)[]
fs = list(factor(x^31 - 1))
deg5 = [f for f,e in fs if f.degree() == 5]
print("degree-5 factors of x^31-1:", len(deg5))
g = deg5[0] * deg5[1]   # degree 10 -> [31,21] cyclic code
C = codes.CyclicCode(generator_pol=g, length=31)
print("code:", C)
G = C.generator_matrix()
def codeword_int(msg_bits):
    v = vector(GF(2), msg_bits)
    cw = v * G
    return int(sum(int(b) << k for k, b in enumerate(cw)))
p = int(2147483647)
random.seed(int(31))
t0 = time.time()
N = 200000
cw_set = set()
for _ in range(N):
    m = [random.randint(0,1) for _ in range(21)]
    cw_set.add(codeword_int(m))
print("distinct codewords sampled:", len(cw_set), "of 2^21, time", round(time.time()-t0,1))
base = list(cw_set)
M = 200000
hits = 0
for _ in range(M):
    a = random.choice(base); b = random.choice(base)
    if (a + b) % p in cw_set: hits += 1
print("closure rate (a+b mod p in C):", hits, "/", M, "=", float(hits)/M)
print("random-set-of-2^21 baseline: 2^21/2^31 =", float(2**21/2**31))
print("elapsed", round(time.time()-t0,1))
