# X8: cyclic [31,21] code predicate: additive closure screen
import random, time
C = codes.CyclicCode(field=GF(2), length=31, dimension=21)
G = C.generator_matrix()
def codeword_int(msg_bits):
    # msg_bits: 21 bits -> codeword 31 bits -> integer (little-endian)
    v = vector(GF(2), msg_bits)
    cw = v * G
    return sum(int(b) << k for k, b in enumerate(cw))
p = 2147483647
random.seed(int(31))
t0 = time.time()
# membership: encode random messages
N = 200000
hits = 0
cw_set = set()
msgs = []
for _ in range(N):
    m = [random.randint(0,1) for _ in range(21)]
    msgs.append(m)
    cw_set.add(codeword_int(m))
print("distinct codewords sampled:", len(cw_set), "of", 2^21, "time", time.time()-t0)
# additive closure: a + b mod p in C?
base = list(cw_set)
M = 200000
hits = 0
for _ in range(M):
    a = random.choice(base); b = random.choice(base)
    if (a + b) % p in cw_set: hits += 1
print("closure rate (a+b in C):", hits, "/", M, "=", float(hits)/M)
print("random-set-of-2^21 baseline: 2^21/2^31 =", float(2^21/2^31))
print("elapsed", time.time()-t0)
