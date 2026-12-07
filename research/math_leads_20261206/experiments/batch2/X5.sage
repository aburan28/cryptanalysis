# X5: torus S_11 membership test density: (x+i)^{2^12} == (x^2+1)^{2^11} in F_p(i)
import random, time
p = 2147483647
F = GF(p); R.<u> = F[]
K2.<i> = F.extension(u^2 + 1)
def in_S11(x):
    xi = K2(x)
    return xi^(2^12) == (x^2+1)^(2^11)
t0 = time.time()
random.seed(int(11))
hits = 0; N = 20000
for _ in range(N):
    x = random.randrange(1, p)
    if in_S11(x): hits += 1
print("S_11 density:", hits, "/", N, "=", float(hits)/N)
print("pair-sum baseline density ~ B^2/(2p) =", 1536^2/(2*2147483647))
print("elapsed", time.time()-t0)
