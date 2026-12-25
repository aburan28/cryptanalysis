# Z2: Katz-convolution sparse DFT of the base indicator
import json, math, random, statistics, time
n = 2147487637
logs = [int(v) for v in json.load(open("../results-b4/logs.json")).values()]
B = len(logs)
print("B =", B)
random.seed(int(42))
t0 = time.time()
mags = []
two_pi = 2.0 * math.pi
for _ in range(32768):
    j = random.randrange(n)
    s_re = 0.0; s_im = 0.0
    for l in logs:
        th = two_pi * ((j * l) % n) / n
        s_re += math.cos(th); s_im += math.sin(th)
    mags.append(s_re*s_re + s_im*s_im)
print("samples:", len(mags), "elapsed", time.time()-t0)
print("E|S_j|^2 =", statistics.mean(mags), " (uniform prediction ~ B =", B, ")")
print("max:", max(mags), " B^2 =", B*B)
print("variance:", statistics.variance(mags), " (exponential prediction ~ B^2 =", B*B, ")")
