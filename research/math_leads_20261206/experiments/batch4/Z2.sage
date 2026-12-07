# Z2: Katz-convolution sparse DFT of the base indicator
import json, math, random, time
n = int(2147487637)
logs = [int(v) for v in json.load(open("/Volumes/SSD990/llm/tmp/math-b4-wt/research/math_leads_20261206/experiments/results-b4/logs.json")).values()]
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
m = sum(mags)/len(mags)
print("E|S_j|^2 =", m, " (uniform prediction ~ B =", B, ")")
print("max:", max(mags), " B^2 =", B*B)
mu = sum(mags)/len(mags)
var = sum((x-mu)**2 for x in mags)/len(mags)
print("variance:", var, " (exponential prediction ~ B^2 =", B*B, ")")
