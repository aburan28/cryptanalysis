# Z3: sixth-moment 3-coverage of the interval base
import json, random, time
n = int(2147487637)
logs = [int(v) for v in json.load(open("/Volumes/SSD990/llm/tmp/math-b4-wt/research/math_leads_20261206/experiments/results-b4/logs.json")).values()]
B = len(logs)
S2 = set()
for a in logs:
    for b in logs:
        S2.add((a + b) % n)
print("B =", B, "|L+L| =", len(S2))
random.seed(int(43))
t0 = time.time()
reps = []
for _ in range(100000):
    t = random.randrange(n)
    r = 0
    for l in logs:
        if (t - l) % n in S2: r += 1
    reps.append(r)
print("elapsed", time.time()-t0)
cov = sum(1 for r in reps if r >= 1)
print("3-coverage:", cov, "/ 100000 =", float(cov)/100000)
lam = B * len(S2) / n
print("mean reps:", sum(reps)/len(reps), " Poisson prediction lambda =", lam)
print("E[reps^2]:", sum(r*r for r in reps)/len(reps), " Poisson pred:", lam + lam*lam)
print("E[reps^3]:", sum(r**3 for r in reps)/len(reps), " Poisson pred:", lam + 3*lam*lam + lam**3)
print("max reps:", max(reps))
