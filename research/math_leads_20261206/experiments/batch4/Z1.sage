# Z1: additive-energy closure of S_log = +-(L+L) mod n
import json, random, time
n = 2147487637
logs = [int(v) for v in json.load(open("/Volumes/SSD990/llm/tmp/math-b4-wt/research/math_leads_20261206/experiments/results-b4/logs.json")).values()]
B = len(logs)
print("B =", B)
S = set()
for a in logs:
    for b in logs:
        S.add((a + b) % n)
        S.add((a - b) % n)
print("|S_log| =", len(S))
Sl = list(S)
random.seed(int(41))
t0 = time.time()
hits = 0; N = 1000000
for _ in range(N):
    s1 = random.choice(Sl); s2 = random.choice(Sl); s3 = random.choice(Sl)
    if (s1 + s2 - s3) % n in S: hits += 1
print("closure rate:", hits, "/", N, "=", float(hits)/N)
print("uniform baseline |S|/n =", float(len(S))/n)
print("enrichment:", float(hits)/N / (float(len(S))/n))
print("elapsed", time.time()-t0)
