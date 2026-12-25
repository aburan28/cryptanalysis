# Neighbour Jacobian density vs q: the SAME complex start transports to every prime p = 3 mod 4.
# For each p: generate a .sage file (walk_rand3 definitions with P := p + the sampling loop) and load it.
import sys
PS = [int(x) for x in sys.argv[1:]] if len(sys.argv) > 1 else [19]
NSAMP = int(60)
head = open("walk_rand3.sage").read().split("insts = R.random_instances(int(13), int(24))")[0]
loop = '''
insts = R.random_instances(int(13), int(10))
rng2 = pyrandom.Random(int(99)); ks = list(WORDS.keys()); rng2.shuffle(ks)
cnt = {"J0_126": 0, "J0_other": 0, "nonJ_136": 0, "nonJ_other": 0, "extend": 0, "nosol": 0, "zeroanchor": 0}
t0 = time.time()
for key in ks[:NSAMP]:
    word, Pw, Ew = WORDS[key]; status, res = step(V16, word, Pw, Ew, insts, tw)
    if status == "EXTEND": cnt["extend"] += 1; continue
    if status == "ZEROANCHOR": cnt["zeroanchor"] += 1; continue
    if status != "OK": cnt["nosol"] += 1; continue
    Vp16 = res[0]; J0 = SCH.J_of(Vp16)[0] == 0; nz = sum(1 for al in range(16) for be in range(16) if Vp16[al][be] != 0)
    if J0 and nz == 126: cnt["J0_126"] += 1
    elif J0: cnt["J0_other"] += 1
    elif nz == 136: cnt["nonJ_136"] += 1
    else: cnt["nonJ_other"] += 1
print("q=%d: %d kernels in %.0fs: %s" % (P, NSAMP, time.time()-t0, cnt)); sys.stdout.flush()
'''
for P in PS:
    fn = "density_tmp_%d.sage" % P
    open(fn, "w").write(head.replace("P = 19", "P = %d" % P) + loop.replace("NSAMP", str(NSAMP)))
    load(fn)
