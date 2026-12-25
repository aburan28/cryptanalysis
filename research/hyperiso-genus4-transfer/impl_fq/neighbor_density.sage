# Jacobian density among (2,2,2,2)-neighbours: sample kernels at the START (hyperelliptic Jacobian) and at
# the non-Jacobian state reached after the 5-step walk; for each, step and record (J == 0?, #nonzero constants,
# #square anchor ratios). Field GF(19^4) (steps needing an extension are counted separately).
exec(open("walk_rand3.sage").read().replace(" ^^ ", " ^ ").split("insts = R.random_instances(int(13), int(24))")[0])
insts = R.random_instances(int(13), int(10))
rng = pyrandom.Random(int(7)); keys = list(WORDS.keys()); rng.shuffle(keys)
V = V16
for s in range(5):                                   # reproduce the 5-step walk (same seed/order)
    word, Pw, Ew = WORDS[keys[s]]; status, res = step(V, word, Pw, Ew, insts, tw)
    if status == "EXTEND": tw = Tower(2*tw.deg, tw); status, res = step(V, word, Pw, Ew, insts, tw)
    V = res[0]
print("reached the step-5 state")
def sample(Vstate, label, n):
    cnt = {"J0_126": 0, "J0_other": 0, "nonJ_136": 0, "nonJ_other": 0, "extend": 0, "nosol": 0, "zeroanchor": 0}
    rng2 = pyrandom.Random(int(99)); ks = list(WORDS.keys()); rng2.shuffle(ks)
    t0 = time.time()
    for key in ks[:n]:
        word, Pw, Ew = WORDS[key]; status, res = step(Vstate, word, Pw, Ew, insts, tw)
        if status == "EXTEND": cnt["extend"] += 1; continue
        if status == "ZEROANCHOR": cnt["zeroanchor"] += 1; continue
        if status != "OK": cnt["nosol"] += 1; continue
        Vp16 = res[0]; J0 = SCH.J_of(Vp16)[0] == 0; nz = sum(1 for al in range(16) for be in range(16) if Vp16[al][be] != 0)
        if J0 and nz == 126: cnt["J0_126"] += 1
        elif J0: cnt["J0_other"] += 1
        elif nz == 136: cnt["nonJ_136"] += 1
        else: cnt["nonJ_other"] += 1
    print("%s: %d kernels sampled in %.0fs: %s" % (label, n, time.time()-t0, cnt)); sys.stdout.flush()
sample(V16, "START (hyperelliptic Jacobian)", 60)
sample(V, "STEP-5 STATE (non-Jacobian)", 60)
