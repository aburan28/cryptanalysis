# F_p step-2 state: 4th-power ratios V^4/V00^4; check field and dump integers if in F_p.
P = 19
head = open("walk_rand3.sage").read().split("insts = R.random_instances(int(13), int(24))")[0]
TMP = "rf_defs.sage"; open(TMP, "w").write(head); load(TMP)
by_word = {" ".join(w): key for key, (w, Pw_, Ew_) in WORDS.items()}
insts = R.random_instances(int(13), int(8))
V = V16
for w in ["T_22 T_33 T_02 Dshear03 T_13", "T_00 T_22 T_33 T_12 T_13 S"]:
    key = by_word[w]; wd, Pw, Ew = WORDS[key]; st, res = step(V, wd, Pw, Ew, insts, tw); assert st == "OK"
    V = res[0]
v00 = V[0][0]
out = {}
inF = 0; nonF = 0
for al in range(16):
    for be in range(16):
        if T.parity(al, be) == 0 and V[al][be] != 0:
            r = V[al][be]**4 / v00**4
            if r**P == r:
                inF += 1; poly = r.polynomial().list()
                out[(al, be)] = int(poly[0]) if poly else 0
            else:
                nonF += 1
print("ratios in F_19: %d ; not in F_19: %d" % (inF, nonF))
import json
json.dump({"%d,%d" % k: v for k, v in out.items()}, open("ratio_fp.json", "w"))
