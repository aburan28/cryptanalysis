head = open("walk_rand3.sage").read().split("insts = R.random_instances(int(13), int(24))")[0]
open("walk_rand3_defs_tmp3.sage","w").write(head); load("walk_rand3_defs_tmp3.sage")
tw8 = Tower(2*tw.deg, tw)
x = tw8.K.gen()**3 + 5
print("absolute element poly degree list len:", len(x.polynomial().list()), "parent:", x.polynomial().parent())
y = tw8.emb(tw.K.gen())
print("embedded element:", y.parent(), "poly list len:", len(y.polynomial().list()), "poly parent:", y.polynomial().parent())
print("vec lens:", len(tw8.vec(x)), len(tw8.vec(y)), len(tw8.vec(tw8.K(0))))
