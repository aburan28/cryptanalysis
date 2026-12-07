# X3: h(O_K) vs h(Z[pi]) with conductor 3, (D_K/3)=1
D_K = -952669163
print("quadclassunit(D_K):", gp.eval("quadclassunit(%d)" % D_K))
print("h(Z[pi]) measured batch1: 23192; expect h(O_K)*3*(1-1/3) = 2*h(O_K)")
print("D_K mod 3:", D_K % 3, "=> (D_K/3) = 1 (splits)")
