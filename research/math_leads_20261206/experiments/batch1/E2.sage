# E2: class group of Z + n^2 O  (disc D*n^2)
p = 2147483647; n = 2147487637; t = p + 1 - n
D = t*t - 4*p
Dn2 = D*n*n
print("D*n^2 =", Dn2)
print("quadclassunit(D):", gp.eval("quadclassunit(%d)" % D))
import time
t0 = time.time()
print("quadclassunit(D*n^2):", gp.eval("quadclassunit(%d)" % Dn2))
print("elapsed", time.time()-t0)
