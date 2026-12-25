# E1b: arithmetic gates on the ray class data from E1
n = 2147487637
bnr_no = 12451133313528
big = 6225566656764
print("bnr.no mod n =", bnr_no % n, " -> n | bnr.no?", bnr_no % n == 0)
print("big cyc factor mod n =", big % n, " -> n | big?", big % n == 0)
print("gcd(bnr.no, n) =", gcd(bnr_no, n))
print("factor(big):", gp.eval("factor(%d)" % big))
print("factor(bnr.no):", gp.eval("factor(%d)" % bnr_no))
h = 23192
print("bnr.no / h =", bnr_no // h, "rem", bnr_no % h)
print("(n-1)/2 =", (n-1)//2, " n*(n-1)/2 =", n*((n-1)//2))
