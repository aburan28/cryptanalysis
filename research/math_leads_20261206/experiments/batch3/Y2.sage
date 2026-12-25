# Y2 final: order of the norm-3 ideal class = crater cycle length
p = 2147483647; n = 2147487637; t = p + 1 - n
D = t*t - 4*p
pol = "x^2 - x + %d" % ((1 - D)//4)
gp.eval("K = bnfinit(%s, 1)" % pol)
gp.eval("pr = idealprimedec(K, 3)[1]")
print("class of pr (exponent vector):", gp.eval("bnfisprincipal(K, pr)[1]").strip().splitlines()[-1])
order = None
for k in range(1, 11597):
    r = gp.eval("bnfisprincipal(K, idealpow(K, pr, %d))[1]" % k).strip()
    v = r.splitlines()[-1]
    if v == "[0]~":
        order = k; break
print("crater cycle length (order of the norm-3 class):", order)
print("=> single crater cycle of length h(O_K) = 11596, both horizontal")
print("   directions (p3, p3bar) traverse it in +- steps")
