# E8: Ore-ring F_{p^2}{tau} = M_2(F_p) kill: span dimension
p = 2147483647
F = GF(p)
# factor base: x in [1, 1536] with square RHS
xs = [x for x in range(1, 1537) if kronecker((x^3 - 3*x + 21) % p, p) == 1]
print("|FB| =", len(xs))
# the F_p-span of {x(P)} inside F_p is F_p itself the moment one x(P) != 0:
print("all zero?", all(x % p == 0 for x in xs))
print("span dimension over F_p =", 1 if any(x % p != 0 for x in xs) else 0)
print("KILL: the Ore/M_2(F_p) picture stores x(P) in a 1-dimensional F_p-space;")
print("no coordinate compression is available in this representation (as the lead predicted).")
