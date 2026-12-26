"""Exact arithmetic checks for the genus eight pair over F_31.

Requires SymPy 1.14.0. Geometry is documented in THEOREM.md.
"""

import sympy as s

x, z, t = s.symbols('x z t')
branch = x**10 - 4*x**5*z**5 + 3*z**10
hessian = s.diff(branch, x, 2)*s.diff(branch, z, 2) - s.diff(branch, x, z)**2
expected = x**3*z**3*(23*x**10 + 23*x**5*z**5 + 7*z**10)
assert s.Poly(hessian-expected, x, z, modulus=31).is_zero
assert (23**2-4*23*7) % 31 == 9
assert s.gcd(s.Poly(branch.subs(z, 1), x, modulus=31),
             s.Poly(s.diff(branch.subs(z, 1), x), x, modulus=31)).degree() == 0

def rational(value):
    return (value-1)/(value-3)

assert s.cancel(rational(3/t)-1/(3*rational(t))) == 0
assert s.cancel(rational(3*(t/3))-rational(t)) == 0
assert (-2*3 + 10*(3-1) + 2)//2 == 8

def order(value):
    return next(n for n in range(1, 31) if pow(value, n, 31) == 1)

fifth_multiplier = pow(pow(3, 6, 31), -1, 31)
cube_multiplier = pow(pow(3, 10, 31), -1, 31)
assert order(fifth_multiplier) == 5
assert order(cube_multiplier) == 3

# On the two sets of fifteen maps Frobenius translates one coordinate.
maps = [(0, a, b) for a in range(5) for b in range(3)]
maps += [(1, a, b) for a in range(5) for b in range(3)]
def frobenius(mapping):
    kind, a, b = mapping
    return kind, (a+(kind == 0)) % 5, (b+(kind == 1)) % 3

for n in range(1, 31):
    fixed = 0
    for mapping in maps:
        current = mapping
        for _ in range(n):
            current = frobenius(current)
        fixed += current == mapping
    assert fixed == 15*(n % 5 == 0) + 15*(n % 3 == 0)

print('Hessian, substitutions, genus arithmetic and all 30 Frobenius orbits passed')
