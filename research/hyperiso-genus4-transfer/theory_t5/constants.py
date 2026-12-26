#!/usr/bin/env python3.9
"""theory_t5: theoretical constants for the average-case (A1) proposition.

v_g (DiPippo-Howe): v_g = (2^g/g!) * prod_{j=1..g} (2j/(2j-1))^(g+1-j)
#isogeny classes   I_g(q) ~ v_g * r(q) * q^{g(g+1)/4},   r(q) = phi(q)/q
#ppavs             P_g(q) ~ 2 * q^{g(g+1)/2}             (Howe 2022)
#curves (g>=3)     C_g(q) = q^{3g-3} + O(q^{3g-7/2})     (proved here; twist
                    constant m_g = 1 for g>=3, m_2 = 2)
#hyp curves        H_g(q) = 2 q^{2g+1}/(q^2-1) (1+O(1/q)), odd q (Nart)
mean pp per class  = (2/(v_g r(q))) q^{g(g+1)/4}         (Howe 2022 p.3)
mean Jac per class = (1/(v_g r(q))) q^{3g-3-g(g+1)/4}
ratio of means     = (m_g/2) q^{-c(g)},  c(g) = (g-2)(g-3)/2
non-hyp ratio      = (1/2) q^{-c(g)} (1 - 2 q^{4-g}/(q^2-1) + o(1/q))
"""
import math
from fractions import Fraction

def phi(n):
    r = n
    for p in {2,3,5,7,11,13}: 
        if n % p == 0: r = r*(p-1)//p
    return r

def v_g_exact(g):
    v = Fraction(2**g, math.factorial(g))
    for j in range(1, g+1):
        v *= Fraction(2*j, 2*j-1) ** (g+1-j)
    return v

print('g   v_g (exact -> decimal)      1/v_g     2/v_g     mean Jac/class const  c(g)  3g-3-g(g+1)/4')
for g in (2,3,4,5):
    v = v_g_exact(g)
    print('%d   %s = %8.4f  %8.5f  %8.5f   %8.5f            %d    %s'
          % (g, v, float(v), 1/float(v), 2/float(v), 1/float(v), (g-2)*(g-3)//2,
             '3g-3 - g(g+1)/4 = %g' % (3*g-3 - g*(g+1)/4)))

print()
print('Predicted values at the data cells (prime q, r(q)=1):')
print('g q   meanJac/class     mean pp/class (Howe)   ratio all-Jac   ratio non-hyp (asympt)')
for (g,q) in [(3,2),(3,3),(3,5),(4,2),(4,3),(5,2)]:
    v = float(v_g_exact(g)); rq = phi(q)/q
    mJ = (1/(v*rq)) * q**(3*g-3 - g*(g+1)/4)
    mP = (2/(v*rq)) * q**(g*(g+1)/4)
    rJ = mJ/mP
    rnh = rJ * (1 - 2*q**(4-g)/(q*q-1)) if q % 2 == 1 else float('nan')
    print('%d %2d   %12.4f     %12.3f            %10.4f      %10.4f'
          % (g, q, mJ, mP, rJ, rnh))
print()
print('NOTE: asymptotic constants are NOT expected to be accurate at q<=5;')
print('empirical m_g(q), v_g(q) are inflated by factors 1.3-2.5 at these q,')
print('but the inflations cancel in the ratio (see analyze_means.log).')
