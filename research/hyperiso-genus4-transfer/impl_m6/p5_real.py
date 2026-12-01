"""P5' -- FROBENIUS / GALOIS bookkeeping, over-C model:  "F_q-rational"  <->  "real".

A real ppav here is A = C^4/(Z^4 + tau Z^4) with rho(z) = conj(z) descending, i.e. Re tau = D/2 with
D in Sym_4(Z).  Complex conjugation on the lifted (2,2) constants is EXACTLY the structure change
T_{-D} (validated below) -- the over-C image of "the Frobenius action on the dictionary is a symplectic
change".  The level-4 null point is real iff the structure is T_{-D}-stable (in particular D = 0).
Then the real shadow of the single-square-class theorem is validated:
   genuine F-rational level-4 state + F-rational kernel  ==>  the 16 anchor squares D[al] lie in ONE
   square class of F^x  (so the rescaled anchors sqrt(D[al]/D[0]) stay in F, no field extension).
Real shadow: D_gamma[al]/D_gamma[0] in R_{>0} for the kernels whose induced level-2 structure is real.
Run: python3 p5_real.py
"""
import numpy as np, itertools
import theta_pt as tp, structure as st
from theta_pt import popc, bits, digs, code_c, code_u, N2, N4

def hdr(s): print("\n" + "=" * 78 + "\n" + s + "\n" + "=" * 78)
rng = np.random.default_rng(20251130)
zoo = st.gens(); names = [z[0] for z in zoo]

# ---------------------------------------------------------------- 1. conjugation = T_{-D}
hdr("1. Complex conjugation on the lifted (2,2) constants IS the structure change T_{-D}  (Re tau = D/2)")
worst = 0; wc = 0
for trial in range(3):
    A = rng.integers(-2, 3, (4, 4)); D = np.triu(A, 1); D = (D + D.T).astype(int)          # symmetric, zero diagonal
    D[np.diag_indices(4)] = rng.integers(-2, 3, 4) * 2                                   # even diagonal (keeps Im tau > 0 irrelevant)
    T = tp.sample_tau(100 + trial, lo=2.5, hi=3.5); tau = D / 2.0 + 1j * (T.imag + np.eye(4))
    V = tp.lvl22_const(tau)
    VmT = st.rule_T(V, -D); VpT = st.rule_T(V, D)
    worst = max(worst, np.abs(V.conj() - VmT).max() / np.abs(V).max()); wc = max(wc, np.abs(V.conj() - VpT).max() / np.abs(V).max())
print("validated: max |conj(V) - V_{T_{-D}}| / max|V| = %.2e (3 random D in Sym_4(Z), all 4096 lifted entries, NO free scalar)" % worst)
print("control:  T_{+D} instead: %.2e" % wc)
print("=> Frobenius acts on the dictionary by the explicit symplectic change T_{-D} (here); the null point is real iff")
print("   T_{-D} fixes the structure; for D = 0 (pure imaginary tau) this is trivial: V, Q in R.")

# ---------------------------------------------------------------- 2. which kernels keep the walk real?
hdr("2. Real start (tau pure imaginary): kernels K = gamma<K0> sorted by Re(gamma.tau)")
tau = tp.sample_tau_real(31, lo=2.5, hi=3.5); V = tp.lvl22_const(tau)
print("   start: max |Im V| = %.2e ; max |Im Q| = %.2e" % (np.abs(V.imag).max(), np.abs(tp.Q_of_V(V).imag).max()))
a = V[:, 0].copy(); D0 = tp.dup(a)
print("   standard kernel K0: all D[al] real, min D[al] = %.3e > 0  (ONE real square class); Q' real: max|Im| = %.2e" % (
    D0.real.min(), np.abs(tp.Q_of_V(tp.step_Vp(V, np.sign(np.sqrt(D0.real)))).imag).max()))
def classify(word):
    Vg, gamma = st.apply_word(V, word, zoo); tg = tp.siegel(gamma, tau)
    re_im = np.abs(tg.real).max(); re_2Z = np.abs((tg.real / 2) - np.round(tg.real / 2)).max()
    Dg = tp.dup(Vg[:, 0].copy()); r = Dg / Dg[0]
    kind = "Re=0   " if re_im < 1e-9 else ("Re in 2Z" if re_2Z < 1e-9 else "Re ne 2Z")
    return kind, np.abs(Vg.imag).max() / np.abs(Vg).max(), np.abs(Dg.imag).max() / np.abs(Dg).max(), np.abs(r.imag).max(), (r.real > 0).all(), tg
tests = [["S"], ["Dswap01"], ["Dshear01"], ["S", "Dswap12"], ["T_00", "T_00", "T_00", "T_00"], ["T_01", "T_01", "T_01", "T_01"],
         ["T_00"], ["T_00", "T_00"], ["T_01"], ["S", "T_00"], ["T_01", "Dswap01", "S", "T_23"]]
print("   %-30s %-8s %-12s %-12s %-14s %s" % ("gamma", "Re(g.tau)", "max|Im V_g|", "max|Im D_g|", "max|Im ratios|", "all ratios > 0"))
for word in tests:
    kind, imV, imD, imr, pos, tg = classify(word)
    print("   %-30s %-8s %-12.1e %-12.1e %-14.1e %s" % (" ".join(word), kind, imV, imD, imr, pos))
print("   reading: (a) Re(gamma.tau)=0 (S, D_L and products): V_gamma real, all D_gamma[al] > 0 -- ONE real square class, codomain real.")
print("            (b) T_B-type kernels: the T1 phases are mu_8-valued, so over R the classes get twisted: T_00^4 gives the sign")
Vg, gamma = st.apply_word(V, ["T_00"] * 4, zoo); Dg = tp.dup(Vg[:, 0].copy()); r = Dg / Dg[0]
print("                pattern D[al].(-1)^{al_0} > 0 (min %+.3f): two classes over R, ONE over R(i); T_00^2 gives classes {1,-i}." % (
    (r.real * np.array([(-1.0) ** (al & 1) for al in range(16)])).min()))
print("                Over F_{q^2} (i, zeta_8 in the field) these twists are squares, so they are harmless there.")
print("            (c) T_00, T_01, S.T_00 (Re not in 2Z): the codomain has no real standard structure at all (Sec. 3); over F_q")
print("                this is the case of 4-torsion lifts that are not F-rational: the induced structure is not F-rational.")
# ---------------------------------------------------------------- 3. rationalizing a non-real induced structure
hdr("3. Kernel with non-real lifts (T_00<K0>): is there a structure change gamma' making the codomain state real?")
gamma1 = st.apply_word(V, ["T_00"], zoo)[1]; tg1 = tp.siegel(gamma1, tau); tp_ = tg1 / 2
found = None
for L in (1, 2, 3):
    for word in itertools.product(names, repeat=L):
        g = np.eye(8, dtype=int)
        for nm in word: g = next(z for z in zoo if z[0] == nm)[1] @ g
        if np.abs(tp.siegel(g, tp_).real).max() < 1e-9: found = (word, g); break
    if found: break
if found:
    word, g = found; print("   found gamma' = %s with Re(gamma'.(gamma.tau/2)) = 0" % " ".join(word))
else:
    print("   NO word of length <= 3 over the %d generators makes Re(gamma'.((tau+E_00)/2)) vanish -> no real standard" % len(names))
    print("   structure on this codomain. Lattice reason: Lambda_B = Z^4 + (tau+E_00)Z^4/2 does not split as Lambda_R (+) Lambda_I")
    print("   (Lambda_B/(Lambda_R+Lambda_I) has order 2: the vector (tau+E_00)e_0/2 = tau e_0/2 + e_0/2 is neither real nor")
    print("   purely imaginary), so the real torus has no pure-imaginary period matrix (non-split real type).")
    print("   Over F_q this is the case 'the kernel's 4-torsion lifts are not F-rational': the induced level-4 structure is")
    print("   not F-rational and the codomain null point is defined over an extension.  Recipe: choose kernels whose 4-torsion")
    print("   lifts are F-rational (Sec. 2 'REAL' kernels: S, D_L, T_{2B}, ...), or work over the extension.")
# control for the search: the S-kernel's codomain period is pure imaginary (gamma' = identity works)
print("   control: for the S-kernel, (S.tau)/2 is pure imaginary: max|Re| = %.1e" % np.abs(tp.siegel(st.apply_word(V, ["S"], zoo)[1], tau).real / 2).max())
print("\n(Sec. 2/3 form the over-C shadow of the F_q theorem; the theorem itself and the recipe are stated in RESULTS.md.)")
