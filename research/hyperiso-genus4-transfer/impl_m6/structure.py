"""structure.py -- STRUCTURE CHANGES on the LIFTED level-(2,2) constants (16 x 256 arrays V[al,b],
al in (Z/2)^4, b in (Z/4)^4 with the lift rule V[al,b0+2k] = (-1)^{al.k} V[al,b0]).

For gamma in Sp_8(Z) the new-period constants V_gamma[al',b'] := Theta[al'/2; b'/2](0 | gamma.tau)
are a PERMUTATION WITH PHASES of the old lifted array (classical T1 rules, derived from the series,
with the lifted second characteristics handled by the lift rule on both sides):

  S   (tau -> -tau^-1):  V_S[al',b']    = C_S e^{pi i (al'.b')/2} (-1)^{al'.bpr'} V[bpr', al']
  T_B (tau -> tau + B):  V_TB[al',b']   = e^{-pi i a'Ba - pi i a'diag B} V[al', b0],
                          b_full = b' + B al' + diag(B) (integer vector), b0 = b_full mod 4   (a = al'/2)
  D_L (tau -> L tau L^t):V_DL[al',b']   = V[al, b0],   al = L^t al' mod 2,   b0 = (L^{-1} b') mod 4.
An INTEGER index vector b_full (second characteristic b_full/2) is reduced mod 4 WITHOUT a sign: the
lift sign (-1)^{al.k} belongs to index shifts by 2k (second-char shift k), and b_full = b0 + 4k is a
second-char shift 2k.  The only sign in these rules is S's (-1)^{al'.bpr'} (second char -al'/2 = al'/2 - al').
Here bpr' = b' mod 2 (bit code), al' used as a base-4 code has digits = its bits; C_S is a common
scalar (det factor; projectively irrelevant).  Words are composed left to right: for the word
[g1,...,gn] (gamma = gn...g1) apply rule_g1, then rule_g2, ... to the running array.
"""
import numpy as np
from theta_pt import G, N2, N4, popc, bits, digs, code_c, code_u, add4, siegel, SpS, SpT, SpD, B2, C4

def _red(b_full):
    """integer vector -> (b0 in (Z/4)^4, k in Z^4) with b_full = b0 + 4k."""
    b0 = b_full % 4; return b0, (b_full - b0) // 4

def rule_S(V, CS=1.0):
    out = np.zeros_like(V)
    for alp in range(N2):
        alv = bits(alp)
        for bp in range(N4):
            d = digs(bp); bprp = code_u(d % 2)
            out[alp, bp] = np.exp(0.5j * np.pi * (alv @ d)) * (-1) ** popc(alp & bprp) * V[bprp, code_c(alv)]
    return CS * out

def rule_T(V, B):
    B = np.asarray(B, int); out = np.zeros_like(V); dB = np.diag(B).copy()
    for alp in range(N2):
        alv = bits(alp); a = alv / 2.0
        ph = np.exp(-1j * np.pi * (a @ B @ a) - 1j * np.pi * (a @ dB))
        for bp in range(N4):
            b0, k = _red(digs(bp) + B @ alv + dB)
            out[alp, bp] = ph * V[alp, code_c(b0)]
    return out

def rule_D(V, L):
    L = np.asarray(L, int); Li = np.linalg.inv(L).round().astype(int); out = np.zeros_like(V)
    for alp in range(N2):
        al = code_u(np.asarray(L.T @ bits(alp), int) % 2)
        for bp in range(N4):
            b0, k = _red(Li @ digs(bp))
            out[alp, bp] = V[al, code_c(b0)]
    return out

# generator zoo (names, Sp matrices, rules)
def gens():
    E = lambda i, j: np.eye(G, dtype=int)[[i]].T @ np.eye(G, dtype=int)[[j]]
    zoo = []
    zoo.append(("S", SpS(), lambda V: rule_S(V)))
    for i in range(G):
        zoo.append(("T_%d%d" % (i, i), SpT(E(i, i)), (lambda B: (lambda V: rule_T(V, B)))(E(i, i))))
    for i in range(G):
        for j in range(i + 1, G):
            B = E(i, j) + E(j, i)
            zoo.append(("T_%d%d" % (i, j), SpT(B), (lambda B: (lambda V: rule_T(V, B)))(B)))
    for i in range(G):
        for j in range(i + 1, G):
            L = np.eye(G, dtype=int)[[k if k not in (i, j) else (j if k == i else i) for k in range(G)]]
            zoo.append(("Dswap%d%d" % (i, j), SpD(L), (lambda L: (lambda V: rule_D(V, L)))(L)))
            L = np.eye(G, dtype=int); L[i, j] = 1
            zoo.append(("Dshear%d%d" % (i, j), SpD(L), (lambda L: (lambda V: rule_D(V, L)))(L)))
    return zoo

def apply_word(V, word, zoo):
    """word = list of generator names; returns (V_gamma, gamma).  gamma = g_n ... g_1."""
    g = np.eye(2 * G, dtype=int)
    for name in word:
        nm, M, rule = next(z for z in zoo if z[0] == name)
        V = rule(V); g = M @ g
    return V, g
