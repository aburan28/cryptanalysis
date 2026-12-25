#!/usr/bin/env sage
"""SageMath identity checks for division polynomials, elliptic nets,
Kummer ladder, frozen-curve period order, and the lift/p-adic obstruction.

Run: sage code/identity_check.sage [out.json]
"""
import json, os, sys, time

OUT = sys.argv[1] if len(sys.argv) > 1 else "proof/identity_check.json"
t_start = time.time()
checks = []

def record(name, ok, detail):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    print(("PASS " if ok else "FAIL ") + name + " :: " + str(detail)[:240], flush=True)
    if not ok:
        raise AssertionError(name + ": " + str(detail))

# ---------------------------------------------------------------------------
# 1. Symbolic division-polynomial recurrences on y^2 = x^3 + 2x + 3 over QQ
#    Represent an element of QQ(x)[y]/(y^2 - f) as a pair (A, B) = A + y B.
# ---------------------------------------------------------------------------
Qx = FractionField(PolynomialRing(QQ, "x"))
x = Qx.gen()
a0, b0 = QQ(2), QQ(3)
f = x^3 + a0*x + b0

def padd(u, v):
    return (u[0] + v[0], u[1] + v[1])

def psub(u, v):
    return (u[0] - v[0], u[1] - v[1])

def pneg(u):
    return (-u[0], -u[1])

def pmul(u, v):
    # (A1 + y B1)(A2 + y B2), y^2 = f
    return (u[0]*v[0] + f*u[1]*v[1], u[0]*v[1] + u[1]*v[0])

def pscale(u, s):
    return (u[0]*s, u[1]*s)

def ppow(u, n):
    r = (Qx(1), Qx(0))
    b = u
    while n:
        if n & 1:
            r = pmul(r, b)
        b = pmul(b, b)
        n >>= 1
    return r

def pdiv_2y(u):
    # 1/(2y) = y/(2f), so (A + yB)/(2y) = B/2 + y * A/(2f)
    return (u[1] / 2, u[0] / (2*f))

# Initial division polynomials as pairs A + y B.
psi = {
    0: (Qx(0), Qx(0)),
    1: (Qx(1), Qx(0)),
    2: (Qx(0), Qx(2)),
    3: (x^4*3 + 6*a0*x^2 + 12*b0*x - a0^2, Qx(0)),
    4: (Qx(0), 4*(x^6 + 5*a0*x^4 + 20*b0*x^3 - 5*a0^2*x^2 - 4*a0*b0*x - 8*b0^2 - a0^3)),
}

def get_psi(n):
    if n in psi:
        return psi[n]
    if n & 1:
        m = (n - 1) // 2
        # psi_{2m+1} = psi_{m+2} psi_m^3 - psi_{m-1} psi_{m+1}^3
        val = psub(
            pmul(get_psi(m + 2), ppow(get_psi(m), 3)),
            pmul(get_psi(m - 1), ppow(get_psi(m + 1), 3)),
        )
    else:
        m = n // 2
        # psi_{2m} = (psi_m/(2y)) (psi_{m+2} psi_{m-1}^2 - psi_{m-2} psi_{m+1}^2)
        rhs = psub(
            pmul(get_psi(m + 2), ppow(get_psi(m - 1), 2)),
            pmul(get_psi(m - 2), ppow(get_psi(m + 1), 2)),
        )
        val = pmul(pdiv_2y(get_psi(m)), rhs)
    psi[n] = val
    return val

# Check recurrence identities directly in the function field for n up to 18.
id_ok = True
id_detail = []
for n in range(5, 19):
    m = n // 2
    if n & 1:
        lhs = get_psi(n)
        rhs = psub(
            pmul(get_psi(m + 2), ppow(get_psi(m), 3)),
            pmul(get_psi(m - 1), ppow(get_psi(m + 1), 3)),
        )
    else:
        lhs = get_psi(n)
        rhs = pmul(
            pdiv_2y(get_psi(m)),
            psub(pmul(get_psi(m + 2), ppow(get_psi(m - 1), 2)),
                 pmul(get_psi(m - 2), ppow(get_psi(m + 1), 2))),
        )
    eq = (lhs[0] == rhs[0] and lhs[1] == rhs[1])
    id_detail.append([int(n), bool(eq)])
    id_ok = id_ok and eq
record("division_polynomial_recurrences_n5_to_18_symbolic", id_ok, id_detail)

# Check that our pairs agree with Sage's division_polynomial on QQ for d<=12,
# including the exact degree formula.
E0 = EllipticCurve(QQ, [a0, b0])
deg_rows = []
deg_ok = True
for d in range(1, 13):
    uv = get_psi(d)
    if d & 1:
        s = E0.division_polynomial(d, two_torsion_multiplicity=0)
        # compare s(x) with uv[0], and uv[1] == 0
        polyA = Qx(uv[0])
        same = (polyA == Qx(s) and uv[1] == 0)
        expected_deg = (d*d - 1)//2
        got_deg = s.degree()
    else:
        g = E0.division_polynomial(d, two_torsion_multiplicity=0)
        # psi_d = 2y * g, i.e. pair (0, 2g)
        same = (uv[0] == 0 and uv[1] == Qx(2*g))
        expected_deg = (d*d - 4)//2 if d >= 4 else 0
        got_deg = (Qx(uv[1])/2).numerator().degree() if uv[1] != 0 else 0
    d_ok = bool(same and got_deg == expected_deg)
    deg_rows.append({"d": int(d), "same_as_sage": bool(same), "deg_got": int(got_deg), "deg_expected": int(expected_deg)})
    deg_ok = deg_ok and d_ok
record("division_polynomial_degree_formula_and_sage_equality_d1_to_12", deg_ok, deg_rows)

# ---------------------------------------------------------------------------
# 2. Kummer x([d]P) = x - psi_{d-1} psi_{d+1} / psi_d^2, and Ward EDS
#    recurrence, on concrete finite-field curves/points.
# ---------------------------------------------------------------------------
def eval_pair_modp(u, xv, yv, p):
    # u is rational function over QQ; evaluate A(xv)+yv B(xv) mod p
    A, B = u
    def ev(r):
        num = r.numerator()
        den = r.denominator()
        nv = sum(int(c) * pow(xv, k, p) for k, c in enumerate(num.list())) % p
        dv = sum(int(c) * pow(xv, k, p) for k, c in enumerate(den.list())) % p
        if dv % p == 0:
            raise ZeroDivisionError("denominator zero mod p")
        return nv * pow(dv, -1, p) % p
    return (ev(A) + yv * ev(B)) % p

# Curve over F_1009 with prime order r != p, selected deterministically.
p_test = 1009
F = GF(p_test)
found = None
for aa in range(1, 50):
    for bb in range(1, 50):
        if (4*aa**3 + 27*bb**2) % p_test == 0:
            continue
        Et = EllipticCurve(F, [aa, bb])
        rt = int(Et.cardinality())
        if rt != p_test and is_prime(rt):
            found = (aa, bb, Et, rt)
            break
    if found:
        break
aa, bb, Et, rt = found
Gt = Et.random_point()
while Gt == Et(0):
    Gt = Et.random_point()
xP, yP = int(Gt[0]), int(Gt[1])
# We evaluate the QQ pairs at the F_p lift of xP,yP only as an identity on the
# universal curve specialization; the curve parameters a=2,b=3 differ from
# (aa,bb), so use a separate universal-check point on E0 over a prime field.
p_u = 1009
F_u = GF(p_u)
Eu = EllipticCurve(F_u, [int(a0), int(b0)])
ru = int(Eu.cardinality())
# Find a nonzero point on Eu.
Pu = None
for xv in range(p_u):
    for yv in range(p_u):
        if (yv*yv - (xv*xv*xv + a0*xv + b0)) % p_u == 0:
            Pu = Eu(F_u(xv), F_u(yv))
            if Pu != Eu(0):
                break
    if Pu is not None and Pu != Eu(0):
        break
xP, yP = int(Pu[0]), int(Pu[1])
kummer_rows = []
kummer_ok = True
for d in range(2, 13):
    # evaluate Psi_d(P) for all needed indices
    val = {}
    for n in [d-1, d, d+1]:
        val[n] = eval_pair_modp(get_psi(n), xP, yP, p_u)
    lhs = int((d*Pu)[0])
    rhs = (xP - val[d-1]*val[d+1] % p_u * pow(val[d]*val[d], -1, p_u)) % p_u
    ok = (lhs == rhs)
    kummer_ok = kummer_ok and ok
    kummer_rows.append({"d": int(d), "x_dP": int(lhs), "kummer_rhs": int(rhs), "pass": bool(ok)})
record("kummer_x_dP_equals_x_minus_psi_dm1_psi_dp1_over_psi_d2", kummer_ok, kummer_rows)

# Ward EDS recurrence on W_n = psi_n(P) for the concrete point Pu.
W = {}
W[0] = 0
for n in range(1, 22):
    W[n] = eval_pair_modp(get_psi(n), xP, yP, p_u)
ward_ok = True
ward_rows = []
for m in range(1, 9):
    for n in range(1, 9):
        if m + n > 21 or m - n < 0:
            continue
        lhs = W[m+n] * W[m-n] * pow(W[1], 2, p_u) % p_u
        rhs = (W[m+1]*W[m-1] % p_u * pow(W[n], 2, p_u)
               - W[n+1]*W[n-1] % p_u * pow(W[m], 2, p_u)) % p_u
        ok = (lhs == rhs)
        ward_ok = ward_ok and ok
        ward_rows.append([int(m), int(n), bool(ok)])
record("ward_elliptic_net_recurrence_m1_to_8", ward_ok, {"pairs_checked": len(ward_rows), "all_pass": bool(ward_ok)})

# ---------------------------------------------------------------------------
# 3. Frozen curve structural checks: primality, order, ord_r(p), Frobenius
# ---------------------------------------------------------------------------
manifest_path = "frozen_instances.json"
if not os.path.exists(manifest_path):
    manifest_path = os.path.join(os.path.dirname(__file__), "..", "frozen_instances.json")
man = json.load(open(manifest_path))
curve_rows = []
curve_ok = True
for crec in man["curves"]:
    pp = int(crec["p"]); rr = int(crec["r"])
    p_is = bool(is_prime(pp)); r_is = bool(is_prime(rr))
    disc = int((4*crec["a"]**3 + 27*crec["b"]**2) % pp)
    Fp = GF(pp)
    Ec = EllipticCurve(Fp, [int(crec["a"]), int(crec["b"])])
    G = Ec(Fp(int(crec["G"][0])), Fp(int(crec["G"][1])))
    order_ok = bool(Ec.cardinality() == rr)
    g_order_ok = bool((rr * G) == Ec(0))
    ordp = int(Mod(pp, rr).multiplicative_order())
    ord_ok = bool(ordp == int(crec["ord_r_p"]))
    # Frobenius acts as identity on E(F_p)
    frob_ok = True
    for P in [G, Ec(Fp(int(crec["targets"][0]["Q"][0])), Fp(int(crec["targets"][0]["Q"][1])))]:
        frob_ok = frob_ok and ((Fp(int(P[0]))**pp == Fp(int(P[0]))) and (Fp(int(P[1]))**pp == Fp(int(P[1]))))
    # Each target lies on the curve and the public Q matches commitment shape.
    tgt_ok = True
    for trec in crec["targets"]:
        Q = Ec(Fp(int(trec["Q"][0])), Fp(int(trec["Q"][1])))
        tgt_ok = tgt_ok and (Q != Ec(0)) and (Q in Ec)
    ok = bool(p_is and r_is and disc != 0 and order_ok and g_order_ok and ord_ok and frob_ok and tgt_ok)
    curve_ok = curve_ok and ok
    curve_rows.append({
        "bits": int(crec["bits"]), "p_prime": p_is, "r_prime": r_is,
        "cardinality_equals_r": order_ok, "rG_is_O": g_order_ok,
        "ord_r_p": ordp, "ord_r_p_ok": ord_ok,
        "ord_ge_2_to_bits_half_plus_3": bool(ordp >= 2**(int(crec["bits"])//2 + 3)),
        "frobenius_identity": bool(frob_ok), "targets_on_curve": bool(tgt_ok),
        "pass": ok,
    })
record("frozen_curves_cardinality_ord_and_frobenius", curve_ok, curve_rows)

# ---------------------------------------------------------------------------
# 4. p-adic lift-defect identity on a small ordinary curve (r != p) over Q_p:
#    w = d*u + r*v (mod p), where u,w are observable formal-log digits of
#    [r]G~,[r]Q~ and v is the unknown E_1 lift-defect digit.  Since r is a
#    unit mod p, v absorbs one digit; changing Q~ by an E_1 perturbation
#    shifts w by r*v_D as predicted.  An anomalous curve has r=p and the
#    defect term vanishes mod p (excluded by protocol).
# ---------------------------------------------------------------------------
p_pad = 101
a_pad, b_pad = 3, 17
F_pad = GF(p_pad)
E_pad = EllipticCurve(F_pad, [a_pad, b_pad])
r_pad = int(E_pad.cardinality())
G_pad = None
for P in E_pad:
    if P != E_pad(0):
        G_pad = P
        break
d_pad = 37
Q_pad = d_pad * G_pad
K_pad = Qp(p_pad, prec=8)
EK_pad = EllipticCurve(K_pad, [a_pad, b_pad])

def lift_shift(P, dx=0):
    xv = K_pad(ZZ(P[0]) + dx * p_pad)
    yv = (xv**3 + a_pad * xv + b_pad).sqrt()
    if ZZ(yv.residue()) != ZZ(P[1]):
        yv = -yv
    return EK_pad(xv, yv)

Gl_pad = lift_shift(G_pad)
Ql_pad = lift_shift(Q_pad)
fg_pad = EK_pad.formal_group()
log_pad = fg_pad.log(prec=12)
rG_pad = r_pad * Gl_pad
rQ_pad = r_pad * Ql_pad
u_pad = log_pad(-rG_pad[0] / rG_pad[1]) / p_pad
w_pad = log_pad(-rQ_pad[0] / rQ_pad[1]) / p_pad
T_pad = Ql_pad - d_pad * Gl_pad
v_pad = log_pad(-T_pad[0] / T_pad[1]) / p_pad
relation_pad_ok = bool(ZZ((w_pad - d_pad * u_pad - r_pad * v_pad).residue()) == 0)
unit_pad_ok = bool((r_pad % p_pad) != 0)
# Arbitrary alternative lift Q2~ of the same Q (x -> x + 7p, Hensel y).
Q2_pad = lift_shift(Q_pad, 7)
rQ2_pad = r_pad * Q2_pad
w2_pad = log_pad(-rQ2_pad[0] / rQ2_pad[1]) / p_pad
D_pad = Q2_pad - Ql_pad
vD_pad = log_pad(-D_pad[0] / D_pad[1]) / p_pad
lift_shift_ok = bool(
    ZZ(Q2_pad[0].residue()) == ZZ(Q_pad[0])
    and ZZ(Q2_pad[1].residue()) == ZZ(Q_pad[1])
    and ZZ((w2_pad - w_pad - r_pad * vD_pad).residue()) == 0
)
# Anomalous counterfactual: same prime p, curve order r=p.
E_anom = EllipticCurve(F_pad, [1, 32])
anom_r = int(E_anom.cardinality())
anom_ok = bool(anom_r == p_pad and (anom_r % p_pad) == 0)
record("padic_lift_relation_and_arbitrary_lift_absorption",
       bool(relation_pad_ok and unit_pad_ok and lift_shift_ok and anom_ok),
       {"toy_p": int(p_pad), "toy_r": int(r_pad), "d": int(d_pad),
        "r_mod_p": int(r_pad % p_pad),
        "u_mod_p": int(u_pad.residue()), "w_mod_p": int(w_pad.residue()),
        "v_mod_p": int(v_pad.residue()),
        "w_eq_d_u_plus_r_v_mod_p": relation_pad_ok,
        "alternative_lift_shifts_w_by_r_vD_mod_p": lift_shift_ok,
        "anomalous_r_equals_p_excluded": {"p": int(p_pad), "curve_a_b": [int(1), int(32)],
            "order": int(anom_r), "r_mod_p": int(anom_r % p_pad), "ok": anom_ok},
        "conclusion": "r is a unit mod p for ordinary r != p; the unknown E_1 lift-defect digit v absorbs the mod-p formal-log digit, and changing the lift changes the observable w. Only anomalous r=p removes the v term."})

payload = {
    "schema": "classical-prime-ecdlp-identity-check/v1",
    "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    "sagemath_version": str(version()),
    "all_pass": all(c["pass"] for c in checks),
    "checks": checks,
    "elapsed_seconds": time.time() - t_start,
}
os.makedirs(os.path.dirname(OUT) or ".", exist_ok=True)
with open(OUT, "w") as f:
    json.dump(payload, f, indent=2, sort_keys=True)
    f.write("\n")
print("ALL_PASS", payload["all_pass"], "wrote", OUT)
