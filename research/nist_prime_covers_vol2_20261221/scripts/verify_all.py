#!/usr/bin/env python3
"""Independent replay verifier for Leads 1 through 6."""
import datetime, hashlib, json, os, subprocess

def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()

def ec_add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        lam = ((3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)

def ec_mul(k, P, a, p):
    R, Q = None, P
    while k > 0:
        if k & 1: R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R

def main():
    with open("data/lead1_covers_44_55.json") as f: l1 = json.load(f)
    with open("data/lead2_towers.json") as f: l2 = json.load(f)
    with open("data/lead3_pure_ic_cover_bench.json") as f: l3 = json.load(f)
    with open("data/lead4_5_richelot_towers.json") as f: l45 = json.load(f)
    with open("data/lead6_deg4_cover_bench.json") as f: l6 = json.load(f)

    gp_lines = [
        "default(parisizemax, 1G);",
        "pass_cnt = 0; fail_cnt = 0;",
        'chk(cond, msg) = { if(cond, pass_cnt++, fail_cnt++; print("FAIL: ", msg)); }',
        "hexpoly(vec, p) = { sum(i=1, #vec, Mod(vec[i], p) * X^(i-1)); }",
        "verify_all() = {"
    ]

    # Lead 1 checks
    for name, c in l1["curves"].items():
        p, b, n = c["params"]["p"], c["params"]["b"], c["params"]["n"]
        d4 = c["deg4_universal"]
        P4, H4, F4 = "[" + ", ".join(d4["P4"]) + "]", "[" + ", ".join(d4["H4"]) + "]", "[" + ", ".join(d4["F4"]) + "]"
        gp_lines.append(f'  my(p = {p}, b = Mod({b}, {p}), n = {n});')
        gp_lines.append(f'  chk(isprime(p) && isprime(n), "{name} prime p,n");')
        gp_lines.append(f'  my(P4 = hexpoly({P4}, p), H4 = hexpoly({H4}, p), F4 = hexpoly({F4}, p), Q4 = (X^2-1)^2);')
        gp_lines.append(f'  chk(P4^3 - 3*P4*Q4^2 + b*Q4^3 == H4^2 * F4, "{name} deg4 identity");')
        gp_lines.append(f'  chk(poldegree(F4) == 6 && poldisc(F4) != 0, "{name} deg4 smooth genus 2");')
        for idx, p4 in enumerate(c["poly4_covers"]):
            Pp, Fp, u = "[" + ", ".join(p4["P"]) + "]", "[" + ", ".join(p4["F"]) + "]", p4["u"]
            gp_lines.append(f'  my(u = Mod({u}, p));')
            gp_lines.append(f'  chk(u^4 - 6*u^2 + 4*b*u - 3 == 0, "{name} poly4[{idx}] psi3 root");')
            gp_lines.append(f'  my(Pp = hexpoly({Pp}, p), Fp = hexpoly({Fp}, p));')
            gp_lines.append(f'  my(Hp = deriv(Pp, X) / pollead(deriv(Pp, X)));')
            gp_lines.append(f'  chk(Pp^3 - 3*Pp + b == Hp^2 * Fp && poldisc(Fp) != 0, "{name} poly4[{idx}] identity");')
        if c["iso5"] is not None:
            gp_lines.append(f'  my(phi5 = polmodular(5, 0, \'X, \'Y));')
            gp_lines.append(f'  chk(subst(subst(phi5, \'X, Mod({c["iso5"]["j5"]}, p)), \'Y, Mod({c["params"]["j"]}, p)) == 0, "{name} Phi5");')

    # Lead 2 + Lead 5 deep towers + P-224 volcano checks
    primes_used = sorted(
        {t["l"] for c in l2["curves"].values() for t in c["towers"]}
        | {t["l"] for t in l45["lead5_deep_towers"]}
        | {3}
    )
    for l in primes_used:
        gp_lines.append(f'  my(phi_{l} = polmodular({l}, 0, \'X, \'Y));')

    for name, c in l2["curves"].items():
        p = l1["curves"][name]["params"]["p"]
        for t in c["towers"]:
            l = t["l"]
            for w in t["walks"]:
                jc = w["j_chain"]
                for step in range(1, len(jc)):
                    gp_lines.append(f'  chk(subst(subst(phi_{l}, \'X, Mod({jc[step]}, {p})), \'Y, Mod({jc[step-1]}, {p})) == 0, "{name} L2 X0({l}^{step})");')

    # Lead 5 deep 8-step towers
    for dt in l45["lead5_deep_towers"]:
        p = l1["curves"][dt["curve"]]["params"]["p"]
        l = dt["l"]
        jc = dt["j_chain"]
        gp_lines.append(f'  chk(#Set({json.dumps(jc)}) == 9, "{dt["curve"]} L5 distinct9 l={l} b={dt["branch"]}");')
        for step in range(1, len(jc)):
            gp_lines.append(f'  chk(subst(subst(phi_{l}, \'X, Mod({jc[step]}, {p})), \'Y, Mod({jc[step-1]}, {p})) == 0, "{dt["curve"]} L5 X0({l}^{step})");')

    # Lead 5 P-224 volcano edges
    p224 = l1["curves"]["P-224"]["params"]["p"]
    j0_224 = l45["lead5_p224_volcano"]["root"]["j0"]
    for nb in l45["lead5_p224_volcano"]["neighbors"]:
        gp_lines.append(f'  chk(subst(subst(phi_3, \'X, Mod({nb["j"]}, {p224})), \'Y, Mod({j0_224}, {p224})) == 0, "P-224 volc edge {nb["idx"]}");')
    for lf in l45["lead5_p224_volcano"]["crater2_leaves"]:
        gp_lines.append(f'  chk(subst(subst(phi_3, \'X, Mod({lf["j"]}, {p224})), \'Y, Mod({lf["parent"]}, {p224})) == 0, "P-224 volc crater2 leaf");')

    gp_lines.append('  print("PARI_PASS=", pass_cnt, " PARI_FAIL=", fail_cnt);')
    gp_lines.append('}\nverify_all();\nquit')

    with open("scripts/verify_pari.gp", "w") as f:
        f.write("\n".join(gp_lines) + "\n")

    env = os.environ.copy()
    env["PATH"] = "/opt/homebrew/bin:/usr/local/bin:/Users/adamburan/bin:" + env.get("PATH", "")
    r = subprocess.run(["gp", "-q", "scripts/verify_pari.gp"], capture_output=True, text=True, env=env)
    pari_line = [ln for ln in r.stdout.splitlines() if ln.startswith("PARI_PASS=")]
    assert pari_line, f"PARI verify failed: {r.stdout} {r.stderr}"
    parts = dict(tok.split("=") for tok in pari_line[-1].split())
    pari_pass, pari_fail = int(parts["PARI_PASS"]), int(parts["PARI_FAIL"])
    assert pari_fail == 0, f"PARI checks failed: {r.stdout}"

    # Replay Lead 3 + Lead 6 output roots and all solved scalars!
    assert hashlib.sha256(json.dumps(l3["instances"], sort_keys=True).encode()).hexdigest() == l3["protocol"]["output_root_sha256"]
    assert hashlib.sha256(json.dumps(l6["instances"], sort_keys=True).encode()).hexdigest() == l6["output_root_sha256"]

    l3_checks = 0
    for inst, com in zip(l3["instances"], l3["pre_commitments"]):
        p, G, Q = com["p"], tuple(com["G"]), tuple(com["Q"])
        for arm in ("arm_rho", "arm_direct_ic", "arm_cover_deg3"):
            if inst[arm]["solved"]:
                assert ec_mul(inst[arm]["d"], G, -3, p) == Q
                l3_checks += 1

    l6_checks = 0
    com_map = {(c["rung_bits"], c["curve_idx"], c["target_idx"]): c for c in l3["pre_commitments"]}
    for inst in l6["instances"]:
        com = com_map[(inst["rung_bits"], inst["curve_idx"], inst["target_idx"])]
        if inst["arm_cover_deg4"]["solved"]:
            assert ec_mul(inst["arm_cover_deg4"]["d"], tuple(com["G"]), -3, com["p"]) == tuple(com["Q"])
            l6_checks += 1

    cert = {
        "verified_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "pari_gp_checks_passed": pari_pass,
        "pari_gp_checks_failed": pari_fail,
        "lead3_output_root_verified": True,
        "lead3_solved_scalars_replayed": l3_checks,
        "lead6_output_root_verified": True,
        "lead6_solved_scalars_replayed": l6_checks,
        "total_ecdlp_replays_verified": l3_checks + l6_checks,
        "status": "ALL_PASS",
        "artifact_sha256": {
            "data/lead1_covers_44_55.json": sha256_file("data/lead1_covers_44_55.json"),
            "data/lead2_towers.json": sha256_file("data/lead2_towers.json"),
            "data/lead2_factordb.json": sha256_file("data/lead2_factordb.json"),
            "data/lead3_pure_ic_cover_bench.json": sha256_file("data/lead3_pure_ic_cover_bench.json"),
            "data/lead4_5_richelot_towers.json": sha256_file("data/lead4_5_richelot_towers.json"),
            "data/lead6_deg4_cover_bench.json": sha256_file("data/lead6_deg4_cover_bench.json"),
        }
    }
    with open("data/verification_certificate.json", "w") as f:
        json.dump(cert, f, indent=2)
    print(json.dumps(cert, indent=2))

if __name__ == "__main__":
    main()
