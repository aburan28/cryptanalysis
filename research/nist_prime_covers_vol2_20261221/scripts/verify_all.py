#!/usr/bin/env python3
"""Independent replay verifier for Leads 1, 2, and 3."""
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
    with open("data/lead1_covers_44_55.json") as f:
        l1 = json.load(f)
    with open("data/lead2_towers.json") as f:
        l2 = json.load(f)
    with open("data/lead3_pure_ic_cover_bench.json") as f:
        l3 = json.load(f)

    # 1. Generate independent PARI/GP replay script checking Lead 1 & Lead 2 identities from JSON!
    gp_lines = [
        "default(parisizemax, 1G);",
        "pass_cnt = 0; fail_cnt = 0;",
        "chk(cond, msg) = { if(cond, pass_cnt++, fail_cnt++; print(\"FAIL: \", msg)); }",
        "hexpoly(vec, p) = { sum(i=1, #vec, Mod(vec[i], p) * X^(i-1)); }",
        "verify_all() = {"
    ]

    # Lead 1 checks
    for name, c in l1["curves"].items():
        p = c["params"]["p"]
        b = c["params"]["b"]
        n = c["params"]["n"]
        d4 = c["deg4_universal"]
        P4 = "[" + ", ".join(d4["P4"]) + "]"
        H4 = "[" + ", ".join(d4["H4"]) + "]"
        F4 = "[" + ", ".join(d4["F4"]) + "]"
        gp_lines.append(f'  my(p = {p}, b = Mod({b}, {p}), n = {n});')
        gp_lines.append(f'  chk(isprime(p) && isprime(n), "{name} prime p,n");')
        gp_lines.append(f'  my(P4 = hexpoly({P4}, p), H4 = hexpoly({H4}, p), F4 = hexpoly({F4}, p), Q4 = (X^2-1)^2);')
        gp_lines.append(f'  chk(P4^3 - 3*P4*Q4^2 + b*Q4^3 == H4^2 * F4, "{name} deg4 identity");')
        gp_lines.append(f'  chk(poldegree(F4) == 6 && poldisc(F4) != 0, "{name} deg4 smooth genus 2");')
        for idx, p4 in enumerate(c["poly4_covers"]):
            Pp = "[" + ", ".join(p4["P"]) + "]"
            Fp = "[" + ", ".join(p4["F"]) + "]"
            u = p4["u"]
            gp_lines.append(f'  my(u = Mod({u}, p));')
            gp_lines.append(f'  chk(u^4 - 6*u^2 + 4*b*u - 3 == 0, "{name} poly4[{idx}] psi3 root");')
            gp_lines.append(f'  my(Pp = hexpoly({Pp}, p), Fp = hexpoly({Fp}, p));')
            gp_lines.append(f'  my(Hp = deriv(Pp, X) / pollead(deriv(Pp, X)));')
            gp_lines.append(f'  chk(Pp^3 - 3*Pp + b == Hp^2 * Fp && poldisc(Fp) != 0, "{name} poly4[{idx}] identity");')
        if c["iso5"] is not None:
            j0 = c["params"]["j"]
            j5 = c["iso5"]["j5"]
            gp_lines.append(f'  my(phi5 = polmodular(5, 0, \'X, \'Y));')
            gp_lines.append(f'  chk(subst(subst(phi5, \'X, Mod({j5}, p)), \'Y, Mod({j0}, p)) == 0, "{name} Phi5(j5,j0)==0");')

    # Lead 2 checks: cache polmodular per prime
    primes_used = sorted({t["l"] for c in l2["curves"].values() for t in c["towers"]})
    for l in primes_used:
        gp_lines.append(f'  my(phi_{l} = polmodular({l}, 0, \'X, \'Y));')
    for name, c in l2["curves"].items():
        p = l1["curves"][name]["params"]["p"]
        for t in c["towers"]:
            l = t["l"]
            for w in t["walks"]:
                jc = w["j_chain"]
                for step in range(1, len(jc)):
                    gp_lines.append(
                        f'  chk(subst(subst(phi_{l}, \'X, Mod({jc[step]}, {p})), \'Y, Mod({jc[step-1]}, {p})) == 0, '
                        f'"{name} X0({l}^{step}) b{w["branch"]}");'
                    )
    gp_lines.append('  print("PARI_PASS=", pass_cnt, " PARI_FAIL=", fail_cnt);')
    gp_lines.append('}')
    gp_lines.append('verify_all();')
    gp_lines.append('quit')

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

    # 2. Independently verify Lead 3 output root and every solved ECDLP instance!
    recomputed_root = hashlib.sha256(json.dumps(l3["instances"], sort_keys=True).encode()).hexdigest()
    assert recomputed_root == l3["protocol"]["output_root_sha256"], "Output root hash mismatch!"

    l3_checks = 0
    for inst, com in zip(l3["instances"], l3["pre_commitments"]):
        p, b, G, Q = com["p"], com["b"], tuple(com["G"]), tuple(com["Q"])
        for arm in ("arm_rho", "arm_direct_ic", "arm_cover_deg3"):
            if inst[arm]["solved"]:
                d = inst[arm]["d"]
                assert ec_mul(d, G, -3, p) == Q, f"Replay scalar fail in {arm}"
                l3_checks += 1

    cert = {
        "verified_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "pari_gp_checks_passed": pari_pass,
        "pari_gp_checks_failed": pari_fail,
        "lead3_output_root_verified": True,
        "lead3_solved_scalars_replayed": l3_checks,
        "status": "ALL_PASS",
        "artifact_sha256": {
            "data/lead1_covers_44_55.json": sha256_file("data/lead1_covers_44_55.json"),
            "data/lead2_towers.json": sha256_file("data/lead2_towers.json"),
            "data/lead2_factordb.json": sha256_file("data/lead2_factordb.json"),
            "data/lead3_pure_ic_cover_bench.json": sha256_file("data/lead3_pure_ic_cover_bench.json"),
        }
    }
    with open("data/verification_certificate.json", "w") as f:
        json.dump(cert, f, indent=2)
    print(json.dumps(cert, indent=2))

if __name__ == "__main__":
    main()
