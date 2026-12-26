#!/usr/bin/env python3
"""External verification against sealed scalars, using an independent group law.

This is the only script that opens frozen_secrets.json.  It is run after all
solver outputs are frozen and records the SHA-256 of the raw ladder before
reading the sealed scalars.
"""
import hashlib, json, os, time

TAG = "clyde-frog-prime-ecdlp-v1"
MASK = (1 << 64) - 1

def H(*parts):
    h = hashlib.sha256()
    for x in parts:
        h.update(str(x).encode())
        h.update(b"|")
    return h.hexdigest()

def padd(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3*x1*x1 + A_CURVE) * pow(2*y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (lam*lam - x1 - x2) % p
    y3 = (lam*(x1 - x3) - y1) % p
    return (x3, y3)

# Independent affine scalar multiplication with globals p, A_CURVE.
def smul(k, P, p, a):
    global A_CURVE
    A_CURVE = a
    R = None; B = P
    while k:
        if k & 1:
            R = padd(R, B, p)
        B = padd(B, B, p)
        k >>= 1
    return R

def main():
    cur_hash = hashlib.sha256(open("data/ladder_raw.json", "rb").read()).hexdigest()
    rep_hash = hashlib.sha256(open("data/ladder_repeat16.json", "rb").read()).hexdigest()
    pub = json.load(open("frozen_instances.json"))
    sec = json.load(open("frozen_secrets.json"))
    raw = json.load(open("data/ladder_raw.json"))["rows"]
    rep = json.load(open("data/ladder_repeat16.json"))["rows"]
    # Commitments and Q = dG.
    secret_map = {}
    commit_ok = True
    q_ok = True
    details = []
    for crec in pub["curves"]:
        p = int(crec["p"]); a = int(crec["a"]); b = int(crec["b"]); r = int(crec["r"])
        for trec in crec["targets"]:
            bits = int(crec["bits"]); ti = int(trec["target_index"])
            matches = [s for s in sec["secrets"] if int(s["bits"]) == bits and int(s["target_index"]) == ti]
            assert len(matches) == 1
            s = matches[0]; d = int(s["d"])
            secret_map[(bits, ti)] = d
            c_ok = (H(TAG, "scalar-commitment", bits, ti, d) == trec["scalar_commitment_sha256"])
            commit_ok = commit_ok and c_ok
            Q = (int(trec["Q"][0]), int(trec["Q"][1]))
            Qc = smul(d, (int(crec["G"][0]), int(crec["G"][1])), p, a)
            okq = (Qc == Q)
            # also check point on curve
            oncurve = ((Q[1]*Q[1] - (Q[0]**3 + a*Q[0] + b)) % p == 0)
            q_ok = q_ok and okq and oncurve
            details.append({"bits": bits, "target_index": ti, "commitment_ok": c_ok, "Q_eq_dG": okq, "on_curve": oncurve})
    # Solver rows: every claimed scalar must equal the sealed d and satisfy dG=Q.
    row_checks = []
    rows_ok = True
    for row in raw:
        bits = int(row["bits"]); ti = int(row["target_index"]); arm = row["arm"]
        d = secret_map[(bits, ti)]
        crec = [c for c in pub["curves"] if int(c["bits"]) == bits][0]
        p = int(crec["p"]); a = int(crec["a"]); G = (int(crec["G"][0]), int(crec["G"][1]))
        Q = tuple(int(x) for x in crec["targets"][ti]["Q"])
        if arm in ("bsgs", "rho", "direct"):
            if row.get("verified"):
                cand = row.get("scalar")
                ok = (cand is not None and int(cand) == d and smul(int(cand), G, p, a) == Q)
            else:
                ok = (row.get("scalar") is None and bool(row.get("censored", False)))
            rows_ok = rows_ok and ok
            row_checks.append({"bits": bits, "target_index": ti, "arm": arm,
                               "verified": bool(row.get("verified")), "censored": bool(row.get("censored")),
                               "scalar_matches_secret_and_curve": bool(ok)})
        elif arm == "bm_probe":
            ok = (int(row["linear_complexity"]) == int(row["L"]) == 255 and bool(row["full_rank_L"]))
            rows_ok = rows_ok and ok
            row_checks.append({"bits": bits, "target_index": ti, "arm": arm,
                               "linear_complexity": int(row["linear_complexity"]), "full_rank_L": bool(ok)})
        else:
            rows_ok = False
    # Repeatability math equality (16-bit full panel).
    main16 = [r for r in raw if int(r["bits"]) == 16]
    keys = ["arm", "bits", "target_index", "verified", "censored", "scalar",
            "charged_fp_mul_eq_w16", "charged_fp_mul_eq_w0", "charged_fp_mul_eq_w32",
            "counters", "linear_complexity", "steps", "variants"]
    repeat_ok = len(main16) == len(rep) == 20
    for a, b in zip(main16, rep):
        for k in keys:
            if a.get(k) != b.get(k):
                repeat_ok = False
    payload = {
        "schema": "classical-prime-ecdlp-external-verification/v1",
        "verified_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "frozen_output_hashes_before_secret_read": {
            "data/ladder_raw.json": cur_hash,
            "data/ladder_repeat16.json": rep_hash,
        },
        "all_commitments_ok": bool(commit_ok),
        "all_public_Q_eq_dG": bool(q_ok),
        "all_solver_rows_ok": bool(rows_ok),
        "repeat16_math_byte_equal": bool(repeat_ok),
        "rows_verified": len(row_checks),
        "verified_scalar_rows": sum(1 for x in row_checks if x.get("arm") in ("bsgs", "rho", "direct") and x.get("verified")),
        "censored_scalar_rows": sum(1 for x in row_checks if x.get("arm") in ("bsgs", "rho", "direct") and x.get("censored")),
        "target_details": details,
        "row_checks": row_checks,
        "note": "Independent affine group law; no solver code imported. Secrets opened only after recording raw-output hashes.",
    }
    os.makedirs("data", exist_ok=True)
    with open("data/verification_report.json", "w") as f:
        json.dump(payload, f, indent=2, sort_keys=True)
        f.write("\n")
    print(json.dumps({k: payload[k] for k in ["all_commitments_ok", "all_public_Q_eq_dG",
          "all_solver_rows_ok", "repeat16_math_byte_equal", "rows_verified",
          "verified_scalar_rows", "censored_scalar_rows"]}, indent=2))
    print("raw_sha256", cur_hash)

if __name__ == "__main__":
    main()
