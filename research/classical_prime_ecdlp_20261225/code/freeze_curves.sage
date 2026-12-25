#!/usr/bin/env sage
"""Freeze deterministic prime-order prime-field curves and target commitments.

Public output contains only (p,a,b,G,Q,r) plus public diagnostics. Scalars are
written to the companion secrets file, whose SHA-256 is committed in the public
manifest before any solver run. No solver imports the secrets file.
"""
import hashlib, json, os, sys, time

BITS = [int(x) for x in [16, 20, 24, 28, 32]]
OUTDIR = sys.argv[1] if len(sys.argv) > 1 else "."
TAG = "clyde-frog-prime-ecdlp-v1"
NSEC_PER_TARGET = int(5)

def H(*parts):
    h = hashlib.sha256()
    for x in parts:
        h.update(str(x).encode())
        h.update(b"|")
    return h.hexdigest()

def Hmod(*parts, mod):
    return int(H(*parts)[:32], 16) % mod

def canonical_point(P):
    return [int(P[0]), int(P[1])]

curves = []
secrets = []
manifest = {
    "schema": "classical-prime-ecdlp-frozen/v1",
    "tag": TAG,
    "bits_ladder": BITS,
    "targets_per_curve": NSEC_PER_TARGET,
    "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    "generator": "code/freeze_curves.sage (SageMath 10.9, deterministic SHA-256 seeds)",
    "curves": [],
}

for bits in BITS:
    p = previous_prime(2**bits)
    assert p.nbits() == bits
    F = GF(p)
    attempt = 0
    found = None
    while found is None:
        attempt += 1
        a = Hmod(TAG, "curve", bits, attempt, "a", mod=p)
        b = Hmod(TAG, "curve", bits, attempt, "b", mod=p)
        disc = (4*a^3 + 27*b^2) % p
        if disc == 0:
            continue
        E = EllipticCurve(F, [a, b])
        r = int(E.cardinality())
        if r == p or not is_prime(r):
            continue
        if r < 2**(bits - 1):
            continue
        ordp = int(Mod(p, r).multiplicative_order())
        # Reject small-embedding-degree / special curves (MOV and friends).
        if ordp < max(2**(bits//2 + 3), 256):
            continue
        # Deterministic generator: first x>=1 whose RHS is a square, with chosen root
        # sign from the hash. Since r is prime, any nonzero point generates E(F_p).
        G = None
        for j in range(0, 10000):
            x = Hmod(TAG, "curve", bits, attempt, "Gx", j, mod=p)
            rhs = (F(x)^3 + F(a)*F(x) + F(b))
            if rhs == 0:
                y = 0
            elif rhs.is_square():
                y = int(rhs.sqrt())
                if Hmod(TAG, "curve", bits, attempt, "Gy", j, mod=2) == 1:
                    y = p - y
            else:
                continue
            P = E(F(x), F(y))
            if P != E(0):
                G = P
                break
        if G is None:
            continue
        # Verify order exactly r and [r]G = O.
        if int((r * G)[0]) != 0 if False else False:
            pass
        if (r * G) != E(0):
            continue
        found = (attempt, int(a), int(b), int(r), ordp, G)
    attempt, a, b, r, ordp, G = found
    t = p + 1 - r
    targets = []
    for ti in range(NSEC_PER_TARGET):
        # Distinct nonzero scalars in [2, r-1]; rejection if collision.
        counter = 0
        while True:
            d = 2 + Hmod(TAG, "target", bits, ti, counter, mod=(r - 2))
            if all(d != rec["d"] for rec in secrets if rec["bits"] == bits):
                break
            counter += 1
        Q = int(d) * G
        commit = H(TAG, "scalar-commitment", bits, ti, d)
        targets.append({
            "target_index": ti,
            "Q": canonical_point(Q),
            "scalar_commitment_sha256": commit,
        })
        secrets.append({"bits": bits, "target_index": ti, "d": int(d), "commitment": commit})
    rec = {
        "bits": bits,
        "curve_index": int(0),
        "p": int(p),
        "a": int(a),
        "b": int(b),
        "discriminant_4a3_27b2": int((4*a**3 + 27*b**2) % p),
        "G": canonical_point(G),
        "r": int(r),
        "trace_t": int(t),
        "hasse_bound_ok": bool(abs(t) <= 2*int(p.isqrt()) + 2),
        "p_mod_r": int(p % r),
        "ord_r_p": int(ordp),
        "ord_r_p_lower_bound": f"2^{(bits//2 + 3)}",
        "attempt": int(attempt),
        "targets": targets,
        "curve_rule": "p=previous_prime(2^bits); first SHA-256-seeded (a,b) with prime #E(F_p)=r and ord_r(p)>=max(256,2^(bits/2+3))",
    }
    curves.append(rec)
    manifest["curves"].append({k: rec[k] for k in ["bits","curve_index","p","a","b","G","r","trace_t","ord_r_p","targets"]})
    print(f"bits={bits} p={p} r={r} t={t} ord_r(p)={ordp} attempt={attempt}", flush=True)

manifest["secrets_file"] = "frozen_secrets.json"
secrets_payload = {
    "schema": "classical-prime-ecdlp-secrets/v1",
    "tag": TAG,
    "note": "Scalars are revealed only after solver output freeze; solver reads only frozen_instances.json.",
    "secrets": secrets,
}
os.makedirs(OUTDIR, exist_ok=True)
pub_path = os.path.join(OUTDIR, "frozen_instances.json")
sec_path = os.path.join(OUTDIR, "frozen_secrets.json")
with open(pub_path, "w") as f:
    json.dump(manifest, f, indent=2, sort_keys=True)
    f.write("\n")
with open(sec_path, "w") as f:
    json.dump(secrets_payload, f, indent=2, sort_keys=True)
    f.write("\n")
sec_sha = hashlib.sha256(open(sec_path, "rb").read()).hexdigest()
# Commit to secrets file hash in public manifest (post-hoc field).
manifest["secrets_sha256_commitment"] = sec_sha
with open(pub_path, "w") as f:
    json.dump(manifest, f, indent=2, sort_keys=True)
    f.write("\n")
print("wrote", pub_path, sec_path, "secrets_sha256", sec_sha, flush=True)
