#!/usr/bin/env python3
"""Write seeds.json for the LEAD-3 COPRSA local development panel.

Policy isogeny-labs/experiment-seeds/v1.  Run BEFORE the panel; the panel
binary re-derives every seed from the manifest's base seed and refuses a
mismatch.  Derivation: seed32 = SHA-256(POLICY | base_seed_hex | stream),
the 32 bytes seed ChaCha12 (rand 0.8.8 StdRng::from_seed).
"""
import hashlib, json, sys

POLICY = "isogeny-labs/experiment-seeds/v1"
BASE = hashlib.sha256(b"isogeny-labs/coprsa/lead3/2026-11-29").hexdigest()[:16]  # 64-bit master seed, hex
RSA155_N = "10941738641570527421809707322040357612003732945449205990913842131476349984288934784717997257891267332497625752899781833797076537244027146743531593354333897"
RSA155_P = "102639592829741105772054196573991675900716567808038066803341933521790711307779"

def seed(stream):
    return hashlib.sha256(f"{POLICY}|{BASE}|{stream}".encode()).hexdigest()

def arm_order(rep):  # ABBA counterbalancing over replicates
    a = ["lll_hp", "compress", "lll_f64"]
    return a if rep % 2 == 0 else a[::-1]

cells = []
def add(instance, bits, m, k, rep, role):
    tag = "512pub" if instance == "rsa155" else str(bits)
    stream = f"coprsa/{tag}/{m}/{k}/{rep}"
    inst_stream = f"coprsa/{tag}/inst/{0 if instance == 'rsa155' else rep}"
    cells.append(dict(
        cell_id=f"{role}:{stream}", stream=stream, instance_stream=inst_stream,
        instance=instance, bits=bits, m=m, k=k, replicate=rep, role=role,
        arm_order=arm_order(rep), cell_seed_hex=seed(stream), instance_seed_hex=seed(inst_stream)))

M = [3, 4, 5]
# Theory: p has 256 bits; Howgrave-Graham reach is about N^(1/4) = 128 unknown bits,
# i.e. 128 KNOWN bits of p.  The card's "272..248 of 512, bound 256" is corrected to the
# same offsets (+16..-8 bits, negative control -16) around the real bound of 128 known bits.
PRIMARY_K = [144, 140, 136, 132, 128, 124, 120]
NEG_K = [112]
for inst in ("rsa155", "syn"):
    for m in M:
        for k in PRIMARY_K:
            for r in range(8):
                add(inst, 512, m, k, r, "primary" if inst == "rsa155" else "synthetic_primary")
        for k in NEG_K:
            for r in range(8):
                add(inst, 512, m, k, r, "negative_control" if inst == "rsa155" else "synthetic_negative_control")
# Supplementary (NOT preregistered by the card): locate the reach edge on 8 distinct synthetic N.
EDGE_K = [160, 156, 152, 148, 146, 142, 138]
for m in M:
    for k in EDGE_K:
        for r in range(8):
            add("syn", 512, m, k, r, "edge_scan")
# Literal card values (k counts known bits of a 256-bit p; k > 256 is undefined, k <= 256 is
# trivially recoverable): run once to document the preregistration defect.
for m in M:
    for k in [272, 268, 264, 260, 256, 252, 248, 240]:
        add("rsa155", 512, m, k, 0, "literal_card")
# H1 at full size (synthetic: the RSA-1024/2048 challenge digits are not available offline).
for bits, ks in ((2048, [584, 496]), (1024, [312, 240])):
    for m in ([4, 5] if bits == 2048 else [4]):
        for k in ks:
            for r in range(3):
                add("syn", bits, m, k, r, f"h1_{bits}")

ids = [c["cell_id"] for c in cells]
assert len(ids) == len(set(ids)), "duplicate cell ids"
streams = [c["stream"] for c in cells if c["role"] != "x"]
manifest = dict(
    policy=POLICY, study_id="coprsa-lead3-local-dev-20261129", schema_version=1,
    label="local development check, not a benchmark record, [pcc:unverified]",
    base_seed_hex=BASE,
    prng=dict(name="ChaCha12 via rand 0.8.8 rand::rngs::StdRng::from_seed", seed_bytes=32,
              derivation="seed32 = SHA-256(utf8(policy + '|' + base_seed_hex + '|' + stream))",
              deterministic_primality="Miller-Rabin, fixed bases = first 24 primes (no OS randomness)"),
    streams=dict(
        instance_synthetic="coprsa/<bits>/inst/<replicate>: p, q = two 256- (bits/2-) bit primes drawn in order from the instance seed; shared by every m, k, arm of that replicate (paired)",
        instance_public="coprsa/512pub/inst/0: RSA-155 is fixed; no randomness is drawn, replicates are repeated timings",
        cell="coprsa/<bits>/<m>/<k>/<replicate> (public cells use bits label 512pub); the cell seed is recorded for provenance; no cell draws randomness beyond the instance",
        arm_order="ABBA counterbalancing: even replicate lll_hp,compress,lll_f64; odd replicate reversed"),
    public_instance=dict(name="RSA-155 (RSA-512, RSA Factoring Challenge, factored 1999)", n=RSA155_N, p=RSA155_P,
                         check="p*q == n and Miller-Rabin(p), Miller-Rabin(n//p) verified by multiplication in this session"),
    lll_delta=0.99, t_equals_m=True, wall_cap_secs_per_reduction=600,
    cells=cells)
json.dump(manifest, open("seeds.json", "w"), indent=1)
print(len(cells), "cells;", sum(len(c["arm_order"]) for c in cells), "reductions")
