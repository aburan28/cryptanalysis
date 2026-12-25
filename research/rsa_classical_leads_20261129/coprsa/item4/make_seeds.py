#!/usr/bin/env python3
"""Freeze the item-4 seed panel (policy isogeny-labs/experiment-seeds/v1) BEFORE any run.
Local development check, not a benchmark record, [pcc:unverified].
Run once; refuses to overwrite seeds.json."""
import hashlib, json, os, sys, datetime
if os.path.exists("seeds.json"):
    sys.exit("seeds.json already frozen; refusing to overwrite")
POLICY = "isogeny-labs/experiment-seeds/v1"
BASE = os.urandom(8).hex()
def seed_hex(stream): return hashlib.sha256(f"{POLICY}|{BASE}|{stream}".encode()).hexdigest()
def u64(stream): return int(seed_hex(stream)[:16], 16)
add = json.load(open("../seeds_addendum.json"))
add_inst = {}
for c in add["cells"]:
    add_inst[(c["bits"], c["replicate"])] = c["instance_seed_hex"]
cells = []
def order(stream):  # ABBA, first arm chosen by the stream's seed parity (A = unchecked, B = checked)
    return ["A", "B", "B", "A"] if int(seed_hex(stream)[0], 16) % 2 == 0 else ["B", "A", "A", "B"]
# Coppersmith / Howgrave-Graham partial-p cells: (bits_n, m, k_known, role, expected_checked_result)
cm = [(384, 4, 116, "regress_unreduced_must_Err", "Err"),
      (384, 3, 119, "control_must_Ok", "Ok"),
      (256, 4, 80, "control_must_Ok", "Ok"),
      (256, 3, 82, "control_must_Ok", "Ok")]
for bits, m, k, role, exp in cm:
    for rep in range(3):
        st = f"coprsa/item4/{bits}/{m}/{k}/{rep}"
        inst_stream = f"coprsa/item4/{bits}/inst/{rep}"
        cells.append(dict(kind="coppersmith", cell_id=f"{role}:{st}", role=role, expected=exp, stream=st,
            instance_stream=inst_stream, instance_seed_hex=seed_hex(inst_stream), bits=bits, m=m, k=k,
            replicate=rep, delta=0.99, arm_order=order(st), instance_source="item4 base seed"))
# pinned: the very instances of coprsa/seeds_addendum.json (384-bit N, m=4,k=116 returned Ok unreduced there)
for bits, m, k, role, exp in cm[:2]:
    for rep in range(3):
        st = f"coprsa/item4/pinned/{bits}/{m}/{k}/{rep}"
        cells.append(dict(kind="coppersmith", cell_id=f"{role}_pinned_addendum:{st}", role=role + "_pinned_addendum",
            expected=exp, stream=st, instance_stream=f"addendum:coprsa/{bits}/inst/{rep}",
            instance_seed_hex=add_inst[(bits, rep)], bits=bits, m=m, k=k, replicate=rep, delta=0.99,
            arm_order=order(st), instance_source="coprsa/seeds_addendum.json (base 7a22e12366c44ae4)"))
# ECDSA HNP (Boneh-Venkatesan lattice as built in hnp_ecdsa.rs), real signatures from seeded d and nonces
hnp = [("p384", 384, 288, 8, "Lll,LllHp", 3), ("p521", 521, 384, 8, "LllHp", 3), ("p256", 256, 192, 8, "Lll", 3)]
for curve, nb, kb, m, arms, reps in hnp:
    for rep in range(reps):
        st = f"coprsa/item4/hnp/{curve}/{kb}/{m}/{rep}"
        cells.append(dict(kind="hnp", cell_id=f"hnp_must_Ok:{st}", role="hnp_must_Ok", expected="Ok", stream=st,
            curve=curve, n_bits=nb, k_bits=kb, m=m, d_seed_u64=u64(st + "/d"), k_seed_u64=u64(st + "/k"),
            delta_lll=0.75, reductions=arms.split(","), replicate=rep, arm_order=order(st)))
out = dict(policy=POLICY, study_id="coprsa-item4-lll-postcondition-local-dev-20261129",
    label="local development check, not a benchmark record, [pcc:unverified]",
    frozen_at_utc=datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    base_seed_hex=BASE,
    prng=dict(name="ChaCha12 via rand 0.8 rand::rngs::StdRng::from_seed (instances); StdRng::seed_from_u64 (HNP d and nonces)",
              derivation="seed32 = SHA-256(utf8(policy|base_seed_hex|stream)); u64 seeds = first 8 bytes of seed32 of stream+'/d' or '/k' (big endian)",
              deterministic_primality="Miller-Rabin, fixed bases = first 24 primes (same generator as coprsa_panel synthetic_instance, p,q = two bits/2-bit primes in order, p<q)"),
    arms=dict(A="unchecked reducer (pre-change behaviour: lll_reduce_hp_impl / lll_reduce_unchecked)",
              B="public lll_reduce_hp / lll_reduce with the exit postcondition",
              C="is_lll_reduced on A's output (the postcondition on its own)"),
    order_rule="ABBA per cell, first arm from parity of the stream's seed; cells run in file order; no re-seeding between trials",
    cells=cells)
json.dump(out, open("seeds.json", "w"), indent=1)
open("seeds.sha256", "w").write(hashlib.sha256(open("seeds.json", "rb").read()).hexdigest() + "  seeds.json\n")
print(len(cells), "cells; base", BASE)
