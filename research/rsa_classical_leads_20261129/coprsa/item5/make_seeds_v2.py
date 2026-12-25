#!/usr/bin/env python3
"""Write seeds_v2.json (+ seeds_v2.sha256, bounds_v2.md) for the LEAD-3 COPRSA frozen manifest v2.

SEEDS ONLY.  This script runs no reduction, no panel binary, no fplll.
Policy isogeny-labs/experiment-seeds/v1.  Local development check, not a benchmark
record, [pcc:unverified].

Derivation (same as v1 so the next panel binary needs no new derivation code):
    seed32 = SHA-256(utf8(POLICY + "|" + BASE + "|" + stream))   (hex, 32 bytes)
    the 32 bytes seed rand 0.8.8 StdRng (ChaCha12) via StdRng::from_seed.
BASE is NEW (v2); v1's base seed 7a22e12366c44ae4 is not reused, so v2 instances are held out
from every v1 instance.

Usage:  python3 make_seeds_v2.py          (run from anywhere; writes next to itself)
"""
import hashlib, json, math, os

HERE = os.path.dirname(os.path.abspath(__file__))
POLICY = "isogeny-labs/experiment-seeds/v1"
BASE = hashlib.sha256(b"isogeny-labs/coprsa/lead3/v2/2026-11-29").hexdigest()[:16]
DELTA = 0.99

RSA155_N = int("10941738641570527421809707322040357612003732945449205990913842131476349984288934784717997257891267332497625752899781833797076537244027146743531593354333897")
RSA155_P = int("102639592829741105772054196573991675900716567808038066803341933521790711307779")
assert RSA155_N % RSA155_P == 0
RSA155_Q = RSA155_N // RSA155_P
assert RSA155_P.bit_length() == 256 and RSA155_Q.bit_length() == 256 and RSA155_P < RSA155_Q

M_LIST = [3, 4, 5, 6]            # t = m
OFFSETS = [-8, -6, -4, -2, 0, 2, 4, 6]   # bits relative to floor(finite bound)
NEG_OFFSET = 4                   # negative control: finite bound + 4 bits (must fail)
REPLICATES = 8
ARMS = ["compress", "lll_hp", "lll_f64"]
DUMP_FRACTION = 0.02


def seed(stream):
    return hashlib.sha256(f"{POLICY}|{BASE}|{stream}".encode()).hexdigest()


def reach(log2_n, log2_p, m, t, delta=DELTA):
    """Finite (m, t) determinant bound on unknown bits: identical to
    suite/src/cryptanalysis/factoring/rsa_attacks.rs coppersmith_partial_p_reach_bits and to
    coprsa/make_seeds_addendum.py reach():
      (D-1)/4*log2(4/(4d-1)) + log2(det)/D < m log2 p - 1/2 log2 D,
      log2 det = m(m+1)/2 log2 N + (D-1)D/2 log2 X,  D = m+t+1."""
    d = m + t + 1
    c = math.log2(4 / (4 * delta - 1))
    slack = m * log2_p - 0.5 * math.log2(d) - (d - 1) / 4 * c - log2_n * m * (m + 1) / (2 * d)
    return 2 * slack / (d - 1)


def nominal(bits):
    """Nominal (log2 N, log2 p) for a `bits`-bit synthetic modulus, anchored to RSA-155's own
    values (511.7068, 255.8261): used only to place the H3 timing cells; the main panel's grid is
    anchored to RSA-155 exactly."""
    return bits - 0.2932, bits / 2 - 0.1739


# ---------------------------------------------------------------- main grid, 512-bit
log2_n155, log2_p155 = math.log2(RSA155_N), math.log2(RSA155_P)
bounds = {}
for m in M_LIST:
    b = reach(log2_n155, log2_p155, m, m)
    bounds[m] = dict(
        dim=2 * m + 1, finite_bound_bits=b, anchor_floor=math.floor(b),
        asymptotic_bits=log2_n155 / 4,
        gap_to_asymptote_bits=log2_n155 / 4 - b,
        # envelope over every synthetic modulus the generator can emit: p, q uniform in
        # [2^255, 2^256) (top bit forced), p = min.  The bound is linear in log2 p and log2 q, so
        # extremes sit at the corners.
        synthetic_envelope=None)
    lo = min(reach(a + c, a, m, m) for a, c in ((255.0, 255.0), (255.0, 256.0), (256.0, 256.0)) if c >= a)
    hi = max(reach(a + c, a, m, m) for a, c in ((255.0, 255.0), (255.0, 256.0), (256.0, 256.0)) if c >= a)
    bounds[m]["synthetic_envelope"] = dict(min_bits=lo, max_bits=hi,
                                           note="log2 p in [255,256), log2 q in [log2 p,256)")

PBITS = 256
cells = []
cell_ids = set()
for kind in ("public", "synthetic"):
    tag = "512pub" if kind == "public" else "512"
    for m in M_LIST:
        a = bounds[m]["anchor_floor"]
        for off in OFFSETS:
            u = a + off
            k = PBITS - u
            for rep in range(REPLICATES):
                stream = f"coprsa/v2/{tag}/{m}/{u}/{rep}"
                inst_stream = stream  # per-cell distinct N (synthetic); public: fixed RSA-155
                role = "negative_control" if off == NEG_OFFSET else "reach_grid"
                order = ARMS if rep % 2 == 0 else ARMS[::-1]
                garbage_stream = stream + "/garbage"
                cid = f"{kind}:{stream}"
                assert cid not in cell_ids
                cell_ids.add(cid)
                cells.append(dict(
                    cell_id=cid, instance_kind=kind, bits=512, m=m, t=m, lattice_dim=2 * m + 1,
                    u=u, k_known=k, offset_from_floor_bound=off, role=role,
                    expect=("must_fail" if off == NEG_OFFSET else
                            "recoverable_by_determinant_bound" if off <= -2 else
                            "edge_no_expectation" if off in (0, 2) else "beyond_bound_informational"),
                    replicate=rep, stream=stream, instance_stream=inst_stream,
                    arm_order=order,
                    cell_seed_hex=seed(stream), instance_seed_hex=seed(inst_stream) if kind == "synthetic" else None,
                    garbage_arm=dict(stream=garbage_stream, seed_hex=seed(garbage_stream), arm="compress",
                                     expect="must_fail")))

# ---------------------------------------------------------------- dump sample (2 %), frozen now
# Every reduction record (3 arms + the compress run on garbage p_high) is a candidate; strata =
# (m, arm label) pooled over instance kinds; allocation: 2 per stratum by hash rank, then the
# remaining quota (ceil(0.02 N) - 2*strata) from the next-ranked candidates over all strata.
records = []
for c in cells:
    for arm in ARMS:
        records.append((c["cell_id"], arm, c["m"], arm))
    records.append((c["cell_id"], "compress_garbage", c["m"], "compress_garbage"))
N_REC = len(records)
quota = math.ceil(DUMP_FRACTION * N_REC)


def dump_key(cid, arm):
    return hashlib.sha256(f"{POLICY}|{BASE}|coprsa/v2/dump/{cid}/{arm}".encode()).hexdigest()


strata = {}
for cid, arm, m, lab in records:
    strata.setdefault((m, lab), []).append((dump_key(cid, arm), cid, arm))
for v in strata.values():
    v.sort()
chosen = []
rest = []
for key in sorted(strata):
    v = strata[key]
    chosen += v[:2]
    rest += v[2:]
rest.sort()
chosen += rest[: max(0, quota - len(chosen))]
chosen.sort()
dump_sample = [dict(cell_id=cid, arm=arm, key=k) for k, cid, arm in chosen]
cov = {}
for _, cid, arm in chosen:
    m = next(c["m"] for c in cells if c["cell_id"] == cid)
    cov[f"m={m}/{arm}"] = cov.get(f"m={m}/{arm}", 0) + 1

# ---------------------------------------------------------------- H3 timing cells
# Instances come from manifest streams (not random.Random(7)).  Public RSA-155 plus synthetic
# N at 512/1024/2048 bits.  u = floor(nominal finite bound) - 4: inside the bound, timing only.
H3 = []
h3_spec = [
    ("public", 512, [3, 4, 5, 6], 5, 900),
    ("synthetic", 512, [10], 5, 900),
    ("synthetic", 1024, [4], 5, 900),
    ("synthetic", 2048, [4, 5], 5, 900),
    ("synthetic", 512, [20], 1, 7200),   # dim 41; red-team finding 2 cheapest test; cap 2 h
]
for kind, bits, ms, nrep, cap in h3_spec:
    ln, lp = (log2_n155, log2_p155) if kind == "public" else nominal(bits)
    for m in ms:
        b = reach(ln, lp, m, m)
        u = math.floor(b) - 4
        tag = "512pub" if kind == "public" else str(bits)
        for rep in range(nrep):
            stream = f"coprsa/v2/{tag}/h3/{m}/{rep}"
            H3.append(dict(
                cell_id=f"h3:{kind}:{stream}", instance_kind=kind, bits=bits, m=m, t=m,
                lattice_dim=2 * m + 1, u=u, k_known=bits // 2 - u, nominal_finite_bound_bits=b,
                replicate=rep, stream=stream, seed_hex=seed(stream) if kind == "synthetic" else None,
                arms=["compress", "fplll_F1", "fplll_F2"],
                arm_order=(["fplll_F1", "fplll_F2", "compress"] if rep % 2 == 0
                           else ["compress", "fplll_F2", "fplll_F1"]),
                wall_cap_secs_compress=cap,
                optional=(m == 20)))

# ---------------------------------------------------------------- uniqueness
all_seeds = []
for c in cells:
    all_seeds.append(c["cell_seed_hex"])
    all_seeds.append(c["garbage_arm"]["seed_hex"])
for h in H3:
    if h["seed_hex"]:
        all_seeds.append(h["seed_hex"])
# public cells share no instance seed; the synthetic instance seed equals the cell seed by design
assert len(all_seeds) == len(set(all_seeds)), "duplicate seeds"
streams_all = [c["stream"] + "|" + c["instance_kind"] for c in cells] + [h["stream"] for h in H3]
assert len(streams_all) == len(set(streams_all)), "duplicate stream identities"

manifest = dict(
    policy=POLICY, study_id="coprsa-lead3-v2-20261129", schema_version=2, manifest_version="v2",
    frozen="2026-11-29",
    label="local development check, not a benchmark record, [pcc:unverified]",
    governs="the NEXT run only; no threshold of LEAD-3 as preregistered is changed retroactively",
    supersedes=None,
    v1_manifest=dict(path="coprsa/seeds.json", sha256_file="coprsa/seeds.sha256", base_seed_hex="7a22e12366c44ae4",
                     status="unchanged; v1 results are not re-labelled by v2"),
    base_seed_hex=BASE,
    base_seed_derivation="hex[:16](SHA-256('isogeny-labs/coprsa/lead3/v2/2026-11-29'))",
    prng=dict(name="ChaCha12 via rand 0.8.8 rand::rngs::StdRng::from_seed", seed_bytes=32,
              derivation="seed32 = SHA-256(utf8(policy + '|' + base_seed_hex + '|' + stream)), lowercase hex, 32 bytes",
              deterministic_primality="Miller-Rabin, fixed bases = first 24 primes (no OS randomness)",
              synthetic_primes="p, q = two 256-bit primes drawn in order from the instance seed with top bit and low bit forced (gen_prime of coprsa_panel.rs), p < q; identical to v1 generator"),
    stream_templates=dict(
        cell="coprsa/v2/<bits>/<m>/<u>/<replicate>  (public cells: <bits> label 512pub)",
        instance="synthetic: the cell stream itself (a distinct N per (m,u,replicate), shared by the three arms and the garbage arm of that cell, so arms are paired); public: RSA-155 is fixed, replicates are repeated timings and distinct garbage draws",
        garbage="<cell stream>/garbage: seeds the random p_high of the garbage arm",
        h3="coprsa/v2/<bits>/h3/<m>/<replicate>",
        dump="coprsa/v2/dump/<cell_id>/<arm>: ranking key for the reduced-basis dump sample",
        arm_order="ABBA counterbalancing: even replicate = compress,lll_hp,lll_f64; odd replicate reversed; H3: even = fplll_F1,fplll_F2,compress; odd reversed"),
    grid=dict(
        m=M_LIST, t="t = m", delta=DELTA, offsets_bits_from_floor_bound=OFFSETS, replicates=REPLICATES,
        unknown_bits_rule="u = floor(B_m) + offset; B_m = finite (m,t=m) determinant bound at RSA-155's exact log2 N and log2 p",
        k_known="k = 256 - u known high bits of p (p = the smaller prime, 256 bits)",
        negative_control_offset=NEG_OFFSET,
        negative_control="u = floor(B_m) + 4 per m: recovery must fail on every replicate and every arm",
        garbage_arm="every cell: compress on a random k-bit p_high (top bit set, uniform, drawn from the garbage seed, rejected and redrawn from the same stream if it equals the true high bits); must fail on every replicate",
        arms=ARMS),
    bounds=dict(
        formula="2*slack/(D-1), slack = m*log2 p - 0.5*log2 D - (D-1)/4*log2(4/(4*delta-1)) - log2 N * m(m+1)/(2D), D = m+t+1",
        source="suite/src/cryptanalysis/factoring/rsa_attacks.rs coppersmith_partial_p_reach_bits; coprsa/make_seeds_addendum.py reach(); coprsa/RESULTS.md (108.9 / 113.0 / 115.7 at m=3/4/5)",
        rsa155=dict(log2_n=log2_n155, log2_p=log2_p155, log2_q=math.log2(RSA155_Q), n=str(RSA155_N), p=str(RSA155_P)),
        per_m={str(m): bounds[m] for m in M_LIST}),
    public_instance=dict(name="RSA-155 (RSA-512, RSA Factoring Challenge, factored 1999)", n=str(RSA155_N), p=str(RSA155_P),
                         check="p*q == n, both 256-bit, verified by multiplication when this manifest was generated"),
    record_fields_added_in_v2=dict(
        p="decimal string of the recovered or tried p (the attack's own output; null if none)",
        b0="first vector of the reduced basis, signed decimal integers (list)",
        lattice_dim="integer, = len(basis)",
        max_entry_bits_before_after="max |entry| bit length before and after reduction",
        u_minus_instance_bound="u - theory_finite_bits of this instance (synthetic bounds differ from RSA-155's by up to the envelope)",
        wall_ms_cpu_ms="reduce wall AND CPU ms",
        loadavg_start_end="/proc/loadavg at the start and at the end of each timed run (raw string)",
        dump_ref="path + sha256 of the dumped reduced basis, for the dump sample only",
        arm="compress | lll_hp | lll_f64 | compress_garbage"),
    dump_sample=dict(
        fraction=DUMP_FRACTION, records_total=N_REC, quota=quota, selected=len(dump_sample),
        method="strata (m, arm label incl. compress_garbage) pooled over instance kinds; 2 lowest-key records per stratum, remaining quota from the lowest remaining keys overall; key = SHA-256(policy|base|coprsa/v2/dump/<cell_id>/<arm>)",
        coverage=dict(sorted(cov.items())),
        external_check="fpylll LLL.is_reduced (delta 0.99, eta 0.51) on each dumped basis, in a fresh process; float type and precision recorded; compress dumps expected reduced, lll_hp and lll_f64 dumps give an independent control of the checker (expected to disagree with 'reduced' wherever the exact in-binary check says not reduced); disagreement between the in-binary exact check and fpylll on any dumped basis is a blocking finding",
        selected_records=dump_sample),
    h3=dict(
        rule="synthetic N and every H3 instance come from the manifest streams below, never random.Random(7); arms compress (panel binary h3 subcommand, same integer lattice file) and fplll via fpylll LLL.reduction twice (F1, F2 = A/A noise floor), ABBA; wall AND CPU; loadavg at start and end; fpylll LLL.is_reduced on both outputs",
        compress_runner="the session-scratchpad compress_runner binary is NOT admissible: its source is not in the repository (RED_TEAM finding 10, VERIFY N6). H3 compress timing comes from the panel binary built at a committed SHA, or H3 is not run.",
        card_thresholds_unchanged="within 2x at dim <= 40; equal or better at dim >= 80 (no dim >= 80 cell is feasible in this manifest; it stays untested)",
        cells=H3),
    preconditions_before_any_run=[
        "panel binary built at one committed SHA containing lattice.rs, rsa_attacks.rs and coprsa_panel.rs; git SHA and binary sha256 recorded next to the results (RED_TEAM finding 1)",
        "panel binary re-derives every seed from this manifest and refuses a base-seed or stream mismatch (as v1); verifies N distinct across synthetic cells; implements the added record fields, the garbage arm, the dump sample and the h3 subcommand",
        "this file and its sha256 committed before the first reduction; .resume/RESUME.md filled and pushed; benchrec record opened (not possible in the local development environment: no S3)"],
    cells=cells)

path = os.path.join(HERE, "seeds_v2.json")
with open(path, "w") as f:
    json.dump(manifest, f, indent=1)
    f.write("\n")
digest = hashlib.sha256(open(path, "rb").read()).hexdigest()
with open(os.path.join(HERE, "seeds_v2.sha256"), "w") as f:
    f.write(f"{digest}  seeds_v2.json\n")

# ---------------------------------------------------------------- human table
rows = ["| m | dim D | finite bound B_m (bits) | floor | asymptote 127.93 minus B_m | synthetic envelope of B (min..max) | u grid (offset -8..+6 step 2) | negative control u (floor(B)+4) |",
        "|--:|--:|--:|--:|--:|:--|:--|--:|"]
for m in M_LIST:
    b = bounds[m]
    a = b["anchor_floor"]
    e = b["synthetic_envelope"]
    rows.append(f"| {m} | {2*m+1} | {b['finite_bound_bits']:.3f} | {a} | {b['gap_to_asymptote_bits']:.2f} | {e['min_bits']:.2f} .. {e['max_bits']:.2f} | "
                f"{', '.join(str(a+o) for o in OFFSETS)} | {a+NEG_OFFSET} |")
h3rows = ["| kind | bits | m | dim | u | nominal B | replicates | compress cap (s) | optional |", "|:--|--:|--:|--:|--:|--:|--:|--:|:--|"]
seen = set()
for h in H3:
    key = (h["instance_kind"], h["bits"], h["m"])
    if key in seen:
        continue
    seen.add(key)
    n = sum(1 for x in H3 if (x["instance_kind"], x["bits"], x["m"]) == key)
    h3rows.append(f"| {h['instance_kind']} | {h['bits']} | {h['m']} | {h['lattice_dim']} | {h['u']} | {h['nominal_finite_bound_bits']:.2f} | {n} | {h['wall_cap_secs_compress']} | {'yes' if h['optional'] else 'no'} |")
with open(os.path.join(HERE, "bounds_v2.md"), "w") as f:
    f.write("<!-- generated by make_seeds_v2.py; do not edit by hand -->\n\n"
            "**local development check, not a benchmark record, [pcc:unverified]**\n\n"
            f"RSA-155: log2 N = {log2_n155:.4f}, log2 p = {log2_p155:.4f}, delta = {DELTA}, t = m.\n\n"
            + "\n".join(rows) + "\n\nH3 timing cells (u = floor(nominal B) - 4):\n\n" + "\n".join(h3rows) + "\n")
print(f"cells={len(cells)} reductions={len(cells)*4} (3 arms + garbage) dump_selected={len(dump_sample)}/{N_REC} h3_cells={len(H3)}")
print("sha256", digest)
print(json.dumps(cov, indent=0))
