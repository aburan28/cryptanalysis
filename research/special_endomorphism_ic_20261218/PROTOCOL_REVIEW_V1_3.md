# Review of SEF-IC/v1.3 amendments against v1.2 and the outcome review

## Verdict: REVISE

The amendments repair the principal v1.2 defects: full-bucket collision handling, rank-saturation certificates, charged setup and cycle detection, computable W, corrected canonicalisation costs, domain-separated row/witness records, explicit fold checks, per-context stream accounting, and genuinely out-of-base holdouts. The canonical costs and W formula below are correct as written.

Six Class I corrections are still required before the pilot. Two are mathematical/certificate inconsistencies (C fixed-orbit emission and the F₁₇ representative); four make the stated invariants deterministic enough to implement and independently verify.

## Required corrections

### 1. Collision geometry: deduplicate emissions per walk state, and use |G| for prime-field collision occupancy

**§2.1.** The statement that each `(R, entry)` pair is found exactly once does not follow from the specified probes. With canonical table keys and raw probes `x_R, πx_R, π²x_R`, a free orbit reaches the canonical key on one probe, but a **C fixed entry** has a size-one π-orbit. If `R` hits such an entry, all three probes are identical and find the same `(R, entry)` three times. Re-canonicalising every probe would instead repeat every hit in every arm. Later `row_id` deduplication does not repair `rows_emitted` or the witness semantics.

Replace the emission rule with:

> Table keys are canonical; walk probe keys are the raw orbit images and are not re-canonicalised. All probes required by the frozen step cost are still performed and counted. For each walk state `R`, form the set of entries reached by at least one probe and emit each such entry once, with its own sign-resolved point comparison. Apply the analogous per-`(target,k,sign)` deduplication to C m=3 enumeration. Thus `rows_emitted = Σ_states |entries_hit(state)|`, not a sum over repeated probe hits. A fixed C entry must have a unit test proving that three probes produce one emitted row and three counted probes.

Also replace `|E(K)|=n in prime-field panels` with:

> Prime-field table entries lie in the prime-order subgroup `G`, so the collision-occupancy denominator is `|G|=n`, even when `|E(K)|=hn` with `h>1` (B-active, B-null, and A-unavail).

The displayed estimates in `n` are then unchanged. C correctly uses `|E(K)|=N₃`, and `≈p/48` follows from `N_orb≈p/2`.

Define the new reporting field exactly:

> `rank_collision_rows = rank(S2_rows ∪ table_internal_homogeneous_rows) − rank(S2_rows)`, recomputed by the verifier from the full table; these rows remain excluded from S2.

### 2. Saturation invariants: state the equality certificate, not only the impossibility result

**§2.2.** The full-table rank argument is sound for m=2: every unknown has a doubling entry and `2` is invertible modulo odd `n`, so `rank_table=U`. The key-saturation correction is also sound once correction 1 is applied.

Add the missing executable invariant:

> For m=2, after every emission, `rank = rank_reachable`; at normal termination, `distinct_keys_hit = distinct_keys` implies `rank = rank_reachable = rank_table = U`. A violation is `solver_failure`, not censoring. `cycle_steps` is a subset of `steps`, and `duplicate_rows + distinct_rows + inconsistent_rows` accounts for all nontrivial emitted rows before S2 (with `trivial_rows` reported separately).

This preserves the intended distinction between key saturation, a real cap, and an implementation failure. The m=3 C rule appropriately computes rather than asserts `rank_table`.

### 3. Fold certificates: the F₁₇ representative requirement contradicts canonical-y selection

**§§4.2, 5.1, 5.2.** Canonicalisation selects `y=min(y,p−y)`, and §5.1 says unknowns are canonical base representatives. For the second B/F₁₇ orbit that representative is `(8,3)`, not `(8,14)`. The amendment simultaneously mandates `(8,14)` and calls the emitted representatives canonical. That cannot be implemented as written.

Use the canonical representative consistently. Replace the F₁₇ parenthetical and prediction with:

> OI and T must use unknown representatives `(4,5)` and `(8,3)`. Consequently their direct folded unknown values are `(5,2)`, and `fold_agreement.per_unknown` has common representatives `(4,5),(8,3)` and `values_by_arm=(5,2)` for every member. In particular, `(8,3)=−(8,14)`, so an implementation holding the former recovery value `11` for `(8,14)` folds it to `−11≡2 (mod 13)` at `(8,3)`; it must not label value `11` as the logarithm of `(8,3)`.

The fold law `e(εφ^kP_rep)=ελ^k e(P_rep)` is correct and needs no change. If a noncanonical recovery representative is retained internally, add a separate `recovery_representative` field; do not overload `unknown_representatives`.

### 4. Certificate hashes: specify the canonical byte encoding

**§§5.1–5.4.** Domain separation and the row/witness separation are the right design, but `sparse(c_norm,a_norm)`, points, signs, tuples, and the variable-length strings have no byte encoding. RFC 8785 canonicalises JSON records; it does not define these BLAKE3 preimage encodings. Independent replay roots are therefore not yet determined.

Add a Class I encoding subsection. One sufficient exact choice is:

> Strings are `LE32(byte_length)‖UTF-8`. An F_p element is four-byte little-endian; an F_{p³} element is `(x₀,x₁,x₂)` in that order. A point is `00` for O or `01‖x‖y` otherwise. `sparse(c,a)` is `LE32(nnz)‖Σ_{ascending i}(LE32(i)‖LE64(c_i))‖LE64(a)`. Signs and `ε` are one byte (`00` for −, `01` for +); indices are LE32; `(s,t)` and walk/step counters are LE64. Every other integer not already explicitly encoded is LE64. These encodings apply uniformly to instance, base, row, and witness digests.

A different fixed encoding is acceptable, but it must be equally complete before implementation.

### 5. Stream invariants: define candidates and make the walk identity explicit

**§5.3.** The general identity is correct only if `candidates` means stream candidates, not final base size after orbit closure. Likewise the walk identity must agree with the general identity and say whether restarts are included in `walks`.

Add:

> `walks` counts initial walk starts and excludes restarts. For the `walk` context, `candidates = 32 + walks + restarts`, hence `draws = candidates + mod_rejections`; `k=1`. For `orbit_closure`, `candidates = accepted_stream_seeds + Σ rejected_by_reason`, and `accepted` in the stream-accounting block means accepted seeds only. `closure_added` is deterministic, consumes no draws, and is not included in `candidates` or `accepted`. For `stream_rejection`, `candidates = accepted + Σ rejected_by_reason`. A candidate rejected for a geometric or membership reason still consumed its `k` accepted u64 chunks; `mod_rejections` counts only uniform-rejection extra chunks.

With these definitions, the anomalous 24-byte/7-candidate and 72-byte/11-candidate records remain invalid and the v1.3 verifier can actually recompute the invariant.

### 6. Holdouts: make exclusion state sequential across all six targets

**§§3.1–3.2.** The natural-target rule is correct, and the frozen-size feasibility assertion is reasonable. To guarantee two planted targets distinct from each other, however, the planted rejection test must explicitly update exclusion state after each planted acceptance; a one-time recomputation before planting is insufficient.

Replace the relevant planting sentence with:

> Maintain `X_accepted`, initially the x-classes of the four accepted natural targets. Reject planted `s` iff `s≡0 (mod n)` or `x([s]P)` lies in the generator class, any arm's base classes, or the current `X_accepted`; after each acceptance, add that x-class to `X_accepted`. Thus all six accepted targets have pairwise-distinct x-classes and are outside every base. The verifier replays the natural targets first and then the planted stream in target order.

Keep `holdout_infeasible`, `target_in_table` as a flag only, and `holdouts_verified:k/6` unchanged. For deterministic logs, classify a rejection as `duplicate` when its x-class is in `X_accepted`, otherwise `in_base`; `is_generator` takes precedence over both.

## Checks that pass without further changes

- **Canonical costs:** A `2M+1 neg`, B `1M+2 neg`, and C `8 F_p-M+3 neg` (36 generic-basis F_p-M) follow from computing the complete x/y orbit and canonical sign. The rejected 444-M and 74-M toy counts were correctly identified as point-level computations. The frozen walk-probe arithmetic and W-ratio predictions can remain unchanged, subject to the emission rule in correction 1.
- **W:** `W_w=M+0.8S+wI+0.1A+2·probe` is exactly v1.2 §3 with in-place root/Legendre arithmetic and no square-root coefficient. `W40_x10/W60_x10/W100_x10` are integer-safe tenths. The two B toy values, 45,613.9 and 10,847.8, match the outcome review. Mandatory probe counts and setup+search inclusion resolve the prior blocked-W and setup-accounting defects.
- **Table counts and one-unknown counts:** `N²`, `N²/3`, `N²/2`, `(N_orb²+2f_C)/3`, and the mechanism-neutral pair/doubling counts are consistent with v1.2 and the hand checks. Gates must continue to use entries rather than distinct keys.
- **Cycle and cap semantics:** Charging detected cycles and rho aborts, retaining the per-walk cap, and separating `rank_complete`, `cap_reached`, censoring, and solver failure correct the prior stuck-walk and rank-cap misdiagnosis.
- **Order certificates:** `hasse_unique=[n>4√p]` is the right uniqueness condition; exhaustive counting when false correctly handles B/F₁₇. Implement the predicate as exact integer arithmetic (`n²>16p`) rather than floating point.
- **Holdout feasibility:** Excluding every arm's base x-classes, P's class, and previous target classes makes S3 non-vacuous with respect to base membership and makes the 6/6 endpoint meaningful. The `<64` rule is a toy abort, not evidence, and is compatible with the frozen windows.

No prediction or gate-threshold change is implied by this review beyond making the already-stated v1.3 counters and certificates well-defined.

## Acceptance follow-up: ACCEPT

Re-check of the amended text confirms that all six required corrections are resolved: §2.1 now deduplicates raw-probe emissions (including fixed C orbits), uses `|G|=n`, and defines `rank_collision_rows`; §2.2 states the executable saturation invariants; §5.2 consistently uses canonical F₁₇ representatives `(4,5),(8,3)` and fold values `(5,2)`; §5.1a fully specifies digest encodings; §5.3 defines stream candidates and the walk identity; and §3.2 makes holdout exclusion sequential with deterministic rejection precedence. No blockers from this review remain.
