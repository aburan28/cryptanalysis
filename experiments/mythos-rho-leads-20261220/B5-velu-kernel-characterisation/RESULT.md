# B5 result — fully-split Vélu chain kernels exist and are abundant; matched |V|=64 comparison unblocked

**Experiment**: `B5-velu-kernel-characterisation` (batch `mythos-rho-leads-20261220`)
**Run date**: 2026-12-21
**Prime**: p = 131713 (prime, p−1 = 64·2058 ≡ 0 mod 64), curve family
y² = x³ + a·x + b with b = −(x0³ + a·x0), chain A₀ = 3x0, B₀ = 3x0² + a,
x-map x′ = x + B/x + A, recursion A′ = −2A, B′ = A² − 4B.

## Question (pre-registered in PROTOCOL.md)

`LEAD-B5-RESULT.md` step 3 concluded the matched |V| = 64 comparison was blocked:
"the chain's kernel must be characterised correctly", and no curve with a
fully-F_p-rational 6-step chain kernel had been found within a feasible search
(the orbit-scan and pullback characterisations diverged from k = 3 on).

## Method (two independent code paths)

1. **Search** (`b5_kernel_search.py`, numpy): scan x0 ∈ [1,6], a ∈ [1, 20000]
   (120,000 curves) with #E ≡ 0 mod 64, count x ∈ F_p whose shifted orbit hits 0
   within 6 chain steps; keep kernel_x ≥ 32. The scan counts all x (curve or
   not), so its count is an upper bound on the true kernel x-count — a superset
   filter by construction.
2. **Verifier** (`b5_verify_kernel.py` + `b5_verify_all.py`, independent code
   path): curve membership via a pure-Python QR set; vectorized orbit over the
   curve x-set only; no post-6-map final check; no fake continuation. Kernel
   points counted explicitly (O, zero-rhs points once, ±y pairs twice). Sanity
   gate: the rational kernel of a degree-64 separable composition must have
   power-of-two order ≤ 64.

## Results

| quantity | value |
|---|---:|
| curves scanned | 120,000 |
| scan candidates (kernel_x ≥ 32) | 1,376 |
| verified | 1,376 |
| **fully-split (kernel_points = 64)** | **919 (66.8% of candidates)** |
| half-split (kernel_points = 32) | 457 |
| non-power-of-two kernels (sanity gate) | 0 |
| scan < verifier violations | 0 |

Example fully-split curve: x0=1, a=6, b=131706 — y² = x³ + 6x + 131706 over
F_131713, #E = 131776 = 2^7·3^2·11·79 (full 2-torsion), kernel_points = 64,
kernel_x_count = 33 (3 zero-rhs points + 30 ±y pairs + O).

## Verdict

**The blocker is resolved: fully-split chain kernels exist in abundance** —
919 curves at p = 131713 in a 120k-curve scan (~0.8% of all curves; 2/3 of the
coset-filtered candidates). [pcc:unverified]

The earlier "no curve found" state was a search-and-characterisation problem,
not a structural obstruction: the orbit-scan criterion (hit before each of the
6 maps, curve x only) plus the power-of-two sanity gate characterises the kernel
consistently. The matched |V| = 64 LFD comparison is now unblocked: pick any
fully-split curve above, build the ENC-0.2 membership system
(V = x(R′+⟨Q⟩), membership polynomial L(x), tower presentation of L) on it, and
run the same S_3 system on both arms at equal |V| = 64.

## Correction history (this run)

1. **Composite prime**: the first search run used p = 131137 = 71·1847 (a typo
   for 131713 in the script default); the script asserted (p−1) mod 64 == 0 but
   never checked primality. The verifier's power-of-two gate caught it: a
   composite "curve" gave kernel_points = 10, which does not divide 64. The old
   run is preserved as `search.v1-INVALID-composite-p.json` /
   `verify.v1-INVALID-composite-p.jsonl`; both scripts now assert primality.
2. **Verifier slowness**: the first verifier built points with per-x `pow`
   calls and timed out under load; rewritten vectorized (0.16 s per curve).
3. **Scan semantics documented**: the scan's kernel_x counts all x ∈ F_p
   (curve or not) and includes a post-6-map final check; the verifier is the
   ground truth. The scan is a filter, never the result.

## Next step (named)

Build the ENC-0.2 membership system on one of the 919 fully-split curves (e.g.
x0=1, a=6, b=131706) via the repo's `two_sylow_search::{build_tower, tower_eval}`
machinery, then the same S_3 system on both arms at equal |V| = 64 — the LFD
comparison `LEAD-SYN-S2` asks for. This is the experiment the lead was always
about; the characterisation was its prerequisite.

## Scope limits

- p = 131713 only; other primes were not scanned (the criterion should transfer,
  but no claim is made for them).
- The kernel characterisation is verified by the power-of-two gate and the
  orbit-criterion agreement, not by an independent y-map isogeny evaluation
  (option 1 of the protocol) — the option-2 machinery (two_sylow_search) is the
  named next step and will supply that independent check.
- No LFD numbers yet: the |V| = 64 comparison has not been run.
- The full per-candidate verification output (407 KB `verify_results.jsonl`)
  exceeds the repo's 64 KiB data-file limit and this box has no S3 credentials
  (artifacts.py push: NoCredentials), so the committed receipt is the compact
  form `verify_results_compact.jsonl` (61,904 B; x0/a/b/kernel_points/
  kernel_x_count per candidate). The full file is retained locally, untracked.