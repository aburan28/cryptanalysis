# Repository-native quotient-inverse replay

- **Date:** 2026-12-21
- **Status:** independent Rust replay passed on public toy parameters; no PCC claim
- **Scope:** quotient-inverse/top-coefficient tables only; no deployed-curve or cube-root claim
- **Source:** `suite/examples/aux_torus_quotient_inverse_replay.rs`
- **Source SHA-256:** `bb9b8cc40e222ec5d4e3642e012589769897e4f18879f804f60dbce6e11765b7`
- **Replay-output SHA-256:** `88458214e9e587c21cdf386325cab364f7b987254a3ebe4471a810afeab74900`

## Run record

The example is dependency-free Rust.  It was formatted with `rustfmt`, compiled
with the repository's stated Rust floor,

```text
rustc 1.87.0 --edition=2021 suite/examples/aux_torus_quotient_inverse_replay.rs -O
```

and the resulting optimized binary exited successfully with `replay_status=pass`.
A package-level check also passed:

```text
cargo +1.88.0 check --example aux_torus_quotient_inverse_replay
```

The package-level `cargo +1.87.0 check` did not reach this example: the existing
lockfile contains `sha2 0.11.3`, which declares Rust 1.88.  That is a pre-existing
dependency-resolution issue, not a requirement introduced by this dependency-free
example.  A full cargo binary run is not claimed here because compiling the full
suite dependency graph exceeded the 300-second sandbox command limit.

## Replayed checks

1. **Top-socle powers.**  For `N = 2,4,8,16` over `F_1000003`,
   `Lambda_N(L^k)=0` for `k<N-1` and
   `Lambda_N(L^(N-1))=(-2)^(N-1)`.

2. **`N=4` leading ratio.**  All four committed controls reconstructed with
   numerator/denominator degree `15/15`; each leading ratio matched
   `1/(8*b^2)` exactly over `F_1000003`.

3. **`N=8`, original modulus.**  Generic controls had degree `55/55`; all 12
   nonsingular endpoint-line samples had degree `51/51`.

4. **`b=0` refinement.**  The Rust replay confirms the reported maximum
   `x`-degrees while making the reduced fractions more precise:
   `(1,0)` has degree `50/48`, and `(2,0),(5,0),(10,0),(100,0)` have degree
   `52/50`.  Thus the earlier single number is the maximum/numerator degree;
   these exceptional reduced fractions do not have equal numerator and
   denominator degree.

5. **Split modulus `p=191`.**  The rational roots were
   `{0,1,67,124,190}`.  The five off-line controls stayed at `55/55`; the
   recorded off-line pair `(2,5),(120,130)` reproduced at `54/54`; all ten
   tested interior-root-line points had degree `52/50`.

6. **Second split modulus `p=239`.**  The rational roots were
   `{0,1,70,169,238}`.  The replay reproduced `(2,5)->55/55`,
   `(120,130)->52/52`, and `(10,20)->51/51`, confirming that the one-degree
   `p=191` phenomenon is not stable across moduli.

## Consequence

The committed toy tables are now independently replayed by repository Rust code.
The stable exceptional structure remains the diagonal root-line family
`L_u: b+u*(u^2+a)=0`, plus the coefficient-existence/fixed-curve certification
argument.  This replay does not establish an `O(r^(1/3))` single-target ECDLP
algorithm and does not complete the auxiliary-torus impossibility proof.
