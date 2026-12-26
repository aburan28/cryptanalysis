# Protocol: Gowers `U^3` Norm and Derivative-Frequency Quadratic-Phase Inverse Extractor on `log_G(F_beta)` (`L5-CUBIC-INVERSE-20261221`)

- **Study ID:** `L5-CUBIC-INVERSE-20261221`
- **Wave:** Wave 8B — Cross-Math L5 (`L5-CUBIC-INVERSE`)
- **Branch:** `research/prime-l5-cubic-inverse-20261221`
- **Standing:** Public synthetic toy prime-order curves only (`p in {1009, 2017, 4099}`). Every empirical number and claim carries `[pcc:unverified]`. No `PCC-*` identifier is minted (no coordinate-input ECDLP solver is claimed).

## 1. Research question

Prior harmonic/character checks tested linear `U^2` Fourier bias on factor-base discrete logarithms `A = log_G(F_beta) subset Z/rZ`, where `F_beta = { P in E(F_p) \ {O} : x(P) < floor(p^beta) }`. By Gauss-sum cancellation, a rank-1 quadratic-phase Bohr subset `A_{quad} = { k in Z/rZ : (c_2 k^2 + c_1 k) mod r < M }` (`c_2 != 0 mod r`) has a flat linear `U^2` Fourier spectrum yet exhibits large Gowers `U^3` norm and coherent linear derivative frequencies `phi(h) ~ 2 c_2 h mod r` `[pcc:unverified]`.

We test whether `A = log_G(F_beta)` across `beta in {0.35, 0.45, 0.55, 0.65}` on ordinary prime-order curves `E: y^2 = x^3 + 3x + b` over `F_p` at `p in {1009, 2017, 4099}` carries any excess centered Gowers `U^3` norm above negation-closed random subsets of identical size, or whether the explicit Gowers `U^3` derivative-frequency inverse constructor extracts a quadratic phase `Phi(k) = exp(2 pi i (alpha k^2 + gamma k) / r)` that correlates with `m = 3` decomposability `1_{S_3}` as a weighted relation source.

## 2. Mathematical definitions and pre-derived thresholds

### 2.1 Curves, factor-base slices, and `m = 3` decomposability

1. **Curve selection (`p in {1009, 2017, 4099}`):** For each prime `p`, choose the smallest `b in {1, ..., p - 1}` such that `E: y^2 = x^3 + 3x + b` over `F_p` is nonsingular (`4 * 3^3 + 27 * b^2 != 0 mod p`) and has prime group order `r = #E(F_p)` with `r != p` (ordinary, non-anomalous prime-order curve). Choose the canonical generator `G = (x_G, y_G) in E(F_p)` with smallest `x_G in [0, p)` and `y_G <= (p - 1) / 2`. Note that replacing `G` by `c * G` (`c in (Z/rZ)^*`) dilates `A` to `c^-1 A`, under which `||1_A - density||_{U^3}` and maximal quadratic-phase correlations are invariant.
2. **Factor-base discrete-log set `A`:** For `beta in {0.35, 0.45, 0.55, 0.65}`, set `B = floor(p^beta)`, `F_beta = { P = (x, y) in E(F_p) : 0 <= x < B }`, and `A = log_G(F_beta) subset (Z/rZ) \ {0}`. Since `r` is an odd prime, `E(F_p)` has no 2-torsion, so `A` is negation-closed (`k in A <=> r - k in A`) of even cardinality `M = |A| = 2 m_A`.
3. **`m = 3` decomposability support `S_3`:** Define `S_3 = A + A + A = { (k_1 + k_2 + k_3) mod r : k_1, k_2, k_3 in A } subset Z/rZ` with indicator `1_{S_3}` and density `mu_{S_3} = |S_3| / r`.

### 2.2 Exact `O(r^2 + |A|^3)` centered Gowers `U^3` norm

For `X subset Z/rZ` of size `M = |X|` and density `delta = M / r`, let `f(x) = 1_X(x) - delta` and multiplicative derivative `Delta_{h_1} f(x) = f(x) f((x + h_1) mod r)`. By definition of the Gowers `U^3(Z/rZ)` norm:

```
||f||_{U^3}^8 = E_{h_1 in Z/rZ} ||Delta_{h_1} f||_{U^2}^4
              = E_{h_1, h_2 in Z/rZ} | E_{x in Z/rZ} f(x) f(x + h_1) f(x + h_2) f(x + h_1 + h_2) |^2
              = E_{h_1 in Z/rZ} sum_{xi in Z/rZ} | hat{Delta_{h_1} f}(xi) |^4.
```

Setting `Q(h_1, h_2) = sum_{x in Z/rZ} f(x) f(x + h_1) f(x + h_2) f(x + h_1 + h_2)`, every scaled rectangle sum `r^3 Q(h_1, h_2)` is an exact 64-bit integer:

```
r^3 Q(h_1, h_2) = r^3 N_4(h_1, h_2)
  - r^2 M (t(h_1, h_2) + t(h_1, h_1 + h_2) + t(h_1, -h_2) + t(h_1, h_1 - h_2))
  + r M^2 (2 c(h_1) + 2 c(h_2) + c(h_1 + h_2) + c(h_2 - h_1))
  - 3 M^4,
```

where `c(h) = |X cap (X - h)|`, `A_{h_1} = X cap (X - h_1)`, `N_4(h_1, h_2) = #{ (x, y) in A_{h_1}^2 : y - x == h_2 mod r }`, and `t(h_1, h_2) = #{ (x, z) in A_{h_1} x X : z - x == h_2 mod r }`. Accumulating `S_8 = sum_{h_1, h_2} (r^3 Q(h_1, h_2))^2` in exact 128-bit integer arithmetic (`S_8 <= r^10 < 2^122`) yields `||f||_{U^3} = (S_8 / r^10)^(1/8)` with zero approximation error in `< 2 s` across the entire grid `[pcc:unverified]`.

### 2.3 Explicit Gowers `U^3` derivative-frequency inverse constructor

Given `f(x) = 1_X(x) - delta` on `Z/rZ`:
1. **Per-shift derivative peak `phi(h)`:** For each shift `h in {1, ..., r - 1}`, evaluate the exact DFT `hat{Delta_h f}(xi) = (1/r) sum_{x in Z/rZ} Delta_h f(x) exp(-2 pi i xi x / r)`. Because `Delta_h f` is real-valued, `|hat{Delta_h f}(r - xi)| == |hat{Delta_h f}(xi)|` for all `xi`; select the canonical non-zero peak `phi(h) = argmax_{xi in {1, ..., (r - 1)/2}} |hat{Delta_h f}(xi)|^2`.
2. **Modular slope consensus (`phi(h) ~ +- 2 alpha h mod r`):** Because `r` is an odd prime, `2 h` is invertible mod `r` for every `h in {1, ..., r - 1}`, so `phi(h) == +- 2 alpha_0 h mod r` holds at shift `h` exclusively for the unique canonical slope `alpha_0(h) in {1, ..., (r - 1)/2}` matching `+- phi(h) (2 h)^-1 mod r`. Select `alpha_0 in {1, ..., (r - 1)/2}` maximizing the exact shift incidence count `#{ h in {1, ..., r - 1} : phi(h) == +- 2 alpha_0 h mod r }` (ties resolved by summed peak power `sum |hat{Delta_h f}(phi(h))|^2`).
3. **De-chirping and conjugation orientation:** Maximize `|E_{k in Z/rZ} f(k) exp(-2 pi i (alpha_0 k^2 + xi k) / r)|` over `xi in Z/rZ` to obtain `gamma_0`. Since `(alpha_0, gamma_0)` and `(-alpha_0 mod r, -gamma_0 mod r)` yield complex-conjugate phases `Phi` and `conj(Phi)` with identical correlation magnitudes against every real indicator, select the canonical orientation `(alpha, gamma)` maximizing anchored interval overlap `#{ k in X : (alpha k^2 + gamma k) mod r < M }`.
4. **Phase correlation metrics:** For `Phi(k) = exp(2 pi i (alpha k^2 + gamma k) / r)` and `Y in {A, S_3}` (`mu_Y = |Y| / r`), record the Green-Tao centered `L^2(Z/rZ)` correlation `corr(Phi, 1_Y) := |E_{k in Z/rZ} (1_Y(k) - mu_Y) conj(Phi(k))|`, alongside the variance-normalized cosine similarity `corr_{L2}(Phi, 1_Y) := corr(Phi, 1_Y) / sqrt(mu_Y (1 - mu_Y))` (`0` when `mu_Y in {0, 1}`).

### 2.4 Pre-derived birthday threshold for planted quadratic-Bohr sets

For `A_{quad}(c_2, c_1, M) = { k in Z/rZ : (c_2 k^2 + c_1 k) mod r < M }` (`c_2 != 0 mod r`), vanishing of the third mixed difference of `u(k) = c_2 k^2 + c_1 k` implies `Theta(M^7 / r^3)` non-degenerate 3D Gowers cubes versus `O(M^8 / r^4)` for random sets, while 2D degenerate-face fluctuations contribute `Theta(M^3 / r)` (for `M >= sqrt(r)`) and `Theta(M^2 / sqrt(r))` (for `M <= sqrt(r)`), giving `z_{U3}(A_{quad}) ~ (M / sqrt(r))^4` above `beta = 1/2` and `O((M / sqrt(r))^5)` below `beta = 1/2`. Thus `U^3` detection activates sharply above `beta = 1/2` (`beta = 0.65` across all `p in {1009, 2017, 4099}`).

## 3. Experimental arms and controls

- **Null baseline (`20` negation-closed replicates per `(p, beta)` cell):** Uniformly sample `m_A = |A| / 2` distinct negation pairs `{k, r - k}` from `{1, ..., (r - 1)/2}` without replacement (`20` independent seeds per cell) to compute `mu_{null}`, `sigma_{null}` (`ddof = 1`), and `z_{U3}`.
- **Positive control (`A_{quad}` validation + sensitivity ladder):**
  - Primary validation (`12` trials: `4` seeded `(c_2, c_1)` pairs per prime `p in {1009, 2017, 4099}` at `M = |F_{0.65}|`, matched against the `beta = 0.65` null ensemble): tests `z_{U3} >= 10.0`, exact `alpha == c_2 mod r` recovery (`100%`), and failure of the linear `U^2` max-Fourier peak `xi_{max}^{(U^2)} = argmax_{xi != 0} |hat{f}(xi)|` to recover `c_2`.
  - Sparse-to-dense diagnostic sweep (`A_{quad}` at all `12` `(p, beta)` cells, `M = |F_beta|`): maps the empirical `beta = 1/2` onset against the pre-derived `(M / sqrt(r))^4` law.
- **A/A negative control:** Held-out negation-closed random subset `R_{AA}` per `(p, beta)` cell scored against the `20`-replicate null ensemble and passed through the inverse constructor.

## 4. Lean 4 formal obligation (`lean/GowersU3.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only) over any commutative ring `R`:
1. First difference of `q(x) = a * x^2 + b * x + c`: `q(x + h1) - q(x) = 2 * a * h1 * x + (a * h1^2 + b * h1)`.
2. Second mixed difference: `(q(x + h1 + h2) - q(x + h1)) - (q(x + h2) - q(x)) = 2 * a * h1 * h2` (linear in `h1` and independent of `x`).
3. Third mixed difference: identically `0` for all `x, h1, h2, h3`.
