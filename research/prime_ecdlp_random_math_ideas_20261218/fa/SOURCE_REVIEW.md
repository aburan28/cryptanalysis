# Independent source review — FA

## Decision

**No FA card survives as a faster ECDLP algorithm.** Retain three narrowly scoped proof/audit objects: FA-1's finite character-sum identities and conditional energy certificate, FA-2's sparse-field/group-uncertainty calculation after correcting its scope, and FA-3's moment/Hankel identities plus the nontrivial-character oracle equivalence. Reject FA-3's advertised quantitative spectral floor until a real filter theorem and a moment-computation lower bound are supplied. All numerical predictions remain **[pcc:unverified]**.

This review did not run experiments, browse sources, edit `MYTHOS_REPORT.md`, or create PCC claims. The source-pack statements about December 2026 algorithms are claims to be acknowledged, not independently validated speedups. [pcc:unverified]

## Coverage and source compliance

- Only **three** fully developed ideas are supplied. `prompts/COMMON.md` requires at least five ideas with all seven required elements. The short self-rejected list does not satisfy that requirement; the correct response is to record the shortfall, not pad the lane with analogies. [pcc:unverified]
- The report does use exact finite-dimensional harmonic analysis, so it is not merely Banach-space decoration. Its useful content is discrete Fourier/additive combinatorics, as anticipated by `RANDOM_MATH_PRIOR_ART_20261218.md` lines 47–58.
- FA-1 properly attaches to `LEAD-ICE-decomposition-probability-audit`; FA-3 also belongs there rather than forming a separate attack lead. FA-2 is a restricted sparse-harmonic barrier, not an extension of Shoup's generic lower bound to coordinate algorithms.
- The literature map omits the supplied December 2026 tensor/counting claims. It must not imply that older PKM/APS/rho comparisons exhaust the current asymptotic literature. Those newer claims are conditional, externally dependent, incompletely reviewed, or practically unreachable according to the prior-art pack.
- Hypothesis W is a plausible sheaf-theoretic route but is not verified by the supplied packs. Every conclusion using its constants must remain conditional until the Lang-torsor sheaf, geometric nontriviality, Swan conductor, and the `3`/`4` constants are proved or checked against primary sources.

| Card | Review disposition |
|---|---|
| FA-1 | **Retain exact audit and conditional bound; no attack or production stage** |
| FA-2 | **Retain corrected, model-relative uncertainty result; RIP remains a conjecture** |
| FA-3 | **Retain exact identities only; withdraw the quantitative floor as unproved** |

## FA-1 — additive energy of coordinate factor bases

### What is sound

With ordered tuples and the report's Fourier normalization, identities (i)–(v) are elementary finite Fourier analysis. In particular,
\[
|N_m(Q)-|F|^m/r|\le \Lambda^{m-2}|F|\qquad(m\ge2)
\]
follows by isolating the trivial character and applying Parseval to the remaining sum. The Cauchy–Schwarz support bound is also exact. The interval completion argument explains the extra `+1` from the zero field frequency. Q can enter a later decomposition test through `(x(Q),y(Q))`, and any scalar must be accepted only after `[ℓ]P=Q`.

This is useful as an **exact second-moment audit** for the existing decomposition-probability lead. It is not a new decomposition oracle: the target test still needs a factor-base membership/decomposition method and logs.

### Required corrections

1. **“Weil-certifiable factor bases are exactly those too large” is too strong.** The calculation shows only that this particular sufficient uniformity certificate forces `|F|` above the stated threshold. It does not characterize every possible certificate or every non-Weil proof. [pcc:unverified]
2. The random-like denominator `m!|F|^m+|F|^{2m}/r` is an asymptotic comparison, not an exact expectation for ordered tuples with repeated points. A small-toy null must include diagonal terms, orbit/sign conventions, and the actual random-set sampling law. Lower energy means a larger support lower bound/more uniform tuple distribution, **not more decompositions**: the total ordered tuple count is fixed at `|F|^m`.
3. `|F|` must be recorded exactly. An interval can contribute zero, one, or two affine points per x-coordinate; `H`, the number of usable x-coordinates, and the number of points are not interchangeable.
4. The exact audit is already dominated at the proposed IC scale and must remain a research instrument. It supplies no online scalar-recovery pipeline and no speedup row.
5. The proposed statistical gates pool different sizes without defining the paired variance model. Use per-size paired interval-minus-random differences, frozen independent replicates, and a declared multiple-comparison rule. A toy anomaly is not an asymptotic theorem.

### Experiment feasibility and retained protocol

The original support gate is incompatible with its cap. Near `k=20`, one `H≈r^0.6`, `m=3` instance enumerates about `r^1.8≈2^36` ordered tuples; `H≈r^1/2`, `m=3` is about `2^30` tuples per curve. Repeating either over roughly 100 curves, while retaining all histograms, is not a 2-CPU-hour/4-GB experiment. That support gate cannot be claimed achievable as written.

A legitimate **small exact diagnostic**, not a replacement asymptotic validation, is:

- Freeze seed `20261217`, the report's curve generator with `k∈{12,13,14}`, `s=0..7`, and all selected curve records before outcomes. Use `H∈{8,16,32,64}` for `m∈{2,3}`, with additional `m=2` rows at `H∈{128,256}`.
- Enumerate every ordered tuple; verify each sum; independently recompute selected rows by sumset dynamic programming. Record exact `|F|`, `E_m`, `D_m`, degeneracies, and the complete histogram.
- Pair each interval with frozen random-matched point sets, shifted intervals, and the consecutive-scalar positive control. Known scalar logs in the random/AP controls are control metadata only, never attack inputs.
- **Support gate:** all frozen cells finish, exact identity checks agree, and the complete raw rows and seed manifest are retained. **Positive anomaly gate:** a predeclared per-size paired deficit survives the randomization/multiple-comparison threshold and is reproduced on independent curve seeds. **Kill gate for the tested interval-anomaly hypothesis:** no reproducible paired deficit beyond that threshold; this kills only the tested toy hypothesis, not all structured factor bases. Kill any attack promotion automatically because exact enumeration is already above matched rho at the stated IC scaling.

The original large-grid hypothesis remains untested unless a separately capped protocol honestly reports its censored cells.

## FA-2 — field/group spectral uncertainty

### What survives after correction

The coefficient estimate is the useful core. For a field-Fourier support of size K, Cauchy–Schwarz and the two Parseval normalizations give
\[
|\widehat g(\chi)|\le 4\sqrt{K/p}\,\|g\|_2
\]
for every nontrivial group character, modulo W. For mean-zero `g`, restricting to the T characters carrying a θ-fraction of the nontrivial group-side mass yields `K T ≥ θ p r/16`.

The single-character conclusion should be proved **directly from the coefficient estimate**, not by pretending the coordinate-extended character is mean-zero. For nontrivial `χ_k`, extended by zero at O, its field mean is `-1/(r-1)`. Applying the coefficient estimate at its own group character gives the corrected exact-representation bound [pcc:unverified]
\[
K\ge p(r-1)/16.
\]
Thus the report's qualitative incompressibility conclusion survives with the off-by-one and mean conventions made explicit.

The small-K Gershgorin calculation is also a valid conditional argument under W: with diagonal `r−1` and off-diagonal magnitude at most `4√p`, `K≤√p/8` gives the stated order-two Gram lower bound and `cos²` estimate. A″ is only a conjecture, not a theorem or a basis for an unconditional cost claim.

### Scope and cost corrections

- This is a barrier for **linear surrogates in a K-sparse additive-character dictionary**. It does not by itself cover kernel PCA, nonlinear feature maps, arbitrary harmonic regression, resultants, tensor algorithms, or coordinate algorithms outside that representation. Exact representation of one character is not a lower bound on every approximation or every logarithm algorithm.
- The claim `K > 1.25√r` for `ρ>6r^(−1/4)` does not follow from `K≥ρ²r/32`: that threshold gives only `K≥1.125√r`. The constant and the field-op/group-addition unit mismatch must be corrected. State the small-K hypothesis whenever the Gershgorin approximation bound is used.
- A structured Gram violation would be a representation anomaly, not an ECDLP lead until it yields a coordinate-only target algorithm with charged training, model evaluation, failures, and verification.
- Numerical character tests need exact/high-precision error budgets. A numerical value just above `4√p` is not a refutation without a certified error bound.

### Experiment/proof gate

First prove W or state it as an explicit theorem hypothesis. Before running the proposed spectral grid, publish an operation/memory preflight: a full `(a,b)` grid costs `p²` field modes per sampled `k` and an FFT for each `b`; repeating it over 32 characters and 20 curves is not covered by the stated 1-hour cap. The full-grid cell and sampled cells must be separated. [pcc:unverified]

Retain the random-permutation and adversarial-dictionary controls, but use the actual number of tested modes to compute the null extreme-value scale. **Kill gates:** retract the numerical constant on a certified violation; retract A″ on a valid counterexample in its stated random/structured class; kill attack promotion if no sparse surrogate yields arbitrary-target recovery below the fully charged matched-rho cost. A bounded Gram sample cannot prove RIP or a general attack lower bound. [pcc:unverified]

## FA-3 — moments, Hankel matrices, and filters

### Exact content worth retaining

For the stated convolution operator, `M_F^tδ_O(Q)=N_t(Q)/|F|^t`; the spectral moment formula follows by orthogonality. With nonzero residues and distinct nodes, the finite Hankel rank is `min(T,r′)`. These are exact finite-dimensional statements and fit the existing decomposition-count audit.

The eigenvector statement needs two exceptions: Lanczos requires symmetry (for example `F=−F`); otherwise use a nonsymmetric method. More importantly, the **trivial character `k=0` carries no target logarithm**. Only a nontrivial simple character with `k≠0` permits inversion of `k mod r` and recovery from `χ_k(Q)`. “gcd(k,r)=1 is automatic” is false at `k=0`. Exact root-of-unity/argument recovery and its cost must also be stated.

### Why the advertised floor is not rigorous

1. A Chebyshev/Remez degree bound cannot be asserted for an arbitrary discrete best-isolated node without precise hypotheses. An upper filter construction on an interval is not automatically a lower bound on the discrete minimum-degree problem. Exclude `λ_0=1`, specify the node geometry, and prove the extremality theorem before using `Φε≳c√r`. [pcc:unverified]
2. Enumeration and sumset DP give **upper costs of two algorithms**, not a lower bound on every way to obtain moments. `|F|·min(|F|^(t−1),r)` also omits the DP depth factor and does not establish an oracle-model minimum.
3. Monte Carlo sample complexity depends on the actual Bernoulli mean and required confidence/absolute error; the assertion `≥rt` samples is not a universal exact-computation bound. Multiple moments may also share work.
4. The filter error expression `1±ε√r/…` is not derived. With uniform residue `1/r` and |q|≤ε at every other node, the direct triangle bound is different and needs an explicit norm.
5. Consequently `Φε r|F| ≳ r^(3/2)|F|` and the “miraculously isolated node” floor must be withdrawn. The report may call these conjectural diagnostics only. A small measured Φ would still not break any floor without a cheaper arbitrary-target moment algorithm.

The original experiment's `T·r·|F|` rows up to `T=2r`, `|F|=√r`, and 160 targets are likewise incompatible with the 2-hour cap without a preflight. Complex Prony/filter recovery needs enough precision to round a phase to one of r values, followed by exact `[ℓ]P=Q`; failure below an unproved Φ threshold is not a support gate for a theorem.

**Retained kill/support gates:** prove the moment identities and nontrivial-oracle equivalence exactly; kill the quantitative floor if the discrete filter lower bound or moment lower bound fails; treat anomalously small Φ only as a diagnostic; and require actual arbitrary-target recovery, all failed attempts, and full costs before considering a positive lead. [pcc:unverified]

## Common mandatory gates for any revived FA mechanism

1. **Arbitrary target:** the evaluator receives only public curve data and `(x(Q),y(Q))`. Fixture scalars, BSGS logs, random-control logs, and planted relations stay outside the attack input and online interval. Test exceptional targets and verify every returned scalar by exact scalar multiplication. [pcc:unverified]
2. **Charged comparison:** freeze setup and target-dependent intervals; charge transforms, training, moment generation, failed/timed-out trials, memory, relation checks, linear algebra, descent, and verification. Compare on the same Q and in one operation model with one-target rho and the relevant IC claimant. Stage spectra, energies, and correlations are not speedups.
3. **Frozen evidence:** predeclare seeds, curve records, support/censoring rules, feasible resource caps, exact controls, error budgets, and retained raw rows. Do not convert an infeasible support gate or bounded null into impossibility.
4. **Lean scope:** formalize the finite identities separately from W and A″. Do not label W, A″, generic full spectra, the Remez bound, or the moment-cost floor as proved while they remain hypotheses.

**Outcome:** three useful proof/audit fragments, zero attack survivors, and no verified performance claim. [pcc:unverified]
