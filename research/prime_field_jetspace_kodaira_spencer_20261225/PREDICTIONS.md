# Pre-Registered Predictions (`PRIME-JETSPACE-KODAIRA-SPENCER-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1A Positive Control — `E_1(R_k)` `O(1)` DLP & `p`-Annihilation):** Across `24` prime-order curves (`14..22b`) and $k \in \{2, 3, 4\}$, complete projective `RCB` arithmetic over $R_k = \mathbb{F}_p[\varepsilon]/(\varepsilon^k)$ passes `100.0%` of `10,800` group-axiom checks (`>= 10,000`), exact truncated formal-group logarithm $\log_E(t) \bmod \varepsilon^k$ recovers `216/216` (`100.0%`, `>= 192`) $E_1(R_k)$ DLP instances in $O(1)$ time, `[p]u == O` holds for `216/216` points $u \in E_1(R_k)$, and ring multiplication costs exactly `3`, `6`, `10` `fmul` for $k = 2, 3, 4$ (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed group-axiom tuple or any missed $E_1(R_k)$ DLP instance `[pcc:unverified]`.

- **P2 (Panel 1B Anomalous Contrast — Mixed-Char $\mathbb{Z}/p^2\mathbb{Z}$ vs Equal-Char Trivial/Isotrivial vs Non-Trivial Kodaira–Spencer):** Across `16` anomalous curves `#E(F_p) = p` (`14..20b`, `64` targets):
  1. Mixed-char $\mathbb{Z}/p^2\mathbb{Z}$ (Smart lift) produces `[p]tilde{P} != O` and solves `64/64` (`100.0%`) in $O(1)$ time (`[pcc:unverified]`).
  2. Equal-char trivial lift ($A_1 = B_1 = 0$) AND isotrivial deformation ($3 B_0 A_1 - 2 A_0 B_1 \equiv 0 \pmod{p}$) satisfy `[p]tilde{P} == O` identically on `64/64` (`100.0%`, `0/64` solves), because $p = 0$ in $R_2$ kills $E_1$ carries and the trivial section splits $E(R_2) \cong E(\mathbb{F}_p) \oplus E_1(R_2)$ (`[pcc:unverified]`).
  3. Equal-char **non-trivial Kodaira–Spencer** deformation ($3 B_0 A_1 - 2 A_0 B_1 \not\equiv 0 \pmod{p}$) produces a lift-independent, strictly KS-linear nonzero residue `[p]tilde{P} != O` via the Frobenius–Verschiebung non-splitting obstruction, solving `64/64` (`100.0%`) anomalous ECDLP instances in $O(1)$ time purely in characteristic $p$ (`[pcc:unverified]`).
  - *Falsification / diagnostic check:* If trivial/isotrivial equal-char lifts yield nonzero `[p]tilde{P}`, or if non-trivial KS fails proportionality to `3 B_0 A_1 - 2 A_0 B_1 mod p` `[pcc:unverified]`.

- **P3 (Panel 2A — Exact Schur–Zassenhaus Splitting & Zero-MI Coset Decoupling on Ordinary Prime-Order `E(F_p)`):** Across `32` ordinary prime-order curves ($\gcd(N, p) = 1$, `12..20b`, $k \in \{2, 3, 4\}$, `17,280 >= 16,000` points) under non-trivial Kodaira–Spencer deformations:
  1. `s(P)` is `100.0%` (`17,280/17,280`) lift-independent and matches across both projection formulas (`[p]([p^{-1} mod N] tilde{P})` and `tilde{P} - [N^{-1} mod p]([N] tilde{P})`),
  2. `s(P + Q) == s(P) + s(Q)` and `[N]s(P) == O` hold on `100.0%` (`17,280/17,280`) of points,
  3. `[N](s(P) + u) == [N]u` holds `100.0%`, with `0.000` excess mutual information between `t([N]tilde{P})_1` and `k mod N` (`max |Z| < 2.0`) (`[pcc:unverified]`).
  - *Falsification of null:* Any ordinary prime-order curve exhibiting lift-dependent `s(P)`, `[N]s(P) != O`, or `|Z| > 3.5` coset leakage `[pcc:unverified]`.

- **P4 (Panel 2B — Canonical Jet-Coordinate `x_1(P)` Pseudorandomness, Factor-Base Yield Parity & End-to-End IC Overhead):**
  1. Across `32` curves (`32,768` evaluations), `x_1([k]P)` shows zero correlation, MI, or Walsh bias with `k mod N` (mean `|Z| < 2.0`, consistent with uniform pseudorandom null) (`[pcc:unverified]`).
  2. Across `32` curves, `B_jet` and `B_joint` achieve `m = 2` and `m = 3` relation yields statistically indistinguishable from `B_x0` and `B_rand` (mean yield ratios in `[0.95, 1.05]`, `|Z| < 2.0`) (`[pcc:unverified]`).
  3. Across `64/64` verified end-to-end solves (`12..18b`), Jet-IC (`E_eps(R_2)`) exhibits identical scaling exponent to Direct `E(F_p)` IC (`|alpha_jet - alpha_dir| < 0.05`) with strict `>= 3.0x` `fmul` overhead (and `>= 6x..10x` for $k = 3, 4$), while matched `W = 16` cycle-free Pollard $\rho$ (`64/64` verified, OLS slope `~0.50`) strictly outperforms both IC arms (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* If `B_jet` improves `m = 2` or `m = 3` yield by `> 10%` (`Z > 3.5`) or lowers the IC scaling exponent below Direct `E(F_p)` IC `[pcc:unverified]`.

- **P5 (Panel 3 — Live `msolve 0.11.0` F4 Jet-Lifted `S_3` Parity & Macaulay Blowup):** Across `p in {103, 307, 1009}` and `|B| in {4, 6, 8}` (`18` instances), Jet-Lagrange `S_3` achieves `18/18` (`100.0%`) exact solution-set / quotient-dimension parity with Direct `E(F_p)` `S_3` and exhaustive enumeration, while incurring a severe Macaulay peak-cell blowup (`>> 10x`, reaching `> 50x` for Jet-Lagrange and `> 200x` for Jet-Product at `|B| = 8`) (`[pcc:unverified]`).
  - *Falsification of null:* If jet-lifting reduces peak Macaulay cells below Direct `E(F_p)` `S_3` on any `|B| >= 6` cell `[pcc:unverified]`.

- **P6 (Panel 4 — Core Lean 4 Formalization):** `lean/JetspaceKodairaSpencerObstruction.lean` builds cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with zero external dependencies, `>= 55` constructive proved theorems, `0 sorry`, `0 axiom`, `0 native_decide`, and standard core axioms only (`[pcc:unverified]`).
