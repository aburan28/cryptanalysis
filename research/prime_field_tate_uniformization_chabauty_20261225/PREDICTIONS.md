# Pre-Registered Predictions (`PRIME-TATE-UNIFORMIZATION-CHABAUTY-20261225`)

All thresholds and expected ranges below are frozen before implementation or measurement (`[pcc:unverified]`).

- **P1 (Positive Controls Calibration — Degeneration & Tate Curves):**
  - Control 1A (split nodal cubic, `12` safe primes `16..28b`): `12,000/12,000` (`100.0%`) exact $\phi(P + Q) = \phi(P)\phi(Q)$ homomorphism matches and `48/48` (`100.0%`) live $\mathbb{F}_p^*$ index-calculus ECDLP recoveries with sub-$\rho$ relation trials at `24..28b` (`[pcc:unverified]`).
  - Control 1B (cuspidal cubic, `12` primes `16..28b`): `12,000/12,000` (`100.0%`) exact $\psi(P + Q) = \psi(P) + \psi(Q)$ matches and `48/48` (`100.0%`) $O(1)$ ECDLP recoveries (`[pcc:unverified]`).
  - Control 1C (live Tate curve $E_q(\mathbb{Z}/p^k\mathbb{Z})$, `v_p(q) = 1`, `k in {4, 6}`): `48/48` (`100.0%`) exact curve-equation, group-law, Hensel-inversion, and $\log_p$ recovery of $m \bmod p^{k-1}$ (`[pcc:unverified]`).
  - *Instrument invalidation threshold:* Any single failure in Control 1A, 1B, or 1C (`[pcc:unverified]`).

- **P2 (Good-vs-Multiplicative Valuation Disjointness & Deformation Degree Explosion):**
  - All `36/36` smooth ordinary prime-order curves (`14..24b`) satisfy $v_p(\Delta(E)) = 0$ and $v_p(j(E)) \ge 0$, completely disjoint from Tate's $v_p(j) \le -1$ (`100%` verified on Control 1C) (`[pcc:unverified]`).
  - Across `54,000` random pairs on the `36` smooth curves, the nodal map homomorphism rate $\Pr[D_\phi(P, Q) = 1]$ is $< 0.001$ (matching $\approx 1/p$), `16`-bin uniformity $\chi^2$ mean stays consistent with `df = 15` (no systematic bias), $B_{\mathrm{sm}}$-smoothness of $D_\phi$ matches uniform $\mathbb{F}_p^*$ (`|mean Z| < 1.5`), and discrete mutual information $I(\phi([k]P); k)$ matches the permutation null (`[pcc:unverified]`).
  - Formal $t$-series lifts $[k]\tilde{P}(t) \bmod t^d$ ($d = 1..8$) exhibit exact quadratic degree explosion $\deg_t \propto k^2$ (ratio $\deg_t(8)/\deg_t(2) \ge 12$), and the $t = 0$ nodal reduction carries `0` bits on $k \bmod N$ (`gcd(N, p(p-1)) = 1`) (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* If $D_\phi$ smoothness exceeds uniform $\mathbb{F}_p^*$ by $> 5\sigma$ across curves or $I(\phi([k]P); k)$ exceeds the permutation null by $> 5\sigma$ (`[pcc:unverified]`).

- **P3 (Global `37a1` Mazur–Tate Height & Anomalous Smart Controls):**
  - Control 3A (`37a1`, `16` good ordinary non-anomalous primes $p \ge 7$, `k in {4, 5}`): `32/32` Kedlaya Frobenius matrices satisfy exact $\mathrm{Tr}(F_p) \equiv a_p$ and $\det(F_p) \equiv p \pmod{p^k}$, and `800/800` (`100.0%`, $m = 1..25$) evaluations satisfy exact quadraticity $h_p([m]P_0) \equiv m^2 h_p(P_0) \pmod{p^{k-1}}$ with `100.0%` exact recovery of $m^2 \bmod p^{k-1}$ (`[pcc:unverified]`).
  - Control 3B (`12` anomalous curves `14..22b`, `#E(F_p) = p`): `48/48` (`100.0%`) exact Smart formal-group logarithm ECDLP recoveries (`[pcc:unverified]`).
  - *Instrument invalidation threshold:* Any failure in Kedlaya trace/det, height quadraticity on `37a1`, or Smart anomalous recovery (`[pcc:unverified]`).

- **P4 (Target 3C — Torsion Annihilation on Canonical/Teichmüller Lifts & Zero Signal on Non-Canonical Lifts):**
  - Sub-experiment 3C-i (`24` ordinary prime-order curves `10..16b`, `k in {3, 4}`): `768/768` (`100.0%`) Teichmüller / canonical lifts satisfy $[N]\tau(P) = \mathcal{O} \pmod{p^k}$, yielding exact $h_p^{\mathrm{loc}}(\tau(P)) = 0$, $\log_E([N]\tau(P)) = 0$, and depth-2 iterated Coleman integral $I_2^{\mathrm{reg}}([N]\tau(P)) = 0 \pmod{p^{k-1}}$ (`[pcc:unverified]`).
  - Sub-experiment 3C-ii (`24` curves, `256` multiples each, both random $O(p)$ and deterministic minimal-integer lifts): linear $R^2$ against $k$ and quadratic $R^2$ against $k^2 \bmod p$ both have cross-curve mean $< 0.02$ (matching $1/255 \approx 0.0039$ null), mutual information matches permutation null (`|Z| < 3`), and $E_1(\mathbb{Z}_p)$ coset-shift invariance holds on `100.0%` of tested shifts (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* If canonical lifts produce nonzero $h_p$ or $I_2$, or if deterministic minimal-integer lifts produce mean $R^2 > 0.05$ or $> 5\sigma$ mutual information on $k \bmod N$ (`[pcc:unverified]`).

- **P5 (Constructive Lean 4 Formalization):**
  - `lean/TateUniformizationChabauty.lean` builds cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with zero external dependencies, `>= 50` proved theorems, `0 sorry`, and standard axioms only (`[pcc:unverified]`).
