# Agent Rules: Complex Multiplication Smoothness Investigation for NIST P-256 ECDLP

All work in `/Volumes/SSD990-2/ecdlp-p256-cm-smoothness-20261205/` and its subdirectories must strictly obey the workspace ECDLP rules (`/Volumes/SSD990-2/.agents/rules/ecdlp-index-calculus-only.md`):

## 1. Excluded Curves (`j != 0` and `j != 1728`, `D0 != -3, -4`)
- **No `j = 0` or `j = 1728` curves:** Never propose, implement, benchmark, or extrapolate to curves with $j(E) \equiv 0 \pmod p$ (e.g., `secp256k1`, $y^2 = x^3 + b$, order-6 CM / GLV automorphisms) or $j(E) \equiv 1728 \pmod p$ (e.g., $y^2 = x^3 + a x$, order-4 CM automorphisms), nor curves $\mathbb{F}_p$-isogenous to $j \in \{0, 1728\}$.
- **Mandatory programmatic check on all test/scaled curves & CM discriminants:** Every target curve and every scaled prime-field test instance $E/\mathbb{F}_p$ must assert $\Delta(E) \not\equiv 0 \pmod p$, $j(E) \not\equiv 0, 1728 \pmod p$, and fundamental Frobenius discriminant $D_0(t^2 - 4p) \notin \{-3, -4\}$ (which by Tate/Deuring guarantees $E$ is not $\mathbb{F}_p$-isogenous to $j \in \{0, 1728\}$). Likewise, any auxiliary CM discriminant $D$ tested must satisfy $D_0(D) \notin \{-3, -4\}$.
- **No degenerate/special-order families:** Exclude supersingular ($t \equiv 0 \pmod p$), anomalous ($\#E(\mathbb{F}_p) = p$), and low-embedding-degree MOV/Frey–Rück curves.

## 2. Excluded Non-Index-Calculus Algorithms
Never propose, implement, execute, benchmark, or hybridize any non-index-calculus ECDLP algorithm — whether as a primary solver, a sub-stage, a factor-base labeler, a relation collector, a preprocessing table, or an empirical baseline:
- **No BSGS:** No Shanks Baby-Step Giant-Step, multi-target BSGS, negation/automorphism BSGS, giant-step orbit/stride collision tables, or BSGS-assisted relation/target lookup.
- **No Pollard $\rho$ or Kangaroo:** No Pollard's $\rho$, Pollard's kangaroo ($\lambda$), distinguished-point (DP) random walks, cycle-free negation walks, multi-target Hitchhiker $\rho$, Oorschot–Wiener parallel collision search, or Hellman/DP time–memory tradeoff chains.
- **No Other Non-Index-Calculus Methods:** No generic group collision / birthday / MITM / Wagner $k$-tree group-sum solvers lacking an algebraic factor base and linear-algebra phase; no Pohlig–Hellman subgroup attacks; and no generic multi-target or generic preprocessing collision schemes.

## 3. Required Pure Index Calculus Structure & Stage Accounting
1. **Algebraic Factor Base ($\mathcal{B}$, plus optional structured large-prime base $\mathcal{L}$):** Explicitly defined subset of curve points (or algebraic cover / divisor / CM-correspondence objects) specified by coordinate/polynomial/CM conditions with $|\mathcal{B}| = o(n^{1/2})$.
2. **Algebraic Point Decomposition / Relation Collection:** Expressing points derived from $(G, Q)$ as $\mathbb{Z}$-linear combinations over the factor base via algebraic/polynomial elimination (Semaev summation polynomials $S_m$, univariate/bivariate resultant + polynomial root-finding / GCD, Gröbner/F4, Vélu pullback polynomials, or Hecke correspondence polynomials) — with zero BSGS, $\rho$, or generic collision-walk subroutines.
3. **Sparse Linear Algebra & Target Descent:** Solving the collected relation matrix modulo the prime subgroup order $n$ (e.g., 2-core filtering / structured Gaussian elimination + Sparse Wiedemann over $\mathbb{Z}/n\mathbb{Z}$) and recovering $x \equiv \log_G(Q) \pmod n$ with full end-to-end cold stage accounting (`fb_setup_ops + decomp_accepted_ops + decomp_rejected_ops + filter_ops + linalg_ops + descent_ops + verify_ops == declared_total_ops`) and `[x]G == Q` verification.
4. **IC-vs-IC Benchmarking Only:** Compare candidate CM-smoothness Index Calculus pipelines strictly against frozen Pure Algebraic Index Calculus baselines (`IC0_Pure_Semaev`) on identical curves and fresh random targets $Q = [x]G$.
