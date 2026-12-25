# Persistent negative result: reciprocal-x pair atoms

- **Mechanism:** full-point pairs whose abscissae satisfy $uv=2\pmod p$, combined as three atom sums to make six-summand relations; fixed exact $2+1$ atom table selector.
- **Exact failure term:** with $K=\Theta(r^{1/6})$, support $\le\binom K3$, so $p_{\rm rel}=O(K^3/r)$. At least $K$ useful atom rows cost $\Omega(r/K)=\Omega(r^{5/6})$ fixed-scan query probes. A full triple hash instead costs $\Theta(K^3)=\Theta(r^{1/2})$ cold setup/space plus $\Omega(r/K^2)=\Omega(r^{2/3})$ target attempts. Neither meets the strict below-rho microgate.
- **Rank defect:** any pair-only row repeats its coefficient in both individual-point columns, so native rank in $2K$ columns is at most $K$. This does not prove anything about unconstrained six-point relations.
- **Measured scope:** four toy ordinary prime-order curves; reciprocal exact support below the matched random-pair support in all four; 128/128 final coordinate-only logs recovered by cold rho controls, with seven natural reciprocal witnesses independently verified. Raw GCS receipts and costs are in `ARTIFACTS.md` and `REPORT.md`.
- **Unresolved:** no universal lower bound on coordinate-specific six-summand solvers, no sparse-matrix or descent run, and no $O(r^{1/3+o(1)})$ general-prime-field algorithm. [pcc:unverified]
