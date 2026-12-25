# Persistent negative result: scalar-radix six-block factor base

- **Mechanism:** six disjoint known-scalar radix blocks, full-point coordinate-only target decoder by an exact first-three-digit table and giant-step scan.
- **Identity:** every target has six distinct nonzero factor-base summands after a known shift. This is coverage, not a fast selector or an unknown-log relation.
- **Exact failure term:** $p_{\rm rel}=B^3/r$, one-row query cost $\Omega(r/B^3)$ probes, cold table/space $\Omega(B^3)$; therefore $\Omega(B^3+r/B^3)=\Omega(r^{1/2})$ group operations and $\Omega(r^{1/2})$ space at $B=\Theta(r^{1/6})$. The required strict below-$r^{1/2}$ microgate fails even before root, verification and other nonnegative costs.
- **Evidence:** frozen sources and four toy ordinary prime-order curves in `REPORT.md`; 64/64 final coordinate-only logs recovered by the candidate and both counted cold rho controls; independent replay; raw GCS manifest.
- **Scope:** excludes only this explicit generic radix decoder. A coordinate-specific decomposition routine, different factor-base law, or certified multiple-row selector is not falsified. No $O(r^{1/3+o(1)})$ total cold ECDLP result follows. [pcc:unverified]
