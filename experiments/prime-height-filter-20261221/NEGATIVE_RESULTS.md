# Negative-results ledger: centered-height finite-field factor base

2026-12-21 UTC. Mechanism `height-box/5+1`. Public synthetic ordinary prime-field curves only. Exact code and seed are in `screen.rs` and `PROTOCOL.md`; `AMENDMENT.md` freezes the prime-order follow-up before its run. All figures here are descriptive `[pcc:unverified]`.

The selector scans x in the centered interval [-H,H], H=floor(p^(2/3)), uses an Euler Legendre test, computes each existing root with exponent (p+1)/4, then retains y with centered |y|<=H. The chosen six-term oracle samples five base points and checks whether the residual is in the base. Ordered tuples permit repetition and sign cancellation; the harness tests full points and includes both y signs, so its hit count is not a rank certificate.

| p | #E | B | hits / 20,000 | setup M+S | five-plus-one M+S / 20,000 |
|---:|---:|---:|---:|---:|---:|
| 127 | 106 | 15 | 3,238 | 836 | 1,446,834 |
| 251 | 232 | 23 | 2,107 | 1,629 | 1,563,376 |
| 499 | 504 | 41 | 1,657 | 2,884 | 1,678,418 |
| 1019 | 1032 | 51 | 928 | 5,489 | 1,982,776 |
| 2039 | 2000 | 49 | 549 | 9,562 | 2,183,453 |
| 4099 | 4036 | 47 | 220 | 11,380 | 1,685,532 |
| 2579 | 2621 | 58 | 444 | 9,181 | 1,787,790 |
| 2467 | 2437 | 60 | 473 | 9,345 | 1,886,028 |
| 3079 | 3169 | 58 | 384 | 10,090 | 1,787,586 |

The last three rows use published prime-order fixtures from cryptanalysis PR #3177. The first six groups are composite. FactorDB API records fetched 2026-12-21 UTC give P for the nine p values and for subgroup orders 2621 (fid 2621), 2437 (fid 2437), 3169 (fid 3169). The first six group orders have FF records with fids 106, 232, 504, 1032, 2000 and 4036. Repeated deterministic runs agree byte for byte. The raw rows and benchmark records are committed with this ledger.

**Exact failure term for this concrete selector.** It inspects 2H+1 abscissae, so its own setup needs Theta(H log p)=Theta(r^(2/3) log r) field multiplications and squarings, with H=floor(p^(2/3)) and r=#E=p+O(sqrt(p)). This exceeds both the requested r^(1/3+o(1)) cold total and the square-root boundary before relation collection. Space is O(B). This is a scoped negative for scanning the centered height box, not a lower bound for every height-based or implicit algebraic method. The measured hit fraction is roughly B/r on these small controls; treating it as asymptotic would be unjustified. Under a flat-residual assumption, B needed rows would cost Theta(r) additional five-plus-one probes, but that term remains a heuristic.

**Unmet end-to-end controls.** The screen has no rank certificate, sparse linear algebra, factor-log recovery, target descent, held-out cold logarithm solve, or matched same-target rho run. It makes no algorithmic speed claim. Root and inversion exponentiation are charged in M+S once; additions, memory traffic, and matching are not converted into the displayed M+S proxy. A future stronger structured evaluator would need a new protocol and the full cost boundary.
