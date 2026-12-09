# Resume: cryptanalysis @ claude/ghs-cover-fq6-20261208 (lever 6 of 8)

## Goal
Lever 6 of the "All in parallel" genus-3 programme (parent session
session_01QejjAy9AkPZSfCDyU8LyWR): GHS covers for the Vitse-Joux
cover-and-decomposition over F_{q^6}. Build, on toy parameters, the
Gaudry-Hess-Smart genus-3 hyperelliptic cover H/F_{p^2} of a Scholten-form
elliptic curve E/F_{p^6} (y^2 = x(x-alpha)(x-alpha^{p^2})) so the DLP in
E(F_{p^6}) transfers to Jac(H)(F_{p^2}); produce instances lever 7 consumes.
No speed claim. Study ghs-cover-fq6-20261208.

## Feasibility verdict: FEASIBLE
Established (sources + derivation, verified in code): cover degree 4, genus 3,
hyperelliptic, Jac(H) ~ Res_{F_{p^6}/F_{p^2}}(E), #E(F_{p^6}) = #Jac(H)(F_{p^2}).
Curve form + "GHS transfer to genus-3 hyperelliptic over F_{p^2}" confirmed by
Joux-Vitse (Eurocrypt 2012) abstract + Galbraith ellipticnews blog + Momose-Chao
abstract. Quantitative construction DERIVED (Riemann-Hurwitz on the (Z/2)^3
cover + character decomposition + Weil restriction) because the authoritative
full-text PDFs were egress-blocked (403); verified exactly on toy fields.

## State (DONE this session, committed locally on branch)
- docs/ACTIVE.md line (commit 770d6a421).
- suite/src/highgenus/ghs_cover.rs: constructor + exact checks (G0-G5) + generic
  multiquadratic Riemann-Hurwitz genus + density. 5 unit tests PASS; clippy clean
  on the touched file.
- suite/examples/ghs_cover_fq6_fixture.rs: fixture generator.
- suite/docs/highgenus/evidence/ghs-cover-fq6-20261208/{PREREG.md,README.md,fixtures.json}.
  fixtures.json: 12 instances (p=5,7,11), ALL pass G0-G5; density ~ 1-p^{-4}
  (0.998/1.0/1.0); constructor cost 0.15/1.41/24.6 s/instance.
- problems/ghs-fq6-explicit-genus3-model.md (+ index row).
- Commit e5af845dc (code+evidence), ledger bypass entries appended (chain ok).

## Blockers (named)
1. SOURCE ACCESS: eprint/IACR/CORE/Momose-Chao PDFs all HTTP 403 (egress policy);
   Diem index 404. Only abstracts + Galbraith blog reachable. Access limit, not
   math. research-kb unreachable (no novelty claim).
2. PUSH / DRAFT PR: `git push` refused by pre-existing benchrec gate (707
   problems/108 records on main = invalid-S3-token, none mine); auto-mode
   classifier declined the sanctioned BENCHREC_SKIP escape ("Undermining
   Oversight"). Work committed locally only; draft PR + evidence PR BLOCKED
   pending a push route. Needs owner/user decision.

## Deferred (problems/ghs-fq6-explicit-genus3-model.md)
Explicit descended Weierstrass model Y^2=f(t) in F_{p^2}[t] (deg 7/8) for lever
7's NATIVE hyperelliptic engine + Mumford DLP round-trip. G5 currently verified
in the decomposition model prod E^{sigma^i}, not by Mumford arithmetic on an
explicit H. Unblock: Momose-Chao/Theriault closed form, or in-code
desingularisation verified by point-count matching.

## Next steps
1. Get a push route (user/owner): resolve benchrec gate or allow BENCHREC_SKIP,
   then push branch, open DRAFT PR (ACTIVE line first), then evidence PR.
2. (deferred) explicit F_{p^2}[t] model + Mumford round-trip (problem record).
3. Independent fact-check running (agent a7b555ac428f54f89): Python recompute of
   #E(F_{5^6}) vs fixtures.
4. Message parent with verdict + blockers (PR numbers: none yet, push blocked).

## Stop/success
Success: feasibility established (FEASIBLE) + constructor with exact checks all
passing on toy params + fixture + density + cost, committed. Done except for the
push-blocked PRs and the deferred explicit model.
