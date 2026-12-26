# Principal divisor witness protocol, 2026-12-13

[pcc:unverified] PR #2758. Freeze before arithmetic. Check the two
equations and rational points from the artifacts below. Ignore theta
labels and verification flags. For each field first check coprimality
of the proposed odd prime n and the opposite-sign order (2p+2−n)³.
Then check smoothness, incidence and whether n(P1−P2) is principal by
homogeneous section spaces. If yes, L(1) is divisible by n since the
class is nonzero and n is the standard prime. Otherwise retain the
failure, which alone does not disprove n³. Do not infer rank or a
complete polynomial from one class.

Exercise the same section identities on the directly enumerated #2754
panel, using F3 and F5 smooth rows with rational points and known group
orders. Require an incorrect order or sign to be rejected, and reject
altered points and equations. Separate predictions from computations.
Use only fixed public curve data and local resources.

SHA-256 under experiments/nist-333-transfer-20261120/artifacts

    9443194d25b7090998946b1486276ba245b88c254668e1a04cb701d7dcad1365  p224_descended_quartic.json
    a4b4acc2f93d32d1fd81d4b1cb230e1a1e15edb7d42aeb7d287ef87b130c3ec6  p256_full_bitangents.json
    23eb32da9768c8b34ca936f4b9e7544762a1056824d8cc4b0b6214c3de3616f6  p224_jacobian_prerequisites.json
    7e76516f04338e526335aef8ea182e869f951a21a03b9e2c3edfc486a8783689  p256_jacobian_prerequisites.json
