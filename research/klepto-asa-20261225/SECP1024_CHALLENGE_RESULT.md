# Synthetic secp1024k1-B: practice challenge result

This is the execution record for the frozen
[arbitrary-target protocol](SECP1024_CHALLENGE_PROTOCOL.md). The source was
first pushed at `18887cdc52`. Its first `selftest` exited 1 before any curve
arithmetic because Python 3.9.6 could not evaluate the newer union type
alias. The compatibility amendment was pushed at `0a66085186`; its source
SHA-256 is
`c6a359726324b74f5f39abb6a1748b6bae436107c426e5ff87bf3cae8e33b7ca`.
The tuple source remained SHA-256
`a6c6ed92da7b5e70e2a990c7cd3a817965724d72c8c7bc6fae234db0aca5cc14`.

After that amendment, the frozen `selftest` exited zero. It returned
`generator_order_check=true`, `known_scalar_control=true`, and
`sign_pair_control=true`. The frozen `generate` command exited zero and
created the following public practice challenge at
2026-12-25T18:34:08Z `[pcc:unverified]`:

| Field | Value |
| --- | --- |
| Seed | `7c1959448d50d974e9fb8753e7e258a6518c778cc19e927a123b22357a88ff82` |
| First accepted counter | `1` |
| Target abscissa | `90029a5d1cb91b0a833ec22972c12cdf67990bda20879500d32bb82dc536103d8a56970c39992583db669ffa6cc388aa124bf063f86f0db34f5cb9c44b9255b727def7c5a9726cf26eb93ca843778394029dada45e9b646e550ff4fdef2b50f3c1fb5e8b36c373783feeb91d27a31fd55a66f9e267bc0dee81e8777d1c625469` |
| Canonical JSON SHA-256 | `df723a4dd6244154911b68b652b39f3199430f809e11cefae3341bbfbf5803a9` |

Independent `shasum -a 256` reproduced the JSON root. A subsequent
negative verifier control, `verify --challenge
/tmp/secp1024_practice_challenge_20261225.json --answer-hex 11`, exited
zero with `accepted=false` and the same challenge root. This control was
added after the frozen commands; it checks rejection of one wrong answer,
not exhaustive verifier soundness `[pcc:unverified]`.

No claimant committed a trapdoor, solver, or cost ledger before this fixed
practice seed. No arbitrary-target logarithm was recovered. The result is
a **harness correctness control**, not a trapdoor test, provenance proof,
or attack on 1,024-bit ECDLP. A live falsification test still requires the
pre-seed claimant commitment, witnessed fresh seed, independently replayed
scalar, and a complete cost comparison against applicable baselines
`[pcc:unverified]`.
