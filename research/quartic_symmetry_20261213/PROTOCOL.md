# Rational contact stabilizer, 2026-12-13

[pcc:unverified] PR #2761. Before computation freeze the P-256 equation
and point files from #2758. Assume the unique rational bitangent result
of #2742 for the step from stabilizer to full rational group. Determine
the stabilizer independently of any marking. Put the contacts on the
coordinate axes. Cancel the two mixed cubic terms by translations.
Compare the two remaining pure cubic terms with the bitangent restriction
to bound diagonal and swapped transformations. Enumerate all rational
candidates and compare all quartic coefficients. Record exact residues
and accepted candidates. Test a symmetric model with both types and a
coefficient mutation. If there is no nontrivial rational automorphism,
stop this route without concluding geometric asymmetry. Otherwise
investigate the quotient genera before making a polynomial inference.

Use p256_full_bitangents.json SHA-256
a4b4acc2f93d32d1fd81d4b1cb230e1a1e15edb7d42aeb7d287ef87b130c3ec6
and p256_jacobian_prerequisites.json SHA-256
7e76516f04338e526335aef8ea182e869f951a21a03b9e2c3edfc486a8783689
under experiments/nist-333-transfer-20261120/artifacts.
