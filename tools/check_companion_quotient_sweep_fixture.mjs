import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';

const root = join(dirname(fileURLToPath(import.meta.url)), '..');
const evidenceDir = join(root, 'experiments', 'hyperelliptic-cover-infrastructure');
const fixtureDir = join(evidenceDir, 'companion-quotient-fixtures');
const sha256 = (bytes) => createHash('sha256').update(bytes).digest('hex');
const readJson = (name) => JSON.parse(readFileSync(join(fixtureDir, name), 'utf8'));
const canonical = (value) => {
  if (Array.isArray(value)) return value.map(canonical);
  if (value && typeof value === 'object') {
    return Object.fromEntries(Object.keys(value).sort().map((key) => [key, canonical(value[key])]));
  }
  return value;
};
const canonicalDigest = (value) => sha256(JSON.stringify(canonical(value)));
const fixtures = {
  'transfer-capabilities-smoke.json': [8882, '860a00546d8ce0eae4efbcc90358b785dc6687f5f09f3869f9aeb9afc731cee0'],
  'odd-transfer-sweep-request.json': [314, '0ff0af918937758c49190859e099076dea9ac45dc699a54ab22d4a909d78e0c7'],
  'odd-transfer-sweep-smoke.json': [44349, '1026984041f0262f317feaa23264508ab1343daac64ae9643061bd6c006260cc'],
  'odd-transfer-sweep-verify-smoke.json': [449, '346a59004646f74928bf0e13bc3c63d14517429fce6f23fdaf0d83db57042b6d'],
  'odd-extension-transfer-sweep-request.json': [366, 'b57219d51f0b505620c401c6554da0c3466f4a174def5f28202f549e59043941'],
  'odd-extension-transfer-sweep-smoke.json': [10648, '79e4310110b9fc80e241d2d411b5ef66dd3dd4403bdacab10a30f66ef771f092'],
  'odd-extension-transfer-sweep-verify-smoke.json': [449, 'c1f0180b7ef20a1f4bfbd8464954ab0508144588f4e13ed5a18dc332d3d75171'],
};

const receiptBytes = readFileSync(join(evidenceDir, 'companion-quotient-sweep-receipt.json'));
assert.equal(receiptBytes.length, 5422, 'custody receipt: byte length');
assert.equal(
  sha256(receiptBytes),
  '1118bee6f46215900c3b26042b7d42b61414ff0aa261b453952fc19d66602bbf',
  'custody receipt: SHA-256',
);
const receipt = JSON.parse(receiptBytes.toString('utf8'));
assert.equal(receipt.schema_version, 'companion-quotient-sweep-custody-receipt/v1');
assert.equal(receipt.producer.pull_request, 6121);
assert.equal(receipt.producer.final_head, 'c32e60fff1cc4187af75676f16051d8a60b6d479');
assert.equal(receipt.producer.merge_commit, 'b72d0a74527aec978ffea7c8d6119dc5dc1402d7');
assert.deepEqual(receipt.source_custody.generator, {
  path: 'src/bin/curve_transfer_sweep.rs',
  bytes: 139118,
  sha256: '2045d07879ac38e1e63fe5b085f8285a8e3ccbd57ae755422eaab1195b1e3eb1',
});
assert.deepEqual(receipt.source_custody.geometry_checker, {
  path: 'src/bin/curve_cover_check/checker.rs',
  sha256: 'b4e8391ec7dfc2cf853a67882d38028f13398429a79d3cc16ad9272f8c1d6101',
});
assert.deepEqual(receipt.source_custody.model_adapter, {
  path: 'src/bin/curve_cover_check/models.rs',
  sha256: '2a8569ac5b33d55d1fa312f1da0be3b49578ff916dc8cccd41561ad3c25d8f5d',
});
assert.deepEqual(receipt.source_custody.companion_arithmetic, {
  path: 'src/cryptanalysis/chained_transfer/bielliptic.rs',
  bytes: 36301,
  sha256: '29482c2ab5787bff48cbf35727af02e13f033570f5a0cff4f1d5aff6d3f52781',
});
assert.deepEqual(receipt.source_custody.registry, {
  path: 'docs/curves/registry.json',
  sha256: '57bb99abf09a4e7b3f4cba00eac88cbca7524123c0bc0426d98b92a396f41885',
});
assert.deepEqual(receipt.source_custody.release_workflow, {
  path: '.github/workflows/release.yml',
  sha256: '066e2d1ff3e78e308300bdb56bf0c38c3294d63df1dd0b99090f4284e346acb0',
});
assert.equal(receipt.source_custody.source_equivalence_check, 'git diff --exit-code c32e60fff1cc4187af75676f16051d8a60b6d479 -- src/bin/curve_transfer_sweep.rs src/bin/curve_cover_check src/cryptanalysis/chained_transfer src/prime_hyperelliptic docs/curves/registry.json');
assert.equal(receipt.source_custody.source_equivalence_result, 'clean');
assert.deepEqual(receipt.evidence_links.assessment, {
  path: 'docs/curves/cover-transfer-assessments.json',
  bytes: 29116644,
  sha256: 'a1441b0475aae5821f2eb880e78ad15f410f2c9a963be12f784f38239210792f',
});
assert.equal(receipt.evidence_links.plan_uid, 'urn:ecdlp-audit-plan:1:sha256:ef1b51d0db2a7112e764cb44c3692b58b5cc9679e18cd465e70def6fd1312e65');
assert.equal(receipt.evidence_links.custody_policy, 'the assessment and plan remain crypto-owned and are cited by digest rather than copied');
assert.equal(receipt.replay.toolchain, 'rustc 1.98.1 (48a229cea 2026-09-01)');
assert.equal(receipt.replay.host, 'x86_64-unknown-linux-gnu');
assert.equal(receipt.replay.input_registry, 'docs/curves/registry.json');
assert.equal(receipt.replay.result, 'all_commands_exit_zero');
assert.deepEqual(receipt.replay.commands, [
  'curve-transfer-sweep capabilities --output transfer-capabilities-smoke.json',
  'curve-transfer-sweep sweep --request odd-transfer-sweep-request.json --registry docs/curves/registry.json --output odd-transfer-sweep-smoke.json',
  'curve-transfer-sweep verify --input odd-transfer-sweep-smoke.json --registry docs/curves/registry.json --output odd-transfer-sweep-verify-smoke.json',
  'curve-transfer-sweep sweep --request odd-extension-transfer-sweep-request.json --registry docs/curves/registry.json --output odd-extension-transfer-sweep-smoke.json',
  'curve-transfer-sweep verify --input odd-extension-transfer-sweep-smoke.json --registry docs/curves/registry.json --output odd-extension-transfer-sweep-verify-smoke.json',
]);
assert.equal(receipt.claim_boundary, 'The prime smoke records exact same-field companion geometry and two zero natural cross composites. The extension smoke records an unsupported companion backend, not nonexistence. Neither fixture establishes a nonzero cross-factor subgroup transport, a Jacobian index-calculus solver, computational advantage, catalog standing, publication, or completion.');
assert.deepEqual(receipt.statuses, {
  custody: 'verified_exact_clean_head_fixtures',
  explicit_construction: 'verified_for_prime_smoke_fixture',
  extension_companion_backend: 'structured_unsupported',
  subgroup_transfer: 'not_established_natural_cross_maps_are_zero',
  solver: 'not_evaluated',
  dlp_advantage: 'not_evaluated',
  catalog_promotion: 'not_performed',
  nonexistence: 'not_claimed',
});
assert.deepEqual(Object.keys(receipt.fixtures), Object.keys(fixtures));
for (const [name, [size, digest]] of Object.entries(fixtures)) {
  const bytes = readFileSync(join(fixtureDir, name));
  assert.equal(bytes.length, size, `${name}: byte length`);
  assert.equal(sha256(bytes), digest, `${name}: SHA-256`);
  assert.deepEqual(receipt.fixtures[name], { bytes: size, sha256: digest });
}

const capabilities = readJson('transfer-capabilities-smoke.json');
assert.equal(capabilities.schema_version, 'curve-transfer-sweep-capabilities/v1');
assert.ok(capabilities.integrated_request_families.includes('prime_quadratic_pullback_v1'));
const capability = capabilities.families.find(({ id }) => id === 'prime_quadratic_pullback_v1');
assert.equal(capability.shape, 'genus_2_hyperelliptic_split_two_infinity');
assert.equal(capability.map_degree, 2);
assert.equal(capability.construction, 'explicit_equations_and_map');
assert.equal(capability.subgroup_evidence, 'not_verified_by_sweep');
assert.match(capability.companion_quotient, /\(z,w\)=\(g0\/u\^2,g0\*v\/u\^3\)/);
assert.match(capability.limits, /both natural cross composites are zero/);
assert.match(capability.limits, /a solver, and an advantage claim are separate/);

const primeRequest = readJson('odd-transfer-sweep-request.json');
assert.deepEqual(primeRequest, {
  schema: 'curve-transfer-sweep-request/v1',
  selector: {
    kind: 'model',
    value: { v: '1', form: 'y^2=x^3+a*x+b', p: '5', field: 'fp-5', a: '1', b: '1' },
  },
  families: ['prime_quadratic_pullback_v1'],
  bounds: {
    prime_shift_start: 0,
    prime_shift_end: 3,
    max_attempts: 4,
    max_field_bits: 3,
    max_genus: 2,
    max_degree: 2,
  },
});
const prime = readJson('odd-transfer-sweep-smoke.json');
assert.equal(prime.schema_version, 'curve-transfer-sweep/v1');
assert.equal(prime.record_state, 'bounded_search_result');
assert.deepEqual(prime.request, primeRequest);
assert.equal(prime.summary.parameter_points_attempted, 4);
assert.equal(prime.summary.verified_candidates, 4);
assert.equal(prime.summary.verified_candidates_semantics, 'counts_primary_source_candidates_only; nested_companion_quotient_maps_do_not_increment_this_counter');
assert.deepEqual(prime.summary.companion_quotients, {
  exact_constructions: 4,
  nested_map_count: 4,
  primary_candidates_with_outcome: 4,
  runtime_dispositions: { quintic_conversion_requires_rational_weierstrass_point: 4 },
  runtime_replayed: 0,
  structured_unsupported: 0,
});
assert.equal(prime.candidates.length, 4);

const mod = (value, p = 5) => ((value % p) + p) % p;
const encode = (value) => `0x${value.toString(16)}`;
const trim = (poly) => {
  const out = poly.map((x) => mod(x));
  while (out.length > 0 && out.at(-1) === 0) out.pop();
  return out;
};
const inverse = (value) => {
  for (let x = 1; x < 5; x += 1) if (mod(value * x) === 1) return x;
  throw new Error(`noninvertible coefficient ${value}`);
};
const remainder = (left, right) => {
  const out = trim(left);
  const divisor = trim(right);
  assert.ok(divisor.length > 0, 'polynomial division by zero');
  while (out.length >= divisor.length) {
    const scale = mod(out.at(-1) * inverse(divisor.at(-1)));
    const shift = out.length - divisor.length;
    for (let i = 0; i < divisor.length; i += 1) {
      out[i + shift] = mod(out[i + shift] - scale * divisor[i]);
    }
    while (out.length > 0 && out.at(-1) === 0) out.pop();
  }
  return out;
};
const gcd = (left, right) => {
  let a = trim(left);
  let b = trim(right);
  while (b.length > 0) [a, b] = [b, remainder(a, b)];
  if (a.length === 0) return a;
  const scale = inverse(a.at(-1));
  return a.map((coefficient) => mod(coefficient * scale));
};

for (const [index, candidate] of prime.candidates.entries()) {
  const shift = candidate.parameters.prime_subfield_shift;
  assert.equal(shift, index);
  assert.equal(candidate.family, 'prime_quadratic_pullback_v1');
  assert.equal(candidate.statuses.explicit_construction, 'verified');
  assert.equal(candidate.statuses.subgroup_transfer, 'not_verified_by_sweep');
  assert.equal(candidate.statuses.solver_evidence, 'not_evaluated');
  assert.equal(candidate.statuses.dlp_advantage, 'not_evaluated');
  const g0 = mod(shift ** 3 + shift + 1);
  const g1 = mod(3 * shift ** 2 + 1);
  const g2 = mod(3 * shift);
  const g = [g0, g1, g2, 1];
  const f = [g0, 0, g1, 0, g2, 0, 1];
  assert.deepEqual(candidate.source.record.f, f.map(encode));
  assert.deepEqual(candidate.certificate.f, f.map(encode));
  assert.deepEqual(candidate.map.record.x, [shift, 0, 1].map(encode));
  const derivative = f.slice(1).map((coefficient, degree) => mod(coefficient * (degree + 1)));
  assert.deepEqual(gcd(f, derivative), [1], `shift ${shift}: squarefree source sextic`);
  assert.equal(f.length - 1, 6);
  assert.equal(f.at(-1), 1);

  const companion = candidate.companion_quotient;
  assert.equal(companion.relation_to_primary_candidate, 'same_genus_2_source_second_degree_2_quotient');
  assert.equal(companion.catalog_record_status, 'not_promoted_to_ec1_icv1_or_cv1');
  assert.deepEqual(companion.certificate.shifted_cubic_coefficients_ascending, g.map(encode));
  assert.equal(companion.certificate.source_identity_matches_primary_candidate, true);
  assert.equal(companion.certificate.same_prime_field_definition, true);
  assert.equal(companion.certificate.separable_in_admitted_characteristic, true);
  assert.equal(companion.map.record.source_cover_uid, candidate.source.cover_uid);
  assert.equal(companion.map.record.degree, 2);
  assert.equal(companion.target.record.a2, `${g1}`);
  assert.equal(companion.target.record.a4, `${mod(g2 * g0)}`);
  assert.equal(companion.target.record.a6, `${mod(g0 * g0)}`);
  const cubic = [mod(g0 * g0), mod(g2 * g0), g1, 1];
  const cubicDerivative = cubic.slice(1).map((coefficient, degree) => mod(coefficient * (degree + 1)));
  assert.deepEqual(gcd(cubic, cubicDerivative), [1], `shift ${shift}: nonsingular companion`);
  assert.deepEqual(companion.map.record.coordinate_map.z, {
    denominator_ascending_u: ['0x0', '0x0', '0x1'],
    numerator_ascending_u: [encode(g0)],
  });
  assert.deepEqual(companion.map.record.coordinate_map.w, {
    offset: [],
    v_multiplier_denominator_ascending_u: ['0x0', '0x0', '0x0', '0x1'],
    v_multiplier_numerator_ascending_u: [encode(g0)],
  });
  // Independently compare the cleared u^6 coefficients after substituting
  // z=g0/u^2 and w=g0*v/u^3 into the companion equation.
  const substitutedLeft = [f[0], f[2], f[4], f[6]].map((x) => mod(g0 ** 2 * x));
  const substitutedRight = [g0 ** 3, g1 * g0 ** 2, g2 * g0 ** 2, g0 ** 2].map((x) => mod(x));
  assert.deepEqual(substitutedLeft, substitutedRight);
  let affineFibersChecked = 0;
  for (let u = 1; u < 5; u += 1) {
    for (let v = 0; v < 5; v += 1) {
      const u2 = mod(u * u);
      const sourceRight = mod(g0 + g1 * u2 + g2 * u2 ** 2 + u2 ** 3);
      if (mod(v * v) !== sourceRight) continue;
      const z = mod(g0 * inverse(u2));
      const w = mod(g0 * v * inverse(mod(u2 * u)));
      assert.equal(mod(w * w), mod(z ** 3 + g1 * z ** 2 + g2 * g0 * z + g0 ** 2));
      const negativeU = mod(-u);
      const deckZ = mod(g0 * inverse(mod(negativeU * negativeU)));
      const deckW = mod(g0 * v * inverse(mod(negativeU ** 3)));
      assert.equal(deckZ, z);
      assert.equal(deckW, mod(-w));
      // The deck involution for pi2 is (u,v)->(-u,-v).  Evaluate pi1 on
      // both points: their target x-coordinates agree and y-coordinates are
      // elliptic opposites, so their pushforward sum is zero.
      const primaryX = mod(u2 + shift);
      const primaryY = v;
      const companionDeckV = mod(-v);
      const deckPrimaryX = mod(negativeU ** 2 + shift);
      const deckPrimaryY = companionDeckV;
      assert.equal(deckPrimaryX, primaryX);
      assert.equal(mod(primaryY + deckPrimaryY), 0);
      affineFibersChecked += 1;
    }
  }
  assert.ok(affineFibersChecked > 0, `shift ${shift}: no affine generic fibers checked`);
  assert.equal(companion.certificate.companion_equation_identity, 'verified_exact_cleared_denominator_polynomial_identity');
  assert.equal(companion.map.record.projective_behavior.source_infinities, 'map_to_(z,w)=(0,+/-g0)');
  assert.equal(companion.map.record.projective_behavior.fiber_over_target_infinity, 'the_two_geometric_points_above_u=0');
  assert.equal(companion.cross_map_boundary.value, 'zero');
  assert.deepEqual(companion.cross_map_boundary.composites.map(({ composite, value }) => [composite, value]), [
    ['pi2_*_after_pi1^*', 'zero'],
    ['pi1_*_after_pi2^*', 'zero'],
  ]);
  assert.equal(companion.cross_map_boundary.transport_disposition, 'both_natural_cross_maps_annihilate_the_other_elliptic_factor_instead_of_transporting_it');
  assert.equal(companion.statuses.cross_factor_composition, 'theorem_derived_zero_runtime_not_replayed');
  assert.equal(companion.statuses.jacobian_factor_decomposition, 'implemented_and_focused_same_implementation_tested_not_replayed_by_sweep');
  assert.equal(companion.statuses.subgroup_transfer_from_primary_target, 'natural_cross_map_zero_so_no_nontrivial_primary_subgroup_is_injected');
  assert.equal(companion.statuses.runtime_replay, 'quintic_conversion_requires_rational_weierstrass_point');
  assert.equal(companion.statuses.solver_evidence, 'not_evaluated');
  assert.equal(companion.statuses.dlp_advantage, 'not_evaluated');
  assert.equal(companion.target.record.catalog_schema_status, 'not_an_ec1_or_icv1_record');
  assert.equal(companion.map.record.catalog_schema_status, 'not_a_cv1_or_hyperelliptic_infrastructure_record');
  assert.equal(companion.target.model_sha256, canonicalDigest(companion.target.record));
  assert.equal(companion.target.model_uid, `urn:curve-transfer-sweep-companion-target:1:sha256:${companion.target.model_sha256}`);
  assert.equal(companion.map.map_uid, `urn:curve-transfer-sweep-companion-map:1:sha256:${canonicalDigest(companion.map.record)}`);
}

const verificationBoundary = 'construction and equation verification do not establish subgroup preservation, a Jacobian solver, or a DLP advantage';
const primeVerification = readJson('odd-transfer-sweep-verify-smoke.json');
assert.equal(primeVerification.schema_version, 'curve-transfer-sweep-verification/v1');
assert.equal(primeVerification.status, 'verified');
assert.equal(primeVerification.candidate_count, 4);
assert.equal(primeVerification.claim_boundary, verificationBoundary);
assert.equal(primeVerification.result_sha256, canonicalDigest(prime));
assert.equal(primeVerification.result_sha256_preimage, 'compact sorted-key UTF-8 JSON of the complete result value; no trailing newline');

const extensionRequest = readJson('odd-extension-transfer-sweep-request.json');
assert.equal(extensionRequest.selector.value.field, 'fpk-5-2-3999857d');
assert.equal(extensionRequest.selector.value.k, '2');
assert.deepEqual(extensionRequest.selector.value.modulus, ['1', '1']);
assert.deepEqual(extensionRequest.families, ['prime_quadratic_pullback_v1']);
assert.deepEqual(extensionRequest.bounds, {
  prime_shift_start: 0,
  prime_shift_end: 0,
  max_attempts: 1,
  max_field_bits: 5,
  max_genus: 2,
  max_degree: 2,
});
const extension = readJson('odd-extension-transfer-sweep-smoke.json');
assert.equal(extension.schema_version, 'curve-transfer-sweep/v1');
assert.equal(extension.record_state, 'bounded_search_result');
assert.deepEqual(extension.request, extensionRequest);
assert.equal(extension.summary.parameter_points_attempted, 1);
assert.equal(extension.summary.verified_candidates, 1);
assert.deepEqual(extension.summary.companion_quotients, {
  exact_constructions: 0,
  nested_map_count: 0,
  primary_candidates_with_outcome: 1,
  runtime_dispositions: { unsupported_non_prime_field_companion_backend: 1 },
  runtime_replayed: 0,
  structured_unsupported: 1,
});
assert.equal(extension.candidates.length, 1);
const extensionCandidate = extension.candidates[0];
assert.equal(extensionCandidate.statuses.explicit_construction, 'verified');
assert.equal(extensionCandidate.statuses.subgroup_transfer, 'not_verified_by_sweep');
assert.equal(extensionCandidate.statuses.solver_evidence, 'not_evaluated');
assert.equal(extensionCandidate.statuses.dlp_advantage, 'not_evaluated');
const unsupported = extensionCandidate.companion_quotient;
assert.equal(unsupported.source_cover_uid, extensionCandidate.source.cover_uid);
assert.equal(unsupported.disposition, 'unsupported_non_prime_field_companion_backend');
assert.equal(unsupported.catalog_record_status, 'not_promoted_to_ec1_icv1_or_cv1');
assert.equal(unsupported.target, null);
assert.equal(unsupported.map, null);
assert.deepEqual(unsupported.declared_field_scope, {
  base_characteristic: '5',
  basis_policy: 'exact_recorded_power_basis_no_change_of_basis',
  extension_degree: 2,
  kind: 'odd_polynomial_basis_extension',
  label: 'fpk-5-2-3999857d',
  modulus_low_coefficients: ['1', '1'],
});
assert.equal(unsupported.certificate.failed_search_semantics, 'unsupported_does_not_establish_nonexistence');
for (const [key, value] of Object.entries(unsupported.statuses)) {
  if (['dlp_advantage', 'solver_evidence', 'subgroup_transfer_from_primary_target'].includes(key)) {
    assert.equal(value, 'not_evaluated', key);
  } else {
    assert.equal(value, 'unsupported_non_prime_field_companion_backend', key);
  }
}
assert.equal(unsupported.cross_map_boundary.value, 'unsupported_non_prime_field_companion_backend');
assert.equal(unsupported.cross_map_boundary.transport_disposition, 'not_evaluated');

const extensionVerification = readJson('odd-extension-transfer-sweep-verify-smoke.json');
assert.equal(extensionVerification.schema_version, 'curve-transfer-sweep-verification/v1');
assert.equal(extensionVerification.status, 'verified');
assert.equal(extensionVerification.candidate_count, 1);
assert.equal(extensionVerification.claim_boundary, verificationBoundary);
assert.equal(extensionVerification.result_sha256, canonicalDigest(extension));
assert.equal(extensionVerification.result_sha256_preimage, 'compact sorted-key UTF-8 JSON of the complete result value; no trailing newline');

console.log('Companion-quotient custody hashes, formulas, maps, boundaries, and unsupported extension lane: passed.');
