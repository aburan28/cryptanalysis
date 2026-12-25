//! A unified prime-field Pollard-rho path.
//!
//! The walk combines two improvements that had lived in separate prime-field
//! experiments:
//!
//! * `best-of-2` shared-inversion steps, choosing between `P + R` and `P − R`
//!   with one field inversion, and
//! * optional folding by the full automorphism group `Aut(E)` (`j = 0`:
//!   order six, `j = 1728`: order four, generic: order two).
//!
//! Folding canonicalises the point and scales its `(a, b)` coefficients by the
//! automorphism eigenvalue, so a distinguished-point collision still yields a
//! scalar equation.  The plain single-inversion walk and the unfolded walk are
//! configurable controls.  The implementation is single-threaded and bounded;
//! its counters are producer diagnostics, not a new asymptotic claim.
//!
//! `[pcc:unverified]`

use std::time::Instant;

use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};

use crate::cryptanalysis::bsgs_fast::FastPoint;
use crate::cryptanalysis::fx_hash::FxMap;
use crate::cryptanalysis::prime_orbit_index_calculus::{scalar_mul_ops, OrbitCurve};

/// Shape and bounds of one bounded rho run.
#[derive(Clone, Debug)]
pub struct RhoUnifiedConfig {
    /// SplitMix/StdRng seed for jumps, starts and reseeds.
    pub seed: u64,
    /// Walkers; zero selects `clamp(round(sqrt(r)/1024), 4, 32)`.
    pub walks: usize,
    /// Distinguished-point bits; `None` selects the orbit-engine rule.
    pub dp_bits: Option<u32>,
    /// Canonicalise by the full `Aut(E)` orbit.
    pub fold: bool,
    /// Use the shared-inversion `P + R` / `P − R` choice.
    pub best_of_two: bool,
    /// Hard bound on walk steps; zero selects `64 * expected + 1_000_000`.
    pub max_steps: u64,
}

impl Default for RhoUnifiedConfig {
    fn default() -> Self {
        Self {
            seed: 1,
            walks: 0,
            dp_bits: None,
            fold: true,
            best_of_two: true,
            max_steps: 0,
        }
    }
}

/// One bounded run's public counters.
#[derive(Clone, Debug)]
pub struct RhoUnifiedReport {
    pub walks: usize,
    pub dp_bits: u32,
    pub steps: u64,
    /// Group operations building the jump table.
    pub precompute_ops: u64,
    /// Group operations seeding the walks.
    pub setup_ops: u64,
    pub distinguished_points: u64,
    pub reseeds: u64,
    pub recovered: Option<u64>,
    pub verified: bool,
    /// Folded by the full automorphism group.
    pub folded: bool,
    /// Shared-inversion best-of-two step enabled.
    pub best_of_two: bool,
    /// Unfolded rho expectation, `sqrt(pi r / 2)`.
    pub expected_steps: f64,
    /// `sqrt(pi r / 2) / sqrt(|Aut|)`.
    pub expected_steps_folded: f64,
    pub seconds: f64,
}

impl RhoUnifiedReport {
    pub fn summary(&self) -> String {
        format!(
            "rho walks={} fold={} best2={} steps={} dp={} recovered={} verified={}",
            self.walks,
            self.folded,
            self.best_of_two,
            self.steps,
            self.distinguished_points,
            self.recovered.map_or_else(|| "-".into(), |d| d.to_string()),
            self.verified,
        )
    }
}

fn add_r(a: u64, b: u64, r: u64) -> u64 {
    let s = a as u128 + b as u128;
    if s >= r as u128 {
        (s - r as u128) as u64
    } else {
        s as u64
    }
}

fn sub_r(a: u64, b: u64, r: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + r - b
    }
}

fn mul_r(a: u64, b: u64, r: u64) -> u64 {
    (a as u128 * b as u128 % r as u128) as u64
}

fn inv_r(a: u64, r: u64) -> Option<u64> {
    let (mut r0, mut r1) = (r as i128, (a % r) as i128);
    let (mut t0, mut t1) = (0i128, 1i128);
    while r1 != 0 {
        let q = r0 / r1;
        (r0, r1) = (r1, r0 - q * r1);
        (t0, t1) = (t1, t0 - q * t1);
    }
    if r0 != 1 {
        return None;
    }
    Some(((t0 % r as i128 + r as i128) % r as i128) as u64)
}

fn partition(x: u64) -> usize {
    let mut z = x.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    z ^= z >> 30;
    (z as usize) & 31
}

fn distinguished(x: u64, dp_bits: u32) -> bool {
    if dp_bits == 0 {
        true
    } else {
        x & ((1u64 << dp_bits) - 1) == 0
    }
}

fn scaled(c: &OrbitCurve, p: FastPoint, a: u64, b: u64, fold: bool) -> (FastPoint, u64, u64) {
    if !fold {
        return (p, a, b);
    }
    let (canonical, eigenvalue) = c.canonical_rep(p);
    (
        canonical,
        mul_r(a, eigenvalue, c.r),
        mul_r(b, eigenvalue, c.r),
    )
}

/// Run one bounded distinguished-point rho solve.
///
/// `q` is the public target; the recovered scalar is checked as
/// `[d]G == q` before it is reported.  The shared jump table uses only
/// `G`-coefficients, so every walk's `b` coefficient is constant and a
/// collision solves for `d`.
pub fn solve_prime_rho(
    c: &OrbitCurve,
    q: FastPoint,
    config: &RhoUnifiedConfig,
) -> RhoUnifiedReport {
    let begin = Instant::now();
    let r = c.r;
    let f = &c.fast.f;
    let expected = (std::f64::consts::PI * r as f64 / 2.0).sqrt();
    let walks = if config.walks == 0 {
        ((expected / 1024.0).round() as usize).clamp(4, 32)
    } else {
        config.walks.max(1)
    };
    let dp_bits = config.dp_bits.unwrap_or_else(|| {
        ((expected / (walks as f64 * 32.0)).max(1.0).log2().floor() as u32).min(24)
    });
    let mut rng = StdRng::seed_from_u64(config.seed ^ 0x726f_5f75_6e69_6669);
    let jumps: Vec<(FastPoint, u64)> = (0..32)
        .map(|_| {
            let u = rng.gen_range(1..r);
            (c.mul_g(u), u)
        })
        .collect();
    let precompute_ops = 32 * scalar_mul_ops(r);
    let seed_ops = 2 * scalar_mul_ops(r) + 1;
    let mut state: Vec<(FastPoint, u64, u64)> = (0..walks)
        .map(|_| {
            let (a, b) = (rng.gen_range(1..r), rng.gen_range(1..r));
            let point = c.fast.add(c.mul_g(a), c.fast.scalar_mul(q, b));
            scaled(c, point, a, b, config.fold)
        })
        .collect();
    let mut previous_x = vec![u64::MAX; walks];
    let mut trail = vec![0u64; walks];
    let mut seen: FxMap<u64, (u64, u64, u64)> = FxMap::default();
    let stall = 32u64 << dp_bits;
    let max_steps = if config.max_steps == 0 {
        (64.0 * expected) as u64 + 1_000_000
    } else {
        config.max_steps
    };
    let mut report = RhoUnifiedReport {
        walks,
        dp_bits,
        steps: 0,
        precompute_ops,
        setup_ops: walks as u64 * seed_ops,
        distinguished_points: 0,
        reseeds: 0,
        recovered: None,
        verified: false,
        folded: config.fold,
        best_of_two: config.best_of_two,
        expected_steps: expected,
        expected_steps_folded: expected / (c.automorphism_order() as f64).sqrt(),
        seconds: 0.0,
    };
    let (mut denominators, mut scratch) = (vec![0u64; walks], vec![0u64; walks]);

    'walk: while report.steps < max_steps {
        for (k, (point, _, _)) in state.iter().enumerate() {
            let (jump, _) = jumps[partition(point.x)];
            denominators[k] = if point.infinity || jump.infinity || point.x == jump.x {
                f.one()
            } else {
                f.sub(jump.x, point.x)
            };
        }
        f.batch_inv(&mut denominators, &mut scratch);

        for k in 0..walks {
            let (point, a, b) = state[k];
            let (jump, u) = jumps[partition(point.x)];
            let (next, next_a, next_b) = if config.best_of_two && !point.infinity && !jump.infinity
            {
                let inverse = denominators[k];
                if point.x == jump.x {
                    let plus = c.fast.add(point, jump);
                    let minus = c.fast.add(point, c.fast.neg(jump));
                    choose_best(c, plus, minus, a, b, u, previous_x[k], dp_bits, config.fold)
                } else {
                    let lambda_plus = f.mul(f.sub(jump.y, point.y), inverse);
                    let x_plus = f.sub(f.sub(f.sqr(lambda_plus), point.x), jump.x);
                    let y_plus = f.sub(f.mul(lambda_plus, f.sub(point.x, x_plus)), point.y);
                    let plus = FastPoint {
                        x: x_plus,
                        y: y_plus,
                        infinity: false,
                    };
                    let lambda_minus = f.mul(f.sub(f.neg(jump.y), point.y), inverse);
                    let x_minus = f.sub(f.sub(f.sqr(lambda_minus), point.x), jump.x);
                    let y_minus = f.sub(f.mul(lambda_minus, f.sub(point.x, x_minus)), point.y);
                    let minus = FastPoint {
                        x: x_minus,
                        y: y_minus,
                        infinity: false,
                    };
                    choose_best(c, plus, minus, a, b, u, previous_x[k], dp_bits, config.fold)
                }
            } else {
                let next = if point.infinity || jump.infinity {
                    c.fast.add(point, jump)
                } else if point.x == jump.x {
                    c.fast.add(point, jump)
                } else {
                    let lambda = f.mul(f.sub(jump.y, point.y), denominators[k]);
                    let x = f.sub(f.sub(f.sqr(lambda), point.x), jump.x);
                    FastPoint {
                        x,
                        y: f.sub(f.mul(lambda, f.sub(point.x, x)), point.y),
                        infinity: false,
                    }
                };
                let (next, na, nb) = scaled(c, next, add_r(a, u, r), b, config.fold);
                (next, na, nb)
            };
            previous_x[k] = point.x;
            state[k] = (next, next_a, next_b);
            report.steps += 1;
            trail[k] += 1;

            if next.infinity || trail[k] > stall {
                reseed(c, q, &mut rng, &mut state[k], config.fold);
                previous_x[k] = u64::MAX;
                trail[k] = 0;
                report.reseeds += 1;
                continue;
            }
            if !distinguished(next.x, dp_bits) {
                continue;
            }
            report.distinguished_points += 1;
            trail[k] = 0;
            if let Some(&(old_a, old_b, old_y)) = seen.get(&next.x) {
                let (num, den) = if next.y == old_y {
                    (sub_r(old_a, next_a, r), sub_r(next_b, old_b, r))
                } else if !config.fold {
                    (r - add_r(next_a, old_a, r), add_r(next_b, old_b, r))
                } else {
                    continue;
                };
                if let Some(inverse) = inv_r(den, r) {
                    let d = mul_r(num, inverse, r);
                    if c.mul_g(d) == q {
                        report.recovered = Some(d);
                        report.verified = true;
                        break 'walk;
                    }
                }
                reseed(c, q, &mut rng, &mut state[k], config.fold);
                previous_x[k] = u64::MAX;
                trail[k] = 0;
                report.reseeds += 1;
            } else {
                seen.insert(next.x, (next_a, next_b, next.y));
            }
        }
    }
    report.seconds = begin.elapsed().as_secs_f64();
    report
}

fn choose_best(
    c: &OrbitCurve,
    plus: FastPoint,
    minus: FastPoint,
    a: u64,
    b: u64,
    u: u64,
    previous_x: u64,
    dp_bits: u32,
    fold: bool,
) -> (FastPoint, u64, u64) {
    let (plus, plus_a, plus_b) = scaled(c, plus, add_r(a, u, c.r), b, fold);
    let (minus, minus_a, minus_b) = scaled(c, minus, sub_r(a, u, c.r), b, fold);
    let plus_dp = distinguished(plus.x, dp_bits);
    let minus_dp = distinguished(minus.x, dp_bits);
    let choose_plus = if plus.x == previous_x {
        false
    } else if minus.x == previous_x {
        true
    } else if plus_dp && !minus_dp {
        true
    } else if minus_dp && !plus_dp {
        false
    } else {
        plus.x <= minus.x
    };
    if choose_plus {
        (plus, plus_a, plus_b)
    } else {
        (minus, minus_a, minus_b)
    }
}

fn reseed(
    c: &OrbitCurve,
    q: FastPoint,
    rng: &mut StdRng,
    state: &mut (FastPoint, u64, u64),
    fold: bool,
) {
    let (a, b) = (rng.gen_range(1..c.r), rng.gen_range(1..c.r));
    let point = c.fast.add(c.mul_g(a), c.fast.scalar_mul(q, b));
    *state = scaled(c, point, a, b, fold);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::ec_index_calculus_curves::CurveKind;
    use crate::cryptanalysis::prime_orbit_index_calculus::{generate_instance, ScaledShape};

    fn instance(
        kind: CurveKind,
        bits: u32,
    ) -> crate::cryptanalysis::prime_orbit_index_calculus::GeneratedInstance {
        generate_instance(ScaledShape::of_kind(kind), bits, Some(37), 5)
            .expect("scaled instance certifies")
    }

    #[test]
    fn folded_best_of_two_recovers_a_j0_target() {
        let inst = instance(CurveKind::J0, 16);
        let report = solve_prime_rho(
            &inst.curve,
            inst.target,
            &RhoUnifiedConfig {
                seed: 9,
                max_steps: 0,
                ..RhoUnifiedConfig::default()
            },
        );
        assert!(report.verified, "{}", report.summary());
        assert_eq!(report.recovered, Some(inst.known_log));
        assert!(report.steps > 0);
    }

    #[test]
    fn generic_control_uses_the_same_walk() {
        let inst = instance(CurveKind::Generic, 14);
        let report = solve_prime_rho(
            &inst.curve,
            inst.target,
            &RhoUnifiedConfig {
                seed: 13,
                fold: false,
                best_of_two: true,
                ..RhoUnifiedConfig::default()
            },
        );
        assert!(report.verified, "{}", report.summary());
        assert_eq!(report.recovered, Some(inst.known_log));
    }

    #[test]
    fn plain_single_step_control_recovers() {
        let inst = instance(CurveKind::Generic, 14);
        let report = solve_prime_rho(
            &inst.curve,
            inst.target,
            &RhoUnifiedConfig {
                seed: 17,
                fold: false,
                best_of_two: false,
                ..RhoUnifiedConfig::default()
            },
        );
        assert!(report.verified, "{}", report.summary());
        assert_eq!(report.recovered, Some(inst.known_log));
    }

    #[test]
    fn folded_single_step_control_recovers() {
        let inst = instance(CurveKind::J0, 14);
        let report = solve_prime_rho(
            &inst.curve,
            inst.target,
            &RhoUnifiedConfig {
                seed: 19,
                fold: true,
                best_of_two: false,
                ..RhoUnifiedConfig::default()
            },
        );
        assert!(report.verified, "{}", report.summary());
        assert_eq!(report.recovered, Some(inst.known_log));
    }
}
