//! ZS-2: does the scale-group product of Zhang's (9.3) concentrate?
//!
//! The sphere-sum schedule of the preprint (16 Dec 2026) pays `n^{d/2}` per
//! frequency tuple, (10.2):
//!
//! ```text
//! 2^{O(sqrt n + d log log(n+4))} (1 + X_n)^d n^{O(1)}  <=  D* n^{d/2}
//! ```
//!
//! and `(1 + X_n)^d = n^{(d/2)(1+o(1))}` only because `X_n = sqrt(n log2 n)`.
//! That factor is the scale-group count of (9.3),
//! `N_G = prod_i (1 + 2 J_i)` with `J_i = ceil(log2(2 A_0 L_i))`: Section 9.2
//! smooths each of the `d` interval restrictions by a telescope of Gaussian
//! cutoffs at scales `sigma_j = L_i / 2^j`, splits each scale at the two
//! endpoints, and multiplies the `d` telescopes out.
//!
//! The constant map in `zhang_constant` showed this is the only exponent that
//! moves the time constant: `e_outer = 10` is slack, and the `nu` axis - this
//! product - is the one single lever that reaches `c = sqrt6`.
//!
//! This module rebuilds the construction on a toy lattice and measures how many
//! of the `N_G` groups the error budget actually needs. It computes no curve
//! quantity and runs no ECDLP: it is a numeric study of a published cost model.
//! Protocol:
//! `ecdlp-ideas/zhang-l-half-sphere-sums-20261216/zs2-scale-groups/PROTOCOL.md`.

use std::f64::consts::PI;

/// A complex number, kept local so the module has no dependency of its own.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct C64 {
    /// Real part.
    pub re: f64,
    /// Imaginary part.
    pub im: f64,
}

impl C64 {
    /// Additive identity.
    pub const ZERO: Self = Self { re: 0.0, im: 0.0 };

    /// `exp(2 pi i t)`.
    #[must_use]
    pub fn cis_turns(t: f64) -> Self {
        let frac = t - t.floor();
        let (s, c) = (2.0 * PI * frac).sin_cos();
        Self { re: c, im: s }
    }

    /// Scales by a real factor.
    #[must_use]
    pub fn scale(self, f: f64) -> Self {
        Self { re: self.re * f, im: self.im * f }
    }

    /// Adds another value.
    #[must_use]
    pub fn plus(self, o: Self) -> Self {
        Self { re: self.re + o.re, im: self.im + o.im }
    }

    /// Subtracts another value.
    #[must_use]
    pub fn minus(self, o: Self) -> Self {
        Self { re: self.re - o.re, im: self.im - o.im }
    }

    /// Absolute value.
    #[must_use]
    pub fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }
}

/// `splitmix64`, so every instance is reproducible from `seeds.json`.
#[derive(Clone, Debug)]
pub struct SplitMix64(u64);

impl SplitMix64 {
    /// Starts a stream from a seed and a role index.
    #[must_use]
    pub fn new(seed: u64, index: u64) -> Self {
        Self(seed ^ index.wrapping_mul(0x9E37_79B9_7F4A_7C15))
    }

    /// Next raw word.
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Next value in `[0, 1)`.
    pub fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / 9_007_199_254_740_992.0)
    }
}

/// `Phi(x) = int_{-inf}^{x} exp(-pi v^2) dv`, the preprint's Section 9.2 kernel.
///
/// Computed from `erf` through the all-positive Kummer series, so there is no
/// cancellation; beyond `|x| = 4.5` the tail is below `1e-27` and is clamped.
#[must_use]
pub fn phi(x: f64) -> f64 {
    0.5 * (1.0 + erf_sqrt_pi(x))
}

/// `erf(x sqrt(pi))`, the only special function this module needs.
#[must_use]
fn erf_sqrt_pi(x: f64) -> f64 {
    if x >= 4.5 {
        return 1.0;
    }
    if x <= -4.5 {
        return -1.0;
    }
    let y = x * PI.sqrt();
    // erf(y) = (2/sqrt(pi)) e^{-y^2} sum_{n>=0} 2^n y^{2n+1} / (1*3*...*(2n+1))
    let y2 = y * y;
    let mut term = y; // n = 0
    let mut sum = y;
    for n in 1..200 {
        term *= 2.0 * y2 / (2.0 * f64::from(n) + 1.0);
        sum += term;
        if term.abs() < 1e-18 * sum.abs() {
            break;
        }
    }
    (2.0 / PI.sqrt()) * (-y2).exp() * sum
}

/// `F = Phi - 1/2`, the preprint's `F`.
#[must_use]
pub fn f_kernel(x: f64) -> f64 {
    phi(x) - 0.5
}

/// One interval restriction `[a, a + len)` of Section 9.2.
#[derive(Clone, Copy, Debug)]
pub struct Interval {
    /// Left endpoint, an integer in this study.
    pub a: f64,
    /// Length `L`, a power of two in this study.
    pub len: f64,
}

impl Interval {
    /// The preprint's `beta = a - 1/2`, which puts both endpoints at
    /// half-integers so no lattice point sits on a cutoff.
    #[must_use]
    pub fn beta(&self) -> f64 {
        self.a - 0.5
    }

    /// `E_sigma(u) = Phi((u - beta)/sigma) - Phi((u - beta - L)/sigma)`.
    #[must_use]
    pub fn e_sigma(&self, u: f64, sigma: f64) -> f64 {
        phi((u - self.beta()) / sigma) - phi((u - self.beta() - self.len) / sigma)
    }

    /// The sharp indicator the smoothing approximates.
    #[must_use]
    pub fn indicator(&self, u: f64) -> f64 {
        if u >= self.a && u < self.a + self.len { 1.0 } else { 0.0 }
    }

    /// `J = ceil(log2(2 A_0 L))`, the preprint's scale count for this interval.
    #[must_use]
    pub fn j_scales(&self, a0: f64) -> usize {
        let v = (2.0 * a0 * self.len).log2().ceil();
        if v < 1.0 { 1 } else { v as usize }
    }
}

/// How one interval's restriction is decomposed into terms.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Decomposition {
    /// Section 9.2 as written: `E_{sigma_0} + sum_j (E_{sigma_j} - E_{2 sigma_j})`,
    /// each scale split at its two endpoints, so `1 + 2J` terms.
    Telescope,
    /// Positive control: the same supports with every term renormalised to the
    /// same absolute mass over the lattice, so no term is small by construction.
    /// A decomposition whose pieces carry equal mass cannot concentrate, so the
    /// pipeline must report the full product here.
    EqualMass,
}

/// The `1 + 2J` term values of one interval on the lattice points of the box.
///
/// `values[t][k]` is term `t` at `u = k as i64 - n`, and `sum_t values[t][k]`
/// is the finest smoothed indicator `E_{sigma_J}(u)`.
#[derive(Clone, Debug)]
pub struct TermTable {
    /// Scale count `J` of (9.3).
    pub j: usize,
    /// Term values, `1 + 2J` rows of `2n + 1` lattice points.
    pub values: Vec<Vec<f64>>,
}

impl TermTable {
    /// Builds the table for one interval over `|u| <= n`.
    #[must_use]
    pub fn build(iv: &Interval, a0: f64, n: i64, how: Decomposition) -> Self {
        let j = iv.j_scales(a0);
        let m = (2 * n + 1) as usize;
        let k = 1 + 2 * j;
        let mut values = vec![vec![0.0; m]; k];
        let sigma = |jj: usize| iv.len / f64::from(1u32 << jj as u32);
        for (idx, slot) in (0..m).enumerate() {
            let u = (slot as i64 - n) as f64;
            // term 0: the coarsest smoothed indicator.
            values[0][idx] = iv.e_sigma(u, sigma(0));
            for jj in 1..=j {
                let (fine, coarse) = (sigma(jj), sigma(jj - 1));
                // left endpoint piece, then right endpoint piece, of
                // E_{sigma_j} - E_{2 sigma_j}.
                let left = f_kernel((u - iv.beta()) / fine) - f_kernel((u - iv.beta()) / coarse);
                let right = -(f_kernel((u - iv.beta() - iv.len) / fine)
                    - f_kernel((u - iv.beta() - iv.len) / coarse));
                values[2 * jj - 1][idx] = left;
                values[2 * jj][idx] = right;
            }
        }
        if how == Decomposition::EqualMass {
            // Keep each term's shape and support, equalise the masses.
            let masses: Vec<f64> =
                values.iter().map(|row| row.iter().map(|v| v.abs()).sum::<f64>()).collect();
            let target = masses.iter().copied().fold(0.0_f64, f64::max);
            for (row, mass) in values.iter_mut().zip(masses) {
                if mass > 0.0 {
                    let f = target / mass;
                    for v in row.iter_mut() {
                        *v *= f;
                    }
                }
            }
        }
        Self { j, values }
    }

    /// The scale index `j` of term `t`: 0 for the coarse term, else the scale
    /// of the endpoint piece.
    #[must_use]
    pub fn scale_of(t: usize) -> usize {
        t.div_ceil(2)
    }

    /// Number of terms, `1 + 2J` as in (9.3).
    #[must_use]
    pub fn len(&self) -> usize {
        self.values.len()
    }

    /// Whether the table has no terms (it never does; present for lints).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.values.is_empty()
    }
}

/// One toy instance: a Gaussian-weighted quadratic-phase lattice sum with `d`
/// interval restrictions, in the shape of Section 9.
#[derive(Clone, Debug)]
pub struct Instance {
    /// Number of interval restrictions, equal to the lattice rank here.
    pub d: usize,
    /// Box half-width: the sum runs over `|z_i| <= n`.
    pub n: i64,
    /// Gaussian radius `R` in `exp(-pi |z|^2 / R^2)`.
    pub r: f64,
    /// The `d` interval restrictions.
    pub intervals: Vec<Interval>,
    /// Upper-triangular quadratic phase coefficients, `q[i][k]` for `i <= k`.
    pub quad: Vec<Vec<f64>>,
    /// Linear phase coefficients.
    pub lin: Vec<f64>,
}

impl Instance {
    /// Draws an instance from the frozen streams of `seeds.json`.
    #[must_use]
    pub fn sampled(
        d: usize,
        n: i64,
        r: f64,
        len: f64,
        seeds: (u64, u64, u64),
        index: u64,
    ) -> Self {
        let (s_quad, s_lin, s_iv) = seeds;
        let mut rq = SplitMix64::new(s_quad, index);
        let mut rl = SplitMix64::new(s_lin, index);
        let mut ri = SplitMix64::new(s_iv, index);
        let quad = (0..d).map(|i| (0..d).map(|k| if k >= i { rq.next_f64() } else { 0.0 }).collect())
            .collect();
        let lin = (0..d).map(|_| rl.next_f64()).collect();
        // Interval offsets stay well inside the Gaussian's effective support.
        let span = (r * 0.75 - len).max(1.0);
        let intervals = (0..d)
            .map(|_| Interval { a: ((ri.next_f64() - 0.5) * span).round(), len })
            .collect();
        Self { d, n, r, intervals, quad, lin }
    }

    /// Lattice points per coordinate.
    #[must_use]
    pub fn m(&self) -> usize {
        (2 * self.n + 1) as usize
    }

    /// `exp(-pi |z|^2 / R^2) e(Q(z))` at a lattice point.
    #[must_use]
    pub fn weight_phase(&self, z: &[i64]) -> C64 {
        let mut norm2 = 0.0;
        let mut q = 0.0;
        for (i, &zi) in z.iter().enumerate() {
            let zi = zi as f64;
            norm2 += zi * zi;
            q += self.lin[i] * zi;
            for (k, &qik) in self.quad[i].iter().enumerate().skip(i) {
                q += qik * zi * (z[k] as f64);
            }
        }
        let g = (-PI * norm2 / (self.r * self.r)).exp();
        C64::cis_turns(q).scale(g)
    }

    /// The sharply restricted sum the smoothing approximates.
    #[must_use]
    pub fn sharp_sum(&self) -> C64 {
        self.sharp_sum_ordered(false)
    }

    /// The round-off noise of these sums, measured rather than assumed: the
    /// same sum accumulated in the opposite order. Double precision is the
    /// floor P1 is tested against where it is above the preprint's own bound.
    #[must_use]
    pub fn summation_noise(&self) -> f64 {
        self.sharp_sum_ordered(false).minus(self.sharp_sum_ordered(true)).abs()
    }

    /// The sharp sum accumulated forwards or backwards over the box.
    #[must_use]
    pub fn sharp_sum_ordered(&self, reverse: bool) -> C64 {
        let m = self.m();
        let mut z = vec![0i64; self.d];
        let mut acc = C64::ZERO;
        let total = m.pow(self.d as u32);
        for step in 0..total {
            let idx = if reverse { total - 1 - step } else { step };
            let mut r = idx;
            let mut keep = true;
            for i in 0..self.d {
                z[i] = (r % m) as i64 - self.n;
                r /= m;
                if self.intervals[i].indicator(z[i] as f64) == 0.0 {
                    keep = false;
                    break;
                }
            }
            if keep {
                acc = acc.plus(self.weight_phase(&z));
            }
        }
        acc
    }

    /// Total absolute mass `sum_z |W(z)|`, the scale the error bound of P1 uses.
    #[must_use]
    pub fn absolute_mass(&self) -> f64 {
        let m = self.m();
        let mut z = vec![0i64; self.d];
        let mut acc = 0.0;
        for idx in 0..m.pow(self.d as u32) {
            let mut r = idx;
            for i in 0..self.d {
                z[i] = (r % m) as i64 - self.n;
                r /= m;
            }
            acc += self.weight_phase(&z).abs();
        }
        acc
    }
}

/// Every group's contribution, indexed by the mixed-radix group number.
#[derive(Clone, Debug)]
pub struct GroupSums {
    /// Scale count per coordinate.
    pub j: usize,
    /// Terms per coordinate, `1 + 2J`.
    pub k: usize,
    /// Coordinates.
    pub d: usize,
    /// `C_g` for every group, `k^d` of them.
    pub values: Vec<C64>,
}

impl GroupSums {
    /// `sum_g C_g`, which equals the fully smoothed sum.
    #[must_use]
    pub fn total(&self) -> C64 {
        self.values.iter().fold(C64::ZERO, |a, &c| a.plus(c))
    }

    /// The scale multi-index sum `sum_i j(t_i)` of a group.
    #[must_use]
    pub fn shell_of(&self, mut g: usize) -> usize {
        let mut s = 0;
        for _ in 0..self.d {
            s += TermTable::scale_of(g % self.k);
            g /= self.k;
        }
        s
    }
}

/// ZS-2b (amendment A3): `d` interval restrictions on linear forms over `s`
/// variables, the regime of Theorem 9.1 where `d > s` and the conditions are
/// correlated. The term tables are no longer separable in the summation
/// variables, so the groups are accumulated directly.
#[derive(Clone, Debug)]
pub struct FormInstance {
    /// Interval restrictions.
    pub d: usize,
    /// Ambient rank.
    pub s: usize,
    /// Box half-width per ambient coordinate.
    pub n: i64,
    /// Gaussian radius.
    pub r: f64,
    /// `d` rows of `s` integer coefficients: `p_i(z) = sum_k a_ik z_k`.
    pub forms: Vec<Vec<i64>>,
    /// The `d` interval restrictions, on the values of those forms.
    pub intervals: Vec<Interval>,
    /// Upper-triangular quadratic phase over the ambient variables.
    pub quad: Vec<Vec<f64>>,
    /// Linear phase over the ambient variables.
    pub lin: Vec<f64>,
}

impl FormInstance {
    /// Draws an instance from the frozen streams, including `form_coefficients`.
    #[must_use]
    pub fn sampled(
        d: usize,
        s: usize,
        n: i64,
        r: f64,
        len: f64,
        seeds: (u64, u64, u64, u64),
        index: u64,
    ) -> Self {
        let (s_quad, s_lin, s_iv, s_form) = seeds;
        let mut rq = SplitMix64::new(s_quad, index);
        let mut rl = SplitMix64::new(s_lin, index);
        let mut ri = SplitMix64::new(s_iv, index);
        let mut rf = SplitMix64::new(s_form, index);
        let quad = (0..s)
            .map(|i| (0..s).map(|k| if k >= i { rq.next_f64() } else { 0.0 }).collect())
            .collect();
        let lin = (0..s).map(|_| rl.next_f64()).collect();
        let mut forms: Vec<Vec<i64>> = Vec::with_capacity(d);
        while forms.len() < d {
            let row: Vec<i64> =
                (0..s).map(|_| (rf.next_u64() % 5) as i64 - 2).collect();
            if row.iter().any(|&a| a != 0) {
                forms.push(row);
            }
        }
        // Amendment A4: plant a witness so the restricted set is never empty.
        // With d > s and independent offsets the d conditions on s variables are
        // usually jointly unsatisfiable, and an empty sum measures nothing.
        let witness: Vec<i64> =
            (0..s).map(|_| ((ri.next_f64() - 0.5) * r).round() as i64).collect();
        let intervals = (0..d)
            .map(|i| {
                let v: i64 = forms[i].iter().zip(&witness).map(|(a, z)| a * z).sum();
                let off = (ri.next_f64() * len).floor();
                Interval { a: v as f64 - off, len }
            })
            .collect();
        Self { d, s, n, r, forms, intervals, quad, lin }
    }

    /// Lattice points per ambient coordinate.
    #[must_use]
    pub fn m(&self) -> usize {
        (2 * self.n + 1) as usize
    }

    /// The largest `|p_i(z)|` on the box, so the term tables cover every value.
    #[must_use]
    pub fn form_range(&self, i: usize) -> i64 {
        self.forms[i].iter().map(|a| a.abs()).sum::<i64>() * self.n
    }

    /// `p_i(z)`.
    #[must_use]
    pub fn form_value(&self, i: usize, z: &[i64]) -> i64 {
        self.forms[i].iter().zip(z).map(|(a, zi)| a * zi).sum()
    }

    /// `exp(-pi |z|^2 / R^2) e(Q(z))`.
    #[must_use]
    pub fn weight_phase(&self, z: &[i64]) -> C64 {
        let mut norm2 = 0.0;
        let mut q = 0.0;
        for (i, &zi) in z.iter().enumerate() {
            let zi = zi as f64;
            norm2 += zi * zi;
            q += self.lin[i] * zi;
            for (k, &qik) in self.quad[i].iter().enumerate().skip(i) {
                q += qik * zi * (z[k] as f64);
            }
        }
        C64::cis_turns(q).scale((-PI * norm2 / (self.r * self.r)).exp())
    }

    /// Walks the box, calling `f` with each lattice point in order.
    fn for_each_point(&self, reverse: bool, mut f: impl FnMut(&[i64])) {
        let m = self.m();
        let total = m.pow(self.s as u32);
        let mut z = vec![0i64; self.s];
        for step in 0..total {
            let idx = if reverse { total - 1 - step } else { step };
            let mut r = idx;
            for zi in z.iter_mut() {
                *zi = (r % m) as i64 - self.n;
                r /= m;
            }
            f(&z);
        }
    }

    /// The sharply restricted sum.
    #[must_use]
    pub fn sharp_sum_ordered(&self, reverse: bool) -> C64 {
        let mut acc = C64::ZERO;
        self.for_each_point(reverse, |z| {
            for i in 0..self.d {
                if self.intervals[i].indicator(self.form_value(i, z) as f64) == 0.0 {
                    return;
                }
            }
            acc = acc.plus(self.weight_phase(z));
        });
        acc
    }

    /// The round-off noise of these sums, measured by reversing the order.
    #[must_use]
    pub fn summation_noise(&self) -> f64 {
        self.sharp_sum_ordered(false).minus(self.sharp_sum_ordered(true)).abs()
    }

    /// Total absolute mass.
    #[must_use]
    pub fn absolute_mass(&self) -> f64 {
        let mut acc = 0.0;
        self.for_each_point(false, |z| acc += self.weight_phase(z).abs());
        acc
    }

    /// The fully smoothed sum, the cross-check on the group contributions.
    #[must_use]
    pub fn smoothed_sum(&self, a0: f64) -> C64 {
        let mut acc = C64::ZERO;
        self.for_each_point(false, |z| {
            let mut f = 1.0;
            for i in 0..self.d {
                let iv = &self.intervals[i];
                let j = iv.j_scales(a0);
                f *= iv.e_sigma(
                    self.form_value(i, z) as f64,
                    iv.len / f64::from(1u32 << j as u32),
                );
            }
            if f != 0.0 {
                acc = acc.plus(self.weight_phase(z).scale(f));
            }
        });
        acc
    }
}

/// Every group's contribution for a correlated instance: `k^d` accumulations
/// per lattice point, built up one coordinate at a time inside the point.
#[must_use]
pub fn group_sums_forms(inst: &FormInstance, tables: &[TermTable]) -> GroupSums {
    let k = tables[0].len();
    let d = inst.d;
    let mut values = vec![C64::ZERO; k.pow(d as u32)];
    // Running products of term values; `prod[level]` has k^level entries.
    let mut prod: Vec<f64> = vec![1.0];
    let mut next: Vec<f64> = Vec::new();
    inst.for_each_point(false, |z| {
        let w = inst.weight_phase(z);
        if w.abs() < 1e-300 {
            return;
        }
        prod.clear();
        prod.push(1.0);
        for (i, table) in tables.iter().enumerate().take(d) {
            let slot = (inst.form_value(i, z) + inst.form_range(i)) as usize;
            next.clear();
            next.reserve(prod.len() * k);
            for &p in prod.iter() {
                for t in 0..k {
                    next.push(p * table.values[t][slot]);
                }
            }
            std::mem::swap(&mut prod, &mut next);
        }
        for (g, &p) in prod.iter().enumerate() {
            if p != 0.0 {
                values[g] = values[g].plus(w.scale(p));
            }
        }
    });
    GroupSums { j: tables[0].j, k, d, values }
}

/// Contracts the lattice sum against every group, folding one coordinate at a
/// time so the cost is `O(m^d (d^2 + k))` instead of `O(m^d k^d)`.
#[must_use]
pub fn group_sums(inst: &Instance, tables: &[TermTable]) -> GroupSums {
    let d = inst.d;
    let m = inst.m();
    let k = tables[0].len();
    assert!(tables.iter().all(|t| t.len() == k), "ZS-2 uses one J for every coordinate");

    // Stage 0 streams the weight and phase, so `W` is never materialised.
    let mut rest = m.pow((d - 1) as u32);
    let mut cur = vec![C64::ZERO; k * rest];
    let mut z = vec![0i64; d];
    for r_idx in 0..rest {
        let mut r = r_idx;
        for i in 1..d {
            z[i] = (r % m) as i64 - inst.n;
            r /= m;
        }
        for slot in 0..m {
            z[0] = slot as i64 - inst.n;
            let w = inst.weight_phase(&z);
            if w.abs() < 1e-300 {
                continue;
            }
            for t in 0..k {
                let c = tables[0].values[t][slot];
                if c != 0.0 {
                    let i = t * rest + r_idx;
                    cur[i] = cur[i].plus(w.scale(c));
                }
            }
        }
    }

    // Fold the remaining coordinates: `rest = slot + m * rest_next`.
    let mut groups = k;
    for coord in 1..d {
        let next_rest = rest / m;
        let mut next = vec![C64::ZERO; groups * k * next_rest];
        for g in 0..groups {
            for slot in 0..m {
                for r2 in 0..next_rest {
                    let v = cur[g * rest + slot + m * r2];
                    if v.re == 0.0 && v.im == 0.0 {
                        continue;
                    }
                    for t in 0..k {
                        let c = tables[coord].values[t][slot];
                        if c != 0.0 {
                            let i = (g * k + t) * next_rest + r2;
                            next[i] = next[i].plus(v.scale(c));
                        }
                    }
                }
            }
        }
        cur = next;
        groups *= k;
        rest = next_rest;
    }
    debug_assert_eq!(rest, 1);
    GroupSums { j: tables[0].j, k, d, values: cur }
}

/// The fully smoothed sum, computed directly as a cross-check on `group_sums`.
#[must_use]
pub fn smoothed_sum(inst: &Instance, a0: f64) -> C64 {
    let m = inst.m();
    let mut z = vec![0i64; inst.d];
    let mut acc = C64::ZERO;
    for idx in 0..m.pow(inst.d as u32) {
        let mut r = idx;
        for i in 0..inst.d {
            z[i] = (r % m) as i64 - inst.n;
            r /= m;
        }
        let mut f = 1.0;
        for i in 0..inst.d {
            let iv = &inst.intervals[i];
            let j = iv.j_scales(a0);
            f *= iv.e_sigma(z[i] as f64, iv.len / f64::from(1u32 << j as u32));
        }
        if f != 0.0 {
            acc = acc.plus(inst.weight_phase(&z).scale(f));
        }
    }
    acc
}

/// What the concentration measurement reports for one cell.
#[derive(Clone, Debug)]
pub struct Concentration {
    /// Groups in all, `(1 + 2J)^d`.
    pub total_groups: usize,
    /// Least `k` whose largest-magnitude groups meet the relative error.
    pub needed_oracle: usize,
    /// Least simplex radius `A` with `{sum_i j_i <= A}` meeting it.
    pub simplex_a: usize,
    /// Groups in that simplex.
    pub simplex_groups: usize,
    /// Fitted decay `kappa` of `log2 max|C_g|` against the shell index.
    pub kappa: f64,
    /// Coefficient of determination of that fit.
    pub kappa_r2: f64,
    /// `|sum_g C_g|`.
    pub total_abs: f64,
}

/// Measures P2, P3 and P4 of the protocol on one cell.
#[must_use]
pub fn analyse(gs: &GroupSums, eps: f64) -> Concentration {
    let total = gs.total();
    let total_abs = total.abs();
    let mut order: Vec<usize> = (0..gs.values.len()).collect();
    order.sort_unstable_by(|&a, &b| {
        gs.values[b].abs().partial_cmp(&gs.values[a].abs()).unwrap_or(std::cmp::Ordering::Equal)
    });
    let mut acc = C64::ZERO;
    let mut needed_oracle = gs.values.len();
    for (rank, &g) in order.iter().enumerate() {
        acc = acc.plus(gs.values[g]);
        if acc.minus(total).abs() <= eps * total_abs {
            needed_oracle = rank + 1;
            break;
        }
    }

    // Shell profile and the simplex rule.
    let max_shell = gs.d * gs.j;
    let mut shell_max = vec![0.0_f64; max_shell + 1];
    let mut shell_sum = vec![C64::ZERO; max_shell + 1];
    let mut shell_count = vec![0usize; max_shell + 1];
    for (g, &c) in gs.values.iter().enumerate() {
        let s = gs.shell_of(g);
        shell_max[s] = shell_max[s].max(c.abs());
        shell_sum[s] = shell_sum[s].plus(c);
        shell_count[s] += 1;
    }
    let mut simplex_a = max_shell;
    let mut simplex_groups = gs.values.len();
    let mut acc = C64::ZERO;
    let mut count = 0usize;
    for a in 0..=max_shell {
        acc = acc.plus(shell_sum[a]);
        count += shell_count[a];
        if acc.minus(total).abs() <= eps * total_abs {
            simplex_a = a;
            simplex_groups = count;
            break;
        }
    }

    // P3: slope of log2 max|C_g| against the shell index, over the shells above
    // the double-precision floor.
    let floor = total_abs * 1e-14;
    let pts: Vec<(f64, f64)> = (0..=max_shell)
        .filter(|&s| shell_max[s] > floor)
        .map(|s| (s as f64, shell_max[s].log2()))
        .collect();
    let (kappa, kappa_r2) = if pts.len() >= 3 {
        let (slope, r2) = least_squares(&pts);
        (-slope, r2)
    } else {
        (f64::NAN, f64::NAN)
    };

    Concentration {
        total_groups: gs.values.len(),
        needed_oracle,
        simplex_a,
        simplex_groups,
        kappa,
        kappa_r2,
        total_abs,
    }
}

/// Ordinary least squares, returning the slope and `R^2`.
#[must_use]
pub fn least_squares(pts: &[(f64, f64)]) -> (f64, f64) {
    let n = pts.len() as f64;
    let mx = pts.iter().map(|p| p.0).sum::<f64>() / n;
    let my = pts.iter().map(|p| p.1).sum::<f64>() / n;
    let sxy: f64 = pts.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum();
    let sxx: f64 = pts.iter().map(|p| (p.0 - mx).powi(2)).sum();
    let syy: f64 = pts.iter().map(|p| (p.1 - my).powi(2)).sum();
    let slope = if sxx > 0.0 { sxy / sxx } else { f64::NAN };
    let r2 = if sxx > 0.0 && syy > 0.0 { (sxy * sxy) / (sxx * syy) } else { f64::NAN };
    (slope, r2)
}

/// Number of groups in the simplex `{sum_i j_i <= a}` with `1 + 2J` terms per
/// coordinate, counting the two endpoint pieces of each scale.
#[must_use]
pub fn simplex_group_count(d: usize, j: usize, a: usize) -> usize {
    // dp over coordinates: ways[s] = groups whose scale sum is s.
    let mut ways = vec![0usize; d * j + 1];
    ways[0] = 1;
    for _ in 0..d {
        let mut next = vec![0usize; d * j + 1];
        for (s, &w) in ways.iter().enumerate() {
            if w == 0 {
                continue;
            }
            next[s] += w; // the coarse term, scale 0
            for jj in 1..=j {
                if s + jj < next.len() {
                    next[s + jj] += 2 * w; // two endpoint pieces
                }
            }
        }
        ways = next;
    }
    ways.iter().take(a + 1).sum()
}

/// The P1 criterion: the preprint's own bound, or the measured round-off noise
/// where that is larger. At `A_0 = 4` the preprint's bound is `1e-22` times the
/// mass, below what double precision can show, so the comparison wouldmeasure only
/// arithmetic; `A_0 = 3` puts it at `1e-12` times the mass, above the floor.
#[must_use]
pub fn p1_tolerance(d: usize, a0: f64, absolute_mass: f64, noise: f64) -> f64 {
    smoothing_error_bound(d, a0, absolute_mass).max(8.0 * noise)
}

/// The P1 bound: the preprint's own smoothing error at half-integer endpoints.
#[must_use]
pub fn smoothing_error_bound(d: usize, a0: f64, absolute_mass: f64) -> f64 {
    // Each coordinate's finest scale satisfies sigma_J <= 1/(2 A_0), and every
    // lattice point is at least 1/2 from a cutoff, so the per-coordinate error
    // at an integer is at most 2 exp(-pi A_0^2); the d of them add.
    2.0 * (d as f64) * (-PI * a0 * a0).exp() * absolute_mass
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The study's `A_0`; see amendment A2 of the protocol.
    const A0_TEST: f64 = 3.0;

    fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
        let h = (b - a) / (n as f64);
        let mut s = f(a) + f(b);
        for i in 1..n {
            let x = a + h * (i as f64);
            s += f(x) * if i % 2 == 0 { 2.0 } else { 4.0 };
        }
        s * h / 3.0
    }

    #[test]
    fn phi_matches_numerical_integration() {
        for &x in &[-2.5, -1.0, -0.25, 0.0, 0.3, 1.0, 2.0, 3.0] {
            let want = simpson(|v| (-PI * v * v).exp(), -6.0, x, 240_000);
            assert!((phi(x) - want).abs() < 1e-12, "Phi({x}) = {} vs {want}", phi(x));
        }
        assert!((phi(0.0) - 0.5).abs() < 1e-15);
        assert!((phi(1.0) + phi(-1.0) - 1.0).abs() < 1e-15);
    }

    #[test]
    fn the_telescope_sums_to_the_finest_smoothed_indicator() {
        let iv = Interval { a: -3.0, len: 8.0 };
        let n = 24;
        let tab = TermTable::build(&iv, A0_TEST, n, Decomposition::Telescope);
        let sigma_j = iv.len / f64::from(1u32 << tab.j as u32);
        for slot in 0..(2 * n + 1) as usize {
            let u = (slot as i64 - n) as f64;
            let sum: f64 = tab.values.iter().map(|row| row[slot]).sum();
            assert!(
                (sum - iv.e_sigma(u, sigma_j)).abs() < 1e-12,
                "u = {u}: telescope {sum} vs E_sigma_J {}",
                iv.e_sigma(u, sigma_j)
            );
        }
    }

    #[test]
    fn term_count_is_the_one_plus_two_j_of_9_3() {
        for &len in &[1.0, 2.0, 4.0, 8.0, 16.0] {
            let iv = Interval { a: 0.0, len };
            let j = iv.j_scales(A0_TEST);
            let tab = TermTable::build(&iv, A0_TEST, 8, Decomposition::Telescope);
            assert_eq!(tab.len(), 1 + 2 * j);
            assert_eq!(j, (2.0f64 * A0_TEST * len).log2().ceil() as usize);
            // A_0 = 3 and A_0 = 4 give the same J on this study's grid.
            assert_eq!(j, Interval { a: 0.0, len }.j_scales(4.0));
        }
        // (9.3) is the product over the d coordinates.
        assert_eq!(simplex_group_count(2, 3, 6), 49);
        assert_eq!(simplex_group_count(3, 2, 6), 125);
    }

    #[test]
    fn scale_index_maps_terms_to_their_scale() {
        assert_eq!(TermTable::scale_of(0), 0);
        assert_eq!(TermTable::scale_of(1), 1);
        assert_eq!(TermTable::scale_of(2), 1);
        assert_eq!(TermTable::scale_of(3), 2);
        assert_eq!(TermTable::scale_of(4), 2);
    }

    #[test]
    fn simplex_counts_match_enumeration() {
        let (d, j) = (3usize, 3usize);
        let k = 1 + 2 * j;
        for a in 0..=(d * j) {
            let mut brute = 0usize;
            for g in 0..k.pow(d as u32) {
                let mut s = 0;
                let mut gg = g;
                for _ in 0..d {
                    s += TermTable::scale_of(gg % k);
                    gg /= k;
                }
                if s <= a {
                    brute += 1;
                }
            }
            assert_eq!(simplex_group_count(d, j, a), brute, "a = {a}");
        }
    }

    #[test]
    fn groups_sum_to_the_smoothed_sum_and_p1_holds() {
        let inst = Instance::sampled(2, 28, 7.0, 4.0, (1, 2, 3), 0);
        let tables: Vec<TermTable> = inst
            .intervals
            .iter()
            .map(|iv| TermTable::build(iv, A0_TEST, inst.n, Decomposition::Telescope))
            .collect();
        let gs = group_sums(&inst, &tables);
        let direct = smoothed_sum(&inst, A0_TEST);
        assert!(
            gs.total().minus(direct).abs() <= 1e-10 * direct.abs().max(1e-12),
            "group total {:?} vs direct {:?}",
            gs.total(),
            direct
        );
        let sharp = inst.sharp_sum();
        let tol = p1_tolerance(inst.d, A0_TEST, inst.absolute_mass(), inst.summation_noise());
        assert!(
            direct.minus(sharp).abs() <= tol,
            "P1: |smooth - sharp| = {} exceeds {tol}",
            direct.minus(sharp).abs()
        );
    }

    #[test]
    fn the_equal_mass_control_does_not_concentrate_but_the_telescope_does() {
        let inst = Instance::sampled(2, 28, 7.0, 4.0, (11, 12, 13), 1);
        let build = |how| -> Vec<TermTable> {
            inst.intervals.iter().map(|iv| TermTable::build(iv, A0_TEST, inst.n, how)).collect()
        };
        let tele = analyse(&group_sums(&inst, &build(Decomposition::Telescope)), 2f64.powi(-10));
        let ctrl = analyse(&group_sums(&inst, &build(Decomposition::EqualMass)), 2f64.powi(-10));
        assert!(
            tele.needed_oracle < ctrl.needed_oracle,
            "telescope needs {} groups, control {}",
            tele.needed_oracle,
            ctrl.needed_oracle
        );
        assert!(tele.kappa > ctrl.kappa, "kappa: telescope {} control {}", tele.kappa, ctrl.kappa);
    }

    #[test]
    fn correlated_forms_groups_sum_to_the_smoothed_sum_and_p1_holds() {
        let inst = FormInstance::sampled(3, 2, 20, 5.0, 4.0, (1, 2, 3, 4), 0);
        assert_eq!(inst.forms.len(), 3);
        assert!(inst.forms.iter().all(|row| row.iter().any(|&a| a != 0)));
        let tables: Vec<TermTable> = inst
            .intervals
            .iter()
            .enumerate()
            .map(|(i, iv)| {
                TermTable::build(iv, A0_TEST, inst.form_range(i), Decomposition::Telescope)
            })
            .collect();
        let gs = group_sums_forms(&inst, &tables);
        let direct = inst.smoothed_sum(A0_TEST);
        assert!(
            gs.total().minus(direct).abs() <= 1e-9 * direct.abs().max(1e-12),
            "forms: group total {:?} vs direct {:?}",
            gs.total(),
            direct
        );
        let sharp = inst.sharp_sum_ordered(false);
        let tol = p1_tolerance(inst.d, A0_TEST, inst.absolute_mass(), inst.summation_noise());
        assert!(
            direct.minus(sharp).abs() <= tol,
            "forms P1: |smooth - sharp| = {} exceeds {tol}",
            direct.minus(sharp).abs()
        );
    }

    #[test]
    fn the_fit_recovers_a_planted_slope() {
        let pts: Vec<(f64, f64)> = (0..10).map(|m| (f64::from(m), -1.5 * f64::from(m) + 3.0)).collect();
        let (slope, r2) = least_squares(&pts);
        assert!((slope + 1.5).abs() < 1e-12);
        assert!((r2 - 1.0).abs() < 1e-12);
    }

    #[test]
    fn splitmix_is_deterministic_and_streams_are_independent() {
        let mut a = SplitMix64::new(42, 0);
        let mut b = SplitMix64::new(42, 0);
        let mut c = SplitMix64::new(42, 1);
        let xs: Vec<u64> = (0..4).map(|_| a.next_u64()).collect();
        let ys: Vec<u64> = (0..4).map(|_| b.next_u64()).collect();
        let zs: Vec<u64> = (0..4).map(|_| c.next_u64()).collect();
        assert_eq!(xs, ys);
        assert_ne!(xs, zs);
        let mut r = SplitMix64::new(7, 0);
        for _ in 0..1000 {
            let v = r.next_f64();
            assert!((0.0..1.0).contains(&v));
        }
    }
}
