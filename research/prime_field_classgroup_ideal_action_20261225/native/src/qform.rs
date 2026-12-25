//! Exact Gauss binary quadratic form arithmetic in Cl(Delta) and live
//! Hafner-McCurley B-smooth index calculus vs matched W=16 Pollard rho (Panel 1).

use std::collections::HashSet;
use std::time::Instant;

use crate::ec::{egcd_i128, is_prime_u64, isqrt_u128, kronecker_disc, mod_inv, mod_mul, mod_sqrt, primes_up_to};
use crate::rng::{ols_fit, OlsFit, SeedConfig, SplitMix64};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct QForm {
    pub a: i64,
    pub b: i64,
    pub c: i64,
}

impl QForm {
    pub fn disc(&self) -> i64 {
        let b = self.b as i128;
        let a = self.a as i128;
        let c = self.c as i128;
        (b * b - 4 * a * c) as i64
    }

    pub fn identity(disc: i64) -> Self {
        let b = if disc.rem_euclid(2) == 0 { 0 } else { 1 };
        let c = ((b as i128 * b as i128 - disc as i128) / 4) as i64;
        Self { a: 1, b, c }
    }

    pub fn is_reduced(&self) -> bool {
        let a = self.a;
        let b = self.b;
        let c = self.c;
        a > 0 && a <= c && b > -a && b <= a && !(a == c && b < 0)
    }

    pub fn inverse(&self) -> Self {
        let inv = Self {
            a: self.a,
            b: -self.b,
            c: self.c,
        };
        inv.reduce(self.disc())
    }

    /// Exact Gauss reduction preserving discriminant `disc = b^2 - 4ac < 0`.
    pub fn reduce(&self, disc: i64) -> Self {
        let mut a = self.a as i128;
        let mut b = self.b as i128;
        let mut c = self.c as i128;
        let d128 = disc as i128;
        for _ in 0..10_000 {
            if a > c || (a == c && b < 0) {
                std::mem::swap(&mut a, &mut c);
                b = -b;
            }
            if b > -a && b <= a && a <= c && !(a == c && b < 0) {
                debug_assert_eq!(b * b - 4 * a * c, d128);
                return Self {
                    a: a as i64,
                    b: b as i64,
                    c: c as i64,
                };
            }
            // Shift b' = b + 2*a*k into (-a, a] via k = floor((a - b) / (2a))
            let k = (a - b).div_euclid(2 * a);
            let b_new = b + 2 * a * k;
            let num = b_new * b_new - d128;
            debug_assert_eq!(num % (4 * a), 0);
            let c_new = num / (4 * a);
            b = b_new;
            c = c_new;
        }
        panic!("Gauss reduction exceeded step bound");
    }

    /// Exact Gauss-Dirichlet composition followed by Gauss reduction.
    pub fn compose(&self, other: &Self, disc: i64) -> Self {
        let a1 = self.a as i128;
        let b1 = self.b as i128;
        let a2 = other.a as i128;
        let b2 = other.b as i128;
        let c2 = other.c as i128;
        let d128 = disc as i128;

        let s = (b1 + b2) / 2;
        let n = (b2 - b1) / 2;
        let (d1, u, _v) = egcd_i128(a2, a1);
        let (d, x, y) = egcd_i128(d1, s);

        let a1_d = a1 / d;
        let a2_d = a2 / d;
        let a3 = a1_d * a2_d;
        let lam = (-u * x * n - y * c2).rem_euclid(a1_d);
        let b3 = b2 + 2 * a2_d * lam;
        let num = b3 * b3 - d128;
        debug_assert_eq!(num % (4 * a3), 0);
        let c3 = num / (4 * a3);

        // Reduce directly in i128 before narrowing to i64
        let mut a = a3;
        let mut b = b3;
        let mut c = c3;
        for _ in 0..10_000 {
            if a > c || (a == c && b < 0) {
                std::mem::swap(&mut a, &mut c);
                b = -b;
            }
            if b > -a && b <= a && a <= c && !(a == c && b < 0) {
                debug_assert_eq!(b * b - 4 * a * c, d128);
                return Self {
                    a: a as i64,
                    b: b as i64,
                    c: c as i64,
                };
            }
            let k = (a - b).div_euclid(2 * a);
            let b_new = b + 2 * a * k;
            let num2 = b_new * b_new - d128;
            debug_assert_eq!(num2 % (4 * a), 0);
            c = num2 / (4 * a);
            b = b_new;
        }
        panic!("compose reduction exceeded step bound");
    }

    pub fn pow(&self, mut exp: u64, disc: i64) -> Self {
        let mut acc = Self::identity(disc);
        let mut base = *self;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.compose(&base, disc);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.compose(&base, disc);
            }
        }
        acc
    }

    pub fn pow_signed(&self, exp: i64, disc: i64) -> Self {
        if exp >= 0 {
            self.pow(exp as u64, disc)
        } else {
            self.inverse().pow((-exp) as u64, disc)
        }
    }
}

/// Canonical split prime ideal form `(l, b_l, c_l)` with `0 <= b_l < l`, `b_l^2 = disc mod 4l`.
pub fn prime_ideal_form(disc: i64, l: u64) -> Option<(QForm, i64)> {
    if kronecker_disc(disc, l) != 1 {
        return None;
    }
    if l == 2 {
        // disc == 1 mod 8
        let b = 1i64;
        let c = (1i128 - disc as i128) / 8;
        let raw = QForm {
            a: 2,
            b,
            c: c as i64,
        };
        return Some((raw.reduce(disc), b));
    }
    let dm = disc.rem_euclid(l as i128 as i64) as u64;
    let r = mod_sqrt(dm, l)?;
    let mut b = r as i64;
    if (b & 1) != (disc.rem_euclid(2)) {
        b = (l as i64) - b;
    }
    // Now 0 < b < l (or b == 0) and b == disc mod 2
    let num = (b as i128) * (b as i128) - (disc as i128);
    assert_eq!(num % (4 * l as i128), 0);
    let c = (num / (4 * l as i128)) as i64;
    let raw = QForm { a: l as i64, b, c };
    Some((raw.reduce(disc), b))
}

/// Exact certified class number `h(disc)` by exhaustive enumeration of reduced forms.
pub fn exact_class_number(disc: i64) -> u64 {
    assert!(disc < 0);
    let abs_d = (-disc) as u128;
    let max_a = isqrt_u128(abs_d / 3) as i64;
    let parity = disc.rem_euclid(2);
    let mut count = 0u64;
    for a in 1..=max_a {
        let mut b = parity;
        while b <= a {
            let num = (b as i128) * (b as i128) - (disc as i128);
            let four_a = 4 * (a as i128);
            if num % four_a == 0 {
                let c = (num / four_a) as i64;
                if c >= a {
                    let g1 = egcd_i128(a as i128, b as i128).0;
                    let g = egcd_i128(g1, c as i128).0;
                    if g == 1 {
                        if b == 0 || b == a || a == c {
                            count += 1;
                        } else {
                            count += 2; // (a, b, c) and (a, -b, c)
                        }
                    }
                }
            }
            b += 2;
        }
    }
    count
}

fn find_generator(disc: i64, h: u64) -> QForm {
    let id = QForm::identity(disc);
    for l in primes_up_to(500) {
        if let Some((f, _)) = prime_ideal_form(disc, l) {
            if f != id && f.pow(h, disc) == id {
                return f;
            }
        }
    }
    panic!("no generator found for disc {disc}");
}

#[derive(Clone, Debug)]
struct FactorBasePrime {
    l: u64,
    b_can: i64,
    form: QForm,
}

fn build_factor_base(disc: i64, bound: u64) -> Vec<FactorBasePrime> {
    let mut fb = Vec::new();
    for l in primes_up_to(bound) {
        if let Some((form, b_can)) = prime_ideal_form(disc, l) {
            fb.push(FactorBasePrime { l, b_can, form });
        }
    }
    fb
}

/// Try factoring `form.a` completely over `fb`, returning exact signed exponent vector
/// verified directly by recomposing in `Cl(disc)`.
fn factor_smooth_form(
    form: &QForm,
    fb: &[FactorBasePrime],
    trial_divs: &mut u64,
) -> Option<Vec<i64>> {
    let mut rem = form.a as u64;
    let mut exps = vec![0i64; fb.len()];
    for (idx, p) in fb.iter().enumerate() {
        *trial_divs += 1;
        if rem.is_multiple_of(p.l) {
            let mut e = 0i64;
            while rem.is_multiple_of(p.l) {
                rem /= p.l;
                e += 1;
            }
            let sign = if p.l == 2 {
                // For l=2, disc == 1 mod 8: (2, 1, .)^e has b == 1 mod 4
                if form.b.rem_euclid(4) == 1 {
                    1
                } else {
                    -1
                }
            } else {
                let bm = form.b.rem_euclid(p.l as i64);
                let bp = p.b_can.rem_euclid(p.l as i64);
                if bm == bp {
                    1
                } else {
                    -1
                }
            };
            exps[idx] = sign * e;
            if rem == 1 {
                break;
            }
        }
    }
    if rem != 1 {
        return None;
    }
    Some(exps)
}

/// Exact Gaussian elimination modulo prime `h` for `A * x = rhs (mod h)`.
fn solve_linear_mod_p(
    rows: &[Vec<u64>],
    rhs: &[u64],
    ncols: usize,
    h: u64,
    linalg_ops: &mut u64,
) -> Option<Vec<u64>> {
    let nrows = rows.len();
    if nrows < ncols {
        return None;
    }
    let mut mat: Vec<Vec<u64>> = rows
        .iter()
        .zip(rhs.iter())
        .map(|(r, &b)| {
            let mut v = r.clone();
            v.push(b % h);
            v
        })
        .collect();

    let mut pivot_row = 0usize;
    let mut pivot_cols = vec![usize::MAX; ncols];
    for col in 0..ncols {
        let mut found = None;
        for (r, row) in mat.iter().enumerate().skip(pivot_row) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let pr = found?;
        mat.swap(pivot_row, pr);
        let inv = mod_inv(mat[pivot_row][col], h)?;
        for val in mat[pivot_row].iter_mut().skip(col) {
            *val = mod_mul(*val, inv, h);
            *linalg_ops += 1;
        }
        let piv_copy: Vec<u64> = mat[pivot_row][col..=ncols].to_vec();
        for (r, row) in mat.iter_mut().enumerate() {
            if r == pivot_row {
                continue;
            }
            let factor = row[col];
            if factor == 0 {
                continue;
            }
            for (cell, &pv) in row[col..=ncols].iter_mut().zip(piv_copy.iter()) {
                let sub = mod_mul(factor, pv, h);
                *cell = if *cell >= sub {
                    *cell - sub
                } else {
                    h - (sub - *cell)
                };
                *linalg_ops += 1;
            }
        }
        pivot_cols[col] = pivot_row;
        pivot_row += 1;
    }

    // Consistency check on remaining rows
    for row in mat.iter().skip(ncols) {
        if row[ncols] != 0 {
            return None;
        }
    }
    let mut sol = vec![0u64; ncols];
    for col in 0..ncols {
        sol[col] = mat[pivot_cols[col]][ncols];
    }
    Some(sol)
}

/// Matched W=16 cycle-free Pollard rho in `Cl(disc)` for `G^k = H`.
fn pollard_rho_cl(
    disc: i64,
    h: u64,
    g: QForm,
    target: QForm,
    walk_width: usize,
    rng: &mut SplitMix64,
) -> (u64, u64) {
    let mut total_ops = 0u64;
    for _restart in 0..32 {
        let mut step_forms = Vec::with_capacity(walk_width);
        let mut step_a = Vec::with_capacity(walk_width);
        let mut step_b = Vec::with_capacity(walk_width);
        for _ in 0..walk_width {
            let a = rng.gen_range(h - 1) + 1;
            let b = rng.gen_range(h - 1) + 1;
            let f = g.pow(a, disc).compose(&target.pow(b, disc), disc);
            step_forms.push(f);
            step_a.push(a);
            step_b.push(b);
        }

        let step_fn = |cur: (QForm, u64, u64), ops: &mut u64| -> (QForm, u64, u64) {
            let hval = (cur.0.a as u64)
                .wrapping_mul(0x9E37_79B9_7F4A_7C15)
                .wrapping_add((cur.0.b as u64).wrapping_mul(0x517C_C1B7_2722_0A95));
            let idx = ((hval >> 32) as usize) % walk_width;
            *ops += 1;
            let next_f = cur.0.compose(&step_forms[idx], disc);
            let na = (cur.1 + step_a[idx]) % h;
            let nb = (cur.2 + step_b[idx]) % h;
            (next_f, na, nb)
        };

        let a0 = rng.gen_range(h - 1) + 1;
        let b0 = rng.gen_range(h - 1) + 1;
        let start = (g.pow(a0, disc).compose(&target.pow(b0, disc), disc), a0, b0);

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = start;
        let mut hare = step_fn(start, &mut total_ops);
        let mut found = false;
        while total_ops < 10_000_000 {
            if tort.0 == hare.0 {
                found = true;
                break;
            }
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare, &mut total_ops);
            lam += 1;
        }
        if found {
            let da = if tort.1 >= hare.1 {
                tort.1 - hare.1
            } else {
                h - (hare.1 - tort.1)
            };
            let db = if hare.2 >= tort.2 {
                hare.2 - tort.2
            } else {
                h - (tort.2 - hare.2)
            };
            if db != 0 {
                if let Some(inv_db) = mod_inv(db, h) {
                    let k = mod_mul(da, inv_db, h);
                    if g.pow(k, disc) == target {
                        return (k, total_ops);
                    }
                }
            }
        }
    }
    panic!("Pollard rho in Cl(Delta) failed to converge");
}

#[derive(Clone, Debug)]
pub struct Panel1DiscResult {
    pub bits: u32,
    pub disc: i64,
    pub h: u64,
    pub group_law_triples_ok: usize,
    pub group_law_triples_total: usize,
    pub smoothness_b: u64,
    pub fb_size: usize,
    pub relations_collected: usize,
    pub relations_verified: usize,
    pub walk_steps_for_rels: u64,
    pub smooth_yield_rate: f64,
    pub fb_logs_verified: usize,
    pub ic_targets_verified: usize,
    pub ic_total_group_ops: u64,
    pub ic_indiv_log_ops: u64,
    pub ic_trial_divs: u64,
    pub ic_linalg_ops: u64,
    pub ic_wall_us: u64,
    pub rho_targets_verified: usize,
    pub rho_mean_group_ops: f64,
    pub rho_wall_us: u64,
    pub ic_vs_rho_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Summary {
    pub total_discriminants: usize,
    pub total_group_law_triples_ok: usize,
    pub total_group_law_triples: usize,
    pub total_relations_collected: usize,
    pub total_relations_verified: usize,
    pub total_ic_solves_verified: usize,
    pub total_ic_solves: usize,
    pub total_rho_solves_verified: usize,
    pub total_rho_solves: usize,
    pub ic_ops_ols_vs_h: OlsFit,
    pub ic_indiv_ols_vs_h: OlsFit,
    pub rho_ops_ols_vs_h: OlsFit,
    pub upper_24_28b_ic_beats_rho_count: usize,
    pub upper_24_28b_total: usize,
    pub records: Vec<Panel1DiscResult>,
}

pub fn run_panel1(cfg: &SeedConfig) -> Panel1Summary {
    let mut disc_rng = SplitMix64::new(cfg.stream("panel1_discriminant_gen"));
    let mut triple_rng = SplitMix64::new(cfg.stream("panel1_group_law_triples"));
    let mut ic_rng = SplitMix64::new(cfg.stream("panel1_ic_walk"));
    let mut tgt_rng = SplitMix64::new(cfg.stream("panel1_ic_targets"));
    let mut rho_rng = SplitMix64::new(cfg.stream("panel1_rho_walks"));

    let mut used_discs = HashSet::new();
    let mut records = Vec::new();

    for &bits in &cfg.panel1_disc_bits {
        let lo = 1u64 << (bits - 1);
        let hi = (1u64 << bits) - 1;
        let span = hi - lo;

        // Deterministic selection of fundamental disc = -p (p = 3 mod 4) with prime class number h(disc) >= min_h
        let (disc, h) = loop {
            let mut p = lo + disc_rng.gen_range(span);
            p |= 3; // force p == 3 mod 4
            if p > hi || !is_prime_u64(p) {
                continue;
            }
            let d = -(p as i64);
            if used_discs.contains(&d) {
                continue;
            }
            let h_val = exact_class_number(d);
            if h_val >= cfg.panel1_min_h && is_prime_u64(h_val) {
                used_discs.insert(d);
                break (d, h_val);
            }
        };

        let id = QForm::identity(disc);
        let g = find_generator(disc, h);
        assert_eq!(g.pow(h, disc), id);
        assert_ne!(g, id);

        // Verify Gauss group laws across random triples
        let mut triples_ok = 0usize;
        for _ in 0..cfg.panel1_group_law_triples {
            let e1 = triple_rng.gen_range(h);
            let e2 = triple_rng.gen_range(h);
            let e3 = triple_rng.gen_range(h);
            let f1 = g.pow(e1, disc);
            let f2 = g.pow(e2, disc);
            let f3 = g.pow(e3, disc);
            let assoc = f1.compose(&f2, disc).compose(&f3, disc)
                == f1.compose(&f2.compose(&f3, disc), disc);
            let comm = f1.compose(&f2, disc) == f2.compose(&f1, disc);
            let inv_ok = f1.compose(&f1.inverse(), disc) == id;
            let id_ok = f1.compose(&id, disc) == f1 && f1.is_reduced() && f1.disc() == disc;
            if assoc && comm && inv_ok && id_ok {
                triples_ok += 1;
            }
        }

        // Optimal L_Delta(1/2) smoothness bound
        let ln_d = ((-disc) as f64).ln();
        let l_half = (0.5 * (ln_d * ln_d.ln()).sqrt()).exp();
        let mut b_bound = ((1.25 * l_half).ceil() as u64).max(23);
        let mut fb = build_factor_base(disc, b_bound);
        while fb.len() < 5 {
            b_bound += 10;
            fb = build_factor_base(disc, b_bound);
        }

        let ic_start = Instant::now();
        let r = fb.len();
        let target_rels = r + 6;
        let mut rel_rows: Vec<Vec<u64>> = Vec::new();
        let mut rel_rhs: Vec<u64> = Vec::new();
        let mut seen_rel_keys: HashSet<Vec<u64>> = HashSet::new();
        let mut rels_verified = 0usize;
        let mut walk_ops = 0u64;
        let mut trial_divs = 0u64;
        let mut linalg_ops = 0u64;

        // Incremental 1-composition Hafner-McCurley random walk
        let mut cur_form = id;
        let mut cur_u = 0u64;
        let mut cur_e = vec![0i64; r];
        let mut fb_logs: Option<Vec<u64>> = None;

        for attempt in 0..200_000u64 {
            if attempt % 64 == 0 && rel_rows.len() < target_rels {
                // Mix in a random power of G periodically only on reset if needed;
                // mostly step by 1 composition!
                let step_g = ic_rng.gen_range(2) == 0;
                if step_g {
                    cur_form = cur_form.compose(&g, disc);
                    cur_u = (cur_u + 1) % h;
                    walk_ops += 1;
                }
            }
            let choice = ic_rng.gen_range((r + 1) as u64) as usize;
            if choice == r {
                cur_form = cur_form.compose(&g, disc);
                cur_u = (cur_u + 1) % h;
            } else {
                cur_form = cur_form.compose(&fb[choice].form, disc);
                cur_e[choice] += 1;
            }
            walk_ops += 1;

            if let Some(fac) = factor_smooth_form(&cur_form, &fb, &mut trial_divs) {
                // Verify relation directly in Cl(disc): prod fb[j]^fac[j] == cur_form
                let mut check = id;
                for (j, &ej) in fac.iter().enumerate() {
                    if ej != 0 {
                        check = check.compose(&fb[j].form.pow_signed(ej, disc), disc);
                    }
                }
                if check != cur_form {
                    continue;
                }
                // Relation: G^{cur_u} * prod fb[j]^{cur_e[j]} == prod fb[j]^{fac[j]}
                // => sum_j (cur_e[j] - fac[j]) * log_G(fb[j]) == -cur_u (mod h)
                let mut row = vec![0u64; r];
                let mut nonzero = false;
                for j in 0..r {
                    let diff = (cur_e[j] - fac[j]).rem_euclid(h as i64) as u64;
                    row[j] = diff;
                    if diff != 0 {
                        nonzero = true;
                    }
                }
                if !nonzero {
                    continue;
                }
                let rhs_val = (h - (cur_u % h)) % h;
                if seen_rel_keys.insert(row.clone()) {
                    rel_rows.push(row);
                    rel_rhs.push(rhs_val);
                    rels_verified += 1;
                }
                if rel_rows.len() >= target_rels {
                    if let Some(sol) = solve_linear_mod_p(&rel_rows, &rel_rhs, r, h, &mut linalg_ops)
                    {
                        fb_logs = Some(sol);
                        break;
                    }
                }
            }
        }
        let fb_logs = fb_logs.expect("Cl(Delta) index calculus failed to reach full rank");
        let mut fb_logs_verified = 0usize;
        for (j, p) in fb.iter().enumerate() {
            if g.pow(fb_logs[j], disc) == p.form {
                fb_logs_verified += 1;
            }
        }
        assert_eq!(fb_logs_verified, r);

        // Generate targets and solve via IC individual log + matched Pollard rho
        let mut targets = Vec::new();
        for _ in 0..cfg.panel1_targets_per_disc {
            let k = tgt_rng.gen_range(h - 2) + 2;
            targets.push((k, g.pow(k, disc)));
        }

        let mut ic_verified = 0usize;
        let mut ic_indiv_ops = 0u64;
        for &(k_true, target_form) in &targets {
            let mut cur = target_form;
            let mut solved = false;
            for w in 0..100_000u64 {
                if let Some(fac) = factor_smooth_form(&cur, &fb, &mut trial_divs) {
                    let mut acc = 0u64;
                    for (j, &ej) in fac.iter().enumerate() {
                        if ej != 0 {
                            let ej_mod = ej.rem_euclid(h as i64) as u64;
                            acc = (acc + mod_mul(ej_mod, fb_logs[j], h)) % h;
                        }
                    }
                    let k_rec = if acc >= (w % h) {
                        acc - (w % h)
                    } else {
                        h - ((w % h) - acc)
                    };
                    if g.pow(k_rec, disc) == target_form {
                        assert_eq!(k_rec, k_true);
                        ic_verified += 1;
                        solved = true;
                        break;
                    }
                }
                cur = cur.compose(&g, disc);
                ic_indiv_ops += 1;
            }
            assert!(solved, "IC individual log failed");
        }
        let ic_wall_us = ic_start.elapsed().as_micros() as u64;
        let ic_total_group_ops = walk_ops + (ic_indiv_ops / cfg.panel1_targets_per_disc as u64);

        let rho_start = Instant::now();
        let mut rho_verified = 0usize;
        let mut rho_ops_sum = 0u64;
        for &(k_true, target_form) in &targets {
            let (k_rec, ops) =
                pollard_rho_cl(disc, h, g, target_form, cfg.panel1_rho_width, &mut rho_rng);
            assert_eq!(k_rec, k_true);
            assert_eq!(g.pow(k_rec, disc), target_form);
            rho_verified += 1;
            rho_ops_sum += ops;
        }
        let rho_wall_us = rho_start.elapsed().as_micros() as u64;
        let rho_mean_ops = (rho_ops_sum as f64) / (cfg.panel1_targets_per_disc as f64);

        let smooth_yield = (rel_rows.len() as f64) / (walk_ops.max(1) as f64);
        records.push(Panel1DiscResult {
            bits,
            disc,
            h,
            group_law_triples_ok: triples_ok,
            group_law_triples_total: cfg.panel1_group_law_triples,
            smoothness_b: b_bound,
            fb_size: r,
            relations_collected: rel_rows.len(),
            relations_verified: rels_verified,
            walk_steps_for_rels: walk_ops,
            smooth_yield_rate: smooth_yield,
            fb_logs_verified,
            ic_targets_verified: ic_verified,
            ic_total_group_ops,
            ic_indiv_log_ops: ic_indiv_ops / cfg.panel1_targets_per_disc as u64,
            ic_trial_divs: trial_divs,
            ic_linalg_ops: linalg_ops,
            ic_wall_us,
            rho_targets_verified: rho_verified,
            rho_mean_group_ops: rho_mean_ops,
            rho_wall_us,
            ic_vs_rho_ratio: (ic_total_group_ops as f64) / rho_mean_ops.max(1.0),
        });
    }

    let xs_h: Vec<f64> = records.iter().map(|r| (r.h as f64).log2()).collect();
    let ys_ic: Vec<f64> = records
        .iter()
        .map(|r| (r.ic_total_group_ops as f64).log2())
        .collect();
    let ys_indiv: Vec<f64> = records
        .iter()
        .map(|r| (r.ic_indiv_log_ops.max(1) as f64).log2())
        .collect();
    let ys_rho: Vec<f64> = records
        .iter()
        .map(|r| r.rho_mean_group_ops.max(1.0).log2())
        .collect();

    let upper_records: Vec<&Panel1DiscResult> = records.iter().filter(|r| r.bits >= 24).collect();
    let upper_beats = upper_records
        .iter()
        .filter(|r| (r.ic_total_group_ops as f64) < r.rho_mean_group_ops)
        .count();

    Panel1Summary {
        total_discriminants: records.len(),
        total_group_law_triples_ok: records.iter().map(|r| r.group_law_triples_ok).sum(),
        total_group_law_triples: records.iter().map(|r| r.group_law_triples_total).sum(),
        total_relations_collected: records.iter().map(|r| r.relations_collected).sum(),
        total_relations_verified: records.iter().map(|r| r.relations_verified).sum(),
        total_ic_solves_verified: records.iter().map(|r| r.ic_targets_verified).sum(),
        total_ic_solves: records.len() * cfg.panel1_targets_per_disc,
        total_rho_solves_verified: records.iter().map(|r| r.rho_targets_verified).sum(),
        total_rho_solves: records.len() * cfg.panel1_targets_per_disc,
        ic_ops_ols_vs_h: ols_fit(&xs_h, &ys_ic),
        ic_indiv_ols_vs_h: ols_fit(&xs_h, &ys_indiv),
        rho_ops_ols_vs_h: ols_fit(&xs_h, &ys_rho),
        upper_24_28b_ic_beats_rho_count: upper_beats,
        upper_24_28b_total: upper_records.len(),
        records,
    }
}
