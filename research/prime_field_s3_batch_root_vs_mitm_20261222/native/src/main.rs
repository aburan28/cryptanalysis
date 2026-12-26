#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::env;
use std::fs;
use std::time::Instant;

const BATCH_SIZE: usize = 64;
const RHO_WIDTH: usize = 16;

#[derive(Clone, Copy, Default, Debug)]
struct Ops {
    muls: u64,
    sqrs: u64,
    invs: u64,
    adds: u64,
    probes: u64,
}

impl Ops {
    #[inline]
    fn ops30(self) -> u64 {
        self.muls + self.sqrs + 30 * self.invs
    }
}

#[derive(Clone, Copy, Debug)]
struct Rng {
    state: u64,
}

impl Rng {
    fn new(seed: u64) -> Self {
        Self {
            state: seed ^ 0x9E37_79B9_7F4A_7C15,
        }
    }

    #[inline]
    fn next_u64(&mut self) -> u64 {
        let mut x = self.state;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.state = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    #[inline]
    fn range(&mut self, bound: u64) -> u64 {
        self.next_u64() % bound
    }
}

#[inline]
fn fadd(a: u64, b: u64, p: u64, ops: &mut Ops) -> u64 {
    ops.adds += 1;
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
fn fsub(a: u64, b: u64, p: u64, ops: &mut Ops) -> u64 {
    ops.adds += 1;
    if a >= b { a - b } else { a + p - b }
}

#[inline]
fn fmul(a: u64, b: u64, p: u64, ops: &mut Ops) -> u64 {
    ops.muls += 1;
    ((a as u128 * b as u128) % p as u128) as u64
}

#[inline]
fn fsqr(a: u64, p: u64, ops: &mut Ops) -> u64 {
    ops.sqrs += 1;
    ((a as u128 * a as u128) % p as u128) as u64
}

#[inline]
fn fneg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
fn fadd_raw(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
fn fsub_raw(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
fn fmul_raw(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

#[inline]
fn fpow_raw(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fmul_raw(acc, base, p);
        }
        base = fmul_raw(base, base, p);
        exp >>= 1;
    }
    acc
}

fn fpow(mut base: u64, mut exp: u64, p: u64, ops: &mut Ops) -> u64 {
    let mut acc = 1u64;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fmul(acc, base, p, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = fsqr(base, p, ops);
        }
    }
    acc
}

fn finv_raw(a: u64, p: u64) -> u64 {
    assert!(a != 0, "division by zero");
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = a as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if t < 0 { t += p as i128; }
    t as u64
}

#[inline]
fn finv(a: u64, p: u64, ops: &mut Ops) -> u64 {
    ops.invs += 1;
    finv_raw(a, p)
}

/// Montgomery batch inversion: replaces `xs[i]` with `xs[i]^(-1)` for nonzero entries.
fn batch_inv(xs: &[u64], out: &mut [u64], prefix: &mut [u64], p: u64, ops: &mut Ops) {
    let n = xs.len();
    let mut acc = 1u64;
    for i in 0..n {
        if xs[i] != 0 {
            prefix[i] = acc;
            acc = fmul(acc, xs[i], p, ops);
        } else {
            prefix[i] = 0;
        }
    }
    let mut inv_acc = if acc != 0 { finv(acc, p, ops) } else { 0 };
    for i in (0..n).rev() {
        if xs[i] != 0 {
            out[i] = fmul(inv_acc, prefix[i], p, ops);
            inv_acc = fmul(inv_acc, xs[i], p, ops);
        } else {
            out[i] = 0;
        }
    }
}

fn is_prime(n: u64) -> bool {
    if n < 2 { return false; }
    for &q in &[2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == q { return true; }
        if n.is_multiple_of(q) { return false; }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n { continue; }
        let mut x = fpow_raw(a, d, n);
        if x == 1 || x == n - 1 { continue; }
        let mut composite = true;
        for _ in 1..s {
            x = fmul_raw(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite { return false; }
    }
    true
}

fn find_non_residue(p: u64) -> u64 {
    let exp = (p - 1) / 2;
    for z in 2..p {
        if fpow_raw(z, exp, p) == p - 1 {
            return z;
        }
    }
    unreachable!("no quadratic non-residue found");
}

fn tonelli_shanks(n: u64, p: u64, z_nr: u64, ops: &mut Ops) -> Option<u64> {
    if n == 0 { return Some(0); }
    let euler = fpow(n, (p - 1) / 2, p, ops);
    if euler != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fpow(n, (p + 1) / 4, p, ops));
    }
    let mut s = 0u32;
    let mut q = p - 1;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut m = s;
    let mut c = fpow(z_nr, q, p, ops);
    let mut t = fpow(n, q, p, ops);
    let mut r = fpow(n, q.div_ceil(2), p, ops);
    loop {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut t2 = fsqr(t, p, ops);
        while t2 != 1 {
            t2 = fsqr(t2, p, ops);
            i += 1;
            if i == m {
                return None;
            }
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = fsqr(b, p, ops);
        }
        m = i;
        c = fsqr(b, p, ops);
        t = fmul(t, c, p, ops);
        r = fmul(r, b, p, ops);
    }
}

fn tonelli_shanks_raw(n: u64, p: u64, z_nr: u64) -> Option<u64> {
    let mut dummy = Ops::default();
    tonelli_shanks(n, p, z_nr, &mut dummy)
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Pt {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    n: u64,
    z_nr: u64,
}

impl Curve {
    fn neg(&self, pt: Pt) -> Pt {
        match pt {
            Pt::Inf => Pt::Inf,
            Pt::Aff(x, y) => Pt::Aff(x, fneg(y, self.p)),
        }
    }

    fn add_raw(&self, p1: Pt, p2: Pt) -> Pt {
        let mut dummy = Ops::default();
        self.add(p1, p2, &mut dummy)
    }

    fn add(&self, p1: Pt, p2: Pt, ops: &mut Ops) -> Pt {
        let p = self.p;
        match (p1, p2) {
            (Pt::Inf, q) | (q, Pt::Inf) => q,
            (Pt::Aff(x1, y1), Pt::Aff(x2, y2)) => {
                if x1 == x2 {
                    if fadd_raw(y1, y2, p) == 0 {
                        return Pt::Inf;
                    }
                    let x1s = fsqr(x1, p, ops);
                    let num = fadd(fadd(x1s, fadd(x1s, x1s, p, ops), p, ops), self.a, p, ops);
                    let den = fadd(y1, y1, p, ops);
                    let lam = fmul(num, finv(den, p, ops), p, ops);
                    let x3 = fsub(fsqr(lam, p, ops), fadd(x1, x2, p, ops), p, ops);
                    let y3 = fsub(fmul(lam, fsub(x1, x3, p, ops), p, ops), y1, p, ops);
                    Pt::Aff(x3, y3)
                } else {
                    let num = fsub(y2, y1, p, ops);
                    let den = fsub(x2, x1, p, ops);
                    let lam = fmul(num, finv(den, p, ops), p, ops);
                    let x3 = fsub(fsqr(lam, p, ops), fadd(x1, x2, p, ops), p, ops);
                    let y3 = fsub(fmul(lam, fsub(x1, x3, p, ops), p, ops), y1, p, ops);
                    Pt::Aff(x3, y3)
                }
            }
        }
    }

    fn mul_raw(&self, mut k: u64, mut base: Pt) -> Pt {
        let mut acc = Pt::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_raw(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_raw(base, base);
            }
        }
        acc
    }

    fn mul(&self, mut k: u64, mut base: Pt, ops: &mut Ops) -> Pt {
        let mut acc = Pt::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ops);
            }
        }
        acc
    }
}

fn legendre(a: u64, p: u64) -> i64 {
    if a == 0 { return 0; }
    if fpow_raw(a, (p - 1) / 2, p) == 1 { 1 } else { -1 }
}

fn curve_order(p: u64, a: u64, b: u64) -> u64 {
    let mut sum: i64 = 0;
    for x in 0..p {
        let rhs = fadd_raw(
            fadd_raw(fmul_raw(fmul_raw(x, x, p), x, p), fmul_raw(a, x, p), p),
            b,
            p,
        );
        sum += legendre(rhs, p);
    }
    (p as i64 + 1 + sum) as u64
}

fn find_instance(bits: u32, rng: &mut Rng) -> (Curve, Pt, Pt, u64) {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let span = hi - lo;
    let mut p = lo + (rng.range(span) | 1);
    if p.is_multiple_of(2) { p += 1; }
    while !is_prime(p) || p < lo || p > hi {
        p += 2;
        if p > hi { p = lo | 1; }
    }
    let z_nr = find_non_residue(p);
    loop {
        let a = 1 + rng.range(p - 1);
        let b = 1 + rng.range(p - 1);
        let disc = fadd_raw(
            fmul_raw(4, fmul_raw(fmul_raw(a, a, p), a, p), p),
            fmul_raw(27, fmul_raw(b, b, p), p),
            p,
        );
        if disc == 0 { continue; }
        let n = curve_order(p, a, b);
        if n == p || !is_prime(n) { continue; }
        let curve = Curve { p, a, b, n, z_nr };
        let g = loop {
            let x = rng.range(p);
            let rhs = fadd_raw(
                fadd_raw(fmul_raw(fmul_raw(x, x, p), x, p), fmul_raw(a, x, p), p),
                b,
                p,
            );
            if rhs == 0 { continue; }
            if let Some(y) = tonelli_shanks_raw(rhs, p, z_nr) {
                let pt = Pt::Aff(x, y);
                if curve.mul_raw(n, pt) == Pt::Inf {
                    break pt;
                }
            }
        };
        let k = 1 + rng.range(n - 1);
        let q = curve.mul_raw(k, g);
        return (curve, g, q, k);
    }
}

/// Incremental Gaussian elimination over F_n for `ncols = m + 1` unknowns:
/// `[log P_0, ..., log P_{m-1}, log Q]`, with RHS vector `rhs`.
struct GaussModN {
    n: u64,
    ncols: usize,
    pivots: Vec<Option<(Vec<u64>, u64)>>,
    rank: usize,
}

impl GaussModN {
    fn new(n: u64, ncols: usize) -> Self {
        Self {
            n,
            ncols,
            pivots: vec![None; ncols],
            rank: 0,
        }
    }

    /// Adds equation `sum_i row[i] * x_i = rhs (mod n)`. Returns `true` if linearly independent.
    fn add_row(&mut self, mut row: Vec<u64>, mut rhs: u64) -> bool {
        let n = self.n;
        for c in 0..self.ncols {
            let coeff = row[c];
            if coeff == 0 { continue; }
            if let Some((prow, prhs)) = &self.pivots[c] {
                for j in c..self.ncols {
                    if prow[j] != 0 {
                        let sub = fmul_raw(coeff, prow[j], n);
                        row[j] = fsub_raw(row[j], sub, n);
                    }
                }
                rhs = fsub_raw(rhs, fmul_raw(coeff, *prhs, n), n);
            } else {
                let inv = finv_raw(coeff, n);
                for val in row.iter_mut().take(self.ncols).skip(c) {
                    if *val != 0 {
                        *val = fmul_raw(*val, inv, n);
                    }
                }
                rhs = fmul_raw(rhs, inv, n);
                self.pivots[c] = Some((row, rhs));
                self.rank += 1;
                return true;
            }
        }
        false
    }

    fn solve_last(&self) -> Option<u64> {
        if self.rank < self.ncols {
            return None;
        }
        let n = self.n;
        let mut sol = vec![0u64; self.ncols];
        for c in (0..self.ncols).rev() {
            let (prow, prhs) = self.pivots[c].as_ref()?;
            let mut val = *prhs;
            for j in (c + 1)..self.ncols {
                if prow[j] != 0 {
                    val = fsub_raw(val, fmul_raw(prow[j], sol[j], n), n);
                }
            }
            sol[c] = val;
        }
        Some(sol[self.ncols - 1])
    }
}

#[derive(Clone, Debug)]
struct ArmResult {
    arm: &'static str,
    wall_ns: u128,
    ops: Ops,
    relations: u64,
    recovered_k: Option<u64>,
    verified: bool,
}

fn build_factor_base(curve: &Curve, g: Pt, m: usize, ops: &mut Ops) -> Vec<(u64, u64)> {
    let mut fb = Vec::with_capacity(m);
    let mut seen_x = HashMap::with_capacity(m * 2);
    let mut cur = g;
    while fb.len() < m {
        if let Pt::Aff(x, y) = cur {
            if y != 0 && !seen_x.contains_key(&x) {
                seen_x.insert(x, fb.len());
                fb.push((x, y));
            }
        }
        cur = curve.add(cur, g, ops);
    }
    fb
}

#[derive(Clone, Copy)]
struct Shift {
    pt: Pt,
    u: u64,
    v: u64,
}

/// Emit relation for `R + P_i + s2*P_j + s3*P_k == O` where `R = [u]G + [v]Q`.
/// Uses `R` and `fb` directly to resolve exact signs `s2, s3 in {+1, -1}`.
fn try_emit_relation(
    curve: &Curve,
    shift: Shift,
    fb: &[(u64, u64)],
    i: usize,
    j: usize,
    k: usize,
    solver: &mut GaussModN,
) -> bool {
    let n = curve.n;
    let m = fb.len();
    let p_i = Pt::Aff(fb[i].0, fb[i].1);
    let p_j_pos = Pt::Aff(fb[j].0, fb[j].1);
    let p_j_neg = Pt::Aff(fb[j].0, fneg(fb[j].1, curve.p));
    let p_k_pos = Pt::Aff(fb[k].0, fb[k].1);
    let p_k_neg = Pt::Aff(fb[k].0, fneg(fb[k].1, curve.p));
    let rp_i = curve.add_raw(shift.pt, p_i);
    for (s2, pj) in [(1i64, p_j_pos), (-1i64, p_j_neg)] {
        let sum2 = curve.add_raw(rp_i, pj);
        for (s3, pk) in [(1i64, p_k_pos), (-1i64, p_k_neg)] {
            if curve.add_raw(sum2, pk) == Pt::Inf {
                let mut row = vec![0u64; m + 1];
                row[i] = fadd_raw(row[i], 1, n);
                row[j] = if s2 > 0 { fadd_raw(row[j], 1, n) } else { fsub_raw(row[j], 1, n) };
                row[k] = if s3 > 0 { fadd_raw(row[k], 1, n) } else { fsub_raw(row[k], 1, n) };
                row[m] = shift.v % n;
                let rhs = fneg(shift.u % n, n);
                let _ = solver.add_row(row, rhs);
                return true;
            }
        }
    }
    false
}

/// Emit relation for `s1*P_i + s2*P_j + s3*P_k + R == O`, where `(P_i + s2*P_j)` has known `x` matching `R - P_k`.
fn try_emit_mitm_relation(
    curve: &Curve,
    shift: Shift,
    fb: &[(u64, u64)],
    triple: (usize, usize, i64),
    k: usize,
    solver: &mut GaussModN,
) -> bool {
    let (i, j, s2) = triple;
    let n = curve.n;
    let m = fb.len();
    let p_i = Pt::Aff(fb[i].0, fb[i].1);
    let p_j = if s2 > 0 {
        Pt::Aff(fb[j].0, fb[j].1)
    } else {
        Pt::Aff(fb[j].0, fneg(fb[j].1, curve.p))
    };
    let pair = curve.add_raw(p_i, p_j);
    let p_k = Pt::Aff(fb[k].0, fb[k].1);
    for (sp, pp) in [(1i64, pair), (-1i64, curve.neg(pair))] {
        for (s3, pk) in [(1i64, p_k), (-1i64, curve.neg(p_k))] {
            if curve.add_raw(curve.add_raw(shift.pt, pp), pk) == Pt::Inf {
                let mut row = vec![0u64; m + 1];
                let si = sp;
                let sj = sp * s2;
                row[i] = if si > 0 { fadd_raw(row[i], 1, n) } else { fsub_raw(row[i], 1, n) };
                row[j] = if sj > 0 { fadd_raw(row[j], 1, n) } else { fsub_raw(row[j], 1, n) };
                row[k] = if s3 > 0 { fadd_raw(row[k], 1, n) } else { fsub_raw(row[k], 1, n) };
                row[m] = shift.v % n;
                let rhs = fneg(shift.u % n, n);
                let _ = solver.add_row(row, rhs);
                return true;
            }
        }
    }
    false
}

fn solve_s3_ec_add_hash(curve: &Curve, g: Pt, q: Pt, m: usize, shift_seed: u64) -> ArmResult {
    let t0 = Instant::now();
    let mut ops = Ops::default();
    let p = curve.p;
    let fb = build_factor_base(curve, g, m, &mut ops);
    let mut x_to_idx = HashMap::with_capacity(m * 2);
    for (idx, &(x, _)) in fb.iter().enumerate() {
        x_to_idx.insert(x, idx);
    }

    let mut solver = GaussModN::new(curve.n, m + 1);
    let mut rng = Rng::new(shift_seed);
    let mut relations = 0u64;

    let mut dens = [0u64; BATCH_SIZE];
    let mut invs = [0u64; BATCH_SIZE];
    let mut pref = [0u64; BATCH_SIZE];
    let mut meta = [(0usize, 0usize, 0u64, 0u64, 0u64, 0u64); BATCH_SIZE];

    while solver.rank < m + 1 {
        let u = 1 + rng.range(curve.n - 1);
        let v = 1 + rng.range(curve.n - 1);
        let r_pt = curve.add(curve.mul(u, g, &mut ops), curve.mul(v, q, &mut ops), &mut ops);
        let shift = Shift { pt: r_pt, u, v };
        let mut q1s = Vec::with_capacity(m);
        for &(fx, fy) in &fb {
            q1s.push(curve.add(r_pt, Pt::Aff(fx, fy), &mut ops));
        }
        let mut bcnt = 0usize;
        'outer: for (i, &q1) in q1s.iter().enumerate().take(m) {
            let Pt::Aff(x1, y1) = q1 else { continue; };
            for (j, &(x2, y2)) in fb.iter().enumerate().take(m).skip(i + 1) {
                if x1 == x2 { continue; }
                let den = fsub(x2, x1, p, &mut ops);
                dens[bcnt] = den;
                meta[bcnt] = (i, j, x1, y1, x2, y2);
                bcnt += 1;
                if bcnt == BATCH_SIZE {
                    batch_inv(&dens[..bcnt], &mut invs[..bcnt], &mut pref[..bcnt], p, &mut ops);
                    for s in 0..bcnt {
                        let (ii, jj, xx1, yy1, xx2, yy2) = meta[s];
                        let inv_d = invs[s];
                        let xsum = fadd(xx1, xx2, p, &mut ops);
                        let lam_p = fmul(fsub(yy2, yy1, p, &mut ops), inv_d, p, &mut ops);
                        let x3_p = fsub(fsqr(lam_p, p, &mut ops), xsum, p, &mut ops);
                        let lam_m = fmul(fsub(fneg(yy2, p), yy1, p, &mut ops), inv_d, p, &mut ops);
                        let x3_m = fsub(fsqr(lam_m, p, &mut ops), xsum, p, &mut ops);
                        ops.probes += 2;
                        if let Some(&kk) = x_to_idx.get(&x3_p) {
                            if try_emit_relation(curve, shift, &fb, ii, jj, kk, &mut solver) {
                                relations += 1;
                                if solver.rank > m { break 'outer; }
                            }
                        }
                        if let Some(&kk) = x_to_idx.get(&x3_m) {
                            if try_emit_relation(curve, shift, &fb, ii, jj, kk, &mut solver) {
                                relations += 1;
                                if solver.rank > m { break 'outer; }
                            }
                        }
                    }
                    bcnt = 0;
                }
            }
        }
        if solver.rank <= m && bcnt > 0 {
            batch_inv(&dens[..bcnt], &mut invs[..bcnt], &mut pref[..bcnt], p, &mut ops);
            for s in 0..bcnt {
                let (ii, jj, xx1, yy1, xx2, yy2) = meta[s];
                let inv_d = invs[s];
                let xsum = fadd(xx1, xx2, p, &mut ops);
                let lam_p = fmul(fsub(yy2, yy1, p, &mut ops), inv_d, p, &mut ops);
                let x3_p = fsub(fsqr(lam_p, p, &mut ops), xsum, p, &mut ops);
                let lam_m = fmul(fsub(fneg(yy2, p), yy1, p, &mut ops), inv_d, p, &mut ops);
                let x3_m = fsub(fsqr(lam_m, p, &mut ops), xsum, p, &mut ops);
                ops.probes += 2;
                if let Some(&kk) = x_to_idx.get(&x3_p) {
                    if try_emit_relation(curve, shift, &fb, ii, jj, kk, &mut solver) {
                        relations += 1;
                        if solver.rank > m { break; }
                    }
                }
                if let Some(&kk) = x_to_idx.get(&x3_m) {
                    if try_emit_relation(curve, shift, &fb, ii, jj, kk, &mut solver) {
                        relations += 1;
                        if solver.rank > m { break; }
                    }
                }
            }
        }
    }

    let recovered_k = solver.solve_last();
    let verified = recovered_k.map(|k| curve.mul_raw(k, g) == q).unwrap_or(false);
    ArmResult {
        arm: "s3_ec_add_hash",
        wall_ns: t0.elapsed().as_nanos(),
        ops,
        relations,
        recovered_k,
        verified,
    }
}

fn solve_s3_semaev_quad(curve: &Curve, g: Pt, q: Pt, m: usize, shift_seed: u64) -> ArmResult {
    let t0 = Instant::now();
    let mut ops = Ops::default();
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let two_b = fadd_raw(b, b, p);
    let four_b = fadd_raw(two_b, two_b, p);
    let fb = build_factor_base(curve, g, m, &mut ops);
    let mut x_to_idx = HashMap::with_capacity(m * 2);
    for (idx, &(x, _)) in fb.iter().enumerate() {
        x_to_idx.insert(x, idx);
    }

    let mut solver = GaussModN::new(curve.n, m + 1);
    let mut rng = Rng::new(shift_seed);
    let mut relations = 0u64;

    while solver.rank < m + 1 {
        let u = 1 + rng.range(curve.n - 1);
        let v = 1 + rng.range(curve.n - 1);
        let r_pt = curve.add(curve.mul(u, g, &mut ops), curve.mul(v, q, &mut ops), &mut ops);
        let shift = Shift { pt: r_pt, u, v };
        let mut q1_xs = Vec::with_capacity(m);
        for &(fx, fy) in &fb {
            let q1 = curve.add(r_pt, Pt::Aff(fx, fy), &mut ops);
            q1_xs.push(match q1 {
                Pt::Aff(x, _) => Some(x),
                Pt::Inf => None,
            });
        }
        'outer: for (i, &q1x) in q1_xs.iter().enumerate().take(m) {
            let Some(x1) = q1x else { continue; };
            for (j, &(x2, _)) in fb.iter().enumerate().take(m).skip(i + 1) {
                if x1 == x2 { continue; }
                // S_3(x1, x2, X) = A*X^2 + B*X + C = 0 (no y-coordinates used!)
                let dx = fsub(x1, x2, p, &mut ops);
                let a_c = fsqr(dx, p, &mut ops);
                let xsum = fadd(x1, x2, p, &mut ops);
                let xprod = fmul(x1, x2, p, &mut ops);
                let t1 = fmul(xsum, fadd(xprod, a, p, &mut ops), p, &mut ops);
                let neg_b_half = fadd(t1, two_b, p, &mut ops); // -B / 2
                let b_c = fneg(fadd(neg_b_half, neg_b_half, p, &mut ops), p);
                let c_c = fsub(fsqr(fsub(xprod, a, p, &mut ops), p, &mut ops), fmul(four_b, xsum, p, &mut ops), p, &mut ops);
                let four_ac = fmul(a_c, c_c, p, &mut ops);
                let four_ac = fadd(four_ac, four_ac, p, &mut ops);
                let four_ac = fadd(four_ac, four_ac, p, &mut ops);
                let disc = fsub(fsqr(b_c, p, &mut ops), four_ac, p, &mut ops);
                if let Some(sqrt_d) = tonelli_shanks(disc, p, curve.z_nr, &mut ops) {
                    let two_a = fadd(a_c, a_c, p, &mut ops);
                    let inv_2a = finv(two_a, p, &mut ops);
                    let neg_b = fneg(b_c, p);
                    let x3_p = fmul(fadd(neg_b, sqrt_d, p, &mut ops), inv_2a, p, &mut ops);
                    let x3_m = fmul(fsub(neg_b, sqrt_d, p, &mut ops), inv_2a, p, &mut ops);
                    ops.probes += 2;
                    if let Some(&kk) = x_to_idx.get(&x3_p) {
                        if try_emit_relation(curve, shift, &fb, i, j, kk, &mut solver) {
                            relations += 1;
                            if solver.rank > m { break 'outer; }
                        }
                    }
                    if let Some(&kk) = x_to_idx.get(&x3_m) {
                        if try_emit_relation(curve, shift, &fb, i, j, kk, &mut solver) {
                            relations += 1;
                            if solver.rank > m { break 'outer; }
                        }
                    }
                }
            }
        }
    }

    let recovered_k = solver.solve_last();
    let verified = recovered_k.map(|k| curve.mul_raw(k, g) == q).unwrap_or(false);
    ArmResult {
        arm: "s3_semaev_quad",
        wall_ns: t0.elapsed().as_nanos(),
        ops,
        relations,
        recovered_k,
        verified,
    }
}

fn solve_s3_mitm_join(curve: &Curve, g: Pt, q: Pt, m: usize, shift_seed: u64) -> ArmResult {
    let t0 = Instant::now();
    let mut ops = Ops::default();
    let p = curve.p;
    let fb = build_factor_base(curve, g, m, &mut ops);

    // Precompute symmetric pair-sum table T: x(P_i ± P_j) -> list of (i, j, s2)
    let est_entries = m * (m - 1);
    let mut pair_table: HashMap<u64, Vec<(u16, u16, i8)>> = HashMap::with_capacity(est_entries);

    let mut dens = [0u64; BATCH_SIZE];
    let mut invs = [0u64; BATCH_SIZE];
    let mut pref = [0u64; BATCH_SIZE];
    let mut meta = [(0usize, 0usize, 0u64, 0u64, 0u64, 0u64); BATCH_SIZE];
    let mut bcnt = 0usize;

    for (i, &(x1, y1)) in fb.iter().enumerate().take(m) {
        for (j, &(x2, y2)) in fb.iter().enumerate().take(m).skip(i + 1) {
            if x1 == x2 { continue; }
            dens[bcnt] = fsub(x2, x1, p, &mut ops);
            meta[bcnt] = (i, j, x1, y1, x2, y2);
            bcnt += 1;
            if bcnt == BATCH_SIZE {
                batch_inv(&dens[..bcnt], &mut invs[..bcnt], &mut pref[..bcnt], p, &mut ops);
                for s in 0..bcnt {
                    let (ii, jj, xx1, yy1, xx2, yy2) = meta[s];
                    let inv_d = invs[s];
                    let xsum = fadd(xx1, xx2, p, &mut ops);
                    let lam_p = fmul(fsub(yy2, yy1, p, &mut ops), inv_d, p, &mut ops);
                    let xp = fsub(fsqr(lam_p, p, &mut ops), xsum, p, &mut ops);
                    pair_table.entry(xp).or_default().push((ii as u16, jj as u16, 1));
                    let lam_m = fmul(fsub(fneg(yy2, p), yy1, p, &mut ops), inv_d, p, &mut ops);
                    let xm = fsub(fsqr(lam_m, p, &mut ops), xsum, p, &mut ops);
                    pair_table.entry(xm).or_default().push((ii as u16, jj as u16, -1));
                }
                bcnt = 0;
            }
        }
    }
    if bcnt > 0 {
        batch_inv(&dens[..bcnt], &mut invs[..bcnt], &mut pref[..bcnt], p, &mut ops);
        for s in 0..bcnt {
            let (ii, jj, xx1, yy1, xx2, yy2) = meta[s];
            let inv_d = invs[s];
            let xsum = fadd(xx1, xx2, p, &mut ops);
            let lam_p = fmul(fsub(yy2, yy1, p, &mut ops), inv_d, p, &mut ops);
            let xp = fsub(fsqr(lam_p, p, &mut ops), xsum, p, &mut ops);
            pair_table.entry(xp).or_default().push((ii as u16, jj as u16, 1));
            let lam_m = fmul(fsub(fneg(yy2, p), yy1, p, &mut ops), inv_d, p, &mut ops);
            let xm = fsub(fsqr(lam_m, p, &mut ops), xsum, p, &mut ops);
            pair_table.entry(xm).or_default().push((ii as u16, jj as u16, -1));
        }
    }

    let mut solver = GaussModN::new(curve.n, m + 1);
    let mut rng = Rng::new(shift_seed);
    let mut relations = 0u64;

    let mut r_dens = [0u64; BATCH_SIZE];
    let mut r_invs = [0u64; BATCH_SIZE];
    let mut r_pref = [0u64; BATCH_SIZE];
    let mut r_meta = [(0usize, 0u64, 0u64); BATCH_SIZE];

    while solver.rank < m + 1 {
        let u = 1 + rng.range(curve.n - 1);
        let v = 1 + rng.range(curve.n - 1);
        let r_pt = curve.add(curve.mul(u, g, &mut ops), curve.mul(v, q, &mut ops), &mut ops);
        let shift = Shift { pt: r_pt, u, v };
        let Pt::Aff(rx, ry) = r_pt else { continue; };
        let mut r_bcnt = 0usize;
        'kloop: for (k, &(kx, ky)) in fb.iter().enumerate().take(m) {
            if rx == kx { continue; }
            r_dens[r_bcnt] = fsub(kx, rx, p, &mut ops);
            r_meta[r_bcnt] = (k, kx, fneg(ky, p));
            r_bcnt += 1;
            if r_bcnt == BATCH_SIZE || k + 1 == m {
                batch_inv(&r_dens[..r_bcnt], &mut r_invs[..r_bcnt], &mut r_pref[..r_bcnt], p, &mut ops);
                for s in 0..r_bcnt {
                    let (kk, kkx, nky) = r_meta[s];
                    let lam = fmul(fsub(nky, ry, p, &mut ops), r_invs[s], p, &mut ops);
                    let x3 = fsub(fsqr(lam, p, &mut ops), fadd(rx, kkx, p, &mut ops), p, &mut ops);
                    ops.probes += 1;
                    if let Some(entries) = pair_table.get(&x3) {
                        for &(ii, jj, s2) in entries {
                            if try_emit_mitm_relation(
                                curve,
                                shift,
                                &fb,
                                (ii as usize, jj as usize, s2 as i64),
                                kk,
                                &mut solver,
                            ) {
                                relations += 1;
                                if solver.rank > m {
                                    break 'kloop;
                                }
                            }
                        }
                    }
                }
                r_bcnt = 0;
            }
        }
    }

    let recovered_k = solver.solve_last();
    let verified = recovered_k.map(|k| curve.mul_raw(k, g) == q).unwrap_or(false);
    ArmResult {
        arm: "s3_mitm_join",
        wall_ns: t0.elapsed().as_nanos(),
        ops,
        relations,
        recovered_k,
        verified,
    }
}

fn solve_cyclefree_pollard_rho(curve: &Curve, g: Pt, q: Pt, seed: u64, bits: u32) -> ArmResult {
    let t0 = Instant::now();
    let mut ops = Ops::default();
    let n = curve.n;
    let mut rng = Rng::new(seed ^ 0xA5A5_5A5A_1234_5678);

    // Precompute W=16 r-adding walk steps S_w = [a_w]G + [b_w]Q
    let mut step_a = [0u64; RHO_WIDTH];
    let mut step_b = [0u64; RHO_WIDTH];
    let mut step_pt = [Pt::Inf; RHO_WIDTH];
    for w in 0..RHO_WIDTH {
        let a_w = 1 + rng.range(n - 1);
        let b_w = 1 + rng.range(n - 1);
        step_a[w] = a_w;
        step_b[w] = b_w;
        step_pt[w] = curve.add(curve.mul(a_w, g, &mut ops), curve.mul(b_w, q, &mut ops), &mut ops);
    }

    let dp_bits = (bits / 2).saturating_sub(5).max(1);
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_walk = (1u64 << (dp_bits + 7)).max(256);

    let mut dp_table: HashMap<u64, (u64, u64, Pt)> = HashMap::new();
    let recovered_k;

    'search: loop {
        let mut a = 1 + rng.range(n - 1);
        let mut b = 1 + rng.range(n - 1);
        let mut cur = curve.add(curve.mul(a, g, &mut ops), curve.mul(b, q, &mut ops), &mut ops);
        for _ in 0..max_walk {
            let Pt::Aff(x, _) = cur else {
                break;
            };
            if (x & dp_mask) == 0 {
                ops.probes += 1;
                if let Some(&(a2, b2, p2)) = dp_table.get(&x) {
                    if p2 == cur {
                        let db = fsub_raw(b2, b, n);
                        if db != 0 {
                            let da = fsub_raw(a, a2, n);
                            let k = fmul_raw(da, finv_raw(db, n), n);
                            if curve.mul_raw(k, g) == q {
                                recovered_k = Some(k);
                                break 'search;
                            }
                            let k_neg = fsub_raw(n, k, n);
                            if curve.mul_raw(k_neg, g) == q {
                                recovered_k = Some(k_neg);
                                break 'search;
                            }
                        }
                        break; // Cycle / degenerate collision: restart walk
                    } else if p2 == curve.neg(cur) {
                        let db = fsub_raw(b2, fneg(b, n), n);
                        if db != 0 {
                            let da = fsub_raw(fneg(a, n), a2, n);
                            let k = fmul_raw(da, finv_raw(db, n), n);
                            if curve.mul_raw(k, g) == q {
                                recovered_k = Some(k);
                                break 'search;
                            }
                        }
                        break;
                    }
                } else {
                    dp_table.insert(x, (a, b, cur));
                }
            }
            let w = (x as usize) & (RHO_WIDTH - 1);
            cur = curve.add(cur, step_pt[w], &mut ops);
            a = fadd_raw(a, step_a[w], n);
            b = fadd_raw(b, step_b[w], n);
        }
    }

    let verified = recovered_k.map(|k| curve.mul_raw(k, g) == q).unwrap_or(false);
    ArmResult {
        arm: "cyclefree_pollard_rho",
        wall_ns: t0.elapsed().as_nanos(),
        ops,
        relations: 0,
        recovered_k,
        verified,
    }
}

fn median_u128(mut xs: Vec<u128>) -> u128 {
    xs.sort_unstable();
    let n = xs.len();
    if n % 2 == 1 { xs[n / 2] } else { (xs[n / 2 - 1] + xs[n / 2]) / 2 }
}

fn median_u64(mut xs: Vec<u64>) -> u64 {
    xs.sort_unstable();
    let n = xs.len();
    if n % 2 == 1 { xs[n / 2] } else { (xs[n / 2 - 1] + xs[n / 2]) / 2 }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let out_path = args.get(1).map(|s| s.as_str()).unwrap_or("results/measurements.json");

    let bits_list = [16u32, 18, 20];
    let instances_per_bit = 4usize;
    let streams = [("A", 2026122201u64), ("A_prime", 2026122299u64)];

    let t_total = Instant::now();
    let mut records = Vec::new();
    let mut total_solves = 0usize;
    let mut total_verified = 0usize;

    for &(stream_name, seed) in &streams {
        let mut rng = Rng::new(seed);
        for &bits in &bits_list {
            for inst in 0..instances_per_bit {
                let (curve, g, q, k_true) = find_instance(bits, &mut rng);
                let m = ((curve.p as f64).cbrt() * 2.0).ceil() as usize;
                let shift_seed = seed ^ ((bits as u64) << 32) ^ ((inst as u64) << 16) ^ 0x1357_9BDF;

                let r_ec = solve_s3_ec_add_hash(&curve, g, q, m, shift_seed);
                let r_quad = solve_s3_semaev_quad(&curve, g, q, m, shift_seed);
                let r_mitm = solve_s3_mitm_join(&curve, g, q, m, shift_seed);
                let r_rho = solve_cyclefree_pollard_rho(&curve, g, q, shift_seed, bits);

                for r in [&r_ec, &r_quad, &r_mitm, &r_rho] {
                    total_solves += 1;
                    if r.verified && r.recovered_k == Some(k_true) {
                        total_verified += 1;
                    }
                    let rels_per_sec = if r.wall_ns > 0 {
                        (r.relations as f64) / (r.wall_ns as f64 * 1e-9)
                    } else {
                        0.0
                    };
                    records.push(format!(
                        "    {{\"stream\":\"{}\",\"bits\":{},\"instance\":{},\"p\":{},\"a\":{},\"b\":{},\"n\":{},\"fb_size\":{},\"arm\":\"{}\",\"wall_ns\":{},\"muls\":{},\"sqrs\":{},\"invs\":{},\"adds\":{},\"probes\":{},\"ops30\":{},\"relations\":{},\"rels_per_sec\":{:.2},\"verified\":{}}}",
                        stream_name,
                        bits,
                        inst,
                        curve.p,
                        curve.a,
                        curve.b,
                        curve.n,
                        m,
                        r.arm,
                        r.wall_ns,
                        r.ops.muls,
                        r.ops.sqrs,
                        r.ops.invs,
                        r.ops.adds,
                        r.ops.probes,
                        r.ops.ops30(),
                        r.relations,
                        rels_per_sec,
                        r.verified && r.recovered_k == Some(k_true)
                    ));
                }
            }
        }
    }

    let elapsed_s = t_total.elapsed().as_secs_f64();

    // Build summary aggregates per (stream, bits, arm)
    let mut summary_entries = Vec::new();
    let arms = ["s3_ec_add_hash", "s3_semaev_quad", "s3_mitm_join", "cyclefree_pollard_rho"];
    for &(stream_name, _) in &streams {
        for &bits in &bits_list {
            for &arm in &arms {
                let mut walls = Vec::new();
                let mut opss = Vec::new();
                let mut relps = Vec::new();
                let mut ver_cnt = 0usize;
                for rec in &records {
                    if rec.contains(&format!("\"stream\":\"{}\"", stream_name))
                        && rec.contains(&format!("\"bits\":{},", bits))
                        && rec.contains(&format!("\"arm\":\"{}\"", arm))
                    {
                        let extract_u128 = |key: &str| -> u128 {
                            let pat = format!("\"{}\":", key);
                            let idx = rec.find(&pat).unwrap() + pat.len();
                            let rest = &rec[idx..];
                            let end = rest.find(',').or_else(|| rest.find('}')).unwrap();
                            rest[..end].parse::<u128>().unwrap()
                        };
                        let extract_f64 = |key: &str| -> f64 {
                            let pat = format!("\"{}\":", key);
                            let idx = rec.find(&pat).unwrap() + pat.len();
                            let rest = &rec[idx..];
                            let end = rest.find(',').or_else(|| rest.find('}')).unwrap();
                            rest[..end].parse::<f64>().unwrap()
                        };
                        walls.push(extract_u128("wall_ns"));
                        opss.push(extract_u128("ops30") as u64);
                        relps.push(extract_f64("rels_per_sec"));
                        if rec.contains("\"verified\":true") {
                            ver_cnt += 1;
                        }
                    }
                }
                relps.sort_by(|a, b| a.partial_cmp(b).unwrap());
                let med_rp = (relps[1] + relps[2]) * 0.5;
                summary_entries.push(format!(
                    "    {{\"stream\":\"{}\",\"bits\":{},\"arm\":\"{}\",\"median_wall_ns\":{},\"median_ops30\":{},\"median_rels_per_sec\":{:.2},\"verified\":{},\"total\":{}}}",
                    stream_name,
                    bits,
                    arm,
                    median_u128(walls),
                    median_u64(opss),
                    med_rp,
                    ver_cnt,
                    instances_per_bit
                ));
            }
        }
    }

    let json = format!(
        "{{\n  \"study_id\": \"S3-BATCH-ROOT-VS-MITM-20261222\",\n  \"total_solves\": {},\n  \"total_verified\": {},\n  \"elapsed_s\": {:.4},\n  \"batch_size\": {},\n  \"rho_width\": {},\n  \"summary\": [\n{}\n  ],\n  \"records\": [\n{}\n  ]\n}}\n",
        total_solves,
        total_verified,
        elapsed_s,
        BATCH_SIZE,
        RHO_WIDTH,
        summary_entries.join(",\n"),
        records.join(",\n")
    );

    if let Some(parent) = std::path::Path::new(out_path).parent() {
        let _ = fs::create_dir_all(parent);
    }
    fs::write(out_path, json).expect("failed to write measurements json");
    println!(
        "Wrote {} ({}/{} verified, {:.3}s)",
        out_path, total_verified, total_solves, elapsed_s
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn s3_polynomial_matches_ec_add() {
        let mut rng = Rng::new(42);
        let (curve, g, _q, _k) = find_instance(14, &mut rng);
        let p1 = curve.mul_raw(3, g);
        let p2 = curve.mul_raw(7, g);
        let Pt::Aff(x1, y1) = p1 else { panic!() };
        let Pt::Aff(x2, y2) = p2 else { panic!() };
        let Pt::Aff(x_plus, _) = curve.add_raw(p1, p2) else { panic!() };
        let Pt::Aff(x_minus, _) = curve.add_raw(p1, curve.neg(p2)) else { panic!() };
        let p = curve.p;
        let a = curve.a;
        let b = curve.b;

        let dx = fsub_raw(x1, x2, p);
        let a_c = fmul_raw(dx, dx, p);
        let xsum = fadd_raw(x1, x2, p);
        let xprod = fmul_raw(x1, x2, p);
        let b_c = fneg(
            fmul_raw(2, fadd_raw(fmul_raw(xsum, fadd_raw(xprod, a, p), p), fmul_raw(2, b, p), p), p),
            p,
        );
        let c_c = fsub_raw(
            fmul_raw(fsub_raw(xprod, a, p), fsub_raw(xprod, a, p), p),
            fmul_raw(fmul_raw(4, b, p), xsum, p),
            p,
        );

        let eval = |x: u64| {
            fadd_raw(
                fadd_raw(fmul_raw(a_c, fmul_raw(x, x, p), p), fmul_raw(b_c, x, p), p),
                c_c,
                p,
            )
        };
        assert_eq!(eval(x_plus), 0);
        assert_eq!(eval(x_minus), 0);

        let disc = fsub_raw(fmul_raw(b_c, b_c, p), fmul_raw(4, fmul_raw(a_c, c_c, p), p), p);
        let expected = fmul_raw(16, fmul_raw(fmul_raw(y1, y1, p), fmul_raw(y2, y2, p), p), p);
        assert_eq!(disc, expected);
    }

    #[test]
    fn all_four_arms_solve_12bit_instance() {
        let mut rng = Rng::new(777);
        let (curve, g, q, k_true) = find_instance(12, &mut rng);
        let m = ((curve.p as f64).cbrt() * 2.0).ceil() as usize;
        let r1 = solve_s3_ec_add_hash(&curve, g, q, m, 999);
        let r2 = solve_s3_semaev_quad(&curve, g, q, m, 999);
        let r3 = solve_s3_mitm_join(&curve, g, q, m, 999);
        let r4 = solve_cyclefree_pollard_rho(&curve, g, q, 999, 12);
        for r in [r1, r2, r3, r4] {
            assert!(r.verified, "{} failed verification", r.arm);
            assert_eq!(r.recovered_k, Some(k_true), "{} recovered wrong k", r.arm);
        }
    }

    #[test]
    fn batch_inv_matches_scalar_inv() {
        let p = 65521u64;
        let xs = [1u64, 2, 3, 17, 1234, 65520, 42, 0, 99];
        let mut out = [0u64; 9];
        let mut pref = [0u64; 9];
        let mut ops = Ops::default();
        batch_inv(&xs, &mut out, &mut pref, p, &mut ops);
        for (i, &x) in xs.iter().enumerate() {
            if x == 0 {
                assert_eq!(out[i], 0);
            } else {
                assert_eq!(fmul_raw(x, out[i], p), 1);
            }
        }
        assert_eq!(ops.invs, 1);
    }
}
