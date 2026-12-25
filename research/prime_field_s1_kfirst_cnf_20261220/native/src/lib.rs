#![forbid(unsafe_code)]

use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::PathBuf;
use std::process::Command;
use std::time::Instant;

pub const ROOT_SEED: u64 = 2026122011;
pub const PRIMES: [u64; 2] = [257, 641];
pub const BIT_LENGTHS: [usize; 4] = [6, 8, 10, 12];
pub const SEEDS_PER_CELL: u64 = 3;
pub const TIMEOUT_SECS: u64 = 30;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Arm {
    Free,
    Shadow,
    Ordered,
    StagedJ0,
    StagedJHalf,
}

impl Arm {
    pub const ALL: [Arm; 5] = [
        Arm::Free,
        Arm::Shadow,
        Arm::Ordered,
        Arm::StagedJ0,
        Arm::StagedJHalf,
    ];

    pub fn as_str(self) -> &'static str {
        match self {
            Arm::Free => "free",
            Arm::Shadow => "shadow",
            Arm::Ordered => "ordered",
            Arm::StagedJ0 => "staged_j0",
            Arm::StagedJHalf => "staged_jhalf",
        }
    }

    pub fn parse(s: &str) -> Option<Self> {
        match s {
            "free" => Some(Arm::Free),
            "shadow" => Some(Arm::Shadow),
            "ordered" => Some(Arm::Ordered),
            "staged_j0" => Some(Arm::StagedJ0),
            "staged_jhalf" => Some(Arm::StagedJHalf),
            _ => None,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Solver {
    Cadical,
    Kissat,
}

impl Solver {
    pub const ALL: [Solver; 2] = [Solver::Cadical, Solver::Kissat];

    pub fn as_str(self) -> &'static str {
        match self {
            Solver::Cadical => "cadical",
            Solver::Kissat => "kissat",
        }
    }

    pub fn parse(s: &str) -> Option<Self> {
        match s {
            "cadical" => Some(Solver::Cadical),
            "kissat" => Some(Solver::Kissat),
            _ => None,
        }
    }
}

pub fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = x;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    (a + b) % p
}

pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    (a + p - (b % p)) % p
}

pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn inv_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        None
    } else {
        Some(pow_mod(a, p - 2, p))
    }
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut d = 5u64;
    while d * d <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub generator: (u64, u64),
}

impl Curve {
    pub fn bit_width(self) -> usize {
        (64 - (self.p - 1).leading_zeros()) as usize
    }

    pub fn is_on_curve(self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn add(self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mul_mod(2, y1, self.p);
                    let Some(inv) = inv_mod(den, self.p) else {
                        return Point::Inf;
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(
                        sub_mod(mul_mod(lam, lam, self.p), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let dy = sub_mod(y2, y1, self.p);
                    let dx = sub_mod(x2, x1, self.p);
                    let inv = inv_mod(dx, self.p).expect("dx != 0 mod prime p");
                    let lam = mul_mod(dy, inv, self.p);
                    let x3 = sub_mod(
                        sub_mod(mul_mod(lam, lam, self.p), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(self, mut base: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn select_for_prime(p: u64) -> Self {
        for a in 1..p {
            for b in 1..p {
                let disc = add_mod(
                    mul_mod(4, mul_mod(a, mul_mod(a, a, p), p), p),
                    mul_mod(27, mul_mod(b, b, p), p),
                    p,
                );
                if disc == 0 {
                    continue;
                }
                let mut count = 1u64;
                let mut first_gen = None;
                for x in 0..p {
                    let rhs = add_mod(
                        add_mod(mul_mod(x, mul_mod(x, x, p), p), mul_mod(a, x, p), p),
                        b,
                        p,
                    );
                    if rhs == 0 {
                        count += 1;
                    } else if pow_mod(rhs, (p - 1) / 2, p) == 1 {
                        count += 2;
                        if first_gen.is_none() {
                            for y in 1..p {
                                if mul_mod(y, y, p) == rhs {
                                    first_gen = Some((x, y));
                                    break;
                                }
                            }
                        }
                    }
                }
                if is_prime(count) {
                    if let Some(g) = first_gen {
                        let c = Curve {
                            p,
                            a,
                            b,
                            order: count,
                            generator: g,
                        };
                        debug_assert!(c.is_on_curve(Point::Affine(g.0, g.1)));
                        debug_assert_eq!(c.scalar_mul(Point::Affine(g.0, g.1), count), Point::Inf);
                        return c;
                    }
                }
            }
        }
        panic!("no prime-order curve found for p={p}");
    }
}

#[derive(Clone, Debug)]
pub struct Instance {
    pub curve: Curve,
    pub bits: usize,
    pub seed_idx: u64,
    pub planted_k: u64,
    pub offset_c0: u64,
    pub r0: (u64, u64),
    pub base_powers: Vec<(u64, u64)>,
    pub target_q: Point,
    pub shifted_target: (u64, u64),
}

impl Instance {
    pub fn generate(p: u64, bits: usize, seed_idx: u64) -> Self {
        let curve = Curve::select_for_prime(p);
        let g = Point::Affine(curve.generator.0, curve.generator.1);
        let mut base_powers = Vec::with_capacity(bits);
        let mut cur = g;
        for _ in 0..bits {
            let Point::Affine(x, y) = cur else {
                panic!("2^i G hit infinity");
            };
            base_powers.push((x, y));
            cur = curve.add(cur, cur);
        }

        let mut state = ROOT_SEED ^ (p << 32) ^ ((bits as u64) << 16) ^ seed_idx;
        let mask = (1u64 << bits) - 1;
        state = splitmix64(state);
        let planted_k = (state % mask) + 1;

        let mut offset_c0 = 0u64;
        let mut r0 = (0u64, 0u64);
        let mut shifted_target = (0u64, 0u64);
        for _attempt in 0..10_000 {
            state = splitmix64(state);
            let cand_c0 = (state % (curve.order - 1)) + 1;
            let Point::Affine(rx, ry) = curve.scalar_mul(g, cand_c0) else {
                continue;
            };
            let mut acc = Point::Affine(rx, ry);
            let mut ok = true;
            for (i, &(px, py)) in base_powers.iter().enumerate() {
                if (planted_k >> i) & 1 == 1 {
                    let Point::Affine(ax, _) = acc else {
                        ok = false;
                        break;
                    };
                    if ax == px {
                        ok = false;
                        break;
                    }
                    acc = curve.add(acc, Point::Affine(px, py));
                    if matches!(acc, Point::Inf) {
                        ok = false;
                        break;
                    }
                }
            }
            if ok {
                if let Point::Affine(qx, qy) = acc {
                    offset_c0 = cand_c0;
                    r0 = (rx, ry);
                    shifted_target = (qx, qy);
                    break;
                }
            }
        }
        assert!(offset_c0 != 0, "failed to find admissible offset c0");
        let target_q = curve.scalar_mul(g, planted_k);
        assert_eq!(
            curve.add(Point::Affine(r0.0, r0.1), target_q),
            Point::Affine(shifted_target.0, shifted_target.1)
        );
        Instance {
            curve,
            bits,
            seed_idx,
            planted_k,
            offset_c0,
            r0,
            base_powers,
            target_q,
            shifted_target,
        }
    }

    pub fn verify_scalar(&self, k_hat: u64) -> bool {
        let g = Point::Affine(self.curve.generator.0, self.curve.generator.1);
        let q_hat = self.curve.scalar_mul(g, k_hat);
        let shifted = self.curve.add(Point::Affine(self.r0.0, self.r0.1), q_hat);
        q_hat == self.target_q && shifted == Point::Affine(self.shifted_target.0, self.shifted_target.1)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Wire {
    Const(bool),
    Var(i32),
}

impl Wire {
    fn not(self) -> Self {
        match self {
            Wire::Const(b) => Wire::Const(!b),
            Wire::Var(v) => Wire::Var(-v),
        }
    }
}

struct CnfBuilder {
    num_vars: i32,
    clauses: Vec<Vec<i32>>,
}

impl CnfBuilder {
    fn new() -> Self {
        Self {
            num_vars: 0,
            clauses: Vec::new(),
        }
    }

    fn fresh_var(&mut self) -> Wire {
        self.num_vars += 1;
        Wire::Var(self.num_vars)
    }

    fn fresh_bits(&mut self, w: usize) -> Vec<Wire> {
        (0..w).map(|_| self.fresh_var()).collect()
    }

    fn const_bits(val: u64, w: usize) -> Vec<Wire> {
        (0..w).map(|i| Wire::Const(((val >> i) & 1) == 1)).collect()
    }

    fn add_clause_wires(&mut self, lits: &[Wire]) {
        let mut out = Vec::with_capacity(lits.len());
        for &w in lits {
            match w {
                Wire::Const(true) => return,
                Wire::Const(false) => {}
                Wire::Var(v) => out.push(v),
            }
        }
        self.clauses.push(out);
    }

    fn assert_true(&mut self, w: Wire) {
        self.add_clause_wires(&[w]);
    }

    fn assert_eq(&mut self, a: Wire, b: Wire) {
        self.add_clause_wires(&[a.not(), b]);
        self.add_clause_wires(&[a, b.not()]);
    }

    fn assert_eq_bits(&mut self, a: &[Wire], b: &[Wire]) {
        assert_eq!(a.len(), b.len());
        for (&x, &y) in a.iter().zip(b.iter()) {
            self.assert_eq(x, y);
        }
    }

    fn and(&mut self, a: Wire, b: Wire) -> Wire {
        match (a, b) {
            (Wire::Const(false), _) | (_, Wire::Const(false)) => Wire::Const(false),
            (Wire::Const(true), x) | (x, Wire::Const(true)) => x,
            _ => {
                let out = self.fresh_var();
                self.add_clause_wires(&[out.not(), a]);
                self.add_clause_wires(&[out.not(), b]);
                self.add_clause_wires(&[out, a.not(), b.not()]);
                out
            }
        }
    }

    fn or(&mut self, a: Wire, b: Wire) -> Wire {
        match (a, b) {
            (Wire::Const(true), _) | (_, Wire::Const(true)) => Wire::Const(true),
            (Wire::Const(false), x) | (x, Wire::Const(false)) => x,
            _ => {
                let out = self.fresh_var();
                self.add_clause_wires(&[out, a.not()]);
                self.add_clause_wires(&[out, b.not()]);
                self.add_clause_wires(&[out.not(), a, b]);
                out
            }
        }
    }

    fn xor(&mut self, a: Wire, b: Wire) -> Wire {
        match (a, b) {
            (Wire::Const(false), x) | (x, Wire::Const(false)) => x,
            (Wire::Const(true), x) | (x, Wire::Const(true)) => x.not(),
            _ => {
                let out = self.fresh_var();
                self.add_clause_wires(&[out.not(), a, b]);
                self.add_clause_wires(&[out.not(), a.not(), b.not()]);
                self.add_clause_wires(&[out, a.not(), b]);
                self.add_clause_wires(&[out, a, b.not()]);
                out
            }
        }
    }

    fn ite(&mut self, sel: Wire, t: Wire, f: Wire) -> Wire {
        if t == f {
            return t;
        }
        match sel {
            Wire::Const(true) => t,
            Wire::Const(false) => f,
            _ => {
                let out = self.fresh_var();
                self.add_clause_wires(&[sel.not(), t.not(), out]);
                self.add_clause_wires(&[sel.not(), t, out.not()]);
                self.add_clause_wires(&[sel, f.not(), out]);
                self.add_clause_wires(&[sel, f, out.not()]);
                out
            }
        }
    }

    fn ite_bits(&mut self, sel: Wire, t: &[Wire], f: &[Wire]) -> Vec<Wire> {
        assert_eq!(t.len(), f.len());
        t.iter()
            .zip(f.iter())
            .map(|(&tw, &fw)| self.ite(sel, tw, fw))
            .collect()
    }

    fn full_adder(&mut self, a: Wire, b: Wire, cin: Wire) -> (Wire, Wire) {
        let axb = self.xor(a, b);
        let sum = self.xor(axb, cin);
        let ab = self.and(a, b);
        let c_axb = self.and(cin, axb);
        let cout = self.or(ab, c_axb);
        (sum, cout)
    }

    fn add_bits(&mut self, a: &[Wire], b: &[Wire]) -> (Vec<Wire>, Wire) {
        assert_eq!(a.len(), b.len());
        let mut out = Vec::with_capacity(a.len());
        let mut carry = Wire::Const(false);
        for (&x, &y) in a.iter().zip(b.iter()) {
            let (s, c) = self.full_adder(x, y, carry);
            out.push(s);
            carry = c;
        }
        (out, carry)
    }

    fn sub_bits(&mut self, a: &[Wire], b: &[Wire]) -> (Vec<Wire>, Wire) {
        assert_eq!(a.len(), b.len());
        let mut out = Vec::with_capacity(a.len());
        let mut borrow = Wire::Const(false);
        for (&x, &y) in a.iter().zip(b.iter()) {
            let axb = self.xor(x, y);
            let diff = self.xor(axb, borrow);
            let nx = x.not();
            let b1 = self.and(nx, y);
            let b2 = self.and(axb.not(), borrow);
            let next_borrow = self.or(b1, b2);
            out.push(diff);
            borrow = next_borrow;
        }
        (out, borrow)
    }

    fn assert_lt_const(&mut self, x: &[Wire], bound: u64) {
        let mut eq_prefix = Wire::Const(true);
        for i in (0..x.len()).rev() {
            let b_bit = ((bound >> i) & 1) == 1;
            if !b_bit {
                self.add_clause_wires(&[eq_prefix.not(), x[i].not()]);
            } else {
                eq_prefix = self.and(eq_prefix, x[i]);
            }
        }
        self.assert_true(eq_prefix.not());
    }

    fn mod_add(&mut self, a: &[Wire], b: &[Wire], p: u64) -> Vec<Wire> {
        let w = a.len();
        let (mut sum, carry) = self.add_bits(a, b);
        sum.push(carry);
        let p_bits = Self::const_bits(p, w + 1);
        let (diff, borrow) = self.sub_bits(&sum, &p_bits);
        self.ite_bits(borrow, &sum[..w], &diff[..w])
    }

    fn mod_sub(&mut self, a: &[Wire], b: &[Wire], p: u64) -> Vec<Wire> {
        let w = a.len();
        let (diff, borrow) = self.sub_bits(a, b);
        let p_bits = Self::const_bits(p, w);
        let (diff_plus_p, _) = self.add_bits(&diff, &p_bits);
        self.ite_bits(borrow, &diff_plus_p, &diff)
    }

    fn mod_double(&mut self, a: &[Wire], p: u64) -> Vec<Wire> {
        let w = a.len();
        let mut shifted = Vec::with_capacity(w + 1);
        shifted.push(Wire::Const(false));
        shifted.extend_from_slice(a);
        let p_bits = Self::const_bits(p, w + 1);
        let (diff, borrow) = self.sub_bits(&shifted, &p_bits);
        self.ite_bits(borrow, &shifted[..w], &diff[..w])
    }

    fn mod_mul(&mut self, a: &[Wire], b: &[Wire], p: u64) -> Vec<Wire> {
        let w = a.len();
        let mut acc = vec![Wire::Const(false); w];
        for &bi in b.iter().rev() {
            let doubled = self.mod_double(&acc, p);
            let masked: Vec<Wire> = a.iter().map(|&aj| self.and(aj, bi)).collect();
            acc = self.mod_add(&doubled, &masked, p);
        }
        acc
    }

    fn mod_inv_gated(&mut self, dx: &[Wire], active: Wire, p: u64) -> Vec<Wire> {
        let w = dx.len();
        let inv = self.fresh_bits(w);
        self.assert_lt_const(&inv, p);
        for &bit in &inv {
            self.add_clause_wires(&[active, bit.not()]);
        }
        let prod = self.mod_mul(dx, &inv, p);
        self.add_clause_wires(&[active.not(), prod[0]]);
        for &bit in &prod[1..] {
            self.add_clause_wires(&[active.not(), bit.not()]);
        }
        inv
    }
}

pub struct EncodedCnf {
    pub num_vars: i32,
    pub clauses: Vec<Vec<i32>>,
    pub k_vars: Vec<i32>,
}

impl EncodedCnf {
    pub fn to_dimacs(&self) -> String {
        let mut s = String::with_capacity(self.clauses.len() * 16 + 64);
        let _ = writeln!(s, "p cnf {} {}", self.num_vars, self.clauses.len());
        for cl in &self.clauses {
            for &lit in cl {
                let _ = write!(s, "{lit} ");
            }
            s.push_str("0\n");
        }
        s
    }
}

pub fn build_cnf(inst: &Instance, arm: Arm) -> EncodedCnf {
    let p = inst.curve.p;
    let w = inst.curve.bit_width();
    let mut b = CnfBuilder::new();

    let k_wires: Vec<Wire> = (0..inst.bits).map(|_| b.fresh_var()).collect();
    let k_vars_shadow: Vec<i32> = k_wires
        .iter()
        .map(|wire| match *wire {
            Wire::Var(v) => v,
            Wire::Const(_) => unreachable!(),
        })
        .collect();

    let mut acc_x = CnfBuilder::const_bits(inst.r0.0, w);
    let mut acc_y = CnfBuilder::const_bits(inst.r0.1, w);
    let mut step_coords: Vec<(Vec<Wire>, Vec<Wire>)> = Vec::with_capacity(inst.bits);

    for (i, &k_wire) in k_wires.iter().enumerate() {
        let (px_val, py_val) = inst.base_powers[i];
        let px = CnfBuilder::const_bits(px_val, w);
        let py = CnfBuilder::const_bits(py_val, w);

        let dx = b.mod_sub(&px, &acc_x, p);
        let dy = b.mod_sub(&py, &acc_y, p);
        let inv_dx = b.mod_inv_gated(&dx, k_wire, p);
        let lam = b.mod_mul(&dy, &inv_dx, p);
        let lam2 = b.mod_mul(&lam, &lam, p);
        let t1 = b.mod_sub(&lam2, &acc_x, p);
        let x_add = b.mod_sub(&t1, &px, p);
        let x1_minus_x3 = b.mod_sub(&acc_x, &x_add, p);
        let lam_dx3 = b.mod_mul(&lam, &x1_minus_x3, p);
        let y_add = b.mod_sub(&lam_dx3, &acc_y, p);

        let next_x = b.ite_bits(k_wire, &x_add, &acc_x);
        let next_y = b.ite_bits(k_wire, &y_add, &acc_y);
        step_coords.push((next_x.clone(), next_y.clone()));
        acc_x = next_x;
        acc_y = next_y;
    }

    let qx_bits = CnfBuilder::const_bits(inst.shifted_target.0, w);
    let qy_bits = CnfBuilder::const_bits(inst.shifted_target.1, w);
    b.assert_eq_bits(&acc_x, &qx_bits);
    b.assert_eq_bits(&acc_y, &qy_bits);

    match arm {
        Arm::Shadow | Arm::StagedJ0 => EncodedCnf {
            num_vars: b.num_vars,
            clauses: b.clauses,
            k_vars: k_vars_shadow,
        },
        Arm::StagedJHalf => {
            let j = inst.bits / 2;
            for (i, &k_wire) in k_wires.iter().enumerate().skip(inst.bits - j) {
                let bit = ((inst.planted_k >> i) & 1) == 1;
                let w_lit = if bit { k_wire } else { k_wire.not() };
                b.assert_true(w_lit);
            }
            EncodedCnf {
                num_vars: b.num_vars,
                clauses: b.clauses,
                k_vars: k_vars_shadow,
            }
        }
        Arm::Ordered => {
            // Direct binary clauses linking k_0 to Acc_1 coordinates.
            let p0 = Point::Affine(inst.base_powers[0].0, inst.base_powers[0].1);
            let r0_pt = Point::Affine(inst.r0.0, inst.r0.1);
            let (ref x1_wires, ref y1_wires) = step_coords[0];
            for k0 in 0..=1u64 {
                let pt = if k0 == 0 {
                    r0_pt
                } else {
                    inst.curve.add(r0_pt, p0)
                };
                if let Point::Affine(vx, vy) = pt {
                    let guard = if k0 == 0 { k_wires[0] } else { k_wires[0].not() };
                    for bit_idx in 0..w {
                        let xb = ((vx >> bit_idx) & 1) == 1;
                        let yb = ((vy >> bit_idx) & 1) == 1;
                        b.add_clause_wires(&[
                            guard,
                            if xb {
                                x1_wires[bit_idx]
                            } else {
                                x1_wires[bit_idx].not()
                            },
                        ]);
                        b.add_clause_wires(&[
                            guard,
                            if yb {
                                y1_wires[bit_idx]
                            } else {
                                y1_wires[bit_idx].not()
                            },
                        ]);
                    }
                }
            }
            // Direct ternary clauses linking (k_0, k_1) to Acc_2 coordinates.
            if inst.bits >= 2 {
                let p1 = Point::Affine(inst.base_powers[1].0, inst.base_powers[1].1);
                let (ref x2_wires, ref y2_wires) = step_coords[1];
                for k0 in 0..=1u64 {
                    for k1 in 0..=1u64 {
                        let mut pt = r0_pt;
                        if k0 == 1 {
                            pt = inst.curve.add(pt, p0);
                        }
                        if k1 == 1 {
                            pt = inst.curve.add(pt, p1);
                        }
                        if let Point::Affine(vx, vy) = pt {
                            let g0 = if k0 == 0 { k_wires[0] } else { k_wires[0].not() };
                            let g1 = if k1 == 0 { k_wires[1] } else { k_wires[1].not() };
                            for bit_idx in 0..w {
                                let xb = ((vx >> bit_idx) & 1) == 1;
                                let yb = ((vy >> bit_idx) & 1) == 1;
                                b.add_clause_wires(&[
                                    g0,
                                    g1,
                                    if xb {
                                        x2_wires[bit_idx]
                                    } else {
                                        x2_wires[bit_idx].not()
                                    },
                                ]);
                                b.add_clause_wires(&[
                                    g0,
                                    g1,
                                    if yb {
                                        y2_wires[bit_idx]
                                    } else {
                                        y2_wires[bit_idx].not()
                                    },
                                ]);
                            }
                        }
                    }
                }
            }
            EncodedCnf {
                num_vars: b.num_vars,
                clauses: b.clauses,
                k_vars: k_vars_shadow,
            }
        }
        Arm::Free => {
            // Logically identical CNF with reversed variable numbering (k placed last)
            // and reversed clause order (non-k-first standard baseline).
            let n = b.num_vars;
            let remap = |lit: i32| -> i32 {
                let sign = if lit < 0 { -1 } else { 1 };
                let v = lit.abs();
                sign * (n - v + 1)
            };
            let mut clauses: Vec<Vec<i32>> = b
                .clauses
                .into_iter()
                .rev()
                .map(|cl| cl.into_iter().map(remap).collect())
                .collect();
            // Ensure deterministic non-empty clause vector.
            clauses.shrink_to_fit();
            let k_vars = k_vars_shadow.into_iter().map(remap).collect();
            EncodedCnf {
                num_vars: n,
                clauses,
                k_vars,
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct SolveOutcome {
    pub prime: u64,
    pub bits: usize,
    pub seed_idx: u64,
    pub arm: Arm,
    pub solver: Solver,
    pub num_vars: i32,
    pub num_clauses: usize,
    pub status: String,
    pub conflicts: u64,
    pub decisions: u64,
    pub propagations: u64,
    pub wall_ms: u64,
    pub planted_k: u64,
    pub recovered_k: Option<u64>,
    pub verified: bool,
}

pub fn solve_instance(
    inst: &Instance,
    arm: Arm,
    solver: Solver,
    timeout_secs: u64,
    tag: &str,
) -> SolveOutcome {
    let cnf = build_cnf(inst, arm);
    let dimacs = cnf.to_dimacs();
    let tmp_path: PathBuf = std::env::temp_dir().join(format!(
        "s1_kfirst_{}_{}_p{}_b{}_s{}_{}_{}.cnf",
        std::process::id(),
        tag,
        inst.curve.p,
        inst.bits,
        inst.seed_idx,
        arm.as_str(),
        solver.as_str()
    ));
    fs::write(&tmp_path, dimacs).expect("write temp cnf");

    let start = Instant::now();
    let output = match solver {
        Solver::Cadical => Command::new("/usr/bin/cadical")
            .arg("-t")
            .arg(timeout_secs.to_string())
            .arg(&tmp_path)
            .output()
            .expect("invoke cadical"),
        Solver::Kissat => Command::new("/usr/bin/kissat")
            .arg(format!("--time={timeout_secs}"))
            .arg(&tmp_path)
            .output()
            .expect("invoke kissat"),
    };
    let wall_ms = start.elapsed().as_millis() as u64;
    let _ = fs::remove_file(&tmp_path);

    let stdout = String::from_utf8_lossy(&output.stdout);
    let mut status = "UNKNOWN".to_string();
    let mut conflicts = 0u64;
    let mut decisions = 0u64;
    let mut propagations = 0u64;
    let mut assign = vec![false; (cnf.num_vars + 1) as usize];
    let mut seen_model = false;

    for line in stdout.lines() {
        let trimmed = line.trim();
        if let Some(rest) = trimmed.strip_prefix("s ") {
            status = rest.trim().to_string();
        } else if let Some(rest) = trimmed.strip_prefix("v ") {
            seen_model = true;
            for tok in rest.split_whitespace() {
                if let Ok(lit) = tok.parse::<i32>() {
                    if lit == 0 {
                        continue;
                    }
                    let v = lit.unsigned_abs() as usize;
                    if v < assign.len() {
                        assign[v] = lit > 0;
                    }
                }
            }
        } else if let Some(rest) = trimmed.strip_prefix("c conflicts:") {
            if let Some(tok) = rest.split_whitespace().next() {
                if let Ok(val) = tok.parse::<u64>() {
                    conflicts = val;
                }
            }
        } else if let Some(rest) = trimmed.strip_prefix("c decisions:") {
            if let Some(tok) = rest.split_whitespace().next() {
                if let Ok(val) = tok.parse::<u64>() {
                    decisions = val;
                }
            }
        } else if let Some(rest) = trimmed.strip_prefix("c propagations:") {
            if let Some(tok) = rest.split_whitespace().next() {
                if let Ok(val) = tok.parse::<u64>() {
                    propagations = val;
                }
            }
        }
    }

    let (recovered_k, verified) = if status == "SATISFIABLE" && seen_model {
        let mut k_hat = 0u64;
        for (i, &kv) in cnf.k_vars.iter().enumerate() {
            if assign[kv as usize] {
                k_hat |= 1u64 << i;
            }
        }
        let ok = inst.verify_scalar(k_hat);
        (Some(k_hat), ok)
    } else {
        (None, false)
    };

    SolveOutcome {
        prime: inst.curve.p,
        bits: inst.bits,
        seed_idx: inst.seed_idx,
        arm,
        solver,
        num_vars: cnf.num_vars,
        num_clauses: cnf.clauses.len(),
        status,
        conflicts,
        decisions,
        propagations,
        wall_ms,
        planted_k: inst.planted_k,
        recovered_k,
        verified,
    }
}

pub fn median_u64(vals: &[u64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    let mut s = vals.to_vec();
    s.sort_unstable();
    let n = s.len();
    if n % 2 == 1 {
        s[n / 2] as f64
    } else {
        (s[n / 2 - 1] as f64 + s[n / 2] as f64) * 0.5
    }
}

pub fn ols_slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if xs.len() < 2 {
        return (0.0, 0.0);
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        num += dx * (y - my);
        den += dx * dx;
    }
    if den == 0.0 {
        return (0.0, my);
    }
    let slope = num / den;
    let intercept = my - slope * mx;
    (slope, intercept)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn prime_curves_are_valid_and_prime_order() {
        for &p in &PRIMES {
            let c = Curve::select_for_prime(p);
            assert!(is_prime(c.order));
            let g = Point::Affine(c.generator.0, c.generator.1);
            assert!(c.is_on_curve(g));
            assert_eq!(c.scalar_mul(g, c.order), Point::Inf);
            assert_ne!(c.scalar_mul(g, c.order - 1), Point::Inf);
        }
    }

    #[test]
    fn tiny_instance_solves_and_verifies_all_arms_both_solvers() {
        let inst = Instance::generate(257, 4, 0);
        for &arm in &Arm::ALL {
            for &solver in &Solver::ALL {
                let out = solve_instance(&inst, arm, solver, 10, "unit");
                assert_eq!(out.status, "SATISFIABLE", "failed {arm:?} {solver:?}");
                assert!(out.verified, "verification failed {arm:?} {solver:?}");
                let k_hat = out.recovered_k.expect("recovered k");
                assert!(inst.verify_scalar(k_hat));
            }
        }
    }

    #[test]
    fn free_and_shadow_have_identical_size() {
        let inst = Instance::generate(257, 6, 0);
        let c_free = build_cnf(&inst, Arm::Free);
        let c_shadow = build_cnf(&inst, Arm::Shadow);
        assert_eq!(c_free.num_vars, c_shadow.num_vars);
        assert_eq!(c_free.clauses.len(), c_shadow.clauses.len());
        let c_ord = build_cnf(&inst, Arm::Ordered);
        assert!(c_ord.clauses.len() > c_shadow.clauses.len());
    }
}
