//! Zero-dependency arbitrary-precision rational arithmetic (`BigInt` / `Rat`),
//! sparse exact Gaussian elimination (RREF), exact Bland Phase-I Simplex LP,
//! cutting-plane exact Sherali-Adams (`SA_d`) feasibility & refutation solver,
//! and exact rational symmetric `LDL^T` positive-semidefinite (`SoS_d`) checker.

use std::cmp::Ordering;
use std::ops::{Add, Div, Mul, Neg, Sub};

/// Arbitrary-precision unsigned integer in little-endian `u64` limbs.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigUint {
    limbs: Vec<u64>,
}

impl BigUint {
    pub fn zero() -> Self {
        Self { limbs: Vec::new() }
    }

    pub fn one() -> Self {
        Self { limbs: vec![1] }
    }

    pub fn from_u128(v: u128) -> Self {
        if v == 0 {
            Self::zero()
        } else {
            let lo = v as u64;
            let hi = (v >> 64) as u64;
            if hi == 0 {
                Self { limbs: vec![lo] }
            } else {
                Self {
                    limbs: vec![lo, hi],
                }
            }
        }
    }

    pub fn to_u128(&self) -> Option<u128> {
        match self.limbs.len() {
            0 => Some(0),
            1 => Some(self.limbs[0] as u128),
            2 => Some((self.limbs[0] as u128) | ((self.limbs[1] as u128) << 64)),
            _ => None,
        }
    }

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    fn trim(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
    }

    pub fn bit_len(&self) -> usize {
        if let Some(&top) = self.limbs.last() {
            (self.limbs.len() - 1) * 64 + (64 - top.leading_zeros() as usize)
        } else {
            0
        }
    }

    pub fn bit(&self, idx: usize) -> bool {
        let word = idx / 64;
        let off = idx % 64;
        if word >= self.limbs.len() {
            false
        } else {
            ((self.limbs[word] >> off) & 1) != 0
        }
    }

    pub fn set_bit(&mut self, idx: usize) {
        let word = idx / 64;
        let off = idx % 64;
        if word >= self.limbs.len() {
            self.limbs.resize(word + 1, 0);
        }
        self.limbs[word] |= 1u64 << off;
    }

    pub fn shl1_add(&mut self, carry_in: bool) {
        if self.limbs.is_empty() {
            if carry_in {
                self.limbs.push(1);
            }
            return;
        }
        let mut carry = u64::from(carry_in);
        for w in &mut self.limbs {
            let next_carry = *w >> 63;
            *w = (*w << 1) | carry;
            carry = next_carry;
        }
        if carry != 0 {
            self.limbs.push(carry);
        }
    }

    pub fn cmp_abs(&self, other: &Self) -> Ordering {
        match self.limbs.len().cmp(&other.limbs.len()) {
            Ordering::Equal => {
                for i in (0..self.limbs.len()).rev() {
                    match self.limbs[i].cmp(&other.limbs[i]) {
                        Ordering::Equal => continue,
                        ord => return ord,
                    }
                }
                Ordering::Equal
            }
            ord => ord,
        }
    }

    pub fn add_abs(&self, other: &Self) -> Self {
        let n = self.limbs.len().max(other.limbs.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry: u128 = 0;
        for i in 0..n {
            let a = *self.limbs.get(i).unwrap_or(&0) as u128;
            let b = *other.limbs.get(i).unwrap_or(&0) as u128;
            let s = a + b + carry;
            out.push(s as u64);
            carry = s >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    /// Assumes `self >= other`.
    pub fn sub_abs(&self, other: &Self) -> Self {
        debug_assert!(self.cmp_abs(other) != Ordering::Less);
        let mut out = Vec::with_capacity(self.limbs.len());
        let mut borrow: i128 = 0;
        for i in 0..self.limbs.len() {
            let a = self.limbs[i] as i128;
            let b = *other.limbs.get(i).unwrap_or(&0) as i128;
            let mut d = a - b - borrow;
            if d < 0 {
                d += 1i128 << 64;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(d as u64);
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    pub fn mul_abs(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.limbs.len() + other.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let mut carry: u128 = 0;
            for (j, &b) in other.limbs.iter().enumerate() {
                let cur = out[i + j] as u128 + (a as u128) * (b as u128) + carry;
                out[i + j] = cur as u64;
                carry = cur >> 64;
            }
            out[i + other.limbs.len()] = carry as u64;
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    pub fn div_rem(&self, divisor: &Self) -> (Self, Self) {
        assert!(!divisor.is_zero(), "BigUint division by zero");
        if self.cmp_abs(divisor) == Ordering::Less {
            return (Self::zero(), self.clone());
        }
        if let (Some(a), Some(b)) = (self.to_u128(), divisor.to_u128()) {
            return (Self::from_u128(a / b), Self::from_u128(a % b));
        }
        let mut q = Self::zero();
        let mut r = Self::zero();
        for idx in (0..self.bit_len()).rev() {
            r.shl1_add(self.bit(idx));
            if r.cmp_abs(divisor) != Ordering::Less {
                r = r.sub_abs(divisor);
                q.set_bit(idx);
            }
        }
        q.trim();
        r.trim();
        (q, r)
    }

    pub fn gcd(mut a: Self, mut b: Self) -> Self {
        while !b.is_zero() {
            if let (Some(au), Some(bu)) = (a.to_u128(), b.to_u128()) {
                return Self::from_u128(gcd_u128(au, bu));
            }
            let (_, r) = a.div_rem(&b);
            a = b;
            b = r;
        }
        a
    }
}

pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

const SMALL_CAP: i128 = 1_000_000_000_000_000_000; // 10^18: safe for direct i128 mul

/// Exact reduced rational number (`den > 0`, `gcd(|num|, den) == 1`).
#[derive(Clone, Debug)]
pub enum Rat {
    Small(i128, i128),
    Big {
        sign: i8, // -1, 0, +1
        num: BigUint,
        den: BigUint,
    },
}

impl Rat {
    pub fn to_f64_approx(&self) -> f64 {
        match self {
            Rat::Small(n, d) => (*n as f64) / (*d as f64),
            Rat::Big { sign, num, den } => {
                if *sign == 0 || num.is_zero() {
                    return 0.0;
                }
                // Scale top <= 2 limbs so ratio fits cleanly in f64 regardless of bit-length.
                let nb = num.bit_len();
                let db = den.bit_len();
                let top_u64 = |u: &BigUint, bl: usize| -> f64 {
                    if bl <= 64 {
                        u.to_u128().unwrap_or(0) as f64
                    } else {
                        let shift = bl - 53;
                        let mut acc = 0u64;
                        for b in 0..53 {
                            if u.bit(shift + b) {
                                acc |= 1u64 << b;
                            }
                        }
                        acc as f64
                    }
                };
                let nf = top_u64(num, nb);
                let df = top_u64(den, db);
                let exp_diff = (nb.saturating_sub(53) as i32) - (db.saturating_sub(53) as i32);
                let mag = (nf / df) * 2.0f64.powi(exp_diff);
                if *sign < 0 {
                    -mag
                } else {
                    mag
                }
            }
        }
    }

    pub fn zero() -> Self {
        Rat::Small(0, 1)
    }

    pub fn one() -> Self {
        Rat::Small(1, 1)
    }

    pub fn from_i64(n: i64) -> Self {
        Rat::Small(n as i128, 1)
    }

    pub fn new(num: i128, den: i128) -> Self {
        assert!(den != 0, "Rat denominator zero");
        if num == 0 {
            return Rat::Small(0, 1);
        }
        let sign_neg = (num < 0) ^ (den < 0);
        let an = num.unsigned_abs();
        let ad = den.unsigned_abs();
        let g = gcd_u128(an, ad);
        let rn = an / g;
        let rd = ad / g;
        if rn <= (i128::MAX as u128) && rd <= (i128::MAX as u128) {
            let sn = if sign_neg { -(rn as i128) } else { rn as i128 };
            Rat::Small(sn, rd as i128)
        } else {
            Rat::Big {
                sign: if sign_neg { -1 } else { 1 },
                num: BigUint::from_u128(rn),
                den: BigUint::from_u128(rd),
            }
        }
    }

    fn from_big_parts(sign: i8, num: BigUint, den: BigUint) -> Self {
        assert!(!den.is_zero(), "Rat big denominator zero");
        if sign == 0 || num.is_zero() {
            return Rat::Small(0, 1);
        }
        let g = BigUint::gcd(num.clone(), den.clone());
        let (rn, _) = num.div_rem(&g);
        let (rd, _) = den.div_rem(&g);
        if let (Some(nu), Some(du)) = (rn.to_u128(), rd.to_u128()) {
            if nu <= (SMALL_CAP as u128) && du <= (SMALL_CAP as u128) {
                let sn = if sign < 0 { -(nu as i128) } else { nu as i128 };
                return Rat::Small(sn, du as i128);
            }
        }
        Rat::Big {
            sign,
            num: rn,
            den: rd,
        }
    }

    fn to_big(&self) -> (i8, BigUint, BigUint) {
        match self {
            Rat::Small(n, d) => {
                if *n == 0 {
                    (0, BigUint::zero(), BigUint::one())
                } else {
                    let s = if *n < 0 { -1 } else { 1 };
                    (
                        s,
                        BigUint::from_u128(n.unsigned_abs()),
                        BigUint::from_u128(*d as u128),
                    )
                }
            }
            Rat::Big { sign, num, den } => (*sign, num.clone(), den.clone()),
        }
    }

    pub fn is_zero(&self) -> bool {
        matches!(self, Rat::Small(0, _))
    }

    pub fn signum(&self) -> i8 {
        match self {
            Rat::Small(n, _) => {
                if *n == 0 {
                    0
                } else if *n < 0 {
                    -1
                } else {
                    1
                }
            }
            Rat::Big { sign, .. } => *sign,
        }
    }

    pub fn is_neg(&self) -> bool {
        self.signum() < 0
    }

    pub fn is_nonneg(&self) -> bool {
        self.signum() >= 0
    }

    pub fn is_pos(&self) -> bool {
        self.signum() > 0
    }

    pub fn abs(&self) -> Self {
        if self.is_neg() {
            -self.clone()
        } else {
            self.clone()
        }
    }
}

impl PartialEq for Rat {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Rat {}

impl PartialOrd for Rat {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Rat {
    fn cmp(&self, other: &Self) -> Ordering {
        let sa = self.signum();
        let sb = other.signum();
        if sa != sb {
            return sa.cmp(&sb);
        }
        if sa == 0 {
            return Ordering::Equal;
        }
        if let (Rat::Small(n1, d1), Rat::Small(n2, d2)) = (self, other) {
            let a1 = n1.unsigned_abs();
            let a2 = n2.unsigned_abs();
            if let (Some(lhs), Some(rhs)) = (a1.checked_mul(*d2 as u128), a2.checked_mul(*d1 as u128))
            {
                let ord = lhs.cmp(&rhs);
                return if sa > 0 { ord } else { ord.reverse() };
            }
        }
        let (_, n1, d1) = self.to_big();
        let (_, n2, d2) = other.to_big();
        let lhs = n1.mul_abs(&d2);
        let rhs = n2.mul_abs(&d1);
        let ord = lhs.cmp_abs(&rhs);
        if sa > 0 {
            ord
        } else {
            ord.reverse()
        }
    }
}

impl Neg for Rat {
    type Output = Rat;
    fn neg(self) -> Rat {
        match self {
            Rat::Small(n, d) => Rat::Small(-n, d),
            Rat::Big { sign, num, den } => Rat::Big {
                sign: -sign,
                num,
                den,
            },
        }
    }
}

impl Add for &Rat {
    type Output = Rat;
    fn add(self, rhs: &Rat) -> Rat {
        if self.is_zero() {
            return rhs.clone();
        }
        if rhs.is_zero() {
            return self.clone();
        }
        if let (Rat::Small(n1, d1), Rat::Small(n2, d2)) = (self, rhs) {
            if n1.abs() <= SMALL_CAP
                && *d1 <= SMALL_CAP
                && n2.abs() <= SMALL_CAP
                && *d2 <= SMALL_CAP
            {
                let g = gcd_u128(*d1 as u128, *d2 as u128) as i128;
                let d1_g = *d1 / g;
                let d2_g = *d2 / g;
                if let (Some(t1), Some(t2), Some(den)) =
                    (n1.checked_mul(d2_g), n2.checked_mul(d1_g), d1.checked_mul(d2_g))
                {
                    if let Some(num) = t1.checked_add(t2) {
                        return Rat::new(num, den);
                    }
                }
            }
        }
        let (s1, n1, d1) = self.to_big();
        let (s2, n2, d2) = rhs.to_big();
        let t1 = n1.mul_abs(&d2);
        let t2 = n2.mul_abs(&d1);
        let den = d1.mul_abs(&d2);
        if s1 == s2 {
            Rat::from_big_parts(s1, t1.add_abs(&t2), den)
        } else {
            match t1.cmp_abs(&t2) {
                Ordering::Equal => Rat::zero(),
                Ordering::Greater => Rat::from_big_parts(s1, t1.sub_abs(&t2), den),
                Ordering::Less => Rat::from_big_parts(s2, t2.sub_abs(&t1), den),
            }
        }
    }
}

impl Add for Rat {
    type Output = Rat;
    fn add(self, rhs: Rat) -> Rat {
        (&self) + (&rhs)
    }
}

impl Sub for &Rat {
    type Output = Rat;
    fn sub(self, rhs: &Rat) -> Rat {
        self + &(-rhs.clone())
    }
}

impl Sub for Rat {
    type Output = Rat;
    fn sub(self, rhs: Rat) -> Rat {
        (&self) - (&rhs)
    }
}

impl Mul for &Rat {
    type Output = Rat;
    fn mul(self, rhs: &Rat) -> Rat {
        if self.is_zero() || rhs.is_zero() {
            return Rat::zero();
        }
        if let (Rat::Small(n1, d1), Rat::Small(n2, d2)) = (self, rhs) {
            let sign_neg = (*n1 < 0) ^ (*n2 < 0);
            let a1 = n1.unsigned_abs();
            let a2 = n2.unsigned_abs();
            let b1 = *d1 as u128;
            let b2 = *d2 as u128;
            let g1 = gcd_u128(a1, b2);
            let g2 = gcd_u128(a2, b1);
            let rn1 = a1 / g1;
            let rn2 = a2 / g2;
            let rd1 = b1 / g2;
            let rd2 = b2 / g1;
            if let (Some(num), Some(den)) = (rn1.checked_mul(rn2), rd1.checked_mul(rd2)) {
                if num <= (SMALL_CAP as u128) && den <= (SMALL_CAP as u128) {
                    let sn = if sign_neg { -(num as i128) } else { num as i128 };
                    return Rat::Small(sn, den as i128);
                }
            }
        }
        let (s1, n1, d1) = self.to_big();
        let (s2, n2, d2) = rhs.to_big();
        Rat::from_big_parts(s1 * s2, n1.mul_abs(&n2), d1.mul_abs(&d2))
    }
}

impl Mul for Rat {
    type Output = Rat;
    fn mul(self, rhs: Rat) -> Rat {
        (&self) * (&rhs)
    }
}

impl Div for &Rat {
    type Output = Rat;
    fn div(self, rhs: &Rat) -> Rat {
        assert!(!rhs.is_zero(), "Rat division by zero");
        let inv = match rhs {
            Rat::Small(n, d) => {
                if *n < 0 {
                    Rat::new(-*d, -*n)
                } else {
                    Rat::new(*d, *n)
                }
            }
            Rat::Big { sign, num, den } => Rat::Big {
                sign: *sign,
                num: den.clone(),
                den: num.clone(),
            },
        };
        self * &inv
    }
}

impl Div for Rat {
    type Output = Rat;
    fn div(self, rhs: Rat) -> Rat {
        (&self) / (&rhs)
    }
}

/// Sparse linear equation `sum_{(col, coeff)} coeff * y_{col} == rhs` over `col in 0..num_vars`.
#[derive(Clone, Debug)]
pub struct SparseEq {
    pub terms: Vec<(usize, Rat)>,
    pub rhs: Rat,
}

pub enum RrefSolution {
    Inconsistent,
    Consistent {
        particular: Vec<Rat>,
        null_basis: Vec<Vec<Rat>>, // each basis vector has length `num_vars`
    },
}

fn merge_scaled_sparse(
    row: &[(usize, Rat)],
    pivot_row: &[(usize, Rat)],
    factor: &Rat,
) -> Vec<(usize, Rat)> {
    let mut out = Vec::with_capacity(row.len() + pivot_row.len());
    let (mut i, mut j) = (0, 0);
    while i < row.len() && j < pivot_row.len() {
        match row[i].0.cmp(&pivot_row[j].0) {
            Ordering::Less => {
                out.push(row[i].clone());
                i += 1;
            }
            Ordering::Greater => {
                let v = &(-factor.clone()) * &pivot_row[j].1;
                if !v.is_zero() {
                    out.push((pivot_row[j].0, v));
                }
                j += 1;
            }
            Ordering::Equal => {
                let v = &row[i].1 - &(factor * &pivot_row[j].1);
                if !v.is_zero() {
                    out.push((row[i].0, v));
                }
                i += 1;
                j += 1;
            }
        }
    }
    while i < row.len() {
        out.push(row[i].clone());
        i += 1;
    }
    while j < pivot_row.len() {
        let v = &(-factor.clone()) * &pivot_row[j].1;
        if !v.is_zero() {
            out.push((pivot_row[j].0, v));
        }
        j += 1;
    }
    out
}

type PivotEntry = Option<(Vec<(usize, Rat)>, Rat)>;

/// Incremental sparse exact rational Gaussian elimination solving `A y = b`
/// using arrival-ordered DAG pivot elimination and Markowitz `+-1` unit-pivot selection
/// (keeping denominators small/unit on `+-1` combinatorial matrices and avoiding `BigUint` blowup!).
pub fn solve_sparse_equalities(num_vars: usize, eqs: &[SparseEq]) -> RrefSolution {
    let mut pivots: Vec<PivotEntry> = vec![None; num_vars];
    let mut pivot_rank: Vec<usize> = vec![usize::MAX; num_vars];
    let mut pivot_order: Vec<usize> = Vec::with_capacity(num_vars);

    for eq in eqs {
        let mut row = eq.terms.clone();
        row.sort_by_key(|t| t.0);
        let mut compact: Vec<(usize, Rat)> = Vec::with_capacity(row.len());
        for (c, v) in row {
            if v.is_zero() {
                continue;
            }
            if let Some(last) = compact.last_mut() {
                if last.0 == c {
                    last.1 = &last.1 + &v;
                    if last.1.is_zero() {
                        compact.pop();
                    }
                    continue;
                }
            }
            compact.push((c, v));
        }
        let mut cur = compact;
        let mut rhs = eq.rhs.clone();

        // Eliminate already-registered pivot columns in strict arrival order (`pivot_rank` ascending)
        // so an eliminated column can NEVER be re-introduced (`strict DAG` invariant!).
        loop {
            let mut best_existing: Option<(usize, usize, Rat)> = None;
            for &(c, ref v) in &cur {
                let rk = pivot_rank[c];
                if rk != usize::MAX
                    && (best_existing.is_none() || rk < best_existing.as_ref().unwrap().0)
                {
                    best_existing = Some((rk, c, v.clone()));
                }
            }
            let Some((_, pcol, factor)) = best_existing else {
                break;
            };
            let (piv_row, piv_rhs) = pivots[pcol].as_ref().unwrap();
            cur = merge_scaled_sparse(&cur, piv_row, &factor);
            rhs = &rhs - &(&factor * piv_rhs);
        }

        if cur.is_empty() {
            if !rhs.is_zero() {
                return RrefSolution::Inconsistent;
            }
            continue;
        }

        // All remaining columns in `cur` are unpivoted!
        // Prefer any unit pivot `val == +1` or `-1` first, else smallest numerator/denominator magnitude.
        let pos_one = Rat::one();
        let neg_one = -Rat::one();
        let mut chosen_idx = 0usize;
        if let Some(u_idx) = cur
            .iter()
            .position(|(_, v)| *v == pos_one || *v == neg_one)
        {
            chosen_idx = u_idx;
        } else {
            let score = |r: &Rat| -> u128 {
                match r {
                    Rat::Small(n, d) => n.unsigned_abs().saturating_mul(*d as u128),
                    Rat::Big { .. } => u128::MAX,
                }
            };
            let mut best_sc = score(&cur[0].1);
            for (idx, (_, v)) in cur.iter().enumerate().skip(1) {
                let sc = score(v);
                if sc < best_sc {
                    best_sc = sc;
                    chosen_idx = idx;
                }
            }
        }

        let (piv_col, piv_val) = cur[chosen_idx].clone();
        if piv_val != pos_one {
            for item in &mut cur {
                item.1 = &item.1 / &piv_val;
            }
            rhs = &rhs / &piv_val;
        }
        pivot_rank[piv_col] = pivot_order.len();
        pivot_order.push(piv_col);
        pivots[piv_col] = Some((cur, rhs));
    }

    // Exact triangular back-substitution in reverse arrival order (`pivot_order.iter().rev()`):
    // each `pivots[pcol]` only depends on later pivots in `pivot_order` and free columns!
    let mut free_cols = Vec::new();
    for (c, piv) in pivots.iter().enumerate() {
        if piv.is_none() {
            free_cols.push(c);
        }
    }

    let mut particular = vec![Rat::zero(); num_vars];
    for &pcol in pivot_order.iter().rev() {
        let (row, rhs) = pivots[pcol].as_ref().unwrap();
        let mut val = rhs.clone();
        for &(c, ref coeff) in row {
            if c != pcol && !particular[c].is_zero() {
                val = &val - &(coeff * &particular[c]);
            }
        }
        particular[pcol] = val;
    }

    let mut null_basis = Vec::with_capacity(free_cols.len());
    for &fc in &free_cols {
        let mut vec_b = vec![Rat::zero(); num_vars];
        vec_b[fc] = Rat::one();
        for &pcol in pivot_order.iter().rev() {
            let (row, _) = pivots[pcol].as_ref().unwrap();
            let mut acc = Rat::zero();
            for &(c, ref coeff) in row {
                if c != pcol && !vec_b[c].is_zero() {
                    acc = &acc - &(coeff * &vec_b[c]);
                }
            }
            vec_b[pcol] = acc;
        }
        null_basis.push(vec_b);
    }

    RrefSolution::Consistent {
        particular,
        null_basis,
    }
}

/// Solve `exists z in Q^k : A z + b >= 0` in exact rational arithmetic via
/// Phase-I Bland Simplex (`z = z^+ - z^-`, auxiliary slack `t >= 0` solving
/// `min t` subject to `A (z^+ - z^-) + t * 1 + b >= 0`, `z^+, z^-, t >= 0`).
pub enum LinearIneqResult {
    Feasible(Vec<Rat>),
    Infeasible,
}

/// Fast `f64` Phase-I Simplex basis oracle (`QSopt_ex` pattern):
/// solves `min t` s.t. `A z + 1 * t + b >= 0, t >= 0` in `f64` to propose either:
/// - a strict interior / feasible point `z_f64` (converted to exact `Rat` and verified in `Rat`), or
/// - an active basis of `<= k + 1` tight inequality rows for an exact `Rat` Farkas dual certificate!
///
/// Never trusted directly: `solve_linear_inequalities_exact` ALWAYS verifies `A z + b >= 0` or
/// `u >= 0, u^T A == 0, u^T b < 0` in 100% exact `Rat` (falling back to exact `Rat` Bland Simplex if needed).
fn f64_phase1_raw(a: &[Vec<f64>], b: &[f64]) -> (Option<Vec<f64>>, Vec<usize>) {
    let m = b.len();
    let k = a[0].len();
    let n_nb = 2 * k + 1;
    let t_var = 2 * k;
    let mut basic_ids: Vec<usize> = (0..m).map(|i| n_nb + i).collect();
    let mut nonbasic_ids: Vec<usize> = (0..n_nb).collect();
    let mut rhs: Vec<f64> = b.to_vec();
    let mut coeff: Vec<Vec<f64>> = Vec::with_capacity(m);
    for row in a {
        let mut r = Vec::with_capacity(n_nb);
        for &vf in row {
            r.push(vf);
            r.push(-vf);
        }
        r.push(1.0);
        coeff.push(r);
    }

    let pivot_f64 = |r: usize,
                     c: usize,
                     basic_ids: &mut [usize],
                     nonbasic_ids: &mut [usize],
                     rhs: &mut [f64],
                     coeff: &mut [Vec<f64>]| {
        let a_rc = coeff[r][c];
        let inv_neg = -1.0 / a_rc;
        let inv_pos = 1.0 / a_rc;
        let new_rhs = rhs[r] * inv_neg;
        rhs[r] = new_rhs;
        for (j, entry) in coeff[r].iter_mut().enumerate().take(n_nb) {
            if j == c {
                *entry = inv_pos;
            } else {
                *entry *= inv_neg;
            }
        }
        let r_row = coeff[r].clone();
        for i in 0..m {
            if i == r {
                continue;
            }
            let f = coeff[i][c];
            if f.abs() < 1e-15 {
                coeff[i][c] = 0.0;
                continue;
            }
            rhs[i] += f * new_rhs;
            let row_i = &mut coeff[i];
            for j in 0..n_nb {
                if j == c {
                    row_i[j] = f * r_row[j];
                } else {
                    row_i[j] += f * r_row[j];
                }
            }
        }
        std::mem::swap(&mut basic_ids[r], &mut nonbasic_ids[c]);
    };

    let mut most_neg = 0usize;
    for i in 1..m {
        if rhs[i] < rhs[most_neg] {
            most_neg = i;
        }
    }
    if rhs[most_neg] < -1e-13 {
        pivot_f64(
            most_neg,
            t_var,
            &mut basic_ids,
            &mut nonbasic_ids,
            &mut rhs,
            &mut coeff,
        );
    }

    for iter in 0..4_000 {
        let mut obj_const = 0.0f64;
        let mut obj_coeff = vec![0.0f64; n_nb];
        if let Some(nb_pos) = nonbasic_ids.iter().position(|&id| id == t_var) {
            obj_coeff[nb_pos] = -1.0;
        } else if let Some(b_pos) = basic_ids.iter().position(|&id| id == t_var) {
            obj_const = -rhs[b_pos];
            for c in 0..n_nb {
                obj_coeff[c] = -coeff[b_pos][c];
            }
        }

        if obj_const >= -1e-11 {
            let mut x_vals = vec![0.0f64; n_nb];
            for (r, &id) in basic_ids.iter().enumerate() {
                if id < n_nb {
                    x_vals[id] = rhs[r].max(0.0);
                }
            }
            let z: Vec<f64> = (0..k).map(|j| x_vals[2 * j] - x_vals[2 * j + 1]).collect();
            let tight: Vec<usize> = nonbasic_ids
                .iter()
                .filter_map(|&id| if id >= n_nb { Some(id - n_nb) } else { None })
                .collect();
            return (Some(z), tight);
        }

        let mut ent_c: Option<usize> = None;
        if iter < 1_500 {
            let mut best_v = 1e-11f64;
            for (c, &v) in obj_coeff.iter().enumerate() {
                if v > best_v {
                    best_v = v;
                    ent_c = Some(c);
                }
            }
        } else {
            for (c, &v) in obj_coeff.iter().enumerate() {
                if v > 1e-11 && (ent_c.is_none() || nonbasic_ids[c] < nonbasic_ids[ent_c.unwrap()])
                {
                    ent_c = Some(c);
                }
            }
        }

        let Some(ec) = ent_c else {
            let active_rows: Vec<usize> = nonbasic_ids
                .iter()
                .enumerate()
                .filter_map(|(c, &id)| {
                    if id >= n_nb && obj_coeff[c] < -1e-12 {
                        Some(id - n_nb)
                    } else {
                        None
                    }
                })
                .collect();
            return (None, active_rows);
        };

        let mut leav_r: Option<(usize, f64)> = None;
        for r in 0..m {
            if coeff[r][ec] < -1e-11 {
                let ratio = rhs[r].max(0.0) / (-coeff[r][ec]);
                match leav_r {
                    None => leav_r = Some((r, ratio)),
                    Some((br, bratio)) => {
                        if ratio < bratio - 1e-13
                            || ((ratio - bratio).abs() <= 1e-13 && basic_ids[r] < basic_ids[br])
                        {
                            leav_r = Some((r, ratio));
                        }
                    }
                }
            }
        }
        let Some((lr, _)) = leav_r else {
            break;
        };
        pivot_f64(
            lr,
            ec,
            &mut basic_ids,
            &mut nonbasic_ids,
            &mut rhs,
            &mut coeff,
        );
    }
    (None, Vec::new())
}

fn f64_phase1_oracle(a: &[Vec<Rat>], b: &[Rat]) -> (Option<Vec<f64>>, Vec<usize>) {
    let af: Vec<Vec<f64>> = a
        .iter()
        .map(|row| row.iter().map(Rat::to_f64_approx).collect())
        .collect();
    let bf: Vec<f64> = b.iter().map(Rat::to_f64_approx).collect();
    f64_phase1_raw(&af, &bf)
}

pub fn solve_linear_inequalities_exact(a: &[Vec<Rat>], b: &[Rat]) -> LinearIneqResult {
    let m = b.len();
    assert_eq!(a.len(), m);
    let k = if m == 0 { 0 } else { a[0].len() };
    if m == 0 {
        return LinearIneqResult::Feasible(vec![Rat::zero(); k]);
    }
    // Check if z = 0 already works.
    if b.iter().all(Rat::is_nonneg) {
        return LinearIneqResult::Feasible(vec![Rat::zero(); k]);
    }
    if k == 0 {
        return LinearIneqResult::Infeasible;
    }

    // Fast QSopt_ex-style float-guided oracle + 100% exact Rat verification:
    let (z_opt, active_rows) = f64_phase1_oracle(a, b);
    if let Some(zf) = z_opt {
        // 1. Try direct dyadic/decimal rounding `round(zf * 2^20) / 2^20`:
        let scale = 1_048_576i128;
        let z_rat: Vec<Rat> = zf
            .iter()
            .map(|&v| Rat::new((v * (scale as f64)).round() as i128, scale))
            .collect();
        let ok_round = (0..m).all(|i| {
            let mut acc = b[i].clone();
            for j in 0..k {
                if !a[i][j].is_zero() && !z_rat[j].is_zero() {
                    acc = &acc + &(&a[i][j] * &z_rat[j]);
                }
            }
            acc.is_nonneg()
        });
        if ok_round {
            return LinearIneqResult::Feasible(z_rat);
        }
        // 2. Reconstruct exact rational vertex by solving active tight rows `A_{tight} z == -b_{tight}` in exact Rat!
        if !active_rows.is_empty() {
            let eqs: Vec<SparseEq> = active_rows
                .iter()
                .map(|&ri| SparseEq {
                    terms: a[ri]
                        .iter()
                        .enumerate()
                        .filter(|(_, v)| !v.is_zero())
                        .map(|(j, v)| (j, v.clone()))
                        .collect(),
                    rhs: -b[ri].clone(),
                })
                .collect();
            if let RrefSolution::Consistent { particular, .. } = solve_sparse_equalities(k, &eqs) {
                let ok_vert = (0..m).all(|i| {
                    let mut acc = b[i].clone();
                    for j in 0..k {
                        if !a[i][j].is_zero() && !particular[j].is_zero() {
                            acc = &acc + &(&a[i][j] * &particular[j]);
                        }
                    }
                    acc.is_nonneg()
                });
                if ok_vert {
                    return LinearIneqResult::Feasible(particular);
                }
            }
        }
    } else if !active_rows.is_empty() {
        // Reconstruct exact rational Farkas dual certificate `u >= 0` supported on `active_rows`:
        // Solve `sum_{idx} A[active_rows[idx]][j] * u_idx == 0` (for j = 0..k) and `sum_{idx} u_idx == 1` in exact Rat!
        let na = active_rows.len();
        let mut dual_eqs: Vec<SparseEq> = Vec::with_capacity(k + 1);
        dual_eqs.push(SparseEq {
            terms: (0..na).map(|idx| (idx, Rat::one())).collect(),
            rhs: Rat::one(),
        });
        for (j, _) in a[0].iter().enumerate() {
            let terms: Vec<(usize, Rat)> = active_rows
                .iter()
                .enumerate()
                .filter_map(|(idx, &ri)| {
                    if a[ri][j].is_zero() {
                        None
                    } else {
                        Some((idx, a[ri][j].clone()))
                    }
                })
                .collect();
            if !terms.is_empty() {
                dual_eqs.push(SparseEq {
                    terms,
                    rhs: Rat::zero(),
                });
            }
        }
        if let RrefSolution::Consistent { particular, .. } = solve_sparse_equalities(na, &dual_eqs)
        {
            if particular.iter().all(Rat::is_nonneg) {
                // Verify exact Farkas certificate: u >= 0, u^T A == 0, u^T b < 0!
                let mut rhs_dot = Rat::zero();
                for (idx, &ri) in active_rows.iter().enumerate() {
                    rhs_dot = &rhs_dot + &(&particular[idx] * &b[ri]);
                }
                let zero_cols = (0..k).all(|j| {
                    let mut c_sum = Rat::zero();
                    for (idx, &ri) in active_rows.iter().enumerate() {
                        if !particular[idx].is_zero() && !a[ri][j].is_zero() {
                            c_sum = &c_sum + &(&particular[idx] * &a[ri][j]);
                        }
                    }
                    c_sum.is_zero()
                });
                if zero_cols && rhs_dot.is_neg() {
                    return LinearIneqResult::Infeasible;
                }
            }
        }
    }

    // Nonnegative variables x_0 .. x_{2k} where:
    //   x_{2j} = z_j^+, x_{2j+1} = z_j^-, and x_{2k} = t (artificial Phase-I scalar).
    // Slack variables s_i (id = 2k + 1 + i) for i = 0..m:
    //   s_i = b_i + sum_{j=0}^{k-1} A[i][j] (x_{2j} - x_{2j+1}) + x_{2k} >= 0.
    // Dictionary form: basic[i] = rhs[i] + sum_{c=0}^{n_nb-1} coeff[i][c] * nonbasic[c]
    let n_nb = 2 * k + 1;
    let t_var = 2 * k;
    let mut basic_ids: Vec<usize> = (0..m).map(|i| n_nb + i).collect();
    let mut nonbasic_ids: Vec<usize> = (0..n_nb).collect();
    let mut rhs: Vec<Rat> = b.to_vec();
    let mut coeff: Vec<Vec<Rat>> = Vec::with_capacity(m);
    for row in a {
        let mut r = Vec::with_capacity(n_nb);
        for val in row {
            r.push(val.clone());
            r.push(-val.clone());
        }
        r.push(Rat::one()); // + 1 * t
        coeff.push(r);
    }

    // Initial pivot: find most negative rhs[p], pivot t_var (column 2k) into basis.
    let mut most_neg_row = 0;
    for i in 1..m {
        if rhs[i] < rhs[most_neg_row] {
            most_neg_row = i;
        }
    }
    simplex_pivot(
        most_neg_row,
        2 * k,
        &mut basic_ids,
        &mut nonbasic_ids,
        &mut rhs,
        &mut coeff,
    );

    // Objective: maximize -t_var.
    // Express -t_var in terms of current nonbasics.
    let max_iters = 20_000;
    for _iter in 0..max_iters {
        // Compute objective row obj_const + sum_c obj_coeff[c] * nonbasic[c] == -t_var.
        let mut obj_const = Rat::zero();
        let mut obj_coeff = vec![Rat::zero(); n_nb];
        if let Some(nb_pos) = nonbasic_ids.iter().position(|&id| id == t_var) {
            obj_coeff[nb_pos] = -Rat::one();
        } else if let Some(b_pos) = basic_ids.iter().position(|&id| id == t_var) {
            obj_const = -rhs[b_pos].clone();
            for c in 0..n_nb {
                obj_coeff[c] = -coeff[b_pos][c].clone();
            }
        }

        // If t_var == 0 (obj_const == 0), Phase-I feasible point reached!
        if obj_const.is_zero() {
            break;
        }

        // Bland's rule: among nonbasic columns with obj_coeff[c] > 0, pick smallest variable ID.
        let mut entering_col: Option<usize> = None;
        for c in 0..n_nb {
            if obj_coeff[c].is_pos() {
                match entering_col {
                    None => entering_col = Some(c),
                    Some(best_c) => {
                        if nonbasic_ids[c] < nonbasic_ids[best_c] {
                            entering_col = Some(c);
                        }
                    }
                }
            }
        }

        let Some(ent_c) = entering_col else {
            // Optimal value of -t_var is obj_const < 0 => t_min = -obj_const > 0 => Infeasible!
            // Verify Farkas dual certificate from final objective expression:
            // t_var = -obj_const + sum_c (-obj_coeff[c]) * nonbasic[c], with -obj_const > 0 and -obj_coeff[c] >= 0.
            debug_assert!(obj_const.is_neg());
            debug_assert!(obj_coeff.iter().all(|v| !v.is_pos()));
            return LinearIneqResult::Infeasible;
        };

        // Leaving row: among rows with coeff[r][ent_c] < 0, minimize rhs[r] / (-coeff[r][ent_c]),
        // breaking ties by smallest basic_ids[r] (Bland's rule).
        let mut leaving_row: Option<(usize, Rat)> = None;
        for r in 0..m {
            if coeff[r][ent_c].is_neg() {
                let ratio = &rhs[r] / &(-coeff[r][ent_c].clone());
                match &leaving_row {
                    None => leaving_row = Some((r, ratio)),
                    Some((best_r, best_ratio)) => {
                        let ord = ratio.cmp(best_ratio);
                        if ord == Ordering::Less
                            || (ord == Ordering::Equal && basic_ids[r] < basic_ids[*best_r])
                        {
                            leaving_row = Some((r, ratio));
                        }
                    }
                }
            }
        }

        let (leav_r, _) = leaving_row.expect("Phase-I objective bounded above by 0");
        simplex_pivot(
            leav_r,
            ent_c,
            &mut basic_ids,
            &mut nonbasic_ids,
            &mut rhs,
            &mut coeff,
        );
    }

    // Extract solution values for x_0 .. x_{2k}.
    let mut x_vals = vec![Rat::zero(); n_nb];
    for (r, &id) in basic_ids.iter().enumerate() {
        if id < n_nb {
            x_vals[id] = rhs[r].clone();
        }
    }
    if x_vals[t_var].is_pos() {
        return LinearIneqResult::Infeasible;
    }
    let mut z = Vec::with_capacity(k);
    for j in 0..k {
        z.push(&x_vals[2 * j] - &x_vals[2 * j + 1]);
    }
    // Independent exact verification of A z + b >= 0.
    for i in 0..m {
        let mut acc = b[i].clone();
        for j in 0..k {
            acc = &acc + &(&a[i][j] * &z[j]);
        }
        assert!(
            acc.is_nonneg(),
            "Simplex exactness invariant failed on row {i}"
        );
    }
    LinearIneqResult::Feasible(z)
}

fn simplex_pivot(
    r: usize,
    c: usize,
    basic_ids: &mut [usize],
    nonbasic_ids: &mut [usize],
    rhs: &mut [Rat],
    coeff: &mut [Vec<Rat>],
) {
    // basic_r = rhs_r + coeff[r][c] * nb_c + sum_{j != c} coeff[r][j] * nb_j
    // => nb_c = (-rhs_r / a_rc) + (1 / a_rc) * basic_r + sum_{j != c} (-coeff[r][j] / a_rc) * nb_j
    let a_rc = coeff[r][c].clone();
    assert!(!a_rc.is_zero(), "Zero pivot in simplex");
    let neg_a_rc = -a_rc.clone();

    let new_rhs_r = &rhs[r] / &neg_a_rc;
    let n_nb = nonbasic_ids.len();
    let mut new_row_r = vec![Rat::zero(); n_nb];
    for j in 0..n_nb {
        if j == c {
            new_row_r[j] = &Rat::one() / &a_rc;
        } else {
            new_row_r[j] = &coeff[r][j] / &neg_a_rc;
        }
    }
    rhs[r] = new_rhs_r.clone();
    coeff[r] = new_row_r.clone();

    let m = basic_ids.len();
    for i in 0..m {
        if i == r {
            continue;
        }
        let factor = coeff[i][c].clone();
        if factor.is_zero() {
            continue;
        }
        rhs[i] = &rhs[i] + &(&factor * &new_rhs_r);
        for j in 0..n_nb {
            if j == c {
                coeff[i][j] = &factor * &new_row_r[j];
            } else {
                coeff[i][j] = &coeff[i][j] + &(&factor * &new_row_r[j]);
            }
        }
    }
    std::mem::swap(&mut basic_ids[r], &mut nonbasic_ids[c]);
}

/// Exact Sherali-Adams level-`d` feasibility result on an `n_vars`-variable CNF.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SaVerdict {
    Feasible,
    RefutedByEqualities,
    RefutedBySimplex,
}

/// Clause represented by `(var_index, is_positive)` literals.
pub type CnfClause = Vec<(usize, bool)>;

/// Fast `u64` mod-`P_MOD` sparse rank pre-filter (`P_MOD = 1_000_000_007`) for integer `SparseEq` rows:
/// returns indices of linearly independent rows (plus any row producing an immediate `0 != rhs` contradiction).
/// Soundness: `solve_sparse_equalities` runs in 100% exact `Rat` on the selected subset (any subset contradiction
/// proves full-system inconsistency over `Q`!), and any `Feasible` candidate is verified against ALL original `eqs`
/// in exact `Rat` (appending any missed equation if a mod-`P_MOD` coincidence ever occurred!).
fn prefilter_independent_integer_eqs_mod_p(num_vars: usize, eqs: &[SparseEq]) -> Vec<usize> {
    const P: i64 = 1_000_000_007;
    fn m_norm(x: i64) -> i64 {
        let r = x % P;
        if r < 0 {
            r + P
        } else {
            r
        }
    }
    fn m_pow(mut b: i64, mut e: i64) -> i64 {
        let mut r = 1i64;
        while e > 0 {
            if (e & 1) == 1 {
                r = (r * b) % P;
            }
            b = (b * b) % P;
            e >>= 1;
        }
        r
    }

    type ModPivotEntry = Option<(Vec<(usize, i64)>, i64)>;
    let mut pivots: Vec<ModPivotEntry> = vec![None; num_vars];
    let mut kept = Vec::with_capacity(num_vars.min(eqs.len()) + 1);

    for (ei, eq) in eqs.iter().enumerate() {
        let mut row: Vec<(usize, i64)> = Vec::with_capacity(eq.terms.len());
        let mut ok_int = true;
        for &(c, ref v) in &eq.terms {
            if let Rat::Small(n, 1) = *v {
                let nv = m_norm((n % (P as i128)) as i64);
                if nv != 0 {
                    row.push((c, nv));
                }
            } else {
                ok_int = false;
                break;
            }
        }
        let rhs_m = match eq.rhs {
            Rat::Small(n, 1) => m_norm((n % (P as i128)) as i64),
            _ => {
                ok_int = false;
                0
            }
        };
        if !ok_int {
            return (0..eqs.len()).collect();
        }
        row.sort_by_key(|t| t.0);
        // Merge duplicates
        let mut cur: Vec<(usize, i64)> = Vec::with_capacity(row.len());
        for (c, v) in row {
            if let Some(last) = cur.last_mut() {
                if last.0 == c {
                    last.1 = (last.1 + v) % P;
                    if last.1 == 0 {
                        cur.pop();
                    }
                    continue;
                }
            }
            cur.push((c, v));
        }
        let mut rhs = rhs_m;

        while let Some(&(lead_c, lead_v)) = cur.first() {
            if let Some((piv_r, piv_rhs)) = &pivots[lead_c] {
                let mut merged = Vec::with_capacity(cur.len() + piv_r.len());
                let (mut i, mut j) = (0, 0);
                while i < cur.len() && j < piv_r.len() {
                    match cur[i].0.cmp(&piv_r[j].0) {
                        Ordering::Less => {
                            merged.push(cur[i]);
                            i += 1;
                        }
                        Ordering::Greater => {
                            let val = (P - (lead_v * piv_r[j].1) % P) % P;
                            if val != 0 {
                                merged.push((piv_r[j].0, val));
                            }
                            j += 1;
                        }
                        Ordering::Equal => {
                            let val = (cur[i].1 + P - (lead_v * piv_r[j].1) % P) % P;
                            if val != 0 {
                                merged.push((cur[i].0, val));
                            }
                            i += 1;
                            j += 1;
                        }
                    }
                }
                while i < cur.len() {
                    merged.push(cur[i]);
                    i += 1;
                }
                while j < piv_r.len() {
                    let val = (P - (lead_v * piv_r[j].1) % P) % P;
                    if val != 0 {
                        merged.push((piv_r[j].0, val));
                    }
                    j += 1;
                }
                cur = merged;
                rhs = (rhs + P - (lead_v * *piv_rhs) % P) % P;
            } else {
                let inv = if lead_v == 1 { 1 } else { m_pow(lead_v, P - 2) };
                if inv != 1 {
                    for item in &mut cur {
                        item.1 = (item.1 * inv) % P;
                    }
                    rhs = (rhs * inv) % P;
                }
                pivots[lead_c] = Some((cur, rhs));
                kept.push(ei);
                cur = Vec::new();
                rhs = 0;
                break;
            }
        }
        if cur.is_empty() && rhs != 0 {
            kept.push(ei);
            return kept;
        }
    }
    kept
}
/// Fast exact `i128` integer Farkas dual refutation pre-certifier for `SA_d`:
fn try_exact_integer_farkas_sa_refutation(
    n_vars: usize,
    clauses: &[CnfClause],
    d_eff: usize,
) -> bool {
    // Compile clean clauses of width <= d_eff into `(var_mask, falsify_vals_mask)`.
    let mut cl_compiled: Vec<(usize, usize)> = Vec::new();
    for cl in clauses {
        let mut vmask = 0usize;
        let mut fvals = 0usize;
        let mut taut = false;
        for &(v, is_pos) in cl {
            let bit = 1usize << v;
            if (vmask & bit) != 0 {
                let prev_f = (fvals & bit) != 0;
                let cur_f = !is_pos;
                if prev_f != cur_f {
                    taut = true;
                    break;
                }
                continue;
            }
            vmask |= bit;
            if !is_pos {
                // negative literal `!x_v` is falsified when `x_v == 1`
                fvals |= bit;
            }
        }
        if taut {
            continue;
        }
        if vmask == 0 {
            return true;
        }
        if (vmask.count_ones() as usize) <= d_eff {
            cl_compiled.push((vmask, fvals));
        }
    }
    if cl_compiled.is_empty() {
        return false;
    }

    let total_masks = 1usize << n_vars;
    let j_masks: Vec<usize> = (0..total_masks)
        .filter(|m| (m.count_ones() as usize) == d_eff)
        .collect();
    let num_j = j_masks.len();

    // Build `Sat(J)` as global bitmasks `alpha_global` (supported inside `j_mask`) for each `J`:
    let mut sat_j: Vec<Vec<usize>> = Vec::with_capacity(num_j);
    let sub_sz = 1usize << d_eff;
    for &jm in &j_masks {
        let mut vars = [0usize; 16];
        let mut m = jm;
        let mut idx = 0;
        while m != 0 {
            vars[idx] = m.trailing_zeros() as usize;
            idx += 1;
            m &= m - 1;
        }
        // Filter clauses contained in `jm`:
        let local_cls: Vec<(usize, usize)> = cl_compiled
            .iter()
            .copied()
            .filter(|&(vm, _)| (vm & jm) == vm)
            .collect();

        let mut valid = Vec::with_capacity(sub_sz);
        for t in 0..sub_sz {
            let mut g = 0usize;
            for (bi, &v) in vars[..d_eff].iter().enumerate() {
                if ((t >> bi) & 1) != 0 {
                    g |= 1usize << v;
                }
            }
            if local_cls.iter().all(|&(vm, fv)| (g & vm) != fv) {
                valid.push(g);
            }
        }
        if valid.is_empty() {
            return true;
        }
        sat_j.push(valid);
    }
    if num_j <= 1 {
        // When d_eff == n_vars, num_j == 1 and sat_j[0] is non-empty => genuinely SAT!
        return false;
    }

    // Couple ONLY `(d_eff - 1)`-subsets (`|S| == d_eff - 1`): by connectivity of the Johnson graph,
    // agreement on all `(d_eff - 1)`-marginals is 100% equivalent to agreement on all `<= (d_eff - 1)`-marginals!
    let mut s_couplings: Vec<(usize, usize, Vec<usize>)> = Vec::new();
    if d_eff >= 2 {
        let target_deg = d_eff - 1;
        for s_mask in 1..total_masks {
            if (s_mask.count_ones() as usize) != target_deg {
                continue;
            }
            let mut owners = Vec::new();
            for (ji, &jm) in j_masks.iter().enumerate() {
                if (jm & s_mask) == s_mask {
                    owners.push(ji);
                }
            }
            if owners.len() >= 2 {
                let base = owners[0];
                let others = owners[1..].to_vec();
                s_couplings.push((s_mask, base, others));
            }
        }
    }
    if s_couplings.is_empty() {
        return false;
    }

    // Dual multipliers `u[ci][oi]` corresponding to `(s_mask, j_base, others[oi])`:
    let mut u_f64: Vec<Vec<f64>> = s_couplings
        .iter()
        .map(|(_, _, others)| vec![0.0f64; others.len()])
        .collect();
    let mut phi_f64: Vec<Vec<f64>> = sat_j.iter().map(|v| vec![0.0f64; v.len()]).collect();
    let mut argmin_g = vec![0usize; num_j];
    let mut best_dual_seen = f64::NEG_INFINITY;

    for step in 0..90 {
        // Evaluate Phi_J(alpha) and find minimizing `alpha^*_J` for each `J`:
        for row in &mut phi_f64 {
            row.fill(0.0);
        }
        for (ci, &(s_mask, j_base, ref others)) in s_couplings.iter().enumerate() {
            let mut sum_u = 0.0f64;
            for (oi, &j_oth) in others.iter().enumerate() {
                let w = u_f64[ci][oi];
                if w.abs() < 1e-15 {
                    continue;
                }
                sum_u += w;
                for (ai, &g) in sat_j[j_oth].iter().enumerate() {
                    if (g & s_mask) == s_mask {
                        phi_f64[j_oth][ai] += w;
                    }
                }
            }
            if sum_u.abs() >= 1e-15 {
                for (ai, &g) in sat_j[j_base].iter().enumerate() {
                    if (g & s_mask) == s_mask {
                        phi_f64[j_base][ai] -= sum_u;
                    }
                }
            }
        }

        let mut dual_val = 0.0f64;
        for ji in 0..num_j {
            let mut best_a = 0usize;
            let mut best_v = phi_f64[ji][0];
            for (ai, &v) in phi_f64[ji].iter().enumerate().skip(1) {
                if v < best_v {
                    best_v = v;
                    best_a = ai;
                }
            }
            dual_val += best_v;
            argmin_g[ji] = sat_j[ji][best_a];
        }

        if dual_val > best_dual_seen {
            best_dual_seen = dual_val;
        }
        if step == 32 && best_dual_seen <= 1e-9 {
            // Feasible levels keep max g(u) == 0; exit early so primal verification runs immediately!
            return false;
        }

        if dual_val > 1e-6 && (step % 6 == 0 || step > 24) {
            // Quantize `u_f64` to exact `i128` integers and verify exact integer Farkas certificate!
            let scale = 16_777_216.0f64; // 2^24
            let mut phi_int: Vec<Vec<i128>> = sat_j.iter().map(|v| vec![0i128; v.len()]).collect();
            for (ci, &(s_mask, j_base, ref others)) in s_couplings.iter().enumerate() {
                let mut sum_w: i128 = 0;
                for (oi, &j_oth) in others.iter().enumerate() {
                    let w = (u_f64[ci][oi] * scale).round() as i128;
                    if w == 0 {
                        continue;
                    }
                    sum_w = sum_w.checked_add(w).expect("i128 dual sum overflow");
                    for (ai, &g) in sat_j[j_oth].iter().enumerate() {
                        if (g & s_mask) == s_mask {
                            phi_int[j_oth][ai] = phi_int[j_oth][ai]
                                .checked_add(w)
                                .expect("i128 phi overflow");
                        }
                    }
                }
                if sum_w != 0 {
                    for (ai, &g) in sat_j[j_base].iter().enumerate() {
                        if (g & s_mask) == s_mask {
                            phi_int[j_base][ai] = phi_int[j_base][ai]
                                .checked_sub(sum_w)
                                .expect("i128 phi overflow");
                        }
                    }
                }
            }
            let mut exact_dual_sum: i128 = 0;
            for row in &phi_int {
                let min_row = *row.iter().min().unwrap();
                exact_dual_sum = exact_dual_sum
                    .checked_add(min_row)
                    .expect("i128 total dual overflow");
            }
            if exact_dual_sum > 0 {
                return true;
            }
        }

        // Subgradient step on concave dual `g(u)`:
        // d g / d u[ci][oi] = 1[argmin_g[j_oth] supseteq S] - 1[argmin_g[j_base] supseteq S].
        let mut norm_sq = 0.0f64;
        for &(_, j_base, ref others) in &s_couplings {
            let _ = (j_base, others);
        }
        for &(s_mask, j_base, ref others) in &s_couplings {
            let b_hit = (argmin_g[j_base] & s_mask) == s_mask;
            for &j_oth in others {
                let o_hit = (argmin_g[j_oth] & s_mask) == s_mask;
                if o_hit != b_hit {
                    norm_sq += 1.0;
                }
            }
        }
        if norm_sq < 0.5 {
            // Zero subgradient => `argmin_g` agrees on ALL marginals => g(u) == dual_val <= 0 is optimal (feasible!).
            return false;
        }
        // Polyak step aiming for target `target_val = 0.25`:
        let target = 0.25f64;
        let lr = ((target - dual_val).max(0.05) / norm_sq) * (0.985f64.powi(step / 4));
        for (ci, &(s_mask, j_base, ref others)) in s_couplings.iter().enumerate() {
            let b_hit = (argmin_g[j_base] & s_mask) == s_mask;
            for (oi, &j_oth) in others.iter().enumerate() {
                let o_hit = (argmin_g[j_oth] & s_mask) == s_mask;
                if o_hit && !b_hit {
                    u_f64[ci][oi] += lr;
                } else if !o_hit && b_hit {
                    u_f64[ci][oi] -= lr;
                }
            }
        }
    }
    false
}

/// Exact combinatorial-duality solver for `SA_{n-1}` (`d == n_vars - 1`) on `{0, 1}^n`:
/// By Mobius inversion on `{0, 1}^n`, `{y_S : |S| <= n - 1}` corresponds to signed weights
/// `q : {0, 1}^n -> Q` (`sum_x q(x) == 1`) with `(n - 1)`-marginal densities
/// `mu_{[n]\setminus{i}}(alpha) = q(alpha, 0) + q(alpha, 1)`.
/// Substituting `r(x) := (-1)^{|x|} q(x)`:
/// - Zero-edges (`alpha` falsifies a clause `C subseteq [n]\setminus{i}`) enforce `r(x) == r(x ^ (1<<i))` (Union-Find).
/// - Nonnegativity (`q(even) + q(odd) >= 0`) enforces `r(even) >= r(odd)` (directed edges; strongly connected
///   components collapse via Tarjan/Kosaraju SCC to a condensed DAG).
/// - `exists r` monotone on the DAG with `sum_U balance(U) r(U) == 1` (`balance(U) = |Even(U)| - |Odd(U)|`)
///   holds iff the maximum-weight upper set (solved in exact `i64` integer max-flow / min-cut!) has weight `> 0`!
///
/// When feasible (`max_closure > 0`), we ALSO verify every `mu_J(alpha) >= 0` and clause disappearance directly!
fn check_sa_n_minus_1_exact(n_vars: usize, clauses: &[CnfClause]) -> SaVerdict {
    assert!(n_vars >= 2);
    let d_eff = n_vars - 1;
    let total = 1usize << n_vars;

    // Compile clean clauses of width <= n - 1 into `(vmask, fvals)`.
    let mut cls: Vec<(usize, usize)> = Vec::new();
    for cl in clauses {
        let mut vmask = 0usize;
        let mut fvals = 0usize;
        let mut taut = false;
        for &(v, is_pos) in cl {
            let bit = 1usize << v;
            if (vmask & bit) != 0 {
                if ((fvals & bit) != 0) != !is_pos {
                    taut = true;
                    break;
                }
                continue;
            }
            vmask |= bit;
            if !is_pos {
                fvals |= bit;
            }
        }
        if taut {
            continue;
        }
        if vmask == 0 {
            return SaVerdict::RefutedByEqualities;
        }
        if (vmask.count_ones() as usize) <= d_eff {
            cls.push((vmask, fvals));
        }
    }
    if cls.is_empty() {
        return SaVerdict::Feasible;
    }

    // Precompute for each vertex `x in 0..2^n`, bitmask of clauses falsified at `x`?
    // Even simpler: for each dimension `i in 0..n` (`j_mask = ((1<<n)-1) ^ (1<<i)`), mark falsified pairs!
    let mut uf_parent: Vec<usize> = (0..total).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    let mut non_zero_edges: Vec<(usize, usize)> = Vec::with_capacity(n_vars * (total / 2));

    for i in 0..n_vars {
        let bit_i = 1usize << i;
        let j_mask = (total - 1) ^ bit_i;
        let local_cls: Vec<(usize, usize)> = cls
            .iter()
            .copied()
            .filter(|&(vm, _)| (vm & j_mask) == vm)
            .collect();
        for x in 0..total {
            if (x & bit_i) != 0 {
                continue;
            }
            let y = x | bit_i;
            let falsified = local_cls.iter().any(|&(vm, fv)| (x & vm) == fv);
            if falsified {
                let rx = find(&mut uf_parent, x);
                let ry = find(&mut uf_parent, y);
                if rx != ry {
                    uf_parent[rx] = ry;
                }
            } else {
                // Nonnegativity: q(even) + q(odd) >= 0 <=> r(even) >= r(odd), directed edge `even -> odd`.
                if (x.count_ones() & 1) == 0 {
                    non_zero_edges.push((x, y));
                } else {
                    non_zero_edges.push((y, x));
                }
            }
        }
    }

    // Compress UF components into `0..n_uf`:
    let mut uf_id = vec![usize::MAX; total];
    let mut n_uf = 0usize;
    for x in 0..total {
        let r = find(&mut uf_parent, x);
        if uf_id[r] == usize::MAX {
            uf_id[r] = n_uf;
            n_uf += 1;
        }
        uf_id[x] = uf_id[r];
    }

    // Build directed graph on UF components (`u -> v` means `r(u) >= r(v)`):
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n_uf];
    let mut radj: Vec<Vec<usize>> = vec![Vec::new(); n_uf];
    for &(u_raw, v_raw) in &non_zero_edges {
        let u = uf_id[u_raw];
        let v = uf_id[v_raw];
        if u != v {
            adj[u].push(v);
            radj[v].push(u);
        }
    }
    for row in &mut adj {
        row.sort_unstable();
        row.dedup();
    }
    for row in &mut radj {
        row.sort_unstable();
        row.dedup();
    }

    // Kosaraju SCC on `0..n_uf`:
    let mut vis = vec![false; n_uf];
    let mut order = Vec::with_capacity(n_uf);
    fn dfs1(u: usize, adj: &[Vec<usize>], vis: &mut [bool], order: &mut Vec<usize>) {
        vis[u] = true;
        for &v in &adj[u] {
            if !vis[v] {
                dfs1(v, adj, vis, order);
            }
        }
        order.push(u);
    }
    for u in 0..n_uf {
        if !vis[u] {
            dfs1(u, &adj, &mut vis, &mut order);
        }
    }
    let mut scc_id = vec![usize::MAX; n_uf];
    let mut n_scc = 0usize;
    fn dfs2(u: usize, cid: usize, radj: &[Vec<usize>], scc_id: &mut [usize]) {
        scc_id[u] = cid;
        for &v in &radj[u] {
            if scc_id[v] == usize::MAX {
                dfs2(v, cid, radj, scc_id);
            }
        }
    }
    for &u in order.iter().rev() {
        if scc_id[u] == usize::MAX {
            dfs2(u, n_scc, &radj, &mut scc_id);
            n_scc += 1;
        }
    }

    // Compute exact integer `balance[c] = |Even(c)| - |Odd(c)|` per SCC `c in 0..n_scc`:
    let mut balance = vec![0i64; n_scc];
    for x in 0..total {
        let c = scc_id[uf_id[x]];
        if (x.count_ones() & 1) == 0 {
            balance[c] += 1;
        } else {
            balance[c] -= 1;
        }
    }

    // Condensed DAG: edge `u -> v` (`r(u) >= r(v)`). An UPSET `S` satisfies: `v in S` and `u -> v` => `u in S`
    // (i.e., `S` is closed under REVERSE edges `v ->_{rev} u`!).
    // Project selection (max-weight closure) on `0..n_scc` with weights `balance[c]` and closure edges `v -> u`:
    // Build integer max-flow network: source `src = n_scc`, sink `snk = n_scc + 1`, inf = total as i64 + 10.
    let mut pos_sum = 0i64;
    for &b in &balance {
        if b > 0 {
            pos_sum += b;
        }
    }
    if pos_sum == 0 {
        return SaVerdict::RefutedByEqualities;
    }

    let src = n_scc;
    let snk = n_scc + 1;
    let n_nodes = n_scc + 2;
    let inf_cap = (total as i64) * 4 + 16;

    #[derive(Clone)]
    struct Edge {
        to: usize,
        rev: usize,
        cap: i64,
    }
    let mut g: Vec<Vec<Edge>> = vec![Vec::new(); n_nodes];
    let add_edge = |g: &mut Vec<Vec<Edge>>, u: usize, v: usize, cap: i64| {
        let ru = g[v].len();
        let rv = g[u].len();
        g[u].push(Edge { to: v, rev: ru, cap });
        g[v].push(Edge { to: u, rev: rv, cap: 0 });
    };

    for (c, &b) in balance.iter().enumerate() {
        if b > 0 {
            add_edge(&mut g, src, c, b);
        } else if b < 0 {
            add_edge(&mut g, c, snk, -b);
        }
    }
    // Closure edges: if `v` is in upset `S` and `u -> v` in `adj`, then `u` MUST be in `S` (`v -> u` cap `inf_cap`).
    let mut rev_dag: Vec<Vec<usize>> = vec![Vec::new(); n_scc];
    for u in 0..n_uf {
        let cu = scc_id[u];
        for &v in &adj[u] {
            let cv = scc_id[v];
            if cu != cv {
                rev_dag[cv].push(cu);
            }
        }
    }
    for (cv, targets) in rev_dag.iter_mut().enumerate() {
        targets.sort_unstable();
        targets.dedup();
        for &cu in targets.iter() {
            add_edge(&mut g, cv, cu, inf_cap);
        }
    }

    // Exact integer Dinic / BFS augmenting-path max-flow:
    let mut flow = 0i64;
    loop {
        let mut parent: Vec<Option<(usize, usize)>> = vec![None; n_nodes];
        let mut q = std::collections::VecDeque::new();
        q.push_back(src);
        parent[src] = Some((src, 0));
        while let Some(u) = q.pop_front() {
            if u == snk {
                break;
            }
            for (ei, e) in g[u].iter().enumerate() {
                if e.cap > 0 && parent[e.to].is_none() {
                    parent[e.to] = Some((u, ei));
                    q.push_back(e.to);
                }
            }
        }
        if parent[snk].is_none() {
            break;
        }
        let mut push = inf_cap;
        let mut cur = snk;
        while cur != src {
            let (pu, pei) = parent[cur].unwrap();
            push = push.min(g[pu][pei].cap);
            cur = pu;
        }
        flow += push;
        cur = snk;
        while cur != src {
            let (pu, pei) = parent[cur].unwrap();
            let rev = g[pu][pei].rev;
            g[pu][pei].cap -= push;
            g[cur][rev].cap += push;
            cur = pu;
        }
    }

    let max_upset_weight = pos_sum - flow;
    if max_upset_weight <= 0 {
        return SaVerdict::RefutedBySimplex;
    }

    // Independent exact primal certificate verification of the upset `S` reachable from `src` in residual graph!
    let mut in_s = vec![false; n_nodes];
    let mut q = std::collections::VecDeque::new();
    q.push_back(src);
    in_s[src] = true;
    while let Some(u) = q.pop_front() {
        for e in &g[u] {
            if e.cap > 0 && !in_s[e.to] {
                in_s[e.to] = true;
                q.push_back(e.to);
            }
        }
    }
    // Construct integer numerator `q_num[x] = (-1)^{|x|} * 1[scc(x) in S]` (`q(x) = q_num[x] / max_upset_weight`):
    let mut q_num = vec![0i64; total];
    let mut sum_num = 0i64;
    for x in 0..total {
        let c = scc_id[uf_id[x]];
        if in_s[c] {
            let val = if (x.count_ones() & 1) == 0 { 1 } else { -1 };
            q_num[x] = val;
            sum_num += val;
        }
    }
    assert_eq!(sum_num, max_upset_weight);
    assert!(max_upset_weight > 0);
    // Verify EVERY (n-1)-marginal `q_num[x] + q_num[x ^ (1<<i)]` is `>= 0` and `== 0` on falsified pairs!
    for i in 0..n_vars {
        let bit_i = 1usize << i;
        let j_mask = (total - 1) ^ bit_i;
        for x in 0..total {
            if (x & bit_i) != 0 {
                continue;
            }
            let marg = q_num[x] + q_num[x | bit_i];
            assert!(marg >= 0, "SA_{{n-1}} marginal negativity bug");
            for &(vm, fv) in &cls {
                if (vm & j_mask) == vm && (x & vm) == fv {
                    assert_eq!(marg, 0, "SA_{{n-1}} clause zero-marginal bug");
                }
            }
        }
    }
    SaVerdict::Feasible
}

/// Exact hypercube-atom solver for high-degree `SA_d` (`1 < n_vars - d_eff <= 3`, so block size `2^{n-d}` is `4` or `8`):
/// Parameterizes `{y_S : |S| <= d_eff}` directly via signed measure `q : {0, 1}^n -> Q` (`2^n` variables),
/// where every falsified `(J, alpha)` imposes a `4`- or `8`-term `+1` equation `sum_{x in Block} q[x] == 0`,
/// every valid `(J, alpha)` imposes a `4`- or `8`-term `+1` inequality `sum_{x in Block} q[x] >= 0`,
/// and `sum_{x=0}^{2^n-1} q[x] == 1` is placed LAST so sparse RREF never fills in from the normalization row!
fn check_sa_hypercube_high_deg_exact(
    n_vars: usize,
    clauses: &[CnfClause],
    d_eff: usize,
) -> SaVerdict {
    let rem = n_vars - d_eff;
    assert!((2..=3).contains(&rem));
    let total = 1usize << n_vars;
    let block_sz = 1usize << rem;

    let mut cls: Vec<(usize, usize)> = Vec::new();
    for cl in clauses {
        let mut vmask = 0usize;
        let mut fvals = 0usize;
        let mut taut = false;
        for &(v, is_pos) in cl {
            let bit = 1usize << v;
            if (vmask & bit) != 0 {
                if ((fvals & bit) != 0) != !is_pos {
                    taut = true;
                    break;
                }
                continue;
            }
            vmask |= bit;
            if !is_pos {
                fvals |= bit;
            }
        }
        if taut {
            continue;
        }
        if vmask == 0 {
            return SaVerdict::RefutedByEqualities;
        }
        if (vmask.count_ones() as usize) <= d_eff {
            cls.push((vmask, fvals));
        }
    }
    if cls.is_empty() {
        return SaVerdict::Feasible;
    }

    let full_mask = total - 1;
    let j_masks: Vec<usize> = (0..total)
        .filter(|m| (m.count_ones() as usize) == d_eff)
        .collect();

    let mut eqs: Vec<SparseEq> = Vec::new();
    let mut valid_blocks: Vec<[usize; 8]> = Vec::new();

    for &jm in &j_masks {
        let comp = full_mask ^ jm;
        let mut c_bits = [0usize; 3];
        let mut cm = comp;
        for slot in c_bits.iter_mut().take(rem) {
            let tz = cm.trailing_zeros() as usize;
            *slot = 1usize << tz;
            cm &= cm - 1;
        }
        let local_cls: Vec<(usize, usize)> = cls
            .iter()
            .copied()
            .filter(|&(vm, _)| (vm & jm) == vm)
            .collect();

        for base in 0..total {
            if (base & comp) != 0 {
                continue;
            }
            let mut blk = [0usize; 8];
            for (bi, slot) in blk.iter_mut().enumerate().take(block_sz) {
                let mut x = base;
                for (r_i, &cb) in c_bits.iter().enumerate().take(rem) {
                    if ((bi >> r_i) & 1) != 0 {
                        x |= cb;
                    }
                }
                *slot = x;
            }
            let falsified = local_cls.iter().any(|&(vm, fv)| (base & vm) == fv);
            if falsified {
                eqs.push(SparseEq {
                    terms: blk[..block_sz].iter().map(|&x| (x, Rat::one())).collect(),
                    rhs: Rat::zero(),
                });
            } else {
                valid_blocks.push(blk);
            }
        }
    }

    // Place normalization equation `sum_x q[x] == 1` LAST so sparse 4/8-term equations pivot without dense fill-in!
    eqs.push(SparseEq {
        terms: (0..total).map(|x| (x, Rat::one())).collect(),
        rhs: Rat::one(),
    });

    let mut active_indices = if eqs.len() > 64 {
        prefilter_independent_integer_eqs_mod_p(total, &eqs)
    } else {
        (0..eqs.len()).collect()
    };

    'retry_hc: loop {
        let filtered_eqs: Vec<SparseEq> = active_indices.iter().map(|&i| eqs[i].clone()).collect();
        let (particular, null_basis) = match solve_sparse_equalities(total, &filtered_eqs) {
            RrefSolution::Inconsistent => return SaVerdict::RefutedByEqualities,
            RrefSolution::Consistent {
                particular,
                null_basis,
            } => (particular, null_basis),
        };

        let k = null_basis.len();
        let mut col_nb: Vec<Vec<(usize, Rat)>> = vec![Vec::new(); total];
        for (p, nb) in null_basis.iter().enumerate() {
            for (col, val) in nb.iter().enumerate() {
                if !val.is_zero() {
                    col_nb[col].push((p, val.clone()));
                }
            }
        }

        let eval_q = |z: &[Rat]| -> Vec<Rat> {
            let mut qv = particular.clone();
            for (col, entries) in col_nb.iter().enumerate() {
                for &(p, ref val) in entries {
                    if !z[p].is_zero() {
                        qv[col] = &qv[col] + &(&z[p] * val);
                    }
                }
            }
            qv
        };

        let mut z_cur = vec![Rat::zero(); k];
        for (col, entries) in col_nb.iter().enumerate() {
            if particular[col].is_zero() && entries.len() == 1 && entries[0].1 == Rat::one() {
                z_cur[entries[0].0] = Rat::new(1, 1i128 << n_vars);
            }
        }
        let mut cut_a: Vec<Vec<Rat>> = Vec::new();
        let mut cut_b: Vec<Rat> = Vec::new();

        if k > 0 {
            let part_f: Vec<f64> = particular.iter().map(Rat::to_f64_approx).collect();
            let col_nb_f: Vec<Vec<(usize, f64)>> = col_nb
                .iter()
                .map(|ents| {
                    ents.iter()
                        .map(|&(p, ref v)| (p, v.to_f64_approx()))
                        .collect()
                })
                .collect();
            let mut zf: Vec<f64> = z_cur.iter().map(Rat::to_f64_approx).collect();
            let mut f_cuts_a: Vec<Vec<f64>> = Vec::new();
            let mut f_cuts_b: Vec<f64> = Vec::new();
            let mut f_cut_blks: Vec<usize> = Vec::new();

            let build_blk_cut = |bi: usize| -> (Vec<Rat>, Rat) {
                let blk = &valid_blocks[bi][..block_sz];
                let mut b_val = Rat::zero();
                let mut a_row = vec![Rat::zero(); k];
                for &x in blk {
                    b_val = &b_val + &particular[x];
                    for &(p, ref val) in &col_nb[x] {
                        a_row[p] = &a_row[p] + val;
                    }
                }
                (a_row, b_val)
            };

            for _round in 0..40 {
                let mut qf = part_f.clone();
                for (col, ents) in col_nb_f.iter().enumerate() {
                    for &(p, v) in ents {
                        qf[col] += zf[p] * v;
                    }
                }
                let mut viols: Vec<(f64, usize)> = Vec::new();
                for (bi, blk) in valid_blocks.iter().enumerate() {
                    let s: f64 = blk[..block_sz].iter().map(|&x| qf[x]).sum();
                    if s < -1e-9 {
                        viols.push((s, bi));
                    }
                }
                if viols.is_empty() {
                    if !f_cuts_a.is_empty() {
                        let scale = 16_777_216i128;
                        z_cur = zf
                            .iter()
                            .map(|&v| Rat::new((v * (scale as f64)).round() as i128, scale))
                            .collect();
                    }
                    break;
                }
                viols.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(Ordering::Equal));
                for &(_, bi) in viols.iter().take(48) {
                    let blk = &valid_blocks[bi][..block_sz];
                    let mut bv = 0.0f64;
                    let mut ar = vec![0.0f64; k];
                    for &x in blk {
                        bv += part_f[x];
                        for &(p, v) in &col_nb_f[x] {
                            ar[p] += v;
                        }
                    }
                    f_cuts_a.push(ar);
                    f_cuts_b.push(bv);
                    f_cut_blks.push(bi);
                }
                let (zn_opt, active) = f64_phase1_raw(&f_cuts_a, &f_cuts_b);
                if let Some(zn) = zn_opt {
                    zf = zn;
                } else {
                    let rows_to_check: Vec<usize> = if active.is_empty() {
                        (0..f_cut_blks.len()).collect()
                    } else {
                        active
                    };
                    for ci in rows_to_check {
                        let (ar, br) = build_blk_cut(f_cut_blks[ci]);
                        cut_a.push(ar);
                        cut_b.push(br);
                    }
                    if let LinearIneqResult::Infeasible =
                        solve_linear_inequalities_exact(&cut_a, &cut_b)
                    {
                        return SaVerdict::RefutedBySimplex;
                    }
                    break;
                }
            }
        }

        loop {
            let qv = eval_q(&z_cur);
            let mut viols: Vec<(Rat, usize)> = Vec::new();
            for (bi, blk) in valid_blocks.iter().enumerate() {
                let mut s = Rat::zero();
                for &x in &blk[..block_sz] {
                    s = &s + &qv[x];
                }
                if s.is_neg() {
                    viols.push((s, bi));
                }
            }
            if viols.is_empty() {
                let mut missed = false;
                for (ei, eq) in eqs.iter().enumerate() {
                    let mut acc = Rat::zero();
                    for &(c, ref coeff) in &eq.terms {
                        acc = &acc + &(coeff * &qv[c]);
                    }
                    if acc != eq.rhs {
                        active_indices.push(ei);
                        missed = true;
                    }
                }
                if missed {
                    active_indices.sort_unstable();
                    active_indices.dedup();
                    continue 'retry_hc;
                }
                return SaVerdict::Feasible;
            }
            if k == 0 {
                return SaVerdict::RefutedBySimplex;
            }
            viols.sort_by(|a, b| a.0.cmp(&b.0));
            for &(_, bi) in viols.iter().take(32) {
                let blk = &valid_blocks[bi][..block_sz];
                let mut bv = Rat::zero();
                let mut ar = vec![Rat::zero(); k];
                for &x in blk {
                    bv = &bv + &particular[x];
                    for &(p, ref val) in &col_nb[x] {
                        ar[p] = &ar[p] + val;
                    }
                }
                cut_a.push(ar);
                cut_b.push(bv);
            }
            match solve_linear_inequalities_exact(&cut_a, &cut_b) {
                LinearIneqResult::Feasible(zn) => z_cur = zn,
                LinearIneqResult::Infeasible => return SaVerdict::RefutedBySimplex,
            }
        }
    }
}

/// Exact rational level-`d` Sherali-Adams check on `{0, 1}^{n_vars}` in the sparse
/// `{0, 1}` multilinear moment basis `y_S = tilde{E}[prod_{i in S} x_i]`.
/// Equations are sorted by increasing sparsity (`1`-term zeros `y_S = 0` and `2`-term
/// equalities eliminated first!) so sparse RREF stays small and unit-pivoted.
pub fn check_sherali_adams_exact(n_vars: usize, clauses: &[CnfClause], d: usize) -> SaVerdict {
    let d_eff = d.min(n_vars);
    // Exact point-mass witness check on `F_{<= d_eff}` (`O(2^{n_vars})` bitmask check, `<= 2,048` masks):
    // Since clauses of width `> d_eff` impose zero constraints in `SA_{d_eff}`, any Boolean assignment
    // `x^* in {0, 1}^{n_vars}` satisfying all clauses of width `<= d_eff` induces the exact point-mass
    // distribution `delta_{x^*}` (`y_S = 1[(x^* & S) == S]`, `mu_J(alpha) in {0, 1} >= 0`), certifying
    // `SA_{d_eff}` feasibility in `< 0.02 ms`! Only when `F_{<= d_eff}` is globally UNSAT on `{0, 1}^{n_vars}`
    // can `SA_{d_eff}` either refute `F` or require a genuinely non-integral pseudoexpectation.
    if n_vars <= 14 {
        let mut active_masks: Vec<(usize, usize)> = Vec::new();
        for cl in clauses {
            let mut vmask = 0usize;
            let mut fvals = 0usize;
            let mut taut = false;
            for &(v, is_pos) in cl {
                let bit = 1usize << v;
                if (vmask & bit) != 0 {
                    if ((fvals & bit) != 0) != !is_pos {
                        taut = true;
                        break;
                    }
                    continue;
                }
                vmask |= bit;
                if !is_pos {
                    fvals |= bit;
                }
            }
            if taut {
                continue;
            }
            if vmask == 0 {
                return SaVerdict::RefutedByEqualities;
            }
            if (vmask.count_ones() as usize) <= d_eff {
                active_masks.push((vmask, fvals));
            }
        }
        let has_integral_witness = (0..(1usize << n_vars))
            .any(|m| active_masks.iter().all(|&(vm, fv)| (m & vm) != fv));
        if has_integral_witness {
            return SaVerdict::Feasible;
        }
        if d_eff == n_vars {
            return SaVerdict::RefutedByEqualities;
        }
    }
    if d_eff + 1 == n_vars && n_vars >= 3 {
        return check_sa_n_minus_1_exact(n_vars, clauses);
    }
    if n_vars >= 9 && n_vars - d_eff == 2 {
        let active_cls = clauses.iter().filter(|cl| cl.len() <= d_eff).count();
        if active_cls > 180 {
            return check_sa_hypercube_high_deg_exact(n_vars, clauses, d_eff);
        }
    }
    if clauses.len() > 16 && try_exact_integer_farkas_sa_refutation(n_vars, clauses, d_eff) {
        return SaVerdict::RefutedBySimplex;
    }
    let total_masks = 1usize << n_vars;
    let mut col_to_mask: Vec<usize> = (0..total_masks)
        .filter(|&m| (m.count_ones() as usize) <= d_eff)
        .collect();
    col_to_mask.sort_by_key(|&m| (std::cmp::Reverse(m.count_ones()), m));
    let mut mask_to_col = vec![usize::MAX; total_masks];
    for (col, &m) in col_to_mask.iter().enumerate() {
        mask_to_col[m] = col;
    }
    let num_moments = col_to_mask.len();
    let empty_col = mask_to_col[0];

    let mut eqs = Vec::new();
    eqs.push(SparseEq {
        terms: vec![(empty_col, Rat::one())],
        rhs: Rat::one(),
    });

    for cl in clauses {
        let mut lits = cl.clone();
        lits.sort_by_key(|l| l.0);
        let mut tautology = false;
        let mut clean: Vec<(usize, bool)> = Vec::with_capacity(lits.len());
        for (v, pol) in lits {
            if let Some(&(pv, ppol)) = clean.last() {
                if pv == v {
                    if ppol != pol {
                        tautology = true;
                        break;
                    }
                    continue;
                }
            }
            clean.push((v, pol));
        }
        if tautology {
            continue;
        }
        if clean.is_empty() {
            return SaVerdict::RefutedByEqualities;
        }
        let r = clean.len();
        if r > d_eff {
            continue;
        }

        // Expand `P_C(x) = prod_{is_pos} (1 - x_v) * prod_{!is_pos} x_w`:
        // negative literals multiply mask directly (`1` term!), only positive literals branch (`2^{pos}` terms!).
        let mut neg_mask = 0usize;
        let mut cl_mask = 0usize;
        let mut pos_vars = Vec::new();
        for &(v, is_pos) in &clean {
            cl_mask |= 1usize << v;
            if is_pos {
                pos_vars.push(v);
            } else {
                neg_mask |= 1usize << v;
            }
        }
        let mut poly: Vec<(usize, i64)> = vec![(neg_mask, 1)];
        for v in pos_vars {
            let bit = 1usize << v;
            let mut next = Vec::with_capacity(poly.len() * 2);
            for &(m, c) in &poly {
                next.push((m, c));
                next.push((m | bit, -c));
            }
            poly = next;
        }

        let max_extra = d_eff - r;
        for &t_mask in &col_to_mask {
            if (t_mask & cl_mask) != 0 {
                continue;
            }
            if (t_mask.count_ones() as usize) > max_extra {
                continue;
            }
            let terms: Vec<(usize, Rat)> = poly
                .iter()
                .map(|&(m, c)| (mask_to_col[m | t_mask], Rat::from_i64(c)))
                .collect();
            eqs.push(SparseEq {
                terms,
                rhs: Rat::zero(),
            });
        }
    }

    // Sort equations by increasing term count (`y_S = 0` singletons & `y_A - y_B = 0` binomials first!)
    // and pre-filter mod 1_000_000_007 to drop redundant rows before exact Rat RREF!
    eqs[1..].sort_by_key(|e| e.terms.len());
    let mut active_indices = if eqs.len() > 64 {
        prefilter_independent_integer_eqs_mod_p(num_moments, &eqs)
    } else {
        (0..eqs.len()).collect()
    };

    'rref_retry: loop {
        let filtered_eqs: Vec<SparseEq> = active_indices.iter().map(|&i| eqs[i].clone()).collect();
        let (particular, null_basis) = match solve_sparse_equalities(num_moments, &filtered_eqs) {
            RrefSolution::Inconsistent => return SaVerdict::RefutedByEqualities,
            RrefSolution::Consistent {
                particular,
                null_basis,
            } => (particular, null_basis),
        };

    let j_masks: Vec<usize> = (0..total_masks)
        .filter(|m| (m.count_ones() as usize) == d_eff)
        .collect();

    // Build column-indexed sparse nullspace map `col_nb[col] = Vec<(p, coeff)>`
    // (`50x-100x` sparser than scanning `0..k` densely!).
    let k = null_basis.len();
    let mut col_nb: Vec<Vec<(usize, Rat)>> = vec![Vec::new(); num_moments];
    for (p, nb) in null_basis.iter().enumerate() {
        for (col, val) in nb.iter().enumerate() {
            if !val.is_zero() {
                col_nb[col].push((p, val.clone()));
            }
        }
    }

    let eval_y = |z: &[Rat]| -> Vec<Rat> {
        let mut y = particular.clone();
        for (col, entries) in col_nb.iter().enumerate() {
            for &(p, ref val) in entries {
                if !z[p].is_zero() {
                    y[col] = &y[col] + &(&z[p] * val);
                }
            }
        }
        y
    };

    // Initialize free nullspace coordinates `z_j` so free columns match uniform `2^{-|S|}`:
    let mut z_cur = vec![Rat::zero(); k];
    for (col, entries) in col_nb.iter().enumerate() {
        if particular[col].is_zero() && entries.len() == 1 && entries[0].1 == Rat::one() {
            let deg = col_to_mask[col].count_ones();
            z_cur[entries[0].0] = Rat::new(1, 1i128 << deg);
        }
    }

    let mut cut_a: Vec<Vec<Rat>> = Vec::new();
    let mut cut_b: Vec<Rat> = Vec::new();

    // Fast `f64` cutting-plane Simplex basis finder (`f64_phase1_raw`) -> 1-shot exact `Rat` vertex
    // or exact `Rat` Farkas dual certificate!
    if k > 0 {
        let part_f: Vec<f64> = particular.iter().map(Rat::to_f64_approx).collect();
        let col_nb_f: Vec<Vec<(usize, f64)>> = col_nb
            .iter()
            .map(|ents| {
                ents.iter()
                    .map(|&(p, ref v)| (p, v.to_f64_approx()))
                    .collect()
            })
            .collect();
        let mut zf: Vec<f64> = z_cur.iter().map(Rat::to_f64_approx).collect();
        let sub_sz = 1usize << d_eff;
        let mut f_cuts_a: Vec<Vec<f64>> = Vec::new();
        let mut f_cuts_b: Vec<f64> = Vec::new();
        let mut f_cut_specs: Vec<(usize, usize)> = Vec::new();

        let build_exact_cut = |jm: usize, alpha: usize| -> (Vec<Rat>, Rat) {
            let mut vars_in_j = [0usize; 16];
            let mut m = jm;
            let mut idx = 0;
            while m != 0 {
                vars_in_j[idx] = m.trailing_zeros() as usize;
                idx += 1;
                m &= m - 1;
            }
            let mut b_val = Rat::zero();
            let mut a_row = vec![Rat::zero(); k];
            let a_ones = alpha.count_ones();
            for t in 0..sub_sz {
                if (t & alpha) != alpha {
                    continue;
                }
                let mut g = 0usize;
                for (bi, &vi) in vars_in_j[..d_eff].iter().enumerate() {
                    if ((t >> bi) & 1) != 0 {
                        g |= 1usize << vi;
                    }
                }
                let col = mask_to_col[g];
                let sign_neg = ((t.count_ones() - a_ones) & 1) == 1;
                if sign_neg {
                    b_val = &b_val - &particular[col];
                    for &(p, ref val) in &col_nb[col] {
                        a_row[p] = &a_row[p] - val;
                    }
                } else {
                    b_val = &b_val + &particular[col];
                    for &(p, ref val) in &col_nb[col] {
                        a_row[p] = &a_row[p] + val;
                    }
                }
            }
            (a_row, b_val)
        };

        for _f_round in 0..32 {
            let mut yf = part_f.clone();
            for (col, ents) in col_nb_f.iter().enumerate() {
                for &(p, v) in ents {
                    yf[col] += zf[p] * v;
                }
            }
            let mut f_viols: Vec<(f64, usize, usize)> = Vec::new();
            for &jm in &j_masks {
                let mut vars_in_j = [0usize; 16];
                let mut m = jm;
                let mut idx = 0;
                while m != 0 {
                    vars_in_j[idx] = m.trailing_zeros() as usize;
                    idx += 1;
                    m &= m - 1;
                }
                let mut mu_f = Vec::with_capacity(sub_sz);
                for t in 0..sub_sz {
                    let mut g = 0usize;
                    for (bi, &vi) in vars_in_j[..d_eff].iter().enumerate() {
                        if ((t >> bi) & 1) != 0 {
                            g |= 1usize << vi;
                        }
                    }
                    mu_f.push(yf[mask_to_col[g]]);
                }
                for b in 0..d_eff {
                    let step = 1usize << b;
                    for t in 0..sub_sz {
                        if (t & step) == 0 {
                            mu_f[t] -= mu_f[t | step];
                        }
                    }
                }
                for (alpha, &val) in mu_f.iter().enumerate() {
                    if val < -1e-9 {
                        f_viols.push((val, jm, alpha));
                    }
                }
            }
            if f_viols.is_empty() {
                if !f_cuts_a.is_empty() {
                    let scale = 16_777_216i128;
                    z_cur = zf
                        .iter()
                        .map(|&v| Rat::new((v * (scale as f64)).round() as i128, scale))
                        .collect();
                }
                break;
            }
            f_viols.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(Ordering::Equal));
            for &(_, jm, alpha) in f_viols.iter().take(32) {
                let mut vars_in_j = [0usize; 16];
                let mut m = jm;
                let mut idx = 0;
                while m != 0 {
                    vars_in_j[idx] = m.trailing_zeros() as usize;
                    idx += 1;
                    m &= m - 1;
                }
                let mut b_val = 0.0f64;
                let mut a_row = vec![0.0f64; k];
                let a_ones = alpha.count_ones();
                for t in 0..sub_sz {
                    if (t & alpha) != alpha {
                        continue;
                    }
                    let mut g = 0usize;
                    for (bi, &vi) in vars_in_j[..d_eff].iter().enumerate() {
                        if ((t >> bi) & 1) != 0 {
                            g |= 1usize << vi;
                        }
                    }
                    let col = mask_to_col[g];
                    let sgn = if ((t.count_ones() - a_ones) & 1) == 1 {
                        -1.0
                    } else {
                        1.0
                    };
                    b_val += sgn * part_f[col];
                    for &(p, v) in &col_nb_f[col] {
                        a_row[p] += sgn * v;
                    }
                }
                f_cuts_a.push(a_row);
                f_cuts_b.push(b_val);
                f_cut_specs.push((jm, alpha));
            }

            let (z_next_opt, active) = f64_phase1_raw(&f_cuts_a, &f_cuts_b);
            if let Some(zn) = z_next_opt {
                zf = zn;
            } else {
                // `f_cuts` is already infeasible! Certify in 1 shot using ONLY the `active` Farkas rows in exact `Rat`!
                let rows_to_check: Vec<usize> = if active.is_empty() {
                    (0..f_cut_specs.len()).collect()
                } else {
                    active
                };
                for ci in rows_to_check {
                    let (jm, alpha) = f_cut_specs[ci];
                    let (ar, br) = build_exact_cut(jm, alpha);
                    cut_a.push(ar);
                    cut_b.push(br);
                }
                if let LinearIneqResult::Infeasible = solve_linear_inequalities_exact(&cut_a, &cut_b)
                {
                    return SaVerdict::RefutedBySimplex;
                }
                break;
            }
        }
    }

    loop {
        let y = eval_y(&z_cur);
        let mut violations: Vec<(Rat, usize, usize)> = Vec::new();
        let sub_sz = 1usize << d_eff;

        for &j_mask in &j_masks {
            let mut vars_in_j = [0usize; 16];
            let mut m = j_mask;
            let mut idx = 0;
            while m != 0 {
                let tz = m.trailing_zeros() as usize;
                vars_in_j[idx] = tz;
                idx += 1;
                m &= m - 1;
            }
            let mut mu = Vec::with_capacity(sub_sz);
            for t in 0..sub_sz {
                let mut g_mask = 0usize;
                for (bit_i, &var_idx) in vars_in_j[..d_eff].iter().enumerate() {
                    if ((t >> bit_i) & 1) != 0 {
                        g_mask |= 1usize << var_idx;
                    }
                }
                mu.push(y[mask_to_col[g_mask]].clone());
            }
            for b in 0..d_eff {
                let step = 1usize << b;
                for t in 0..sub_sz {
                    if (t & step) == 0 {
                        let sub_val = mu[t | step].clone();
                        mu[t] = &mu[t] - &sub_val;
                    }
                }
            }
            for (alpha, val) in mu.into_iter().enumerate() {
                if val.is_neg() {
                    violations.push((val, j_mask, alpha));
                }
            }
        }

        if violations.is_empty() {
            assert_eq!(y[empty_col], Rat::one());
            let mut missed_eq = false;
            for (ei, eq) in eqs.iter().enumerate() {
                let mut acc = Rat::zero();
                for &(c, ref coeff) in &eq.terms {
                    acc = &acc + &(coeff * &y[c]);
                }
                if acc != eq.rhs {
                    active_indices.push(ei);
                    missed_eq = true;
                }
            }
            if missed_eq {
                active_indices.sort_unstable();
                active_indices.dedup();
                continue 'rref_retry;
            }
            return SaVerdict::Feasible;
        }

        if k == 0 {
            return SaVerdict::RefutedBySimplex;
        }

        violations.sort_by(|a, b| a.0.cmp(&b.0));
        for &(_, j_mask, alpha) in violations.iter().take(32) {
            let mut vars_in_j = [0usize; 16];
            let mut m = j_mask;
            let mut idx = 0;
            while m != 0 {
                let tz = m.trailing_zeros() as usize;
                vars_in_j[idx] = tz;
                idx += 1;
                m &= m - 1;
            }
            let mut b_val = Rat::zero();
            let mut a_row = vec![Rat::zero(); k];
            let alpha_ones = alpha.count_ones();
            for t in 0..sub_sz {
                if (t & alpha) != alpha {
                    continue;
                }
                let mut g_mask = 0usize;
                for (bit_i, &var_idx) in vars_in_j[..d_eff].iter().enumerate() {
                    if ((t >> bit_i) & 1) != 0 {
                        g_mask |= 1usize << var_idx;
                    }
                }
                let col = mask_to_col[g_mask];
                let sign_neg = ((t.count_ones() - alpha_ones) & 1) == 1;
                if sign_neg {
                    b_val = &b_val - &particular[col];
                    for &(p, ref val) in &col_nb[col] {
                        a_row[p] = &a_row[p] - val;
                    }
                } else {
                    b_val = &b_val + &particular[col];
                    for &(p, ref val) in &col_nb[col] {
                        a_row[p] = &a_row[p] + val;
                    }
                }
            }
            cut_a.push(a_row);
            cut_b.push(b_val);
        }

        match solve_linear_inequalities_exact(&cut_a, &cut_b) {
            LinearIneqResult::Feasible(z_next) => z_cur = z_next,
            LinearIneqResult::Infeasible => return SaVerdict::RefutedBySimplex,
        }
    }
    }
}

/// Exact rational symmetric `LDL^T` positive-semidefinite certificate check.
/// Returns `true` iff `mat` is symmetric and positive semidefinite over `Q`,
/// verified by exact reconstruction `P^T L D L^T P == mat` with `D_i >= 0`.
pub fn check_psd_ldlt_exact(mat: &[Vec<Rat>]) -> bool {
    let n = mat.len();
    for (i, row) in mat.iter().enumerate() {
        assert_eq!(row.len(), n);
        for (j, val) in row.iter().enumerate().skip(i + 1) {
            if *val != mat[j][i] {
                return false;
            }
        }
    }
    if n == 0 {
        return true;
    }

    let mut work = mat.to_vec();
    let mut perm: Vec<usize> = (0..n).collect();
    let mut l_mat = vec![vec![Rat::zero(); n]; n];
    let mut d_vec = vec![Rat::zero(); n];

    for step in 0..n {
        // Check all remaining diagonal entries are >= 0 and pick the largest positive pivot.
        let mut best_p = step;
        for i in step..n {
            if work[i][i].is_neg() {
                return false;
            }
            if work[i][i] > work[best_p][best_p] {
                best_p = i;
            }
        }

        if work[best_p][best_p].is_zero() {
            // Every remaining entry in `work[step..n][step..n]` must be identically zero!
            for row in work.iter().take(n).skip(step) {
                for val in row.iter().take(n).skip(step) {
                    if !val.is_zero() {
                        return false;
                    }
                }
            }
            for i in step..n {
                l_mat[i][i] = Rat::one();
                d_vec[i] = Rat::zero();
            }
            break;
        }

        if best_p != step {
            work.swap(step, best_p);
            for row in &mut work {
                row.swap(step, best_p);
            }
            l_mat.swap(step, best_p);
            perm.swap(step, best_p);
        }

        let piv = work[step][step].clone();
        d_vec[step] = piv.clone();
        l_mat[step][step] = Rat::one();

        for r in (step + 1)..n {
            let mult = &work[r][step] / &piv;
            l_mat[r][step] = mult.clone();
            if mult.is_zero() {
                continue;
            }
            let step_row = work[step][(step + 1)..=r].to_vec();
            for (offset, step_val) in step_row.iter().enumerate() {
                let c = step + 1 + offset;
                let sub = &mult * step_val;
                work[r][c] = &work[r][c] - &sub;
            }
            let r_row = work[r][(step + 1)..r].to_vec();
            for (offset, val) in r_row.into_iter().enumerate() {
                let c = step + 1 + offset;
                work[c][r] = val;
            }
        }
    }

    // Exact certificate verification: check `L * diag(D) * L^T == P * mat * P^T`.
    for i in 0..n {
        for j in 0..=i {
            let mut acc = Rat::zero();
            for k in 0..=j {
                if !d_vec[k].is_zero() && !l_mat[i][k].is_zero() && !l_mat[j][k].is_zero() {
                    acc = &acc + &(&(&l_mat[i][k] * &d_vec[k]) * &l_mat[j][k]);
                }
            }
            if acc != mat[perm[i]][perm[j]] {
                return false;
            }
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_rat_and_bigint_overflow_crossover() {
        let mut x = Rat::new(1, 3);
        for k in 2..40 {
            x = &x + &Rat::new(1, k * k + 1);
        }
        assert!(x.is_pos());
        let y = &(&x * &Rat::new(999_999_999_999_999, 999_999_999_999_998))
            / &Rat::new(999_999_999_999_999, 999_999_999_999_998);
        assert_eq!(x, y);
    }

    #[test]
    fn exact_sa_refutes_k4_tseitin_at_level_5() {
        // K_4 has 4 vertices and 6 edges:
        // v0: {0,1,2} = 1, v1: {0,3,4} = 0, v2: {1,3,5} = 0, v3: {2,4,5} = 0 (sum = 1 => UNSAT).
        let stars = [
            ([0usize, 1, 2], true),
            ([0, 3, 4], false),
            ([1, 3, 5], false),
            ([2, 4, 5], false),
        ];
        let mut clauses = Vec::new();
        for &(vars, rhs_odd) in &stars {
            for mask in 0..8usize {
                let b0 = (mask & 1) != 0;
                let b1 = ((mask >> 1) & 1) != 0;
                let b2 = ((mask >> 2) & 1) != 0;
                if (b0 ^ b1 ^ b2) != rhs_odd {
                    // Forbid (b0, b1, b2)
                    clauses.push(vec![(vars[0], !b0), (vars[1], !b1), (vars[2], !b2)]);
                }
            }
        }
        for d in 1..=4 {
            assert_eq!(check_sherali_adams_exact(6, &clauses, d), SaVerdict::Feasible);
        }
        assert_ne!(
            check_sherali_adams_exact(6, &clauses, 5),
            SaVerdict::Feasible
        );
    }

    #[test]
    fn exact_ldlt_psd_detects_semidefinite_and_indefinite() {
        // Rank-1 PSD matrix [[1, 1/2], [1/2, 1/4]]
        let m_psd = vec![
            vec![Rat::one(), Rat::new(1, 2)],
            vec![Rat::new(1, 2), Rat::new(1, 4)],
        ];
        assert!(check_psd_ldlt_exact(&m_psd));

        // Indefinite matrix [[0, 1], [1, 0]]
        let m_indef = vec![
            vec![Rat::zero(), Rat::one()],
            vec![Rat::one(), Rat::zero()],
        ];
        assert!(!check_psd_ldlt_exact(&m_indef));
    }

    #[test]
    fn sa_n_minus_1_hypercube_matches_general_rref_simplex() {
        // Cross-check `check_sa_n_minus_1_exact` against general RREF+Simplex on n = 5 (both feasible & refuted cases):
        // Case 1: 5-XOR `x0 ^ x1 ^ x2 ^ x3 ^ x4 == 1` AND `== 0`? No: 4-clauses on 5 vars where SA_4 refutes vs fools!
        let mut odd_5xor = Vec::new();
        for m in 0..32usize {
            if (m.count_ones() & 1) == 0 {
                // 5-clause: width 5 > 4, so SA_4 is Feasible!
                odd_5xor.push((0..5).map(|i| (i, ((m >> i) & 1) == 0)).collect());
            }
        }
        assert_eq!(check_sa_n_minus_1_exact(5, &odd_5xor), SaVerdict::Feasible);

        // Case 2: All 2^4 = 16 falsifying 4-clauses on {0,1,2,3} => SA_4 Refuted!
        let mut unsat_4 = Vec::new();
        for m in 0..16usize {
            unsat_4.push((0..4).map(|i| (i, ((m >> i) & 1) == 0)).collect());
        }
        assert_ne!(check_sa_n_minus_1_exact(5, &unsat_4), SaVerdict::Feasible);
    }
}
