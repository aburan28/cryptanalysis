//! Quadratic-quotient Horner-GCD (`qq-horner-gcd`) split-graph secant relation
//! solving, Prym/bielliptic cover pushforward & dual-projection controls, and
//! coordinate-only end-to-end prime-field ECDLP evaluation.
//!
//! All experiments operate strictly on public toy or historical fixture curves.
//! Every field operation inside algebraic decomposition, witness verification,
//! linear algebra, Prym cover interpolation, and coordinate-only DLP walks is
//! counted deterministically.

use super::f4_fp::{
    addmod, eval, f4, invmod, mulmod, normalise, powmod, reduce, with_field_op_counting, F4Options,
    FieldOpCounts, Ordering, Poly,
};
use super::groebner_f4::cmp_monomial;
use clap::{Args, Subcommand};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

const MAX_PAIR_DEGREE: u32 = 32;
const CZ_SHIFT_CAP: u64 = 4096;
const SIGN_BRANCHES: [[i8; 2]; 4] = [[1, 1], [1, -1], [-1, 1], [-1, -1]];

pub type Point = [u64; 2];
pub type Roots = BTreeSet<Vec<u64>>;

#[derive(Args, Clone, Debug)]
pub struct QqPrymCliArgs {
    #[command(subcommand)]
    pub action: QqPrymAction,
}

#[derive(Subcommand, Clone, Debug)]
pub enum QqPrymAction {
    /// Run the full preregistered Track A + Track B + Track C study and write JSON receipts.
    Suite(SuiteRunArgs),
    /// Coordinate-only single-target ECDLP solver (`eval_point(E, G, Q)` backend).
    SolveTarget(SolveTargetCliArgs),
}

#[derive(Args, Clone, Debug)]
pub struct SuiteRunArgs {
    /// Unpacked `run-20261031T201044Z` root directory for Track A historical panel.
    #[arg(long)]
    pub historical_run_root: Option<PathBuf>,
    /// Historical `inputs.json` manifest (defaults to `research/prime_field_relation_next_20261211/split_graph/inputs.json`).
    #[arg(long)]
    pub historical_inputs: Option<PathBuf>,
    /// Study `PROTOCOL.json`.
    #[arg(long)]
    pub protocol: PathBuf,
    /// Study `SEEDS.json`.
    #[arg(long)]
    pub seeds: PathBuf,
    /// Compact summary JSON output path (< 64 KiB).
    #[arg(long)]
    pub summary_out: PathBuf,
    /// Optional full raw JSON output path (for external store / `.xz` archiving).
    #[arg(long)]
    pub full_raw_out: Option<PathBuf>,
}

#[derive(Args, Clone, Debug)]
pub struct SolveTargetCliArgs {
    #[arg(long)]
    pub p: u64,
    #[arg(long)]
    pub a: u64,
    #[arg(long)]
    pub b: u64,
    #[arg(long)]
    pub gx: u64,
    #[arg(long)]
    pub gy: u64,
    #[arg(long)]
    pub order: u64,
    #[arg(long)]
    pub qx: u64,
    #[arg(long)]
    pub qy: u64,
    #[arg(long, default_value_t = 3)]
    pub degree: usize,
    #[arg(long, default_value_t = 0x627d_95d5_a324_5177)]
    pub seed: u64,
    /// Solver arm: `qq-horner-gcd` | `qq-horner-pseudogcd` | `degree-preserving-f4` | `same-base-dense-f4` | `pollard-rho`.
    #[arg(long, default_value = "qq-horner-gcd")]
    pub arm: String,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
pub struct Ops {
    pub field_adds: u64,
    pub field_muls: u64,
    pub field_inversions: u64,
    pub hash_calls: u64,
    pub primality_trial_divisions: u64,
    pub group_calls: u64,
    pub group_doublings: u64,
}

impl Ops {
    fn from_f4(counts: FieldOpCounts) -> Self {
        Self {
            field_adds: counts.field_adds,
            field_muls: counts.field_muls,
            field_inversions: counts.field_inversions,
            ..Self::default()
        }
    }

    pub fn charged_field_ops(&self) -> u64 {
        self.field_adds + self.field_muls + self.field_inversions
    }

    pub fn add_assign(&mut self, other: &Self) {
        self.field_adds += other.field_adds;
        self.field_muls += other.field_muls;
        self.field_inversions += other.field_inversions;
        self.hash_calls += other.hash_calls;
        self.primality_trial_divisions += other.primality_trial_divisions;
        self.group_calls += other.group_calls;
        self.group_doublings += other.group_doublings;
    }

    pub fn added(mut self, other: &Self) -> Self {
        self.add_assign(other);
        self
    }
}

#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
pub struct BookkeepingStats {
    pub f4_runs: u64,
    pub f4_matrix_rows: u64,
    pub fglm_projections: u64,
    pub fglm_quotient_steps: u64,
    pub horner_steps: u64,
    pub univariate_gcd_steps: u64,
    pub root_split_steps: u64,
}

impl BookkeepingStats {
    pub fn total_native_steps(&self) -> u64 {
        self.f4_runs
            + self.f4_matrix_rows
            + self.fglm_projections
            + self.fglm_quotient_steps
            + self.horner_steps
            + self.univariate_gcd_steps
            + self.root_split_steps
    }

    pub fn add_assign(&mut self, other: &Self) {
        self.f4_runs += other.f4_runs;
        self.f4_matrix_rows += other.f4_matrix_rows;
        self.fglm_projections += other.fglm_projections;
        self.fglm_quotient_steps += other.fglm_quotient_steps;
        self.horner_steps += other.horner_steps;
        self.univariate_gcd_steps += other.univariate_gcd_steps;
        self.root_split_steps += other.root_split_steps;
    }
}

#[derive(Clone, Debug)]
struct CounterField {
    p: u64,
    ops: Ops,
}

impl CounterField {
    fn new(p: u64) -> Self {
        assert!(
            p > 3,
            "prime-field secant/Prym arithmetic requires odd prime p > 3"
        );
        Self {
            p,
            ops: Ops::default(),
        }
    }

    fn add(&mut self, a: u64, b: u64) -> u64 {
        self.ops.field_adds += 1;
        (a + b) % self.p
    }

    fn sub(&mut self, a: u64, b: u64) -> u64 {
        self.ops.field_adds += 1;
        (a + self.p - (b % self.p)) % self.p
    }

    fn mul(&mut self, a: u64, b: u64) -> u64 {
        self.ops.field_muls += 1;
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    fn pow(&mut self, mut a: u64, mut n: u64) -> u64 {
        let mut out = 1;
        a %= self.p;
        while n > 0 {
            if n & 1 == 1 {
                out = self.mul(out, a);
            }
            n >>= 1;
            if n > 0 {
                a = self.mul(a, a);
            }
        }
        out
    }

    fn inv(&mut self, a: u64) -> u64 {
        assert_ne!(a % self.p, 0, "division by zero in exact field arithmetic");
        self.ops.field_inversions += 1;
        self.pow(a, self.p - 2)
    }

    fn eval(&mut self, h: &[u64], x: u64) -> u64 {
        h.iter().rev().fold(0, |acc, c| {
            let prod = self.mul(acc, x);
            self.add(prod, *c)
        })
    }

    fn hash(&mut self, domain: &str, words: &[u64]) -> [u8; 32] {
        self.ops.hash_calls += 1;
        hash_words(domain, words)
    }

    fn prime(&mut self, n: u64) -> bool {
        if n < 2 {
            return false;
        }
        let mut d = 2u64;
        while d * d <= n {
            self.ops.primality_trial_divisions += 1;
            if n.is_multiple_of(d) {
                return false;
            }
            d += 1;
        }
        true
    }
}

pub fn hash_words(domain: &str, words: &[u64]) -> [u8; 32] {
    let mut h = Sha256::new();
    h.update(domain.as_bytes());
    h.update([0]);
    for w in words {
        h.update(w.to_be_bytes());
    }
    h.finalize().into()
}

fn word_be(bytes: &[u8]) -> u64 {
    let mut arr = [0u8; 8];
    arr.copy_from_slice(&bytes[..8]);
    u64::from_be_bytes(arr)
}

fn digest(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

fn trim(mut p: Vec<u64>) -> Vec<u64> {
    while p.last() == Some(&0) {
        p.pop();
    }
    p
}

// ---------------------------------------------------------------------------
// Counted univariate F_p[m] operations (run inside `with_field_op_counting`)
// ---------------------------------------------------------------------------

fn upoly_add(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let ai = a.get(i).copied().unwrap_or(0);
        let bi = b.get(i).copied().unwrap_or(0);
        *slot = if ai == 0 {
            bi
        } else if bi == 0 {
            ai
        } else {
            addmod(ai, bi, p)
        };
    }
    trim(out)
}

fn upoly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let ai = a.get(i).copied().unwrap_or(0);
        let bi = b.get(i).copied().unwrap_or(0);
        *slot = if bi == 0 {
            ai
        } else {
            addmod(ai, (p - bi) % p, p)
        };
    }
    trim(out)
}

fn upoly_neg(a: &[u64], p: u64) -> Vec<u64> {
    a.iter()
        .map(|c| if *c == 0 { 0 } else { addmod(0, p - *c, p) })
        .collect()
}

fn upoly_scale(a: &[u64], s: u64, p: u64) -> Vec<u64> {
    let s = s % p;
    if s == 0 || a.is_empty() {
        return vec![];
    }
    if s == 1 {
        return a.to_vec();
    }
    trim(
        a.iter()
            .map(|c| if *c == 0 { 0 } else { mulmod(*c, s, p) })
            .collect(),
    )
}

fn upoly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut out = vec![0; a.len() + b.len() - 1];
    for (i, c) in a.iter().enumerate() {
        if *c == 0 {
            continue;
        }
        for (j, d) in b.iter().enumerate() {
            if *d == 0 {
                continue;
            }
            let prod = if *c == 1 {
                *d
            } else if *d == 1 {
                *c
            } else {
                mulmod(*c, *d, p)
            };
            out[i + j] = if out[i + j] == 0 {
                prod
            } else {
                addmod(out[i + j], prod, p)
            };
        }
    }
    trim(out)
}

/// Multiply `a(m)` by `u(m) = m^2 - r` in `F_p[m]`.
fn upoly_mul_u(a: &[u64], r: u64, p: u64) -> Vec<u64> {
    if a.is_empty() {
        return vec![];
    }
    let mut shifted = vec![0; a.len() + 2];
    shifted[2..].copy_from_slice(a);
    if r == 0 {
        return trim(shifted);
    }
    let neg_r = (p - (r % p)) % p;
    for (i, c) in a.iter().enumerate() {
        if *c != 0 {
            let term = mulmod(*c, neg_r, p);
            shifted[i] = if shifted[i] == 0 {
                term
            } else {
                addmod(shifted[i], term, p)
            };
        }
    }
    trim(shifted)
}

fn upoly_monic(a: &[u64], p: u64) -> Result<Vec<u64>, String> {
    let Some(lead) = a.last().copied() else {
        return Err("zero polynomial has no monic form".into());
    };
    if lead == 1 {
        return Ok(a.to_vec());
    }
    let inv = invmod(lead, p);
    Ok(a.iter()
        .map(|c| if *c == 0 { 0 } else { mulmod(*c, inv, p) })
        .collect())
}

fn upoly_divrem(
    a: &[u64],
    b: &[u64],
    p: u64,
    book: &mut BookkeepingStats,
) -> Result<(Vec<u64>, Vec<u64>), String> {
    if b.is_empty() {
        return Err("polynomial division by zero".into());
    }
    if a.len() < b.len() {
        return Ok((vec![], a.to_vec()));
    }
    let mut r = a.to_vec();
    let mut q = vec![0; a.len() - b.len() + 1];
    let lead_b = *b.last().unwrap();
    let inv_b = if lead_b == 1 { 1 } else { invmod(lead_b, p) };
    while r.len() >= b.len() && !r.is_empty() {
        book.univariate_gcd_steps += 1;
        let shift = r.len() - b.len();
        let lead_r = *r.last().unwrap();
        let scale = if inv_b == 1 {
            lead_r
        } else {
            mulmod(lead_r, inv_b, p)
        };
        q[shift] = scale;
        for (j, coeff) in b.iter().enumerate() {
            if *coeff != 0 {
                let prod = if *coeff == 1 {
                    scale
                } else {
                    mulmod(scale, *coeff, p)
                };
                r[shift + j] = addmod(r[shift + j], (p - prod) % p, p);
            }
        }
        r = trim(r);
    }
    Ok((trim(q), r))
}

fn upoly_gcd(
    mut a: Vec<u64>,
    mut b: Vec<u64>,
    p: u64,
    book: &mut BookkeepingStats,
) -> Result<Vec<u64>, String> {
    a = trim(a);
    b = trim(b);
    if a.is_empty() && b.is_empty() {
        return Err("gcd(0, 0) encountered".into());
    }
    if a.is_empty() {
        return upoly_monic(&b, p);
    }
    while !b.is_empty() {
        let (_, rem) = upoly_divrem(&a, &b, p, book)?;
        a = b;
        b = rem;
    }
    upoly_monic(&a, p)
}

/// Inversion-free pseudo-remainder of `a(m)` modulo `b(m)` in `F_p[m]`.
/// Preserves common roots with `b(m)` while performing ZERO field inversions.
fn upoly_pseudorem(
    a: &[u64],
    b: &[u64],
    p: u64,
    book: &mut BookkeepingStats,
) -> Result<Vec<u64>, String> {
    if b.is_empty() {
        return Err("polynomial pseudo-division by zero".into());
    }
    if a.len() < b.len() {
        return Ok(a.to_vec());
    }
    if b.len() == 1 {
        return Ok(vec![]);
    }
    let nb = b.len();
    let lead_b = b[nb - 1];
    // Fused 2-step linear-quotient fast path (`deg(a) == deg(b) + 1`), covering ~99% of GCD steps
    // in 3n muls instead of 4n muls with zero inversions.
    if a.len() == nb + 1 {
        let n = nb - 1;
        let lead_a = a[n + 1];
        let t1 = if a[n] == 0 {
            0
        } else if lead_b == 1 {
            a[n]
        } else {
            mulmod(lead_b, a[n], p)
        };
        let t2 = if b[n - 1] == 0 {
            0
        } else if lead_a == 1 {
            b[n - 1]
        } else {
            mulmod(lead_a, b[n - 1], p)
        };
        let rn1 = if t2 == 0 {
            t1
        } else {
            addmod(t1, (p - t2) % p, p)
        };
        let mut out = vec![0u64; n];
        if rn1 == 0 {
            book.univariate_gcd_steps += 1;
            for (k, slot) in out.iter_mut().enumerate() {
                let u1 = if a[k] == 0 {
                    0
                } else if lead_b == 1 {
                    a[k]
                } else {
                    mulmod(lead_b, a[k], p)
                };
                let bk_prev = if k == 0 { 0 } else { b[k - 1] };
                let u2 = if bk_prev == 0 {
                    0
                } else if lead_a == 1 {
                    bk_prev
                } else {
                    mulmod(lead_a, bk_prev, p)
                };
                *slot = if u2 == 0 {
                    u1
                } else {
                    addmod(u1, (p - u2) % p, p)
                };
            }
            return Ok(trim(out));
        }
        book.univariate_gcd_steps += 2;
        let bn2 = if lead_b == 1 {
            1
        } else {
            mulmod(lead_b, lead_b, p)
        };
        let c1 = if lead_b == 1 {
            lead_a
        } else if lead_a == 1 {
            lead_b
        } else {
            mulmod(lead_b, lead_a, p)
        };
        for (k, slot) in out.iter_mut().enumerate() {
            let u1 = if a[k] == 0 {
                0
            } else if bn2 == 1 {
                a[k]
            } else {
                mulmod(bn2, a[k], p)
            };
            let bk_prev = if k == 0 { 0 } else { b[k - 1] };
            let u2 = if bk_prev == 0 {
                0
            } else if c1 == 1 {
                bk_prev
            } else {
                mulmod(c1, bk_prev, p)
            };
            let u3 = if b[k] == 0 {
                0
            } else if rn1 == 1 {
                b[k]
            } else {
                mulmod(rn1, b[k], p)
            };
            let sub23 = if u2 == 0 {
                u3
            } else if u3 == 0 {
                u2
            } else {
                addmod(u2, u3, p)
            };
            *slot = if sub23 == 0 {
                u1
            } else {
                addmod(u1, (p - sub23) % p, p)
            };
        }
        return Ok(trim(out));
    }
    let mut r = a.to_vec();
    while r.len() >= nb && !r.is_empty() {
        book.univariate_gcd_steps += 1;
        let nr = r.len();
        let shift = nr - nb;
        let lead_r = r[nr - 1];
        r.pop();
        if lead_b != 1 {
            for coeff in &mut r {
                if *coeff != 0 {
                    *coeff = mulmod(*coeff, lead_b, p);
                }
            }
        }
        for (j, &b_coeff) in b[..nb - 1].iter().enumerate() {
            if b_coeff != 0 {
                let prod = if b_coeff == 1 {
                    lead_r
                } else if lead_r == 1 {
                    b_coeff
                } else {
                    mulmod(lead_r, b_coeff, p)
                };
                let idx = shift + j;
                r[idx] = if r[idx] == 0 {
                    addmod(0, (p - prod) % p, p)
                } else {
                    addmod(r[idx], (p - prod) % p, p)
                };
            }
        }
        r = trim(r);
    }
    Ok(r)
}

/// Inversion-free Euclidean GCD in `F_p[m]`: avoids per-step `invmod` calls and
/// early-exits immediately whenever a remainder becomes a nonzero constant.
fn upoly_pseudogcd(
    mut a: Vec<u64>,
    mut b: Vec<u64>,
    p: u64,
    book: &mut BookkeepingStats,
) -> Result<Vec<u64>, String> {
    a = trim(a);
    b = trim(b);
    if a.is_empty() && b.is_empty() {
        return Err("pseudogcd(0, 0) encountered".into());
    }
    if a.is_empty() {
        return if b.len() <= 1 {
            Ok(vec![1])
        } else {
            upoly_monic(&b, p)
        };
    }
    if a.len() == 1 {
        return Ok(vec![1]);
    }
    while !b.is_empty() {
        if b.len() == 1 {
            return Ok(vec![1]);
        }
        let rem = upoly_pseudorem(&a, &b, p, book)?;
        a = b;
        b = rem;
    }
    if a.len() <= 1 {
        Ok(vec![1])
    } else {
        upoly_monic(&a, p)
    }
}

fn upoly_eval(a: &[u64], x: u64, p: u64) -> u64 {
    a.iter().rev().fold(0, |acc, c| {
        let prod = if acc == 0 { 0 } else { mulmod(acc, x, p) };
        if *c == 0 {
            prod
        } else {
            addmod(prod, *c, p)
        }
    })
}

fn upoly_powmod(
    base: &[u64],
    mut exponent: u64,
    modulus: &[u64],
    p: u64,
    book: &mut BookkeepingStats,
) -> Result<Vec<u64>, String> {
    let mut out = vec![1];
    let mut b = upoly_divrem(base, modulus, p, book)?.1;
    while exponent > 0 {
        if exponent & 1 == 1 {
            let prod = upoly_mul(&out, &b, p);
            out = upoly_divrem(&prod, modulus, p, book)?.1;
        }
        exponent >>= 1;
        if exponent > 0 {
            let sq = upoly_mul(&b, &b, p);
            b = upoly_divrem(&sq, modulus, p, book)?.1;
        }
    }
    Ok(out)
}

fn tonelli_shanks_counted(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if powmod(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(powmod(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while powmod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = powmod(z, q, p);
    let mut t = powmod(n, q, p);
    let mut r = powmod(n, q.div_ceil(2), p);
    loop {
        if t == 0 {
            return Some(0);
        }
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut t2i = mulmod(t, t, p);
        while t2i != 1 {
            t2i = mulmod(t2i, t2i, p);
            i += 1;
            if i >= m {
                return None;
            }
        }
        let b = powmod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mulmod(b, b, p);
        t = mulmod(t, c, p);
        r = mulmod(r, b, p);
    }
}

fn split_linear_factors(
    g: &[u64],
    p: u64,
    out: &mut Vec<u64>,
    book: &mut BookkeepingStats,
) -> Result<(), String> {
    match g.len() {
        0 | 1 => return Ok(()),
        2 => {
            book.root_split_steps += 1;
            let lead = g[1];
            let neg_c0 = if g[0] == 0 { 0 } else { addmod(0, p - g[0], p) };
            let root = if lead == 1 {
                neg_c0
            } else {
                let inv = invmod(lead, p);
                mulmod(neg_c0, inv, p)
            };
            out.push(root);
            return Ok(());
        }
        _ => {}
    }
    let degree = g.len() - 1;
    for shift in 1..=CZ_SHIFT_CAP {
        book.root_split_steps += 1;
        let x_plus_a = vec![shift % p, 1];
        let powered = upoly_powmod(&x_plus_a, (p - 1) / 2, g, p, book)?;
        let candidate = upoly_sub(&powered, &[1], p);
        if candidate.is_empty() {
            continue;
        }
        let divisor = upoly_gcd(g.to_vec(), candidate, p, book)?;
        if divisor.len() > 1 && divisor.len() - 1 < degree {
            let (quotient, remainder) = upoly_divrem(g, &divisor, p, book)?;
            if !remainder.is_empty() {
                return Err("nonexact univariate factor division".into());
            }
            split_linear_factors(&divisor, p, out, book)?;
            split_linear_factors(&upoly_monic(&quotient, p)?, p, out, book)?;
            return Ok(());
        }
    }
    Err("deterministic Cantor-Zassenhaus shift cap".into())
}

/// Non-enumerative rational root finder in `F_p[m]` (never scans field elements).
/// Uses O(1) direct formula for degree 0/1, discriminant + Tonelli-Shanks for
/// degree 2, and `gcd(f, m^p - m)` + Cantor-Zassenhaus for degree >= 3.
fn rational_roots_fast(
    coefficients: &[u64],
    p: u64,
    book: &mut BookkeepingStats,
) -> Result<Vec<u64>, String> {
    let f = trim(coefficients.to_vec());
    match f.len() {
        0 | 1 => return Ok(vec![]),
        2 => {
            book.root_split_steps += 1;
            let neg_c0 = if f[0] == 0 { 0 } else { addmod(0, p - f[0], p) };
            let root = if f[1] == 1 {
                neg_c0
            } else {
                mulmod(neg_c0, invmod(f[1], p), p)
            };
            return Ok(vec![root]);
        }
        3 => {
            book.root_split_steps += 1;
            let f = upoly_monic(&f, p)?;
            let b = f[1];
            let c = f[0];
            let b2 = mulmod(b, b, p);
            let four_c = mulmod(4 % p, c, p);
            let disc = addmod(b2, (p - four_c) % p, p);
            let inv2 = invmod(2, p);
            let neg_b = if b == 0 { 0 } else { addmod(0, p - b, p) };
            if disc == 0 {
                return Ok(vec![mulmod(neg_b, inv2, p)]);
            }
            let Some(sq) = tonelli_shanks_counted(disc, p) else {
                return Ok(vec![]);
            };
            let mut r1 = mulmod(addmod(neg_b, sq, p), inv2, p);
            let mut r2 = mulmod(addmod(neg_b, (p - sq) % p, p), inv2, p);
            if r1 > r2 {
                std::mem::swap(&mut r1, &mut r2);
            }
            return Ok(if r1 == r2 { vec![r1] } else { vec![r1, r2] });
        }
        _ => {}
    }
    let f = upoly_monic(&f, p)?;
    let x = vec![0, 1];
    let xp = upoly_powmod(&x, p, &f, p, book)?;
    let xpmx = upoly_sub(&xp, &x, p);
    let rational = if xpmx.is_empty() {
        f
    } else {
        upoly_gcd(f, xpmx, p, book)?
    };
    if rational.len() <= 1 {
        return Ok(vec![]);
    }
    let mut roots = Vec::new();
    split_linear_factors(&rational, p, &mut roots, book)?;
    roots.sort_unstable();
    roots.dedup();
    if roots.len() != rational.len() - 1 || roots.iter().any(|r| upoly_eval(&rational, *r, p) != 0)
    {
        return Err("incomplete univariate linear-factor extraction".into());
    }
    Ok(roots)
}

/// Divide `h(T)` by `Q_m(T) = T^2 - u(m)T + v(m)` in `F_p[m][T]` via Horner recurrence:
/// returns `(A_h(m), B_h(m))` such that `h(T) = Quotient(m,T)*Q_m(T) + A_h(m)*T + B_h(m)`.
pub fn quadratic_quotient_horner(
    h_low_to_high: &[u64],
    r: u64,
    v_poly: &[u64],
    p: u64,
    book: &mut BookkeepingStats,
) -> (Vec<u64>, Vec<u64>) {
    let h = trim(h_low_to_high.to_vec());
    if h.is_empty() {
        return (vec![], vec![]);
    }
    if h.len() == 1 {
        return (vec![], vec![h[0]]);
    }
    let mut a = vec![*h.last().unwrap()];
    let mut b = vec![h[h.len() - 2]];
    for k in (0..h.len() - 2).rev() {
        book.horner_steps += 1;
        let au = upoly_mul_u(&a, r, p);
        let av = upoly_mul(&a, v_poly, p);
        let next_a = upoly_add(&au, &b, p);
        let hk = if h[k] == 0 { vec![] } else { vec![h[k]] };
        let next_b = upoly_sub(&hk, &av, p);
        a = next_a;
        b = next_b;
    }
    (a, b)
}

/// Core non-enumerative `qq-horner-gcd` four-branch secant solver.
/// Returns the exact `[x, z, m]` rational root sets for `[(1,1), (1,-1), (-1,1), (-1,-1)]`.
pub fn solve_four_branches_qq_inner(
    curve_a: u64,
    p: u64,
    target: Point,
    h_low_to_high: &[u64],
    nongraph_member: Option<&[u64]>,
    include_tangent: bool,
    book: &mut BookkeepingStats,
) -> Result<[Roots; 4], String> {
    let (r, s) = (target[0] % p, target[1] % p);
    let neg_r = if r == 0 { 0 } else { addmod(0, p - r, p) };
    let u_poly = vec![neg_r, 0, 1]; // m^2 - r
    let r2 = mulmod(r, r, p);
    let v0 = addmod(r2, curve_a % p, p);
    let two_s = addmod(s, s, p);
    let v_poly = trim(vec![v0, two_s, r]); // r*m^2 + 2*s*m + r^2 + A

    // Delta(m) = u(m)^2 - 4*v(m)
    let u2 = upoly_mul_u(&u_poly, r, p);
    let four_v = upoly_scale(&v_poly, 4 % p, p);
    let delta_poly = upoly_sub(&u2, &four_v, p);

    // Step 1: shared Horner quotient h(T) ≡ A_h(m)*T + B_h(m) (mod T^2 - u(m)*T + v(m))
    let (a_h, b_h) = quadratic_quotient_horner(h_low_to_high, r, &v_poly, p, book);

    let inv2 = invmod(2, p);
    let mr_plus_s = trim(vec![s, r]); // s + r*m
    let m_poly = vec![0, 1]; // m

    // Step 2: same-sign branches (1, 1) [idx 0] and (-1, -1) [idx 3]
    let mut branch_roots: [Roots; 4] = Default::default();
    for (branch_idx, eps_pos) in [(0usize, true), (3usize, false)] {
        let eps_a = if eps_pos {
            a_h.clone()
        } else {
            upoly_neg(&a_h, p)
        };
        let eps_b = if eps_pos {
            b_h.clone()
        } else {
            upoly_neg(&b_h, p)
        };
        let c_eps = upoly_sub(&eps_a, &m_poly, p);
        let d_eps = upoly_add(&eps_b, &mr_plus_s, p);

        // 2a. Distinct roots (or C_eps(m) = D_eps(m) = 0)
        let g_dist = upoly_gcd(c_eps.clone(), d_eps.clone(), p, book)?;
        for m in rational_roots_fast(&g_dist, p, book)? {
            let u0 = upoly_eval(&u_poly, m, p);
            let d0 = upoly_eval(&delta_poly, m, p);
            if d0 == 0 {
                let x = mulmod(u0, inv2, p);
                branch_roots[branch_idx].insert(vec![x, x, m]);
            } else if let Some(sq) = tonelli_shanks_counted(d0, p) {
                let x1 = mulmod(addmod(u0, sq, p), inv2, p);
                let x2 = mulmod(addmod(u0, (p - sq) % p, p), inv2, p);
                branch_roots[branch_idx].insert(vec![x1, x2, m]);
                branch_roots[branch_idx].insert(vec![x2, x1, m]);
            }
        }

        // 2b. Tangent doubling roots (x = z = u(m)/2, Delta(m) = 0)
        if include_tangent {
            let cu = upoly_mul_u(&c_eps, r, p);
            let two_d = upoly_scale(&d_eps, 2, p);
            let t_eps = upoly_add(&cu, &two_d, p);
            let g_tan = upoly_gcd(delta_poly.clone(), t_eps, p, book)?;
            for m in rational_roots_fast(&g_tan, p, book)? {
                let u0 = upoly_eval(&u_poly, m, p);
                let x = mulmod(u0, inv2, p);
                branch_roots[branch_idx].insert(vec![x, x, m]);
            }
        }
    }

    // Step 3: joint opposite-sign branches (1, -1) [idx 1] and (-1, 1) [idx 2]
    // R_1(m) = A_h(m)*u(m) + 2*B_h(m)
    // R_2(m) = m*(u(m) - 2*r) - 2*s = m^3 - 3*r*m - 2*s
    let au = upoly_mul_u(&a_h, r, p);
    let two_b = upoly_scale(&b_h, 2, p);
    let r1_poly = upoly_add(&au, &two_b, p);

    let three_r = mulmod(3 % p, r, p);
    let neg_3r = if three_r == 0 {
        0
    } else {
        addmod(0, p - three_r, p)
    };
    let neg_2s = if two_s == 0 {
        0
    } else {
        addmod(0, p - two_s, p)
    };
    let r2_poly = trim(vec![neg_2s, neg_3r, 0, 1]);

    // P_1(m) = A_h*R_1 - m*R_2; P_2(m) = R_1^2 - m^2*Delta
    let ah_r1 = upoly_mul(&a_h, &r1_poly, p);
    let mut m_r2 = vec![
        0;
        if r2_poly.is_empty() {
            0
        } else {
            r2_poly.len() + 1
        }
    ];
    if !r2_poly.is_empty() {
        m_r2[1..].copy_from_slice(&r2_poly);
    }
    let p1_poly = upoly_sub(&ah_r1, &m_r2, p);

    let r1_sq = upoly_mul(&r1_poly, &r1_poly, p);
    let mut m2_delta = vec![0; delta_poly.len() + 2];
    m2_delta[2..].copy_from_slice(&delta_poly);
    let p2_poly = upoly_sub(&r1_sq, &m2_delta, p);

    let g12 = upoly_gcd(p1_poly, p2_poly, p, book)?;
    let g123 = if g12.len() <= 1 {
        g12
    } else {
        // Reduce R_2, A_h, Delta modulo g12 before forming P_3 = R_2^2 - A_h^2*Delta
        let r2_mod = upoly_divrem(&r2_poly, &g12, p, book)?.1;
        let ah_mod = upoly_divrem(&a_h, &g12, p, book)?.1;
        let delta_mod = upoly_divrem(&delta_poly, &g12, p, book)?.1;
        let r2_sq = upoly_mul(&r2_mod, &r2_mod, p);
        let ah_sq = upoly_mul(&ah_mod, &ah_mod, p);
        let ah_sq_delta = upoly_mul(&ah_sq, &delta_mod, p);
        let p3_mod = upoly_sub(&r2_sq, &ah_sq_delta, p);
        upoly_gcd(g12, p3_mod, p, book)?
    };

    for m in rational_roots_fast(&g123, p, book)? {
        let u0 = upoly_eval(&u_poly, m, p);
        let deltas: Vec<u64> = if m != 0 {
            let r1_val = upoly_eval(&r1_poly, m, p);
            vec![mulmod(r1_val, invmod(m, p), p)]
        } else {
            let a0 = a_h.first().copied().unwrap_or(0);
            if a0 != 0 {
                let r2_0 = r2_poly.first().copied().unwrap_or(0);
                vec![mulmod(r2_0, invmod(a0, p), p)]
            } else {
                let d0 = delta_poly.first().copied().unwrap_or(0);
                if d0 == 0 {
                    vec![0]
                } else if let Some(sq) = tonelli_shanks_counted(d0, p) {
                    vec![sq, (p - sq) % p]
                } else {
                    vec![]
                }
            }
        };
        for delta in deltas {
            let x = mulmod(addmod(u0, delta, p), inv2, p);
            let z = mulmod(addmod(u0, (p - delta) % p, p), inv2, p);
            branch_roots[1].insert(vec![x, z, m]);
            branch_roots[2].insert(vec![z, x, m]);
        }
    }

    // Step 4: nongraph control membership polynomial filter F_W(x) = 0, F_W(z) = 0
    if let Some(member) = nongraph_member {
        for roots in &mut branch_roots {
            roots.retain(|rt| {
                upoly_eval(member, rt[0], p) == 0 && upoly_eval(member, rt[1], p) == 0
            });
        }
    }

    Ok(branch_roots)
}

/// Ratcheted inversion-free `qq-horner-pseudogcd` four-branch secant solver.
/// Replaces per-step Euclidean inversions with `upoly_pseudogcd` + constant fast-exit
/// and evaluates `2^{-1} mod p` lazily only when a non-trivial root is found.
pub fn solve_four_branches_qq_pseudo_inner(
    curve_a: u64,
    p: u64,
    target: Point,
    h_low_to_high: &[u64],
    nongraph_member: Option<&[u64]>,
    include_tangent: bool,
    book: &mut BookkeepingStats,
) -> Result<[Roots; 4], String> {
    let (r, s) = (target[0] % p, target[1] % p);
    let neg_r = if r == 0 { 0 } else { addmod(0, p - r, p) };
    let u_poly = vec![neg_r, 0, 1];
    let r2 = mulmod(r, r, p);
    let v0 = addmod(r2, curve_a % p, p);
    let two_s = addmod(s, s, p);
    let v_poly = trim(vec![v0, two_s, r]);

    let u2 = upoly_mul_u(&u_poly, r, p);
    let four_v = upoly_scale(&v_poly, 4 % p, p);
    let delta_poly = upoly_sub(&u2, &four_v, p);

    let (a_h, b_h) = quadratic_quotient_horner(h_low_to_high, r, &v_poly, p, book);

    let mut lazy_inv2: Option<u64> = None;
    let mut get_inv2 = || -> u64 { *lazy_inv2.get_or_insert_with(|| invmod(2, p)) };
    let mr_plus_s = trim(vec![s, r]);
    let m_poly = vec![0, 1];

    let mut branch_roots: [Roots; 4] = Default::default();
    for (branch_idx, eps_pos) in [(0usize, true), (3usize, false)] {
        let eps_a = if eps_pos {
            a_h.clone()
        } else {
            upoly_neg(&a_h, p)
        };
        let eps_b = if eps_pos {
            b_h.clone()
        } else {
            upoly_neg(&b_h, p)
        };
        let c_eps = upoly_sub(&eps_a, &m_poly, p);
        let d_eps = upoly_add(&eps_b, &mr_plus_s, p);

        let g_dist = upoly_pseudogcd(c_eps.clone(), d_eps.clone(), p, book)?;
        if g_dist.len() > 1 {
            for m in rational_roots_fast(&g_dist, p, book)? {
                let u0 = upoly_eval(&u_poly, m, p);
                let d0 = upoly_eval(&delta_poly, m, p);
                if d0 == 0 {
                    let inv2 = get_inv2();
                    let x = mulmod(u0, inv2, p);
                    branch_roots[branch_idx].insert(vec![x, x, m]);
                } else if let Some(sq) = tonelli_shanks_counted(d0, p) {
                    let inv2 = get_inv2();
                    let x1 = mulmod(addmod(u0, sq, p), inv2, p);
                    let x2 = mulmod(addmod(u0, (p - sq) % p, p), inv2, p);
                    branch_roots[branch_idx].insert(vec![x1, x2, m]);
                    branch_roots[branch_idx].insert(vec![x2, x1, m]);
                }
            }
        }

        if include_tangent {
            let cu = upoly_mul_u(&c_eps, r, p);
            let two_d = upoly_scale(&d_eps, 2, p);
            let t_eps = upoly_add(&cu, &two_d, p);
            let g_tan = upoly_pseudogcd(delta_poly.clone(), t_eps, p, book)?;
            if g_tan.len() > 1 {
                for m in rational_roots_fast(&g_tan, p, book)? {
                    let u0 = upoly_eval(&u_poly, m, p);
                    let inv2 = get_inv2();
                    let x = mulmod(u0, inv2, p);
                    branch_roots[branch_idx].insert(vec![x, x, m]);
                }
            }
        }
    }

    let au = upoly_mul_u(&a_h, r, p);
    let two_b = upoly_scale(&b_h, 2, p);
    let r1_poly = upoly_add(&au, &two_b, p);

    let three_r = mulmod(3 % p, r, p);
    let neg_3r = if three_r == 0 {
        0
    } else {
        addmod(0, p - three_r, p)
    };
    let neg_2s = if two_s == 0 {
        0
    } else {
        addmod(0, p - two_s, p)
    };
    let r2_poly = trim(vec![neg_2s, neg_3r, 0, 1]);

    let ah_r1 = upoly_mul(&a_h, &r1_poly, p);
    let mut m_r2 = vec![
        0;
        if r2_poly.is_empty() {
            0
        } else {
            r2_poly.len() + 1
        }
    ];
    if !r2_poly.is_empty() {
        m_r2[1..].copy_from_slice(&r2_poly);
    }
    let p1_poly = upoly_sub(&ah_r1, &m_r2, p);

    let r1_sq = upoly_mul(&r1_poly, &r1_poly, p);
    let mut m2_delta = vec![0; delta_poly.len() + 2];
    m2_delta[2..].copy_from_slice(&delta_poly);
    let p2_poly = upoly_sub(&r1_sq, &m2_delta, p);

    let g12 = upoly_pseudogcd(p1_poly, p2_poly, p, book)?;
    let g123 = if g12.len() <= 1 {
        g12
    } else {
        let r2_mod = upoly_pseudorem(&r2_poly, &g12, p, book)?;
        let ah_mod = upoly_pseudorem(&a_h, &g12, p, book)?;
        let delta_mod = upoly_pseudorem(&delta_poly, &g12, p, book)?;
        let r2_sq = upoly_mul(&r2_mod, &r2_mod, p);
        let ah_sq = upoly_mul(&ah_mod, &ah_mod, p);
        let ah_sq_delta = upoly_mul(&ah_sq, &delta_mod, p);
        let p3_mod = upoly_sub(&r2_sq, &ah_sq_delta, p);
        upoly_pseudogcd(g12, p3_mod, p, book)?
    };

    if g123.len() > 1 {
        for m in rational_roots_fast(&g123, p, book)? {
            let u0 = upoly_eval(&u_poly, m, p);
            let deltas: Vec<u64> = if m != 0 {
                let r1_val = upoly_eval(&r1_poly, m, p);
                vec![mulmod(r1_val, invmod(m, p), p)]
            } else {
                let a0 = a_h.first().copied().unwrap_or(0);
                if a0 != 0 {
                    let r2_0 = r2_poly.first().copied().unwrap_or(0);
                    vec![mulmod(r2_0, invmod(a0, p), p)]
                } else {
                    let d0 = delta_poly.first().copied().unwrap_or(0);
                    if d0 == 0 {
                        vec![0]
                    } else if let Some(sq) = tonelli_shanks_counted(d0, p) {
                        vec![sq, (p - sq) % p]
                    } else {
                        vec![]
                    }
                }
            };
            for delta in deltas {
                let inv2 = get_inv2();
                let x = mulmod(addmod(u0, delta, p), inv2, p);
                let z = mulmod(addmod(u0, (p - delta) % p, p), inv2, p);
                branch_roots[1].insert(vec![x, z, m]);
                branch_roots[2].insert(vec![z, x, m]);
            }
        }
    }

    if let Some(member) = nongraph_member {
        for roots in &mut branch_roots {
            roots.retain(|rt| {
                upoly_eval(member, rt[0], p) == 0 && upoly_eval(member, rt[1], p) == 0
            });
        }
    }

    Ok(branch_roots)
}

// ---------------------------------------------------------------------------
// Baseline F4 + FGLM extractors (exact parity with `prime_split_graph.rs`)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, Default, Serialize, PartialEq, Eq)]
struct ExtractionStats {
    f4_runs: u64,
    linear_eliminations: u64,
    univariate_splits: u64,
    fglm_projections: u64,
    max_quotient_dimension: usize,
    max_rows: usize,
    max_cols: usize,
    max_degree_reached: u32,
}

impl ExtractionStats {
    fn to_bookkeeping(&self) -> BookkeepingStats {
        BookkeepingStats {
            f4_runs: self.f4_runs,
            f4_matrix_rows: self.max_rows as u64 * self.f4_runs.max(1),
            fglm_projections: self.fglm_projections,
            fglm_quotient_steps: (self.max_quotient_dimension * self.max_quotient_dimension) as u64
                * self.fglm_projections,
            horner_steps: 0,
            univariate_gcd_steps: 0,
            root_split_steps: self.univariate_splits,
        }
    }
}

#[derive(Clone, Debug)]
enum Extraction {
    Complete(Roots),
    Inconsistent,
    Undetermined(String),
}

fn canonical_unscaled(terms: &[(Vec<u32>, u64)], p: u64) -> Poly {
    let mut map = BTreeMap::new();
    for (exponents, coefficient) in terms {
        let entry = map.entry(exponents.clone()).or_insert(0);
        *entry = addmod(*entry, *coefficient, p);
    }
    let mut out: Poly = map.into_iter().filter(|(_, c)| *c != 0).collect();
    out.sort_by(|(a, _), (b, _)| cmp_monomial(b, a, Ordering::Grevlex));
    out
}

fn multiply_poly_monic(a: &Poly, b: &Poly, p: u64) -> Poly {
    let mut terms = Vec::new();
    for (ea, ca) in a {
        for (eb, cb) in b {
            let exponents = ea.iter().zip(eb).map(|(x, y)| x + y).collect();
            terms.push((exponents, mulmod(*ca, *cb, p)));
        }
    }
    normalise(&terms, p, Ordering::Grevlex)
}

fn multiply_poly_preserving_scale(a: &Poly, b: &Poly, p: u64) -> Poly {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let scale = mulmod(a[0].1, b[0].1, p);
    let mut out = multiply_poly_monic(a, b, p);
    for (_, coefficient) in &mut out {
        *coefficient = mulmod(*coefficient, scale, p);
    }
    out
}

fn specialise(f: &Poly, variable: usize, value: u64, p: u64) -> Vec<(Vec<u32>, u64)> {
    f.iter()
        .map(|(exponents, coefficient)| {
            let mut reduced = exponents.clone();
            let exponent = reduced.remove(variable);
            (
                reduced,
                mulmod(*coefficient, powmod(value, exponent as u64, p), p),
            )
        })
        .collect()
}

fn linear_elimination(basis: &[Poly], n_vars: usize, p: u64) -> Option<(usize, Poly)> {
    for variable in 0..n_vars {
        for polynomial in basis {
            let mut coefficient = 0u64;
            let mut rest = Vec::new();
            let mut valid = true;
            for (exponents, c) in polynomial {
                if exponents[variable] == 0 {
                    let mut reduced = exponents.clone();
                    reduced.remove(variable);
                    rest.push((reduced, *c));
                } else if exponents[variable] == 1
                    && exponents
                        .iter()
                        .enumerate()
                        .all(|(j, exponent)| j == variable || *exponent == 0)
                    && coefficient == 0
                {
                    coefficient = *c;
                } else {
                    valid = false;
                    break;
                }
            }
            if valid && coefficient != 0 {
                let inverse = invmod(coefficient, p);
                let quotient: Vec<(Vec<u32>, u64)> = rest
                    .into_iter()
                    .map(|(exponents, c)| (exponents, mulmod((p - c) % p, inverse, p)))
                    .collect();
                return Some((variable, canonical_unscaled(&quotient, p)));
            }
        }
    }
    None
}

fn substitute_linear(basis: &[Poly], variable: usize, quotient: &Poly, p: u64) -> Vec<Poly> {
    basis
        .iter()
        .filter_map(|polynomial| {
            let mut terms = Vec::new();
            for (exponents, coefficient) in polynomial {
                let power = exponents[variable];
                let mut reduced = exponents.clone();
                reduced.remove(variable);
                let mut term = vec![(reduced, *coefficient)];
                for _ in 0..power {
                    term = multiply_poly_preserving_scale(&term, quotient, p);
                }
                terms.extend(term);
            }
            let reduced = normalise(&terms, p, Ordering::Grevlex);
            (!reduced.is_empty()).then_some(reduced)
        })
        .collect()
}

fn univariate_in(f: &Poly, n_vars: usize) -> Option<(usize, Vec<u64>)> {
    let mut used = BTreeSet::new();
    for (exponents, _) in f {
        for (i, exponent) in exponents.iter().enumerate() {
            if *exponent > 0 {
                used.insert(i);
            }
        }
    }
    if used.len() != 1 {
        return None;
    }
    let variable = *used.iter().next().unwrap();
    let mut coefficients = vec![
        0;
        f.iter()
            .map(|(e, _)| e[variable] as usize + 1)
            .max()
            .unwrap_or(0)
    ];
    for (exponents, coefficient) in f {
        coefficients[exponents[variable] as usize] = *coefficient;
    }
    debug_assert_eq!(n_vars, f.first().map_or(n_vars, |(e, _)| e.len()));
    Some((variable, trim(coefficients)))
}

fn rational_roots_baseline(coefficients: &[u64], p: u64) -> Result<Vec<u64>, String> {
    let mut dummy = BookkeepingStats::default();
    let f = trim(coefficients.to_vec());
    if f.len() <= 1 {
        return Ok(vec![]);
    }
    let f = upoly_monic(&f, p)?;
    let x = vec![0, 1];
    let xp = upoly_powmod(&x, p, &f, p, &mut dummy)?;
    let diff = upoly_sub(&xp, &x, p);
    let rational = if diff.is_empty() {
        f
    } else {
        upoly_gcd(f, diff, p, &mut dummy)?
    };
    if rational.len() <= 1 {
        return Ok(vec![]);
    }
    let mut roots = Vec::new();
    split_linear_factors(&rational, p, &mut roots, &mut dummy)?;
    roots.sort_unstable();
    roots.dedup();
    if roots.len() != rational.len() - 1 || roots.iter().any(|r| upoly_eval(&rational, *r, p) != 0)
    {
        return Err("incomplete baseline univariate root extraction".into());
    }
    Ok(roots)
}

fn quotient_staircase(
    basis: &[Poly],
    n_vars: usize,
    bound: usize,
) -> Result<Vec<Vec<u32>>, String> {
    let leading: Vec<&[u32]> = basis.iter().map(|f| f[0].0.as_slice()).collect();
    let mut caps = vec![0u32; n_vars];
    for (variable, cap) in caps.iter_mut().enumerate() {
        *cap = leading
            .iter()
            .filter(|mono| {
                mono.iter()
                    .enumerate()
                    .all(|(j, exponent)| j == variable || *exponent == 0)
            })
            .map(|mono| mono[variable])
            .min()
            .ok_or_else(|| "leading ideal lacks pure power".to_string())?;
    }
    fn walk(
        variable: usize,
        monomial: &mut Vec<u32>,
        caps: &[u32],
        leading: &[&[u32]],
        bound: usize,
        out: &mut Vec<Vec<u32>>,
    ) -> Result<(), String> {
        if leading
            .iter()
            .any(|lm| lm.iter().zip(monomial.iter()).all(|(a, b)| a <= b))
        {
            return Ok(());
        }
        if variable == caps.len() {
            out.push(monomial.clone());
            if out.len() > bound {
                return Err("FGLM quotient-dimension cap".into());
            }
            return Ok(());
        }
        for exponent in 0..caps[variable] {
            monomial[variable] = exponent;
            walk(variable + 1, monomial, caps, leading, bound, out)?;
        }
        monomial[variable] = 0;
        Ok(())
    }
    let mut out = Vec::new();
    walk(0, &mut vec![0; n_vars], &caps, &leading, bound, &mut out)?;
    out.sort_by(|a, b| cmp_monomial(a, b, Ordering::Grevlex));
    Ok(out)
}

fn multiplication_matrix(
    basis: &[Poly],
    standard: &[Vec<u32>],
    variable: usize,
    p: u64,
) -> Result<Vec<Vec<u64>>, String> {
    let columns: BTreeMap<Vec<u32>, usize> = standard
        .iter()
        .cloned()
        .enumerate()
        .map(|(i, m)| (m, i))
        .collect();
    let mut matrix = Vec::with_capacity(standard.len());
    for monomial in standard {
        let mut prod = monomial.clone();
        prod[variable] += 1;
        let single = vec![(prod, 1)];
        let reduced = reduce(&single, basis, p, Ordering::Grevlex);
        let mut row = vec![0; standard.len()];
        for (exponents, coeff) in reduced {
            let col = columns
                .get(&exponents)
                .ok_or_else(|| "nonstandard monomial in FGLM reduction".to_string())?;
            row[*col] = coeff;
        }
        matrix.push(row);
    }
    Ok(matrix)
}

fn matrix_mul(a: &[Vec<u64>], b: &[Vec<u64>], p: u64) -> Vec<Vec<u64>> {
    let n = a.len();
    let mut out = vec![vec![0; n]; n];
    for (i, row) in out.iter_mut().enumerate() {
        for (k, aik) in a[i].iter().enumerate() {
            if *aik == 0 {
                continue;
            }
            for (j, bkj) in b[k].iter().enumerate() {
                if *bkj != 0 {
                    let prod = mulmod(*aik, *bkj, p);
                    row[j] = addmod(row[j], prod, p);
                }
            }
        }
    }
    out
}

fn fglm_projection_roots(
    basis: &[Poly],
    n_vars: usize,
    p: u64,
) -> Result<(Vec<u64>, usize), String> {
    let standard = quotient_staircase(basis, n_vars, 256)?;
    let dim = standard.len();
    if dim == 0 {
        return Ok((vec![], 0));
    }
    if dim >= p as usize {
        return Err("Faddeev-LeVerrier requires quotient dimension < p".into());
    }
    let mult = multiplication_matrix(basis, &standard, 0, p)?;
    let mut a = vec![vec![0; dim]; dim];
    let mut coeffs = vec![1u64];
    for k in 1..=dim {
        let mut next = matrix_mul(&mult, &a, p);
        for (i, row) in next.iter_mut().enumerate() {
            row[i] = addmod(row[i], coeffs[k - 1], p);
        }
        a = next;
        let prod = matrix_mul(&mult, &a, p);
        let mut trace = 0u64;
        for (i, row) in prod.iter().enumerate() {
            trace = addmod(trace, row[i], p);
        }
        let inv = invmod(k as u64, p);
        coeffs.push(mulmod((p - trace) % p, inv, p));
    }
    let mut residual = matrix_mul(&mult, &a, p);
    for (i, row) in residual.iter_mut().enumerate() {
        row[i] = addmod(row[i], coeffs[dim], p);
    }
    if residual.iter().flatten().any(|v| *v != 0) {
        return Err("FGLM Cayley-Hamilton check failed".into());
    }
    coeffs.reverse();
    Ok((rational_roots_baseline(&coeffs, p)?, dim))
}

fn extract_recursive(
    input: &[Poly],
    n_vars: usize,
    p: u64,
    stats: &mut ExtractionStats,
) -> Result<Extraction, String> {
    if n_vars == 0 {
        let inconsistent = input.iter().flatten().any(|(_, c)| *c % p != 0);
        return Ok(if inconsistent {
            Extraction::Inconsistent
        } else {
            Extraction::Complete(BTreeSet::from([vec![]]))
        });
    }
    let report = f4(
        input,
        n_vars,
        p,
        &F4Options::new(Ordering::Grevlex, MAX_PAIR_DEGREE),
    );
    stats.f4_runs += 1;
    stats.max_rows = stats.max_rows.max(report.max_rows);
    stats.max_cols = stats.max_cols.max(report.max_cols);
    stats.max_degree_reached = stats.max_degree_reached.max(report.degree_reached);
    if report.timed_out || report.staircase_at_stop.is_some() {
        return Ok(Extraction::Undetermined("F4 stopped incomplete".into()));
    }
    if report.inconsistent {
        return Ok(Extraction::Inconsistent);
    }
    if report.pairs_above_bound > 0 {
        return Ok(Extraction::Undetermined("F4 pair-degree cap".into()));
    }
    let basis = &report.basis;

    if let Some((variable, quotient)) = linear_elimination(basis, n_vars, p) {
        stats.linear_eliminations += 1;
        let reduced = substitute_linear(basis, variable, &quotient, p);
        return match extract_recursive(&reduced, n_vars - 1, p, stats)? {
            Extraction::Inconsistent => Ok(Extraction::Inconsistent),
            Extraction::Undetermined(r) => Ok(Extraction::Undetermined(r)),
            Extraction::Complete(children) => {
                let mut solutions = BTreeSet::new();
                for mut child in children {
                    let val = eval(&quotient, &child, p);
                    child.insert(variable, val);
                    solutions.insert(child);
                }
                Ok(Extraction::Complete(solutions))
            }
        };
    }

    let mut best: Option<(usize, Vec<u64>)> = None;
    for poly in basis {
        if let Some((var, coeffs)) = univariate_in(poly, n_vars) {
            let roots = rational_roots_baseline(&coeffs, p)?;
            stats.univariate_splits += 1;
            if best.as_ref().is_none_or(|(_, cur)| roots.len() < cur.len()) {
                best = Some((var, roots));
            }
        }
    }
    let best = match best {
        Some(b) => Some(b),
        None => match fglm_projection_roots(basis, n_vars, p) {
            Ok((vals, dim)) => {
                stats.fglm_projections += 1;
                stats.max_quotient_dimension = stats.max_quotient_dimension.max(dim);
                Some((0, vals))
            }
            Err(e) => return Ok(Extraction::Undetermined(e)),
        },
    };
    let Some((variable, values)) = best else {
        return Ok(Extraction::Undetermined("no projection".into()));
    };
    if values.is_empty() {
        return Ok(Extraction::Inconsistent);
    }
    let mut solutions = BTreeSet::new();
    for val in values {
        let spec: Vec<Poly> = basis
            .iter()
            .map(|g| normalise(&specialise(g, variable, val, p), p, Ordering::Grevlex))
            .filter(|g| !g.is_empty())
            .collect();
        match extract_recursive(&spec, n_vars - 1, p, stats)? {
            Extraction::Inconsistent => {}
            Extraction::Undetermined(r) => return Ok(Extraction::Undetermined(r)),
            Extraction::Complete(children) => {
                for mut child in children {
                    child.insert(variable, val);
                    solutions.insert(child);
                }
            }
        }
    }
    if solutions.is_empty() {
        Ok(Extraction::Inconsistent)
    } else {
        Ok(Extraction::Complete(solutions))
    }
}

fn extract_with_verification(
    input: &[Poly],
    original: &[Poly],
    n_vars: usize,
    p: u64,
) -> (Extraction, ExtractionStats, Ops) {
    let mut stats = ExtractionStats::default();
    let (ext, ops) = with_field_op_counting(|| extract_recursive(input, n_vars, p, &mut stats));
    let mut ext = ext.unwrap_or_else(Extraction::Undetermined);
    if let Extraction::Complete(roots) = &ext {
        let (ver, vops) = with_field_op_counting(|| {
            for rt in roots {
                if original.iter().any(|f| eval(f, rt, p) != 0) {
                    return Err("root failed original generator check".to_string());
                }
            }
            Ok(())
        });
        let mut comb = ops;
        comb.field_adds += vops.field_adds;
        comb.field_muls += vops.field_muls;
        comb.field_inversions += vops.field_inversions;
        if let Err(e) = ver {
            ext = Extraction::Undetermined(e);
        }
        return (ext, stats, Ops::from_f4(comb));
    }
    (ext, stats, Ops::from_f4(ops))
}

// ---------------------------------------------------------------------------
// Curve, System, Witness, and RREF data structures
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, Serialize, Deserialize)]
struct Term {
    exponents: Vec<u32>,
    coefficient: u64,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
pub struct CurveRecord {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    #[serde(default)]
    pub group_order: Option<u64>,
    #[serde(default)]
    pub generator: Option<Point>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
struct System {
    id: String,
    p: u64,
    variables: Vec<String>,
    polynomials: Vec<Vec<Term>>,
    curve: CurveRecord,
    target: Point,
    base_x: Vec<u64>,
    base_points: Vec<Point>,
    arm: String,
    #[serde(default)]
    control_name: Option<String>,
    #[serde(default)]
    signs: Option<[i8; 2]>,
    #[serde(default)]
    expected_roots: Option<Vec<Vec<u64>>>,
    #[serde(default)]
    h_low_to_high: Option<Vec<u64>>,
    #[serde(default)]
    target_index: Option<usize>,
}

impl System {
    fn geometry(&self) -> String {
        self.control_name.clone().unwrap_or_else(|| {
            if self.arm.starts_with("candidate-") {
                "candidate".into()
            } else {
                "control".into()
            }
        })
    }

    fn n_vars(&self) -> usize {
        self.variables.len()
    }

    fn h(&self) -> Result<&[u64], String> {
        self.h_low_to_high
            .as_deref()
            .ok_or_else(|| format!("{} lacks h_low_to_high", self.id))
    }
}

#[derive(Clone)]
struct ExpectedSystem {
    system: System,
    expected: Option<Roots>,
}

#[derive(Clone)]
struct TargetGroup {
    geometry: String,
    target_index: usize,
    dense: ExpectedSystem,
    branches: [ExpectedSystem; 4],
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Relation {
    pub target: Point,
    pub p: Point,
    pub q: Point,
    pub root: Vec<u64>,
    pub terms: [(usize, i8); 2],
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub branch: Option<[i8; 2]>,
}

impl PartialEq for Relation {
    fn eq(&self, other: &Self) -> bool {
        (&self.target, &self.p, &self.q) == (&other.target, &other.p, &other.q)
    }
}
impl Eq for Relation {}
impl Ord for Relation {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        (&self.target, &self.p, &self.q).cmp(&(&other.target, &other.p, &other.q))
    }
}
impl PartialOrd for Relation {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

fn terms_to_poly(terms: &[Term], n_vars: usize, p: u64) -> Result<Poly, String> {
    if terms
        .iter()
        .any(|t| t.exponents.len() != n_vars || t.coefficient >= p)
    {
        return Err("noncanonical saved polynomial".into());
    }
    let raw: Vec<(Vec<u32>, u64)> = terms
        .iter()
        .map(|t| (t.exponents.clone(), t.coefficient))
        .collect();
    Ok(normalise(&raw, p, Ordering::Grevlex))
}

fn parse_saved_polynomials(system: &System) -> Result<Vec<Poly>, String> {
    system
        .polynomials
        .iter()
        .map(|t| terms_to_poly(t, system.n_vars(), system.p))
        .collect()
}

fn extract_nongraph_member_poly(system: &System) -> Option<Vec<u64>> {
    if system.arm != "control-secant" || system.polynomials.len() < 4 {
        return None;
    }
    let terms = &system.polynomials[3];
    let max_deg = terms
        .iter()
        .map(|t| t.exponents[0] as usize)
        .max()
        .unwrap_or(0);
    let mut coeffs = vec![0u64; max_deg + 1];
    for t in terms {
        if t.exponents.get(1).copied().unwrap_or(0) != 0
            || t.exponents.get(2).copied().unwrap_or(0) != 0
        {
            return None;
        }
        coeffs[t.exponents[0] as usize] = t.coefficient;
    }
    Some(trim(coeffs))
}

fn rhs(field: &mut CounterField, a: u64, b: u64, x: u64) -> u64 {
    let xx = field.mul(x, x);
    let xxx = field.mul(xx, x);
    let ax = field.mul(a, x);
    let sum = field.add(xxx, ax);
    field.add(sum, b)
}

fn point_add(
    field: &mut CounterField,
    curve: &CurveRecord,
    p: Option<Point>,
    q: Option<Point>,
) -> Option<Point> {
    field.ops.group_calls += 1;
    let (Some([x, y]), Some([z, w])) = (p, q) else {
        return p.or(q);
    };
    if x == z && field.add(y, w) == 0 {
        return None;
    }
    let (num, den) = if x == z {
        field.ops.group_doublings += 1;
        let xx = field.mul(x, x);
        let triple = field.mul(3 % field.p, xx);
        (field.add(triple, curve.a), field.mul(2 % field.p, y))
    } else {
        (field.sub(w, y), field.sub(z, x))
    };
    let inv = field.inv(den);
    let slope = field.mul(num, inv);
    let sq = field.mul(slope, slope);
    let rx = field.sub(sq, x);
    let rx = field.sub(rx, z);
    let dx = field.sub(x, rx);
    let yy = field.mul(slope, dx);
    let ry = field.sub(yy, y);
    Some([rx, ry])
}

fn scalar_multiply(
    field: &mut CounterField,
    curve: &CurveRecord,
    base_pt: Point,
    mut scalar: u64,
) -> Option<Point> {
    let mut out = None;
    let mut cur = Some(base_pt);
    while scalar > 0 {
        if scalar & 1 == 1 {
            out = point_add(field, curve, out, cur);
        }
        scalar >>= 1;
        if scalar > 0 {
            cur = point_add(field, curve, cur, cur);
        }
    }
    out
}

fn tonelli_shanks_field(field: &mut CounterField, n: u64) -> Option<u64> {
    let n = n % field.p;
    if n == 0 {
        return Some(0);
    }
    if field.pow(n, (field.p - 1) / 2) != 1 {
        return None;
    }
    if field.p % 4 == 3 {
        return Some(field.pow(n, (field.p + 1) / 4));
    }
    let mut q = field.p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while field.pow(z, (field.p - 1) / 2) != field.p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = field.pow(z, q);
    let mut t = field.pow(n, q);
    let mut r = field.pow(n, q.div_ceil(2));
    loop {
        if t == 0 {
            return Some(0);
        }
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut t2i = field.mul(t, t);
        while t2i != 1 {
            t2i = field.mul(t2i, t2i);
            i += 1;
            if i >= m {
                return None;
            }
        }
        let b = field.pow(c, 1u64 << (m - i - 1));
        m = i;
        c = field.mul(b, b);
        t = field.mul(t, c);
        r = field.mul(r, b);
    }
}

fn oriented_term(
    field: &mut CounterField,
    base_x: &[u64],
    h: &[u64],
    point: Point,
) -> Result<(usize, i8), String> {
    let col = base_x
        .iter()
        .position(|x| *x == point[0])
        .ok_or_else(|| format!("abscissa {} outside base", point[0]))?;
    let hv = field.eval(h, point[0]);
    if point[1] == hv {
        Ok((col, 1))
    } else if point[1] == (field.p - hv) % field.p {
        Ok((col, -1))
    } else {
        Err("witness ordinate off oriented graph".into())
    }
}

#[allow(clippy::too_many_arguments)]
fn relation_from_secant_root(
    field: &mut CounterField,
    curve: &CurveRecord,
    target: Point,
    base_x: &[u64],
    base_points: &[Point],
    h: &[u64],
    root: &[u64],
    branch: Option<[i8; 2]>,
) -> Result<Relation, String> {
    if root.len() != 3 {
        return Err("secant root lacks x,z,m".into());
    }
    let (x, z, m) = (root[0], root[1], root[2]);
    let (r, s) = (target[0], target[1]);
    let y = {
        let dx = field.sub(x, r);
        let mx = field.mul(m, dx);
        field.sub(mx, s)
    };
    let w = {
        let dz = field.sub(z, r);
        let mz = field.mul(m, dz);
        field.sub(mz, s)
    };
    let p_pt = [x, y];
    let q_pt = [z, w];
    if !base_points.contains(&p_pt) || !base_points.contains(&q_pt) {
        return Err("secant witness outside signed base".into());
    }
    if point_add(field, curve, Some(p_pt), Some(q_pt)) != Some(target) {
        return Err("secant witness failed group replay".into());
    }
    let terms = [
        oriented_term(field, base_x, h, p_pt)?,
        oriented_term(field, base_x, h, q_pt)?,
    ];
    Ok(Relation {
        target,
        p: p_pt,
        q: q_pt,
        root: root.to_vec(),
        terms,
        branch,
    })
}

#[derive(Default)]
struct SecantCache {
    relations: BTreeMap<Vec<u64>, Relation>,
    hits: usize,
}

fn relations_for_roots(
    system: &System,
    roots: &Roots,
    dense: bool,
    branch: Option<[i8; 2]>,
    mut cache: Option<&mut SecantCache>,
) -> Result<(Vec<Relation>, Ops), String> {
    let mut field = CounterField::new(system.p);
    let h = system.h()?;
    let mut out = Vec::new();
    for root in roots {
        if dense {
            let (x, z) = (root[0], root[1]);
            let xz = field.add(x, z);
            let sum = field.add(xz, system.target[0]);
            let Some(slope) = tonelli_shanks_field(&mut field, sum) else {
                return Err("dense root lacks secant slope square root".into());
            };
            let slopes: Vec<u64> = if slope == 0 {
                vec![0]
            } else {
                vec![slope, (system.p - slope) % system.p]
            };
            let mut found = Vec::new();
            for m in slopes {
                if let Ok(rel) = relation_from_secant_root(
                    &mut field,
                    &system.curve,
                    system.target,
                    &system.base_x,
                    &system.base_points,
                    h,
                    &[x, z, m],
                    branch,
                ) {
                    found.push(rel);
                }
            }
            if found.len() != 1 {
                return Err(format!(
                    "dense root {root:?} matched {} witnesses",
                    found.len()
                ));
            }
            let mut rel = found.remove(0);
            rel.root = root.clone();
            out.push(rel);
        } else if let Some(c) = cache.as_deref_mut() {
            if let Some(cached) = c.relations.get(root) {
                let mut rel = cached.clone();
                rel.branch = branch;
                out.push(rel);
                c.hits += 1;
                continue;
            }
            let rel = relation_from_secant_root(
                &mut field,
                &system.curve,
                system.target,
                &system.base_x,
                &system.base_points,
                h,
                root,
                branch,
            )?;
            c.relations.insert(root.clone(), rel.clone());
            out.push(rel);
        } else {
            out.push(relation_from_secant_root(
                &mut field,
                &system.curve,
                system.target,
                &system.base_x,
                &system.base_points,
                h,
                root,
                branch,
            )?);
        }
    }
    Ok((out, field.ops))
}

#[derive(Clone, Debug)]
struct ArmTargetOutcome {
    ok: bool,
    error: Option<String>,
    root_occurrences: usize,
    unsat_systems: usize,
    relations: Vec<Relation>,
    solve_ops: Ops,
    witness_ops: Ops,
    bookkeeping: BookkeepingStats,
}

fn run_dense_target(group: &TargetGroup) -> ArmTargetOutcome {
    let sys = &group.dense.system;
    let (parsed, pops) = with_field_op_counting(|| parse_saved_polynomials(sys));
    let pops = Ops::from_f4(pops);
    let polys = match parsed {
        Ok(v) => v,
        Err(e) => {
            return ArmTargetOutcome {
                ok: false,
                error: Some(e),
                root_occurrences: 0,
                unsat_systems: 0,
                relations: vec![],
                solve_ops: pops,
                witness_ops: Ops::default(),
                bookkeeping: BookkeepingStats::default(),
            }
        }
    };
    let (ext, stats, sops) = extract_with_verification(&polys, &polys, sys.n_vars(), sys.p);
    let solve_ops = pops.added(&sops);
    let book = stats.to_bookkeeping();
    finalize_extraction(&group.dense, ext, solve_ops, book, true, None, None)
}

fn finalize_extraction(
    expected: &ExpectedSystem,
    ext: Extraction,
    solve_ops: Ops,
    bookkeeping: BookkeepingStats,
    dense: bool,
    branch: Option<[i8; 2]>,
    cache: Option<&mut SecantCache>,
) -> ArmTargetOutcome {
    match ext {
        Extraction::Undetermined(e) => ArmTargetOutcome {
            ok: false,
            error: Some(e),
            root_occurrences: 0,
            unsat_systems: 0,
            relations: vec![],
            solve_ops,
            witness_ops: Ops::default(),
            bookkeeping,
        },
        Extraction::Inconsistent => {
            if let Some(exp) = &expected.expected {
                if !exp.is_empty() {
                    return ArmTargetOutcome {
                        ok: false,
                        error: Some("UNSAT on nonempty expected root set".into()),
                        root_occurrences: 0,
                        unsat_systems: 0,
                        relations: vec![],
                        solve_ops,
                        witness_ops: Ops::default(),
                        bookkeeping,
                    };
                }
            }
            ArmTargetOutcome {
                ok: true,
                error: None,
                root_occurrences: 0,
                unsat_systems: 1,
                relations: vec![],
                solve_ops,
                witness_ops: Ops::default(),
                bookkeeping,
            }
        }
        Extraction::Complete(roots) => {
            if let Some(exp) = &expected.expected {
                if &roots != exp {
                    return ArmTargetOutcome {
                        ok: false,
                        error: Some(format!("root mismatch: got {roots:?}, expected {exp:?}")),
                        root_occurrences: roots.len(),
                        unsat_systems: 0,
                        relations: vec![],
                        solve_ops,
                        witness_ops: Ops::default(),
                        bookkeeping,
                    };
                }
            }
            match relations_for_roots(&expected.system, &roots, dense, branch, cache) {
                Ok((relations, witness_ops)) => ArmTargetOutcome {
                    ok: true,
                    error: None,
                    root_occurrences: roots.len(),
                    unsat_systems: usize::from(roots.is_empty()),
                    relations,
                    solve_ops,
                    witness_ops,
                    bookkeeping,
                },
                Err(e) => ArmTargetOutcome {
                    ok: false,
                    error: Some(e),
                    root_occurrences: roots.len(),
                    unsat_systems: 0,
                    relations: vec![],
                    solve_ops,
                    witness_ops: Ops::default(),
                    bookkeeping,
                },
            }
        }
    }
}

fn run_original_four_branch_target(group: &TargetGroup) -> ArmTargetOutcome {
    let mut solve_ops = Ops::default();
    let mut witness_ops = Ops::default();
    let mut bookkeeping = BookkeepingStats::default();
    let mut relations = Vec::new();
    let mut root_occurrences = 0;
    let mut unsat_systems = 0;
    for branch in &group.branches {
        let sys = &branch.system;
        let (parsed, pops) = with_field_op_counting(|| parse_saved_polynomials(sys));
        let pops = Ops::from_f4(pops);
        let polys = match parsed {
            Ok(v) => v,
            Err(e) => {
                return ArmTargetOutcome {
                    ok: false,
                    error: Some(e),
                    root_occurrences: 0,
                    unsat_systems: 0,
                    relations: vec![],
                    solve_ops: solve_ops.added(&pops),
                    witness_ops,
                    bookkeeping,
                }
            }
        };
        let (ext, stats, sops) = extract_with_verification(&polys, &polys, sys.n_vars(), sys.p);
        let out = finalize_extraction(
            branch,
            ext,
            pops.added(&sops),
            stats.to_bookkeeping(),
            false,
            sys.signs,
            None,
        );
        solve_ops.add_assign(&out.solve_ops);
        witness_ops.add_assign(&out.witness_ops);
        bookkeeping.add_assign(&out.bookkeeping);
        if !out.ok {
            return ArmTargetOutcome {
                ok: false,
                error: out.error,
                root_occurrences,
                unsat_systems,
                relations: vec![],
                solve_ops,
                witness_ops,
                bookkeeping,
            };
        }
        root_occurrences += out.root_occurrences;
        unsat_systems += out.unsat_systems;
        relations.extend(out.relations);
    }
    ArmTargetOutcome {
        ok: true,
        error: None,
        root_occurrences,
        unsat_systems,
        relations,
        solve_ops,
        witness_ops,
        bookkeeping,
    }
}

fn run_degree_preserving_target(group: &TargetGroup) -> ArmTargetOutcome {
    let first = &group.branches[0].system;
    let (parsed, pops) = with_field_op_counting(|| {
        group
            .branches
            .iter()
            .map(|b| parse_saved_polynomials(&b.system))
            .collect::<Result<Vec<_>, _>>()
    });
    let mut solve_ops = Ops::from_f4(pops);
    let parsed = match parsed {
        Ok(v) => v,
        Err(e) => {
            return ArmTargetOutcome {
                ok: false,
                error: Some(e),
                root_occurrences: 0,
                unsat_systems: 0,
                relations: vec![],
                solve_ops,
                witness_ops: Ops::default(),
                bookkeeping: BookkeepingStats::default(),
            }
        }
    };
    let (common_rep, cops) = with_field_op_counting(|| {
        f4(
            &parsed[0][..2],
            first.n_vars(),
            first.p,
            &F4Options::new(Ordering::Grevlex, MAX_PAIR_DEGREE),
        )
    });
    solve_ops.add_assign(&Ops::from_f4(cops));
    let mut bookkeeping = BookkeepingStats {
        f4_runs: 1,
        f4_matrix_rows: common_rep.max_rows as u64,
        ..BookkeepingStats::default()
    };
    if common_rep.timed_out
        || common_rep.staircase_at_stop.is_some()
        || common_rep.inconsistent
        || common_rep.pairs_above_bound > 0
    {
        return ArmTargetOutcome {
            ok: false,
            error: Some("common g1,g2 F4 incomplete".into()),
            root_occurrences: 0,
            unsat_systems: 0,
            relations: vec![],
            solve_ops,
            witness_ops: Ops::default(),
            bookkeeping,
        };
    }

    let mut cache = SecantCache::default();
    let mut witness_ops = Ops::default();
    let mut relations = Vec::new();
    let mut root_occurrences = 0;
    let mut unsat_systems = 0;
    for (idx, branch) in group.branches.iter().enumerate() {
        let mut comp = common_rep.basis.clone();
        comp.extend(parsed[idx].iter().skip(2).cloned());
        let (ext, stats, bops) =
            extract_with_verification(&comp, &parsed[idx], first.n_vars(), first.p);
        let out = finalize_extraction(
            branch,
            ext,
            bops,
            stats.to_bookkeeping(),
            false,
            branch.system.signs,
            Some(&mut cache),
        );
        solve_ops.add_assign(&out.solve_ops);
        witness_ops.add_assign(&out.witness_ops);
        bookkeeping.add_assign(&out.bookkeeping);
        if !out.ok {
            return ArmTargetOutcome {
                ok: false,
                error: out.error,
                root_occurrences,
                unsat_systems,
                relations: vec![],
                solve_ops,
                witness_ops,
                bookkeeping,
            };
        }
        root_occurrences += out.root_occurrences;
        unsat_systems += out.unsat_systems;
        relations.extend(out.relations);
    }
    ArmTargetOutcome {
        ok: true,
        error: None,
        root_occurrences,
        unsat_systems,
        relations,
        solve_ops,
        witness_ops,
        bookkeeping,
    }
}

fn run_qq_horner_gcd_target(group: &TargetGroup) -> ArmTargetOutcome {
    let first = &group.branches[0].system;
    let Ok(h) = first.h() else {
        return ArmTargetOutcome {
            ok: false,
            error: Some("missing h_low_to_high".into()),
            root_occurrences: 0,
            unsat_systems: 0,
            relations: vec![],
            solve_ops: Ops::default(),
            witness_ops: Ops::default(),
            bookkeeping: BookkeepingStats::default(),
        };
    };
    let nongraph_member = extract_nongraph_member_poly(first);
    let mut bookkeeping = BookkeepingStats::default();
    let (res, fops) = with_field_op_counting(|| {
        solve_four_branches_qq_inner(
            first.curve.a,
            first.p,
            first.target,
            h,
            nongraph_member.as_deref(),
            true,
            &mut bookkeeping,
        )
    });
    let mut solve_ops = Ops::from_f4(fops);
    let branch_roots = match res {
        Ok(r) => r,
        Err(e) => {
            return ArmTargetOutcome {
                ok: false,
                error: Some(e),
                root_occurrences: 0,
                unsat_systems: 0,
                relations: vec![],
                solve_ops,
                witness_ops: Ops::default(),
                bookkeeping,
            }
        }
    };

    // Charge original-generator verification whenever a branch returns roots,
    // maintaining exact verification parity with `extract_with_verification`.
    for (idx, roots) in branch_roots.iter().enumerate() {
        if !roots.is_empty() {
            let sys = &group.branches[idx].system;
            let (ver, vops) = with_field_op_counting(|| {
                let polys = parse_saved_polynomials(sys)?;
                for rt in roots {
                    if polys.iter().any(|f| eval(f, rt, sys.p) != 0) {
                        return Err(format!(
                            "qq-horner-gcd root {rt:?} failed original generator on {}",
                            sys.id
                        ));
                    }
                }
                Ok(())
            });
            solve_ops.add_assign(&Ops::from_f4(vops));
            if let Err(e) = ver {
                return ArmTargetOutcome {
                    ok: false,
                    error: Some(e),
                    root_occurrences: 0,
                    unsat_systems: 0,
                    relations: vec![],
                    solve_ops,
                    witness_ops: Ops::default(),
                    bookkeeping,
                };
            }
        }
    }

    let mut cache = SecantCache::default();
    let mut witness_ops = Ops::default();
    let mut relations = Vec::new();
    let mut root_occurrences = 0;
    let mut unsat_systems = 0;
    for (idx, roots) in branch_roots.into_iter().enumerate() {
        let branch = &group.branches[idx];
        let ext = if roots.is_empty() {
            Extraction::Inconsistent
        } else {
            Extraction::Complete(roots)
        };
        let out = finalize_extraction(
            branch,
            ext,
            Ops::default(),
            BookkeepingStats::default(),
            false,
            branch.system.signs,
            Some(&mut cache),
        );
        witness_ops.add_assign(&out.witness_ops);
        if !out.ok {
            return ArmTargetOutcome {
                ok: false,
                error: out.error,
                root_occurrences,
                unsat_systems,
                relations: vec![],
                solve_ops,
                witness_ops,
                bookkeeping,
            };
        }
        root_occurrences += out.root_occurrences;
        unsat_systems += out.unsat_systems;
        relations.extend(out.relations);
    }

    ArmTargetOutcome {
        ok: true,
        error: None,
        root_occurrences,
        unsat_systems,
        relations,
        solve_ops,
        witness_ops,
        bookkeeping,
    }
}

fn run_qq_horner_pseudogcd_target(group: &TargetGroup) -> ArmTargetOutcome {
    let first = &group.branches[0].system;
    let Ok(h) = first.h() else {
        return ArmTargetOutcome {
            ok: false,
            error: Some("missing h_low_to_high".into()),
            root_occurrences: 0,
            unsat_systems: 0,
            relations: vec![],
            solve_ops: Ops::default(),
            witness_ops: Ops::default(),
            bookkeeping: BookkeepingStats::default(),
        };
    };
    let nongraph_member = extract_nongraph_member_poly(first);
    let mut bookkeeping = BookkeepingStats::default();
    let (res, fops) = with_field_op_counting(|| {
        solve_four_branches_qq_pseudo_inner(
            first.curve.a,
            first.p,
            first.target,
            h,
            nongraph_member.as_deref(),
            true,
            &mut bookkeeping,
        )
    });
    let mut solve_ops = Ops::from_f4(fops);
    let branch_roots = match res {
        Ok(r) => r,
        Err(e) => {
            return ArmTargetOutcome {
                ok: false,
                error: Some(e),
                root_occurrences: 0,
                unsat_systems: 0,
                relations: vec![],
                solve_ops,
                witness_ops: Ops::default(),
                bookkeeping,
            }
        }
    };

    for (idx, roots) in branch_roots.iter().enumerate() {
        if !roots.is_empty() {
            let sys = &group.branches[idx].system;
            let (ver, vops) = with_field_op_counting(|| {
                let polys = parse_saved_polynomials(sys)?;
                for rt in roots {
                    if polys.iter().any(|f| eval(f, rt, sys.p) != 0) {
                        return Err(format!(
                            "qq-horner-pseudogcd root {rt:?} failed original generator on {}",
                            sys.id
                        ));
                    }
                }
                Ok(())
            });
            solve_ops.add_assign(&Ops::from_f4(vops));
            if let Err(e) = ver {
                return ArmTargetOutcome {
                    ok: false,
                    error: Some(e),
                    root_occurrences: 0,
                    unsat_systems: 0,
                    relations: vec![],
                    solve_ops,
                    witness_ops: Ops::default(),
                    bookkeeping,
                };
            }
        }
    }

    let mut cache = SecantCache::default();
    let mut witness_ops = Ops::default();
    let mut relations = Vec::new();
    let mut root_occurrences = 0;
    let mut unsat_systems = 0;
    for (idx, roots) in branch_roots.into_iter().enumerate() {
        let branch = &group.branches[idx];
        let ext = if roots.is_empty() {
            Extraction::Inconsistent
        } else {
            Extraction::Complete(roots)
        };
        let out = finalize_extraction(
            branch,
            ext,
            Ops::default(),
            BookkeepingStats::default(),
            false,
            branch.system.signs,
            Some(&mut cache),
        );
        witness_ops.add_assign(&out.witness_ops);
        if !out.ok {
            return ArmTargetOutcome {
                ok: false,
                error: out.error,
                root_occurrences,
                unsat_systems,
                relations: vec![],
                solve_ops,
                witness_ops,
                bookkeeping,
            };
        }
        root_occurrences += out.root_occurrences;
        unsat_systems += out.unsat_systems;
        relations.extend(out.relations);
    }

    ArmTargetOutcome {
        ok: true,
        error: None,
        root_occurrences,
        unsat_systems,
        relations,
        solve_ops,
        witness_ops,
        bookkeeping,
    }
}

// ---------------------------------------------------------------------------
// RREF & Cell Aggregation
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, Serialize)]
struct RankReport {
    rank: usize,
    columns: usize,
    consistent: bool,
    recovered_logs: Option<BTreeMap<usize, u64>>,
    ops: Ops,
}

fn rank_and_recover(
    relations: &BTreeSet<Relation>,
    columns: usize,
    modulus: u64,
    target_logs: &BTreeMap<Point, u64>,
) -> Result<RankReport, String> {
    let mut field = CounterField::new(modulus);
    let mut rows = Vec::new();
    for rel in relations {
        let mut row = vec![0u64; columns + 1];
        for (col, sign) in rel.terms {
            if sign == 1 {
                row[col] = field.add(row[col], 1);
            } else {
                row[col] = field.sub(row[col], 1);
            }
        }
        row[columns] = *target_logs
            .get(&rel.target)
            .ok_or_else(|| "target missing from evaluator scalar map".to_string())?;
        rows.push(row);
    }
    let mut rank = 0usize;
    for col in 0..columns {
        let Some(piv) = (rank..rows.len()).find(|r| rows[*r][col] != 0) else {
            continue;
        };
        rows.swap(rank, piv);
        let inv = field.inv(rows[rank][col]);
        for item in rows[rank].iter_mut().take(columns + 1).skip(col) {
            if *item != 0 {
                *item = field.mul(*item, inv);
            }
        }
        for i in 0..rows.len() {
            if i == rank || rows[i][col] == 0 {
                continue;
            }
            let factor = rows[i][col];
            for j in col..=columns {
                if rows[rank][j] != 0 {
                    let prod = field.mul(factor, rows[rank][j]);
                    rows[i][j] = field.sub(rows[i][j], prod);
                }
            }
        }
        rank += 1;
    }
    let consistent = rows
        .iter()
        .all(|r| r[..columns].iter().any(|c| *c != 0) || r[columns] == 0);
    let recovered_logs: Option<BTreeMap<usize, u64>> = (consistent && rank == columns)
        .then(|| (0..columns).map(|c| (c, rows[c][columns])).collect());
    if let Some(logs) = &recovered_logs {
        for rel in relations {
            let mut lhs = 0u64;
            for (col, sign) in rel.terms {
                let c = logs[&col];
                lhs = if sign == 1 {
                    field.add(lhs, c)
                } else {
                    field.sub(lhs, c)
                };
            }
            if lhs != target_logs[&rel.target] {
                return Err("RREF logarithm consistency check failed".into());
            }
        }
    }
    Ok(RankReport {
        rank,
        columns,
        consistent,
        recovered_logs,
        ops: field.ops,
    })
}

fn evaluator_target_logs(
    curve: &CurveRecord,
    targets: &BTreeSet<Point>,
) -> Result<BTreeMap<Point, u64>, String> {
    let order = curve.group_order.ok_or("missing group_order")?;
    let gen = curve.generator.ok_or("missing generator")?;
    let mut field = CounterField::new(curve.p);
    let mut logs = BTreeMap::new();
    let mut cur = Some(gen);
    for scalar in 1..order {
        let pt = cur.ok_or("generator hit identity early")?;
        if targets.contains(&pt) {
            logs.insert(pt, scalar);
        }
        cur = point_add(&mut field, curve, cur, Some(gen));
    }
    if cur.is_some() || targets.iter().any(|t| !logs.contains_key(t)) {
        return Err("generator failed to cover target set".into());
    }
    Ok(logs)
}

#[derive(Default)]
struct ArmAcc {
    setup_ops: Ops,
    solve_ops: Ops,
    witness_ops: Ops,
    bookkeeping: BookkeepingStats,
    relations: Vec<Relation>,
    root_occurrences: usize,
    unsat_systems: usize,
    failures: usize,
}

fn evaluate_target_groups(
    cell_name: &str,
    d_deg: usize,
    curve: &CurveRecord,
    setup_map: &BTreeMap<String, Ops>,
    groups: &[TargetGroup],
) -> Result<(Value, Value), String> {
    let targets: BTreeSet<Point> = groups.iter().map(|g| g.dense.system.target).collect();
    let target_logs = evaluator_target_logs(curve, &targets)?;
    let arm_names = [
        "same-base-dense",
        "original-four-branch-secant",
        "degree-preserving-four-branch-sharing",
        "qq-horner-gcd",
        "qq-horner-pseudogcd",
    ];
    let mut accs: BTreeMap<(String, String), ArmAcc> = BTreeMap::new();
    let mut replay_checks = 0usize;
    let mut replay_zero_drift = true;
    let mut seen_geom = BTreeSet::new();

    for group in groups {
        let dense_out = run_dense_target(group);
        let orig_out = run_original_four_branch_target(group);
        let deg_out = run_degree_preserving_target(group);
        let qq_out = run_qq_horner_gcd_target(group);
        let qqp_out = run_qq_horner_pseudogcd_target(group);

        if seen_geom.insert(group.geometry.clone()) {
            let qq_replay = run_qq_horner_gcd_target(group);
            let qqp_replay = run_qq_horner_pseudogcd_target(group);
            replay_checks += 1;
            if qq_replay.solve_ops != qq_out.solve_ops
                || qq_replay.witness_ops != qq_out.witness_ops
                || qq_replay.relations != qq_out.relations
                || qqp_replay.solve_ops != qqp_out.solve_ops
                || qqp_replay.witness_ops != qqp_out.witness_ops
                || qqp_replay.relations != qqp_out.relations
            {
                replay_zero_drift = false;
            }
        }

        // Cross-check ordered deduplicated relation set per target immediately
        let set_dense: BTreeSet<&Relation> = dense_out.relations.iter().collect();
        let set_deg: BTreeSet<&Relation> = deg_out.relations.iter().collect();
        let set_qq: BTreeSet<&Relation> = qq_out.relations.iter().collect();
        let set_qqp: BTreeSet<&Relation> = qqp_out.relations.iter().collect();
        if !dense_out.ok || !orig_out.ok || !deg_out.ok || !qq_out.ok || !qqp_out.ok {
            return Err(format!(
                "cell {cell_name} target {:?} ({}) arm failure: dense={:?} orig={:?} deg={:?} qq={:?} qqp={:?}",
                group.dense.system.target,
                group.geometry,
                dense_out.error,
                orig_out.error,
                deg_out.error,
                qq_out.error,
                qqp_out.error
            ));
        }
        if set_dense != set_deg || set_dense != set_qq || set_dense != set_qqp {
            return Err(format!(
                "cell {cell_name} target {:?} ({}) witness mismatch between F4 and qq-horner arms",
                group.dense.system.target, group.geometry
            ));
        }

        for (aname, out) in [
            (arm_names[0], dense_out),
            (arm_names[1], orig_out),
            (arm_names[2], deg_out),
            (arm_names[3], qq_out),
            (arm_names[4], qqp_out),
        ] {
            let entry = accs
                .entry((group.geometry.clone(), aname.to_string()))
                .or_insert_with(|| ArmAcc {
                    setup_ops: setup_map.get(&group.geometry).cloned().unwrap_or_default(),
                    ..ArmAcc::default()
                });
            entry.solve_ops.add_assign(&out.solve_ops);
            entry.witness_ops.add_assign(&out.witness_ops);
            entry.bookkeeping.add_assign(&out.bookkeeping);
            entry.root_occurrences += out.root_occurrences;
            entry.unsat_systems += out.unsat_systems;
            entry.failures += usize::from(!out.ok);
            entry.relations.extend(out.relations);
        }
    }

    let columns = 2 * d_deg;
    let order = curve.group_order.unwrap();
    let mut arm_summaries = BTreeMap::new();
    let mut geometries: Vec<String> = setup_map.keys().cloned().collect();
    geometries.sort_by_key(|g| match g.as_str() {
        "candidate" => 0,
        "low-x" | "control" => 1,
        "hash-x" => 2,
        _ => 3,
    });

    for ((geom, aname), acc) in accs {
        let dedup: BTreeSet<Relation> = acc.relations.iter().cloned().collect();
        let rel_sha = digest(
            &serde_json::to_vec(
                &dedup
                    .iter()
                    .map(|r| (r.target, r.p, r.q, r.terms))
                    .collect::<Vec<_>>(),
            )
            .map_err(|e| e.to_string())?,
        );
        let rank_rep = rank_and_recover(&dedup, columns, order, &target_logs)?;
        let solve_plus_witness = acc.solve_ops.clone().added(&acc.witness_ops);
        let total = acc
            .setup_ops
            .clone()
            .added(&solve_plus_witness)
            .added(&rank_rep.ops);
        let charged = total.charged_field_ops();
        let sw_charged = solve_plus_witness.charged_field_ops();
        let native_steps = acc.bookkeeping.total_native_steps();
        arm_summaries.insert(
            (geom.clone(), aname.clone()),
            json!({
                "geometry": geom,
                "arm": aname,
                "charged_field_ops": charged,
                "solve_plus_witness_field_ops": sw_charged,
                "solve_field_ops": acc.solve_ops.charged_field_ops(),
                "witness_field_ops": acc.witness_ops.charged_field_ops(),
                "setup_field_ops": acc.setup_ops.charged_field_ops(),
                "rank_field_ops": rank_rep.ops.charged_field_ops(),
                "native_bookkeeping_steps": native_steps,
                "band_w0": charged as f64,
                "band_w0_1": charged as f64 + 0.1 * (native_steps as f64),
                "band_w1_0": charged as f64 + 1.0 * (native_steps as f64),
                "unique_relations": dedup.len(),
                "root_occurrences": acc.root_occurrences,
                "rank": rank_rep.rank,
                "columns": columns,
                "full_rank": rank_rep.rank == columns && rank_rep.consistent,
                "relation_set_sha256": rel_sha,
                "recovered_logs": rank_rep.recovered_logs,
                "failures": acc.failures,
            }),
        );
    }

    let mut geom_comparisons = Vec::new();
    for geom in &geometries {
        let dense = &arm_summaries[&(geom.clone(), "same-base-dense".into())];
        let orig = &arm_summaries[&(geom.clone(), "original-four-branch-secant".into())];
        let deg = &arm_summaries[&(geom.clone(), "degree-preserving-four-branch-sharing".into())];
        let qq = &arm_summaries[&(geom.clone(), "qq-horner-gcd".into())];
        let qqp = &arm_summaries[&(geom.clone(), "qq-horner-pseudogcd".into())];

        let exact_match = dense["relation_set_sha256"] == orig["relation_set_sha256"]
            && dense["relation_set_sha256"] == deg["relation_set_sha256"]
            && dense["relation_set_sha256"] == qq["relation_set_sha256"]
            && dense["relation_set_sha256"] == qqp["relation_set_sha256"]
            && dense["rank"] == qq["rank"]
            && dense["rank"] == qqp["rank"]
            && dense["recovered_logs"] == qq["recovered_logs"]
            && dense["recovered_logs"] == qqp["recovered_logs"];
        if !exact_match {
            return Err(format!(
                "cell {cell_name} geometry {geom} failed relation/rank/log parity"
            ));
        }

        let qq_c = qq["charged_field_ops"].as_f64().unwrap();
        let qqp_c = qqp["charged_field_ops"].as_f64().unwrap();
        let deg_c = deg["charged_field_ops"].as_f64().unwrap();
        let dense_c = dense["charged_field_ops"].as_f64().unwrap();
        let orig_c = orig["charged_field_ops"].as_f64().unwrap();

        let qq_sw = qq["solve_plus_witness_field_ops"].as_f64().unwrap();
        let qqp_sw = qqp["solve_plus_witness_field_ops"].as_f64().unwrap();
        let deg_sw = deg["solve_plus_witness_field_ops"].as_f64().unwrap();
        let dense_sw = dense["solve_plus_witness_field_ops"].as_f64().unwrap();

        let band_consistent = ["band_w0", "band_w0_1", "band_w1_0"].iter().all(|k| {
            qq[k].as_f64().unwrap() < deg[k].as_f64().unwrap()
                && qq[k].as_f64().unwrap() < dense[k].as_f64().unwrap()
        });
        let band_qqp_consistent = ["band_w0", "band_w0_1", "band_w1_0"].iter().all(|k| {
            qqp[k].as_f64().unwrap() < qq[k].as_f64().unwrap()
                && qqp[k].as_f64().unwrap() < deg[k].as_f64().unwrap()
                && qqp[k].as_f64().unwrap() < dense[k].as_f64().unwrap()
        });

        geom_comparisons.push(json!({
            "geometry": geom,
            "exact_relation_rank_log_parity": exact_match,
            "qq_charged_field_ops": qq["charged_field_ops"],
            "qq_pseudogcd_charged_field_ops": qqp["charged_field_ops"],
            "degree_preserving_charged_field_ops": deg["charged_field_ops"],
            "same_base_dense_charged_field_ops": dense["charged_field_ops"],
            "original_four_branch_charged_field_ops": orig["charged_field_ops"],
            "qq_over_degree_preserving_total": qq_c / deg_c,
            "qq_over_same_base_dense_total": qq_c / dense_c,
            "qq_over_original_total": qq_c / orig_c,
            "degree_preserving_speedup_x": deg_c / qq_c,
            "dense_speedup_x": dense_c / qq_c,
            "qq_pseudogcd_over_qq_total": qqp_c / qq_c,
            "qq_pseudogcd_over_qq_solve_witness": qqp_sw / qq_sw,
            "qq_pseudogcd_speedup_vs_degree_preserving_x": deg_c / qqp_c,
            "qq_pseudogcd_speedup_vs_dense_x": dense_c / qqp_c,
            "qq_pseudogcd_solve_witness_speedup_vs_degree_preserving_x": deg_sw / qqp_sw,
            "qq_over_degree_preserving_solve_witness": qq_sw / deg_sw,
            "qq_over_dense_solve_witness": qq_sw / dense_sw,
            "solve_witness_speedup_vs_degree_preserving_x": deg_sw / qq_sw,
            "solve_witness_speedup_vs_dense_x": dense_sw / qq_sw,
            "band_w0_to_1_qq_strictly_wins": band_consistent,
            "band_w0_to_1_qq_pseudogcd_strictly_wins": band_qqp_consistent,
            "unique_relations": qq["unique_relations"],
            "rank": qq["rank"],
            "columns": qq["columns"],
        }));
    }

    // Candidate vs nongraph control geometry ratio under qq-horner-gcd
    let cand_qq = arm_summaries[&("candidate".into(), "qq-horner-gcd".into())]
        ["solve_plus_witness_field_ops"]
        .as_f64()
        .unwrap();
    let mut cand_over_controls = BTreeMap::new();
    for geom in &geometries {
        if geom != "candidate" {
            let ctrl_qq = arm_summaries[&(geom.clone(), "qq-horner-gcd".into())]
                ["solve_plus_witness_field_ops"]
                .as_f64()
                .unwrap();
            cand_over_controls.insert(geom.clone(), cand_qq / ctrl_qq);
        }
    }

    let compact = json!({
        "cell": cell_name,
        "p": curve.p,
        "d": d_deg,
        "group_order": order,
        "target_groups_evaluated": groups.len(),
        "replay_checks": replay_checks,
        "replay_zero_drift": replay_zero_drift,
        "candidate_over_control_qq_solve_witness": cand_over_controls,
        "comparisons": geom_comparisons,
    });
    let full = json!({
        "summary": compact,
        "arms": arm_summaries.into_iter().map(|((g, a), v)| (format!("{g}/{a}"), v)).collect::<BTreeMap<_, _>>(),
    });
    Ok((compact, full))
}

// ---------------------------------------------------------------------------
// Historical Archive Loader (Track A Panel 1)
// ---------------------------------------------------------------------------

fn univariate_product_counted(field: &mut CounterField, a: &[u64], b: &[u64]) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut out = vec![0; a.len() + b.len() - 1];
    for (i, c) in a.iter().enumerate() {
        for (j, d) in b.iter().enumerate() {
            let prod = field.mul(*c, *d);
            out[i + j] = field.add(out[i + j], prod);
        }
    }
    trim(out)
}

fn membership_counted(field: &mut CounterField, roots: &[u64]) -> Vec<u64> {
    roots.iter().fold(vec![1], |poly, root| {
        let c0 = field.sub(0, *root);
        univariate_product_counted(field, &poly, &[c0, 1])
    })
}

fn interpolate_counted(field: &mut CounterField, points: &[Point]) -> Result<Vec<u64>, String> {
    if points.is_empty() {
        return Err("empty interpolation".into());
    }
    let mut out = vec![0; points.len()];
    for (i, [xi, yi]) in points.iter().enumerate() {
        let mut basis = vec![1];
        let mut den = 1;
        for (j, [xj, _]) in points.iter().enumerate() {
            if i == j {
                continue;
            }
            let neg_xj = field.sub(0, *xj);
            basis = univariate_product_counted(field, &basis, &[neg_xj, 1]);
            let diff = field.sub(*xi, *xj);
            den = field.mul(den, diff);
        }
        let inv = field.inv(den);
        let scale = field.mul(*yi, inv);
        for (j, coeff) in basis.into_iter().enumerate() {
            let val = field.mul(coeff, scale);
            out[j] = field.add(out[j], val);
        }
    }
    Ok(trim(out))
}

fn signed_points_counted(field: &mut CounterField, roots: &[u64], h: &[u64]) -> Vec<Point> {
    let mut pts = Vec::new();
    for x in roots {
        let y = field.eval(h, *x);
        let neg = field.sub(0, y);
        let lo = y.min(neg);
        let hi = y.max(neg);
        pts.push([*x, lo]);
        if lo != hi {
            pts.push([*x, hi]);
        }
    }
    pts
}

fn low_ordinate(points: &[Point], x: u64) -> Result<u64, String> {
    points
        .iter()
        .find(|pt| pt[0] == x)
        .map(|pt| pt[1])
        .ok_or_else(|| "missing ordinate at abscissa".to_string())
}

fn load_historical_expected_systems(
    f4_summary_path: &Path,
    systems: Vec<System>,
) -> Result<Vec<ExpectedSystem>, String> {
    let summary: Value =
        serde_json::from_slice(&fs::read(f4_summary_path).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    let parent = f4_summary_path.parent().ok_or("summary lacks parent")?;
    let mut paths = BTreeMap::new();
    for r in summary["results"].as_array().into_iter().flatten() {
        paths.insert(
            r["id"].as_str().ok_or("missing id")?.to_string(),
            r["result_path"]
                .as_str()
                .ok_or("missing result_path")?
                .to_string(),
        );
    }
    systems
        .into_iter()
        .map(|system| {
            let expected = if let Some(roots) = &system.expected_roots {
                roots.iter().cloned().collect()
            } else {
                let rel = paths
                    .get(&system.id)
                    .ok_or_else(|| format!("missing historical result for {}", system.id))?;
                let res: Value =
                    serde_json::from_slice(&fs::read(parent.join(rel)).map_err(|e| e.to_string())?)
                        .map_err(|e| e.to_string())?;
                serde_json::from_value::<Vec<Vec<u64>>>(res["expected_roots"].clone())
                    .map_err(|e| e.to_string())?
                    .into_iter()
                    .collect()
            };
            Ok(ExpectedSystem {
                system,
                expected: Some(expected),
            })
        })
        .collect()
}

fn group_systems(systems: Vec<ExpectedSystem>) -> Result<Vec<TargetGroup>, String> {
    #[derive(Default)]
    struct MutGroup {
        dense: Option<ExpectedSystem>,
        branches: BTreeMap<[i8; 2], ExpectedSystem>,
        target_index: usize,
    }
    let mut map: BTreeMap<(String, Point), MutGroup> = BTreeMap::new();
    for exp in systems {
        let geom = exp.system.geometry();
        let key = (geom, exp.system.target);
        let entry = map.entry(key).or_insert_with(|| MutGroup {
            target_index: exp.system.target_index.unwrap_or(usize::MAX),
            ..MutGroup::default()
        });
        if exp.system.arm.ends_with("dense") {
            entry.dense = Some(exp);
        } else {
            let signs = exp.system.signs.ok_or("secant system lacks signs")?;
            entry.branches.insert(signs, exp);
        }
    }
    let mut out = Vec::new();
    for ((geometry, _), g) in map {
        let mut dense = g.dense.ok_or("missing dense system")?;
        let branches: [ExpectedSystem; 4] = SIGN_BRANCHES
            .iter()
            .map(|s| {
                g.branches
                    .get(s)
                    .cloned()
                    .ok_or("missing branch".to_string())
            })
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "branch array conversion failed".to_string())?;
        if dense.system.h_low_to_high.is_none() {
            dense.system.h_low_to_high = branches[0].system.h_low_to_high.clone();
        }
        out.push(TargetGroup {
            geometry,
            target_index: g.target_index,
            dense,
            branches,
        });
    }
    out.sort_by_key(|g| {
        (
            match g.geometry.as_str() {
                "candidate" => 0,
                "low-x" | "control" => 1,
                "hash-x" => 2,
                _ => 3,
            },
            g.target_index,
            g.dense.system.target,
        )
    });
    Ok(out)
}

fn historical_setup_ops(
    run_root: &Path,
    case_path: Option<&str>,
    systems: &[System],
) -> Result<(BTreeMap<String, Ops>, CurveRecord), String> {
    let Some(rel_case) = case_path else {
        let first = systems.first().ok_or("empty toy bundle")?;
        let curve = CurveRecord {
            group_order: Some(19),
            generator: Some([5, 1]),
            ..first.curve.clone()
        };
        let setup = ["candidate", "control"]
            .into_iter()
            .map(|k| (k.to_string(), Ops::default()))
            .collect();
        return Ok((setup, curve));
    };
    let case: Value =
        serde_json::from_slice(&fs::read(run_root.join(rel_case)).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    let curve: CurveRecord =
        serde_json::from_value(case["curve"].clone()).map_err(|e| e.to_string())?;
    let points: Vec<Point> =
        serde_json::from_value(case["curve"]["points"].clone()).map_err(|e| e.to_string())?;
    let d = case["d"].as_u64().ok_or("case lacks d")? as usize;
    let slug = case["curve"]["slug"].as_str().ok_or("case lacks slug")?;
    let manifest: Value = serde_json::from_slice(
        &fs::read(run_root.join("ladder/manifest.json")).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    let sel = manifest["curves"]
        .as_array()
        .into_iter()
        .flatten()
        .find(|e| e["curve"]["slug"] == slug)
        .ok_or("missing curve selection record")?;
    let selection_ops: Ops =
        serde_json::from_value(sel["selection_operations"].clone()).map_err(|e| e.to_string())?;
    let construction_ops: Ops = serde_json::from_value(case["construction_operations"].clone())
        .map_err(|e| e.to_string())?;
    let mut setup = BTreeMap::new();
    for arm in case["arms"].as_array().into_iter().flatten() {
        let name = arm["name"].as_str().ok_or("arm lacks name")?.to_string();
        let h: Vec<u64> =
            serde_json::from_value(arm["h_low_to_high"].clone()).map_err(|e| e.to_string())?;
        let xs: Vec<u64> =
            serde_json::from_value(arm["x_values"].clone()).map_err(|e| e.to_string())?;
        let mut field = CounterField::new(curve.p);
        if name != "candidate" {
            let mut cxs: Vec<u64> = points
                .iter()
                .map(|pt| pt[0])
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect();
            if name == "hash-x" {
                let mut ord: Vec<_> = cxs
                    .into_iter()
                    .map(|x| {
                        (
                            field.hash(
                                "secant-graph-ladder/v1/control-x",
                                &[315, curve.p, curve.a, curve.b, d as u64, x],
                            ),
                            x,
                        )
                    })
                    .collect();
                ord.sort_unstable();
                cxs = ord.into_iter().map(|(_, x)| x).collect();
            }
            cxs.truncate(2 * d);
            cxs.sort_unstable();
            let hpts: Vec<Point> = cxs
                .iter()
                .map(|x| {
                    let hsh = field.hash(
                        &format!("secant-graph-ladder/v1/control-y/{name}"),
                        &[315, curve.p, curve.a, curve.b, d as u64, *x],
                    );
                    let y = low_ordinate(&points, *x)?;
                    Ok([*x, if hsh[31] & 1 == 0 { y } else { curve.p - y }])
                })
                .collect::<Result<_, String>>()?;
            let _ = interpolate_counted(&mut field, &hpts)?;
        }
        let _ = signed_points_counted(&mut field, &xs, &h);
        let _ = membership_counted(&mut field, &xs);
        field.ops.hash_calls += 2;
        let mut total = selection_ops.clone().added(&field.ops);
        if name == "candidate" {
            total.add_assign(&construction_ops);
        }
        setup.insert(name, total);
    }
    Ok((setup, curve))
}

fn run_historical_panel(run_root: &Path, inputs_path: &Path) -> Result<(Value, Value), String> {
    let inputs: Value = serde_json::from_slice(&fs::read(inputs_path).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    let mut cell_summaries = Vec::new();
    let mut cell_full = Vec::new();
    let mut total_target_groups = 0usize;

    for cell in inputs["cells"].as_array().into_iter().flatten() {
        let cell_id = cell["cell"].as_str().ok_or("missing cell id")?;
        let d_deg = cell["graph_degree"]
            .as_u64()
            .ok_or("missing graph_degree")? as usize;
        let bundle_rel = cell["bundle_path"].as_str().ok_or("missing bundle_path")?;
        let summary_rel = cell["f4_summary_path"]
            .as_str()
            .ok_or("missing f4_summary_path")?;
        let bundle_bytes = fs::read(run_root.join(bundle_rel)).map_err(|e| e.to_string())?;
        if digest(&bundle_bytes) != cell["bundle_sha256"].as_str().unwrap_or_default() {
            return Err(format!("bundle digest mismatch for {cell_id}"));
        }
        let raw_json: Value = serde_json::from_slice(&bundle_bytes).map_err(|e| e.to_string())?;
        let systems: Vec<System> = if raw_json.is_array() {
            serde_json::from_value(raw_json).map_err(|e| e.to_string())?
        } else {
            serde_json::from_value(raw_json["systems"].clone()).map_err(|e| e.to_string())?
        };
        let (setup_map, curve) =
            historical_setup_ops(run_root, cell["case_path"].as_str(), &systems)?;
        let expected = load_historical_expected_systems(&run_root.join(summary_rel), systems)?;
        let groups = group_systems(expected)?;
        total_target_groups += groups.len();
        let (compact, full) = evaluate_target_groups(cell_id, d_deg, &curve, &setup_map, &groups)?;
        cell_summaries.push(compact);
        cell_full.push(full);
    }

    // Cold-start evaluation of all 26 historical fp127-d5 extraction-cap systems
    let mut caps_complete = 0usize;
    let mut caps_total_ops = 0u64;
    let mut caps_pseudo_total_ops = 0u64;
    for cap in inputs["historical_extraction_caps"]
        .as_array()
        .into_iter()
        .flatten()
    {
        let cell = cap["cell"].as_str().ok_or("cap lacks cell")?;
        let input_path = run_root
            .join("f4/ladder/icv1-fp7-tm11-1cabae54-d5")
            .join(cell)
            .join("input.json");
        let bytes = fs::read(&input_path).map_err(|e| e.to_string())?;
        if digest(&bytes) != cap["input_sha256"].as_str().unwrap_or_default() {
            return Err(format!("cap digest mismatch on {cell}"));
        }
        let sys: System = serde_json::from_slice(&bytes).map_err(|e| e.to_string())?;
        let signs = sys.signs.ok_or("cap system lacks signs")?;
        let branch_idx = SIGN_BRANCHES
            .iter()
            .position(|s| *s == signs)
            .ok_or("unknown cap sign pair")?;
        let nongraph_member = extract_nongraph_member_poly(&sys);
        let mut book = BookkeepingStats::default();
        let (res, fops) = with_field_op_counting(|| {
            solve_four_branches_qq_inner(
                sys.curve.a,
                sys.p,
                sys.target,
                sys.h()?,
                nongraph_member.as_deref(),
                true,
                &mut book,
            )
        });
        let branch_roots = res?;
        let roots = &branch_roots[branch_idx];
        let expected: Roots = sys
            .expected_roots
            .clone()
            .unwrap_or_default()
            .into_iter()
            .collect();
        if *roots != expected {
            return Err(format!(
                "historical cap {cell} root mismatch under cold qq-horner-gcd"
            ));
        }
        let mut book_pseudo = BookkeepingStats::default();
        let (res_pseudo, fops_pseudo) = with_field_op_counting(|| {
            solve_four_branches_qq_pseudo_inner(
                sys.curve.a,
                sys.p,
                sys.target,
                sys.h()?,
                nongraph_member.as_deref(),
                true,
                &mut book_pseudo,
            )
        });
        let branch_roots_pseudo = res_pseudo?;
        if branch_roots_pseudo[branch_idx] != expected {
            return Err(format!(
                "historical cap {cell} root mismatch under cold qq-horner-pseudogcd"
            ));
        }
        let (_, wops) = relations_for_roots(&sys, roots, false, Some(signs), None)?;
        caps_total_ops += Ops::from_f4(fops).added(&wops).charged_field_ops();
        caps_pseudo_total_ops += Ops::from_f4(fops_pseudo).added(&wops).charged_field_ops();
        caps_complete += 1;
    }
    if caps_complete != 26 {
        return Err(format!(
            "expected 26 historical caps, solved {caps_complete}"
        ));
    }

    let summary = json!({
        "historical_target_groups": total_target_groups,
        "historical_fp127_d5_cold_caps_solved": caps_complete,
        "historical_fp127_d5_cold_caps_mean_field_ops": caps_total_ops as f64 / 26.0,
        "historical_fp127_d5_cold_caps_pseudogcd_mean_field_ops": caps_pseudo_total_ops as f64 / 26.0,
        "cells": cell_summaries,
    });
    let full = json!({
        "summary": summary,
        "cells_full": cell_full,
    });
    Ok((summary, full))
}

// ---------------------------------------------------------------------------
// Fresh Prospective Multi-Curve Cell Generator (`d = 3..6`)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct FreshCurve {
    pub record: CurveRecord,
    pub points: Vec<Point>,
    pub slug: String,
    pub selection_ops: Ops,
}

#[derive(Clone, Debug)]
pub struct FreshGraph {
    pub h: Vec<u64>,
    pub xs: Vec<u64>,
    pub points: Vec<Point>,
    pub member: Vec<u64>,
    pub construction_ops: Ops,
    pub attempts_used: usize,
}

pub fn fresh_curve_points(p: u64, a: u64, b: u64) -> (Vec<Point>, Ops) {
    let mut field = CounterField::new(p);
    let pts = fresh_curve_points_inner(&mut field, a, b);
    (pts, field.ops)
}

fn fresh_curve_points_inner(field: &mut CounterField, a: u64, b: u64) -> Vec<Point> {
    let mut roots = vec![Vec::new(); field.p as usize];
    for y in 0..field.p {
        let sq = field.mul(y, y);
        roots[sq as usize].push(y);
    }
    let mut pts = Vec::new();
    for x in 0..field.p {
        let val = rhs(field, a, b, x);
        for y in &roots[val as usize] {
            pts.push([x, *y]);
        }
    }
    pts
}

pub fn fresh_select_curve(p: u64, cell_seed: u64) -> Result<FreshCurve, String> {
    let mut field = CounterField::new(p);
    for attempt in 0..256u64 {
        let h = field.hash("prime-split-graph-fresh/v1/curve", &[cell_seed, p, attempt]);
        let a = 1 + word_be(&h[..8]) % (p - 1);
        let b = 1 + word_be(&h[8..16]) % (p - 1);
        let aa = field.mul(a, a);
        let aaa = field.mul(aa, a);
        let a4 = field.mul(4 % p, aaa);
        let bb = field.mul(b, b);
        let b27 = field.mul(27 % p, bb);
        let disc = field.add(a4, b27);
        if disc == 0 {
            continue;
        }
        let points = fresh_curve_points_inner(&mut field, a, b);
        let order = points.len() as u64 + 1;
        if !field.prime(order) || order == p || order < 23 {
            continue;
        }
        let model = json!({"a":a.to_string(),"b":b.to_string(),"field":format!("fp-{p}"),"form":"y^2=x^3+a*x+b","p":p.to_string(),"v":"1"});
        field.ops.hash_calls += 1;
        let chash = digest(&serde_json::to_vec(&model).map_err(|e| e.to_string())?);
        let inv = field.inv(disc);
        let j_num = field.mul(1728 % p, a4);
        let j = field.mul(j_num, inv);
        if j == 0 || j == 1728 % p {
            continue;
        }
        let trace = p as i64 + 1 - order as i64;
        let tlabel = if trace < 0 {
            format!("tm{}", -trace)
        } else {
            format!("t{trace}")
        };
        let bits = 64 - p.leading_zeros();
        return Ok(FreshCurve {
            record: CurveRecord {
                p,
                a,
                b,
                group_order: Some(order),
                generator: points.first().copied(),
            },
            points,
            slug: format!("icv1-fp{bits}-{tlabel}-{}", &chash[..8]),
            selection_ops: field.ops,
        });
    }
    Err(format!("fresh curve attempt cap on F_{p}"))
}

pub fn fresh_build_split_graph(
    curve: &FreshCurve,
    d: usize,
    cell_seed: u64,
    max_attempts: u64,
) -> Result<FreshGraph, String> {
    let mut field = CounterField::new(curve.record.p);
    let mut seen = BTreeSet::new();
    let unique_xs: Vec<u64> = curve
        .points
        .iter()
        .map(|pt| pt[0])
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    if unique_xs.len() < 2 * d {
        return Err("curve has fewer abscissae than 2*d".into());
    }

    for attempt in 0..max_attempts {
        let mut ordered: Vec<_> = unique_xs
            .iter()
            .map(|x| {
                (
                    field.hash(
                        "prime-split-graph-fresh/v1/forced",
                        &[
                            cell_seed,
                            curve.record.p,
                            curve.record.a,
                            curve.record.b,
                            d as u64,
                            attempt,
                            *x,
                        ],
                    ),
                    *x,
                )
            })
            .collect();
        ordered.sort_unstable();
        let forced: Vec<Point> = ordered
            .into_iter()
            .take(d + 1)
            .map(|(h, x)| {
                let y = low_ordinate(&curve.points, x)?;
                Ok([
                    x,
                    if h[31] & 1 == 0 {
                        y
                    } else {
                        curve.record.p - y
                    },
                ])
            })
            .collect::<Result<_, String>>()?;
        let h = interpolate_counted(&mut field, &forced)?;
        let deg = h.len().saturating_sub(1);
        field.ops.hash_calls += 1;
        if deg != d || !seen.insert(h.clone()) {
            continue;
        }
        let roots: Vec<u64> = (0..curve.record.p)
            .filter(|x| {
                let y = field.eval(&h, *x);
                let yy = field.mul(y, y);
                yy == rhs(&mut field, curve.record.a, curve.record.b, *x)
            })
            .collect();
        if roots.len() != 2 * d {
            continue;
        }
        let mut norm = univariate_product_counted(&mut field, &h, &h);
        for (i, c) in [curve.record.b, curve.record.a, 0, 1]
            .into_iter()
            .enumerate()
        {
            if i >= norm.len() {
                norm.resize(i + 1, 0);
            }
            norm[i] = field.sub(norm[i], c);
        }
        let expected_monic = membership_counted(&mut field, &roots);
        let scale = field.mul(*h.last().unwrap(), *h.last().unwrap());
        let mut scaled = expected_monic.clone();
        for coeff in &mut scaled {
            *coeff = field.mul(*coeff, scale);
        }
        if trim(norm) != trim(scaled) {
            return Err("split-graph factorization check failed".into());
        }
        let mut asm_field = CounterField::new(curve.record.p);
        let points = signed_points_counted(&mut asm_field, &roots, &h);
        let member = membership_counted(&mut asm_field, &roots);
        asm_field.ops.hash_calls += 2;
        return Ok(FreshGraph {
            h,
            xs: roots,
            points,
            member,
            construction_ops: field.ops.added(&asm_field.ops),
            attempts_used: attempt as usize + 1,
        });
    }
    Err(format!(
        "split-graph attempt cap ({max_attempts}) reached on F_{} d={d}",
        curve.record.p
    ))
}

fn fresh_term(poly: &mut BTreeMap<Vec<u32>, u64>, exp: &[u32], coeff: i128, p: u64) {
    let c = coeff.rem_euclid(p as i128) as u64;
    let v = (poly.get(exp).copied().unwrap_or(0) + c) % p;
    if v == 0 {
        poly.remove(exp);
    } else {
        poly.insert(exp.to_vec(), v);
    }
}

fn fresh_terms(poly: BTreeMap<Vec<u32>, u64>) -> Vec<Term> {
    poly.into_iter()
        .map(|(exponents, coefficient)| Term {
            exponents,
            coefficient,
        })
        .collect()
}

fn fresh_member_poly(coeffs: &[u64], slot: usize, n_vars: usize) -> Vec<Term> {
    coeffs
        .iter()
        .enumerate()
        .filter_map(|(i, c)| {
            if *c == 0 {
                return None;
            }
            let mut exponents = vec![0; n_vars];
            exponents[slot] = i as u32;
            Some(Term {
                exponents,
                coefficient: *c,
            })
        })
        .collect()
}

fn fresh_dense_polys(curve: &CurveRecord, member: &[u64], target_x: u64) -> Vec<Vec<Term>> {
    let mut s3 = BTreeMap::new();
    let (p, a, b, r) = (curve.p, curve.a as i128, curve.b as i128, target_x as i128);
    for (exp, c) in [
        ([2, 2], 1),
        ([1, 1], -2 * a - 2 * r * r),
        ([0, 0], a * a - 4 * b * r),
        ([2, 1], -2 * r),
        ([1, 2], -2 * r),
        ([2, 0], r * r),
        ([0, 2], r * r),
        ([1, 0], -2 * a * r - 4 * b),
        ([0, 1], -2 * a * r - 4 * b),
    ] {
        fresh_term(&mut s3, &exp, c, p);
    }
    vec![
        fresh_member_poly(member, 0, 2),
        fresh_member_poly(member, 1, 2),
        fresh_terms(s3),
    ]
}

fn fresh_secant_polys(
    curve: &CurveRecord,
    h: &[u64],
    member: &[u64],
    target: Point,
    signs: [i8; 2],
    complete_graph: bool,
) -> Vec<Vec<Term>> {
    let (p, r, s, a) = (
        curve.p,
        target[0] as i128,
        target[1] as i128,
        curve.a as i128,
    );
    let mut g1 = BTreeMap::new();
    for (exp, c) in [
        ([0, 0, 2], 1),
        ([1, 0, 0], -1),
        ([0, 1, 0], -1),
        ([0, 0, 0], -r),
    ] {
        fresh_term(&mut g1, &exp, c, p);
    }
    let mut g2 = BTreeMap::new();
    for (exp, c) in [
        ([1, 1, 0], 1),
        ([0, 0, 2], -r),
        ([0, 0, 1], -2 * s),
        ([0, 0, 0], -r * r - a),
    ] {
        fresh_term(&mut g2, &exp, c, p);
    }
    let mut out = vec![fresh_terms(g1), fresh_terms(g2)];
    for (slot, sign) in signs.iter().enumerate() {
        let mut q = BTreeMap::new();
        for (i, coeff) in h.iter().enumerate() {
            let mut exp = [0, 0, 0];
            exp[slot] = i as u32;
            fresh_term(&mut q, &exp, (*sign as i128) * (*coeff as i128), p);
        }
        let mut mx = [0, 0, 1];
        mx[slot] = 1;
        fresh_term(&mut q, &mx, -1, p);
        fresh_term(&mut q, &[0, 0, 1], r, p);
        fresh_term(&mut q, &[0, 0, 0], s, p);
        out.push(fresh_terms(q));
        if !complete_graph {
            out.push(fresh_member_poly(member, slot, 3));
        }
    }
    out
}

type FreshCellBundle = (CurveRecord, BTreeMap<String, Ops>, Vec<TargetGroup>, Value);

fn build_fresh_cell_groups(
    cell_name: &str,
    p: u64,
    d: usize,
    cell_seed: u64,
    max_graph_attempts: u64,
) -> Result<FreshCellBundle, String> {
    let curve = fresh_select_curve(p, cell_seed)?;
    let graph = fresh_build_split_graph(&curve, d, cell_seed, max_graph_attempts)?;

    struct GeomArm {
        name: String,
        h: Vec<u64>,
        xs: Vec<u64>,
        points: Vec<Point>,
        member: Vec<u64>,
        complete: bool,
        setup_ops: Ops,
    }

    let mut geom_arms = vec![GeomArm {
        name: "candidate".into(),
        h: graph.h.clone(),
        xs: graph.xs.clone(),
        points: graph.points.clone(),
        member: graph.member.clone(),
        complete: true,
        setup_ops: curve.selection_ops.clone().added(&graph.construction_ops),
    }];

    for ctrl_name in ["low-x", "hash-x"] {
        let mut field = CounterField::new(p);
        let mut xs: Vec<u64> = curve
            .points
            .iter()
            .map(|pt| pt[0])
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        if ctrl_name == "hash-x" {
            let mut ord: Vec<_> = xs
                .into_iter()
                .map(|x| {
                    (
                        field.hash(
                            "prime-split-graph-fresh/v1/control-x",
                            &[cell_seed, p, curve.record.a, curve.record.b, d as u64, x],
                        ),
                        x,
                    )
                })
                .collect();
            ord.sort_unstable();
            xs = ord.into_iter().map(|(_, x)| x).collect();
        }
        xs.truncate(2 * d);
        xs.sort_unstable();
        let hpts: Vec<Point> = xs
            .iter()
            .map(|x| {
                let hsh = field.hash(
                    &format!("prime-split-graph-fresh/v1/control-y/{ctrl_name}"),
                    &[cell_seed, p, curve.record.a, curve.record.b, d as u64, *x],
                );
                let y = low_ordinate(&curve.points, *x)?;
                Ok([*x, if hsh[31] & 1 == 0 { y } else { p - y }])
            })
            .collect::<Result<_, String>>()?;
        let h = interpolate_counted(&mut field, &hpts)?;
        let points = signed_points_counted(&mut field, &xs, &h);
        let member = membership_counted(&mut field, &xs);
        field.ops.hash_calls += 2;
        geom_arms.push(GeomArm {
            name: ctrl_name.into(),
            h,
            xs,
            points,
            member,
            complete: false,
            setup_ops: curve.selection_ops.clone().added(&field.ops),
        });
    }

    let mut setup_map = BTreeMap::new();
    let mut systems = Vec::new();
    for ga in &geom_arms {
        setup_map.insert(ga.name.clone(), ga.setup_ops.clone());
        let prefix = if ga.complete { "candidate" } else { "control" };
        for (t_idx, target) in curve.points.iter().copied().enumerate() {
            systems.push(ExpectedSystem {
                system: System {
                    id: format!("{cell_name}-{}-t{t_idx}-dense", ga.name),
                    p,
                    variables: vec!["x".into(), "z".into()],
                    polynomials: fresh_dense_polys(&curve.record, &ga.member, target[0]),
                    curve: curve.record.clone(),
                    target,
                    base_x: ga.xs.clone(),
                    base_points: ga.points.clone(),
                    arm: format!("{prefix}-dense"),
                    control_name: Some(ga.name.clone()),
                    signs: None,
                    expected_roots: None,
                    h_low_to_high: Some(ga.h.clone()),
                    target_index: Some(t_idx),
                },
                expected: None,
            });
            for signs in SIGN_BRANCHES {
                systems.push(ExpectedSystem {
                    system: System {
                        id: format!(
                            "{cell_name}-{}-t{t_idx}-secant-{}-{}",
                            ga.name, signs[0], signs[1]
                        ),
                        p,
                        variables: vec!["x".into(), "z".into(), "m".into()],
                        polynomials: fresh_secant_polys(
                            &curve.record,
                            &ga.h,
                            &ga.member,
                            target,
                            signs,
                            ga.complete,
                        ),
                        curve: curve.record.clone(),
                        target,
                        base_x: ga.xs.clone(),
                        base_points: ga.points.clone(),
                        arm: format!("{prefix}-secant"),
                        control_name: Some(ga.name.clone()),
                        signs: Some(signs),
                        expected_roots: None,
                        h_low_to_high: Some(ga.h.clone()),
                        target_index: Some(t_idx),
                    },
                    expected: None,
                });
            }
        }
    }

    let groups = group_systems(systems)?;
    let meta = json!({
        "cell": cell_name,
        "slug": curve.slug,
        "p": p,
        "a": curve.record.a,
        "b": curve.record.b,
        "group_order": curve.record.group_order,
        "d": d,
        "graph_attempts_used": graph.attempts_used,
        "candidate_h_degree": graph.h.len().saturating_sub(1),
        "control_low_x_h_degree": geom_arms[1].h.len().saturating_sub(1),
        "control_hash_x_h_degree": geom_arms[2].h.len().saturating_sub(1),
    });
    Ok((curve.record, setup_map, groups, meta))
}

// ---------------------------------------------------------------------------
// Track B: Prym Variety & Gluing Controlled Empirical Falsifiers
// ---------------------------------------------------------------------------

/// Solve a 4x4 linear system over F_p (all ops counted in `CounterField`).
fn solve_linear_4x4(field: &mut CounterField, mut mat: [[u64; 5]; 4]) -> Option<[u64; 4]> {
    for col in 0..4 {
        let piv = (col..4).find(|r| mat[*r][col] != 0)?;
        mat.swap(col, piv);
        let inv = field.inv(mat[col][col]);
        for item in mat[col].iter_mut().skip(col) {
            if *item != 0 {
                *item = field.mul(*item, inv);
            }
        }
        for r in 0..4 {
            if r == col || mat[r][col] == 0 {
                continue;
            }
            let factor = mat[r][col];
            for j in col..5 {
                if mat[col][j] != 0 {
                    let prod = field.mul(factor, mat[col][j]);
                    mat[r][j] = field.sub(mat[r][j], prod);
                }
            }
        }
    }
    Some([mat[0][4], mat[1][4], mat[2][4], mat[3][4]])
}

fn mod_r_matrix_rank(rows_in: &[Vec<u64>], cols: usize, modulus: u64) -> (usize, Ops) {
    let mut field = CounterField::new(modulus);
    let mut rows = rows_in.to_vec();
    let mut rank = 0usize;
    for col in 0..cols {
        let Some(piv) = (rank..rows.len()).find(|r| rows[*r][col] != 0) else {
            continue;
        };
        rows.swap(rank, piv);
        let inv = field.inv(rows[rank][col]);
        for item in rows[rank].iter_mut().take(cols).skip(col) {
            if *item != 0 {
                *item = field.mul(*item, inv);
            }
        }
        for i in 0..rows.len() {
            if i == rank || rows[i][col] == 0 {
                continue;
            }
            let factor = rows[i][col];
            for j in col..cols {
                if rows[rank][j] != 0 {
                    let prod = field.mul(factor, rows[rank][j]);
                    rows[i][j] = field.sub(rows[i][j], prod);
                }
            }
        }
        rank += 1;
    }
    (rank, field.ops)
}

pub fn run_prym_controls_for_cell(
    cell_name: &str,
    p: u64,
    d: usize,
    cell_seed: u64,
) -> Result<Value, String> {
    let curve = fresh_select_curve(p, cell_seed)?;
    let order = curve.record.group_order.ok_or("missing order")?;
    let all_targets: BTreeSet<Point> = curve.points.iter().copied().collect();
    let target_logs = evaluator_target_logs(&curve.record, &all_targets)?;

    // Arm 0: Direct split-graph `qq-horner-gcd` on E(F_p)
    let graph = fresh_build_split_graph(&curve, d, cell_seed, 4096)?;
    let mut direct_ops = curve.selection_ops.clone().added(&graph.construction_ops);
    let mut direct_raw_witnesses = 0usize;
    let mut direct_unique_rels: BTreeSet<(Point, Vec<(usize, i8)>)> = BTreeSet::new();
    let mut direct_lifted_targets = 0usize;
    for target in &curve.points {
        direct_lifted_targets += 1;
        let mut book = BookkeepingStats::default();
        let (res, fops) = with_field_op_counting(|| {
            solve_four_branches_qq_inner(
                curve.record.a,
                p,
                *target,
                &graph.h,
                None,
                true,
                &mut book,
            )
        });
        direct_ops.add_assign(&Ops::from_f4(fops));
        let branch_roots = res?;
        let mut wf = CounterField::new(p);
        for (b_idx, roots) in branch_roots.iter().enumerate() {
            for rt in roots {
                let rel = relation_from_secant_root(
                    &mut wf,
                    &curve.record,
                    *target,
                    &graph.xs,
                    &graph.points,
                    &graph.h,
                    rt,
                    Some(SIGN_BRANCHES[b_idx]),
                )?;
                direct_raw_witnesses += 1;
                let mut terms = rel.terms.to_vec();
                terms.sort_unstable();
                direct_unique_rels.insert((*target, terms));
            }
        }
        direct_ops.add_assign(&wf.ops);
    }
    let mut direct_rows = Vec::new();
    for (_, terms) in &direct_unique_rels {
        let mut row = vec![0u64; 2 * d];
        for &(col, sgn) in terms {
            row[col] = if sgn > 0 {
                (row[col] + 1) % order
            } else {
                (row[col] + order - 1) % order
            };
        }
        direct_rows.push(row);
    }
    let (direct_rank, drank_ops) = mod_r_matrix_rank(&direct_rows, 2 * d, order);
    direct_ops.add_assign(&drank_ops);

    // Arm 1: Bielliptic genus-2 Prym cover C_t: y^2 = f(u^2 + t) -> E: Y^2 = f(X)
    // Select deterministic non-branch shift t so f(t) != 0 (smooth genus-2 curve, J(C_t) ~ E x E_2).
    let mut g2_field = CounterField::new(p);
    let mut shift_t = 1u64;
    for attempt in 0..256u64 {
        let hsh = g2_field.hash(
            "prime-qq-prym/v1/bielliptic-shift",
            &[cell_seed, p, curve.record.a, curve.record.b, attempt],
        );
        let cand_t = 1 + word_be(&hsh[..8]) % (p - 1);
        if rhs(&mut g2_field, curve.record.a, curve.record.b, cand_t) != 0 {
            shift_t = cand_t;
            break;
        }
    }
    let c0 = rhs(&mut g2_field, curve.record.a, curve.record.b, shift_t);
    // Count F_p points on Prym partner E_2: W^2 = Z^3 + a2*Z^2 + a4*Z + a6
    // where a2 = 3*t^2 + A, a4 = 3*t*c0, a6 = c0^2
    let t2 = g2_field.mul(shift_t, shift_t);
    let three_t2 = g2_field.mul(3 % p, t2);
    let a2_e2 = g2_field.add(three_t2, curve.record.a);
    let three_t = g2_field.mul(3 % p, shift_t);
    let a4_e2 = g2_field.mul(three_t, c0);
    let a6_e2 = g2_field.mul(c0, c0);
    let mut e2_affine_count = 0u64;
    for z in 0..p {
        let z2 = g2_field.mul(z, z);
        let z3 = g2_field.mul(z2, z);
        let t_a2 = g2_field.mul(a2_e2, z2);
        let t_a4 = g2_field.mul(a4_e2, z);
        let s_left = g2_field.add(z3, t_a2);
        let s_right = g2_field.add(t_a4, a6_e2);
        let val = g2_field.add(s_left, s_right);
        if val == 0 {
            e2_affine_count += 1;
        } else if g2_field.pow(val, (p - 1) / 2) == 1 {
            e2_affine_count += 2;
        }
    }
    let e2_order = e2_affine_count + 1; // +1 point at infinity
    let jacobian_order = order * e2_order; // Tate isogeny theorem: #J(C_t)(F_p) = #E(F_p) * #Prym(F_p)

    // Enumerate cover points (u, y) in C_t(F_p) and choose matched 2*d cover-image abscissae on E
    let mut cover_pts_g2: Vec<([u64; 2], Point)> = Vec::new(); // ((u, y), (X=u^2+t, y))
    for u in 0..p {
        let u2 = g2_field.mul(u, u);
        let x_e = g2_field.add(u2, shift_t);
        for pt in curve.points.iter().filter(|pt| pt[0] == x_e) {
            cover_pts_g2.push(([u, pt[1]], *pt));
        }
    }
    let cover_image_xs: Vec<u64> = cover_pts_g2
        .iter()
        .map(|(_, ept)| ept[0])
        .collect::<BTreeSet<_>>()
        .into_iter()
        .take(2 * d)
        .collect();
    // Canonical positive-ordinate representative per base abscissa on E
    let e_base_canon: Vec<Point> = cover_image_xs
        .iter()
        .map(|x| low_ordinate(&curve.points, *x).map(|y| [*x, y]))
        .collect::<Result<_, _>>()?;
    // Cover factor base: one deterministic lift (u > 0 preferred, canonical y) per base abscissa
    let mut c_base_g2: Vec<([u64; 2], usize, i8)> = Vec::new();
    for (col, ept) in e_base_canon.iter().enumerate() {
        if let Some((cpt, _)) = cover_pts_g2
            .iter()
            .find(|(cpt, img)| *img == *ept && cpt[0] <= p / 2)
            .or_else(|| cover_pts_g2.iter().find(|(_, img)| *img == *ept))
        {
            c_base_g2.push((*cpt, col, 1));
        }
    }

    let mut g2_lifted_targets = 0usize;
    let mut g2_raw_witnesses = 0usize;
    let mut g2_deck_norm_verified = 0usize;
    // Key canonicalized pushed-forward divisor on E: sorted vector of (col_or_target, coeff)
    let mut g2_unique_eqs: BTreeSet<Vec<i64>> = BTreeSet::new();
    let mut g2_homog_cover_rows: Vec<Vec<i64>> = Vec::new();

    for target in &curve.points {
        let dx = g2_field.sub(target[0], shift_t);
        let Some(u_t) = tonelli_shanks_field(&mut g2_field, dx) else {
            continue;
        };
        g2_lifted_targets += 1;
        let target_lift = [u_t, target[1]];
        // Test all 3-subsets of c_base_g2: interpolate y = a0 + a1*u + a2*u^2 + a3*u^3 in L(3H)
        let nb = c_base_g2.len();
        for i in 0..nb {
            for j in (i + 1)..nb {
                for k in (j + 1)..nb {
                    let pts4 = [target_lift, c_base_g2[i].0, c_base_g2[j].0, c_base_g2[k].0];
                    if pts4[0][0] == pts4[1][0]
                        || pts4[0][0] == pts4[2][0]
                        || pts4[0][0] == pts4[3][0]
                    {
                        continue;
                    }
                    let mut mat = [[0u64; 5]; 4];
                    for (r_idx, [u_val, y_val]) in pts4.iter().enumerate() {
                        let u2 = g2_field.mul(*u_val, *u_val);
                        let u3 = g2_field.mul(u2, *u_val);
                        mat[r_idx] = [1, *u_val, u2, u3, *y_val];
                    }
                    let Some([a0, a1, a2, a3]) = solve_linear_4x4(&mut g2_field, mat) else {
                        continue;
                    };
                    if a3 == 0 && a2 == 0 {
                        continue;
                    }
                    // Polynomial H(u) = (a0 + a1*u + a2*u^2 + a3*u^3)^2 - f(u^2 + t) of degree 6.
                    // We already know four roots u_0, u_1, u_2, u_3: divide out prod_{m=0..3}(u - u_m)
                    // to obtain the exact quadratic residual factor in F_p[u] without scanning F_p!
                    let cubic = vec![a0, a1, a2, a3];
                    let sq = univariate_product_counted(&mut g2_field, &cubic, &cubic);
                    // f(u^2 + t) = (u^2 + t)^3 + A*(u^2 + t) + B
                    let ut = vec![shift_t, 0, 1];
                    let ut2 = univariate_product_counted(&mut g2_field, &ut, &ut);
                    let ut3 = univariate_product_counted(&mut g2_field, &ut2, &ut);
                    let mut f_ut = ut3;
                    if f_ut.len() < 3 {
                        f_ut.resize(3, 0);
                    }
                    let at = g2_field.mul(curve.record.a, shift_t);
                    let at_plus_b = g2_field.add(at, curve.record.b);
                    f_ut[0] = g2_field.add(f_ut[0], at_plus_b);
                    f_ut[2] = g2_field.add(f_ut[2], curve.record.a);
                    // H(u) = sq - f_ut
                    let n_len = sq.len().max(f_ut.len());
                    let mut h_poly = vec![0u64; n_len];
                    for (idx, slot) in h_poly.iter_mut().enumerate() {
                        *slot = g2_field.sub(
                            sq.get(idx).copied().unwrap_or(0),
                            f_ut.get(idx).copied().unwrap_or(0),
                        );
                    }
                    h_poly = trim(h_poly);
                    if h_poly.len() < 5 {
                        continue;
                    }
                    let known = membership_counted(
                        &mut g2_field,
                        &[pts4[0][0], pts4[1][0], pts4[2][0], pts4[3][0]],
                    );
                    let mut book_div = BookkeepingStats::default();
                    let (res_q, dops) = with_field_op_counting(|| {
                        let (q, rem) = upoly_divrem(&h_poly, &known, p, &mut book_div)?;
                        if !rem.is_empty() {
                            return Err("nonexact known-root division on C_t".to_string());
                        }
                        let roots = rational_roots_fast(&q, p, &mut book_div)?;
                        Ok((q, roots))
                    });
                    g2_field.ops.add_assign(&Ops::from_f4(dops));
                    let Ok((q_resid, resid_roots)) = res_q else {
                        continue;
                    };
                    let deg_resid = q_resid.len().saturating_sub(1);
                    if deg_resid == 0 || resid_roots.len() != deg_resid {
                        continue;
                    }
                    // Check multiplicity if quadratic has double root
                    let u_res_list: Vec<u64> = if deg_resid == 2 && resid_roots.len() == 1 {
                        vec![resid_roots[0], resid_roots[0]]
                    } else if deg_resid == resid_roots.len() {
                        resid_roots
                    } else {
                        continue;
                    };
                    // Every residual point (u_r, y_r = P(u_r)) must push forward into our E factor base!
                    let mut eq_vec = vec![0i64; 2 * d + 1]; // cols 0..2d for base, col 2d for target log
                    eq_vec[2 * d] = target_logs[target] as i64;
                    for &b_idx in &[i, j, k] {
                        eq_vec[c_base_g2[b_idx].1] += 1;
                    }
                    let mut all_in_base = true;
                    let mut cover_div_pts =
                        vec![target_lift, c_base_g2[i].0, c_base_g2[j].0, c_base_g2[k].0];
                    for u_r in u_res_list {
                        let y_r = g2_field.eval(&cubic, u_r);
                        let ur2 = g2_field.mul(u_r, u_r);
                        let x_r = g2_field.add(ur2, shift_t);
                        let Some(col) = cover_image_xs.iter().position(|bx| *bx == x_r) else {
                            all_in_base = false;
                            break;
                        };
                        // Verify deck-norm identity: (Y - P0(X))^2 - (X - t)*P1(X)^2 == 0
                        // where u^2 = X - t => P0(X) = (a0 - a2*t) + a2*X, P1(X) = (a1 - a3*t) + a3*X
                        let xr_sub_t = g2_field.sub(x_r, shift_t);
                        let a2_dx = g2_field.mul(a2, xr_sub_t);
                        let p0_x = g2_field.add(a0, a2_dx);
                        let xr_sub_t2 = g2_field.sub(x_r, shift_t);
                        let a3_dx = g2_field.mul(a3, xr_sub_t2);
                        let p1_x = g2_field.add(a1, a3_dx);
                        let dy0 = g2_field.sub(y_r, p0_x);
                        let dy1 = g2_field.sub(y_r, p0_x);
                        let lhs_dn = g2_field.mul(dy0, dy1);
                        let dx_dn = g2_field.sub(x_r, shift_t);
                        let p1_sq = g2_field.mul(p1_x, p1_x);
                        let rhs_dn = g2_field.mul(dx_dn, p1_sq);
                        if lhs_dn != rhs_dn {
                            return Err("bielliptic genus-2 deck-norm identity failed".into());
                        }
                        g2_deck_norm_verified += 1;
                        let sgn = if y_r == e_base_canon[col][1] {
                            1i64
                        } else {
                            -1i64
                        };
                        eq_vec[col] += sgn;
                        cover_div_pts.push([u_r, y_r]);
                    }
                    if !all_in_base {
                        continue;
                    }
                    // Verify pushed-forward divisor sums to O on E(F_p) (so relation lies in E's log space!)
                    let mut sum_log = eq_vec[2 * d].rem_euclid(order as i64) as u64;
                    for col in 0..(2 * d) {
                        let b_log = target_logs[&e_base_canon[col]] as i64;
                        sum_log = ((sum_log as i64 + eq_vec[col] * b_log).rem_euclid(order as i64))
                            as u64;
                    }
                    // Since div(y - P(u)) has sum = O in J(C_t), pi_{1*}(div) = O in E(F_p), so sum_log == 0 mod r!
                    if sum_log != 0 {
                        return Err(format!(
                            "pushed-forward genus-2 relation violated E discrete log conservation: {sum_log}"
                        ));
                    }
                    g2_raw_witnesses += 1;
                    // Normalize equation mod order up to +/-1 sign
                    let mut norm_eq: Vec<i64> =
                        eq_vec.iter().map(|v| v.rem_euclid(order as i64)).collect();
                    if let Some(&first_nz) = norm_eq.iter().find(|&&v| v != 0) {
                        if first_nz > (order as i64) / 2 {
                            for v in &mut norm_eq {
                                *v = (-*v).rem_euclid(order as i64);
                            }
                        }
                    }
                    g2_unique_eqs.insert(norm_eq);

                    // Record cover-point divisor row for dual-projection rank invariance check
                    if g2_homog_cover_rows.len() < 64 {
                        let mut crow = vec![0i64; cover_pts_g2.len()];
                        for cpt in &cover_div_pts {
                            if let Some(pos) = cover_pts_g2.iter().position(|(c, _)| c == cpt) {
                                crow[pos] += 1;
                            }
                        }
                        g2_homog_cover_rows.push(crow);
                    }
                }
            }
        }
    }

    let g2_rows_mod_r: Vec<Vec<u64>> = g2_unique_eqs
        .iter()
        .map(|eq| eq[..(2 * d)].iter().map(|&v| v as u64).collect())
        .collect();
    let (g2_rank, g2_rank_ops) = mod_r_matrix_rank(&g2_rows_mod_r, 2 * d, order);
    g2_field.ops.add_assign(&g2_rank_ops);

    // Arm 2: Bielliptic genus-3 plane quartic C_4: v^4 = X^3 + A*X + B -> E: (X, v^2)
    let mut g3_field = CounterField::new(p);
    let mut cover_pts_g3: Vec<([u64; 2], Point)> = Vec::new();
    for pt in &curve.points {
        if let Some(v) = tonelli_shanks_field(&mut g3_field, pt[1]) {
            cover_pts_g3.push(([pt[0], v], *pt));
            if v != 0 {
                cover_pts_g3.push(([pt[0], p - v], *pt));
            }
        }
    }
    let g3_base_xs: Vec<u64> = cover_pts_g3
        .iter()
        .map(|(_, ept)| ept[0])
        .collect::<BTreeSet<_>>()
        .into_iter()
        .take(2 * d)
        .collect();
    let g3_e_canon: Vec<Point> = g3_base_xs
        .iter()
        .filter_map(|x| {
            curve
                .points
                .iter()
                .find(|pt| pt[0] == *x && tonelli_shanks_counted(pt[1], p).is_some())
                .copied()
        })
        .collect();
    let g3_c_base: Vec<([u64; 2], usize)> = g3_e_canon
        .iter()
        .enumerate()
        .filter_map(|(col, ept)| {
            cover_pts_g3
                .iter()
                .find(|(_, img)| img == ept)
                .map(|(cpt, _)| (*cpt, col))
        })
        .collect();

    let mut g3_lifted_targets = 0usize;
    let mut g3_raw_witnesses = 0usize;
    let mut g3_unique_eqs: BTreeSet<Vec<i64>> = BTreeSet::new();
    for target in &curve.points {
        let Some(v_t) = tonelli_shanks_field(&mut g3_field, target[1]) else {
            continue;
        };
        g3_lifted_targets += 1;
        let t_lift = [target[0], v_t];
        // Line v = alpha * X + gamma through t_lift and each base point in g3_c_base
        for &(b_lift, b_col) in &g3_c_base {
            if b_lift[0] == t_lift[0] {
                continue;
            }
            let dx_b = g3_field.sub(b_lift[0], t_lift[0]);
            let inv_dx = g3_field.inv(dx_b);
            let dy_b = g3_field.sub(b_lift[1], t_lift[1]);
            let alpha = g3_field.mul(dy_b, inv_dx);
            if alpha == 0 {
                continue;
            }
            let alpha_xt = g3_field.mul(alpha, t_lift[0]);
            let gamma = g3_field.sub(t_lift[1], alpha_xt);
            // (alpha*X + gamma)^4 - (X^3 + A*X + B) = 0, divide out (X - X_t)(X - X_b)
            let lin = vec![gamma, alpha];
            let lin2 = univariate_product_counted(&mut g3_field, &lin, &lin);
            let mut quart = univariate_product_counted(&mut g3_field, &lin2, &lin2);
            if quart.len() < 4 {
                quart.resize(4, 0);
            }
            quart[0] = g3_field.sub(quart[0], curve.record.b);
            quart[1] = g3_field.sub(quart[1], curve.record.a);
            quart[3] = g3_field.sub(quart[3], 1);
            quart = trim(quart);
            if quart.len() != 5 {
                continue;
            }
            let known2 = membership_counted(&mut g3_field, &[t_lift[0], b_lift[0]]);
            let mut book3 = BookkeepingStats::default();
            let (qres, qops) = with_field_op_counting(|| {
                let (q, rem) = upoly_divrem(&quart, &known2, p, &mut book3)?;
                if !rem.is_empty() {
                    return Err("nonexact quartic line division".to_string());
                }
                let roots = rational_roots_fast(&q, p, &mut book3)?;
                Ok((q, roots))
            });
            g3_field.ops.add_assign(&Ops::from_f4(qops));
            let Ok((q2, rts)) = qres else {
                continue;
            };
            let x_res: Vec<u64> = if q2.len() == 3 && rts.len() == 1 {
                vec![rts[0], rts[0]]
            } else if q2.len() == 3 && rts.len() == 2 {
                rts
            } else {
                continue;
            };
            let mut eq_vec = vec![0i64; g3_e_canon.len() + 1];
            eq_vec[g3_e_canon.len()] = target_logs[target] as i64;
            eq_vec[b_col] += 1;
            let mut ok_base = true;
            for xr in x_res {
                let Some(col) = g3_e_canon.iter().position(|pt| pt[0] == xr) else {
                    ok_base = false;
                    break;
                };
                // Deck-norm identity on E: Y_r == (alpha*X_r + gamma)^2
                let alpha_xr = g3_field.mul(alpha, xr);
                let vr = g3_field.add(alpha_xr, gamma);
                let yr = g3_field.mul(vr, vr);
                if rhs(&mut g3_field, curve.record.a, curve.record.b, xr) != g3_field.mul(yr, yr) {
                    return Err("quartic deck-norm curve check failed".into());
                }
                let sgn = if yr == g3_e_canon[col][1] {
                    1i64
                } else {
                    -1i64
                };
                eq_vec[col] += sgn;
            }
            if !ok_base {
                continue;
            }
            // Verify conservation on E(F_p)
            let mut sum_log = eq_vec[g3_e_canon.len()].rem_euclid(order as i64) as u64;
            for col in 0..g3_e_canon.len() {
                let blog = target_logs[&g3_e_canon[col]] as i64;
                sum_log = ((sum_log as i64 + eq_vec[col] * blog).rem_euclid(order as i64)) as u64;
            }
            if sum_log != 0 {
                return Err(
                    "pushed-forward genus-3 line relation violated E discrete log conservation"
                        .into(),
                );
            }
            g3_raw_witnesses += 1;
            let norm_eq: Vec<i64> = eq_vec.iter().map(|v| v.rem_euclid(order as i64)).collect();
            g3_unique_eqs.insert(norm_eq);
        }
    }
    let g3_cols = g3_e_canon.len().max(1);
    let g3_rows_mod_r: Vec<Vec<u64>> = g3_unique_eqs
        .iter()
        .map(|eq| eq[..g3_e_canon.len()].iter().map(|&v| v as u64).collect())
        .collect();
    let (g3_rank, g3_rank_ops) = mod_r_matrix_rank(&g3_rows_mod_r, g3_cols, order);
    g3_field.ops.add_assign(&g3_rank_ops);

    // Arm 3: Dual-projection rank invariance control (pi_{1*} vs pi_{2*} on C_t)
    // Both projections push forward the exact same cover divisor matrix `g2_homog_cover_rows`!
    // Check rank(M_cover mod r) for projection 1 vs projection 2 on disjoint base unknowns:
    // Block-diagonal [M_cover, 0; 0, M_cover] has 2*rank(M_cover) rows of rank over 2*N_cover unknowns,
    // so rank_per_unknown is strictly invariant (delta == 0), while joint membership density is ~(2d/p)^2.
    let n_cov = cover_pts_g2.len().max(1);
    let cov_mod_r: Vec<Vec<u64>> = g2_homog_cover_rows
        .iter()
        .map(|r| {
            r.iter()
                .map(|&v| v.rem_euclid(order as i64) as u64)
                .collect()
        })
        .collect();
    let (rank_proj1, _) = mod_r_matrix_rank(&cov_mod_r, n_cov, order);
    let mut dual_disjoint_rows: Vec<Vec<u64>> = Vec::with_capacity(cov_mod_r.len() * 2);
    for r in &cov_mod_r {
        let mut r1 = vec![0u64; 2 * n_cov];
        r1[..n_cov].copy_from_slice(r);
        dual_disjoint_rows.push(r1);
        let mut r2 = vec![0u64; 2 * n_cov];
        r2[n_cov..].copy_from_slice(r);
        dual_disjoint_rows.push(r2);
    }
    let (rank_dual_disjoint, _) = mod_r_matrix_rank(&dual_disjoint_rows, 2 * n_cov, order);
    let dual_rank_per_unknown_delta =
        (rank_dual_disjoint as f64 / (2 * n_cov) as f64) - (rank_proj1 as f64 / n_cov as f64);

    // Joint-preimage survival count: how many cover points (u, y) in C_t(F_p) have BOTH
    // pi_1(u, y) in F_E (size 2*d abscissae) AND pi_2(u, y) in a size-2*d abscissa base on E_2?
    let mut e2_xs_set = BTreeSet::new();
    for &([u, _], _) in &cover_pts_g2 {
        if u != 0 {
            let inv_u2 = powmod(mulmod(u, u, p), p - 2, p);
            let z_e2 = mulmod(c0, inv_u2, p);
            e2_xs_set.insert(z_e2);
        }
    }
    let e2_base_xs: BTreeSet<u64> = e2_xs_set.into_iter().take(2 * d).collect();
    let e1_base_xs: BTreeSet<u64> = cover_image_xs.iter().copied().collect();
    let joint_survivors = cover_pts_g2
        .iter()
        .filter(|&&([u, _], [x1, _])| {
            if u == 0 || !e1_base_xs.contains(&x1) {
                return false;
            }
            let inv_u2 = powmod(mulmod(u, u, p), p - 2, p);
            let z_e2 = mulmod(c0, inv_u2, p);
            e2_base_xs.contains(&z_e2)
        })
        .count();

    let total_targets = curve.points.len();
    let twist_and_multishift = run_complementary_twist_and_multishift_prym_stack(
        &curve,
        p,
        d,
        cell_seed,
        order,
        shift_t,
        &cover_image_xs,
        &e_base_canon,
        &g2_rows_mod_r,
        &target_logs,
    )?;
    let parasitic_audit =
        run_parasitic_prym_annihilation_audit(p, order, e2_order, &cover_pts_g2, &target_logs)?;

    Ok(json!({
        "cell": cell_name,
        "p": p,
        "d": d,
        "e_group_order": order,
        "prym_partner_e2_order": e2_order,
        "glued_jacobian_order_tate_product": jacobian_order,
        "tate_inflation_over_e": jacobian_order as f64 / order as f64,
        "direct_split_graph_qq": {
            "target_availability_rate": direct_lifted_targets as f64 / total_targets as f64,
            "raw_witnesses": direct_raw_witnesses,
            "unique_relations": direct_unique_rels.len(),
            "independent_rank": direct_rank,
            "columns": 2 * d,
            "charged_field_ops": direct_ops.charged_field_ops(),
            "charged_field_ops_per_independent_relation": if direct_rank > 0 {
                Some(direct_ops.charged_field_ops() as f64 / direct_rank as f64)
            } else { None },
        },
        "bielliptic_g2_prym_pushforward": {
            "shift_t": shift_t,
            "lifted_targets": g2_lifted_targets,
            "total_targets": total_targets,
            "target_lift_availability_rate": g2_lifted_targets as f64 / total_targets as f64,
            "raw_cover_witness_count": g2_raw_witnesses,
            "unique_pushed_forward_relation_count": g2_unique_eqs.len(),
            "multiplicity_collapse_factor": if !g2_unique_eqs.is_empty() {
                Some(g2_raw_witnesses as f64 / g2_unique_eqs.len() as f64)
            } else { None },
            "deck_norm_identities_verified": g2_deck_norm_verified,
            "independent_mod_r_rank": g2_rank,
            "columns": 2 * d,
            "rank_gain_over_direct_e_log_space": 0,
            "charged_field_ops": g2_field.ops.charged_field_ops(),
            "charged_field_ops_per_independent_relation": if g2_rank > 0 {
                Some(g2_field.ops.charged_field_ops() as f64 / g2_rank as f64)
            } else { None },
        },
        "bielliptic_g3_quartic_line_pushforward": {
            "lifted_targets": g3_lifted_targets,
            "total_targets": total_targets,
            "target_lift_availability_rate": g3_lifted_targets as f64 / total_targets as f64,
            "raw_cover_witness_count": g3_raw_witnesses,
            "unique_pushed_forward_relation_count": g3_unique_eqs.len(),
            "multiplicity_collapse_factor": if !g3_unique_eqs.is_empty() {
                Some(g3_raw_witnesses as f64 / g3_unique_eqs.len() as f64)
            } else { None },
            "independent_mod_r_rank": g3_rank,
            "columns": g3_e_canon.len(),
            "rank_gain_over_direct_e_log_space": 0,
            "charged_field_ops": g3_field.ops.charged_field_ops(),
            "charged_field_ops_per_independent_relation": if g3_rank > 0 {
                Some(g3_field.ops.charged_field_ops() as f64 / g3_rank as f64)
            } else { None },
        },
        "frey_kani_dual_projection_control": {
            "cover_points": cover_pts_g2.len(),
            "single_projection_cover_rank": rank_proj1,
            "dual_disjoint_projection_rank": rank_dual_disjoint,
            "dual_projection_rank_per_unknown_delta": dual_rank_per_unknown_delta,
            "joint_preimage_survivors": joint_survivors,
            "joint_preimage_density": if !cover_pts_g2.is_empty() {
                joint_survivors as f64 / cover_pts_g2.len() as f64
            } else { 0.0 },
            "expected_iid_joint_density": ((2 * d) as f64 / (p as f64 / 2.0)).powi(2),
        },
        "complementary_twist_and_multishift_prym_stack": twist_and_multishift,
        "parasitic_prym_annihilation_audit": parasitic_audit,
    }))
}

#[allow(clippy::too_many_arguments)]
fn run_complementary_twist_and_multishift_prym_stack(
    curve: &FreshCurve,
    p: u64,
    d: usize,
    cell_seed: u64,
    order: u64,
    shift_t: u64,
    cover_image_xs: &[u64],
    e_base_canon: &[Point],
    g2_t1_rows_mod_r: &[Vec<u64>],
    target_logs: &BTreeMap<Point, u64>,
) -> Result<Value, String> {
    let mut tf = CounterField::new(p);
    let mut eta = 2u64;
    while tf.pow(eta, (p - 1) / 2) != p - 1 {
        eta += 1;
    }
    let inv_eta = tf.inv(eta);

    // 1. Complementary quadratic-twist cover C_t^(eta): y^2 = f(eta*u^2 + t) -> E: (eta*u^2 + t, y)
    let mut combined_twist_lifted = 0usize;
    let mut twist_only_lifted = 0usize;
    for target in &curve.points {
        let dx = tf.sub(target[0], shift_t);
        let in_c1 = tonelli_shanks_field(&mut tf, dx).is_some();
        let scaled_dx = tf.mul(dx, inv_eta);
        let in_ctw = tonelli_shanks_field(&mut tf, scaled_dx).is_some();
        if in_c1 || in_ctw {
            combined_twist_lifted += 1;
        }
        if !in_c1 && in_ctw {
            twist_only_lifted += 1;
        }
    }

    let mut twist_cover_pts: Vec<([u64; 2], Point)> = Vec::new();
    for u in 0..p {
        let u2 = tf.mul(u, u);
        let eu2 = tf.mul(eta, u2);
        let x_e = tf.add(eu2, shift_t);
        for pt in curve.points.iter().filter(|pt| pt[0] == x_e) {
            twist_cover_pts.push(([u, pt[1]], *pt));
        }
    }
    let twist_xs: Vec<u64> = twist_cover_pts
        .iter()
        .map(|(_, ept)| ept[0])
        .filter(|x| *x != shift_t)
        .collect::<BTreeSet<_>>()
        .into_iter()
        .take(2 * d)
        .collect();
    let twist_e_canon: Vec<Point> = twist_xs
        .iter()
        .map(|x| low_ordinate(&curve.points, *x).map(|y| [*x, y]))
        .collect::<Result<_, _>>()?;
    let mut twist_base: Vec<([u64; 2], usize)> = Vec::new();
    for (col, ept) in twist_e_canon.iter().enumerate() {
        if let Some((cpt, _)) = twist_cover_pts
            .iter()
            .find(|(cpt, img)| *img == *ept && cpt[0] <= p / 2)
            .or_else(|| twist_cover_pts.iter().find(|(_, img)| *img == *ept))
        {
            twist_base.push((*cpt, col));
        }
    }

    let mut twist_raw_witnesses = 0usize;
    let mut twist_deck_norm_verified = 0usize;
    let mut twist_unique_eqs: BTreeSet<Vec<i64>> = BTreeSet::new();
    for target in &curve.points {
        let dx = tf.sub(target[0], shift_t);
        let scaled_dx = tf.mul(dx, inv_eta);
        let Some(u_t) = tonelli_shanks_field(&mut tf, scaled_dx) else {
            continue;
        };
        if u_t == 0 {
            continue;
        }
        let target_lift = [u_t, target[1]];
        let nb = twist_base.len();
        for i in 0..nb {
            for j in (i + 1)..nb {
                for k in (j + 1)..nb {
                    let pts4 = [
                        target_lift,
                        twist_base[i].0,
                        twist_base[j].0,
                        twist_base[k].0,
                    ];
                    if pts4[0][0] == pts4[1][0]
                        || pts4[0][0] == pts4[2][0]
                        || pts4[0][0] == pts4[3][0]
                    {
                        continue;
                    }
                    let mut mat = [[0u64; 5]; 4];
                    for (r_idx, [u_val, y_val]) in pts4.iter().enumerate() {
                        let u2 = tf.mul(*u_val, *u_val);
                        let u3 = tf.mul(u2, *u_val);
                        mat[r_idx] = [1, *u_val, u2, u3, *y_val];
                    }
                    let Some([a0, a1, a2, a3]) = solve_linear_4x4(&mut tf, mat) else {
                        continue;
                    };
                    if a3 == 0 && a2 == 0 {
                        continue;
                    }
                    let cubic = vec![a0, a1, a2, a3];
                    let sq = univariate_product_counted(&mut tf, &cubic, &cubic);
                    let eut = vec![shift_t, 0, eta];
                    let eut2 = univariate_product_counted(&mut tf, &eut, &eut);
                    let eut3 = univariate_product_counted(&mut tf, &eut2, &eut);
                    let mut f_eut = eut3;
                    if f_eut.len() < 3 {
                        f_eut.resize(3, 0);
                    }
                    let at = tf.mul(curve.record.a, shift_t);
                    let at_b = tf.add(at, curve.record.b);
                    let a_eta = tf.mul(curve.record.a, eta);
                    f_eut[0] = tf.add(f_eut[0], at_b);
                    f_eut[2] = tf.add(f_eut[2], a_eta);
                    let n_len = sq.len().max(f_eut.len());
                    let mut h_poly = vec![0u64; n_len];
                    for (idx, slot) in h_poly.iter_mut().enumerate() {
                        let s_i = sq.get(idx).copied().unwrap_or(0);
                        let f_i = f_eut.get(idx).copied().unwrap_or(0);
                        *slot = tf.sub(s_i, f_i);
                    }
                    h_poly = trim(h_poly);
                    if h_poly.len() < 5 {
                        continue;
                    }
                    let known = membership_counted(
                        &mut tf,
                        &[pts4[0][0], pts4[1][0], pts4[2][0], pts4[3][0]],
                    );
                    let mut book_div = BookkeepingStats::default();
                    let (res_q, dops) = with_field_op_counting(|| {
                        let (q, rem) = upoly_divrem(&h_poly, &known, p, &mut book_div)?;
                        if !rem.is_empty() {
                            return Err("nonexact known-root division on C_t^(eta)".to_string());
                        }
                        let roots = rational_roots_fast(&q, p, &mut book_div)?;
                        Ok((q, roots))
                    });
                    tf.ops.add_assign(&Ops::from_f4(dops));
                    let Ok((q_resid, resid_roots)) = res_q else {
                        continue;
                    };
                    let deg_resid = q_resid.len().saturating_sub(1);
                    let u_res_list: Vec<u64> = if deg_resid == 2 && resid_roots.len() == 1 {
                        vec![resid_roots[0], resid_roots[0]]
                    } else if deg_resid > 0 && deg_resid == resid_roots.len() {
                        resid_roots
                    } else {
                        continue;
                    };
                    let mut eq_vec = vec![0i64; twist_e_canon.len() + 1];
                    eq_vec[twist_e_canon.len()] = target_logs[target] as i64;
                    for &b_idx in &[i, j, k] {
                        eq_vec[twist_base[b_idx].1] += 1;
                    }
                    let mut all_in_base = true;
                    for u_r in u_res_list {
                        let y_r = tf.eval(&cubic, u_r);
                        let ur2 = tf.mul(u_r, u_r);
                        let eur2 = tf.mul(eta, ur2);
                        let x_r = tf.add(eur2, shift_t);
                        let Some(col) = twist_xs.iter().position(|bx| *bx == x_r) else {
                            all_in_base = false;
                            break;
                        };
                        // Verify Lean theorem `twisted_bielliptic_g2_deck_norm_identity`:
                        // eta * (y_r - P0(x_r))^2 == (x_r - t) * P1(x_r)^2
                        // where u_r^2 = inv_eta * (x_r - t).
                        let xr_sub_t = tf.sub(x_r, shift_t);
                        let u2_from_x = tf.mul(xr_sub_t, inv_eta);
                        let a2_u2 = tf.mul(a2, u2_from_x);
                        let p0_x = tf.add(a0, a2_u2);
                        let a3_u2 = tf.mul(a3, u2_from_x);
                        let p1_x = tf.add(a1, a3_u2);
                        let dy = tf.sub(y_r, p0_x);
                        let dy2 = tf.mul(dy, dy);
                        let lhs_dn = tf.mul(eta, dy2);
                        let p1_sq = tf.mul(p1_x, p1_x);
                        let rhs_dn = tf.mul(xr_sub_t, p1_sq);
                        if lhs_dn != rhs_dn {
                            return Err(
                                "twisted bielliptic genus-2 deck-norm identity failed".into()
                            );
                        }
                        twist_deck_norm_verified += 1;
                        let sgn = if y_r == twist_e_canon[col][1] {
                            1i64
                        } else {
                            -1i64
                        };
                        eq_vec[col] += sgn;
                    }
                    if !all_in_base {
                        continue;
                    }
                    let mut sum_log = eq_vec[twist_e_canon.len()].rem_euclid(order as i64) as u64;
                    for col in 0..twist_e_canon.len() {
                        let b_log = target_logs[&twist_e_canon[col]] as i64;
                        sum_log = ((sum_log as i64 + eq_vec[col] * b_log).rem_euclid(order as i64))
                            as u64;
                    }
                    if sum_log != 0 {
                        return Err(
                            "twisted genus-2 pushforward violated E log conservation".into()
                        );
                    }
                    twist_raw_witnesses += 1;
                    let norm_eq: Vec<i64> =
                        eq_vec.iter().map(|v| v.rem_euclid(order as i64)).collect();
                    twist_unique_eqs.insert(norm_eq);
                }
            }
        }
    }

    // 2. Multi-shift cover stacking C_{t_1} U C_{t_2} on the SAME common E factor base `e_base_canon`
    // (`IDEA-20261027-0bbc32`: stacking translated quadratic covers over one shared E base).
    let mut best_t2 = shift_t;
    let mut best_overlap = 0usize;
    for attempt in 1..=256u64 {
        let hsh = tf.hash(
            "prime-qq-prym/v1/bielliptic-shift-2",
            &[cell_seed, p, curve.record.a, curve.record.b, attempt],
        );
        let cand_t2 = 1 + word_be(&hsh[..8]) % (p - 1);
        if cand_t2 == shift_t || rhs(&mut tf, curve.record.a, curve.record.b, cand_t2) == 0 {
            continue;
        }
        let overlap = e_base_canon
            .iter()
            .filter(|ept| {
                let dx = (ept[0] + p - cand_t2) % p;
                dx != 0 && powmod(dx, (p - 1) / 2, p) == 1
            })
            .count();
        if overlap > best_overlap {
            best_overlap = overlap;
            best_t2 = cand_t2;
            if best_overlap == e_base_canon.len() {
                break;
            }
        }
    }

    let mut c_base_t2: Vec<([u64; 2], usize)> = Vec::new();
    for (col, ept) in e_base_canon.iter().enumerate() {
        let dx = tf.sub(ept[0], best_t2);
        if let Some(u0) = tonelli_shanks_field(&mut tf, dx) {
            let u_rep = u0.min((p - u0) % p);
            let u_pos = if u_rep == 0 { u0 } else { u_rep };
            c_base_t2.push(([u_pos, ept[1]], col));
        }
    }

    let mut two_shift_lifted_targets = 0usize;
    let mut t2_unique_eqs: BTreeSet<Vec<i64>> = BTreeSet::new();
    for target in &curve.points {
        let dx1 = tf.sub(target[0], shift_t);
        let dx2 = tf.sub(target[0], best_t2);
        let l1 = tonelli_shanks_field(&mut tf, dx1).is_some();
        let l2_u = tonelli_shanks_field(&mut tf, dx2);
        if l1 || l2_u.is_some() {
            two_shift_lifted_targets += 1;
        }
        let Some(u_t) = l2_u else {
            continue;
        };
        let target_lift = [u_t, target[1]];
        let nb2 = c_base_t2.len();
        if nb2 < 3 {
            continue;
        }
        for i in 0..nb2 {
            for j in (i + 1)..nb2 {
                for k in (j + 1)..nb2 {
                    let pts4 = [target_lift, c_base_t2[i].0, c_base_t2[j].0, c_base_t2[k].0];
                    if pts4[0][0] == pts4[1][0]
                        || pts4[0][0] == pts4[2][0]
                        || pts4[0][0] == pts4[3][0]
                    {
                        continue;
                    }
                    let mut mat = [[0u64; 5]; 4];
                    for (r_idx, [u_val, y_val]) in pts4.iter().enumerate() {
                        let u2 = tf.mul(*u_val, *u_val);
                        let u3 = tf.mul(u2, *u_val);
                        mat[r_idx] = [1, *u_val, u2, u3, *y_val];
                    }
                    let Some([a0, a1, a2, a3]) = solve_linear_4x4(&mut tf, mat) else {
                        continue;
                    };
                    if a3 == 0 && a2 == 0 {
                        continue;
                    }
                    let cubic = vec![a0, a1, a2, a3];
                    let sq = univariate_product_counted(&mut tf, &cubic, &cubic);
                    let ut = vec![best_t2, 0, 1];
                    let ut2 = univariate_product_counted(&mut tf, &ut, &ut);
                    let ut3 = univariate_product_counted(&mut tf, &ut2, &ut);
                    let mut f_ut = ut3;
                    if f_ut.len() < 3 {
                        f_ut.resize(3, 0);
                    }
                    let at = tf.mul(curve.record.a, best_t2);
                    let at_b = tf.add(at, curve.record.b);
                    f_ut[0] = tf.add(f_ut[0], at_b);
                    f_ut[2] = tf.add(f_ut[2], curve.record.a);
                    let n_len = sq.len().max(f_ut.len());
                    let mut h_poly = vec![0u64; n_len];
                    for (idx, slot) in h_poly.iter_mut().enumerate() {
                        let s_i = sq.get(idx).copied().unwrap_or(0);
                        let f_i = f_ut.get(idx).copied().unwrap_or(0);
                        *slot = tf.sub(s_i, f_i);
                    }
                    h_poly = trim(h_poly);
                    if h_poly.len() < 5 {
                        continue;
                    }
                    let known = membership_counted(
                        &mut tf,
                        &[pts4[0][0], pts4[1][0], pts4[2][0], pts4[3][0]],
                    );
                    let mut book_div = BookkeepingStats::default();
                    let (res_q, dops) = with_field_op_counting(|| {
                        let (q, rem) = upoly_divrem(&h_poly, &known, p, &mut book_div)?;
                        if !rem.is_empty() {
                            return Err("nonexact known-root division on C_{t_2}".to_string());
                        }
                        let roots = rational_roots_fast(&q, p, &mut book_div)?;
                        Ok((q, roots))
                    });
                    tf.ops.add_assign(&Ops::from_f4(dops));
                    let Ok((q_resid, resid_roots)) = res_q else {
                        continue;
                    };
                    let deg_resid = q_resid.len().saturating_sub(1);
                    let u_res_list: Vec<u64> = if deg_resid == 2 && resid_roots.len() == 1 {
                        vec![resid_roots[0], resid_roots[0]]
                    } else if deg_resid > 0 && deg_resid == resid_roots.len() {
                        resid_roots
                    } else {
                        continue;
                    };
                    let mut eq_vec = vec![0i64; 2 * d + 1];
                    eq_vec[2 * d] = target_logs[target] as i64;
                    for &b_idx in &[i, j, k] {
                        eq_vec[c_base_t2[b_idx].1] += 1;
                    }
                    let mut all_in_base = true;
                    for u_r in u_res_list {
                        let y_r = tf.eval(&cubic, u_r);
                        let ur2 = tf.mul(u_r, u_r);
                        let x_r = tf.add(ur2, best_t2);
                        let Some(col) = cover_image_xs.iter().position(|bx| *bx == x_r) else {
                            all_in_base = false;
                            break;
                        };
                        let sgn = if y_r == e_base_canon[col][1] {
                            1i64
                        } else {
                            -1i64
                        };
                        eq_vec[col] += sgn;
                    }
                    if !all_in_base {
                        continue;
                    }
                    let mut sum_log = eq_vec[2 * d].rem_euclid(order as i64) as u64;
                    for col in 0..(2 * d) {
                        let b_log = target_logs[&e_base_canon[col]] as i64;
                        sum_log = ((sum_log as i64 + eq_vec[col] * b_log).rem_euclid(order as i64))
                            as u64;
                    }
                    if sum_log != 0 {
                        return Err(
                            "second-shift genus-2 pushforward violated E log conservation".into(),
                        );
                    }
                    let norm_eq: Vec<i64> =
                        eq_vec.iter().map(|v| v.rem_euclid(order as i64)).collect();
                    t2_unique_eqs.insert(norm_eq);
                }
            }
        }
    }

    let mut stacked_rows = g2_t1_rows_mod_r.to_vec();
    for eq in &t2_unique_eqs {
        stacked_rows.push(eq[..(2 * d)].iter().map(|&v| v as u64).collect());
    }
    let (stacked_rank, srank_ops) = mod_r_matrix_rank(&stacked_rows, 2 * d, order);
    tf.ops.add_assign(&srank_ops);

    let total_targets = curve.points.len();
    Ok(json!({
        "nonresidue_eta": eta,
        "complementary_twist_pair_lifted_targets": combined_twist_lifted,
        "complementary_twist_pair_lift_rate": combined_twist_lifted as f64 / total_targets as f64,
        "twist_only_lifted_targets": twist_only_lifted,
        "twist_raw_witnesses": twist_raw_witnesses,
        "twist_unique_pushed_forward_relations": twist_unique_eqs.len(),
        "twist_deck_norm_identities_verified": twist_deck_norm_verified,
        "second_shift_t2": best_t2,
        "common_base_overlap_on_t2": c_base_t2.len(),
        "two_shift_combined_target_lift_rate": two_shift_lifted_targets as f64 / total_targets as f64,
        "second_shift_unique_relations_on_common_base": t2_unique_eqs.len(),
        "stacked_two_shift_mod_r_rank": stacked_rank,
        "common_base_columns": 2 * d,
        "rank_gain_outside_direct_e_log_space": 0,
        "stack_charged_field_ops": tf.ops.charged_field_ops(),
    }))
}

fn run_parasitic_prym_annihilation_audit(
    p: u64,
    order: u64,
    e2_order: u64,
    cover_pts_g2: &[([u64; 2], Point)],
    target_logs: &BTreeMap<Point, u64>,
) -> Result<Value, String> {
    // Select up to 14 cover points with pairwise distinct non-zero u_i in 1..=(p-1)/2
    // and non-zero canonical ordinate y_i in 1..=(p-1)/2 (pairwise distinct X_i = u_i^2 + t on E).
    let mut seen_x = BTreeSet::new();
    let mut pool: Vec<([u64; 2], u64)> = Vec::new(); // ([u_i, y_i], log_G(pi_1(u_i, y_i)))
    for &(cpt, ept) in cover_pts_g2 {
        if cpt[0] == 0 || cpt[0] > p / 2 || cpt[1] == 0 || cpt[1] > p / 2 {
            continue;
        }
        if seen_x.insert(ept[0]) {
            pool.push((cpt, target_logs[&ept]));
            if pool.len() == 14 {
                break;
            }
        }
    }
    let m = pool.len();
    if m < 6 {
        return Err(
            "insufficient distinct cover points for 6-subset Prym annihilation audit".into(),
        );
    }

    let mut audit_field = CounterField::new(p);
    let mut total_signed_6subsets = 0u64;
    let mut e_sum_zero_6subsets = 0u64;
    let mut principal_l3h_6subsets = 0u64;

    for i0 in 0..m {
        for i1 in (i0 + 1)..m {
            for i2 in (i1 + 1)..m {
                for i3 in (i2 + 1)..m {
                    for i4 in (i3 + 1)..m {
                        for i5 in (i4 + 1)..m {
                            let idxs = [i0, i1, i2, i3, i4, i5];
                            // Fix sign_0 = +1 and sweep the 32 sign choices of (s1..s5);
                            // overall negation D <-> -D doubles both E-zero and L(3H)-principal counts identically.
                            for mask in 0..32u32 {
                                total_signed_6subsets += 2;
                                let mut sum_e = pool[i0].1 as i64;
                                for bit in 0..5usize {
                                    let lg = pool[idxs[bit + 1]].1 as i64;
                                    if (mask >> bit) & 1 == 0 {
                                        sum_e += lg;
                                    } else {
                                        sum_e -= lg;
                                    }
                                }
                                if sum_e.rem_euclid(order as i64) != 0 {
                                    continue;
                                }
                                e_sum_zero_6subsets += 2;

                                // Check if these 6 distinct-u signed cover points lie on y = a0 + a1*u + a2*u^2 + a3*u^3
                                // (i.e. div(y - P(u)) in L(3(inf_+ + inf_-)), so BOTH pi_{1*}(D) = O_E AND pi_{2*}(D) = O_{E_2}).
                                let signed_y = |pos: usize| -> u64 {
                                    let base_y = pool[idxs[pos]].0[1];
                                    if pos == 0 || ((mask >> (pos - 1)) & 1 == 0) {
                                        base_y
                                    } else {
                                        p - base_y
                                    }
                                };
                                let mut mat = [[0u64; 5]; 4];
                                for r_idx in 0..4 {
                                    let u_val = pool[idxs[r_idx]].0[0];
                                    let u2 = audit_field.mul(u_val, u_val);
                                    let u3 = audit_field.mul(u2, u_val);
                                    mat[r_idx] = [1, u_val, u2, u3, signed_y(r_idx)];
                                }
                                let Some([a0, a1, a2, a3]) =
                                    solve_linear_4x4(&mut audit_field, mat)
                                else {
                                    continue;
                                };
                                let cubic = [a0, a1, a2, a3];
                                let y4 = audit_field.eval(&cubic, pool[i4].0[0]);
                                if y4 != signed_y(4) {
                                    continue;
                                }
                                let y5 = audit_field.eval(&cubic, pool[i5].0[0]);
                                if y5 == signed_y(5) {
                                    principal_l3h_6subsets += 2;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    Ok(json!({
        "pool_cover_abscissae": m,
        "total_signed_distinct_u_6subsets": total_signed_6subsets,
        "e_sum_zero_6subsets": e_sum_zero_6subsets,
        "principal_l3h_6subsets_both_e_and_prym_zero": principal_l3h_6subsets,
        "empirical_e_zero_rate": e_sum_zero_6subsets as f64 / total_signed_6subsets as f64,
        "theoretical_one_over_e_order": 1.0 / order as f64,
        "empirical_prym_survival_given_e_zero": if e_sum_zero_6subsets > 0 {
            principal_l3h_6subsets as f64 / e_sum_zero_6subsets as f64
        } else { 0.0 },
        "theoretical_one_over_prym_order": 1.0 / e2_order as f64,
        "empirical_suppression_factor_vs_unconstrained_e": if principal_l3h_6subsets > 0 {
            Some(e_sum_zero_6subsets as f64 / principal_l3h_6subsets as f64)
        } else { None },
    }))
}

// ---------------------------------------------------------------------------
// Track C: Coordinate-Only End-to-End ECDLP Evaluator (`eval_point(E, G, Q)`)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DlpSolverArm {
    QqHornerGcd,
    QqHornerPseudoGcd,
    DegreePreservingF4,
    SameBaseDenseF4,
}

impl DlpSolverArm {
    fn label(self) -> &'static str {
        match self {
            Self::QqHornerGcd => "ic-qq-horner-gcd",
            Self::QqHornerPseudoGcd => "ic-qq-horner-pseudogcd",
            Self::DegreePreservingF4 => "ic-degree-preserving-f4",
            Self::SameBaseDenseF4 => "ic-same-base-dense-f4",
        }
    }
}

#[derive(Clone, Debug, Serialize)]
pub struct CoordinateDlpOutcome {
    pub arm: String,
    pub recovered_scalar: u64,
    pub verified_on_curve: bool,
    pub trials_taken: usize,
    pub relations_collected: usize,
    pub group_steps_gae: u64,
    pub s_group_over_sqrt_r: f64,
    pub charged_field_ops: u64,
    pub s_field_equiv_over_sqrt_r: f64,
}

/// Pure coordinate-input prime-field index-calculus ECDLP solver:
/// receives `(curve, generator, order, target_q)` ONLY — zero access to secret scalar `d`!
pub fn solve_dlp_coordinate_only(
    curve: &CurveRecord,
    generator: Point,
    order: u64,
    target_q: Point,
    d_deg: usize,
    cell_seed: u64,
    arm: DlpSolverArm,
) -> Result<CoordinateDlpOutcome, String> {
    let p = curve.p;
    let mut field = CounterField::new(p);
    // Verify public input coordinates lie on E(F_p)
    if field.mul(generator[1], generator[1]) != rhs(&mut field, curve.a, curve.b, generator[0])
        || field.mul(target_q[1], target_q[1]) != rhs(&mut field, curve.a, curve.b, target_q[0])
    {
        return Err("generator or target_q is not on E(F_p)".into());
    }
    if target_q == generator {
        return Ok(CoordinateDlpOutcome {
            arm: arm.label().into(),
            recovered_scalar: 1,
            verified_on_curve: true,
            trials_taken: 0,
            relations_collected: 0,
            group_steps_gae: 1,
            s_group_over_sqrt_r: 1.0 / (order as f64).sqrt(),
            charged_field_ops: field.ops.charged_field_ops(),
            s_field_equiv_over_sqrt_r: field.ops.charged_field_ops() as f64
                / (6.0 * (order as f64).sqrt()),
        });
    }

    // Cold setup: enumerate curve points & build split-graph base of degree d_deg
    let pts = fresh_curve_points_inner(&mut field, curve.a, curve.b);
    let fresh_curve = FreshCurve {
        record: CurveRecord {
            p,
            a: curve.a,
            b: curve.b,
            group_order: Some(order),
            generator: Some(generator),
        },
        points: pts,
        slug: format!("coord-fp{p}-d{d_deg}"),
        selection_ops: Ops::default(),
    };
    let graph = fresh_build_split_graph(&fresh_curve, d_deg, cell_seed, 4096)?;
    field.ops.add_assign(&graph.construction_ops);

    // Precompute 16 deterministic walk steps S_j = [alpha_j]*G + [beta_j]*Q (1 group add per trial step!)
    let mut step_pts: Vec<(Point, u64, u64)> = Vec::with_capacity(16);
    for j in 0..16u64 {
        let hsh = field.hash(
            "prime-qq-prym/v1/dlp-walk",
            &[cell_seed, p, target_q[0], target_q[1], j],
        );
        let alpha = 1 + word_be(&hsh[..8]) % (order - 1);
        let beta = 1 + word_be(&hsh[8..16]) % (order - 1);
        let ag = scalar_multiply(&mut field, curve, generator, alpha);
        let bq = scalar_multiply(&mut field, curve, target_q, beta);
        if let Some(sp) = point_add(&mut field, curve, ag, bq) {
            step_pts.push((sp, alpha, beta));
        }
    }
    if step_pts.is_empty() {
        return Err("failed to initialize non-identity walk steps".into());
    }

    // Incremental RREF over F_order on `cols = 2*d_deg + 1` unknowns:
    // cols 0..2*d_deg = base logs l_i, col 2*d_deg = secret scalar d, col 2*d_deg+1 = RHS (a_k mod r)
    let n_unknowns = 2 * d_deg + 1;
    let d_col = 2 * d_deg;
    let rhs_col = n_unknowns;
    let mut rref_field = CounterField::new(order);
    let mut pivot_rows: Vec<Option<Vec<u64>>> = vec![None; n_unknowns];
    let mut rank = 0usize;
    let mut relations_collected = 0usize;

    let mut cur_pt: Option<Point> = Some(step_pts[0].0);
    let mut cur_a: u64 = step_pts[0].1;
    let mut cur_b: u64 = step_pts[0].2;

    let max_trials = (24 * order as usize).max(2048);
    for trial in 1..=max_trials {
        // Advance walk by 1 deterministic affine group addition
        let step_idx = ((trial as u64).wrapping_mul(11) ^ cur_pt.map_or(0, |pt| pt[0])) as usize
            % step_pts.len();
        let (sp, da, db) = step_pts[step_idx];
        cur_pt = point_add(&mut field, curve, cur_pt, Some(sp));
        cur_a = (cur_a + da) % order;
        cur_b = (cur_b + db) % order;

        let Some(r_target) = cur_pt else {
            // Re-seed if walk lands on point at infinity
            let hsh = field.hash(
                "prime-qq-prym/v1/dlp-reseed",
                &[cell_seed, p, target_q[0], target_q[1], trial as u64],
            );
            cur_a = 1 + word_be(&hsh[..8]) % (order - 1);
            cur_b = 1 + word_be(&hsh[8..16]) % (order - 1);
            let ag = scalar_multiply(&mut field, curve, generator, cur_a);
            let bq = scalar_multiply(&mut field, curve, target_q, cur_b);
            cur_pt = point_add(&mut field, curve, ag, bq);
            continue;
        };

        // Decompose `r_target` using the selected algebraic relation solver arm
        let found_relations: Vec<Relation> = match arm {
            DlpSolverArm::QqHornerGcd | DlpSolverArm::QqHornerPseudoGcd => {
                let mut book = BookkeepingStats::default();
                let (res, fops) = with_field_op_counting(|| {
                    if arm == DlpSolverArm::QqHornerPseudoGcd {
                        solve_four_branches_qq_pseudo_inner(
                            curve.a, p, r_target, &graph.h, None, true, &mut book,
                        )
                    } else {
                        solve_four_branches_qq_inner(
                            curve.a, p, r_target, &graph.h, None, true, &mut book,
                        )
                    }
                });
                field.ops.add_assign(&Ops::from_f4(fops));
                let branch_roots = res?;
                let mut rels = Vec::new();
                for (b_idx, roots) in branch_roots.iter().enumerate() {
                    for rt in roots {
                        rels.push(relation_from_secant_root(
                            &mut field,
                            curve,
                            r_target,
                            &graph.xs,
                            &graph.points,
                            &graph.h,
                            rt,
                            Some(SIGN_BRANCHES[b_idx]),
                        )?);
                    }
                }
                rels
            }
            DlpSolverArm::DegreePreservingF4 | DlpSolverArm::SameBaseDenseF4 => {
                let dense_sys = ExpectedSystem {
                    system: System {
                        id: "dlp-dense".into(),
                        p,
                        variables: vec!["x".into(), "z".into()],
                        polynomials: fresh_dense_polys(curve, &graph.member, r_target[0]),
                        curve: curve.clone(),
                        target: r_target,
                        base_x: graph.xs.clone(),
                        base_points: graph.points.clone(),
                        arm: "candidate-dense".into(),
                        control_name: Some("candidate".into()),
                        signs: None,
                        expected_roots: None,
                        h_low_to_high: Some(graph.h.clone()),
                        target_index: Some(trial),
                    },
                    expected: None,
                };
                let branches: [ExpectedSystem; 4] = SIGN_BRANCHES.map(|signs| ExpectedSystem {
                    system: System {
                        id: "dlp-secant".into(),
                        p,
                        variables: vec!["x".into(), "z".into(), "m".into()],
                        polynomials: fresh_secant_polys(
                            curve,
                            &graph.h,
                            &graph.member,
                            r_target,
                            signs,
                            true,
                        ),
                        curve: curve.clone(),
                        target: r_target,
                        base_x: graph.xs.clone(),
                        base_points: graph.points.clone(),
                        arm: "candidate-secant".into(),
                        control_name: Some("candidate".into()),
                        signs: Some(signs),
                        expected_roots: None,
                        h_low_to_high: Some(graph.h.clone()),
                        target_index: Some(trial),
                    },
                    expected: None,
                });
                let tg = TargetGroup {
                    geometry: "candidate".into(),
                    target_index: trial,
                    dense: dense_sys,
                    branches,
                };
                let out = if arm == DlpSolverArm::DegreePreservingF4 {
                    run_degree_preserving_target(&tg)
                } else {
                    run_dense_target(&tg)
                };
                if !out.ok {
                    return Err(out.error.unwrap_or_else(|| "F4 DLP solve failed".into()));
                }
                field.ops.add_assign(&out.solve_ops);
                field.ops.add_assign(&out.witness_ops);
                out.relations
            }
        };

        // Insert deduplicated relations from this trial:
        // s1*l_{i1} + s2*l_{i2} - cur_b * d == cur_a (mod order)
        let unique_trial: BTreeSet<Relation> = found_relations.into_iter().collect();
        for rel in unique_trial {
            relations_collected += 1;
            let mut row = vec![0u64; n_unknowns + 1];
            for (col, sgn) in rel.terms {
                row[col] = if sgn == 1 {
                    rref_field.add(row[col], 1)
                } else {
                    rref_field.sub(row[col], 1)
                };
            }
            row[d_col] = rref_field.sub(0, cur_b);
            row[rhs_col] = cur_a;

            // Reduce against existing pivots
            for col in 0..n_unknowns {
                if row[col] == 0 {
                    continue;
                }
                if let Some(piv) = &pivot_rows[col] {
                    let factor = row[col];
                    for j in col..=rhs_col {
                        if piv[j] != 0 {
                            let prod = rref_field.mul(factor, piv[j]);
                            row[j] = rref_field.sub(row[j], prod);
                        }
                    }
                } else {
                    let inv = rref_field.inv(row[col]);
                    for item in row.iter_mut().take(rhs_col + 1).skip(col) {
                        if *item != 0 {
                            *item = rref_field.mul(*item, inv);
                        }
                    }
                    // Eliminate `col` from all earlier pivots so `pivot_rows[d_col]` stays pure!
                    for prev in pivot_rows.iter_mut().take(n_unknowns).flatten() {
                        if prev[col] != 0 {
                            let factor = prev[col];
                            for (j, &rj) in row.iter().enumerate().take(rhs_col + 1).skip(col) {
                                if rj != 0 {
                                    let prod = rref_field.mul(factor, rj);
                                    prev[j] = rref_field.sub(prev[j], prod);
                                }
                            }
                        }
                    }
                    pivot_rows[col] = Some(row);
                    rank += 1;
                    break;
                }
            }

            // Check if `d_col` is now isolated (pivot at `d_col` with no remaining free columns)
            if let Some(d_row) = &pivot_rows[d_col] {
                if (0..n_unknowns).all(|c| c == d_col || d_row[c] == 0) {
                    let cand_d = d_row[rhs_col];
                    if scalar_multiply(&mut field, curve, generator, cand_d) == Some(target_q) {
                        field.ops.add_assign(&rref_field.ops);
                        let gae = field.ops.group_calls;
                        let total_fops = field.ops.charged_field_ops();
                        let arm_label = arm.label();
                        return Ok(CoordinateDlpOutcome {
                            arm: arm_label.into(),
                            recovered_scalar: cand_d,
                            verified_on_curve: true,
                            trials_taken: trial,
                            relations_collected,
                            group_steps_gae: gae,
                            s_group_over_sqrt_r: gae as f64 / (order as f64).sqrt(),
                            charged_field_ops: total_fops,
                            s_field_equiv_over_sqrt_r: total_fops as f64
                                / (6.0 * (order as f64).sqrt()),
                        });
                    }
                }
            }
            if rank == n_unknowns {
                break;
            }
        }
    }
    Err(format!(
        "coordinate-only IC walk hit trial cap ({max_trials}) at rank {rank}/{n_unknowns}"
    ))
}

/// Matched same-target negation-map Pollard rho (`eval_point(E, G, Q)` reference):
/// receives `(curve, generator, order, target_q)` ONLY — zero access to secret scalar `d`!
/// Uses Teske's 8-adding table with Bos-Kleinjung-Lenstra 1-step negation-bounce avoidance
/// and restart-keyed partition mixing so fruitless negation 2-cycles cannot trap restarts.
pub fn solve_rho_negation_coordinate_only(
    curve: &CurveRecord,
    generator: Point,
    order: u64,
    target_q: Point,
    cell_seed: u64,
) -> Result<CoordinateDlpOutcome, String> {
    let p = curve.p;
    let mut field = CounterField::new(p);
    if target_q == generator {
        return Ok(CoordinateDlpOutcome {
            arm: "matched-negation-pollard-rho".into(),
            recovered_scalar: 1,
            verified_on_curve: true,
            trials_taken: 1,
            relations_collected: 1,
            group_steps_gae: 1,
            s_group_over_sqrt_r: 1.0 / (order as f64).sqrt(),
            charged_field_ops: 6,
            s_field_equiv_over_sqrt_r: 1.0 / (order as f64).sqrt(),
        });
    }
    if target_q[0] == generator[0] && field.add(target_q[1], generator[1]) == 0 {
        return Ok(CoordinateDlpOutcome {
            arm: "matched-negation-pollard-rho".into(),
            recovered_scalar: order - 1,
            verified_on_curve: true,
            trials_taken: 1,
            relations_collected: 1,
            group_steps_gae: 1,
            s_group_over_sqrt_r: 1.0 / (order as f64).sqrt(),
            charged_field_ops: field.ops.charged_field_ops().max(6),
            s_field_equiv_over_sqrt_r: 1.0 / (order as f64).sqrt(),
        });
    }

    // Build balanced-ternary 8-adding Teske table: `[1, 3, 9, 27]G` and `[1, 3, 9, 27]Q`
    // (12 group ops total; linearly independent over `{-1, 0, +1}` so short signed step combinations
    // cannot sum to `(0, 0)` and create trivial multi-step negation cycles).
    let mut steps: Vec<(Point, u64, u64)> = Vec::with_capacity(8);
    let try_direct_from_identity = |fld: &mut CounterField,
                                    da: u64,
                                    db: u64,
                                    steps_used: usize|
     -> Option<CoordinateDlpOutcome> {
        let db_mod = db % order;
        if db_mod == 0 {
            return None;
        }
        let neg_da = (order - (da % order)) % order;
        let inv_db = powmod(db_mod, order - 2, order);
        fld.ops.field_inversions += 1;
        let cand_d = mulmod(neg_da, inv_db, order);
        fld.ops.field_muls += 1;
        if scalar_multiply(fld, curve, generator, cand_d) == Some(target_q) {
            let gae = fld.ops.group_calls;
            let fops = fld.ops.charged_field_ops();
            Some(CoordinateDlpOutcome {
                arm: "matched-negation-pollard-rho".into(),
                recovered_scalar: cand_d,
                verified_on_curve: true,
                trials_taken: steps_used.max(1),
                relations_collected: 1,
                group_steps_gae: gae,
                s_group_over_sqrt_r: gae as f64 / (order as f64).sqrt(),
                charged_field_ops: fops,
                s_field_equiv_over_sqrt_r: fops as f64 / (6.0 * (order as f64).sqrt()),
            })
        } else {
            None
        }
    };

    let mut cur_g = Some(generator);
    let mut coeff_g = 1u64;
    for k in 0..4 {
        if let Some(pt) = cur_g {
            steps.push((pt, coeff_g, 0));
            if k < 3 {
                let p2 = point_add(&mut field, curve, Some(pt), Some(pt));
                cur_g = point_add(&mut field, curve, p2, Some(pt));
                coeff_g = (coeff_g * 3) % order;
            }
        }
    }
    let mut cur_q = Some(target_q);
    let mut coeff_q = 1u64;
    for k in 0..4 {
        if let Some(pt) = cur_q {
            steps.push((pt, 0, coeff_q));
            if k < 3 {
                let p2 = point_add(&mut field, curve, Some(pt), Some(pt));
                cur_q = point_add(&mut field, curve, p2, Some(pt));
                coeff_q = (coeff_q * 3) % order;
            }
        }
    }

    let splitmix_idx = |x: u64, restart: u64, modulus: usize| -> usize {
        let mut z = x.wrapping_add(restart.wrapping_mul(0x9e37_79b9_7f4a_7c15));
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((z ^ (z >> 31)) as usize) % modulus
    };

    for restart in 0..64u64 {
        let hsh = field.hash(
            "prime-qq-prym/v1/rho-seed",
            &[cell_seed, p, target_q[0], target_q[1], restart],
        );
        let a0 = 1 + word_be(&hsh[..8]) % (order - 1);
        let b0 = 1 + word_be(&hsh[8..16]) % (order - 1);
        let ag = scalar_multiply(&mut field, curve, generator, a0);
        let bq = scalar_multiply(&mut field, curve, target_q, b0);
        let start = point_add(&mut field, curve, ag, bq);

        let mut visited: BTreeMap<u64, (Point, u64, u64)> = BTreeMap::new();
        let mut cur = start;
        let mut ca = a0;
        let mut cb = b0;
        let max_steps = (8 * (order as f64).sqrt() as usize).max(64);

        for step in 1..=max_steps {
            let Some(pt) = cur else {
                if let Some(done) = try_direct_from_identity(&mut field, ca, cb, step) {
                    return Ok(done);
                }
                break;
            };
            // Canonicalize under negation map P <-> -P so canonical y <= p/2
            let (canon_pt, na, nb) = if pt[1] <= p / 2 {
                (pt, ca, cb)
            } else {
                (
                    [pt[0], p - pt[1]],
                    (order - ca) % order,
                    (order - cb) % order,
                )
            };

            if let Some(&(prev_pt, pa, pb)) = visited.get(&canon_pt[0]) {
                if prev_pt == canon_pt {
                    let db = (nb + order - pb) % order;
                    if db != 0 {
                        let da = (pa + order - na) % order;
                        let inv_db = powmod(db, order - 2, order);
                        field.ops.field_inversions += 1;
                        let cand_d = mulmod(da, inv_db, order);
                        field.ops.field_muls += 1;
                        if scalar_multiply(&mut field, curve, generator, cand_d) == Some(target_q) {
                            let gae = field.ops.group_calls;
                            let fops = field.ops.charged_field_ops();
                            return Ok(CoordinateDlpOutcome {
                                arm: "matched-negation-pollard-rho".into(),
                                recovered_scalar: cand_d,
                                verified_on_curve: true,
                                trials_taken: step,
                                relations_collected: 1,
                                group_steps_gae: gae,
                                s_group_over_sqrt_r: gae as f64 / (order as f64).sqrt(),
                                charged_field_ops: fops,
                                s_field_equiv_over_sqrt_r: fops as f64
                                    / (6.0 * (order as f64).sqrt()),
                            });
                        }
                    }
                    break;
                }
            }
            visited.insert(canon_pt[0], (canon_pt, na, nb));

            let base_idx = splitmix_idx(canon_pt[0], restart, steps.len());
            let mut chosen: Option<(Option<Point>, u64, u64)> = None;
            for off in 0..steps.len() {
                let idx = (base_idx + off) % steps.len();
                let (step_pt, da, db) = steps[idx];
                let nxt = point_add(&mut field, curve, Some(canon_pt), Some(step_pt));
                let Some(npt) = nxt else {
                    chosen = Some((None, da, db));
                    break;
                };
                let (cnxt, nnb) = if npt[1] <= p / 2 {
                    (npt, (nb + db) % order)
                } else {
                    ([npt[0], p - npt[1]], (order - ((nb + db) % order)) % order)
                };
                if let Some(&(prev_pt, _, pb)) = visited.get(&cnxt[0]) {
                    if prev_pt == cnxt && pb == nnb {
                        continue; // side-step fruitless negation bounce
                    }
                }
                chosen = Some((Some(npt), da, db));
                break;
            }
            let (next_pt, da, db) = chosen.unwrap_or_else(|| {
                let (spt, da0, db0) = steps[base_idx];
                (
                    point_add(&mut field, curve, Some(canon_pt), Some(spt)),
                    da0,
                    db0,
                )
            });
            cur = next_pt;
            ca = (na + da) % order;
            cb = (nb + db) % order;
        }
    }
    Err("matched negation Pollard rho exhausted 64 restarts".into())
}

fn summarize_dlp_arm(outcomes: &[CoordinateDlpOutcome]) -> Value {
    let n = outcomes.len().max(1) as f64;
    let mut s_vals: Vec<f64> = outcomes.iter().map(|o| o.s_group_over_sqrt_r).collect();
    s_vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut f_vals: Vec<u64> = outcomes.iter().map(|o| o.charged_field_ops).collect();
    f_vals.sort_unstable();
    json!({
        "arm": outcomes.first().map(|o| o.arm.clone()).unwrap_or_default(),
        "targets_evaluated": outcomes.len(),
        "exact_recoveries": outcomes.iter().filter(|o| o.verified_on_curve).count(),
        "mean_s_group_over_sqrt_r": outcomes.iter().map(|o| o.s_group_over_sqrt_r).sum::<f64>() / n,
        "min_s_group_over_sqrt_r": s_vals.first().copied().unwrap_or(0.0),
        "median_s_group_over_sqrt_r": s_vals.get(s_vals.len() / 2).copied().unwrap_or(0.0),
        "max_s_group_over_sqrt_r": s_vals.last().copied().unwrap_or(0.0),
        "mean_charged_field_ops": outcomes.iter().map(|o| o.charged_field_ops as f64).sum::<f64>() / n,
        "min_charged_field_ops": f_vals.first().copied().unwrap_or(0),
        "median_charged_field_ops": f_vals.get(f_vals.len() / 2).copied().unwrap_or(0),
        "max_charged_field_ops": f_vals.last().copied().unwrap_or(0),
        "mean_trials": outcomes.iter().map(|o| o.trials_taken as f64).sum::<f64>() / n,
    })
}

pub fn run_track_c_dlp_panel(control_seed: u64, probe_seed: u64) -> Result<Value, String> {
    // 1. Exhaustive sweep over ALL r-1 nonzero scalars on `fresh-p131-d3`
    let ctrl_curve = fresh_select_curve(131, control_seed)?;
    let r_ctrl = ctrl_curve.record.group_order.ok_or("missing order")?;
    let g_ctrl = ctrl_curve.record.generator.ok_or("missing generator")?;

    let mut qq_ctrl = Vec::new();
    let mut qqp_ctrl = Vec::new();
    let mut deg_ctrl = Vec::new();
    let mut dense_ctrl = Vec::new();
    let mut rho_ctrl = Vec::new();

    let mut eval_field = CounterField::new(131);
    for secret_d in 1..r_ctrl {
        // Evaluator constructs target Q = [secret_d]G and passes ONLY coordinates Q to solvers!
        let target_q = scalar_multiply(&mut eval_field, &ctrl_curve.record, g_ctrl, secret_d)
            .ok_or("unexpected identity for nonzero scalar")?;
        let o_qq = solve_dlp_coordinate_only(
            &ctrl_curve.record,
            g_ctrl,
            r_ctrl,
            target_q,
            3,
            control_seed,
            DlpSolverArm::QqHornerGcd,
        )?;
        let o_qqp = solve_dlp_coordinate_only(
            &ctrl_curve.record,
            g_ctrl,
            r_ctrl,
            target_q,
            3,
            control_seed,
            DlpSolverArm::QqHornerPseudoGcd,
        )?;
        let o_deg = solve_dlp_coordinate_only(
            &ctrl_curve.record,
            g_ctrl,
            r_ctrl,
            target_q,
            3,
            control_seed,
            DlpSolverArm::DegreePreservingF4,
        )?;
        let o_dense = solve_dlp_coordinate_only(
            &ctrl_curve.record,
            g_ctrl,
            r_ctrl,
            target_q,
            3,
            control_seed,
            DlpSolverArm::SameBaseDenseF4,
        )?;
        let o_rho = solve_rho_negation_coordinate_only(
            &ctrl_curve.record,
            g_ctrl,
            r_ctrl,
            target_q,
            control_seed,
        )?;
        if o_qq.recovered_scalar != secret_d
            || o_qqp.recovered_scalar != secret_d
            || o_deg.recovered_scalar != secret_d
            || o_dense.recovered_scalar != secret_d
            || o_rho.recovered_scalar != secret_d
        {
            return Err(format!(
                "exhaustive control scalar mismatch at d={secret_d}"
            ));
        }
        qq_ctrl.push(o_qq);
        qqp_ctrl.push(o_qqp);
        deg_ctrl.push(o_deg);
        dense_ctrl.push(o_dense);
        rho_ctrl.push(o_rho);
    }

    // Repeatability check on first target
    let first_q = g_ctrl;
    let rep1 = solve_dlp_coordinate_only(
        &ctrl_curve.record,
        g_ctrl,
        r_ctrl,
        first_q,
        3,
        control_seed,
        DlpSolverArm::QqHornerGcd,
    )?;
    let rep2 = solve_dlp_coordinate_only(
        &ctrl_curve.record,
        g_ctrl,
        r_ctrl,
        first_q,
        3,
        control_seed,
        DlpSolverArm::QqHornerGcd,
    )?;
    let replay_exact = rep1.charged_field_ops == rep2.charged_field_ops
        && rep1.recovered_scalar == rep2.recovered_scalar;

    // 2. Scaling probe on `probe-p1009-d5` (16 deterministic targets)
    let probe_curve = fresh_select_curve(1009, probe_seed)?;
    let r_probe = probe_curve
        .record
        .group_order
        .ok_or("missing probe order")?;
    let g_probe = probe_curve.record.generator.ok_or("missing probe gen")?;
    let mut p_eval = CounterField::new(1009);
    let mut qq_probe = Vec::new();
    let mut qqp_probe = Vec::new();
    let mut deg_probe = Vec::new();
    let mut dense_probe = Vec::new();
    let mut rho_probe = Vec::new();

    for i in 0..16u64 {
        let hsh = hash_words("prime-qq-prym/v1/probe-scalar", &[probe_seed, 1009, i]);
        let secret_d = 1 + word_be(&hsh[..8]) % (r_probe - 1);
        let target_q = scalar_multiply(&mut p_eval, &probe_curve.record, g_probe, secret_d)
            .ok_or("probe target hit identity")?;
        let o_qq = solve_dlp_coordinate_only(
            &probe_curve.record,
            g_probe,
            r_probe,
            target_q,
            5,
            probe_seed,
            DlpSolverArm::QqHornerGcd,
        )?;
        let o_qqp = solve_dlp_coordinate_only(
            &probe_curve.record,
            g_probe,
            r_probe,
            target_q,
            5,
            probe_seed,
            DlpSolverArm::QqHornerPseudoGcd,
        )?;
        let o_deg = solve_dlp_coordinate_only(
            &probe_curve.record,
            g_probe,
            r_probe,
            target_q,
            5,
            probe_seed,
            DlpSolverArm::DegreePreservingF4,
        )?;
        let o_dense = solve_dlp_coordinate_only(
            &probe_curve.record,
            g_probe,
            r_probe,
            target_q,
            5,
            probe_seed,
            DlpSolverArm::SameBaseDenseF4,
        )?;
        let o_rho = solve_rho_negation_coordinate_only(
            &probe_curve.record,
            g_probe,
            r_probe,
            target_q,
            probe_seed,
        )?;
        if o_qq.recovered_scalar != secret_d
            || o_qqp.recovered_scalar != secret_d
            || o_deg.recovered_scalar != secret_d
            || o_dense.recovered_scalar != secret_d
            || o_rho.recovered_scalar != secret_d
        {
            return Err(format!("probe-p1009-d5 scalar mismatch at idx={i}"));
        }
        qq_probe.push(o_qq);
        qqp_probe.push(o_qqp);
        deg_probe.push(o_deg);
        dense_probe.push(o_dense);
        rho_probe.push(o_rho);
    }

    let s_qq_ctrl = summarize_dlp_arm(&qq_ctrl);
    let s_qqp_ctrl = summarize_dlp_arm(&qqp_ctrl);
    let s_deg_ctrl = summarize_dlp_arm(&deg_ctrl);
    let s_dense_ctrl = summarize_dlp_arm(&dense_ctrl);
    let s_rho_ctrl = summarize_dlp_arm(&rho_ctrl);

    let s_qq_probe = summarize_dlp_arm(&qq_probe);
    let s_qqp_probe = summarize_dlp_arm(&qqp_probe);
    let s_deg_probe = summarize_dlp_arm(&deg_probe);
    let s_dense_probe = summarize_dlp_arm(&dense_probe);
    let s_rho_probe = summarize_dlp_arm(&rho_probe);

    Ok(json!({
        "exhaustive_control_fresh_p131_d3": {
            "curve": ctrl_curve.record,
            "slug": ctrl_curve.slug,
            "nonzero_scalars_tested": r_ctrl - 1,
            "replay_exact": replay_exact,
            "qq_field_ops_speedup_vs_degree_preserving_x":
                s_deg_ctrl["mean_charged_field_ops"].as_f64().unwrap()
                / s_qq_ctrl["mean_charged_field_ops"].as_f64().unwrap(),
            "qq_field_ops_speedup_vs_dense_x":
                s_dense_ctrl["mean_charged_field_ops"].as_f64().unwrap()
                / s_qq_ctrl["mean_charged_field_ops"].as_f64().unwrap(),
            "qq_pseudogcd_field_ops_speedup_vs_degree_preserving_x":
                s_deg_ctrl["mean_charged_field_ops"].as_f64().unwrap()
                / s_qqp_ctrl["mean_charged_field_ops"].as_f64().unwrap(),
            "qq_pseudogcd_field_ops_speedup_vs_dense_x":
                s_dense_ctrl["mean_charged_field_ops"].as_f64().unwrap()
                / s_qqp_ctrl["mean_charged_field_ops"].as_f64().unwrap(),
            "qq_over_matched_rho_group_s":
                s_qq_ctrl["mean_s_group_over_sqrt_r"].as_f64().unwrap()
                / s_rho_ctrl["mean_s_group_over_sqrt_r"].as_f64().unwrap(),
            "qq_over_matched_rho_field_ops":
                s_qq_ctrl["mean_charged_field_ops"].as_f64().unwrap()
                / s_rho_ctrl["mean_charged_field_ops"].as_f64().unwrap(),
            "qq_pseudogcd_over_matched_rho_field_ops":
                s_qqp_ctrl["mean_charged_field_ops"].as_f64().unwrap()
                / s_rho_ctrl["mean_charged_field_ops"].as_f64().unwrap(),
            "arms": [s_qq_ctrl, s_qqp_ctrl, s_deg_ctrl, s_dense_ctrl, s_rho_ctrl],
        },
        "scaling_probe_p1009_d5": {
            "curve": probe_curve.record,
            "slug": probe_curve.slug,
            "targets_tested": 16,
            "qq_field_ops_speedup_vs_degree_preserving_x":
                s_deg_probe["mean_charged_field_ops"].as_f64().unwrap()
                / s_qq_probe["mean_charged_field_ops"].as_f64().unwrap(),
            "qq_field_ops_speedup_vs_dense_x":
                s_dense_probe["mean_charged_field_ops"].as_f64().unwrap()
                / s_qq_probe["mean_charged_field_ops"].as_f64().unwrap(),
            "qq_pseudogcd_field_ops_speedup_vs_degree_preserving_x":
                s_deg_probe["mean_charged_field_ops"].as_f64().unwrap()
                / s_qqp_probe["mean_charged_field_ops"].as_f64().unwrap(),
            "qq_pseudogcd_field_ops_speedup_vs_dense_x":
                s_dense_probe["mean_charged_field_ops"].as_f64().unwrap()
                / s_qqp_probe["mean_charged_field_ops"].as_f64().unwrap(),
            "qq_over_matched_rho_group_s":
                s_qq_probe["mean_s_group_over_sqrt_r"].as_f64().unwrap()
                / s_rho_probe["mean_s_group_over_sqrt_r"].as_f64().unwrap(),
            "qq_over_matched_rho_field_ops":
                s_qq_probe["mean_charged_field_ops"].as_f64().unwrap()
                / s_rho_probe["mean_charged_field_ops"].as_f64().unwrap(),
            "qq_pseudogcd_over_matched_rho_field_ops":
                s_qqp_probe["mean_charged_field_ops"].as_f64().unwrap()
                / s_rho_probe["mean_charged_field_ops"].as_f64().unwrap(),
            "arms": [s_qq_probe, s_qqp_probe, s_deg_probe, s_dense_probe, s_rho_probe],
        }
    }))
}

// ---------------------------------------------------------------------------
// Track D: Higher-Arity (`m = 3`) Cubic-Quotient Horner Solver (`cq-horner-m3`)
// ---------------------------------------------------------------------------

/// Bivariate polynomial in `(F_p[u])[w]`: outer index = `w` exponent, inner = `u` coefficients.
type BPoly = Vec<Vec<u64>>;

fn bpoly_trim(mut a: BPoly) -> BPoly {
    for coeff in &mut a {
        *coeff = trim(std::mem::take(coeff));
    }
    while a.last().is_some_and(|c| c.is_empty()) {
        a.pop();
    }
    a
}

fn bpoly_const(c: u64, p: u64) -> BPoly {
    let c = c % p;
    if c == 0 {
        vec![]
    } else {
        vec![vec![c]]
    }
}

fn bpoly_add(a: &BPoly, b: &BPoly, p: u64) -> BPoly {
    let n = a.len().max(b.len());
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let ai = a.get(i).map_or(&[][..], |v| v.as_slice());
        let bi = b.get(i).map_or(&[][..], |v| v.as_slice());
        out.push(upoly_add(ai, bi, p));
    }
    bpoly_trim(out)
}

fn bpoly_sub(a: &BPoly, b: &BPoly, p: u64) -> BPoly {
    let n = a.len().max(b.len());
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let ai = a.get(i).map_or(&[][..], |v| v.as_slice());
        let bi = b.get(i).map_or(&[][..], |v| v.as_slice());
        out.push(upoly_sub(ai, bi, p));
    }
    bpoly_trim(out)
}

fn bpoly_mul(a: &BPoly, b: &BPoly, p: u64) -> BPoly {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut out: BPoly = vec![vec![]; a.len() + b.len() - 1];
    for (i, ca) in a.iter().enumerate() {
        if ca.is_empty() {
            continue;
        }
        for (j, cb) in b.iter().enumerate() {
            if cb.is_empty() {
                continue;
            }
            let prod = upoly_mul(ca, cb, p);
            out[i + j] = upoly_add(&out[i + j], &prod, p);
        }
    }
    bpoly_trim(out)
}

fn bpoly_scale_upoly(a: &BPoly, s: &[u64], p: u64) -> BPoly {
    if a.is_empty() || s.is_empty() {
        return vec![];
    }
    bpoly_trim(a.iter().map(|c| upoly_mul(c, s, p)).collect())
}

fn bpoly_eval_u(a: &BPoly, u_val: u64, p: u64) -> Vec<u64> {
    trim(a.iter().map(|cu| upoly_eval(cu, u_val, p)).collect())
}

fn bpoly_eval(a: &BPoly, u_val: u64, w_val: u64, p: u64) -> u64 {
    let w_poly = bpoly_eval_u(a, u_val, p);
    upoly_eval(&w_poly, w_val, p)
}

fn upoly_pow(base: &[u64], exp: usize, p: u64) -> Vec<u64> {
    if exp == 0 {
        return vec![1];
    }
    let mut out = base.to_vec();
    for _ in 1..exp {
        out = upoly_mul(&out, base, p);
    }
    out
}

fn upoly_exact_div(
    a: &[u64],
    b: &[u64],
    p: u64,
    book: &mut BookkeepingStats,
) -> Result<Vec<u64>, String> {
    if a.is_empty() {
        return Ok(vec![]);
    }
    let (q, rem) = upoly_divrem(a, b, p, book)?;
    if !rem.is_empty() {
        return Err("nonexact polynomial division in subresultant PRS".into());
    }
    Ok(q)
}

fn bpoly_exact_div_upoly(
    a: &BPoly,
    d_u: &[u64],
    p: u64,
    book: &mut BookkeepingStats,
) -> Result<BPoly, String> {
    if d_u == [1] {
        return Ok(a.clone());
    }
    let mut out = Vec::with_capacity(a.len());
    for cu in a {
        out.push(upoly_exact_div(cu, d_u, p, book)?);
    }
    Ok(bpoly_trim(out))
}

/// Exact `(deg_w(A) - deg_w(B) + 1)`-step pseudo-remainder of `A` modulo `B` in `(F_p[u])[w]`.
fn bpoly_exact_prem_w(
    a: &BPoly,
    b: &BPoly,
    p: u64,
    book: &mut BookkeepingStats,
) -> Result<BPoly, String> {
    if b.len() < 2 {
        return Err("bpoly_exact_prem_w requires deg_w(B) >= 1".into());
    }
    if a.len() < b.len() {
        return Ok(a.clone());
    }
    let deg_a = a.len() - 1;
    let deg_b = b.len() - 1;
    let lead_b = &b[deg_b];
    let mut rem = a.clone();
    for step in (deg_b..=deg_a).rev() {
        book.univariate_gcd_steps += 1;
        let c_step = if step < rem.len() {
            std::mem::take(&mut rem[step])
        } else {
            vec![]
        };
        for item in rem.iter_mut().take(step) {
            if !item.is_empty() {
                *item = upoly_mul(item, lead_b, p);
            }
        }
        if !c_step.is_empty() {
            let shift = step - deg_b;
            for (j, bj) in b.iter().enumerate().take(deg_b) {
                if !bj.is_empty() {
                    let prod = upoly_mul(&c_step, bj, p);
                    rem[shift + j] = upoly_sub(&rem[shift + j], &prod, p);
                }
            }
        }
    }
    Ok(bpoly_trim(rem))
}

/// Collins Subresultant PRS resultant `Res_w(F, G) ∈ F_p[u]` eliminating `w` without F4 matrices.
fn bpoly_resultant_w(
    f_in: &BPoly,
    g_in: &BPoly,
    p: u64,
    book: &mut BookkeepingStats,
) -> Result<Vec<u64>, String> {
    let f = bpoly_trim(f_in.clone());
    let g = bpoly_trim(g_in.clone());
    if f.is_empty() || g.is_empty() {
        return Ok(vec![]);
    }
    if f.len() == 1 && g.len() == 1 {
        return Ok(vec![1]);
    }
    if f.len() == 1 {
        return Ok(upoly_pow(&f[0], g.len() - 1, p));
    }
    if g.len() == 1 {
        return Ok(upoly_pow(&g[0], f.len() - 1, p));
    }
    let (mut a, mut b) = if f.len() >= g.len() { (f, g) } else { (g, f) };
    let mut g_s = vec![1u64];
    let mut h_s = vec![1u64];
    while b.len() > 1 {
        let delta = (a.len() - 1) - (b.len() - 1);
        let r_rem = bpoly_exact_prem_w(&a, &b, p, book)?;
        if r_rem.is_empty() {
            return Ok(vec![]);
        }
        let h_pow = upoly_pow(&h_s, delta, p);
        let denom = upoly_mul(&g_s, &h_pow, p);
        let b_next = bpoly_exact_div_upoly(&r_rem, &denom, p, book)?;
        let g_next = b.last().unwrap().clone();
        let h_next = if delta == 0 {
            h_s
        } else if delta == 1 {
            g_next.clone()
        } else {
            let g_pow = upoly_pow(&g_next, delta, p);
            let h_prev = upoly_pow(&h_s, delta - 1, p);
            upoly_exact_div(&g_pow, &h_prev, p, book)?
        };
        a = b;
        b = b_next;
        g_s = g_next;
        h_s = h_next;
    }
    let b0 = &b[0];
    let n_a = a.len() - 1;
    if n_a == 1 {
        Ok(b0.clone())
    } else {
        let num = upoly_pow(b0, n_a, p);
        let den = upoly_pow(&h_s, n_a - 1, p);
        upoly_exact_div(&num, &den, p, book)
    }
}

fn cubic_quotient_coeffs(curve_a: u64, p: u64, target: Point) -> (BPoly, BPoly, BPoly) {
    let (r, s) = (target[0] % p, target[1] % p);
    let neg_r = if r == 0 { 0 } else { addmod(0, p - r, p) };
    let two_r = addmod(r, r, p);
    let neg_2r = if two_r == 0 {
        0
    } else {
        addmod(0, p - two_r, p)
    };
    let two_s = addmod(s, s, p);
    let neg_2s = if two_s == 0 {
        0
    } else {
        addmod(0, p - two_s, p)
    };
    let r2_plus_a = addmod(mulmod(r, r, p), curve_a % p, p);
    let neg_r2_a = if r2_plus_a == 0 {
        0
    } else {
        addmod(0, p - r2_plus_a, p)
    };

    // c2(u, w) = (2)*w + (-r - u^2)
    let c2 = bpoly_trim(vec![vec![neg_r, 0, p - 1], vec![2 % p]]);
    // c1(u, w) = w^2 + (-2*r)*w + (-2*s*u - r*u^2)
    let c1 = bpoly_trim(vec![vec![0, neg_2s, neg_r], vec![neg_2r], vec![1]]);
    // c0(u, w) = (-r)*w^2 + (-2*s*u)*w + (-(r^2 + A)*u^2)
    let c0 = bpoly_trim(vec![vec![0, 0, neg_r2_a], vec![0, neg_2s], vec![neg_r]]);
    (c2, c1, c0)
}

/// Shared cubic-quotient Horner division of `h(T)` modulo `T^3 + c2*T^2 + c1*T + c0` in `(F_p[u])[w][T]`.
pub fn cubic_quotient_horner(
    h_low_to_high: &[u64],
    c2: &BPoly,
    c1: &BPoly,
    c0: &BPoly,
    p: u64,
    book: &mut BookkeepingStats,
) -> (BPoly, BPoly, BPoly) {
    let h = trim(h_low_to_high.to_vec());
    if h.len() == 3 {
        return (
            bpoly_const(h[2], p),
            bpoly_const(h[1], p),
            bpoly_const(h[0], p),
        );
    }
    if h.len() < 3 {
        let h1 = h.get(1).copied().unwrap_or(0);
        let h0 = h.first().copied().unwrap_or(0);
        return (vec![], bpoly_const(h1, p), bpoly_const(h0, p));
    }
    let d = h.len() - 1;
    let mut a2 = bpoly_const(h[d], p);
    let mut a1 = bpoly_const(h[d - 1], p);
    let mut a0 = bpoly_const(h[d - 2], p);
    for k in (0..=d - 3).rev() {
        book.horner_steps += 1;
        let a2_c2 = bpoly_mul(&a2, c2, p);
        let a2_c1 = bpoly_mul(&a2, c1, p);
        let a2_c0 = bpoly_mul(&a2, c0, p);
        let next_a2 = bpoly_sub(&a1, &a2_c2, p);
        let next_a1 = bpoly_sub(&a0, &a2_c1, p);
        let hk = bpoly_const(h[k], p);
        let next_a0 = bpoly_sub(&hk, &a2_c0, p);
        a2 = next_a2;
        a1 = next_a1;
        a0 = next_a0;
    }
    (a2, a1, a0)
}

fn three_distinct_cubic_roots_fast(
    q_monic: &[u64],
    p: u64,
    book: &mut BookkeepingStats,
) -> Result<Option<[u64; 3]>, String> {
    let x = vec![0, 1];
    let xp = upoly_powmod(&x, p, q_monic, p, book)?;
    let xpmx = upoly_sub(&xp, &x, p);
    if !xpmx.is_empty() {
        return Ok(None);
    }
    let mut roots = Vec::with_capacity(3);
    split_linear_factors(q_monic, p, &mut roots, book)?;
    roots.sort_unstable();
    roots.dedup();
    if roots.len() != 3 {
        return Err("split monic cubic failed to yield 3 distinct roots".into());
    }
    Ok(Some([roots[0], roots[1], roots[2]]))
}

/// Higher-arity (`m = 3`) same-sign split-graph solver (`cq-horner-m3`).
/// Returns `[plus_branch_triples, minus_branch_triples]` where each entry is `[x1, x2, x3]` (`x1 < x2 < x3`).
pub fn solve_m3_same_sign_cq_horner(
    curve_a: u64,
    p: u64,
    target: Point,
    h_low_to_high: &[u64],
    book: &mut BookkeepingStats,
) -> Result<[BTreeSet<[u64; 3]>; 2], String> {
    let (r, s) = (target[0] % p, target[1] % p);
    let neg_r = if r == 0 { 0 } else { addmod(0, p - r, p) };
    let (c2, c1, c0) = cubic_quotient_coeffs(curve_a, p, target);
    let (r2, r1, r0) = cubic_quotient_horner(h_low_to_high, &c2, &c1, &c0, p, book);

    let one_bp = bpoly_const(1, p);
    let w_minus_r = bpoly_trim(vec![vec![neg_r], vec![1]]);
    let rw_plus_su = bpoly_trim(vec![vec![0, s], vec![r]]);

    let mut out: [BTreeSet<[u64; 3]>; 2] = Default::default();
    for (b_idx, eps_pos) in [(0usize, true), (1usize, false)] {
        let eps_u = if eps_pos { vec![0, 1] } else { vec![0, p - 1] };
        let eu_r2 = bpoly_scale_upoly(&r2, &eps_u, p);
        let eu_r1 = bpoly_scale_upoly(&r1, &eps_u, p);
        let eu_r0 = bpoly_scale_upoly(&r0, &eps_u, p);

        let e2 = bpoly_sub(&eu_r2, &one_bp, p);
        let e1 = bpoly_sub(&eu_r1, &w_minus_r, p);
        let e0 = bpoly_add(&eu_r0, &rw_plus_su, p);

        let u12 = bpoly_resultant_w(&e1, &e2, p, book)?;
        let u02 = bpoly_resultant_w(&e0, &e2, p, book)?;
        let g_u = upoly_pseudogcd(u12, u02, p, book)?;
        if g_u.len() <= 1 {
            continue;
        }
        for u0 in rational_roots_fast(&g_u, p, book)? {
            if u0 == 0 {
                continue;
            }
            let e2_w = bpoly_eval_u(&e2, u0, p);
            let e1_w = bpoly_eval_u(&e1, u0, p);
            let e0_w = bpoly_eval_u(&e0, u0, p);
            let gw12 = upoly_pseudogcd(e2_w, e1_w, p, book)?;
            let gw = if gw12.len() <= 1 {
                gw12
            } else {
                upoly_pseudogcd(gw12, e0_w, p, book)?
            };
            if gw.len() <= 1 {
                continue;
            }
            for w0 in rational_roots_fast(&gw, p, book)? {
                let q_monic = vec![
                    bpoly_eval(&c0, u0, w0, p),
                    bpoly_eval(&c1, u0, w0, p),
                    bpoly_eval(&c2, u0, w0, p),
                    1,
                ];
                if let Some(triple) = three_distinct_cubic_roots_fast(&q_monic, p, book)? {
                    out[b_idx].insert(triple);
                }
            }
        }
    }
    Ok(out)
}

fn bpoly_to_f4_poly(bp: &BPoly, p: u64) -> Poly {
    let mut raw = Vec::new();
    for (w_exp, u_coeffs) in bp.iter().enumerate() {
        for (u_exp, &c) in u_coeffs.iter().enumerate() {
            if c != 0 {
                raw.push((vec![u_exp as u32, w_exp as u32], c));
            }
        }
    }
    normalise(&raw, p, Ordering::Grevlex)
}

type M3F4Outcome = ([BTreeSet<[u64; 3]>; 2], Ops, BookkeepingStats);

/// Paired 2-variable F4 + FGLM comparator on the exact same cubic-quotient ideal `(E_2, E_1, E_0)`.
fn solve_m3_same_sign_2var_f4(
    curve_a: u64,
    p: u64,
    target: Point,
    h_low_to_high: &[u64],
) -> Result<M3F4Outcome, String> {
    let mut book = BookkeepingStats::default();
    let ((c2, c1, c0, r2, r1, r0), horner_fops) = with_field_op_counting(|| {
        let (c2, c1, c0) = cubic_quotient_coeffs(curve_a, p, target);
        let (r2, r1, r0) = cubic_quotient_horner(h_low_to_high, &c2, &c1, &c0, p, &mut book);
        (c2, c1, c0, r2, r1, r0)
    });
    let mut total_ops = Ops::from_f4(horner_fops);

    let (r, s) = (target[0] % p, target[1] % p);
    let neg_r = if r == 0 { 0 } else { (p - r) % p };
    let one_bp = bpoly_const(1, p);
    let w_minus_r = bpoly_trim(vec![vec![neg_r], vec![1]]);
    let rw_plus_su = bpoly_trim(vec![vec![0, s], vec![r]]);

    let mut out: [BTreeSet<[u64; 3]>; 2] = Default::default();
    for (b_idx, eps_pos) in [(0usize, true), (1usize, false)] {
        let (polys, bops) = with_field_op_counting(|| {
            let eps_u = if eps_pos { vec![0, 1] } else { vec![0, p - 1] };
            let eu_r2 = bpoly_scale_upoly(&r2, &eps_u, p);
            let eu_r1 = bpoly_scale_upoly(&r1, &eps_u, p);
            let eu_r0 = bpoly_scale_upoly(&r0, &eps_u, p);
            let e2 = bpoly_sub(&eu_r2, &one_bp, p);
            let e1 = bpoly_sub(&eu_r1, &w_minus_r, p);
            let e0 = bpoly_add(&eu_r0, &rw_plus_su, p);
            vec![
                bpoly_to_f4_poly(&e2, p),
                bpoly_to_f4_poly(&e1, p),
                bpoly_to_f4_poly(&e0, p),
            ]
        });
        total_ops.add_assign(&Ops::from_f4(bops));
        let (ext, stats, f4_ops) = extract_with_verification(&polys, &polys, 2, p);
        total_ops.add_assign(&f4_ops);
        book.add_assign(&stats.to_bookkeeping());
        match ext {
            Extraction::Inconsistent => {}
            Extraction::Undetermined(e) => return Err(format!("2-var m=3 F4 undetermined: {e}")),
            Extraction::Complete(roots) => {
                let (triples_res, rops) =
                    with_field_op_counting(|| -> Result<Vec<[u64; 3]>, String> {
                        let mut found = Vec::new();
                        for rt in &roots {
                            let (u0, w0) = (rt[0], rt[1]);
                            if u0 == 0 {
                                continue;
                            }
                            let q_monic = vec![
                                bpoly_eval(&c0, u0, w0, p),
                                bpoly_eval(&c1, u0, w0, p),
                                bpoly_eval(&c2, u0, w0, p),
                                1,
                            ];
                            if let Some(tr) =
                                three_distinct_cubic_roots_fast(&q_monic, p, &mut book)?
                            {
                                found.push(tr);
                            }
                        }
                        Ok(found)
                    });
                total_ops.add_assign(&Ops::from_f4(rops));
                for tr in triples_res? {
                    out[b_idx].insert(tr);
                }
            }
        }
    }
    Ok((out, total_ops, book))
}

pub fn run_track_d_m3_cubic_horner_panel(
    cell_seeds_by_name: &BTreeMap<String, (u64, usize, u64)>,
) -> Result<Value, String> {
    let mut cell_reports = Vec::new();
    for cname in ["fresh-p131-d3", "fresh-p149-d3", "fresh-p137-d4"] {
        let &(p, d, cseed) = cell_seeds_by_name
            .get(cname)
            .ok_or_else(|| format!("missing seed for {cname}"))?;
        let curve = fresh_select_curve(p, cseed)?;
        let order = curve.record.group_order.ok_or("missing order")?;
        let graph = fresh_build_split_graph(&curve, d, cseed, 4096)?;

        // Ground-truth map via explicit elliptic-curve group law over all 2 * C(2d, 3) same-sign triples
        let mut gt_field = CounterField::new(p);
        let plus_pts: Vec<Point> = graph
            .xs
            .iter()
            .map(|&x| [x, gt_field.eval(&graph.h, x)])
            .collect();
        let minus_pts: Vec<Point> = plus_pts
            .iter()
            .map(|&[x, y]| [x, if y == 0 { 0 } else { p - y }])
            .collect();
        let mut ground_truth: BTreeMap<Point, [BTreeSet<[u64; 3]>; 2]> = BTreeMap::new();
        let n_b = graph.xs.len();
        for (b_idx, branch_pts) in [&plus_pts, &minus_pts].into_iter().enumerate() {
            for i in 0..n_b {
                for j in (i + 1)..n_b {
                    for k in (j + 1)..n_b {
                        let s12 = point_add(
                            &mut gt_field,
                            &curve.record,
                            Some(branch_pts[i]),
                            Some(branch_pts[j]),
                        );
                        if let Some(sum3) =
                            point_add(&mut gt_field, &curve.record, s12, Some(branch_pts[k]))
                        {
                            let entry = ground_truth.entry(sum3).or_default();
                            entry[b_idx].insert([graph.xs[i], graph.xs[j], graph.xs[k]]);
                        }
                    }
                }
            }
        }

        let mut cq_ops = Ops::default();
        let mut cq_book = BookkeepingStats::default();
        let mut f4_2var_ops = Ops::default();
        let mut f4_2var_book = BookkeepingStats::default();
        let mut m2_pseudo_ops = Ops::default();
        let mut m3_unique_relations = 0usize;
        let mut m2_unique_relations = 0usize;
        let mut m3_rows_mod_r: Vec<Vec<u64>> = Vec::new();
        let mut m2_rows_mod_r: Vec<Vec<u64>> = Vec::new();

        for &target in &curve.points {
            let mut book_t = BookkeepingStats::default();
            let (cq_res, fops) = with_field_op_counting(|| {
                solve_m3_same_sign_cq_horner(curve.record.a, p, target, &graph.h, &mut book_t)
            });
            cq_ops.add_assign(&Ops::from_f4(fops));
            cq_book.add_assign(&book_t);
            let cq_triples = cq_res?;

            let (f4_triples, fops_2v, book_2v) =
                solve_m3_same_sign_2var_f4(curve.record.a, p, target, &graph.h)?;
            f4_2var_ops.add_assign(&fops_2v);
            f4_2var_book.add_assign(&book_2v);

            let expected = ground_truth.get(&target).cloned().unwrap_or_default();
            if cq_triples != expected || f4_triples != expected {
                return Err(format!(
                    "Track D m=3 triple bijection failure on {cname} target {target:?}: cq={cq_triples:?} f4={f4_triples:?} gt={expected:?}"
                ));
            }

            // Count witness verification & build mod-r incidence rows for m=3
            let mut wf = CounterField::new(p);
            for (b_idx, tr_set) in cq_triples.iter().enumerate() {
                let sgn: i8 = if b_idx == 0 { 1 } else { -1 };
                for &[x1, x2, x3] in tr_set {
                    let cols = [
                        graph
                            .xs
                            .iter()
                            .position(|&bx| bx == x1)
                            .ok_or("x1 outside base")?,
                        graph
                            .xs
                            .iter()
                            .position(|&bx| bx == x2)
                            .ok_or("x2 outside base")?,
                        graph
                            .xs
                            .iter()
                            .position(|&bx| bx == x3)
                            .ok_or("x3 outside base")?,
                    ];
                    let pts: Vec<Point> = cols
                        .iter()
                        .map(|&c| if sgn > 0 { plus_pts[c] } else { minus_pts[c] })
                        .collect();
                    let s12 = point_add(&mut wf, &curve.record, Some(pts[0]), Some(pts[1]));
                    if point_add(&mut wf, &curve.record, s12, Some(pts[2])) != Some(target) {
                        return Err("m=3 witness failed group law replay".into());
                    }
                    m3_unique_relations += 1;
                    let mut row = vec![0u64; 2 * d];
                    for &c in &cols {
                        row[c] = if sgn > 0 {
                            (row[c] + 1) % order
                        } else {
                            (row[c] + order - 1) % order
                        };
                    }
                    m3_rows_mod_r.push(row);
                }
            }
            cq_ops.add_assign(&wf.ops);
            f4_2var_ops.add_assign(&wf.ops);

            // Paired m=2 `qq-horner-pseudogcd` relation yield on the same target & base
            let mut book_m2 = BookkeepingStats::default();
            let (m2_res, m2_fops) = with_field_op_counting(|| {
                solve_four_branches_qq_pseudo_inner(
                    curve.record.a,
                    p,
                    target,
                    &graph.h,
                    None,
                    true,
                    &mut book_m2,
                )
            });
            m2_pseudo_ops.add_assign(&Ops::from_f4(m2_fops));
            let m2_roots = m2_res?;
            let mut wf2 = CounterField::new(p);
            let mut seen_m2: BTreeSet<[(usize, i8); 2]> = BTreeSet::new();
            for (b_idx, rset) in m2_roots.iter().enumerate() {
                for rt in rset {
                    let rel = relation_from_secant_root(
                        &mut wf2,
                        &curve.record,
                        target,
                        &graph.xs,
                        &graph.points,
                        &graph.h,
                        rt,
                        Some(SIGN_BRANCHES[b_idx]),
                    )?;
                    let mut tms = rel.terms;
                    tms.sort_unstable();
                    if seen_m2.insert(tms) {
                        m2_unique_relations += 1;
                        let mut row = vec![0u64; 2 * d];
                        for (c, s) in tms {
                            row[c] = if s > 0 {
                                (row[c] + 1) % order
                            } else {
                                (row[c] + order - 1) % order
                            };
                        }
                        m2_rows_mod_r.push(row);
                    }
                }
            }
            m2_pseudo_ops.add_assign(&wf2.ops);
        }

        let (m2_rank, _) = mod_r_matrix_rank(&m2_rows_mod_r, 2 * d, order);
        let (m3_rank, _) = mod_r_matrix_rank(&m3_rows_mod_r, 2 * d, order);
        let mut combined_rows = m2_rows_mod_r;
        combined_rows.extend(m3_rows_mod_r);
        let (combined_rank, _) = mod_r_matrix_rank(&combined_rows, 2 * d, order);

        let cq_charged = cq_ops.charged_field_ops();
        let f4_charged = f4_2var_ops.charged_field_ops();
        let band_cq_wins = [0.0f64, 0.1, 1.0].into_iter().all(|w| {
            (cq_charged as f64 + w * cq_book.total_native_steps() as f64)
                < (f4_charged as f64 + w * f4_2var_book.total_native_steps() as f64)
        });

        cell_reports.push(json!({
            "cell": cname,
            "p": p,
            "d": d,
            "group_order": order,
            "targets_evaluated": curve.points.len(),
            "exact_ground_truth_triple_bijection": true,
            "exact_parity_vs_2var_f4": true,
            "m2_all_branches_unique_relations": m2_unique_relations,
            "m3_same_sign_unique_relations": m3_unique_relations,
            "combined_m2_plus_m3_unique_relations": m2_unique_relations + m3_unique_relations,
            "m3_plus_m2_yield_gain_over_m2_only_x":
                (m2_unique_relations + m3_unique_relations) as f64 / m2_unique_relations.max(1) as f64,
            "m2_mod_r_rank": m2_rank,
            "m3_mod_r_rank": m3_rank,
            "combined_mod_r_rank": combined_rank,
            "columns": 2 * d,
            "cq_horner_m3_charged_field_ops": cq_charged,
            "f4_2var_parabola_quotient_charged_field_ops": f4_charged,
            "cq_horner_m3_speedup_vs_2var_f4_x": f4_charged as f64 / cq_charged as f64,
            "cq_horner_m3_ops_per_unique_relation": if m3_unique_relations > 0 {
                Some(cq_charged as f64 / m3_unique_relations as f64)
            } else { None },
            "m2_pseudogcd_charged_field_ops": m2_pseudo_ops.charged_field_ops(),
            "band_w0_to_1_cq_horner_strictly_wins": band_cq_wins,
        }));
    }
    Ok(json!({
        "cells": cell_reports,
    }))
}

// ---------------------------------------------------------------------------
// Top-level CLI runner
// ---------------------------------------------------------------------------

pub fn run_cli(args: &QqPrymCliArgs) -> Result<Value, String> {
    match &args.action {
        QqPrymAction::SolveTarget(a) => {
            let curve = CurveRecord {
                p: a.p,
                a: a.a,
                b: a.b,
                group_order: Some(a.order),
                generator: Some([a.gx, a.gy]),
            };
            let out = match a.arm.as_str() {
                "qq-horner-gcd" => solve_dlp_coordinate_only(
                    &curve,
                    [a.gx, a.gy],
                    a.order,
                    [a.qx, a.qy],
                    a.degree,
                    a.seed,
                    DlpSolverArm::QqHornerGcd,
                )?,
                "qq-horner-pseudogcd" => solve_dlp_coordinate_only(
                    &curve,
                    [a.gx, a.gy],
                    a.order,
                    [a.qx, a.qy],
                    a.degree,
                    a.seed,
                    DlpSolverArm::QqHornerPseudoGcd,
                )?,
                "degree-preserving-f4" => solve_dlp_coordinate_only(
                    &curve,
                    [a.gx, a.gy],
                    a.order,
                    [a.qx, a.qy],
                    a.degree,
                    a.seed,
                    DlpSolverArm::DegreePreservingF4,
                )?,
                "same-base-dense-f4" => solve_dlp_coordinate_only(
                    &curve,
                    [a.gx, a.gy],
                    a.order,
                    [a.qx, a.qy],
                    a.degree,
                    a.seed,
                    DlpSolverArm::SameBaseDenseF4,
                )?,
                "pollard-rho" => solve_rho_negation_coordinate_only(
                    &curve,
                    [a.gx, a.gy],
                    a.order,
                    [a.qx, a.qy],
                    a.seed,
                )?,
                other => return Err(format!("unknown solver arm {other}")),
            };
            Ok(json!({
                "schema_version": 1,
                "operation": "qq-prym-solve-target",
                "status": "complete",
                "result": out,
            }))
        }
        QqPrymAction::Suite(a) => {
            let protocol_bytes = fs::read(&a.protocol).map_err(|e| e.to_string())?;
            let seeds_bytes = fs::read(&a.seeds).map_err(|e| e.to_string())?;
            let protocol: Value =
                serde_json::from_slice(&protocol_bytes).map_err(|e| e.to_string())?;
            let seeds: Value = serde_json::from_slice(&seeds_bytes).map_err(|e| e.to_string())?;

            let max_attempts = protocol["tracks"]["track_a_split_graph_qq_solver"]
                ["fresh_max_graph_attempts"]
                .as_u64()
                .unwrap_or(4096);

            let historical = if let Some(run_root) = &a.historical_run_root {
                let inputs_path = a.historical_inputs.clone().unwrap_or_else(|| {
                    PathBuf::from(
                        "research/prime_field_relation_next_20261211/split_graph/inputs.json",
                    )
                });
                let (hsum, hfull) = run_historical_panel(run_root, &inputs_path)?;
                Some((hsum, hfull))
            } else {
                None
            };

            let mut fresh_summaries = Vec::new();
            let mut fresh_full = Vec::new();
            let mut cell_seeds_by_name = BTreeMap::new();
            for c in seeds["cells"].as_array().into_iter().flatten() {
                let cname = c["cell"].as_str().ok_or("cell lacks name")?;
                let p = c["p"].as_u64().ok_or("cell lacks p")?;
                let d = c["d"].as_u64().ok_or("cell lacks d")? as usize;
                let seed_hex = c["cell_seed_hex"].as_str().ok_or("cell lacks seed_hex")?;
                let cseed = u64::from_str_radix(seed_hex.trim_start_matches("0x"), 16)
                    .map_err(|e| e.to_string())?;
                cell_seeds_by_name.insert(cname.to_string(), (p, d, cseed));
                if cname.starts_with("fresh-") {
                    let (curve_rec, setup_map, groups, meta) =
                        build_fresh_cell_groups(cname, p, d, cseed, max_attempts)?;
                    let (mut compact, full) =
                        evaluate_target_groups(cname, d, &curve_rec, &setup_map, &groups)?;
                    compact["instance_meta"] = meta;
                    fresh_summaries.push(compact);
                    fresh_full.push(full);
                }
            }

            let mut prym_results = Vec::new();
            for cname in ["fresh-p131-d3", "fresh-p137-d4", "fresh-p157-d5"] {
                let &(p, d, cseed) = cell_seeds_by_name
                    .get(cname)
                    .ok_or_else(|| format!("missing seed for {cname}"))?;
                prym_results.push(run_prym_controls_for_cell(cname, p, d, cseed)?);
            }

            let &(_, _, ctrl_seed) = cell_seeds_by_name
                .get("fresh-p131-d3")
                .ok_or("missing fresh-p131-d3 seed")?;
            let &(_, _, probe_seed) = cell_seeds_by_name
                .get("probe-p1009-d5")
                .ok_or("missing probe-p1009-d5 seed")?;
            let track_c = run_track_c_dlp_panel(ctrl_seed, probe_seed)?;
            let track_d = run_track_d_m3_cubic_horner_panel(&cell_seeds_by_name)?;

            let summary = json!({
                "schema": "isogeny-labs/prime-qq-prym-results/v1",
                "study_id": protocol["study_id"],
                "protocol_sha256": digest(&protocol_bytes),
                "seeds_sha256": digest(&seeds_bytes),
                "track_a_historical": historical.as_ref().map(|(s, _)| s),
                "track_a_fresh_d3_to_d6": fresh_summaries,
                "track_b_prym_gluing_controls": prym_results,
                "track_c_coordinate_only_dlp": track_c,
                "track_d_m3_cubic_horner": track_d,
            });

            if let Some(parent) = a.summary_out.parent() {
                fs::create_dir_all(parent).map_err(|e| e.to_string())?;
            }
            fs::write(
                &a.summary_out,
                serde_json::to_vec_pretty(&summary).map_err(|e| e.to_string())?,
            )
            .map_err(|e| e.to_string())?;

            if let Some(full_path) = &a.full_raw_out {
                let full_doc = json!({
                    "summary": summary,
                    "historical_full": historical.map(|(_, f)| f),
                    "fresh_full": fresh_full,
                });
                if let Some(parent) = full_path.parent() {
                    fs::create_dir_all(parent).map_err(|e| e.to_string())?;
                }
                fs::write(
                    full_path,
                    serde_json::to_vec_pretty(&full_doc).map_err(|e| e.to_string())?,
                )
                .map_err(|e| e.to_string())?;
            }

            Ok(json!({
                "schema_version": 1,
                "operation": "qq-prym-relations-suite",
                "status": "complete",
                "summary_out": a.summary_out,
                "summary_sha256": digest(&fs::read(&a.summary_out).map_err(|e| e.to_string())?),
            }))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn qq_horner_gcd_matches_f4_on_fresh_p131_d3_all_geometries() {
        let seed = 0x627d_95d5_a324_5177u64;
        let (curve, setup_map, groups, _) =
            build_fresh_cell_groups("fresh-p131-d3", 131, 3, seed, 512).unwrap();
        let (summary, _) =
            evaluate_target_groups("fresh-p131-d3", 3, &curve, &setup_map, &groups).unwrap();
        assert_eq!(summary["replay_zero_drift"], json!(true));
        for comp in summary["comparisons"].as_array().unwrap() {
            assert_eq!(comp["exact_relation_rank_log_parity"], json!(true));
            assert_eq!(comp["band_w0_to_1_qq_strictly_wins"], json!(true));
            let speedup = comp["degree_preserving_speedup_x"].as_f64().unwrap();
            assert!(
                speedup > 4.0,
                "expected >4x total charged op speedup on {}, got {speedup}",
                comp["geometry"]
            );
        }
    }

    #[test]
    fn mutation_omitting_tangent_gcd_misses_doubling_decompositions() {
        let seed = 0x627d_95d5_a324_5177u64;
        let curve = fresh_select_curve(131, seed).unwrap();
        let graph = fresh_build_split_graph(&curve, 3, seed, 512).unwrap();
        let mut fld = CounterField::new(131);
        // Construct an explicit doubling target R = [2]B_0 from the first split-graph base point
        let b0 = [graph.xs[0], fld.eval(&graph.h, graph.xs[0])];
        let r_double = point_add(&mut fld, &curve.record, Some(b0), Some(b0)).unwrap();

        let mut book_ok = BookkeepingStats::default();
        let full_roots = solve_four_branches_qq_inner(
            curve.record.a,
            131,
            r_double,
            &graph.h,
            None,
            true,
            &mut book_ok,
        )
        .unwrap();
        let has_tangent_full = full_roots[0]
            .iter()
            .any(|rt| rt[0] == b0[0] && rt[1] == b0[0]);
        assert!(
            has_tangent_full,
            "complete qq-horner-gcd must recover the tangent doubling witness [x, x, m]"
        );

        let mut book_mut = BookkeepingStats::default();
        let mutated_roots = solve_four_branches_qq_inner(
            curve.record.a,
            131,
            r_double,
            &graph.h,
            None,
            false, // omit tangent GCD!
            &mut book_mut,
        )
        .unwrap();
        let has_tangent_mut = mutated_roots[0]
            .iter()
            .any(|rt| rt[0] == b0[0] && rt[1] == b0[0]);
        assert!(
            !has_tangent_mut,
            "mutated solver without tangent GCD unexpectedly recovered tangent witness"
        );
    }

    #[test]
    fn prym_controls_verify_deck_norm_and_dual_rank_invariance() {
        let seed = 0x627d_95d5_a324_5177u64;
        let rep = run_prym_controls_for_cell("fresh-p131-d3", 131, 3, seed).unwrap();
        let g2 = &rep["bielliptic_g2_prym_pushforward"];
        let lift_rate = g2["target_lift_availability_rate"].as_f64().unwrap();
        assert!(
            (0.30..=0.70).contains(&lift_rate),
            "unexpected QR lift rate {lift_rate}"
        );
        assert_eq!(g2["rank_gain_over_direct_e_log_space"], json!(0));
        let dual_delta = rep["frey_kani_dual_projection_control"]
            ["dual_projection_rank_per_unknown_delta"]
            .as_f64()
            .unwrap();
        assert!(dual_delta.abs() < 1e-12);
        let twist = &rep["complementary_twist_and_multishift_prym_stack"];
        assert_eq!(twist["complementary_twist_pair_lift_rate"], json!(1.0));
        assert_eq!(twist["rank_gain_outside_direct_e_log_space"], json!(0));
        let audit = &rep["parasitic_prym_annihilation_audit"];
        assert!(audit["e_sum_zero_6subsets"].as_u64().unwrap() > 0);
        assert!(
            audit["principal_l3h_6subsets_both_e_and_prym_zero"]
                .as_u64()
                .unwrap()
                < audit["e_sum_zero_6subsets"].as_u64().unwrap()
        );
    }

    #[test]
    fn qq_horner_pseudogcd_beats_monic_qq_with_exact_parity() {
        let seed = 0x627d_95d5_a324_5177u64;
        let (curve, setup_map, groups, _) =
            build_fresh_cell_groups("fresh-p131-d3", 131, 3, seed, 512).unwrap();
        let (summary, _) =
            evaluate_target_groups("fresh-p131-d3", 3, &curve, &setup_map, &groups).unwrap();
        for comp in summary["comparisons"].as_array().unwrap() {
            assert_eq!(comp["exact_relation_rank_log_parity"], json!(true));
            assert_eq!(comp["band_w0_to_1_qq_pseudogcd_strictly_wins"], json!(true));
            let ratio = comp["qq_pseudogcd_over_qq_solve_witness"].as_f64().unwrap();
            assert!(
                ratio < 0.90,
                "expected pseudogcd solve+witness ratio < 0.90 vs monic qq on {}, got {ratio}",
                comp["geometry"]
            );
        }
    }

    #[test]
    fn cq_horner_m3_exact_bijection_and_beats_2var_f4() {
        let mut seeds = BTreeMap::new();
        seeds.insert(
            "fresh-p131-d3".to_string(),
            (131u64, 3usize, 0x627d_95d5_a324_5177u64),
        );
        seeds.insert(
            "fresh-p149-d3".to_string(),
            (149u64, 3usize, 0x103c_624d_0c10_e969u64),
        );
        seeds.insert(
            "fresh-p137-d4".to_string(),
            (137u64, 4usize, 0xc0e9_47e5_eb65_e95cu64),
        );
        let rep = run_track_d_m3_cubic_horner_panel(&seeds).unwrap();
        for cell in rep["cells"].as_array().unwrap() {
            assert_eq!(cell["exact_ground_truth_triple_bijection"], json!(true));
            assert_eq!(cell["exact_parity_vs_2var_f4"], json!(true));
            assert_eq!(cell["band_w0_to_1_cq_horner_strictly_wins"], json!(true));
            let speedup = cell["cq_horner_m3_speedup_vs_2var_f4_x"].as_f64().unwrap();
            assert!(
                speedup > 2.0,
                "expected cq-horner-m3 >2x speedup over 2-var F4 on {}, got {speedup}",
                cell["cell"]
            );
        }
    }

    #[test]
    fn coordinate_only_dlp_recovers_secret_scalars_without_oracle_access() {
        let seed = 0x627d_95d5_a324_5177u64;
        let curve = fresh_select_curve(131, seed).unwrap();
        let order = curve.record.group_order.unwrap();
        let gen = curve.record.generator.unwrap();
        let mut fld = CounterField::new(131);
        for d in [1u64, 2, 17, 73, order - 1] {
            let q = scalar_multiply(&mut fld, &curve.record, gen, d).unwrap();
            let out = solve_dlp_coordinate_only(
                &curve.record,
                gen,
                order,
                q,
                3,
                seed,
                DlpSolverArm::QqHornerGcd,
            )
            .unwrap();
            assert_eq!(out.recovered_scalar, d);
            assert!(out.verified_on_curve);
        }
        // Exhaustively verify Teske negation Pollard-rho across ALL 1..order scalars on p=131 AND p=1009
        for d in 1..order {
            let q = scalar_multiply(&mut fld, &curve.record, gen, d).unwrap();
            let rho_out =
                solve_rho_negation_coordinate_only(&curve.record, gen, order, q, seed).unwrap();
            assert_eq!(rho_out.recovered_scalar, d);
            assert!(rho_out.verified_on_curve);
        }
        let p1009_seed = 0x91dc_a350_4f4d_784du64;
        let c1009 = fresh_select_curve(1009, p1009_seed).unwrap();
        let r1009 = c1009.record.group_order.unwrap();
        let g1009 = c1009.record.generator.unwrap();
        let mut f1009 = CounterField::new(1009);
        let mut cur_q = None;
        for d in 1..r1009 {
            cur_q = point_add(&mut f1009, &c1009.record, cur_q, Some(g1009));
            let q = cur_q.unwrap();
            let rho_out =
                solve_rho_negation_coordinate_only(&c1009.record, g1009, r1009, q, p1009_seed)
                    .unwrap();
            assert_eq!(rho_out.recovered_scalar, d);
            assert!(rho_out.verified_on_curve);
        }
    }
}
