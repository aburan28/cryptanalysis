//! Deterministic, small membership/transport diagnostics for PROTOCOL_V2.md.
//!
//! This is deliberately not the F1--F5 panel.  It uses a tiny prime-order
//! multiplicative subgroup so relation composition, exact rank, every cost
//! bucket, and source-group target verification can be checked exhaustively.
//! A6 is a homomorphism transport fixture, not a native isogeny walk.
//!
//! Run `cargo run --example membership_transport_experiment` for JSON, or
//! append `replay` to run the complete diagnostic twice and compare bytes.

#![forbid(unsafe_code)]

use rand::{RngCore, SeedableRng};
use rand_chacha::ChaCha20Rng;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::env;

const P: u64 = 168_631;
const ELL: u64 = 73;
const COFACTOR: u64 = 2 * 1155;
const BASE_EXPONENTS: [u64; 4] = [1, 2, 3, 5];
const LP_EXPONENTS: [u64; 8] = [7, 11, 13, 17, 19, 23, 29, 31];
const TOWER_LEVELS: [u64; 5] = [2, 3, 5, 7, 11];
const BUCKETS: [&str; 9] = [
    "setup",
    "probe.accepted",
    "probe.partial",
    "probe.rejected",
    "match",
    "la",
    "descent",
    "verify",
    "mem.peak",
];
const BLOCKED_SCOPES: [&str; 7] = [
    "full F1-F5 ladders",
    "G0",
    "G1-G5",
    "A3",
    "A4",
    "full native isogeny walks",
    "rho",
];

fn sha256(parts: &[&[u8]]) -> [u8; 32] {
    let mut h = Sha256::new();
    for part in parts {
        h.update(part);
    }
    h.finalize().into()
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

fn master_seed() -> [u8; 32] {
    sha256(&[b"mt-panel-v2|public|instance|small-master"])
}

fn freeze_hash() -> [u8; 32] {
    sha256(&[b"membership-transport-small-diagnostics-v2|A1,A2,A5,A6"])
}

fn public_seed(domain: &str, label: &str) -> [u8; 32] {
    sha256(&[
        b"mt-panel-v2|public|",
        domain.as_bytes(),
        b"|",
        label.as_bytes(),
    ])
}

fn sub_seed(label: &str, holdout: bool) -> [u8; 32] {
    // These are public synthetic replay streams, never evaluator-custody holdouts.
    public_seed(if holdout { "instance" } else { "probe" }, label)
}

fn rng(label: &str) -> ChaCha20Rng {
    ChaCha20Rng::from_seed(sub_seed(label, label.starts_with("holdout/")))
}

fn uniform_nonzero(rng: &mut ChaCha20Rng, modulus: u64) -> u64 {
    assert!(modulus > 1);
    let range = modulus - 1;
    let bits = u64::BITS - range.leading_zeros();
    let mask = if bits == u64::BITS {
        u64::MAX
    } else {
        (1u64 << bits) - 1
    };
    loop {
        let draw = rng.next_u64() & mask;
        if draw < range {
            return 1 + draw;
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Cost {
    mul: u64,
    sqr: u64,
    add: u64,
    inv: u64,
    lmul: u64,
    wop: u64,
    gop: u64,
    bytes: u64,
}

impl Cost {
    fn add(&mut self, other: Cost) {
        self.mul += other.mul;
        self.sqr += other.sqr;
        self.add += other.add;
        self.inv += other.inv;
        self.lmul += other.lmul;
        self.wop += other.wop;
        self.gop += other.gop;
        self.bytes += other.bytes;
    }

    fn mul_equivalents(self) -> u64 {
        self.mul + self.sqr + 20 * self.inv
    }

    // Ten times PROTOCOL_V2 C, kept integral so bucket sums and ratios are exact.
    fn cost_scaled_10(self) -> u64 {
        10 * (self.mul + self.sqr + self.lmul + 20 * self.inv) + self.add + self.wop
    }

    fn json(self) -> Value {
        json!({
            "mul": self.mul,
            "sqr": self.sqr,
            "add": self.add,
            "inv": self.inv,
            "lmul": self.lmul,
            "wop": self.wop,
            "gop": self.gop,
            "bytes": self.bytes,
            "core_seconds": 0,
            "mul_equivalents": self.mul_equivalents(),
            "cost_scaled_10": self.cost_scaled_10(),
        })
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct CostBook {
    buckets: BTreeMap<&'static str, Cost>,
}

impl CostBook {
    fn new() -> Self {
        Self {
            buckets: BUCKETS
                .iter()
                .map(|&name| (name, Cost::default()))
                .collect(),
        }
    }

    fn add(&mut self, bucket: &'static str, cost: Cost) {
        self.buckets
            .get_mut(bucket)
            .expect("registered bucket")
            .add(cost);
    }

    fn total(&self) -> Cost {
        self.buckets
            .values()
            .fold(Cost::default(), |mut total, &cost| {
                total.add(cost);
                total
            })
    }

    fn json(&self) -> Value {
        let buckets: serde_json::Map<String, Value> = self
            .buckets
            .iter()
            .map(|(&name, &cost)| (name.to_owned(), cost.json()))
            .collect();
        json!({"buckets": buckets, "total": self.total().json()})
    }
}

fn mul_mod(a: u64, b: u64, modulus: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(modulus)) as u64
}

fn pow_mod(mut base: u64, mut exponent: u64, modulus: u64) -> u64 {
    let mut out = 1;
    while exponent != 0 {
        if exponent & 1 == 1 {
            out = mul_mod(out, base, modulus);
        }
        exponent >>= 1;
        if exponent != 0 {
            base = mul_mod(base, base, modulus);
        }
    }
    out
}

fn counted_pow(base: u64, exponent: u64, modulus: u64, cost: &mut Cost) -> u64 {
    let mut b = base;
    let mut e = exponent;
    let mut out = 1;
    while e != 0 {
        if e & 1 == 1 {
            out = mul_mod(out, b, modulus);
            cost.mul += 1;
            cost.gop += 1;
        }
        e >>= 1;
        if e != 0 {
            b = mul_mod(b, b, modulus);
            cost.sqr += 1;
            cost.gop += 1;
        }
    }
    out
}

fn add_mod(a: u64, b: u64, modulus: u64) -> u64 {
    ((u128::from(a) + u128::from(b)) % u128::from(modulus)) as u64
}

fn sub_mod(a: u64, b: u64, modulus: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        modulus - (b - a)
    }
}

fn mul_scalar_mod(a: u64, b: u64, modulus: u64) -> u64 {
    mul_mod(a, b, modulus)
}

fn inv_mod(a: u64, modulus: u64) -> u64 {
    let (mut old_r, mut r) = (i128::from(a), i128::from(modulus));
    let (mut old_s, mut s) = (1i128, 0i128);
    while r != 0 {
        let q = old_r / r;
        (old_r, r) = (r, old_r - q * r);
        (old_s, s) = (s, old_s - q * s);
    }
    assert_eq!(old_r, 1);
    old_s.rem_euclid(i128::from(modulus)) as u64
}

#[derive(Clone, Debug)]
struct Group {
    p: u64,
    ell: u64,
    cofactor: u64,
    g: u64,
}

impl Group {
    fn fixture() -> Self {
        assert!(is_prime(P) && is_prime(ELL));
        assert_eq!(P - 1, COFACTOR * ELL);
        let mut g = 0;
        for candidate in 2..P {
            let value = pow_mod(candidate, COFACTOR, P);
            if value != 1 {
                g = value;
                break;
            }
        }
        assert_ne!(g, 0);
        assert_eq!(pow_mod(g, ELL, P), 1);
        Self {
            p: P,
            ell: ELL,
            cofactor: COFACTOR,
            g,
        }
    }

    fn pow(&self, base: u64, exponent: u64, cost: &mut Cost) -> u64 {
        counted_pow(base, exponent, self.p, cost)
    }

    fn g_pow(&self, exponent: u64, cost: &mut Cost) -> u64 {
        self.pow(self.g, exponent, cost)
    }

    fn op(&self, a: u64, b: u64, cost: &mut Cost) -> u64 {
        cost.mul += 1;
        cost.gop += 1;
        mul_mod(a, b, self.p)
    }

    fn element(&self, exponent: u64) -> u64 {
        pow_mod(self.g, exponent, self.p)
    }
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for small in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == small {
            return true;
        }
        if n.is_multiple_of(small) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    // Deterministic for every u64, and hence stronger than this fixture needs.
    for a in [2, 325, 9_375, 28_178, 450_775, 9_780_504, 1_795_265_022] {
        if a % n == 0 {
            continue;
        }
        let mut x = pow_mod(a % n, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

#[derive(Clone, Debug)]
struct Target {
    value: u64,
    planted_log: u64,
    commitment: String,
}

#[derive(Clone, Debug)]
struct Registry {
    group: Group,
    base: Vec<u64>,
    large_primes: Vec<u64>,
    targets: Vec<Target>,
}

impl Registry {
    fn fixture() -> Self {
        let group = Group::fixture();
        let base = BASE_EXPONENTS.iter().map(|&e| group.element(e)).collect();
        let large_primes = LP_EXPONENTS.iter().map(|&e| group.element(e)).collect();
        let salt = sub_seed("target/small/T1", false);
        let mut stream = rng("tune/F1T/small/0");
        let targets = (0..3)
            .map(|_| {
                let x = uniform_nonzero(&mut stream, group.ell);
                let commitment = hex(&sha256(&[&x.to_le_bytes(), &salt]));
                Target {
                    value: group.element(x),
                    planted_log: x,
                    commitment,
                }
            })
            .collect();
        Self {
            group,
            base,
            large_primes,
            targets,
        }
    }

    fn json(&self) -> Value {
        json!({
            "schema": "membership-transport-small-registry/v2",
            "family": "F1T toy fixture; arithmetic diagnostics only",
            "p": self.group.p,
            "ell": self.group.ell,
            "cofactor": self.group.cofactor,
            "g": self.group.g,
            "base": self.base,
            "large_primes": self.large_primes,
            "master_seed": hex(&master_seed()),
            "config_freeze_hash": hex(&freeze_hash()),
            "prng": "rand_chacha::ChaCha20Rng (ChaCha20)",
            "seed_derivation": "SHA256('mt-panel-v2|public|' || domain || '|' || label)",
            "custody": "public synthetic streams only; not panel holdout evidence",
            "tune_seeds": (0..3).map(|i| json!({
                "label": format!("tune/F1T/small/{i}"),
                "seed": hex(&sub_seed(&format!("tune/F1T/small/{i}"), false)),
            })).collect::<Vec<_>>(),
            "holdout_seeds": (0..3).map(|j| json!({
                "label": format!("holdout/F1T/small/{j}"),
                "seed": hex(&sub_seed(&format!("holdout/F1T/small/{j}"), true)),
            })).collect::<Vec<_>>(),
            "targets": self.targets.iter().map(|t| json!({
                "law": "T1 sealed in this local fixture; planted log is evaluator-only",
                "h": t.value,
                "commitment_sha256": t.commitment,
            })).collect::<Vec<_>>(),
        })
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum LpMode {
    Off,
    One,
    Two,
}

impl LpMode {
    fn name(self) -> &'static str {
        match self {
            Self::Off => "LP-off",
            Self::One => "1LP",
            Self::Two => "2LP",
        }
    }
}

type Coeffs = BTreeMap<usize, u64>;

#[derive(Clone, Debug, PartialEq, Eq)]
struct Relation {
    base: Coeffs,
    h: u64,
    rhs: u64,
    lps: Coeffs,
    sources: BTreeSet<u64>,
}

impl Relation {
    fn normalized(mut self, ell: u64) -> Self {
        self.base.retain(|_, c| *c % ell != 0);
        self.lps.retain(|_, c| *c % ell != 0);
        self.h %= ell;
        self.rhs %= ell;
        self
    }

    fn verify(&self, registry: &Registry, target: u64, cost: &mut Cost) -> bool {
        let left = registry.group.g_pow(self.rhs, cost);
        let mut right = 1;
        for (&i, &coefficient) in &self.base {
            let term = registry.group.pow(registry.base[i], coefficient, cost);
            right = registry.group.op(right, term, cost);
        }
        let target_term = registry.group.pow(target, self.h, cost);
        right = registry.group.op(right, target_term, cost);
        for (&i, &coefficient) in &self.lps {
            let term = registry
                .group
                .pow(registry.large_primes[i], coefficient, cost);
            right = registry.group.op(right, term, cost);
        }
        left == right
    }
}

fn insert_coeff(map: &mut Coeffs, index: usize, value: u64, ell: u64) {
    let entry = map.entry(index).or_insert(0);
    *entry = add_mod(*entry, value, ell);
    if *entry == 0 {
        map.remove(&index);
    }
}

fn linear_combination(
    rows: &[Relation],
    target: usize,
    factor: u64,
    ell: u64,
    cost: &mut Cost,
) -> Relation {
    let mut out = rows[target].clone();
    out.base.values_mut().for_each(|c| {
        *c = mul_scalar_mod(*c, factor, ell);
        cost.lmul += 1;
    });
    out.lps.values_mut().for_each(|c| {
        *c = mul_scalar_mod(*c, factor, ell);
        cost.lmul += 1;
    });
    out.h = mul_scalar_mod(out.h, factor, ell);
    out.rhs = mul_scalar_mod(out.rhs, factor, ell);
    cost.lmul += 2;
    out
}

fn subtract_scaled(row: &mut Relation, pivot: &Relation, factor: u64, ell: u64, cost: &mut Cost) {
    let scaled = linear_combination(std::slice::from_ref(pivot), 0, factor, ell, cost);
    let additions = scaled.base.len() + scaled.lps.len() + 2;
    for (i, c) in scaled.base {
        insert_coeff(&mut row.base, i, if c == 0 { 0 } else { ell - c }, ell);
    }
    for (i, c) in scaled.lps {
        insert_coeff(&mut row.lps, i, if c == 0 { 0 } else { ell - c }, ell);
    }
    row.h = sub_mod(row.h, scaled.h, ell);
    row.rhs = sub_mod(row.rhs, scaled.rhs, ell);
    cost.add += additions as u64;
    row.sources.extend(scaled.sources);
    *row = row.clone().normalized(ell);
}

#[derive(Debug)]
struct UnionFind {
    parent: BTreeMap<usize, usize>,
}

impl UnionFind {
    fn new() -> Self {
        Self {
            parent: BTreeMap::new(),
        }
    }

    fn add(&mut self, x: usize) {
        self.parent.entry(x).or_insert(x);
    }

    fn root(&mut self, x: usize) -> usize {
        let parent = self.parent[&x];
        if parent == x {
            return x;
        }
        let root = self.root(parent);
        self.parent.insert(x, root);
        root
    }

    fn union(&mut self, a: usize, b: usize) {
        let ra = self.root(a);
        let rb = self.root(b);
        if ra != rb {
            let (lo, hi) = if ra < rb { (ra, rb) } else { (rb, ra) };
            self.parent.insert(hi, lo);
        }
    }
}

fn decompose_probe(
    registry: &Registry,
    a: u64,
    b: u64,
    z: u64,
    mode: LpMode,
    source: u64,
    cost: &mut Cost,
) -> Option<Relation> {
    let ell = registry.group.ell;
    let mut make = |base_indices: &[usize], lp_indices: &[usize]| {
        let mut base = BTreeMap::new();
        let mut lps = BTreeMap::new();
        for &i in base_indices {
            cost.add += u64::from(base.contains_key(&i));
            insert_coeff(&mut base, i, ell - 1, ell);
        }
        for &i in lp_indices {
            cost.add += u64::from(lps.contains_key(&i));
            insert_coeff(&mut lps, i, ell - 1, ell);
        }
        Relation {
            base,
            h: b,
            rhs: if a == 0 { 0 } else { ell - a },
            lps,
            sources: BTreeSet::from([source]),
        }
        .normalized(ell)
    };
    for i in 0..registry.base.len() {
        cost.wop += 1;
        if registry.base[i] == z {
            return Some(make(&[i], &[]));
        }
        for j in i..registry.base.len() {
            let product = mul_mod(registry.base[i], registry.base[j], registry.group.p);
            cost.mul += 1;
            cost.gop += 1;
            cost.wop += 1;
            if product == z {
                return Some(make(&[i, j], &[]));
            }
        }
    }
    if mode == LpMode::Off {
        return None;
    }
    for i in 0..registry.base.len() {
        for l in 0..registry.large_primes.len() {
            let product = mul_mod(registry.base[i], registry.large_primes[l], registry.group.p);
            cost.mul += 1;
            cost.gop += 1;
            cost.wop += 1;
            if product == z {
                return Some(make(&[i], &[l]));
            }
            for j in i..registry.base.len() {
                let pair = mul_mod(registry.base[i], registry.base[j], registry.group.p);
                let product = mul_mod(pair, registry.large_primes[l], registry.group.p);
                cost.mul += 2;
                cost.gop += 2;
                cost.wop += 1;
                if product == z {
                    return Some(make(&[i, j], &[l]));
                }
            }
        }
    }
    if mode == LpMode::Two {
        for i in 0..registry.base.len() {
            for l in 0..registry.large_primes.len() {
                for m in l..registry.large_primes.len() {
                    let lp = mul_mod(
                        registry.large_primes[l],
                        registry.large_primes[m],
                        registry.group.p,
                    );
                    let product = mul_mod(registry.base[i], lp, registry.group.p);
                    cost.mul += 2;
                    cost.gop += 2;
                    cost.wop += 1;
                    if product == z {
                        return Some(make(&[i], &[l, m]));
                    }
                }
            }
        }
    }
    None
}

fn compose_large_primes(
    partials: &[Relation],
    ell: u64,
    cost: &mut Cost,
) -> (Vec<Relation>, usize, usize) {
    let mut uf = UnionFind::new();
    const BOTTOM: usize = usize::MAX;
    for row in partials {
        let ids: Vec<_> = row.lps.keys().copied().collect();
        for &id in &ids {
            uf.add(id);
            cost.wop += 1;
        }
        if ids.len() == 1 {
            uf.add(BOTTOM);
            uf.union(ids[0], BOTTOM);
            cost.wop += 3;
        }
        for &id in ids.iter().skip(1) {
            uf.union(ids[0], id);
            cost.wop += 2;
        }
    }
    let vertices = uf.parent.len();
    let mut components: BTreeMap<usize, Vec<Relation>> = BTreeMap::new();
    for row in partials {
        let first = *row.lps.keys().next().expect("partial has an LP");
        let root = uf.root(first);
        cost.wop += 2;
        components.entry(root).or_default().push(row.clone());
    }
    let component_count = components.len();
    let cycle_rank = partials.len() + component_count - vertices;
    let mut composed = Vec::new();
    for (_, mut rows) in components {
        for i in 0..rows.len() {
            if rows[i].lps.is_empty() {
                continue;
            }
            let pivot_id = *rows[i].lps.keys().next().unwrap();
            let inverse = inv_mod(rows[i].lps[&pivot_id], ell);
            cost.wop += 1;
            rows[i] = linear_combination(&rows, i, inverse, ell, cost).normalized(ell);
            for j in 0..rows.len() {
                if i == j || !rows[j].lps.contains_key(&pivot_id) {
                    continue;
                }
                let factor = rows[j].lps[&pivot_id];
                let pivot = rows[i].clone();
                subtract_scaled(&mut rows[j], &pivot, factor, ell, cost);
            }
        }
        composed.extend(rows.into_iter().filter(|row| row.lps.is_empty()));
    }
    assert_eq!(composed.len(), cycle_rank, "exact LP cycle rank");
    (composed, cycle_rank, component_count)
}

#[derive(Clone, Debug)]
struct Solution {
    rank: usize,
    values: Option<Vec<u64>>,
}

#[allow(clippy::needless_range_loop)]
fn solve(rows: &[Relation], base_width: usize, ell: u64, cost: &mut Cost) -> Solution {
    // PROTOCOL_V2: h is handled by descent and never enters the rank matrix.
    debug_assert!(rows.iter().all(|row| row.h == 0));
    let columns = base_width;
    let mut matrix: Vec<Vec<u64>> = rows
        .iter()
        .map(|row| {
            let mut dense = vec![0; columns + 1];
            for (&i, &c) in &row.base {
                dense[i] = c;
            }
            dense[columns] = row.rhs;
            dense
        })
        .collect();
    let mut pivot_columns = Vec::new();
    let mut pivot_row = 0;
    for column in 0..columns {
        let Some(found) = (pivot_row..matrix.len()).find(|&r| matrix[r][column] != 0) else {
            continue;
        };
        matrix.swap(pivot_row, found);
        cost.wop += 1;
        let inverse = inv_mod(matrix[pivot_row][column], ell);
        cost.wop += 1;
        for c in column..=columns {
            matrix[pivot_row][c] = mul_scalar_mod(matrix[pivot_row][c], inverse, ell);
            cost.lmul += 1;
        }
        for r in 0..matrix.len() {
            if r == pivot_row || matrix[r][column] == 0 {
                continue;
            }
            let factor = matrix[r][column];
            for c in column..=columns {
                let product = mul_scalar_mod(factor, matrix[pivot_row][c], ell);
                matrix[r][c] = sub_mod(matrix[r][c], product, ell);
                cost.lmul += 1;
                cost.add += 1;
            }
        }
        pivot_columns.push(column);
        pivot_row += 1;
        if pivot_row == matrix.len() {
            break;
        }
    }
    for row in &matrix {
        if row[..columns].iter().all(|&c| c == 0) && row[columns] != 0 {
            panic!("inconsistent verified relation matrix");
        }
    }
    let rank = pivot_columns.len();
    let values = if rank == columns {
        let mut values = vec![0; columns];
        for (r, &column) in pivot_columns.iter().enumerate() {
            values[column] = matrix[r][columns];
        }
        Some(values)
    } else {
        None
    };
    Solution { rank, values }
}

fn relation_hash(rows: &[Relation]) -> String {
    let mut h = Sha256::new();
    for row in rows {
        for (i, c) in &row.base {
            h.update(i.to_le_bytes());
            h.update(c.to_le_bytes());
        }
        h.update(row.h.to_le_bytes());
        h.update(row.rhs.to_le_bytes());
        for source in &row.sources {
            h.update(source.to_le_bytes());
        }
    }
    hex(&h.finalize())
}

fn verify_base_logs(registry: &Registry, logs: &[u64], cost: &mut Cost) -> bool {
    registry
        .base
        .iter()
        .zip(logs)
        .all(|(&element, &log)| registry.group.g_pow(log, cost) == element)
}

fn descend_target(
    registry: &Registry,
    rows: &[Relation],
    base_logs: &[u64],
    target: u64,
    cost: &mut Cost,
) -> Option<(u64, bool)> {
    let row = rows.iter().find(|row| row.h != 0)?;
    let ell = registry.group.ell;
    let mut numerator = row.rhs;
    for (&i, &coefficient) in &row.base {
        let term = mul_scalar_mod(coefficient, base_logs[i], ell);
        numerator = sub_mod(numerator, term, ell);
        cost.lmul += 1;
        cost.add += 1;
    }
    let inverse = inv_mod(row.h, ell);
    cost.wop += 1;
    let x = mul_scalar_mod(numerator, inverse, ell);
    cost.lmul += 1;
    Some((x, registry.group.g_pow(x, cost) == target))
}

fn run_a1(registry: &Registry, mode: LpMode) -> Value {
    let target = registry.targets[0].clone();
    let mut costs = CostBook::new();
    let mut setup = Cost::default();
    for (&exponent, &element) in BASE_EXPONENTS.iter().zip(&registry.base) {
        assert_eq!(registry.group.g_pow(exponent, &mut setup), element);
    }
    for (&exponent, &element) in LP_EXPONENTS.iter().zip(&registry.large_primes) {
        assert_eq!(registry.group.g_pow(exponent, &mut setup), element);
    }
    costs.add("setup", setup);
    let mut stream = rng("tune/F1T/small/A1/paired-probes");
    let mut accepted = Vec::new();
    let mut partials = Vec::new();
    let mut rejected = 0u64;
    for probe in 0..256u64 {
        let a = uniform_nonzero(&mut stream, registry.group.ell);
        let b = if probe % 2 == 0 {
            0
        } else {
            uniform_nonzero(&mut stream, registry.group.ell)
        };
        let mut probe_cost = Cost::default();
        let ga = registry.group.g_pow(a, &mut probe_cost);
        let hb = registry.group.pow(target.value, b, &mut probe_cost);
        let z = registry.group.op(ga, hb, &mut probe_cost);
        match decompose_probe(registry, a, b, z, mode, probe, &mut probe_cost) {
            Some(row) if row.lps.is_empty() => {
                let mut verification = Cost::default();
                assert!(row.verify(registry, target.value, &mut verification));
                probe_cost.add(verification);
                costs.add("probe.accepted", probe_cost);
                accepted.push(row);
            }
            Some(row) => {
                costs.add("probe.partial", probe_cost);
                costs.add(
                    "probe.partial",
                    Cost {
                        bytes: 24,
                        ..Cost::default()
                    },
                );
                partials.push(row);
            }
            None => {
                rejected += 1;
                costs.add("probe.rejected", probe_cost);
            }
        }
    }
    let mut match_cost = Cost::default();
    let (composed, cycle_rank, components) =
        compose_large_primes(&partials, registry.group.ell, &mut match_cost);
    for row in &composed {
        assert!(
            row.verify(registry, target.value, &mut match_cost),
            "composed relation"
        );
    }
    costs.add("match", match_cost);
    let mut rows = accepted.clone();
    rows.extend(composed);
    rows.sort_by_key(|row| {
        (
            row.sources.iter().copied().min(),
            relation_hash(std::slice::from_ref(row)),
        )
    });
    let matrix_rows: Vec<Relation> = rows.iter().filter(|row| row.h == 0).cloned().collect();
    let mut la_cost = Cost::default();
    let solution = solve(
        &matrix_rows,
        registry.base.len(),
        registry.group.ell,
        &mut la_cost,
    );
    let mut descent_cost = Cost::default();
    let (verified_logs, recovery) = if let Some(values) = &solution.values {
        let verified_logs = verify_base_logs(registry, values, &mut la_cost);
        let recovery = descend_target(registry, &rows, values, target.value, &mut descent_cost);
        (verified_logs, recovery)
    } else {
        (false, None)
    };
    let target_verified = recovery.is_some_and(|(_, verified)| verified);
    let recovered = recovery.map(|(x, _)| x);
    costs.add("la", la_cost);
    costs.add("descent", descent_cost);
    let complete = verified_logs && target_verified;
    costs.add(
        "mem.peak",
        Cost {
            bytes: (((rows.len() + matrix_rows.len()) * (registry.base.len() + 1)
                + partials.len() * 3)
                * 8) as u64,
            ..Cost::default()
        },
    );
    json!({
        "arm": "A1",
        "mode": mode.name(),
        "status": if complete { "COMPLETE" } else { "RANK-DEFICIENT" },
        "accepted": accepted.len(),
        "partials": partials.len(),
        "rejected": rejected,
        "partial_record_bytes": partials.len() * 24,
        "lp_components": components,
        "lp_cycle_rank": cycle_rank,
        "composed_verified": rows.len() - accepted.len(),
        "matrix_rows": matrix_rows.len(),
        "matrix_columns": registry.base.len(),
        "exact_rank": solution.rank,
        "rank_algorithm": "exact dense Gauss-Jordan over F_ell; small diagnostic only",
        "certified_base_rank": if verified_logs { registry.base.len() } else { 0 },
        "recovered_target_log": recovered,
        "target_verified_in_source_group": target_verified,
        "relation_set_sha256": relation_hash(&rows),
        "cost": costs.json(),
    })
}

fn run_a2(registry: &Registry) -> Value {
    let target = &registry.targets[0];
    let mut off = CostBook::new();
    let mut on = CostBook::new();
    let mut stream = rng("tune/F1T/small/A2/paired-probes");
    let mut accepted = 0;
    let mut rejected = 0;
    for _ in 0..32 {
        let a = uniform_nonzero(&mut stream, registry.group.ell);
        let b = uniform_nonzero(&mut stream, registry.group.ell);
        let mut generation = Cost::default();
        let ga = registry.group.g_pow(a, &mut generation);
        let hb = registry.group.pow(target.value, b, &mut generation);
        let z = registry.group.op(ga, hb, &mut generation);
        off.add("probe.accepted", generation);
        let mut filter = Cost::default();
        let passes = TOWER_LEVELS.iter().all(|&level| {
            registry
                .group
                .pow(z, (registry.group.p - 1) / level, &mut filter)
                == 1
        });
        // The protocol assigns tower exponentiations to probe.rejected even
        // when the subsequent decomposition accepts the probe.
        on.add("probe.rejected", filter);
        on.add(
            if passes {
                "probe.accepted"
            } else {
                "probe.rejected"
            },
            generation,
        );
        if passes {
            accepted += 1;
        } else {
            rejected += 1;
        }
    }
    assert_eq!(
        rejected, 0,
        "hard-subgroup elements pass coprime Kummer levels"
    );
    let probe_memory = Cost {
        bytes: 3 * 8,
        ..Cost::default()
    };
    off.add("mem.peak", probe_memory);
    on.add("mem.peak", probe_memory);
    let off_total = off.total().cost_scaled_10();
    let on_total = on.total().cost_scaled_10();
    json!({
        "arm": "A2",
        "status": "DIAGNOSTIC-ONLY",
        "levels": TOWER_LEVELS,
        "accepted": accepted,
        "rejected": rejected,
        "tower_off": off.json(),
        "tower_on": on.json(),
        "exact_cost_ratio": {"numerator": on_total, "denominator": off_total},
        "hard_subgroup_unchanged": registry.group.ell,
    })
}

fn scalar_of_exact_order(ell: u64, order: u64) -> Option<u64> {
    assert_eq!((ell - 1) % order, 0);
    for root in 2..ell {
        let lambda = pow_mod(root, (ell - 1) / order, ell);
        if lambda != 1 && pow_mod(lambda, order, ell) == 1 {
            let exact = (1..order).all(|k| pow_mod(lambda, k, ell) != 1);
            if exact {
                return Some(lambda);
            }
        }
    }
    None
}

fn has_exact_order(lambda: u64, order: u64, modulus: u64) -> bool {
    if pow_mod(lambda, order, modulus) != 1 {
        return false;
    }
    let mut remaining = order;
    let mut prime = 2;
    while prime * prime <= remaining {
        if remaining.is_multiple_of(prime) {
            if pow_mod(lambda, order / prime, modulus) == 1 {
                return false;
            }
            while remaining.is_multiple_of(prime) {
                remaining /= prime;
            }
        }
        prime += 1;
    }
    remaining == 1 || pow_mod(lambda, order / remaining, modulus) != 1
}

fn orbit_data(
    group: &Group,
    order: u64,
    representatives: usize,
    cost: &mut Cost,
) -> (u64, Vec<u64>, Vec<(usize, u64)>) {
    let lambda = scalar_of_exact_order(group.ell, order).expect("compatible toy orbit");
    let mut used = BTreeSet::new();
    let mut base = Vec::new();
    let mut folds = Vec::new();
    for exponent in 1..group.ell {
        cost.wop += 1;
        if used.contains(&exponent) {
            continue;
        }
        let representative = base.len() / order as usize;
        if representative == representatives {
            break;
        }
        let mut scalar = 1;
        for _ in 0..order {
            let orbit_exponent = mul_scalar_mod(exponent, scalar, group.ell);
            cost.lmul += 1;
            assert!(used.insert(orbit_exponent));
            cost.wop += 1;
            base.push(group.g_pow(orbit_exponent, cost));
            folds.push((representative, scalar));
            scalar = mul_scalar_mod(scalar, lambda, group.ell);
            cost.lmul += 1;
        }
    }
    assert_eq!(base.len(), representatives * order as usize);
    (lambda, base, folds)
}

fn fold_rows(
    rows: &[Relation],
    folds: &[(usize, u64)],
    ell: u64,
    cost: &mut Cost,
) -> Vec<Relation> {
    rows.iter()
        .map(|row| {
            let mut folded = Relation {
                base: BTreeMap::new(),
                h: row.h,
                rhs: row.rhs,
                lps: BTreeMap::new(),
                sources: row.sources.clone(),
            };
            for (&i, &coefficient) in &row.base {
                let (representative, scalar) = folds[i];
                let had_representative = folded.base.contains_key(&representative);
                insert_coeff(
                    &mut folded.base,
                    representative,
                    mul_scalar_mod(coefficient, scalar, ell),
                    ell,
                );
                cost.lmul += 1;
                cost.add += u64::from(had_representative);
            }
            folded.normalized(ell)
        })
        .collect()
}

fn collect_orbit_rows(
    registry: &Registry,
    base: &[u64],
    target: u64,
    order: u64,
) -> (Vec<Relation>, CostBook) {
    let mut local = registry.clone();
    local.base = base.to_vec();
    let mut stream = rng(&format!("tune/F1T/small/A5/{order}/paired-probes"));
    let mut rows = Vec::new();
    let mut costs = CostBook::new();
    for probe in 0..256u64 {
        let a = uniform_nonzero(&mut stream, local.group.ell);
        let b = if probe % 2 == 0 {
            0
        } else {
            uniform_nonzero(&mut stream, local.group.ell)
        };
        let mut cost = Cost::default();
        let ga = local.group.g_pow(a, &mut cost);
        let hb = local.group.pow(target, b, &mut cost);
        let z = local.group.op(ga, hb, &mut cost);
        if let Some(row) = decompose_probe(&local, a, b, z, LpMode::Off, probe, &mut cost) {
            let mut verification = Cost::default();
            assert!(row.verify(&local, target, &mut verification));
            cost.add(verification);
            rows.push(row);
            costs.add("probe.accepted", cost);
        } else {
            costs.add("probe.rejected", cost);
        }
    }
    (rows, costs)
}

fn run_a5(registry: &Registry, order: u64, representatives: usize) -> Value {
    let target = registry.targets[0].clone();
    let mut setup = Cost::default();
    let (lambda, base, folds) = orbit_data(&registry.group, order, representatives, &mut setup);
    let (rows, mut shared_costs) = collect_orbit_rows(registry, &base, target.value, order);
    shared_costs.add("setup", setup);

    let mut off_costs = shared_costs.clone();
    let mut off_la = Cost::default();
    let off_matrix: Vec<Relation> = rows.iter().filter(|row| row.h == 0).cloned().collect();
    let off_solution = solve(&off_matrix, base.len(), registry.group.ell, &mut off_la);
    let off_values = off_solution
        .values
        .clone()
        .expect("full unquotiented toy rank");
    let mut lifted_registry = registry.clone();
    lifted_registry.base = base.clone();
    let off_verified = verify_base_logs(&lifted_registry, &off_values, &mut off_la);
    off_costs.add("la", off_la);
    let mut off_descent = Cost::default();
    let off_target_verified =
        descend_target(registry, &rows, &off_values, target.value, &mut off_descent)
            .is_some_and(|(_, verified)| verified);
    off_costs.add("descent", off_descent);
    off_costs.add(
        "mem.peak",
        Cost {
            bytes: ((rows.len() + off_matrix.len()) * (base.len() + 1) * 8) as u64,
            ..Cost::default()
        },
    );

    let mut on_costs = shared_costs;
    let mut on_la = Cost::default();
    let folded = fold_rows(&rows, &folds, registry.group.ell, &mut on_la);
    let on_matrix: Vec<Relation> = folded.iter().filter(|row| row.h == 0).cloned().collect();
    let on_solution = solve(&on_matrix, representatives, registry.group.ell, &mut on_la);
    let on_values = on_solution.values.clone().expect("full quotient toy rank");
    let mut lift_cost = Cost::default();
    let lifted: Vec<u64> = folds
        .iter()
        .map(|&(representative, scalar)| {
            lift_cost.lmul += 1;
            mul_scalar_mod(on_values[representative], scalar, registry.group.ell)
        })
        .collect();
    on_la.add(lift_cost);
    let lifted_verified = verify_base_logs(&lifted_registry, &lifted, &mut on_la);
    on_costs.add("la", on_la);
    let mut on_descent = Cost::default();
    let on_target_verified =
        descend_target(registry, &folded, &on_values, target.value, &mut on_descent)
            .is_some_and(|(_, verified)| verified);
    on_costs.add("descent", on_descent);
    on_costs.add(
        "mem.peak",
        Cost {
            bytes: (((folded.len() + on_matrix.len()) * (representatives + 1) + base.len()) * 8)
                as u64,
            ..Cost::default()
        },
    );

    assert_eq!(off_values, lifted, "L2 quotient lifting witness");
    let source_target_verified = off_target_verified && on_target_verified;
    json!({
        "arm": "A5",
        "orbit": format!("G{order}"),
        "lambda": lambda,
        "lambda_order_verified": has_exact_order(lambda, order, registry.group.ell),
        "status": if lifted_verified && off_verified && source_target_verified { "COMPLETE" } else { "FAIL" },
        "full_base_width": base.len(),
        "quotient_base_width": representatives,
        "width_ratio": {"numerator": 1, "denominator": order},
        "unquotiented_exact_rank": off_solution.rank,
        "quotient_exact_rank": on_solution.rank,
        "certified_full_base_rank": if lifted_verified { base.len() } else { 0 },
        "lifted_logs_match": off_values == lifted,
        "target_verified_in_source_group": source_target_verified,
        "unquotiented_cost": off_costs.json(),
        "quotient_cost": on_costs.json(),
        "relation_set_sha256": relation_hash(&rows),
        "matrix_sha256": relation_hash(&folded),
    })
}

fn a6_diagnostic(registry: &Registry) -> Value {
    // Multiplication by `degree` on exponent vectors is a small explicit
    // homomorphism.  It is a transport conformance fixture, NOT Vélu or an
    // isogeny; native walks remain blocked below.
    let degree = 5u64;
    assert_ne!(
        degree % registry.group.ell,
        0,
        "transport must preserve subgroup order"
    );
    let map = |value: u64, cost: &mut Cost| registry.group.pow(value, degree, cost);
    let mut costs = CostBook::new();
    let mut setup = Cost::default();
    let transported_g = map(registry.group.g, &mut setup);
    assert_ne!(transported_g, 1);
    assert_eq!(
        registry
            .group
            .pow(transported_g, registry.group.ell, &mut setup),
        1
    );
    let transported_base: Vec<u64> = registry.base.iter().map(|&b| map(b, &mut setup)).collect();
    assert_eq!(
        transported_base
            .iter()
            .copied()
            .collect::<BTreeSet<_>>()
            .len(),
        registry.base.len()
    );
    assert!(transported_base.iter().all(|&b| b != 1));
    let target = &registry.targets[0];
    let transported_h = map(target.value, &mut setup);
    costs.add("setup", setup);
    let mut match_cost = Cost::default();
    let mut stream = rng("tune/F1T/small/A6/homomorphism-pairs");
    for _ in 0..64 {
        let x = uniform_nonzero(&mut stream, registry.group.ell);
        let y = uniform_nonzero(&mut stream, registry.group.ell);
        let p = registry.group.g_pow(x, &mut match_cost);
        let q = registry.group.g_pow(y, &mut match_cost);
        let pq = registry.group.op(p, q, &mut match_cost);
        assert_eq!(map(pq, &mut match_cost), {
            let tp = map(p, &mut match_cost);
            let tq = map(q, &mut match_cost);
            registry.group.op(tp, tq, &mut match_cost)
        });
    }
    costs.add("match", match_cost);
    let mut descent = Cost::default();
    let x = target.planted_log;
    let transported_verified = registry.group.pow(transported_g, x, &mut descent) == transported_h;
    let source_verified = registry.group.g_pow(x, &mut descent) == target.value;
    assert!(transported_verified && source_verified);
    costs.add("descent", descent);
    costs.add(
        "mem.peak",
        Cost {
            bytes: ((registry.base.len() * 2 + 3) * 8) as u64,
            ..Cost::default()
        },
    );
    json!({
        "arm": "A6(i) same-labelled transport",
        "model": "cyclic-group homomorphism known-answer fixture; not a native isogeny",
        "known_answer_fixture": true,
        "native_isogeny": false,
        "degree": degree,
        "status": "COMPLETE",
        "generator_order_verified": true,
        "homomorphism_pairs_verified": 64,
        "pairing_check": "SKIPPED: no rational ell-torsion pairing fixture",
        "source_base_width": registry.base.len(),
        "destination_base_width": transported_base.len(),
        "same_labels_preserved": true,
        "transported_target_verified": transported_verified,
        "target_verified_in_source_group": source_verified,
        "cost": costs.json(),
    })
}

fn blocked_records() -> Value {
    BLOCKED_SCOPES
        .iter()
        .map(|scope| {
            json!({
                "scope": scope,
                "status": "BLOCKED",
                "reason": "outside this deterministic small-diagnostic implementation",
            })
        })
        .collect()
}

fn diagnostics() -> Value {
    let registry = Registry::fixture();
    json!({
        "schema": "membership-transport-small-diagnostics/v2",
        "protocol": "research/membership_transport_20261218/PROTOCOL_V2.md",
        "registry": registry.json(),
        "arms": [
            run_a1(&registry, LpMode::Off),
            run_a1(&registry, LpMode::One),
            run_a1(&registry, LpMode::Two),
            run_a2(&registry),
            run_a5(&registry, 2, 3),
            run_a5(&registry, 4, 2),
            run_a5(&registry, 6, 2),
            a6_diagnostic(&registry),
        ],
        "blocked": blocked_records(),
    })
}

fn main() {
    let registry = Registry::fixture();
    match env::args().nth(1).as_deref() {
        None => println!("{}", serde_json::to_string_pretty(&diagnostics()).unwrap()),
        Some("registry") => println!(
            "{}",
            serde_json::to_string_pretty(&registry.json()).unwrap()
        ),
        Some("replay") => {
            let first = serde_json::to_vec(&diagnostics()).unwrap();
            let second = serde_json::to_vec(&diagnostics()).unwrap();
            assert_eq!(first, second, "bitwise replay");
            println!(
                "{}",
                json!({
                    "status": "REPLAY-OK",
                    "bytes": first.len(),
                    "sha256": hex(&sha256(&[&first])),
                })
            );
        }
        Some(other) => panic!("unknown command {other:?}; use no argument, registry, or replay"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn registry_seeds_and_commitments_are_deterministic() {
        let a = Registry::fixture();
        let b = Registry::fixture();
        assert_eq!(a.json(), b.json());
        assert_eq!(master_seed(), public_seed("instance", "small-master"));
        assert_ne!(
            sub_seed("holdout/F1T/small/0", true),
            sub_seed("tune/F1T/small/0", false)
        );
        for target in &a.targets {
            let expected = hex(&sha256(&[
                &target.planted_log.to_le_bytes(),
                &sub_seed("target/small/T1", false),
            ]));
            assert_eq!(target.commitment, expected);
            assert_eq!(a.group.element(target.planted_log), target.value);
        }
    }

    #[test]
    fn a1_has_exact_cycle_and_matrix_ranks_with_verified_targets() {
        let registry = Registry::fixture();
        let expected = [
            (LpMode::Off, 38, 0, 218, 0),
            (LpMode::One, 38, 114, 104, 106),
            (LpMode::Two, 38, 191, 27, 183),
        ];
        for (mode, accepted, partials, rejected, cycle_rank) in expected {
            let report = run_a1(&registry, mode);
            assert_eq!(report["status"], "COMPLETE", "{report}");
            assert_eq!(report["accepted"], accepted);
            assert_eq!(report["partials"], partials);
            assert_eq!(report["rejected"], rejected);
            assert_eq!(report["lp_cycle_rank"], cycle_rank);
            assert_eq!(report["matrix_columns"], 4);
            assert_eq!(report["exact_rank"], 4, "{report}");
            assert_eq!(report["certified_base_rank"], 4);
            assert_eq!(report["target_verified_in_source_group"], true);
            assert_eq!(
                report["recovered_target_log"],
                registry.targets[0].planted_log
            );
            assert_eq!(report, run_a1(&registry, mode), "bitwise arm replay");
        }
    }

    fn assert_costbook_exact(report: &Value) {
        let buckets = report["buckets"].as_object().unwrap();
        assert_eq!(buckets.len(), BUCKETS.len());
        for name in BUCKETS {
            assert!(buckets.contains_key(name), "missing {name}");
        }
        for counter in [
            "mul",
            "sqr",
            "add",
            "inv",
            "lmul",
            "wop",
            "gop",
            "bytes",
            "mul_equivalents",
            "cost_scaled_10",
        ] {
            let sum: u64 = buckets.values().map(|v| v[counter].as_u64().unwrap()).sum();
            assert_eq!(
                sum,
                report["total"][counter].as_u64().unwrap(),
                "counter {counter}"
            );
        }
    }

    #[test]
    fn every_cost_bucket_is_present_and_total_is_exact() {
        let registry = Registry::fixture();
        let a1 = run_a1(&registry, LpMode::Two);
        assert_costbook_exact(&a1["cost"]);
        assert_eq!(
            a1["partial_record_bytes"],
            a1["partials"].as_u64().unwrap() * 24
        );

        let a2 = run_a2(&registry);
        assert_costbook_exact(&a2["tower_off"]);
        assert_costbook_exact(&a2["tower_on"]);
        for (order, representatives) in [(2, 3), (4, 2), (6, 2)] {
            let a5 = run_a5(&registry, order, representatives);
            assert_costbook_exact(&a5["unquotiented_cost"]);
            assert_costbook_exact(&a5["quotient_cost"]);
        }
        assert_costbook_exact(&a6_diagnostic(&registry)["cost"]);
    }

    #[test]
    fn a2_kummer_semantics_and_filter_accounting() {
        let registry = Registry::fixture();
        for exponent in 0..registry.group.ell {
            let z = registry.group.element(exponent);
            for &level in &TOWER_LEVELS {
                let predicate = pow_mod(z, (registry.group.p - 1) / level, registry.group.p) == 1;
                let witness = (0..registry.group.ell)
                    .any(|y| pow_mod(registry.group.element(y), level, registry.group.p) == z);
                assert_eq!(predicate, witness, "L7 z={z}, level={level}");
            }
        }
        let report = run_a2(&registry);
        assert_eq!(report["accepted"], 32);
        assert_eq!(report["rejected"], 0);
        assert!(
            report["tower_on"]["total"]["mul_equivalents"]
                .as_u64()
                .unwrap()
                > report["tower_off"]["total"]["mul_equivalents"]
                    .as_u64()
                    .unwrap()
        );
        assert!(
            report["tower_on"]["buckets"]["probe.rejected"]["mul"]
                .as_u64()
                .unwrap()
                > 0
        );
    }

    #[test]
    fn a5_orbits_lift_and_reduce_width_exactly() {
        let registry = Registry::fixture();
        for (order, representatives) in [(2, 3), (4, 2), (6, 2)] {
            let report = run_a5(&registry, order, representatives);
            assert_eq!(report["status"], "COMPLETE", "{report}");
            assert_eq!(
                report["full_base_width"].as_u64().unwrap(),
                order * representatives as u64
            );
            assert_eq!(
                report["quotient_base_width"].as_u64().unwrap(),
                representatives as u64
            );
            assert_eq!(
                report["unquotiented_exact_rank"].as_u64().unwrap(),
                order * representatives as u64
            );
            assert_eq!(
                report["quotient_exact_rank"].as_u64().unwrap(),
                representatives as u64
            );
            assert_eq!(report["lifted_logs_match"], true);
            assert_eq!(report["target_verified_in_source_group"], true);
        }
    }

    #[test]
    fn a6_checks_transport_but_verifies_in_the_source_group() {
        let registry = Registry::fixture();
        let report = a6_diagnostic(&registry);
        assert_eq!(report["homomorphism_pairs_verified"], 64);
        assert_eq!(report["transported_target_verified"], true);
        assert_eq!(report["target_verified_in_source_group"], true);
        let x = registry.targets[0].planted_log;
        assert_ne!(
            registry.group.element((x + 1) % registry.group.ell),
            registry.targets[0].value
        );
    }

    #[test]
    fn blocked_surface_and_complete_replay_are_explicit() {
        let blocked = blocked_records();
        let entries = blocked.as_array().unwrap();
        assert_eq!(entries.len(), BLOCKED_SCOPES.len());
        for (entry, scope) in entries.iter().zip(BLOCKED_SCOPES) {
            assert_eq!(entry["scope"], scope);
            assert_eq!(entry["status"], "BLOCKED");
        }
        let first = serde_json::to_vec(&diagnostics()).unwrap();
        let second = serde_json::to_vec(&diagnostics()).unwrap();
        assert_eq!(first, second);
    }
}
