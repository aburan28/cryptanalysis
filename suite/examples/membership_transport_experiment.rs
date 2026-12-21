//! Stage-0 arithmetic smoke test, F1T toy fixture ell = 73; no gate evidence.
//!
//! This is deliberately not the F1--F5 panel. It uses a tiny prime-order
//! multiplicative subgroup so relation composition, exact dense rank, every
//! cost bucket, and known-answer arithmetic can be checked exhaustively.
//! A5 uses scalar orbits, and A6 is a scalar homomorphism known-answer fixture;
//! neither is a registered geometric mechanism or a native isogeny walk.
//!
//! Run `cargo run --example membership_transport_experiment` for JSON, or
//! append `replay` to run the complete diagnostic twice and compare every hash
//! and counter, the serialized bytes, and available RSS measurements.

#![forbid(unsafe_code)]

use cryptanalysis_suite::cryptanalysis::membership_transport::{
    dense_graeffe_membership_check, find_rational_three_torsion, find_rational_two_torsion,
    wiedemann_kernel_vector, wiedemann_rank_certificate, wiedemann_solve_full_rank, C0PinSpec,
    CountedField, EllipticCurveFp3, Fp3Elem, Fp3Field, HyperellipticCurve, IsogenyChain,
    IsogenyStep, MumfordDivisor, OperationCount, Point, PointFp3, PolyFp, ShortWeierstrass,
    SparseMatrix, ThreeIsogenyCertificate, TwoIsogenyCertificate, WideField, WidePoint,
    WideShortWeierstrass,
};
use rand::{RngCore, SeedableRng};
use rand_chacha::ChaCha20Rng;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::process::Command;
use std::time::Instant;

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
const BLOCKED_SCOPES: [&str; 21] = [
    "full F1-F5 ladders",
    "C0",
    "G0",
    "G1-G5",
    "A1 registered-family mechanism",
    "A3",
    "A4",
    "A5 registered-family mechanism",
    "A6(i) implementation-matrix row",
    "all gated implementation-matrix rows",
    "B1",
    "B2",
    "B3",
    "kappa-hat",
    "Stage-0 protocol replay round trip",
    "L0-L10 as protocol gate certificates",
    "full native isogeny walks",
    "registered rational 2/3-isogeny certificates",
    "rho",
    "G0/G1-G5 exponent claims",
    "G0/G1-G5 constant claims",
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

fn diagnostic_config_hash() -> [u8; 32] {
    sha256(&[b"membership-transport-stage0-arithmetic-smoke-v3|A1,A2,A5,A6"])
}

fn public_seed(domain: &str, label: &str) -> [u8; 32] {
    sha256(&[
        b"mt-panel-v2|public|",
        domain.as_bytes(),
        b"|",
        label.as_bytes(),
    ])
}

fn sub_seed(label: &str, public_synthetic: bool) -> [u8; 32] {
    // These are public synthetic replay streams, never evaluator-custody holdouts.
    public_seed(
        if public_synthetic {
            "instance"
        } else {
            "probe"
        },
        label,
    )
}

fn rng(label: &str) -> ChaCha20Rng {
    ChaCha20Rng::from_seed(sub_seed(label, label.starts_with("public-synthetic/")))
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

fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

fn pocklington_p_certificate() -> Value {
    // p - 1 is completely factored, so the factored part F = p - 1 > sqrt(p).
    // Each prime divisor has an explicit Pocklington base and gcd witness.
    let prime_factors = [2u64, 3, 5, 7, 11, ELL];
    assert_eq!(prime_factors.iter().product::<u64>(), P - 1);
    let witnesses: Vec<Value> = prime_factors
        .iter()
        .map(|&q| {
            let a = (2..P)
                .find(|&a| pow_mod(a, P - 1, P) == 1 && gcd(pow_mod(a, (P - 1) / q, P) - 1, P) == 1)
                .expect("Pocklington witness for fully factored p - 1");
            json!({
                "prime_factor": q,
                "base": a,
                "base_pow_p_minus_1_mod_p": pow_mod(a, P - 1, P),
                "gcd_base_pow_p_minus_1_over_q_minus_1_p": gcd(
                    pow_mod(a, (P - 1) / q, P) - 1,
                    P,
                ),
            })
        })
        .collect();
    json!({
        "method": "Pocklington; complete factorization of p - 1",
        "p_minus_1_factorization": "2 * 3 * 5 * 7 * 11 * 73",
        "factored_part": P - 1,
        "factored_part_exceeds_sqrt_p": true,
        "witnesses": witnesses,
        "gate_certificate": false,
        "note": "arithmetic fixture certificate only; protocol L0 remains blocked",
    })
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
        let target_salt = sub_seed("target/small/T1", false);
        json!({
            "schema": "membership-transport-stage0-arithmetic-smoke-registry/v3",
            "title": "Stage-0 arithmetic smoke test, F1T toy fixture ell = 73; no gate evidence",
            "family": "F1T toy fixture; Stage-0 arithmetic/bookkeeping smoke only",
            "registered_panel_size": false,
            "size_note": "7-bit toy group; registered F1T k in {40,...,64} is not exercised",
            "p": self.group.p,
            "ell": self.group.ell,
            "cofactor": self.group.cofactor,
            "pocklington_p": pocklington_p_certificate(),
            "g": self.group.g,
            "g_order_check": "g^73 = 1",
            "g_order_exact": has_exact_order(self.group.g, self.group.ell, self.group.p),
            "base": self.base,
            "base_exponents": BASE_EXPONENTS,
            "base_law": "B = {g, g^2, g^3, g^5}",
            "large_primes": self.large_primes,
            "large_prime_exponents": LP_EXPONENTS,
            "large_prime_law": "L = {g^q : q prime, 7 <= q <= 31}; fixed synthetic labels, L != U\\B",
            "master_seed": hex(&master_seed()),
            "diagnostic_config_hash": hex(&diagnostic_config_hash()),
            "config_freeze_status": "not frozen; diagnostic_config_hash is not protocol H_cfg",
            "prng": "rand_chacha::ChaCha20Rng (ChaCha20)",
            "seed_derivation": "SHA256('mt-panel-v2|public|' || domain || '|' || label)",
            "custody": "public synthetic streams only; not panel holdout evidence",
            "tune_seeds": (0..3).map(|i| json!({
                "label": format!("tune/F1T/small/{i}"),
                "seed": hex(&sub_seed(&format!("tune/F1T/small/{i}"), false)),
            })).collect::<Vec<_>>(),
            "public_synthetic_seeds": (0..3).map(|j| json!({
                "label": format!("public-synthetic/F1T/small/{j}"),
                "seed": hex(&sub_seed(&format!("public-synthetic/F1T/small/{j}"), true)),
            })).collect::<Vec<_>>(),
            "target_commitment_salt": hex(&target_salt),
            "targets": self.targets.iter().enumerate().map(|(index, t)| json!({
                "target_index": index,
                "law": "public-stream fixture; x trivially recoverable",
                "h": t.value,
                "public_planted_log": t.planted_log,
                "commitment_sha256": t.commitment,
                "commitment_law": "SHA256(x_le_u64 || target_commitment_salt)",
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

fn relation_identity(row: &Relation) -> (Vec<(usize, u64)>, u64, u64) {
    // Duplicate accounting is by the verified LP-free equation, not by the
    // probe sources that happened to produce it.
    (
        row.base.iter().map(|(&i, &c)| (i, c)).collect(),
        row.h,
        row.rhs,
    )
}

fn distinct_relation_count(rows: &[Relation]) -> usize {
    rows.iter()
        .map(relation_identity)
        .collect::<BTreeSet<_>>()
        .len()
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
    verify_cost: &mut Cost,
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
    Some((x, registry.group.g_pow(x, verify_cost) == target))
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
    let accepted_distinct = distinct_relation_count(&accepted);
    let composed_distinct = distinct_relation_count(&composed);
    let mut rows = accepted.clone();
    rows.extend(composed);
    rows.sort_by_key(|row| {
        (
            row.sources.iter().copied().min(),
            relation_hash(std::slice::from_ref(row)),
        )
    });
    let relation_rows_before_dedup = rows.len();
    let mut seen = BTreeSet::new();
    rows.retain(|row| seen.insert(relation_identity(row)));
    let duplicates_dropped = relation_rows_before_dedup - rows.len();
    let matrix_rows: Vec<Relation> = rows.iter().filter(|row| row.h == 0).cloned().collect();
    let target_rows = rows.len() - matrix_rows.len();
    let mut la_cost = Cost::default();
    let solution = solve(
        &matrix_rows,
        registry.base.len(),
        registry.group.ell,
        &mut la_cost,
    );
    let mut descent_cost = Cost::default();
    let mut verify_cost = Cost::default();
    let (verified_logs, recovery) = if let Some(values) = &solution.values {
        let verified_logs = verify_base_logs(registry, values, &mut verify_cost);
        let recovery = descend_target(
            registry,
            &rows,
            values,
            target.value,
            &mut descent_cost,
            &mut verify_cost,
        );
        (verified_logs, recovery)
    } else {
        (false, None)
    };
    let target_verified = recovery.is_some_and(|(_, verified)| verified);
    let recovered = recovery.map(|(x, _)| x);
    costs.add("la", la_cost);
    costs.add("descent", descent_cost);
    costs.add("verify", verify_cost);
    let arithmetic_smoke_passed = verified_logs && target_verified;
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
        "status": if arithmetic_smoke_passed { "ARITHMETIC-SMOKE" } else { "SMOKE-FAIL" },
        "gate_outcome": "none; F1T is not a registered A1 family",
        "acceptance_law": "For z = g^a h^b, search exhaustive one/two-B products; LP-off stops there, 1LP adds B*L and B^2*L, 2LP adds B*L^2. Accept iff an explicit exponent relation is found.",
        "large_prime_scope": "L is eight fixed exponent-labelled synthetic elements, not U\\B",
        "accepted": accepted.len(),
        "accepted_distinct": accepted_distinct,
        "partials": partials.len(),
        "rejected": rejected,
        "rejected_cost_note": "the complete failed decomposition search, including all enabled LP searches, is charged to probe.rejected",
        "partial_record_bytes": partials.len() * 24,
        "lp_components": components,
        "lp_cycle_rank": cycle_rank,
        "composed_verified": cycle_rank,
        "composed_distinct": composed_distinct,
        "relation_rows_before_dedup": relation_rows_before_dedup,
        "relation_rows_after_dedup": rows.len(),
        "duplicates_dropped": duplicates_dropped,
        "target_rows_excluded_from_rank_matrix": target_rows,
        "matrix_rows": matrix_rows.len(),
        "matrix_columns": registry.base.len(),
        "exact_rank_dense": solution.rank,
        "rank_algorithm": "exact dense Gauss-Jordan over F_ell; arithmetic smoke only, not a randomized sparse rank certificate",
        "la_cost_note": "la lmul counts pivot normalization and every augmented-column elimination over retained dense h=0 rows; it need not scale with matrix_rows alone",
        "base_logs_exact_match": verified_logs,
        "target_index": 0,
        "recovered_target_log": recovered,
        "target_verified": target_verified,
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
    let mut nonidentity_probes = 0;
    for _ in 0..32 {
        let a = uniform_nonzero(&mut stream, registry.group.ell);
        let b = uniform_nonzero(&mut stream, registry.group.ell);
        let mut generation = Cost::default();
        let ga = registry.group.g_pow(a, &mut generation);
        let hb = registry.group.pow(target.value, b, &mut generation);
        let z = registry.group.op(ga, hb, &mut generation);
        nonidentity_probes += u64::from(z != 1);
        off.add("probe.accepted", generation);
        let mut filter = Cost::default();
        let passes = TOWER_LEVELS.iter().all(|&level| {
            registry
                .group
                .pow(z, (registry.group.p - 1) / level, &mut filter)
                == 1
        });
        let outcome = if passes {
            "probe.accepted"
        } else {
            "probe.rejected"
        };
        // Generation and all tower-filter exponentiations belong to the
        // probe's actual outcome bucket, including accepted probes.
        on.add(outcome, generation);
        on.add(outcome, filter);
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
        "status": "ARITHMETIC-SMOKE",
        "gate_outcome": "none",
        "levels": TOWER_LEVELS,
        "accepted": accepted,
        "rejected": rejected,
        "nonidentity_probes": nonidentity_probes,
        "filter_cost_accounting": "generation and filter costs are charged to each probe's accepted/rejected outcome",
        "tower_off": off.json(),
        "tower_on": on.json(),
        "filter_only_probe_cost_ratio": {"numerator": on_total, "denominator": off_total},
        "ratio_scope": "filter-only probe accounting; excludes setup, LA, and descent",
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
    let mut off_verify = Cost::default();
    let off_verified = verify_base_logs(&lifted_registry, &off_values, &mut off_verify);
    off_costs.add("la", off_la);
    let mut off_descent = Cost::default();
    let off_recovery = descend_target(
        registry,
        &rows,
        &off_values,
        target.value,
        &mut off_descent,
        &mut off_verify,
    )
    .expect("target-bearing unquotiented smoke relation");
    let off_target_verified = off_recovery.1;
    off_costs.add("descent", off_descent);
    off_costs.add("verify", off_verify);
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
    let mut on_verify = Cost::default();
    let lifted_verified = verify_base_logs(&lifted_registry, &lifted, &mut on_verify);
    on_costs.add("la", on_la);
    let mut on_descent = Cost::default();
    let on_recovery = descend_target(
        registry,
        &folded,
        &on_values,
        target.value,
        &mut on_descent,
        &mut on_verify,
    )
    .expect("target-bearing folded smoke relation");
    let on_target_verified = on_recovery.1;
    on_costs.add("descent", on_descent);
    on_costs.add("verify", on_verify);
    on_costs.add(
        "mem.peak",
        Cost {
            bytes: (((folded.len() + on_matrix.len()) * (representatives + 1) + base.len()) * 8)
                as u64,
            ..Cost::default()
        },
    );

    assert_eq!(off_values, lifted, "L2 quotient lifting witness");
    assert_eq!(off_recovery.0, on_recovery.0, "scalar-orbit target replay");
    let target_verified = off_target_verified && on_target_verified;
    let la_ratio = json!({
        "numerator": on_la.cost_scaled_10(),
        "denominator": off_la.cost_scaled_10(),
    });
    json!({
        "arm": "A5",
        "orbit": format!("scalar-orbit fixture m = {order} (L2 instance); not registered for F1T"),
        "scalar_action": "exponent multiplication by lambda inside the order-73 cyclic subgroup; not a geometric G2/G4/G6 automorphism",
        "lambda": lambda,
        "lambda_order_verified": has_exact_order(lambda, order, registry.group.ell),
        "status": if lifted_verified && off_verified && target_verified { "ARITHMETIC-SMOKE" } else { "SMOKE-FAIL" },
        "gate_outcome": "none",
        "full_base": base,
        "full_base_width": base.len(),
        "quotient_base_width": representatives,
        "tautological_width_ratio": {"numerator": 1, "denominator": order},
        "unquotiented_exact_rank_dense": off_solution.rank,
        "quotient_exact_rank_dense": on_solution.rank,
        "rank_algorithm": "exact dense Gauss-Jordan over F_ell; arithmetic smoke only, not a randomized sparse rank certificate",
        "full_base_logs_exact_match": lifted_verified && off_verified,
        "lifted_logs_match": off_values == lifted,
        "target_index": 0,
        "recovered_target_log": off_recovery.0,
        "target_verified": target_verified,
        "predicted_constants_tested": false,
        "prediction_scope": "Predicted constants are not tested: probe cost is identical by construction (same base in both arms), width reduction is tautological, and tiny dense LA ratios are dominated by lifting/verification.",
        "la_cost_ratio_quotient_over_unquotiented": la_ratio,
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
    let mut stream = rng("tune/F1T/small/A6/homomorphism-pairs");
    for _ in 0..64 {
        let x = uniform_nonzero(&mut stream, registry.group.ell);
        let y = uniform_nonzero(&mut stream, registry.group.ell);
        let p = registry.group.g_pow(x, &mut setup);
        let q = registry.group.g_pow(y, &mut setup);
        let pq = registry.group.op(p, q, &mut setup);
        assert_eq!(map(pq, &mut setup), {
            let tp = map(p, &mut setup);
            let tq = map(q, &mut setup);
            registry.group.op(tp, tq, &mut setup)
        });
    }
    // The 64-pair homomorphism check is setup/certificate arithmetic, not LP
    // matching. There is no relation collection or destination-side solve.
    costs.add("setup", setup);
    let mut verify = Cost::default();
    let x = target.planted_log;
    let transported_verified = registry.group.pow(transported_g, x, &mut verify) == transported_h;
    let source_verified = registry.group.g_pow(x, &mut verify) == target.value;
    assert!(transported_verified && source_verified);
    costs.add("verify", verify);
    costs.add(
        "mem.peak",
        Cost {
            bytes: ((registry.base.len() * 2 + 3) * 8) as u64,
            ..Cost::default()
        },
    );
    json!({
        "arm": "A6(i) scalar-homomorphism known-answer smoke",
        "model": "scalar homomorphism [5], Phi_hat = id",
        "known_answer_fixture": true,
        "native_isogeny": false,
        "degree": degree,
        "status": "KNOWN-ANSWER FIXTURE",
        "gate_outcome": "none",
        "scope": "no destination-side solve; L4 instance only; registered 2/3-isogeny certificate not exercised",
        "generator_order_verified": true,
        "homomorphism_pairs_verified": 64,
        "pairing_check": "SKIPPED: no rational ell-torsion pairing fixture; vacuous for this scalar fixture",
        "source_base_width": registry.base.len(),
        "destination_base_width": transported_base.len(),
        "same_labels_preserved": true,
        "target_index": 0,
        "public_planted_log": x,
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

fn cost_from_field_ops(ops: OperationCount) -> Cost {
    // CountedField::inverse charges its Fermat exponentiation directly into
    // `ops.multiplications`, so we leave `inv = 0` here to obey Rule 2
    // (never double-count inversion exponentiation).
    Cost {
        mul: ops.multiplications,
        sqr: 0,
        add: ops.additions + ops.subtractions,
        inv: 0,
        lmul: 0,
        wop: ops.probes + ops.rejected_probes,
        gop: ops.group_additions + ops.group_doubles,
        bytes: 0,
    }
}

/// Generic deterministic r-adding Pollard rho (B3, r = 32) over any prime-order
/// cyclic group `<g>` of order `ell`, accepting coordinate-only `(g, h)` with
/// zero access to the secret scalar. Full cold cost is charged to `CostBook`.
fn rho_solve_generic<E, AddFn, NegFn, MulFn, KeyFn>(
    ell: u64,
    g: E,
    h: E,
    seed_label: &str,
    use_neg_orbit: bool,
    mut add_fn: AddFn,
    mut neg_fn: NegFn,
    mut mul_fn: MulFn,
    mut key_fn: KeyFn,
) -> (u64, bool, u64, CostBook)
where
    E: Clone + PartialEq,
    AddFn: FnMut(&E, &E, &mut Cost) -> E,
    NegFn: FnMut(&E, &mut Cost) -> E,
    MulFn: FnMut(u64, &E, &mut Cost) -> E,
    KeyFn: FnMut(&E) -> u64,
{
    const R: usize = 32;
    let mut costs = CostBook::new();
    let mut setup = Cost::default();
    let mut stream = rng(seed_label);
    let mut step_a = Vec::with_capacity(R);
    let mut step_b = Vec::with_capacity(R);
    let mut step_pts = Vec::with_capacity(R);
    for _ in 0..R {
        let a = uniform_nonzero(&mut stream, ell);
        let b = uniform_nonzero(&mut stream, ell);
        let ga = mul_fn(a, &g, &mut setup);
        let hb = mul_fn(b, &h, &mut setup);
        let pt = add_fn(&ga, &hb, &mut setup);
        step_a.push(a);
        step_b.push(b);
        step_pts.push(pt);
    }
    costs.add("setup", setup);

    // Deterministic start and table-based collision detection (exact DP mask = 0 at pilot sizes).
    let mut seen: BTreeMap<u64, (E, u64, u64)> = BTreeMap::new();
    let mut probe_cost = Cost::default();
    let mut la_cost = Cost::default();
    let mut verify_cost = Cost::default();
    let mut steps = 0u64;
    let mut recovered = None;

    for restart in 0..8u64 {
        let mut a = uniform_nonzero(&mut stream, ell);
        let mut b = uniform_nonzero(&mut stream, ell);
        let ga = mul_fn(a, &g, &mut probe_cost);
        let hb = mul_fn(b, &h, &mut probe_cost);
        let mut cur = add_fn(&ga, &hb, &mut probe_cost);

        let max_steps = (8.0 * (ell as f64).sqrt()).ceil() as u64 + 64;
        for _ in 0..max_steps {
            let (canon_pt, sign) = if use_neg_orbit {
                let neg_pt = neg_fn(&cur, &mut probe_cost);
                let k1 = key_fn(&cur);
                let k2 = key_fn(&neg_pt);
                probe_cost.wop += 1;
                if k2 < k1 {
                    (neg_pt, true)
                } else {
                    (cur.clone(), false)
                }
            } else {
                (cur.clone(), false)
            };
            let eff_a = if sign { sub_mod(0, a, ell) } else { a };
            let eff_b = if sign { sub_mod(0, b, ell) } else { b };
            let k = key_fn(&canon_pt);
            probe_cost.wop += 1;
            if let Some((prev_pt, pa, pb)) = seen.get(&k) {
                if *prev_pt == canon_pt && eff_b != *pb {
                    let da = sub_mod(*pa, eff_a, ell);
                    let db = sub_mod(eff_b, *pb, ell);
                    let inv_db = inv_mod(db, ell);
                    let cand = mul_scalar_mod(da, inv_db, ell);
                    la_cost.lmul += 2;
                    la_cost.add += 2;
                    la_cost.wop += 1;
                    let check = mul_fn(cand, &g, &mut verify_cost);
                    if check == h {
                        recovered = Some(cand);
                        break;
                    }
                }
            } else {
                seen.insert(k, (canon_pt.clone(), eff_a, eff_b));
            }

            let idx = (k as usize) % R;
            cur = add_fn(&canon_pt, &step_pts[idx], &mut probe_cost);
            a = add_mod(eff_a, step_a[idx], ell);
            b = add_mod(eff_b, step_b[idx], ell);
            probe_cost.add += 2;
            steps += 1;
        }
        if recovered.is_some() || restart == 7 {
            break;
        }
    }

    costs.add("probe.accepted", probe_cost);
    costs.add("la", la_cost);
    costs.add("verify", verify_cost);
    costs.add(
        "mem.peak",
        Cost {
            bytes: ((seen.len() * 3 + R * 3) * 8) as u64,
            ..Cost::default()
        },
    );
    let x = recovered.expect("pilot rho must recover coordinate-only target");
    (x, true, steps, costs)
}

fn run_c0_pin() -> Value {
    let pin = C0PinSpec::DEC14_PIN;
    let mut cells = Vec::new();
    let mut all_within_tol = true;
    for &(m, t) in &[(2usize, 4usize), (4, 4), (6, 4), (8, 4)] {
        let mut field = CountedField::new(pin.k1_p).expect("K1 prime");
        let size = 1u64 << t;
        let gen = field.pow(7, (pin.k1_p - 1) / size);
        let mut poly = vec![1u64];
        let mut r = gen;
        for _ in 0..m {
            let neg_r = field.neg(r);
            let mut next = vec![0u64; poly.len() + 1];
            for (i, &c) in poly.iter().enumerate() {
                let prod = field.mul(c, neg_r);
                next[i] = field.add(next[i], prod);
                next[i + 1] = field.add(next[i + 1], c);
            }
            poly = next;
            r = field.mul(r, gen);
        }
        let (sat_ok, muls_sat) = dense_graeffe_membership_check(&mut field, &poly, t, 1);
        let mut perturbed = poly.clone();
        perturbed[0] = field.add(perturbed[0], 1);
        let (unsat_ok, muls_unsat) = dense_graeffe_membership_check(&mut field, &perturbed, t, 1);
        let expected = C0PinSpec::expected_graeffe_muls(m as u64, t as u64);
        let diff_sat = muls_sat.abs_diff(expected);
        let diff_unsat = muls_unsat.abs_diff(expected);
        let pass = sat_ok
            && !unsat_ok
            && diff_sat <= pin.discrete_count_tolerance
            && diff_unsat <= pin.discrete_count_tolerance;
        all_within_tol &= pass;
        cells.push(json!({
            "instance": "K1",
            "p": pin.k1_p,
            "m": m,
            "t": t,
            "sat_accepted": sat_ok,
            "perturbed_rejected": !unsat_ok,
            "measured_muls": muls_sat,
            "expected_muls": expected,
            "within_tolerance": pass,
        }));
    }
    json!({
        "arm": "C0",
        "status": if all_within_tol { "PIN-REPLAY-OK" } else { "PIN-FAIL" },
        "study": pin.study,
        "merge_commit": pin.merge_commit,
        "finisher_commit": pin.finisher_commit,
        "seeds_root_sha256": pin.seeds_root_sha256,
        "comparator": pin.comparator,
        "discrete_count_tolerance": pin.discrete_count_tolerance,
        "cells": cells,
        "scope": "Dec-14 C0 pin metadata and K1 dense Graeffe formula replay verified; full F1 k in {40..64} plain-base IC replay remains blocked pending u128/Stage-3 F1 IC",
    })
}

fn count_ec_fp_order(p: u64, a: u64, b: u64) -> u64 {
    let mut f = CountedField::new(p).expect("prime");
    let curve = ShortWeierstrass::new(&mut f, a, b).expect("nonsingular");
    let mut count = 1u64;
    for x in 0..p {
        let rhs = curve.rhs(&mut f, x).expect("rhs");
        if rhs == 0 {
            count += 1;
        } else if f.sqrt(rhs).is_some() {
            count += 2;
        }
    }
    count
}

fn largest_prime_factor(mut n: u64) -> u64 {
    let mut best = 1;
    let mut d = 2;
    while d * d <= n {
        while n.is_multiple_of(d) {
            best = d;
            n /= d;
        }
        d += 1;
    }
    if n > 1 {
        best = n;
    }
    best
}

fn find_ec_generator(
    field: &mut CountedField,
    curve: ShortWeierstrass,
    order: u64,
    ell: u64,
) -> Point {
    let cofactor = order / ell;
    for x in 0..curve.modulus {
        let rhs = curve.rhs(field, x).expect("rhs");
        if let Some(y) = field.sqrt(rhs) {
            let pt = Point::Affine { x, y };
            let g = curve.scalar_mul(field, cofactor, pt).expect("cofactor");
            if g != Point::Infinity {
                assert_eq!(
                    curve.scalar_mul(field, ell, g).expect("order"),
                    Point::Infinity
                );
                return g;
            }
        }
    }
    panic!("no prime-order generator found");
}

fn run_a3_controls() -> Value {
    // 1. A3-F3T: trace-zero level on subfield curve E/F_13 lifted to F_{13^3}
    let q = 13u64;
    let mut base_f = CountedField::new(q).expect("q=13");
    let ext = Fp3Field::new(&mut base_f, 2).expect("F_{13^3}");
    // Deterministically pick smallest b >= 1 with nonsingular E: y^2 = x^3 + x + b
    // such that ell || #E(F_{q^3}), ell > 30, ell does not divide #E(F_q).
    let (f3t_b, n1, n3, f3t_ell) = (1..q)
        .find_map(|b| {
            let mut f = CountedField::new(q).ok()?;
            ShortWeierstrass::new(&mut f, 1, b).ok()?;
            let n1 = count_ec_fp_order(q, 1, b) as i64;
            let t1 = (q as i64) + 1 - n1;
            let t3 = t1 * t1 * t1 - 3 * (q as i64) * t1;
            let n3 = ((q * q * q) as i64 + 1 - t3) as u64;
            let n1_u = n1 as u64;
            let ratio = n3 / n1_u;
            let ell = largest_prime_factor(ratio);
            if ell > 30 && !n1_u.is_multiple_of(ell) && !(n3 / ell).is_multiple_of(ell) {
                Some((b, n1_u, n3, ell))
            } else {
                None
            }
        })
        .expect("F3T curve over F_{13^3}");

    let mut f3t_field = CountedField::new(q).expect("q=13");
    let f3t_curve = EllipticCurveFp3::new(
        &mut f3t_field,
        ext,
        Fp3Elem::from_base(1),
        Fp3Elem::from_base(f3t_b),
    )
    .expect("F3T curve");
    // Find a generator g in ker(Tr) of exact order f3t_ell
    let f3t_cof = n3 / f3t_ell;
    let mut f3t_g = PointFp3::Infinity;
    'search_g: for c0 in 0..q {
        for c1 in 1..q {
            let x = Fp3Elem([c0, c1, 0]);
            let rhs = f3t_curve.rhs(&mut f3t_field, x);
            // Check if rhs is a square in F_{q^3}: since q^3 = 2197, scan y = rhs^((q^3-1)/2) == 1
            // and use Cipolla/brute-force over small c2 for pilot clarity, or check y^2 == rhs directly
            let mut pwr = Fp3Elem::ONE;
            let mut bpow = rhs;
            let mut e = (q * q * q - 1) / 2;
            while e != 0 {
                if e & 1 == 1 {
                    pwr = ext.mul(&mut f3t_field, pwr, bpow);
                }
                bpow = ext.square(&mut f3t_field, bpow);
                e >>= 1;
            }
            if pwr != Fp3Elem::ONE {
                continue;
            }
            // Find y via Tonelli in F_{q^3}: q^3 - 1 = 2196 = 4 * 549, s = 2
            let mut y_opt = None;
            let mut z_nqr = Fp3Elem([1, 1, 0]);
            for k in 0..q {
                let cand = Fp3Elem([k, 1, 1]);
                let mut acc = Fp3Elem::ONE;
                let mut bp = cand;
                let mut ee = (q * q * q - 1) / 2;
                while ee != 0 {
                    if ee & 1 == 1 {
                        acc = ext.mul(&mut f3t_field, acc, bp);
                    }
                    bp = ext.square(&mut f3t_field, bp);
                    ee >>= 1;
                }
                if acc != Fp3Elem::ONE && !cand.is_zero() {
                    z_nqr = cand;
                    break;
                }
            }
            // Tonelli-Shanks in F_{q^3}
            let pow3 = |ff: &mut CountedField, mut base: Fp3Elem, mut exp: u64| {
                let mut acc = Fp3Elem::ONE;
                while exp != 0 {
                    if exp & 1 == 1 {
                        acc = ext.mul(ff, acc, base);
                    }
                    base = ext.square(ff, base);
                    exp >>= 1;
                }
                acc
            };
            let mut qq = q * q * q - 1;
            let mut s = qq.trailing_zeros();
            qq >>= s;
            let mut c = pow3(&mut f3t_field, z_nqr, qq);
            let mut t = pow3(&mut f3t_field, rhs, qq);
            let mut root = pow3(&mut f3t_field, rhs, qq.div_ceil(2));
            let mut ok = true;
            while t != Fp3Elem::ONE {
                let mut i = 0;
                let mut t2 = t;
                while t2 != Fp3Elem::ONE {
                    t2 = ext.square(&mut f3t_field, t2);
                    i += 1;
                    if i >= s {
                        ok = false;
                        break;
                    }
                }
                if !ok {
                    break;
                }
                let b_step = pow3(&mut f3t_field, c, 1u64 << (s - i - 1));
                s = i;
                c = ext.square(&mut f3t_field, b_step);
                t = ext.mul(&mut f3t_field, t, c);
                root = ext.mul(&mut f3t_field, root, b_step);
            }
            if ok && ext.square(&mut f3t_field, root) == rhs {
                y_opt = Some(root);
            }
            if let Some(y) = y_opt {
                let pt = PointFp3::Affine { x, y };
                let g_cand = f3t_curve
                    .scalar_mul(&mut f3t_field, f3t_cof, pt)
                    .expect("cof");
                if g_cand != PointFp3::Infinity {
                    assert_eq!(
                        f3t_curve
                            .scalar_mul(&mut f3t_field, f3t_ell, g_cand)
                            .expect("ord"),
                        PointFp3::Infinity
                    );
                    f3t_g = g_cand;
                    break 'search_g;
                }
            }
        }
    }
    assert_ne!(f3t_g, PointFp3::Infinity);
    let _ = f3t_field.take_ops();
    let mut f3t_off = CostBook::new();
    let mut f3t_on = CostBook::new();
    let mut stream = rng("tune/F3T/pilot/A3/trace-probes");
    let mut f3t_acc = 0u64;
    let mut f3t_rej = 0u64;
    let mut f3t_nonid = 0u64;
    for _ in 0..32 {
        let a = uniform_nonzero(&mut stream, f3t_ell);
        let z = f3t_curve
            .scalar_mul(&mut f3t_field, a, f3t_g)
            .expect("probe");
        let gen_cost = cost_from_field_ops(f3t_field.take_ops());
        f3t_nonid += u64::from(z != PointFp3::Infinity);
        f3t_off.add("probe.accepted", gen_cost);

        let tr = f3t_curve.trace(&mut f3t_field, z).expect("trace");
        let tr_cost = cost_from_field_ops(f3t_field.take_ops());
        if tr == PointFp3::Infinity {
            f3t_acc += 1;
            f3t_on.add("probe.accepted", gen_cost);
            f3t_on.add("probe.accepted", tr_cost);
        } else {
            f3t_rej += 1;
            f3t_on.add("probe.rejected", gen_cost);
            f3t_on.add("probe.rejected", tr_cost);
        }
    }
    assert_eq!(f3t_acc, 32);
    assert_eq!(f3t_rej, 0);

    // 2. A3-F4: certified isogeny-subgroup level (depth 2, deg 6) on E/F_p
    let p_f4 = 1009u64; // p = 1 mod 12 so rational 2- and 3-torsion exist easily
    let mut f4_field = CountedField::new(p_f4).expect("p=1009");
    let (f4_curve, f4_order, f4_ell, f4_chain) = (1..200u64)
        .find_map(|b| {
            let mut ff = CountedField::new(p_f4).ok()?;
            let c = ShortWeierstrass::new(&mut ff, 0, b).ok()?;
            let ord = count_ec_fp_order(p_f4, 0, b);
            let ell = largest_prime_factor(ord);
            if ell <= 40 || (ord / ell).is_multiple_of(ell) || !ord.is_multiple_of(6) {
                return None;
            }
            let two_roots = find_rational_two_torsion(&mut ff, c).ok()?;
            let r2 = *two_roots.first()?;
            let s1 = TwoIsogenyCertificate::new(&mut ff, c, r2).ok()?;
            let three_pts = find_rational_three_torsion(&mut ff, s1.destination).ok()?;
            let t3 = *three_pts.first()?;
            let s2 = ThreeIsogenyCertificate::new(&mut ff, s1.destination, t3).ok()?;
            let ch = IsogenyChain::new(&mut ff, vec![IsogenyStep::Deg2(s1), IsogenyStep::Deg3(s2)])
                .ok()?;
            Some((c, ord, ell, ch))
        })
        .expect("F4 curve with depth-2 deg-6 isogeny chain");
    let f4_g = find_ec_generator(&mut f4_field, f4_curve, f4_order, f4_ell);
    let _ = f4_field.take_ops();
    let mut f4_on = CostBook::new();
    let mut stream4 = rng("tune/F4/pilot/A3/isogeny-probes");
    let mut f4_acc = 0u64;
    let mut f4_rej = 0u64;
    let mut f4_nonid = 0u64;
    for _ in 0..32 {
        let a = uniform_nonzero(&mut stream4, f4_ell);
        let z = f4_curve.scalar_mul(&mut f4_field, a, f4_g).expect("probe");
        let gen_cost = cost_from_field_ops(f4_field.take_ops());
        f4_nonid += u64::from(z != Point::Infinity);
        let mapped = f4_chain.map(&mut f4_field, z).expect("velu");
        let iso_cost = cost_from_field_ops(f4_field.take_ops());
        if mapped == Point::Infinity {
            f4_acc += 1;
            f4_on.add("probe.accepted", gen_cost);
            f4_on.add("probe.accepted", iso_cost);
        } else {
            f4_rej += 1;
            f4_on.add("probe.rejected", gen_cost);
            f4_on.add("probe.rejected", iso_cost);
        }
    }
    assert_eq!(f4_acc, 0);
    assert_eq!(f4_rej, 32);

    json!({
        "arm": "A3",
        "status": "PILOT-CONTROL-OK",
        "inversion_accounting": "CountedField::inverse charges Fermat muls into mul; inv is not double-charged",
        "f3t_trace_zero": {
            "q": q,
            "curve_b": f3t_b,
            "order_fq": n1,
            "order_fq3": n3,
            "ell": f3t_ell,
            "nonidentity_probes": f3t_nonid,
            "accepted": f3t_acc,
            "rejected": f3t_rej,
            "cost_off_scaled_10": f3t_off.total().cost_scaled_10(),
            "cost_on_scaled_10": f3t_on.total().cost_scaled_10(),
        },
        "f4_isogeny_subgroup": {
            "p": p_f4,
            "curve_a": f4_curve.a,
            "curve_b": f4_curve.b,
            "order": f4_order,
            "ell": f4_ell,
            "chain_degree": f4_chain.degree,
            "nonidentity_probes": f4_nonid,
            "accepted": f4_acc,
            "rejected": f4_rej,
            "cost_on_scaled_10": f4_on.total().cost_scaled_10(),
        },
    })
}

/// Exact genus-2 Jacobian order via Weil's formula `#J(C) = (N_1^2 + N_2)/2 - q`.
fn genus2_jacobian_order(q: u64, f_coeffs: &[u64]) -> u64 {
    let mut field = CountedField::new(q).expect("prime");
    let f = PolyFp::from_coeffs(&field, f_coeffs.to_vec());
    let mut n1 = 1u64; // P_inf
    for x in 0..q {
        let val = f.eval(&mut field, x);
        if val == 0 {
            n1 += 1;
        } else if field.sqrt(val).is_some() {
            n1 += 2;
        }
    }
    // Count points over F_{q^2} = F_q[w]/(w^2 - d)
    let d = (2..q)
        .find(|&c| field.pow(c, (q - 1) / 2) == q - 1)
        .expect("nqr");
    let add2 = |a: (u64, u64), b: (u64, u64)| ((a.0 + b.0) % q, (a.1 + b.1) % q);
    let mul2 = |a: (u64, u64), b: (u64, u64)| {
        let r0 = (u128::from(a.0) * u128::from(b.0)
            + u128::from(d) * u128::from(a.1) * u128::from(b.1))
            % u128::from(q);
        let r1 = (u128::from(a.0) * u128::from(b.1) + u128::from(a.1) * u128::from(b.0))
            % u128::from(q);
        (r0 as u64, r1 as u64)
    };
    let mut n2 = 1u64; // P_inf
    for x0 in 0..q {
        for x1 in 0..q {
            let x = (x0, x1);
            let mut val = (0u64, 0u64);
            for &c in f.coeffs.iter().rev() {
                val = add2(mul2(val, x), (c, 0));
            }
            if val == (0, 0) {
                n2 += 1;
            } else {
                // val is a square in F_{q^2} iff its norm N(val) = val.0^2 - d*val.1^2 is a square in F_q
                let nrm = sub_mod(
                    mul_mod(val.0, val.0, q),
                    mul_mod(d, mul_mod(val.1, val.1, q), q),
                    q,
                );
                if nrm == 0 || pow_mod(nrm, (q - 1) / 2, q) == 1 {
                    n2 += 2;
                }
            }
        }
    }
    (n1 * n1 + n2) / 2 - q
}

fn find_f2_pilot_instance(q: u64) -> (HyperellipticCurve, u64, u64, MumfordDivisor, Vec<(u64, u64)>) {
    for c0 in 1..q {
        let coeffs = vec![c0, 2, 0, 1, 0, 1];
        let mut f = CountedField::new(q).expect("prime");
        let Ok(curve) = HyperellipticCurve::new(&mut f, 2, coeffs.clone()) else {
            continue;
        };
        let order = genus2_jacobian_order(q, &coeffs);
        let ell = largest_prime_factor(order);
        let cof = order / ell;
        if ell < q || cof > 16 || cof.is_multiple_of(ell) {
            continue;
        }
        // Collect affine degree-1 places with canonical y > 0 (excluding 2-torsion y=0 and opposites)
        let mut places = Vec::new();
        for x in 0..q {
            let rhs = curve.f.eval(&mut f, x);
            if let Some(y) = f.sqrt(rhs) {
                if y != 0 {
                    places.push((x, y));
                }
            }
        }
        if places.len() < 8 {
            continue;
        }
        // Find generator g = [cof]D of exact order ell
        for &(x, y) in &places {
            let pt = curve.from_point(&mut f, x, y).expect("pt");
            let g = curve.scalar_mul(&mut f, cof, &pt).expect("cof");
            if g != curve.identity() {
                assert_eq!(curve.scalar_mul(&mut f, ell, &g).expect("ord"), curve.identity());
                return (curve, order, ell, g, places);
            }
        }
    }
    panic!("no F2 pilot curve found for q={q}");
}

/// Solves a 2x4 homogeneous linear system over F_q and returns two independent
/// basis vectors `(v0, v1)` for the 2-dimensional pencil space (or `None` if rank < 2).
fn pencil_basis_2x4(field: &mut CountedField, r1: [u64; 4], r2: [u64; 4]) -> Option<([u64; 4], [u64; 4])> {
    let mut m = [r1, r2];
    let mut pivots = Vec::new();
    let mut row = 0;
    for col in 0..4 {
        let found = (row..2).find(|&r| m[r][col] != 0);
        let Some(p) = found else { continue };
        m.swap(row, p);
        let inv = field.inverse(m[row][col]).ok()?;
        for c in col..4 {
            m[row][c] = field.mul(m[row][c], inv);
        }
        for r in 0..2 {
            if r != row && m[r][col] != 0 {
                let fac = m[r][col];
                for c in col..4 {
                    let prod = field.mul(fac, m[row][c]);
                    m[r][c] = field.sub(m[r][c], prod);
                }
            }
        }
        pivots.push(col);
        row += 1;
        if row == 2 {
            break;
        }
    }
    if pivots.len() != 2 {
        return None;
    }
    let free: Vec<usize> = (0..4).filter(|c| !pivots.contains(c)).collect();
    let mut basis = [[0u64; 4]; 2];
    for (k, &fc) in free.iter().enumerate() {
        basis[k][fc] = 1;
        for (r, &pc) in pivots.iter().enumerate() {
            basis[k][pc] = field.neg(m[r][fc]);
        }
    }
    Some((basis[0], basis[1]))
}

fn run_a4_f2_pilot() -> Value {
    let q = 29u64;
    let (curve, order, ell, _g, places) = find_f2_pilot_instance(q);
    let b_len = 8usize.min(places.len());
    let base = &places[..b_len];
    let base_map: BTreeMap<u64, (usize, u64)> = base
        .iter()
        .enumerate()
        .map(|(idx, &(x, y))| (x, (idx, y)))
        .collect();
    let mut field = CountedField::new(q).expect("q");
    let base_divs: Vec<MumfordDivisor> = base
        .iter()
        .map(|&(x, y)| curve.from_point(&mut field, x, y).expect("div"))
        .collect();
    let _ = field.take_ops();

    let mut costs = CostBook::new();
    let mut total_projective_functions = 0u64;
    let mut excluded_lower_pole = 0u64;
    let mut excluded_repeated_zero = 0u64;
    let mut rejected_nonsplit = 0u64;
    let mut accepted_rows = 0u64;
    let mut verified_cantor_rows = 0u64;
    let mut seen_rows: BTreeSet<Vec<(usize, i8)>> = BTreeSet::new();

    for i in 0..b_len {
        for j in (i + 1)..b_len {
            let (x1, y1) = base[i];
            let (x2, y2) = base[j];
            let r1 = [1, x1, field.square(x1), y1];
            let r2 = [1, x2, field.square(x2), y2];
            let Some((v0, v1)) = pencil_basis_2x4(&mut field, r1, r2) else {
                continue;
            };
            costs.add("setup", cost_from_field_ops(field.take_ops()));

            // Enumerate all q + 1 projective functions [1:lambda] and [0:1] in the pencil
            for step in 0..=q {
                total_projective_functions += 1;
                let mut c = [0u64; 4];
                if step == q {
                    c = v1;
                } else {
                    for k in 0..4 {
                        let lv = field.mul(step, v1[k]);
                        c[k] = field.add(v0[k], lv);
                    }
                }
                // Exclude pole order < 5 (c[3] == 0)
                if c[3] == 0 {
                    excluded_lower_pole += 1;
                    costs.add("probe.rejected", cost_from_field_ops(field.take_ops()));
                    continue;
                }
                // Normalize c[3] = 1 so function is h(x) + y = 0, norm = h(x)^2 - f(x) (degree 5)
                let inv_c3 = field.inverse(c[3]).expect("nonzero c3");
                let h0 = field.mul(c[0], inv_c3);
                let h1 = field.mul(c[1], inv_c3);
                let h2 = field.mul(c[2], inv_c3);
                let h_poly = PolyFp::from_coeffs(&field, vec![h0, h1, h2]);
                let h2_poly = h_poly.mul(&mut field, &h_poly);
                let norm = h2_poly.sub(&mut field, &curve.f);
                let neg_x1 = field.neg(x1);
                let factor1 = PolyFp::from_coeffs(&field, vec![neg_x1, 1]);
                let neg_x2 = field.neg(x2);
                let factor2 = PolyFp::from_coeffs(&field, vec![neg_x2, 1]);
                let pair_poly = factor1.mul(&mut field, &factor2);
                let (res, rem) = norm.div_rem(&mut field, &pair_poly).expect("div");
                assert!(rem.is_zero(), "prescribed zeros must divide norm");
                let res_monic = res.monic(&mut field).expect("monic");
                if res_monic.degree() != Some(3) {
                    excluded_lower_pole += 1;
                    costs.add("probe.rejected", cost_from_field_ops(field.take_ops()));
                    continue;
                }
                // Exclude repeated zeros: gcd(res, res') != 1 or root in {x1, x2}
                let dres = res_monic.derivative(&mut field);
                let g = PolyFp::gcd(&mut field, &res_monic, &dres).expect("gcd");
                if g.degree() != Some(0)
                    || res_monic.eval(&mut field, x1) == 0
                    || res_monic.eval(&mut field, x2) == 0
                {
                    excluded_repeated_zero += 1;
                    costs.add("probe.rejected", cost_from_field_ops(field.take_ops()));
                    continue;
                }
                // Factor residual cubic over F_q and test splitting over B
                let roots = res_monic.roots_fp(&mut field).expect("roots");
                if roots.len() == 3 && roots.iter().all(|rx| base_map.contains_key(rx)) {
                    let mut row: Vec<(usize, i8)> = vec![(i, 1), (j, 1)];
                    for &rx in &roots {
                        let (idx, by) = base_map[&rx];
                        let h_rx = h_poly.eval(&mut field, rx);
                        let y_val = field.neg(h_rx);
                        let sign = if y_val == by { 1i8 } else { -1i8 };
                        row.push((idx, sign));
                    }
                    row.sort_unstable();
                    costs.add("probe.accepted", cost_from_field_ops(field.take_ops()));
                    if seen_rows.insert(row.clone()) {
                        accepted_rows += 1;
                        // Cantor soundness verification: sum sign * P_idx == O in J(C)
                        let mut acc = curve.identity();
                        for &(idx, sign) in &row {
                            let term = if sign > 0 {
                                base_divs[idx].clone()
                            } else {
                                curve.neg(&mut field, &base_divs[idx]).expect("neg")
                            };
                            acc = curve.add(&mut field, &acc, &term).expect("add");
                        }
                        assert_eq!(acc, curve.identity(), "A4 RR row must sum to O in J(C)");
                        verified_cantor_rows += 1;
                        costs.add("verify", cost_from_field_ops(field.take_ops()));
                    }
                } else {
                    rejected_nonsplit += 1;
                    costs.add("probe.rejected", cost_from_field_ops(field.take_ops()));
                }
            }
        }
    }

    json!({
        "arm": "A4",
        "presentation": "F2 (d=5, r=2), kappa_eff = 3",
        "status": "PILOT-OK",
        "q": q,
        "jacobian_order": order,
        "ell": ell,
        "base_width": b_len,
        "total_projective_functions": total_projective_functions,
        "excluded_lower_pole": excluded_lower_pole,
        "excluded_repeated_zero": excluded_repeated_zero,
        "rejected_nonsplit": rejected_nonsplit,
        "accepted_distinct_rows": accepted_rows,
        "verified_cantor_rows": verified_cantor_rows,
        "cost_total_scaled_10": costs.total().cost_scaled_10(),
        "scope": "pilot F2 (5,2) Riemann-Roch pencil enumeration with full exclusion and Cantor verification; toy size only",
    })
}

fn run_a6_native_velu_pilot() -> Value {
    let p = 1009u64;
    let mut field = CountedField::new(p).expect("p=1009");
    let (source, order, ell, chain) = (1..200u64)
        .find_map(|b| {
            let mut ff = CountedField::new(p).ok()?;
            let c = ShortWeierstrass::new(&mut ff, 0, b).ok()?;
            let ord = count_ec_fp_order(p, 0, b);
            let ell = largest_prime_factor(ord);
            if ell <= 40 || (ord / ell).is_multiple_of(ell) || !ord.is_multiple_of(6) {
                return None;
            }
            let two_roots = find_rational_two_torsion(&mut ff, c).ok()?;
            let r2 = *two_roots.first()?;
            let s1 = TwoIsogenyCertificate::new(&mut ff, c, r2).ok()?;
            let three_pts = find_rational_three_torsion(&mut ff, s1.destination).ok()?;
            let t3 = *three_pts.first()?;
            let s2 = ThreeIsogenyCertificate::new(&mut ff, s1.destination, t3).ok()?;
            let ch = IsogenyChain::new(&mut ff, vec![IsogenyStep::Deg2(s1), IsogenyStep::Deg3(s2)])
                .ok()?;
            Some((c, ord, ell, ch))
        })
        .expect("native Velu pilot curve");

    let g = find_ec_generator(&mut field, source, order, ell);
    let _ = field.take_ops();

    // Build explicit dual chain and full transport certificate
    let dual = chain.dual(&mut field).expect("dual chain");
    assert_eq!(gcd(chain.degree, ell), 1);
    let deg_inv = inv_mod(chain.degree % ell, ell);

    // Coordinate-only natural target h (T2 hash-to-group via try-and-increment + cofactor clear)
    let cof = order / ell;
    let mut t2_stream = rng("pilot/F4/A6/t2-target");
    let h = loop {
        let x = uniform_nonzero(&mut t2_stream, p);
        let rhs = source.rhs(&mut field, x).expect("rhs");
        if let Some(y) = field.sqrt(rhs) {
            let pt = source
                .scalar_mul(&mut field, cof, Point::Affine { x, y })
                .expect("cof");
            if pt != Point::Infinity {
                break pt;
            }
        }
    };
    let _ = field.take_ops();

    let mut transport_setup = Cost::default();
    let g_dest = chain.map(&mut field, g).expect("Phi(g)");
    let h_dest = chain.map(&mut field, h).expect("Phi(h)");
    assert_ne!(g_dest, Point::Infinity);
    assert_eq!(
        chain
            .destination()
            .scalar_mul(&mut field, ell, g_dest)
            .expect("[ell]g'"),
        Point::Infinity
    );
    // Verify Phi_hat(Phi(g)) == [deg]g and transported predicate M'(z') = M([deg^-1]Phi_hat(z'))
    let back_g = dual.map(&mut field, g_dest).expect("dual(g')");
    assert_eq!(back_g, source.scalar_mul(&mut field, chain.degree, g).expect("deg*g"));
    let back_h = dual.map(&mut field, h_dest).expect("dual(h')");
    assert_eq!(back_h, source.scalar_mul(&mut field, chain.degree, h).expect("deg*h"));
    let pullback_h = source.scalar_mul(&mut field, deg_inv, back_h).expect("pullback");
    assert_eq!(pullback_h, h, "transported predicate M'(h') = M(h) exact");
    transport_setup.add(cost_from_field_ops(field.take_ops()));

    let key_pt = |pt: &Point| match *pt {
        Point::Infinity => u64::MAX,
        Point::Affine { x, y } => (x << 32) ^ y,
    };

    // Destination-side solve on E' (coordinate-only, no access to scalar!)
    let dest_curve = chain.destination();
    let (x_dest, ok_dest, steps_dest, mut dest_costs) = rho_solve_generic(
        ell,
        g_dest,
        h_dest,
        "pilot/F4/A6/rho-dest",
        true,
        |a, b, cost| {
            let mut f = CountedField::new(p).unwrap();
            let out = dest_curve.add(&mut f, *a, *b).unwrap();
            cost.add(cost_from_field_ops(f.take_ops()));
            out
        },
        |a, cost| {
            let mut f = CountedField::new(p).unwrap();
            let out = dest_curve.neg(&mut f, *a).unwrap();
            cost.add(cost_from_field_ops(f.take_ops()));
            out
        },
        |k, a, cost| {
            let mut f = CountedField::new(p).unwrap();
            let out = dest_curve.scalar_mul(&mut f, k, *a).unwrap();
            cost.add(cost_from_field_ops(f.take_ops()));
            out
        },
        key_pt,
    );
    // Pull back x_dest to source group E and verify [x_dest]g == h in source group!
    let mut pb_verify = Cost::default();
    let mut vf = CountedField::new(p).unwrap();
    let source_check = source.scalar_mul(&mut vf, x_dest, g).unwrap() == h;
    pb_verify.add(cost_from_field_ops(vf.take_ops()));
    assert!(ok_dest && source_check);
    dest_costs.add("setup", transport_setup);
    dest_costs.add("verify", pb_verify);

    // Matched source-side solve on E directly (same target h)
    let (x_src, ok_src, steps_src, src_costs) = rho_solve_generic(
        ell,
        g,
        h,
        "pilot/F4/A6/rho-src",
        true,
        |a, b, cost| {
            let mut f = CountedField::new(p).unwrap();
            let out = source.add(&mut f, *a, *b).unwrap();
            cost.add(cost_from_field_ops(f.take_ops()));
            out
        },
        |a, cost| {
            let mut f = CountedField::new(p).unwrap();
            let out = source.neg(&mut f, *a).unwrap();
            cost.add(cost_from_field_ops(f.take_ops()));
            out
        },
        |k, a, cost| {
            let mut f = CountedField::new(p).unwrap();
            let out = source.scalar_mul(&mut f, k, *a).unwrap();
            cost.add(cost_from_field_ops(f.take_ops()));
            out
        },
        key_pt,
    );
    assert!(ok_src && x_src == x_dest);

    json!({
        "arm": "A6(i)-native-velu-pilot",
        "status": "PILOT-COMPLETE",
        "p": p,
        "source_curve": {"a": source.a, "b": source.b},
        "destination_curve": {"a": dest_curve.a, "b": dest_curve.b},
        "chain_steps": chain.steps.len(),
        "chain_degree": chain.degree,
        "dual_verified": true,
        "ell": ell,
        "recovered_x_source": x_src,
        "recovered_x_destination": x_dest,
        "identical_x": x_src == x_dest,
        "source_group_verified": source_check,
        "steps_source_rho": steps_src,
        "steps_dest_rho": steps_dest,
        "source_total_cost_scaled_10": src_costs.total().cost_scaled_10(),
        "transported_total_cost_scaled_10": dest_costs.total().cost_scaled_10(),
        "transport_setup_cost_scaled_10": transport_setup.cost_scaled_10(),
        "scope": "native 2/3-isogeny chain with explicit dual and destination-side B3 solve + source pullback; toy p=1009 only",
    })
}

fn run_f1_f5_pilot_ladders() -> Value {
    // F1 pilot: safe-prime p = 2*ell + 1, ell in {509, 1019}
    let mut f1_rows = Vec::new();
    for &ell in &[509u64, 1019] {
        let p = 2 * ell + 1;
        let g = (2..p)
            .map(|c| pow_mod(c, 2, p))
            .find(|&v| v != 1 && pow_mod(v, ell, p) == 1)
            .expect("F1 gen");
        let mut s = rng(&format!("pilot/F1/{ell}/t2"));
        let h_raw = uniform_nonzero(&mut s, p);
        let h = pow_mod(h_raw, 2, p); // T2 cofactor-cleared
        let (x, ok, steps, costs) = rho_solve_generic(
            ell,
            g,
            h,
            &format!("pilot/F1/{ell}/rho"),
            false,
            |a, b, c| {
                c.mul += 1;
                c.gop += 1;
                mul_mod(*a, *b, p)
            },
            |a, c| {
                c.wop += 1;
                inv_mod(*a, p)
            },
            |k, a, c| counted_pow(*a, k, p, c),
            |a| *a,
        );
        assert!(ok && pow_mod(g, x, p) == h);
        f1_rows.push(json!({
            "p": p,
            "ell": ell,
            "target_type": "T2",
            "verified": true,
            "rho_steps": steps,
            "rho_cost_scaled_10": costs.total().cost_scaled_10(),
        }));
    }

    // F2 pilot: genus-2 J(C)/F_q for q in {29, 43} with matched B3 rho (plain vs G2)
    let mut f2_rows = Vec::new();
    for &q in &[29u64, 43] {
        let (curve, order, ell, g, places) = find_f2_pilot_instance(q);
        let cof = order / ell;
        let mut f = CountedField::new(q).unwrap();
        let h_pt = curve
            .from_point(&mut f, places[places.len() - 1].0, places[places.len() - 1].1)
            .unwrap();
        let h = curve.scalar_mul(&mut f, cof, &h_pt).unwrap();
        assert_ne!(h, curve.identity());
        let key_div = |d: &MumfordDivisor| {
            let mut acc = 0u64;
            for &c in &d.u {
                acc = acc.wrapping_mul(131).wrapping_add(c);
            }
            for &c in &d.v {
                acc = acc.wrapping_mul(257).wrapping_add(c);
            }
            acc
        };
        let (x_plain, ok_p, steps_p, cost_p) = rho_solve_generic(
            ell,
            g.clone(),
            h.clone(),
            &format!("pilot/F2/{q}/rho-plain"),
            false,
            |a, b, cost| {
                let mut ff = CountedField::new(q).unwrap();
                let out = curve.add(&mut ff, a, b).unwrap();
                cost.add(cost_from_field_ops(ff.take_ops()));
                out
            },
            |a, cost| {
                let mut ff = CountedField::new(q).unwrap();
                let out = curve.neg(&mut ff, a).unwrap();
                cost.add(cost_from_field_ops(ff.take_ops()));
                out
            },
            |k, a, cost| {
                let mut ff = CountedField::new(q).unwrap();
                let out = curve.scalar_mul(&mut ff, k, a).unwrap();
                cost.add(cost_from_field_ops(ff.take_ops()));
                out
            },
            key_div,
        );
        let (x_g2, ok_g2, steps_g2, cost_g2) = rho_solve_generic(
            ell,
            g.clone(),
            h.clone(),
            &format!("pilot/F2/{q}/rho-g2"),
            true,
            |a, b, cost| {
                let mut ff = CountedField::new(q).unwrap();
                let out = curve.add(&mut ff, a, b).unwrap();
                cost.add(cost_from_field_ops(ff.take_ops()));
                out
            },
            |a, cost| {
                let mut ff = CountedField::new(q).unwrap();
                let out = curve.neg(&mut ff, a).unwrap();
                cost.add(cost_from_field_ops(ff.take_ops()));
                out
            },
            |k, a, cost| {
                let mut ff = CountedField::new(q).unwrap();
                let out = curve.scalar_mul(&mut ff, k, a).unwrap();
                cost.add(cost_from_field_ops(ff.take_ops()));
                out
            },
            key_div,
        );
        assert!(ok_p && ok_g2 && x_plain == x_g2);
        f2_rows.push(json!({
            "q": q,
            "order": order,
            "ell": ell,
            "verified": true,
            "rho_plain_steps": steps_p,
            "rho_plain_cost_scaled_10": cost_p.total().cost_scaled_10(),
            "rho_g2_steps": steps_g2,
            "rho_g2_cost_scaled_10": cost_g2.total().cost_scaled_10(),
        }));
    }

    // F4 pilot: prime-field E/F_p (j=0 p=1009, j=1728 p=1013) plain vs G2 rho
    let mut f4_rows = Vec::new();
    for &(label, p, a, b) in &[("j0", 1009u64, 0u64, 1u64), ("j1728", 1013u64, 1u64, 0u64)] {
        let mut f = CountedField::new(p).unwrap();
        let curve = ShortWeierstrass::new(&mut f, a, b).unwrap();
        let order = count_ec_fp_order(p, a, b);
        let ell = largest_prime_factor(order);
        let g = find_ec_generator(&mut f, curve, order, ell);
        let cof = order / ell;
        let mut st = rng(&format!("pilot/F4/{label}/t2"));
        let h = loop {
            let x = uniform_nonzero(&mut st, p);
            let rhs = curve.rhs(&mut f, x).unwrap();
            if let Some(y) = f.sqrt(rhs) {
                let pt = curve.scalar_mul(&mut f, cof, Point::Affine { x, y }).unwrap();
                if pt != Point::Infinity {
                    break pt;
                }
            }
        };
        let key_pt = |pt: &Point| match *pt {
            Point::Infinity => u64::MAX,
            Point::Affine { x, y } => (x << 32) ^ y,
        };
        let (xp, okp, sp, cp) = rho_solve_generic(
            ell,
            g,
            h,
            &format!("pilot/F4/{label}/rho-plain"),
            false,
            |u, v, cost| {
                let mut ff = CountedField::new(p).unwrap();
                let out = curve.add(&mut ff, *u, *v).unwrap();
                cost.add(cost_from_field_ops(ff.take_ops()));
                out
            },
            |u, cost| {
                let mut ff = CountedField::new(p).unwrap();
                let out = curve.neg(&mut ff, *u).unwrap();
                cost.add(cost_from_field_ops(ff.take_ops()));
                out
            },
            |k, u, cost| {
                let mut ff = CountedField::new(p).unwrap();
                let out = curve.scalar_mul(&mut ff, k, *u).unwrap();
                cost.add(cost_from_field_ops(ff.take_ops()));
                out
            },
            key_pt,
        );
        let (xg, okg, sg, cg) = rho_solve_generic(
            ell,
            g,
            h,
            &format!("pilot/F4/{label}/rho-g2"),
            true,
            |u, v, cost| {
                let mut ff = CountedField::new(p).unwrap();
                let out = curve.add(&mut ff, *u, *v).unwrap();
                cost.add(cost_from_field_ops(ff.take_ops()));
                out
            },
            |u, cost| {
                let mut ff = CountedField::new(p).unwrap();
                let out = curve.neg(&mut ff, *u).unwrap();
                cost.add(cost_from_field_ops(ff.take_ops()));
                out
            },
            |k, u, cost| {
                let mut ff = CountedField::new(p).unwrap();
                let out = curve.scalar_mul(&mut ff, k, *u).unwrap();
                cost.add(cost_from_field_ops(ff.take_ops()));
                out
            },
            key_pt,
        );
        assert!(okp && okg && xp == xg);
        f4_rows.push(json!({
            "label": label,
            "p": p,
            "order": order,
            "ell": ell,
            "verified": true,
            "rho_plain_steps": sp,
            "rho_plain_cost_scaled_10": cp.total().cost_scaled_10(),
            "rho_g2_steps": sg,
            "rho_g2_cost_scaled_10": cg.total().cost_scaled_10(),
        }));
    }

    // F5 pilot: genus-3 J(C)/F_13, y^2 = x^7 + x + 1, exact prime subgroup via Cantor + matched B3 rho
    let q5 = 13u64;
    let mut f5 = CountedField::new(q5).unwrap();
    let c5 = HyperellipticCurve::new(&mut f5, 3, vec![1, 1, 0, 0, 0, 0, 0, 1]).unwrap();
    let base_pt5 = c5.from_point(&mut f5, 0, 1).unwrap();
    // Compute exact order of base_pt5 in J(C) directly by small BSGS (order <= (sqrt(11)+1)^6 < 16000)
    let mut cur5 = c5.identity();
    let mut ord5 = 0u64;
    for k in 1..=20_000u64 {
        cur5 = c5.add(&mut f5, &cur5, &base_pt5).unwrap();
        if cur5 == c5.identity() {
            ord5 = k;
            break;
        }
    }
    let ell5 = largest_prime_factor(ord5);
    let g5 = c5.scalar_mul(&mut f5, ord5 / ell5, &base_pt5).unwrap();
    assert_ne!(g5, c5.identity());
    let mut s5 = rng("pilot/F5/11/t1");
    let x5_true = uniform_nonzero(&mut s5, ell5);
    let h5 = c5.scalar_mul(&mut f5, x5_true, &g5).unwrap();
    let key_div5 = |d: &MumfordDivisor| {
        let mut acc = 0u64;
        for &c in &d.u {
            acc = acc.wrapping_mul(131).wrapping_add(c);
        }
        for &c in &d.v {
            acc = acc.wrapping_mul(257).wrapping_add(c);
        }
        acc
    };
    let (x5_rec, ok5, steps5, cost5) = rho_solve_generic(
        ell5,
        g5,
        h5,
        "pilot/F5/11/rho-g2",
        true,
        |u, v, cost| {
            let mut ff = CountedField::new(q5).unwrap();
            let out = c5.add(&mut ff, u, v).unwrap();
            cost.add(cost_from_field_ops(ff.take_ops()));
            out
        },
        |u, cost| {
            let mut ff = CountedField::new(q5).unwrap();
            let out = c5.neg(&mut ff, u).unwrap();
            cost.add(cost_from_field_ops(ff.take_ops()));
            out
        },
        |k, u, cost| {
            let mut ff = CountedField::new(q5).unwrap();
            let out = c5.scalar_mul(&mut ff, k, u).unwrap();
            cost.add(cost_from_field_ops(ff.take_ops()));
            out
        },
        key_div5,
    );
    assert!(ok5 && x5_rec == x5_true);

    json!({
        "status": "PILOT-LADDERS-OK",
        "scope": "toy/pilot sizes only; no asymptotic, slope, exponent, or holdout G0-G5 claim",
        "F1": f1_rows,
        "F2": f2_rows,
        "F4": f4_rows,
        "F5": {
            "q": q5,
            "point_order": ord5,
            "ell": ell5,
            "verified": true,
            "rho_g2_steps": steps5,
            "rho_g2_cost_scaled_10": cost5.total().cost_scaled_10(),
        },
    })
}

fn round4(x: f64) -> f64 {
    (x * 10_000.0).round() / 10_000.0
}

/// Wilson score 95% confidence interval for binomial proportion `k / n`.
fn wilson_ci_95(successes: u64, trials: u64) -> (f64, f64) {
    if trials == 0 {
        return (0.0, 1.0);
    }
    let z = 1.959963984540054f64;
    let n = trials as f64;
    let p = (successes as f64) / n;
    let z2 = z * z;
    let denom = 1.0 + z2 / n;
    let center = (p + z2 / (2.0 * n)) / denom;
    let half = (z * (p * (1.0 - p) / n + z2 / (4.0 * n * n)).sqrt()) / denom;
    (round4((center - half).max(0.0)), round4((center + half).min(1.0)))
}

/// Deterministic ChaCha20 percentile bootstrap 95% CI `(mean, lo_2_5, hi_97_5)`.
fn bootstrap_ci_95(values: &[f64], seed_label: &str, resamples: usize) -> (f64, f64, f64) {
    assert!(!values.is_empty());
    let n = values.len();
    let mean = values.iter().sum::<f64>() / (n as f64);
    let mut stream = rng(seed_label);
    let mut means = Vec::with_capacity(resamples);
    for _ in 0..resamples {
        let mut s = 0.0;
        for _ in 0..n {
            let idx = (stream.next_u64() as usize) % n;
            s += values[idx];
        }
        means.push(s / (n as f64));
    }
    means.sort_by(|a, b| a.total_cmp(b));
    let lo = means[(resamples * 25) / 1000];
    let hi = means[((resamples * 975) / 1000).min(resamples - 1)];
    (round4(mean), round4(lo), round4(hi))
}

/// Budget-capped deterministic r-adding Pollard rho (B1/B3): enforces
/// `max_cost_scaled_10` and returns `COMPLETE` or `CENSORED` without dropping.
fn rho_solve_budgeted<E, AddFn, NegFn, MulFn, KeyFn>(
    ell: u64,
    g: E,
    h: E,
    seed_label: &str,
    use_neg_orbit: bool,
    max_cost_scaled_10: u64,
    mut add_fn: AddFn,
    mut neg_fn: NegFn,
    mut mul_fn: MulFn,
    mut key_fn: KeyFn,
) -> (Option<u64>, bool, u64, CostBook)
where
    E: Clone + PartialEq,
    AddFn: FnMut(&E, &E, &mut Cost) -> E,
    NegFn: FnMut(&E, &mut Cost) -> E,
    MulFn: FnMut(u64, &E, &mut Cost) -> E,
    KeyFn: FnMut(&E) -> u64,
{
    const R: usize = 32;
    let mut costs = CostBook::new();
    let mut setup = Cost::default();
    let mut stream = rng(seed_label);
    let mut step_a = Vec::with_capacity(R);
    let mut step_b = Vec::with_capacity(R);
    let mut step_pts = Vec::with_capacity(R);
    for _ in 0..R {
        let a = uniform_nonzero(&mut stream, ell);
        let b = uniform_nonzero(&mut stream, ell);
        let ga = mul_fn(a, &g, &mut setup);
        let hb = mul_fn(b, &h, &mut setup);
        let pt = add_fn(&ga, &hb, &mut setup);
        step_a.push(a);
        step_b.push(b);
        step_pts.push(pt);
    }
    costs.add("setup", setup);
    if costs.total().cost_scaled_10() >= max_cost_scaled_10 {
        return (None, true, 0, costs);
    }

    let mut seen: BTreeMap<u64, (E, u64, u64)> = BTreeMap::new();
    let mut probe_cost = Cost::default();
    let mut la_cost = Cost::default();
    let mut verify_cost = Cost::default();
    let mut steps = 0u64;
    let mut recovered = None;
    let mut censored = false;

    'outer: for _restart in 0..4u64 {
        let mut a = uniform_nonzero(&mut stream, ell);
        let mut b = uniform_nonzero(&mut stream, ell);
        let ga = mul_fn(a, &g, &mut probe_cost);
        let hb = mul_fn(b, &h, &mut probe_cost);
        let mut cur = add_fn(&ga, &hb, &mut probe_cost);

        let max_steps = (8.0 * (ell as f64).sqrt()).ceil() as u64 + 64;
        for _ in 0..max_steps {
            if setup.cost_scaled_10() + probe_cost.cost_scaled_10() >= max_cost_scaled_10 {
                censored = true;
                break 'outer;
            }
            let (canon_pt, sign) = if use_neg_orbit {
                let neg_pt = neg_fn(&cur, &mut probe_cost);
                let k1 = key_fn(&cur);
                let k2 = key_fn(&neg_pt);
                probe_cost.wop += 1;
                if k2 < k1 {
                    (neg_pt, true)
                } else {
                    (cur.clone(), false)
                }
            } else {
                (cur.clone(), false)
            };
            let eff_a = if sign { sub_mod(0, a, ell) } else { a };
            let eff_b = if sign { sub_mod(0, b, ell) } else { b };
            let k = key_fn(&canon_pt);
            probe_cost.wop += 1;
            if let Some((prev_pt, pa, pb)) = seen.get(&k) {
                if *prev_pt == canon_pt && eff_b != *pb {
                    let da = sub_mod(*pa, eff_a, ell);
                    let db = sub_mod(eff_b, *pb, ell);
                    let inv_db = inv_mod(db, ell);
                    let cand = mul_scalar_mod(da, inv_db, ell);
                    la_cost.lmul += 2;
                    la_cost.add += 2;
                    la_cost.wop += 1;
                    let check = mul_fn(cand, &g, &mut verify_cost);
                    if check == h {
                        recovered = Some(cand);
                        break 'outer;
                    }
                }
            } else {
                seen.insert(k, (canon_pt.clone(), eff_a, eff_b));
            }
            let idx = (k as usize) % R;
            cur = add_fn(&canon_pt, &step_pts[idx], &mut probe_cost);
            a = add_mod(eff_a, step_a[idx], ell);
            b = add_mod(eff_b, step_b[idx], ell);
            probe_cost.add += 2;
            steps += 1;
        }
    }

    costs.add("probe.accepted", probe_cost);
    costs.add("la", la_cost);
    costs.add("verify", verify_cost);
    costs.add(
        "mem.peak",
        Cost {
            bytes: ((seen.len() * 3 + R * 3) * 8) as u64,
            ..Cost::default()
        },
    );
    (recovered, censored, steps, costs)
}

fn run_wiedemann_pilot() -> Value {
    let ell = 10_007u64;
    let rows_full = vec![
        vec![(0, 2), (1, 3), (7, 5)],
        vec![(1, 5), (2, 7)],
        vec![(2, 11), (3, 13)],
        vec![(3, 17), (4, 19)],
        vec![(4, 23), (5, 29)],
        vec![(5, 31), (6, 37)],
        vec![(6, 41), (7, 43)],
        vec![(0, 47), (7, 53)],
        vec![(0, 1), (3, 4), (6, 9)],
        vec![(1, 6), (4, 8), (7, 2)],
        vec![(2, 3), (5, 7)],
        vec![(0, 9), (2, 5), (4, 11)],
    ];
    let m_full = SparseMatrix::new(ell, 12, 8, rows_full).expect("m_full");
    let cert_full = wiedemann_rank_certificate(&m_full, 20261221, 2).expect("cert full");
    let mut f = CountedField::new(ell).expect("ell");
    let x_true = vec![11u64, 22, 33, 44, 55, 66, 77, 88];
    let rhs = m_full.matvec(&mut f, &x_true).expect("rhs");
    let (x_sol, solve_ops) = wiedemann_solve_full_rank(&m_full, &rhs, 20261222).expect("solve");
    assert_eq!(x_sol, Some(x_true));

    // Rank-deficient 10x8 sparse matrix (true rank 6; cols 6,7 are linear combos of 0..5)
    let mut rows_def = Vec::new();
    let mut st = rng("pilot/wiedemann/rank-deficient-10x8");
    for _ in 0..10 {
        let c: Vec<u64> = (0..6).map(|_| uniform_nonzero(&mut st, ell)).collect();
        let c6 = add_mod(c[0], c[1], ell);
        let c7 = add_mod(c[2], mul_mod(2, c[3], ell), ell);
        rows_def.push(vec![
            (0, c[0]),
            (1, c[1]),
            (2, c[2]),
            (3, c[3]),
            (4, c[4]),
            (5, c[5]),
            (6, c6),
            (7, c7),
        ]);
    }
    let m_def = SparseMatrix::new(ell, 10, 8, rows_def).expect("m_def");
    let cert_def = wiedemann_rank_certificate(&m_def, 20261223, 2).expect("cert def");
    let (kvec, k_ops) = wiedemann_kernel_vector(&m_def, 20261224).expect("kernel");
    let v = kvec.expect("nonzero kernel");
    let mv = m_def.matvec(&mut f, &v).expect("Mv");
    let kernel_verified = v.iter().any(|&c| c != 0) && mv.iter().all(|&c| c == 0);
    assert!(kernel_verified);
    assert!(cert_def.underestimation_error_bound <= 2.0f64.powi(-40));

    let mut costs = CostBook::new();
    costs.add("la", cost_from_field_ops(cert_full.ops));
    costs.add("la", cost_from_field_ops(solve_ops));
    costs.add("la", cost_from_field_ops(cert_def.ops));
    costs.add("la", cost_from_field_ops(k_ops));

    json!({
        "status": "WIEDEMANN-CERT-OK",
        "ell": ell,
        "full_rank_12x8": {
            "certified_rank": cert_full.certified_rank,
            "full_column_rank": cert_full.full_column_rank,
            "rounds": cert_full.rounds,
            "error_bound": cert_full.underestimation_error_bound,
            "solve_verified": true,
        },
        "rank_deficient_10x8": {
            "certified_rank": cert_def.certified_rank,
            "rounds": cert_def.rounds,
            "error_bound_le_2_neg40": cert_def.underestimation_error_bound <= 2.0f64.powi(-40),
            "kernel_verified_mv_eq_0": kernel_verified,
        },
        "total_la_cost_scaled_10": costs.total().cost_scaled_10(),
    })
}

fn run_wide_u128_conformance() -> Value {
    let p40: u128 = (1u128 << 40) - 87;
    let p56: u128 = (1u128 << 56) - 5;
    let p100: u128 = (1u128 << 100) - 15;
    let mut f40 = WideField::new(p40).expect("p40");
    let inv40 = f40.inverse(123_456_789_012).expect("inv40");
    assert_eq!(f40.mul(123_456_789_012, inv40), 1);

    let mut f56 = WideField::new(p56).expect("p56");
    let c56 = WideShortWeierstrass::new(&mut f56, 3, 7).expect("c56");
    let pt56 = (1..200u128)
        .find_map(|x| {
            let rhs = c56.rhs(&mut f56, x).ok()?;
            let y = f56.sqrt(rhs)?;
            Some(WidePoint::Affine { x, y })
        })
        .expect("pt56");
    let p9 = c56.scalar_mul(&mut f56, 9, pt56).expect("9P");
    let p4 = c56.scalar_mul(&mut f56, 4, pt56).expect("4P");
    let p5 = c56.scalar_mul(&mut f56, 5, pt56).expect("5P");
    assert_eq!(c56.add(&mut f56, p4, p5).expect("4P+5P"), p9);

    let mut f100 = WideField::new(p100).expect("p100");
    let a = p100 - 999_999_999_999u128;
    let inv100 = f100.inverse(a).expect("inv100");
    assert_eq!(f100.mul(a, inv100), 1);

    json!({
        "status": "U128-CONFORMANCE-OK",
        "primes_bits": [40, 56, 100],
        "p40_ops": f40.ops().multiplications,
        "p56_curve_ops": f56.ops().multiplications,
        "p100_ops": f100.ops().multiplications,
    })
}

fn run_multi_replicate_ladders() -> Value {
    const REPS: usize = 4;

    // 1. F1 multi-replicate ladder (4 safe-prime rungs ~9..12 bits) + B1 frozen budget enforcement
    let next_safe_ell = |start: u64| -> u64 {
        let mut cand = start | 1;
        while !(is_prime(cand) && is_prime(2 * cand + 1)) {
            cand += 2;
        }
        cand
    };
    let f1_rungs = [
        (next_safe_ell(500), 9_500u64),
        (next_safe_ell(1000), 14_000),
        (next_safe_ell(2000), 21_000),
        (next_safe_ell(4000), 32_000),
    ];
    let mut f1_ladder = Vec::new();
    for &(ell, b1_cap) in &f1_rungs {
        let p = 2 * ell + 1;
        let g = (2..p)
            .map(|c| pow_mod(c, 2, p))
            .find(|&v| v != 1 && pow_mod(v, ell, p) == 1)
            .expect("F1 gen");
        let mut b3_log_costs = Vec::new();
        let mut b1_successes = 0u64;
        let mut b1_censored = 0u64;
        for rep in 0..REPS {
            let mut st = rng(&format!("tune/F1/{ell}/rep/{rep}"));
            let h_raw = uniform_nonzero(&mut st, p);
            let h = pow_mod(h_raw, 2, p);
            let (x3, ok3, _steps3, cost3) = rho_solve_generic(
                ell,
                g,
                h,
                &format!("tune/F1/{ell}/rep/{rep}/b3"),
                false,
                |a, b, c| {
                    c.mul += 1;
                    c.gop += 1;
                    mul_mod(*a, *b, p)
                },
                |a, c| {
                    c.wop += 1;
                    inv_mod(*a, p)
                },
                |k, a, c| counted_pow(*a, k, p, c),
                |a| *a,
            );
            assert!(ok3 && pow_mod(g, x3, p) == h);
            b3_log_costs.push((cost3.total().cost_scaled_10() as f64).ln());

            // B1 frozen-budget run on identical target h
            let (x1, cens1, _s1, _c1) = rho_solve_budgeted(
                ell,
                g,
                h,
                &format!("tune/F1/{ell}/rep/{rep}/b1"),
                false,
                b1_cap,
                |a, b, c| {
                    c.mul += 1;
                    c.gop += 1;
                    mul_mod(*a, *b, p)
                },
                |a, c| {
                    c.wop += 1;
                    inv_mod(*a, p)
                },
                |k, a, c| counted_pow(*a, k, p, c),
                |a| *a,
            );
            if let Some(x) = x1 {
                assert_eq!(pow_mod(g, x, p), h);
                b1_successes += 1;
            }
            if cens1 {
                b1_censored += 1;
            }
        }
        let (mean_ln, lo_ln, hi_ln) =
            bootstrap_ci_95(&b3_log_costs, &format!("boot/F1/{ell}"), 2000);
        let (w_lo, w_hi) = wilson_ci_95(b1_successes, REPS as u64);
        f1_ladder.push(json!({
            "ell": ell,
            "p": p,
            "replicates": REPS,
            "b3_ln_cost_ci95": [mean_ln, lo_ln, hi_ln],
            "b1_budget_cap": b1_cap,
            "b1_successes": b1_successes,
            "b1_censored": b1_censored,
            "b1_wilson_ci95": [w_lo, w_hi],
        }));
    }

    // 2. F2 multi-replicate ladder (q in {29, 43, 61}): paired plain vs G2 B3 rho
    let mut f2_ladder = Vec::new();
    for &q in &[29u64, 43, 61] {
        let (curve, order, ell, g, places) = find_f2_pilot_instance(q);
        let cof = order / ell;
        let key_div = |d: &MumfordDivisor| {
            let mut acc = 0u64;
            for &c in &d.u {
                acc = acc.wrapping_mul(131).wrapping_add(c);
            }
            for &c in &d.v {
                acc = acc.wrapping_mul(257).wrapping_add(c);
            }
            acc
        };
        let mut paired_diffs = Vec::new();
        for rep in 0..REPS {
            let mut f = CountedField::new(q).unwrap();
            let (px, py) = places[(places.len() - 1 - rep) % places.len()];
            let h_pt = curve.from_point(&mut f, px, py).unwrap();
            let h = curve.scalar_mul(&mut f, cof, &h_pt).unwrap();
            let h = if h == curve.identity() {
                curve.scalar_mul(&mut f, (rep as u64) + 2, &g).unwrap()
            } else {
                h
            };
            let (xp, okp, _sp, cp) = rho_solve_generic(
                ell,
                g.clone(),
                h.clone(),
                &format!("tune/F2/{q}/rep/{rep}/plain"),
                false,
                |a, b, cost| {
                    let mut ff = CountedField::new(q).unwrap();
                    let out = curve.add(&mut ff, a, b).unwrap();
                    cost.add(cost_from_field_ops(ff.take_ops()));
                    out
                },
                |a, cost| {
                    let mut ff = CountedField::new(q).unwrap();
                    let out = curve.neg(&mut ff, a).unwrap();
                    cost.add(cost_from_field_ops(ff.take_ops()));
                    out
                },
                |k, a, cost| {
                    let mut ff = CountedField::new(q).unwrap();
                    let out = curve.scalar_mul(&mut ff, k, a).unwrap();
                    cost.add(cost_from_field_ops(ff.take_ops()));
                    out
                },
                key_div,
            );
            let (xg, okg, _sg, cg) = rho_solve_generic(
                ell,
                g.clone(),
                h.clone(),
                &format!("tune/F2/{q}/rep/{rep}/g2"),
                true,
                |a, b, cost| {
                    let mut ff = CountedField::new(q).unwrap();
                    let out = curve.add(&mut ff, a, b).unwrap();
                    cost.add(cost_from_field_ops(ff.take_ops()));
                    out
                },
                |a, cost| {
                    let mut ff = CountedField::new(q).unwrap();
                    let out = curve.neg(&mut ff, a).unwrap();
                    cost.add(cost_from_field_ops(ff.take_ops()));
                    out
                },
                |k, a, cost| {
                    let mut ff = CountedField::new(q).unwrap();
                    let out = curve.scalar_mul(&mut ff, k, a).unwrap();
                    cost.add(cost_from_field_ops(ff.take_ops()));
                    out
                },
                key_div,
            );
            assert!(okp && okg && xp == xg);
            let diff = (cg.total().cost_scaled_10() as f64).ln()
                - (cp.total().cost_scaled_10() as f64).ln();
            paired_diffs.push(diff);
        }
        let (mean_d, lo_d, hi_d) =
            bootstrap_ci_95(&paired_diffs, &format!("boot/F2/{q}"), 2000);
        f2_ladder.push(json!({
            "q": q,
            "order": order,
            "ell": ell,
            "replicates": REPS,
            "paired_ln_g2_minus_plain_ci95": [mean_d, lo_d, hi_d],
        }));
    }

    // 3. F4 cold (1 target) vs amortized (1 setup + 6 descents) for native A6(i) Velu chain
    let p4 = 1009u64;
    let mut f4 = CountedField::new(p4).unwrap();
    let e0 = ShortWeierstrass::new(&mut f4, 0, 1).unwrap();
    let ord4 = count_ec_fp_order(p4, 0, 1);
    let ell4 = largest_prime_factor(ord4);
    let g4 = find_ec_generator(&mut f4, e0, ord4, ell4);
    let two_r = find_rational_two_torsion(&mut f4, e0).unwrap()[0];
    let s1 = TwoIsogenyCertificate::new(&mut f4, e0, two_r).unwrap();
    let t3 = find_rational_three_torsion(&mut f4, s1.destination).unwrap()[0];
    let s2 = ThreeIsogenyCertificate::new(&mut f4, s1.destination, t3).unwrap();
    let chain4 = IsogenyChain::new(&mut f4, vec![IsogenyStep::Deg2(s1), IsogenyStep::Deg3(s2)])
        .unwrap();
    let dual4 = chain4.dual(&mut f4).unwrap();
    let g4_dest = chain4.map(&mut f4, g4).unwrap();
    let _ = dual4.map(&mut f4, g4_dest).unwrap();
    let chain_setup_cost = cost_from_field_ops(f4.take_ops()).cost_scaled_10();
    let dest4 = chain4.destination();
    let key_pt = |pt: &Point| match *pt {
        Point::Infinity => u64::MAX,
        Point::Affine { x, y } => (x << 32) ^ y,
    };
    let mut cold_src_total = 0u64;
    let mut cold_dest_total = 0u64;
    let mut st4 = rng("tune/F4/amortized6/targets");
    for t_idx in 0..6usize {
        let x_sec = uniform_nonzero(&mut st4, ell4);
        let h4 = e0.scalar_mul(&mut f4, x_sec, g4).unwrap();
        let _ = f4.take_ops();
        let h4_dest = chain4.map(&mut f4, h4).unwrap();
        let map_h_cost = cost_from_field_ops(f4.take_ops()).cost_scaled_10();
        let (xs, oks, _ss, cs) = rho_solve_generic(
            ell4,
            g4,
            h4,
            &format!("tune/F4/amort6/{t_idx}/src"),
            true,
            |u, v, cost| {
                let mut ff = CountedField::new(p4).unwrap();
                let out = e0.add(&mut ff, *u, *v).unwrap();
                cost.add(cost_from_field_ops(ff.take_ops()));
                out
            },
            |u, cost| {
                let mut ff = CountedField::new(p4).unwrap();
                let out = e0.neg(&mut ff, *u).unwrap();
                cost.add(cost_from_field_ops(ff.take_ops()));
                out
            },
            |k, u, cost| {
                let mut ff = CountedField::new(p4).unwrap();
                let out = e0.scalar_mul(&mut ff, k, *u).unwrap();
                cost.add(cost_from_field_ops(ff.take_ops()));
                out
            },
            key_pt,
        );
        let (xd, okd, _sd, cd) = rho_solve_generic(
            ell4,
            g4_dest,
            h4_dest,
            &format!("tune/F4/amort6/{t_idx}/dest"),
            true,
            |u, v, cost| {
                let mut ff = CountedField::new(p4).unwrap();
                let out = dest4.add(&mut ff, *u, *v).unwrap();
                cost.add(cost_from_field_ops(ff.take_ops()));
                out
            },
            |u, cost| {
                let mut ff = CountedField::new(p4).unwrap();
                let out = dest4.neg(&mut ff, *u).unwrap();
                cost.add(cost_from_field_ops(ff.take_ops()));
                out
            },
            |k, u, cost| {
                let mut ff = CountedField::new(p4).unwrap();
                let out = dest4.scalar_mul(&mut ff, k, *u).unwrap();
                cost.add(cost_from_field_ops(ff.take_ops()));
                out
            },
            key_pt,
        );
        assert!(oks && okd && xs == x_sec && xd == x_sec);
        cold_src_total += cs.total().cost_scaled_10();
        cold_dest_total += cd.total().cost_scaled_10() + map_h_cost;
    }

    json!({
        "status": "MULTI-REPLICATE-PILOT-OK",
        "custody": "public-tuning-only; K_eval holdout remains BLOCKED",
        "F1_ladder": f1_ladder,
        "F2_ladder": f2_ladder,
        "F4_amortized_6_target_velu": {
            "p": p4,
            "ell": ell4,
            "chain_degree": chain4.degree,
            "targets": 6,
            "chain_setup_cost_scaled_10": chain_setup_cost,
            "source_6_target_total": cold_src_total,
            "transported_6_target_total_with_one_setup": chain_setup_cost + cold_dest_total,
            "cold_single_target_amortized_ratio": round4(((chain_setup_cost + cold_dest_total) as f64) / (cold_src_total as f64)),
        },
    })
}

fn diagnostics() -> Value {
    let registry = Registry::fixture();
    json!({
        "schema": "membership-transport-stage0-arithmetic-smoke/v3",
        "title": "Stage-0 arithmetic smoke test, F1T toy fixture ell = 73; no gate evidence",
        "protocol": "research/membership_transport_20261218/PROTOCOL_V2.md",
        "evidence_scope": "Stage-0 arithmetic/bookkeeping smoke tests only; no arm, gate, exponent, slope, constant, or speed evidence",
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
        "pilot_controls": {
            "C0": run_c0_pin(),
            "A3": run_a3_controls(),
            "A4": run_a4_f2_pilot(),
            "A6_native_velu": run_a6_native_velu_pilot(),
            "F1_F5_pilots": run_f1_f5_pilot_ladders(),
            "wiedemann_sparse_rank": run_wiedemann_pilot(),
            "wide_u128_conformance": run_wide_u128_conformance(),
            "multi_replicate_ladders": run_multi_replicate_ladders(),
        },
        "implementation_matrix": {
            "all_gated_rows": "NOT IMPLEMENTED",
            "A6(i)": "NOT IMPLEMENTED; scalar known-answer smoke is not an isogeny implementation",
        },
        "replay_command": "cargo run --example membership_transport_experiment -- replay",
        "timing": "not instrumented",
        "blocked": blocked_records(),
        "gate_outcomes": "none; exponent/constant claims: none",
    })
}

fn collect_replay_comparisons(
    first: &Value,
    second: &Value,
    path: &str,
    hashes: &mut Vec<Value>,
    counters: &mut Vec<Value>,
) {
    const COUNTERS: [&str; 11] = [
        "mul",
        "sqr",
        "add",
        "inv",
        "lmul",
        "wop",
        "gop",
        "bytes",
        "core_seconds",
        "mul_equivalents",
        "cost_scaled_10",
    ];
    match (first, second) {
        (Value::Object(a), Value::Object(b)) => {
            for (key, a_value) in a {
                let b_value = &b[key];
                let child_path = format!("{path}/{key}");
                if key.contains("sha256") || key == "diagnostic_config_hash" {
                    hashes.push(json!({
                        "path": child_path,
                        "first": a_value,
                        "second": b_value,
                        "replay_match": a_value == b_value,
                    }));
                }
                if COUNTERS.contains(&key.as_str()) {
                    counters.push(json!({
                        "path": child_path,
                        "first": a_value,
                        "second": b_value,
                        "replay_match": a_value == b_value,
                    }));
                }
                collect_replay_comparisons(a_value, b_value, &child_path, hashes, counters);
            }
        }
        (Value::Array(a), Value::Array(b)) => {
            assert_eq!(a.len(), b.len(), "replay array length at {path}");
            for (index, (a_value, b_value)) in a.iter().zip(b).enumerate() {
                collect_replay_comparisons(
                    a_value,
                    b_value,
                    &format!("{path}/{index}"),
                    hashes,
                    counters,
                );
            }
        }
        _ => {}
    }
}

fn rss_kib() -> Option<u64> {
    let output = Command::new("ps")
        .args(["-o", "rss=", "-p"])
        .arg(std::process::id().to_string())
        .output()
        .ok()?;
    if !output.status.success() {
        return None;
    }
    std::str::from_utf8(&output.stdout)
        .ok()?
        .trim()
        .parse()
        .ok()
}

fn main() {
    let registry = Registry::fixture();
    match env::args().nth(1).as_deref() {
        None => println!("{}", serde_json::to_string_pretty(&diagnostics()).unwrap()),
        Some("compact") => println!("{}", serde_json::to_string(&diagnostics()).unwrap()),
        Some("registry") => println!(
            "{}",
            serde_json::to_string_pretty(&registry.json()).unwrap()
        ),
        Some("replay") => {
            let t0 = Instant::now();
            let first_value = diagnostics();
            let first_elapsed_ms = t0.elapsed().as_millis() as u64;
            let first_rss_kib = rss_kib();
            let t1 = Instant::now();
            let second_value = diagnostics();
            let second_elapsed_ms = t1.elapsed().as_millis() as u64;
            let second_rss_kib = rss_kib();
            let first = serde_json::to_vec(&first_value).unwrap();
            let second = serde_json::to_vec(&second_value).unwrap();
            let first_sha256 = hex(&sha256(&[&first]));
            let second_sha256 = hex(&sha256(&[&second]));
            let mut hashes = Vec::new();
            let mut counters = Vec::new();
            collect_replay_comparisons(&first_value, &second_value, "", &mut hashes, &mut counters);
            let hashes_match = hashes.iter().all(|entry| entry["replay_match"] == true);
            let counters_match = counters.iter().all(|entry| entry["replay_match"] == true);
            let replay_match = first == second && hashes_match && counters_match;
            assert!(replay_match, "bitwise/hash/counter arithmetic-smoke replay");
            println!(
                "{}",
                serde_json::to_string_pretty(&json!({
                    "status": "ARITHMETIC-SMOKE-REPLAY-OK",
                    "evidence_scope": "Stage-0 deterministic replay only; no protocol gate evidence",
                    "replay_match": replay_match,
                    "serialized_bytes_match": first == second,
                    "bytes_first": first.len(),
                    "bytes_second": second.len(),
                    "first_run_sha256": first_sha256,
                    "second_run_sha256": second_sha256,
                    "hash_comparisons": hashes,
                    "counter_comparisons": counters,
                    "timing": {
                        "status": "MEASURED",
                        "units": "ms",
                        "first_run_ms": first_elapsed_ms,
                        "second_run_ms": second_elapsed_ms,
                    },
                    "rss": if first_rss_kib.is_some() && second_rss_kib.is_some() {
                        json!({
                            "status": "MEASURED",
                            "units": "KiB",
                            "first_run_kib": first_rss_kib,
                            "second_run_kib": second_rss_kib,
                        })
                    } else {
                        json!({"status": "UNAVAILABLE", "units": "KiB"})
                    },
                    "gate_outcomes": "none; exponent/constant claims: none",
                }))
                .unwrap()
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
            sub_seed("public-synthetic/F1T/small/0", true),
            sub_seed("tune/F1T/small/0", false)
        );
        assert!(a.json()["public_synthetic_seeds"].is_array());
        assert!(a.json()["pocklington_p"]["witnesses"]
            .as_array()
            .is_some_and(|witnesses| witnesses.len() == 6));
        assert_eq!(a.json()["g_order_check"], "g^73 = 1");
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
            assert_eq!(report["status"], "ARITHMETIC-SMOKE", "{report}");
            assert_eq!(report["accepted"], accepted);
            assert_eq!(report["partials"], partials);
            assert_eq!(report["rejected"], rejected);
            assert_eq!(report["lp_cycle_rank"], cycle_rank);
            assert_eq!(report["matrix_columns"], 4);
            assert_eq!(report["exact_rank_dense"], 4, "{report}");
            assert_eq!(report["base_logs_exact_match"], true);
            assert_eq!(report["target_index"], 0);
            assert_eq!(report["target_verified"], true);
            assert!(report["accepted_distinct"].as_u64().unwrap() <= accepted);
            assert!(report["composed_distinct"].as_u64().unwrap() <= cycle_rank);
            assert_eq!(
                report["relation_rows_after_dedup"].as_u64().unwrap(),
                report["relation_rows_before_dedup"].as_u64().unwrap()
                    - report["duplicates_dropped"].as_u64().unwrap()
            );
            assert_eq!(
                report["relation_rows_after_dedup"].as_u64().unwrap(),
                report["matrix_rows"].as_u64().unwrap()
                    + report["target_rows_excluded_from_rank_matrix"]
                        .as_u64()
                        .unwrap()
            );
            assert!(report["cost"]["buckets"]["verify"]["gop"].as_u64().unwrap() > 0);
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
        assert_eq!(report["nonidentity_probes"], 32);
        assert_eq!(report["tower_on"]["buckets"]["probe.rejected"]["mul"], 0);
        assert_eq!(
            report["tower_on"]["buckets"]["probe.accepted"]["mul"],
            1408 + report["tower_off"]["buckets"]["probe.accepted"]["mul"]
                .as_u64()
                .unwrap()
        );
        assert_eq!(
            report["tower_on"]["buckets"]["probe.accepted"]["sqr"],
            2336 + report["tower_off"]["buckets"]["probe.accepted"]["sqr"]
                .as_u64()
                .unwrap()
        );
        assert!(report["filter_only_probe_cost_ratio"].is_object());
    }

    #[test]
    fn a5_orbits_lift_and_reduce_width_exactly() {
        let registry = Registry::fixture();
        for (order, representatives) in [(2, 3), (4, 2), (6, 2)] {
            let report = run_a5(&registry, order, representatives);
            assert_eq!(report["status"], "ARITHMETIC-SMOKE", "{report}");
            assert_eq!(
                report["full_base_width"].as_u64().unwrap(),
                order * representatives as u64
            );
            assert_eq!(
                report["full_base"].as_array().unwrap().len(),
                (order * representatives as u64) as usize
            );
            assert_eq!(
                report["quotient_base_width"].as_u64().unwrap(),
                representatives as u64
            );
            assert_eq!(
                report["unquotiented_exact_rank_dense"].as_u64().unwrap(),
                order * representatives as u64
            );
            assert_eq!(
                report["quotient_exact_rank_dense"].as_u64().unwrap(),
                representatives as u64
            );
            assert!(report["orbit"]
                .as_str()
                .unwrap()
                .starts_with("scalar-orbit fixture"));
            assert_eq!(report["predicted_constants_tested"], false);
            assert_eq!(report["target_index"], 0);
            assert_eq!(
                report["recovered_target_log"],
                registry.targets[0].planted_log
            );
            assert_eq!(report["lifted_logs_match"], true);
            assert_eq!(report["target_verified"], true);
        }
    }

    #[test]
    fn a6_checks_transport_but_verifies_in_the_source_group() {
        let registry = Registry::fixture();
        let report = a6_diagnostic(&registry);
        assert_eq!(report["status"], "KNOWN-ANSWER FIXTURE");
        assert_eq!(report["native_isogeny"], false);
        assert_eq!(report["homomorphism_pairs_verified"], 64);
        assert_eq!(report["transported_target_verified"], true);
        assert_eq!(report["target_verified_in_source_group"], true);
        assert!(report["cost"]["buckets"]["setup"]["gop"].as_u64().unwrap() > 0);
        assert_eq!(report["cost"]["buckets"]["match"]["gop"], 0);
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
        let first_value = diagnostics();
        let second_value = diagnostics();
        assert_eq!(
            first_value["gate_outcomes"],
            "none; exponent/constant claims: none"
        );
        assert_eq!(
            first_value["implementation_matrix"]["all_gated_rows"],
            "NOT IMPLEMENTED"
        );
        let first = serde_json::to_vec(&first_value).unwrap();
        let second = serde_json::to_vec(&second_value).unwrap();
        assert_eq!(first, second);
        let mut hashes = Vec::new();
        let mut counters = Vec::new();
        collect_replay_comparisons(&first_value, &second_value, "", &mut hashes, &mut counters);
        assert!(!hashes.is_empty());
        assert!(!counters.is_empty());
        assert!(hashes.iter().all(|entry| entry["replay_match"] == true));
        assert!(counters.iter().all(|entry| entry["replay_match"] == true));
    }

    #[test]
    fn c0_pin_replays_exact_dec14_formula() {
        let report = run_c0_pin();
        assert_eq!(report["status"], "PIN-REPLAY-OK", "{report}");
        assert_eq!(
            report["merge_commit"],
            "3f3c426fb4a77223c28356f7b569b2954214ca5f"
        );
        let cells = report["cells"].as_array().unwrap();
        assert_eq!(cells.len(), 4);
        assert!(cells.iter().all(|c| c["within_tolerance"] == true));
    }

    #[test]
    fn a3_trace_zero_and_isogeny_subgroup_controls_pass() {
        let report = run_a3_controls();
        assert_eq!(report["status"], "PILOT-CONTROL-OK", "{report}");
        assert_eq!(report["f3t_trace_zero"]["accepted"], 32);
        assert_eq!(report["f3t_trace_zero"]["rejected"], 0);
        assert!(
            report["f3t_trace_zero"]["cost_on_scaled_10"]
                .as_u64()
                .unwrap()
                > report["f3t_trace_zero"]["cost_off_scaled_10"]
                    .as_u64()
                    .unwrap()
        );
        assert_eq!(report["f4_isogeny_subgroup"]["accepted"], 0);
        assert_eq!(report["f4_isogeny_subgroup"]["rejected"], 32);
        assert_eq!(report["f4_isogeny_subgroup"]["chain_degree"], 6);
    }

    #[test]
    fn a4_f2_riemann_roch_pencil_verifies_cantor_rows() {
        let report = run_a4_f2_pilot();
        assert_eq!(report["status"], "PILOT-OK", "{report}");
        assert!(report["total_projective_functions"].as_u64().unwrap() > 0);
        assert!(report["excluded_lower_pole"].as_u64().unwrap() > 0);
        assert_eq!(
            report["accepted_distinct_rows"],
            report["verified_cantor_rows"]
        );
    }

    #[test]
    fn a6_native_velu_chain_solves_and_pulls_back_to_source() {
        let report = run_a6_native_velu_pilot();
        assert_eq!(report["status"], "PILOT-COMPLETE", "{report}");
        assert_eq!(report["chain_degree"], 6);
        assert_eq!(report["dual_verified"], true);
        assert_eq!(report["identical_x"], true);
        assert_eq!(report["source_group_verified"], true);
    }

    #[test]
    fn f1_f5_pilot_ladders_verify_matched_rho() {
        let report = run_f1_f5_pilot_ladders();
        assert_eq!(report["status"], "PILOT-LADDERS-OK", "{report}");
        assert!(report["F1"]
            .as_array()
            .unwrap()
            .iter()
            .all(|r| r["verified"] == true));
        assert!(report["F2"]
            .as_array()
            .unwrap()
            .iter()
            .all(|r| r["verified"] == true));
        assert!(report["F4"]
            .as_array()
            .unwrap()
            .iter()
            .all(|r| r["verified"] == true));
        assert_eq!(report["F5"]["verified"], true);
    }

    #[test]
    fn wiedemann_pilot_certifies_rank_and_kernel_under_2_neg40() {
        let report = run_wiedemann_pilot();
        assert_eq!(report["status"], "WIEDEMANN-CERT-OK", "{report}");
        assert_eq!(report["full_rank_12x8"]["certified_rank"], 8);
        assert_eq!(report["full_rank_12x8"]["full_column_rank"], true);
        assert_eq!(report["full_rank_12x8"]["solve_verified"], true);
        assert_eq!(report["rank_deficient_10x8"]["certified_rank"], 6);
        assert_eq!(report["rank_deficient_10x8"]["error_bound_le_2_neg40"], true);
        assert_eq!(report["rank_deficient_10x8"]["kernel_verified_mv_eq_0"], true);
    }

    #[test]
    fn wide_u128_and_multi_replicate_ladders_verify_budgets_and_cis() {
        let wide = run_wide_u128_conformance();
        assert_eq!(wide["status"], "U128-CONFORMANCE-OK", "{wide}");
        let ladders = run_multi_replicate_ladders();
        assert_eq!(ladders["status"], "MULTI-REPLICATE-PILOT-OK", "{ladders}");
        assert_eq!(ladders["F1_ladder"].as_array().unwrap().len(), 4);
        assert_eq!(ladders["F2_ladder"].as_array().unwrap().len(), 3);
        assert_eq!(ladders["F4_amortized_6_target_velu"]["targets"], 6);
    }
}
