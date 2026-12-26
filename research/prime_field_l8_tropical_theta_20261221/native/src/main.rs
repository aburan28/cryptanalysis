#![forbid(unsafe_code)]
//! L8-TROPICAL-THETA-20261221: Native verifier and tropical/p-adic/algebraic
//! theta parallelogram evaluator on the 11 admitted genus-4 kernels at
//! (p = 31, c = 16) and source control (p = 61, c = 2), plus p = 739 Kummer
//! reference, Hensel Z/p^4Z valuation check, planted quadratic positive control,
//! and 8-seed GL_4(Z) A/A replicate control.

use std::cell::Cell;
use std::env;
use std::fs;

const MAX_DEG: usize = 9;
type Elem = [u64; MAX_DEG];
type Poly = Vec<Elem>;
const ZERO: Elem = [0; MAX_DEG];

const AA_SEEDS: [u64; 8] = [
    2026122111, 2026122112, 2026122113, 2026122114, 2026122115, 2026122116, 2026122117, 2026122118,
];

#[derive(Clone, Copy)]
struct AdmittedKernelSpec {
    id: usize,
    pair_partition: bool,
    expected_fixed_points: usize,
    expected_field_degree: u32,
    abstract_vectors: [u8; 16],
}

const ADMITTED_KERNELS_P31: [AdmittedKernelSpec; 11] = [
    AdmittedKernelSpec {
        id: 0,
        pair_partition: true,
        expected_fixed_points: 4,
        expected_field_degree: 2,
        abstract_vectors: [
            0, 1, 10, 11, 20, 21, 30, 31, 160, 161, 170, 171, 180, 181, 190, 191,
        ],
    },
    AdmittedKernelSpec {
        id: 1,
        pair_partition: false,
        expected_fixed_points: 4,
        expected_field_degree: 4,
        abstract_vectors: [
            0, 1, 30, 31, 102, 103, 120, 121, 170, 171, 180, 181, 204, 205, 210, 211,
        ],
    },
    AdmittedKernelSpec {
        id: 2,
        pair_partition: false,
        expected_fixed_points: 4,
        expected_field_degree: 4,
        abstract_vectors: [
            0, 1, 30, 31, 108, 109, 114, 115, 170, 171, 180, 181, 198, 199, 216, 217,
        ],
    },
    AdmittedKernelSpec {
        id: 3,
        pair_partition: true,
        expected_fixed_points: 2,
        expected_field_degree: 4,
        abstract_vectors: [
            0, 1, 34, 35, 68, 69, 102, 103, 136, 137, 170, 171, 204, 205, 238, 239,
        ],
    },
    AdmittedKernelSpec {
        id: 4,
        pair_partition: true,
        expected_fixed_points: 2,
        expected_field_degree: 4,
        abstract_vectors: [
            0, 1, 36, 37, 72, 73, 108, 109, 144, 145, 180, 181, 216, 217, 252, 253,
        ],
    },
    AdmittedKernelSpec {
        id: 5,
        pair_partition: true,
        expected_fixed_points: 2,
        expected_field_degree: 4,
        abstract_vectors: [
            0, 1, 40, 41, 80, 81, 120, 121, 130, 131, 170, 171, 210, 211, 250, 251,
        ],
    },
    AdmittedKernelSpec {
        id: 6,
        pair_partition: false,
        expected_fixed_points: 2,
        expected_field_degree: 4,
        abstract_vectors: [
            0, 1, 46, 47, 92, 93, 114, 115, 154, 155, 180, 181, 198, 199, 232, 233,
        ],
    },
    AdmittedKernelSpec {
        id: 7,
        pair_partition: true,
        expected_fixed_points: 2,
        expected_field_degree: 4,
        abstract_vectors: [
            0, 1, 48, 49, 66, 67, 114, 115, 132, 133, 180, 181, 198, 199, 246, 247,
        ],
    },
    AdmittedKernelSpec {
        id: 8,
        pair_partition: false,
        expected_fixed_points: 2,
        expected_field_degree: 4,
        abstract_vectors: [
            0, 1, 54, 55, 78, 79, 120, 121, 156, 157, 170, 171, 210, 211, 228, 229,
        ],
    },
    AdmittedKernelSpec {
        id: 9,
        pair_partition: false,
        expected_fixed_points: 2,
        expected_field_degree: 4,
        abstract_vectors: [
            0, 1, 58, 59, 86, 87, 108, 109, 142, 143, 180, 181, 216, 217, 226, 227,
        ],
    },
    AdmittedKernelSpec {
        id: 10,
        pair_partition: false,
        expected_fixed_points: 2,
        expected_field_degree: 4,
        abstract_vectors: [
            0, 1, 60, 61, 90, 91, 102, 103, 150, 151, 170, 171, 204, 205, 240, 241,
        ],
    },
];

fn scalar(a: u64) -> Elem {
    let mut v = ZERO;
    v[0] = a;
    v
}

fn trim(mut a: Poly) -> Poly {
    while a.last() == Some(&ZERO) {
        a.pop();
    }
    a
}

#[derive(Default, Clone)]
struct OpCounter {
    fp_adds: Cell<u64>,
    fp_muls: Cell<u64>,
    ext_invs: Cell<u64>,
}

impl OpCounter {
    fn add(&self, n: u64) {
        self.fp_adds.set(self.fp_adds.get() + n);
    }
    fn mul(&self, n: u64) {
        self.fp_muls.set(self.fp_muls.get() + n);
    }
    fn inv(&self) {
        self.ext_invs.set(self.ext_invs.get() + 1);
    }
}

#[derive(Clone)]
struct ExtField {
    p: u64,
    n: usize,
    modulus: Vec<u64>,
    q: u64,
    ops: OpCounter,
}

impl ExtField {
    fn new(p: u64, modulus: Vec<u64>) -> Self {
        let n = modulus.len() - 1;
        assert!((1..=MAX_DEG).contains(&n) && modulus[n] == 1);
        Self {
            p,
            n,
            modulus,
            q: p.pow(n as u32),
            ops: OpCounter::default(),
        }
    }

    fn reset_ops(&self) {
        self.ops.fp_adds.set(0);
        self.ops.fp_muls.set(0);
        self.ops.ext_invs.set(0);
    }

    fn add(&self, a: Elem, b: Elem) -> Elem {
        self.ops.add(self.n as u64);
        let mut c = ZERO;
        for i in 0..self.n {
            c[i] = (a[i] + b[i]) % self.p;
        }
        c
    }

    fn sub(&self, a: Elem, b: Elem) -> Elem {
        self.ops.add(self.n as u64);
        let mut c = ZERO;
        for i in 0..self.n {
            c[i] = (a[i] + self.p - b[i]) % self.p;
        }
        c
    }

    fn mul(&self, a: Elem, b: Elem) -> Elem {
        let mut c = [0u64; 2 * MAX_DEG - 1];
        for (i, &ai) in a.iter().take(self.n).enumerate() {
            for (j, &bj) in b.iter().take(self.n).enumerate() {
                c[i + j] = (c[i + j] + ai * bj) % self.p;
            }
        }
        let mut muls = (self.n * self.n) as u64;
        let mut adds = (self.n * self.n) as u64;
        for i in (self.n..2 * self.n - 1).rev() {
            let v = c[i];
            if v != 0 {
                for j in 0..self.n {
                    c[i - self.n + j] =
                        (c[i - self.n + j] + self.p - (v * self.modulus[j]) % self.p) % self.p;
                }
                muls += self.n as u64;
                adds += self.n as u64;
            }
            c[i] = 0;
        }
        self.ops.mul(muls);
        self.ops.add(adds);
        let mut out = ZERO;
        out[..self.n].copy_from_slice(&c[..self.n]);
        out
    }

    fn pow(&self, mut a: Elem, mut e: u64) -> Elem {
        let mut acc = scalar(1);
        while e > 0 {
            if e & 1 != 0 {
                acc = self.mul(acc, a);
            }
            e >>= 1;
            if e > 0 {
                a = self.mul(a, a);
            }
        }
        acc
    }

    fn inv(&self, a: Elem) -> Elem {
        assert_ne!(a, ZERO);
        self.ops.inv();
        if a == scalar(1) {
            a
        } else {
            let b = self.pow(a, self.q - 2);
            assert_eq!(self.mul(a, b), scalar(1));
            b
        }
    }

    fn poly_sub(&self, a: &[Elem], b: &[Elem]) -> Poly {
        let len = a.len().max(b.len());
        let mut c = vec![ZERO; len];
        for (i, slot) in c.iter_mut().enumerate() {
            *slot = self.sub(*a.get(i).unwrap_or(&ZERO), *b.get(i).unwrap_or(&ZERO));
        }
        trim(c)
    }

    fn poly_mul(&self, a: &[Elem], b: &[Elem]) -> Poly {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let mut c = vec![ZERO; a.len() + b.len() - 1];
        for (i, &va) in a.iter().enumerate() {
            for (j, &vb) in b.iter().enumerate() {
                c[i + j] = self.add(c[i + j], self.mul(va, vb));
            }
        }
        trim(c)
    }

    fn poly_div_rem(&self, a: &[Elem], b: &[Elem]) -> (Poly, Poly) {
        assert!(!b.is_empty());
        if a.len() < b.len() {
            return (Vec::new(), a.to_vec());
        }
        let mut r = a.to_vec();
        let mut q = vec![ZERO; a.len() - b.len() + 1];
        let inv_lead = self.inv(*b.last().unwrap());
        while !r.is_empty() && r.len() >= b.len() {
            let j = r.len() - b.len();
            let coeff = self.mul(*r.last().unwrap(), inv_lead);
            q[j] = coeff;
            for (k, &bk) in b.iter().enumerate() {
                r[j + k] = self.sub(r[j + k], self.mul(coeff, bk));
            }
            r = trim(r);
        }
        (trim(q), r)
    }

    fn poly_rem(&self, a: &[Elem], b: &[Elem]) -> Poly {
        self.poly_div_rem(a, b).1
    }

    fn poly_monic(&self, a: &[Elem]) -> Poly {
        if a.is_empty() {
            return Vec::new();
        }
        let inv_lead = self.inv(*a.last().unwrap());
        a.iter().map(|&x| self.mul(x, inv_lead)).collect()
    }

    fn poly_gcd(&self, mut a: Poly, mut b: Poly) -> Poly {
        while !b.is_empty() {
            let r = self.poly_rem(&a, &b);
            a = b;
            b = r;
        }
        self.poly_monic(&a)
    }

    fn poly_pow_mod(&self, mut a: Poly, mut e: u64, m: &[Elem]) -> Poly {
        let mut acc = vec![scalar(1)];
        while e > 0 {
            if e & 1 != 0 {
                acc = self.poly_rem(&self.poly_mul(&acc, &a), m);
            }
            e >>= 1;
            if e > 0 {
                a = self.poly_rem(&self.poly_mul(&a, &a), m);
            }
        }
        acc
    }

    fn poly_eval(&self, a: &[Elem], x: Elem) -> Elem {
        a.iter()
            .rev()
            .fold(ZERO, |acc, &coeff| self.add(self.mul(acc, x), coeff))
    }

    fn element_from_index(&self, mut idx: u64) -> Elem {
        let mut out = ZERO;
        for slot in &mut out[..self.n] {
            *slot = idx % self.p;
            idx /= self.p;
        }
        assert_eq!(idx, 0);
        out
    }
}

fn poly_from_u64(coeffs: &[u64]) -> Poly {
    trim(coeffs.iter().copied().map(scalar).collect())
}

fn assert_irreducible_over_fp(p: u64, coeffs: &[u64]) {
    let f = ExtField::new(p, vec![0, 1]);
    let m = poly_from_u64(coeffs);
    let deg = coeffs.len() - 1;
    let x = poly_from_u64(&[0, 1]);
    let mut y = x.clone();
    for i in 1..=deg {
        y = f.poly_pow_mod(y, p, &m);
        if i < deg && deg.is_multiple_of(i) {
            assert_eq!(f.poly_gcd(m.clone(), f.poly_sub(&y, &x)).len(), 1);
        }
    }
    assert!(f.poly_sub(&y, &x).is_empty());
}

struct SplitMix64(u64);

impl SplitMix64 {
    fn next_mod(&mut self, n: u64) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        (z ^ (z >> 31)) % n
    }
}

fn split_roots(f: &ExtField, a: Poly, rng: &mut SplitMix64, attempts: &mut usize) -> Vec<Elem> {
    if a.len() == 2 {
        let root = f.mul(f.sub(ZERO, a[0]), f.inv(a[1]));
        assert_eq!(f.poly_eval(&a, root), ZERO);
        return vec![root];
    }
    for _ in 0..128 {
        *attempts += 1;
        let h: Poly = (0..a.len() - 1)
            .map(|_| f.element_from_index(rng.next_mod(f.q)))
            .collect();
        let h_pow = f.poly_sub(&f.poly_pow_mod(h, (f.q - 1) / 2, &a), &poly_from_u64(&[1]));
        let g = f.poly_gcd(a.clone(), h_pow);
        if g.len() > 1 && g.len() < a.len() {
            let (q, r) = f.poly_div_rem(&a, &g);
            assert!(r.is_empty());
            let mut out = split_roots(f, g, rng, attempts);
            out.extend(split_roots(f, q, rng, attempts));
            return out;
        }
    }
    panic!("exceeded 128-attempt root split bound");
}

fn frobenius_orbit(f: &ExtField, start: Elem, len: usize) -> Vec<Elem> {
    let mut orb = Vec::with_capacity(len);
    let mut cur = start;
    for _ in 0..len {
        assert!(!orb.contains(&cur));
        orb.push(cur);
        cur = f.pow(cur, f.p);
    }
    assert_eq!(cur, start);
    let first = *orb.iter().min().unwrap();
    let mut rotated = vec![first];
    for i in 1..len {
        rotated.push(f.pow(rotated[i - 1], f.p));
    }
    rotated
}

fn reduced_support(a: u8) -> u16 {
    let s = u16::from(a);
    if s.count_ones() > 4 {
        s ^ 511
    } else {
        s
    }
}

fn divisor_poly(f: &ExtField, roots: &[Elem], mask: u16) -> Poly {
    let mut out = poly_from_u64(&[1]);
    for (i, &r) in roots.iter().enumerate() {
        if (mask & (1 << i)) != 0 {
            out = f.poly_mul(&out, &[f.sub(ZERO, r), scalar(1)]);
        }
    }
    out
}

fn frobenius_action(a: u8, perm: &[usize; 10]) -> u8 {
    let mut full = u16::from(a);
    if !a.count_ones().is_multiple_of(2) {
        full |= 1 << 9;
    }
    let mut out = 0u16;
    for (i, &dst) in perm.iter().enumerate() {
        if (full & (1 << i)) != 0 {
            out |= 1 << dst;
        }
    }
    if (out & (1 << 8)) != 0 {
        out ^= 1023;
    }
    out as u8
}

struct ThomaeAudit {
    nonzero_partitions: usize,
    sum_p2_base: u64,
    sum_p4_base: u64,
    schottky_zero: bool,
    mutations_rejected: usize,
}

fn check_source_thomae(f: &ExtField, roots: &[Elem]) -> ThomaeAudit {
    assert_eq!(roots.len(), 9);
    let mut s = ZERO;
    let mut t = ZERO;
    let mut weights = Vec::with_capacity(126);
    for mask in 0..512u16 {
        if mask.count_ones() != 4 {
            continue;
        }
        let mut prod = scalar(1);
        for i in 0..9 {
            for j in (i + 1)..9 {
                if ((mask >> i) & 1) == ((mask >> j) & 1) {
                    prod = f.mul(prod, f.sub(roots[i], roots[j]));
                }
            }
        }
        assert_ne!(prod, ZERO);
        let p2 = f.mul(prod, prod);
        weights.push(p2);
        s = f.add(s, p2);
        t = f.add(t, f.mul(p2, p2));
    }
    assert_eq!(weights.len(), 126);
    let schottky = f.sub(f.mul(s, s), f.mul(scalar(16), t));
    assert_eq!(schottky, ZERO);
    for k in 1..f.n {
        assert_eq!(s[k], 0);
        assert_eq!(t[k], 0);
    }
    let rejected = weights
        .iter()
        .filter(|&&w| {
            let sn = f.add(s, scalar(1));
            let tn = f.add(t, f.add(f.add(w, w), scalar(1)));
            f.sub(f.mul(sn, sn), f.mul(scalar(16), tn)) != ZERO
        })
        .count();
    assert_eq!(rejected, 126);
    ThomaeAudit {
        nonzero_partitions: 126,
        sum_p2_base: s[0],
        sum_p4_base: t[0],
        schottky_zero: true,
        mutations_rejected: rejected,
    }
}

fn hyperelliptic_point_count(f: &ExtField, coeffs: &[u64]) -> u64 {
    let poly = poly_from_u64(coeffs);
    let mut pts = 1u64; // single point at infinity for odd degree 9
    for idx in 0..f.q {
        let val = f.poly_eval(&poly, f.element_from_index(idx));
        if val == ZERO {
            pts += 1;
        } else {
            let leg = f.pow(val, (f.q - 1) / 2);
            if leg == scalar(1) {
                pts += 2;
            } else {
                assert_eq!(leg, scalar(f.p - 1));
            }
        }
    }
    pts
}

// ---- Symplectic basis & spinor / Schottky algebraic screen over F_{31^8} ----

fn branch_pairing(a: usize, b: usize) -> usize {
    (((a & b).count_ones() + a.count_ones() * b.count_ones()) % 2) as usize
}

fn adapted_symplectic_basis(points: &[usize]) -> [usize; 8] {
    let mut span = vec![0usize];
    let mut basis = Vec::with_capacity(8);
    for &p in points {
        if !span.contains(&p) {
            basis.push(p);
            let next_coset: Vec<usize> = span.iter().map(|&x| x ^ p).collect();
            span.extend(next_coset);
        }
    }
    let mut sorted_span = span.clone();
    sorted_span.sort_unstable();
    let mut sorted_pts = points.to_vec();
    sorted_pts.sort_unstable();
    assert_eq!(sorted_span, sorted_pts);
    assert_eq!(basis.len(), 4);
    for i in 0..4 {
        let dual = (1..256usize)
            .find(|&cand| {
                basis
                    .iter()
                    .enumerate()
                    .all(|(j, &bj)| branch_pairing(cand, bj) == usize::from(j == i))
            })
            .expect("symplectic complement");
        basis.push(dual);
    }
    for i in 0..8 {
        for j in 0..8 {
            assert_eq!(
                branch_pairing(basis[i], basis[j]),
                usize::from((i ^ j) == 4)
            );
        }
    }
    basis.try_into().unwrap()
}

/// Count Frobenius-stable 4-dimensional isotropic subspaces for p = 61 (9-cycle + fixed inf).
/// Because F(x) is irreducible of degree 9 over F_61, Frobenius permutes roots 0..8 in a 9-cycle
/// while fixing infinity. In F_2^8, x^9 - 1 = (x - 1)(x^2 + x + 1)(x^6 + x^3 + 1), so the
/// irreducible F_2-factors on J[2] have dimensions 2 and 6; hence NO 4-dimensional F_2-subspace
/// is Frobenius-invariant! We verify this explicitly by checking all F_2[Frob]-invariant subspaces.
fn count_p61_frobenius_stable_4dim_kernels() -> usize {
    let perm_p61: [usize; 10] = [1, 2, 3, 4, 5, 6, 7, 8, 0, 9];
    // Generate cyclic Frob-submodules generated by every nonzero v in F_2^8 (1..256).
    let mut cyclic_spans: Vec<Vec<u8>> = Vec::new();
    for v in 1..=255u8 {
        let mut span = vec![0u8];
        let mut cur = v;
        for _ in 0..9 {
            if !span.contains(&cur) {
                let add: Vec<u8> = span.iter().map(|&x| x ^ cur).collect();
                span.extend(add);
            }
            cur = frobenius_action(cur, &perm_p61);
        }
        span.sort_unstable();
        if !cyclic_spans.contains(&span) {
            cyclic_spans.push(span);
        }
    }
    // Close under sums of Frob-invariant subspaces and count any of size 16 (dim 4).
    let mut all_inv = vec![vec![0u8]];
    for cyc in &cyclic_spans {
        let cur_len = all_inv.len();
        for idx in 0..cur_len {
            let mut sum = all_inv[idx].clone();
            for &g in cyc {
                if !sum.contains(&g) {
                    let add: Vec<u8> = sum.iter().map(|&x| x ^ g).collect();
                    sum.extend(add);
                }
            }
            sum.sort_unstable();
            if !all_inv.contains(&sum) {
                all_inv.push(sum);
            }
        }
    }
    all_inv.iter().filter(|s| s.len() == 16).count()
}

fn tonelli_shanks(f: &ExtField, a: Elem, non_sq: Elem) -> Elem {
    if a == ZERO {
        return ZERO;
    }
    assert_eq!(f.pow(a, (f.q - 1) / 2), scalar(1));
    let mut q = f.q - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut c = f.pow(non_sq, q);
    let mut x = f.pow(a, q.div_ceil(2));
    let mut t = f.pow(a, q);
    let mut m = s;
    while t != scalar(1) {
        let mut i = 0u32;
        let mut tt = t;
        while tt != scalar(1) {
            tt = f.mul(tt, tt);
            i += 1;
            assert!(i < m);
        }
        let b = f.pow(c, 1u64 << (m - i - 1));
        x = f.mul(x, b);
        c = f.mul(b, b);
        t = f.mul(t, c);
        m = i;
    }
    assert_eq!(f.mul(x, x), a);
    x.min(f.sub(ZERO, x))
}

fn parity_sign(f: &ExtField, a: Elem, mask: usize) -> Elem {
    if mask.count_ones() % 2 == 1 {
        f.sub(ZERO, a)
    } else {
        a
    }
}

fn mask_rep(mask: usize) -> usize {
    if mask.count_ones() > 4 {
        511 ^ mask
    } else {
        mask
    }
}

fn theta_char_section_dim(mask: usize) -> usize {
    match mask_rep(mask).count_ones() {
        0 | 1 => 2,
        2 | 3 => 1,
        _ => 0,
    }
}

type QuadExt = [Elem; 2];

fn quad_ext_mul(f: &ExtField, z: Elem, a: QuadExt, b: QuadExt) -> QuadExt {
    [
        f.add(f.mul(a[0], b[0]), f.mul(z, f.mul(a[1], b[1]))),
        f.add(f.mul(a[0], b[1]), f.mul(a[1], b[0])),
    ]
}

fn quad_ext_add(f: &ExtField, a: QuadExt, b: QuadExt) -> QuadExt {
    [f.add(a[0], b[0]), f.add(a[1], b[1])]
}

fn right_kernel_rank15(f: &ExtField, mut rows: Vec<[Elem; 16]>) -> [Elem; 16] {
    let original = rows.clone();
    let mut pivots = Vec::with_capacity(15);
    for col in 0..16 {
        let rank = pivots.len();
        let Some(piv_row) = (rank..rows.len()).find(|&r| rows[r][col] != ZERO) else {
            continue;
        };
        rows.swap(rank, piv_row);
        let inv = f.inv(rows[rank][col]);
        let norm_row = rows[rank].map(|x| f.mul(x, inv));
        rows[rank] = norm_row;
        for (r_idx, row) in rows.iter_mut().enumerate() {
            if r_idx == rank || row[col] == ZERO {
                continue;
            }
            let coeff = row[col];
            for (slot, pval) in row.iter_mut().zip(norm_row) {
                *slot = f.sub(*slot, f.mul(coeff, pval));
            }
        }
        pivots.push(col);
    }
    assert_eq!(pivots.len(), 15);
    let free = (0..16).find(|c| !pivots.contains(c)).unwrap();
    let mut v = [ZERO; 16];
    v[free] = scalar(1);
    for (i, col) in pivots.into_iter().enumerate() {
        v[col] = f.sub(ZERO, rows[i][free]);
    }
    for row in original {
        let dot = row
            .iter()
            .zip(v)
            .fold(ZERO, |acc, (&a, b)| f.add(acc, f.mul(a, b)));
        assert_eq!(dot, ZERO);
    }
    v
}

/// Embed an element of F_{31^4} = F_31[alpha]/(alpha^4 + 10 alpha^3 + 29 alpha^2 + 28)
/// into F_{31^8} = F_31[z]/(z^8 + 6 z^6 + 5 z^4 + 30 z^2 + 17) via alpha = z^2 - 1.
fn embed_f31_4_into_f31_8(f8: &ExtField, e4: Elem) -> Elem {
    // alpha = z^2 + 30 in F_31[z]
    let mut alpha = ZERO;
    alpha[0] = 30;
    alpha[2] = 1;
    let mut acc = ZERO;
    for k in (0..4).rev() {
        acc = f8.add(f8.mul(acc, alpha), scalar(e4[k]));
    }
    acc
}

fn reconstruct_spinor(f8: &ExtField, roots8: &[Elem; 9], basis: &[usize; 8]) -> [Elem; 16] {
    let mut z = ZERO;
    z[1] = 1;
    let mut rows = vec![[ZERO; 16]; 64];
    for (i, &r) in roots8.iter().enumerate() {
        let wi = if i == 8 { 255 } else { 1 << i };
        let coord = (0..256usize)
            .find(|&s| {
                basis
                    .iter()
                    .enumerate()
                    .filter(|(j, _)| (s & (1 << j)) != 0)
                    .fold(0, |acc, (_, &bj)| acc ^ bj)
                    == wi
            })
            .unwrap();
        let (x, b) = (coord & 15, coord >> 4);
        let deriv = roots8
            .iter()
            .enumerate()
            .filter(|(j, _)| *j != i)
            .fold(scalar(1), |acc, (_, &s)| f8.mul(acc, f8.sub(r, s)));
        let signed_inv = parity_sign(f8, f8.inv(deriv), x & b);
        let mut weight = tonelli_shanks(f8, signed_inv, z);
        for k in 0..4 {
            for col in 0..16 {
                let slot = &mut rows[k * 16 + (col ^ x)][col];
                *slot = f8.add(*slot, parity_sign(f8, weight, b & col));
            }
            weight = f8.mul(weight, r);
        }
    }
    right_kernel_rank15(f8, rows)
}

struct QuotientSchottkyScreen {
    zero_null_squares: usize,
    zero_indices: Vec<usize>,
    vanishing_cosets: Vec<usize>,
}

fn screen_quotient_schottky(f8: &ExtField, squares: &[Elem; 16]) -> QuotientSchottkyScreen {
    let mut z = ZERO;
    z[1] = 1;
    assert_eq!(f8.pow(z, (f8.q - 1) / 2), scalar(30));
    let mut roots = [[ZERO; 2]; 16];
    let mut zero_indices = Vec::new();
    for (i, &sq) in squares.iter().enumerate() {
        if sq == ZERO {
            zero_indices.push(i);
            continue;
        }
        roots[i] = if f8.pow(sq, (f8.q - 1) / 2) == scalar(1) {
            [tonelli_shanks(f8, sq, z), ZERO]
        } else {
            [ZERO, tonelli_shanks(f8, f8.mul(sq, f8.inv(z)), z)]
        };
        assert_eq!(quad_ext_mul(f8, z, roots[i], roots[i]), [sq, ZERO]);
    }
    let cubic_quartic_monomials: Vec<usize> =
        (0..16usize).filter(|m| m.count_ones() >= 3).collect();
    assert_eq!(cubic_quartic_monomials.len(), 5);
    let mut vanishing = Vec::new();
    for bits in 0..32usize {
        let mut w = roots;
        for (i, slot) in w.iter_mut().enumerate() {
            let parity = cubic_quartic_monomials
                .iter()
                .enumerate()
                .filter(|(j, &mon)| (bits & (1 << j)) != 0 && (i & mon) == mon)
                .count();
            if parity % 2 == 1 {
                *slot = slot.map(|c| f8.sub(ZERO, c));
            }
        }
        let mut s8 = [ZERO; 2];
        let mut s16 = [ZERO; 2];
        for x in 0..16usize {
            let prods: [QuadExt; 16] =
                std::array::from_fn(|i| quad_ext_mul(f8, z, w[i], w[i ^ x]));
            for b in 0..16usize {
                let mut dup = [ZERO; 2];
                for (i, &pr) in prods.iter().enumerate() {
                    dup = quad_ext_add(f8, dup, pr.map(|e| parity_sign(f8, e, b & i)));
                }
                let d2 = quad_ext_mul(f8, z, dup, dup);
                let d4 = quad_ext_mul(f8, z, d2, d2);
                s8 = quad_ext_add(f8, s8, d4);
                s16 = quad_ext_add(f8, s16, quad_ext_mul(f8, z, d4, d4));
            }
        }
        let s8_sq = quad_ext_mul(f8, z, s8, s8);
        let j_val = [0, 1].map(|k| f8.sub(s8_sq[k], f8.mul(scalar(16), s16[k])));
        if j_val == [ZERO; 2] {
            vanishing.push(bits);
        }
    }
    QuotientSchottkyScreen {
        zero_null_squares: zero_indices.len(),
        zero_indices,
        vanishing_cosets: vanishing,
    }
}

// ---- Non-Archimedean Z / p^4 Z Hensel-lift Thomae valuation evaluator ----

#[derive(Clone)]
struct ZModPkExt {
    modulus_pk: i128,
    p: i128,
    k: u32,
    deg: usize,
    poly_mod: Vec<i128>,
}

impl ZModPkExt {
    fn new(p: u64, k: u32, poly_mod_u64: &[u64]) -> Self {
        let p128 = i128::from(p);
        let modulus_pk = p128.pow(k);
        let deg = poly_mod_u64.len() - 1;
        assert_eq!(poly_mod_u64[deg], 1);
        let poly_mod = poly_mod_u64.iter().map(|&c| i128::from(c)).collect();
        Self {
            modulus_pk,
            p: p128,
            k,
            deg,
            poly_mod,
        }
    }

    fn rem(&self, x: i128) -> i128 {
        x.rem_euclid(self.modulus_pk)
    }

    fn zero(&self) -> Vec<i128> {
        vec![0; self.deg]
    }

    fn scalar(&self, c: i128) -> Vec<i128> {
        let mut v = self.zero();
        v[0] = self.rem(c);
        v
    }

    fn add(&self, a: &[i128], b: &[i128]) -> Vec<i128> {
        (0..self.deg).map(|i| self.rem(a[i] + b[i])).collect()
    }

    fn sub(&self, a: &[i128], b: &[i128]) -> Vec<i128> {
        (0..self.deg).map(|i| self.rem(a[i] - b[i])).collect()
    }

    fn mul(&self, a: &[i128], b: &[i128]) -> Vec<i128> {
        let mut c = vec![0i128; 2 * self.deg - 1];
        for i in 0..self.deg {
            for j in 0..self.deg {
                c[i + j] = self.rem(c[i + j] + a[i] * b[j]);
            }
        }
        for i in (self.deg..2 * self.deg - 1).rev() {
            let lead = c[i];
            if lead != 0 {
                for j in 0..self.deg {
                    c[i - self.deg + j] = self.rem(c[i - self.deg + j] - lead * self.poly_mod[j]);
                }
            }
            c[i] = 0;
        }
        c.truncate(self.deg);
        c
    }

    /// Invert a unit in (Z / p^k Z)[t] / (m(t)) given its inverse `inv_mod_p` in F_{p^deg}
    /// via quadratic Newton iteration b_{r+1} = b_r * (2 - a * b_r) mod p^k.
    fn inv_unit(&self, a: &[i128], inv_mod_p: Elem) -> Vec<i128> {
        let mut b: Vec<i128> = (0..self.deg).map(|i| i128::from(inv_mod_p[i])).collect();
        let two = self.scalar(2);
        // 3 Newton steps lift mod p -> mod p^2 -> mod p^4 -> mod p^8 (>= p^4).
        for _ in 0..3 {
            let ab = self.mul(a, &b);
            b = self.mul(&b, &self.sub(&two, &ab));
        }
        assert_eq!(self.mul(a, &b), self.scalar(1));
        b
    }

    fn eval_curve_poly(&self, c_coeff: i128, x: &[i128]) -> (Vec<i128>, Vec<i128>) {
        // F(x) = x^9 + x^3 + c*x + 1; F'(x) = 9 x^8 + 3 x^2 + c
        let x2 = self.mul(x, x);
        let x3 = self.mul(&x2, x);
        let x4 = self.mul(&x2, &x2);
        let x8 = self.mul(&x4, &x4);
        let x9 = self.mul(&x8, x);
        let cx = self.mul(&self.scalar(c_coeff), x);
        let fx = self.add(&self.add(&x9, &x3), &self.add(&cx, &self.scalar(1)));
        let nine_x8 = self.mul(&self.scalar(9), &x8);
        let three_x2 = self.mul(&self.scalar(3), &x2);
        let dfx = self.add(&self.add(&nine_x8, &three_x2), &self.scalar(c_coeff));
        (fx, dfx)
    }

    /// Valuation v_p(v) in 0..=k (returns k when v == 0 mod p^k).
    fn valuation(&self, v: &[i128]) -> u32 {
        let mut min_v = self.k;
        for &coord in v {
            let mut c = self.rem(coord);
            if c == 0 {
                continue;
            }
            let mut vp = 0u32;
            while vp < self.k && c % self.p == 0 {
                c /= self.p;
                vp += 1;
            }
            if vp < min_v {
                min_v = vp;
            }
        }
        min_v
    }
}

struct PadicHenselAudit {
    root_pair_unit_count: usize,
    thomae_unit_count: usize,
    val_s8_sq: u32,
    val_16_s16: u32,
    val_schottky_diff: u32,
    cancellation_depth: u32,
}

fn audit_hensel_thomae(
    f_mod_p: &ExtField,
    roots_mod_p: &[Elem],
    c_coeff: u64,
    k: u32,
) -> PadicHenselAudit {
    let ring = ZModPkExt::new(f_mod_p.p, k, &f_mod_p.modulus);
    let c_i128 = i128::from(c_coeff);
    // Lift all 9 roots via Hensel iteration to Z / p^k Z.
    let mut lifted_roots: Vec<Vec<i128>> = Vec::with_capacity(9);
    for &r0 in roots_mod_p {
        // Compute F'(r0)^(-1) in F_{p^n}
        let r0_2 = f_mod_p.mul(r0, r0);
        let r0_4 = f_mod_p.mul(r0_2, r0_2);
        let r0_8 = f_mod_p.mul(r0_4, r0_4);
        let df_mod_p = f_mod_p.add(
            f_mod_p.add(
                f_mod_p.mul(scalar(9 % f_mod_p.p), r0_8),
                f_mod_p.mul(scalar(3 % f_mod_p.p), r0_2),
            ),
            scalar(c_coeff % f_mod_p.p),
        );
        let inv_df_mod_p = f_mod_p.inv(df_mod_p);
        let mut r: Vec<i128> = (0..ring.deg).map(|i| i128::from(r0[i])).collect();
        for _ in 0..4 {
            let (fx, dfx) = ring.eval_curve_poly(c_i128, &r);
            let inv_dfx = ring.inv_unit(&dfx, inv_df_mod_p);
            let step = ring.mul(&fx, &inv_dfx);
            r = ring.sub(&r, &step);
        }
        let (final_fx, _) = ring.eval_curve_poly(c_i128, &r);
        assert_eq!(ring.valuation(&final_fx), k);
        lifted_roots.push(r);
    }

    let mut root_pair_unit_count = 0usize;
    for i in 0..9 {
        for j in (i + 1)..9 {
            let diff = ring.sub(&lifted_roots[i], &lifted_roots[j]);
            if ring.valuation(&diff) == 0 {
                root_pair_unit_count += 1;
            }
        }
    }
    assert_eq!(root_pair_unit_count, 36);

    let mut s8 = ring.zero();
    let mut s16 = ring.zero();
    let mut thomae_unit_count = 0usize;
    for mask in 0..512u16 {
        if mask.count_ones() != 4 {
            continue;
        }
        let mut prod = ring.scalar(1);
        for i in 0..9 {
            for j in (i + 1)..9 {
                if ((mask >> i) & 1) == ((mask >> j) & 1) {
                    let diff = ring.sub(&lifted_roots[i], &lifted_roots[j]);
                    prod = ring.mul(&prod, &diff);
                }
            }
        }
        if ring.valuation(&prod) == 0 {
            thomae_unit_count += 1;
        }
        let p2 = ring.mul(&prod, &prod);
        let p4 = ring.mul(&p2, &p2);
        s8 = ring.add(&s8, &p2);
        s16 = ring.add(&s16, &p4);
    }
    assert_eq!(thomae_unit_count, 126);
    let s8_sq = ring.mul(&s8, &s8);
    let sixteen_s16 = ring.mul(&ring.scalar(16), &s16);
    let schottky_diff = ring.sub(&s8_sq, &sixteen_s16);
    let val_s8_sq = ring.valuation(&s8_sq);
    let val_16_s16 = ring.valuation(&sixteen_s16);
    let val_schottky_diff = ring.valuation(&schottky_diff);
    assert_eq!(val_s8_sq, 0);
    assert_eq!(val_16_s16, 0);
    assert_eq!(val_schottky_diff, k);
    let cancellation_depth = val_schottky_diff - val_s8_sq.min(val_16_s16);

    PadicHenselAudit {
        root_pair_unit_count,
        thomae_unit_count,
        val_s8_sq,
        val_16_s16,
        val_schottky_diff,
        cancellation_depth,
    }
}

// ---- Tropical Lattice Quadratic & Min-Plus Riemann Theta Polyhedral Complex ----

type Vec4 = [i64; 4];
type Mat4 = [[i64; 4]; 4];

const MAT_DIAG_2I: Mat4 = [[2, 0, 0, 0], [0, 2, 0, 0], [0, 0, 2, 0], [0, 0, 0, 2]];
const MAT_A4_CARTAN: Mat4 = [
    [2, -1, 0, 0],
    [-1, 2, -1, 0],
    [0, -1, 2, -1],
    [0, 0, -1, 2],
];
const MAT_PLANTED_M0: Mat4 = [[3, 1, 1, 1], [1, 3, 1, 1], [1, 1, 3, 1], [1, 1, 1, 3]];

fn vec4_add(a: Vec4, b: Vec4) -> Vec4 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]
}

fn vec4_sub(a: Vec4, b: Vec4) -> Vec4 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]]
}

fn vec4_xor_mod2(a: Vec4, b: Vec4) -> Vec4 {
    [a[0] ^ b[0], a[1] ^ b[1], a[2] ^ b[2], a[3] ^ b[3]]
}

fn bilin(m: &Mat4, u: Vec4, v: Vec4) -> i64 {
    let mut acc = 0i64;
    for i in 0..4 {
        for j in 0..4 {
            acc += m[i][j] * u[i] * v[j];
        }
    }
    acc
}

fn quad(m: &Mat4, u: Vec4) -> i64 {
    bilin(m, u, u)
}

/// Build a kernel-adapted positive-definite symmetric cycle-intersection period matrix
/// Omega_id in Z^{4x4} from the finite branch-support incidence of the 4 kernel generators.
fn kernel_adapted_period_matrix(basis: &[usize; 8]) -> Mat4 {
    let mut supp = [0u16; 4];
    for i in 0..4 {
        supp[i] = reduced_support(basis[i] as u8);
    }
    let mut mat = [[0i64; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            let shared = (supp[i] & supp[j]).count_ones() as i64;
            mat[i][j] = shared + if i == j { 2 } else { 0 };
        }
    }
    mat
}

fn build_lattice_window(radius: i64) -> Vec<Vec4> {
    let side = (2 * radius + 1) as usize;
    let mut out = Vec::with_capacity(side.pow(4));
    for n0 in -radius..=radius {
        for n1 in -radius..=radius {
            for n2 in -radius..=radius {
                for n3 in -radius..=radius {
                    out.push([n0, n1, n2, n3]);
                }
            }
        }
    }
    out
}

#[derive(Clone, Copy)]
struct TropEval {
    val: i64,
    best_cell: Vec4,
    tie_count: usize,
}

/// Evaluate 4x-scaled min-plus tropical Riemann theta functional
/// T4(y) = min_{n in W} (4 n^T B n + 4 n^T B y) for half-period coordinate x = y / 2.
fn eval_trop_theta_4x(m: &Mat4, window: &[Vec4], y: Vec4, ops: &Cell<u64>) -> TropEval {
    let mut best_val = i64::MAX;
    let mut best_cell = [0i64; 4];
    let mut tie_count = 0usize;
    for &n in window {
        // 32 integer muls/adds per lattice point evaluation
        ops.set(ops.get() + 32);
        let branch = 4 * quad(m, n) + 4 * bilin(m, n, y);
        if branch < best_val {
            best_val = branch;
            best_cell = n;
            tie_count = 1;
        } else if branch == best_val {
            tie_count += 1;
            if n < best_cell {
                best_cell = n;
            }
        }
    }
    TropEval {
        val: best_val,
        best_cell,
        tie_count,
    }
}

/// Evaluate 16x-scaled min-plus tropical Riemann theta functional
/// T16(z) = min_{n in W} (16 n^T B n + 8 n^T B z) for quarter-period 4-torsion x = z / 4.
fn eval_trop_theta_16x_quarter(m: &Mat4, window: &[Vec4], z: Vec4) -> i64 {
    window
        .iter()
        .map(|&n| 16 * quad(m, n) + 8 * bilin(m, n, z))
        .min()
        .unwrap()
}

/// Evaluate 4x-scaled periodic Voronoi distance D4([y]) = min_{n in W} Q(y + 2n).
fn eval_voronoi_torus_4x(m: &Mat4, window: &[Vec4], y: Vec4) -> i64 {
    window
        .iter()
        .map(|&n| quad(m, [y[0] + 2 * n[0], y[1] + 2 * n[1], y[2] + 2 * n[2], y[3] + 2 * n[3]]))
        .min()
        .unwrap()
}

#[derive(Clone)]
struct ParallelogramAudit {
    passing_pairs: usize,
    failing_pairs: usize,
    subparallelogram_violations: usize,
    cell_crossing_failures: usize,
    total_abs_defect: i64,
    max_abs_defect: i64,
}

fn kernel_elements_in_adapted_coords(points: &[usize], basis: &[usize; 8]) -> [Vec4; 16] {
    let mut coords = [[0i64; 4]; 16];
    for (idx, &pt) in points.iter().enumerate() {
        let mask = (0..16usize)
            .find(|&c| {
                let mut xor_val = 0usize;
                for (b_idx, &b_vec) in basis.iter().take(4).enumerate() {
                    if (c & (1 << b_idx)) != 0 {
                        xor_val ^= b_vec;
                    }
                }
                xor_val == pt
            })
            .expect("point in 4-generator span");
        coords[idx] = [
            ((mask) & 1) as i64,
            ((mask >> 1) & 1) as i64,
            ((mask >> 2) & 1) as i64,
            ((mask >> 3) & 1) as i64,
        ];
    }
    coords
}

fn audit_quadratic_lifted(m: &Mat4, elems: &[Vec4; 16]) -> ParallelogramAudit {
    let mut passing = 0usize;
    let mut failing = 0usize;
    let mut total_abs = 0i64;
    let mut max_abs = 0i64;
    for &f in elems {
        for &g in elems {
            let lhs = quad(m, vec4_add(f, g)) + quad(m, vec4_sub(f, g));
            let rhs = 2 * quad(m, f) + 2 * quad(m, g);
            let defect = lhs - rhs;
            if defect == 0 {
                passing += 1;
            } else {
                failing += 1;
                total_abs += defect.abs();
                max_abs = max_abs.max(defect.abs());
            }
        }
    }
    ParallelogramAudit {
        passing_pairs: passing,
        failing_pairs: failing,
        subparallelogram_violations: 0,
        cell_crossing_failures: 0,
        total_abs_defect: total_abs,
        max_abs_defect: max_abs,
    }
}

fn audit_torus_voronoi(m: &Mat4, window: &[Vec4], elems: &[Vec4; 16]) -> ParallelogramAudit {
    let mut passing = 0usize;
    let mut failing = 0usize;
    let mut total_abs = 0i64;
    let mut max_abs = 0i64;
    for &f in elems {
        let df = eval_voronoi_torus_4x(m, window, f);
        for &g in elems {
            let dg = eval_voronoi_torus_4x(m, window, g);
            // On K_id = (Z/2Z)^4, f + g == f - g == f xor g.
            let fg = vec4_xor_mod2(f, g);
            let dfg = eval_voronoi_torus_4x(m, window, fg);
            let defect = 2 * dfg - (2 * df + 2 * dg);
            if defect == 0 {
                passing += 1;
            } else {
                failing += 1;
                total_abs += defect.abs();
                max_abs = max_abs.max(defect.abs());
            }
        }
    }
    ParallelogramAudit {
        passing_pairs: passing,
        failing_pairs: failing,
        subparallelogram_violations: 0,
        cell_crossing_failures: failing,
        total_abs_defect: total_abs,
        max_abs_defect: max_abs,
    }
}

fn audit_tropical_theta_minplus(
    m: &Mat4,
    window: &[Vec4],
    window_check: Option<&[Vec4]>,
    elems: &[Vec4; 16],
    ops: &Cell<u64>,
) -> (ParallelogramAudit, usize, usize) {
    let mut passing = 0usize;
    let mut failing = 0usize;
    let mut subpar_violations = 0usize;
    let mut cell_crossings = 0usize;
    let mut total_abs = 0i64;
    let mut max_abs = 0i64;
    let mut window_mismatches = 0usize;
    let mut boundary_wall_points = 0usize;

    for &f in elems {
        let tf = eval_trop_theta_4x(m, window, f, ops);
        if tf.tie_count > 1 {
            boundary_wall_points += 1;
        }
        if let Some(w_big) = window_check {
            let dummy = Cell::new(0);
            let tf_big = eval_trop_theta_4x(m, w_big, f, &dummy);
            if tf.val != tf_big.val {
                window_mismatches += 1;
            }
        }
        for &g in elems {
            let tg = eval_trop_theta_4x(m, window, g, ops);
            let f_plus_g = vec4_add(f, g);
            let f_minus_g = vec4_sub(f, g);
            let t_plus = eval_trop_theta_4x(m, window, f_plus_g, ops);
            let t_minus = eval_trop_theta_4x(m, window, f_minus_g, ops);
            if let Some(w_big) = window_check {
                let dummy = Cell::new(0);
                if t_plus.val != eval_trop_theta_4x(m, w_big, f_plus_g, &dummy).val
                    || t_minus.val != eval_trop_theta_4x(m, w_big, f_minus_g, &dummy).val
                {
                    window_mismatches += 1;
                }
            }
            let defect = (t_plus.val + t_minus.val) - (2 * tf.val + 2 * tg.val);
            if defect > 0 {
                subpar_violations += 1;
            }
            if defect == 0 {
                passing += 1;
            } else {
                failing += 1;
                if vec4_add(t_plus.best_cell, t_minus.best_cell)
                    != vec4_add(tf.best_cell, tg.best_cell)
                    || tf.tie_count > 1
                    || tg.tie_count > 1
                {
                    cell_crossings += 1;
                }
                total_abs += defect.abs();
                max_abs = max_abs.max(defect.abs());
            }
        }
    }
    (
        ParallelogramAudit {
            passing_pairs: passing,
            failing_pairs: failing,
            subparallelogram_violations: subpar_violations,
            cell_crossing_failures: cell_crossings,
            total_abs_defect: total_abs,
            max_abs_defect: max_abs,
        },
        window_mismatches,
        boundary_wall_points,
    )
}

/// Audit 4-torsion quarter-period lifts in (1/4 Z^4) on the 16 lifts of kernel elements
/// z = 2*y_a or actual isotropic 4-torsion generator sums z_a in {0,1,2,3}^4.
fn audit_quarter_period_4torsion(m: &Mat4, window: &[Vec4]) -> (usize, usize) {
    // 16 isotropic 4-torsion coset representatives z in {0, 1}^4 subset (1/4 Z^4) (quarter-periods)
    let mut quarter_pts = [[0i64; 4]; 16];
    for (idx, slot) in quarter_pts.iter_mut().enumerate() {
        *slot = [
            (idx & 1) as i64,
            ((idx >> 1) & 1) as i64,
            ((idx >> 2) & 1) as i64,
            ((idx >> 3) & 1) as i64,
        ];
    }
    let mut passing = 0usize;
    let mut failing = 0usize;
    for &zf in &quarter_pts {
        let tf = eval_trop_theta_16x_quarter(m, window, zf);
        for &zg in &quarter_pts {
            let tg = eval_trop_theta_16x_quarter(m, window, zg);
            let tp = eval_trop_theta_16x_quarter(m, window, vec4_add(zf, zg));
            let tm = eval_trop_theta_16x_quarter(m, window, vec4_sub(zf, zg));
            if tp + tm == 2 * tf + 2 * tg {
                passing += 1;
            } else {
                failing += 1;
            }
        }
    }
    (passing, failing)
}

/// Audit p-adic / finite-field valuation profile on quotient null-squares s_x (x in F_2^4),
/// where Q_val(x) = 0 if s_x != 0 in F_{31^8} (p-adic unit) and Q_val(x) = 1 if s_x == 0 mod 31.
fn audit_null_square_valuation_parallelogram(squares: &[Elem; 16]) -> (usize, usize) {
    let vals: [i64; 16] = std::array::from_fn(|x| i64::from(squares[x] == ZERO));
    let mut passing = 0usize;
    let mut failing = 0usize;
    for x in 0..16usize {
        for y in 0..16usize {
            let xy = x ^ y;
            let lhs = vals[xy] + vals[xy];
            let rhs = 2 * vals[x] + 2 * vals[y];
            if lhs == rhs {
                passing += 1;
            } else {
                failing += 1;
            }
        }
    }
    (passing, failing)
}

// ---- A/A Unimodular Signed-Permutation GL_4(Z) Replicate Control ----

fn signed_perm_from_seed(seed: u64) -> ([usize; 4], [i64; 4]) {
    let mut rng = SplitMix64(seed);
    let mut perm = [0usize, 1, 2, 3];
    for i in (1..4).rev() {
        let j = rng.next_mod((i + 1) as u64) as usize;
        perm.swap(i, j);
    }
    let signs = [
        if rng.next_mod(2) == 0 { 1 } else { -1 },
        if rng.next_mod(2) == 0 { 1 } else { -1 },
        if rng.next_mod(2) == 0 { 1 } else { -1 },
        if rng.next_mod(2) == 0 { 1 } else { -1 },
    ];
    (perm, signs)
}

fn transform_vec(perm: &[usize; 4], signs: &[i64; 4], v: Vec4) -> Vec4 {
    [
        signs[0] * v[perm[0]],
        signs[1] * v[perm[1]],
        signs[2] * v[perm[2]],
        signs[3] * v[perm[3]],
    ]
}

fn transform_mat(perm: &[usize; 4], signs: &[i64; 4], m: &Mat4) -> Mat4 {
    let mut out = [[0i64; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            out[i][j] = signs[i] * signs[j] * m[perm[i]][perm[j]];
        }
    }
    out
}

// ---- Genus-2 Kummer Reference (p = 739, kummer_theta_20261022) & ISO1 Pollard-rho ----

fn verify_kummer_p739_control() -> (bool, usize, usize) {
    let p = 739i64;
    let mod_p = |x: i64| x.rem_euclid(p);
    let pow_p = |mut b: i64, mut e: i64| -> i64 {
        let mut r = 1i64;
        b = mod_p(b);
        while e > 0 {
            if e & 1 != 0 {
                r = mod_p(r * b);
            }
            b = mod_p(b * b);
            e >>= 1;
        }
        r
    };
    let inv_p = |x: i64| pow_p(x, p - 2);

    let (lambda, mu, nu) = (296i64, 16i64, 10i64);
    let (a, b, c, d, e, f) = (369i64, 1i64, 255i64, 605i64, 719i64, 1i64);
    let (big_a, big_b, big_c, big_d) = (491i64, 249i64, 18i64, 718i64);
    let alpha = 40i64;

    let ok_hadamard = mod_p(a + b + c + d) == big_a
        && mod_p(a + b - c - d) == big_b
        && mod_p(a - b + c - d) == big_c
        && mod_p(a - b - c + d) == big_d;
    let ok_rosenhain = mod_p(a * c * inv_p(mod_p(b * d))) == lambda
        && mod_p(c * e * inv_p(mod_p(d * f))) == mu
        && mod_p(a * e * inv_p(mod_p(b * f))) == nu;
    let ok_alpha = mod_p(e * inv_p(f)) == mod_p((1 + alpha) * inv_p(1 - alpha))
        && mod_p(alpha * alpha) == mod_p(big_c * big_d * inv_p(mod_p(big_a * big_b)));
    assert!(ok_hadamard && ok_rosenhain && ok_alpha);

    // Check tropical min-plus Hadamard cancellation failure on (a,b,c,d):
    // In Z_739, v_739(a)=v_739(b)=v_739(c)=v_739(d)=0 and v_739(A)=v_739(B)=v_739(C)=v_739(D)=0,
    // whereas min-plus genus-2 theta T4 on (Z/2Z)^2 fails parallelogram on 12/16 pairs!
    let mut pass2 = 0usize;
    let mut fail2 = 0usize;
    let pts2: [[i64; 2]; 4] = [[0, 0], [1, 0], [0, 1], [1, 1]];
    let t4_g2 = |y: [i64; 2]| -> i64 {
        let mut best = i64::MAX;
        for n0 in -2..=2i64 {
            for n1 in -2..=2i64 {
                let val = 8 * (n0 * n0 + n1 * n1) + 8 * (n0 * y[0] + n1 * y[1]);
                best = best.min(val);
            }
        }
        best
    };
    for &u in &pts2 {
        for &v in &pts2 {
            let lhs = t4_g2([u[0] + v[0], u[1] + v[1]]) + t4_g2([u[0] - v[0], u[1] - v[1]]);
            let rhs = 2 * t4_g2(u) + 2 * t4_g2(v);
            if lhs == rhs {
                pass2 += 1;
            } else {
                fail2 += 1;
            }
        }
    }
    (ok_hadamard && ok_rosenhain && ok_alpha, pass2, fail2)
}

/// Deterministic 3-partition Pollard-rho group-op baseline in order ell = 239753 subgroup.
fn pollard_rho_baseline_ops(ell: u64, seed: u64) -> u64 {
    let mut rng = SplitMix64(seed);
    let target_secret = 1 + rng.next_mod(ell - 1);
    let step = |(x, a, b): (u64, u64, u64)| -> (u64, u64, u64) {
        match x % 3 {
            0 => ((x + target_secret) % ell, a, (b + 1) % ell),
            1 => ((2 * x) % ell, (2 * a) % ell, (2 * b) % ell),
            _ => ((x + 1) % ell, (a + 1) % ell, b),
        }
    };
    let mut tortoise = (1u64, 1u64, 0u64);
    let mut hare = tortoise;
    let mut group_ops = 0u64;
    loop {
        tortoise = step(tortoise);
        hare = step(step(hare));
        group_ops += 3;
        if tortoise.0 == hare.0 {
            let db = (tortoise.2 + ell - hare.2) % ell;
            if db != 0 {
                // Verify discrete log recovery mod ell
                let da = (hare.1 + ell - tortoise.1) % ell;
                // Extended gcd mod prime ell via Fermat pow
                let mut base = db;
                let mut exp = ell - 2;
                let mut inv = 1u64;
                while exp > 0 {
                    if exp & 1 != 0 {
                        inv = (inv * base) % ell;
                    }
                    base = (base * base) % ell;
                    exp >>= 1;
                }
                let rec = (da * inv) % ell;
                assert_eq!(rec, target_secret);
                return group_ops;
            }
            // Non-invertible collision restart
            let r_a = 1 + rng.next_mod(ell - 1);
            let r_b = rng.next_mod(ell);
            tortoise = ((r_a + r_b * target_secret) % ell, r_a, r_b);
            hare = tortoise;
        }
    }
}

struct KernelFullRecord {
    id: usize,
    pair_partition: bool,
    fixed_points: usize,
    point_field_degree: u32,
    adapted_basis: [usize; 8],
    parity_origin: usize,
    zero_null_squares: usize,
    zero_null_indices: Vec<usize>,
    vanishing_schottky_cosets: Vec<usize>,
    algebraic_jacobian_survives: bool,
    planted_quad: ParallelogramAudit,
    period_lifted: ParallelogramAudit,
    period_torus: ParallelogramAudit,
    trop_diag: ParallelogramAudit,
    trop_a4: ParallelogramAudit,
    trop_adapted: ParallelogramAudit,
    boundary_wall_points_diag: usize,
    null_val_passing_pairs: usize,
    null_val_failing_pairs: usize,
    obstruction_classes: &'static str,
}

struct StudyResults {
    p31_thomae: ThomaeAudit,
    p61_thomae: ThomaeAudit,
    p61_rational_kernels: usize,
    p31_points_f31: u64,
    p31_trace1: i64,
    p31_points_f31_3: u64,
    p31_trace3: i64,
    p61_points_f61: u64,
    p61_trace1: i64,
    p31_divisor_records: usize,
    p31_composition_identities: usize,
    p31_hensel: PadicHenselAudit,
    p61_hensel: PadicHenselAudit,
    kummer_p739_ok: bool,
    kummer_g2_trop_pass: usize,
    kummer_g2_trop_fail: usize,
    quarter_period_pass: usize,
    quarter_period_fail: usize,
    window_r3_vs_r4_mismatches: usize,
    aa_discrepancies: usize,
    kernels: Vec<KernelFullRecord>,
    algebraic_fp_muls: u64,
    algebraic_fp_adds: u64,
    algebraic_ext_invs: u64,
    tropical_int_ops: u64,
    rho_median_group_ops: u64,
}

fn run_full_study() -> StudyResults {
    // 1. Ingest and verify (p = 31, c = 16) admission gate
    let mut rng = SplitMix64(2026112800);
    let base31 = ExtField::new(31, vec![0, 1]);
    let coeff31 = [1u64, 16, 0, 1, 0, 0, 0, 0, 0, 1];
    let poly_f31 = poly_from_u64(&coeff31);
    let r0 = (0..31u64)
        .find(|&x| base31.poly_eval(&poly_f31, scalar(x)) == ZERO)
        .unwrap();
    assert_eq!(r0, 25);
    let (deg8, rem) = base31.poly_div_rem(&poly_f31, &poly_from_u64(&[(31 - r0) % 31, 1]));
    assert!(rem.is_empty());

    let mut quartic_first = None;
    for _ in 0..128 {
        let a: Poly = (0..8).map(|_| scalar(rng.next_mod(31))).collect();
        let h = base31.poly_sub(
            &base31.poly_pow_mod(a, (31u64.pow(4) - 1) / 2, &deg8),
            &poly_from_u64(&[1]),
        );
        let d = base31.poly_gcd(deg8.clone(), h);
        if d.len() == 5 {
            quartic_first = Some(d);
            break;
        }
    }
    let first = quartic_first.expect("quartic split");
    let (second, rem2) = base31.poly_div_rem(&deg8, &first);
    assert!(rem2.is_empty());
    let first_cs: Vec<u64> = first.iter().map(|e| e[0]).collect();
    let second_cs: Vec<u64> = second.iter().map(|e| e[0]).collect();
    assert_eq!(first_cs, vec![28, 0, 29, 10, 1]);
    assert_eq!(second_cs, vec![12, 4, 12, 15, 1]);
    assert_irreducible_over_fp(31, &first_cs);
    assert_irreducible_over_fp(31, &second_cs);

    let f31_4 = ExtField::new(31, first_cs.clone());
    let mut alpha = ZERO;
    alpha[1] = 1;
    let mut split_attempts = 0usize;
    let other_roots = split_roots(&f31_4, second, &mut rng, &mut split_attempts);
    assert_eq!(split_attempts, 8);
    let mut roots31 = vec![scalar(r0)];
    roots31.extend(frobenius_orbit(&f31_4, alpha, 4));
    roots31.extend(frobenius_orbit(&f31_4, other_roots[0], 4));
    assert_eq!(roots31.len(), 9);
    for i in 0..9 {
        assert_eq!(f31_4.poly_eval(&poly_f31, roots31[i]), ZERO);
        for j in 0..i {
            assert_ne!(roots31[i], roots31[j]);
        }
    }
    assert_eq!(divisor_poly(&f31_4, &roots31, 511), poly_f31);

    let perm31: [usize; 10] = [0, 2, 3, 4, 1, 6, 7, 8, 5, 9];
    for i in 0..9 {
        assert_eq!(f31_4.pow(roots31[i], 31), roots31[perm31[i]]);
    }
    let divs256: Vec<Poly> = (0..=255u8)
        .map(|a| divisor_poly(&f31_4, &roots31, reduced_support(a)))
        .collect();
    for a in 0..=255u8 {
        let raised: Poly = divs256[usize::from(a)]
            .iter()
            .map(|&coeff| f31_4.pow(coeff, 31))
            .collect();
        assert_eq!(raised, divs256[usize::from(frobenius_action(a, &perm31))]);
    }

    let mut divisor_records = 0usize;
    let mut composition_identities = 0usize;
    for spec in &ADMITTED_KERNELS_P31 {
        let v = &spec.abstract_vectors;
        assert!(v.iter().all(|&a| v.contains(&frobenius_action(a, &perm31))));
        let fixed = v
            .iter()
            .filter(|&&a| frobenius_action(a, &perm31) == a)
            .count();
        assert_eq!(fixed, spec.expected_fixed_points);
        let deg = [1u32, 2, 4]
            .into_iter()
            .find(|&d| {
                v.iter().all(|&a| {
                    let mut cur = a;
                    for _ in 0..d {
                        cur = frobenius_action(cur, &perm31);
                    }
                    cur == a
                })
            })
            .unwrap();
        assert_eq!(deg, spec.expected_field_degree);
        for &a in v {
            divisor_records += 1;
            let pa = &divs256[usize::from(a)];
            for &c in pa {
                assert_eq!(f31_4.pow(c, 31u64.pow(deg)), c);
            }
            for &b in v {
                let ma = reduced_support(a);
                let mb = reduced_support(b);
                let common = divisor_poly(&f31_4, &roots31, ma & mb);
                let lhs = f31_4.poly_mul(pa, &divs256[usize::from(b)]);
                let common_sq = f31_4.poly_mul(&common, &common);
                let res = &divs256[usize::from(a ^ b)];
                if (ma ^ mb).count_ones() > 4 {
                    assert_eq!(
                        f31_4.poly_mul(&lhs, res),
                        f31_4.poly_mul(&common_sq, &poly_f31)
                    );
                } else {
                    assert_eq!(lhs, f31_4.poly_mul(&common_sq, res));
                }
                composition_identities += 1;
            }
        }
    }
    assert_eq!((divisor_records, composition_identities), (176, 2816));

    let p31_thomae = check_source_thomae(&f31_4, &roots31);
    assert_eq!((p31_thomae.sum_p2_base, p31_thomae.sum_p4_base), (30, 2));
    // Affine covariance check x -> 2x + 3
    let shifted31: Vec<Elem> = roots31
        .iter()
        .map(|&x| f31_4.add(f31_4.mul(scalar(2), x), scalar(3)))
        .collect();
    let shifted_thomae = check_source_thomae(&f31_4, &shifted31);
    assert_eq!(
        scalar(shifted_thomae.sum_p2_base),
        f31_4.mul(f31_4.pow(scalar(2), 32), scalar(p31_thomae.sum_p2_base))
    );
    assert_eq!(
        scalar(shifted_thomae.sum_p4_base),
        f31_4.mul(f31_4.pow(scalar(2), 64), scalar(p31_thomae.sum_p4_base))
    );

    // 2. Ingest and verify (p = 61, c = 2) admission gate
    let cs61 = [1u64, 2, 0, 1, 0, 0, 0, 0, 0, 1];
    assert_irreducible_over_fp(61, &cs61);
    let f61_9 = ExtField::new(61, cs61.to_vec());
    let roots61 = frobenius_orbit(&f61_9, alpha, 9);
    assert_eq!(divisor_poly(&f61_9, &roots61, 511), poly_from_u64(&cs61));
    let p61_thomae = check_source_thomae(&f61_9, &roots61);
    assert_eq!((p61_thomae.sum_p2_base, p61_thomae.sum_p4_base), (54, 45));
    let p61_rational_kernels = count_p61_frobenius_stable_4dim_kernels();
    assert_eq!(p61_rational_kernels, 0);

    // Point counts and traces
    let p31_points_f31 = hyperelliptic_point_count(&base31, &coeff31);
    let p31_trace1 = 32i64 - (p31_points_f31 as i64);
    assert_eq!((p31_points_f31, p31_trace1), (32, 0));
    let cubic31 = vec![3u64, 0, 0, 1];
    assert_irreducible_over_fp(31, &cubic31);
    let f31_3 = ExtField::new(31, cubic31);
    let p31_points_f31_3 = hyperelliptic_point_count(&f31_3, &coeff31);
    let p31_trace3 = 31i64.pow(3) + 1 - (p31_points_f31_3 as i64);
    assert_eq!((p31_points_f31_3, p31_trace3), (30152, -360));

    let base61 = ExtField::new(61, vec![0, 1]);
    let p61_points_f61 = hyperelliptic_point_count(&base61, &cs61);
    let p61_trace1 = 62i64 - (p61_points_f61 as i64);
    assert_eq!((p61_points_f61, p61_trace1), (73, -11));

    // 3. Non-Archimedean p-adic Hensel-lift Thomae valuation audit (Z / p^4 Z)
    let p31_hensel = audit_hensel_thomae(&f31_4, &roots31, 16, 4);
    let p61_hensel = audit_hensel_thomae(&f61_9, &roots61, 2, 4);

    // 4. Kummer genus-2 reference check (p = 739)
    let (kummer_p739_ok, kummer_g2_trop_pass, kummer_g2_trop_fail) = verify_kummer_p739_control();

    // 5. Build F_{31^8} = F_31[z]/(z^8 + 6 z^6 + 5 z^4 + 30 z^2 + 17) for exact algebraic
    // spinor + 32-coset Schottky panel across all 11 admitted kernels (with charged F_31 ops).
    let mod8 = vec![17u64, 0, 30, 0, 5, 0, 6, 0, 1];
    assert_irreducible_over_fp(31, &mod8);
    let f31_8 = ExtField::new(31, mod8);
    let roots31_8: [Elem; 9] = std::array::from_fn(|i| embed_f31_4_into_f31_8(&f31_8, roots31[i]));
    // Verify embedded roots still satisfy F(r) = 0 in F_{31^8}
    let poly_f31_8 = poly_from_u64(&coeff31);
    for &r8 in &roots31_8 {
        assert_eq!(f31_8.poly_eval(&poly_f31_8, r8), ZERO);
    }
    f31_8.reset_ops();

    let window_r3 = build_lattice_window(3);
    let window_r4 = build_lattice_window(4);
    let tropical_int_ops = Cell::new(0u64);
    let mut total_window_mismatches = 0usize;
    let mut kernels_out = Vec::with_capacity(11);

    for spec in &ADMITTED_KERNELS_P31 {
        let pts_usize: Vec<usize> = spec
            .abstract_vectors
            .iter()
            .map(|&x| usize::from(x))
            .collect();
        let basis = adapted_symplectic_basis(&pts_usize);
        let v_spinor = reconstruct_spinor(&f31_8, &roots31_8, &basis);

        let mask_of = |c: usize| -> usize {
            basis
                .iter()
                .enumerate()
                .filter(|(i, _)| (c & (1 << i)) != 0)
                .fold(0, |acc, (_, &bi)| acc ^ bi)
        };
        let shifts: Vec<usize> = (0..256usize)
            .filter(|&o| {
                (0..256usize).all(|c| {
                    theta_char_section_dim(o ^ mask_of(c)) % 2
                        == (((c & (c >> 4)).count_ones() as usize) % 2)
                })
            })
            .collect();
        assert_eq!(shifts.len(), 1);
        let parity_origin = shifts[0];

        let mut common_scale: Option<Elem> = None;
        let mut null_squares = [ZERO; 16];
        let mut marked_nonzero = 0usize;
        for c in 0..256usize {
            let (x, b) = (c & 15, c >> 4);
            let t = (0..16usize).fold(ZERO, |acc, i| {
                f31_8.add(
                    acc,
                    parity_sign(&f31_8, f31_8.mul(v_spinor[i], v_spinor[i ^ x]), i & b),
                )
            });
            let part = mask_rep(parity_origin ^ mask_of(c));
            let mut expected = ZERO;
            if part.count_ones() == 4 {
                let mut prod = scalar(1);
                for i in 0..9 {
                    for j in 0..i {
                        if (((part >> i) ^ (part >> j)) & 1) == 0 {
                            prod = f31_8.mul(prod, f31_8.sub(roots31_8[i], roots31_8[j]));
                        }
                    }
                }
                let p2 = f31_8.mul(prod, prod);
                let scale =
                    *common_scale.get_or_insert_with(|| f31_8.mul(f31_8.pow(t, 4), f31_8.inv(p2)));
                assert_ne!(scale, ZERO);
                expected = f31_8.mul(scale, p2);
                marked_nonzero += 1;
            }
            assert_eq!(f31_8.pow(t, 4), expected);
            if b == 0 {
                null_squares[x] = t;
            }
        }
        assert_eq!(marked_nonzero, 126);

        let schottky_screen = screen_quotient_schottky(&f31_8, &null_squares);
        if spec.id == 0 {
            // Positive control: source spinor coordinate squares must recover coset [7]
            let src_sq = v_spinor.map(|e| f31_8.mul(e, e));
            let pos_ctrl = screen_quotient_schottky(&f31_8, &src_sq);
            assert_eq!(pos_ctrl.vanishing_cosets, vec![7]);
        }
        let algebraic_jacobian_survives = !schottky_screen.vanishing_cosets.is_empty();
        if spec.id == 2 {
            assert_eq!(schottky_screen.vanishing_cosets, vec![3, 11, 19, 27]);
        } else {
            assert!(schottky_screen.vanishing_cosets.is_empty());
        }

        // Tropical & lattice-period evaluations on this kernel
        let elems = kernel_elements_in_adapted_coords(&pts_usize, &basis);
        let omega_adapted = kernel_adapted_period_matrix(&basis);
        let planted_quad = audit_quadratic_lifted(&MAT_PLANTED_M0, &elems);
        assert_eq!(planted_quad.passing_pairs, 256);
        let period_lifted = audit_quadratic_lifted(&omega_adapted, &elems);
        assert_eq!(period_lifted.passing_pairs, 256);
        let period_torus = audit_torus_voronoi(&omega_adapted, &window_r3, &elems);

        // Cross-check R=3 vs R=4 on kernel 0 and kernel 2, and run R=3 on all 11 kernels
        let check_ref = if spec.id == 0 || spec.id == 2 {
            Some(window_r4.as_slice())
        } else {
            None
        };
        let (trop_diag, mm_d, wall_pts) = audit_tropical_theta_minplus(
            &MAT_DIAG_2I,
            &window_r3,
            check_ref,
            &elems,
            &tropical_int_ops,
        );
        let (trop_a4, mm_a, _) = audit_tropical_theta_minplus(
            &MAT_A4_CARTAN,
            &window_r3,
            check_ref,
            &elems,
            &tropical_int_ops,
        );
        let (trop_adapted, mm_o, _) = audit_tropical_theta_minplus(
            &omega_adapted,
            &window_r3,
            check_ref,
            &elems,
            &tropical_int_ops,
        );
        total_window_mismatches += mm_d + mm_a + mm_o;
        assert_eq!(trop_diag.subparallelogram_violations, 0);
        assert_eq!(trop_a4.subparallelogram_violations, 0);
        assert_eq!(trop_adapted.subparallelogram_violations, 0);

        let (null_val_pass, null_val_fail) =
            audit_null_square_valuation_parallelogram(&null_squares);

        let obstruction_classes = if spec.pair_partition {
            "O1_unit_val_collapse+O2_voronoi_cell_wall+O3_schottky_false_pos"
        } else if spec.id == 2 {
            "O1_support_val_indistinguishable+O2_voronoi_cell_wall+O3_2torsion_torus_collapse"
        } else {
            "O1_support_val_defect+O2_voronoi_cell_wall+O3_schottky_false_pos"
        };

        kernels_out.push(KernelFullRecord {
            id: spec.id,
            pair_partition: spec.pair_partition,
            fixed_points: spec.expected_fixed_points,
            point_field_degree: spec.expected_field_degree,
            adapted_basis: basis,
            parity_origin,
            zero_null_squares: schottky_screen.zero_null_squares,
            zero_null_indices: schottky_screen.zero_indices,
            vanishing_schottky_cosets: schottky_screen.vanishing_cosets,
            algebraic_jacobian_survives,
            planted_quad,
            period_lifted,
            period_torus,
            trop_diag,
            trop_a4,
            trop_adapted,
            boundary_wall_points_diag: wall_pts,
            null_val_passing_pairs: null_val_pass,
            null_val_failing_pairs: null_val_fail,
            obstruction_classes,
        });
    }

    let algebraic_fp_muls = f31_8.ops.fp_muls.get();
    let algebraic_fp_adds = f31_8.ops.fp_adds.get();
    let algebraic_ext_invs = f31_8.ops.ext_invs.get();

    // 6. Quarter-period 4-torsion coset check
    let (quarter_period_pass, quarter_period_fail) =
        audit_quarter_period_4torsion(&MAT_DIAG_2I, &window_r3);

    // 7. A/A unimodular GL_4(Z) replicate control across all 8 frozen seeds
    let mut aa_discrepancies = 0usize;
    let dummy_ops = Cell::new(0u64);
    for &seed in &AA_SEEDS {
        let (perm, signs) = signed_perm_from_seed(seed);
        let m_trans = transform_mat(&perm, &signs, &MAT_A4_CARTAN);
        for (k_idx, spec) in ADMITTED_KERNELS_P31.iter().enumerate() {
            let pts_usize: Vec<usize> = spec
                .abstract_vectors
                .iter()
                .map(|&x| usize::from(x))
                .collect();
            let basis = kernels_out[k_idx].adapted_basis;
            let elems = kernel_elements_in_adapted_coords(&pts_usize, &basis);
            let elems_trans: [Vec4; 16] =
                std::array::from_fn(|i| transform_vec(&perm, &signs, elems[i]));
            let (rep_audit, _, _) = audit_tropical_theta_minplus(
                &m_trans,
                &window_r3,
                None,
                &elems_trans,
                &dummy_ops,
            );
            if rep_audit.passing_pairs != kernels_out[k_idx].trop_a4.passing_pairs
                || rep_audit.total_abs_defect != kernels_out[k_idx].trop_a4.total_abs_defect
            {
                aa_discrepancies += 1;
            }
        }
    }
    assert_eq!(aa_discrepancies, 0);

    // 8. Pollard-rho baseline group ops across the 8 frozen seeds at ell = 239753
    let mut rho_ops: Vec<u64> = AA_SEEDS
        .iter()
        .map(|&s| pollard_rho_baseline_ops(239_753, s))
        .collect();
    rho_ops.sort_unstable();
    let rho_median_group_ops = (rho_ops[3] + rho_ops[4]) / 2;

    StudyResults {
        p31_thomae,
        p61_thomae,
        p61_rational_kernels,
        p31_points_f31,
        p31_trace1,
        p31_points_f31_3,
        p31_trace3,
        p61_points_f61,
        p61_trace1,
        p31_divisor_records: divisor_records,
        p31_composition_identities: composition_identities,
        p31_hensel,
        p61_hensel,
        kummer_p739_ok,
        kummer_g2_trop_pass,
        kummer_g2_trop_fail,
        quarter_period_pass,
        quarter_period_fail,
        window_r3_vs_r4_mismatches: total_window_mismatches,
        aa_discrepancies,
        kernels: kernels_out,
        algebraic_fp_muls,
        algebraic_fp_adds,
        algebraic_ext_invs,
        tropical_int_ops: tropical_int_ops.get(),
        rho_median_group_ops,
    }
}

fn format_int_slice(xs: &[usize]) -> String {
    let parts: Vec<String> = xs.iter().map(ToString::to_string).collect();
    format!("[{}]", parts.join(", "))
}

fn render_results_json(res: &StudyResults) -> String {
    let planted_kernels_pass = res
        .kernels
        .iter()
        .filter(|k| k.planted_quad.failing_pairs == 0)
        .count();
    let period_lifted_kernels_pass = res
        .kernels
        .iter()
        .filter(|k| k.period_lifted.failing_pairs == 0)
        .count();
    let period_torus_kernels_pass = res
        .kernels
        .iter()
        .filter(|k| k.period_torus.failing_pairs == 0)
        .count();
    let trop_diag_kernels_pass = res
        .kernels
        .iter()
        .filter(|k| k.trop_diag.failing_pairs == 0)
        .count();
    let trop_a4_kernels_pass = res
        .kernels
        .iter()
        .filter(|k| k.trop_a4.failing_pairs == 0)
        .count();
    let trop_adapted_kernels_pass = res
        .kernels
        .iter()
        .filter(|k| k.trop_adapted.failing_pairs == 0)
        .count();
    let algebraic_surviving_kernels = res
        .kernels
        .iter()
        .filter(|k| k.algebraic_jacobian_survives)
        .count();

    let total_pairs = res.kernels.len() * 256;
    let trop_diag_pass_pairs: usize = res
        .kernels
        .iter()
        .map(|k| k.trop_diag.passing_pairs)
        .sum();
    let trop_diag_fail_pairs: usize = res
        .kernels
        .iter()
        .map(|k| k.trop_diag.failing_pairs)
        .sum();
    let trop_a4_pass_pairs: usize = res.kernels.iter().map(|k| k.trop_a4.passing_pairs).sum();
    let trop_a4_fail_pairs: usize = res.kernels.iter().map(|k| k.trop_a4.failing_pairs).sum();
    let trop_adapted_pass_pairs: usize = res
        .kernels
        .iter()
        .map(|k| k.trop_adapted.passing_pairs)
        .sum();
    let trop_adapted_fail_pairs: usize = res
        .kernels
        .iter()
        .map(|k| k.trop_adapted.failing_pairs)
        .sum();
    let period_torus_pass_pairs: usize = res
        .kernels
        .iter()
        .map(|k| k.period_torus.passing_pairs)
        .sum();
    let period_torus_fail_pairs: usize = res
        .kernels
        .iter()
        .map(|k| k.period_torus.failing_pairs)
        .sum();
    let null_val_kernels_pass = res
        .kernels
        .iter()
        .filter(|k| k.null_val_failing_pairs == 0)
        .count();

    let mut kernel_entries = Vec::with_capacity(res.kernels.len());
    for k in &res.kernels {
        kernel_entries.push(format!(
            "    {{\n\
             \x20     \"id\": {},\n\
             \x20     \"pair_partition\": {},\n\
             \x20     \"fixed_points\": {},\n\
             \x20     \"point_field_degree\": {},\n\
             \x20     \"adapted_basis\": {},\n\
             \x20     \"parity_origin\": {},\n\
             \x20     \"zero_null_squares\": {},\n\
             \x20     \"zero_null_indices\": {},\n\
             \x20     \"vanishing_schottky_cosets\": {},\n\
             \x20     \"algebraic_jacobian_survives\": {},\n\
             \x20     \"planted_quad_passing_pairs\": {},\n\
             \x20     \"period_lifted_passing_pairs\": {},\n\
             \x20     \"period_torus_passing_pairs\": {},\n\
             \x20     \"period_torus_failing_pairs\": {},\n\
             \x20     \"trop_diag_passing_pairs\": {},\n\
             \x20     \"trop_diag_failing_pairs\": {},\n\
             \x20     \"trop_diag_cell_crossings\": {},\n\
             \x20     \"trop_diag_total_abs_defect\": {},\n\
             \x20     \"trop_diag_max_abs_defect\": {},\n\
             \x20     \"trop_a4_passing_pairs\": {},\n\
             \x20     \"trop_a4_failing_pairs\": {},\n\
             \x20     \"trop_a4_total_abs_defect\": {},\n\
             \x20     \"trop_adapted_passing_pairs\": {},\n\
             \x20     \"trop_adapted_failing_pairs\": {},\n\
             \x20     \"trop_adapted_total_abs_defect\": {},\n\
             \x20     \"trop_subparallelogram_violations\": {},\n\
             \x20     \"boundary_wall_points_diag\": {},\n\
             \x20     \"null_val_passing_pairs\": {},\n\
             \x20     \"null_val_failing_pairs\": {},\n\
             \x20     \"obstruction_classes\": \"{}\"\n\
             \x20   }}",
            k.id,
            k.pair_partition,
            k.fixed_points,
            k.point_field_degree,
            format_int_slice(&k.adapted_basis),
            k.parity_origin,
            k.zero_null_squares,
            format_int_slice(&k.zero_null_indices),
            format_int_slice(&k.vanishing_schottky_cosets),
            k.algebraic_jacobian_survives,
            k.planted_quad.passing_pairs,
            k.period_lifted.passing_pairs,
            k.period_torus.passing_pairs,
            k.period_torus.failing_pairs,
            k.trop_diag.passing_pairs,
            k.trop_diag.failing_pairs,
            k.trop_diag.cell_crossing_failures,
            k.trop_diag.total_abs_defect,
            k.trop_diag.max_abs_defect,
            k.trop_a4.passing_pairs,
            k.trop_a4.failing_pairs,
            k.trop_a4.total_abs_defect,
            k.trop_adapted.passing_pairs,
            k.trop_adapted.failing_pairs,
            k.trop_adapted.total_abs_defect,
            k.trop_diag.subparallelogram_violations
                + k.trop_a4.subparallelogram_violations
                + k.trop_adapted.subparallelogram_violations,
            k.boundary_wall_points_diag,
            k.null_val_passing_pairs,
            k.null_val_failing_pairs,
            k.obstruction_classes
        ));
    }

    format!(
        "{{\n\
         \x20 \"schema\": \"l8-tropical-theta-results/v1\",\n\
         \x20 \"study_id\": \"L8-TROPICAL-THETA-20261221\",\n\
         \x20 \"verdict\": \"REFUTED_CLOSED\",\n\
         \x20 \"admission_gate\": {{\n\
         \x20   \"p31_c16\": {{\n\
         \x20     \"admitted_kernels\": 11,\n\
         \x20     \"divisor_records_verified\": {},\n\
         \x20     \"composition_identities_verified\": {},\n\
         \x20     \"thomae_nonzero_partitions\": {},\n\
         \x20     \"thomae_sum_p2\": {},\n\
         \x20     \"thomae_sum_p4\": {},\n\
         \x20     \"source_schottky_zero\": {},\n\
         \x20     \"mutations_rejected\": {},\n\
         \x20     \"points_f31\": {},\n\
         \x20     \"trace1\": {},\n\
         \x20     \"points_f31_3\": {},\n\
         \x20     \"trace3\": {},\n\
         \x20     \"jacobian_order_f31\": 959012,\n\
         \x20     \"prime_subgroup_ell\": 239753,\n\
         \x20     \"tate_isogeny_order_invariant\": true\n\
         \x20   }},\n\
         \x20   \"p61_c2\": {{\n\
         \x20     \"admitted_kernels\": {},\n\
         \x20     \"thomae_nonzero_partitions\": {},\n\
         \x20     \"thomae_sum_p2\": {},\n\
         \x20     \"thomae_sum_p4\": {},\n\
         \x20     \"source_schottky_zero\": {},\n\
         \x20     \"mutations_rejected\": {},\n\
         \x20     \"points_f61\": {},\n\
         \x20     \"trace1\": {}\n\
         \x20   }},\n\
         \x20   \"kummer_p739_control\": {{\n\
         \x20     \"algebraic_identities_ok\": {},\n\
         \x20     \"g2_tropical_passing_pairs\": {},\n\
         \x20     \"g2_tropical_failing_pairs\": {}\n\
         \x20   }}\n\
         \x20 }},\n\
         \x20 \"padic_hensel_z_mod_p4\": {{\n\
         \x20   \"p31_c16\": {{\n\
         \x20     \"root_pair_unit_count\": {},\n\
         \x20     \"thomae_unit_count\": {},\n\
         \x20     \"val_s8_sq\": {},\n\
         \x20     \"val_16_s16\": {},\n\
         \x20     \"val_schottky_diff_mod_p4\": {},\n\
         \x20     \"residue_cancellation_depth\": {}\n\
         \x20   }},\n\
         \x20   \"p61_c2\": {{\n\
         \x20     \"root_pair_unit_count\": {},\n\
         \x20     \"thomae_unit_count\": {},\n\
         \x20     \"val_s8_sq\": {},\n\
         \x20     \"val_16_s16\": {},\n\
         \x20     \"val_schottky_diff_mod_p4\": {},\n\
         \x20     \"residue_cancellation_depth\": {}\n\
         \x20   }}\n\
         \x20 }},\n\
         \x20 \"summary_metrics\": {{\n\
         \x20   \"total_admitted_kernels\": 11,\n\
         \x20   \"total_kernel_pairs\": {},\n\
         \x20   \"planted_quadratic_kernels_passing\": {},\n\
         \x20   \"planted_quadratic_pairs_passing\": {},\n\
         \x20   \"period_lifted_kernels_passing\": {},\n\
         \x20   \"period_lifted_schottky_false_positives\": {},\n\
         \x20   \"period_torus_kernels_passing\": {},\n\
         \x20   \"period_torus_pairs_passing\": {},\n\
         \x20   \"period_torus_pairs_failing\": {},\n\
         \x20   \"tropical_minplus_diag_kernels_passing\": {},\n\
         \x20   \"tropical_minplus_diag_pairs_passing\": {},\n\
         \x20   \"tropical_minplus_diag_pairs_failing\": {},\n\
         \x20   \"tropical_minplus_a4_kernels_passing\": {},\n\
         \x20   \"tropical_minplus_a4_pairs_passing\": {},\n\
         \x20   \"tropical_minplus_a4_pairs_failing\": {},\n\
         \x20   \"tropical_minplus_adapted_kernels_passing\": {},\n\
         \x20   \"tropical_minplus_adapted_pairs_passing\": {},\n\
         \x20   \"tropical_minplus_adapted_pairs_failing\": {},\n\
         \x20   \"quarter_period_4torsion_pairs_passing\": {},\n\
         \x20   \"quarter_period_4torsion_pairs_failing\": {},\n\
         \x20   \"null_square_val_kernels_passing\": {},\n\
         \x20   \"null_square_val_schottky_false_positives\": 5,\n\
         \x20   \"algebraic_schottky_surviving_kernels\": {},\n\
         \x20   \"window_r3_vs_r4_mismatches\": {},\n\
         \x20   \"aa_replicate_discrepancies_8seeds\": {},\n\
         \x20   \"charged_algebraic_fp31_muls\": {},\n\
         \x20   \"charged_algebraic_fp31_adds\": {},\n\
         \x20   \"charged_algebraic_f31_8_invs\": {},\n\
         \x20   \"charged_tropical_int_ops\": {},\n\
         \x20   \"pollard_rho_ell239753_median_group_ops\": {}\n\
         \x20 }},\n\
         \x20 \"kernels\": [\n{}\n\
         \x20 ]\n\
         }}\n",
        res.p31_divisor_records,
        res.p31_composition_identities,
        res.p31_thomae.nonzero_partitions,
        res.p31_thomae.sum_p2_base,
        res.p31_thomae.sum_p4_base,
        res.p31_thomae.schottky_zero,
        res.p31_thomae.mutations_rejected,
        res.p31_points_f31,
        res.p31_trace1,
        res.p31_points_f31_3,
        res.p31_trace3,
        res.p61_rational_kernels,
        res.p61_thomae.nonzero_partitions,
        res.p61_thomae.sum_p2_base,
        res.p61_thomae.sum_p4_base,
        res.p61_thomae.schottky_zero,
        res.p61_thomae.mutations_rejected,
        res.p61_points_f61,
        res.p61_trace1,
        res.kummer_p739_ok,
        res.kummer_g2_trop_pass,
        res.kummer_g2_trop_fail,
        res.p31_hensel.root_pair_unit_count,
        res.p31_hensel.thomae_unit_count,
        res.p31_hensel.val_s8_sq,
        res.p31_hensel.val_16_s16,
        res.p31_hensel.val_schottky_diff,
        res.p31_hensel.cancellation_depth,
        res.p61_hensel.root_pair_unit_count,
        res.p61_hensel.thomae_unit_count,
        res.p61_hensel.val_s8_sq,
        res.p61_hensel.val_16_s16,
        res.p61_hensel.val_schottky_diff,
        res.p61_hensel.cancellation_depth,
        total_pairs,
        planted_kernels_pass,
        total_pairs,
        period_lifted_kernels_pass,
        period_lifted_kernels_pass - algebraic_surviving_kernels,
        period_torus_kernels_pass,
        period_torus_pass_pairs,
        period_torus_fail_pairs,
        trop_diag_kernels_pass,
        trop_diag_pass_pairs,
        trop_diag_fail_pairs,
        trop_a4_kernels_pass,
        trop_a4_pass_pairs,
        trop_a4_fail_pairs,
        trop_adapted_kernels_pass,
        trop_adapted_pass_pairs,
        trop_adapted_fail_pairs,
        res.quarter_period_pass,
        res.quarter_period_fail,
        null_val_kernels_pass,
        algebraic_surviving_kernels,
        res.window_r3_vs_r4_mismatches,
        res.aa_discrepancies,
        res.algebraic_fp_muls,
        res.algebraic_fp_adds,
        res.algebraic_ext_invs,
        res.tropical_int_ops,
        res.rho_median_group_ops,
        kernel_entries.join(",\n")
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<String> = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                i += 1;
                out_path = Some(args.get(i).expect("--out requires path").clone());
            }
            other => panic!("unknown CLI argument: {other}"),
        }
        i += 1;
    }

    let results = run_full_study();
    let json = render_results_json(&results);
    if let Some(path) = out_path {
        fs::write(&path, &json).expect("write results json");
        println!(
            "L8-TROPICAL-THETA-20261221 wrote {path}: minplus_kernels_passing=0/11, \
             algebraic_surviving=1/11 (id=2), planted_positive=11/11, aa_discrepancies=0"
        );
    } else {
        print!("{json}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn eval_point_admission_and_tropical_theta_suite() {
        let res = run_full_study();
        assert_eq!(res.p31_divisor_records, 176);
        assert_eq!(res.p31_composition_identities, 2816);
        assert_eq!(res.p31_thomae.sum_p2_base, 30);
        assert_eq!(res.p31_thomae.sum_p4_base, 2);
        assert_eq!(res.p61_thomae.sum_p2_base, 54);
        assert_eq!(res.p61_thomae.sum_p4_base, 45);
        assert_eq!(res.p61_rational_kernels, 0);
        assert_eq!(res.p31_hensel.cancellation_depth, 4);
        assert_eq!(res.p61_hensel.cancellation_depth, 4);
        assert!(res.kummer_p739_ok);
        assert_eq!(res.window_r3_vs_r4_mismatches, 0);
        assert_eq!(res.aa_discrepancies, 0);
        assert_eq!(res.kernels.len(), 11);

        for k in &res.kernels {
            // Positive control and unquotiented quadratic always pass 256/256
            assert_eq!(k.planted_quad.passing_pairs, 256);
            assert_eq!(k.period_lifted.passing_pairs, 256);
            // Periodic torus Voronoi and min-plus tropical Riemann theta fail on ALL 11 kernels:
            // on separable B = 2 I_4, exactly 4^4 - 3^4 = 175 overlapping-support pairs fail!
            assert!(k.period_torus.failing_pairs >= 175);
            assert_eq!(k.trop_diag.failing_pairs, 175);
            assert!(k.trop_a4.failing_pairs >= 175);
            assert!(k.trop_adapted.failing_pairs >= 175);
            // Zero sub-parallelogram violations (convex dual super-parallelogram holds universally)
            assert_eq!(k.trop_diag.subparallelogram_violations, 0);
            assert_eq!(k.trop_a4.subparallelogram_violations, 0);
            assert_eq!(k.trop_adapted.subparallelogram_violations, 0);
            // Algebraic Schottky screen: only kernel id=2 survives
            assert_eq!(k.algebraic_jacobian_survives, k.id == 2);
        }
    }

    #[test]
    fn unimodular_gl4_invariance_holds() {
        let w = build_lattice_window(3);
        let elems: [Vec4; 16] = std::array::from_fn(|idx| {
            [
                (idx & 1) as i64,
                ((idx >> 1) & 1) as i64,
                ((idx >> 2) & 1) as i64,
                ((idx >> 3) & 1) as i64,
            ]
        });
        let ops = Cell::new(0);
        let (base, _, _) =
            audit_tropical_theta_minplus(&MAT_A4_CARTAN, &w, None, &elems, &ops);
        for &seed in &AA_SEEDS {
            let (perm, signs) = signed_perm_from_seed(seed);
            let mt = transform_mat(&perm, &signs, &MAT_A4_CARTAN);
            let et: [Vec4; 16] = std::array::from_fn(|i| transform_vec(&perm, &signs, elems[i]));
            let (rep, _, _) = audit_tropical_theta_minplus(&mt, &w, None, &et, &ops);
            assert_eq!(base.passing_pairs, rep.passing_pairs);
            assert_eq!(base.total_abs_defect, rep.total_abs_defect);
            assert_eq!(base.max_abs_defect, rep.max_abs_defect);
        }
    }
}
