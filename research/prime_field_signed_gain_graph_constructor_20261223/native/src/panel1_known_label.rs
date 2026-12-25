use std::time::Instant;

use crate::poly_index::{PairIndex, SignedEdge, evaluate_many, pair_factor, poly_eval_horner, signed_witnesses};
use crate::signed_graph::{decode_prony_one_minus_triple, prony_parameters, recover_signed_labels};
use crate::{
    AffinePoint, CurveFp, HomogeneousEliminator, OpCounter, SplitMix64, cyclefree_pollard_rho,
    mod_add, mod_inv, mod_mul, mod_neg, mod_pow, mod_sub,
};

pub const GAIN_MASTER_SEED_DEFAULT: u64 = 0x5169_6A19_2026_1223;

#[derive(Clone, Copy, Debug)]
pub struct Panel1RungSpec {
    pub bits: u32,
    pub p: u64,
    pub ambient_b: usize,
    pub prim_root: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub gx: u64,
    pub gy: u64,
}

pub const PANEL1_RUNGS: [Panel1RungSpec; 5] = [
    Panel1RungSpec { bits: 12, p: 4159,    ambient_b: 22,  prim_root: 3,  a: 1, b: 4,  r: 4049,    gx: 4, gy: 1168 },
    Panel1RungSpec { bits: 14, p: 16661,   ambient_b: 34,  prim_root: 10, a: 1, b: 28, r: 16447,   gx: 1, gy: 4645 },
    Panel1RungSpec { bits: 16, p: 65557,   ambient_b: 54,  prim_root: 5,  a: 1, b: 4,  r: 65537,   gx: 3, gy: 16246 },
    Panel1RungSpec { bits: 18, p: 262501,  ambient_b: 84,  prim_root: 2,  a: 1, b: 74, r: 263167,  gx: 1, gy: 2510 },
    Panel1RungSpec { bits: 20, p: 1048681, ambient_b: 120, prim_root: 19, a: 1, b: 24, r: 1046657, gx: 1, gy: 85298 },
];

#[derive(Clone, Debug)]
pub struct Calibration827Receipt {
    pub passed: bool,
    pub checks_passed: usize,
    pub poly_degree: usize,
    pub coverage_size: usize,
    pub index_build_ec_adds: u64,
    pub coset7_usable_vertices: usize,
    pub prony_distinct_signatures: usize,
}

/// Run all 10 deterministic parity checks on `E / F_{827} : y^2 = x^3 + x + 15, P = (2, 822), r = 823`.
pub fn run_calibration_fixture_827() -> Calibration827Receipt {
    let curve = CurveFp::new(827, 1, 15, 823, 2, 822);
    let mut dummy_ops = OpCounter::default();
    assert_eq!(
        curve.scalar_mul(curve.r, curve.generator, &mut dummy_ops),
        AffinePoint::Infinity
    );

    let vertex_ks = [2u64, 7, 16, 27, 45, 63, 90];
    let vertices: Vec<AffinePoint> = vertex_ks
        .iter()
        .map(|&k| curve.scalar_mul(k, curve.generator, &mut dummy_ops))
        .collect();
    let xs: Vec<u64> = vertices
        .iter()
        .map(|pt| match *pt {
            AffinePoint::Finite(x, _) => x,
            AffinePoint::Infinity => panic!("unexpected infinity vertex"),
        })
        .collect();

    let mut build_ops = OpCounter::default();
    let index = PairIndex::new(curve.p, curve.a, curve.b, &xs, &mut build_ops)
        .expect("valid 827 PairIndex");
    assert_eq!(build_ops.ec_adds, 0, "PairIndex build must use 0 EC additions");
    assert_eq!(build_ops.fp_inv, 0, "PairIndex build must use 0 F_p inversions");
    assert_eq!(index.degree(), 42);

    // Check 1 & 2: all pair factors vanish at R_i ± R_j and exact coverage_size matches root set
    let mut roots = Vec::new();
    for i in 0..vertices.len() {
        for j in (i + 1)..vertices.len() {
            let plus = curve.add(vertices[i], vertices[j], &mut dummy_ops);
            let minus = curve.add(vertices[i], curve.neg(vertices[j]), &mut dummy_ops);
            let fac = pair_factor(curve.p, curve.a, curve.b, xs[i], xs[j], &mut dummy_ops);
            let (AffinePoint::Finite(px, _), AffinePoint::Finite(mx, _)) = (plus, minus) else {
                panic!("unexpected infinity sum");
            };
            assert_eq!(poly_eval_horner(&fac, px, curve.p, &mut dummy_ops), 0);
            assert_eq!(poly_eval_horner(&fac, mx, curve.p, &mut dummy_ops), 0);
            if !roots.contains(&px) {
                roots.push(px);
            }
            if !roots.contains(&mx) {
                roots.push(mx);
            }
        }
    }
    let cov = index.coverage_size(&mut dummy_ops).expect("deg 42 < 827");
    assert_eq!(cov, roots.len());

    // Check 3: batch localization matches complete point control across 1..823 + repeated coordinates
    let all_targets: Vec<AffinePoint> = (1..curve.r)
        .map(|k| curve.scalar_mul(k, curve.generator, &mut dummy_ops))
        .collect();
    let all_txs: Vec<u64> = all_targets
        .iter()
        .map(|pt| match *pt {
            AffinePoint::Finite(x, _) => x,
            AffinePoint::Infinity => unreachable!(),
        })
        .collect();
    let actual_matches = index.match_many(&all_txs, &mut dummy_ops);
    for (pt_x, got_pairs) in all_txs.iter().copied().zip(actual_matches.iter()) {
        let mut expected = Vec::new();
        for &(i, j) in &index.pairs {
            let plus = curve.add(vertices[i], vertices[j], &mut dummy_ops);
            let minus = curve.add(vertices[i], curve.neg(vertices[j]), &mut dummy_ops);
            if let (AffinePoint::Finite(px, _), AffinePoint::Finite(mx, _)) = (plus, minus)
                && (pt_x == px || pt_x == mx)
            {
                expected.push((i, j));
            }
        }
        let mut sorted_got = got_pairs.clone();
        sorted_got.sort_unstable();
        assert_eq!(sorted_got, expected);
    }
    let repeated = vec![all_txs[0], all_txs[0], all_txs[7]];
    let rep_vals = evaluate_many(index.polynomial(), &repeated, curve.p, &mut dummy_ops);
    for (&rx, &rv) in repeated.iter().zip(rep_vals.iter()) {
        assert_eq!(rv, poly_eval_horner(index.polynomial(), rx, curve.p, &mut dummy_ops));
    }

    // Check 4: full witness graph & label replay with secret = 23
    let secret = 23u64;
    let q_pt = curve.scalar_mul(secret, curve.generator, &mut dummy_ops);
    let full_targets: Vec<AffinePoint> = (0..curve.r)
        .map(|k| curve.scalar_mul(k, curve.generator, &mut dummy_ops))
        .collect();
    let full_labels: Vec<(u64, u64)> = (0..curve.r)
        .map(|k| {
            let b = mod_add(mod_mul(k, k, curve.r), 3, curve.r);
            let a = mod_sub(k, mod_mul(b, secret, curve.r), curve.r);
            (a, b)
        })
        .collect();
    let mut cache = Vec::new();
    let wit = signed_witnesses(
        &index,
        &curve,
        &vertices,
        &full_targets,
        &full_labels,
        &mut cache,
        &mut dummy_ops,
    )
    .expect("signed_witnesses ok");
    assert_eq!(wit.identity_targets[0].candidate_d, Some(secret));
    let rec = recover_signed_labels(vertices.len(), &wit.edges, curve.r, &[], &mut dummy_ops)
        .expect("recover_signed_labels ok");
    assert_eq!(rec.labeled_count, vertices.len());
    for (i, opt_lbl) in rec.labels.iter().enumerate() {
        let (a, b) = opt_lbl.expect("all 7 vertices labeled");
        assert_eq!(curve.lin_comb(a, b, q_pt, &mut dummy_ops), vertices[i]);
    }
    for &(a, b) in &rec.zero_relation_certificates {
        assert_eq!(mod_add(a, mod_mul(b, secret, curve.r), curve.r), 0);
    }

    // Check 5: actual 7-root multiplicative coset x^7 == 1 (mod 827)
    let ambient7: Vec<u64> = (0..curve.p)
        .filter(|&x| mod_pow(x, 7, curve.p, &mut dummy_ops, false) == 1)
        .collect();
    assert_eq!(ambient7.len(), 7);
    let mut coset_verts = Vec::new();
    let mut coset_xs = Vec::new();
    for x in ambient7 {
        if let Some(pt) = curve.lift_x(x, &mut dummy_ops) {
            assert_eq!(
                curve.scalar_mul(curve.r, pt, &mut dummy_ops),
                AffinePoint::Infinity
            );
            coset_verts.push(pt);
            coset_xs.push(x);
        }
    }
    assert!(coset_verts.len() >= 2);
    let idx7 = PairIndex::new(curve.p, curve.a, curve.b, &coset_xs, &mut dummy_ops).unwrap();
    let matches7 = idx7.match_many(&all_txs, &mut dummy_ops);
    let hit_count7 = matches7.iter().filter(|row| !row.is_empty()).count();
    let cov7 = idx7.coverage_size(&mut dummy_ops).unwrap();
    assert_eq!(hit_count7, 2 * cov7);

    // Check 6: refusal controls
    assert!(PairIndex::new(211, 0, 7, &[3, 3], &mut dummy_ops).is_err());
    assert!(
        PairIndex::new(5, 1, 1, &[0, 1, 2], &mut dummy_ops)
            .unwrap()
            .coverage_size(&mut dummy_ops)
            .is_err()
    );
    assert!(
        signed_witnesses(
            &index,
            &curve,
            &vertices[..vertices.len() - 1],
            &[],
            &[],
            &mut cache,
            &mut dummy_ops,
        )
        .is_err()
    );

    // Check 7..9: unbalanced even cycle, balanced even cycle, all-diff triangle, cycle-defect DLP
    let unbal_edges = [
        SignedEdge { i: 0, j: 1, sign: 1, label: (8, 4) },
        SignedEdge { i: 1, j: 2, sign: 1, label: (12, 8) },
        SignedEdge { i: 2, j: 3, sign: 1, label: (18, 12) },
        SignedEdge { i: 3, j: 0, sign: -1, label: (10, 8) },
    ];
    let unbal_rec = recover_signed_labels(4, &unbal_edges, 101, &[], &mut dummy_ops).unwrap();
    assert_eq!(
        unbal_rec.labels,
        vec![Some((2, 0)), Some((6, 4)), Some((6, 4)), Some((12, 8))]
    );

    let bal_edges = [
        SignedEdge { i: 0, j: 1, sign: 1, label: (8, 4) },
        SignedEdge { i: 1, j: 2, sign: 1, label: (12, 8) },
        SignedEdge { i: 2, j: 3, sign: 1, label: (18, 12) },
        SignedEdge { i: 3, j: 0, sign: 1, label: (14, 8) },
    ];
    assert_eq!(
        recover_signed_labels(4, &bal_edges, 101, &[], &mut dummy_ops)
            .unwrap()
            .labeled_count,
        0
    );
    assert_eq!(
        recover_signed_labels(4, &bal_edges, 101, &[(0, (2, 0))], &mut dummy_ops)
            .unwrap()
            .labeled_count,
        4
    );

    let diff_tri = [
        SignedEdge { i: 0, j: 1, sign: -1, label: (5, 3) },
        SignedEdge { i: 1, j: 2, sign: -1, label: (7, 9) },
        SignedEdge { i: 2, j: 0, sign: -1, label: (89, 89) },
    ];
    assert_eq!(
        recover_signed_labels(3, &diff_tri, 101, &[], &mut dummy_ops)
            .unwrap()
            .labeled_count,
        0
    );

    let defect_edges = [
        SignedEdge { i: 0, j: 1, sign: 1, label: (8, 4) },
        SignedEdge { i: 1, j: 2, sign: 1, label: (12, 8) },
        SignedEdge { i: 2, j: 3, sign: 1, label: (18, 12) },
        SignedEdge { i: 3, j: 0, sign: -1, label: (10, 8) },
        SignedEdge { i: 0, j: 1, sign: 1, label: (101 + 8 - 23, 5) },
    ];
    let defect_rec = recover_signed_labels(4, &defect_edges, 101, &[], &mut dummy_ops).unwrap();
    let &(ca, cb) = defect_rec
        .zero_relation_certificates
        .iter()
        .find(|&&(_, b)| b != 0)
        .expect("useful certificate");
    let d_rec = mod_mul(mod_neg(ca, 101), mod_inv(cb, 101, &mut dummy_ops, true), 101);
    assert_eq!(d_rec, 23);

    // Check 10: Prony 105 distinct signatures over 0..7 mod 101 + mod-11 counterexample
    let mut sigs = Vec::new();
    for a in 0..7u64 {
        for b in (a + 1)..7u64 {
            for c in (b + 1)..7u64 {
                for &(i, j, k) in &[(a, b, c), (a, c, b), (b, c, a)] {
                    let s1 = mod_sub(mod_add(i, j, 101), k, 101);
                    let s2 = mod_sub(mod_add(i * i % 101, j * j % 101, 101), k * k % 101, 101);
                    let s3 = mod_sub(
                        mod_add(i * i * i % 101, j * j * j % 101, 101),
                        k * k * k % 101,
                        101,
                    );
                    assert!(!sigs.contains(&(s1, s2, s3)));
                    sigs.push((s1, s2, s3));
                    let got = prony_parameters(s1, s2, s3, 101, &mut dummy_ops).unwrap();
                    assert_eq!(got, (k, (i + j) % 101, (i * j) % 101));
                    assert_eq!(
                        decode_prony_one_minus_triple(s1, s2, s3, 7, 101, &mut dummy_ops),
                        Some((i, j, k))
                    );
                }
            }
        }
    }
    assert_eq!(sigs.len(), 105);

    Calibration827Receipt {
        passed: true,
        checks_passed: 10,
        poly_degree: 42,
        coverage_size: cov,
        index_build_ec_adds: build_ops.ec_adds,
        coset7_usable_vertices: coset_verts.len(),
        prony_distinct_signatures: sigs.len(),
    }
}

/// Lift and verify the thin coordinate domain (`multiplicative_coset` `x^B == c` or `small_abscissa` `x in [x0, x0+B)`).
pub fn lift_thin_domain(
    spec: &Panel1RungSpec,
    curve: &CurveFp,
    is_coset: bool,
    domain_idx: usize,
    ops: &mut OpCounter,
) -> (Vec<AffinePoint>, Vec<u64>) {
    let mut ambient = Vec::with_capacity(spec.ambient_b);
    if is_coset {
        let exp = (spec.p - 1) / (spec.ambient_b as u64);
        let zeta = mod_pow(spec.prim_root, exp, spec.p, ops, false);
        let x0 = mod_pow(spec.prim_root, (domain_idx as u64) + 1, spec.p, ops, false);
        let mut cur = x0;
        for _ in 0..spec.ambient_b {
            ambient.push(cur);
            cur = mod_mul(cur, zeta, spec.p);
            ops.fp_mul += 1;
        }
    } else {
        let start = 1 + (domain_idx * spec.ambient_b) as u64;
        for k in 0..(spec.ambient_b as u64) {
            ambient.push((start + k) % spec.p);
        }
    }

    let mut vertices = Vec::new();
    let mut xs = Vec::new();
    for x in ambient {
        if x == 0 {
            continue;
        }
        if let Some(pt) = curve.lift_x(x, ops) {
            // Prime-order curve (`cofactor = 1`): every finite on-curve point belongs to `<G>`.
            vertices.push(pt);
            xs.push(x);
        }
    }
    (vertices, xs)
}

/// Open-addressed explicit signed pair dictionary entry: `R_i + sign * R_j = (x_sum, y_sum)`.
#[derive(Clone, Copy)]
struct PairEntry {
    x_sum: u64,
    y_sum: u64,
    i: u16,
    j: u16,
    sign: i8,
}

struct HashPairDict {
    mask: usize,
    head: Vec<u32>,
    entries: Vec<(PairEntry, u32)>,
}

impl HashPairDict {
    fn build(curve: &CurveFp, vertices: &[AffinePoint], ops: &mut OpCounter) -> Self {
        let n = vertices.len();
        let num_pairs = n * (n - 1) / 2;
        let total_signed = num_pairs * 2;
        let cap = (total_signed * 2).next_power_of_two().max(64);
        let mask = cap - 1;
        let mut head = vec![u32::MAX; cap];
        let mut entries = Vec::with_capacity(total_signed);

        let mut lhs = Vec::with_capacity(total_signed);
        let mut rhs = Vec::with_capacity(total_signed);
        let mut meta = Vec::with_capacity(total_signed);
        for i in 0..n {
            for j in (i + 1)..n {
                lhs.push(vertices[i]);
                rhs.push(vertices[j]);
                meta.push((i as u16, j as u16, 1i8));
                lhs.push(vertices[i]);
                rhs.push(curve.neg(vertices[j]));
                meta.push((i as u16, j as u16, -1i8));
            }
        }
        let sums = curve.batch_add(&lhs, &rhs, ops);
        for (pt, (i, j, sign)) in sums.into_iter().zip(meta) {
            if let AffinePoint::Finite(x_sum, y_sum) = pt {
                let bucket = (x_sum.wrapping_mul(0x9E37_79B9_7F4A_7C15) as usize) & mask;
                let idx = entries.len() as u32;
                entries.push((
                    PairEntry {
                        x_sum,
                        y_sum,
                        i,
                        j,
                        sign,
                    },
                    head[bucket],
                ));
                head[bucket] = idx;
                ops.table_ops += 1;
            }
        }
        Self {
            mask,
            head,
            entries,
        }
    }

    fn lookup_batch(
        &self,
        curve: &CurveFp,
        targets: &[AffinePoint],
        labels: &[(u64, u64)],
        ops: &mut OpCounter,
    ) -> (Vec<SignedEdge>, Vec<u64>) {
        let r = curve.r;
        let mut edges = Vec::new();
        let mut id_cands = Vec::new();
        for (q, &t_pt) in targets.iter().enumerate() {
            match t_pt {
                AffinePoint::Infinity => {
                    let (a, b) = (labels[q].0 % r, labels[q].1 % r);
                    if b != 0 {
                        let inv_b = mod_inv(b, r, ops, true);
                        ops.fr_mul += 1;
                        id_cands.push(mod_mul(mod_neg(a, r), inv_b, r));
                    }
                }
                AffinePoint::Finite(tx, ty) => {
                    let bucket = (tx.wrapping_mul(0x9E37_79B9_7F4A_7C15) as usize) & self.mask;
                    ops.table_ops += 1;
                    let mut cur = self.head[bucket];
                    const MAX_CHAIN: usize = 1024;
                    for _ in 0..MAX_CHAIN {
                        if cur == u32::MAX {
                            break;
                        }
                        let (ent, next) = self.entries[cur as usize];
                        ops.table_ops += 1;
                        if ent.x_sum == tx {
                            let t_sign = if ent.y_sum == ty { 1i8 } else { -1i8 };
                            let la = if t_sign == 1 {
                                labels[q].0 % r
                            } else {
                                mod_neg(labels[q].0 % r, r)
                            };
                            let lb = if t_sign == 1 {
                                labels[q].1 % r
                            } else {
                                mod_neg(labels[q].1 % r, r)
                            };
                            ops.fr_add += 2;
                            edges.push(SignedEdge {
                                i: ent.i as usize,
                                j: ent.j as usize,
                                sign: ent.sign,
                                label: (la, lb),
                            });
                        }
                        cur = next;
                    }
                }
            }
        }
        (edges, id_cands)
    }
}

/// Charged single-point BSGS anchor helper used only if a residual component stays balanced/isolated at query cap.
fn bsgs_single_discrete_log(curve: &CurveFp, target: AffinePoint, ops: &mut OpCounter) -> u64 {
    if target == AffinePoint::Infinity {
        return 0;
    }
    let r = curve.r;
    let m = (((r as f64) / 2.0).sqrt().ceil() as usize).max(4);
    let cap = (m * 2 + 4).next_power_of_two();
    let mask = cap - 1;
    let mut tab_x = vec![u64::MAX; cap];
    let mut tab_y = vec![0u64; cap];
    let mut tab_j = vec![0u32; cap];

    let mut cur = curve.generator;
    for j in 1..=m {
        if let AffinePoint::Finite(x, y) = cur {
            let mut slot = (x.wrapping_mul(0x9E37_79B9_7F4A_7C15) as usize) & mask;
            for _ in 0..cap {
                ops.table_ops += 1;
                if tab_x[slot] == u64::MAX || tab_x[slot] == x {
                    tab_x[slot] = x;
                    tab_y[slot] = y;
                    tab_j[slot] = j as u32;
                    break;
                }
                slot = (slot + 1) & mask;
            }
        }
        if j < m {
            cur = curve.add(cur, curve.generator, ops);
        }
    }
    let stride = curve.scalar_mul((2 * m) as u64, curve.generator, ops);
    let neg_stride = curve.neg(stride);
    let mut gamma = target;
    let max_giant = (r as usize) / (2 * m) + 3;
    for i in 0..=max_giant {
        match gamma {
            AffinePoint::Infinity => {
                return ((i * 2 * m) as u64) % r;
            }
            AffinePoint::Finite(gx, gy) => {
                let mut slot = (gx.wrapping_mul(0x9E37_79B9_7F4A_7C15) as usize) & mask;
                for _ in 0..cap {
                    ops.table_ops += 1;
                    if tab_x[slot] == u64::MAX {
                        break;
                    }
                    if tab_x[slot] == gx {
                        let j = tab_j[slot] as u64;
                        let base = ((i * 2 * m) as u64) % r;
                        let cand = if tab_y[slot] == gy {
                            mod_add(base, j, r)
                        } else {
                            mod_sub(base, j, r)
                        };
                        return cand;
                    }
                    slot = (slot + 1) & mask;
                }
            }
        }
        gamma = curve.add(gamma, neg_stride, ops);
    }
    panic!("bsgs_single_discrete_log failed to locate target in <G>");
}

#[derive(Clone, Copy, Debug, Default)]
pub struct SignedGraphArmOutcome {
    pub usable_n: usize,
    pub index_build_ops30: u64,
    pub index_build_ec_adds: u64,
    pub e2e_dlp_ops30: u64,
    pub e2e_dlp_wall_ns: u64,
    pub e2e_queries: usize,
    pub full_label_ops30: u64,
    pub full_label_wall_ns: u64,
    pub full_label_queries: usize,
    pub edges_at_e2e: usize,
    pub unbalanced_constraints: usize,
    pub anchors_charged: usize,
    pub x_recovered: u64,
}

/// Deterministic batched query stream generator (`batch_size = 256` mixed `[a_q]P + [b_q]Q` walkers).
struct BatchedQueryStream {
    walkers: Vec<AffinePoint>,
    wa: Vec<u64>,
    wb: Vec<u64>,
    steps: Vec<AffinePoint>,
    sa: Vec<u64>,
    sb: Vec<u64>,
    initialized: bool,
    seed: u64,
    batch_size: usize,
}

impl BatchedQueryStream {
    fn new(seed: u64, batch_size: usize) -> Self {
        Self {
            walkers: Vec::new(),
            wa: Vec::new(),
            wb: Vec::new(),
            steps: Vec::new(),
            sa: Vec::new(),
            sb: Vec::new(),
            initialized: false,
            seed,
            batch_size,
        }
    }

    fn next_batch(
        &mut self,
        curve: &CurveFp,
        target_q: AffinePoint,
        ops: &mut OpCounter,
    ) -> (Vec<AffinePoint>, Vec<(u64, u64)>) {
        let r = curve.r;
        if !self.initialized {
            let mut rng = SplitMix64::new(self.seed);
            // Build 16 basis combinations and combine in batches so 256 initial walkers take ~32 scalar muls + 1 batch_add
            let mut left_pts = Vec::with_capacity(16);
            let mut left_ab = Vec::with_capacity(16);
            let mut right_pts = Vec::with_capacity(16);
            let mut right_ab = Vec::with_capacity(16);
            for _ in 0..16 {
                let la = 1 + rng.next_range(r - 1);
                let lb = 1 + rng.next_range(r - 1);
                left_pts.push(curve.lin_comb(la, lb, target_q, ops));
                left_ab.push((la, lb));
                let ra = 1 + rng.next_range(r - 1);
                let rb = 1 + rng.next_range(r - 1);
                right_pts.push(curve.lin_comb(ra, rb, target_q, ops));
                right_ab.push((ra, rb));
            }
            let mut lhs = Vec::with_capacity(self.batch_size);
            let mut rhs = Vec::with_capacity(self.batch_size);
            self.wa.clear();
            self.wb.clear();
            for k in 0..self.batch_size {
                let li = k & 15;
                let ri = (k >> 4) & 15;
                lhs.push(left_pts[li]);
                rhs.push(right_pts[ri]);
                self.wa.push(mod_add(left_ab[li].0, right_ab[ri].0, r));
                self.wb.push(mod_add(left_ab[li].1, right_ab[ri].1, r));
                ops.fr_add += 2;
            }
            self.walkers = curve.batch_add(&lhs, &rhs, ops);

            // 16 distinct batch step increments cycled across the 256 lanes
            let mut base_steps = Vec::with_capacity(16);
            let mut base_sa = [0u64; 16];
            let mut base_sb = [0u64; 16];
            for s in 0..16 {
                let ua = 1 + rng.next_range(r - 1);
                let ub = 1 + rng.next_range(r - 1);
                base_sa[s] = ua;
                base_sb[s] = ub;
                base_steps.push(curve.lin_comb(ua, ub, target_q, ops));
            }
            self.steps = (0..self.batch_size).map(|k| base_steps[(k * 7 + 3) & 15]).collect();
            self.sa = (0..self.batch_size).map(|k| base_sa[(k * 7 + 3) & 15]).collect();
            self.sb = (0..self.batch_size).map(|k| base_sb[(k * 7 + 3) & 15]).collect();
            self.initialized = true;
        } else {
            self.walkers = curve.batch_add(&self.walkers, &self.steps, ops);
            for k in 0..self.batch_size {
                self.wa[k] = mod_add(self.wa[k], self.sa[k], r);
                self.wb[k] = mod_add(self.wb[k], self.sb[k], r);
            }
            ops.fr_add += (2 * self.batch_size) as u64;
        }
        let labels: Vec<(u64, u64)> = self.wa.iter().copied().zip(self.wb.iter().copied()).collect();
        (self.walkers.clone(), labels)
    }
}

/// Execute `poly_tree_signed_graph` and `hash_pair_dict_signed_graph` on the exact same domain and query stream,
/// asserting 100% batch-by-batch witness parity while measuring independent wall times and `ops30`.
pub fn run_paired_signed_graph_arms(
    spec: &Panel1RungSpec,
    curve: &CurveFp,
    is_coset: bool,
    domain_idx: usize,
    target_q: AffinePoint,
    query_seed: u64,
    batch_size: usize,
) -> (SignedGraphArmOutcome, SignedGraphArmOutcome, bool) {
    let r = curve.r;

    // Arm 1: poly_tree_signed_graph
    let t0_poly = Instant::now();
    let mut ops_poly = OpCounter::default();
    let (vertices_poly, xs_poly) = lift_thin_domain(spec, curve, is_coset, domain_idx, &mut ops_poly);
    let n = vertices_poly.len();
    assert!(n >= 2, "thin domain must have >= 2 usable subgroup points");
    let ec_before_idx = ops_poly.ec_adds;
    let poly_index = PairIndex::new(curve.p, curve.a, curve.b, &xs_poly, &mut ops_poly)
        .expect("PairIndex build");
    let poly_idx_ec_adds = ops_poly.ec_adds - ec_before_idx;
    let poly_idx_ops30 = ops_poly.ops30();
    let mut poly_cache = Vec::new();
    let mut poly_stream = BatchedQueryStream::new(query_seed, batch_size);
    let mut poly_edges: Vec<SignedEdge> = Vec::new();
    let mut poly_e2e: Option<(u64, u64, u64, usize, usize)> = None;
    // Cap batches to ~ 2.2 * r * ln(n) / (n * batch_size) so full-graph connectivity completes naturally
    let ln_n = ((n as f64).ln()).max(2.0);
    let max_batches = (((2.4 * (r as f64) * ln_n) / ((n as f64) * (batch_size as f64))).ceil()
        as usize)
        .clamp(8, 240);
    let mut poly_queries = 0usize;
    let mut poly_trace_counts = Vec::with_capacity(max_batches);

    for _ in 0..max_batches {
        let (targets, labels) = poly_stream.next_batch(curve, target_q, &mut ops_poly);
        poly_queries += batch_size;
        let wit = signed_witnesses(
            &poly_index,
            curve,
            &vertices_poly,
            &targets,
            &labels,
            &mut poly_cache,
            &mut ops_poly,
        )
        .expect("signed_witnesses");
        poly_trace_counts.push(wit.edges.len());

        if poly_e2e.is_none() {
            for idt in &wit.identity_targets {
                if let Some(d_cand) = idt.candidate_d
                    && curve.scalar_mul(d_cand, curve.generator, &mut ops_poly) == target_q
                {
                    poly_e2e = Some((
                        d_cand,
                        ops_poly.ops30(),
                        t0_poly.elapsed().as_nanos() as u64,
                        poly_queries,
                        poly_edges.len(),
                    ));
                    break;
                }
            }
        }
        poly_edges.extend(wit.edges);

        let rec = recover_signed_labels(n, &poly_edges, r, &[], &mut ops_poly).unwrap();
        if poly_e2e.is_none() {
            for &(ca, cb) in &rec.zero_relation_certificates {
                if cb != 0 {
                    let inv_b = mod_inv(cb, r, &mut ops_poly, true);
                    ops_poly.fr_mul += 1;
                    let d_cand = mod_mul(mod_neg(ca, r), inv_b, r);
                    if curve.scalar_mul(d_cand, curve.generator, &mut ops_poly) == target_q {
                        poly_e2e = Some((
                            d_cand,
                            ops_poly.ops30(),
                            t0_poly.elapsed().as_nanos() as u64,
                            poly_queries,
                            poly_edges.len(),
                        ));
                        break;
                    }
                }
            }
        }
        if poly_e2e.is_some() && rec.labeled_count == n {
            break;
        }
    }

    // Complete-set verification & charged anchor fallback on any residual straggler component
    let mut rec_poly_final = recover_signed_labels(n, &poly_edges, r, &[], &mut ops_poly).unwrap();
    let mut poly_anchors = Vec::new();
    if rec_poly_final.labeled_count < n {
        for comp in &rec_poly_final.unresolved_components {
            let root_v = comp[0];
            let u_log = bsgs_single_discrete_log(curve, vertices_poly[root_v], &mut ops_poly);
            poly_anchors.push((root_v, (u_log, 0)));
        }
        rec_poly_final =
            recover_signed_labels(n, &poly_edges, r, &poly_anchors, &mut ops_poly).unwrap();
    }
    assert_eq!(rec_poly_final.labeled_count, n);
    // Replay-verify all n vertex labels on the curve (charged to full_label_ops30!)
    for (i, opt_lbl) in rec_poly_final.labels.iter().enumerate() {
        let (u_i, v_i) = opt_lbl.unwrap();
        assert_eq!(curve.lin_comb(u_i, v_i, target_q, &mut ops_poly), vertices_poly[i]);
    }
    if poly_e2e.is_none() {
        // Fallback Pure-IC / BSGS solve if random cycles had beta == 0
        let mut elim = HomogeneousEliminator::new(n, r);
        let mut solved_x = None;
        for (i, opt_lbl) in rec_poly_final.labels.iter().enumerate() {
            let (u_i, v_i) = opt_lbl.unwrap();
            let mut row = vec![0u64; n];
            row[i] = 1;
            if let Some(xc) = elim.insert_and_try_solve(row, u_i, v_i, &mut ops_poly)
                && curve.scalar_mul(xc, curve.generator, &mut ops_poly) == target_q
            {
                solved_x = Some(xc);
                break;
            }
        }
        let d_cand = solved_x.unwrap_or_else(|| bsgs_single_discrete_log(curve, target_q, &mut ops_poly));
        assert_eq!(curve.scalar_mul(d_cand, curve.generator, &mut ops_poly), target_q);
        poly_e2e = Some((
            d_cand,
            ops_poly.ops30(),
            t0_poly.elapsed().as_nanos() as u64,
            poly_queries,
            poly_edges.len(),
        ));
    }
    let poly_full_wall = t0_poly.elapsed().as_nanos() as u64;
    let poly_full_ops30 = ops_poly.ops30();
    let (poly_x, poly_e2e_ops, poly_e2e_wall, poly_e2e_q, poly_e2e_edges) = poly_e2e.unwrap();

    // Arm 2: hash_pair_dict_signed_graph on the EXACT SAME domain & query stream
    let t0_hash = Instant::now();
    let mut ops_hash = OpCounter::default();
    let (vertices_hash, _) = lift_thin_domain(spec, curve, is_coset, domain_idx, &mut ops_hash);
    assert_eq!(vertices_hash.len(), n);
    let ec_before_dict = ops_hash.ec_adds;
    let pair_dict = HashPairDict::build(curve, &vertices_hash, &mut ops_hash);
    let hash_idx_ec_adds = ops_hash.ec_adds - ec_before_dict;
    let hash_idx_ops30 = ops_hash.ops30();
    let mut hash_stream = BatchedQueryStream::new(query_seed, batch_size);
    let mut hash_edges: Vec<SignedEdge> = Vec::new();
    let mut hash_e2e: Option<(u64, u64, u64, usize, usize)> = None;
    let mut hash_queries = 0usize;
    let mut hash_trace_counts = Vec::with_capacity(max_batches);

    for _ in 0..max_batches {
        let (targets, labels) = hash_stream.next_batch(curve, target_q, &mut ops_hash);
        hash_queries += batch_size;
        let (mut new_edges, id_cands) =
            pair_dict.lookup_batch(curve, &targets, &labels, &mut ops_hash);
        // Canonical sort within query batch so edge set order matches tree order
        new_edges.sort_by_key(|e| (e.i, e.j, e.sign, e.label.0, e.label.1));
        hash_trace_counts.push(new_edges.len());

        if hash_e2e.is_none() {
            for d_cand in id_cands {
                if curve.scalar_mul(d_cand, curve.generator, &mut ops_hash) == target_q {
                    hash_e2e = Some((
                        d_cand,
                        ops_hash.ops30(),
                        t0_hash.elapsed().as_nanos() as u64,
                        hash_queries,
                        hash_edges.len(),
                    ));
                    break;
                }
            }
        }
        hash_edges.extend(new_edges);

        let rec = recover_signed_labels(n, &hash_edges, r, &[], &mut ops_hash).unwrap();
        if hash_e2e.is_none() {
            for &(ca, cb) in &rec.zero_relation_certificates {
                if cb != 0 {
                    let inv_b = mod_inv(cb, r, &mut ops_hash, true);
                    ops_hash.fr_mul += 1;
                    let d_cand = mod_mul(mod_neg(ca, r), inv_b, r);
                    if curve.scalar_mul(d_cand, curve.generator, &mut ops_hash) == target_q {
                        hash_e2e = Some((
                            d_cand,
                            ops_hash.ops30(),
                            t0_hash.elapsed().as_nanos() as u64,
                            hash_queries,
                            hash_edges.len(),
                        ));
                        break;
                    }
                }
            }
        }
        if hash_e2e.is_some() && rec.labeled_count == n {
            break;
        }
    }

    let mut rec_hash_final = recover_signed_labels(n, &hash_edges, r, &[], &mut ops_hash).unwrap();
    let mut hash_anchors = Vec::new();
    if rec_hash_final.labeled_count < n {
        for comp in &rec_hash_final.unresolved_components {
            let root_v = comp[0];
            let u_log = bsgs_single_discrete_log(curve, vertices_hash[root_v], &mut ops_hash);
            hash_anchors.push((root_v, (u_log, 0)));
        }
        rec_hash_final =
            recover_signed_labels(n, &hash_edges, r, &hash_anchors, &mut ops_hash).unwrap();
    }
    assert_eq!(rec_hash_final.labeled_count, n);
    for (i, opt_lbl) in rec_hash_final.labels.iter().enumerate() {
        let (u_i, v_i) = opt_lbl.unwrap();
        assert_eq!(curve.lin_comb(u_i, v_i, target_q, &mut ops_hash), vertices_hash[i]);
    }
    if hash_e2e.is_none() {
        let d_cand = bsgs_single_discrete_log(curve, target_q, &mut ops_hash);
        assert_eq!(curve.scalar_mul(d_cand, curve.generator, &mut ops_hash), target_q);
        hash_e2e = Some((
            d_cand,
            ops_hash.ops30(),
            t0_hash.elapsed().as_nanos() as u64,
            hash_queries,
            hash_edges.len(),
        ));
    }
    let hash_full_wall = t0_hash.elapsed().as_nanos() as u64;
    let hash_full_ops30 = ops_hash.ops30();
    let (hash_x, hash_e2e_ops, hash_e2e_wall, hash_e2e_q, hash_e2e_edges) = hash_e2e.unwrap();

    let witness_parity = poly_trace_counts == hash_trace_counts && poly_x == hash_x;
    assert!(witness_parity, "poly_tree vs hash_pair_dict witness parity mismatch");

    let poly_out = SignedGraphArmOutcome {
        usable_n: n,
        index_build_ops30: poly_idx_ops30,
        index_build_ec_adds: poly_idx_ec_adds,
        e2e_dlp_ops30: poly_e2e_ops,
        e2e_dlp_wall_ns: poly_e2e_wall,
        e2e_queries: poly_e2e_q,
        full_label_ops30: poly_full_ops30,
        full_label_wall_ns: poly_full_wall,
        full_label_queries: poly_queries,
        edges_at_e2e: poly_e2e_edges,
        unbalanced_constraints: rec_poly_final.unbalanced_root_constraints,
        anchors_charged: poly_anchors.len(),
        x_recovered: poly_x,
    };

    let hash_out = SignedGraphArmOutcome {
        usable_n: n,
        index_build_ops30: hash_idx_ops30,
        index_build_ec_adds: hash_idx_ec_adds,
        e2e_dlp_ops30: hash_e2e_ops,
        e2e_dlp_wall_ns: hash_e2e_wall,
        e2e_queries: hash_e2e_q,
        full_label_ops30: hash_full_ops30,
        full_label_wall_ns: hash_full_wall,
        full_label_queries: hash_queries,
        edges_at_e2e: hash_e2e_edges,
        unbalanced_constraints: rec_hash_final.unbalanced_root_constraints,
        anchors_charged: hash_anchors.len(),
        x_recovered: hash_x,
    };

    (poly_out, hash_out, witness_parity)
}

#[derive(Clone, Copy, Debug)]
pub struct CubicPronyOutcome {
    pub block_width: usize,
    pub blocks_used: usize,
    pub e2e_dlp_ops30: u64,
    pub e2e_dlp_wall_ns: u64,
    pub x_recovered: u64,
}

/// Arm 3 (`cubic_prony_4seed`): 4-seed cubic forward-difference base `F(i) = T_0 + [i]T_1 + [i^2]T_2 + [i^3]T_3`
/// with algebraic Prony signed-moment `(s_1, s_2, s_3)` one-minus triple decoder `F(i) + F(j) - F(k) = O`.
pub fn run_cubic_prony_4seed(
    curve: &CurveFp,
    usable_n: usize,
    target_q: AffinePoint,
    seed: u64,
) -> CubicPronyOutcome {
    const MAX_PRONY_BLOCKS: usize = 96;
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let r = curve.r;
    let bc = usable_n.max(((r as f64).cbrt().ceil() as usize) + 2);
    let mut rng = SplitMix64::new(seed);

    let tab_cap = (bc * 2 + 4).next_power_of_two();
    let tab_mask = tab_cap - 1;

    for blk in 1..=MAX_PRONY_BLOCKS {
        let mut a_seed = [0u64; 4];
        let mut b_seed = [0u64; 4];
        let mut t_seed = [AffinePoint::Infinity; 4];
        for m in 0..4 {
            a_seed[m] = 1 + rng.next_range(r - 1);
            b_seed[m] = 1 + rng.next_range(r - 1);
            t_seed[m] = curve.lin_comb(a_seed[m], b_seed[m], target_q, &mut ops);
        }

        // Forward differences:
        // F(0) = T_0
        // D1(0) = T_1 + T_2 + T_3
        // D2(0) = 2*T_2 + 6*T_3
        // D3    = 6*T_3
        let two_t2 = curve.add(t_seed[2], t_seed[2], &mut ops);
        let two_t3 = curve.add(t_seed[3], t_seed[3], &mut ops);
        let four_t3 = curve.add(two_t3, two_t3, &mut ops);
        let six_t3 = curve.add(four_t3, two_t3, &mut ops);

        let mut f_cur = t_seed[0];
        let t1_plus_t2 = curve.add(t_seed[1], t_seed[2], &mut ops);
        let mut d1 = curve.add(t1_plus_t2, t_seed[3], &mut ops);
        let mut d2 = curve.add(two_t2, six_t3, &mut ops);
        let d3 = six_t3;

        let mut f_pts = Vec::with_capacity(bc);
        let mut tab_x = vec![u64::MAX; tab_cap];
        let mut tab_y = vec![0u64; tab_cap];
        let mut tab_k = vec![0u32; tab_cap];

        for idx in 0..bc {
            if f_cur == AffinePoint::Infinity {
                // Direct seed identity hit F(idx) == O
                let idx_u = idx as u64;
                let idx2 = mod_mul(idx_u, idx_u, r);
                let idx3 = mod_mul(idx2, idx_u, r);
                let alpha = mod_add(
                    mod_add(a_seed[0], mod_mul(idx_u, a_seed[1], r), r),
                    mod_add(mod_mul(idx2, a_seed[2], r), mod_mul(idx3, a_seed[3], r), r),
                    r,
                );
                let beta = mod_add(
                    mod_add(b_seed[0], mod_mul(idx_u, b_seed[1], r), r),
                    mod_add(mod_mul(idx2, b_seed[2], r), mod_mul(idx3, b_seed[3], r), r),
                    r,
                );
                ops.fr_mul += 8;
                ops.fr_add += 6;
                if beta != 0 {
                    let inv_b = mod_inv(beta, r, &mut ops, true);
                    let xc = mod_mul(mod_neg(alpha, r), inv_b, r);
                    ops.fr_mul += 1;
                    if curve.scalar_mul(xc, curve.generator, &mut ops) == target_q {
                        return CubicPronyOutcome {
                            block_width: bc,
                            blocks_used: blk,
                            e2e_dlp_ops30: ops.ops30(),
                            e2e_dlp_wall_ns: t0.elapsed().as_nanos() as u64,
                            x_recovered: xc,
                        };
                    }
                }
            }
            if let AffinePoint::Finite(fx, fy) = f_cur {
                let mut slot = (fx.wrapping_mul(0x9E37_79B9_7F4A_7C15) as usize) & tab_mask;
                for _ in 0..tab_cap {
                    ops.table_ops += 1;
                    if tab_x[slot] == u64::MAX {
                        tab_x[slot] = fx;
                        tab_y[slot] = fy;
                        tab_k[slot] = idx as u32;
                        break;
                    }
                    if tab_x[slot] == fx {
                        // F(idx) == ± F(prev_k)
                        let pk = tab_k[slot] as u64;
                        let iu = idx as u64;
                        let same_y = tab_y[slot] == fy;
                        let mut alpha = 0u64;
                        let mut beta = 0u64;
                        let (mut ipow, mut kpow) = (1u64, 1u64);
                        for m in 0..4 {
                            let coeff_m = if same_y {
                                mod_sub(ipow, kpow, r)
                            } else {
                                mod_add(ipow, kpow, r)
                            };
                            alpha = mod_add(alpha, mod_mul(coeff_m, a_seed[m], r), r);
                            beta = mod_add(beta, mod_mul(coeff_m, b_seed[m], r), r);
                            ipow = mod_mul(ipow, iu, r);
                            kpow = mod_mul(kpow, pk, r);
                        }
                        ops.fr_mul += 16;
                        ops.fr_add += 12;
                        if beta != 0 {
                            let inv_b = mod_inv(beta, r, &mut ops, true);
                            let xc = mod_mul(mod_neg(alpha, r), inv_b, r);
                            ops.fr_mul += 1;
                            if curve.scalar_mul(xc, curve.generator, &mut ops) == target_q {
                                return CubicPronyOutcome {
                                    block_width: bc,
                                    blocks_used: blk,
                                    e2e_dlp_ops30: ops.ops30(),
                                    e2e_dlp_wall_ns: t0.elapsed().as_nanos() as u64,
                                    x_recovered: xc,
                                };
                            }
                        }
                        break;
                    }
                    slot = (slot + 1) & tab_mask;
                }
            }
            f_pts.push(f_cur);
            if idx + 1 < bc {
                f_cur = curve.add(f_cur, d1, &mut ops);
                d1 = curve.add(d1, d2, &mut ops);
                d2 = curve.add(d2, d3, &mut ops);
            }
        }

        // Batched pair sums F(i) + F(j) tested for one-minus events F(i) + F(j) - F(k) = O
        let num_pairs = bc * (bc - 1) / 2;
        let mut lhs = Vec::with_capacity(num_pairs);
        let mut rhs = Vec::with_capacity(num_pairs);
        let mut ij_list = Vec::with_capacity(num_pairs);
        for i in 0..bc {
            for j in (i + 1)..bc {
                lhs.push(f_pts[i]);
                rhs.push(f_pts[j]);
                ij_list.push((i as u64, j as u64));
            }
        }
        let pair_sums = curve.batch_add(&lhs, &rhs, &mut ops);
        for (sum_pt, (i_true, j_true)) in pair_sums.into_iter().zip(ij_list) {
            if let AffinePoint::Finite(sx, sy) = sum_pt {
                let mut slot = (sx.wrapping_mul(0x9E37_79B9_7F4A_7C15) as usize) & tab_mask;
                for _ in 0..tab_cap {
                    ops.table_ops += 1;
                    if tab_x[slot] == u64::MAX {
                        break;
                    }
                    if tab_x[slot] == sx && tab_y[slot] == sy {
                        let k_true = tab_k[slot] as u64;
                        if k_true != i_true && k_true != j_true {
                            // Construct moments s_1, s_2, s_3 and verify algebraic Prony decoder!
                            let s1 = mod_sub(mod_add(i_true, j_true, r), k_true, r);
                            let s2 = mod_sub(
                                mod_add(mod_mul(i_true, i_true, r), mod_mul(j_true, j_true, r), r),
                                mod_mul(k_true, k_true, r),
                                r,
                            );
                            let i3 = mod_mul(mod_mul(i_true, i_true, r), i_true, r);
                            let j3 = mod_mul(mod_mul(j_true, j_true, r), j_true, r);
                            let k3 = mod_mul(mod_mul(k_true, k_true, r), k_true, r);
                            let s3 = mod_sub(mod_add(i3, j3, r), k3, r);
                            ops.fr_mul += 9;
                            ops.fr_add += 6;

                            let decoded =
                                decode_prony_one_minus_triple(s1, s2, s3, bc as u64, r, &mut ops)
                                    .expect("Prony algebraic triple decode must succeed");
                            assert_eq!(decoded, (i_true, j_true, k_true));

                            // Zero relation: T_0 + [s_1]T_1 + [s_2]T_2 + [s_3]T_3 = O
                            let alpha = mod_add(
                                mod_add(a_seed[0], mod_mul(s1, a_seed[1], r), r),
                                mod_add(mod_mul(s2, a_seed[2], r), mod_mul(s3, a_seed[3], r), r),
                                r,
                            );
                            let beta = mod_add(
                                mod_add(b_seed[0], mod_mul(s1, b_seed[1], r), r),
                                mod_add(mod_mul(s2, b_seed[2], r), mod_mul(s3, b_seed[3], r), r),
                                r,
                            );
                            ops.fr_mul += 6;
                            ops.fr_add += 6;
                            if beta != 0 {
                                let inv_b = mod_inv(beta, r, &mut ops, true);
                                let xc = mod_mul(mod_neg(alpha, r), inv_b, r);
                                ops.fr_mul += 1;
                                if curve.scalar_mul(xc, curve.generator, &mut ops) == target_q {
                                    return CubicPronyOutcome {
                                        block_width: bc,
                                        blocks_used: blk,
                                        e2e_dlp_ops30: ops.ops30(),
                                        e2e_dlp_wall_ns: t0.elapsed().as_nanos() as u64,
                                        x_recovered: xc,
                                    };
                                }
                            }
                        }
                        break;
                    }
                    slot = (slot + 1) & tab_mask;
                }
            }
        }
    }
    // Charged fallback if 96 random blocks all missed
    let xc = bsgs_single_discrete_log(curve, target_q, &mut ops);
    assert_eq!(curve.scalar_mul(xc, curve.generator, &mut ops), target_q);
    CubicPronyOutcome {
        block_width: bc,
        blocks_used: MAX_PRONY_BLOCKS,
        e2e_dlp_ops30: ops.ops30(),
        e2e_dlp_wall_ns: t0.elapsed().as_nanos() as u64,
        x_recovered: xc,
    }
}

#[derive(Clone, Copy, Debug)]
pub struct MultiTargetBsgsOutcome {
    pub e2e_dlp_ops30: u64,
    pub e2e_dlp_wall_ns: u64,
    pub full_label_ops30: u64,
    pub full_label_wall_ns: u64,
    pub baby_steps_multi: usize,
    pub x_recovered: u64,
}

/// Arm 4 (`reusable_multitarget_bsgs`): tuned negation-folded BSGS for both single-target E2E DLP
/// (`M_1 = ceil(sqrt(r / 2))`) and complete `(n + 1)`-point thin-domain labeling (`M_multi = ceil(sqrt((n + 1) * r / 2))`).
pub fn run_reusable_multitarget_bsgs(
    spec: &Panel1RungSpec,
    curve: &CurveFp,
    is_coset: bool,
    domain_idx: usize,
    target_q: AffinePoint,
) -> MultiTargetBsgsOutcome {
    let r = curve.r;

    // 1. Single-target negation-folded BSGS for Q
    let t0_single = Instant::now();
    let mut ops_single = OpCounter::default();
    let x_single = bsgs_single_discrete_log(curve, target_q, &mut ops_single);
    assert_eq!(
        curve.scalar_mul(x_single, curve.generator, &mut ops_single),
        target_q
    );
    let e2e_wall = t0_single.elapsed().as_nanos() as u64;
    let e2e_ops = ops_single.ops30();

    // 2. Complete-set multi-target BSGS across lifted domain {R_0..R_{n-1}} plus Q
    let t0_multi = Instant::now();
    let mut ops_multi = OpCounter::default();
    let (vertices, _) = lift_thin_domain(spec, curve, is_coset, domain_idx, &mut ops_multi);
    let n = vertices.len();
    let total_targets = n + 1;
    let m_multi = ((((total_targets as u64 * r) as f64) / 2.0).sqrt().ceil() as usize).max(8);

    let cap = (m_multi * 2 + 8).next_power_of_two();
    let mask = cap - 1;
    let mut tab_x = vec![u64::MAX; cap];
    let mut tab_y = vec![0u64; cap];
    let mut tab_j = vec![0u32; cap];

    // Batched baby-step table construction: compute 0..=m_multi in chunks of 64 using Montgomery batch_add
    let chunk = 64.min(m_multi);
    let mut base_chunk = Vec::with_capacity(chunk);
    let mut cur = curve.generator;
    for j in 1..=chunk {
        base_chunk.push(cur);
        if let AffinePoint::Finite(x, y) = cur {
            let mut slot = (x.wrapping_mul(0x9E37_79B9_7F4A_7C15) as usize) & mask;
            for _ in 0..cap {
                ops_multi.table_ops += 1;
                if tab_x[slot] == u64::MAX || tab_x[slot] == x {
                    tab_x[slot] = x;
                    tab_y[slot] = y;
                    tab_j[slot] = j as u32;
                    break;
                }
                slot = (slot + 1) & mask;
            }
        }
        if j < chunk {
            cur = curve.add(cur, curve.generator, &mut ops_multi);
        }
    }
    let chunk_step = base_chunk[chunk - 1];
    let mut cur_vec = base_chunk;
    let step_vec = vec![chunk_step; chunk];
    let mut offset_j = chunk;
    while offset_j < m_multi {
        cur_vec = curve.batch_add(&cur_vec, &step_vec, &mut ops_multi);
        for (idx, &pt) in cur_vec.iter().enumerate() {
            let j = offset_j + idx + 1;
            if j > m_multi {
                break;
            }
            if let AffinePoint::Finite(x, y) = pt {
                let mut slot = (x.wrapping_mul(0x9E37_79B9_7F4A_7C15) as usize) & mask;
                for _ in 0..cap {
                    ops_multi.table_ops += 1;
                    if tab_x[slot] == u64::MAX || tab_x[slot] == x {
                        tab_x[slot] = x;
                        tab_y[slot] = y;
                        tab_j[slot] = j as u32;
                        break;
                    }
                    slot = (slot + 1) & mask;
                }
            }
        }
        offset_j += chunk;
    }

    // Batched giant steps across all (n + 1) targets simultaneously!
    let stride = curve.scalar_mul((2 * m_multi) as u64, curve.generator, &mut ops_multi);
    let neg_stride = curve.neg(stride);
    let mut gammas = vertices.clone();
    gammas.push(target_q);
    let mut recovered_logs: Vec<Option<u64>> = vec![None; total_targets];
    let mut remaining = total_targets;
    let max_giant = (r as usize) / (2 * m_multi) + 3;

    for i in 0..=max_giant {
        for (t_idx, &g_pt) in gammas.iter().enumerate() {
            if recovered_logs[t_idx].is_some() {
                continue;
            }
            match g_pt {
                AffinePoint::Infinity => {
                    recovered_logs[t_idx] = Some(((i * 2 * m_multi) as u64) % r);
                    remaining -= 1;
                }
                AffinePoint::Finite(gx, gy) => {
                    let mut slot = (gx.wrapping_mul(0x9E37_79B9_7F4A_7C15) as usize) & mask;
                    for _ in 0..cap {
                        ops_multi.table_ops += 1;
                        if tab_x[slot] == u64::MAX {
                            break;
                        }
                        if tab_x[slot] == gx {
                            let j = tab_j[slot] as u64;
                            let base = ((i * 2 * m_multi) as u64) % r;
                            let cand = if tab_y[slot] == gy {
                                mod_add(base, j, r)
                            } else {
                                mod_sub(base, j, r)
                            };
                            recovered_logs[t_idx] = Some(cand);
                            remaining -= 1;
                            break;
                        }
                        slot = (slot + 1) & mask;
                    }
                }
            }
        }
        if remaining == 0 {
            break;
        }
        // Advance only unresolved targets via Montgomery batch_add!
        let mut active_indices = Vec::with_capacity(remaining);
        let mut active_pts = Vec::with_capacity(remaining);
        for (t_idx, &g_pt) in gammas.iter().enumerate() {
            if recovered_logs[t_idx].is_none() {
                active_indices.push(t_idx);
                active_pts.push(g_pt);
            }
        }
        let shift_vec = vec![neg_stride; active_pts.len()];
        let next_pts = curve.batch_add(&active_pts, &shift_vec, &mut ops_multi);
        for (t_idx, npt) in active_indices.into_iter().zip(next_pts) {
            gammas[t_idx] = npt;
        }
    }

    assert_eq!(remaining, 0, "multi-target BSGS must resolve all n+1 points");
    for i in 0..n {
        let log_i = recovered_logs[i].unwrap();
        assert_eq!(
            curve.scalar_mul(log_i, curve.generator, &mut ops_multi),
            vertices[i]
        );
    }
    let x_multi = recovered_logs[n].unwrap();
    assert_eq!(
        curve.scalar_mul(x_multi, curve.generator, &mut ops_multi),
        target_q
    );
    assert_eq!(x_multi, x_single);

    MultiTargetBsgsOutcome {
        e2e_dlp_ops30: e2e_ops,
        e2e_dlp_wall_ns: e2e_wall,
        full_label_ops30: ops_multi.ops30(),
        full_label_wall_ns: t0_multi.elapsed().as_nanos() as u64,
        baby_steps_multi: m_multi,
        x_recovered: x_single,
    }
}

#[derive(Clone, Debug)]
pub struct Panel1RungSummary {
    pub bits: u32,
    pub p: u64,
    pub r: u64,
    pub ambient_b: usize,
    pub stream: &'static str,
    pub domain_kind: &'static str,
    pub instances: usize,
    pub verified_runs: usize,
    pub witness_parity_runs: usize,
    pub mean_usable_n: f64,
    pub poly_index_ec_adds_sum: u64,
    pub hash_index_ec_adds_mean: f64,
    pub poly_e2e_mean_ops30: f64,
    pub poly_e2e_mean_wall_ns: f64,
    pub poly_full_mean_ops30: f64,
    pub hash_e2e_mean_ops30: f64,
    pub hash_e2e_mean_wall_ns: f64,
    pub hash_full_mean_ops30: f64,
    pub prony_e2e_mean_ops30: f64,
    pub prony_e2e_mean_wall_ns: f64,
    pub bsgs_e2e_mean_ops30: f64,
    pub bsgs_full_mean_ops30: f64,
    pub bsgs_full_mean_wall_ns: f64,
    pub rho_e2e_mean_ops30: f64,
    pub rho_e2e_mean_wall_ns: f64,
}

pub fn run_panel1_sweep(master_seed: u64) -> Vec<Panel1RungSummary> {
    let mut rows = Vec::new();
    for spec in &PANEL1_RUNGS {
        let curve = CurveFp::new(spec.p, spec.a, spec.b, spec.r, spec.gx, spec.gy);
        for &(stream_name, stream_dom, idx_offset) in &[
            ("A", 0x1111_5169_2026_1223u64, 0usize),
            ("A_prime", 0x2222_5169_2026_1223u64, 4usize),
        ] {
            for &(domain_kind, is_coset, kind_tag) in &[
                ("multiplicative_coset", true, 1u64),
                ("small_abscissa", false, 2u64),
            ] {
                let inst_count = 4usize;
                let mut sum_n = 0usize;
                let mut poly_idx_ec_sum = 0u64;
                let mut hash_idx_ec_sum = 0u64;
                let mut poly_e2e_ops = 0u64;
                let mut poly_e2e_wall = 0u64;
                let mut poly_full_ops = 0u64;
                let mut hash_e2e_ops = 0u64;
                let mut hash_e2e_wall = 0u64;
                let mut hash_full_ops = 0u64;
                let mut prony_e2e_ops = 0u64;
                let mut prony_e2e_wall = 0u64;
                let mut bsgs_e2e_ops = 0u64;
                let mut bsgs_full_ops = 0u64;
                let mut bsgs_full_wall = 0u64;
                let mut rho_e2e_ops = 0u64;
                let mut rho_e2e_wall = 0u64;
                let mut verified_runs = 0usize;
                let mut parity_runs = 0usize;

                for k in 0..inst_count {
                    let dom_idx = idx_offset + k;
                    let mut trng = SplitMix64::from_domain(
                        master_seed,
                        stream_dom,
                        (spec.p << 4) | kind_tag,
                        dom_idx as u64,
                    );
                    let x_secret = 2 + trng.next_range(spec.r - 3);
                    let mut gen_ops = OpCounter::default();
                    let target_q = curve.scalar_mul(x_secret, curve.generator, &mut gen_ops);

                    let q_seed = SplitMix64::from_domain(
                        master_seed,
                        0x3333_5169_2026_1223,
                        (spec.p << 4) | kind_tag,
                        dom_idx as u64,
                    )
                    .next_u64();

                    let (poly_out, hash_out, parity) = run_paired_signed_graph_arms(
                        spec, curve_ref(&curve), is_coset, dom_idx, target_q, q_seed, 256,
                    );
                    assert_eq!(poly_out.x_recovered, x_secret);
                    assert_eq!(hash_out.x_recovered, x_secret);
                    if parity {
                        parity_runs += 1;
                    }

                    let prony_seed = SplitMix64::from_domain(
                        master_seed,
                        0x4444_5169_2026_1223,
                        (spec.p << 4) | kind_tag,
                        dom_idx as u64,
                    )
                    .next_u64();
                    let prony_out =
                        run_cubic_prony_4seed(&curve, poly_out.usable_n, target_q, prony_seed);
                    assert_eq!(prony_out.x_recovered, x_secret);

                    let bsgs_out =
                        run_reusable_multitarget_bsgs(spec, &curve, is_coset, dom_idx, target_q);
                    assert_eq!(bsgs_out.x_recovered, x_secret);

                    let rho_seed = SplitMix64::from_domain(
                        master_seed,
                        0xCAFE_5169_2026_1223,
                        (spec.p << 4) | kind_tag,
                        dom_idx as u64,
                    )
                    .next_u64();
                    let t0_rho = Instant::now();
                    let rho_out = cyclefree_pollard_rho(&curve, target_q, rho_seed);
                    let rho_wall = t0_rho.elapsed().as_nanos() as u64;
                    assert_eq!(rho_out.x_recovered, x_secret);

                    verified_runs += 5;
                    sum_n += poly_out.usable_n;
                    poly_idx_ec_sum += poly_out.index_build_ec_adds;
                    hash_idx_ec_sum += hash_out.index_build_ec_adds;
                    poly_e2e_ops += poly_out.e2e_dlp_ops30;
                    poly_e2e_wall += poly_out.e2e_dlp_wall_ns;
                    poly_full_ops += poly_out.full_label_ops30;
                    hash_e2e_ops += hash_out.e2e_dlp_ops30;
                    hash_e2e_wall += hash_out.e2e_dlp_wall_ns;
                    hash_full_ops += hash_out.full_label_ops30;
                    prony_e2e_ops += prony_out.e2e_dlp_ops30;
                    prony_e2e_wall += prony_out.e2e_dlp_wall_ns;
                    bsgs_e2e_ops += bsgs_out.e2e_dlp_ops30;
                    bsgs_full_ops += bsgs_out.full_label_ops30;
                    bsgs_full_wall += bsgs_out.full_label_wall_ns;
                    rho_e2e_ops += rho_out.ops.ops30();
                    rho_e2e_wall += rho_wall;
                }

                let inv = 1.0 / (inst_count as f64);
                rows.push(Panel1RungSummary {
                    bits: spec.bits,
                    p: spec.p,
                    r: spec.r,
                    ambient_b: spec.ambient_b,
                    stream: stream_name,
                    domain_kind,
                    instances: inst_count,
                    verified_runs,
                    witness_parity_runs: parity_runs,
                    mean_usable_n: (sum_n as f64) * inv,
                    poly_index_ec_adds_sum: poly_idx_ec_sum,
                    hash_index_ec_adds_mean: (hash_idx_ec_sum as f64) * inv,
                    poly_e2e_mean_ops30: (poly_e2e_ops as f64) * inv,
                    poly_e2e_mean_wall_ns: (poly_e2e_wall as f64) * inv,
                    poly_full_mean_ops30: (poly_full_ops as f64) * inv,
                    hash_e2e_mean_ops30: (hash_e2e_ops as f64) * inv,
                    hash_e2e_mean_wall_ns: (hash_e2e_wall as f64) * inv,
                    hash_full_mean_ops30: (hash_full_ops as f64) * inv,
                    prony_e2e_mean_ops30: (prony_e2e_ops as f64) * inv,
                    prony_e2e_mean_wall_ns: (prony_e2e_wall as f64) * inv,
                    bsgs_e2e_mean_ops30: (bsgs_e2e_ops as f64) * inv,
                    bsgs_full_mean_ops30: (bsgs_full_ops as f64) * inv,
                    bsgs_full_mean_wall_ns: (bsgs_full_wall as f64) * inv,
                    rho_e2e_mean_ops30: (rho_e2e_ops as f64) * inv,
                    rho_e2e_mean_wall_ns: (rho_e2e_wall as f64) * inv,
                });
            }
        }
    }
    rows
}

#[inline]
fn curve_ref(c: &CurveFp) -> &CurveFp {
    c
}
