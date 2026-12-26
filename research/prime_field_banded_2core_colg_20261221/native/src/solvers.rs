//! Cold Pure-IC relation streams, Part A paired stopping-rule harness (`streaming_2core_colg_pivot`
//! vs `full_saturation_coupon_collector`), Part B cold banded-graph & recurrence-handle solvers
//! (`windowed_banded_filter`, `known_rhs_handle_menu`, `unconstrained_2core_ic`, `pollard_rho`),
//! planted banded-oracle positive control, and blind `eval_point(E, G, Q)` entry point.

use std::collections::HashMap;

use crate::field_curve::{Fp, OpMetrics, OrdinaryCurve, SplitMix64};
use crate::linalg_2core::{
    extract_2core, solve_markowitz_2core_rref, solve_sparse_wiedemann_2core, BandedEchelonModR,
    IncrementalEchelonModR, RelRow, StreamingUnionFindGQ,
};

#[derive(Clone, Debug)]
struct WalkStep {
    du: u64,
    dv: u64,
    pt: (u64, u64),
}

/// Builds a 16-entry pseudorandom step table `W_t = [du_t]G + [dv_t]Q` in `O(1)` curve additions
/// via a seeded Fibonacci-like recurrence on `(G, Q)`, charging every `F_p` operation.
fn build_walk_table(
    curve: &OrdinaryCurve,
    gen: (u64, u64),
    target_q: (u64, u64),
    rng: &mut SplitMix64,
    ops: &mut OpMetrics,
) -> Vec<WalkStep> {
    let r = curve.n;
    let mut table = Vec::with_capacity(16);

    // Seed two distinct base combinations from small random steps (<= 6 adds)
    let a0 = 1 + (rng.next_u64() % 3);
    let b0 = 1 + (rng.next_u64() % 3);
    let p0_g = curve.ec_mul(a0, Some(gen), ops).unwrap();
    let p0_q = curve.ec_mul(b0, Some(target_q), ops).unwrap();
    let mut prev2 = if let Some(pt) = curve.ec_add(Some(p0_g), Some(p0_q), ops) {
        WalkStep {
            du: a0 % r,
            dv: b0 % r,
            pt,
        }
    } else {
        // Fallback when [a0]G == -[b0]Q: add G once more
        let pt = curve.ec_add(Some(p0_g), Some(gen), ops).unwrap();
        let pt2 = curve.ec_add(Some(pt), Some(p0_q), ops).unwrap();
        WalkStep {
            du: (a0 + 1) % r,
            dv: b0 % r,
            pt: pt2,
        }
    };

    let a1 = 2 + (rng.next_u64() % 3);
    let b1 = 1 + (rng.next_u64() % 4);
    let p1_g = curve.ec_mul(a1, Some(gen), ops).unwrap();
    let p1_q = curve.ec_mul(b1, Some(target_q), ops).unwrap();
    let mut prev1 = if let Some(pt) = curve.ec_add(Some(p1_g), Some(p1_q), ops) {
        WalkStep {
            du: a1 % r,
            dv: b1 % r,
            pt,
        }
    } else {
        let pt = curve.ec_add(Some(p1_g), Some(gen), ops).unwrap();
        let pt2 = curve.ec_add(Some(pt), Some(p1_q), ops).unwrap();
        WalkStep {
            du: (a1 + 1) % r,
            dv: b1 % r,
            pt: pt2,
        }
    };

    table.push(prev2.clone());
    table.push(prev1.clone());

    while table.len() < 16 {
        let mut du = (prev1.du + prev2.du) % r;
        let mut dv = (prev1.dv + prev2.dv) % r;
        let mut cand = curve.ec_add(Some(prev1.pt), Some(prev2.pt), ops);
        if (rng.next_u64() & 1) == 1 {
            du = (du + 1) % r;
            cand = curve.ec_add(cand, Some(gen), ops);
        } else {
            dv = (dv + 1) % r;
            cand = curve.ec_add(cand, Some(target_q), ops);
        }
        while cand.is_none() || du == 0 || dv == 0 {
            du = (du + 1) % r;
            cand = curve.ec_add(cand, Some(gen), ops);
        }
        let step = WalkStep {
            du,
            dv,
            pt: cand.expect("non-identity walk table entry"),
        };
        prev2 = prev1;
        prev1 = step.clone();
        table.push(step);
    }
    table
}

/// Deterministic blind Pure-IC chord relation stream over `E(F_p)` (`m in {2, 3}`),
/// optionally restricted to interval bandwidth `band_w` (`1 <= |i_1 - i_2| < w`).
pub struct ChordRelationStream<'a> {
    curve: &'a OrdinaryCurve,
    fb: &'a [(u64, u64)],
    x_lookup: &'a [u16],
    arity_m: usize,
    band_w: Option<usize>,
    rng: SplitMix64,
    walk_table: Vec<WalkStep>,
    u_cur: u64,
    v_cur: u64,
    pt_cur: (u64, u64),
    pub trials: u64,
    pub fp_ops: OpMetrics,
}

pub struct StreamConfig {
    pub arity_m: usize,
    pub band_w: Option<usize>,
    pub seed: u64,
    pub init_ops: OpMetrics,
}

impl<'a> ChordRelationStream<'a> {
    pub fn new(
        curve: &'a OrdinaryCurve,
        gen: (u64, u64),
        target_q: (u64, u64),
        fb: &'a [(u64, u64)],
        x_lookup: &'a [u16],
        cfg: StreamConfig,
    ) -> Self {
        let StreamConfig {
            arity_m,
            band_w,
            seed,
            init_ops,
        } = cfg;
        assert!(arity_m == 2 || arity_m == 3);
        let mut rng = SplitMix64::new(seed ^ 0xC016_2C0E_BA4D_2026);
        let mut fp_ops = init_ops;
        let walk_table = build_walk_table(curve, gen, target_q, &mut rng, &mut fp_ops);
        let first = walk_table[0].clone();
        let mut stream = Self {
            curve,
            fb,
            x_lookup,
            arity_m,
            band_w,
            rng,
            walk_table,
            u_cur: first.du,
            v_cur: first.dv,
            pt_cur: first.pt,
            trials: 0,
            fp_ops,
        };
        stream.advance_walk();
        stream
    }

    fn advance_walk(&mut self) {
        let r = self.curve.n;
        loop {
            let idx = (self.rng.next_u64() & 15) as usize;
            let step = &self.walk_table[idx];
            let nu = (self.u_cur + step.du) % r;
            let nv = (self.v_cur + step.dv) % r;
            if let Some(npt) = self.curve.ec_add(Some(self.pt_cur), Some(step.pt), &mut self.fp_ops)
            {
                if nu != 0 && nv != 0 {
                    self.u_cur = nu;
                    self.v_cur = nv;
                    self.pt_cur = npt;
                    break;
                }
            }
        }
    }

    /// Runs cold chord trials until the next accepted exact weight-`m` relation row arrives.
    pub fn next_relation(&mut self) -> RelRow {
        if self.arity_m == 2 {
            self.next_relation_m2()
        } else {
            self.next_relation_m3()
        }
    }

    fn next_relation_m2(&mut self) -> RelRow {
        let fp = &self.curve.fp;
        let r = self.curve.n;
        let fr = Fp::new(r);
        let b_len = self.fb.len() as u64;
        let mut cands = [(0u16, 1i128); 4];
        let mut dxs = [0u64; 4];
        let mut inv_dxs = [0u64; 4];

        loop {
            let (xr, yr) = self.pt_cur;
            for k in 0..4 {
                let i1 = self.rng.next_range(b_len) as u16;
                let s1 = if (self.rng.next_u64() & 1) == 0 { 1 } else { -1 };
                cands[k] = (i1, s1);
                dxs[k] = fp.sub(self.fb[i1 as usize].0, xr, &mut self.fp_ops);
            }
            fp.batch_inv(&dxs, &mut inv_dxs, &mut self.fp_ops);

            for k in 0..4 {
                self.trials += 1;
                if inv_dxs[k] == 0 {
                    continue;
                }
                let (i1, s1) = cands[k];
                let (x1, y1) = self.fb[i1 as usize];
                let y1s = if s1 == 1 {
                    y1
                } else {
                    fp.neg(y1, &mut self.fp_ops)
                };
                let num = fp.sub(y1s, yr, &mut self.fp_ops);
                let lam = fp.mul(num, inv_dxs[k], &mut self.fp_ops);
                let x2 = fp.sub(
                    fp.sub(fp.sqr(lam, &mut self.fp_ops), xr, &mut self.fp_ops),
                    x1,
                    &mut self.fp_ops,
                );
                let idx2 = self.x_lookup[x2 as usize];
                if idx2 == u16::MAX || idx2 == i1 {
                    continue;
                }
                if let Some(w) = self.band_w {
                    let span = (i1 as usize).abs_diff(idx2 as usize);
                    if span == 0 || span >= w {
                        continue;
                    }
                }
                let dx_r2 = fp.sub(xr, x2, &mut self.fp_ops);
                let y2_sum = fp.sub(
                    fp.mul(lam, dx_r2, &mut self.fp_ops),
                    yr,
                    &mut self.fp_ops,
                );
                let s2: i128 = if y2_sum == self.fb[idx2 as usize].1 {
                    1
                } else {
                    -1
                };
                let row = RelRow::new(
                    vec![(i1, fr.norm(s1)), (idx2, fr.norm(-s2))],
                    self.u_cur,
                    self.v_cur,
                    r,
                );
                debug_assert_eq!(row.fb.len(), 2);
                self.advance_walk();
                return row;
            }
            self.advance_walk();
        }
    }

    fn next_relation_m3(&mut self) -> RelRow {
        let fp = &self.curve.fp;
        let r = self.curve.n;
        let fr = Fp::new(r);
        let b_len = self.fb.len() as u64;
        let mut cands = [(0u16, 1i128); 4];
        let mut dxs = [0u64; 4];
        let mut inv_dxs = [0u64; 4];

        loop {
            let i1 = self.rng.next_range(b_len) as u16;
            let s1: i128 = if (self.rng.next_u64() & 1) == 0 { 1 } else { -1 };
            let (x1, y1) = self.fb[i1 as usize];
            let p1_signed = (
                x1,
                if s1 == 1 {
                    y1
                } else {
                    fp.neg(y1, &mut self.fp_ops)
                },
            );
            let Some((xrp, yrp)) =
                self.curve
                    .ec_add(Some(self.pt_cur), Some(p1_signed), &mut self.fp_ops)
            else {
                self.advance_walk();
                continue;
            };

            // Amortize R' = R + s1 P_{i1} across 2 batches of 4 distinct second vertices i2 != i1
            for _batch in 0..2 {
                for k in 0..4 {
                    let mut i2 = self.rng.next_range(b_len) as u16;
                    while i2 == i1 {
                        i2 = self.rng.next_range(b_len) as u16;
                    }
                    let s2 = if (self.rng.next_u64() & 1) == 0 { 1 } else { -1 };
                    cands[k] = (i2, s2);
                    dxs[k] = fp.sub(self.fb[i2 as usize].0, xrp, &mut self.fp_ops);
                }
                fp.batch_inv(&dxs, &mut inv_dxs, &mut self.fp_ops);

                for k in 0..4 {
                    self.trials += 1;
                    if inv_dxs[k] == 0 {
                        continue;
                    }
                    let (i2, s2) = cands[k];
                    let (x2, y2) = self.fb[i2 as usize];
                    let y2s = if s2 == 1 {
                        y2
                    } else {
                        fp.neg(y2, &mut self.fp_ops)
                    };
                    let num = fp.sub(y2s, yrp, &mut self.fp_ops);
                    let lam = fp.mul(num, inv_dxs[k], &mut self.fp_ops);
                    let x3 = fp.sub(
                        fp.sub(fp.sqr(lam, &mut self.fp_ops), xrp, &mut self.fp_ops),
                        x2,
                        &mut self.fp_ops,
                    );
                    let idx3 = self.x_lookup[x3 as usize];
                    if idx3 == u16::MAX || idx3 == i1 || idx3 == i2 {
                        continue;
                    }
                    let dx_r3 = fp.sub(xrp, x3, &mut self.fp_ops);
                    let y3_sum = fp.sub(
                        fp.mul(lam, dx_r3, &mut self.fp_ops),
                        yrp,
                        &mut self.fp_ops,
                    );
                    let s3: i128 = if y3_sum == self.fb[idx3 as usize].1 {
                        1
                    } else {
                        -1
                    };
                    let row = RelRow::new(
                        vec![
                            (i1, fr.norm(s1)),
                            (i2, fr.norm(s2)),
                            (idx3, fr.norm(-s3)),
                        ],
                        self.u_cur,
                        self.v_cur,
                        r,
                    );
                    debug_assert_eq!(row.fb.len(), 3);
                    self.advance_walk();
                    return row;
                }
            }
            self.advance_walk();
        }
    }
}

/// Complete single-stream result for Part A comparing `streaming_2core_colg_pivot`
/// against `full_saturation_coupon_collector` on the exact same seeded stream.
#[derive(Clone, Debug)]
pub struct PartAStreamResult {
    pub p: u64,
    pub r: u64,
    pub fb_size: usize,
    pub arity_m: usize,
    pub seed: u64,
    pub x_secret: u64,
    pub trials_2core: u64,
    pub rels_2core: usize,
    pub rows_2core: usize,
    pub cols_2core: usize,
    pub seen_cols_at_2core: usize,
    pub fp_ops_2core: OpMetrics,
    pub fr_ops_markowitz_2core: OpMetrics,
    pub fr_ops_wiedemann_2core: OpMetrics,
    pub trials_full: u64,
    pub rels_full: usize,
    pub fp_ops_full: OpMetrics,
    pub fr_ops_full_rref: OpMetrics,
    pub verified_2core_markowitz: bool,
    pub verified_2core_wiedemann: bool,
    pub verified_full_saturation: bool,
}

#[derive(Clone, Debug)]
struct Snap2Core {
    trials: u64,
    rels: usize,
    rows_2core: usize,
    cols_2core: usize,
    seen_cols: usize,
    fp_ops: OpMetrics,
    fr_mk: OpMetrics,
    fr_wd: OpMetrics,
    x_mk: u64,
    x_wd: u64,
}

pub fn run_part_a_paired_stream(
    curve: &OrdinaryCurve,
    fb_size: usize,
    arity_m: usize,
    seed: u64,
) -> PartAStreamResult {
    let r = curve.n;
    // Generate blind challenge [x_secret]G = Q outside solver op counters
    let mut chal_rng = SplitMix64::new(seed ^ 0xB11D_ECE5_5EC2_2026);
    let x_secret = 2 + chal_rng.next_range(r - 3);
    let mut dummy_ops = OpMetrics::default();
    let target_q = curve
        .ec_mul(x_secret, Some(curve.gen), &mut dummy_ops)
        .expect("x_secret in 2..r-1 gives non-identity Q");

    // Cold factor-base setup (charged once to both rules)
    let mut setup_ops = OpMetrics::default();
    let (fb, x_lookup) = curve.build_canonical_factor_base(fb_size, &mut setup_ops);

    let mut stream = ChordRelationStream::new(
        curve,
        curve.gen,
        target_q,
        &fb,
        &x_lookup,
        StreamConfig {
            arity_m,
            band_w: None,
            seed,
            init_ops: setup_ops,
        },
    );

    let mut uf = StreamingUnionFindGQ::new(fb_size);
    let mut echelon = IncrementalEchelonModR::new(fb_size, r);
    let mut all_rows: Vec<RelRow> = Vec::with_capacity(fb_size * 4);

    let mut snap_2core: Option<Snap2Core> = None;

    let x_rec_full = loop {
        let row = stream.next_relation();
        uf.push_row(&row);
        all_rows.push(row);
        let cur_row_ref = all_rows.last().unwrap();
        let _piv = echelon.push_row(cur_row_ref);

        if snap_2core.is_none() && echelon.pivots[echelon.col_g].is_some() {
            assert!(
                uf.gq_cyclic_ready,
                "Union-find G-Q component must be active when col_G acquires pivot"
            );
            let sub = extract_2core(&all_rows, fb_size);
            assert!(
                sub.has_gq_connected_component && !sub.rows.is_empty(),
                "Extracted 2-core must be non-empty and G-Q connected"
            );
            let (x_mk_opt, fr_mk) = solve_markowitz_2core_rref(&sub, r);
            let x_mk = x_mk_opt.expect("Markowitz 2-core RREF must extract col_G scalar");
            let (x_wd_opt, fr_wd) = solve_sparse_wiedemann_2core(&sub, r, seed);
            let x_wd = x_wd_opt.expect("Sparse Wiedemann on 2-core must extract col_G scalar");
            snap_2core = Some(Snap2Core {
                trials: stream.trials,
                rels: all_rows.len(),
                rows_2core: sub.rows.len(),
                cols_2core: sub.active_cols.len(),
                seen_cols: uf.seen_cols,
                fp_ops: stream.fp_ops,
                fr_mk,
                fr_wd,
                x_mk,
                x_wd,
            });
        }

        if uf.seen_cols == fb_size && echelon.rank == fb_size + 1 {
            let (x_full, _z_vec) = echelon
                .extract_full_saturation_scalar()
                .expect("rank == |B| + 1 must yield full saturation scalar");
            break x_full;
        }
    };

    let snap = snap_2core.expect("col_G pivot must trigger at or before full rank == |B| + 1");

    let mut ver_ops = OpMetrics::default();
    let ok_mk = curve.ec_mul(snap.x_mk, Some(curve.gen), &mut ver_ops) == Some(target_q)
        && snap.x_mk == x_secret;
    let ok_wd = curve.ec_mul(snap.x_wd, Some(curve.gen), &mut ver_ops) == Some(target_q)
        && snap.x_wd == x_secret;
    let ok_fl = curve.ec_mul(x_rec_full, Some(curve.gen), &mut ver_ops) == Some(target_q)
        && x_rec_full == x_secret;
    assert!(ok_mk && ok_wd && ok_fl, "Blind scalar recovery verification failed!");

    PartAStreamResult {
        p: curve.fp.p,
        r,
        fb_size,
        arity_m,
        seed,
        x_secret,
        trials_2core: snap.trials,
        rels_2core: snap.rels,
        rows_2core: snap.rows_2core,
        cols_2core: snap.cols_2core,
        seen_cols_at_2core: snap.seen_cols,
        fp_ops_2core: snap.fp_ops,
        fr_ops_markowitz_2core: snap.fr_mk,
        fr_ops_wiedemann_2core: snap.fr_wd,
        trials_full: stream.trials,
        rels_full: all_rows.len(),
        fp_ops_full: stream.fp_ops,
        fr_ops_full_rref: echelon.ops,
        verified_2core_markowitz: ok_mk,
        verified_2core_wiedemann: ok_wd,
        verified_full_saturation: ok_fl,
    }
}

/// Unified cold ECDLP solver outcome for Part B arms & controls.
#[derive(Clone, Debug)]
pub struct ColdSolveReceipt {
    pub arm: String,
    pub p: u64,
    pub r: u64,
    pub fb_size: usize,
    pub band_w: usize,
    pub seed: u64,
    pub recovered_scalar: u64,
    pub verified: bool,
    pub trials: u64,
    pub accepted_rows: usize,
    pub max_observed_bandwidth: usize,
    pub setup_fp_ops: OpMetrics,
    pub search_fp_ops: OpMetrics,
    pub la_fr_ops: OpMetrics,
}

impl ColdSolveReceipt {
    #[inline]
    pub fn total_fpm(&self) -> u64 {
        self.setup_fp_ops.fpm() + self.search_fp_ops.fpm() + self.la_fr_ops.fpm()
    }

    #[inline]
    pub fn total_field_ops(&self) -> u64 {
        self.setup_fp_ops.total_ops()
            + self.search_fp_ops.total_ops()
            + self.la_fr_ops.total_ops()
    }
}

/// Part B Arm (1): `windowed_banded_filter` (`w in {8, 16, 32}`).
/// Accepts only cold `m = 2` chord relations with `1 <= |i_1 - i_2| < w`, solved incrementally
/// via `O(|B| w^2)` width-preserving banded Gaussian elimination stopping at `col_G` pivot.
pub fn solve_windowed_banded_filter(
    curve: &OrdinaryCurve,
    gen: (u64, u64),
    target_q: (u64, u64),
    fb_size: usize,
    band_w: usize,
    seed: u64,
) -> ColdSolveReceipt {
    let mut setup_ops = OpMetrics::default();
    let (fb, x_lookup) = curve.build_canonical_factor_base(fb_size, &mut setup_ops);

    let mut stream = ChordRelationStream::new(
        curve,
        gen,
        target_q,
        &fb,
        &x_lookup,
        StreamConfig {
            arity_m: 2,
            band_w: Some(band_w),
            seed,
            init_ops: OpMetrics::default(),
        },
    );
    let mut banded = BandedEchelonModR::new(fb_size, band_w, curve.n);
    let mut accepted = 0usize;

    let x_rec = loop {
        let row = stream.next_relation();
        accepted += 1;
        if let Some(x) = banded.push_banded_row(&row) {
            break x;
        }
    };
    assert!(
        banded.max_observed_bandwidth <= band_w,
        "Banded GE exceeded declared bandwidth w={band_w}: {}",
        banded.max_observed_bandwidth
    );

    let mut v_ops = OpMetrics::default();
    let verified = curve.ec_mul(x_rec, Some(gen), &mut v_ops) == Some(target_q);

    ColdSolveReceipt {
        arm: format!("windowed_banded_w{band_w}"),
        p: curve.fp.p,
        r: curve.n,
        fb_size,
        band_w,
        seed,
        recovered_scalar: x_rec,
        verified,
        trials: stream.trials,
        accepted_rows: accepted,
        max_observed_bandwidth: banded.max_observed_bandwidth,
        setup_fp_ops: setup_ops,
        search_fp_ops: stream.fp_ops,
        la_fr_ops: banded.ops,
    }
}

/// Part B Arm (2): `known_rhs_handle_menu` (`G33-010`).
/// Precommits a deterministic seed-recurrence factor base:
/// `P_0 = [1]G`, `P_1 = [2]G`, `P_{j+2} = P_j + P_{j+1}` (with deterministic width-`<= 4` fallback
/// `P_{j+1} + P_{j+1}` if `x` already appeared in `X(B)`), yielding `|B|` already-triangular banded
/// rows at `O(|B|)` setup cost and `O(|B|)` `F_r` solve cost, then measures the cold target-handle
/// closure wall of hitting `B` from `Q + [a]G` via `m = 2` chords (`Theta(#E / |B|)` trials).
pub fn solve_known_rhs_handle_menu(
    curve: &OrdinaryCurve,
    gen: (u64, u64),
    target_q: (u64, u64),
    fb_size: usize,
    seed: u64,
) -> ColdSolveReceipt {
    assert!(fb_size >= 4);
    let p = curve.fp.p;
    let r = curve.n;
    let fr = Fp::new(r);
    let mut setup_ops = OpMetrics::default();
    let mut la_ops = OpMetrics::default();

    let mut fb: Vec<(u64, u64)> = Vec::with_capacity(fb_size);
    let mut fb_y_sign: Vec<i128> = Vec::with_capacity(fb_size); // +1 if y_rec == y_can, -1 if negated
    let mut x_lookup = vec![u16::MAX; p as usize];

    // Banded lower-triangular recurrence rows stored explicitly and solved by O(|B|) forward substitution
    // Row 0: z_0 - 1 * z_G == 0; Row 1: z_1 - 2 * z_G == 0;
    // Row j>=2: s_a z_a + s_b z_b - s_j z_j == 0 (width <= 3)
    let mut rec_rows: Vec<RelRow> = Vec::with_capacity(fb_size);

    let push_rec_pt = |pt: (u64, u64),
                       fb: &mut Vec<(u64, u64)>,
                       fb_y_sign: &mut Vec<i128>,
                       x_lookup: &mut [u16],
                       ops: &mut OpMetrics|
     -> u16 {
        let (x, mut y) = pt;
        let sgn = if y <= (p - 1) / 2 {
            1
        } else {
            y = curve.fp.neg(y, ops);
            -1
        };
        let idx = fb.len() as u16;
        fb.push((x, y));
        fb_y_sign.push(sgn);
        x_lookup[x as usize] = idx;
        idx
    };

    // P_0 = G
    let _i0 = push_rec_pt(gen, &mut fb, &mut fb_y_sign, &mut x_lookup, &mut setup_ops);
    rec_rows.push(RelRow::new(
        vec![(0, fr.norm(fb_y_sign[0]))],
        fr.norm(-1),
        0,
        r,
    ));

    // P_1 = [2]G
    let p1 = curve
        .ec_add(Some(gen), Some(gen), &mut setup_ops)
        .expect("[2]G != O");
    assert_eq!(x_lookup[p1.0 as usize], u16::MAX);
    let _i1 = push_rec_pt(p1, &mut fb, &mut fb_y_sign, &mut x_lookup, &mut setup_ops);
    rec_rows.push(RelRow::new(
        vec![(1, fr.norm(fb_y_sign[1]))],
        fr.norm(-2),
        0,
        r,
    ));

    // P_j for j = 2..fb_size via width-3 banded group recurrence
    let mut raw_pts = vec![gen, p1];
    for j in 2..fb_size {
        // Primary width-3 step: P_j = P_{j-2} + P_{j-1}
        let mut chosen: Option<((u64, u64), usize, usize)> = None;
        let candidates = [(j - 2, j - 1), (j - 1, j - 1), (j.saturating_sub(3), j - 1)];
        for &(a, b) in &candidates {
            if let Some(pt) = curve.ec_add(Some(raw_pts[a]), Some(raw_pts[b]), &mut setup_ops) {
                if pt.1 != 0 && x_lookup[pt.0 as usize] == u16::MAX {
                    chosen = Some((pt, a, b));
                    break;
                }
            }
        }
        // Fallback deterministic shift + G if all 3 local sums collided in x
        let (pt, a_idx, b_idx, extra_g) = if let Some((pt, a, b)) = chosen {
            (pt, a, b, 0i128)
        } else {
            let mut cur = raw_pts[j - 1];
            let mut g_steps = 0i128;
            loop {
                g_steps += 1;
                if let Some(next_pt) = curve.ec_add(Some(cur), Some(gen), &mut setup_ops) {
                    cur = next_pt;
                    if cur.1 != 0 && x_lookup[cur.0 as usize] == u16::MAX {
                        break (cur, j - 1, j - 1, g_steps);
                    }
                }
            }
        };
        raw_pts.push(pt);
        let idx = push_rec_pt(pt, &mut fb, &mut fb_y_sign, &mut x_lookup, &mut setup_ops);
        assert_eq!(idx as usize, j);

        // Build exact homogeneous row: raw_pts[a] + raw_pts[b] - raw_pts[j] = O_E
        // Note raw_pts[k] = fb_y_sign[k] * P_k_canonical!
        let row = if extra_g == 0 {
            RelRow::new(
                vec![
                    (a_idx as u16, fr.norm(fb_y_sign[a_idx])),
                    (b_idx as u16, fr.norm(fb_y_sign[b_idx])),
                    (j as u16, fr.norm(-fb_y_sign[j])),
                ],
                0,
                0,
                r,
            )
        } else {
            RelRow::new(
                vec![
                    ((j - 1) as u16, fr.norm(fb_y_sign[j - 1])),
                    (j as u16, fr.norm(-fb_y_sign[j])),
                ],
                fr.norm(extra_g),
                0,
                r,
            )
        };
        rec_rows.push(row);
    }

    // O(|B|) treewidth-2 forward substitution on the |B| triangular banded rows
    // resolving z_j = scalar_j * z_G (mod r) in 2..3 F_r operations per row!
    let mut z_in_terms_of_g = vec![0u64; fb_size];
    for (j, row) in rec_rows.iter().enumerate() {
        let mut sum_known = row.g_coeff; // coefficient of z_G
        let mut diag_coeff = 0u64;
        for &(c_u16, val) in &row.fb {
            let c = c_u16 as usize;
            if c < j {
                let prod = fr.mul(val, z_in_terms_of_g[c], &mut la_ops);
                sum_known = fr.add(sum_known, prod, &mut la_ops);
            } else if c == j {
                diag_coeff = val;
            }
        }
        let inv_diag = fr.inv(diag_coeff, &mut la_ops).expect("nonzero diagonal");
        let neg_sum = fr.neg(sum_known, &mut la_ops);
        z_in_terms_of_g[j] = fr.mul(neg_sum, inv_diag, &mut la_ops);
    }

    // Cold target-handle extraction: walk R_a = Q + [a]G and test batch-4 m=2 chords into B!
    let mut rng = SplitMix64::new(seed ^ 0x4A4D_1E00_6330_1000);
    let mut search_ops = OpMetrics::default();
    let mut a_cur = 1 + rng.next_range(r - 2);
    let a_pt = curve.ec_mul(a_cur, Some(gen), &mut search_ops).unwrap();
    let mut r_cur = if let Some(pt) = curve.ec_add(Some(target_q), Some(a_pt), &mut search_ops) {
        pt
    } else {
        a_cur = (a_cur + 1) % r;
        let a_pt2 = curve.ec_add(Some(a_pt), Some(gen), &mut search_ops).unwrap();
        curve
            .ec_add(Some(target_q), Some(a_pt2), &mut search_ops)
            .unwrap()
    };

    let b_len = fb_size as u64;
    let mut trials = 0u64;
    let mut cands = [(0u16, 1i128); 4];
    let mut dxs = [0u64; 4];
    let mut inv_dxs = [0u64; 4];

    let handle_row = loop {
        let (xr, yr) = r_cur;
        for k in 0..4 {
            let i1 = rng.next_range(b_len) as u16;
            let s1 = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
            cands[k] = (i1, s1);
            dxs[k] = curve.fp.sub(fb[i1 as usize].0, xr, &mut search_ops);
        }
        curve.fp.batch_inv(&dxs, &mut inv_dxs, &mut search_ops);

        let mut hit = None;
        for k in 0..4 {
            trials += 1;
            if inv_dxs[k] == 0 {
                continue;
            }
            let (i1, s1) = cands[k];
            let (x1, y1) = fb[i1 as usize];
            let y1s = if s1 == 1 {
                y1
            } else {
                curve.fp.neg(y1, &mut search_ops)
            };
            let num = curve.fp.sub(y1s, yr, &mut search_ops);
            let lam = curve.fp.mul(num, inv_dxs[k], &mut search_ops);
            let x2 = curve.fp.sub(
                curve.fp.sub(curve.fp.sqr(lam, &mut search_ops), xr, &mut search_ops),
                x1,
                &mut search_ops,
            );
            let idx2 = x_lookup[x2 as usize];
            if idx2 == u16::MAX {
                continue;
            }
            let dx_r2 = curve.fp.sub(xr, x2, &mut search_ops);
            let y2_sum = curve.fp.sub(
                curve.fp.mul(lam, dx_r2, &mut search_ops),
                yr,
                &mut search_ops,
            );
            let s2: i128 = if y2_sum == fb[idx2 as usize].1 { 1 } else { -1 };
            // Exact relation: (Q + [a_cur]G) + s1 P_{i1} - s2 P_{idx2} == O_E
            hit = Some(RelRow::new(
                vec![(i1, fr.norm(s1)), (idx2, fr.norm(-s2))],
                a_cur,
                1,
                r,
            ));
            break;
        }
        if let Some(h) = hit {
            break h;
        }
        // Step R_a <- R_a + G (if R_a == -G, R_a + 2G == G)
        if let Some(npt) = curve.ec_add(Some(r_cur), Some(gen), &mut search_ops) {
            a_cur = (a_cur + 1) % r;
            r_cur = npt;
        } else {
            a_cur = (a_cur + 2) % r;
            r_cur = gen;
        }
    };

    // Close the single target handle in O(1) F_r operations using z_in_terms_of_g:
    // sum_{(c, v)} v * z_c + a_cur * 1 + 1 * x_rec == 0 (mod r)
    let mut g_total = handle_row.g_coeff;
    for &(c_u16, val) in &handle_row.fb {
        let prod = fr.mul(val, z_in_terms_of_g[c_u16 as usize], &mut la_ops);
        g_total = fr.add(g_total, prod, &mut la_ops);
    }
    let inv_q = fr.inv(handle_row.q_coeff, &mut la_ops).unwrap();
    let neg_g = fr.neg(g_total, &mut la_ops);
    let x_rec = fr.mul(neg_g, inv_q, &mut la_ops);

    let mut v_ops = OpMetrics::default();
    let verified = curve.ec_mul(x_rec, Some(gen), &mut v_ops) == Some(target_q);

    ColdSolveReceipt {
        arm: "known_rhs_handle_menu".to_string(),
        p,
        r,
        fb_size,
        band_w: 3,
        seed,
        recovered_scalar: x_rec,
        verified,
        trials,
        accepted_rows: fb_size + 1,
        max_observed_bandwidth: 3,
        setup_fp_ops: setup_ops,
        search_fp_ops: search_ops,
        la_fr_ops: la_ops,
    }
}

/// Part B Arm (3): `unconstrained_2core_ic` (cold `m = 2` Pure-IC with `2`-core + `col_G`-pivot stopping).
pub fn solve_unconstrained_2core_ic(
    curve: &OrdinaryCurve,
    gen: (u64, u64),
    target_q: (u64, u64),
    fb_size: usize,
    seed: u64,
) -> ColdSolveReceipt {
    let r = curve.n;
    let mut setup_ops = OpMetrics::default();
    let (fb, x_lookup) = curve.build_canonical_factor_base(fb_size, &mut setup_ops);

    let mut stream = ChordRelationStream::new(
        curve,
        gen,
        target_q,
        &fb,
        &x_lookup,
        StreamConfig {
            arity_m: 2,
            band_w: None,
            seed,
            init_ops: OpMetrics::default(),
        },
    );
    let mut echelon = IncrementalEchelonModR::new(fb_size, r);
    let mut rows = Vec::new();

    loop {
        let row = stream.next_relation();
        echelon.push_row(&row);
        rows.push(row);
        if echelon.pivots[echelon.col_g].is_some() {
            break;
        }
    }
    let sub = extract_2core(&rows, fb_size);
    let (x_opt, fr_ops) = solve_markowitz_2core_rref(&sub, r);
    let x_rec = x_opt.expect("2-core Markowitz RREF must recover scalar");

    let mut v_ops = OpMetrics::default();
    let verified = curve.ec_mul(x_rec, Some(gen), &mut v_ops) == Some(target_q);

    ColdSolveReceipt {
        arm: "unconstrained_2core_ic".to_string(),
        p: curve.fp.p,
        r,
        fb_size,
        band_w: fb_size,
        seed,
        recovered_scalar: x_rec,
        verified,
        trials: stream.trials,
        accepted_rows: rows.len(),
        max_observed_bandwidth: fb_size,
        setup_fp_ops: setup_ops,
        search_fp_ops: stream.fp_ops,
        la_fr_ops: fr_ops,
    }
}

/// Part B Arm (4): Distinguished-point 16-partition `r`-adding walk Pollard rho on `(E, G, Q)`,
/// using canonical negation equivalence `y_can = min(y, p - y)` (`x`-keyed DP collision detection
/// matching both `P_1 == P_2` and `P_1 == -P_2` without mutating walk trajectories into short
/// negation cycles), matched 4-lane batch-4 Montgomery `Fp::batch_inv` arithmetic, and ensemble
/// DP interval scaled to `approx (1/8) sqrt(r)` total walk steps (`(1/32) sqrt(r)` per lane).
pub fn solve_pollard_rho(
    curve: &OrdinaryCurve,
    gen: (u64, u64),
    target_q: (u64, u64),
    seed: u64,
) -> ColdSolveReceipt {
    let p = curve.fp.p;
    let r = curve.n;
    let fr = Fp::new(r);
    let mut rng = SplitMix64::new(seed ^ 0x504F_4C4C_4152_4452);
    let mut setup_ops = OpMetrics::default();
    let mut search_ops = OpMetrics::default();
    let mut la_ops = OpMetrics::default();

    let steps = build_walk_table(curve, gen, target_q, &mut rng, &mut setup_ops);

    let approx_sqrt = (r as f64).sqrt() as u64;
    let target_dp_interval = (approx_sqrt / 32).max(2);
    let dp_bits = (63 - target_dp_interval.leading_zeros()).min(10);
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_dp_gap = 16 * (dp_mask + 1);

    // Initialize 4 concurrent DP lanes from distinct precomputed walk table entries
    let mut lane_pt = [(0u64, 0u64); 4];
    let mut lane_a = [0u64; 4];
    let mut lane_b = [0u64; 4];
    let mut steps_since_dp = [0u64; 4];
    for k in 0..4 {
        let st = &steps[(k * 4 + 1) & 15];
        lane_pt[k] = st.pt;
        lane_a[k] = st.du;
        lane_b[k] = st.dv;
    }

    // Map x -> (y, a, b) at distinguished points where [a]G + [b]Q = (x, y)
    let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::new();
    let mut trials = 0u64;
    let mut dxs = [0u64; 4];
    let mut inv_dxs = [0u64; 4];
    let mut s_indices = [0usize; 4];

    let x_rec = 'outer: loop {
        for k in 0..4 {
            if (lane_pt[k].0 & dp_mask) == 0 {
                steps_since_dp[k] = 0;
                if let Some(&(y_prev, a_prev, b_prev)) = dp_table.get(&lane_pt[k].0) {
                    let db = if lane_pt[k].1 == y_prev {
                        fr.sub(lane_b[k], b_prev, &mut la_ops)
                    } else {
                        fr.add(lane_b[k], b_prev, &mut la_ops)
                    };
                    if db != 0 {
                        let da = if lane_pt[k].1 == y_prev {
                            fr.sub(a_prev, lane_a[k], &mut la_ops)
                        } else {
                            let sum_a = fr.add(lane_a[k], a_prev, &mut la_ops);
                            fr.neg(sum_a, &mut la_ops)
                        };
                        let inv_db = fr.inv(db, &mut la_ops).unwrap();
                        break 'outer fr.mul(da, inv_db, &mut la_ops);
                    } else {
                        let jump = &steps[(rng.next_u64() & 15) as usize];
                        let na = fr.add(lane_a[k], jump.du, &mut la_ops);
                        let nb = fr.add(lane_b[k], jump.dv, &mut la_ops);
                        if let Some(npt) =
                            curve.ec_add(Some(lane_pt[k]), Some(jump.pt), &mut search_ops)
                        {
                            lane_pt[k] = npt;
                            lane_a[k] = na;
                            lane_b[k] = nb;
                        } else if nb != 0 {
                            let inv_b = fr.inv(nb, &mut la_ops).unwrap();
                            let neg_a = fr.neg(na, &mut la_ops);
                            break 'outer fr.mul(neg_a, inv_b, &mut la_ops);
                        }
                    }
                } else {
                    dp_table.insert(lane_pt[k].0, (lane_pt[k].1, lane_a[k], lane_b[k]));
                }
            } else if steps_since_dp[k] > max_dp_gap {
                steps_since_dp[k] = 0;
                trials += 1;
                let jump = &steps[(rng.next_u64() & 15) as usize];
                let na = fr.add(lane_a[k], jump.du, &mut la_ops);
                let nb = fr.add(lane_b[k], jump.dv, &mut la_ops);
                if let Some(npt) = curve.ec_add(Some(lane_pt[k]), Some(jump.pt), &mut search_ops) {
                    lane_pt[k] = npt;
                    lane_a[k] = na;
                    lane_b[k] = nb;
                } else if nb != 0 {
                    let inv_b = fr.inv(nb, &mut la_ops).unwrap();
                    let neg_a = fr.neg(na, &mut la_ops);
                    break 'outer fr.mul(neg_a, inv_b, &mut la_ops);
                }
            }
        }

        for k in 0..4 {
            let s_idx = (lane_pt[k].0.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 60) as usize;
            s_indices[k] = s_idx;
            let st = &steps[s_idx];
            if lane_pt[k].0 == st.pt.0 {
                dxs[k] = 0;
            } else {
                dxs[k] = curve.fp.sub(st.pt.0, lane_pt[k].0, &mut search_ops);
            }
        }
        curve.fp.batch_inv(&dxs, &mut inv_dxs, &mut search_ops);

        for k in 0..4 {
            trials += 1;
            steps_since_dp[k] += 1;
            let st = &steps[s_indices[k]];
            let na = fr.add(lane_a[k], st.du, &mut la_ops);
            let nb = fr.add(lane_b[k], st.dv, &mut la_ops);

            let next_opt = if inv_dxs[k] != 0 {
                let (x1, y1) = lane_pt[k];
                let (x2, y2) = st.pt;
                let num = curve.fp.sub(y2, y1, &mut search_ops);
                let lam = curve.fp.mul(num, inv_dxs[k], &mut search_ops);
                let x3 = curve.fp.sub(
                    curve.fp.sub(curve.fp.sqr(lam, &mut search_ops), x1, &mut search_ops),
                    x2,
                    &mut search_ops,
                );
                let y3 = curve.fp.sub(
                    curve
                        .fp
                        .mul(lam, curve.fp.sub(x1, x3, &mut search_ops), &mut search_ops),
                    y1,
                    &mut search_ops,
                );
                Some((x3, y3))
            } else {
                curve.ec_add(Some(lane_pt[k]), Some(st.pt), &mut search_ops)
            };

            let Some(npt) = next_opt else {
                if nb != 0 {
                    let inv_b = fr.inv(nb, &mut la_ops).unwrap();
                    let neg_a = fr.neg(na, &mut la_ops);
                    break 'outer fr.mul(neg_a, inv_b, &mut la_ops);
                }
                continue;
            };

            lane_pt[k] = npt;
            lane_a[k] = na;
            lane_b[k] = nb;
        }
    };

    let mut v_ops = OpMetrics::default();
    let verified = curve.ec_mul(x_rec, Some(gen), &mut v_ops) == Some(target_q);

    ColdSolveReceipt {
        arm: "pollard_rho".to_string(),
        p,
        r,
        fb_size: 0,
        band_w: 0,
        seed,
        recovered_scalar: x_rec,
        verified,
        trials,
        accepted_rows: dp_table.len(),
        max_observed_bandwidth: 0,
        setup_fp_ops: setup_ops,
        search_fp_ops: search_ops,
        la_fr_ops: la_ops,
    }
}

/// Positive Control (`planted_banded_oracle`):
/// Verifies that when an oracle supplies `|B|` genuine curve-valid width-`w` banded rows
/// (`P_j + P_{j+d} == [c_j]G + [d_j]Q` with `1 <= d < w`) at unit trial cost (`1` trial/row),
/// `BandedEchelonModR` solves `[x_secret]G = Q` with `100%` exactness in `O(|B| w^2)` `F_r` ops
/// and `max_observed_bandwidth <= w`.
pub fn run_planted_banded_oracle_control(
    curve: &OrdinaryCurve,
    fb_size: usize,
    band_w: usize,
    seed: u64,
) -> ColdSolveReceipt {
    assert!(band_w >= 2 && fb_size > band_w);
    let r = curve.n;
    let fr = Fp::new(r);
    let mut rng = SplitMix64::new(seed ^ 0x02AC_1EB4_4DED_2026);
    let x_secret = 2 + rng.next_range(r - 3);
    let mut dummy = OpMetrics::default();
    let target_q = curve.ec_mul(x_secret, Some(curve.gen), &mut dummy).unwrap();

    // Oracle synthesizes |B| genuine curve points P_j = [z_j]G (with withheld logs z_j)
    // and valid width-w banded homogeneous relation rows verified directly on E(F_p)!
    let mut z_fb = Vec::with_capacity(fb_size);
    let mut fb_pts = Vec::with_capacity(fb_size);
    for _ in 0..fb_size {
        let zj = 1 + rng.next_range(r - 1);
        z_fb.push(zj);
        fb_pts.push(curve.ec_mul(zj, Some(curve.gen), &mut dummy).unwrap());
    }

    let mut banded = BandedEchelonModR::new(fb_size, band_w, r);
    let mut trials = 0u64;
    let mut accepted = 0usize;
    let mut x_rec_opt = None;

    // Supply width-w banded cycle rows until BandedEchelonModR extracts col_G pivot
    for step in 0..(fb_size + 4) {
        trials += 1;
        let i1 = step % fb_size;
        let i2 = if i1 + 1 < fb_size {
            let max_d = (band_w - 1).min(fb_size - 1 - i1);
            i1 + 1 + (rng.next_range(max_d as u64) as usize)
        } else {
            // Close local band inside [fb_size - band_w, fb_size - 1]
            fb_size - band_w
        };
        let d_q = 1 + rng.next_range(r - 1);
        // True scalar of P_{i1} + P_{i2} - [d_q]Q in terms of G:
        // z_{i1} + z_{i2} - c_g - d_q * x_secret == 0 (mod r)
        let sum_z = fr.add(z_fb[i1], z_fb[i2], &mut dummy);
        let dq_x = fr.mul(d_q, x_secret, &mut dummy);
        let c_g = fr.sub(sum_z, dq_x, &mut dummy);

        // Certify on the elliptic curve that P_{i1} + P_{i2} == [c_g]G + [d_q]Q!
        let lhs = curve
            .ec_add(Some(fb_pts[i1]), Some(fb_pts[i2]), &mut dummy)
            .or(None);
        let rhs_g = curve.ec_mul(c_g, Some(curve.gen), &mut dummy);
        let rhs_q = curve.ec_mul(d_q, Some(target_q), &mut dummy);
        let rhs = curve.ec_add(rhs_g, rhs_q, &mut dummy);
        assert_eq!(lhs, rhs, "Oracle banded relation must hold literally on E(F_p)");

        let row = RelRow::new(
            vec![(i1 as u16, 1), (i2 as u16, 1)],
            fr.neg(c_g, &mut dummy),
            fr.neg(d_q, &mut dummy),
            r,
        );
        accepted += 1;
        if let Some(x_rec) = banded.push_banded_row(&row) {
            x_rec_opt = Some(x_rec);
            break;
        }
    }

    let x_rec = x_rec_opt.expect("Planted banded oracle must solve within |B| + 4 rows");
    assert!(banded.max_observed_bandwidth <= band_w);
    let verified =
        curve.ec_mul(x_rec, Some(curve.gen), &mut dummy) == Some(target_q) && x_rec == x_secret;
    assert!(verified);

    ColdSolveReceipt {
        arm: format!("planted_banded_oracle_w{band_w}"),
        p: curve.fp.p,
        r,
        fb_size,
        band_w,
        seed,
        recovered_scalar: x_rec,
        verified,
        trials,
        accepted_rows: accepted,
        max_observed_bandwidth: banded.max_observed_bandwidth,
        setup_fp_ops: OpMetrics::default(),
        search_fp_ops: OpMetrics::default(),
        la_fr_ops: banded.ops,
    }
}

/// Blind coordinate-only ECDLP solver interface `eval_point(e, g, q)` recovering `x in 0..r`
/// such that `[x]g == q` on `e`.
pub fn eval_point(e: &OrdinaryCurve, g: (u64, u64), q: (u64, u64)) -> u64 {
    assert!(e.is_on_curve(Some(g)) && e.is_on_curve(Some(q)));
    if g == q {
        return 1;
    }
    let fb_size = ((e.fp.p as usize) / 16).clamp(8, 256);
    let receipt = solve_unconstrained_2core_ic(e, g, q, fb_size, 0xE7A1_2026_1221);
    assert!(receipt.verified, "eval_point verification failed");
    receipt.recovered_scalar
}
