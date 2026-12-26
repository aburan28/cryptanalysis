#![forbid(unsafe_code)]

//! Panel 3: ECDLP-IDEA-010 — Torsor Deck-Orbit Canonicalization & Certified Pushforward Descent
//! across degree `d in {2, 3, 4, 5, 7}` and `12b..20b` cold prime-field ECDLP (`1,240` cold solves):
//!   * Regime I: Split `F_p`-rational Velu cyclic-isogeny torsor covers `\pi_d : E' -> E = E'/\Gamma`
//!     with `\Gamma(F_p) = ker(\pi_d) ~= Z/dZ` and `#E'(F_p) = d * N` (`N` prime).
//!   * Regime II: Non-split prime-order multiplication torsor covers `[d]_E : E -> E` with
//!     `\Gamma(F_p) = E[d](F_p) = {O}` (`#E(F_p) = N` prime, `gcd(d, N) = 1`).
//!   * Five cold end-to-end arms: `canonical_deck_orbit_ic`, `exhaustive_branch_ic`,
//!     `oracle_branch_posctrl`, `cover_ablated_base_ic`, and `W = 16` `cyclefree_pollard_rho`.

use std::collections::HashMap;
use std::time::Instant;

use crate::ec_fp::{
    fp_add, fp_batch_inv, fp_inv, fp_mul, fp_mul_raw, fp_neg, fp_sqr, fp_sqr_raw, fp_sqrt_counted,
    fp_sub, fr_inv, fr_mul, generate_ordinary_prime_curves, is_prime_u64, mod_inv_raw, CurveFp,
    OpCounter, Pt, SmallPoly, SplitMix64,
};

#[derive(Clone, Copy, Debug)]
struct VeluTerm {
    xq: u64,
    vq: u64,
    uq: u64,
    is_2tors: bool,
}

/// Explicit degree-`d` Velu cyclic-isogeny torsor cover `\pi_d : E' -> E = E' / \Gamma` over `F_p`.
#[derive(Clone, Debug)]
pub struct VeluTorsorCover {
    pub bits: usize,
    pub d: usize,
    pub p: u64,
    pub n_order: u64,
    pub upstairs: CurveFp,
    pub downstairs: CurveFp,
    pub gamma: Vec<Pt>,
    pub p_up: Pt,
    pub p_down: Pt,
    terms: Vec<VeluTerm>,
    den_poly: SmallPoly,
    num_sum_poly: SmallPoly,
}

impl VeluTorsorCover {
    /// Evaluate `\pi_d(Y)` on `Y in E'(F_p)`.
    pub fn eval_isogeny(&self, pt: Pt, ops: &mut OpCounter) -> Pt {
        let Pt::Aff(x, y) = pt else {
            return Pt::Inf;
        };
        if self.gamma.contains(&pt) {
            return Pt::Inf;
        }
        let p = self.p;
        let mut x_out = x;
        let mut dx_factor = 1u64;
        for t in &self.terms {
            let diff = fp_sub(x, t.xq, p);
            if diff == 0 {
                return Pt::Inf;
            }
            let inv1 = fp_inv(diff, p, ops);
            let inv2 = fp_sqr(inv1, p, ops);
            let vx1 = fp_mul(t.vq, inv1, p, ops);
            x_out = fp_add(x_out, vx1, p);
            let vx2 = fp_mul(t.vq, inv2, p, ops);
            dx_factor = fp_sub(dx_factor, vx2, p);
            if !t.is_2tors {
                let ux2 = fp_mul(t.uq, inv2, p, ops);
                x_out = fp_add(x_out, ux2, p);
                let inv3 = fp_mul(inv2, inv1, p, ops);
                let two_uq = fp_add(t.uq, t.uq, p);
                let ux3 = fp_mul(two_uq, inv3, p, ops);
                dx_factor = fp_sub(dx_factor, ux3, p);
            }
        }
        let y_out = fp_mul(y, dx_factor, p, ops);
        Pt::Aff(x_out, y_out)
    }

    pub fn eval_isogeny_raw(&self, pt: Pt) -> Pt {
        let mut dummy = OpCounter::default();
        self.eval_isogeny(pt, &mut dummy)
    }

    /// Solve the rational fiber `\pi_d^{-1}(R)(F_p)` (`d` points sorted lexicographically by `(x, y)`),
    /// charging all polynomial formation, Cantor-Zassenhaus root extraction, `y`-lift, and deck shifts.
    pub fn solve_fiber_sorted(
        &self,
        r_down: Pt,
        rng: &mut SplitMix64,
        ops: &mut OpCounter,
    ) -> Vec<Pt> {
        let Pt::Aff(xr, yr) = r_down else {
            let mut g = self.gamma.clone();
            g.sort_unstable();
            return g;
        };
        let p = self.p;
        // Phi(x; xr) = (x - xr) * D_Gamma(x) + N_sum(x) (monic degree d)
        let mut phi = SmallPoly::zero();
        phi.len = self.d + 1;
        for i in 0..self.den_poly.len {
            let di = self.den_poly.c[i];
            phi.c[i + 1] = fp_add(phi.c[i + 1], di, p);
            let xr_di = fp_mul(xr, di, p, ops);
            phi.c[i] = fp_sub(phi.c[i], xr_di, p);
        }
        for i in 0..self.num_sum_poly.len {
            phi.c[i] = fp_add(phi.c[i], self.num_sum_poly.c[i], p);
        }
        phi.trim();

        let x0 = phi
            .find_one_fp_root(p, rng, ops)
            .expect("R in <P> = pi_d(E'(F_p)) must have an F_p-rational preimage");

        // Recover signed y0 via Y_R = y0 * (dX/dx)(x0), falling back to sqrt if ramified (dX/dx == 0).
        let mut dx_factor = 1u64;
        for t in &self.terms {
            let diff = fp_sub(x0, t.xq, p);
            let inv1 = fp_inv(diff, p, ops);
            let inv2 = fp_sqr(inv1, p, ops);
            let vx2 = fp_mul(t.vq, inv2, p, ops);
            dx_factor = fp_sub(dx_factor, vx2, p);
            if !t.is_2tors {
                let inv3 = fp_mul(inv2, inv1, p, ops);
                let two_uq = fp_add(t.uq, t.uq, p);
                let ux3 = fp_mul(two_uq, inv3, p, ops);
                dx_factor = fp_sub(dx_factor, ux3, p);
            }
        }
        let y0 = if dx_factor != 0 {
            let inv_dx = fp_inv(dx_factor, p, ops);
            fp_mul(yr, inv_dx, p, ops)
        } else {
            let rhs = self.upstairs.rhs_raw(x0);
            let ya = fp_sqrt_counted(rhs, p, ops).expect("fiber root must lie on E'");
            let cand_pos = Pt::Aff(x0, ya);
            if self.eval_isogeny(cand_pos, ops) == r_down {
                ya
            } else {
                fp_neg(ya, p)
            }
        };
        let base_lift = Pt::Aff(x0, y0);
        debug_assert_eq!(self.eval_isogeny_raw(base_lift), r_down);

        // Enumerate full deck orbit {base_lift + g : g in Gamma} and sort lexicographically
        let mut fiber = Vec::with_capacity(self.d);
        for &g in &self.gamma {
            fiber.push(self.upstairs.add(base_lift, g, ops));
        }
        fiber.sort_unstable();
        fiber
    }
}

/// Deterministic constructor for a Regime I split Velu cyclic-`d` torsor cover at `bits` (`N` prime).
pub fn build_velu_torsor_cover(bits: usize, d: usize, seed: u64) -> VeluTorsorCover {
    let mut rng = SplitMix64::new(
        seed ^ ((bits as u64) << 32) ^ ((d as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)),
    );
    let n_center = 3u64 << (bits - 2); // 1.5 * 2^{bits-1} inside [2^{bits-1}, 2^bits)
    let mut p_cand = (d as u64) * n_center + 1;
    if p_cand.is_multiple_of(2) {
        p_cand += 1;
    }

    for _prime_step in 0..64 {
        for _ in 0..100_000 {
            if is_prime_u64(p_cand) && (d != 4 || p_cand % 4 == 3) {
                break;
            }
            p_cand += 2;
        }
        assert!(
            is_prime_u64(p_cand) && (d != 4 || p_cand % 4 == 3),
            "prime search cap exceeded"
        );
        let p = p_cand;
        for _curve_try in 0..512 {
            let a_up = 1 + rng.next_range(p - 1);
            let b_up = 1 + rng.next_range(p - 1);
            let Some(upstairs) = CurveFp::new(p, a_up, b_up) else {
                continue;
            };
            let Some(ord_up) = upstairs.count_points_certified() else {
                continue;
            };
            if !ord_up.is_multiple_of(d as u64) {
                continue;
            }
            let n_order = ord_up / (d as u64);
            if n_order < (1u64 << (bits - 1))
                || n_order >= (1u64 << bits)
                || n_order.is_multiple_of(d as u64)
                || !is_prime_u64(n_order)
            {
                continue;
            }

            // Find cyclic generator G' of E'(F_p) so T_0 = [N]G' has exact order d and P' = [d]G' has order N.
            let mut found_g = None;
            for _ in 0..64 {
                let g_pt = upstairs.sample_point(&mut rng);
                if g_pt == Pt::Inf {
                    continue;
                }
                let t0 = upstairs.scalar_mul_raw(n_order, g_pt);
                if t0 == Pt::Inf || upstairs.scalar_mul_raw(d as u64, t0) != Pt::Inf {
                    continue;
                }
                if d == 4 && upstairs.scalar_mul_raw(2, t0) == Pt::Inf {
                    continue;
                }
                let p_up = upstairs.scalar_mul_raw(d as u64, g_pt);
                if p_up == Pt::Inf || upstairs.scalar_mul_raw(n_order, p_up) != Pt::Inf {
                    continue;
                }
                found_g = Some((t0, p_up));
                break;
            }
            let Some((t0, p_up)) = found_g else {
                continue;
            };

            // Build Gamma = {O, T_0, ..., [d-1]T_0}
            let mut gamma = Vec::with_capacity(d);
            let mut cur_t = Pt::Inf;
            for _ in 0..d {
                gamma.push(cur_t);
                cur_t = upstairs.add_raw(cur_t, t0);
            }
            assert_eq!(cur_t, Pt::Inf);

            // Partition Gamma \ {O} for Velu's formulas
            let mut terms = Vec::new();
            let mut used_x = Vec::new();
            for &q in &gamma[1..] {
                let Pt::Aff(xq, yq) = q else {
                    continue;
                };
                if used_x.contains(&xq) {
                    continue;
                }
                used_x.push(xq);
                let xq2 = fp_sqr_raw(xq, p);
                let gx = fp_add(fp_add(fp_add(xq2, xq2, p), xq2, p), a_up, p);
                if yq == 0 {
                    terms.push(VeluTerm {
                        xq,
                        vq: gx,
                        uq: 0,
                        is_2tors: true,
                    });
                } else {
                    let yq2 = fp_sqr_raw(yq, p);
                    terms.push(VeluTerm {
                        xq,
                        vq: fp_add(gx, gx, p),
                        uq: fp_mul_raw(4 % p, yq2, p),
                        is_2tors: false,
                    });
                }
            }

            let mut v_sum = 0u64;
            let mut w_sum = 0u64;
            for t in &terms {
                v_sum = fp_add(v_sum, t.vq, p);
                w_sum = fp_add(w_sum, fp_add(t.uq, fp_mul_raw(t.xq, t.vq, p), p), p);
            }
            let a_down = fp_sub(a_up, fp_mul_raw(5 % p, v_sum, p), p);
            let b_down = fp_sub(b_up, fp_mul_raw(7 % p, w_sum, p), p);
            let Some(downstairs) = CurveFp::new(p, a_down, b_down) else {
                continue;
            };

            // Precompute D_Gamma(x) and N_sum(x) over F_p[x]
            let mut dummy_ops = OpCounter::default();
            let mut den_poly = SmallPoly::one();
            for t in &terms {
                let lin = SmallPoly::from_slice(&[fp_neg(t.xq, p), 1], p);
                den_poly = den_poly.mul(&lin, p, &mut dummy_ops);
                if !t.is_2tors {
                    den_poly = den_poly.mul(&lin, p, &mut dummy_ops);
                }
            }
            assert_eq!(den_poly.deg() as usize, d - 1);

            let mut num_sum_poly = SmallPoly::zero();
            for (idx_t, t) in terms.iter().enumerate() {
                let mut prod_other = SmallPoly::one();
                for (idx_o, o) in terms.iter().enumerate() {
                    if idx_o == idx_t {
                        continue;
                    }
                    let lin = SmallPoly::from_slice(&[fp_neg(o.xq, p), 1], p);
                    prod_other = prod_other.mul(&lin, p, &mut dummy_ops);
                    if !o.is_2tors {
                        prod_other = prod_other.mul(&lin, p, &mut dummy_ops);
                    }
                }
                let local_num = if t.is_2tors {
                    SmallPoly::from_slice(&[t.vq], p)
                } else {
                    // v_Q * (x - x_Q) + u_Q
                    let c0 = fp_sub(t.uq, fp_mul_raw(t.vq, t.xq, p), p);
                    SmallPoly::from_slice(&[c0, t.vq], p)
                };
                let term_poly = local_num.mul(&prod_other, p, &mut dummy_ops);
                num_sum_poly = num_sum_poly.add(&term_poly, p);
            }

            let mut cover = VeluTorsorCover {
                bits,
                d,
                p,
                n_order,
                upstairs,
                downstairs,
                gamma,
                p_up,
                p_down: Pt::Inf,
                terms,
                den_poly,
                num_sum_poly,
            };
            let p_down = cover.eval_isogeny_raw(p_up);
            if p_down == Pt::Inf
                || !downstairs.on_curve(p_down)
                || downstairs.scalar_mul_raw(n_order, p_down) != Pt::Inf
            {
                continue;
            }
            cover.p_down = p_down;
            return cover;
        }
        p_cand += 2;
    }
    panic!("failed to construct Velu torsor cover for bits={bits}, d={d}");
}

/// Fixed-base 4-bit window table for fast uniform scalar multiplication `[a]P` (`a < 2^24`).
struct Window4Table {
    windows: [[Pt; 16]; 6],
}

impl Window4Table {
    fn build(curve: &CurveFp, base: Pt, ops: &mut OpCounter) -> Self {
        let mut windows = [[Pt::Inf; 16]; 6];
        let mut cur_base = base;
        for w in &mut windows {
            w[0] = Pt::Inf;
            w[1] = cur_base;
            for d in 2..16 {
                w[d] = curve.add(w[d - 1], cur_base, ops);
            }
            for _ in 0..4 {
                cur_base = curve.dbl(cur_base, ops);
            }
        }
        Self { windows }
    }

    fn mul(&self, curve: &CurveFp, scalar: u64, ops: &mut OpCounter) -> Pt {
        let mut acc = Pt::Inf;
        for (w_idx, w) in self.windows.iter().enumerate() {
            let nib = ((scalar >> (4 * w_idx)) & 0xF) as usize;
            if nib != 0 {
                acc = if acc == Pt::Inf {
                    w[nib]
                } else {
                    curve.add(acc, w[nib], ops)
                };
            }
        }
        acc
    }
}

/// Entry in the signed pair-sum open-addressed lookup table `Y = s1 * Atom_{i1} + s2 * Atom_{i2}`.
#[derive(Clone, Copy, Debug, Default)]
struct PairEntry {
    occupied: bool,
    pt: Pt,
    i1: u16,
    s1: i8,
    i2: u16,
    s2: i8,
}

struct PairSumTable {
    slots: Vec<PairEntry>,
    mask: usize,
}

impl PairSumTable {
    fn build(curve: &CurveFp, atoms: &[Pt], ops: &mut OpCounter) -> Self {
        let b = atoms.len();
        // Signed atoms: 2 * B -> unordered signed pairs: 2 * B * (B - 1) + 2 * B = 2 * B^2
        let est = 2 * b * b;
        let cap = (est * 4).next_power_of_two().max(64);
        let mask = cap - 1;
        let mut slots = vec![PairEntry::default(); cap];

        let mut pairs = Vec::with_capacity(est);
        let mut meta = Vec::with_capacity(est);

        for i in 0..b {
            let pi_pos = atoms[i];
            let pi_neg = curve.neg(pi_pos);
            // Self doubles: +2 A_i and -2 A_i
            pairs.push((pi_pos, pi_pos));
            meta.push((i as u16, 1i8, i as u16, 1i8));
            pairs.push((pi_neg, pi_neg));
            meta.push((i as u16, -1i8, i as u16, -1i8));

            for (j, &pj_pos) in atoms.iter().enumerate().skip(i + 1) {
                let pj_neg = curve.neg(pj_pos);
                for &(pa, sa) in &[(pi_pos, 1i8), (pi_neg, -1i8)] {
                    for &(pb, sb) in &[(pj_pos, 1i8), (pj_neg, -1i8)] {
                        pairs.push((pa, pb));
                        meta.push((i as u16, sa, j as u16, sb));
                    }
                }
            }
        }

        let mut sums = vec![Pt::Inf; pairs.len()];
        curve.batch_add_pairs(&pairs, &mut sums, ops);

        for (sum_pt, (i1, s1, i2, s2)) in sums.into_iter().zip(meta) {
            let Pt::Aff(x, y) = sum_pt else {
                continue;
            };
            let mut idx = Self::hash_pt(x, y) & mask;
            for _ in 0..cap {
                ops.hash_probes += 1;
                if !slots[idx].occupied {
                    slots[idx] = PairEntry {
                        occupied: true,
                        pt: sum_pt,
                        i1,
                        s1,
                        i2,
                        s2,
                    };
                    break;
                }
                if slots[idx].pt == sum_pt {
                    break;
                }
                idx = (idx + 1) & mask;
            }
        }

        Self { slots, mask }
    }

    #[inline]
    fn hash_pt(x: u64, y: u64) -> usize {
        let h = x
            .wrapping_mul(0x9E37_79B9_7F4A_7C15)
            .wrapping_add(y.wrapping_mul(0xBF58_476D_1CE4_E5B9));
        (h ^ (h >> 29)) as usize
    }

    fn lookup(&self, pt: Pt, ops: &mut OpCounter) -> Option<(usize, i8, usize, i8)> {
        let Pt::Aff(x, y) = pt else {
            return None;
        };
        let mut idx = Self::hash_pt(x, y) & self.mask;
        for _ in 0..=self.mask {
            ops.hash_probes += 1;
            let slot = &self.slots[idx];
            if !slot.occupied {
                return None;
            }
            if slot.pt == pt {
                return Some((slot.i1 as usize, slot.s1, slot.i2 as usize, slot.s2));
            }
            idx = (idx + 1) & self.mask;
        }
        None
    }
}

/// Online incremental full-rank Gaussian echelon solver over `Z / N Z` for `B` factor-base logs.
struct OnlineModNEchelon {
    b: usize,
    n_mod: u64,
    pivots: Vec<Option<(Vec<u64>, u64)>>,
    rank: usize,
}

impl OnlineModNEchelon {
    fn new(b: usize, n_mod: u64) -> Self {
        Self {
            b,
            n_mod,
            pivots: vec![None; b],
            rank: 0,
        }
    }

    #[inline]
    fn signed_coeff(&self, s: i8) -> u64 {
        if s >= 0 {
            (s as u64) % self.n_mod
        } else {
            (self.n_mod - ((-s) as u64 % self.n_mod)) % self.n_mod
        }
    }

    /// Insert equation `s1 * l_{i1} + s2 * l_{i2} == rhs (mod N)`; returns `true` if independent.
    fn insert_pair_eq(
        &mut self,
        i1: usize,
        s1: i8,
        i2: usize,
        s2: i8,
        mut rhs: u64,
        ops: &mut OpCounter,
    ) -> bool {
        let n = self.n_mod;
        let mut row = vec![0u64; self.b];
        row[i1] = (row[i1] + self.signed_coeff(s1)) % n;
        row[i2] = (row[i2] + self.signed_coeff(s2)) % n;
        rhs %= n;

        for col in 0..self.b {
            let c = row[col];
            if c == 0 {
                continue;
            }
            if let Some((ref piv_row, piv_rhs)) = self.pivots[col] {
                for (k, slot) in row.iter_mut().enumerate().skip(col) {
                    let pv = piv_row[k];
                    if pv != 0 {
                        let sub_v = fr_mul(c, pv, n, ops);
                        *slot = (*slot + n - sub_v) % n;
                    }
                }
                let sub_rhs = fr_mul(c, piv_rhs, n, ops);
                rhs = (rhs + n - sub_rhs) % n;
            } else {
                let inv_c = fr_inv(c, n, ops);
                row[col] = 1;
                for slot in row.iter_mut().skip(col + 1) {
                    if *slot != 0 {
                        *slot = fr_mul(*slot, inv_c, n, ops);
                    }
                }
                rhs = fr_mul(rhs, inv_c, n, ops);
                self.pivots[col] = Some((row, rhs));
                self.rank += 1;
                return true;
            }
        }
        false
    }

    /// Back-substitute once `self.rank == self.b` to recover all `B` base logarithms `l_i mod N`.
    fn solve_all(&self, ops: &mut OpCounter) -> Vec<u64> {
        assert_eq!(self.rank, self.b);
        let n = self.n_mod;
        let mut logs = vec![0u64; self.b];
        for col in (0..self.b).rev() {
            let (ref piv_row, piv_rhs) = self.pivots[col]
                .as_ref()
                .expect("full rank guarantees every pivot");
            let mut val = *piv_rhs;
            for k in (col + 1)..self.b {
                if piv_row[k] != 0 && logs[k] != 0 {
                    let sub_v = fr_mul(piv_row[k], logs[k], n, ops);
                    val = (val + n - sub_v) % n;
                }
            }
            logs[col] = val;
        }
        logs
    }
}

/// Pushforward certificate `(upstairs_branch, (i1, s1, i2, s2), r_down)` and exact soundness verifier.
pub fn verify_pushforward_certificate(
    cover: &VeluTorsorCover,
    up_atoms: &[Pt],
    down_atoms: &[Pt],
    y_branch: Pt,
    rel: (usize, i8, usize, i8),
    r_down: Pt,
    ops: &mut OpCounter,
) -> bool {
    if !cover.upstairs.on_curve(y_branch) {
        return false;
    }
    // 1. Verify fiber membership: pi_d(y_branch) == r_down
    if cover.eval_isogeny(y_branch, ops) != r_down {
        return false;
    }
    // 2. Verify upstairs divisor relation: s1 * A_{i1} + s2 * A_{i2} == y_branch
    let (i1, s1, i2, s2) = rel;
    if i1 >= up_atoms.len() || i2 >= up_atoms.len() {
        return false;
    }
    let a1 = if s1 >= 0 {
        up_atoms[i1]
    } else {
        cover.upstairs.neg(up_atoms[i1])
    };
    let a2 = if s2 >= 0 {
        up_atoms[i2]
    } else {
        cover.upstairs.neg(up_atoms[i2])
    };
    if cover.upstairs.add(a1, a2, ops) != y_branch {
        return false;
    }
    // 3. Verify projected downstairs relation: s1 * F_{i1} + s2 * F_{i2} == r_down (non-cancelling)
    if i1 == i2 && s1 != s2 {
        return false;
    }
    let f1 = if s1 >= 0 {
        down_atoms[i1]
    } else {
        cover.downstairs.neg(down_atoms[i1])
    };
    let f2 = if s2 >= 0 {
        down_atoms[i2]
    } else {
        cover.downstairs.neg(down_atoms[i2])
    };
    cover.downstairs.add(f1, f2, ops) == r_down
}

/// Select `B` deterministic unknown-logarithm projected base points `F_1..F_B in <P> \ {O}` on `E`
/// by scanning small `x`-coordinates on `E(F_p)` and multiplying by `[d]` into `<P>`.
fn select_unknown_log_downstairs_base(
    cover: &VeluTorsorCover,
    b_sz: usize,
    ops: &mut OpCounter,
) -> Vec<Pt> {
    let mut base = Vec::with_capacity(b_sz);
    let mut seen_x = Vec::with_capacity(b_sz);
    let mut x = 1u64;
    while base.len() < b_sz && x < cover.p {
        let rhs = cover.downstairs.rhs_raw(x);
        if let Some(y) = fp_sqrt_counted(rhs, cover.p, ops) {
            let pt_raw = Pt::Aff(x, y);
            let fi = cover.downstairs.scalar_mul(cover.d as u64, pt_raw, ops);
            if let Pt::Aff(fx, _) = fi {
                if !seen_x.contains(&fx) {
                    seen_x.push(fx);
                    base.push(fi);
                }
            }
        }
        x += 1;
    }
    assert_eq!(base.len(), b_sz, "insufficient base points on downstairs curve");
    base
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TorsorBranchPolicy {
    CanonicalLex,
    ExhaustiveAllD,
    OracleFavorablePosCtrl,
}

#[derive(Clone, Debug)]
pub struct SingleSolveMetrics {
    pub verified: bool,
    pub total_ops30: u64,
    pub wall_us: u64,
    pub rel_trials: usize,
    pub rel_hits: usize,
    pub branch_probes: usize,
    pub desc_trials: usize,
    pub false_certs: usize,
}

/// Cold end-to-end torsor deck-orbit IC + pushforward descent solver on `cover` for target `q_target`.
pub fn solve_torsor_cover_ic_cold(
    cover: &VeluTorsorCover,
    b_sz: usize,
    q_target: Pt,
    policy: TorsorBranchPolicy,
    seed: u64,
) -> SingleSolveMetrics {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let mut rng = SplitMix64::new(seed);

    // Cold setup: select unknown-log base F_1..F_B in <P>, lift each via canonical rule A_i = canon(pi_d^{-1}(F_i))
    let down_atoms = select_unknown_log_downstairs_base(cover, b_sz, &mut ops);
    let mut up_atoms = Vec::with_capacity(b_sz);
    for &fi in &down_atoms {
        let fib = cover.solve_fiber_sorted(fi, &mut rng, &mut ops);
        up_atoms.push(fib[0]);
    }
    let up_table = PairSumTable::build(&cover.upstairs, &up_atoms, &mut ops);
    let wtable = Window4Table::build(&cover.downstairs, cover.p_down, &mut ops);

    // Relation collection to full rank B
    let mut echelon = OnlineModNEchelon::new(b_sz, cover.n_order);
    let max_trials = (48 * cover.d * ((cover.n_order as usize) / b_sz + 64)).max(50_000);
    let mut rel_trials = 0usize;
    let mut rel_hits = 0usize;
    let mut branch_probes = 0usize;
    let mut false_certs = 0usize;

    for _ in 0..max_trials {
        if echelon.rank >= b_sz {
            break;
        }
        rel_trials += 1;
        let a_scalar = 1 + rng.next_range(cover.n_order - 1);
        let r_down = wtable.mul(&cover.downstairs, a_scalar, &mut ops);
        let Pt::Aff(_, _) = r_down else {
            continue;
        };

        let fiber = cover.solve_fiber_sorted(r_down, &mut rng, &mut ops);
        let found_branch = match policy {
            TorsorBranchPolicy::CanonicalLex => {
                branch_probes += 1;
                up_table
                    .lookup(fiber[0], &mut ops)
                    .map(|rel| (fiber[0], rel))
            }
            TorsorBranchPolicy::ExhaustiveAllD => {
                let mut hit = None;
                for &yb in &fiber {
                    branch_probes += 1;
                    if let Some(rel) = up_table.lookup(yb, &mut ops) {
                        hit = Some((yb, rel));
                        break;
                    }
                }
                hit
            }
            TorsorBranchPolicy::OracleFavorablePosCtrl => {
                // Forbidden positive-control branch oracle: inspects fiber without charging dead branches
                branch_probes += 1;
                let mut dummy_oracle = OpCounter::default();
                let mut hit = None;
                for &yb in &fiber {
                    if let Some(rel) = up_table.lookup(yb, &mut dummy_oracle) {
                        // Charge the 1 selected branch lookup
                        let _ = up_table.lookup(yb, &mut ops);
                        hit = Some((yb, rel));
                        break;
                    }
                }
                hit
            }
        };

        if let Some((yb, rel)) = found_branch {
            if !verify_pushforward_certificate(
                cover,
                &up_atoms,
                &down_atoms,
                yb,
                rel,
                r_down,
                &mut ops,
            ) {
                false_certs += 1;
                continue;
            }
            rel_hits += 1;
            let _ = echelon.insert_pair_eq(rel.0, rel.1, rel.2, rel.3, a_scalar, &mut ops);
        }
    }
    assert_eq!(echelon.rank, b_sz, "torsor relation collection did not reach full rank B");
    let base_logs = echelon.solve_all(&mut ops);

    // Stage 2: Blind masked target descent R_t = Q + [t]P with identical branch policy
    let mut desc_trials = 0usize;
    let mut recovered_x = None;
    for _ in 0..max_trials {
        desc_trials += 1;
        let t_mask = 1 + rng.next_range(cover.n_order - 1);
        let tp = wtable.mul(&cover.downstairs, t_mask, &mut ops);
        let r_t = cover.downstairs.add(q_target, tp, &mut ops);
        let Pt::Aff(_, _) = r_t else {
            // Q + [t]P == O => Q = [-t]P
            let cand = (cover.n_order - (t_mask % cover.n_order)) % cover.n_order;
            if cover.downstairs.scalar_mul(cand, cover.p_down, &mut ops) == q_target {
                recovered_x = Some(cand);
                break;
            }
            continue;
        };
        let fiber = cover.solve_fiber_sorted(r_t, &mut rng, &mut ops);
        let found_branch = match policy {
            TorsorBranchPolicy::CanonicalLex => {
                branch_probes += 1;
                up_table
                    .lookup(fiber[0], &mut ops)
                    .map(|rel| (fiber[0], rel))
            }
            TorsorBranchPolicy::ExhaustiveAllD => {
                let mut hit = None;
                for &yb in &fiber {
                    branch_probes += 1;
                    if let Some(rel) = up_table.lookup(yb, &mut ops) {
                        hit = Some((yb, rel));
                        break;
                    }
                }
                hit
            }
            TorsorBranchPolicy::OracleFavorablePosCtrl => {
                branch_probes += 1;
                let mut dummy_oracle = OpCounter::default();
                let mut hit = None;
                for &yb in &fiber {
                    if let Some(rel) = up_table.lookup(yb, &mut dummy_oracle) {
                        let _ = up_table.lookup(yb, &mut ops);
                        hit = Some((yb, rel));
                        break;
                    }
                }
                hit
            }
        };
        if let Some((yb, rel)) = found_branch {
            if !verify_pushforward_certificate(
                cover,
                &up_atoms,
                &down_atoms,
                yb,
                rel,
                r_t,
                &mut ops,
            ) {
                false_certs += 1;
                continue;
            }
            let n = cover.n_order;
            let l1 = if rel.1 >= 0 {
                base_logs[rel.0]
            } else {
                (n - base_logs[rel.0]) % n
            };
            let l2 = if rel.3 >= 0 {
                base_logs[rel.2]
            } else {
                (n - base_logs[rel.2]) % n
            };
            let x_cand = (l1 + l2 + n - (t_mask % n)) % n;
            if cover.downstairs.scalar_mul(x_cand, cover.p_down, &mut ops) == q_target {
                recovered_x = Some(x_cand);
                break;
            }
        }
    }

    let elapsed_us = t0.elapsed().as_micros() as u64;
    SingleSolveMetrics {
        verified: recovered_x.is_some() && false_certs == 0,
        total_ops30: ops.ops30(),
        wall_us: elapsed_us.max(1),
        rel_trials,
        rel_hits,
        branch_probes,
        desc_trials,
        false_certs,
    }
}

/// Cover-ablated equal-size projected source-curve factor-base IC baseline (`F_i = \pi_d(A_i)`).
pub fn solve_cover_ablated_base_ic_cold(
    curve: &CurveFp,
    p_base: Pt,
    n_order: u64,
    cofactor_d: usize,
    b_sz: usize,
    q_target: Pt,
    seed: u64,
) -> SingleSolveMetrics {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let mut rng = SplitMix64::new(seed);

    let mut down_atoms = Vec::with_capacity(b_sz);
    let mut seen_x = Vec::with_capacity(b_sz);
    let mut x = 1u64;
    while down_atoms.len() < b_sz && x < curve.p {
        let rhs = curve.rhs_raw(x);
        if let Some(y) = fp_sqrt_counted(rhs, curve.p, &mut ops) {
            let pt_raw = Pt::Aff(x, y);
            let fi = if cofactor_d == 1 {
                pt_raw
            } else {
                curve.scalar_mul(cofactor_d as u64, pt_raw, &mut ops)
            };
            if let Pt::Aff(fx, _) = fi {
                if !seen_x.contains(&fx) {
                    seen_x.push(fx);
                    down_atoms.push(fi);
                }
            }
        }
        x += 1;
    }
    assert_eq!(down_atoms.len(), b_sz);

    let down_table = PairSumTable::build(curve, &down_atoms, &mut ops);
    let wtable = Window4Table::build(curve, p_base, &mut ops);
    let mut echelon = OnlineModNEchelon::new(b_sz, n_order);
    let max_trials = (48 * ((n_order as usize) / b_sz + 64)).max(50_000);
    let mut rel_trials = 0usize;
    let mut rel_hits = 0usize;

    for _ in 0..max_trials {
        if echelon.rank >= b_sz {
            break;
        }
        rel_trials += 1;
        let a_scalar = 1 + rng.next_range(n_order - 1);
        let r_down = wtable.mul(curve, a_scalar, &mut ops);
        if let Some(rel) = down_table.lookup(r_down, &mut ops) {
            if rel.0 == rel.2 && rel.1 != rel.3 {
                continue;
            }
            rel_hits += 1;
            let _ = echelon.insert_pair_eq(rel.0, rel.1, rel.2, rel.3, a_scalar, &mut ops);
        }
    }
    assert_eq!(echelon.rank, b_sz);
    let base_logs = echelon.solve_all(&mut ops);

    let mut desc_trials = 0usize;
    let mut recovered_x = None;
    for _ in 0..max_trials {
        desc_trials += 1;
        let t_mask = 1 + rng.next_range(n_order - 1);
        let tp = wtable.mul(curve, t_mask, &mut ops);
        let r_t = curve.add(q_target, tp, &mut ops);
        if r_t == Pt::Inf {
            let cand = (n_order - (t_mask % n_order)) % n_order;
            if curve.scalar_mul(cand, p_base, &mut ops) == q_target {
                recovered_x = Some(cand);
                break;
            }
            continue;
        }
        if let Some(rel) = down_table.lookup(r_t, &mut ops) {
            if rel.0 == rel.2 && rel.1 != rel.3 {
                continue;
            }
            let l1 = if rel.1 >= 0 {
                base_logs[rel.0]
            } else {
                (n_order - base_logs[rel.0]) % n_order
            };
            let l2 = if rel.3 >= 0 {
                base_logs[rel.2]
            } else {
                (n_order - base_logs[rel.2]) % n_order
            };
            let x_cand = (l1 + l2 + n_order - (t_mask % n_order)) % n_order;
            if curve.scalar_mul(x_cand, p_base, &mut ops) == q_target {
                recovered_x = Some(x_cand);
                break;
            }
        }
    }

    let elapsed_us = t0.elapsed().as_micros() as u64;
    SingleSolveMetrics {
        verified: recovered_x.is_some(),
        total_ops30: ops.ops30(),
        wall_us: elapsed_us.max(1),
        rel_trials,
        rel_hits,
        branch_probes: rel_trials + desc_trials,
        desc_trials,
        false_certs: 0,
    }
}

/// Regime II (`\Gamma(F_p) = E[d](F_p) = {O}` on prime-order `E(F_p)`) `[d]_E : E -> E` torsor IC:
/// rational fiber `([d]_E)^{-1}(R)(F_p) = {[d^{-1} mod N] R}` is a singleton (`1:1` bijection!).
pub fn solve_regime2_nonsplit_mul_d_ic_cold(
    curve: &CurveFp,
    p_base: Pt,
    n_order: u64,
    d: usize,
    b_sz: usize,
    q_target: Pt,
    seed: u64,
) -> SingleSolveMetrics {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let mut rng = SplitMix64::new(seed);

    let d_inv = fr_inv(d as u64 % n_order, n_order, &mut ops);

    // Select identical base F_1..F_B as cover_ablated_base_ic, and lift each via singleton [d]_E^{-1}(F_i)
    let mut down_atoms = Vec::with_capacity(b_sz);
    let mut up_atoms = Vec::with_capacity(b_sz);
    let mut seen_x = Vec::with_capacity(b_sz);
    let mut x = 1u64;
    while down_atoms.len() < b_sz && x < curve.p {
        let rhs = curve.rhs_raw(x);
        if let Some(y) = fp_sqrt_counted(rhs, curve.p, &mut ops) {
            let fi = Pt::Aff(x, y);
            if !seen_x.contains(&x) {
                seen_x.push(x);
                down_atoms.push(fi);
                let ai = curve.scalar_mul(d_inv, fi, &mut ops);
                debug_assert_eq!(curve.scalar_mul_raw(d as u64, ai), fi);
                up_atoms.push(ai);
            }
        }
        x += 1;
    }
    assert_eq!(down_atoms.len(), b_sz);

    let up_table = PairSumTable::build(curve, &up_atoms, &mut ops);
    let wtable = Window4Table::build(curve, p_base, &mut ops);
    let mut echelon = OnlineModNEchelon::new(b_sz, n_order);
    let max_trials = (48 * ((n_order as usize) / b_sz + 64)).max(50_000);
    let mut rel_trials = 0usize;
    let mut rel_hits = 0usize;

    for _ in 0..max_trials {
        if echelon.rank >= b_sz {
            break;
        }
        rel_trials += 1;
        let a_scalar = 1 + rng.next_range(n_order - 1);
        let r_down = wtable.mul(curve, a_scalar, &mut ops);
        // Solve singleton rational fiber [d]_E(Y) = R -> Y = [d^{-1} mod N] R
        let y_lift = curve.scalar_mul(d_inv, r_down, &mut ops);
        if let Some(rel) = up_table.lookup(y_lift, &mut ops) {
            if rel.0 == rel.2 && rel.1 != rel.3 {
                continue;
            }
            // Pushforward verification: [d]_E(y_lift) == r_down
            if curve.scalar_mul(d as u64, y_lift, &mut ops) != r_down {
                continue;
            }
            rel_hits += 1;
            let _ = echelon.insert_pair_eq(rel.0, rel.1, rel.2, rel.3, a_scalar, &mut ops);
        }
    }
    assert_eq!(echelon.rank, b_sz);
    let base_logs = echelon.solve_all(&mut ops);

    let mut desc_trials = 0usize;
    let mut recovered_x = None;
    for _ in 0..max_trials {
        desc_trials += 1;
        let t_mask = 1 + rng.next_range(n_order - 1);
        let tp = wtable.mul(curve, t_mask, &mut ops);
        let r_t = curve.add(q_target, tp, &mut ops);
        if r_t == Pt::Inf {
            let cand = (n_order - (t_mask % n_order)) % n_order;
            if curve.scalar_mul(cand, p_base, &mut ops) == q_target {
                recovered_x = Some(cand);
                break;
            }
            continue;
        }
        let y_lift = curve.scalar_mul(d_inv, r_t, &mut ops);
        if let Some(rel) = up_table.lookup(y_lift, &mut ops) {
            if rel.0 == rel.2 && rel.1 != rel.3 {
                continue;
            }
            let l1 = if rel.1 >= 0 {
                base_logs[rel.0]
            } else {
                (n_order - base_logs[rel.0]) % n_order
            };
            let l2 = if rel.3 >= 0 {
                base_logs[rel.2]
            } else {
                (n_order - base_logs[rel.2]) % n_order
            };
            let x_cand = (l1 + l2 + n_order - (t_mask % n_order)) % n_order;
            if curve.scalar_mul(x_cand, p_base, &mut ops) == q_target {
                recovered_x = Some(x_cand);
                break;
            }
        }
    }

    let elapsed_us = t0.elapsed().as_micros() as u64;
    SingleSolveMetrics {
        verified: recovered_x.is_some(),
        total_ops30: ops.ops30(),
        wall_us: elapsed_us.max(1),
        rel_trials,
        rel_hits,
        branch_probes: rel_trials + desc_trials,
        desc_trials,
        false_certs: 0,
    }
}

/// Cold `W = 16`, `R_steps = 32` Montgomery-batched distinguished-point cycle-free Pollard rho.
pub fn solve_cyclefree_pollard_rho_cold(
    curve: &CurveFp,
    p_base: Pt,
    n_order: u64,
    q_target: Pt,
    seed: u64,
) -> SingleSolveMetrics {
    const W: usize = 16;
    const R_STEPS: usize = 32;

    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let mut rng = SplitMix64::new(seed);

    if q_target == Pt::Inf {
        return SingleSolveMetrics {
            verified: true,
            total_ops30: 1,
            wall_us: 1,
            rel_trials: 0,
            rel_hits: 1,
            branch_probes: 0,
            desc_trials: 0,
            false_certs: 0,
        };
    }

    let dp_bits = ((64 - n_order.leading_zeros()).saturating_sub(10) / 2).clamp(2, 6);
    let dp_mask = (1u64 << dp_bits) - 1;

    // Build 32 deterministic step points S_r = [u_r]P + [v_r]Q
    let mut step_pts = [Pt::Inf; R_STEPS];
    let mut step_u = [0u64; R_STEPS];
    let mut step_v = [0u64; R_STEPS];
    for r in 0..R_STEPS {
        for _ in 0..64 {
            let u = 1 + rng.next_range(n_order - 1);
            let v = 1 + rng.next_range(n_order - 1);
            let up = curve.scalar_mul(u, p_base, &mut ops);
            let vq = curve.scalar_mul(v, q_target, &mut ops);
            let s = curve.add(up, vq, &mut ops);
            if matches!(s, Pt::Aff(_, _)) {
                step_pts[r] = s;
                step_u[r] = u;
                step_v[r] = v;
                break;
            }
        }
    }

    // Initialize 16 parallel walkers Z_w = [a_w]P + [b_w]Q
    let mut walkers = [Pt::Inf; W];
    let mut alpha = [0u64; W];
    let mut beta = [0u64; W];
    for w in 0..W {
        let a = 1 + rng.next_range(n_order - 1);
        let b = 1 + rng.next_range(n_order - 1);
        let ap = curve.scalar_mul(a, p_base, &mut ops);
        let bq = curve.scalar_mul(b, q_target, &mut ops);
        walkers[w] = curve.add(ap, bq, &mut ops);
        alpha[w] = a;
        beta[w] = b;
    }

    // Map x_dp -> (y_dp, alpha, beta)
    let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::with_capacity(512);
    let max_batches = 128 * (((n_order as f64).sqrt() as usize) + 64);
    let mut pairs = [(Pt::Inf, Pt::Inf); W];
    let mut next_walkers = [Pt::Inf; W];
    let mut dens = [0u64; W];
    let mut invs = [0u64; W];
    let mut steps_total = 0usize;

    for _ in 0..max_batches {
        // Check DPs before stepping
        for w in 0..W {
            if let Pt::Aff(xw, yw) = walkers[w] {
                if (xw & dp_mask) == 0 {
                    ops.hash_probes += 1;
                    if let Some(&(y_prev, a_prev, b_prev)) = dp_table.get(&xw) {
                        // Either walkers[w] == prev (yw == y_prev) or walkers[w] == -prev (yw != y_prev):
                        // If same point: a_w + b_w * x == a_prev + b_prev * x (mod N)
                        //   -> (b_w - b_prev) * x == a_prev - a_w (mod N)
                        // If opposite: a_w + b_w * x == -(a_prev + b_prev * x) (mod N)
                        //   -> (b_w + b_prev) * x == -(a_prev + a_w) (mod N)
                        let (lhs_b, rhs_a) = if yw == y_prev {
                            (
                                (beta[w] + n_order - b_prev) % n_order,
                                (a_prev + n_order - alpha[w]) % n_order,
                            )
                        } else {
                            (
                                (beta[w] + b_prev) % n_order,
                                (2 * n_order - a_prev - alpha[w]) % n_order,
                            )
                        };
                        if lhs_b != 0 {
                            let inv_b = fr_inv(lhs_b, n_order, &mut ops);
                            let x_cand = fr_mul(rhs_a, inv_b, n_order, &mut ops);
                            if curve.scalar_mul(x_cand, p_base, &mut ops) == q_target {
                                let elapsed_us = t0.elapsed().as_micros() as u64;
                                return SingleSolveMetrics {
                                    verified: true,
                                    total_ops30: ops.ops30(),
                                    wall_us: elapsed_us.max(1),
                                    rel_trials: steps_total,
                                    rel_hits: dp_table.len(),
                                    branch_probes: steps_total,
                                    desc_trials: 0,
                                    false_certs: 0,
                                };
                            }
                        } else {
                            // Exact self-collision on same walk; re-randomize lane w
                            let a = 1 + rng.next_range(n_order - 1);
                            let b = 1 + rng.next_range(n_order - 1);
                            let ap = curve.scalar_mul(a, p_base, &mut ops);
                            let bq = curve.scalar_mul(b, q_target, &mut ops);
                            walkers[w] = curve.add(ap, bq, &mut ops);
                            alpha[w] = a;
                            beta[w] = b;
                        }
                    } else {
                        dp_table.insert(xw, (yw, alpha[w], beta[w]));
                    }
                }
            } else {
                // Hit Inf: alpha[w] + beta[w] * x == 0 mod N
                if beta[w] != 0 {
                    let inv_b = fr_inv(beta[w], n_order, &mut ops);
                    let x_cand = fr_mul((n_order - alpha[w]) % n_order, inv_b, n_order, &mut ops);
                    if curve.scalar_mul(x_cand, p_base, &mut ops) == q_target {
                        let elapsed_us = t0.elapsed().as_micros() as u64;
                        return SingleSolveMetrics {
                            verified: true,
                            total_ops30: ops.ops30(),
                            wall_us: elapsed_us.max(1),
                            rel_trials: steps_total,
                            rel_hits: dp_table.len(),
                            branch_probes: steps_total,
                            desc_trials: 0,
                            false_certs: 0,
                        };
                    }
                }
                let a = 1 + rng.next_range(n_order - 1);
                let b = 1 + rng.next_range(n_order - 1);
                let ap = curve.scalar_mul(a, p_base, &mut ops);
                let bq = curve.scalar_mul(b, q_target, &mut ops);
                walkers[w] = curve.add(ap, bq, &mut ops);
                alpha[w] = a;
                beta[w] = b;
            }
        }

        // Batched W = 16 step
        for w in 0..W {
            let r_idx = match walkers[w] {
                Pt::Aff(xw, _) => ((xw.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 59) as usize) & 31,
                Pt::Inf => 0,
            };
            pairs[w] = (walkers[w], step_pts[r_idx]);
            alpha[w] = (alpha[w] + step_u[r_idx]) % n_order;
            beta[w] = (beta[w] + step_v[r_idx]) % n_order;
            dens[w] = match pairs[w] {
                (Pt::Aff(x1, y1), Pt::Aff(x2, y2)) => {
                    if x1 != x2 {
                        fp_sub(x2, x1, curve.p)
                    } else if y1 == y2 && y1 != 0 {
                        fp_add(y1, y1, curve.p)
                    } else {
                        0
                    }
                }
                _ => 0,
            };
        }
        fp_batch_inv(&dens, &mut invs, curve.p, &mut ops);
        for w in 0..W {
            next_walkers[w] = match pairs[w] {
                (Pt::Inf, q) => q,
                (p, Pt::Inf) => p,
                (Pt::Aff(x1, y1), Pt::Aff(x2, y2)) => {
                    if x1 != x2 {
                        let num = fp_sub(y2, y1, curve.p);
                        let lam = fp_mul(num, invs[w], curve.p, &mut ops);
                        let lam2 = fp_sqr(lam, curve.p, &mut ops);
                        let x3 = fp_sub(fp_sub(lam2, x1, curve.p), x2, curve.p);
                        let y3 = fp_sub(
                            fp_mul(lam, fp_sub(x1, x3, curve.p), curve.p, &mut ops),
                            y1,
                            curve.p,
                        );
                        Pt::Aff(x3, y3)
                    } else if y1 == y2 && y1 != 0 {
                        let x2_sq = fp_sqr(x1, curve.p, &mut ops);
                        let three = fp_add(fp_add(x2_sq, x2_sq, curve.p), x2_sq, curve.p);
                        let num = fp_add(three, curve.a, curve.p);
                        let lam = fp_mul(num, invs[w], curve.p, &mut ops);
                        let lam2 = fp_sqr(lam, curve.p, &mut ops);
                        let x3 = fp_sub(fp_sub(lam2, x1, curve.p), x1, curve.p);
                        let y3 = fp_sub(
                            fp_mul(lam, fp_sub(x1, x3, curve.p), curve.p, &mut ops),
                            y1,
                            curve.p,
                        );
                        Pt::Aff(x3, y3)
                    } else {
                        Pt::Inf
                    }
                }
            };
        }
        walkers = next_walkers;
        steps_total += W;
    }

    panic!("Pollard rho exceeded max_batches cap");
}

#[derive(Clone, Debug)]
pub struct Regime1CellRow {
    pub bits: usize,
    pub d: usize,
    pub p: u64,
    pub n_order: u64,
    pub b_sz: usize,
    pub targets_per_arm: usize,
    pub coset_defect_rate: f64,
    pub canonical_yield_ratio_vs_ablated: f64,
    pub exhaustive_yield_ratio_vs_ablated: f64,
    pub oracle_yield_ratio_vs_ablated: f64,
    pub median_ops30_rho: u64,
    pub median_ops30_ablated: u64,
    pub median_ops30_oracle: u64,
    pub median_ops30_exhaustive: u64,
    pub median_ops30_canonical: u64,
    pub median_wall_us_rho: u64,
    pub median_wall_us_ablated: u64,
    pub median_wall_us_exhaustive: u64,
    pub median_wall_us_canonical: u64,
    pub stream_a_ops30_rho: u64,
    pub stream_ap_ops30_rho: u64,
    pub stream_a_ops30_canonical: u64,
    pub stream_ap_ops30_canonical: u64,
    pub stream_a_ops30_exhaustive: u64,
    pub stream_ap_ops30_exhaustive: u64,
}

#[derive(Clone, Debug)]
pub struct Regime2CellRow {
    pub bits: usize,
    pub d: usize,
    pub p: u64,
    pub n_order: u64,
    pub b_sz: usize,
    pub rational_fiber_size_all_one: bool,
    pub yield_parity_ratio_vs_ablated: f64,
    pub median_ops30_rho: u64,
    pub median_ops30_ablated: u64,
    pub median_ops30_nonsplit_d_ic: u64,
}

#[derive(Clone, Debug)]
pub struct Panel3Report {
    pub total_cold_solves: usize,
    pub verified_cold_solves: usize,
    pub false_certificates: usize,
    pub corrupted_negctrl_tested: usize,
    pub corrupted_negctrl_rejected: usize,
    pub orbit_sum_cancellation_tested: usize,
    pub orbit_sum_cancellation_confirmed: usize,
    pub regime1_rows: Vec<Regime1CellRow>,
    pub regime2_rows: Vec<Regime2CellRow>,
    pub mean_d2_coset_defect: f64,
    pub mean_d7_coset_defect: f64,
    pub mean_d2_canonical_yield_ratio: f64,
    pub mean_d7_canonical_yield_ratio: f64,
    pub regime2_exact_yield_parity: f64,
    pub pooled_20b_median_ops30_rho: u64,
    pub pooled_20b_median_ops30_ablated: u64,
    pub pooled_20b_median_ops30_exhaustive: u64,
    pub pooled_20b_median_ops30_canonical: u64,
    pub pooled_20b_ablated_over_rho_ops30: f64,
    pub pooled_20b_exhaustive_over_rho_ops30: f64,
    pub pooled_20b_canonical_over_rho_ops30: f64,
    pub d7_20b_canonical_over_rho_ops30: f64,
}

fn median_u64(vals: &[u64]) -> u64 {
    assert!(!vals.is_empty());
    let mut v = vals.to_vec();
    v.sort_unstable();
    let mid = v.len() / 2;
    if v.len().is_multiple_of(2) {
        (v[mid - 1] + v[mid]) / 2
    } else {
        v[mid]
    }
}

pub fn run_panel3(
    bit_rungs: &[usize],
    degrees_d: &[usize],
    fb_sizes_b: &[usize],
    targets_per_stream: usize,
    regime2_rungs: &[usize],
    seed_a: u64,
    seed_ap: u64,
) -> Panel3Report {
    assert_eq!(bit_rungs.len(), fb_sizes_b.len());

    let mut total_solves = 0usize;
    let mut verified_solves = 0usize;
    let mut false_certs_total = 0usize;
    let mut corrupted_tested = 0usize;
    let mut corrupted_rejected = 0usize;
    let mut orbit_cancel_tested = 0usize;
    let mut orbit_cancel_ok = 0usize;

    let mut regime1_rows = Vec::new();

    for (r_idx, &bits) in bit_rungs.iter().enumerate() {
        let b_sz = fb_sizes_b[r_idx];
        for &d in degrees_d {
            let cover = build_velu_torsor_cover(bits, d, seed_a ^ 0x0010_C07E);

            // 1. Measure scalar-blind canonical Gamma-coset homomorphism defect across 200 scalar pairs
            let mut rng_def = SplitMix64::new(
                seed_a ^ ((bits as u64) << 20) ^ ((d as u64) << 8) ^ 0xDEF0,
            );
            let mut dummy_ops = OpCounter::default();
            let mut defect_hits = 0usize;
            let defect_trials = 200usize;
            for _ in 0..defect_trials {
                let a1 = 1 + rng_def.next_range(cover.n_order - 1);
                let a2 = 1 + rng_def.next_range(cover.n_order - 1);
                let a12 = (a1 + a2) % cover.n_order;
                if a12 == 0 {
                    continue;
                }
                let r1 = cover.downstairs.scalar_mul_raw(a1, cover.p_down);
                let r2 = cover.downstairs.scalar_mul_raw(a2, cover.p_down);
                let r12 = cover.downstairs.scalar_mul_raw(a12, cover.p_down);
                let y1 = cover.solve_fiber_sorted(r1, &mut rng_def, &mut dummy_ops)[0];
                let y2 = cover.solve_fiber_sorted(r2, &mut rng_def, &mut dummy_ops)[0];
                let y12 = cover.solve_fiber_sorted(r12, &mut rng_def, &mut dummy_ops)[0];
                let sum_up = cover.upstairs.add_raw(y1, y2);
                // Note pi_d(sum_up) == r12 always, so sum_up - y12 in Gamma!
                if sum_up != y12 {
                    defect_hits += 1;
                }
            }
            let coset_defect_rate = (defect_hits as f64) / (defect_trials as f64);

            // 2. Negative corrupted-certificate control & full deck-orbit cancellation control (40 checks/cell = 1,000 total)
            let down_base_ctrl =
                select_unknown_log_downstairs_base(&cover, b_sz.min(16), &mut dummy_ops);
            let up_base_ctrl: Vec<Pt> = down_base_ctrl
                .iter()
                .map(|&fi| cover.solve_fiber_sorted(fi, &mut rng_def, &mut dummy_ops)[0])
                .collect();
            for c_try in 0..40usize {
                let i1 = c_try % up_base_ctrl.len();
                let i2 = (c_try + 3) % up_base_ctrl.len();
                let y_true = cover.upstairs.add_raw(up_base_ctrl[i1], up_base_ctrl[i2]);
                let r_true = cover.eval_isogeny_raw(y_true);

                // Corrupt certificate by shifting y_true by nontrivial deck element gamma[1] (wrong upstairs sum)
                // or perturbing r_true -> r_true + P (wrong base point)!
                corrupted_tested += 1;
                let bad_ok = if c_try & 1 == 0 {
                    let y_shifted = cover.upstairs.add_raw(y_true, cover.gamma[1]);
                    verify_pushforward_certificate(
                        &cover,
                        &up_base_ctrl,
                        &down_base_ctrl,
                        y_shifted,
                        (i1, 1, i2, 1),
                        r_true,
                        &mut dummy_ops,
                    )
                } else {
                    let r_wrong = cover.downstairs.add_raw(r_true, cover.p_down);
                    verify_pushforward_certificate(
                        &cover,
                        &up_base_ctrl,
                        &down_base_ctrl,
                        y_true,
                        (i1, 1, i2, 1),
                        r_wrong,
                        &mut dummy_ops,
                    )
                };
                if !bad_ok {
                    corrupted_rejected += 1;
                }

                // Full deck-orbit sum cancellation control: pi_d(sum_{Y in pi_d^{-1}(R)} Y) == [d] R
                orbit_cancel_tested += 1;
                let a_sc = 1 + rng_def.next_range(cover.n_order - 1);
                let r_pt = cover.downstairs.scalar_mul_raw(a_sc, cover.p_down);
                let fib = cover.solve_fiber_sorted(r_pt, &mut rng_def, &mut dummy_ops);
                let mut sum_fib = Pt::Inf;
                for &yf in &fib {
                    sum_fib = cover.upstairs.add_raw(sum_fib, yf);
                }
                // Pushforward of divisor sum_{g in Gamma} [Y_0 + g] equals sum_{g in Gamma} pi_d(Y_0 + g) = [d] R
                let mut push_div = Pt::Inf;
                for &yf in &fib {
                    push_div = cover.downstairs.add_raw(push_div, cover.eval_isogeny_raw(yf));
                }
                let expected_dr = cover.downstairs.scalar_mul_raw(d as u64, r_pt);
                if push_div == expected_dr {
                    orbit_cancel_ok += 1;
                }
            }

            // 3. Five cold end-to-end arms across 8 independent targets (4 Stream A + 4 Stream A')
            let mut ops_rho = Vec::new();
            let mut ops_abl = Vec::new();
            let mut ops_ora = Vec::new();
            let mut ops_exh = Vec::new();
            let mut ops_can = Vec::new();

            let mut wall_rho = Vec::new();
            let mut wall_abl = Vec::new();
            let mut wall_exh = Vec::new();
            let mut wall_can = Vec::new();

            let mut stream_ops_rho = [Vec::new(), Vec::new()];
            let mut stream_ops_can = [Vec::new(), Vec::new()];
            let mut stream_ops_exh = [Vec::new(), Vec::new()];

            let mut yield_abl_sum = 0.0;
            let mut yield_can_sum = 0.0;
            let mut yield_exh_sum = 0.0;
            let mut yield_ora_sum = 0.0;

            for (s_idx, &s_seed) in [seed_a, seed_ap].iter().enumerate() {
                let mut rng_tgt = SplitMix64::new(
                    s_seed
                        ^ ((bits as u64).wrapping_mul(0x517C_C1B7_2722_0A95))
                        ^ ((d as u64) << 16),
                );
                for t_idx in 0..targets_per_stream {
                    let secret_x = 1 + rng_tgt.next_range(cover.n_order - 1);
                    let q_target = cover.downstairs.scalar_mul_raw(secret_x, cover.p_down);
                    let run_seed = rng_tgt.next_u64() ^ ((t_idx as u64) << 8);

                    let m_rho = solve_cyclefree_pollard_rho_cold(
                        &cover.downstairs,
                        cover.p_down,
                        cover.n_order,
                        q_target,
                        run_seed ^ 0x11,
                    );
                    let m_abl = solve_cover_ablated_base_ic_cold(
                        &cover.downstairs,
                        cover.p_down,
                        cover.n_order,
                        d,
                        b_sz,
                        q_target,
                        run_seed ^ 0x22,
                    );
                    let m_ora = solve_torsor_cover_ic_cold(
                        &cover,
                        b_sz,
                        q_target,
                        TorsorBranchPolicy::OracleFavorablePosCtrl,
                        run_seed ^ 0x22,
                    );
                    let m_exh = solve_torsor_cover_ic_cold(
                        &cover,
                        b_sz,
                        q_target,
                        TorsorBranchPolicy::ExhaustiveAllD,
                        run_seed ^ 0x22,
                    );
                    let m_can = solve_torsor_cover_ic_cold(
                        &cover,
                        b_sz,
                        q_target,
                        TorsorBranchPolicy::CanonicalLex,
                        run_seed ^ 0x22,
                    );

                    for m in [&m_rho, &m_abl, &m_ora, &m_exh, &m_can] {
                        total_solves += 1;
                        if m.verified {
                            verified_solves += 1;
                        }
                        false_certs_total += m.false_certs;
                    }

                    yield_abl_sum += (m_abl.rel_hits as f64) / (m_abl.rel_trials as f64);
                    yield_ora_sum += (m_ora.rel_hits as f64) / (m_ora.rel_trials as f64);
                    yield_exh_sum += (m_exh.rel_hits as f64) / (m_exh.rel_trials as f64);
                    yield_can_sum += (m_can.rel_hits as f64) / (m_can.rel_trials as f64);

                    ops_rho.push(m_rho.total_ops30);
                    ops_abl.push(m_abl.total_ops30);
                    ops_ora.push(m_ora.total_ops30);
                    ops_exh.push(m_exh.total_ops30);
                    ops_can.push(m_can.total_ops30);

                    wall_rho.push(m_rho.wall_us);
                    wall_abl.push(m_abl.wall_us);
                    wall_exh.push(m_exh.wall_us);
                    wall_can.push(m_can.wall_us);

                    stream_ops_rho[s_idx].push(m_rho.total_ops30);
                    stream_ops_can[s_idx].push(m_can.total_ops30);
                    stream_ops_exh[s_idx].push(m_exh.total_ops30);
                }
            }

            regime1_rows.push(Regime1CellRow {
                bits,
                d,
                p: cover.p,
                n_order: cover.n_order,
                b_sz,
                targets_per_arm: 2 * targets_per_stream,
                coset_defect_rate,
                canonical_yield_ratio_vs_ablated: yield_can_sum / yield_abl_sum,
                exhaustive_yield_ratio_vs_ablated: yield_exh_sum / yield_abl_sum,
                oracle_yield_ratio_vs_ablated: yield_ora_sum / yield_abl_sum,
                median_ops30_rho: median_u64(&ops_rho),
                median_ops30_ablated: median_u64(&ops_abl),
                median_ops30_oracle: median_u64(&ops_ora),
                median_ops30_exhaustive: median_u64(&ops_exh),
                median_ops30_canonical: median_u64(&ops_can),
                median_wall_us_rho: median_u64(&wall_rho),
                median_wall_us_ablated: median_u64(&wall_abl),
                median_wall_us_exhaustive: median_u64(&wall_exh),
                median_wall_us_canonical: median_u64(&wall_can),
                stream_a_ops30_rho: median_u64(&stream_ops_rho[0]),
                stream_ap_ops30_rho: median_u64(&stream_ops_rho[1]),
                stream_a_ops30_canonical: median_u64(&stream_ops_can[0]),
                stream_ap_ops30_canonical: median_u64(&stream_ops_can[1]),
                stream_a_ops30_exhaustive: median_u64(&stream_ops_exh[0]),
                stream_ap_ops30_exhaustive: median_u64(&stream_ops_exh[1]),
            });
        }
    }

    // Regime II: Non-split prime-order [d]_E : E -> E torsor covers (Gamma(F_p) = {O}) at 16b & 20b
    let mut regime2_rows = Vec::new();
    for &bits in regime2_rungs {
        let r_idx = bit_rungs
            .iter()
            .position(|&b| b == bits)
            .expect("regime2 rung must exist in bit_rungs");
        let b_sz = fb_sizes_b[r_idx];
        let mut p_prime = (3u64 << (bits - 2)) + 1;
        for _ in 0..100_000 {
            if is_prime_u64(p_prime) {
                break;
            }
            p_prime += 2;
        }
        assert!(is_prime_u64(p_prime), "regime2 prime search cap exceeded");
        let opc = generate_ordinary_prime_curves(p_prime, 1, seed_a ^ 0x2222_0010)[0];

        for &d in degrees_d {
            assert!(!opc.order.is_multiple_of(d as u64));
            let mut ops_rho = Vec::new();
            let mut ops_abl = Vec::new();
            let mut ops_ns = Vec::new();
            let mut trials_abl_total = 0usize;
            let mut trials_ns_total = 0usize;

            for &s_seed in &[seed_a, seed_ap] {
                let mut rng_tgt =
                    SplitMix64::new(s_seed ^ ((bits as u64) << 24) ^ ((d as u64) << 8) ^ 0x7777);
                for t_idx in 0..targets_per_stream {
                    let secret_x = 1 + rng_tgt.next_range(opc.order - 1);
                    let q_target = opc.curve.scalar_mul_raw(secret_x, opc.gen);
                    let run_seed = rng_tgt.next_u64() ^ ((t_idx as u64) << 4);

                    let m_rho = solve_cyclefree_pollard_rho_cold(
                        &opc.curve,
                        opc.gen,
                        opc.order,
                        q_target,
                        run_seed ^ 0xAA,
                    );
                    // Use identical seed `run_seed ^ 0xBB` for ablated & nonsplit [d]_E so uniform trials pair 1-to-1!
                    let m_abl = solve_cover_ablated_base_ic_cold(
                        &opc.curve,
                        opc.gen,
                        opc.order,
                        1,
                        b_sz,
                        q_target,
                        run_seed ^ 0xBB,
                    );
                    let m_ns = solve_regime2_nonsplit_mul_d_ic_cold(
                        &opc.curve,
                        opc.gen,
                        opc.order,
                        d,
                        b_sz,
                        q_target,
                        run_seed ^ 0xBB,
                    );

                    for m in [&m_rho, &m_abl, &m_ns] {
                        total_solves += 1;
                        if m.verified {
                            verified_solves += 1;
                        }
                    }
                    trials_abl_total += m_abl.rel_trials;
                    trials_ns_total += m_ns.rel_trials;

                    ops_rho.push(m_rho.total_ops30);
                    ops_abl.push(m_abl.total_ops30);
                    ops_ns.push(m_ns.total_ops30);
                }
            }

            // Also verify rational singleton fiber count == 1 on 20 points (exhaustively at 16b or via gcd(d, N) == 1)
            let d_inv = mod_inv_raw(d as u64 % opc.order, opc.order);
            let mut all_singleton = d_inv != 0;
            for k in 1..=20u64 {
                let r_pt = opc.curve.scalar_mul_raw(k, opc.gen);
                let y_pt = opc.curve.scalar_mul_raw(d_inv, r_pt);
                if opc.curve.scalar_mul_raw(d as u64, y_pt) != r_pt {
                    all_singleton = false;
                }
            }

            regime2_rows.push(Regime2CellRow {
                bits,
                d,
                p: opc.curve.p,
                n_order: opc.order,
                b_sz,
                rational_fiber_size_all_one: all_singleton,
                yield_parity_ratio_vs_ablated: (trials_abl_total as f64) / (trials_ns_total as f64),
                median_ops30_rho: median_u64(&ops_rho),
                median_ops30_ablated: median_u64(&ops_abl),
                median_ops30_nonsplit_d_ic: median_u64(&ops_ns),
            });
        }
    }

    let d2_rows: Vec<&Regime1CellRow> = regime1_rows.iter().filter(|r| r.d == 2).collect();
    let d7_rows: Vec<&Regime1CellRow> = regime1_rows.iter().filter(|r| r.d == 7).collect();
    let mean_d2_defect =
        d2_rows.iter().map(|r| r.coset_defect_rate).sum::<f64>() / (d2_rows.len() as f64);
    let mean_d7_defect =
        d7_rows.iter().map(|r| r.coset_defect_rate).sum::<f64>() / (d7_rows.len() as f64);
    let mean_d2_yield = d2_rows
        .iter()
        .map(|r| r.canonical_yield_ratio_vs_ablated)
        .sum::<f64>()
        / (d2_rows.len() as f64);
    let mean_d7_yield = d7_rows
        .iter()
        .map(|r| r.canonical_yield_ratio_vs_ablated)
        .sum::<f64>()
        / (d7_rows.len() as f64);

    let r2_parity = regime2_rows
        .iter()
        .map(|r| r.yield_parity_ratio_vs_ablated)
        .sum::<f64>()
        / (regime2_rows.len() as f64);

    let rows_20b: Vec<&Regime1CellRow> = regime1_rows.iter().filter(|r| r.bits == 20).collect();
    let rho_20: Vec<u64> = rows_20b.iter().map(|r| r.median_ops30_rho).collect();
    let abl_20: Vec<u64> = rows_20b.iter().map(|r| r.median_ops30_ablated).collect();
    let exh_20: Vec<u64> = rows_20b.iter().map(|r| r.median_ops30_exhaustive).collect();
    let can_20: Vec<u64> = rows_20b.iter().map(|r| r.median_ops30_canonical).collect();

    let med_rho_20 = median_u64(&rho_20);
    let med_abl_20 = median_u64(&abl_20);
    let med_exh_20 = median_u64(&exh_20);
    let med_can_20 = median_u64(&can_20);

    let row_20_d7 = regime1_rows
        .iter()
        .find(|r| r.bits == 20 && r.d == 7)
        .expect("20b d=7 cell exists");
    let d7_20b_ratio = (row_20_d7.median_ops30_canonical as f64) / (row_20_d7.median_ops30_rho as f64);

    Panel3Report {
        total_cold_solves: total_solves,
        verified_cold_solves: verified_solves,
        false_certificates: false_certs_total,
        corrupted_negctrl_tested: corrupted_tested,
        corrupted_negctrl_rejected: corrupted_rejected,
        orbit_sum_cancellation_tested: orbit_cancel_tested,
        orbit_sum_cancellation_confirmed: orbit_cancel_ok,
        regime1_rows,
        regime2_rows,
        mean_d2_coset_defect: mean_d2_defect,
        mean_d7_coset_defect: mean_d7_defect,
        mean_d2_canonical_yield_ratio: mean_d2_yield,
        mean_d7_canonical_yield_ratio: mean_d7_yield,
        regime2_exact_yield_parity: r2_parity,
        pooled_20b_median_ops30_rho: med_rho_20,
        pooled_20b_median_ops30_ablated: med_abl_20,
        pooled_20b_median_ops30_exhaustive: med_exh_20,
        pooled_20b_median_ops30_canonical: med_can_20,
        pooled_20b_ablated_over_rho_ops30: (med_abl_20 as f64) / (med_rho_20 as f64),
        pooled_20b_exhaustive_over_rho_ops30: (med_exh_20 as f64) / (med_rho_20 as f64),
        pooled_20b_canonical_over_rho_ops30: (med_can_20 as f64) / (med_rho_20 as f64),
        d7_20b_canonical_over_rho_ops30: d7_20b_ratio,
    }
}
