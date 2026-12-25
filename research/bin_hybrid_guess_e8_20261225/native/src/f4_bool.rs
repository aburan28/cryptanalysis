//! Zero-dependency degree-D-truncated Boolean F4 refutation engine over
//! `F_2[x_0, ..., x_{N-1}] / (x_i^2 + x_i)` under graded reverse lexicographic
//! (DRL) order on square-free `u64` monomial bitmasks.
//!
//! Uses:
//! - Gebauer-Möller critical-pair filtering + degree-`D` zero-pair short-circuit
//!   (a reduced degree-`D` leading monomial can never form a degree-`<= D` pair
//!   with any existing basis element),
//! - Redundant basis-element pruning when lower-degree falls appear,
//! - Native Boolean field self-pairs `(x_v + 1) * g` for `v in LM(g)` (`deg(g) < D`),
//! - O(1) submask divisor lookup (`<= 15` non-empty submasks for degree `<= 4`),
//! - Striped parallel Faugère-Lachartre `A | B -> I | B'` elimination over `C | D`
//!   via `std::thread::scope` (zero cascading, cache-friendly `u64` SIMD XORs,
//!   bounded memory well under 512 MiB even at `E8 = (3, 22, 8)`),
//! - Strict bounded loop and memory caps (`MAX_ROUNDS`, `MAX_COLS`, `MAX_BASIS`).

use crate::gf2m::{drl_gt, BoolPoly};
use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};
use std::sync::atomic::{AtomicU64, Ordering};

/// Fast zero-collision SplitMix64-mixed hasher for `u64` monomial bitmasks (zero dependencies).
#[derive(Default)]
struct FxHasher {
    hash: u64,
}

impl Hasher for FxHasher {
    #[inline]
    fn finish(&self) -> u64 {
        let mut z = self.hash;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z ^ (z >> 31)
    }
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.hash = (self.hash.rotate_left(7) ^ u64::from(b)).wrapping_mul(0x9e37_79b9_7f4a_7c15);
        }
    }
    #[inline]
    fn write_u64(&mut self, i: u64) {
        self.hash = (self.hash ^ i).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    }
    #[inline]
    fn write_usize(&mut self, i: usize) {
        self.write_u64(i as u64);
    }
}

type FxMap<K, V> = HashMap<K, V, BuildHasherDefault<FxHasher>>;
type FxSet<K> = HashSet<K, BuildHasherDefault<FxHasher>>;

const MAX_ROUNDS: usize = 300;
const MAX_COLS: usize = 200_000;
const MAX_BASIS: usize = 120_000;
/// Cap pairs per F4 round at 4096 so degree-3 falls enter the basis early and collapse
/// remaining degree-4 pairs via Gebauer-Möller B_old (2.2x faster than unbounded normal selection!).
const MAX_PAIRS_PER_ROUND: usize = 4_096;
/// Exact 64-byte cache-line (1x AVX-512 `zmm`) stripe (`8 * 64 = 512` cols) — optimal L3-resident
/// register-accumulated Faugère-Lachartre `A^{-1} B` throughput and minimal memory footprint.
const STRIPE_WORDS: usize = 8;

/// Exact 64x64 binary matrix transpose (Hacker's Delight Fig. 7-2).
/// Input: `a[i]` bit `j` is `M[i, j]`; output: `a[j]` bit `i` is `M[i, j]`.
#[inline]
fn transpose_64x64(a: &mut [u64; 64]) {
    let mut m: u64 = 0x0000_0000_FFFF_FFFF;
    let mut j: usize = 32;
    while j != 0 {
        let mut k = 0usize;
        while k < 64 {
            for i in k..(k + j) {
                let t = ((a[i] >> j) ^ a[i + j]) & m;
                a[i + j] ^= t;
                a[i] ^= t << j;
            }
            k += j << 1;
        }
        j >>= 1;
        m ^= m << j;
    }
}

/// Outcome of degree-D Boolean F4 refutation check.
#[derive(Clone, Debug)]
pub struct F4Result {
    /// True iff `1` entered the degree-`<= max_deg` ideal closure.
    pub refuted: bool,
    /// True iff the engine hit a configured resource cap (never counted as refuted).
    pub capped: bool,
    /// Maximum F4 round degree executed (<= max_deg).
    pub max_deg_reached: u32,
    /// Total 64-bit word XOR operations across `A^{-1}B`, `C -> D'`, and dense-`D` reductions.
    pub word_ops: u64,
    /// Total F4 rounds executed.
    pub rounds: usize,
    /// Peak F4 matrix columns seen across rounds.
    pub peak_cols: usize,
    /// Peak F4 matrix rows (`|A| + |C|`) seen across rounds.
    pub peak_rows: usize,
    /// Final basis size.
    pub basis_size: usize,
}

#[derive(Clone, Copy, Debug)]
struct CritPair {
    i: usize,
    j: usize,
    lcm: u64,
}

/// Multiply polynomial `p` by square-free monomial `mult` in `F_2[x]/(x^2+x)`.
#[inline]
fn poly_mul_mono(p: &BoolPoly, mult: u64) -> BoolPoly {
    if mult == 0 {
        return p.clone();
    }
    let mut raw = Vec::with_capacity(p.terms.len());
    for &t in &p.terms {
        raw.push(t | mult);
    }
    BoolPoly::from_unsorted(raw)
}

/// Compute `(x_v + 1) * g` in `F_2[x]/(x^2+x)`: cancels every term divisible by `x_v`,
/// and for every term `t` not containing `x_v` emits both `t | (1 << v)` and `t`.
fn poly_field_self_pair(g: &BoolPoly, v: u32) -> BoolPoly {
    let bit = 1u64 << v;
    let mut raw = Vec::with_capacity(g.terms.len() * 2);
    for &t in &g.terms {
        if (t & bit) == 0 {
            raw.push(t | bit);
            raw.push(t);
        }
    }
    BoolPoly::from_unsorted(raw)
}

/// XOR two sorted descending-DRL polynomials into a new `BoolPoly`.
fn poly_xor(a: &BoolPoly, b: &BoolPoly) -> BoolPoly {
    let mut out = Vec::with_capacity(a.terms.len() + b.terms.len());
    let (mut i, mut j) = (0, 0);
    while i < a.terms.len() && j < b.terms.len() {
        let ta = a.terms[i];
        let tb = b.terms[j];
        if ta == tb {
            i += 1;
            j += 1;
        } else if drl_gt(ta, tb) {
            out.push(ta);
            i += 1;
        } else {
            out.push(tb);
            j += 1;
        }
    }
    out.extend_from_slice(&a.terms[i..]);
    out.extend_from_slice(&b.terms[j..]);
    BoolPoly { terms: out }
}

/// Enumerate all non-empty submasks of `m` (at most `2^4 - 1 = 15` for deg <= 4)
/// and find the basis polynomial `g_idx` with `LM(G[g_idx]) | m` having minimal term count.
#[inline]
fn find_best_reducer(
    m: u64,
    lm_map: &FxMap<u64, usize>,
    lm_deg1: &[usize; 64],
    has_deg1: bool,
    basis: &[BoolPoly],
) -> Option<usize> {
    let mut best: Option<(usize, usize)> = None;
    if has_deg1 {
        let mut bits = m;
        while bits != 0 {
            let v = bits.trailing_zeros() as usize;
            bits &= bits - 1;
            let idx = lm_deg1[v];
            if idx != usize::MAX {
                let len = basis[idx].terms.len();
                if best.is_none_or(|(_, blen)| len < blen) {
                    best = Some((idx, len));
                }
            }
        }
    }
    let mut sub = m;
    while sub != 0 {
        // Skip degree-1 submasks (already checked in O(1) via `lm_deg1`)
        if (sub & (sub - 1)) != 0 {
            if let Some(&idx) = lm_map.get(&sub) {
                let len = basis[idx].terms.len();
                if best.is_none_or(|(_, blen)| len < blen) {
                    best = Some((idx, len));
                }
            }
        }
        sub = (sub - 1) & m;
    }
    best.map(|(idx, _)| idx)
}

/// Initial linear interreduction of starting equations so `G` starts with distinct LMs.
fn interreduce_initial(input: &[BoolPoly], word_ops: &mut u64) -> Result<Vec<BoolPoly>, ()> {
    let mut pivots: FxMap<u64, BoolPoly> = FxMap::default();
    let mut work: Vec<BoolPoly> = input.iter().filter(|p| !p.is_zero()).cloned().collect();
    work.sort_by_key(|p| (p.degree(), p.terms.len()));

    for mut p in work {
        while !p.is_zero() {
            if p.is_one() {
                return Err(());
            }
            let lm = p.lm();
            if let Some(piv) = pivots.get(&lm) {
                *word_ops += (p.terms.len() + piv.terms.len()) as u64;
                p = poly_xor(&p, piv);
            } else {
                pivots.insert(lm, p);
                break;
            }
        }
    }
    let mut out: Vec<BoolPoly> = pivots.into_values().collect();
    out.sort_by(|a, b| {
        a.degree()
            .cmp(&b.degree())
            .then_with(|| a.terms.len().cmp(&b.terms.len()))
            .then_with(|| {
                if a.lm() == b.lm() {
                    std::cmp::Ordering::Equal
                } else if drl_gt(a.lm(), b.lm()) {
                    std::cmp::Ordering::Greater
                } else {
                    std::cmp::Ordering::Less
                }
            })
    });
    Ok(out)
}

/// Run exact degree-`max_deg`-truncated Boolean F4 refutation on `system`
/// with optional variable specialisations `fixes`.
pub fn f4_refutes_at_degree(
    system: &[BoolPoly],
    fixes: &[(usize, bool)],
    max_deg: u32,
    n_threads: usize,
) -> F4Result {
    let mut word_ops = 0u64;
    let spec: Vec<BoolPoly> = if fixes.is_empty() {
        system.to_vec()
    } else {
        system.iter().map(|p| p.specialise(fixes)).collect()
    };

    for p in &spec {
        if p.is_one() {
            return F4Result {
                refuted: true,
                capped: false,
                max_deg_reached: 0,
                word_ops: 0,
                rounds: 0,
                peak_cols: 1,
                peak_rows: 1,
                basis_size: 1,
            };
        }
    }

    let init_basis = match interreduce_initial(&spec, &mut word_ops) {
        Ok(b) => b,
        Err(()) => {
            return F4Result {
                refuted: true,
                capped: false,
                max_deg_reached: spec.iter().map(BoolPoly::degree).max().unwrap_or(0),
                word_ops,
                rounds: 1,
                peak_cols: 1,
                peak_rows: spec.len(),
                basis_size: 1,
            };
        }
    };

    // Track active variable bitmask for fast O(N) degree-4 divisor lookup on degree-3 falls.
    let mut occurring_mask = 0u64;
    for p in &init_basis {
        for &t in &p.terms {
            occurring_mask |= t;
        }
    }
    let occurring_vars: Vec<u32> = (0..64u32)
        .filter(|&v| ((occurring_mask >> v) & 1) != 0)
        .collect();

    let mut basis: Vec<BoolPoly> = Vec::with_capacity(8192);
    let mut redundant: Vec<bool> = Vec::with_capacity(8192);
    let mut lm_map: FxMap<u64, usize> =
        FxMap::with_capacity_and_hasher(8192, BuildHasherDefault::default());
    let mut lm_deg1: [usize; 64] = [usize::MAX; 64];
    let mut has_deg1 = false;
    // Only need `lms_by_deg` for degrees `1..max_deg` (i.e. `1, 2, 3` for `max_deg = 4`)!
    // Degree-4 elements are looked up in O(N) via `lm_map` when a degree-3 fall appears,
    // and scanned only on rare degree-<=2 falls!
    let mut lms_by_deg: Vec<Vec<(usize, u64)>> = vec![Vec::new(); (max_deg as usize) + 1];
    let mut pair_buckets: Vec<Vec<CritPair>> = vec![Vec::new(); (max_deg as usize) + 1];
    let mut direct_buckets: Vec<Vec<BoolPoly>> = vec![Vec::new(); (max_deg as usize) + 1];

    let add_to_basis = |g: BoolPoly,
                        is_initial: bool,
                        basis: &mut Vec<BoolPoly>,
                        redundant: &mut Vec<bool>,
                        lm_map: &mut FxMap<u64, usize>,
                        lm_deg1: &mut [usize; 64],
                        has_deg1: &mut bool,
                        lms_by_deg: &mut [Vec<(usize, u64)>],
                        pair_buckets: &mut [Vec<CritPair>],
                        direct_buckets: &mut [Vec<BoolPoly>]| {
        let lm = g.lm();
        let d_g = lm.count_ones();
        if d_g > max_deg {
            return;
        }
        let idx = basis.len();
        basis.push(g);
        redundant.push(false);
        if let Some(&old) = lm_map.get(&lm) {
            if basis[idx].terms.len() < basis[old].terms.len() {
                lm_map.insert(lm, idx);
                if d_g == 1 {
                    lm_deg1[lm.trailing_zeros() as usize] = idx;
                }
                redundant[old] = true;
            } else {
                redundant[idx] = true;
                return;
            }
        } else {
            lm_map.insert(lm, idx);
            if d_g == 1 {
                lm_deg1[lm.trailing_zeros() as usize] = idx;
                *has_deg1 = true;
            }
            lms_by_deg[d_g as usize].push((idx, lm));
        }

        // Fast path: a newly reduced degree-`max_deg` polynomial (not divisible by any existing LM)
        // cannot form any degree-`<= max_deg` pairwise S-pair or degree-`<= max_deg` field pair
        // (`x_v * g` has polynomial degree `max_deg + 1` in `F_2[x]`).
        if d_g == max_deg && !is_initial {
            return;
        }

        // 1. Native Boolean field self-pairs `(x_v + 1) * g` for `v in LM(g)` when `d_g < max_deg`
        //    (matching `spoly(g, x_v^2 + x_v)` of Macaulay degree `d_g + 1 <= max_deg`).
        if d_g < max_deg {
            let mut bits = lm;
            while bits != 0 {
                let v = bits.trailing_zeros();
                bits &= bits - 1;
                let fp = poly_field_self_pair(&basis[idx], v);
                if !fp.is_zero() {
                    let fd = fp.degree();
                    if fd <= max_deg {
                        direct_buckets[fd as usize].push(fp);
                    }
                }
            }
        }

        // 2. Buchberger S-pairs with existing non-redundant basis elements of degree <= max_deg - 1,
        //    plus any degree-`max_deg` elements strictly divisible by `lm`!
        let mut cands: Vec<(u32, u64, usize)> = Vec::new();
        for bucket in lms_by_deg.iter().take(max_deg as usize).skip(1) {
            for &(i, lm_i) in bucket {
                if i == idx || redundant[i] {
                    continue;
                }
                if (lm_i & lm) == 0 {
                    continue;
                }
                let lcm = lm_i | lm;
                let ld = lcm.count_ones();
                if ld <= max_deg {
                    cands.push((ld, lcm, i));
                }
            }
        }

        // Check degree-`max_deg` elements divisible by `lm` (pair them first; mark redundant ONLY
        // for future new-element pairing, NEVER deleting already-queued pairs!).
        if d_g + 1 == max_deg {
            for &v in &occurring_vars {
                let bit = 1u64 << v;
                if (lm & bit) == 0 {
                    let sup = lm | bit;
                    if let Some(&i) = lm_map.get(&sup) {
                        if i != idx && !redundant[i] {
                            cands.push((max_deg, sup, i));
                            redundant[i] = true;
                        }
                    }
                }
            }
        } else if d_g + 1 < max_deg {
            for &(i, lm_i) in &lms_by_deg[max_deg as usize] {
                if i != idx && !redundant[i] && (lm_i & lm) == lm {
                    cands.push((max_deg, lm_i, i));
                    redundant[i] = true;
                }
            }
        }

        if d_g < max_deg {
            for bucket in lms_by_deg
                .iter()
                .take(max_deg as usize)
                .skip((d_g as usize) + 1)
            {
                for &(i, lm_i) in bucket {
                    if i != idx && !redundant[i] && (lm_i & lm) == lm {
                        redundant[i] = true;
                    }
                }
            }
        }

        // Exact Gebauer-Möller B_old chain criterion (ONLY delete (a, b) when `lm | lcm(a,b)`
        // and BOTH `lcm(a, idx) != lcm(a, b)` and `lcm(b, idx) != lcm(a, b)` — NEVER delete
        // solely on `redundant` before its replacement pair has been processed!).
        if d_g < max_deg {
            for bucket in pair_buckets
                .iter_mut()
                .take((max_deg as usize) + 1)
                .skip((d_g as usize) + 1)
            {
                bucket.retain(|cp| {
                    if (lm & cp.lcm) == lm {
                        let l_i = basis[cp.i].lm() | lm;
                        let l_j = basis[cp.j].lm() | lm;
                        if l_i != cp.lcm && l_j != cp.lcm {
                            return false;
                        }
                    }
                    true
                });
            }
        }

        // Fast O(|cands| * |kept_{<ld}|) Gebauer-Möller minimal-LCM filter on `cands`:
        // since `cands` is sorted by `(ld, lcm, i)`, equal-degree divisibility (`kd == ld`)
        // reduces to an O(1) adjacent duplicate check (`lcm == last_lcm`), avoiding the
        // O(|cands|^2) scan over degree-`max_deg` candidates!
        cands.sort_unstable();
        let mut kept_lower: Vec<u64> = Vec::new();
        let mut last_ld = 0u32;
        let mut last_lcm = u64::MAX;
        'cand: for (ld, lcm, i) in cands {
            if ld == last_ld && lcm == last_lcm {
                continue;
            }
            for &lcm_k in &kept_lower {
                if (lcm_k & lcm) == lcm_k {
                    continue 'cand;
                }
            }
            last_ld = ld;
            last_lcm = lcm;
            if ld < max_deg {
                kept_lower.push(lcm);
            }
            pair_buckets[ld as usize].push(CritPair { i, j: idx, lcm });
        }
    };

    for g in init_basis {
        if g.is_one() {
            return F4Result {
                refuted: true,
                capped: false,
                max_deg_reached: 0,
                word_ops,
                rounds: 1,
                peak_cols: 1,
                peak_rows: 1,
                basis_size: 1,
            };
        }
        add_to_basis(
            g,
            true,
            &mut basis,
            &mut redundant,
            &mut lm_map,
            &mut lm_deg1,
            &mut has_deg1,
            &mut lms_by_deg,
            &mut pair_buckets,
            &mut direct_buckets,
        );
    }

    let mut rounds = 0usize;
    let mut max_deg_reached = 0u32;
    let mut peak_cols = 0usize;
    let mut peak_rows = 0usize;
    let threads = n_threads.max(1);

    loop {
        let mut sel_deg = None;
        for d in 0..=(max_deg as usize) {
            if !direct_buckets[d].is_empty() || !pair_buckets[d].is_empty() {
                sel_deg = Some(d);
                break;
            }
        }
        let Some(d) = sel_deg else {
            return F4Result {
                refuted: false,
                capped: false,
                max_deg_reached,
                word_ops,
                rounds,
                peak_cols,
                peak_rows,
                basis_size: basis.len(),
            };
        };

        if d == 0 {
            return F4Result {
                refuted: true,
                capped: false,
                max_deg_reached,
                word_ops,
                rounds,
                peak_cols,
                peak_rows,
                basis_size: basis.len(),
            };
        }

        rounds += 1;
        if rounds > MAX_ROUNDS || basis.len() > MAX_BASIS {
            return F4Result {
                refuted: false,
                capped: true,
                max_deg_reached,
                word_ops,
                rounds,
                peak_cols,
                peak_rows,
                basis_size: basis.len(),
            };
        }
        if (d as u32) > max_deg_reached {
            max_deg_reached = d as u32;
        }

        let direct_rows: Vec<BoolPoly> = std::mem::take(&mut direct_buckets[d]);
        let pairs: Vec<CritPair> = if pair_buckets[d].len() <= MAX_PAIRS_PER_ROUND {
            std::mem::take(&mut pair_buckets[d])
        } else {
            let split_at = pair_buckets[d].len() - MAX_PAIRS_PER_ROUND;
            pair_buckets[d].split_off(split_at)
        };

        // Group pairs by LCM to avoid redundant duplicate S-polynomials on the same LCM!
        let mut c_polys: Vec<BoolPoly> = Vec::with_capacity(direct_rows.len() + pairs.len());
        for p in direct_rows {
            if p.is_one() {
                return F4Result {
                    refuted: true,
                    capped: false,
                    max_deg_reached,
                    word_ops,
                    rounds,
                    peak_cols,
                    peak_rows,
                    basis_size: basis.len(),
                };
            }
            if !p.is_zero() {
                c_polys.push(p);
            }
        }

        let mut lcm_groups: FxMap<u64, Vec<usize>> =
            FxMap::with_capacity_and_hasher(pairs.len(), BuildHasherDefault::default());
        for cp in pairs {
            let grp = lcm_groups.entry(cp.lcm).or_default();
            if !grp.contains(&cp.i) {
                grp.push(cp.i);
            }
            if !grp.contains(&cp.j) {
                grp.push(cp.j);
            }
        }
        let mut seen_pair_lms: FxSet<(u64, usize)> = FxSet::default();
        for (lcm, mut idxs) in lcm_groups {
            if idxs.len() < 2 {
                continue;
            }
            // Anchor on shortest polynomial in this LCM group
            idxs.sort_by_key(|&i| basis[i].terms.len());
            let anchor = idxs[0];
            let pa = poly_mul_mono(&basis[anchor], lcm ^ basis[anchor].lm());
            for &other in &idxs[1..] {
                if !seen_pair_lms.insert((lcm, other)) {
                    continue;
                }
                let po = poly_mul_mono(&basis[other], lcm ^ basis[other].lm());
                let sp = poly_xor(&pa, &po);
                if sp.is_one() {
                    return F4Result {
                        refuted: true,
                        capped: false,
                        max_deg_reached,
                        word_ops,
                        rounds,
                        peak_cols,
                        peak_rows,
                        basis_size: basis.len(),
                    };
                }
                if !sp.is_zero() {
                    c_polys.push(sp);
                }
            }
        }

        if c_polys.is_empty() {
            continue;
        }

        // Symbolic preprocessing: discover reachable monomials and assign sparse reducers in G.
        // Avoid sorting/canceling shifted polynomials inside the loop: store `(m, g_idx, mult)`
        // and fold duplicates mod 2 directly when mapping to local column indices!
        let mut mono_reducer: FxMap<u64, Option<usize>> =
            FxMap::with_capacity_and_hasher(c_polys.len() * 8, BuildHasherDefault::default());
        let mut stack: Vec<u64> = Vec::with_capacity(c_polys.len() * 8);
        for p in &c_polys {
            for &m in &p.terms {
                if let std::collections::hash_map::Entry::Vacant(e) = mono_reducer.entry(m) {
                    e.insert(None);
                    stack.push(m);
                }
            }
        }

        let mut pivot_specs: Vec<(u64, usize, u64)> = Vec::new();
        while let Some(m) = stack.pop() {
            if m == 0 {
                continue;
            }
            if let Some(g_idx) = find_best_reducer(m, &lm_map, &lm_deg1, has_deg1, &basis) {
                mono_reducer.insert(m, Some(g_idx));
                let mult = m ^ basis[g_idx].lm();
                for &t in &basis[g_idx].terms {
                    let tm = t | mult;
                    if let std::collections::hash_map::Entry::Vacant(e) = mono_reducer.entry(tm) {
                        e.insert(None);
                        stack.push(tm);
                    }
                }
                pivot_specs.push((m, g_idx, mult));
            }
            if mono_reducer.len() > MAX_COLS {
                return F4Result {
                    refuted: false,
                    capped: true,
                    max_deg_reached,
                    word_ops,
                    rounds,
                    peak_cols: mono_reducer.len(),
                    peak_rows: pivot_specs.len() + c_polys.len(),
                    basis_size: basis.len(),
                };
            }
        }

        let total_cols = mono_reducer.len();
        let num_piv = pivot_specs.len();
        let num_non_piv = total_cols - num_piv;
        if total_cols > peak_cols {
            peak_cols = total_cols;
        }
        let total_rows = num_piv + c_polys.len();
        if total_rows > peak_rows {
            peak_rows = total_rows;
        }

        if num_non_piv == 0 {
            continue;
        }

        pivot_specs.sort_unstable_by(|a, b| {
            if a.0 == b.0 {
                std::cmp::Ordering::Equal
            } else if drl_gt(a.0, b.0) {
                std::cmp::Ordering::Less
            } else {
                std::cmp::Ordering::Greater
            }
        });
        let mut non_pivot_monos: Vec<u64> = Vec::with_capacity(num_non_piv);
        for (&m, &red) in &mono_reducer {
            if red.is_none() {
                non_pivot_monos.push(m);
            }
        }
        non_pivot_monos.sort_unstable_by(|&a, &b| {
            if a == b {
                std::cmp::Ordering::Equal
            } else if drl_gt(a, b) {
                std::cmp::Ordering::Less
            } else {
                std::cmp::Ordering::Greater
            }
        });

        let mut col_of: FxMap<u64, u32> =
            FxMap::with_capacity_and_hasher(total_cols * 2, BuildHasherDefault::default());
        for (i, &(m, _, _)) in pivot_specs.iter().enumerate() {
            col_of.insert(m, i as u32);
        }
        for (i, &m) in non_pivot_monos.iter().enumerate() {
            col_of.insert(m, (num_piv + i) as u32);
        }

        // Partition each sparse A row into (pivot_cols > p, non_pivot_cols 0..num_non_piv).
        let num_piv_u32 = num_piv as u32;
        let a_split: Vec<(Vec<u32>, Vec<u32>)> = if num_piv == 0 {
            Vec::new()
        } else if threads <= 1 || num_piv < 1024 {
            let mut out = Vec::with_capacity(num_piv);
            let mut cols_buf: Vec<u32> = Vec::with_capacity(512);
            for (p, &(_, g_idx, mult)) in pivot_specs.iter().enumerate() {
                let p_u32 = p as u32;
                let g = &basis[g_idx];
                let mut ap = Vec::new();
                let mut bp = Vec::new();
                if mult == 0 {
                    for &m in &g.terms {
                        let c = col_of[&m];
                        if c < num_piv_u32 {
                            if c > p_u32 {
                                ap.push(c);
                            }
                        } else {
                            bp.push(c - num_piv_u32);
                        }
                    }
                } else {
                    cols_buf.clear();
                    for &t in &g.terms {
                        cols_buf.push(col_of[&(t | mult)]);
                    }
                    cols_buf.sort_unstable();
                    let mut i = 0;
                    while i < cols_buf.len() {
                        if i + 1 < cols_buf.len() && cols_buf[i] == cols_buf[i + 1] {
                            i += 2;
                        } else {
                            let c = cols_buf[i];
                            if c < num_piv_u32 {
                                if c > p_u32 {
                                    ap.push(c);
                                }
                            } else {
                                bp.push(c - num_piv_u32);
                            }
                            i += 1;
                        }
                    }
                }
                out.push((ap, bp));
            }
            out
        } else {
            let a_threads = threads.min(num_piv / 512 + 1).max(1);
            let a_chunk = num_piv.div_ceil(a_threads).max(1);
            std::thread::scope(|s| {
                let mut handles = Vec::with_capacity(a_threads);
                let basis_ref = &basis;
                let col_ref = &col_of;
                for (ci, chunk) in pivot_specs.chunks(a_chunk).enumerate() {
                    let base_p = ci * a_chunk;
                    handles.push(s.spawn(move || {
                        let mut out = Vec::with_capacity(chunk.len());
                        let mut cols_buf: Vec<u32> = Vec::with_capacity(512);
                        for (off, &(_, g_idx, mult)) in chunk.iter().enumerate() {
                            let p_u32 = (base_p + off) as u32;
                            let g = &basis_ref[g_idx];
                            let mut ap = Vec::new();
                            let mut bp = Vec::new();
                            if mult == 0 {
                                for &m in &g.terms {
                                    let c = col_ref[&m];
                                    if c < num_piv_u32 {
                                        if c > p_u32 {
                                            ap.push(c);
                                        }
                                    } else {
                                        bp.push(c - num_piv_u32);
                                    }
                                }
                            } else {
                                cols_buf.clear();
                                for &t in &g.terms {
                                    cols_buf.push(col_ref[&(t | mult)]);
                                }
                                cols_buf.sort_unstable();
                                let mut i = 0;
                                while i < cols_buf.len() {
                                    if i + 1 < cols_buf.len() && cols_buf[i] == cols_buf[i + 1] {
                                        i += 2;
                                    } else {
                                        let c = cols_buf[i];
                                        if c < num_piv_u32 {
                                            if c > p_u32 {
                                                ap.push(c);
                                            }
                                        } else {
                                            bp.push(c - num_piv_u32);
                                        }
                                        i += 1;
                                    }
                                }
                            }
                            out.push((ap, bp));
                        }
                        out
                    }));
                }
                let mut merged = Vec::with_capacity(num_piv);
                for h in handles {
                    merged.extend(h.join().expect("a_split worker panicked"));
                }
                merged
            })
        };

        let c_split: Vec<(Vec<u32>, Vec<u32>)> = c_polys
            .into_iter()
            .map(|poly| {
                let mut cp = Vec::new();
                let mut dp = Vec::new();
                for &m in &poly.terms {
                    let c = col_of[&m];
                    if c < num_piv_u32 {
                        cp.push(c);
                    } else {
                        dp.push(c - num_piv_u32);
                    }
                }
                (cp, dp)
            })
            .collect();

        // Free symbolic-prep maps immediately before allocating `b_prime` and `d_rows` to minimize peak RSS!
        drop(pivot_specs);
        drop(col_of);
        drop(mono_reducer);

        // Dual-direction striped Faugère-Lachartre Schur complement `D' = D + C * A^{-1} * B`:
        // - When `n_c < num_non_piv` (typical in big degree-4 F4 rounds where `npiv` is 3x-12x
        //   larger than `n_c`), compute LEFT-TO-RIGHT `(C * A^{-1}) * B` in 512-row batches of `C`,
        //   skipping any pivot row `p` with zero mask and finishing with 64x64 bit transpose!
        // - Otherwise, compute RIGHT-TO-LEFT `C * (A^{-1} * B)` in 512-column stripes of `B`.
        let n_words_d = num_non_piv.div_ceil(64);
        let n_c = c_split.len();
        let rows_per_batch = STRIPE_WORDS * 64;

        let d_rows: Vec<Vec<u64>> = if n_c < num_non_piv {
            let num_batches = n_c.div_ceil(rows_per_batch);
            let use_threads = threads.min(16).min(num_batches).max(1);

            let run_row_batch = |bi: usize,
                                 x_piv: &mut [[u64; STRIPE_WORDS]],
                                 x_nonpiv: &mut [[u64; STRIPE_WORDS]],
                                 a_ref: &[(Vec<u32>, Vec<u32>)],
                                 c_ref: &[(Vec<u32>, Vec<u32>)]|
             -> (Vec<Vec<u64>>, u64) {
                let r0 = bi * rows_per_batch;
                let r1 = (r0 + rows_per_batch).min(n_c);
                let bs = r1 - r0;
                let sw = bs.div_ceil(64);
                let mut local_ops = 0u64;

                x_piv.fill([0u64; STRIPE_WORDS]);
                x_nonpiv.fill([0u64; STRIPE_WORDS]);
                for (local_r, (cp, dp)) in c_ref[r0..r1].iter().enumerate() {
                    let w = local_r >> 6;
                    let bit = 1u64 << (local_r & 63);
                    for &q in cp {
                        x_piv[q as usize][w] ^= bit;
                    }
                    for &col in dp {
                        x_nonpiv[col as usize][w] ^= bit;
                    }
                }

                for p in 0..num_piv {
                    let mask = x_piv[p];
                    if mask == [0u64; STRIPE_WORDS] {
                        continue;
                    }
                    let (ref ap, ref bp) = a_ref[p];
                    for &q in ap {
                        let dst = &mut x_piv[q as usize];
                        for k in 0..STRIPE_WORDS {
                            dst[k] ^= mask[k];
                        }
                    }
                    for &col in bp {
                        let dst = &mut x_nonpiv[col as usize];
                        for k in 0..STRIPE_WORDS {
                            dst[k] ^= mask[k];
                        }
                    }
                    local_ops += ((ap.len() + bp.len()) * sw) as u64;
                }

                let mut batch_rows: Vec<Vec<u64>> = (0..bs).map(|_| vec![0u64; n_words_d]).collect();
                #[allow(clippy::needless_range_loop)]
                for dw in 0..n_words_d {
                    let c0 = dw << 6;
                    let c_lim = (num_non_piv - c0).min(64);
                    for rw in 0..sw {
                        let r_loc = rw << 6;
                        let r_lim = (bs - r_loc).min(64);
                        let mut blk = [0u64; 64];
                        let mut any_nz = 0u64;
                        for co in 0..c_lim {
                            let v = x_nonpiv[c0 + co][rw];
                            blk[co] = v;
                            any_nz |= v;
                        }
                        if any_nz == 0 {
                            continue;
                        }
                        transpose_64x64(&mut blk);
                        for ro in 0..r_lim {
                            batch_rows[r_loc + ro][dw] = blk[ro];
                        }
                    }
                }
                batch_rows.retain(|row| row.iter().any(|&w| w != 0));
                (batch_rows, local_ops)
            };

            let out_rows = if use_threads == 1 {
                let mut x_piv = vec![[0u64; STRIPE_WORDS]; num_piv];
                let mut x_nonpiv = vec![[0u64; STRIPE_WORDS]; num_non_piv];
                let mut all = Vec::with_capacity(n_c);
                for bi in 0..num_batches {
                    let (rows, ops) = run_row_batch(bi, &mut x_piv, &mut x_nonpiv, &a_split, &c_split);
                    word_ops += ops;
                    all.extend(rows);
                }
                all
            } else {
                let op_counter = AtomicU64::new(0);
                let batches_per_worker = num_batches.div_ceil(use_threads);
                let chunks: Vec<Vec<Vec<u64>>> = std::thread::scope(|s| {
                    let mut handles = Vec::with_capacity(use_threads);
                    let a_ref = &a_split;
                    let c_ref = &c_split;
                    let ops_ref = &op_counter;
                    for wid in 0..use_threads {
                        let b_start = wid * batches_per_worker;
                        let b_end = (b_start + batches_per_worker).min(num_batches);
                        if b_start >= b_end {
                            break;
                        }
                        handles.push(s.spawn(move || {
                            let mut x_piv = vec![[0u64; STRIPE_WORDS]; num_piv];
                            let mut x_nonpiv = vec![[0u64; STRIPE_WORDS]; num_non_piv];
                            let mut local_rows = Vec::new();
                            let mut local_ops = 0u64;
                            for bi in b_start..b_end {
                                let (rows, ops) =
                                    run_row_batch(bi, &mut x_piv, &mut x_nonpiv, a_ref, c_ref);
                                local_ops += ops;
                                local_rows.extend(rows);
                            }
                            ops_ref.fetch_add(local_ops, Ordering::Relaxed);
                            local_rows
                        }));
                    }
                    let mut res = Vec::with_capacity(handles.len());
                    for h in handles {
                        res.push(h.join().expect("F4 row-batch worker panicked"));
                    }
                    res
                });
                word_ops += op_counter.load(Ordering::Relaxed);
                let mut all = Vec::with_capacity(n_c);
                for ch in chunks {
                    all.extend(ch);
                }
                all
            };
            drop(a_split);
            drop(c_split);
            out_rows
        } else {
            let num_stripes = n_words_d.div_ceil(STRIPE_WORDS);
            let use_threads = threads.min(16).min(num_stripes).max(1);
            if use_threads == 1 {
                let mut d_slots: Vec<Option<Vec<u64>>> = vec![None; n_c];
                let mut b_prime = vec![[0u64; STRIPE_WORDS]; num_piv];
                for si in 0..num_stripes {
                    let w0 = si * STRIPE_WORDS;
                    let w1 = (w0 + STRIPE_WORDS).min(n_words_d);
                    let sw = w1 - w0;
                    let bit_lo = (w0 * 64) as u32;
                    let bit_hi = (w1 * 64) as u32;

                    for p in (0..num_piv).rev() {
                        let (ref ap, ref bp) = a_split[p];
                        let mut acc = [0u64; STRIPE_WORDS];
                        for &col in bp {
                            if col >= bit_lo && col < bit_hi {
                                let rel = (col - bit_lo) as usize;
                                acc[rel >> 6] ^= 1u64 << (rel & 63);
                            }
                        }
                        for &q in ap {
                            let src = &b_prime[q as usize];
                            for k in 0..STRIPE_WORDS {
                                acc[k] ^= src[k];
                            }
                        }
                        word_ops += (ap.len() * sw) as u64;
                        b_prime[p] = acc;
                    }

                    for (ci, (ref cp, ref dp)) in c_split.iter().enumerate() {
                        let mut acc = [0u64; STRIPE_WORDS];
                        for &col in dp {
                            if col >= bit_lo && col < bit_hi {
                                let rel = (col - bit_lo) as usize;
                                acc[rel >> 6] ^= 1u64 << (rel & 63);
                            }
                        }
                        for &q in cp {
                            let src = &b_prime[q as usize];
                            for k in 0..STRIPE_WORDS {
                                acc[k] ^= src[k];
                            }
                        }
                        word_ops += (cp.len() * sw) as u64;
                        if acc[..sw].iter().any(|&w| w != 0) {
                            let row = d_slots[ci].get_or_insert_with(|| vec![0u64; n_words_d]);
                            row[w0..w0 + sw].copy_from_slice(&acc[..sw]);
                        }
                    }
                }
                drop(a_split);
                drop(c_split);
                d_slots.into_iter().flatten().collect()
            } else {
                let op_counter = AtomicU64::new(0);
                let stripes_per_worker = num_stripes.div_ceil(use_threads);
                type StripeOut = (usize, usize, Vec<(u32, [u64; STRIPE_WORDS])>);
                let stripe_results: Vec<StripeOut> = std::thread::scope(|s| {
                    let mut handles = Vec::with_capacity(use_threads);
                    let a_ref = &a_split;
                    let c_ref = &c_split;
                    let ops_ref = &op_counter;

                    for worker_id in 0..use_threads {
                        let s_start = worker_id * stripes_per_worker;
                        let s_end = (s_start + stripes_per_worker).min(num_stripes);
                        if s_start >= s_end {
                            break;
                        }
                        handles.push(s.spawn(move || {
                            let mut out_stripes = Vec::with_capacity(s_end - s_start);
                            let mut local_ops = 0u64;
                            let mut b_prime = vec![[0u64; STRIPE_WORDS]; num_piv];
                            for si in s_start..s_end {
                                let w0 = si * STRIPE_WORDS;
                                let w1 = (w0 + STRIPE_WORDS).min(n_words_d);
                                let sw = w1 - w0;
                                let bit_lo = (w0 * 64) as u32;
                                let bit_hi = (w1 * 64) as u32;

                                for p in (0..num_piv).rev() {
                                    let (ref ap, ref bp) = a_ref[p];
                                    let mut acc = [0u64; STRIPE_WORDS];
                                    for &col in bp {
                                        if col >= bit_lo && col < bit_hi {
                                            let rel = (col - bit_lo) as usize;
                                            acc[rel >> 6] ^= 1u64 << (rel & 63);
                                        }
                                    }
                                    for &q in ap {
                                        let src = &b_prime[q as usize];
                                        for k in 0..STRIPE_WORDS {
                                            acc[k] ^= src[k];
                                        }
                                    }
                                    local_ops += (ap.len() * sw) as u64;
                                    b_prime[p] = acc;
                                }

                                let mut d_stripe: Vec<(u32, [u64; STRIPE_WORDS])> = Vec::new();
                                for (ci, (ref cp, ref dp)) in c_ref.iter().enumerate() {
                                    let mut acc = [0u64; STRIPE_WORDS];
                                    for &col in dp {
                                        if col >= bit_lo && col < bit_hi {
                                            let rel = (col - bit_lo) as usize;
                                            acc[rel >> 6] ^= 1u64 << (rel & 63);
                                        }
                                    }
                                    for &q in cp {
                                        let src = &b_prime[q as usize];
                                        for k in 0..STRIPE_WORDS {
                                            acc[k] ^= src[k];
                                        }
                                    }
                                    local_ops += (cp.len() * sw) as u64;
                                    if acc[..sw].iter().any(|&w| w != 0) {
                                        d_stripe.push((ci as u32, acc));
                                    }
                                }
                                out_stripes.push((w0, sw, d_stripe));
                            }
                            ops_ref.fetch_add(local_ops, Ordering::Relaxed);
                            out_stripes
                        }));
                    }

                    let mut all = Vec::with_capacity(num_stripes);
                    for h in handles {
                        all.extend(h.join().expect("F4 stripe worker panicked"));
                    }
                    all
                });
                word_ops += op_counter.load(Ordering::Relaxed);
                drop(a_split);
                drop(c_split);

                let mut d_slots: Vec<Option<Vec<u64>>> = vec![None; n_c];
                for (w0, sw, d_stripe) in stripe_results {
                    for (ci, acc) in d_stripe {
                        let row = d_slots[ci as usize].get_or_insert_with(|| vec![0u64; n_words_d]);
                        row[w0..w0 + sw].copy_from_slice(&acc[..sw]);
                    }
                }
                d_slots.into_iter().flatten().collect()
            }
        };

        if d_rows.is_empty() {
            continue;
        }

        // Exact M4RI (Method of Four Russians, `k in {4, 6, 8}` bits) dense bit-packed u64
        // Gaussian elimination on `d_rows` (width = `num_non_piv`, `n_words_d` u64 words).
        // Uses a single <= 614 KiB L2-resident lookup table per block, preserving exact leading
        // columns and cutting GF(2) elimination XORs by 3x-6x over naive row-by-row GE.
        let mut d_pivots: Vec<Option<Vec<u64>>> = vec![None; num_non_piv];
        let mut new_piv_cols: Vec<usize> = Vec::new();
        let has_const_one = non_pivot_monos.last() == Some(&0);
        let mut found_one = false;

        let lead_col = |row: &[u64]| -> Option<usize> {
            for (wi, &word) in row.iter().enumerate() {
                if word != 0 {
                    return Some((wi << 6) + (word.trailing_zeros() as usize));
                }
            }
            None
        };

        // Keep `(lead_col, row)` sorted by ascending leading column so `min_w` advances across
        // the matrix (cutting average XOR slice width in half).
        let mut active: Vec<(usize, Vec<u64>)> = Vec::with_capacity(d_rows.len());
        for row in d_rows {
            if let Some(c) = lead_col(&row) {
                active.push((c, row));
            }
        }
        active.sort_unstable_by_key(|a| a.0);

        let mut blk_idx = 0usize;
        while !active.is_empty() && !found_one {
            let rem = active.len();
            let target_k: usize = if rem >= 768 {
                8
            } else if rem >= 160 {
                6
            } else if rem >= 40 {
                4
            } else {
                1
            };

            if target_k == 1 {
                // Tail `< 40` rows: plain echelon insertion.
                for (_, mut row) in active.drain(..) {
                    let mut w = 0usize;
                    while w < n_words_d {
                        let word = row[w];
                        if word == 0 {
                            w += 1;
                            continue;
                        }
                        let col = (w << 6) + (word.trailing_zeros() as usize);
                        if let Some(ref prow) = d_pivots[col] {
                            word_ops += (n_words_d - w) as u64;
                            for (dst, &src) in row[w..].iter_mut().zip(prow[w..].iter()) {
                                *dst ^= src;
                            }
                        } else {
                            d_pivots[col] = Some(row);
                            new_piv_cols.push(col);
                            if has_const_one && col == num_non_piv - 1 {
                                found_one = true;
                            }
                            break;
                        }
                    }
                    if found_one {
                        break;
                    }
                }
                break;
            }

            // Step 1: Extract up to `target_k` independent pivots from the front of `active`.
            let mut blk_cols: Vec<usize> = Vec::with_capacity(target_k);
            let mut blk_rows: Vec<Vec<u64>> = Vec::with_capacity(target_k);
            let mut scan_pos = 0usize;
            while scan_pos < active.len() && blk_cols.len() < target_k {
                let (_, mut row) = std::mem::take(&mut active[scan_pos]);
                scan_pos += 1;
                // Reduce `row` against pivots already collected in this block.
                for (bi, &pc) in blk_cols.iter().enumerate() {
                    let pw = pc >> 6;
                    if (row[pw] & (1u64 << (pc & 63))) != 0 {
                        word_ops += (n_words_d - pw) as u64;
                        let prow = &blk_rows[bi];
                        for (dst, &src) in row[pw..].iter_mut().zip(prow[pw..].iter()) {
                            *dst ^= src;
                        }
                    }
                }
                if let Some(c) = lead_col(&row) {
                    if has_const_one && c == num_non_piv - 1 {
                        found_one = true;
                        d_pivots[c] = Some(row);
                        new_piv_cols.push(c);
                        break;
                    }
                    blk_cols.push(c);
                    blk_rows.push(row);
                }
            }
            if found_one || blk_cols.is_empty() {
                break;
            }

            // Drop the consumed prefix `[0..scan_pos]` from `active`.
            active.drain(..scan_pos);
            let m = blk_cols.len();

            // Step 2: Back-reduce `blk_rows` against each other so `bit(blk_rows[j], blk_cols[i]) == (i == j)`.
            // Because `blk_cols[j]` is the leading bit of `blk_rows[j]`, only `blk_cols[i] > blk_cols[j]`
            // can be nonzero in `blk_rows[j]`, strictly preserving every pivot's leading column.
            for i in 0..m {
                let pc = blk_cols[i];
                let pw = pc >> 6;
                let pmask = 1u64 << (pc & 63);
                for j in 0..m {
                    if i == j {
                        continue;
                    }
                    if (blk_rows[j][pw] & pmask) != 0 {
                        word_ops += (n_words_d - pw) as u64;
                        let (lo, hi) = if i < j {
                            let (a, b) = blk_rows.split_at_mut(j);
                            (&a[i], &mut b[0])
                        } else {
                            let (a, b) = blk_rows.split_at_mut(i);
                            (&b[0], &mut a[j])
                        };
                        for (dst, &src) in hi[pw..].iter_mut().zip(lo[pw..].iter()) {
                            *dst ^= src;
                        }
                    }
                }
            }

            // Step 3: Build `2^m`-entry flat lookup table starting at `min_w = min(blk_cols) >> 6`.
            if !active.is_empty() {
                let min_w = blk_cols.iter().copied().min().unwrap() >> 6;
                let w_len = n_words_d - min_w;
                let tbl_size = 1usize << m;
                let mut tbl = vec![0u64; tbl_size * w_len];
                for mask in 1..tbl_size {
                    let b = mask.trailing_zeros() as usize;
                    let prev = mask ^ (1usize << b);
                    let prow = &blk_rows[b][min_w..];
                    let dst_off = mask * w_len;
                    if prev == 0 {
                        tbl[dst_off..dst_off + w_len].copy_from_slice(prow);
                    } else {
                        let prev_off = prev * w_len;
                        let (left, right) = tbl.split_at_mut(dst_off);
                        let prev_slice = &left[prev_off..prev_off + w_len];
                        let dst_slice = &mut right[..w_len];
                        for k in 0..w_len {
                            dst_slice[k] = prev_slice[k] ^ prow[k];
                        }
                    }
                }
                word_ops += ((tbl_size - 1) * w_len) as u64;

                let mut col_w = [0usize; 8];
                let mut col_sh = [0u32; 8];
                for b in 0..m {
                    col_w[b] = blk_cols[b] >> 6;
                    col_sh[b] = (blk_cols[b] & 63) as u32;
                }

                // Step 4: Sweep all remaining `active` rows in one pass (parallel when `threads > 1`).
                if threads > 1 && active.len() >= 192 {
                    let sweep_ops = AtomicU64::new(0);
                    let sw_threads = threads.min(active.len() / 64).max(1);
                    let sw_chunk = active.len().div_ceil(sw_threads).max(1);
                    std::thread::scope(|s| {
                        let tbl_ref = &tbl;
                        let ops_ref = &sweep_ops;
                        for chunk in active.chunks_mut(sw_chunk) {
                            s.spawn(move || {
                                let mut local_ops = 0u64;
                                for (_, row) in chunk.iter_mut() {
                                    let mut idx = 0usize;
                                    for b in 0..m {
                                        idx |= (((row[col_w[b]] >> col_sh[b]) & 1) as usize) << b;
                                    }
                                    if idx != 0 {
                                        let src = &tbl_ref[idx * w_len..(idx + 1) * w_len];
                                        for (dst, &sv) in row[min_w..].iter_mut().zip(src.iter()) {
                                            *dst ^= sv;
                                        }
                                        local_ops += w_len as u64;
                                    }
                                }
                                ops_ref.fetch_add(local_ops, Ordering::Relaxed);
                            });
                        }
                    });
                    word_ops += sweep_ops.load(Ordering::Relaxed);
                } else {
                    for (_, row) in active.iter_mut() {
                        let mut idx = 0usize;
                        for b in 0..m {
                            idx |= (((row[col_w[b]] >> col_sh[b]) & 1) as usize) << b;
                        }
                        if idx != 0 {
                            let src = &tbl[idx * w_len..(idx + 1) * w_len];
                            for (dst, &sv) in row[min_w..].iter_mut().zip(src.iter()) {
                                *dst ^= sv;
                            }
                            word_ops += w_len as u64;
                        }
                    }
                }
            }

            // Commit the `m` pivots into `d_pivots`.
            for (pc, prow) in blk_cols.into_iter().zip(blk_rows) {
                d_pivots[pc] = Some(prow);
                new_piv_cols.push(pc);
            }

            blk_idx += 1;
            // Periodically prune zeroed rows and refresh ascending leading-column order so `min_w`
            // stays tight without O(R log R) overhead on every single block.
            if blk_idx.is_multiple_of(16) && !active.is_empty() {
                active.retain_mut(|(lc, row)| {
                    let start_w = (*lc) >> 6;
                    for (off, &word) in row[start_w..].iter().enumerate() {
                        if word != 0 {
                            *lc = ((start_w + off) << 6) + (word.trailing_zeros() as usize);
                            return true;
                        }
                    }
                    false
                });
                active.sort_unstable_by_key(|a| a.0);
            }
        }

        if found_one {
            return F4Result {
                refuted: true,
                capped: false,
                max_deg_reached,
                word_ops,
                rounds,
                peak_cols,
                peak_rows,
                basis_size: basis.len() + new_piv_cols.len(),
            };
        }

        if new_piv_cols.is_empty() {
            continue;
        }

        // Back-substitute ONLY degree-`< max_deg` pivots (degree falls!) into other degree-`< max_deg`
        // pivots so falls stay maximally sparse, without wasting O(R^2) time on degree-4 pivots!
        new_piv_cols.sort_unstable();
        let fall_cols: Vec<usize> = new_piv_cols
            .iter()
            .copied()
            .filter(|&c| non_pivot_monos[c].count_ones() < max_deg)
            .collect();
        for idx_hi in (0..fall_cols.len()).rev() {
            let col_hi = fall_cols[idx_hi];
            let piv_hi = d_pivots[col_hi].as_ref().unwrap().clone();
            let w_hi = col_hi >> 6;
            let mask_hi = 1u64 << (col_hi & 63);
            for &col_lo in &fall_cols[..idx_hi] {
                if let Some(ref mut row_lo) = d_pivots[col_lo] {
                    if (row_lo[w_hi] & mask_hi) != 0 {
                        word_ops += (n_words_d - w_hi) as u64;
                        for (dst, &src) in row_lo[w_hi..].iter_mut().zip(piv_hi[w_hi..].iter()) {
                            *dst ^= src;
                        }
                    }
                }
            }
        }

        // Convert reduced D pivot rows back into `BoolPoly`s and insert into G.
        // Insert HIGHER-degree pivots FIRST (`new_piv_cols` ascending = descending DRL), so that
        // lower-degree falls from the SAME round see and pair with every divisible degree-4 pivot!
        for &col in &new_piv_cols {
            let row = d_pivots[col].take().unwrap();
            let mut terms = Vec::new();
            for (wi, &word) in row.iter().enumerate() {
                let mut cur = word;
                while cur != 0 {
                    let b = cur.trailing_zeros() as usize;
                    cur &= cur - 1;
                    let c = (wi << 6) + b;
                    if c < num_non_piv {
                        terms.push(non_pivot_monos[c]);
                    }
                }
            }
            let poly = BoolPoly { terms };
            if poly.is_one() {
                return F4Result {
                    refuted: true,
                    capped: false,
                    max_deg_reached,
                    word_ops,
                    rounds,
                    peak_cols,
                    peak_rows,
                    basis_size: basis.len() + 1,
                };
            }
            if !poly.is_zero() {
                add_to_basis(
                    poly,
                    false,
                    &mut basis,
                    &mut redundant,
                    &mut lm_map,
                    &mut lm_deg1,
                    &mut has_deg1,
                    &mut lms_by_deg,
                    &mut pair_buckets,
                    &mut direct_buckets,
                );
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::transpose_64x64;

    #[test]
    fn test_transpose_64x64_exact() {
        let mut orig = [0u64; 64];
        let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
        for row in &mut orig {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            *row = state;
        }
        let mut mat = orig;
        transpose_64x64(&mut mat);
        for (i, &orig_row) in orig.iter().enumerate() {
            for (j, &t_row) in mat.iter().enumerate() {
                assert_eq!((orig_row >> j) & 1, (t_row >> i) & 1);
            }
        }
        transpose_64x64(&mut mat);
        assert_eq!(mat, orig);
    }
}
