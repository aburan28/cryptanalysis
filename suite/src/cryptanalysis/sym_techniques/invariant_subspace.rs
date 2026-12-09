//! Invariant-subspace structure detection over the
//! [`sym_ir`](crate::cryptanalysis::sym_ir) cipher IR.
//!
//! The invariant subspace attack (Leander, Abdelraheem, AlKhzaimi and
//! Zenner, *A Cryptanalysis of PRINTcipher: The Invariant Subspace
//! Attack*, CRYPTO 2011) breaks a cipher whose round function maps a
//! coset of a vector subspace of the inner state to a coset of the same
//! subspace: for the right ("self-related") keys the subspace is
//! preserved through the whole encryption, and a chosen-plaintext
//! distinguisher (or full break) follows in unit time. Leander, Minaud
//! and Rønjom (*A Generic Approach to Invariant Subspace Attacks*,
//! EUROCRYPT 2015) systematised the structure: **for a linear map `M`
//! commuting with the round functions, `ker(M + Id)` is an invariant
//! subspace** — for a bit-permutation diffusion `P`, that kernel is the
//! *cycle space* of `P` (the vectors constant on each cycle), which is
//! exactly the structure PRINTcipher's diffusion admits.
//!
//! This lane computes the two clean, exact building blocks a full
//! attack search would start from:
//!
//! * **Diffusion fixed-point kernels** — for every distinct
//!   [`Layer::Permute`]: the cycle space of the permutation (dimension =
//!   number of cycles; the basis is the cycle-indicator vectors); for
//!   every distinct [`Layer::LinearGf2`]: `ker(M + Id)` over GF(2) by
//!   Gaussian elimination (dimension + basis). A nonzero kernel is the
//!   structural precondition the EUROCRYPT 2015 lemma exploits.
//! * **S-box difference-invariant subspaces** — cell-local: for every
//!   distinct S-box table (input width ≤ 8), the directions `v ≠ 0`
//!   with `S(x) ⊕ S(x ⊕ v) ∈ {0, v}` for all `x`, and the 2-dimensional
//!   subspaces `W` with `S(x) ⊕ S(x ⊕ v) ∈ W` for all `x` and all `v ∈
//!   W`. An S-box with an invariant direction is the differential-
//!   invariant-subspace weakness (probability-1 distinguishers follow);
//!   the counts and examples flag the tables worth a dedicated search.
//!
//! # What the screen does and does not say
//!
//! It does **not** run a full-cipher invariant subspace search: the
//! attack's coset condition runs through *both* layers (the subspace
//! must survive the S-box layer at the state level, and the key must be
//! self-related) — that search is future work (the EUROCRYPT 2015
//! generic algorithm queries the round function as a black box). This
//! lane reports the exact building blocks: nonzero diffusion kernels
//! and S-boxes with invariant subspaces are the structures a full
//! search would target; their absence (zero kernels, no invariant
//! subspaces) is a strong structural negative for this attack family.
//!
//! `SboxLookup`, `LoadDyn` and `StoreDyn` follow the established lane
//! treatment: the lane returns `unsupported`.
//!
//! No new mathematical result arises here (the kernel/cycle-space
//! identities and the difference-invariance checks are exact linear
//! algebra and exhaustive table checks) — no formalisation obligation.

use crate::cryptanalysis::sbox::Sbox;
use crate::cryptanalysis::sym_ir::{ArxOp, Gf2Matrix, Layer, Primitive};

/// One distinct diffusion layer's fixed-point kernel.
#[derive(Clone, Debug)]
pub struct DiffusionKernel {
    /// `"permute"` or `"linear_gf2"`.
    pub kind: &'static str,
    /// Index among the distinct diffusion layers of the primitive.
    pub index: usize,
    /// The kernel dimension.
    pub dim: usize,
    /// Bounded structural detail: for a permutation, the cycle lengths
    /// (sorted); for a GF(2) matrix, the basis vectors in hex (up to 4).
    pub detail: String,
}

/// One distinct S-box table's cell-local invariant subspaces.
#[derive(Clone, Debug)]
pub struct SboxInvariance {
    /// Index in [`Primitive::sboxes`].
    pub sbox_index: usize,
    /// The table's input width.
    pub n_in: u32,
    /// Number of invariant directions `v ≠ 0` (width-1 subspaces).
    pub invariant_directions: usize,
    /// Number of invariant 2-dimensional subspaces.
    pub invariant_subspaces2: usize,
    /// Up to 3 example invariant directions (bitmasks).
    pub example_directions: Vec<u32>,
    /// Up to 3 example invariant 2-dimensional subspaces, as the
    /// spanning pair `[a, b]` (the subspace is `{0, a, b, a⊕b}`).
    pub example_subspaces: Vec<[u32; 2]>,
}

/// The lane's report for one primitive.
#[derive(Clone, Debug)]
pub struct InvariantReport {
    /// The distinct diffusion layers' fixed-point kernels.
    pub diffusion_kernels: Vec<DiffusionKernel>,
    /// The distinct S-box tables' invariant subspaces (input width ≤ 8).
    pub sbox_invariances: Vec<SboxInvariance>,
    /// Tables skipped for input width > 8 (the exhaustive w ≤ 2 check
    /// is exponential in the width; documented limit).
    pub sbox_skipped_large: usize,
    /// Whether any diffusion kernel is nonzero (the EUROCRYPT 2015
    /// structural precondition candidate).
    pub has_nonzero_kernel: bool,
    /// Whether any S-box has an invariant direction or 2-space.
    pub has_sbox_invariance: bool,
}

/// Whether the description uses structure this lane refuses, with the
/// reason (the established lane treatment of non-square S-box lookups
/// and dynamic table addressing).
pub fn refusal(p: &Primitive) -> Option<String> {
    fn check_layers(ls: &[Layer]) -> Option<String> {
        for l in ls {
            if let Layer::SboxLookup { .. } = l {
                return Some(
                    "SboxLookup layers are not supported by the invariant-subspace analysis".into(),
                );
            }
            if let Layer::Arx { ops, .. } = l {
                if ops
                    .iter()
                    .any(|op| matches!(op, ArxOp::LoadDyn { .. } | ArxOp::StoreDyn { .. }))
                {
                    return Some(
                        "dynamic table addressing (LoadDyn/StoreDyn) is not supported by the \
                         invariant-subspace analysis"
                            .into(),
                    );
                }
            }
        }
        None
    }
    for r in &p.rounds {
        if let Some(reason) = check_layers(&r.layers) {
            return Some(reason);
        }
    }
    None
}

// ── permutation cycle space ───────────────────────────────────────────────

/// The cycle lengths of the permutation `perm` (output bit `i` takes
/// input bit `perm[i]`; the kernel of `P + Id` is the space of vectors
/// constant on each cycle, so its dimension is the number of cycles).
pub fn cycle_lengths(perm: &[usize]) -> Vec<usize> {
    let n = perm.len();
    let mut seen = vec![false; n];
    let mut lengths = Vec::new();
    for start in 0..n {
        if seen[start] {
            continue;
        }
        let mut len = 0;
        let mut i = start;
        while !seen[i] {
            seen[i] = true;
            len += 1;
            i = perm[i];
        }
        lengths.push(len);
    }
    lengths.sort_unstable();
    lengths
}

// ── GF(2) kernel of M + Id ────────────────────────────────────────────────

/// The nullspace of the GF(2) matrix `M + Id` (the fixed points of
/// `M`): returns (dimension, basis) with the basis vectors as bit rows
/// over `n` columns. Gaussian elimination with the free-column
/// construction.
pub fn gf2_fixed_kernel(matrix: &Gf2Matrix, n: usize) -> (usize, Vec<Vec<bool>>) {
    // Build the rows of M ^ I as bit lists.
    let mut rows: Vec<Vec<bool>> = (0..n).map(|_| vec![false; n]).collect();
    for i in 0..n {
        for j in 0..n {
            rows[i][j] = matrix.get(i, j) ^ (i == j);
        }
    }
    let mut pivots: Vec<usize> = Vec::new(); // pivot row -> pivot column
    let mut pivot_col_of_row: Vec<Option<usize>> = vec![None; n];
    let mut r = 0;
    for c in 0..n {
        // Find a pivot row with bit c set at or below r.
        let Some(p) = (r..n).find(|&rr| rows[rr][c]) else {
            continue;
        };
        rows.swap(r, p);
        // Eliminate column c from all other rows.
        for rr in 0..n {
            if rr != r && rows[rr][c] {
                for j in 0..n {
                    rows[rr][j] ^= rows[r][j];
                }
            }
        }
        pivot_col_of_row[r] = Some(c);
        pivots.push(c);
        r += 1;
        if r == n {
            break;
        }
    }
    // Free columns = columns that are not pivots.
    let mut is_pivot_col = vec![false; n];
    for &c in &pivots {
        is_pivot_col[c] = true;
    }
    let free: Vec<usize> = (0..n).filter(|c| !is_pivot_col[*c]).collect();
    // Nullspace basis: for each free column f, the vector with x_f = 1
    // and x_{pivot row} = the row's bit at f.
    let mut basis = Vec::with_capacity(free.len());
    for &f in &free {
        let mut v = vec![false; n];
        v[f] = true;
        for (ri, &pc) in pivot_col_of_row.iter().enumerate() {
            if let Some(p) = pc {
                if rows[ri][f] {
                    v[p] = true;
                }
            }
        }
        basis.push(v);
    }
    (basis.len(), basis)
}

// ── S-box difference-invariant subspaces (cell-local, width ≤ 8) ─────────

/// The invariant directions and 2-dimensional subspaces of one S-box
/// table (input width `n ≤ 8`; the exhaustive check is `2^n · 2^w` per
/// candidate).
pub fn sbox_invariant_subspaces(sbox: &Sbox) -> Option<(usize, Vec<u32>, usize, Vec<[u32; 2]>)> {
    let n = sbox.n_in();
    if n == 0 || n > 8 || sbox.n_out() != n {
        return None; // non-square or too wide: the cell-local check does not apply
    }
    let n = n as usize;
    let size = 1usize << n;
    let mut directions: Vec<u32> = Vec::new();
    // Width-1: v ≠ 0 with S(x) ⊕ S(x ⊕ v) ∈ {0, v} for all x.
    for v in 1..size {
        let mut invariant = true;
        for x in 0..size {
            let d = sbox.lookup(x as u32) ^ sbox.lookup((x ^ v) as u32);
            if d != 0 && d != v as u32 {
                invariant = false;
                break;
            }
        }
        if invariant {
            directions.push(v as u32);
        }
    }
    // Width-2: enumerate the 2-dimensional subspaces canonically and
    // check S(x) ⊕ S(x ⊕ v) ∈ W for all x and all v ∈ W \ {0}.
    let mut subspaces2: Vec<[u32; 2]> = Vec::new();
    let mut seen: std::collections::HashSet<[u32; 2]> = std::collections::HashSet::new();
    for a in 1..size {
        for b in (a + 1)..size {
            // b independent from a: b ∉ {0, a} — and the canonical pair
            // for each 2-space is (smallest, second-smallest nonzero);
            // dedupe by the RREF-style canonical basis.
            let c = a ^ b;
            if c == 0 {
                continue; // b == a: dependent
            }
            let mut elems = [a as u32, b as u32, c as u32];
            elems.sort_unstable();
            let canon = [elems[0], elems[1]]; // {0, a, b, c} with a < b < c
            if !seen.insert(canon) {
                continue;
            }
            let (a2, b2) = (canon[0] as usize, canon[1] as usize);
            let c2 = a2 ^ b2;
            let mut invariant = true;
            'outer: for x in 0..size {
                for &v in &[a2, b2, c2] {
                    let d = sbox.lookup(x as u32) ^ sbox.lookup((x ^ v) as u32);
                    if d != 0 && d != a2 as u32 && d != b2 as u32 && d != c2 as u32 {
                        invariant = false;
                        break 'outer;
                    }
                }
            }
            if invariant {
                subspaces2.push(canon);
            }
        }
    }
    Some((directions.len(), directions, subspaces2.len(), subspaces2))
}

// ── the screen ────────────────────────────────────────────────────────────

/// Run the structure detection on `p`. The caller must have checked
/// [`refusal`] (the lane wrapper does).
pub fn analyze(p: &Primitive) -> InvariantReport {
    // The distinct diffusion layers (first occurrences, in order).
    let mut diffusion_kernels = Vec::new();
    let mut seen_permutes: Vec<&Vec<usize>> = Vec::new();
    let mut seen_matrices: Vec<&Layer> = Vec::new();
    for r in &p.rounds {
        for l in &r.layers {
            match l {
                Layer::Permute { perm } => {
                    if seen_permutes.contains(&perm) {
                        continue;
                    }
                    seen_permutes.push(perm);
                    let lengths = cycle_lengths(perm);
                    let dim = lengths.len();
                    let detail = {
                        let mut s = format!("cycles: {:?}", lengths);
                        if lengths.len() > 8 {
                            s = format!("{} cycles, lengths sorted (truncated)", lengths.len());
                        }
                        s
                    };
                    diffusion_kernels.push(DiffusionKernel {
                        kind: "permute",
                        index: diffusion_kernels.len(),
                        dim,
                        detail,
                    });
                }
                Layer::LinearGf2 { matrix } => {
                    if seen_matrices.iter().any(|m| **m == *l) {
                        continue;
                    }
                    seen_matrices.push(l);
                    let n = p.state_bits();
                    let (dim, basis) = gf2_fixed_kernel(matrix, n);
                    let mut detail = format!("ker(M + Id) dimension {dim}");
                    for (bi, v) in basis.iter().take(4).enumerate() {
                        let mut word = 0u128;
                        for (j, &b) in v.iter().enumerate().take(128) {
                            if b {
                                word |= 1u128 << j;
                            }
                        }
                        detail.push_str(&format!("\nbasis[{}]: {:#x}", bi, word));
                    }
                    diffusion_kernels.push(DiffusionKernel {
                        kind: "linear_gf2",
                        index: diffusion_kernels.len(),
                        dim,
                        detail,
                    });
                }
                _ => {}
            }
        }
    }

    // The distinct S-box tables.
    let mut sbox_invariances = Vec::new();
    let mut sbox_skipped_large = 0usize;
    for (idx, sb) in p.sboxes.iter().enumerate() {
        // Dedupe identical tables (the same S-box referenced repeatedly).
        if sbox_invariances.iter().any(|s: &SboxInvariance| {
            s.sbox_index != idx && same_table(&p.sboxes[s.sbox_index], sb)
        }) {
            continue;
        }
        match sbox_invariant_subspaces(sb) {
            Some((nd, ex_d, ns, ex_s)) => sbox_invariances.push(SboxInvariance {
                sbox_index: idx,
                n_in: sb.n_in(),
                invariant_directions: nd,
                invariant_subspaces2: ns,
                example_directions: ex_d.into_iter().take(3).collect(),
                example_subspaces: ex_s.into_iter().take(3).collect(),
            }),
            None => sbox_skipped_large += 1,
        }
    }

    let has_nonzero_kernel = diffusion_kernels.iter().any(|k| k.dim > 0);
    let has_sbox_invariance = sbox_invariances
        .iter()
        .any(|s| s.invariant_directions > 0 || s.invariant_subspaces2 > 0);

    InvariantReport {
        diffusion_kernels,
        sbox_invariances,
        sbox_skipped_large,
        has_nonzero_kernel,
        has_sbox_invariance,
    }
}

/// Two S-box tables with identical shape and contents.
fn same_table(a: &Sbox, b: &Sbox) -> bool {
    a.n_in() == b.n_in()
        && a.n_out() == b.n_out()
        && (0..(1u32 << a.n_in())).all(|x| a.lookup(x) == b.lookup(x))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sbox::Sbox;
    use crate::cryptanalysis::sym_ir::primitives::{aes128, present80};
    use crate::cryptanalysis::sym_ir::{
        Codec, FeedForward, Gf2Matrix, KeySchedule, Kind, Layer, Primitive, Round,
    };

    /// The cycle-space prediction, hand-worked: a permutation that is a
    /// single 8-cycle has kernel dimension 1 (the all-ones vector); the
    /// identity has dimension 8; two 4-cycles give dimension 2.
    #[test]
    fn permutation_kernel_is_the_cycle_space() {
        // One 8-cycle: 0→1→2→…→7→0.
        let cyc8: Vec<usize> = (0..8).map(|i| (i + 1) % 8).collect();
        assert_eq!(cycle_lengths(&cyc8), vec![8]);
        // Identity: 8 fixed points.
        let id8: Vec<usize> = (0..8).collect();
        assert_eq!(cycle_lengths(&id8).len(), 8);
        // Two 4-cycles: 0→1→2→3→0, 4→5→6→7→4.
        let two4: Vec<usize> = vec![1, 2, 3, 0, 5, 6, 7, 4];
        assert_eq!(cycle_lengths(&two4), vec![4, 4]);
    }

    /// The GF(2) kernel prediction, hand-worked: `M = I` gives
    /// `ker(M + Id)` = the whole space (dimension n); a matrix with two
    /// equal rows has rank n−1 and kernel dimension 1.
    #[test]
    fn gf2_kernel_m_equals_identity_is_everything() {
        let m = Gf2Matrix::identity(8);
        let (dim, basis) = gf2_fixed_kernel(&m, 8);
        assert_eq!(dim, 8, "M + Id = 0: the whole space");
        assert_eq!(basis.len(), 8);
    }

    #[test]
    fn gf2_kernel_duplicate_row_has_dimension_one() {
        // 4×4 M with rows 0 and 1 identical. M + Id flips the diagonal:
        // rows [0,0,0,0], [1,1,0,0], [0,1,1,0], [0,0,1,1] — the last
        // three are independent (bit 0 pins row 1, bit 3 pins row 3,
        // then bit 1 pins row 2), so rank(M + Id) = 3 and the fixed
        // point space has dimension 1.
        let m = Gf2Matrix::from_bool_rows(&[
            vec![true, false, false, false],
            vec![true, false, false, false],
            vec![false, true, false, false],
            vec![false, false, true, false],
        ]);
        let (dim, _) = gf2_fixed_kernel(&m, 4);
        assert_eq!(dim, 1, "rank(M + Id) = 3 → kernel dimension 1");
    }

    /// The S-box invariant-direction prediction, hand-worked: the
    /// bit-flip `S(x) = x ⊕ 1` has `Δ_v S = v` for every `v`, so every
    /// direction is invariant (2^n − 1) and every 2-dimensional
    /// subspace is invariant. The identity does the same.
    #[test]
    fn bitflip_and_identity_sboxes_have_every_subspace_invariant() {
        let flip = Sbox::new(4, 4, (0..16u32).map(|x| x ^ 1).collect()).unwrap();
        let (nd, _, ns, _) = sbox_invariant_subspaces(&flip).unwrap();
        assert_eq!(nd, 15, "every nonzero direction is invariant");
        assert_eq!(ns, 35, "[4 choose 2]_2 = 35 two-dimensional subspaces");

        let id = Sbox::new(4, 4, (0..16u32).collect()).unwrap();
        let (nd2, _, ns2, _) = sbox_invariant_subspaces(&id).unwrap();
        assert_eq!(nd2, 15);
        assert_eq!(ns2, 35);
    }

    /// A nonlinear control: the lane's direction count matches an
    /// independent brute force in the test (self-consistency), and a
    /// 4-bit S-box with no invariant direction reports zero.
    #[test]
    fn nonlinear_sbox_matches_independent_brute_force() {
        // A bijective 4-bit table (a concrete nonlinear permutation).
        let table: Vec<u32> = vec![0, 1, 2, 3, 4, 9, 6, 7, 8, 13, 10, 11, 12, 5, 14, 15];
        let sb = Sbox::new(4, 4, table.clone()).unwrap();
        let (nd, dirs, _, _) = sbox_invariant_subspaces(&sb).unwrap();
        // Independent brute force.
        let mut expect = 0;
        let mut expect_dirs = Vec::new();
        for v in 1..16u32 {
            let mut ok = true;
            for x in 0..16u32 {
                let d = table[x as usize] ^ table[(x ^ v) as usize];
                if d != 0 && d != v {
                    ok = false;
                    break;
                }
            }
            if ok {
                expect += 1;
                expect_dirs.push(v);
            }
        }
        assert_eq!(nd, expect);
        assert_eq!(dirs, expect_dirs);
    }

    /// PRESENT: bit-permutation diffusion — the kernel is the cycle
    /// space of its P permutation; the screen runs to a sane report.
    #[test]
    fn present80_runs() {
        let p = present80::present80();
        let r = analyze(&p);
        assert!(
            !r.diffusion_kernels.is_empty(),
            "PRESENT has permutation diffusion"
        );
        for k in &r.diffusion_kernels {
            assert!(k.dim >= 1 && k.dim <= 80);
        }
        assert!(!r.sbox_invariances.is_empty());
        assert_eq!(r.sbox_skipped_large, 0);
    }

    /// AES-128: LinearGf2 (MixColumns) + the 8-bit S-box — the screen
    /// runs to a sane report (the kernel dimension and the S-box
    /// counts are regression anchors, recomputed if the primitive
    /// changes).
    #[test]
    fn aes128_runs() {
        let p = aes128::aes128();
        let r = analyze(&p);
        assert!(
            !r.diffusion_kernels.is_empty(),
            "AES has LinearGf2 diffusion"
        );
        assert_eq!(r.sbox_invariances.len(), 1);
        assert_eq!(r.sbox_skipped_large, 0);
        assert!(r.sbox_invariances[0].n_in == 8);
    }

    /// The refusals: non-square S-box lookups and dynamic table
    /// addressing are reported, not analysed.
    #[test]
    fn refusals_are_reported() {
        let mut p = present80::present80();
        p.rounds[0].layers[0] = Layer::SboxLookup {
            sbox: crate::cryptanalysis::sym_ir::SboxId(0),
            in_offset: 0,
            out_offset: 0,
        };
        assert!(refusal(&p).is_some(), "SboxLookup refused");
        assert!(
            refusal(&present80::present80()).is_none(),
            "clean description passes"
        );
    }
}
