//! Differential trails of Keccak-f\[1600\]: the round on XOR differences,
//! the restriction weight of chi, trail and trail-core weights, an
//! enumeration of column-parity-kernel trail cores over two and three
//! rounds, and an empirical check of a trail's probability against the real
//! permutation.
//!
//! Notation follows Daemen and Van Assche, "Differential propagation
//! analysis of Keccak" (FSE 2012). The state is `[u64; 25]` indexed
//! `x + 5*y`, bit `z` of a lane is bit `z` of the `u64`, as in
//! [`crate::hash::sha3`]. A round is `iota . chi . pi . rho . theta`; on
//! differences `iota` vanishes and `lambda = pi . rho . theta` is linear, so
//! a difference `a` maps to exactly `b = lambda(a)`. `chi` acts on each
//! 5-bit row (fixed `y`, `z`) separately; for an input row difference `a`
//! the compatible output differences form an affine space of size
//! `2^w(a)`, each reached with probability exactly `2^-w(a)` over a uniform
//! input. `w` is the *restriction weight* ([`row_weight`],
//! [`state_weight`]).
//!
//! A trail over `r` rounds is `a_0, ..., a_r` with `a_{i+1}` row-compatible
//! with `b_i = lambda(a_i)`; its weight is `sum_i w(b_i)` ([`Trail::weight`]).
//! A trail *core* forgets `a_0` and charges the first round with the
//! minimum reverse weight `w_rev(a_1)` (the least `w(b_0)` over all `b_0`
//! compatible with `a_1`, [`weight_rev`]); [`Trail::core_weight`]. The
//! concrete trails returned by the searches set `a_0 = lambda^-1(c)` with
//! `c` the per-row cheapest input compatible with `a_1`, so their weight
//! equals their core weight.
//!
//! What is claimed. Every weight is computed exactly from the 32 x 32
//! difference distribution table of the 5-bit chi map (built here and
//! checked in the tests against the known values `w(1) = 2`, `w(11) = 3`,
//! `w(11111) = 4`). The searches are exhaustive over the stated space only:
//!
//! * [`kernel_two_round_cores`] / [`kernel_two_round_search`]: `a_1` ranges
//!   over all kernel states with one orbital (all 3200) and, with
//!   `max_orbitals = 2`, over all kernel states made of two bit-disjoint
//!   orbitals *up to translation along z*: the first orbital is fixed at
//!   `z = 0`. Theta, rho, pi and chi all commute with rotating every lane
//!   by the same amount (iota is irrelevant for differences), so weights
//!   are translation invariant and every two-orbital state is a z-translate
//!   of an enumerated one; this cuts the space by 64.
//! * [`kernel_three_round_cores`]: the same `a_1`, then every `a_2`
//!   compatible with `b_1` that is itself in the kernel (enumerated in full
//!   when `w(b_1) <= 16`, otherwise the `a_1` is skipped and counted).
//!
//! What is not claimed. The searches do not cover trails whose `a_1` is
//! outside the kernel, kernel states with three or more orbitals, or
//! three-round trails whose `a_2` leaves the kernel (the latter's minimum
//! is reported separately as [`SearchReport::best_any_a2_weight`], with
//! example cores in [`SearchReport::best_any_a2_cores`], over the same
//! `a_1`). A minimum found here is therefore a minimum over that
//! subspace, an upper bound on the true minimum trail weight, and not a
//! lower bound. The literature values (2 rounds: 8; 3 rounds: 32, proven
//! tight by Daemen and Van Assche) are quoted for comparison, not
//! re-derived. [`sample_trail_probability`] measures a trail on the real
//! round function, implemented here independently of `lambda` and checked
//! against [`crate::hash::sha3::keccak_round`].

use std::sync::OnceLock;

/// A Keccak-f\[1600\] state or state difference, lanes indexed `x + 5*y`.
pub type State = [u64; 25];

/// Rotation offsets of rho, indexed `[x][y]` (same table as `hash::sha3`).
const RHO: [[u32; 5]; 5] = [
    [0, 36, 3, 41, 18],
    [1, 44, 10, 45, 2],
    [62, 6, 43, 15, 61],
    [28, 55, 25, 21, 56],
    [27, 20, 39, 8, 14],
];

/// Round constants of iota (same table as `hash::sha3`).
const RC: [u64; 24] = [
    0x0000000000000001,
    0x0000000000008082,
    0x800000000000808a,
    0x8000000080008000,
    0x000000000000808b,
    0x0000000080000001,
    0x8000000080008081,
    0x8000000000008009,
    0x000000000000008a,
    0x0000000000000088,
    0x0000000080008009,
    0x000000008000000a,
    0x000000008000808b,
    0x800000000000008b,
    0x8000000000008089,
    0x8000000000008003,
    0x8000000000008002,
    0x8000000000000080,
    0x000000000000800a,
    0x800000008000000a,
    0x8000000080008081,
    0x8000000000008080,
    0x0000000080000001,
    0x8000000080008008,
];

// ---------------------------------------------------------------------------
// Linear layer
// ---------------------------------------------------------------------------

fn column_parity(s: &State) -> [u64; 5] {
    let mut c = [0u64; 5];
    for (x, cx) in c.iter_mut().enumerate() {
        *cx = s[x] ^ s[x + 5] ^ s[x + 10] ^ s[x + 15] ^ s[x + 20];
    }
    c
}

/// The theta effect `D[x] = C[x-1] ^ rot(C[x+1], 1)` of a parity plane `C`.
fn theta_effect(c: &[u64; 5]) -> [u64; 5] {
    let mut d = [0u64; 5];
    for (x, dx) in d.iter_mut().enumerate() {
        *dx = c[(x + 4) % 5] ^ c[(x + 1) % 5].rotate_left(1);
    }
    d
}

fn add_effect(s: &State, d: &[u64; 5]) -> State {
    let mut out = *s;
    for (i, lane) in out.iter_mut().enumerate() {
        *lane ^= d[i % 5];
    }
    out
}

/// Theta: every bit is XORed with the parities of two neighbouring columns.
pub fn theta(s: &State) -> State {
    add_effect(s, &theta_effect(&column_parity(s)))
}

/// Rho: lane `(x, y)` is rotated left by `RHO[x][y]`.
pub fn rho(s: &State) -> State {
    let mut out = [0u64; 25];
    for x in 0..5 {
        for y in 0..5 {
            out[x + 5 * y] = s[x + 5 * y].rotate_left(RHO[x][y]);
        }
    }
    out
}

/// Pi: lane `(x, y)` moves to `(y, 2x + 3y)`.
pub fn pi(s: &State) -> State {
    let mut out = [0u64; 25];
    for x in 0..5 {
        for y in 0..5 {
            out[y + 5 * ((2 * x + 3 * y) % 5)] = s[x + 5 * y];
        }
    }
    out
}

fn rho_inv(s: &State) -> State {
    let mut out = [0u64; 25];
    for x in 0..5 {
        for y in 0..5 {
            out[x + 5 * y] = s[x + 5 * y].rotate_right(RHO[x][y]);
        }
    }
    out
}

fn pi_inv(s: &State) -> State {
    let mut out = [0u64; 25];
    for x in 0..5 {
        for y in 0..5 {
            out[x + 5 * y] = s[y + 5 * ((2 * x + 3 * y) % 5)];
        }
    }
    out
}

/// Rows of the 320 x 320 GF(2) matrix `N = (I + M)^-1`, where `M` is the
/// theta effect on the parity plane. Bit `i = 64x + z` of a parity plane is
/// bit `z` of word `x`. Theta maps the parity plane `C` to `C' = (I + M) C`
/// (every column gains `5 D = D`), so `C = N C'`, and the inverse of theta
/// is `a = a' ^ M(N C'(a'))`.
fn parity_inverse() -> &'static Vec<[u64; 5]> {
    static INV: OnceLock<Vec<[u64; 5]>> = OnceLock::new();
    INV.get_or_init(|| {
        const N: usize = 320;
        // a[i] = row i of (I + M) | row i of the identity (augmented).
        let mut a: Vec<([u64; 5], [u64; 5])> = vec![([0; 5], [0; 5]); N];
        for j in 0..N {
            let mut e = [0u64; 5];
            e[j / 64] = 1u64 << (j % 64);
            let d = theta_effect(&e);
            for i in 0..N {
                let bit = ((d[i / 64] >> (i % 64)) & 1) ^ u64::from(i == j);
                if bit == 1 {
                    a[i].0[j / 64] |= 1u64 << (j % 64);
                }
            }
            a[j].1[j / 64] |= 1u64 << (j % 64);
        }
        // Gauss-Jordan elimination.
        for col in 0..N {
            let (w, b) = (col / 64, 1u64 << (col % 64));
            let piv = (col..N)
                .find(|&r| a[r].0[w] & b != 0)
                .expect("theta is invertible");
            a.swap(col, piv);
            let prow = a[col];
            for (r, row) in a.iter_mut().enumerate() {
                if r != col && row.0[w] & b != 0 {
                    for k in 0..5 {
                        row.0[k] ^= prow.0[k];
                        row.1[k] ^= prow.1[k];
                    }
                }
            }
        }
        a.into_iter().map(|(_, inv)| inv).collect()
    })
}

/// Inverse of [`theta`] (dense), via the cached inverse of theta's action on
/// the column-parity plane.
pub fn theta_inv(s: &State) -> State {
    let cp = column_parity(s);
    let inv = parity_inverse();
    let mut c = [0u64; 5];
    for (i, row) in inv.iter().enumerate() {
        let mut acc = 0u32;
        for k in 0..5 {
            acc ^= (row[k] & cp[k]).count_ones();
        }
        c[i / 64] |= u64::from(acc & 1) << (i % 64);
    }
    add_effect(s, &theta_effect(&c))
}

/// The linear part of the round, `pi . rho . theta`.
pub fn lambda(s: &State) -> State {
    pi(&rho(&theta(s)))
}

/// Inverse of [`lambda`].
pub fn lambda_inv(s: &State) -> State {
    theta_inv(&rho_inv(&pi_inv(s)))
}

/// Whether every column (fixed `x`, `z`) has even parity; theta is the
/// identity exactly on these states.
pub fn in_kernel(s: &State) -> bool {
    column_parity(s).iter().all(|&c| c == 0)
}

// ---------------------------------------------------------------------------
// Chi
// ---------------------------------------------------------------------------

fn chi_row(r: u8) -> u8 {
    let bit = |x: usize| (r >> (x % 5)) & 1;
    let mut out = 0u8;
    for x in 0..5 {
        out |= (bit(x) ^ ((bit(x + 1) ^ 1) & bit(x + 2))) << x;
    }
    out
}

struct ChiTables {
    ddt: [[u8; 32]; 32],
    weight: [u32; 32],
    rev_weight: [u32; 32],
    compatible: Vec<Vec<u8>>,
}

fn chi_tables() -> &'static ChiTables {
    static T: OnceLock<ChiTables> = OnceLock::new();
    T.get_or_init(|| {
        let mut ddt = [[0u8; 32]; 32];
        for a in 0..32u8 {
            for v in 0..32u8 {
                ddt[a as usize][(chi_row(v) ^ chi_row(v ^ a)) as usize] += 1;
            }
        }
        let mut weight = [0u32; 32];
        let mut compatible = Vec::with_capacity(32);
        for a in 0..32 {
            let outs: Vec<u8> = (0..32u8).filter(|&b| ddt[a][b as usize] > 0).collect();
            assert!(outs.len().is_power_of_two());
            weight[a] = outs.len().trailing_zeros();
            compatible.push(outs);
        }
        let mut rev_weight = [u32::MAX; 32];
        for b in 0..32 {
            for a in 0..32 {
                if ddt[a][b] > 0 {
                    rev_weight[b] = rev_weight[b].min(weight[a]);
                }
            }
        }
        ChiTables {
            ddt,
            weight,
            rev_weight,
            compatible,
        }
    })
}

/// The 32 x 32 difference distribution table of the 5-bit chi map:
/// `ddt()[a][b] = #{v : chi(v) ^ chi(v ^ a) = b}`.
pub fn ddt() -> &'static [[u8; 32]; 32] {
    &chi_tables().ddt
}

/// Restriction weight `w(a) = log2 #{compatible outputs}` of an input row
/// difference `a` (`0..32`, bit `x` is row position `x`).
pub fn row_weight(a: u8) -> u32 {
    chi_tables().weight[(a & 31) as usize]
}

/// Output row differences compatible with input row difference `a`, in
/// increasing order.
pub fn compatible_outputs(a: u8) -> Vec<u8> {
    chi_tables().compatible[(a & 31) as usize].clone()
}

/// Minimum restriction weight over the input rows compatible with output
/// row difference `b`.
pub fn row_weight_rev(b: u8) -> u32 {
    chi_tables().rev_weight[(b & 31) as usize]
}

/// The row `(y, z)` of a state, bit `x` = bit `z` of lane `(x, y)`.
fn row(s: &State, y: usize, z: usize) -> u8 {
    let mut r = 0u8;
    for x in 0..5 {
        r |= (((s[x + 5 * y] >> z) & 1) as u8) << x;
    }
    r
}

fn set_row(s: &mut State, y: usize, z: usize, r: u8) {
    for x in 0..5 {
        let m = 1u64 << z;
        if (r >> x) & 1 == 1 {
            s[x + 5 * y] |= m;
        } else {
            s[x + 5 * y] &= !m;
        }
    }
}

/// Active rows `(y, z, row)` of a state.
fn active_rows(s: &State) -> Vec<(usize, usize, u8)> {
    let mut v = Vec::new();
    for y in 0..5 {
        let mut m = s[5 * y] | s[5 * y + 1] | s[5 * y + 2] | s[5 * y + 3] | s[5 * y + 4];
        while m != 0 {
            let z = m.trailing_zeros() as usize;
            m &= m - 1;
            v.push((y, z, row(s, y, z)));
        }
    }
    v
}

fn sum_rows(s: &State, table: &[u32; 32]) -> u32 {
    let mut w = 0;
    for y in 0..5 {
        let mut m = s[5 * y] | s[5 * y + 1] | s[5 * y + 2] | s[5 * y + 3] | s[5 * y + 4];
        while m != 0 {
            let z = m.trailing_zeros() as usize;
            m &= m - 1;
            w += table[row(s, y, z) as usize];
        }
    }
    w
}

/// Restriction weight of a state difference before chi: the sum of
/// [`row_weight`] over its 320 rows. A specific compatible output is
/// reached with probability exactly `2^-state_weight`.
pub fn state_weight(before_chi: &State) -> u32 {
    sum_rows(before_chi, &chi_tables().weight)
}

/// Minimum reverse weight of a state difference after chi: the sum over
/// rows of [`row_weight_rev`].
pub fn weight_rev(a: &State) -> u32 {
    sum_rows(a, &chi_tables().rev_weight)
}

/// Whether `after` is a possible chi output difference for input difference
/// `before` (every row compatible).
pub fn chi_compatible(before: &State, after: &State) -> bool {
    let t = chi_tables();
    let mut u = [0u64; 25];
    for i in 0..25 {
        u[i] = before[i] | after[i];
    }
    active_rows(&u)
        .into_iter()
        .all(|(y, z, _)| t.ddt[row(before, y, z) as usize][row(after, y, z) as usize] > 0)
}

/// Per row, the cheapest input (minimum restriction weight, ties to the
/// smallest value) compatible with output `a`.
fn min_rev_input(a: &State) -> State {
    let t = chi_tables();
    let mut c = [0u64; 25];
    for (y, z, r) in active_rows(a) {
        let best = (1..32u8)
            .filter(|&i| t.ddt[i as usize][r as usize] > 0)
            .min_by_key(|&i| (t.weight[i as usize], i))
            .expect("every nonzero output has a compatible input");
        set_row(&mut c, y, z, best);
    }
    c
}

/// Per row, the compatible output of least Hamming weight (ties to the
/// smallest value).
fn min_hamming_output(b: &State) -> State {
    let t = chi_tables();
    let mut a = [0u64; 25];
    for (y, z, r) in active_rows(b) {
        let best = *t.compatible[r as usize]
            .iter()
            .min_by_key(|&&o| (o.count_ones(), o))
            .unwrap();
        set_row(&mut a, y, z, best);
    }
    a
}

// ---------------------------------------------------------------------------
// Trails
// ---------------------------------------------------------------------------

/// A differential trail `a_0, ..., a_r` (differences at the round inputs and
/// after the last round).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Trail {
    /// `a_0 .. a_r`.
    pub states: Vec<State>,
}

impl Trail {
    /// Number of rounds `r`.
    pub fn rounds(&self) -> usize {
        self.states.len().saturating_sub(1)
    }

    /// Each `a_{i+1}` is row-compatible with `lambda(a_i)`.
    pub fn is_valid(&self) -> bool {
        !self.states.is_empty()
            && self
                .states
                .windows(2)
                .all(|w| chi_compatible(&lambda(&w[0]), &w[1]))
    }

    /// Per-round weights `w(b_i)`, `b_i = lambda(a_i)`, `i < r`.
    pub fn round_weights(&self) -> Vec<u32> {
        self.states[..self.rounds()]
            .iter()
            .map(|a| state_weight(&lambda(a)))
            .collect()
    }

    /// Trail weight `sum_i w(b_i)`; the trail holds with probability
    /// `2^-weight` under the usual independence assumption.
    pub fn weight(&self) -> u32 {
        self.round_weights().iter().sum()
    }

    /// Core weight `w_rev(a_1) + sum_{i >= 1} w(b_i)` (ignores `a_0`).
    pub fn core_weight(&self) -> u32 {
        assert!(self.rounds() >= 1);
        weight_rev(&self.states[1]) + self.round_weights()[1..].iter().sum::<u32>()
    }
}

/// Complete a core `a_1, ..., a_{r-1}` into a concrete valid trail:
/// `a_0 = lambda^-1(c)` with `c` the cheapest input compatible with `a_1`,
/// and `a_r` the least-Hamming-weight output compatible with
/// `lambda(a_{r-1})`.
pub fn complete_core(core: &[State]) -> Trail {
    assert!(!core.is_empty());
    let mut states = Vec::with_capacity(core.len() + 2);
    states.push(lambda_inv(&min_rev_input(&core[0])));
    states.extend_from_slice(core);
    states.push(min_hamming_output(&lambda(core.last().unwrap())));
    Trail { states }
}

// ---------------------------------------------------------------------------
// Kernel searches
// ---------------------------------------------------------------------------

const PAIRS: [(usize, usize); 10] = [
    (0, 1),
    (0, 2),
    (0, 3),
    (0, 4),
    (1, 2),
    (1, 3),
    (1, 4),
    (2, 3),
    (2, 4),
    (3, 4),
];

/// Orbital number `i` in `0..3200`: column `(x, z)` with `x = i / 640`,
/// `z = (i / 10) % 64`, rows `PAIRS[i % 10]`.
fn orbital(i: usize) -> State {
    let (x, z, (y1, y2)) = (i / 640, (i / 10) % 64, PAIRS[i % 10]);
    let mut s = [0u64; 25];
    s[x + 5 * y1] |= 1 << z;
    s[x + 5 * y2] |= 1 << z;
    s
}

fn popcount(s: &State) -> u32 {
    s.iter().map(|l| l.count_ones()).sum()
}

/// Visit the kernel states `a_1` of the search space (see the module doc)
/// in a fixed order, with their orbital count, until `f` returns `false`.
fn for_each_kernel_state(max_orbitals: usize, mut f: impl FnMut(usize, &State) -> bool) {
    assert!(
        (1..=2).contains(&max_orbitals),
        "max_orbitals must be 1 or 2"
    );
    for i in 0..3200 {
        if !f(1, &orbital(i)) {
            return;
        }
    }
    if max_orbitals < 2 {
        return;
    }
    for i in (0..3200).filter(|i| (i / 10) % 64 == 0) {
        let o1 = orbital(i);
        for j in 0..3200 {
            if (j / 10) % 64 == 0 && j <= i {
                continue; // both at z = 0: each unordered pair once
            }
            let o2 = orbital(j);
            let mut s = [0u64; 25];
            for k in 0..25 {
                s[k] = o1[k] ^ o2[k];
            }
            if popcount(&s) != 4 {
                continue; // overlapping orbitals
            }
            if !f(2, &s) {
                return;
            }
        }
    }
}

/// Result of a budgeted kernel search.
#[derive(Clone, Debug, Default)]
pub struct SearchReport {
    /// `a_1` states evaluated.
    pub examined: u64,
    /// `a_1` states skipped because `w(b_1) > 16` (three rounds only).
    pub skipped: u64,
    /// Whether the whole space was enumerated within `max_states`.
    pub complete: bool,
    /// Minimum core weight found (`None`: no core in the space).
    pub best_weight: Option<u32>,
    /// Number of cores attaining `best_weight`.
    pub best_count: u64,
    /// Up to 8 cores attaining `best_weight`, completed to valid trails by
    /// [`complete_core`], in enumeration order.
    pub best_cores: Vec<Trail>,
    /// Minimum over the `a_1` with exactly 1 (index 0) or 2 (index 1)
    /// orbitals.
    pub best_by_orbitals: Vec<Option<u32>>,
    /// Three rounds: compatible `a_2` enumerated.
    pub a2_candidates: u64,
    /// Three rounds: of those, in the kernel.
    pub a2_in_kernel: u64,
    /// Three rounds: minimum core weight over the same `a_1` when `a_2` may
    /// leave the kernel.
    pub best_any_a2_weight: Option<u32>,
    /// Three rounds: number of cores attaining `best_any_a2_weight`.
    pub best_any_a2_count: u64,
    /// Three rounds: up to 8 of those cores, completed to valid trails.
    pub best_any_a2_cores: Vec<Trail>,
}

const BEST_CAP: usize = 8;

impl SearchReport {
    fn new(max_orbitals: usize) -> Self {
        SearchReport {
            best_by_orbitals: vec![None; max_orbitals],
            ..Default::default()
        }
    }

    fn offer(&mut self, orbitals: usize, w: u32, core: impl FnOnce() -> Vec<State>) {
        let slot = &mut self.best_by_orbitals[orbitals - 1];
        *slot = Some(slot.map_or(w, |b| b.min(w)));
        match self.best_weight {
            Some(b) if w > b => return,
            Some(b) if w == b => self.best_count += 1,
            _ => {
                self.best_weight = Some(w);
                self.best_count = 1;
                self.best_cores.clear();
            }
        }
        if self.best_cores.len() < BEST_CAP {
            self.best_cores.push(complete_core(&core()));
        }
    }
}

/// Two-round kernel trail cores: for every kernel `a_1` in the space (at
/// most `max_states` of them), the core weight `w_rev(a_1) + w(lambda(a_1))`.
pub fn kernel_two_round_search(max_orbitals: usize, max_states: u64) -> SearchReport {
    let mut rep = SearchReport::new(max_orbitals);
    let mut complete = true;
    for_each_kernel_state(max_orbitals, |k, a1| {
        if rep.examined >= max_states {
            complete = false;
            return false;
        }
        rep.examined += 1;
        let w = weight_rev(a1) + state_weight(&lambda(a1));
        rep.offer(k, w, || vec![*a1]);
        true
    });
    rep.complete = complete;
    rep
}

/// All two-round kernel cores of minimum weight, each completed to a valid
/// trail `[a_0, a_1, a_2]` whose weight equals its core weight.
pub fn kernel_two_round_cores(max_orbitals: usize) -> Vec<(u32, Trail)> {
    let mut best: Option<u32> = None;
    let mut cores = Vec::new();
    for_each_kernel_state(max_orbitals, |_, a1| {
        let w = weight_rev(a1) + state_weight(&lambda(a1));
        if best.is_none_or(|b| w < b) {
            best = Some(w);
            cores.clear();
        }
        if best == Some(w) {
            cores.push(*a1);
        }
        true
    });
    let w = best.unwrap();
    cores
        .into_iter()
        .map(|a1| (w, complete_core(&[a1])))
        .collect()
}

/// Three-round kernel trail cores: `a_1` as in [`kernel_two_round_search`]
/// (at most `max_states`), `b_1 = lambda(a_1)`, then every compatible `a_2`
/// in the kernel, weighted `w_rev(a_1) + w(b_1) + w(lambda(a_2))`. An `a_1`
/// with `w(b_1) > 16` is skipped and counted in `skipped`.
pub fn kernel_three_round_cores(max_orbitals: usize, max_states: u64) -> SearchReport {
    let t = chi_tables();
    let mut rep = SearchReport::new(max_orbitals);
    let mut complete = true;
    for_each_kernel_state(max_orbitals, |k, a1| {
        if rep.examined >= max_states {
            complete = false;
            return false;
        }
        rep.examined += 1;
        let b1 = lambda(a1);
        let w1 = state_weight(&b1);
        if w1 > 16 {
            rep.skipped += 1;
            return true;
        }
        let head = weight_rev(a1) + w1;
        let rows = active_rows(&b1);
        let sets: Vec<&Vec<u8>> = rows
            .iter()
            .map(|&(_, _, r)| &t.compatible[r as usize])
            .collect();
        let mut digits = vec![0usize; rows.len()];
        let mut a2 = [0u64; 25];
        for (i, &(y, z, _)) in rows.iter().enumerate() {
            set_row(&mut a2, y, z, sets[i][0]);
        }
        loop {
            rep.a2_candidates += 1;
            let w = head + state_weight(&lambda(&a2));
            match rep.best_any_a2_weight {
                Some(b) if w > b => {}
                Some(b) if w == b => {
                    rep.best_any_a2_count += 1;
                    if rep.best_any_a2_cores.len() < BEST_CAP {
                        rep.best_any_a2_cores.push(complete_core(&[*a1, a2]));
                    }
                }
                _ => {
                    rep.best_any_a2_weight = Some(w);
                    rep.best_any_a2_count = 1;
                    rep.best_any_a2_cores = vec![complete_core(&[*a1, a2])];
                }
            }
            if in_kernel(&a2) {
                rep.a2_in_kernel += 1;
                rep.offer(k, w, || vec![*a1, a2]);
            }
            // Mixed-radix increment.
            let mut i = 0;
            loop {
                if i == digits.len() {
                    return true;
                }
                digits[i] += 1;
                if digits[i] == sets[i].len() {
                    digits[i] = 0;
                }
                let (y, z, _) = rows[i];
                set_row(&mut a2, y, z, sets[i][digits[i]]);
                if digits[i] != 0 {
                    break;
                }
                i += 1;
            }
        }
    });
    rep.complete = complete;
    rep
}

// ---------------------------------------------------------------------------
// Empirical check on the real permutation
// ---------------------------------------------------------------------------

/// One real Keccak-f\[1600\] round (theta, rho, pi, chi, iota) on values,
/// written independently of [`lambda`].
pub fn round(s: &State, rc: u64) -> State {
    let mut st = *s;
    let mut c = [0u64; 5];
    for x in 0..5 {
        c[x] = st[x] ^ st[x + 5] ^ st[x + 10] ^ st[x + 15] ^ st[x + 20];
    }
    for x in 0..5 {
        let d = c[(x + 4) % 5] ^ c[(x + 1) % 5].rotate_left(1);
        for y in 0..5 {
            st[x + 5 * y] ^= d;
        }
    }
    let mut b = [0u64; 25];
    for x in 0..5 {
        for y in 0..5 {
            b[y + 5 * ((2 * x + 3 * y) % 5)] = st[x + 5 * y].rotate_left(RHO[x][y]);
        }
    }
    for y in 0..5 {
        for x in 0..5 {
            st[x + 5 * y] = b[x + 5 * y] ^ (!b[(x + 1) % 5 + 5 * y] & b[(x + 2) % 5 + 5 * y]);
        }
    }
    st[0] ^= rc;
    st
}

/// SplitMix64 step.
fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// Run `samples` uniformly random pairs `(s, s ^ a_0)` (SplitMix64 seeded by
/// `seed`) through the trail's `r` real rounds (round constants `RC[0..r]`)
/// and count the pairs whose difference after round `i` equals `a_i` for
/// every `i = 1..=r`. Returns `(hits, samples)`.
pub fn sample_trail_probability(trail: &Trail, samples: u64, seed: u64) -> (u64, u64) {
    let r = trail.rounds();
    assert!(r <= 24);
    let mut prng = seed;
    let mut hits = 0;
    for _ in 0..samples {
        let mut s = [0u64; 25];
        for lane in s.iter_mut() {
            *lane = splitmix64(&mut prng);
        }
        let mut t = s;
        for (lt, l0) in t.iter_mut().zip(&trail.states[0]) {
            *lt ^= l0;
        }
        let mut ok = true;
        for (i, rc) in RC.iter().enumerate().take(r) {
            s = round(&s, *rc);
            t = round(&t, *rc);
            if (0..25).any(|k| s[k] ^ t[k] != trail.states[i + 1][k]) {
                ok = false;
                break;
            }
        }
        hits += u64::from(ok);
    }
    (hits, samples)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn random_state(prng: &mut u64) -> State {
        let mut s = [0u64; 25];
        for l in s.iter_mut() {
            *l = splitmix64(prng);
        }
        s
    }

    #[test]
    fn keccak_trails_tables_match_sha3() {
        assert_eq!(RHO, crate::hash::sha3::RHO_OFFSETS);
        assert_eq!(RC, crate::hash::sha3::RC);
    }

    #[test]
    fn keccak_trails_round_matches_reference() {
        let mut p = 7;
        for i in 0..64 {
            let s = random_state(&mut p);
            let mut r = s;
            crate::hash::sha3::keccak_round(&mut r, RC[i % 24]);
            assert_eq!(round(&s, RC[i % 24]), r);
        }
        // 24 rounds of `round` equal keccak_f.
        let s = random_state(&mut p);
        let mut a = s;
        crate::hash::sha3::keccak_f(&mut a);
        let mut b = s;
        for rc in RC {
            b = round(&b, rc);
        }
        assert_eq!(a, b);
    }

    #[test]
    fn keccak_trails_lambda_is_linear_part_of_round() {
        // round(s) ^ round(s ^ d) agrees with lambda(d) before chi: check via
        // linearity of lambda and its inverse.
        let mut p = 11;
        for _ in 0..64 {
            let s = random_state(&mut p);
            let t = random_state(&mut p);
            let mut x = [0u64; 25];
            for k in 0..25 {
                x[k] = s[k] ^ t[k];
            }
            let (ls, lt, lx) = (lambda(&s), lambda(&t), lambda(&x));
            for k in 0..25 {
                assert_eq!(ls[k] ^ lt[k], lx[k]);
            }
            assert_eq!(lambda_inv(&lambda(&s)), s);
            assert_eq!(lambda(&lambda_inv(&s)), s);
            assert_eq!(theta_inv(&theta(&s)), s);
        }
    }

    #[test]
    fn keccak_trails_kernel_theta_identity() {
        for i in (0..3200).step_by(7) {
            let o = orbital(i);
            assert!(in_kernel(&o));
            assert_eq!(theta(&o), o);
        }
        let mut s = [0u64; 25];
        s[0] = 1;
        assert!(!in_kernel(&s));
        assert_ne!(theta(&s), s);
    }

    #[test]
    fn keccak_trails_chi_ddt_weights() {
        assert_eq!(row_weight(0), 0);
        for x in 0..5 {
            assert_eq!(row_weight(1 << x), 2);
            assert_eq!(row_weight(((0b11u8 << x) | (0b11u8 >> (5 - x))) & 31), 3);
        }
        assert_eq!(row_weight(0b11111), 4);
        assert!((0..32u8).all(|a| row_weight(a) <= 4));
        let d = ddt();
        for a in 0..32u8 {
            let outs = compatible_outputs(a);
            assert_eq!(outs.len(), 1usize << row_weight(a));
            // Uniform: every compatible output has probability 2^-w.
            for &b in &outs {
                assert_eq!(d[a as usize][b as usize] as u32, 32 >> row_weight(a));
            }
            // Affine: closed under x ^ y ^ z.
            for &u in &outs {
                for &v in &outs {
                    for &w in &outs {
                        assert!(outs.contains(&(u ^ v ^ w)));
                    }
                }
            }
        }
        assert_eq!(row_weight_rev(0), 0);
        assert_eq!(row_weight_rev(1), 2);
    }

    #[test]
    fn keccak_trails_two_round_minimum_is_8() {
        let cores = kernel_two_round_cores(1);
        assert_eq!(cores.len(), 3200);
        for (w, t) in &cores {
            assert_eq!(*w, 8);
            assert!(t.is_valid());
            assert_eq!(t.core_weight(), 8);
            assert_eq!(t.weight(), 8);
            assert_eq!(t.round_weights(), vec![4, 4]);
        }
        let rep = kernel_two_round_search(2, u64::MAX);
        assert!(rep.complete);
        assert_eq!(rep.best_weight, Some(8));
        assert_eq!(rep.best_by_orbitals[0], Some(8));
        assert!(rep
            .best_cores
            .iter()
            .all(|t| t.is_valid() && t.weight() == 8));
    }

    #[test]
    fn keccak_trails_two_round_sampled_probability() {
        let (_, t) = &kernel_two_round_cores(1)[0];
        let (hits, n) = sample_trail_probability(t, 1 << 20, 2026);
        let expect = n as f64 / 256.0;
        let sigma = (n as f64 * (1.0 / 256.0) * (255.0 / 256.0)).sqrt();
        assert!(
            (hits as f64 - expect).abs() <= 3.0 * sigma,
            "hits {hits}, expected {expect} +- {sigma}"
        );
    }

    #[test]
    fn keccak_trails_three_round_one_orbital_consistent() {
        let rep = kernel_three_round_cores(1, u64::MAX);
        assert!(rep.complete);
        assert_eq!(rep.examined, 3200);
        assert_eq!(rep.skipped, 0);
        assert_eq!(rep.a2_candidates, 3200 * 16);
        for t in &rep.best_cores {
            assert!(t.is_valid());
            assert!(in_kernel(&t.states[1]) && in_kernel(&t.states[2]));
            assert_eq!(Some(t.core_weight()), rep.best_weight);
            assert_eq!(t.weight(), t.core_weight());
        }
        // Computed by this search (literature minimum for 3 rounds: 32).
        assert_eq!(rep.best_any_a2_weight, Some(32));
        assert!(rep.best_any_a2_count >= 1);
        for t in &rep.best_any_a2_cores {
            assert!(t.is_valid());
            assert!(in_kernel(&t.states[1]));
            assert_eq!(t.core_weight(), 32);
            assert_eq!(t.weight(), 32);
        }
    }

    #[test]
    fn keccak_trails_budget_stops() {
        let rep = kernel_two_round_search(2, 100);
        assert_eq!(rep.examined, 100);
        assert!(!rep.complete);
    }
}
