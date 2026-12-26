//! Differential-characteristic search for step-reduced SHA-2 with
//! generalized conditions, in the style of de Cannière and Rechberger
//! ("Finding SHA-1 characteristics", ASIACRYPT 2006) and Mendel, Nad and
//! Schläffer ("Finding SHA-2 characteristics: searching through a
//! minefield of contradictions", ASIACRYPT 2011).
//!
//! # Model
//!
//! A [`Characteristic`] over `n` steps holds one [`GcWord`] (generalized
//! conditions, see [`local_collision`](super::local_collision)) for each of
//!
//! * `A_t`, `E_t` for `t = -4..n-1` (`A_t`, `E_t` are the registers *after*
//!   step `t`; `A_{-1..-4}`, `E_{-1..-4}` are the chaining value
//!   `a, b, c, d` and `e, f, g, h`), and `W_t` for `t = 0..n-1`;
//! * per step `t` the auxiliary words `S0_t = Sigma0(A_{t-1})`,
//!   `S1_t = Sigma1(E_{t-1})`, `MJ_t = Maj(A_{t-1}, A_{t-2}, A_{t-3})`,
//!   `CH_t = Ch(E_{t-1}, E_{t-2}, E_{t-3})`;
//! * per expanded word `t >= 16` the words `s0_t = sigma0(W_{t-15})` and
//!   `s1_t = sigma1(W_{t-2})`.
//!
//! The constraints are: one bitwise constraint per `Sigma`/`sigma`, `Maj`,
//! `Ch`, and the modular sums (the step equations of Mendel, Nad and
//! Schläffer, with no intermediate `T1`/`T2` word)
//!
//! * `E_t = A_{t-4} + E_{t-4} + S1_t + CH_t + K_t + W_t` (six summands),
//! * `A_t = E_t - A_{t-4} + S0_t + MJ_t`, written
//!   `E_t + ~A_{t-4} + S0_t + MJ_t + 1` (five summands; `~` complements both
//!   members' bits),
//! * `W_t = s1_t + W_{t-7} + s0_t + W_{t-16}` for `t >= 16`.
//!
//! (An earlier layout with `T1_t` as its own word lost the modular
//! difference of `T1_t` between the two sums that share it: a `+8` forced by
//! one sum and a `-8` forced by the other both have XOR patterns in every
//! bit's projection. Folding `T1` away removes that blind spot; the same
//! kind of loss remains wherever an auxiliary word is shared, e.g. `S1_t`.)
//!
//! # Propagation ([`propagate`])
//!
//! * **Bitwise constraints**, per bitslice (three input bits, one output
//!   bit; a `shr` input beyond the word is the constant 0): every
//!   combination of allowed input pairs and output pair that is consistent
//!   with the function in *both* members survives, and every position is
//!   intersected with the projection of the survivors. Exact per bitslice.
//! * **Modular sums** with `k <= 6` summands (a nonzero constant counts as
//!   one): bitsliced with carry *pairs* `(c, c')`, `c, c' in 0..k-1`, as
//!   state. A forward pass computes the carry pairs reachable from bit 0,
//!   a backward pass keeps only those from which the remaining bits can be
//!   completed, and then each summand bit and the output bit is intersected
//!   with the pairs that occur in a surviving (carry in, bits, carry out)
//!   combination. For one sum over independent bit sets this is the exact
//!   projection (checked by brute force on small widths in the tests).
//! * **Fixpoint** by a work queue of constraints keyed by the words they
//!   read; a word that changes re-queues its constraints. An empty bit set
//!   anywhere is a contradiction.
//! * **"At least one difference" groups** ([`Characteristic::differ`]): a
//!   group of words of which at least one bit must differ (so that the
//!   all-equal characteristic is not a solution). Empty group: contradiction;
//!   exactly one bit not already equal: that bit is forced to differ.
//! * **Two-bit conditions** (Mendel, Nad and Schläffer 2011). After the
//!   queue empties, every bitslice of a `Sigma`, `sigma`, `Ch` and `Maj`
//!   constraint is scanned. A position is a *candidate* when its condition
//!   is exactly `-` or exactly `x` (difference known, value unknown). For
//!   every two candidates `p, q` of the bitslice, the surviving combinations
//!   are projected on the member-1 values `(v_p, v_q)`; if that projection
//!   is exactly `{00, 11}` the edge `v_p xor v_q = 0` is recorded, if it is
//!   exactly `{01, 10}` the edge `v_p xor v_q = 1`. Typical sources: an XOR
//!   bitslice with two known values and two candidates (`Sigma`/`sigma`
//!   output fixed or signed, one input fixed), `Ch` with `e = x` and output
//!   `-`/`x` (`f = g` / `f != g`), `Maj` with one input `x`
//!   (the other two equal / different). Edges only narrow a branch, so they
//!   persist until the search backtracks past them. All edges go into a
//!   union-find with parities, together with an edge to a constant node for
//!   every endpoint whose member-1 value is fixed; an odd cycle is a
//!   contradiction, and every endpoint in the class of the constant node
//!   gets its member-1 value fixed (its member-2 value follows from its
//!   known difference). A cycle of edges coming from *different* bitslices
//!   is what single-bitslice propagation cannot see (test
//!   `c1_two_bit_odd_cycle_needs_union_find`).
//!
//! # Search ([`search`])
//!
//! Guess-and-determine in three kinds of decisions over the bits of `A`,
//! `E`, `W`: phase 1 decides undetermined differences (`-` first, `x` on
//! backtrack; state words before message words, random order within each
//! by seed), phase 2 the signs of `x` bits (`u`/`n`, random order and
//! first choice), phase 3 the values of `-` bits (`0`/`1`; bits with the
//! most two-bit edges first, then in step order, least significant bit
//! first, random first value). Auxiliary words left undetermined are
//! decided last. After every decision the propagation runs; a
//! contradiction undoes the decision (word snapshots) and tries the other
//! value, and when both fail the search backtracks further. After `R`
//! contradictions the search restarts from the start characteristic with
//! `R` multiplied by a growth factor; bits whose first value contradicted
//! are kept in a *critical* list decided first after a restart. A failure
//! that would backtrack from a later phase into an earlier one restarts
//! instead ([`SearchOptions::restart_on_phase_cross`]). Decisions, restarts
//! and wall time are budgeted. When every bit is a single pair, every
//! constraint holds for the concrete values (each constraint's propagation
//! is exact on fully determined inputs), so the pair is read off and
//! re-checked by direct evaluation ([`satisfies`]) and, for a shared
//! chaining value, through the IR
//! ([`semi_free_start::verify`](super::semi_free_start::verify)).
//!
//! **Phase order.** By default ([`SearchOptions::eager_signs`]) the sign of
//! an `x` bit of `A`, `E`, `W` is decided as soon as the bit becomes `x`,
//! so phases 1 and 2 interleave per bit and phase 3 starts once every
//! difference is signed. The strictly sequential order (all of phase 1,
//! then all of phase 2) is kept as an option because it did not work here:
//! on the 9-step local-collision start (control C2) every phase-1
//! characteristic it completed was refuted by the first sign decision
//! (both signs), 543 times in a 30 s run of seed 1, and adding sign probing
//! at each completed phase-1 characteristic ([`SearchOptions::probe_leaf`])
//! refuted all 51,120 of them in 60 s; neither produced a pair. The
//! modular relations that tie the words of a local collision together
//! (e.g. `Delta S0(A_0) + Delta MJ_1 = Delta S1(E_4) + Delta CH_5` for a
//! collision starting at step 0) are only visible to the sums once the
//! differences are signed. With interleaved signs the same start gave a
//! pair for each of seeds 1..10 in 0.2..14 s (one run each, development
//! host; see the tests and the driver `examples/sha2_characteristic_search.rs`).
//!
//! # Staged search
//!
//! Following the published SHA-2 tools (Mendel, Nad and Schläffer 2011,
//! 2013), which first fix a starting point and then search the dense part
//! of the state, the search can run in two stages (all off by default;
//! [`search`] with default options behaves exactly as before):
//!
//! * **Message stage** ([`message_search`]): from [`message_start`] (`W_t`
//!   `?` for `t` in the word set, `-` otherwise, expanded words included;
//!   one difference group) only the schedule constraints are propagated
//!   ([`PropConfig::schedule_only`]). A depth-first search decides the
//!   differences (`-` first) and signs (first sign by seed) of the `W`
//!   bits in word-index order, least significant bit first, and never
//!   decides values. Backtracking from a solution enumerates further ones,
//!   each differing from the earlier ones in at least one signed bit (in
//!   practice the next solutions usually differ only in a few signs, often
//!   of bit 31). The message stage also turns on
//!   [`PropConfig::xor_linear`]: per `sigma`/`Sigma` constraint, Gaussian
//!   elimination on the XOR-difference system (exact for that system; test
//!   `xor_linear_is_exact_projection`). Without it the word set
//!   {7,8,12,15,17} at 21 steps ran out of a 600 s budget (7.66M
//!   decisions) although it has solutions: `W_12` and `W_19` equal force
//!   `sigma1(W_17)` equal, and only a linear solve sees that this forces
//!   `W_17` equal. With it the same case gives a solution in 0.01 s.
//! * **Staged start** ([`staged_start`], [`staged_start_propagated`]):
//!   `W` fixed to the signed message differences (values unknown), chaining
//!   equal and free, `A_t`/`E_t` `?` inside optional step windows and `-`
//!   outside (the last four steps always `-`).
//! * **Dense part first** ([`DecisionOrder::StepOrder`]): phase 1 decides
//!   `A`/`E` bits in step order, `E_t` before `A_t`, LSB first, then `W`.
//!
//! Measured (single runs, development host, SHA-256; decision budgets):
//!
//! * At 20 steps the schedule does not constrain {5,6,7,8,13}; the message
//!   stage returns weight-1 patterns (a single bit of `W_13`), which admit
//!   no local collision. The message stage cannot pick a state-feasible
//!   pattern when the schedule says nothing.
//! * State stage from the signed message differences of pairs found by
//!   the plain search (all-`?` start, seeds 1..3): with step order it
//!   found pairs on the seed-2 pattern for state seeds 1, 2, 3 (96,250,
//!   770, 12,541 decisions), on the seed-3 pattern for seeds 2, 3 (67,215,
//!   21,985) and on the seed-1 pattern for none of 3 within 100,000
//!   decisions. The default order on the same starts: seed-1 pattern 2 of
//!   3 (43,257, 14,824 decisions), seed-2 pattern 3 of 3 (3,571, 558,
//!   78,806). Step order was not better than the default order here. The
//!   windows `A 5..=5`, `E 5..=9` changed nothing: propagation of the fixed
//!   message differences already forces the state outside them to `-` (the
//!   propagated templates are identical). `E` before or `A` before within
//!   a step gave identical decision counts. Fixing the message differences
//!   made the state stage slower than the plain search, which found the
//!   same pairs in 828..8,091 decisions.
//! * Route-1 pairs (`semi_free_start::sfs_by_local_collision`) have dense
//!   signed `W_6`, `W_7` and all 32 bits of `A_5`, `E_5`, `E_6`, `E_9`
//!   flipping (difference `+-1` with a full carry chain); the state stage
//!   from their message differences did not finish in 60 s (about 110,000
//!   decisions), as expected for a phase 1 that tries `-` first.
//! * Message stage, seed 1, up to 3 solutions, 2M decisions:
//!   {7,8,12,15,17} has solutions at 21 steps (weight 27: `W_12` 1,
//!   `W_15` 7, `W_17` 19 bits), 23 (weight 1, one bit of `W_8`) and 24
//!   (weight 49), and ran out of budget at 27; {8,9,13,16,18} ran out of
//!   budget at 24 and 27 and is refuted at 30 by propagation alone (`W_20`
//!   equal forces `W_18` equal, then `W_25`, `W_16`, `W_24`, `W_29` force
//!   `W_9`, `W_16`, `W_8`, `W_13` equal). A likely cause of the budget
//!   cases (not tested): the word-index order decides words that are
//!   determined by later words (e.g. `W_8` through `sigma0(W_8) = -W_16`
//!   at 24 steps) before those words, and the chronological depth-first
//!   search without learning does not recover. The first solution is the
//!   lowest in that order, not of lowest weight: at 21 steps a single bit
//!   in `W_7` (read by no expanded word before `W_22`) is a solution of
//!   weight 1.
//! * Staged, {7,8,12,15,17}, 21 steps, step order, 2M decisions: with
//!   one difference group (as specified) every message solution found
//!   (seeds 1, 2; up to 3 solutions) has `W_7`, `W_8` equal, so the state
//!   may differ only from step 12 and must be equal again after step 17;
//!   propagation of the staged start refutes it at once (no windows: at
//!   `A_18`; windows `A 7..9`, `E 7..13`: at `A_12`). With
//!   [`MessageOptions::every_word`] (one group per word; weight 29: one
//!   bit 31 in each of `W_7`, `W_8`, `W_12`, plus `W_15` 7 and `W_17` 19
//!   bits) the template is consistent and the state stage ran to the
//!   decision budget in phase 2 for seeds 1 and 2 (about 1,000 s each;
//!   118 and 71 `?` left, last contradictions in `A_12` and `E_9`);
//!   with windows `A 7..9`, `E 7..13` (seed 1) the counts were identical
//!   to the run without windows (propagation forces the same template).
//!   The open bits at the budget were in `A_8` and `E_8..E_12`. No pair
//!   at 21 steps or more.
//!   Budget-limited runs repeat bit for bit (two concurrent runs of the
//!   same 30,000-decision case: identical counts and final characteristic).
//!
//! # What is and is not claimed
//!
//! * Propagation is *sound*: it never removes a pair that occurs in a
//!   solution of the constraint system (each step only intersects with
//!   exact per-constraint projections). It is not *complete*: correlations
//!   between constraints beyond the two-bit edges are dropped, so an
//!   inconsistent characteristic can pass [`is_consistent`].
//! * A `Contradiction` outcome of [`search`] after the search space of one
//!   restart was exhausted is a proof that no pair satisfies the start
//!   characteristic (the three phases branch over complementary sets).
//!   `Budget` says nothing.
//! * A `Pair` outcome is a concrete pair, re-checked independently of the
//!   propagation. Step counts are only claimed where
//!   `semi_free_start::verify` accepted the pair.
//! * The search does not encode any published characteristic or value
//!   conditions; the start characteristic fixes only which words may differ
//!   and where the state must be equal.

use super::local_collision::{Gc, GcWord, Sha2Params};
use super::semi_free_start::{verify, SfsCollision};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use std::collections::{HashMap, VecDeque};
use std::fmt;
use std::sync::Arc;
use std::time::Instant;

// ── Word layout ──────────────────────────────────────────────────────────

/// What a word of the characteristic stands for.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum WordKind {
    /// `A_t` (register after step `t`).
    A,
    /// `E_t`.
    E,
    /// Message word `W_t`.
    W,
    /// `Sigma0(A_{t-1})`.
    S0,
    /// `Sigma1(E_{t-1})`.
    S1,
    /// `Maj(A_{t-1}, A_{t-2}, A_{t-3})`.
    Mj,
    /// `Ch(E_{t-1}, E_{t-2}, E_{t-3})`.
    Ch,
    /// Schedule `sigma0(W_{t-15})`.
    Ss0,
    /// Schedule `sigma1(W_{t-2})`.
    Ss1,
}

const AUX_PER_STEP: usize = 4;
const AUX_KINDS: [WordKind; AUX_PER_STEP] =
    [WordKind::S0, WordKind::S1, WordKind::Mj, WordKind::Ch];

#[derive(Clone, Copy, Debug)]
enum Shift {
    Rot(usize),
    Shr(usize),
}

#[derive(Clone, Copy, Debug)]
enum BoolFn {
    Xor,
    Ch,
    Maj,
}

impl BoolFn {
    fn eval(self, x: bool, y: bool, z: bool) -> bool {
        match self {
            BoolFn::Xor => x ^ y ^ z,
            BoolFn::Ch => {
                if x {
                    y
                } else {
                    z
                }
            }
            BoolFn::Maj => (x & y) | (x & z) | (y & z),
        }
    }
}

#[derive(Clone, Debug)]
enum Con {
    /// `out[i] = src[i+s0] ^ src[i+s1] ^ src[i+s2]` (rotations or shifts).
    Xor3 {
        src: usize,
        sh: [Shift; 3],
        out: usize,
    },
    /// `out[i] = f(x[i], y[i], z[i])`.
    Bool3 {
        f: BoolFn,
        x: usize,
        y: usize,
        z: usize,
        out: usize,
    },
    /// `out = sum(ops) + konst` modulo `2^w`; an operand `(id, true)` is
    /// the complement `~id`.
    Add {
        ops: Vec<(usize, bool)>,
        konst: u64,
        out: usize,
    },
}

impl Con {
    fn words(&self) -> Vec<usize> {
        match self {
            Con::Xor3 { src, out, .. } => vec![*src, *out],
            Con::Bool3 { x, y, z, out, .. } => vec![*x, *y, *z, *out],
            Con::Add { ops, out, .. } => {
                let mut v: Vec<usize> = ops.iter().map(|o| o.0).collect();
                v.push(*out);
                v
            }
        }
    }
}

/// The constraint system of `n` steps (shared by all clones).
#[derive(Debug)]
struct Model {
    n: usize,
    w: usize,
    nwords: usize,
    cons: Vec<Con>,
    adj: Vec<Vec<usize>>,
    kinds: Vec<(WordKind, isize)>,
    /// Index of the first message-schedule constraint (all constraints
    /// from here on belong to the expansion `W_t`, `t >= 16`).
    first_sched: usize,
}

impl Model {
    fn a(n: usize, t: isize) -> usize {
        let _ = n;
        (t + 4) as usize
    }
    fn e(n: usize, t: isize) -> usize {
        n + 4 + (t + 4) as usize
    }
    fn wt(n: usize, t: usize) -> usize {
        2 * (n + 4) + t
    }
    fn aux(n: usize, t: usize, j: usize) -> usize {
        2 * (n + 4) + n + AUX_PER_STEP * t + j
    }
    fn sched(n: usize, t: usize, j: usize) -> usize {
        2 * (n + 4) + n + AUX_PER_STEP * n + 2 * (t - 16) + j
    }

    fn build(p: &Sha2Params, n: usize) -> Model {
        assert!(n >= 1 && n <= p.k.len(), "step count out of range");
        let w = p.w;
        let nwords = 2 * (n + 4) + n + AUX_PER_STEP * n + 2 * n.saturating_sub(16);
        let mut kinds = vec![(WordKind::A, 0isize); nwords];
        for t in -4..n as isize {
            kinds[Self::a(n, t)] = (WordKind::A, t);
            kinds[Self::e(n, t)] = (WordKind::E, t);
        }
        for t in 0..n {
            kinds[Self::wt(n, t)] = (WordKind::W, t as isize);
            for (j, k) in AUX_KINDS.iter().enumerate() {
                kinds[Self::aux(n, t, j)] = (*k, t as isize);
            }
        }
        for t in 16..n {
            kinds[Self::sched(n, t, 0)] = (WordKind::Ss0, t as isize);
            kinds[Self::sched(n, t, 1)] = (WordKind::Ss1, t as isize);
        }
        let rot3 = |r: [usize; 3]| [Shift::Rot(r[0]), Shift::Rot(r[1]), Shift::Rot(r[2])];
        let small = |r: [usize; 3]| [Shift::Rot(r[0]), Shift::Rot(r[1]), Shift::Shr(r[2])];
        let mut cons = Vec::new();
        for t in 0..n {
            let ti = t as isize;
            let (a, e) = (|d: isize| Self::a(n, ti - d), |d: isize| Self::e(n, ti - d));
            let s0 = Self::aux(n, t, 0);
            let s1 = Self::aux(n, t, 1);
            let mj = Self::aux(n, t, 2);
            let chw = Self::aux(n, t, 3);
            cons.push(Con::Xor3 {
                src: a(1),
                sh: rot3(p.big0),
                out: s0,
            });
            cons.push(Con::Xor3 {
                src: e(1),
                sh: rot3(p.big1),
                out: s1,
            });
            cons.push(Con::Bool3 {
                f: BoolFn::Maj,
                x: a(1),
                y: a(2),
                z: a(3),
                out: mj,
            });
            cons.push(Con::Bool3 {
                f: BoolFn::Ch,
                x: e(1),
                y: e(2),
                z: e(3),
                out: chw,
            });
            cons.push(Con::Add {
                ops: vec![
                    (a(4), false),
                    (e(4), false),
                    (s1, false),
                    (chw, false),
                    (Self::wt(n, t), false),
                ],
                konst: p.k[t],
                out: e(0),
            });
            cons.push(Con::Add {
                ops: vec![(e(0), false), (a(4), true), (s0, false), (mj, false)],
                konst: 1,
                out: a(0),
            });
        }
        let first_sched = cons.len();
        for t in 16..n {
            let ss0 = Self::sched(n, t, 0);
            let ss1 = Self::sched(n, t, 1);
            cons.push(Con::Xor3 {
                src: Self::wt(n, t - 15),
                sh: small(p.small0),
                out: ss0,
            });
            cons.push(Con::Xor3 {
                src: Self::wt(n, t - 2),
                sh: small(p.small1),
                out: ss1,
            });
            cons.push(Con::Add {
                ops: vec![
                    (ss1, false),
                    (Self::wt(n, t - 7), false),
                    (ss0, false),
                    (Self::wt(n, t - 16), false),
                ],
                konst: 0,
                out: Self::wt(n, t),
            });
        }
        let mut adj = vec![Vec::new(); nwords];
        for (ci, c) in cons.iter().enumerate() {
            for wd in c.words() {
                if !adj[wd].contains(&ci) {
                    adj[wd].push(ci);
                }
            }
        }
        Model {
            n,
            w,
            nwords,
            cons,
            adj,
            kinds,
            first_sched,
        }
    }

    fn name(&self, id: usize) -> String {
        let (k, t) = self.kinds[id];
        match k {
            WordKind::A => format!("A{t}"),
            WordKind::E => format!("E{t}"),
            WordKind::W => format!("W{t}"),
            WordKind::S0 => format!("S0_{t}"),
            WordKind::S1 => format!("S1_{t}"),
            WordKind::Mj => format!("MJ_{t}"),
            WordKind::Ch => format!("CH_{t}"),
            WordKind::Ss0 => format!("s0_{t}"),
            WordKind::Ss1 => format!("s1_{t}"),
        }
    }

    fn word_by_name(&self, s: &str) -> Option<usize> {
        (0..self.nwords).find(|&i| self.name(i) == s)
    }

    fn is_primary(&self, id: usize) -> bool {
        matches!(self.kinds[id].0, WordKind::A | WordKind::E | WordKind::W)
    }
}

// ── Carry grids for the modular sums ─────────────────────────────────────

/// Grid row stride: a pair `(s, s')` is bit `16 s + s'` of a 256-bit set.
/// Per-bit totals of up to six summands plus a carry are at most
/// `6 + 5 = 11`, so no coordinate reaches 16 and shifts never wrap rows.
const STRIDE: u32 = 16;
const GR: u32 = 12;

/// A set of integer pairs `(s, s')`, `0 <= s, s' < 12`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Grid {
    lo: u128,
    hi: u128,
}

impl Grid {
    const ORIGIN: Grid = Grid { lo: 1, hi: 0 };

    fn set(&mut self, i: u32) {
        if i < 128 {
            self.lo |= 1 << i;
        } else {
            self.hi |= 1 << (i - 128);
        }
    }

    fn of_gc(g: Gc) -> Grid {
        let mut r = Grid::default();
        for (x, y) in g.pairs() {
            r.set(x as u32 * STRIDE + y as u32);
        }
        r
    }

    fn is_empty(&self) -> bool {
        self.lo == 0 && self.hi == 0
    }

    fn and(self, o: Grid) -> Grid {
        Grid {
            lo: self.lo & o.lo,
            hi: self.hi & o.hi,
        }
    }

    fn or(self, o: Grid) -> Grid {
        Grid {
            lo: self.lo | o.lo,
            hi: self.hi | o.hi,
        }
    }

    fn intersects(&self, o: &Grid) -> bool {
        self.lo & o.lo != 0 || self.hi & o.hi != 0
    }

    fn shl(self, s: u32) -> Grid {
        if s == 0 {
            self
        } else if s >= 128 {
            Grid {
                lo: 0,
                hi: self.lo << (s - 128),
            }
        } else {
            Grid {
                lo: self.lo << s,
                hi: (self.hi << s) | (self.lo >> (128 - s)),
            }
        }
    }

    fn shift(self, r: u32, c: u32) -> Grid {
        self.shl(r * STRIDE + c)
    }

    fn count(&self) -> u32 {
        self.lo.count_ones() + self.hi.count_ones()
    }

    fn for_bits(self, mut f: impl FnMut(u32)) {
        let mut l = self.lo;
        while l != 0 {
            f(l.trailing_zeros());
            l &= l - 1;
        }
        let mut h = self.hi;
        while h != 0 {
            f(128 + h.trailing_zeros());
            h &= h - 1;
        }
    }

    /// Minkowski sum.
    fn mink(self, o: Grid) -> Grid {
        let (big, small) = if self.count() >= o.count() {
            (self, o)
        } else {
            (o, self)
        };
        let mut acc = Grid::default();
        small.for_bits(|i| acc = acc.or(big.shl(i)));
        acc
    }

    /// `{(s >> 1, s' >> 1)}`.
    fn halve(self) -> Grid {
        let mut out = Grid::default();
        self.for_bits(|i| out.set((i / STRIDE >> 1) * STRIDE + ((i % STRIDE) >> 1)));
        out
    }

    /// All totals whose halves lie in `self`.
    fn unhalve(self) -> Grid {
        let mut out = Grid::default();
        self.for_bits(|i| {
            let (r, c) = (i / STRIDE, i % STRIDE);
            for dr in 0..2 {
                if 2 * r + dr < GR {
                    out.set((2 * r + dr) * STRIDE + 2 * c);
                    out.set((2 * r + dr) * STRIDE + 2 * c + 1);
                }
            }
        });
        out
    }

    fn par_table() -> &'static [Grid; 4] {
        static T: std::sync::OnceLock<[Grid; 4]> = std::sync::OnceLock::new();
        T.get_or_init(|| {
            let mut t = [Grid::default(); 4];
            for r in 0..GR {
                for c in 0..GR {
                    t[((r & 1) | (c & 1) << 1) as usize].set(r * STRIDE + c);
                }
            }
            t
        })
    }

    /// Totals whose parity pair `(s & 1, s' & 1)` lies in `g`.
    fn par_mask(g: Gc) -> Grid {
        let t = Self::par_table();
        (0..4)
            .filter(|&p| g.0 >> p & 1 == 1)
            .fold(Grid::default(), |m, p| m.or(t[p]))
    }

    /// Parity pairs present.
    fn parities(&self) -> Gc {
        let t = Self::par_table();
        Gc((0..4)
            .filter(|&p| self.intersects(&t[p]))
            .fold(0u8, |m, p| m | 1 << p))
    }
}

fn flip(g: Gc) -> Gc {
    g.map1(|x| !x)
}

// ── Characteristic ───────────────────────────────────────────────────────

const MEMBER1_ZERO: u8 = 0b0101;
const MEMBER1_ONE: u8 = 0b1010;

/// A propagation failure: the word and bit where a set became empty, or
/// the reason (odd parity cycle, empty difference group).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Contradiction {
    /// Word name (`A5`, `S1_3`, ...), empty if not tied to a word.
    pub word: String,
    /// Bit position (0 if not tied to a bit).
    pub bit: usize,
    /// What failed.
    pub reason: String,
}

impl fmt::Display for Contradiction {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} at {}[{}]", self.reason, self.word, self.bit)
    }
}

/// Counters of one propagation call.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Stats {
    /// Constraint revisions.
    pub revisions: u64,
    /// Bit sets narrowed.
    pub bits_changed: u64,
    /// Two-bit edges added.
    pub edges_added: u64,
    /// Outer passes (queue, groups, two-bit).
    pub passes: u64,
}

impl Stats {
    fn add(&mut self, o: &Stats) {
        self.revisions += o.revisions;
        self.bits_changed += o.bits_changed;
        self.edges_added += o.edges_added;
        self.passes += o.passes;
    }
}

/// Propagation options.
#[derive(Clone, Copy, Debug)]
pub struct PropConfig {
    /// Extract and use two-bit conditions.
    pub two_bit: bool,
    /// Only the message-schedule constraints (`sigma0`, `sigma1` and the
    /// expansion sums for `t >= 16`) are active; the step constraints are
    /// skipped (used by [`message_search`]). A subset of sound revisions is
    /// sound.
    pub schedule_only: bool,
    /// XOR-difference linear propagation of the `Sigma`/`sigma`
    /// constraints: the XOR difference of the output is the same linear map
    /// of the XOR difference of the input, so the bits whose difference is
    /// known (`-` or `x` subsets) give a linear system over GF(2) per
    /// constraint; Gaussian elimination finds every difference it implies
    /// and every inconsistency (exact projection of that system). Off by
    /// default (the search's behaviour is unchanged); on in
    /// [`message_search`].
    pub xor_linear: bool,
}

impl Default for PropConfig {
    fn default() -> Self {
        PropConfig {
            two_bit: true,
            schedule_only: false,
            xor_linear: false,
        }
    }
}

/// Generalized conditions on every word of an `n`-step SHA-2 computation
/// pair (see the module docs for the words and constraints).
#[derive(Clone, Debug)]
pub struct Characteristic {
    /// Hash parameters.
    pub params: Sha2Params,
    model: Arc<Model>,
    bits: Vec<Gc>,
    /// Groups of word ids of which at least one bit must differ.
    pub differ: Vec<Vec<usize>>,
    /// Exact modular differences: member 2 of word `id` is member 1 plus
    /// `delta` modulo the word width.
    modular_differences: Vec<(usize, u64)>,
    edges: Vec<(u32, u32, bool)>,
    edge_set: HashMap<(u32, u32), bool>,
    edge_count: Vec<u16>,
}

impl Characteristic {
    /// All words unconstrained (`?`).
    pub fn new(p: &Sha2Params, n: usize) -> Characteristic {
        let model = Arc::new(Model::build(p, n));
        let size = model.nwords * p.w;
        Characteristic {
            params: p.clone(),
            model,
            bits: vec![Gc::ANY; size],
            differ: Vec::new(),
            modular_differences: Vec::new(),
            edges: Vec::new(),
            edge_set: HashMap::new(),
            edge_count: vec![0; size],
        }
    }

    /// Number of steps.
    pub fn steps(&self) -> usize {
        self.model.n
    }

    /// Word width.
    pub fn width(&self) -> usize {
        self.model.w
    }

    /// Number of words (including auxiliary ones).
    pub fn num_words(&self) -> usize {
        self.model.nwords
    }

    /// Id of `A_t`, `t in -4..n`.
    pub fn id_a(&self, t: isize) -> usize {
        Model::a(self.model.n, t)
    }

    /// Id of `E_t`, `t in -4..n`.
    pub fn id_e(&self, t: isize) -> usize {
        Model::e(self.model.n, t)
    }

    /// Id of `W_t`, `t in 0..n`.
    pub fn id_w(&self, t: usize) -> usize {
        Model::wt(self.model.n, t)
    }

    /// Id of an auxiliary word of step `t` by kind (`S0, S1, Mj, Ch`).
    pub fn id_aux(&self, kind: WordKind, t: usize) -> usize {
        let j = AUX_KINDS
            .iter()
            .position(|k| *k == kind)
            .expect("auxiliary kind");
        Model::aux(self.model.n, t, j)
    }

    /// Name of a word (`A5`, `E-1`, `W3`, `CH_4`, ...).
    pub fn word_name(&self, id: usize) -> String {
        self.model.name(id)
    }

    /// Word id from its name.
    pub fn word_id(&self, name: &str) -> Option<usize> {
        self.model.word_by_name(name)
    }

    /// Kind and step index of a word.
    pub fn word_kind(&self, id: usize) -> (WordKind, isize) {
        self.model.kinds[id]
    }

    /// The conditions of word `id`.
    pub fn word(&self, id: usize) -> GcWord {
        let w = self.model.w;
        GcWord {
            bits: self.bits[id * w..(id + 1) * w].to_vec(),
        }
    }

    /// Replace the conditions of word `id`.
    pub fn set_word(&mut self, id: usize, g: &GcWord) {
        let w = self.model.w;
        assert_eq!(g.width(), w);
        self.bits[id * w..(id + 1) * w].copy_from_slice(&g.bits);
    }

    /// Condition of one bit.
    pub fn bit(&self, id: usize, b: usize) -> Gc {
        self.bits[id * self.model.w + b]
    }

    /// Set the condition of one bit.
    pub fn set_bit(&mut self, id: usize, b: usize, g: Gc) {
        let w = self.model.w;
        self.bits[id * w + b] = g;
    }

    /// Require `word_id` in member 2 to equal member 1 plus `delta` modulo
    /// `2^width`. Carries are propagated across all bits at every fixpoint.
    pub fn add_modular_difference(&mut self, word_id: usize, delta: u64) {
        assert!(word_id < self.model.nwords);
        let masked = if self.model.w == 64 {
            delta
        } else {
            delta & ((1u64 << self.model.w) - 1)
        };
        self.modular_differences.push((word_id, masked));
    }

    /// Number of two-bit edges currently recorded.
    pub fn two_bit_edges(&self) -> usize {
        self.edges.len()
    }

    /// Count of the bits of `A`, `E` and `W` by class:
    /// `(undetermined difference, x, -, single pair)`.
    pub fn bit_census(&self) -> (usize, usize, usize, usize) {
        let w = self.model.w;
        let mut c = (0, 0, 0, 0);
        for id in 0..self.model.nwords {
            if !self.model.is_primary(id) {
                continue;
            }
            for &g in &self.bits[id * w..(id + 1) * w] {
                match classify(g) {
                    Class::Fixed => c.3 += 1,
                    Class::Dash => c.2 += 1,
                    Class::Cross => c.1 += 1,
                    Class::Open => c.0 += 1,
                }
            }
        }
        c
    }

    /// Standard table: header, `differ` line, then one line per step
    /// `t A_t E_t W_t` (MSB first; no `W` for `t < 0`).
    pub fn render(&self) -> String {
        self.render_lines().join("\n") + "\n"
    }

    /// [`Characteristic::render`] as lines.
    pub fn render_lines(&self) -> Vec<String> {
        let n = self.model.n;
        let mut out = vec![format!("# {} steps={}", self.params.name, n)];
        for g in &self.differ {
            let names: Vec<String> = g.iter().map(|&i| self.word_name(i)).collect();
            out.push(format!("differ {}", names.join(" ")));
        }
        for &(id, delta) in &self.modular_differences {
            out.push(format!("moddiff {} {delta:016x}", self.word_name(id)));
        }
        for t in -4..n as isize {
            let mut line = format!(
                "{:>3} {} {}",
                t,
                self.word(self.id_a(t)).render(),
                self.word(self.id_e(t)).render()
            );
            if t >= 0 {
                line += " ";
                line += &self.word(self.id_w(t as usize)).render();
            }
            out.push(line);
        }
        out
    }

    /// Every word, including the auxiliary ones, one per line.
    pub fn render_full(&self) -> String {
        (0..self.model.nwords)
            .map(|i| format!("{:>7} {}\n", self.word_name(i), self.word(i).render()))
            .collect()
    }

    /// Parse the output of [`Characteristic::render`]. Auxiliary words are
    /// unconstrained; a missing `W` column means `?`.
    pub fn parse(p: &Sha2Params, text: &str) -> Result<Characteristic, String> {
        let mut rows: Vec<(isize, Vec<&str>)> = Vec::new();
        let mut differ_lines: Vec<Vec<&str>> = Vec::new();
        let mut modular_lines: Vec<(&str, &str)> = Vec::new();
        for line in text.lines() {
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let toks: Vec<&str> = line.split_whitespace().collect();
            if toks[0] == "differ" {
                differ_lines.push(toks[1..].to_vec());
                continue;
            }
            if toks[0] == "moddiff" {
                if toks.len() != 3 {
                    return Err(format!("bad modular difference line `{line}`"));
                }
                modular_lines.push((toks[1], toks[2]));
                continue;
            }
            let t: isize = toks[0]
                .parse()
                .map_err(|_| format!("bad step index in `{line}`"))?;
            rows.push((t, toks[1..].to_vec()));
        }
        let n = rows.iter().map(|r| r.0).max().ok_or("no rows")? + 1;
        if n < 1 {
            return Err("no step rows with t >= 0".into());
        }
        let mut ch = Characteristic::new(p, n as usize);
        let parse_word = |s: &str| -> Result<GcWord, String> {
            let g = GcWord::parse(s).ok_or(format!("bad word `{s}`"))?;
            if g.width() != p.w {
                return Err(format!("word `{s}` has width {} not {}", g.width(), p.w));
            }
            Ok(g)
        };
        for (t, toks) in &rows {
            if *t < -4 {
                return Err(format!("step {t} < -4"));
            }
            if toks.len() < 2 {
                return Err(format!("row {t}: need A and E"));
            }
            ch.set_word(ch.id_a(*t), &parse_word(toks[0])?);
            ch.set_word(ch.id_e(*t), &parse_word(toks[1])?);
            if *t >= 0 {
                if let Some(ws) = toks.get(2) {
                    ch.set_word(ch.id_w(*t as usize), &parse_word(ws)?);
                }
            }
        }
        for g in differ_lines {
            let ids = g
                .iter()
                .map(|s| ch.word_id(s).ok_or(format!("unknown word `{s}`")))
                .collect::<Result<Vec<_>, _>>()?;
            ch.differ.push(ids);
        }
        for (name, hex_delta) in modular_lines {
            let id = ch.word_id(name).ok_or(format!("unknown word `{name}`"))?;
            let delta = u64::from_str_radix(hex_delta, 16)
                .map_err(|_| format!("bad modular difference `{hex_delta}`"))?;
            ch.add_modular_difference(id, delta);
        }
        Ok(ch)
    }

    // ── propagation internals ──

    fn contra(&self, id: usize, b: usize, reason: &str) -> Contradiction {
        Contradiction {
            word: self.word_name(id),
            bit: b,
            reason: reason.into(),
        }
    }

    /// Intersect node `node` with `g`; returns whether it changed.
    fn narrow(&mut self, node: usize, g: Gc, st: &mut Stats) -> Result<bool, Contradiction> {
        let old = self.bits[node];
        let new = old.intersect(g);
        if new == old {
            return Ok(false);
        }
        let w = self.model.w;
        if new.is_empty() {
            return Err(self.contra(node / w, node % w, "empty bit condition"));
        }
        self.bits[node] = new;
        st.bits_changed += 1;
        Ok(true)
    }

    fn slice_positions(&self, c: &Con, i: usize) -> Option<([Option<usize>; 4], BoolFn)> {
        let w = self.model.w;
        match c {
            Con::Xor3 { src, sh, out } => {
                let pos = |s: Shift| match s {
                    Shift::Rot(r) => Some(src * w + (i + r) % w),
                    Shift::Shr(r) => (i + r < w).then(|| src * w + i + r),
                };
                Some((
                    [pos(sh[0]), pos(sh[1]), pos(sh[2]), Some(out * w + i)],
                    BoolFn::Xor,
                ))
            }
            Con::Bool3 { f, x, y, z, out } => Some((
                [
                    Some(x * w + i),
                    Some(y * w + i),
                    Some(z * w + i),
                    Some(out * w + i),
                ],
                *f,
            )),
            Con::Add { .. } => None,
        }
    }

    fn revise(
        &mut self,
        ci: usize,
        dirty: &mut Vec<usize>,
        st: &mut Stats,
    ) -> Result<(), Contradiction> {
        let model = self.model.clone();
        let c = &model.cons[ci];
        let w = model.w;
        st.revisions += 1;
        match c {
            Con::Add { ops, konst, out } => self.revise_add(ops, *konst, *out, dirty, st),
            _ => {
                for i in 0..w {
                    let (pos, f) = self.slice_positions(c, i).expect("bitwise");
                    let g: [Gc; 4] =
                        std::array::from_fn(|k| pos[k].map_or(Gc::ZERO, |n| self.bits[n]));
                    let mut new = [0u8; 4];
                    enum_slice(&g, f, |t| {
                        for k in 0..4 {
                            new[k] |= 1 << t[k];
                        }
                    });
                    if new[3] == 0 {
                        return Err(self.contra(
                            pos[3].unwrap() / w,
                            i,
                            "bitwise constraint unsatisfiable",
                        ));
                    }
                    for k in 0..4 {
                        if let Some(nd) = pos[k] {
                            if self.narrow(nd, Gc(new[k]), st)? && !dirty.contains(&(nd / w)) {
                                dirty.push(nd / w);
                            }
                        }
                    }
                }
                Ok(())
            }
        }
    }

    fn revise_add(
        &mut self,
        ops: &[(usize, bool)],
        konst: u64,
        out: usize,
        dirty: &mut Vec<usize>,
        st: &mut Stats,
    ) -> Result<(), Contradiction> {
        let w = self.model.w;
        let nops = ops.len();
        let k = nops + (konst != 0) as usize;
        assert!(k <= 6, "at most six summands");
        let opg = |me: &Self, j: usize, i: usize| {
            let (o, neg) = ops[j];
            let g = me.bits[o * w + i];
            if neg {
                flip(g)
            } else {
                g
            }
        };
        // Per bit: summand grids, their Minkowski sum, output condition.
        let mut og = vec![[Grid::default(); 6]; w];
        let mut sum = vec![Grid::default(); w];
        let mut outg = vec![Gc::NONE; w];
        for i in 0..w {
            for j in 0..nops {
                og[i][j] = Grid::of_gc(opg(self, j, i));
            }
            if konst != 0 {
                let b = konst >> i & 1 == 1;
                og[i][nops] = Grid::of_gc(Gc::pair(b, b));
            }
            sum[i] = (0..k).fold(Grid::ORIGIN, |s, j| s.mink(og[i][j]));
            outg[i] = self.bits[out * w + i];
        }
        // Forward carry pairs.
        let mut cf = vec![Grid::default(); w + 1];
        cf[0] = Grid::ORIGIN;
        for i in 0..w {
            cf[i + 1] = sum[i].mink(cf[i]).and(Grid::par_mask(outg[i])).halve();
            if cf[i + 1].is_empty() {
                return Err(self.contra(out, i, "modular sum unsatisfiable"));
            }
        }
        // Backward viability.
        let mut v = vec![Grid::default(); w + 1];
        let mut good = vec![Grid::default(); w];
        v[w] = cf[w];
        for i in (0..w).rev() {
            good[i] = Grid::par_mask(outg[i]).and(v[i + 1].unhalve());
            let mut keep = Grid::default();
            cf[i].for_bits(|b| {
                if sum[i].shl(b).intersects(&good[i]) {
                    keep.set(b);
                }
            });
            if keep.is_empty() {
                return Err(self.contra(out, i, "modular sum unsatisfiable (backward)"));
            }
            v[i] = keep;
        }
        // Prune each operand and the output.
        let mut changed_ops = vec![false; nops];
        let mut changed_out = false;
        for i in 0..w {
            let reach = sum[i].mink(v[i]).and(good[i]);
            if self.narrow(out * w + i, reach.parities(), st)? {
                changed_out = true;
            }
            let mut pre = [Grid::ORIGIN; 7];
            for j in 0..k {
                pre[j + 1] = pre[j].mink(og[i][j]);
            }
            let mut suf = [Grid::ORIGIN; 7];
            for j in (0..k).rev() {
                suf[j] = og[i][j].mink(suf[j + 1]);
            }
            for j in 0..nops {
                let x = pre[j].mink(suf[j + 1]).mink(v[i]);
                let g = opg(self, j, i);
                let mut keep = 0u8;
                for (a, b) in g.pairs() {
                    if x.shift(a as u32, b as u32).intersects(&good[i]) {
                        keep |= Gc::pair(a, b).0;
                    }
                }
                let keep = if ops[j].1 { flip(Gc(keep)) } else { Gc(keep) };
                if self.narrow(ops[j].0 * w + i, keep, st)? {
                    changed_ops[j] = true;
                }
            }
        }
        for j in 0..nops {
            if changed_ops[j] && !dirty.contains(&ops[j].0) {
                dirty.push(ops[j].0);
            }
        }
        if changed_out && !dirty.contains(&out) {
            dirty.push(out);
        }
        Ok(())
    }

    /// See [`PropConfig::xor_linear`]. Variables `0..w` are the input
    /// difference bits, `w..2w` the output difference bits; one equation per
    /// output bit (a `shr` input beyond the word has difference 0).
    fn revise_xor_linear(
        &mut self,
        ci: usize,
        dirty: &mut Vec<usize>,
        st: &mut Stats,
    ) -> Result<(), Contradiction> {
        let model = self.model.clone();
        let Con::Xor3 { src, sh, out } = &model.cons[ci] else {
            return Ok(());
        };
        let (src, out) = (*src, *out);
        let w = model.w;
        let node = |v: usize| if v < w { src * w + v } else { out * w + v - w };
        let known = |me: &Self, v: usize| {
            let g = me.bits[node(v)];
            if g.subset_of(Gc::EQ) {
                Some(false)
            } else if g.subset_of(Gc::DIFF) {
                Some(true)
            } else {
                None
            }
        };
        let kv: Vec<Option<bool>> = (0..2 * w).map(|v| known(self, v)).collect();
        if kv.iter().all(|k| k.is_some()) {
            // Fully known: the bitslice revision already checked each row.
            return Ok(());
        }
        let mut rows: Vec<(u128, bool)> = Vec::with_capacity(w);
        for i in 0..w {
            let mut vars: Vec<usize> = vec![w + i];
            for s in sh {
                match *s {
                    Shift::Rot(r) => vars.push((i + r) % w),
                    Shift::Shr(r) => {
                        if i + r < w {
                            vars.push(i + r)
                        }
                    }
                }
            }
            let (mut m, mut rhs) = (0u128, false);
            for v in vars {
                match kv[v] {
                    Some(d) => rhs ^= d,
                    None => m ^= 1u128 << v,
                }
            }
            if m == 0 {
                if rhs {
                    return Err(self.contra(out, i, "XOR-difference system inconsistent"));
                }
                continue;
            }
            rows.push((m, rhs));
        }
        // Reduced row echelon form.
        let mut r = 0;
        for col in 0..2 * w {
            let bit = 1u128 << col;
            let Some(p) = (r..rows.len()).find(|&k| rows[k].0 & bit != 0) else {
                continue;
            };
            rows.swap(r, p);
            let (pm, pr) = rows[r];
            for k in 0..rows.len() {
                if k != r && rows[k].0 & bit != 0 {
                    rows[k].0 ^= pm;
                    rows[k].1 ^= pr;
                }
            }
            r += 1;
        }
        for &(m, rhs) in &rows {
            if m == 0 && rhs {
                return Err(self.contra(out, 0, "XOR-difference system inconsistent"));
            }
            if m != 0 && m & (m - 1) == 0 {
                let v = m.trailing_zeros() as usize;
                let nd = node(v);
                if self.narrow(nd, if rhs { Gc::DIFF } else { Gc::EQ }, st)?
                    && !dirty.contains(&(nd / w))
                {
                    dirty.push(nd / w);
                }
            }
        }
        Ok(())
    }

    fn check_modular_differences(
        &mut self,
        dirty: &mut Vec<usize>,
        st: &mut Stats,
    ) -> Result<(), Contradiction> {
        let w = self.model.w;
        for (id, delta) in self.modular_differences.clone() {
            st.revisions += 1;
            let word = &self.bits[id * w..(id + 1) * w];
            let mut forward = vec![[false; 2]; w + 1];
            forward[0][0] = true;
            for i in 0..w {
                let d = ((delta >> i) & 1) as usize;
                for carry in 0..2 {
                    if !forward[i][carry] {
                        continue;
                    }
                    for x in 0..2 {
                        let sum = x + d + carry;
                        let y = sum & 1;
                        if word[i].contains(x == 1, y == 1) {
                            forward[i + 1][sum >> 1] = true;
                        }
                    }
                }
                if !forward[i + 1][0] && !forward[i + 1][1] {
                    return Err(self.contra(id, i, "modular difference unsatisfiable"));
                }
            }
            // The final carry is discarded by modular arithmetic.
            let mut backward = vec![[false; 2]; w + 1];
            backward[w] = [true, true];
            let mut keep = vec![Gc::NONE; w];
            for i in (0..w).rev() {
                let d = ((delta >> i) & 1) as usize;
                for carry in 0..2 {
                    if !forward[i][carry] {
                        continue;
                    }
                    for x in 0..2 {
                        let sum = x + d + carry;
                        let y = sum & 1;
                        if word[i].contains(x == 1, y == 1) && backward[i + 1][sum >> 1] {
                            backward[i][carry] = true;
                            keep[i] = keep[i].union(Gc::pair(x == 1, y == 1));
                        }
                    }
                }
                if keep[i].is_empty() {
                    return Err(self.contra(id, i, "modular difference has no viable carry path"));
                }
            }
            if !backward[0][0] {
                return Err(self.contra(id, 0, "modular difference has no viable carry path"));
            }
            for (i, &g) in keep.iter().enumerate() {
                if self.narrow(id * w + i, g, st)? && !dirty.contains(&id) {
                    dirty.push(id);
                }
            }
        }
        Ok(())
    }

    fn check_groups(
        &mut self,
        dirty: &mut Vec<usize>,
        st: &mut Stats,
    ) -> Result<(), Contradiction> {
        let w = self.model.w;
        let groups = self.differ.clone();
        for g in &groups {
            let mut open = Vec::new();
            for &id in g {
                for b in 0..w {
                    if !self.bits[id * w + b].subset_of(Gc::EQ) {
                        open.push(id * w + b);
                        if open.len() > 1 {
                            break;
                        }
                    }
                }
                if open.len() > 1 {
                    break;
                }
            }
            match open.len() {
                0 => {
                    return Err(Contradiction {
                        word: g
                            .iter()
                            .map(|&i| self.word_name(i))
                            .collect::<Vec<_>>()
                            .join(","),
                        bit: 0,
                        reason: "difference group has no difference".into(),
                    })
                }
                1 => {
                    if self.narrow(open[0], Gc::DIFF, st)? && !dirty.contains(&(open[0] / w)) {
                        dirty.push(open[0] / w);
                    }
                }
                _ => {}
            }
        }
        Ok(())
    }

    fn add_edge(
        &mut self,
        a: usize,
        b: usize,
        par: bool,
        st: &mut Stats,
    ) -> Result<(), Contradiction> {
        let key = (a.min(b) as u32, a.max(b) as u32);
        if let Some(&old) = self.edge_set.get(&key) {
            if old != par {
                let w = self.model.w;
                return Err(self.contra(a / w, a % w, "two-bit conditions with opposite parity"));
            }
            return Ok(());
        }
        self.edge_set.insert(key, par);
        self.edges.push((key.0, key.1, par));
        self.edge_count[a] += 1;
        self.edge_count[b] += 1;
        st.edges_added += 1;
        Ok(())
    }

    fn extract_edges(&mut self, st: &mut Stats, schedule_only: bool) -> Result<(), Contradiction> {
        let model = self.model.clone();
        let w = model.w;
        let mut found: Vec<(usize, usize, bool)> = Vec::new();
        let skip = if schedule_only { model.first_sched } else { 0 };
        for c in &model.cons[skip..] {
            if matches!(c, Con::Add { .. }) {
                continue;
            }
            for i in 0..w {
                let (pos, f) = self.slice_positions(c, i).expect("bitwise");
                let g: [Gc; 4] = std::array::from_fn(|k| pos[k].map_or(Gc::ZERO, |n| self.bits[n]));
                let cand: Vec<usize> = (0..4)
                    .filter(|&k| pos[k].is_some() && (g[k] == Gc::EQ || g[k] == Gc::DIFF))
                    .collect();
                if cand.len() < 2 {
                    continue;
                }
                let mut proj = [[0u8; 4]; 4];
                enum_slice(&g, f, |t| {
                    for (x, &p) in cand.iter().enumerate() {
                        for &q in &cand[x + 1..] {
                            proj[p][q] |= 1 << ((t[p] & 1) | (t[q] & 1) << 1);
                        }
                    }
                });
                for (x, &p) in cand.iter().enumerate() {
                    for &q in &cand[x + 1..] {
                        let par = match proj[p][q] {
                            0b1001 => false,
                            0b0110 => true,
                            _ => continue,
                        };
                        found.push((pos[p].unwrap(), pos[q].unwrap(), par));
                    }
                }
            }
        }
        for (a, b, p) in found {
            self.add_edge(a, b, p, st)?;
        }
        Ok(())
    }

    /// Union-find over the two-bit edges; fix member-1 values in the class
    /// of the constant node.
    fn apply_parity(
        &mut self,
        dirty: &mut Vec<usize>,
        st: &mut Stats,
    ) -> Result<(), Contradiction> {
        if self.edges.is_empty() {
            return Ok(());
        }
        let w = self.model.w;
        let mut idx: HashMap<u32, usize> = HashMap::new();
        let mut nodes: Vec<u32> = vec![u32::MAX]; // 0 = constant node
        for &(a, b, _) in &self.edges {
            for x in [a, b] {
                idx.entry(x).or_insert_with(|| {
                    nodes.push(x);
                    nodes.len() - 1
                });
            }
        }
        let m = nodes.len();
        let mut parent: Vec<usize> = (0..m).collect();
        let mut par: Vec<bool> = vec![false; m];
        fn find(parent: &mut [usize], par: &mut [bool], x: usize) -> (usize, bool) {
            let mut r = x;
            let mut p = false;
            while parent[r] != r {
                p ^= par[r];
                r = parent[r];
            }
            // Path compression with parity.
            let mut y = x;
            let mut py = p;
            while parent[y] != y {
                let next = parent[y];
                let pn = py ^ par[y];
                parent[y] = r;
                par[y] = py;
                y = next;
                py = pn;
            }
            (r, p)
        }
        let union =
            |a: usize, b: usize, p: bool, parent: &mut Vec<usize>, parv: &mut Vec<bool>| -> bool {
                let (ra, pa) = find(parent, parv, a);
                let (rb, pb) = find(parent, parv, b);
                if ra == rb {
                    return pa ^ pb == p;
                }
                parent[ra] = rb;
                parv[ra] = pa ^ pb ^ p;
                true
            };
        let edges = self.edges.clone();
        for &(a, b, p) in &edges {
            if !union(idx[&a], idx[&b], p, &mut parent, &mut par) {
                return Err(self.contra(
                    a as usize / w,
                    a as usize % w,
                    "odd cycle of two-bit conditions",
                ));
            }
        }
        for li in 1..m {
            let g = self.bits[nodes[li] as usize];
            let v = if g.0 & MEMBER1_ONE == 0 {
                Some(false)
            } else if g.0 & MEMBER1_ZERO == 0 {
                Some(true)
            } else {
                None
            };
            if let Some(v) = v {
                if !union(li, 0, v, &mut parent, &mut par) {
                    let nd = nodes[li] as usize;
                    return Err(self.contra(nd / w, nd % w, "two-bit class fixed inconsistently"));
                }
            }
        }
        let (r0, p0) = find(&mut parent, &mut par, 0);
        for li in 1..m {
            let (r, p) = find(&mut parent, &mut par, li);
            if r == r0 {
                let v = p ^ p0;
                let nd = nodes[li] as usize;
                let mask = Gc(if v { MEMBER1_ONE } else { MEMBER1_ZERO });
                if self.narrow(nd, mask, st)? && !dirty.contains(&(nd / w)) {
                    dirty.push(nd / w);
                }
            }
        }
        Ok(())
    }

    fn fixpoint(
        &mut self,
        start_words: Option<&[usize]>,
        cfg: &PropConfig,
    ) -> Result<Stats, Contradiction> {
        let model = self.model.clone();
        let nc = model.cons.len();
        let mut st = Stats::default();
        // Constraints below `lo` are never queued (schedule-only mode): they
        // start and stay marked as queued.
        let lo = if cfg.schedule_only {
            model.first_sched
        } else {
            0
        };
        let mut inq: Vec<bool> = (0..nc).map(|c| c < lo).collect();
        let mut q: VecDeque<usize> = VecDeque::new();
        match start_words {
            None => {
                for c in lo..nc {
                    inq[c] = true;
                    q.push_back(c);
                }
            }
            Some(ws) => {
                for &wd in ws {
                    for &c in &model.adj[wd] {
                        if !inq[c] {
                            inq[c] = true;
                            q.push_back(c);
                        }
                    }
                }
            }
        }
        let mut dirty = Vec::new();
        loop {
            st.passes += 1;
            while let Some(c) = q.pop_front() {
                inq[c] = false;
                dirty.clear();
                self.revise(c, &mut dirty, &mut st)?;
                if cfg.xor_linear {
                    self.revise_xor_linear(c, &mut dirty, &mut st)?;
                }
                for &wd in &dirty {
                    for &c2 in &model.adj[wd] {
                        if !inq[c2] {
                            inq[c2] = true;
                            q.push_back(c2);
                        }
                    }
                }
            }
            dirty.clear();
            self.check_modular_differences(&mut dirty, &mut st)?;
            self.check_groups(&mut dirty, &mut st)?;
            if cfg.two_bit && dirty.is_empty() {
                self.extract_edges(&mut st, cfg.schedule_only)?;
                self.apply_parity(&mut dirty, &mut st)?;
            }
            if dirty.is_empty() {
                return Ok(st);
            }
            for &wd in &dirty {
                for &c2 in &model.adj[wd] {
                    if !inq[c2] {
                        inq[c2] = true;
                        q.push_back(c2);
                    }
                }
            }
        }
    }

    fn snapshot(&self) -> (Vec<Gc>, usize) {
        (self.bits.clone(), self.edges.len())
    }

    fn restore(&mut self, bits: &[Gc], edges_len: usize) {
        self.bits.copy_from_slice(bits);
        while self.edges.len() > edges_len {
            let (a, b, _) = self.edges.pop().unwrap();
            self.edge_set.remove(&(a, b));
            self.edge_count[a as usize] -= 1;
            self.edge_count[b as usize] -= 1;
        }
    }

    /// Values of member `m` (0 or 1) of word `id`, if every bit is fixed in
    /// that member.
    fn member_value(&self, id: usize, m: usize) -> Option<u64> {
        let w = self.model.w;
        let mut v = 0u64;
        for b in 0..w {
            let g = self.bits[id * w + b];
            let one = if m == 0 { MEMBER1_ONE } else { 0b1100 };
            let zero = if m == 0 { MEMBER1_ZERO } else { 0b0011 };
            if g.0 & zero == 0 {
                v |= 1 << b;
            } else if g.0 & one != 0 {
                return None;
            }
        }
        Some(v)
    }
}

fn enum_slice(g: &[Gc; 4], f: BoolFn, mut visit: impl FnMut([u8; 4])) {
    for p0 in 0..4u8 {
        if g[0].0 >> p0 & 1 == 0 {
            continue;
        }
        for p1 in 0..4u8 {
            if g[1].0 >> p1 & 1 == 0 {
                continue;
            }
            for p2 in 0..4u8 {
                if g[2].0 >> p2 & 1 == 0 {
                    continue;
                }
                let o1 = f.eval(p0 & 1 == 1, p1 & 1 == 1, p2 & 1 == 1);
                let o2 = f.eval(p0 >> 1 == 1, p1 >> 1 == 1, p2 >> 1 == 1);
                let po = o1 as u8 | (o2 as u8) << 1;
                if g[3].0 >> po & 1 == 1 {
                    visit([p0, p1, p2, po]);
                }
            }
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Class {
    Fixed,
    Dash,
    Cross,
    Open,
}

fn classify(g: Gc) -> Class {
    if g.len() == 1 {
        Class::Fixed
    } else if g.subset_of(Gc::EQ) {
        Class::Dash
    } else if g.subset_of(Gc::DIFF) {
        Class::Cross
    } else {
        Class::Open
    }
}

/// Propagate to a fixpoint with two-bit conditions (see the module docs).
pub fn propagate(ch: &mut Characteristic) -> Result<Stats, Contradiction> {
    ch.fixpoint(None, &PropConfig::default())
}

/// [`propagate`] with options.
pub fn propagate_with(ch: &mut Characteristic, cfg: &PropConfig) -> Result<Stats, Contradiction> {
    ch.fixpoint(None, cfg)
}

/// Whether [`propagate`] finds no contradiction (on a copy).
pub fn is_consistent(ch: &Characteristic) -> bool {
    propagate(&mut ch.clone()).is_ok()
}

// ── Concrete pairs ───────────────────────────────────────────────────────

/// Every word of both executions: chaining `h1`/`h2` (`a..h`), message
/// blocks `m1`/`m2`. Returns per word id the pair of values.
fn trace_values(p: &Sha2Params, n: usize, h: [&[u64; 8]; 2], m: [&[u64; 16]; 2]) -> Vec<[u64; 2]> {
    let nw = Model::build(p, n).nwords;
    let mut vals = vec![[0u64; 2]; nw];
    for mem in 0..2 {
        let ws = p.expand(m[mem], n.max(16));
        let mut av = vec![0u64; n + 4];
        let mut ev = vec![0u64; n + 4];
        for j in 0..4 {
            av[3 - j] = h[mem][j];
            ev[3 - j] = h[mem][4 + j];
        }
        let mut s = *h[mem];
        for t in 0..n {
            let ti = t + 4;
            let s0 = p.sigma0_big(s[0]);
            let s1 = p.sigma1_big(s[4]);
            let mj = p.maj(s[0], s[1], s[2]);
            let chv = p.ch(s[4], s[5], s[6]);
            s = p.step(&s, ws[t], p.k[t]);
            av[ti] = s[0];
            ev[ti] = s[4];
            for (j, v) in [s0, s1, mj, chv].into_iter().enumerate() {
                vals[Model::aux(n, t, j)][mem] = v;
            }
            vals[Model::wt(n, t)][mem] = ws[t];
        }
        for t in -4..n as isize {
            vals[Model::a(n, t)][mem] = av[(t + 4) as usize];
            vals[Model::e(n, t)][mem] = ev[(t + 4) as usize];
        }
        for t in 16..n {
            vals[Model::sched(n, t, 0)][mem] = p.sigma0_small(ws[t - 15]);
            vals[Model::sched(n, t, 1)][mem] = p.sigma1_small(ws[t - 2]);
        }
    }
    vals
}

/// The fully determined characteristic of a concrete pair with a shared
/// chaining value.
pub fn from_pair(
    p: &Sha2Params,
    n: usize,
    chaining: &[u64; 8],
    m1: &[u64; 16],
    m2: &[u64; 16],
) -> Characteristic {
    from_pair2(p, n, chaining, chaining, m1, m2)
}

/// [`from_pair`] with two chaining values (pseudo-collision setting).
pub fn from_pair2(
    p: &Sha2Params,
    n: usize,
    h1: &[u64; 8],
    h2: &[u64; 8],
    m1: &[u64; 16],
    m2: &[u64; 16],
) -> Characteristic {
    let mut ch = Characteristic::new(p, n);
    let vals = trace_values(p, n, [h1, h2], [m1, m2]);
    for (id, v) in vals.iter().enumerate() {
        ch.set_word(id, &GcWord::from_pair(v[0], v[1], p.w));
    }
    ch
}

/// Map every fixed pair to its difference class (`0, 1 -> -`, `u, n -> x`)
/// on `A`, `E`, `W`; auxiliary words become `?`; non-fixed bits keep their
/// condition. Two-bit edges are dropped.
pub fn differences_only(ch: &Characteristic) -> Characteristic {
    let mut out = Characteristic::new(&ch.params, ch.steps());
    out.differ = ch.differ.clone();
    out.modular_differences = ch.modular_differences.clone();
    let w = ch.width();
    for id in 0..ch.num_words() {
        if !ch.model.is_primary(id) {
            continue;
        }
        for b in 0..w {
            let g = ch.bit(id, b);
            let ng = if g == Gc::ZERO || g == Gc::ONE {
                Gc::EQ
            } else if g == Gc::UP || g == Gc::DOWN {
                Gc::DIFF
            } else {
                g
            };
            out.set_bit(id, b, ng);
        }
    }
    out
}

/// Whether both executions (shared chaining value) satisfy every bit
/// condition of every word, auxiliary words included.
pub fn satisfies(ch: &Characteristic, chaining: &[u64; 8], m1: &[u64; 16], m2: &[u64; 16]) -> bool {
    satisfies2(ch, chaining, chaining, m1, m2)
}

/// [`satisfies`] with two chaining values.
pub fn satisfies2(
    ch: &Characteristic,
    h1: &[u64; 8],
    h2: &[u64; 8],
    m1: &[u64; 16],
    m2: &[u64; 16],
) -> bool {
    let vals = trace_values(&ch.params, ch.steps(), [h1, h2], [m1, m2]);
    vals.iter()
        .enumerate()
        .all(|(id, v)| ch.word(id).contains_pair(v[0], v[1]))
        && ch
            .modular_differences
            .iter()
            .all(|&(id, delta)| vals[id][1] == (vals[id][0].wrapping_add(delta) & ch.params.mask()))
}

/// Big-endian bytes of words of width `w`.
pub fn words_to_bytes(words: &[u64], w: usize) -> Vec<u8> {
    words
        .iter()
        .flat_map(|x| x.to_be_bytes()[8 - w / 8..].to_vec())
        .collect()
}

/// Inverse of [`words_to_bytes`].
pub fn bytes_to_words(bytes: &[u8], w: usize) -> Vec<u64> {
    bytes
        .chunks(w / 8)
        .map(|c| c.iter().fold(0u64, |acc, &x| (acc << 8) | x as u64))
        .collect()
}

/// Whether the two executions have equal state after `n` steps (direct
/// evaluation with [`Sha2Params::step`]) and differ in a read message word.
pub fn direct_collides(
    p: &Sha2Params,
    n: usize,
    chaining: &[u64; 8],
    m1: &[u64; 16],
    m2: &[u64; 16],
) -> bool {
    let run = |m: &[u64; 16]| {
        let ws = p.expand(m, n.max(16));
        let mut s = *chaining;
        for t in 0..n {
            s = p.step(&s, ws[t], p.k[t]);
        }
        s
    };
    let read = n.min(16);
    m1[..read] != m2[..read] && run(m1) == run(m2)
}

// ── Start characteristics ────────────────────────────────────────────────

/// How the chaining value is constrained in a start characteristic.
#[derive(Clone, Debug)]
pub enum Chaining {
    /// Equal in both members, value free (semi-free-start).
    Free,
    /// Equal and fixed to these words `a..h`.
    Fixed([u64; 8]),
}

/// The standard semi-free-start start characteristic: `W_t` is `?` for
/// `t in words` and `-` otherwise; `A_t`, `E_t` are `?` for
/// `t = 0..n-5` and `-` for `t = n-4..n-1` (equal state after the last
/// step); chaining per `chaining`; one difference group over `words`.
pub fn sfs_start(p: &Sha2Params, n: usize, words: &[usize], chaining: &Chaining) -> Characteristic {
    let mut ch = Characteristic::new(p, n);
    let w = p.w;
    for t in 0..n {
        let g = if words.contains(&t) {
            GcWord::any(w)
        } else {
            GcWord::equal(w)
        };
        ch.set_word(ch.id_w(t), &g);
    }
    for t in -4..n as isize {
        let g = if t < 0 {
            match chaining {
                Chaining::Free => GcWord::equal(w),
                Chaining::Fixed(h) => GcWord::constant(h[(-t - 1) as usize], w),
            }
        } else if t >= n as isize - 4 {
            GcWord::equal(w)
        } else {
            GcWord::any(w)
        };
        ch.set_word(ch.id_a(t), &g);
        let ge = if t < 0 {
            match chaining {
                Chaining::Free => GcWord::equal(w),
                Chaining::Fixed(h) => GcWord::constant(h[4 + (-t - 1) as usize], w),
            }
        } else if t >= n as isize - 4 {
            GcWord::equal(w)
        } else {
            GcWord::any(w)
        };
        ch.set_word(ch.id_e(t), &ge);
    }
    ch.differ = vec![words
        .iter()
        .filter(|&&t| t < n)
        .map(|&t| ch.id_w(t))
        .collect()];
    ch
}

// ── Search ───────────────────────────────────────────────────────────────

/// Order of the phase-1 (difference) decisions of [`search`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum DecisionOrder {
    /// State words before message words, random order within each (by
    /// seed, re-drawn at every restart).
    #[default]
    Default,
    /// Dense part first: undetermined bits of `A`, `E` in increasing step
    /// order (within a step `E_t` before `A_t`, since `A_t` is computed
    /// from `E_t`; least significant bit first), then the remaining `W`
    /// bits in step order. Critical bits from earlier restarts still go
    /// first (otherwise every restart would retrace the same phase-1
    /// path). Signs and values are decided as in `Default`.
    StepOrder,
}

/// Budget and policy of [`search`].
#[derive(Clone, Debug)]
pub struct SearchOptions {
    /// Seed of every random choice.
    pub seed: u64,
    /// Decisions (first values and alternatives) over all restarts.
    pub max_decisions: u64,
    /// Restarts.
    pub max_restarts: u64,
    /// Wall-clock limit in seconds.
    pub wall_seconds: f64,
    /// Contradictions before the first restart.
    pub restart_first: u64,
    /// Growth factor of the restart interval.
    pub restart_growth: f64,
    /// Maximum length of the critical-bit list.
    pub critical_max: usize,
    /// Restart instead of backtracking from phase 2 or 3 into a phase-1
    /// decision (the phase-1 characteristic was refuted; flipping its most
    /// recent `-` to `x` tends to make it denser).
    pub restart_on_phase_cross: bool,
    /// Retain at most this many fully refuted phase-1 assignments across
    /// restarts. Effective only with strict phase order (`eager_signs=false`)
    /// and phase-cross restarts. Zero disables learning.
    pub phase1_nogood_cap: usize,
    /// Print phase transitions and phase-cross refutations to stderr.
    pub trace: bool,
    /// Decide the sign of every `x` bit of `A`, `E`, `W` as soon as it
    /// appears (phases 1 and 2 interleaved per bit; the default). Off: the
    /// three phases run strictly in order (see the module docs for why that
    /// is not the default).
    pub eager_signs: bool,
    /// Strict order only: when phase 1 is complete, probe both signs of
    /// every `x` bit with a full propagation: both refuted is a
    /// contradiction of the phase-1 characteristic (backtrack inside phase
    /// 1), one refuted fixes the other sign. Repeated until nothing changes.
    pub probe_leaf: bool,
    /// Propagation options.
    pub prop: PropConfig,
    /// Phase-1 decision order.
    pub order: DecisionOrder,
}

impl Default for SearchOptions {
    fn default() -> Self {
        SearchOptions {
            seed: 1,
            max_decisions: 2_000_000,
            max_restarts: 1_000_000,
            wall_seconds: 60.0,
            restart_first: 200,
            restart_growth: 1.5,
            critical_max: 512,
            restart_on_phase_cross: true,
            phase1_nogood_cap: 0,
            trace: false,
            eager_signs: true,
            probe_leaf: true,
            prop: PropConfig::default(),
            order: DecisionOrder::Default,
        }
    }
}

/// How a search ended.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Outcome {
    /// Every bit determined; a pair was extracted.
    Pair,
    /// The start characteristic is contradictory (by propagation, or the
    /// search space of one restart was exhausted).
    Contradiction,
    /// A budget ran out.
    Budget,
}

/// Counters of a search.
#[derive(Clone, Debug, Default)]
pub struct SearchStats {
    /// Decisions (first values and alternatives).
    pub decisions: u64,
    /// Contradictions after a decision.
    pub contradictions: u64,
    /// Restarts.
    pub restarts: u64,
    /// Propagation calls.
    pub propagations: u64,
    /// Constraint revisions over all propagations.
    pub revisions: u64,
    /// Highest phase in which a decision was made (1, 2, 3; 0 if none).
    pub phase_reached: u8,
    /// Decisions per phase `[1, 2, 3, auxiliary]`.
    pub phase_decisions: [u64; 4],
    /// Wall seconds.
    pub seconds: f64,
    /// Deepest decision stack seen.
    pub max_depth: usize,
    /// Restarts forced by a phase-2/3 refutation of a phase-1
    /// characteristic (included in `restarts`).
    pub phase_cross_restarts: u64,
    /// Fully refuted phase-1 assignments retained across restarts.
    pub phase1_nogoods: u64,
    /// Phase-1 leaves pruned by a retained assignment.
    pub phase1_nogood_hits: u64,
    /// Probing rounds at phase-1 leaves.
    pub probe_rounds: u64,
    /// Phase-1 leaves refuted by probing.
    pub probe_refutations: u64,
}

/// A pair read off a fully determined characteristic, with its checks.
#[derive(Clone, Debug)]
pub struct FoundPair {
    /// Chaining value of member 1 (`a..h`).
    pub chaining1: [u64; 8],
    /// Chaining value of member 2.
    pub chaining2: [u64; 8],
    /// Message block 1 (words not read by `n < 16` steps are zero).
    pub m1: [u64; 16],
    /// Message block 2.
    pub m2: [u64; 16],
    /// [`satisfies2`] against the start characteristic.
    pub satisfies_start: bool,
    /// [`satisfies2`] against the final characteristic.
    pub satisfies_final: bool,
    /// Direct evaluation: equal state after `n` steps, messages differ
    /// (shared chaining value only).
    pub direct_collision: bool,
    /// The pair as an SFS collision (shared chaining value only).
    pub sfs: Option<SfsCollision>,
    /// `semi_free_start::verify` at `n` steps.
    pub verified_ir_at_n: Option<bool>,
    /// `semi_free_start::verify` at `n + 1` steps.
    pub verified_ir_at_n_plus_1: Option<bool>,
}

/// Result of [`search`].
#[derive(Clone, Debug)]
pub struct SearchResult {
    /// How it ended.
    pub outcome: Outcome,
    /// Counters.
    pub stats: SearchStats,
    /// The final characteristic (fully determined on `Pair`; the deepest
    /// state of the last restart on `Budget`; the start on `Contradiction`).
    pub final_char: Characteristic,
    /// The pair on `Pair`.
    pub pair: Option<FoundPair>,
    /// The contradiction on `Contradiction` (or the last one seen).
    pub contradiction: Option<Contradiction>,
    /// `true` if `Contradiction` came from exhausting a restart's search.
    pub exhausted: bool,
}

struct Frame {
    bits: Vec<Gc>,
    edges_len: usize,
    node: usize,
    alt: Gc,
    alt_tried: bool,
    phase: u8,
}

/// A phase-1 decision's selected half of its pre-decision condition.
/// Only call this after the entire phase-2 subtree was refuted.
fn phase1_choices(trail: &[Frame]) -> Vec<(usize, Gc)> {
    let mut choices: Vec<_> = trail
        .iter()
        .filter(|f| f.phase == 1)
        .map(|f| {
            let selected = if f.alt_tried {
                f.alt
            } else {
                Gc(f.bits[f.node].0 & !f.alt.0)
            };
            (f.node, selected)
        })
        .collect();
    choices.sort_unstable_by_key(|&(node, _)| node);
    choices
}

fn matches_nogood(ch: &Characteristic, choices: &[(usize, Gc)]) -> bool {
    choices
        .iter()
        .all(|&(node, selected)| ch.bits[node].subset_of(selected))
}

struct Order {
    prio: Vec<u32>,
    first: Vec<bool>,
}

fn choose(
    ch: &Characteristic,
    ord: &Order,
    critical: &[usize],
    eager: bool,
    order: DecisionOrder,
) -> Option<(usize, u8)> {
    let m = &ch.model;
    let w = m.w;
    // Phase-1 preference: `better(a, b)` when `a` goes before `b`.
    let step_key = |nd: usize| {
        let (kind, t) = m.kinds[nd / w];
        let rank = match kind {
            WordKind::E => 0usize,
            WordKind::A => 1,
            _ => 2,
        };
        ((t + 4) as usize, rank, nd % w)
    };
    let better = |a: usize, b: usize| match order {
        DecisionOrder::Default => ord.prio[a] < ord.prio[b],
        DecisionOrder::StepOrder => step_key(a) < step_key(b),
    };
    let crit_of = |cls: Class| {
        critical
            .iter()
            .copied()
            .find(|&nd| classify(ch.bits[nd]) == cls && m.is_primary(nd / w))
    };
    // Phase 1.
    let mut best_state: Option<usize> = None;
    let mut best_w: Option<usize> = None;
    let mut best2: Option<usize> = None;
    let mut best3: Option<(usize, (i32, usize, usize))> = None;
    let mut aux: Option<(usize, Class)> = None;
    for id in 0..m.nwords {
        let (kind, t) = m.kinds[id];
        let primary = m.is_primary(id);
        for b in 0..w {
            let nd = id * w + b;
            let cls = classify(ch.bits[nd]);
            if cls == Class::Fixed {
                continue;
            }
            if !primary {
                if aux.is_none() {
                    aux = Some((nd, cls));
                }
                continue;
            }
            match cls {
                Class::Open => {
                    let slot = if kind == WordKind::W {
                        &mut best_w
                    } else {
                        &mut best_state
                    };
                    if slot.map_or(true, |o| better(nd, o)) {
                        *slot = Some(nd);
                    }
                }
                Class::Cross => {
                    if best2.map_or(true, |o| ord.prio[nd] < ord.prio[o]) {
                        best2 = Some(nd);
                    }
                }
                Class::Dash => {
                    let order = match kind {
                        WordKind::A => 0,
                        WordKind::E => 1,
                        _ => 2,
                    };
                    let key = (
                        -(ch.edge_count[nd] as i32),
                        ((t + 4) as usize) * 3 + order,
                        b,
                    );
                    if best3.map_or(true, |(_, k)| key < k) {
                        best3 = Some((nd, key));
                    }
                }
                Class::Fixed => {}
            }
        }
    }
    if eager {
        if let Some(b2) = best2 {
            return Some((crit_of(Class::Cross).unwrap_or(b2), 2));
        }
    }
    if best_state.is_some() || best_w.is_some() {
        return Some((crit_of(Class::Open).or(best_state).or(best_w).unwrap(), 1));
    }
    if let Some(b2) = best2 {
        return Some((crit_of(Class::Cross).unwrap_or(b2), 2));
    }
    if let Some((b3, _)) = best3 {
        return Some((crit_of(Class::Dash).unwrap_or(b3), 3));
    }
    aux.map(|(nd, _)| (nd, 4))
}

fn options(g: Gc, phase: u8, first: bool) -> (Gc, Gc) {
    let (a, b) = match classify(g) {
        Class::Open => return (g.intersect(Gc::EQ), g.intersect(Gc::DIFF)),
        Class::Cross => (Gc::UP, Gc::DOWN),
        Class::Dash => (Gc::ZERO, Gc::ONE),
        Class::Fixed => unreachable!("fixed bits are not decided"),
    };
    let _ = phase;
    if first {
        (a, b)
    } else {
        (b, a)
    }
}

impl Characteristic {
    fn decide(
        &mut self,
        node: usize,
        g: Gc,
        cfg: &PropConfig,
        ss: &mut SearchStats,
    ) -> Result<(), Contradiction> {
        let w = self.model.w;
        let mut st = Stats::default();
        self.narrow(node, g, &mut st)?;
        ss.propagations += 1;
        let r = self.fixpoint(Some(&[node / w]), cfg);
        if let Ok(s) = &r {
            st.add(s);
        }
        ss.revisions += st.revisions;
        r.map(|_| ())
    }

    /// Failed-literal probing of the signs of every `x` bit of `A`, `E`, `W`.
    fn probe_cross(
        &mut self,
        cfg: &PropConfig,
        ss: &mut SearchStats,
    ) -> Result<bool, Contradiction> {
        let w = self.model.w;
        let mut changed = false;
        loop {
            let mut round = false;
            for nd in 0..self.bits.len() {
                if !self.model.is_primary(nd / w) || classify(self.bits[nd]) != Class::Cross {
                    continue;
                }
                let (snap, el) = self.snapshot();
                let mut ok = [false; 2];
                for (k, g) in [Gc::UP, Gc::DOWN].into_iter().enumerate() {
                    ok[k] = self.decide(nd, g, cfg, ss).is_ok();
                    self.restore(&snap, el);
                }
                let keep = match ok {
                    [false, false] => {
                        return Err(self.contra(nd / w, nd % w, "both signs refuted by probing"))
                    }
                    [true, false] => Gc::UP,
                    [false, true] => Gc::DOWN,
                    _ => continue,
                };
                self.decide(nd, keep, cfg, ss)?;
                round = true;
            }
            if !round {
                return Ok(changed);
            }
            changed = true;
        }
    }

    fn extract_pair(&self, start: &Characteristic) -> Option<FoundPair> {
        let n = self.steps();
        let p = &self.params;
        let mut h = [[0u64; 8]; 2];
        let mut m = [[0u64; 16]; 2];
        for mem in 0..2 {
            for j in 0..4 {
                h[mem][j] = self.member_value(self.id_a(-1 - j as isize), mem)?;
                h[mem][4 + j] = self.member_value(self.id_e(-1 - j as isize), mem)?;
            }
            for t in 0..n.min(16) {
                m[mem][t] = self.member_value(self.id_w(t), mem)?;
            }
        }
        let satisfies_start = satisfies2(start, &h[0], &h[1], &m[0], &m[1]);
        let satisfies_final = satisfies2(self, &h[0], &h[1], &m[0], &m[1]);
        let shared = h[0] == h[1];
        let (sfs, at_n, at_n1, direct) = if shared {
            let mk = |steps: usize| SfsCollision {
                steps,
                chaining: words_to_bytes(&h[0], p.w),
                m1: words_to_bytes(&m[0], p.w),
                m2: words_to_bytes(&m[1], p.w),
                method: "generalized-condition characteristic search",
            };
            let c = mk(n);
            let v_n = verify(p, &c);
            let v_n1 = (n < p.k.len()).then(|| verify(p, &mk(n + 1)));
            (
                Some(c),
                Some(v_n),
                v_n1,
                direct_collides(p, n, &h[0], &m[0], &m[1]),
            )
        } else {
            (None, None, None, false)
        };
        Some(FoundPair {
            chaining1: h[0],
            chaining2: h[1],
            m1: m[0],
            m2: m[1],
            satisfies_start,
            satisfies_final,
            direct_collision: direct,
            sfs,
            verified_ir_at_n: at_n,
            verified_ir_at_n_plus_1: at_n1,
        })
    }
}

/// Three-phase guess-and-determine search from `start` (see the module
/// docs). Deterministic for a given seed and budget (the wall-clock limit
/// aside).
pub fn search(start: &Characteristic, opts: &SearchOptions) -> SearchResult {
    let t0 = Instant::now();
    let mut stats = SearchStats::default();
    let mut root = start.clone();
    stats.propagations += 1;
    match root.fixpoint(None, &opts.prop) {
        Err(c) => {
            stats.seconds = t0.elapsed().as_secs_f64();
            return SearchResult {
                outcome: Outcome::Contradiction,
                stats,
                final_char: root,
                pair: None,
                contradiction: Some(c),
                exhausted: false,
            };
        }
        Ok(s) => stats.revisions += s.revisions,
    }
    let mut rng = StdRng::seed_from_u64(opts.seed);
    let nn = root.bits.len();
    let mut critical: Vec<usize> = Vec::new();
    let mut limit = opts.restart_first.max(1) as f64;
    let mut last_contra: Option<Contradiction> = None;
    let learn = opts.phase1_nogood_cap > 0 && !opts.eager_signs && opts.restart_on_phase_cross;
    let mut phase1_nogoods: Vec<Vec<(usize, Gc)>> = Vec::new();
    let finish = |outcome: Outcome,
                  mut stats: SearchStats,
                  fc: Characteristic,
                  pair: Option<FoundPair>,
                  contra: Option<Contradiction>,
                  exhausted: bool| {
        stats.seconds = t0.elapsed().as_secs_f64();
        SearchResult {
            outcome,
            stats,
            final_char: fc,
            pair,
            contradiction: contra,
            exhausted,
        }
    };
    loop {
        let ord = Order {
            prio: (0..nn).map(|_| rng.gen::<u32>()).collect(),
            first: (0..nn).map(|_| rng.gen::<bool>()).collect(),
        };
        let mut cur = root.clone();
        let mut trail: Vec<Frame> = Vec::new();
        let mut contra_here = 0u64;
        let mut probed_at: Option<usize> = None;
        let mut restart_phase = 0u8;
        let cross_level = if opts.eager_signs { 3 } else { 2 };
        loop {
            if stats.decisions >= opts.max_decisions
                || t0.elapsed().as_secs_f64() >= opts.wall_seconds
            {
                return finish(Outcome::Budget, stats, cur, None, last_contra, false);
            }
            let Some((node, phase)) = choose(&cur, &ord, &critical, opts.eager_signs, opts.order)
            else {
                let pair = cur.extract_pair(start);
                if pair.is_none() {
                    // Cannot happen when every bit is a single pair; report
                    // as a contradiction-free budget stop so it is visible.
                    return finish(Outcome::Budget, stats, cur, None, last_contra, false);
                }
                return finish(Outcome::Pair, stats, cur, pair, None, false);
            };
            let first = match phase {
                1 => true,
                _ => ord.first[node],
            };
            let (v1, v2) = options(cur.bits[node], phase, first);
            if phase <= 3 {
                stats.phase_reached = stats.phase_reached.max(phase);
            }
            let mut pre_fail: Option<Contradiction> = None;
            if learn && phase == 2 && phase1_nogoods.iter().any(|ng| matches_nogood(&cur, ng)) {
                stats.phase1_nogood_hits += 1;
                pre_fail = Some(cur.contra(
                    node / cur.model.w,
                    node % cur.model.w,
                    "learned phase-1 refutation",
                ));
            }
            if opts.probe_leaf
                && pre_fail.is_none()
                && !opts.eager_signs
                && phase == 2
                && trail.last().map_or(false, |f| f.phase == 1)
                && probed_at != Some(trail.len())
            {
                stats.probe_rounds += 1;
                match cur.probe_cross(&opts.prop, &mut stats) {
                    Ok(true) => continue,
                    Ok(false) => probed_at = Some(trail.len()),
                    Err(c) => {
                        stats.probe_refutations += 1;
                        if learn {
                            let ng = phase1_choices(&trail);
                            if !phase1_nogoods.contains(&ng) {
                                if phase1_nogoods.len() == opts.phase1_nogood_cap {
                                    phase1_nogoods.remove(0);
                                }
                                phase1_nogoods.push(ng);
                                stats.phase1_nogoods += 1;
                            }
                        }
                        pre_fail = Some(c);
                    }
                }
            }
            if opts.trace && pre_fail.is_none() && phase > restart_phase {
                let (o, x, d, fx) = cur.bit_census();
                eprintln!(
                    "[restart {} decisions {} contradictions {}] entering phase {phase} at depth {}: census ?={o} x={x} -={d} fixed={fx} edges={}",
                    stats.restarts,
                    stats.decisions,
                    stats.contradictions,
                    trail.len(),
                    cur.two_bit_edges()
                );
                if phase == 2 || phase == 3 {
                    eprintln!("{}", cur.render());
                }
            }
            if pre_fail.is_none() {
                restart_phase = restart_phase.max(phase);
            }
            let mut res = match pre_fail {
                Some(c) => Err(c),
                None => {
                    stats.phase_decisions[(phase - 1) as usize] += 1;
                    let (snap, el) = cur.snapshot();
                    trail.push(Frame {
                        bits: snap,
                        edges_len: el,
                        node,
                        alt: v2,
                        alt_tried: false,
                        phase,
                    });
                    stats.max_depth = stats.max_depth.max(trail.len());
                    stats.decisions += 1;
                    cur.decide(node, v1, &opts.prop, &mut stats)
                }
            };
            let mut cross = false;
            while let Err(c) = res {
                probed_at = None;
                stats.contradictions += 1;
                contra_here += 1;
                last_contra = Some(c);
                if let Some(fr) = trail.last() {
                    if !fr.alt_tried && !critical.contains(&fr.node) {
                        critical.insert(0, fr.node);
                        critical.truncate(opts.critical_max);
                    }
                }
                loop {
                    let Some(fr) = trail.last_mut() else {
                        return finish(
                            Outcome::Contradiction,
                            stats,
                            root,
                            None,
                            last_contra,
                            true,
                        );
                    };
                    cur.restore(&fr.bits, fr.edges_len);
                    if !fr.alt_tried {
                        fr.alt_tried = true;
                        let (nd, alt) = (fr.node, fr.alt);
                        stats.decisions += 1;
                        res = cur.decide(nd, alt, &opts.prop, &mut stats);
                        break;
                    }
                    let popped = fr.phase;
                    trail.pop();
                    if opts.restart_on_phase_cross
                        && popped >= cross_level
                        && trail.last().map_or(false, |f| f.phase < cross_level)
                    {
                        cross = true;
                        res = Ok(());
                        break;
                    }
                }
            }
            if cross {
                stats.phase_cross_restarts += 1;
                if learn {
                    let ng = phase1_choices(&trail);
                    if !phase1_nogoods.contains(&ng) {
                        if phase1_nogoods.len() == opts.phase1_nogood_cap {
                            phase1_nogoods.remove(0);
                        }
                        phase1_nogoods.push(ng);
                        stats.phase1_nogoods += 1;
                    }
                }
                if opts.trace {
                    eprintln!(
                        "  phase-cross restart; last contradiction: {:?}",
                        last_contra
                    );
                }
            }
            if cross || contra_here as f64 >= limit {
                stats.restarts += 1;
                if stats.restarts > opts.max_restarts {
                    return finish(Outcome::Budget, stats, cur, None, last_contra, false);
                }
                if !cross {
                    limit *= opts.restart_growth;
                }
                break;
            }
        }
    }
}

// ── Staged search: message stage, then state stage ──────────────────────

/// The message-stage start: `W_t` is `?` for `t in words` (`t < n`) and
/// `-` otherwise (both for `t < 16` and for expanded words); one difference
/// group over `words`. `A`, `E` and the step auxiliaries are `?` and play no
/// role (they are not touched by schedule-only propagation).
pub fn message_start(p: &Sha2Params, n: usize, words: &[usize]) -> Characteristic {
    let mut ch = Characteristic::new(p, n);
    for t in 0..n {
        let g = if words.contains(&t) {
            GcWord::any(p.w)
        } else {
            GcWord::equal(p.w)
        };
        ch.set_word(ch.id_w(t), &g);
    }
    ch.differ = vec![words
        .iter()
        .filter(|&&t| t < n)
        .map(|&t| ch.id_w(t))
        .collect()];
    ch
}

/// Budget and policy of [`message_search`].
#[derive(Clone, Debug)]
pub struct MessageOptions {
    /// Seed: chooses the first sign of every `x` bit (nothing else; the
    /// bit order is fixed).
    pub seed: u64,
    /// Decisions over the whole enumeration.
    pub max_decisions: u64,
    /// Wall-clock limit in seconds.
    pub wall_seconds: f64,
    /// Stop after this many distinct solutions (at least 1).
    pub solutions: usize,
    /// Use two-bit conditions in the schedule-only propagation.
    pub two_bit: bool,
    /// Use XOR-difference linear propagation ([`PropConfig::xor_linear`]).
    pub xor_linear: bool,
    /// One difference group per word of the set (every word differs)
    /// instead of one group over the set.
    pub every_word: bool,
}

impl Default for MessageOptions {
    fn default() -> Self {
        MessageOptions {
            seed: 1,
            max_decisions: 10_000_000,
            wall_seconds: 60.0,
            solutions: 1,
            two_bit: true,
            xor_linear: true,
            every_word: false,
        }
    }
}

/// How a message-stage search ended.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MessageOutcome {
    /// At least one solution was found.
    Solution,
    /// No solution exists (start refuted by propagation, or the search
    /// space was exhausted without a solution).
    Contradiction,
    /// A budget ran out before the first solution.
    Budget,
}

/// One signed message characteristic.
#[derive(Clone, Debug)]
pub struct MessageSolution {
    /// Conditions of `W_0..W_{n-1}` after schedule-only propagation: every
    /// bit `-`, `u` or `n` (or `0`/`1` where the propagation fixed a value).
    pub w: Vec<GcWord>,
    /// Hamming weight (number of differing bits) of each `W_t`.
    pub weights: Vec<usize>,
    /// Sum of `weights`.
    pub total_weight: usize,
    /// The full schedule-only characteristic (`W`, `s0`, `s1` words and
    /// two-bit edges; state words `?`).
    pub characteristic: Characteristic,
}

impl MessageSolution {
    /// Signed difference string of `W_t` (MSB first): `-` for equal bits,
    /// `u`/`n` for signed differences, `x` for an unsigned difference, `?`
    /// otherwise; values are dropped.
    pub fn diff_string(&self, t: usize) -> String {
        signed_diff(&self.w[t]).render()
    }
}

/// Result of [`message_search`].
#[derive(Clone, Debug)]
pub struct MessageResult {
    /// How it ended.
    pub outcome: MessageOutcome,
    /// Distinct solutions in the order found (at most `solutions`).
    pub solutions: Vec<MessageSolution>,
    /// Counters (`phase_decisions[0]` differences, `[1]` signs).
    pub stats: SearchStats,
    /// The refuting contradiction on `Contradiction`, else the last one.
    pub contradiction: Option<Contradiction>,
    /// The whole search space was enumerated: there are no solutions
    /// beyond `solutions`.
    pub exhausted: bool,
}

/// Every bit mapped to its difference class with the sign kept: subsets of
/// `-` become `-`, `u`/`n` stay, other subsets of `x` become `x`, the rest
/// `?`. Used to fix the message differences without fixing values.
pub fn signed_diff(g: &GcWord) -> GcWord {
    GcWord {
        bits: g
            .bits
            .iter()
            .map(|&b| {
                if b.subset_of(Gc::EQ) {
                    Gc::EQ
                } else if b == Gc::UP || b == Gc::DOWN {
                    b
                } else if b.subset_of(Gc::DIFF) {
                    Gc::DIFF
                } else {
                    Gc::ANY
                }
            })
            .collect(),
    }
}

/// Message stage of the staged search: a depth-first search over the
/// differences and signs of the `W` bits of [`message_start`] with only
/// the schedule constraints active ([`PropConfig::schedule_only`]). Bits
/// are decided in word-index order, least significant bit first; a `?`
/// bit is tried as `-` first, then `x`; an `x` bit's sign is decided at
/// once, first sign by seed. Values are never decided. After a solution
/// the search backtracks from it, so later solutions differ from earlier
/// ones in at least one signed bit (an `x` where there was a `-`, or the
/// opposite sign). `Contradiction` with no solution is a proof that no
/// signed pattern passes the schedule constraints (complete branching);
/// it is not a proof about the state.
pub fn message_search(
    p: &Sha2Params,
    n: usize,
    words: &[usize],
    opts: &MessageOptions,
) -> MessageResult {
    let t0 = Instant::now();
    let cfg = PropConfig {
        two_bit: opts.two_bit,
        schedule_only: true,
        xor_linear: opts.xor_linear,
    };
    let mut stats = SearchStats::default();
    let mut cur = message_start(p, n, words);
    if opts.every_word {
        cur.differ = words
            .iter()
            .filter(|&&t| t < n)
            .map(|&t| vec![cur.id_w(t)])
            .collect();
    }
    let w = p.w;
    let mut sols: Vec<MessageSolution> = Vec::new();
    let finish = |outcome: MessageOutcome,
                  mut stats: SearchStats,
                  sols: Vec<MessageSolution>,
                  contra: Option<Contradiction>,
                  exhausted: bool| {
        stats.seconds = t0.elapsed().as_secs_f64();
        let outcome = if sols.is_empty() {
            outcome
        } else {
            MessageOutcome::Solution
        };
        MessageResult {
            outcome,
            solutions: sols,
            stats,
            contradiction: contra,
            exhausted,
        }
    };
    stats.propagations += 1;
    match cur.fixpoint(None, &cfg) {
        Err(c) => return finish(MessageOutcome::Contradiction, stats, sols, Some(c), true),
        Ok(s) => stats.revisions += s.revisions,
    }
    let mut rng = StdRng::seed_from_u64(opts.seed);
    let first_up: Vec<bool> = (0..n * w).map(|_| rng.gen::<bool>()).collect();
    let w_lo = cur.id_w(0) * w;
    let next = |ch: &Characteristic| -> Option<usize> {
        (w_lo..w_lo + n * w).find(|&nd| matches!(classify(ch.bits[nd]), Class::Open | Class::Cross))
    };
    let mut trail: Vec<Frame> = Vec::new();
    let mut last_contra: Option<Contradiction> = None;
    loop {
        if stats.decisions >= opts.max_decisions || t0.elapsed().as_secs_f64() >= opts.wall_seconds
        {
            return finish(MessageOutcome::Budget, stats, sols, last_contra, false);
        }
        let mut res = match next(&cur) {
            None => {
                let wv: Vec<GcWord> = (0..n).map(|t| cur.word(cur.id_w(t))).collect();
                let weights: Vec<usize> = wv
                    .iter()
                    .map(|g| g.bits.iter().filter(|b| b.subset_of(Gc::DIFF)).count())
                    .collect();
                let total_weight = weights.iter().sum();
                sols.push(MessageSolution {
                    w: wv,
                    weights,
                    total_weight,
                    characteristic: cur.clone(),
                });
                if sols.len() >= opts.solutions.max(1) {
                    return finish(MessageOutcome::Solution, stats, sols, last_contra, false);
                }
                // Backtrack from the leaf to enumerate the next solution.
                Err(None)
            }
            Some(nd) => {
                let g = cur.bits[nd];
                let (v1, v2, phase) = match classify(g) {
                    Class::Open => (g.intersect(Gc::EQ), g.intersect(Gc::DIFF), 1u8),
                    _ => {
                        let up = g.intersect(Gc::UP);
                        let dn = g.intersect(Gc::DOWN);
                        if first_up[nd - w_lo] {
                            (up, dn, 2)
                        } else {
                            (dn, up, 2)
                        }
                    }
                };
                stats.phase_reached = stats.phase_reached.max(phase);
                stats.phase_decisions[(phase - 1) as usize] += 1;
                let (snap, el) = cur.snapshot();
                trail.push(Frame {
                    bits: snap,
                    edges_len: el,
                    node: nd,
                    alt: v2,
                    alt_tried: false,
                    phase,
                });
                stats.max_depth = stats.max_depth.max(trail.len());
                stats.decisions += 1;
                cur.decide(nd, v1, &cfg, &mut stats).map_err(Some)
            }
        };
        while let Err(c) = res {
            if let Some(c) = c {
                stats.contradictions += 1;
                last_contra = Some(c);
            }
            loop {
                let Some(fr) = trail.last_mut() else {
                    let contra = if sols.is_empty() { last_contra } else { None };
                    return finish(MessageOutcome::Contradiction, stats, sols, contra, true);
                };
                cur.restore(&fr.bits, fr.edges_len);
                if !fr.alt_tried {
                    fr.alt_tried = true;
                    let (nd, alt) = (fr.node, fr.alt);
                    stats.decisions += 1;
                    res = cur.decide(nd, alt, &cfg, &mut stats).map_err(Some);
                    break;
                }
                trail.pop();
            }
        }
    }
}

/// Inclusive step window `lo..=hi` of a state template.
pub type StepWindow = std::ops::RangeInclusive<isize>;

/// Start characteristic of the state stage: `W_t` fixed to the signed
/// differences of `msg` ([`signed_diff`]: `-`, `u`, `n`, values unknown);
/// chaining value per `chaining`; `A_t` (`E_t`) is `?` for `t` in
/// `a_window` (`e_window`) and `-` elsewhere, or, with no window, `?` for
/// `t = 0..n-5` as in [`sfs_start`]; `A_t`, `E_t` for `t = n-4..n-1` are
/// always `-` (equal state after the last step). One difference group over
/// `words`. Not propagated (see [`staged_start_propagated`]).
pub fn staged_start(
    p: &Sha2Params,
    n: usize,
    words: &[usize],
    msg: &[GcWord],
    a_window: Option<&StepWindow>,
    e_window: Option<&StepWindow>,
    chaining: &Chaining,
) -> Characteristic {
    assert_eq!(msg.len(), n, "one message word per step");
    let mut ch = sfs_start(p, n, words, chaining);
    for (t, g) in msg.iter().enumerate() {
        ch.set_word(ch.id_w(t), &signed_diff(g));
    }
    for t in 0..n as isize {
        let tail = t >= n as isize - 4;
        if let Some(win) = a_window {
            let g = if win.contains(&t) && !tail {
                GcWord::any(p.w)
            } else {
                GcWord::equal(p.w)
            };
            ch.set_word(ch.id_a(t), &g);
        }
        if let Some(win) = e_window {
            let g = if win.contains(&t) && !tail {
                GcWord::any(p.w)
            } else {
                GcWord::equal(p.w)
            };
            ch.set_word(ch.id_e(t), &g);
        }
    }
    ch
}

/// [`staged_start`] followed by one full propagation; a contradiction
/// means the template is infeasible for this message solution.
pub fn staged_start_propagated(
    p: &Sha2Params,
    n: usize,
    words: &[usize],
    msg: &[GcWord],
    a_window: Option<&StepWindow>,
    e_window: Option<&StepWindow>,
    chaining: &Chaining,
) -> Result<Characteristic, Contradiction> {
    let mut ch = staged_start(p, n, words, msg, a_window, e_window, chaining);
    propagate(&mut ch)?;
    Ok(ch)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_techniques::hash::local_collision::{
        embed, LocalCollision, LocalCollisionSpec,
    };
    use crate::cryptanalysis::sym_techniques::hash::semi_free_start::sfs_by_local_collision;

    #[test]
    fn phase1_nogood_tracks_selected_half_and_prunes_only_matching_bits() {
        let p = toy(4);
        let mut ch = Characteristic::new(&p, 1);
        let node = ch.id_w(0) * ch.model.w;
        let frame = Frame {
            bits: ch.bits.clone(),
            edges_len: 0,
            node,
            alt: Gc::DIFF,
            alt_tried: false,
            phase: 1,
        };
        let equal_branch = phase1_choices(&[frame]);
        assert_eq!(equal_branch, vec![(node, Gc::EQ)]);
        assert!(!matches_nogood(&ch, &equal_branch));
        ch.bits[node] = Gc::ZERO;
        assert!(matches_nogood(&ch, &equal_branch));
        ch.bits[node] = Gc::DIFF;
        assert!(!matches_nogood(&ch, &equal_branch));

        let alternative = Frame {
            bits: vec![Gc::ANY; ch.bits.len()],
            edges_len: 0,
            node,
            alt: Gc::DIFF,
            alt_tried: true,
            phase: 1,
        };
        assert_eq!(phase1_choices(&[alternative]), vec![(node, Gc::DIFF)]);
    }

    #[test]
    fn modular_difference_carry_projection_and_roundtrip() {
        let p = toy(4);
        let mut ch = Characteristic::new(&p, 1);
        let id = ch.id_w(0);
        ch.add_modular_difference(id, 1);
        ch.set_bit(id, 0, Gc::DIFF);
        ch.set_bit(id, 1, Gc::EQ);
        ch.check_modular_differences(&mut Vec::new(), &mut Stats::default())
            .unwrap();
        assert_eq!(ch.bit(id, 0), Gc::UP);
        let parsed = Characteristic::parse(&p, &ch.render()).unwrap();
        assert_eq!(parsed.modular_differences, vec![(id, 1)]);
        assert_eq!(parsed.bit(id, 0), Gc::UP);

        let mut bad = Characteristic::new(&p, 1);
        let bad_id = bad.id_w(0);
        bad.add_modular_difference(bad_id, 1);
        bad.set_bit(bad_id, 0, Gc::DOWN);
        bad.set_bit(bad_id, 1, Gc::EQ);
        assert!(bad
            .check_modular_differences(&mut Vec::new(), &mut Stats::default())
            .is_err());
    }

    #[test]
    fn modular_difference_projection_matches_bruteforce_at_four_bits() {
        let p = toy(4);
        let choices = [
            Gc::ANY,
            Gc::EQ,
            Gc::DIFF,
            Gc::ZERO,
            Gc::ONE,
            Gc::UP,
            Gc::DOWN,
        ];
        for delta in 0..16u64 {
            let mut ch = Characteristic::new(&p, 1);
            let id = ch.id_w(0);
            ch.add_modular_difference(id, delta);
            for mut code in 0..7usize.pow(4) {
                let mut bits = vec![Gc::NONE; 4];
                for bit in &mut bits {
                    *bit = choices[code % choices.len()];
                    code /= choices.len();
                }
                ch.set_word(id, &GcWord { bits: bits.clone() });
                let mut expected = vec![Gc::NONE; 4];
                let mut count = 0;
                for x in 0..16u64 {
                    let y = (x + delta) & 15;
                    if (0..4).all(|i| bits[i].contains((x >> i) & 1 == 1, (y >> i) & 1 == 1)) {
                        count += 1;
                        for (i, e) in expected.iter_mut().enumerate() {
                            *e = e.union(Gc::pair((x >> i) & 1 == 1, (y >> i) & 1 == 1));
                        }
                    }
                }
                let result = ch.check_modular_differences(&mut Vec::new(), &mut Stats::default());
                if count == 0 {
                    assert!(result.is_err());
                } else {
                    result.unwrap();
                    assert_eq!(ch.word(id).bits, expected);
                }
            }
        }
    }

    fn toy(w: usize) -> Sha2Params {
        Sha2Params {
            name: "toy",
            w,
            big0: [1, 2, 3],
            big1: [1, 3, 2],
            small0: [1, 2, 1],
            small1: [3, 1, 2],
            k: vec![0b1011 & ((1u64 << w) - 1); 64],
        }
    }

    fn rand_gc(rng: &mut StdRng) -> Gc {
        match rng.gen_range(0..10) {
            0..=3 => Gc(1 << rng.gen_range(0..4)),
            4 => Gc::EQ,
            5 => Gc::DIFF,
            6 => Gc::ANY,
            _ => Gc(rng.gen_range(1..16)),
        }
    }

    fn pairs_of(g: &GcWord) -> Vec<(u64, u64)> {
        let mut v = vec![(0u64, 0u64)];
        for (i, bit) in g.bits.iter().enumerate() {
            let mut nv = Vec::new();
            for (x, y) in &v {
                for (bx, by) in bit.pairs() {
                    nv.push((x | (bx as u64) << i, y | (by as u64) << i));
                }
            }
            v = nv;
        }
        v
    }

    fn be16(bytes: &[u8], w: usize) -> [u64; 16] {
        bytes_to_words(bytes, w).try_into().unwrap()
    }
    fn be8(bytes: &[u8], w: usize) -> [u64; 8] {
        bytes_to_words(bytes, w).try_into().unwrap()
    }

    /// The carry-pair propagation of one modular sum is the exact
    /// projection: compared with brute-force enumeration on 4-bit words for
    /// the six-summand `E` equation, the five-summand `A` equation (with a
    /// complemented operand and the constant 1) and the four-summand
    /// schedule equation.
    #[test]
    fn add_revision_is_exact_projection() {
        let p = toy(4);
        let mut rng = StdRng::seed_from_u64(7);
        let base = Characteristic::new(&p, 17);
        let model = base.model.clone();
        let sums: Vec<usize> = (0..model.cons.len())
            .filter(|&c| matches!(model.cons[c], Con::Add { .. }))
            .collect();
        // E and A of step 0, and the schedule sum of W_16.
        let picks = [sums[0], sums[1], *sums.last().unwrap()];
        let mut checked = 0;
        for ci in picks {
            let Con::Add { ops, konst, out } = model.cons[ci].clone() else {
                panic!("not a sum")
            };
            for _ in 0..400 {
                let mut ch = base.clone();
                for &wd in ops.iter().map(|o| &o.0).chain([&out]) {
                    for b in 0..4 {
                        // Sparse operands keep brute force small.
                        let g = if rng.gen_bool(0.5) {
                            Gc(1 << rng.gen_range(0..4))
                        } else {
                            rand_gc(&mut rng)
                        };
                        ch.set_bit(wd, b, g);
                    }
                }
                let lists: Vec<Vec<(u64, u64)>> =
                    ops.iter().map(|&(o, _)| pairs_of(&ch.word(o))).collect();
                let outw = ch.word(out);
                let mut proj: Vec<Vec<Gc>> = vec![vec![Gc::NONE; 4]; ops.len() + 1];
                let mut idx = vec![0usize; ops.len()];
                let mut any = false;
                'outer: loop {
                    let (mut s1, mut s2) = (konst, konst);
                    for (j, l) in lists.iter().enumerate() {
                        let (x, y) = l[idx[j]];
                        let (x, y) = if ops[j].1 { (!x & 15, !y & 15) } else { (x, y) };
                        s1 = s1.wrapping_add(x);
                        s2 = s2.wrapping_add(y);
                    }
                    let (s1, s2) = (s1 & 15, s2 & 15);
                    if outw.contains_pair(s1, s2) {
                        any = true;
                        for (j, l) in lists.iter().enumerate() {
                            for b in 0..4 {
                                proj[j][b] = proj[j][b].union(Gc::pair(
                                    l[idx[j]].0 >> b & 1 == 1,
                                    l[idx[j]].1 >> b & 1 == 1,
                                ));
                            }
                        }
                        for b in 0..4 {
                            proj[ops.len()][b] = proj[ops.len()][b]
                                .union(Gc::pair(s1 >> b & 1 == 1, s2 >> b & 1 == 1));
                        }
                    }
                    for j in 0..idx.len() {
                        idx[j] += 1;
                        if idx[j] < lists[j].len() {
                            continue 'outer;
                        }
                        idx[j] = 0;
                    }
                    break;
                }
                let mut dirty = Vec::new();
                let mut st = Stats::default();
                let r = ch.revise(ci, &mut dirty, &mut st);
                assert_eq!(r.is_ok(), any, "constraint {ci}: satisfiable mismatch");
                if any {
                    for (j, &wd) in ops.iter().map(|o| &o.0).chain([&out]).enumerate() {
                        assert_eq!(ch.word(wd).bits, proj[j], "constraint {ci} word {j}");
                    }
                }
                checked += 1;
            }
        }
        assert_eq!(checked, 1200);
    }

    /// `Ch` and `Maj` revisions are exact (bits are independent); `Sigma`
    /// revisions are sound (never drop a brute-force solution).
    #[test]
    fn bitwise_revisions_exact_or_sound() {
        let p = toy(4);
        let mut rng = StdRng::seed_from_u64(11);
        let base = Characteristic::new(&p, 1);
        let model = base.model.clone();
        for ci in [0usize, 1, 2, 3] {
            for _ in 0..400 {
                let mut ch = base.clone();
                let words = model.cons[ci].words();
                for &wd in &words {
                    for b in 0..4 {
                        ch.set_bit(wd, b, rand_gc(&mut rng));
                    }
                }
                let before: Vec<GcWord> = words.iter().map(|&wd| ch.word(wd)).collect();
                let mut proj = vec![vec![Gc::NONE; 4]; words.len()];
                let mut any = false;
                match model.cons[ci].clone() {
                    Con::Xor3 { sh, .. } => {
                        let f = |x: u64| {
                            sh.iter().fold(0u64, |acc, s| {
                                acc ^ match *s {
                                    Shift::Rot(r) => ((x >> r) | (x << (4 - r))) & 15,
                                    Shift::Shr(r) => x >> r,
                                }
                            })
                        };
                        for (x1, x2) in pairs_of(&before[0]) {
                            let (o1, o2) = (f(x1), f(x2));
                            if before[1].contains_pair(o1, o2) {
                                any = true;
                                for b in 0..4 {
                                    proj[0][b] = proj[0][b]
                                        .union(Gc::pair(x1 >> b & 1 == 1, x2 >> b & 1 == 1));
                                    proj[1][b] = proj[1][b]
                                        .union(Gc::pair(o1 >> b & 1 == 1, o2 >> b & 1 == 1));
                                }
                            }
                        }
                    }
                    Con::Bool3 { f, .. } => {
                        for b in 0..4 {
                            let g: [Gc; 4] = std::array::from_fn(|k| before[k].bits[b]);
                            let mut ok = false;
                            enum_slice(&g, f, |tu| {
                                ok = true;
                                for k in 0..4 {
                                    proj[k][b] = proj[k][b].union(Gc(1 << tu[k]));
                                }
                            });
                            any = if b == 0 { ok } else { any && ok };
                        }
                    }
                    Con::Add { .. } => unreachable!(),
                }
                let mut dirty = Vec::new();
                let mut st = Stats::default();
                let r = ch.revise(ci, &mut dirty, &mut st);
                if any {
                    assert!(r.is_ok(), "constraint {ci}: refuted a satisfiable instance");
                    for (k, &wd) in words.iter().enumerate() {
                        let got = ch.word(wd);
                        let exact = GcWord {
                            bits: proj[k].clone(),
                        };
                        assert!(exact.subset_of(&got), "constraint {ci}: dropped a solution");
                        if matches!(model.cons[ci], Con::Bool3 { .. }) {
                            assert_eq!(got, exact, "constraint {ci}: not exact");
                        }
                    }
                } else if matches!(model.cons[ci], Con::Bool3 { .. }) {
                    assert!(r.is_err());
                }
            }
        }
    }

    /// C0: on route-1 20-step pairs (four seeds) the fully signed
    /// characteristic propagates with no contradiction and no change; the
    /// difference-only characteristic propagates without contradiction and
    /// still admits the pair. Also on random non-colliding pairs over 24
    /// steps (message expansion included).
    #[test]
    fn c0_propagation_sound_on_concrete_pairs() {
        let p = Sha2Params::sha256();
        for seed in 1..=4u64 {
            let c = sfs_by_local_collision(&p, 20, seed).expect("route-1 pair");
            assert!(verify(&p, &c));
            let (h, m1, m2) = (be8(&c.chaining, 32), be16(&c.m1, 32), be16(&c.m2, 32));
            let mut ch = from_pair(&p, 20, &h, &m1, &m2);
            assert!(satisfies(&ch, &h, &m1, &m2));
            let st = propagate(&mut ch).expect("from_pair must be consistent");
            assert_eq!(
                st.bits_changed, 0,
                "seed {seed}: from_pair changed by propagation"
            );
            let mut loose = differences_only(&ch);
            assert!(satisfies(&loose, &h, &m1, &m2));
            let st = propagate(&mut loose)
                .unwrap_or_else(|e| panic!("seed {seed}: differences_only contradicted: {e}"));
            assert!(st.bits_changed > 0);
            assert!(
                satisfies(&loose, &h, &m1, &m2),
                "seed {seed}: propagation removed the pair"
            );
            eprintln!(
                "C0 seed {seed}: differences_only propagation narrowed {} bits, {} two-bit edges, census {:?}",
                st.bits_changed,
                loose.two_bit_edges(),
                loose.bit_census()
            );
        }
        let mut rng = StdRng::seed_from_u64(3);
        for _ in 0..3 {
            let h: [u64; 8] = std::array::from_fn(|_| rng.gen::<u32>() as u64);
            let m1: [u64; 16] = std::array::from_fn(|_| rng.gen::<u32>() as u64);
            let mut m2 = m1;
            m2[rng.gen_range(0..16)] ^= 1 << rng.gen_range(0..32);
            let mut ch = from_pair(&p, 24, &h, &m1, &m2);
            assert_eq!(propagate(&mut ch).unwrap().bits_changed, 0);
            let mut loose = differences_only(&ch);
            propagate(&mut loose).expect("random pair differences_only");
            assert!(satisfies(&loose, &h, &m1, &m2));
        }
    }

    /// Render / parse round trip on A, E, W.
    #[test]
    fn text_round_trip() {
        let p = Sha2Params::sha256();
        let start = sfs_start(&p, 9, &[0, 1, 2, 3, 8], &Chaining::Free);
        let txt = start.render();
        let back = Characteristic::parse(&p, &txt).unwrap();
        assert_eq!(back.render(), txt);
        assert_eq!(back.differ, start.differ);
        let c = sfs_by_local_collision(&p, 20, 1).unwrap();
        let ch = from_pair(
            &p,
            20,
            &be8(&c.chaining, 32),
            &be16(&c.m1, 32),
            &be16(&c.m2, 32),
        );
        let back = Characteristic::parse(&p, &ch.render()).unwrap();
        for id in 0..ch.num_words() {
            if ch.model.is_primary(id) {
                assert_eq!(back.word(id), ch.word(id));
            } else {
                assert_eq!(back.word(id), GcWord::any(32));
            }
        }
    }

    fn one_step(
        p: &Sha2Params,
        chaining: &[GcWord; 8],
        w0: GcWord,
        a0: GcWord,
        e0: GcWord,
    ) -> Characteristic {
        let mut ch = Characteristic::new(p, 1);
        for j in 0..4 {
            ch.set_word(ch.id_a(-1 - j as isize), &chaining[j]);
            ch.set_word(ch.id_e(-1 - j as isize), &chaining[4 + j]);
        }
        ch.set_word(ch.id_w(0), &w0);
        ch.set_word(ch.id_a(0), &a0);
        ch.set_word(ch.id_e(0), &e0);
        ch
    }

    fn with_bit(base: GcWord, bit: usize, g: Gc) -> GcWord {
        let mut w = base;
        w.bits[bit] = g;
        w
    }

    /// C1 (negatives, propagation alone).
    #[test]
    fn c1_negatives_refuted_by_propagation() {
        let p = Sha2Params::sha256();
        let iv = [
            0x6a09e667u64,
            0xbb67ae85,
            0x3c6ef372,
            0xa54ff53a,
            0x510e527f,
            0x9b05688c,
            0x1f83d9ab,
            0x5be0cd19,
        ];
        let fixed: [GcWord; 8] = std::array::from_fn(|j| GcWord::constant(iv[j], 32));
        let free: [GcWord; 8] = std::array::from_fn(|_| GcWord::equal(32));
        let eq = GcWord::equal(32);
        // (a) single x at bit 0 of W_0, chaining fixed, A_0 and E_0 equal.
        let mut ch = one_step(
            &p,
            &fixed,
            with_bit(eq.clone(), 0, Gc::DIFF),
            eq.clone(),
            eq.clone(),
        );
        let e = propagate(&mut ch).expect_err("C1a must be refuted");
        eprintln!("C1a: {e}");
        // (b) x at bit 5 of W_0 with bits 0..4 equal but of unknown value,
        // chaining equal with unknown value, E_0 equal: refuting it needs
        // the carry pairs into bit 5 to be known equal.
        let mut ch = one_step(
            &p,
            &free,
            with_bit(eq.clone(), 5, Gc::DIFF),
            GcWord::any(32),
            eq.clone(),
        );
        let e = propagate(&mut ch).expect_err("C1b must be refuted");
        eprintln!("C1b: {e}");
        // (c) Inside the sum E_0 = A_{-4} + E_{-4} + S1 + CH + K + W_0:
        // A_{-4} has u at bit 3 and W_0 has u at bit 3 (both `-`
        // elsewhere, values unknown). Bit 3 agrees in parity, but the carry
        // into bit 4 is (0, 1), so E_0 cannot be all equal: refuted at bit 4
        // only through the carry pair. Control: u and n cancel (consistent).
        for (sign, expect_contra) in [(Gc::UP, true), (Gc::DOWN, false)] {
            let mut chain = free.clone();
            chain[3] = with_bit(eq.clone(), 3, Gc::UP);
            let mut ch = one_step(
                &p,
                &chain,
                with_bit(eq.clone(), 3, sign),
                GcWord::any(32),
                eq.clone(),
            );
            let r = propagate(&mut ch);
            assert_eq!(
                r.is_err(),
                expect_contra,
                "C1c sign {:?}: {:?}",
                sign.symbol(),
                r.err()
            );
            if let Err(e) = r {
                assert_eq!((e.word.as_str(), e.bit), ("E0", 4), "C1c refuted at {e}");
                eprintln!("C1c: {e}");
            }
        }
        // (d) no difference group can be satisfied by a characteristic
        // without free differences.
        let mut ch = sfs_start(&p, 9, &[0, 1, 2, 3, 8], &Chaining::Free);
        for t in [0usize, 1, 2, 3, 8] {
            ch.set_word(ch.id_w(t), &eq);
        }
        assert!(propagate(&mut ch).is_err());
    }

    /// C1 (two-bit conditions): three `Sigma1` bitslices of the same word
    /// each relate two unknown bits of `E_{-1}` (third input fixed to 0,
    /// output fixed); with odd total parity this is a contradiction no single
    /// bitslice sees, only the union-find.
    #[test]
    fn c1_two_bit_odd_cycle_needs_union_find() {
        let p = Sha2Params::sha256();
        let r = p.big1;
        let posn = |o: usize| [(o + r[0]) % 32, (o + r[1]) % 32, (o + r[2]) % 32];
        // Output bits 7, 12, 26 of Sigma1: cycle nodes {0, 5, 18}, fixed
        // inputs {13, 19, 23}.
        let outs = [7usize, 12, 26];
        let fixed_in = [13usize, 23, 19];
        let cycle = [0usize, 5, 18];
        for (o, f) in outs.iter().zip(fixed_in) {
            let ps = posn(*o);
            assert!(ps.contains(&f));
            assert_eq!(ps.iter().filter(|x| cycle.contains(x)).count(), 2);
        }
        for (out_vals, odd) in [([true, false, false], true), ([true, true, false], false)] {
            let mut ch = Characteristic::new(&p, 1);
            let e1 = ch.id_e(-1);
            ch.set_word(e1, &GcWord::equal(32));
            for f in fixed_in {
                ch.set_bit(e1, f, Gc::ZERO);
            }
            let s1 = ch.id_aux(WordKind::S1, 0);
            for (o, v) in outs.iter().zip(out_vals) {
                ch.set_bit(s1, *o, if v { Gc::ONE } else { Gc::ZERO });
            }
            let without = propagate_with(
                &mut ch.clone(),
                &PropConfig {
                    two_bit: false,
                    ..PropConfig::default()
                },
            );
            assert!(without.is_ok(), "bitslices alone must not see it");
            let with = propagate(&mut ch);
            if odd {
                let e = with.expect_err("odd cycle must be refuted");
                assert!(e.reason.contains("odd cycle"), "{e}");
            } else {
                assert!(with.is_ok());
                assert!(ch.two_bit_edges() >= 3);
            }
        }
    }

    fn assert_pair_ok(res: &SearchResult, n: usize) -> FoundPair {
        assert_eq!(
            res.outcome,
            Outcome::Pair,
            "{:?} {:?}",
            res.stats,
            res.contradiction
        );
        assert_eq!(res.stats.phase_reached, 3);
        let fp = res.pair.clone().expect("pair");
        assert!(
            fp.satisfies_start,
            "BUG: extracted pair violates the start characteristic"
        );
        assert!(
            fp.satisfies_final,
            "BUG: extracted pair violates the final characteristic"
        );
        assert_eq!(fp.chaining1, fp.chaining2);
        assert!(fp.direct_collision, "BUG: no direct collision at {n}");
        assert_eq!(fp.verified_ir_at_n, Some(true));
        fp
    }

    /// C2: from a start characteristic that only says "W_0..W_8 may differ
    /// on {0, 1, 2, 3, 8}, state equal after step 8, chaining equal and
    /// free", the search finds a 9-step local collision pair; embedded at
    /// steps 5..13 it is a 20-step SFS collision (verified) and not a
    /// 21-step one.
    #[test]
    fn c2_search_finds_local_collision_and_embeds_at_20() {
        let p = Sha2Params::sha256();
        let words = [0usize, 1, 2, 3, 8];
        let start = sfs_start(&p, 9, &words, &Chaining::Free);
        let mut found = Vec::new();
        for seed in 1..=3u64 {
            let opts = SearchOptions {
                seed,
                wall_seconds: 120.0,
                ..SearchOptions::default()
            };
            let res = search(&start, &opts);
            eprintln!(
                "C2 seed {seed}: outcome {:?} in {:.2} s: {:?}\n{}",
                res.outcome,
                res.stats.seconds,
                res.stats,
                res.final_char.render()
            );
            found.push(assert_pair_ok(&res, 9));
        }
        let fp = found[0].clone();
        // State equal after step 8 by direct evaluation, difference only
        // in the allowed words (all seeds).
        for fp in &found {
            let mut s1 = fp.chaining1;
            let mut s2 = fp.chaining1;
            for t in 0..9 {
                s1 = p.step(&s1, fp.m1[t], p.k[t]);
                s2 = p.step(&s2, fp.m2[t], p.k[t]);
                if !words.contains(&t) {
                    assert_eq!(fp.m1[t], fp.m2[t]);
                }
            }
            assert_eq!(s1, s2);
            assert!(fp.m1 != fp.m2);
        }
        // Embed at step 5 of a 20-step instance. The search used K_0..K_8;
        // only K_t + W_t enters a step, so both members' words are re-based
        // to W_t + K_t - K_{t+5}: same states, same modular message
        // differences, differences in the same words.
        let rebase = |x: u64, t: usize| x.wrapping_add(p.k[t]).wrapping_sub(p.k[t + 5]) & p.mask();
        let lc = LocalCollision {
            params: p.clone(),
            spec: LocalCollisionSpec {
                start: 5,
                bit: 0,
                positive: true,
            },
            state: fp.chaining1,
            w: std::array::from_fn(|t| rebase(fp.m1[t], t)),
            w2: std::array::from_fn(|t| rebase(fp.m2[t], t)),
            delta_w: std::array::from_fn(|t| {
                rebase(fp.m2[t], t).wrapping_sub(rebase(fp.m1[t], t)) & p.mask()
            }),
            trials: 0,
        };
        let e = embed(&lc, 99);
        let mk = |steps| SfsCollision {
            steps,
            chaining: e.chaining.clone(),
            m1: e.m1.clone(),
            m2: e.m2.clone(),
            method: "characteristic search, embedded",
        };
        assert!(
            verify(&p, &mk(20)),
            "embedded pair must collide at 20 steps"
        );
        assert!(
            !verify(&p, &mk(21)),
            "embedded pair must not collide at 21 steps"
        );
        eprintln!(
            "C2 embedded 20-step: {} {} {}",
            hex::encode(&e.chaining),
            hex::encode(&e.m1),
            hex::encode(&e.m2)
        );
    }

    /// C3: differences allowed only in W_3 and W_11 over 20 steps never
    /// give a pair.
    #[test]
    fn c3_wrong_start_gives_no_pair() {
        let p = Sha2Params::sha256();
        let start = sfs_start(&p, 20, &[3, 11], &Chaining::Free);
        let opts = SearchOptions {
            seed: 1,
            max_decisions: 20_000,
            wall_seconds: 60.0,
            ..SearchOptions::default()
        };
        let res = search(&start, &opts);
        eprintln!(
            "C3: outcome {:?} {:?} {:?}",
            res.outcome, res.stats, res.contradiction
        );
        assert_ne!(res.outcome, Outcome::Pair);
        assert!(res.pair.is_none());
    }

    /// Signed message differences (`W_0..W_{n-1}`) of a concrete pair.
    fn pair_msg_diffs(
        p: &Sha2Params,
        n: usize,
        h: &[u64; 8],
        m1: &[u64; 16],
        m2: &[u64; 16],
    ) -> Vec<GcWord> {
        let ch = from_pair(p, n, h, m1, m2);
        (0..n).map(|t| signed_diff(&ch.word(ch.id_w(t)))).collect()
    }

    /// Message-stage soundness: schedule-only propagation of the signed
    /// message differences of concrete pairs (route-1 20-step pairs, and
    /// random multi-word differences over 24 and 30 steps, expansion
    /// active) finds no contradiction and keeps the pair; a fully
    /// determined pair is unchanged by it.
    #[test]
    fn s0_schedule_only_propagation_sound_on_concrete_pairs() {
        let p = Sha2Params::sha256();
        let cfg = PropConfig {
            schedule_only: true,
            xor_linear: true,
            ..PropConfig::default()
        };
        let check = |n: usize, h: [u64; 8], m1: [u64; 16], m2: [u64; 16]| {
            let mut full = from_pair(&p, n, &h, &m1, &m2);
            assert_eq!(
                propagate_with(&mut full, &cfg)
                    .expect("full pair")
                    .bits_changed,
                0
            );
            let diffs = pair_msg_diffs(&p, n, &h, &m1, &m2);
            let words: Vec<usize> = (0..n)
                .filter(|&t| diffs[t].bits.iter().any(|b| *b != Gc::EQ))
                .collect();
            let mut ch = message_start(&p, n, &words);
            for t in 0..n {
                ch.set_word(ch.id_w(t), &diffs[t]);
            }
            assert!(satisfies(&ch, &h, &m1, &m2));
            propagate_with(&mut ch, &cfg)
                .unwrap_or_else(|e| panic!("n={n}: schedule-only contradicted: {e}"));
            assert!(
                satisfies(&ch, &h, &m1, &m2),
                "n={n}: schedule-only propagation removed the pair"
            );
            // The same with only the words' positions known (`?` inside).
            let mut ch = message_start(&p, n, &words);
            propagate_with(&mut ch, &cfg).expect("message_start of a real pair");
            assert!(satisfies(&ch, &h, &m1, &m2));
        };
        for seed in 1..=3u64 {
            let c = sfs_by_local_collision(&p, 20, seed).expect("route-1 pair");
            check(20, be8(&c.chaining, 32), be16(&c.m1, 32), be16(&c.m2, 32));
        }
        let mut rng = StdRng::seed_from_u64(5);
        for n in [24usize, 30] {
            for _ in 0..3 {
                let h: [u64; 8] = std::array::from_fn(|_| rng.gen::<u32>() as u64);
                let m1: [u64; 16] = std::array::from_fn(|_| rng.gen::<u32>() as u64);
                let mut m2 = m1;
                for _ in 0..3 {
                    m2[rng.gen_range(0..16)] ^= rng.gen::<u32>() as u64 & rng.gen::<u32>() as u64;
                }
                check(n, h, m1, m2);
            }
        }
        // The XOR-linear rule on the full model (all constraints) keeps
        // route-1 pairs in their difference-only characteristic.
        let full = PropConfig {
            xor_linear: true,
            ..PropConfig::default()
        };
        for seed in 1..=2u64 {
            let c = sfs_by_local_collision(&p, 20, seed).unwrap();
            let (h, m1, m2) = (be8(&c.chaining, 32), be16(&c.m1, 32), be16(&c.m2, 32));
            let mut loose = differences_only(&from_pair(&p, 20, &h, &m1, &m2));
            propagate_with(&mut loose, &full).expect("xor_linear on a real pair");
            assert!(satisfies(&loose, &h, &m1, &m2));
        }
    }

    /// The XOR-difference linear rule is the exact projection of the
    /// per-constraint difference system: brute force over all input XOR
    /// differences on 8-bit toy words, for `Sigma0` (rotations) and the
    /// schedule `sigma0` (with a shift).
    #[test]
    fn xor_linear_is_exact_projection() {
        let p = toy(8);
        let base = Characteristic::new(&p, 17);
        let model = base.model.clone();
        let picks = [0usize, model.first_sched];
        let mut rng = StdRng::seed_from_u64(13);
        for ci in picks {
            let Con::Xor3 { src, sh, out } = model.cons[ci].clone() else {
                panic!("not xor")
            };
            let lin = |d: u64| {
                sh.iter().fold(0u64, |acc, s| {
                    acc ^ match *s {
                        Shift::Rot(r) => ((d >> r) | (d << (8 - r))) & 255,
                        Shift::Shr(r) => d >> r,
                    }
                })
            };
            for _ in 0..500 {
                let mut ch = base.clone();
                let cls = |rng: &mut StdRng| match rng.gen_range(0..4) {
                    0 => Gc::EQ,
                    1 => Gc::DIFF,
                    _ => Gc::ANY,
                };
                for b in 0..8 {
                    ch.set_bit(src, b, cls(&mut rng));
                    ch.set_bit(out, b, cls(&mut rng));
                }
                let ok_bit = |g: Gc, d: bool| {
                    if d {
                        !g.intersect(Gc::DIFF).is_empty()
                    } else {
                        !g.intersect(Gc::EQ).is_empty()
                    }
                };
                let mut seen = [[false; 2]; 16];
                for d in 0..256u64 {
                    let o = lin(d);
                    let fits = (0..8).all(|b| {
                        ok_bit(ch.bit(src, b), d >> b & 1 == 1)
                            && ok_bit(ch.bit(out, b), o >> b & 1 == 1)
                    });
                    if fits {
                        for b in 0..8 {
                            seen[b][(d >> b & 1) as usize] = true;
                            seen[8 + b][(o >> b & 1) as usize] = true;
                        }
                    }
                }
                let any = seen.iter().any(|s| s[0] || s[1]);
                let before = ch.clone();
                let r = ch.revise_xor_linear(ci, &mut Vec::new(), &mut Stats::default());
                assert_eq!(r.is_ok(), any, "constraint {ci}: satisfiable mismatch");
                if !any {
                    continue;
                }
                for v in 0..16 {
                    let (id, b) = if v < 8 { (src, v) } else { (out, v - 8) };
                    let expect = match seen[v] {
                        [true, false] => before.bit(id, b).intersect(Gc::EQ),
                        [false, true] => before.bit(id, b).intersect(Gc::DIFF),
                        _ => before.bit(id, b),
                    };
                    assert_eq!(ch.bit(id, b), expect, "constraint {ci} var {v}");
                }
            }
        }
    }

    /// Message stage on {5,6,7,8,13}, n = 20: solutions exist (the schedule
    /// does not constrain these words at 20 steps), three distinct ones are
    /// enumerated, and the signed message differences of route-1 pairs pass
    /// the message-only propagation. On {3,11}: refuted (`W_19` equal forces
    /// `W_3` equal, then `W_18` equal forces `W_11` equal).
    #[test]
    fn s1_message_stage_positive_and_negative() {
        let p = Sha2Params::sha256();
        let words = [5usize, 6, 7, 8, 13];
        let opts = MessageOptions {
            solutions: 3,
            ..MessageOptions::default()
        };
        let r = message_search(&p, 20, &words, &opts);
        assert_eq!(r.outcome, MessageOutcome::Solution);
        assert_eq!(r.solutions.len(), 3);
        for (i, s) in r.solutions.iter().enumerate() {
            assert!(s.total_weight >= 1);
            for t in 0..20 {
                if !words.contains(&t) {
                    assert_eq!(s.weights[t], 0);
                }
                assert!(s.w[t]
                    .bits
                    .iter()
                    .all(|b| b.subset_of(Gc::EQ) || *b == Gc::UP || *b == Gc::DOWN));
            }
            for j in 0..i {
                let differs = (0..20).any(|t| s.diff_string(t) != r.solutions[j].diff_string(t));
                assert!(
                    differs,
                    "solutions {j} and {i} have the same signed pattern"
                );
            }
            eprintln!(
                "S1 solution {i}: weight {} {:?}",
                s.total_weight,
                words.iter().map(|&t| s.diff_string(t)).collect::<Vec<_>>()
            );
        }
        let cfg = PropConfig {
            schedule_only: true,
            ..PropConfig::default()
        };
        for seed in 1..=2u64 {
            let c = sfs_by_local_collision(&p, 20, seed).expect("route-1 pair");
            let (h, m1, m2) = (be8(&c.chaining, 32), be16(&c.m1, 32), be16(&c.m2, 32));
            let diffs = pair_msg_diffs(&p, 20, &h, &m1, &m2);
            let mut ch = message_start(&p, 20, &words);
            for t in 0..20 {
                ch.set_word(ch.id_w(t), &diffs[t]);
            }
            propagate_with(&mut ch, &cfg)
                .expect("route-1 message differences are schedule-consistent");
        }
        let r = message_search(&p, 20, &[3, 11], &MessageOptions::default());
        eprintln!("S1 {{3,11}}: {:?} {:?}", r.outcome, r.contradiction);
        assert_eq!(r.outcome, MessageOutcome::Contradiction);
        assert!(r.exhausted && r.solutions.is_empty());
    }

    /// Signed message differences of the 20-step pair that the plain
    /// search finds from `sfs_start(.., {5,6,7,8,13}, ..)` with `seed`
    /// (0.5..6 s per seed on the development host).
    fn plain_search_msg_diffs(seed: u64) -> Vec<GcWord> {
        let p = Sha2Params::sha256();
        let start = sfs_start(&p, 20, &[5, 6, 7, 8, 13], &Chaining::Free);
        let res = search(
            &start,
            &SearchOptions {
                seed,
                wall_seconds: 120.0,
                ..SearchOptions::default()
            },
        );
        let fp = assert_pair_ok(&res, 20);
        pair_msg_diffs(&p, 20, &fp.chaining1, &fp.m1, &fp.m2)
    }

    fn staged_from(
        diffs: &[GcWord],
        a: Option<&StepWindow>,
        e: Option<&StepWindow>,
    ) -> Characteristic {
        let p = Sha2Params::sha256();
        staged_start_propagated(&p, 20, &[5, 6, 7, 8, 13], diffs, a, e, &Chaining::Free)
            .expect("template of a known pair must be consistent")
    }

    /// Staged positive control: the state stage, started from the signed
    /// message differences (values unknown) of the pair the plain search
    /// finds with seed 2, with state windows `A 5..=5`, `E 5..=9` and step
    /// order, finds a pair that is verified at 20 steps and not at 21.
    /// State-search seeds 2 and 3 (770 and 12,541 decisions on the
    /// development host); seed 1 also finds one but needs 96,250 decisions
    /// (about 60 s), so it is left out to keep the test fast. The message
    /// differences do not come from [`message_search`]: at 20 steps the
    /// schedule leaves {5,6,7,8,13} unconstrained, so the message stage
    /// alone returns weight-1 patterns that admit no local collision (see
    /// the module docs).
    #[test]
    fn s2_staged_positive_control_with_windows() {
        let diffs = plain_search_msg_diffs(2);
        let start = staged_from(&diffs, Some(&(5..=5)), Some(&(5..=9)));
        for seed in [2u64, 3] {
            let opts = SearchOptions {
                seed,
                order: DecisionOrder::StepOrder,
                max_decisions: 40_000,
                wall_seconds: 300.0,
                ..SearchOptions::default()
            };
            let res = search(&start, &opts);
            eprintln!(
                "S2 seed {seed}: {:?} in {:.2} s: {:?}",
                res.outcome, res.stats.seconds, res.stats
            );
            let fp = assert_pair_ok(&res, 20);
            assert_eq!(fp.verified_ir_at_n_plus_1, Some(false));
            assert!(satisfies(&start, &fp.chaining1, &fp.m1, &fp.m2));
            let got = pair_msg_diffs(&start.params, 20, &fp.chaining1, &fp.m1, &fp.m2);
            assert_eq!(
                got, diffs,
                "the pair must have exactly the fixed signed message differences"
            );
        }
    }

    /// Staged without windows (state `?` on steps 0..15, as `sfs_start`):
    /// same message differences, seed 2. On this start the propagated
    /// template with windows and without are compared and printed.
    #[test]
    fn s3_staged_without_windows() {
        let diffs = plain_search_msg_diffs(2);
        let start = staged_from(&diffs, None, None);
        let win = staged_from(&diffs, Some(&(5..=5)), Some(&(5..=9)));
        eprintln!(
            "S3: propagated census without windows {:?}, with windows {:?}, identical: {}",
            start.bit_census(),
            win.bit_census(),
            start.render() == win.render()
        );
        let opts = SearchOptions {
            seed: 2,
            order: DecisionOrder::StepOrder,
            max_decisions: 40_000,
            wall_seconds: 300.0,
            ..SearchOptions::default()
        };
        let res = search(&start, &opts);
        eprintln!(
            "S3: {:?} in {:.2} s: {:?}",
            res.outcome, res.stats.seconds, res.stats
        );
        let fp = assert_pair_ok(&res, 20);
        assert_eq!(fp.verified_ir_at_n_plus_1, Some(false));
    }

    /// `StepOrder` and `Default` give the same result on a fully determined
    /// characteristic (no decision is made by either).
    #[test]
    fn s4_orders_agree_on_determined_characteristic() {
        let p = Sha2Params::sha256();
        let c = sfs_by_local_collision(&p, 20, 1).unwrap();
        let (h, m1, m2) = (be8(&c.chaining, 32), be16(&c.m1, 32), be16(&c.m2, 32));
        let mut ch = from_pair(&p, 20, &h, &m1, &m2);
        ch.differ = sfs_start(&p, 20, &[5, 6, 7, 8, 13], &Chaining::Free).differ;
        let mut out = Vec::new();
        for order in [DecisionOrder::Default, DecisionOrder::StepOrder] {
            let res = search(
                &ch,
                &SearchOptions {
                    order,
                    ..SearchOptions::default()
                },
            );
            assert_eq!(res.outcome, Outcome::Pair);
            assert_eq!(res.stats.decisions, 0);
            let fp = res.pair.unwrap();
            assert_eq!((fp.chaining1, fp.m1, fp.m2), (h, m1, m2));
            out.push(res.final_char.render_full());
        }
        assert_eq!(out[0], out[1]);
    }
}
