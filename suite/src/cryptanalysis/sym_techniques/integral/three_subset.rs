//! Three-subset division property without unknown subset (3SDP-wo-U).
//!
//! Y. Todo and M. Morii, "Bit-based division property and application to
//! Simon family" (FSE 2016) introduced the three-subset division property
//! (subsets `K` unknown, `L` known-one); Y. Hao, G. Leander, W. Meier, Y.
//! Todo and Q. Wang, "Modeling for three-subset division property without
//! unknown subset" (EUROCRYPT 2020) showed that when the non-active
//! input bits are known constants the unknown subset `K` can be dropped and
//! the propagation is a counting problem: for an input set `X` that takes
//! every value on the active bits `a` (the other bits fixed to a known
//! constant `c`),
//!
//! ```text
//! sum_{x in X} pi_v(F(x))  =  sum_{u in L} [coefficient of x^u in pi_v(F)]
//! ```
//!
//! where `pi_v(y) = prod_{i: v_i = 1} y_i` and `L = { a | s : s subset of
//! the one-bits of c }` is the set of input monomials whose sum over `X`
//! equals one. The right-hand side is the parity of the number of *exact monomial
//! trails* `L -> v` through the gates of `F`, where every gate contributes
//! the transition relation of its ANF coefficients:
//!
//! * COPY `x -> (x_1, x_2)`: `1 -> (1,0), (0,1), (1,1)` (since
//!   `x_1^{v_1} x_2^{v_2}` is `x^{v_1 | v_2}`), `0 -> (0,0)`;
//! * XOR: exactly one input carries the 1 (`x ^ y` has no `xy` monomial);
//! * AND: both inputs carry it (`x y` is a single monomial);
//! * S-box: `k -> u` iff `x^k` occurs in `pi_u(S(x))`
//!   ([`anf_coefficient_table`](super::division_property::anf_coefficient_table));
//! * modular addition: the carry recurrence of
//!   [`CarryModel`](super::division_property::CarryModel) (COPY / AND / XOR).
//!
//! The same trails are the "monomial trails" of Hu, Sun, Wang, Wang, Wang,
//! "An algebraic formulation of the division property" (ASIACRYPT 2020);
//! this module is an independent implementation of the counting by SAT
//! enumeration over the netlist of [`super::division_property`] using the
//! in-crate CDCL solver, and does not claim to reproduce any published
//! implementation. Hao et al. report no SIMON32 result of their own: they
//! cite Todo and Morii for the 15-round SIMON32 distinguisher (ePrint text,
//! see `docs/symmetric-source-check.md`), so no "3SDP-wo-U reaches 14 on
//! SIMON32" figure is attributed to that paper.
//!
//!
//! # SIMON32: 13 versus 14 rounds
//!
//! **Round frames.** Todo and Morii (FSE 2016, ePrint text) analyse the
//! division property of the output of the `N`-th round function and then
//! prepend one free round (plaintexts `(L0, F(L0) ⊕ R0)`), so their headlines
//! are 14 rounds (conventional) and 15 (three-subset with unknown subset).
//! In the analysis frame, which is the one used here, these are 13 and 14,
//! the numbers of this crate. Every "13" and "14" in this module is an
//! analysis-frame count.
//!
//! **Bit labels.** The paper's constant bit is the MSB of the half that enters
//! `f` (its `L`; our word 1 = `x`), and its balanced bits after 14 rounds are
//! bits {14, 7, 0} of the right half (our word 0 = `y`). Ours (constant at
//! block bit 16, balanced {1, 8, 15}) is the same pattern with both halves
//! rotated by +1. That the two are equivalent is an inference from the round
//! function commuting with an equal rotation of both words, not a statement
//! in the paper; the crate's own result being exactly the rotated pattern
//! supports it. "Best over all 32 constant positions" and the key counts
//! below are this crate's own runs: the paper tests only the first bit.
//!
//! The conventional model reaches 13 rounds on SIMON32 (state word 1 holds
//! the register that enters `f`; one constant bit in word 1, the other 31
//! bits active) and 12 when the constant bit is in word 0 (the paper does
//! not mention the word 0 case). Exhaustive
//! summation over the 2^31 inputs (`tests_arx::simon32_true_cube_sums`, 10 random
//! independent round keys, both constant values) shows bits 1, 8, 15 of word
//! 0 after 14 rounds (equivalently bits 1, 8, 15 of word 1 after 13) balanced
//! for every key tried, none after 15, and
//! [`three_subset_dp`] proves exactly these bits balanced for all keys and
//! both constant values (16 trails each, every key-monomial group even). The
//! conventional model finds trails to them (it cannot cancel trails), so
//! the extra round comes from the parity counting of the exact model, not
//! from a different gate decomposition: the whole-round-function division
//! trail table and the gate-level model reach the same unit vectors on a
//! 12-bit Simon-like toy. The numbers are in the `tests_arx` module docs.
//!
//! **Keys.** Round-key bits are formal variables (`KeyModel::Variables`):
//! the cube sum is a polynomial in the key bits, and trails that pick a key
//! bit end in different key monomials, which cannot cancel. The trails are
//! therefore grouped by the set of key bits they pick; the sum is the
//! polynomial with one monomial per group of odd size, so an output bit is
//! balanced for **all** keys iff every group is even. Known-one constants
//! (round constants) evaluate to 1 and are merged into one group.
//!
//! **Constants.** The result is for one fixed assignment of the non-active
//! block bits (`one_constants` lists the bits fixed to 1, the rest are 0);
//! [`three_subset_all_constants`] runs every assignment of a small set of
//! non-active bits, which is what a statement "for every value of the
//! constant bits" requires.
//!
//! Zero trails prove balance (as in the conventional model, which has
//! more spurious trails); an even non-zero count in every group also
//! proves it; an odd group proves the bit is **not** balanced for some key
//! (exact, not an over-approximation). Enumeration stops at
//! [`ThreeSubsetOptions::max_trails`] per output and L-vector and reports
//! [`BitVerdict::Unknown`].
//!
//! # Memory
//!
//! `max_trails` bounds the **trail count**, not memory: every enumerated trail
//! adds a blocking clause (one literal per decision variable) to the
//! solver of the current output bit and L-vector, so memory grows linearly
//! with the trails and a SIMON32 r = 14 run with `max_trails = 2_000_000`
//! reached about 6.6 GB. [`ThreeSubsetOptions::max_blocking_literals`] bounds
//! the memory: when the blocking clauses of one solver would exceed that many
//! literals the enumeration stops and the verdict is
//! [`BitVerdict::Unknown`] (never `Balanced`). The default keeps a solver at
//! well under a gigabyte; raise it together with `max_trails` for the long
//! targeted runs.

use super::division_property::{
    build_netlist_with, dependent_outputs, encode, kv, DpOptions, IntegralError, KeyModel, KeyVar,
    Semantics,
};
use crate::cryptanalysis::sat::{SolveResult, Solver};
use crate::cryptanalysis::sym_ir::Primitive;
use std::collections::BTreeMap;

/// Options of [`three_subset_dp`].
#[derive(Clone, Copy, Debug)]
pub struct ThreeSubsetOptions {
    /// Netlist options; `keys` is overridden to [`KeyModel::Variables`].
    pub dp: DpOptions,
    /// Most trails enumerated per output bit and L-vector.
    ///
    /// This bounds the trail count only, **not memory**; see
    /// [`max_blocking_literals`](Self::max_blocking_literals).
    pub max_trails: u64,
    /// Memory cap: most literals of blocking clauses added to one solver
    /// (one output bit and L-vector; the solver is dropped afterwards). When
    /// the next blocking clause would exceed it the enumeration stops and
    /// the verdict is [`BitVerdict::Unknown`], never `Balanced`. Each trail
    /// costs one clause of `decision`-variable-count literals, so this is
    /// roughly `max_trails x literals per clause` in memory terms.
    pub max_blocking_literals: u64,
    /// SAT conflict budget per enumeration step.
    pub conflict_budget: u64,
    /// Restrict the computation to these output bits (empty: all); the
    /// others get [`BitVerdict::Skipped`].
    pub only_outputs: &'static [usize],
}

impl Default for ThreeSubsetOptions {
    fn default() -> Self {
        ThreeSubsetOptions {
            dp: DpOptions::default(),
            max_trails: 20_000,
            max_blocking_literals: 64_000_000,
            conflict_budget: 2_000_000,
            only_outputs: &[],
        }
    }
}

/// Exact verdict on the cube sum of one output bit.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum BitVerdict {
    /// The sum is 0 for every key: no trail, or every key group even.
    Balanced {
        /// Trails enumerated (0 means none exists at all).
        trails: u64,
    },
    /// The sum is the non-zero key polynomial `polynomial` (a sum of
    /// monomials; the empty monomial is the constant 1).
    Unbalanced {
        /// Odd key groups.
        polynomial: Vec<Vec<KeyVar>>,
        /// Trails enumerated.
        trails: u64,
    },
    /// Enumeration or the solver ran out of budget.
    Unknown,
    /// Not computed ([`ThreeSubsetOptions::only_outputs`]).
    Skipped,
}

/// Result of [`three_subset_dp`].
#[derive(Clone, Debug)]
pub struct ThreeSubsetResult {
    /// One verdict per output (block) bit.
    pub verdicts: Vec<BitVerdict>,
    /// Output bits that depend on an active input bit through the gates
    /// (a balanced verdict on any other bit is trivial).
    pub dependent: Vec<bool>,
    /// Total trails enumerated.
    pub trails: u64,
}

impl ThreeSubsetResult {
    /// Dependent output bits with a [`BitVerdict::Balanced`] verdict.
    pub fn balanced(&self) -> Vec<usize> {
        (0..self.verdicts.len())
            .filter(|&i| {
                self.dependent[i] && matches!(self.verdicts[i], BitVerdict::Balanced { .. })
            })
            .collect()
    }

    /// Output bits whose verdict is [`BitVerdict::Unknown`].
    pub fn unknown(&self) -> Vec<usize> {
        (0..self.verdicts.len())
            .filter(|&i| self.verdicts[i] == BitVerdict::Unknown)
            .collect()
    }
}

/// Exact three-subset division property of the first `rounds` rounds of
/// `p`: the bits `active_bits` take all values, the other block bits are
/// constants, those listed in `one_constants` equal to 1 and the rest 0
/// (at most 6 listed). Scratch state bits start at 0.
pub fn three_subset_dp(
    p: &Primitive,
    rounds: usize,
    active_bits: &[usize],
    one_constants: &[usize],
    opts: &ThreeSubsetOptions,
) -> Result<ThreeSubsetResult, IntegralError> {
    assert!(one_constants.len() <= 6, "at most 6 one-constants");
    let dp = DpOptions {
        keys: KeyModel::Variables,
        ..opts.dp
    };
    let net = build_netlist_with(p, rounds, &dp)?;
    let enc = encode(&net, Semantics::Exact);
    let mut act = vec![false; p.block_bits];
    for &b in active_bits {
        act[b] = true;
    }
    for &c in one_constants {
        if act[c] {
            return Err(IntegralError::Unsupported(
                "a one-constant bit is also active".into(),
            ));
        }
    }
    if active_bits.is_empty() {
        // Without active bits the "sum" is a single evaluation, not a cube
        // sum, and an output that depends on no active bit is not balanced.
        return Err(IntegralError::Unsupported(
            "active_bits is empty: three-subset DP needs a non-empty active set".into(),
        ));
    }
    let dep = dependent_outputs(&net, &act);
    // The L set: the active vector plus every subset of the one-constants.
    let mut lset: Vec<Vec<bool>> = Vec::new();
    for mask in 0u32..(1 << one_constants.len()) {
        let mut v = act.clone();
        for (j, &c) in one_constants.iter().enumerate() {
            if mask >> j & 1 == 1 {
                v[c] = true;
            }
        }
        lset.push(v);
    }
    let mut verdicts = Vec::with_capacity(p.block_bits);
    let mut total = 0u64;
    for i in 0..p.block_bits {
        if !opts.only_outputs.is_empty() && !opts.only_outputs.contains(&i) {
            verdicts.push(BitVerdict::Skipped);
            continue;
        }
        let Some(_) = net.outputs[i] else {
            verdicts.push(BitVerdict::Balanced { trails: 0 });
            continue;
        };
        if !dep[i] {
            // Correct because `active_bits` is non-empty (checked above): an
            // output independent of every active bit is constant over the cube
            // and the sum of 2^|active| >= 2 equal values is 0.
            verdicts.push(BitVerdict::Balanced { trails: 0 });
            continue;
        }
        let mut parity: BTreeMap<Vec<u64>, bool> = BTreeMap::new();
        let mut trails = 0u64;
        let mut unknown = false;
        for lv in &lset {
            let mut solver = Solver::new(enc.n_vars);
            solver.conflict_budget = opts.conflict_budget;
            let mut ok = true;
            for c in &enc.clauses {
                ok &= solver.add_clause(c.clone());
            }
            for (j, &w) in net.inputs.iter().enumerate() {
                ok &= solver.add_clause(vec![if lv[j] { kv(w) } else { -kv(w) }]);
            }
            for j in 0..p.block_bits {
                if let Some(v) = enc.use_var.get(&(enc.og, j)) {
                    ok &= solver.add_clause(vec![if j == i { *v } else { -*v }]);
                }
            }
            if !ok {
                continue;
            }
            let mut n = 0u64;
            let mut blocked_lits = 0u64;
            loop {
                match solver.solve() {
                    SolveResult::Unsat => break,
                    SolveResult::Unknown => {
                        unknown = true;
                        break;
                    }
                    SolveResult::Sat => {
                        let m = solver.model();
                        n += 1;
                        let mut sig = vec![0u64; net.key_inputs.len().div_ceil(64)];
                        for (q, &(w, _)) in net.key_inputs.iter().enumerate() {
                            if m[kv(w) as usize - 1] {
                                sig[q / 64] |= 1 << (q % 64);
                            }
                        }
                        // Key wires are grouped by wire position, not by
                        // `KeyVar` label: exact while every key use gets a
                        // fresh wire; if one round-key bit appeared on two
                        // wires the grouping is only conservative (a
                        // spurious Unbalanced, never an unsound Balanced).
                        let e = parity.entry(sig).or_insert(false);
                        *e = !*e;
                        if n >= opts.max_trails {
                            unknown = true;
                            break;
                        }
                        if blocked_lits + enc.decision.len() as u64 > opts.max_blocking_literals {
                            unknown = true;
                            break;
                        }
                        blocked_lits += enc.decision.len() as u64;
                        let block: Vec<i32> = enc
                            .decision
                            .iter()
                            .map(|&v| if m[v as usize - 1] { -v } else { v })
                            .collect();
                        solver.reset_search();
                        if !solver.add_clause(block) {
                            break;
                        }
                    }
                }
            }
            trails += n;
            if unknown {
                break;
            }
        }
        total += trails;
        if unknown {
            verdicts.push(BitVerdict::Unknown);
            continue;
        }
        let polynomial: Vec<Vec<KeyVar>> = parity
            .iter()
            .filter(|(_, &odd)| odd)
            .map(|(sig, _)| {
                net.key_inputs
                    .iter()
                    .enumerate()
                    .filter(|(q, _)| sig[q / 64] >> (q % 64) & 1 == 1)
                    .map(|(_, &(_, kvar))| kvar)
                    .collect()
            })
            .collect();
        verdicts.push(if polynomial.is_empty() {
            BitVerdict::Balanced { trails }
        } else {
            BitVerdict::Unbalanced { polynomial, trails }
        });
    }
    Ok(ThreeSubsetResult {
        verdicts,
        dependent: dep,
        trails: total,
    })
}

/// [`three_subset_dp`] for every assignment of the non-active block bits
/// (at most 4 of them), i.e. a statement for all values of the constant
/// bits. Returns one result per assignment; an output bit is balanced for
/// all constants iff it is balanced in each ([`balanced_for_all`]).
pub fn three_subset_all_constants(
    p: &Primitive,
    rounds: usize,
    active_bits: &[usize],
    opts: &ThreeSubsetOptions,
) -> Result<Vec<ThreeSubsetResult>, IntegralError> {
    let rest: Vec<usize> = (0..p.block_bits)
        .filter(|b| !active_bits.contains(b))
        .collect();
    assert!(rest.len() <= 4, "at most 4 non-active bits");
    (0u32..1 << rest.len())
        .map(|mask| {
            let ones: Vec<usize> = rest
                .iter()
                .enumerate()
                .filter(|(j, _)| mask >> j & 1 == 1)
                .map(|(_, &b)| b)
                .collect();
            three_subset_dp(p, rounds, active_bits, &ones, opts)
        })
        .collect()
}

/// Output bits that are dependent and balanced in every result.
pub fn balanced_for_all(results: &[ThreeSubsetResult]) -> Vec<usize> {
    let n = results.first().map_or(0, |r| r.verdicts.len());
    (0..n)
        .filter(|&i| {
            results
                .iter()
                .all(|r| r.dependent[i] && matches!(r.verdicts[i], BitVerdict::Balanced { .. }))
        })
        .collect()
}
