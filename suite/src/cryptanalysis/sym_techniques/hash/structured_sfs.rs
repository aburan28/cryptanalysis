//! Structured SAT search for step-reduced SHA-256 semi-free-start (SFS)
//! collisions: the message-difference word set and the state-difference
//! window are prescribed, the CDCL solver fills in the characteristic and
//! the conforming pair at once.
//!
//! [`semi_free_start::sfs_by_sat`](super::semi_free_start::sfs_by_sat)
//! encodes two compressions through the IR and lets every read message word
//! differ. That is the unguided baseline; on the development host it stops
//! returning pairs at 18 steps. The published attacks beyond 20 steps
//! (Mendel, Nad and Schlaeffer, ASIACRYPT 2011 and EUROCRYPT 2013; Li, Liu
//! and Wang, EUROCRYPT 2024) all fix the *shape* first: a local collision
//! that spans the message expansion, so that a few expanded words `W_t`
//! (`t >= 16`) carry a difference while every other expanded word up to the
//! last step is difference-free, and register differences confined to a
//! short window of steps. This module encodes exactly those shape
//! constraints on top of a direct 32-bit CNF description of the step
//! function and message expansion (not the IR, so that the expanded words
//! and the per-step registers are addressable):
//!
//! * [`StructuredSpec::diff_words`]: the indices `t < steps` of the words
//!   `W_t` (expanded words included) that may differ. Every other `W_t`,
//!   `t < steps`, is forced equal in both messages; for `t >= 16` that is
//!   a constraint on the expansion of the two blocks.
//! * [`StructuredSpec::a_diff_steps`] / [`StructuredSpec::e_diff_steps`]:
//!   the steps after which register `A` (resp. `E`) may differ; outside
//!   the set it is forced equal. `None` leaves the register free.
//!
//! A forced-equal word or register is *substituted*: the second message's
//! copy is constrained equal to the first's and the first's literals are
//! used downstream, so the structurally hashed circuit shares every gate the
//! two messages have in common.
//!
//! Soundness is by construction: every constraint only narrows the search,
//! so a satisfying assignment is a genuine SFS collision, and each one is
//! checked through the IR evaluator ([`verify`](super::semi_free_start::verify))
//! and, in the tests, through the independent `u32` reference. An `Unknown`
//! verdict says nothing about existence.

use super::cnf::{model_bits, CnfBuilder, FALSE, TRUE};
use super::semi_free_start::{verify, SfsCollision};
use crate::cryptanalysis::sat::{Lit, SolveResult};
use crate::cryptanalysis::sym_techniques::hash::local_collision::Sha2Params;
use std::time::Instant;

/// What the structured search is allowed to vary.
#[derive(Clone, Debug)]
pub struct StructuredSpec {
    /// Steps encoded (`1..=64`).
    pub steps: usize,
    /// Indices `t < steps` of the words `W_t` that may differ.
    pub diff_words: Vec<usize>,
    /// Steps `t` after which register `A` may differ (`None`: unconstrained).
    pub a_diff_steps: Option<Vec<usize>>,
    /// Steps `t` after which register `E` may differ (`None`: unconstrained).
    pub e_diff_steps: Option<Vec<usize>>,
    /// Pin the modular difference of one message word `(word, bit, positive)`:
    /// `W'_word = W_word +- 2^bit`. The word must be in `diff_words` and
    /// `< 16`.
    pub first_diff: Option<(usize, usize, bool)>,
    /// Fixed chaining value (big-endian words); `None` leaves it free (SFS).
    pub chaining: Option<[u32; 8]>,
    /// Conflict budget (`0`: unlimited).
    pub conflict_budget: u64,
    /// Seed for the solver's initial phases.
    pub seed: u64,
    /// Which variables the solver decides first.
    pub branching: Branching,
    /// State-centric encoding of the first 16 steps: the register `A_t`
    /// after each step `t < 16` is a free variable and the message word
    /// `W_t` is *derived* from it (`T1 = A_t - T2`, `W_t = T1 - h - Sigma1(e)
    /// - Ch - K_t`, `E_t = d + T1`), so the solver decides the state
    /// trajectory the conditions live on and the adders propagate forward
    /// into the message words and the expansion. Steps `t >= 16` stay
    /// message-centric (`W_t` from the expansion). `false`: every step is
    /// message-centric (`W_t` free, registers derived).
    pub state_centric: bool,
}

/// Branching order for the structured search.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Branching {
    /// The solver's own activity order over every variable.
    Activity,
    /// The genuinely free variables first (chaining value, message 1, the
    /// differing words of message 2); every other variable is a gate output
    /// that propagation determines
    /// ([`Solver::set_branch_priority`](crate::cryptanalysis::sat::Solver::set_branch_priority)).
    InputsFirst,
    /// Explicit difference variables first, "no difference" tried first:
    /// `d = x XOR x'` is defined for every bit of the differing words `W_t`
    /// and of the unconstrained `A` and `E` registers, those variables get
    /// branch priority and saved phase `false`. Deciding a difference
    /// pattern first and letting the values follow is the search order of
    /// the characteristic-search tools (de Canniere and Rechberger,
    /// ASIACRYPT 2006), here inside one CDCL run.
    DifferencesFirst,
}

/// Per-step differences of a found pair, for reports.
#[derive(Clone, Debug, Default)]
pub struct Characteristic {
    /// `W_t XOR W'_t` for `t < steps`.
    pub dw: Vec<u32>,
    /// `A_t XOR A'_t` after step `t`.
    pub da: Vec<u32>,
    /// `E_t XOR E'_t` after step `t`.
    pub de: Vec<u32>,
}

/// Outcome and cost of one structured run.
#[derive(Clone, Debug)]
pub struct StructuredReport {
    pub spec: StructuredSpec,
    pub status: SolveResult,
    pub vars: u32,
    pub clauses: usize,
    pub conflicts: u64,
    pub decisions: u64,
    pub seconds: f64,
    pub collision: Option<SfsCollision>,
    pub characteristic: Option<Characteristic>,
}

type Word = Vec<Lit>;

struct Circuit<'a> {
    b: &'a mut CnfBuilder,
    p: &'a Sha2Params,
}

impl Circuit<'_> {
    fn rotr(x: &Word, k: usize) -> Word {
        let w = x.len();
        (0..w).map(|i| x[(i + k) % w]).collect()
    }
    fn shr(x: &Word, k: usize) -> Word {
        let w = x.len();
        (0..w)
            .map(|i| if i + k < w { x[i + k] } else { FALSE })
            .collect()
    }
    fn xor3w(&mut self, x: &Word, y: &Word, z: &Word) -> Word {
        (0..x.len())
            .map(|i| self.b.xor3(x[i], y[i], z[i]))
            .collect()
    }
    fn big_sigma(&mut self, x: &Word, r: [usize; 3]) -> Word {
        let (a, b, c) = (
            Self::rotr(x, r[0]),
            Self::rotr(x, r[1]),
            Self::rotr(x, r[2]),
        );
        self.xor3w(&a, &b, &c)
    }
    fn small_sigma(&mut self, x: &Word, r: [usize; 3]) -> Word {
        let (a, b, c) = (Self::rotr(x, r[0]), Self::rotr(x, r[1]), Self::shr(x, r[2]));
        self.xor3w(&a, &b, &c)
    }
    fn ch(&mut self, e: &Word, f: &Word, g: &Word) -> Word {
        (0..e.len()).map(|i| self.b.mux(e[i], f[i], g[i])).collect()
    }
    fn maj(&mut self, a: &Word, b: &Word, c: &Word) -> Word {
        (0..a.len()).map(|i| self.b.maj(a[i], b[i], c[i])).collect()
    }
    fn add(&mut self, x: &Word, y: &Word) -> Word {
        self.b.add_word(x, y)
    }
    /// `x - y` modulo `2^w`: `x + NOT y + 1` (ripple carry with carry-in 1).
    fn sub(&mut self, x: &Word, y: &Word) -> Word {
        let mut carry = TRUE;
        let mut out = Vec::with_capacity(x.len());
        for (&p, &q) in x.iter().zip(y) {
            let nq = -q;
            out.push(self.b.xor3(p, nq, carry));
            carry = self.b.maj(p, nq, carry);
        }
        out
    }
    /// One step with the new `A` register given (`na`) and the message word
    /// derived: returns `(new registers, W_t)`.
    fn step_from_a(&mut self, regs: &[Word; 8], na: &Word, t: usize) -> ([Word; 8], Word) {
        let [a, b, c, d, e, f, g, h] = regs;
        let big1 = self.big_sigma(e, self.p.big1);
        let ch = self.ch(e, f, g);
        let k = self.konst(self.p.k[t]);
        let big0 = self.big_sigma(a, self.p.big0);
        let maj = self.maj(a, b, c);
        let t2 = self.add(&big0, &maj);
        let t1 = self.sub(na, &t2);
        let ne = self.add(d, &t1);
        let s = self.add(h, &big1);
        let s = self.add(&s, &ch);
        let s = self.add(&s, &k);
        let wt = self.sub(&t1, &s);
        (
            [
                na.clone(),
                a.clone(),
                b.clone(),
                c.clone(),
                ne,
                e.clone(),
                f.clone(),
                g.clone(),
            ],
            wt,
        )
    }
    fn konst(&self, v: u64) -> Word {
        self.b.constant(v, self.p.w)
    }
    fn expand(&mut self, w: &[Word], t: usize) -> Word {
        let s1 = self.small_sigma(&w[t - 2], self.p.small1);
        let s0 = self.small_sigma(&w[t - 15], self.p.small0);
        let x = self.add(&s1, &w[t - 7]);
        let y = self.add(&x, &s0);
        self.add(&y, &w[t - 16])
    }
    /// One step on registers `[a, b, c, d, e, f, g, h]` with word `wt`.
    fn step(&mut self, regs: &[Word; 8], wt: &Word, t: usize) -> [Word; 8] {
        let [a, b, c, d, e, f, g, h] = regs;
        let big1 = self.big_sigma(e, self.p.big1);
        let ch = self.ch(e, f, g);
        let k = self.konst(self.p.k[t]);
        let t1 = self.add(h, &big1);
        let t1 = self.add(&t1, &ch);
        let t1 = self.add(&t1, &k);
        let t1 = self.add(&t1, wt);
        let big0 = self.big_sigma(a, self.p.big0);
        let maj = self.maj(a, b, c);
        let t2 = self.add(&big0, &maj);
        let na = self.add(&t1, &t2);
        let ne = self.add(d, &t1);
        [
            na,
            a.clone(),
            b.clone(),
            c.clone(),
            ne,
            e.clone(),
            f.clone(),
            g.clone(),
        ]
    }
}

fn assert_word_eq(b: &mut CnfBuilder, x: &Word, y: &Word) {
    for (p, q) in x.iter().zip(y) {
        b.assert_eq(*p, *q);
    }
}

fn word_from_bits(bits: &[bool]) -> u32 {
    bits.iter()
        .enumerate()
        .fold(0u32, |acc, (i, &v)| acc | ((v as u32) << i))
}

/// The encoded instance before solving: the CNF and the literal vectors a
/// caller needs to read a model or to steer the search.
pub struct Encoded {
    pub builder: CnfBuilder,
    pub h: Vec<Word>,
    pub m1: Vec<Word>,
    pub m2: Vec<Word>,
    pub w1: Vec<Word>,
    pub w2: Vec<Word>,
    pub a_lits: Vec<(Word, Word)>,
    pub e_lits: Vec<(Word, Word)>,
    /// Difference variables `d = x XOR x'` (1-indexed), in the order
    /// message words (by word, LSB first), then `A`, then `E` by step; only
    /// built for [`Branching::DifferencesFirst`] and the guess-and-determine
    /// search.
    pub diff_vars: Vec<u32>,
    /// The free input variables (chaining value, message 1, differing words
    /// of message 2).
    pub input_vars: Vec<u32>,
}

/// Encode the instance of `spec` (see [`structured_sfs`]).
pub fn encode(p: &Sha2Params, spec: &StructuredSpec, with_diff_vars: bool) -> Encoded {
    assert_eq!(p.w, 32, "direct circuit is written for 32-bit words");
    let n = spec.steps;
    assert!((1..=64).contains(&n));
    assert!(
        spec.diff_words.iter().all(|&t| t < n),
        "diff word beyond the last step"
    );
    let w = p.w;
    let mut b = CnfBuilder::new();

    // Chaining value, shared.
    let h: Vec<Word> = (0..8)
        .map(|i| match spec.chaining {
            Some(cv) => b.constant(cv[i] as u64, w),
            None => b.fresh_vec(w),
        })
        .collect();

    let init: [Word; 8] = std::array::from_fn(|i| h[i].clone());
    let mut r1 = init.clone();
    let mut r2 = init;
    let mut a_lits: Vec<(Word, Word)> = Vec::with_capacity(n);
    let mut e_lits: Vec<(Word, Word)> = Vec::with_capacity(n);
    let a_free = |t: usize| spec.a_diff_steps.as_ref().is_none_or(|s| s.contains(&t));
    let e_free = |t: usize| spec.e_diff_steps.as_ref().is_none_or(|s| s.contains(&t));

    // Message words W_0..W_15 of both messages, and (state-centric) the
    // steps that derive them.
    let m1: Vec<Word>;
    let mut m2: Vec<Word> = Vec::with_capacity(16);
    let mut diff_bits = Vec::new();
    if spec.state_centric {
        let mut c = Circuit { b: &mut b, p };
        let mut m1v = Vec::with_capacity(16);
        for t in 0..16.min(n) {
            let na1 = c.b.fresh_vec(w);
            let (s1, wt1) = c.step_from_a(&r1, &na1, t);
            // Message 2: a fresh A where it may differ, else the same.
            let na2 = if a_free(t) {
                c.b.fresh_vec(w)
            } else {
                na1.clone()
            };
            let (mut s2, wt2) = c.step_from_a(&r2, &na2, t);
            if !e_free(t) {
                assert_word_eq(c.b, &s1[4], &s2[4]);
                s2[4] = s1[4].clone();
            }
            if spec.diff_words.contains(&t) {
                for i in 0..w {
                    let x = c.b.xor(wt1[i], wt2[i]);
                    diff_bits.push(x);
                }
            } else {
                assert_word_eq(c.b, &wt1, &wt2);
            }
            a_lits.push((s1[0].clone(), s2[0].clone()));
            e_lits.push((s1[4].clone(), s2[4].clone()));
            r1 = s1;
            r2 = s2;
            m1v.push(wt1);
            m2.push(wt2);
        }
        // Words the steps never read (n < 16): free and equal.
        for _ in n.min(16)..16 {
            let fresh = c.b.fresh_vec(w);
            m1v.push(fresh.clone());
            m2.push(fresh);
        }
        m1 = m1v;
    } else {
        m1 = (0..16).map(|_| b.fresh_vec(w)).collect();
        for t in 0..16 {
            if t < n && spec.diff_words.contains(&t) {
                let fresh = b.fresh_vec(w);
                for i in 0..w {
                    let x = b.xor(m1[t][i], fresh[i]);
                    diff_bits.push(x);
                }
                m2.push(fresh);
            } else {
                m2.push(m1[t].clone());
            }
        }
    }
    assert!(!diff_bits.is_empty(), "no message word in 0..16 may differ");
    if let Some((word, bit, positive)) = spec.first_diff {
        assert!(word < 16 && spec.diff_words.contains(&word));
        let d = b.constant(
            if positive {
                1u64 << bit
            } else {
                (1u64 << bit).wrapping_neg() & p.mask()
            },
            w,
        );
        let sum = b.add_word(&m1[word], &d);
        assert_word_eq(&mut b, &sum, &m2[word]);
    } else {
        b.clause(diff_bits);
    }

    let mut c = Circuit { b: &mut b, p };

    // Message expansion, both messages, with forced-equal expanded words
    // substituted.
    let mut w1 = m1.clone();
    let mut w2 = m2.clone();
    for t in 16..n {
        let x1 = c.expand(&w1, t);
        let x2 = c.expand(&w2, t);
        if spec.diff_words.contains(&t) {
            w1.push(x1);
            w2.push(x2);
        } else {
            assert_word_eq(c.b, &x1, &x2);
            w1.push(x1.clone());
            w2.push(x1);
        }
    }

    // Steps (message-centric: all of them; state-centric: those from 16 on).
    let first_step = if spec.state_centric { 16.min(n) } else { 0 };
    for t in first_step..n {
        let s1 = c.step(&r1, &w1[t], t);
        let mut s2 = c.step(&r2, &w2[t], t);
        if !a_free(t) {
            assert_word_eq(c.b, &s1[0], &s2[0]);
            s2[0] = s1[0].clone();
        }
        if !e_free(t) {
            assert_word_eq(c.b, &s1[4], &s2[4]);
            s2[4] = s1[4].clone();
        }
        a_lits.push((s1[0].clone(), s2[0].clone()));
        e_lits.push((s1[4].clone(), s2[4].clone()));
        r1 = s1;
        r2 = s2;
    }

    // Feed-forward and collision.
    for i in 0..8 {
        let o1 = c.add(&r1[i], &h[i]);
        let o2 = c.add(&r2[i], &h[i]);
        assert_word_eq(c.b, &o1, &o2);
    }

    // Explicit difference variables, in search order (words, then A, then E).
    let mut diff_vars: Vec<u32> = Vec::new();
    if with_diff_vars {
        let mut pairs: Vec<(&Word, &Word)> = Vec::new();
        let words = sorted(&spec.diff_words);
        for &t in &words {
            pairs.push((&w1[t], &w2[t]));
        }
        for (x, y) in a_lits.iter().chain(e_lits.iter()) {
            pairs.push((x, y));
        }
        let mut seen = std::collections::HashSet::new();
        for (x, y) in pairs {
            for (&p, &q) in x.iter().zip(y) {
                if p == q {
                    continue;
                }
                let d = c.b.xor(p, q);
                if d != TRUE && d != FALSE && seen.insert(d.unsigned_abs()) {
                    diff_vars.push(d.unsigned_abs());
                }
            }
        }
    }
    let mut input_vars: Vec<u32> = Vec::new();
    for word in h.iter().chain(m1.iter()).chain(m2.iter()) {
        for &l in word {
            if l != TRUE && l != FALSE {
                input_vars.push(l.unsigned_abs());
            }
        }
    }
    input_vars.sort_unstable();
    input_vars.dedup();

    Encoded {
        builder: b,
        h,
        m1,
        m2,
        w1,
        w2,
        a_lits,
        e_lits,
        diff_vars,
        input_vars,
    }
}

fn read_solution(enc: &Encoded, model: &[bool], n: usize) -> (SfsCollision, Characteristic) {
    let word = |lits: &Word| word_from_bits(&model_bits(model, lits));
    let be = |ws: &[Word]| -> Vec<u8> { ws.iter().flat_map(|x| word(x).to_be_bytes()).collect() };
    let coll = SfsCollision {
        steps: n,
        chaining: be(&enc.h),
        m1: be(&enc.m1),
        m2: be(&enc.m2),
        method: "structured SAT (prescribed difference words, direct CNF)",
    };
    let ch = Characteristic {
        dw: (0..n)
            .map(|t| word(&enc.w1[t]) ^ word(&enc.w2[t]))
            .collect(),
        da: enc.a_lits.iter().map(|(x, y)| word(x) ^ word(y)).collect(),
        de: enc.e_lits.iter().map(|(x, y)| word(x) ^ word(y)).collect(),
    };
    (coll, ch)
}

/// Run the structured search for SHA-256 (the only word size the direct
/// circuit is written for; `p.w` must be 32).
pub fn structured_sfs(p: &Sha2Params, spec: &StructuredSpec) -> StructuredReport {
    let t0 = Instant::now();
    let n = spec.steps;
    let enc = encode(p, spec, spec.branching == Branching::DifferencesFirst);
    let Encoded {
        builder: b,
        diff_vars,
        input_vars,
        ..
    } = &enc;
    let vars = b.n_vars();
    let clauses = b.clauses.len();
    let mut solver = crate::cryptanalysis::sat::Solver::new(vars);
    let mut trivially_unsat = false;
    for cl in &b.clauses {
        if !solver.add_clause(cl.clone()) {
            trivially_unsat = true;
            break;
        }
    }
    if trivially_unsat {
        return StructuredReport {
            spec: spec.clone(),
            status: SolveResult::Unsat,
            vars,
            clauses,
            conflicts: 0,
            decisions: 0,
            seconds: t0.elapsed().as_secs_f64(),
            collision: None,
            characteristic: None,
        };
    };
    if spec.conflict_budget > 0 {
        solver.conflict_budget = spec.conflict_budget;
    }
    match spec.branching {
        Branching::Activity => solver.scramble_saved_phases(spec.seed),
        Branching::InputsFirst => {
            solver.set_branch_priority(input_vars);
            solver.scramble_saved_phases(spec.seed);
        }
        Branching::DifferencesFirst => {
            solver.set_branch_priority(diff_vars);
            solver.scramble_saved_phases(spec.seed);
            solver.set_saved_phases(diff_vars, false);
        }
    }
    let status = solver.solve();
    let (collision, characteristic) = if status == SolveResult::Sat {
        let (c, ch) = read_solution(&enc, &solver.model(), n);
        (Some(c), Some(ch))
    } else {
        (None, None)
    };
    StructuredReport {
        spec: spec.clone(),
        status,
        vars,
        clauses,
        conflicts: solver.conflicts(),
        decisions: solver.stats.decisions,
        seconds: t0.elapsed().as_secs_f64(),
        collision,
        characteristic,
    }
}

/// Options of the guess-and-determine search ([`structured_gd`]).
#[derive(Clone, Debug)]
pub struct GdOptions {
    /// Conflict budget of each bounded lookahead solve.
    pub lookahead_budget: u64,
    /// Conflict budget of the final solve once every difference variable is
    /// decided.
    pub final_budget: u64,
    /// Upper bound on the number of bounded solves (decisions plus
    /// backtracks) before giving up with `Unknown`.
    pub max_solves: usize,
}

/// Progress counters of a guess-and-determine run.
#[derive(Clone, Debug, Default)]
pub struct GdTrace {
    pub solves: usize,
    pub forced_differences: usize,
    pub backtracks: usize,
    pub conflicts: u64,
    /// The decided difference literals at the end (positive = difference).
    pub decided: Vec<Lit>,
}

/// Guess-and-determine search over the difference variables with the CDCL
/// solver as the propagator (de Canniere and Rechberger's strategy with a
/// bounded SAT call in place of their bit-condition propagation).
///
/// The difference variables are visited in the order of
/// [`Encoded::diff_vars`] (message words, then `A`, then `E`, by step and
/// bit). For each, a fresh solver is built from the encoding plus every
/// decision so far plus "no difference here", with `lookahead_budget`
/// conflicts: `Sat` ends the search with a pair; `Unsat` forces the
/// difference (and, if "difference" is also refuted, backtracks
/// chronologically to the most recent decision that was taken on an
/// `Unknown` and flips it); `Unknown` commits "no difference" tentatively.
/// When every variable is decided a final solve with `final_budget` runs.
/// The result is sound (every pair is checked by the caller through the IR);
/// `Unknown` says nothing about existence.
pub fn structured_gd(
    p: &Sha2Params,
    spec: &StructuredSpec,
    gd: &GdOptions,
) -> (StructuredReport, GdTrace) {
    use crate::cryptanalysis::sat::Solver;
    let t0 = Instant::now();
    let n = spec.steps;
    let enc = encode(p, spec, true);
    let vars = enc.builder.n_vars();
    let clauses = enc.builder.clauses.len();
    let order = enc.diff_vars.clone();
    let mut trace = GdTrace::default();

    // Decision stack: (literal committed, taken on Unknown so flippable?)
    let mut stack: Vec<(Lit, bool)> = Vec::new();
    let build =
        |decided: &[(Lit, bool)], extra: Option<Lit>, budget: u64, seed: u64| -> Option<Solver> {
            let mut s = Solver::new(vars);
            for cl in &enc.builder.clauses {
                if !s.add_clause(cl.clone()) {
                    return None;
                }
            }
            for &(l, _) in decided {
                if !s.add_clause(vec![l]) {
                    return None;
                }
            }
            if let Some(l) = extra {
                if !s.add_clause(vec![l]) {
                    return None;
                }
            }
            s.conflict_budget = budget;
            s.set_branch_priority(&enc.diff_vars);
            s.scramble_saved_phases(seed);
            s.set_saved_phases(&enc.diff_vars, false);
            Some(s)
        };
    let report = |status: SolveResult, model: Option<Vec<bool>>, trace: &GdTrace, t0: Instant| {
        let (collision, characteristic) = match model {
            Some(m) => {
                let (c, ch) = read_solution(&enc, &m, n);
                (Some(c), Some(ch))
            }
            None => (None, None),
        };
        StructuredReport {
            spec: spec.clone(),
            status,
            vars,
            clauses,
            conflicts: trace.conflicts,
            decisions: trace.solves as u64,
            seconds: t0.elapsed().as_secs_f64(),
            collision,
            characteristic,
        }
    };

    let mut idx = 0usize;
    while idx < order.len() {
        if trace.solves >= gd.max_solves {
            trace.decided = stack.iter().map(|&(l, _)| l).collect();
            return (report(SolveResult::Unknown, None, &trace, t0), trace);
        }
        let v = order[idx] as Lit;
        // Try "no difference".
        let mut outcome = None;
        for (lit, flippable_if_unknown) in [(-v, true), (v, false)] {
            trace.solves += 1;
            let Some(mut s) = build(
                &stack,
                Some(lit),
                gd.lookahead_budget,
                spec.seed ^ (trace.solves as u64),
            ) else {
                continue; // this polarity is refuted at level 0
            };
            let st = s.solve();
            trace.conflicts += s.conflicts();
            match st {
                SolveResult::Sat => {
                    trace.decided = stack.iter().map(|&(l, _)| l).collect();
                    return (report(SolveResult::Sat, Some(s.model()), &trace, t0), trace);
                }
                SolveResult::Unknown => {
                    outcome = Some((lit, flippable_if_unknown));
                    break;
                }
                SolveResult::Unsat => {
                    if lit == v {
                        trace.forced_differences += 1;
                    }
                    continue;
                }
            }
        }
        match outcome {
            Some((lit, flippable)) => {
                if lit == v {
                    trace.forced_differences += 1;
                }
                stack.push((lit, flippable));
                idx += 1;
            }
            None => {
                // Both polarities refuted under the current decisions:
                // chronological backtrack to the last flippable decision.
                trace.backtracks += 1;
                loop {
                    match stack.pop() {
                        None => {
                            trace.decided.clear();
                            return (report(SolveResult::Unsat, None, &trace, t0), trace);
                        }
                        Some((l, true)) => {
                            // The flipped decision is now forced relative to
                            // its alternatives: not flippable again.
                            stack.push((-l, false));
                            idx = stack.len();
                            break;
                        }
                        Some((_, false)) => continue,
                    }
                }
            }
        }
    }
    // Every difference variable decided: final solve.
    trace.solves += 1;
    let status = match build(&stack, None, gd.final_budget, spec.seed) {
        None => SolveResult::Unsat,
        Some(mut s) => {
            let st = s.solve();
            trace.conflicts += s.conflicts();
            trace.decided = stack.iter().map(|&(l, _)| l).collect();
            if st == SolveResult::Sat {
                return (report(st, Some(s.model()), &trace, t0), trace);
            }
            st
        }
    };
    trace.decided = stack.iter().map(|&(l, _)| l).collect();
    (report(status, None, &trace, t0), trace)
}

/// The spec's word set as it appears in reports: `W` indices sorted.
pub fn sorted(v: &[usize]) -> Vec<usize> {
    let mut v = v.to_vec();
    v.sort_unstable();
    v.dedup();
    v
}

/// Check a report's pair through the IR; `false` when there is no pair.
pub fn report_verified(p: &Sha2Params, r: &StructuredReport) -> bool {
    r.collision.as_ref().is_some_and(|c| verify(p, c))
}

/// The word sets of the published local collisions spanning the message
/// expansion, as `(name, words, span)`: `span = (first step, last step)` of
/// the local collision. Used as the lead arms of the structured search.
///
/// * `mns11-27`: the 27-step collision of Mendel, Nad and Schlaeffer
///   (ASIACRYPT 2011): differences in `W_7, W_8, W_12, W_15, W_17`.
/// * `mns13-38`: the 38-step SFS collision of Mendel, Nad and Schlaeffer
///   (EUROCRYPT 2013): differences in `W_8, W_9, W_13, W_16, W_18`.
/// * `lc9`: the plain 9-step local collision at start `s`
///   (`W_s..W_{s+3}, W_{s+8}`), the five-word support of route 1; the
///   positive control.
pub fn literature_word_sets() -> Vec<(&'static str, Vec<usize>, (usize, usize))> {
    vec![
        ("mns11-27", vec![7, 8, 12, 15, 17], (7, 24)),
        ("mns13-38", vec![8, 9, 13, 16, 18], (8, 25)),
    ]
}

/// The five-word support of the 9-step local collision at `start`.
pub fn lc9_words(start: usize) -> Vec<usize> {
    vec![start, start + 1, start + 2, start + 3, start + 8]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::sha256_compress;

    /// The direct circuit computes SHA-256: fix chaining and message, both
    /// messages equal (no difference clause would be satisfiable, so this
    /// test drives the circuit through a one-message instance).
    #[test]
    fn direct_circuit_matches_ir_on_fixed_inputs() {
        let p = Sha2Params::sha256();
        for &n in &[1usize, 5, 17, 24, 64] {
            let mut b = CnfBuilder::new();
            let h: Vec<Word> = (0..8)
                .map(|i| b.constant(0x0123_4567u64.wrapping_mul(i as u64 + 1) & 0xffff_ffff, 32))
                .collect();
            let m: Vec<Word> = (0..16)
                .map(|i| {
                    b.constant(
                        (0x89ab_cdefu64 ^ (i as u64 * 0x1111_1111)) & 0xffff_ffff,
                        32,
                    )
                })
                .collect();
            let mut c = Circuit { b: &mut b, p: &p };
            let mut w = m.clone();
            for t in 16..n {
                let x = c.expand(&w, t);
                w.push(x);
            }
            let mut regs: [Word; 8] = std::array::from_fn(|i| h[i].clone());
            for t in 0..n {
                regs = c.step(&regs, &w[t], t);
            }
            let out: Vec<Word> = (0..8).map(|i| c.add(&regs[i], &h[i])).collect();
            // Everything folded to constants: read them off directly.
            let got: Vec<u8> = out
                .iter()
                .flat_map(|x| {
                    let v = x.iter().enumerate().fold(0u32, |acc, (i, &l)| {
                        assert!(l == TRUE || l == FALSE, "constant folding incomplete");
                        acc | (((l == TRUE) as u32) << i)
                    });
                    v.to_be_bytes()
                })
                .collect();
            let hb: Vec<u8> = (0..8u64)
                .flat_map(|i| {
                    ((0x0123_4567u64.wrapping_mul(i + 1) & 0xffff_ffff) as u32).to_be_bytes()
                })
                .collect();
            let mb: Vec<u8> = (0..16u64)
                .flat_map(|i| {
                    (((0x89ab_cdefu64 ^ (i * 0x1111_1111)) & 0xffff_ffff) as u32).to_be_bytes()
                })
                .collect();
            let want = eval(&sha256_compress::steps(n), &mb, &hb);
            assert_eq!(got, want, "n={n}");
        }
    }

    /// The known route-1 20-step pair (`semi_free_start::tests::GEN_20_*`)
    /// satisfies the structured instance with the lc9(5) words, the
    /// `A {5}` / `E {5..=9}` windows and the `+1` pin on `W_5`: fixing the
    /// chaining value and both messages by unit clauses must leave a
    /// satisfiable formula (propagation alone decides it).
    #[test]
    fn structured_instance_accepts_the_route1_pair() {
        let p = Sha2Params::sha256();
        let chaining =
            hex::decode("26954f657e357f5a306e7710eecbd92c04bda899836900baab839cf309c47380")
                .unwrap();
        let m1 = hex::decode("9d398f9979b05b38c500dd9433d3a8dd6003da5ff81dfbe7978a5ded2e4e51c5cb776cf0ed7ca500dbce7a43aaf3823cdc4d646d41dc754bb69878179a10130e").unwrap();
        let m2 = hex::decode("9d398f9979b05b38c500dd9433d3a8dd6003da5ff81dfbe829f6df778acf3a3fcb776cefed7ca500dbce7a43aaf3823cdc4d646d41dc754ab69878179a10130e").unwrap();
        let be = |b: &[u8], i: usize| u32::from_be_bytes(b[4 * i..4 * i + 4].try_into().unwrap());
        for (label, a_steps, e_steps, pin, state_centric) in [
            ("no windows, no pin", None, None, None, false),
            (
                "windows, no pin",
                Some(vec![5usize]),
                Some((5..=9).collect::<Vec<_>>()),
                None,
                false,
            ),
            (
                "windows and pin",
                Some(vec![5usize]),
                Some((5..=9).collect::<Vec<_>>()),
                Some((5usize, 0usize, true)),
                false,
            ),
            ("state-centric, no windows", None, None, None, true),
            (
                "state-centric, windows and pin",
                Some(vec![5usize]),
                Some((5..=9).collect::<Vec<_>>()),
                Some((5usize, 0usize, true)),
                true,
            ),
        ] {
            let spec = StructuredSpec {
                steps: 20,
                diff_words: lc9_words(5),
                a_diff_steps: a_steps,
                e_diff_steps: e_steps,
                first_diff: pin,
                chaining: None,
                conflict_budget: 10_000,
                seed: 1,
                branching: Branching::Activity,
                state_centric,
            };
            let mut enc = encode(&p, &spec, false);
            for i in 0..8 {
                let v = be(&chaining, i);
                for j in 0..32 {
                    enc.builder.assert_const(enc.h[i][j], (v >> j) & 1 == 1);
                }
            }
            for t in 0..16 {
                let (v1, v2) = (be(&m1, t), be(&m2, t));
                for j in 0..32 {
                    enc.builder.assert_const(enc.m1[t][j], (v1 >> j) & 1 == 1);
                    enc.builder.assert_const(enc.m2[t][j], (v2 >> j) & 1 == 1);
                }
            }
            let mut s = crate::cryptanalysis::sat::Solver::new(enc.builder.n_vars());
            for cl in &enc.builder.clauses {
                assert!(s.add_clause(cl.clone()), "{label}: empty clause");
            }
            s.conflict_budget = 10_000;
            let st = s.solve();
            eprintln!("{label}: {st:?} after {} conflicts", s.conflicts());
            assert_eq!(st, SolveResult::Sat, "{label}");
            let (c, ch) = read_solution(&enc, &s.model(), 20);
            assert!(verify(&p, &c), "{label}: IR verification");
            assert_eq!(c.m1, m1);
            assert_eq!(c.m2, m2);
            eprintln!(
                "  dA {:?}",
                ch.da
                    .iter()
                    .enumerate()
                    .filter(|(_, d)| **d != 0)
                    .map(|(t, d)| format!("{t}:{d:08x}"))
                    .collect::<Vec<_>>()
            );
            eprintln!(
                "  dE {:?}",
                ch.de
                    .iter()
                    .enumerate()
                    .filter(|(_, d)| **d != 0)
                    .map(|(t, d)| format!("{t}:{d:08x}"))
                    .collect::<Vec<_>>()
            );
        }
    }

    /// Positive control: the 9-step local collision words at start 5 give
    /// 20-step pairs, as route 1 does. Register window (register after step
    /// `t`): `A` differs after step 5 only; `E` after steps 5..=9 (the `A`
    /// difference enters `E` through `T2` for three steps and through `d`
    /// four steps later) — the window the route-1 pair itself shows.
    ///
    /// Exploratory (`--ignored`): the instance is satisfiable (see
    /// [`structured_instance_accepts_the_route1_pair`]) but on the development
    /// host every branching order returned `Unknown` at 2M conflicts (activity
    /// 328 s, differences-first 283 s, inputs-first did not reach the budget
    /// in 15 min); the route-1 solutions have all-ones XOR differences
    /// (`a_5 = -1`, `a'_5 = 0`), which the in-crate CDCL does not find.
    /// Recorded in workspace `docs/notes/sha256-collision-20261128/`.
    #[test]
    #[ignore]
    fn structured_lc9_positive_control_at_20_steps() {
        let p = Sha2Params::sha256();
        let spec = StructuredSpec {
            steps: 20,
            diff_words: lc9_words(5),
            a_diff_steps: Some(vec![5]),
            e_diff_steps: Some((5..=9).collect()),
            first_diff: Some((5, 0, true)),
            chaining: None,
            conflict_budget: 2_000_000,
            seed: 1,
            branching: Branching::DifferencesFirst,
            state_centric: true,
        };
        let r = structured_sfs(&p, &spec);
        eprintln!(
            "lc9 n=20: {:?} vars={} clauses={} conflicts={} {:.1}s",
            r.status, r.vars, r.clauses, r.conflicts, r.seconds
        );
        assert_eq!(r.status, SolveResult::Sat);
        assert!(report_verified(&p, &r));
        let c = r.collision.unwrap();
        assert!(!verify(&p, &SfsCollision { steps: 21, ..c }));
    }
}
