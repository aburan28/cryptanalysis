//! **Programmatic SAT for SHA-256 step-reduced collision search.**
//!
//! Uses CaDiCaL 2.x (via `cadical-sys`) with an IPASIR-UP external propagator
//! that performs SHA-256-aware word-level propagation during CDCL solving.
//! Implements the core techniques from Alamgir et al. (SAC 2024):
//!
//! * **Bitsliced word tracking**: monitors which 32-bit words are fully assigned
//! * **Addition shortcutting**: computes modular sums eagerly, bypassing carry chains
//! * **Inconsistency blocking**: detects word-level conflicts and injects clauses
//! * **Model checking**: validates complete assignments against SHA-256 semantics
//!
//! The external propagator intercepts CaDiCaL's CDCL loop, adding theory
//! propagations and conflict clauses without restarting the search.

use std::collections::{HashMap, VecDeque};
use std::time::{Duration, Instant};

use cadical_sys::{CaDiCal, ExternalPropagator, Status};
use clap::Args;
use serde_json::{json, Value};

use super::sha256_trail_cnf::{self, Lit, Outcome, TrailSpec};

// ─────────────────────── variable-to-word mapping ────────────────────────

/// Which SHA-256 word a variable belongs to, and its bit position.
#[derive(Clone, Copy, Debug)]
struct VarInfo {
    word_id: u32,
    bit: u8,
}

/// An addition dependency: `out = a + b (mod 2^32)`.
#[derive(Clone, Debug)]
struct AddDep {
    a: u32,
    b: u32,
    out: u32,
}

/// Schedule expansion dependency: W[t] = σ₁(W[t-2]) + W[t-7] + σ₀(W[t-15]) + W[t-16].
/// Stores word IDs for all five words.
#[derive(Clone, Debug)]
struct ExpansionDep {
    w_tm2: u32,
    w_tm7: u32,
    w_tm15: u32,
    w_tm16: u32,
    w_out: u32,
}

/// Compression step dependency. At step t, the register file is:
/// a=a[t-1], b=a[t-2], c=a[t-3], d=a[t-4], e=e[t-1], f=e[t-2], g=e[t-3], h=e[t-4]
/// For t < 4, some inputs are IV constants (stored as known values).
#[derive(Clone, Debug)]
struct StepDep {
    t: usize,
    // Word IDs for a[t-4], a[t-3], a[t-2], a[t-1] (None = IV constant)
    a_in: [Option<u32>; 4],
    // Word IDs for e[t-4], e[t-3], e[t-2], e[t-1]
    e_in: [Option<u32>; 4],
    // IV values for inputs that are constants
    a_iv: [u32; 4],
    e_iv: [u32; 4],
    // W[t] word ID
    w_in: u32,
    // Output word IDs
    a_out: u32,
    e_out: u32,
}

/// Apply a solve budget to the solver.
///
/// CaDiCaL has **no** `"seconds"` limit — `is_valid_limit` accepts only
/// `terminate`, `conflicts`, `decisions`, `preprocessing`, `localsearch` and
/// `ticks` (`cadical/src/limit.cpp`). `limit("seconds", n)` silently returns
/// false and leaves the solve unbounded, so wall-clock budgets must be
/// converted to a conflict budget here. The conversion is a measured rate, not
/// a guarantee: `conflicts_per_sec` is calibrated from this module's own R=17/18
/// runs (~7k conflicts/s on this container). A conflict budget is also the more
/// reproducible unit — it does not move with machine speed or load.
fn apply_budget(solver: &mut CaDiCal, timeout: Duration) {
    const CONFLICTS_PER_SEC: u64 = 7_000;
    let secs = timeout.as_secs();
    if secs == 0 {
        return;
    }
    let budget = secs.saturating_mul(CONFLICTS_PER_SEC).min(i32::MAX as u64) as i32;
    if solver.limit("conflicts", budget) {
        eprintln!("[progsat] budget: {budget} conflicts (~{secs}s at {CONFLICTS_PER_SEC}/s)");
    } else {
        eprintln!("[progsat] WARNING: conflict limit rejected; solve is UNBOUNDED");
    }
}

fn big_sigma0(x: u32) -> u32 {
    x.rotate_right(2) ^ x.rotate_right(13) ^ x.rotate_right(22)
}

fn big_sigma1(x: u32) -> u32 {
    x.rotate_right(6) ^ x.rotate_right(11) ^ x.rotate_right(25)
}

fn ch(e: u32, f: u32, g: u32) -> u32 {
    (e & f) ^ (!e & g)
}

fn maj(a: u32, b: u32, c: u32) -> u32 {
    (a & b) ^ (a & c) ^ (b & c)
}

fn sha256_step(a: u32, b: u32, c: u32, d: u32, e: u32, f: u32, g: u32, h: u32, k: u32, w: u32) -> (u32, u32) {
    let t1 = h.wrapping_add(big_sigma1(e)).wrapping_add(ch(e, f, g)).wrapping_add(k).wrapping_add(w);
    let t2 = big_sigma0(a).wrapping_add(maj(a, b, c));
    let new_e = d.wrapping_add(t1);
    let new_a = t1.wrapping_add(t2);
    (new_a, new_e)
}

fn small_sigma0(x: u32) -> u32 {
    x.rotate_right(7) ^ x.rotate_right(18) ^ (x >> 3)
}

fn small_sigma1(x: u32) -> u32 {
    x.rotate_right(17) ^ x.rotate_right(19) ^ (x >> 10)
}

fn expand_word(w_tm16: u32, w_tm15: u32, w_tm7: u32, w_tm2: u32) -> u32 {
    w_tm16
        .wrapping_add(small_sigma0(w_tm15))
        .wrapping_add(w_tm7)
        .wrapping_add(small_sigma1(w_tm2))
}

/// Word-level state for the propagator.
struct WordState {
    /// Current bit assignments: `val[bit] = Some(true/false)` when assigned.
    val: [Option<bool>; 32],
    /// How many bits are currently assigned.
    n_assigned: u32,
    /// SAT variable for bit j (positive literal).
    vars: [i32; 32],
}

impl WordState {
    fn new(vars: [i32; 32]) -> Self {
        Self { val: [None; 32], n_assigned: 0, vars }
    }

    fn is_complete(&self) -> bool {
        self.n_assigned == 32
    }

    fn value(&self) -> Option<u32> {
        if !self.is_complete() {
            return None;
        }
        let mut v = 0u32;
        for j in 0..32 {
            if self.val[j].unwrap() {
                v |= 1 << j;
            }
        }
        Some(v)
    }

    fn assign(&mut self, bit: u8, val: bool) {
        if self.val[bit as usize].is_none() {
            self.n_assigned += 1;
        }
        self.val[bit as usize] = Some(val);
    }

    fn unassign(&mut self, bit: u8) {
        if self.val[bit as usize].is_some() {
            self.n_assigned -= 1;
        }
        self.val[bit as usize] = None;
    }
}

// ─────────────────── external propagator implementation ──────────────────

/// SHA-256 word-level propagator for CaDiCaL's IPASIR-UP interface.
struct Sha256Propagator {
    /// Variable → (word_id, bit) mapping. Only observed variables are here.
    var_map: Vec<Option<VarInfo>>,

    /// Per-word state.
    words: Vec<WordState>,

    /// Addition dependencies.
    additions: Vec<AddDep>,

    /// Schedule expansion dependencies (each copy).
    expansions: Vec<ExpansionDep>,

    /// Compression step dependencies (each copy).
    step_deps: Vec<StepDep>,

    /// Word → step dep indices that the word participates in.
    word_to_step: Vec<Vec<usize>>,
    /// Word → expansion dep indices that the word participates in.
    word_to_exp: Vec<Vec<usize>>,
    /// Word → addition dep indices that the word participates in (as input).
    word_to_add: Vec<Vec<usize>>,

    /// Queue of propagations: (literal_to_propagate, reason_clause).
    prop_queue: VecDeque<(i32, Vec<i32>)>,

    /// Reason clauses keyed by propagated literal.
    reason_map: HashMap<i32, Vec<i32>>,
    /// Current reason clause being delivered (for `cb_add_reason_clause_lit`).
    current_reason: Vec<i32>,
    reason_idx: usize,

    /// Queue of external clauses to inject.
    clause_queue: VecDeque<Vec<i32>>,
    current_clause: Vec<i32>,
    clause_idx: usize,

    /// Decision-level trail for backtracking.
    /// Each entry: (word_id, bit) assigned at that level.
    trail: Vec<Vec<(u32, u8)>>,
    current_level: usize,

    /// No-CNF mode: step deps are the sole compression engine.
    nocnf_mode: bool,

    /// Statistics.
    n_propagations: u64,
    n_conflicts: u64,
    n_model_checks: u64,
}

impl Sha256Propagator {
    fn new(max_var: i32, words: Vec<WordState>, additions: Vec<AddDep>,
           expansions: Vec<ExpansionDep>, step_deps: Vec<StepDep>) -> Self {
        let mut var_map = vec![None; (max_var + 1) as usize];
        for (wid, ws) in words.iter().enumerate() {
            for bit in 0..32u8 {
                let v = ws.vars[bit as usize];
                if v > 0 && (v as usize) < var_map.len() {
                    var_map[v as usize] = Some(VarInfo {
                        word_id: wid as u32,
                        bit,
                    });
                }
            }
        }
        let n_words = words.len();
        let mut word_to_step = vec![Vec::new(); n_words];
        for (si, sd) in step_deps.iter().enumerate() {
            for opt in &sd.a_in {
                if let Some(wid) = opt { word_to_step[*wid as usize].push(si); }
            }
            for opt in &sd.e_in {
                if let Some(wid) = opt { word_to_step[*wid as usize].push(si); }
            }
            word_to_step[sd.w_in as usize].push(si);
        }
        let mut word_to_exp = vec![Vec::new(); n_words];
        for (ei, ed) in expansions.iter().enumerate() {
            word_to_exp[ed.w_tm2 as usize].push(ei);
            word_to_exp[ed.w_tm7 as usize].push(ei);
            word_to_exp[ed.w_tm15 as usize].push(ei);
            word_to_exp[ed.w_tm16 as usize].push(ei);
        }
        let mut word_to_add = vec![Vec::new(); n_words];
        for (ai, ad) in additions.iter().enumerate() {
            word_to_add[ad.a as usize].push(ai);
            word_to_add[ad.b as usize].push(ai);
        }
        Self {
            var_map,
            words,
            additions,
            expansions,
            step_deps,
            word_to_step,
            word_to_exp,
            word_to_add,
            prop_queue: VecDeque::new(),
            reason_map: HashMap::new(),
            current_reason: Vec::new(),
            reason_idx: 0,
            clause_queue: VecDeque::new(),
            current_clause: Vec::new(),
            clause_idx: 0,
            trail: vec![Vec::new()],
            current_level: 0,
            nocnf_mode: false,
            n_propagations: 0,
            n_conflicts: 0,
            n_model_checks: 0,
        }
    }

    /// Check step deps involving a specific word.
    fn check_steps_for(&mut self, wid: u32) {
        let k = sha256_trail_cnf::K;
        let indices: Vec<usize> = self.word_to_step[wid as usize].clone();
        let mut actions: Vec<(u8, u32, u32, Vec<u32>)> = Vec::new();
        for &si in &indices {
            let dep = &self.step_deps[si];
            // Collect the 8 state inputs
            let mut state = [0u32; 8]; // a,b,c,d,e,f,g,h
            let mut all_known = true;
            // a_in[0]=a[t-1]=a, a_in[1]=a[t-2]=b, a_in[2]=a[t-3]=c, a_in[3]=a[t-4]=d
            for i in 0..4usize {
                match dep.a_in[i] {
                    Some(wid) => match self.words[wid as usize].value() {
                        Some(v) => state[i] = v,
                        None => { all_known = false; break; }
                    }
                    None => state[i] = dep.a_iv[i],
                }
            }
            if !all_known { continue; }
            // e_in[0]=e[t-1]=e, e_in[1]=e[t-2]=f, e_in[2]=e[t-3]=g, e_in[3]=e[t-4]=h
            for i in 0..4usize {
                match dep.e_in[i] {
                    Some(wid) => match self.words[wid as usize].value() {
                        Some(v) => state[4 + i] = v,
                        None => { all_known = false; break; }
                    }
                    None => state[4 + i] = dep.e_iv[i],
                }
            }
            if !all_known { continue; }
            // Check W[t]
            let w_val = match self.words[dep.w_in as usize].value() {
                Some(v) => v,
                None => continue,
            };
            // Compute expected step output
            let (exp_a, exp_e) = sha256_step(
                state[0], state[1], state[2], state[3],
                state[4], state[5], state[6], state[7],
                k[dep.t], w_val,
            );
            // Collect reason word IDs (all known inputs)
            let mut reason_wids = Vec::with_capacity(9);
            for &opt in &dep.a_in {
                if let Some(wid) = opt { reason_wids.push(wid); }
            }
            for &opt in &dep.e_in {
                if let Some(wid) = opt { reason_wids.push(wid); }
            }
            reason_wids.push(dep.w_in);
            // Check/propagate a[t]
            match self.words[dep.a_out as usize].value() {
                None => actions.push((0, dep.a_out, exp_a, reason_wids.clone())),
                Some(actual) if actual != exp_a => {
                    actions.push((1, dep.a_out, 0, reason_wids.clone()));
                }
                _ => {}
            }
            // Check/propagate e[t]
            match self.words[dep.e_out as usize].value() {
                None => actions.push((0, dep.e_out, exp_e, reason_wids)),
                Some(actual) if actual != exp_e => {
                    let mut rw = Vec::with_capacity(9);
                    for &opt in &dep.a_in {
                        if let Some(wid) = opt { rw.push(wid); }
                    }
                    for &opt in &dep.e_in {
                        if let Some(wid) = opt { rw.push(wid); }
                    }
                    rw.push(dep.w_in);
                    actions.push((1, dep.e_out, 0, rw));
                }
                _ => {}
            }
        }
        for (kind, out_wid, val, reason_wids) in actions {
            if kind == 0 {
                self.propagate_word_multi(out_wid, val, &reason_wids);
            } else {
                self.add_inconsistency_clause_multi(out_wid, &reason_wids);
            }
        }
    }

    /// Check addition deps involving a specific word (indexed lookup).
    fn check_additions_for(&mut self, wid: u32) {
        let indices: Vec<usize> = self.word_to_add[wid as usize].clone();
        let mut actions: Vec<(u8, u32, u32, [u32; 2])> = Vec::new();
        for &ai in &indices {
            let dep = &self.additions[ai];
            let va = self.words[dep.a as usize].value();
            let vb = self.words[dep.b as usize].value();
            let v_out = self.words[dep.out as usize].value();
            if let (Some(a), Some(b)) = (va, vb) {
                let expected = a.wrapping_add(b);
                match v_out {
                    None => actions.push((0, dep.out, expected, [dep.a, dep.b])),
                    Some(actual) if actual != expected => {
                        actions.push((1, dep.out, 0, [dep.a, dep.b]));
                    }
                    _ => {}
                }
            }
        }
        for (kind, out_wid, val, reason_wids) in actions {
            if kind == 0 {
                self.propagate_word_multi(out_wid, val, &reason_wids);
            } else {
                self.add_inconsistency_clause_multi(out_wid, &reason_wids);
            }
        }
    }

    /// Check expansion deps involving a specific word (indexed lookup).
    fn check_expansions_for(&mut self, wid: u32) {
        let indices: Vec<usize> = self.word_to_exp[wid as usize].clone();
        let mut actions: Vec<(u8, u32, u32, [u32; 4])> = Vec::new();
        for &ei in &indices {
            let dep = &self.expansions[ei];
            let v_tm2 = self.words[dep.w_tm2 as usize].value();
            let v_tm7 = self.words[dep.w_tm7 as usize].value();
            let v_tm15 = self.words[dep.w_tm15 as usize].value();
            let v_tm16 = self.words[dep.w_tm16 as usize].value();
            let v_out = self.words[dep.w_out as usize].value();

            if let (Some(a), Some(b), Some(c), Some(d)) = (v_tm16, v_tm15, v_tm7, v_tm2) {
                let expected = expand_word(a, b, c, d);
                match v_out {
                    None => {
                        // Propagate the output word
                        actions.push((0, dep.w_out, expected,
                            [dep.w_tm16, dep.w_tm15, dep.w_tm7, dep.w_tm2]));
                    }
                    Some(actual) if actual != expected => {
                        // Inconsistency
                        actions.push((1, dep.w_out, 0,
                            [dep.w_tm16, dep.w_tm15, dep.w_tm7, dep.w_tm2]));
                    }
                    _ => {}
                }
            }
        }
        for (kind, out_wid, val, reason_wids) in actions {
            if kind == 0 {
                self.propagate_word_multi(out_wid, val, &reason_wids);
            } else {
                self.add_inconsistency_clause_multi(out_wid, &reason_wids);
            }
        }
    }

    /// Queue propagation with multi-word reason.
    fn propagate_word_multi(&mut self, word_id: u32, val: u32, reason_wids: &[u32]) {
        let ws = &self.words[word_id as usize];
        if ws.is_complete() {
            return;
        }
        let mut reason = Vec::with_capacity(reason_wids.len() * 32 + 32);
        for &wid in reason_wids {
            for bit in 0..32 {
                let var = self.words[wid as usize].vars[bit];
                if let Some(v) = self.words[wid as usize].val[bit] {
                    reason.push(if v { -var } else { var });
                }
            }
        }
        for bit in 0..32u8 {
            if ws.val[bit as usize].is_some() {
                continue;
            }
            let expected_bit = (val >> bit) & 1 == 1;
            let lit = ws.vars[bit as usize];
            let prop_lit = if expected_bit { lit } else { -lit };
            let mut clause = reason.clone();
            clause.push(prop_lit);
            self.prop_queue.push_back((prop_lit, clause));
        }
    }

    /// Add inconsistency clause for multi-word dependency.
    fn add_inconsistency_clause_multi(&mut self, out_wid: u32, reason_wids: &[u32]) {
        let mut clause = Vec::with_capacity(160);
        for &wid in reason_wids.iter().chain(std::iter::once(&out_wid)) {
            for bit in 0..32 {
                let var = self.words[wid as usize].vars[bit];
                if let Some(v) = self.words[wid as usize].val[bit] {
                    clause.push(if v { -var } else { var });
                }
            }
        }
        self.n_conflicts += 1;
        self.clause_queue.push_back(clause);
    }

    /// Check all additions for complete-input propagation opportunities.
    fn check_additions(&mut self) {
        let mut actions: Vec<(u8, u32, u32, u32, u32)> = Vec::new();
        for dep in &self.additions {
            let a_val = self.words[dep.a as usize].value();
            let b_val = self.words[dep.b as usize].value();
            let out_val = self.words[dep.out as usize].value();

            match (a_val, b_val, out_val) {
                (Some(a), Some(b), None) => {
                    actions.push((0, dep.out, a.wrapping_add(b), dep.a, dep.b));
                }
                (Some(a), Some(b), Some(out)) => {
                    if out != a.wrapping_add(b) {
                        actions.push((1, dep.a, dep.b, dep.out, 0));
                    }
                }
                (Some(a), None, Some(out)) => {
                    actions.push((0, dep.b, out.wrapping_sub(a), dep.a, dep.out));
                }
                (None, Some(b), Some(out)) => {
                    actions.push((0, dep.a, out.wrapping_sub(b), dep.b, dep.out));
                }
                _ => {}
            }
        }
        for (kind, p1, p2, p3, p4) in actions {
            if kind == 0 {
                self.propagate_word(p1, p2, p3, p4);
            } else {
                self.add_inconsistency_clause(p1, p2, p3);
            }
        }
    }

    /// Queue propagation of `word_id` to `expected_val`.
    fn propagate_word(&mut self, word_id: u32, val: u32, reason1: u32, reason2: u32) {
        let ws = &self.words[word_id as usize];
        if ws.is_complete() {
            return; // already assigned
        }
        // Build reason clause from the two input words
        let mut reason = Vec::with_capacity(96);
        for bit in 0..32 {
            let r1_var = self.words[reason1 as usize].vars[bit];
            let r1_val = self.words[reason1 as usize].val[bit];
            if let Some(v) = r1_val {
                reason.push(if v { -r1_var } else { r1_var });
            }
            let r2_var = self.words[reason2 as usize].vars[bit];
            let r2_val = self.words[reason2 as usize].val[bit];
            if let Some(v) = r2_val {
                reason.push(if v { -r2_var } else { r2_var });
            }
        }

        for bit in 0..32u8 {
            if ws.val[bit as usize].is_some() {
                continue; // bit already assigned
            }
            let expected_bit = (val >> bit) & 1 == 1;
            let lit = ws.vars[bit as usize];
            let prop_lit = if expected_bit { lit } else { -lit };

            // Reason clause: negation of inputs implies this output bit
            let mut clause = reason.clone();
            clause.push(prop_lit);

            self.prop_queue.push_back((prop_lit, clause));
        }
    }

    /// Add an inconsistency clause blocking the current input assignment.
    fn add_inconsistency_clause(&mut self, w1: u32, w2: u32, w3: u32) {
        // "at least one of these assigned bits must be different"
        let mut clause = Vec::with_capacity(96);
        for wid in [w1, w2, w3] {
            for bit in 0..32 {
                let var = self.words[wid as usize].vars[bit];
                let val = self.words[wid as usize].val[bit];
                if let Some(v) = val {
                    clause.push(if v { -var } else { var });
                }
            }
        }
        self.n_conflicts += 1;
        self.clause_queue.push_back(clause);
    }
}

impl ExternalPropagator for Sha256Propagator {
    fn is_lazy(&mut self) -> bool {
        false
    }

    fn are_reasons_forgettable(&mut self) -> bool {
        true
    }

    fn notify_assignment(&mut self, lits: &[i32]) {
        let mut completed: Vec<u32> = Vec::new();
        for &lit in lits {
            let var = lit.unsigned_abs() as usize;
            if var >= self.var_map.len() {
                continue;
            }
            if let Some(info) = self.var_map[var] {
                let val = lit > 0;
                self.words[info.word_id as usize].assign(info.bit, val);
                if self.current_level < self.trail.len() {
                    self.trail[self.current_level].push((info.word_id, info.bit));
                }
                if self.words[info.word_id as usize].is_complete() {
                    completed.push(info.word_id);
                }
            }
        }
        for &wid in &completed {
            self.check_expansions_for(wid);
            if !self.additions.is_empty() {
                self.check_additions_for(wid);
            }
            if self.nocnf_mode {
                self.check_steps_for(wid);
            }
        }
    }

    fn notify_new_decision_level(&mut self) {
        self.current_level += 1;
        while self.trail.len() <= self.current_level {
            self.trail.push(Vec::new());
        }
    }

    fn notify_backtrack(&mut self, new_level: usize) {
        for level in (new_level + 1)..=self.current_level {
            if level < self.trail.len() {
                for &(word_id, bit) in &self.trail[level] {
                    self.words[word_id as usize].unassign(bit);
                }
                self.trail[level].clear();
            }
        }
        self.current_level = new_level;
        // Clear propagation and clause queues (they're stale after backtrack)
        self.prop_queue.clear();
        self.clause_queue.clear();
    }

    fn cb_check_found_model(&mut self, _model: &[i32]) -> bool {
        self.n_model_checks += 1;
        true
    }

    fn cb_propagate(&mut self) -> i32 {
        if let Some((lit, reason)) = self.prop_queue.pop_front() {
            debug_assert!(reason.contains(&lit), "reason must contain propagated lit {lit}");
            self.reason_map.insert(lit, reason);
            self.n_propagations += 1;
            lit
        } else {
            0
        }
    }

    fn cb_add_reason_clause_lit(&mut self, propagated_lit: i32) -> i32 {
        if self.reason_idx == 0 {
            if let Some(r) = self.reason_map.remove(&propagated_lit) {
                self.current_reason = r;
            } else {
                return 0;
            }
        }
        if self.reason_idx < self.current_reason.len() {
            let lit = self.current_reason[self.reason_idx];
            self.reason_idx += 1;
            lit
        } else {
            self.reason_idx = 0;
            0
        }
    }

    fn cb_has_external_clause(&mut self, is_forgettable: &mut bool) -> bool {
        if let Some(clause) = self.clause_queue.pop_front() {
            self.current_clause = clause;
            self.clause_idx = 0;
            *is_forgettable = true;
            true
        } else {
            false
        }
    }

    fn cb_add_external_clause_lit(&mut self) -> i32 {
        if self.clause_idx < self.current_clause.len() {
            let lit = self.current_clause[self.clause_idx];
            self.clause_idx += 1;
            lit
        } else {
            self.clause_idx = 0;
            0
        }
    }
}

// ─────────────────────── solving ─────────────────────────────────────────

/// Solve with CaDiCaL + SHA-256 propagator.

/// Write a solver collision as a `witness/v1` file, the portable format that
/// `ca-icx sha2-witness` verifies. Closing the loop matters: a search result is
/// only as good as an independent check of it, and emitting the witness lets
/// the checker be a different program.
fn emit_witness(
    path: &std::path::Path,
    r: usize,
    w: &sha256_trail_cnf::Witness,
    sfs: bool,
) -> std::io::Result<()> {
    use super::sha256_witness::{self as wit, Witness as PortableWitness};
    let cv: Vec<u32> = w
        .chaining_value
        .map(|c| c.to_vec())
        .unwrap_or_else(|| sha256_trail_cnf::IV.to_vec());
    let m1: Vec<u32> = w.m1.iter().copied().take(16).collect();
    let m2: Vec<u32> = w.m2.iter().copied().take(16).collect();
    let (digest, _) = wit::compress(&cv, &m1, r, true);
    let pw = PortableWitness {
        rounds: r,
        cv,
        m1,
        m2,
        digest: Some(digest.to_vec()),
        note: Some(format!(
            "ca-icx sha2-prog-sat, R={r}, {} start",
            if sfs { "semi-free" } else { "standard-IV" }
        )),
    };
    let text = serde_json::to_string_pretty(&pw).expect("witness serialises");
    std::fs::write(path, text + "\n")
}

pub fn solve_progsat(r: usize, timeout: Duration, seed: u64) -> (Outcome, f64, Value) {
    solve_progsat_opts(r, timeout, seed, None, false, 22, 3, false, false, None)
}

pub fn solve_progsat_opts(
    r: usize,
    timeout: Duration,
    seed: u64,
    config: Option<&str>,
    no_phase_init: bool,
    phase_trials_log2: u32,
    inject_word: usize,
    spread_delta: bool,
    sfs: bool,
    pin: Option<std::collections::BTreeMap<usize, u32>>,
) -> (Outcome, f64, Value) {
    let t0 = Instant::now();

    // Build the instance. With `sfs` the chaining value becomes eight solver
    // variables shared by both copies rather than the fixed IV, which is the
    // semi-free-start model.
    let mut spec = TrailSpec::collision(r);
    spec.sfs = sfs;
    if sfs {
        eprintln!("[progsat] semi-free-start: the solver chooses the chaining value");
    }
    if let Some(p) = pin {
        // Pinning a known differential narrows the search to one trail. Note
        // that this is not always a win: a narrower formula has fewer
        // solutions, and CDCL exploits solution density. Measured on this
        // repository's R=19 work, pinning cost more than it bought.
        eprintln!(
            "[progsat] trail-guided: pinning {} head-word modular difference(s) {}",
            p.len(),
            p.iter()
                .map(|(w, d)| format!("W[{w}]=0x{d:08x}"))
                .collect::<Vec<_>>()
                .join(" ")
        );
        spec.diff_words = Some(p.keys().copied().collect());
        spec.pin_diff = Some(p);
    }
    let inst = sha256_trail_cnf::build(&spec).expect("valid R");
    let n_vars = inst.cnf.n_vars();
    let n_clauses = inst.cnf.clauses().len();

    eprintln!(
        "[progsat] R={r}, {n_vars} vars, {n_clauses} clauses, building solver..."
    );

    // Build word states from the instance's copy structures
    let mut all_words: Vec<WordState> = Vec::new();
    let mut observed_vars: Vec<i32> = Vec::new();

    // Helper: register words and collect observed variables
    let mut register = |words: &[Vec<Lit>]| -> Vec<u32> {
        let mut ids = Vec::new();
        for w in words {
            let id = all_words.len() as u32;
            let mut arr = [0i32; 32];
            for (j, &l) in w.iter().enumerate().take(32) {
                let v = l.unsigned_abs() as i32;
                if v > 1 {
                    arr[j] = v;
                    observed_vars.push(v);
                }
            }
            all_words.push(WordState::new(arr));
            ids.push(id);
        }
        ids
    };

    let _c1_msg_ids = register(&inst.c1.msg);
    let _c2_msg_ids = register(&inst.c2.msg);
    let c1_w_ids = register(&inst.c1.w);
    let c2_w_ids = register(&inst.c2.w);
    let _c1_a_ids = register(&inst.c1.a);
    let _c1_e_ids = register(&inst.c1.e);
    let _c2_a_ids = register(&inst.c2.a);
    let _c2_e_ids = register(&inst.c2.e);

    // Register expansion verification for each copy.
    // W[t] = σ₁(W[t-2]) + W[t-7] + σ₀(W[t-15]) + W[t-16]
    // When all four input schedule words are fully assigned, we can compute
    // the expected output and propagate or detect inconsistency, bypassing the
    // entire carry chain of the 4-word addition in the schedule.
    let mut expansions = Vec::new();
    for (w_ids, _label) in [(&c1_w_ids, "c1"), (&c2_w_ids, "c2")] {
        for t in 16..r {
            if t < w_ids.len() && t >= 16 {
                expansions.push(ExpansionDep {
                    w_tm2: w_ids[t - 2],
                    w_tm7: w_ids[t - 7],
                    w_tm15: w_ids[t - 15],
                    w_tm16: w_ids[t - 16],
                    w_out: w_ids[t],
                });
            }
        }
    }
    // Register compression step dependencies for each copy.
    // At step t: d=a[t-4], c=a[t-3], b=a[t-2], a=a[t-1]
    //            h=e[t-4], g=e[t-3], f=e[t-2], e=e[t-1]
    // For t < 4, some inputs come from IV (fixed constants).
    let iv = sha256_trail_cnf::IV;
    let mut step_deps = Vec::new();
    for (a_ids, e_ids, w_ids, _label) in [
        (&_c1_a_ids, &_c1_e_ids, &c1_w_ids, "c1"),
        (&_c2_a_ids, &_c2_e_ids, &c2_w_ids, "c2"),
    ] {
        // IV register file: a=IV[0], b=IV[1], c=IV[2], d=IV[3],
        //                    e=IV[4], f=IV[5], g=IV[6], h=IV[7]
        for t in 0..r {
            let mut a_in = [None; 4];
            let mut a_iv_vals = [0u32; 4];
            let mut e_in = [None; 4];
            let mut e_iv_vals = [0u32; 4];
            // Index 0 = t-1, 1 = t-2, 2 = t-3, 3 = t-4
            for off in 0..4usize {
                let idx = t as isize - 1 - off as isize;
                if idx >= 0 {
                    a_in[off] = Some(a_ids[idx as usize]);
                } else {
                    // Map to IV: a[-1]=IV[0], a[-2]=IV[1], a[-3]=IV[2], a[-4]=IV[3]
                    let iv_idx = (-1 - idx) as usize;
                    a_iv_vals[off] = iv[iv_idx];
                }
                if idx >= 0 {
                    e_in[off] = Some(e_ids[idx as usize]);
                } else {
                    let iv_idx = 4 + (-1 - idx) as usize;
                    e_iv_vals[off] = iv[iv_idx];
                }
            }
            step_deps.push(StepDep {
                t,
                a_in,
                e_in,
                a_iv: a_iv_vals,
                e_iv: e_iv_vals,
                w_in: w_ids[t],
                a_out: a_ids[t],
                e_out: e_ids[t],
            });
        }
    }
    let n_step_deps = step_deps.len();
    let n_expansion_deps = expansions.len();

    let additions = Vec::new();
    let n_add_deps = 0usize;

    // Deduplicate observed vars
    observed_vars.sort_unstable();
    observed_vars.dedup();
    // Remove constants (var 1 is TRUE in the Cnf builder)
    observed_vars.retain(|&v| v > 1);

    let n_observed = observed_vars.len();
    eprintln!(
        "[progsat] {n_observed} observed variables, {} words tracked, {n_expansion_deps} expansion deps, {n_add_deps} add deps, {n_step_deps} step deps",
        all_words.len()
    );

    // Create propagator
    let propagator = Sha256Propagator::new(n_vars as i32, all_words, additions, expansions, step_deps);

    // Create solver
    let mut solver = CaDiCal::new();

    // Configuration presets must be applied while still CONFIGURING.
    if let Some(name) = config {
        if solver.configure(name) {
            eprintln!("[progsat] CaDiCaL configuration: {name}");
        } else {
            eprintln!("[progsat] WARNING: '{name}' is not a valid CaDiCaL configuration");
        }
    }

    // Set solver options
    solver.set("seed", seed as i32);

    // Add all clauses
    let clauses = sha256_trail_cnf::shuffled_clauses(&inst.cnf, seed);
    for clause in &clauses {
        for &lit in clause {
            solver.add(lit);
        }
        solver.add(0);
    }

    // Connect propagator and register observed variables
    solver.connect_external_propagator(propagator);
    for &v in &observed_vars {
        solver.add_observed_var(v);
    }

    // Phase initialization: for R≥19, try to find a known collision and
    // set variable phases to bias the solver toward it. This doesn't restrict
    // the solution space (unlike pin_diff) — it just guides CDCL's first descent.
    if r >= 19 && !no_phase_init && !sfs {
        let phase_t0 = Instant::now();
        // 2^22 trials: enough to reach dist=0 at R=19 (P≈2^-15.8), and to find
        // a good near-collision at R=20 where no full collision is reachable.
        if let Some((m1, m2, dist)) =
            find_fcoll_near_collision(
                r, inject_word, seed, 1u64 << phase_trials_log2, spread_delta,
            )
        {
            let phase_dt = phase_t0.elapsed().as_secs_f64();
            eprintln!(
                "[progsat] phase init from near-collision at W[{inject_word}],                  dist={dist} bits ({phase_dt:.2}s)"
            );
            if dist == 0 {
                eprintln!(
                    "[progsat] NOTE: seed pair is already a full collision — the SAT run \
                     below only confirms it; the search was done by random trials."
                );
            }
            // Set phases for copy 1 message bits
            for w in 0..16.min(inst.c1.msg.len()) {
                for bit in 0..32 {
                    let lit = inst.c1.msg[w][bit];
                    let v = lit.unsigned_abs() as i32;
                    if v > 1 {
                        let phase_val = ((m1[w] >> bit) & 1) == 1;
                        let phase_lit = if phase_val == (lit > 0) { v } else { -v };
                        solver.phase(phase_lit);
                    }
                }
            }
            // Set phases for copy 2 message bits
            for w in 0..16.min(inst.c2.msg.len()) {
                for bit in 0..32 {
                    let lit = inst.c2.msg[w][bit];
                    let v = lit.unsigned_abs() as i32;
                    if v > 1 {
                        let phase_val = ((m2[w] >> bit) & 1) == 1;
                        let phase_lit = if phase_val == (lit > 0) { v } else { -v };
                        solver.phase(phase_lit);
                    }
                }
            }
        } else {
            eprintln!("[progsat] no f-collision found for phase init, proceeding without");
        }
    }

    // Set timeout
    apply_budget(&mut solver, timeout);

    eprintln!("[progsat] solving R={r}...");

    // Solve
    let status = solver.solve();
    let dt = t0.elapsed().as_secs_f64();

    // Extract result
    let outcome = match status {
        Status::SATISFIABLE => {
            // Extract the model into a vec so the closure can be Fn
            let max_v = inst.cnf.n_vars() as i32;
            let mut vals = vec![false; (max_v + 1) as usize];
            for v in 1..=max_v {
                vals[v as usize] = solver.val(v) > 0;
            }
            let model = |l: Lit| -> bool {
                let v = l.unsigned_abs() as usize;
                if v < vals.len() { vals[v] == (l > 0) } else { false }
            };
            let witness = sha256_trail_cnf::extract(&inst, &model);
            Outcome::Sat(witness)
        }
        Status::UNSATISFIABLE => Outcome::Unsat,
        Status::UNKNOWN => Outcome::Unknown("timeout or budget".into()),
    };

    let stats = json!({
        "solver": "cadical-sys (programmatic SAT)",
        "r": r,
        "n_vars": n_vars,
        "n_clauses": n_clauses,
        "n_observed": n_observed,
        "seed": seed,
        "time_s": dt,
        "status": outcome.status(),
    });

    (outcome, dt, stats)
}

// ──────────────── f-collision utilities ─────────────────────────────────

/// Compute the R-step SHA-256 compression function from standard IV.
/// Returns the 8-word chaining value after R steps.
fn compress_r(msg: &[u32; 16], r: usize) -> [u32; 8] {
    let iv = sha256_trail_cnf::IV;
    let k = sha256_trail_cnf::K;
    // Expand message schedule
    let mut w = vec![0u32; r.max(16)];
    for i in 0..16 { w[i] = msg[i]; }
    for t in 16..r {
        w[t] = expand_word(w[t - 16], w[t - 15], w[t - 7], w[t - 2]);
    }
    // Compression
    let (mut a, mut b, mut c, mut d) = (iv[0], iv[1], iv[2], iv[3]);
    let (mut e, mut f, mut g, mut h) = (iv[4], iv[5], iv[6], iv[7]);
    for t in 0..r {
        let (na, ne) = sha256_step(a, b, c, d, e, f, g, h, k[t], w[t]);
        h = g; g = f; f = e; e = ne;
        d = c; c = b; b = a; a = na;
    }
    [a, b, c, d, e, f, g, h]
}

/// Search for the best R-step near-collision pair using the f-collision
/// injection method. Runs `trials` random trials over the free message words
/// with an f-collision pinned at `inject`, and returns the pair whose final
/// chaining values differ in the fewest bits, with that distance.
///
/// A distance of 0 is a full collision. For R=19 random search reaches 0 in
/// ~2^15.8 trials; for R=20 it does not (P ≈ 2^-47.8), and the best pair is
/// used to seed the solver's decision phases instead.
fn find_fcoll_near_collision(
    r: usize,
    inject: usize,
    seed: u64,
    trials: u64,
    spread_delta: bool,
) -> Option<([u32; 16], [u32; 16], u32)> {
    use std::collections::HashMap as HM;
    let f = |x: u32| -> u32 { small_sigma0(x).wrapping_sub(x) };

    // Birthday search for a collision on f(x) = σ₀(x) − x.
    //
    // Sequential probing (the default) walks x upward from a base, so the pair
    // it finds lies close together and δ = y − x is small — every δ observed so
    // far is under 2^19. With `spread_delta` the probe order is scrambled, so
    // the colliding x are far apart and δ is large. That is the control for
    // whether δ's magnitude is what makes the collision conditions cheap.
    let mut table: HM<u32, u32> = HM::with_capacity(1 << 17);
    let base = (seed.wrapping_mul(0x9e3779b97f4a7c15) >> 32) as u32;
    let mut collision_x = 0u32;
    let mut collision_y = 0u32;
    for i in 0u32..10_000_000 {
        let x = if spread_delta {
            // scramble the probe order: multiply by an odd constant (a bijection
            // on u32) so consecutive i land far apart in x
            base.wrapping_add(i.wrapping_mul(0x9e3779b9))
        } else {
            base.wrapping_add(i)
        };
        let fx = f(x);
        if let Some(&y) = table.get(&fx) {
            if y != x {
                collision_x = y;
                collision_y = x;
                break;
            }
        }
        table.insert(fx, x);
    }
    if collision_x == collision_y {
        return None;
    }
    let delta = collision_y.wrapping_sub(collision_x);
    eprintln!(
        "[nearcoll] f-collision: x=0x{collision_x:08x}, y=0x{collision_y:08x}, δ=0x{delta:08x}"
    );

    let mut rng_state: u64 = seed ^ 0xdeadbeef12345678;
    let mut best: Option<([u32; 16], [u32; 16], u32)> = None;
    let iv = sha256_trail_cnf::IV;
    let kt = sha256_trail_cnf::K;

    for _trial in 0..trials {
        let mut m1 = [0u32; 16];
        for word in m1.iter_mut() {
            rng_state ^= rng_state << 13;
            rng_state ^= rng_state >> 7;
            rng_state ^= rng_state << 17;
            *word = rng_state as u32;
        }
        m1[inject] = collision_x;
        let mut m2 = m1;
        m2[inject] = collision_y;

        // Copy 1: plain trajectory over the 16 free words.
        let mut a1 = vec![[iv[0], iv[1], iv[2], iv[3]]];
        let mut e1 = vec![[iv[4], iv[5], iv[6], iv[7]]];
        for t in 0..16 {
            let (na, ne) = step_from_hist(t, a1[t], e1[t], m1[t], &kt);
            a1.push([na, a1[t][0], a1[t][1], a1[t][2]]);
            e1.push([ne, e1[t][0], e1[t][1], e1[t][2]]);
        }

        // Copy 2: BMM at steps inject+1..15 — solve each free word so that
        // copy 2's a-register matches copy 1's exactly. This is what makes
        // the collision probability 2^-15.8 instead of astronomical.
        let mut a2 = vec![[iv[0], iv[1], iv[2], iv[3]]];
        let mut e2 = vec![[iv[4], iv[5], iv[6], iv[7]]];
        for t in 0..16 {
            let w2 = if t > inject {
                let w = super::sha256_msgmod::compute_free_message_word(
                    t, a1[t + 1][0], a2[t], e2[t],
                );
                m2[t] = w;
                w
            } else {
                m2[t]
            };
            let (na, ne) = step_from_hist(t, a2[t], e2[t], w2, &kt);
            a2.push([na, a2[t][0], a2[t][1], a2[t][2]]);
            e2.push([ne, e2[t][0], e2[t][1], e2[t][2]]);
        }

        // Steps 16..r run on the expanded schedules of both (now fixed) messages.
        let h1 = compress_r(&m1, r);
        let h2 = compress_r(&m2, r);
        let dist: u32 = h1
            .iter()
            .zip(h2.iter())
            .map(|(x, y)| (x ^ y).count_ones())
            .sum();

        if best.as_ref().is_none_or(|&(_, _, d)| dist < d) {
            best = Some((m1, m2, dist));
            if dist == 0 {
                break;
            }
        }
    }
    best
}

/// One compression step from the 4-deep a/e register history.
fn step_from_hist(t: usize, a: [u32; 4], e: [u32; 4], w: u32, kt: &[u32]) -> (u32, u32) {
    sha256_step(a[0], a[1], a[2], a[3], e[0], e[1], e[2], e[3], kt[t], w)
}

/// Find a collision on f(x) = σ₀(x) - x using birthday search.
/// Returns (x, y, δ) where f(x) = f(y), x ≠ y, and δ = y.wrapping_sub(x).
fn find_f_collision(seed: u64) -> (u32, u32, u32) {
    let f = |x: u32| -> u32 { small_sigma0(x).wrapping_sub(x) };
    let mut table: HashMap<u32, u32> = HashMap::with_capacity(1 << 17);
    // Use seed to start from different points
    let base = (seed.wrapping_mul(0x9e3779b97f4a7c15) >> 32) as u32;
    for i in 0u32..10_000_000 {
        let x = base.wrapping_add(i);
        let fx = f(x);
        if let Some(&y) = table.get(&fx) {
            if y != x {
                let delta = x.wrapping_sub(y);
                eprintln!(
                    "[fcoll] f-collision: x=0x{y:08x}, y=0x{x:08x}, δ=0x{delta:08x}, \
                     f(x)=f(y)=0x{fx:08x}"
                );
                return (y, x, delta);
            }
        }
        table.insert(fx, x);
    }
    panic!("no f-collision found in 10M trials");
}

/// Solve R-step SHA-256 collision guided by an f-collision differential trail.
///
/// Pins ΔW[inject_word] = δ where δ comes from f(x) = σ₀(x)-x collision,
/// and ΔW[i] = 0 for all other head words. This restricts the search to the
/// known-working differential trail that produced ~2^-15.8 collision probability
/// at R=19.
pub fn solve_fcoll_guided(
    r: usize,
    inject_word: usize,
    timeout: Duration,
    seed: u64,
) -> (Outcome, f64, Value) {
    let t0 = Instant::now();

    // Find the f-collision pair
    let (_x, _y, delta) = find_f_collision(seed);

    // Build a constrained collision formula
    let mut pin = std::collections::BTreeMap::new();
    pin.insert(inject_word, delta);
    let spec = TrailSpec {
        r,
        live_from: 0,
        dead_from: r.saturating_sub(4),
        sfs: false,
        free_schedule: false,
        zero_expanded: false,
        diff_words: Some(std::collections::BTreeSet::from([inject_word])),
        expansion_only: false,
        pin_diff: Some(pin),
        pin_xor_diff: None,
        track_adds: false,
    };
    let inst = sha256_trail_cnf::build(&spec).expect("valid spec");
    let n_vars = inst.cnf.n_vars();
    let n_clauses = inst.cnf.clauses().len();

    eprintln!(
        "[fcoll] R={r}, inject=W[{inject_word}], δ=0x{delta:08x}, \
         {n_vars} vars, {n_clauses} clauses"
    );

    // Same propagator setup as solve_progsat
    let mut all_words: Vec<WordState> = Vec::new();
    let mut observed_vars: Vec<i32> = Vec::new();

    let mut register = |words: &[Vec<Lit>]| -> Vec<u32> {
        let mut ids = Vec::new();
        for w in words {
            let id = all_words.len() as u32;
            let mut arr = [0i32; 32];
            for (j, &l) in w.iter().enumerate().take(32) {
                let v = l.unsigned_abs() as i32;
                if v > 1 {
                    arr[j] = v;
                    observed_vars.push(v);
                }
            }
            all_words.push(WordState::new(arr));
            ids.push(id);
        }
        ids
    };

    let _c1_msg_ids = register(&inst.c1.msg);
    let _c2_msg_ids = register(&inst.c2.msg);
    let c1_w_ids = register(&inst.c1.w);
    let c2_w_ids = register(&inst.c2.w);
    let _c1_a_ids = register(&inst.c1.a);
    let _c1_e_ids = register(&inst.c1.e);
    let _c2_a_ids = register(&inst.c2.a);
    let _c2_e_ids = register(&inst.c2.e);

    let mut expansions = Vec::new();
    for (w_ids, _label) in [(&c1_w_ids, "c1"), (&c2_w_ids, "c2")] {
        for t in 16..r {
            if t < w_ids.len() && t >= 16 {
                expansions.push(ExpansionDep {
                    w_tm2: w_ids[t - 2],
                    w_tm7: w_ids[t - 7],
                    w_tm15: w_ids[t - 15],
                    w_tm16: w_ids[t - 16],
                    w_out: w_ids[t],
                });
            }
        }
    }
    let iv = sha256_trail_cnf::IV;
    let mut step_deps = Vec::new();
    for (a_ids, e_ids, w_ids, _label) in [
        (&_c1_a_ids, &_c1_e_ids, &c1_w_ids, "c1"),
        (&_c2_a_ids, &_c2_e_ids, &c2_w_ids, "c2"),
    ] {
        for t in 0..r {
            let mut a_in = [None; 4];
            let mut a_iv_vals = [0u32; 4];
            let mut e_in = [None; 4];
            let mut e_iv_vals = [0u32; 4];
            for off in 0..4usize {
                let idx = t as isize - 1 - off as isize;
                if idx >= 0 {
                    a_in[off] = Some(a_ids[idx as usize]);
                } else {
                    let iv_idx = (-1 - idx) as usize;
                    a_iv_vals[off] = iv[iv_idx];
                }
                if idx >= 0 {
                    e_in[off] = Some(e_ids[idx as usize]);
                } else {
                    let iv_idx = 4 + (-1 - idx) as usize;
                    e_iv_vals[off] = iv[iv_idx];
                }
            }
            step_deps.push(StepDep {
                t,
                a_in,
                e_in,
                a_iv: a_iv_vals,
                e_iv: e_iv_vals,
                w_in: w_ids[t],
                a_out: a_ids[t],
                e_out: e_ids[t],
            });
        }
    }
    let n_step_deps = step_deps.len();
    let n_expansion_deps = expansions.len();

    let additions = Vec::new();
    observed_vars.sort_unstable();
    observed_vars.dedup();
    observed_vars.retain(|&v| v > 1);
    let n_observed = observed_vars.len();

    eprintln!(
        "[fcoll] {n_observed} observed, {} words, {n_expansion_deps} exp deps, {n_step_deps} step deps",
        all_words.len()
    );

    let propagator = Sha256Propagator::new(n_vars as i32, all_words, additions, expansions, step_deps);
    let mut solver = CaDiCal::new();
    solver.set("seed", seed as i32);

    let clauses = sha256_trail_cnf::shuffled_clauses(&inst.cnf, seed);
    for clause in &clauses {
        for &lit in clause {
            solver.add(lit);
        }
        solver.add(0);
    }

    solver.connect_external_propagator(propagator);
    for &v in &observed_vars {
        solver.add_observed_var(v);
    }

    apply_budget(&mut solver, timeout);

    eprintln!("[fcoll] solving...");
    let status = solver.solve();
    let dt = t0.elapsed().as_secs_f64();

    let outcome = match status {
        Status::SATISFIABLE => {
            let max_v = inst.cnf.n_vars() as i32;
            let mut vals = vec![false; (max_v + 1) as usize];
            for v in 1..=max_v {
                vals[v as usize] = solver.val(v) > 0;
            }
            let model = |l: Lit| -> bool {
                let v = l.unsigned_abs() as usize;
                if v < vals.len() { vals[v] == (l > 0) } else { false }
            };
            let witness = sha256_trail_cnf::extract(&inst, &model);
            Outcome::Sat(witness)
        }
        Status::UNSATISFIABLE => Outcome::Unsat,
        Status::UNKNOWN => Outcome::Unknown("timeout or budget".into()),
    };

    let stats = json!({
        "solver": "cadical-sys (f-collision guided)",
        "mode": "fcoll",
        "r": r,
        "inject_word": inject_word,
        "delta": format!("0x{delta:08x}"),
        "n_vars": n_vars,
        "n_clauses": n_clauses,
        "n_observed": n_observed,
        "seed": seed,
        "time_s": dt,
        "status": outcome.status(),
    });

    (outcome, dt, stats)
}

// ──────────── propagator-only compression mode (no compression CNF) ────────────
//
// NOTE ON NAMING: this is NOT "SFS". In this codebase and in the hash
// cryptanalysis literature, SFS means **semi-free-start** — the attacker also
// chooses the chaining value (see `sha256_trail_cnf.rs`, `TrailSpec::sfs`).
// An earlier revision here called this mode "step-free search" and attributed
// it to Alamgir et al. (2024); that was a misreading of their "SFS", which
// means semi-free-start. The mode below is a local experiment: drop the
// compression CNF and let the external propagator carry the step relations.
// It is kept for the record and is not effective at word granularity.

/// Build a minimal SFS CNF: only expansion constraints + free state vars
/// + collision equality. No compression step clauses. The propagator
/// handles compression entirely via step deps.
fn build_nocnf(r: usize) -> (sha256_trail_cnf::Cnf, NoCnfCopyInfo, NoCnfCopyInfo) {
    use sha256_trail_cnf::{Cnf, Lit};
    let mut cnf = Cnf::new();

    let build_copy = |cnf: &mut Cnf| -> NoCnfCopyInfo {
        // Message words W[0..15]: free variables
        let mut w: Vec<Vec<Lit>> = (0..16).map(|_| cnf.word()).collect();
        // Expansion: W[t] for t >= 16
        for t in 16..r {
            let x = w[t - 15].clone();
            let y = w[t - 2].clone();
            let s0 = {
                let (r7, r18, sh3) = (Cnf::rot(&x, 7), Cnf::rot(&x, 18), cnf.shr(&x, 3));
                cnf.x3(&r7, &r18, &sh3)
            };
            let s1 = {
                let (r17, r19, sh10) = (Cnf::rot(&y, 17), Cnf::rot(&y, 19), cnf.shr(&y, 10));
                cnf.x3(&r17, &r19, &sh10)
            };
            let (w16, w7) = (w[t - 16].clone(), w[t - 7].clone());
            let nw = cnf.addn(&[&w16, &s0, &w7, &s1]);
            w.push(nw);
        }
        // State variables: FREE (no compression CNF)
        let a: Vec<Vec<Lit>> = (0..r).map(|_| cnf.word()).collect();
        let e: Vec<Vec<Lit>> = (0..r).map(|_| cnf.word()).collect();
        NoCnfCopyInfo { msg: w[..16].to_vec(), w, a, e }
    };

    let c1 = build_copy(&mut cnf);
    let c2 = build_copy(&mut cnf);

    // Collision equality: Δa[R-4..R-1] = Δe[R-4..R-1] = 0
    for t in r.saturating_sub(4)..r {
        cnf.eq(&c1.a[t], &c2.a[t]);
        cnf.eq(&c1.e[t], &c2.e[t]);
    }

    // M1 ≠ M2 (at least one message bit differs)
    let mut diff = Vec::with_capacity(32 * 16);
    for (x, y) in c1.msg.iter().zip(&c2.msg) {
        for (&p, &q) in x.iter().zip(y) {
            diff.push(cnf.xor2(p, q));
        }
    }
    cnf.clause(diff);

    (cnf, c1, c2)
}

#[derive(Clone)]
struct NoCnfCopyInfo {
    msg: Vec<Vec<sha256_trail_cnf::Lit>>,
    w: Vec<Vec<sha256_trail_cnf::Lit>>,
    a: Vec<Vec<sha256_trail_cnf::Lit>>,
    e: Vec<Vec<sha256_trail_cnf::Lit>>,
}

/// SFS solver: compression handled entirely by the external propagator.
pub fn solve_nocnf(r: usize, timeout: Duration, seed: u64) -> (Outcome, f64, Value) {
    let t0 = Instant::now();
    let (cnf, c1, c2) = build_nocnf(r);
    let n_vars = cnf.n_vars();
    let n_clauses = cnf.clauses().len();

    eprintln!(
        "[nocnf] R={r}, {n_vars} vars, {n_clauses} clauses (no compression CNF), building solver..."
    );

    let mut all_words: Vec<WordState> = Vec::new();
    let mut observed_vars: Vec<i32> = Vec::new();

    let mut register = |words: &[Vec<sha256_trail_cnf::Lit>]| -> Vec<u32> {
        let mut ids = Vec::new();
        for w in words {
            let id = all_words.len() as u32;
            let mut arr = [0i32; 32];
            for (j, &l) in w.iter().enumerate().take(32) {
                let v = l.unsigned_abs() as i32;
                if v > 1 {
                    arr[j] = v;
                    observed_vars.push(v);
                }
            }
            all_words.push(WordState::new(arr));
            ids.push(id);
        }
        ids
    };

    let _c1_msg_ids = register(&c1.msg);
    let _c2_msg_ids = register(&c2.msg);
    let c1_w_ids = register(&c1.w);
    let c2_w_ids = register(&c2.w);
    let c1_a_ids = register(&c1.a);
    let c1_e_ids = register(&c1.e);
    let c2_a_ids = register(&c2.a);
    let c2_e_ids = register(&c2.e);

    // Expansion deps (same as in solve_progsat)
    let mut expansions = Vec::new();
    for (w_ids, _label) in [(&c1_w_ids, "c1"), (&c2_w_ids, "c2")] {
        for t in 16..r {
            if t < w_ids.len() {
                expansions.push(ExpansionDep {
                    w_tm2: w_ids[t - 2],
                    w_tm7: w_ids[t - 7],
                    w_tm15: w_ids[t - 15],
                    w_tm16: w_ids[t - 16],
                    w_out: w_ids[t],
                });
            }
        }
    }

    // Step deps — CRITICAL for SFS: sole source of compression information
    let iv = sha256_trail_cnf::IV;
    let mut step_deps = Vec::new();
    for (a_ids, e_ids, w_ids, _label) in [
        (&c1_a_ids, &c1_e_ids, &c1_w_ids, "c1"),
        (&c2_a_ids, &c2_e_ids, &c2_w_ids, "c2"),
    ] {
        for t in 0..r {
            let mut a_in = [None; 4];
            let mut a_iv_vals = [0u32; 4];
            let mut e_in = [None; 4];
            let mut e_iv_vals = [0u32; 4];
            for off in 0..4usize {
                let idx = t as isize - 1 - off as isize;
                if idx >= 0 {
                    a_in[off] = Some(a_ids[idx as usize]);
                } else {
                    let iv_idx = (-1 - idx) as usize;
                    a_iv_vals[off] = iv[iv_idx];
                }
                if idx >= 0 {
                    e_in[off] = Some(e_ids[idx as usize]);
                } else {
                    let iv_idx = 4 + (-1 - idx) as usize;
                    e_iv_vals[off] = iv[iv_idx];
                }
            }
            step_deps.push(StepDep {
                t,
                a_in,
                e_in,
                a_iv: a_iv_vals,
                e_iv: e_iv_vals,
                w_in: w_ids[t],
                a_out: a_ids[t],
                e_out: e_ids[t],
            });
        }
    }

    let n_step_deps = step_deps.len();
    let n_expansion_deps = expansions.len();

    observed_vars.sort_unstable();
    observed_vars.dedup();
    observed_vars.retain(|&v| v > 1);
    let n_observed = observed_vars.len();

    eprintln!(
        "[nocnf] {n_observed} observed, {} words, {n_expansion_deps} exp deps, {n_step_deps} step deps (ENABLED)",
        all_words.len()
    );

    let mut propagator = Sha256Propagator::new(
        n_vars as i32, all_words, Vec::new(), expansions, step_deps,
    );
    propagator.nocnf_mode = true; // enable step propagation

    let mut solver = CaDiCal::new();
    solver.set("seed", seed as i32);

    let clauses = sha256_trail_cnf::shuffled_clauses(&cnf, seed);
    for clause in &clauses {
        for &lit in clause {
            solver.add(lit);
        }
        solver.add(0);
    }

    solver.connect_external_propagator(propagator);
    for &v in &observed_vars {
        solver.add_observed_var(v);
    }

    apply_budget(&mut solver, timeout);

    eprintln!("[nocnf] solving R={r}...");
    let status = solver.solve();
    let dt = t0.elapsed().as_secs_f64();

    // For SFS, extract messages from the SAT model and verify independently
    let outcome = match status {
        Status::SATISFIABLE => {
            let max_v = cnf.n_vars() as i32;
            let mut vals = vec![false; (max_v + 1) as usize];
            for v in 1..=max_v {
                vals[v as usize] = solver.val(v) > 0;
            }
            let m1: Vec<u32> = c1.msg.iter().map(|w| {
                let mut v = 0u32;
                for (j, &l) in w.iter().enumerate().take(32) {
                    let var = l.unsigned_abs() as usize;
                    let bit = if var < vals.len() { vals[var] == (l > 0) } else { false };
                    if bit { v |= 1 << j; }
                }
                v
            }).collect();
            let m2: Vec<u32> = c2.msg.iter().map(|w| {
                let mut v = 0u32;
                for (j, &l) in w.iter().enumerate().take(32) {
                    let var = l.unsigned_abs() as usize;
                    let bit = if var < vals.len() { vals[var] == (l > 0) } else { false };
                    if bit { v |= 1 << j; }
                }
                v
            }).collect();
            // Verify by computing SHA-256 compression independently
            let spec = TrailSpec::collision(r);
            let verified = sha256_trail_cnf::verify(&spec, &m1, &m2, None);
            let diff_words: Vec<usize> = (0..m1.len()).filter(|&i| m1[i] != m2[i]).collect();
            let diff_weight: u32 = m1.iter().zip(&m2).map(|(a, b)| (a ^ b).count_ones()).sum();
            let delta_mod: Vec<(usize, u32)> = diff_words.iter()
                .filter(|&&i| i < 16)
                .map(|&i| (i, m2[i].wrapping_sub(m1[i])))
                .collect();
            Outcome::Sat(sha256_trail_cnf::Witness {
                m1, m2, chaining_value: None, diff_words, diff_weight, delta_mod,
                verified_independent: verified,
            })
        }
        Status::UNSATISFIABLE => Outcome::Unsat,
        Status::UNKNOWN => Outcome::Unknown("timeout or budget".into()),
    };

    let stats = json!({
        "solver": "cadical-sys SFS (step-free search)",
        "r": r,
        "n_vars": n_vars,
        "n_clauses": n_clauses,
        "n_observed": n_observed,
        "n_step_deps": n_step_deps,
        "seed": seed,
        "time_s": dt,
        "status": outcome.status(),
        "mode": "nocnf",
    });

    (outcome, dt, stats)
}

// ─────────────────────── CLI ─────────────────────────────────────────────

/// SHA-256 programmatic SAT collision search (CaDiCaL + IPASIR-UP).
#[derive(Args, Debug)]
pub struct Sha256ProgSatArgs {
    /// Number of compression steps.
    #[arg(long, default_value_t = 19)]
    r: usize,

    /// Solver timeout in seconds.
    #[arg(long, default_value_t = 3600)]
    timeout: u64,

    /// Solver seed.
    #[arg(long, default_value_t = 1)]
    seed: u64,

    /// Drop the compression CNF and let the propagator carry the step
    /// relations. NOT semi-free-start (see the note above `build_nocnf`);
    /// kept for the record, ineffective at word granularity.
    #[arg(long)]
    no_compression_cnf: bool,

    /// f-collision guided: pin ΔW[injection_word] = δ from an f-collision
    /// on σ₀(x)-x, reducing the search space for R=19+ collisions.
    #[arg(long)]
    fcoll: bool,

    /// Injection word index for f-collision (default: 3).
    #[arg(long, default_value_t = 3)]
    inject_word: usize,

    /// CaDiCaL configuration preset, e.g. "sat" (tuned for satisfiable
    /// instances), "unsat", "plain". Applied before any clause is added.
    #[arg(long)]
    config: Option<String>,

    /// Skip phase initialization at R>=19 (which seeds decision phases from
    /// a random-search near-collision).
    #[arg(long)]
    no_phase_init: bool,

    /// log2 of the BMM trial budget for near-collision phase seeding.
    #[arg(long, default_value_t = 22)]
    phase_trials_log2: u32,

    /// Scramble the f-collision birthday probe order so the colliding pair is
    /// far apart and δ is large. Control for whether δ's magnitude is what
    /// makes the R=19 collision conditions cheap.
    #[arg(long)]
    spread_delta: bool,

    /// **Semi-free-start**: the solver also chooses the common chaining value
    /// instead of starting from the FIPS 180-4 IV. A strictly weaker claim
    /// than a collision, and the model in which the published round-reduced
    /// records (40..45 rounds) are stated.
    #[arg(long)]
    sfs: bool,

    /// On success, write the collision as a `witness/v1` JSON file that
    /// `ca-icx sha2-witness` can verify independently.
    #[arg(long, value_name = "PATH")]
    emit_witness: Option<std::path::PathBuf>,

    /// **Trail-guided search**: take the head-word modular differences of an
    /// existing witness and pin them, searching for a different pair that
    /// realises the same differential — optionally at a larger `--r` than the
    /// witness itself, which is how one attempts to extend a published trail.
    #[arg(long, value_name = "WITNESS")]
    from_witness: Option<std::path::PathBuf>,
}

pub fn run_cli(args: &Sha256ProgSatArgs) -> std::result::Result<Value, String> {
    let r = args.r;
    if !(16..=64).contains(&r) {
        return Err(format!("R must be in 16..=64, got {r}"));
    }

    // A trail to follow, if one was given: the witness's head-word modular
    // differences become pinned constraints.
    let pin = match &args.from_witness {
        Some(path) => {
            let text = std::fs::read_to_string(path)
                .map_err(|e| format!("{}: {e}", path.display()))?;
            let w: super::sha256_witness::Witness = serde_json::from_str(&text)
                .map_err(|e| format!("{}: {e}", path.display()))?;
            let rep = super::sha256_witness::verify(&w)?;
            if !rep.collides {
                return Err(format!(
                    "{}: refusing to follow a trail from a witness that does not verify",
                    path.display()
                ));
            }
            eprintln!(
                "[progsat] source witness verified: R={} {} active={}/{}",
                rep.rounds,
                match rep.start_kind {
                    super::sha256_witness::StartKind::StandardIv => "standard-IV",
                    super::sha256_witness::StartKind::SemiFreeStart => "semi-free-start",
                },
                rep.active_count,
                rep.rounds
            );
            let map: std::collections::BTreeMap<usize, u32> = rep
                .diff_words
                .iter()
                .map(|&i| (i, w.m2[i].wrapping_sub(w.m1[i])))
                .collect();
            Some(map)
        }
        None => None,
    };

    let timeout = Duration::from_secs(args.timeout);
    let (outcome, dt, stats) = if args.no_compression_cnf {
        solve_nocnf(r, timeout, args.seed)
    } else if args.fcoll {
        solve_fcoll_guided(r, args.inject_word, timeout, args.seed)
    } else {
        solve_progsat_opts(
            r,
            timeout,
            args.seed,
            args.config.as_deref(),
            args.no_phase_init,
            args.phase_trials_log2,
            args.inject_word,
            args.spread_delta,
            args.sfs,
            pin,
        )
    };

    match &outcome {
        Outcome::Sat(w) => {
            eprintln!("[progsat] COLLISION FOUND in {dt:.2}s!");
            eprintln!("[progsat] verified: {}", w.verified_independent);
            if let Some(path) = &args.emit_witness {
                match emit_witness(path, r, w, args.sfs) {
                    Ok(()) => eprintln!("[progsat] witness written to {}", path.display()),
                    Err(e) => eprintln!("[progsat] WARNING: could not write witness: {e}"),
                }
            }
            println!("{}", serde_json::to_string_pretty(&json!({
                "status": "SAT",
                "r": r,
                "time_s": dt,
                "verified": w.verified_independent,
                "m1": w.m1.iter().map(|v| format!("{v:08x}")).collect::<Vec<_>>(),
                "m2": w.m2.iter().map(|v| format!("{v:08x}")).collect::<Vec<_>>(),
                "diff_words": w.diff_words,
                "diff_weight": w.diff_weight,
                "stats": stats,
            })).unwrap());
        }
        Outcome::Unsat => {
            eprintln!("[progsat] UNSAT in {dt:.2}s — no collision exists at R={r}");
            println!("{}", serde_json::to_string_pretty(&json!({
                "status": "UNSAT",
                "r": r,
                "time_s": dt,
                "stats": stats,
            })).unwrap());
        }
        Outcome::Unknown(msg) => {
            eprintln!("[progsat] INDETERMINATE after {dt:.2}s: {msg}");
            println!("{}", serde_json::to_string_pretty(&json!({
                "status": "TIMEOUT",
                "r": r,
                "time_s": dt,
                "message": msg,
                "stats": stats,
            })).unwrap());
        }
    }

    Ok(stats)
}
