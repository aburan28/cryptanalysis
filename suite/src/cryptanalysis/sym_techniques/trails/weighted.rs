//! Best differential or linear *trail probability* by SAT, for SPN-type
//! primitives with S-boxes of width up to 8 bits.
//!
//! The model is the bit-level one of [`sat`](super::sat) (one Boolean per
//! state bit before and after every S-box layer, linear layers as XOR
//! constraints) but every S-box carries its transition *weight*, using the
//! encoding of [`sbox_cnf`](super::sbox_cnf): support clauses plus one
//! indicator `u_k` per weight class. The total scaled weight is bounded by a
//! weighted sequential counter (the generalisation of C. Sinz, "Towards an
//! optimal CNF encoding of Boolean cardinality constraints", CP 2005, to
//! integer weights: S. Hoelldobler, N. Manthey, P. Steinke, "A compact
//! encoding of pseudo-Boolean constraints into SAT", KI 2012), whose output
//! literal `s_j` ("weighted sum at least `j`") lets the bound be tightened
//! by unit clauses on a live solver.
//!
//! The quantity minimised is the sum over S-boxes of the transition weight
//! along one *characteristic* (a fixed sequence of differences or masks),
//! with the first S-box layer's input non-zero and the last layer's output
//! free. For differential trails this is `-log2` of the characteristic's
//! probability under independent rounds; for linear trails it is `-log2` of
//! the product of the S-box correlations (the piling-up value). Neither is
//! the probability of a differential or the correlation of a hull: clustering
//! is not modelled.
//!
//! Search: a lower bound is `min_active * min_class`, the minimum number of
//! active S-boxes from [`min_active_sboxes`] (the
//! exact value engine, or the word-level relaxation for wide S-boxes; both
//! are valid lower bounds) times the smallest positive scaled S-box weight.
//! The bound `K` is raised from the lower bound, geometrically after every
//! UNSAT answer (each UNSAT proves the optimum exceeds `K`), until a trail
//! of scaled weight `w <= K` is found; the bound is then lowered to `w - 1`
//! on the same solver until UNSAT (or the proven lower bound) is reached.
//! Optimality is relative to the model and to the integer weight scaling
//! ([`BestTrail::exact_scaling`]).

use super::sbox_cnf::SboxCnf;
use super::{min_active_sboxes, ConcreteTrail, Direction, SearchOptions, TrailError, TrailModel};
use crate::cryptanalysis::sat::{SolveResult, Solver};
use crate::cryptanalysis::sym_ir::Primitive;
use std::sync::Arc;
use std::time::{Duration, Instant};

/// How linear layers are given to the solver.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum XorMode {
    /// Native XOR rows reasoned about by the solver's Gauss-Jordan engine.
    Native,
    /// Plain CNF: each row is split into a chain of 3-variable XORs with
    /// fresh intermediate variables (4 clauses each).
    Split,
}

/// Resource limits and encoding choices of [`best_trail_probability`].
#[derive(Clone, Copy, Debug)]
pub struct TrailBudget {
    /// Total CDCL conflicts over all solver calls.
    pub max_conflicts: u64,
    /// Wall-clock limit, checked between slices of 20 000 conflicts.
    pub max_wall: Option<Duration>,
    /// Weight scaling; `None` selects 1 if every S-box weight is integral,
    /// otherwise 8.
    pub scale: Option<u32>,
    /// XOR handling.
    pub xor: XorMode,
    /// Refuse to build formulas with more clauses than this.
    pub max_clauses: usize,
}

impl Default for TrailBudget {
    fn default() -> Self {
        TrailBudget {
            max_conflicts: 20_000_000,
            max_wall: None,
            scale: None,
            xor: XorMode::Split,
            max_clauses: 30_000_000,
        }
    }
}

/// Size and effort counters.
#[derive(Clone, Debug, Default)]
pub struct WeightedStats {
    /// Solver calls (fresh solvers plus incremental tightenings).
    pub solver_calls: usize,
    /// Conflicts over all calls.
    pub conflicts: u64,
    /// Variables of the base formula (without counter).
    pub base_vars: u32,
    /// Clauses of the base formula (without counter).
    pub base_clauses: usize,
    /// XOR rows (native mode).
    pub xor_rows: usize,
    /// Largest counter bound `K` a solver was built for.
    pub max_counter_bound: u32,
}

/// A best trail found by [`best_trail_probability`].
#[derive(Clone, Debug)]
pub struct BestTrail {
    /// The trail; `weight` is re-evaluated with the exact S-box weights
    /// (`-log2` probability or `-log2 |correlation|`).
    pub trail: ConcreteTrail,
    /// Weight in the solver's integer units (`scale` per bit).
    pub scaled_weight: u32,
    /// Integer scaling used.
    pub scale: u32,
    /// True when every S-box weight is a multiple of `1/scale`, so
    /// `scaled_weight / scale == trail.weight` and the optimum is the exact
    /// optimum of the real-weight problem.
    pub exact_scaling: bool,
    /// Largest rounding error of any S-box weight.
    pub max_rounding_error: f64,
    /// Number of active S-boxes of the trail.
    pub active_sboxes: usize,
    /// Encoding and effort counters.
    pub stats: WeightedStats,
}

/// What a search established: a proven lower bound and, if found, a trail.
#[derive(Clone, Debug)]
pub struct TrailOutcome {
    /// Proven for the ROUNDED problem only: no characteristic whose summed
    /// per-S-box scaled (rounded) weights are below this exists. When
    /// `!exact` this is NOT a lower bound on `scaled_weight / scale` of the
    /// real problem (round-to-nearest can push it above the true optimum);
    /// use [`TrailOutcome::lower_bound_real`] for a sound real bound.
    pub lower_bound_scaled: u32,
    /// True when every S-box weight is a multiple of `1/scale`.
    pub exact: bool,
    /// Largest rounding error `|w_q/scale - w|` of any S-box weight.
    pub max_rounding_error: f64,
    /// Number of S-box instances in the trail model (all stages).
    pub n_sbox_instances: usize,
    /// Best trail found (optimal iff `finished`).
    pub best: Option<BestTrail>,
    /// True when the search ended with a proof of optimality.
    pub finished: bool,
    /// Integer scaling used.
    pub scale: u32,
    /// Encoding and effort counters.
    pub stats: WeightedStats,
}

impl TrailOutcome {
    /// Sound lower bound on the real trail weight (`-log2` probability or
    /// `-log2 |correlation|`) of every characteristic of the model. Exact
    /// encodings: `lower_bound_scaled / scale`. Otherwise each of the
    /// `n_sbox_instances` transitions contributes a rounding error of at most
    /// `max_rounding_error`, so that total is subtracted (clamped at 0).
    pub fn lower_bound_real(&self) -> f64 {
        let q = f64::from(self.lower_bound_scaled) / f64::from(self.scale.max(1));
        if self.exact {
            q
        } else {
            (q - self.n_sbox_instances as f64 * self.max_rounding_error).max(0.0)
        }
    }
}

struct Enc {
    n_vars: u32,
    clauses: Vec<Vec<i32>>,
    xors: Vec<Vec<u32>>,
    xin: Vec<Vec<u32>>,
    yout: Vec<Vec<u32>>,
    wlits: Vec<(u32, u32)>,
    sboxes: Vec<Arc<SboxCnf>>,
}

impl Enc {
    fn var(&mut self) -> u32 {
        self.n_vars += 1;
        self.n_vars
    }

    /// `out = xor(terms)`.
    fn xor_row(&mut self, terms: &[u32], out: u32, mode: XorMode) {
        match mode {
            XorMode::Native => {
                let mut row = terms.to_vec();
                row.push(out);
                self.xors.push(row);
            }
            XorMode::Split => {
                let mut acc = terms[0];
                for (i, &t) in terms.iter().enumerate().skip(1) {
                    let last = i == terms.len() - 1;
                    let r = if last { out } else { self.var() };
                    let (a, b, c) = (acc as i32, t as i32, r as i32);
                    // r = a ^ b
                    self.clauses.push(vec![-a, -b, -c]);
                    self.clauses.push(vec![a, b, -c]);
                    self.clauses.push(vec![a, -b, c]);
                    self.clauses.push(vec![-a, b, c]);
                    acc = r;
                }
            }
        }
    }
}

fn encode(model: &TrailModel, budget: &TrailBudget) -> Result<Enc, TrailError> {
    let n = model.state_bits;
    if n > 128 {
        return Err(TrailError::TooLarge(
            "weighted trails need at most 128 state bits".into(),
        ));
    }
    // One scale for all stages.
    let mut sboxes: Vec<Arc<SboxCnf>> = Vec::new();
    for st in &model.stages {
        sboxes.push(SboxCnf::cached(&st.sbox, model.direction, budget.scale)?);
    }
    let scale = sboxes.iter().map(|s| s.scale).max().unwrap_or(1);
    if sboxes.iter().any(|s| s.scale != scale) {
        for (i, st) in model.stages.iter().enumerate() {
            sboxes[i] = SboxCnf::cached(&st.sbox, model.direction, Some(scale))?;
        }
    }
    let mut enc = Enc {
        n_vars: 0,
        clauses: Vec::new(),
        xors: Vec::new(),
        xin: Vec::new(),
        yout: Vec::new(),
        wlits: Vec::new(),
        sboxes,
    };
    let mut xin: Vec<u32> = (0..n).map(|_| enc.var()).collect();
    enc.clauses.push(
        xin.iter()
            .take(model.stages[0].width * model.stages[0].count)
            .map(|&v| v as i32)
            .collect(),
    );
    for (s, st) in model.stages.iter().enumerate() {
        if s > 0 {
            let lin = st.lin.as_ref().unwrap();
            let yprev = enc.yout[s - 1].clone();
            let mut next = Vec::with_capacity(n);
            for i in 0..n {
                let terms: Vec<u32> = (0..n)
                    .filter(|&j| lin.get(i, j))
                    .map(|j| yprev[j])
                    .collect();
                if terms.is_empty() {
                    return Err(TrailError::Unsupported("zero row in linear layer".into()));
                }
                if terms.len() == 1 {
                    next.push(terms[0]);
                } else {
                    let v = enc.var();
                    enc.xor_row(&terms, v, budget.xor);
                    next.push(v);
                }
            }
            xin = next;
        }
        let yout: Vec<u32> = (0..n).map(|_| enc.var()).collect();
        let sc = enc.sboxes[s].clone();
        let w = st.width;
        let lit = |v: u32, val: bool| -> i32 {
            if val {
                -(v as i32)
            } else {
                v as i32
            }
        };
        for j in 0..st.count {
            let vars: Vec<u32> = (0..w)
                .map(|i| xin[j * w + i])
                .chain((0..w).map(|i| yout[j * w + i]))
                .collect();
            for &(mask, val) in &sc.support {
                let c: Vec<i32> = (0..2 * w)
                    .filter(|&b| mask >> b & 1 == 1)
                    .map(|b| lit(vars[b], val >> b & 1 == 1))
                    .collect();
                enc.clauses.push(c);
            }
            let us: Vec<u32> = sc.classes.iter().map(|_| enc.var()).collect();
            for (k, cubes) in sc.class_cubes.iter().enumerate() {
                for &(mask, val) in cubes {
                    let mut c: Vec<i32> = (0..2 * w)
                        .filter(|&b| mask >> b & 1 == 1)
                        .map(|b| lit(vars[b], val >> b & 1 == 1))
                        .collect();
                    c.push(us[k] as i32);
                    enc.clauses.push(c);
                }
                let inc = sc.classes[k] - if k == 0 { 0 } else { sc.classes[k - 1] };
                enc.wlits.push((us[k], inc));
                if k > 0 {
                    enc.clauses.push(vec![-(us[k] as i32), us[k - 1] as i32]);
                }
            }
        }
        if enc.clauses.len() > budget.max_clauses {
            return Err(TrailError::TooLarge(format!(
                "formula exceeds {} clauses",
                budget.max_clauses
            )));
        }
        enc.xin.push(xin.clone());
        enc.yout.push(yout.clone());
        xin = yout;
    }
    Ok(enc)
}

/// Weighted sequential counter for `sum <= k`; returns the extra clauses,
/// the variables used (starting after `first_var - 1`) and the outputs
/// `s_j` for `j = 1..=cap` ("sum at least `j`", implied).
pub(super) fn counter(
    lits: &[(u32, u32)],
    k: u32,
    first_var: u32,
) -> (Vec<Vec<i32>>, u32, Vec<u32>) {
    let mut clauses: Vec<Vec<i32>> = Vec::new();
    let mut next = first_var;
    let mut prev: Vec<u32> = Vec::new(); // prev[j-1] = s[i-1][j]
    let mut prefix = 0u32;
    for (i, &(x, w)) in lits.iter().enumerate() {
        let x = x as i32;
        if w == 0 {
            continue;
        }
        if w > k {
            clauses.push(vec![-x]);
            continue;
        }
        prefix = prefix.saturating_add(w);
        let cap = prefix.min(k);
        let cur: Vec<u32> = (0..cap)
            .map(|_| {
                let v = next;
                next += 1;
                v
            })
            .collect();
        let _ = i;
        for j in 1..=w.min(cap) {
            clauses.push(vec![-x, cur[(j - 1) as usize] as i32]);
        }
        for j in 1..=prev.len() as u32 {
            let p = prev[(j - 1) as usize] as i32;
            clauses.push(vec![-p, cur[(j - 1) as usize] as i32]);
            if j + w <= k {
                clauses.push(vec![-x, -p, cur[(j + w - 1) as usize] as i32]);
            } else {
                clauses.push(vec![-x, -p]);
            }
        }
        prev = cur;
    }
    (clauses, next - first_var, prev)
}

struct Run {
    solver: Solver,
    outs: Vec<u32>,
}

fn build_solver(enc: &Enc, k: u32) -> Option<Run> {
    let (cc, extra, outs) = counter(&enc.wlits, k, enc.n_vars + 1);
    let mut solver = Solver::new(enc.n_vars + extra);
    let mut ok = true;
    for c in enc.clauses.iter().chain(cc.iter()) {
        ok &= solver.add_clause(c.clone());
    }
    for x in &enc.xors {
        ok &= solver.add_xor(x, false);
    }
    if ok {
        Some(Run { solver, outs })
    } else {
        None
    }
}

struct Clock {
    remaining: u64,
    deadline: Option<Instant>,
    used: u64,
    calls: usize,
}

fn solve_chunked(run: &mut Run, clock: &mut Clock) -> SolveResult {
    clock.calls += 1;
    loop {
        if clock.remaining == 0 || clock.deadline.is_some_and(|d| Instant::now() >= d) {
            return SolveResult::Unknown;
        }
        let chunk = clock.remaining.min(20_000);
        let before = run.solver.conflicts();
        run.solver.conflict_budget = before + chunk;
        let res = run.solver.solve();
        let spent = run.solver.conflicts() - before;
        clock.used += spent;
        clock.remaining = clock.remaining.saturating_sub(spent.max(1));
        if res != SolveResult::Unknown {
            return res;
        }
        run.solver.reset_search();
    }
}

struct Extracted {
    trail: ConcreteTrail,
    scaled: u32,
    active: usize,
}

fn extract(model: &TrailModel, enc: &Enc, m: &[bool]) -> Extracted {
    let val = |v: u32| m[(v - 1) as usize];
    let mut inputs = Vec::new();
    let mut outputs = Vec::new();
    let (mut scaled, mut real, mut active) = (0u32, 0.0f64, 0usize);
    for (s, st) in model.stages.iter().enumerate() {
        let (mut xi, mut yo) = (0u128, 0u128);
        for i in 0..model.state_bits {
            xi |= u128::from(val(enc.xin[s][i])) << i;
            yo |= u128::from(val(enc.yout[s][i])) << i;
        }
        let mask = (1u128 << st.width) - 1;
        let sc = &enc.sboxes[s];
        for j in 0..st.count {
            let a = ((xi >> (j * st.width)) & mask) as u32;
            let b = ((yo >> (j * st.width)) & mask) as u32;
            if a != 0 {
                active += 1;
            }
            scaled += sc.scaled_weight(a, b).expect("model satisfies support");
            real += sc.real_weight(a, b);
        }
        inputs.push(xi);
        outputs.push(yo);
    }
    Extracted {
        trail: ConcreteTrail {
            weight: real,
            inputs,
            outputs,
        },
        scaled,
        active,
    }
}

/// Search the best trail of `model` under `budget`, keeping partial
/// information (proven lower bound, best trail so far) when the budget runs
/// out.
pub fn search_best_trail(
    model: &TrailModel,
    budget: &TrailBudget,
) -> Result<TrailOutcome, TrailError> {
    let enc = encode(model, budget)?;
    let scale = enc.sboxes[0].scale;
    let exact = enc.sboxes.iter().all(|s| s.exact);
    let max_err = enc
        .sboxes
        .iter()
        .map(|s| s.max_rounding_error)
        .fold(0.0, f64::max);
    let mut stats = WeightedStats {
        base_vars: enc.n_vars,
        base_clauses: enc.clauses.len(),
        xor_rows: enc.xors.len(),
        ..Default::default()
    };
    // Lower bound from the active-S-box count.
    // Smallest scaled weight of a feasible active transition; may be 0 when
    // a weight rounds to 0 (such transitions are not in `classes`).
    let min_class = enc
        .sboxes
        .iter()
        .filter_map(|s| s.min_active_weight())
        .min()
        .unwrap_or(0);
    let mut lb = match min_active_sboxes(model, &SearchOptions::default()) {
        Ok(a) => a.min_active.saturating_mul(min_class),
        Err(_) => 0,
    };
    let mut clock = Clock {
        remaining: budget.max_conflicts,
        deadline: budget.max_wall.map(|d| Instant::now() + d),
        used: 0,
        calls: 0,
    };
    let mut best: Option<Extracted> = None;
    let mut k = lb.max(1);
    let mut step = scale.max(1);
    let finished;
    'outer: loop {
        stats.max_counter_bound = stats.max_counter_bound.max(k);
        let Some(mut run) = build_solver(&enc, k) else {
            // Trivially unsatisfiable at this bound.
            lb = k.saturating_add(1);
            match k.checked_add(step) {
                Some(nk) => k = nk,
                None => {
                    finished = false;
                    break 'outer;
                }
            }
            step = step.saturating_mul(2);
            continue;
        };
        match solve_chunked(&mut run, &mut clock) {
            SolveResult::Unknown => {
                finished = false;
                break 'outer;
            }
            SolveResult::Unsat => {
                lb = k.saturating_add(1);
                match k.checked_add(step) {
                    Some(nk) => k = nk,
                    None => {
                        finished = false;
                        break 'outer;
                    }
                }
                step = step.saturating_mul(2);
            }
            SolveResult::Sat => {
                let mut ex = extract(model, &enc, &run.solver.model());
                loop {
                    let w = ex.scaled;
                    best = Some(ex);
                    if w <= lb {
                        finished = true;
                        break 'outer;
                    }
                    // Tighten to weight <= w - 1.
                    run.solver.reset_search();
                    let tight = if (w as usize) <= run.outs.len() {
                        run.solver
                            .add_clause(vec![-(run.outs[(w - 1) as usize] as i32)])
                    } else {
                        true
                    };
                    if !tight {
                        lb = w;
                        finished = true;
                        break 'outer;
                    }
                    match solve_chunked(&mut run, &mut clock) {
                        SolveResult::Sat => ex = extract(model, &enc, &run.solver.model()),
                        SolveResult::Unsat => {
                            lb = w;
                            finished = true;
                            break 'outer;
                        }
                        SolveResult::Unknown => {
                            finished = false;
                            break 'outer;
                        }
                    }
                }
            }
        }
    }
    stats.solver_calls = clock.calls;
    stats.conflicts = clock.used;
    let best = best.map(|e| BestTrail {
        scaled_weight: e.scaled,
        scale,
        exact_scaling: exact,
        max_rounding_error: max_err,
        active_sboxes: e.active,
        trail: e.trail,
        stats: stats.clone(),
    });
    Ok(TrailOutcome {
        lower_bound_scaled: lb,
        exact,
        max_rounding_error: max_err,
        n_sbox_instances: model.stages.iter().map(|st| st.count).sum(),
        best,
        finished,
        scale,
        stats,
    })
}

/// Best trail of `model`; [`TrailError::BudgetExceeded`] if the optimum was
/// not established within `budget`.
pub fn best_trail_probability_model(
    model: &TrailModel,
    budget: &TrailBudget,
) -> Result<BestTrail, TrailError> {
    let o = search_best_trail(model, budget)?;
    match (o.finished, o.best) {
        (true, Some(b)) => Ok(b),
        _ => Err(TrailError::BudgetExceeded),
    }
}

/// Best differential or linear trail of the first `rounds` rounds of `p`
/// (minimum `-log2` probability or `-log2 |correlation|` over
/// characteristics), by SAT with a weight counter; see the
/// [module documentation](self).
pub fn best_trail_probability(
    p: &Primitive,
    rounds: usize,
    direction: Direction,
    budget: &TrailBudget,
) -> Result<BestTrail, TrailError> {
    let model = TrailModel::from_primitive(p, rounds, direction)?;
    best_trail_probability_model(&model, budget)
}

#[cfg(test)]
#[path = "weighted_tests.rs"]
pub(super) mod tests;
