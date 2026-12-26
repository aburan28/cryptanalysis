use std::collections::BTreeSet;
use std::fs;
use std::io::Write;
use std::process::Command;

use crate::ec::{Curve, FactorBase};
use crate::fp::FpCounter;
use crate::macaulay::circ_dist;
use crate::orbit::{canonical_rep, expand_orbit, indicator_var, normalize_clause, GroupMode, Lit};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ClauseOrigin {
    BaseCnf,
    LearnedCdcl,
    TransferMacaulay,
    OnlineOrbit,
    TheoryConflict,
}

#[derive(Clone, Debug)]
struct ArenaClause {
    lits: Vec<Lit>,
    origin: ClauseOrigin,
}

pub enum TheoryStatus {
    Ok,
    Conflict(Vec<Lit>),
}

pub trait TheoryOracle {
    /// Checks partial or complete indicator assignment `assign` (`3 * B` variables).
    fn check(&mut self, assign: &[Option<bool>], b_size: usize) -> TheoryStatus;
    fn leaf_evals(&self) -> u64;
    fn fp_ops(&self) -> u64;
}

pub struct SemaevTheoryOracle<'a> {
    pub curve: &'a Curve,
    pub fb: &'a FactorBase,
    pub x_r: u64,
    pub evals: u64,
    pub ctr: FpCounter,
}

impl<'a> SemaevTheoryOracle<'a> {
    pub fn new(curve: &'a Curve, fb: &'a FactorBase, x_r: u64) -> Self {
        Self {
            curve,
            fb,
            x_r,
            evals: 0,
            ctr: FpCounter::default(),
        }
    }
}

impl TheoryOracle for SemaevTheoryOracle<'_> {
    fn check(&mut self, assign: &[Option<bool>], b_size: usize) -> TheoryStatus {
        let mut chosen = [None; 3];
        for (slot, chosen_slot) in chosen.iter_mut().enumerate() {
            let mut first_true: Option<usize> = None;
            for j in 0..b_size {
                let v = indicator_var(slot, j, b_size) as usize;
                if assign[v] == Some(true) {
                    if let Some(prev_j) = first_true {
                        return TheoryStatus::Conflict(vec![
                            Lit::neg(indicator_var(slot, prev_j, b_size)),
                            Lit::neg(indicator_var(slot, j, b_size)),
                        ]);
                    }
                    first_true = Some(j);
                }
            }
            *chosen_slot = first_true;
        }

        if let (Some(i0), Some(i1), Some(i2)) = (chosen[0], chosen[1], chosen[2]) {
            self.evals += 1;
            let val = self.curve.semaev4_eval(
                self.fb.xs[i0],
                self.fb.xs[i1],
                self.fb.xs[i2],
                self.x_r,
                &mut self.ctr,
            );
            if val != 0 {
                return TheoryStatus::Conflict(vec![
                    Lit::neg(indicator_var(0, i0, b_size)),
                    Lit::neg(indicator_var(1, i1, b_size)),
                    Lit::neg(indicator_var(2, i2, b_size)),
                ]);
            }
        }
        TheoryStatus::Ok
    }

    fn leaf_evals(&self) -> u64 {
        self.evals
    }

    fn fp_ops(&self) -> u64 {
        self.ctr.total_ops()
    }
}

pub struct PlantedCircularOracle {
    pub tau: usize,
    pub evals: u64,
}

impl PlantedCircularOracle {
    pub fn new(tau: usize) -> Self {
        Self { tau, evals: 0 }
    }
}

impl TheoryOracle for PlantedCircularOracle {
    fn check(&mut self, assign: &[Option<bool>], b_size: usize) -> TheoryStatus {
        let mut chosen = [None; 3];
        for (slot, chosen_slot) in chosen.iter_mut().enumerate() {
            let mut first_true: Option<usize> = None;
            for j in 0..b_size {
                let v = indicator_var(slot, j, b_size) as usize;
                if assign[v] == Some(true) {
                    if let Some(prev_j) = first_true {
                        return TheoryStatus::Conflict(vec![
                            Lit::neg(indicator_var(slot, prev_j, b_size)),
                            Lit::neg(indicator_var(slot, j, b_size)),
                        ]);
                    }
                    first_true = Some(j);
                }
            }
            *chosen_slot = first_true;
        }

        if let (Some(i0), Some(i1), Some(i2)) = (chosen[0], chosen[1], chosen[2]) {
            self.evals += 1;
            let ok = circ_dist(i0, i1, b_size) >= self.tau
                && circ_dist(i1, i2, b_size) >= self.tau
                && circ_dist(i0, i2, b_size) >= self.tau;
            if !ok {
                return TheoryStatus::Conflict(vec![
                    Lit::neg(indicator_var(0, i0, b_size)),
                    Lit::neg(indicator_var(1, i1, b_size)),
                    Lit::neg(indicator_var(2, i2, b_size)),
                ]);
            }
        }
        TheoryStatus::Ok
    }

    fn leaf_evals(&self) -> u64 {
        self.evals
    }

    fn fp_ops(&self) -> u64 {
        self.evals * 6
    }
}

/// Configuration of the custom Macaulay / Equivariant Orbit Propagator hook.
#[derive(Clone, Debug)]
pub struct PropagatorSetup {
    pub expanded_transfer_clauses: Vec<Vec<Lit>>,
    pub num_stored_units_or_reps: usize,
    pub online_orbit_mode: Option<GroupMode>,
}

impl PropagatorSetup {
    pub fn none() -> Self {
        Self {
            expanded_transfer_clauses: Vec::new(),
            num_stored_units_or_reps: 0,
            online_orbit_mode: None,
        }
    }

    /// C5 baseline: stores at most `K` plain universal Macaulay clauses.
    pub fn c5_plain(universal_clauses: &[Vec<Lit>], budget_k: usize) -> Self {
        let taken: Vec<Vec<Lit>> = universal_clauses.iter().take(budget_k).cloned().collect();
        let count = taken.len();
        Self {
            expanded_transfer_clauses: taken,
            num_stored_units_or_reps: count,
            online_orbit_mode: None,
        }
    }

    /// L6 equivariant Orbit Propagator: canonizes universal clauses under `offline_group`,
    /// stores at most `budget_k` (`None` = full orbit expansion) canonical orbit representatives,
    /// expands them via stabilizer quotient, and optionally expands online target nogoods under `online_group`.
    pub fn l6_orbit(
        universal_clauses: &[Vec<Lit>],
        b_size: usize,
        offline_group: GroupMode,
        budget_k: Option<usize>,
        online_group: Option<GroupMode>,
    ) -> Self {
        let mut seen_reps = BTreeSet::new();
        let mut ordered_reps = Vec::new();
        for c in universal_clauses {
            let rep = canonical_rep(c, b_size, offline_group);
            if seen_reps.insert(rep.clone()) {
                ordered_reps.push(rep);
            }
        }
        // Deterministic ordering: shorter clauses first, then larger orbit coverage, then lex.
        ordered_reps.sort_by(|a, b| {
            let oa = expand_orbit(a, b_size, offline_group).len();
            let ob = expand_orbit(b, b_size, offline_group).len();
            a.len()
                .cmp(&b.len())
                .then_with(|| ob.cmp(&oa))
                .then_with(|| a.cmp(b))
        });
        if let Some(k) = budget_k {
            ordered_reps.truncate(k);
        }
        let num_reps = ordered_reps.len();
        let mut expanded = BTreeSet::new();
        for rep in &ordered_reps {
            for img in expand_orbit(rep, b_size, offline_group) {
                expanded.insert(img);
            }
        }
        Self {
            expanded_transfer_clauses: expanded.into_iter().collect(),
            num_stored_units_or_reps: num_reps,
            online_orbit_mode: online_group,
        }
    }
}

#[derive(Clone, Debug)]
pub struct CdclSolveResult {
    pub is_sat: bool,
    pub witness: Option<(usize, usize, usize)>,
    pub conflicts: u64,
    pub decisions: u64,
    pub cdcl_watch_visits: u64,
    pub propagator_checks: u64,
    pub transferable_macaulay_fired: u64,
    pub online_orbit_fired: u64,
    pub semaev_leaf_evals: u64,
    pub semaev_fp_ops: u64,
    pub online_charged_ops: u64,
}

/// Self-contained 2-watched-literal 1-UIP CDCL SAT solver with custom propagator hook.
pub struct WatchedCdclSolver {
    n_vars: usize,
    b_size: usize,
    clauses: Vec<ArenaClause>,
    cnf_watches: Vec<Vec<usize>>,
    prop_watches: Vec<Vec<usize>>,
    assign: Vec<Option<bool>>,
    level: Vec<u32>,
    reason: Vec<Option<usize>>,
    phase: Vec<bool>,
    activity: Vec<f64>,
    var_inc: f64,
    trail: Vec<Lit>,
    trail_lim: Vec<usize>,
    qhead_prop: usize,
    qhead_cnf: usize,
    seen: Vec<bool>,
    known_online_reps: BTreeSet<Vec<Lit>>,
    unsat_at_init: bool,
    unit_init: Vec<(Lit, usize)>,
    // Counters
    conflicts: u64,
    decisions: u64,
    cdcl_watch_visits: u64,
    propagator_checks: u64,
    transferable_macaulay_fired: u64,
    online_orbit_fired: u64,
}

impl WatchedCdclSolver {
    pub fn new(b_size: usize, prop_setup: &PropagatorSetup) -> Self {
        let n_vars = 3 * b_size;
        let mut solver = Self {
            n_vars,
            b_size,
            clauses: Vec::new(),
            cnf_watches: vec![Vec::new(); 2 * n_vars],
            prop_watches: vec![Vec::new(); 2 * n_vars],
            assign: vec![None; n_vars],
            level: vec![0; n_vars],
            reason: vec![None; n_vars],
            // Default phase `true` explores candidate slot selections directly.
            phase: vec![true; n_vars],
            activity: vec![0.0; n_vars],
            var_inc: 1.0,
            trail: Vec::with_capacity(n_vars),
            trail_lim: Vec::new(),
            qhead_prop: 0,
            qhead_cnf: 0,
            seen: vec![false; n_vars],
            known_online_reps: BTreeSet::new(),
            unsat_at_init: false,
            unit_init: Vec::new(),
            conflicts: 0,
            decisions: 0,
            cdcl_watch_visits: 0,
            propagator_checks: 0,
            transferable_macaulay_fired: 0,
        online_orbit_fired: 0,
        };

        // Base CNF: 3 slot At-Least-One clauses `(z_{s,0} v ... v z_{s,B-1})`.
        for slot in 0..3 {
            let mut alo = Vec::with_capacity(b_size);
            for j in 0..b_size {
                alo.push(Lit::pos(indicator_var(slot, j, b_size)));
            }
            solver.add_initial_clause(alo, ClauseOrigin::BaseCnf);
        }

        // Install offline propagator clauses into the dedicated custom propagator watch lists.
        for c in &prop_setup.expanded_transfer_clauses {
            solver.add_initial_clause(c.clone(), ClauseOrigin::TransferMacaulay);
        }

        solver
    }

    fn add_initial_clause(&mut self, lits: Vec<Lit>, origin: ClauseOrigin) {
        let Some(norm) = normalize_clause(lits) else {
            return;
        };
        if norm.is_empty() {
            self.unsat_at_init = true;
            return;
        }
        let cid = self.clauses.len();
        let len = norm.len();
        let l0 = norm[0];
        let l1 = if len >= 2 { Some(norm[1]) } else { None };
        self.clauses.push(ArenaClause { lits: norm, origin });
        if let Some(second) = l1 {
            match origin {
                ClauseOrigin::TransferMacaulay | ClauseOrigin::OnlineOrbit => {
                    self.prop_watches[l0.not().code()].push(cid);
                    self.prop_watches[second.not().code()].push(cid);
                }
                _ => {
                    self.cnf_watches[l0.not().code()].push(cid);
                    self.cnf_watches[second.not().code()].push(cid);
                }
            }
        } else {
            self.unit_init.push((l0, cid));
        }
    }

    #[inline]
    fn current_level(&self) -> u32 {
        self.trail_lim.len() as u32
    }

    #[inline]
    fn lit_val(&self, lit: Lit) -> Option<bool> {
        self.assign[lit.var as usize].map(|v| if lit.pos { v } else { !v })
    }

    fn enqueue(&mut self, lit: Lit, reason: Option<usize>) -> bool {
        if let Some(cur) = self.lit_val(lit) {
            return cur;
        }
        let v = lit.var as usize;
        self.assign[v] = Some(lit.pos);
        self.level[v] = self.current_level();
        self.reason[v] = reason;
        self.phase[v] = lit.pos;
        self.trail.push(lit);
        true
    }

    fn backtrack_to(&mut self, target_level: u32) {
        let tl = target_level as usize;
        if self.trail_lim.len() <= tl {
            return;
        }
        let cut = self.trail_lim[tl];
        while self.trail.len() > cut {
            let lit = self.trail.pop().expect("nonempty trail");
            let v = lit.var as usize;
            self.assign[v] = None;
            self.reason[v] = None;
            self.level[v] = 0;
        }
        self.trail_lim.truncate(tl);
        self.qhead_prop = self.qhead_prop.min(cut);
        self.qhead_cnf = self.qhead_cnf.min(cut);
    }

    fn record_prop_firing(&mut self, origin: ClauseOrigin) {
        match origin {
            ClauseOrigin::TransferMacaulay => self.transferable_macaulay_fired += 1,
            ClauseOrigin::OnlineOrbit => self.online_orbit_fired += 1,
            _ => {}
        }
    }

    /// Runs custom Orbit/Macaulay propagator watches first, then standard CNF watches, to fixpoint.
    fn propagate_all(&mut self) -> Option<usize> {
        loop {
            if self.qhead_prop < self.trail.len() {
                let p = self.trail[self.qhead_prop];
                self.qhead_prop += 1;
                if let Some(conf) = self.propagate_watch_list(p, true) {
                    return Some(conf);
                }
                continue;
            }
            if self.qhead_cnf < self.trail.len() {
                let p = self.trail[self.qhead_cnf];
                self.qhead_cnf += 1;
                if let Some(conf) = self.propagate_watch_list(p, false) {
                    return Some(conf);
                }
                continue;
            }
            return None;
        }
    }

    fn propagate_watch_list(&mut self, falsified_watcher_neg: Lit, is_prop: bool) -> Option<usize> {
        let wcode = falsified_watcher_neg.code();
        let mut list = if is_prop {
            std::mem::take(&mut self.prop_watches[wcode])
        } else {
            std::mem::take(&mut self.cnf_watches[wcode])
        };

        let false_lit = falsified_watcher_neg.not();
        let mut i = 0usize;
        let mut conflict_cid: Option<usize> = None;

        while i < list.len() {
            let cid = list[i];
            if is_prop {
                self.propagator_checks += 1;
            } else {
                self.cdcl_watch_visits += 1;
            }

            let origin = self.clauses[cid].origin;
            if self.clauses[cid].lits[0] == false_lit {
                self.clauses[cid].lits.swap(0, 1);
            }
            debug_assert_eq!(self.clauses[cid].lits[1], false_lit);

            let first = self.clauses[cid].lits[0];
            if self.lit_val(first) == Some(true) {
                i += 1;
                continue;
            }

            // Look for replacement non-false literal in positions `2..len`.
            let clen = self.clauses[cid].lits.len();
            let mut found_replacement = None;
            for k in 2..clen {
                let cand = self.clauses[cid].lits[k];
                if self.lit_val(cand) != Some(false) {
                    found_replacement = Some(k);
                    break;
                }
            }

            if let Some(k) = found_replacement {
                let new_watch = self.clauses[cid].lits[k];
                self.clauses[cid].lits.swap(1, k);
                list.swap_remove(i);
                if is_prop {
                    self.prop_watches[new_watch.not().code()].push(cid);
                } else {
                    self.cnf_watches[new_watch.not().code()].push(cid);
                }
                continue;
            }

            // No replacement: clause is either unit (`first` unassigned) or conflicting (`first` false).
            i += 1;
            if self.lit_val(first) == Some(false) {
                if is_prop {
                    self.record_prop_firing(origin);
                }
                conflict_cid = Some(cid);
                break;
            } else {
                if is_prop {
                    self.record_prop_firing(origin);
                }
                let ok = self.enqueue(first, Some(cid));
                debug_assert!(ok);
            }
        }

        if is_prop {
            self.prop_watches[wcode].extend(list);
        } else {
            self.cnf_watches[wcode].extend(list);
        }
        conflict_cid
    }

    fn bump_var(&mut self, var: u16) {
        let v = var as usize;
        self.activity[v] += self.var_inc;
        if self.activity[v] > 1e100 {
            for a in &mut self.activity {
                *a *= 1e-100;
            }
            self.var_inc *= 1e-100;
        }
    }

    fn decay_activities(&mut self) {
        self.var_inc /= 0.95;
    }

    /// Standard 1-UIP conflict analysis returning `(learnt_clause, backtrack_level)`.
    fn analyze_1uip(&mut self, mut conflict_cid: usize) -> (Vec<Lit>, u32) {
        let dl = self.current_level();
        debug_assert!(dl > 0);
        self.seen.fill(false);

        let mut learnt = vec![Lit::pos(0)]; // placeholder for asserting 1-UIP literal
        let mut path_c = 0usize;
        let mut p_opt: Option<Lit> = None;
        let mut trail_idx = self.trail.len();

        loop {
            let cl_lits = self.clauses[conflict_cid].lits.clone();
            for &q in &cl_lits {
                if Some(q) == p_opt {
                    continue;
                }
                let v = q.var as usize;
                let lvl = self.level[v];
                if !self.seen[v] && lvl > 0 {
                    self.seen[v] = true;
                    self.bump_var(q.var);
                    if lvl == dl {
                        path_c += 1;
                    } else {
                        learnt.push(q);
                    }
                }
            }

            let uip_var_lit = loop {
                trail_idx -= 1;
                let tlit = self.trail[trail_idx];
                if self.seen[tlit.var as usize] {
                    break tlit;
                }
            };
            self.seen[uip_var_lit.var as usize] = false;
            path_c -= 1;
            if path_c == 0 {
                learnt[0] = uip_var_lit.not();
                break;
            }
            p_opt = Some(uip_var_lit);
            conflict_cid = self.reason[uip_var_lit.var as usize]
                .expect("non-UIP trail variable at current level must have reason clause");
        }

        self.seen.fill(false);
        self.decay_activities();

        let bt_level = if learnt.len() == 1 {
            0
        } else {
            let mut max_idx = 1usize;
            let mut max_lvl = self.level[learnt[1].var as usize];
            for (idx, &lit) in learnt.iter().enumerate().skip(2) {
                let l = self.level[lit.var as usize];
                if l > max_lvl {
                    max_lvl = l;
                    max_idx = idx;
                }
            }
            learnt.swap(1, max_idx);
            max_lvl
        };

        (learnt, bt_level)
    }

    /// Dynamically attaches a newly learned or online-orbit clause at current trail state,
    /// returning `Err(Some(cid))` if conflicting, `Err(None)` if empty/UNSAT at level 0, or `Ok(())`.
    fn attach_dynamic_clause(
        &mut self,
        mut lits: Vec<Lit>,
        origin: ClauseOrigin,
        is_prop: bool,
    ) -> Result<(), Option<usize>> {
        if lits.is_empty() {
            return Err(None);
        }
        if lits.len() == 1 {
            let u = lits[0];
            self.backtrack_to(0);
            let cid = self.clauses.len();
            self.clauses.push(ArenaClause { lits, origin });
            if !self.enqueue(u, Some(cid)) {
                return Err(None);
            }
            return Ok(());
        }

        // Order literals so non-false come first, then false sorted by descending decision level.
        lits.sort_by(|&a, &b| {
            let rank = |lit: Lit| -> (u8, u32) {
                match self.lit_val(lit) {
                    Some(true) => (0, u32::MAX),
                    None => (1, u32::MAX),
                    Some(false) => (2, u32::MAX - self.level[lit.var as usize]),
                }
            };
            rank(a).cmp(&rank(b))
        });

        let l0 = lits[0];
        let l1 = lits[1];
        let cid = self.clauses.len();
        self.clauses.push(ArenaClause {
            lits,
            origin,
        });
        if is_prop {
            self.prop_watches[l0.not().code()].push(cid);
            self.prop_watches[l1.not().code()].push(cid);
        } else {
            self.cnf_watches[l0.not().code()].push(cid);
            self.cnf_watches[l1.not().code()].push(cid);
        }

        match (self.lit_val(l0), self.lit_val(l1)) {
            (Some(false), Some(false)) => {
                // Conflict at `max_lvl = level[l0.var]`.
                let max_lvl = self.level[l0.var as usize];
                if max_lvl == 0 {
                    return Err(None);
                }
                if self.current_level() > max_lvl {
                    self.backtrack_to(max_lvl);
                }
                if is_prop {
                    self.record_prop_firing(origin);
                }
                Err(Some(cid))
            }
            (None, Some(false)) => {
                // Asserting at `bt_lvl = level[l1.var]`.
                let bt_lvl = self.level[l1.var as usize];
                if self.current_level() > bt_lvl {
                    self.backtrack_to(bt_lvl);
                }
                if is_prop {
                    self.record_prop_firing(origin);
                }
                let ok = self.enqueue(l0, Some(cid));
                debug_assert!(ok);
                Ok(())
            }
            _ => Ok(()),
        }
    }

    fn pick_branch_lit(&self) -> Option<Lit> {
        // Prefer slots that do not yet have a `true` indicator so theory leaves fire early,
        // breaking ties by VSIDS activity then variable index.
        let mut slot_has_true = [false; 3];
        for (slot, has_t) in slot_has_true.iter_mut().enumerate() {
            for j in 0..self.b_size {
                if self.assign[indicator_var(slot, j, self.b_size) as usize] == Some(true) {
                    *has_t = true;
                    break;
                }
            }
        }

        let mut best_var: Option<usize> = None;
        let mut best_score = (-1i32, -1.0f64);

        for v in 0..self.n_vars {
            if self.assign[v].is_none() {
                let slot = v / self.b_size;
                let priority = if !slot_has_true[slot] { 1 } else { 0 };
                let act = self.activity[v];
                if best_var.is_none()
                    || priority > best_score.0
                    || (priority == best_score.0 && act > best_score.1)
                {
                    best_var = Some(v);
                    best_score = (priority, act);
                }
            }
        }

        best_var.map(|v| {
            let slot = v / self.b_size;
            let pol = if slot_has_true[slot] {
                false
            } else {
                self.phase[v]
            };
            Lit {
                var: v as u16,
                pos: pol,
            }
        })
    }

    fn handle_conflict_chain(
        &mut self,
        mut conflict_cid: usize,
        online_group: Option<GroupMode>,
        extra_orbit_seeds: Vec<Vec<Lit>>,
    ) -> bool {
        let mut pending_orbit_seeds = extra_orbit_seeds;
        loop {
            self.conflicts += 1;
            // Ensure at least one literal of conflict_cid sits at current decision level.
            let max_lvl = self.clauses[conflict_cid]
                .lits
                .iter()
                .map(|l| self.level[l.var as usize])
                .max()
                .unwrap_or(0);
            if max_lvl == 0 {
                return false;
            }
            if self.current_level() > max_lvl {
                self.backtrack_to(max_lvl);
            }

            let (learnt, bt_lvl) = self.analyze_1uip(conflict_cid);
            self.backtrack_to(bt_lvl);

            let assert_lit = learnt[0];
            let lcid = self.clauses.len();
            let llen = learnt.len();
            self.clauses.push(ArenaClause {
                lits: learnt,
                origin: ClauseOrigin::LearnedCdcl,
            });
            if llen >= 2 {
                let w0 = self.clauses[lcid].lits[0].not().code();
                let w1 = self.clauses[lcid].lits[1].not().code();
                self.cnf_watches[w0].push(lcid);
                self.cnf_watches[w1].push(lcid);
            }
            if !self.enqueue(assert_lit, Some(lcid)) {
                return false;
            }

            // If online G-orbit propagation is enabled, expand any new 3-slot theory conflict seeds.
            let mut next_conflict: Option<usize> = None;
            if let Some(gm) = online_group {
                let seeds = std::mem::take(&mut pending_orbit_seeds);
                for seed in seeds {
                    let rep = canonical_rep(&seed, self.b_size, gm);
                    if self.known_online_reps.insert(rep.clone()) {
                        for img in expand_orbit(&rep, self.b_size, gm) {
                            if img == seed {
                                continue;
                            }
                            if let Err(err_cid) =
                                self.attach_dynamic_clause(img, ClauseOrigin::OnlineOrbit, true)
                            {
                                match err_cid {
                                    None => return false,
                                    Some(ccid) => {
                                        next_conflict = Some(ccid);
                                        break;
                                    }
                                }
                            }
                        }
                    }
                    if next_conflict.is_some() {
                        break;
                    }
                }
            }

            if let Some(ccid) = next_conflict {
                conflict_cid = ccid;
                continue;
            }
            return true;
        }
    }

    pub fn solve<T: TheoryOracle>(
        mut self,
        theory: &mut T,
        prop_setup: &PropagatorSetup,
    ) -> CdclSolveResult {
        if self.unsat_at_init {
            return self.finish(false, None, theory);
        }
        let init_units = std::mem::take(&mut self.unit_init);
        for (u, cid) in init_units {
            if !self.enqueue(u, Some(cid)) {
                return self.finish(false, None, theory);
            }
        }

        loop {
            if let Some(conf_cid) = self.propagate_all() {
                if !self.handle_conflict_chain(conf_cid, prop_setup.online_orbit_mode, Vec::new()) {
                    return self.finish(false, None, theory);
                }
                continue;
            }

            // Check lazy theory oracle at BCP fixpoint.
            if let TheoryStatus::Conflict(raw_lits) = theory.check(&self.assign, self.b_size) {
                let norm = normalize_clause(raw_lits).expect("theory conflict non-tautological");
                let is_three_slot_nogood = norm.len() == 3
                    && norm.iter().all(|l| !l.pos)
                    && (norm[0].var as usize / self.b_size) != (norm[1].var as usize / self.b_size)
                    && (norm[1].var as usize / self.b_size) != (norm[2].var as usize / self.b_size)
                    && (norm[0].var as usize / self.b_size) != (norm[2].var as usize / self.b_size);
                let seeds = if is_three_slot_nogood {
                    vec![norm.clone()]
                } else {
                    Vec::new()
                };

                match self.attach_dynamic_clause(norm, ClauseOrigin::TheoryConflict, false) {
                    Err(None) => return self.finish(false, None, theory),
                    Err(Some(tcid)) => {
                        if !self.handle_conflict_chain(tcid, prop_setup.online_orbit_mode, seeds) {
                            return self.finish(false, None, theory);
                        }
                        continue;
                    }
                    Ok(()) => {
                        // Attached as unit assertion; still install online orbit siblings if applicable.
                        if let Some(gm) = prop_setup.online_orbit_mode {
                            for seed in seeds {
                                let rep = canonical_rep(&seed, self.b_size, gm);
                                if self.known_online_reps.insert(rep.clone()) {
                                    for img in expand_orbit(&rep, self.b_size, gm) {
                                        if img == seed {
                                            continue;
                                        }
                                        if let Err(err_cid) = self.attach_dynamic_clause(
                                            img,
                                            ClauseOrigin::OnlineOrbit,
                                            true,
                                        ) {
                                            match err_cid {
                                                None => return self.finish(false, None, theory),
                                                Some(ccid) => {
                                                    if !self.handle_conflict_chain(
                                                        ccid,
                                                        prop_setup.online_orbit_mode,
                                                        Vec::new(),
                                                    ) {
                                                        return self.finish(false, None, theory);
                                                    }
                                                    break;
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                        continue;
                    }
                }
            }

            // Pick next unassigned variable.
            let Some(next_lit) = self.pick_branch_lit() else {
                // Total assignment satisfied both CNF and TheoryOracle!
                let mut witness = [0usize; 3];
                for (slot, w_slot) in witness.iter_mut().enumerate() {
                    let mut count_true = 0usize;
                    for j in 0..self.b_size {
                        if self.assign[indicator_var(slot, j, self.b_size) as usize] == Some(true) {
                            *w_slot = j;
                            count_true += 1;
                        }
                    }
                    assert_eq!(count_true, 1, "each slot must have unique true indicator");
                }
                return self.finish(true, Some((witness[0], witness[1], witness[2])), theory);
            };

            self.decisions += 1;
            self.trail_lim.push(self.trail.len());
            let ok = self.enqueue(next_lit, None);
            debug_assert!(ok);
        }
    }

    fn finish<T: TheoryOracle>(
        self,
        is_sat: bool,
        witness: Option<(usize, usize, usize)>,
        theory: &T,
    ) -> CdclSolveResult {
        let leaf_evals = theory.leaf_evals();
        let fp_ops = theory.fp_ops();
        let online_charged_ops = fp_ops + self.cdcl_watch_visits + self.propagator_checks;
        CdclSolveResult {
            is_sat,
            witness,
            conflicts: self.conflicts,
            decisions: self.decisions,
            cdcl_watch_visits: self.cdcl_watch_visits,
            propagator_checks: self.propagator_checks,
            transferable_macaulay_fired: self.transferable_macaulay_fired,
            online_orbit_fired: self.online_orbit_fired,
            semaev_leaf_evals: leaf_evals,
            semaev_fp_ops: fp_ops,
            online_charged_ops,
        }
    }
}

/// Exports the exact explicit DIMACS CNF for a prime-field `m = 3` Semaev instance
/// (plus any transferred Macaulay clauses) and cross-checks SAT/UNSAT via `/usr/bin/cadical`.
pub fn crosscheck_with_cadical(
    curve: &Curve,
    fb: &FactorBase,
    x_r: u64,
    extra_clauses: &[Vec<Lit>],
    tag_id: u64,
) -> (bool, Option<(usize, usize, usize)>) {
    let b = fb.xs.len();
    let n_vars = 3 * b;
    let mut clauses: Vec<Vec<Lit>> = Vec::new();

    // ALO + AMO
    for slot in 0..3 {
        let mut alo = Vec::with_capacity(b);
        for j in 0..b {
            alo.push(Lit::pos(indicator_var(slot, j, b)));
            for k in (j + 1)..b {
                clauses.push(vec![
                    Lit::neg(indicator_var(slot, j, b)),
                    Lit::neg(indicator_var(slot, k, b)),
                ]);
            }
        }
        clauses.push(alo);
    }

    // Exact Semaev 3-slot forbidden triples
    let mut dummy = FpCounter::default();
    for i0 in 0..b {
        for i1 in 0..b {
            for i2 in 0..b {
                if curve.semaev4_eval(fb.xs[i0], fb.xs[i1], fb.xs[i2], x_r, &mut dummy) != 0 {
                    clauses.push(vec![
                        Lit::neg(indicator_var(0, i0, b)),
                        Lit::neg(indicator_var(1, i1, b)),
                        Lit::neg(indicator_var(2, i2, b)),
                    ]);
                }
            }
        }
    }

    for ec in extra_clauses {
        clauses.push(ec.clone());
    }

    let tmp_path = std::env::temp_dir().join(format!(
        "l6_orbit_cadical_{}_{}.cnf",
        std::process::id(),
        tag_id
    ));
    {
        let mut f = fs::File::create(&tmp_path).expect("create temp cnf");
        writeln!(f, "p cnf {} {}", n_vars, clauses.len()).expect("write header");
        for c in &clauses {
            for &l in c {
                write!(f, "{} ", l.dimacs()).expect("write lit");
            }
            writeln!(f, "0").expect("write eol");
        }
    }

    let output = Command::new("/usr/bin/cadical")
        .arg("-q")
        .arg(&tmp_path)
        .output()
        .expect("execute /usr/bin/cadical");
    let _ = fs::remove_file(&tmp_path);

    let code = output.status.code().unwrap_or(-1);
    assert!(
        code == 10 || code == 20,
        "unexpected cadical exit code {code}"
    );
    if code == 20 {
        return (false, None);
    }

    let stdout = String::from_utf8_lossy(&output.stdout);
    let mut true_vars = vec![false; n_vars + 1];
    for line in stdout.lines() {
        if let Some(rest) = line.strip_prefix("v ") {
            for tok in rest.split_whitespace() {
                if let Ok(val) = tok.parse::<i32>() {
                    if val > 0 && (val as usize) <= n_vars {
                        true_vars[val as usize] = true;
                    }
                }
            }
        }
    }
    let mut witness = [0usize; 3];
    for (slot, w_slot) in witness.iter_mut().enumerate() {
        for j in 0..b {
            let v1 = indicator_var(slot, j, b) as usize + 1;
            if true_vars[v1] {
                *w_slot = j;
            }
        }
    }
    (true, Some((witness[0], witness[1], witness[2])))
}
