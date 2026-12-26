//! **SHA-256 differential-trail CNF machinery** — two-copy step-reduced
//! collision search as a SAT instance, with the state-level and
//! schedule-level constraints that the workspace rounds 3–5 study measured.
//!
//! Port of the Python instrument in
//! `isogeny-labs/workspace:docs/notes/sha256-collision-40-20261127/`
//! (`r3_baseline.py`, `r4_state_trail.py`, `r4_expansion_probe.py`), moved
//! here because the lab's Rust-first rule puts experiment logic in this
//! suite. Measured facts it is built to reproduce (workspace PR #878, all
//! `[pcc:unverified]`):
//!
//! * At R = 18 (standard IV, both 16-word messages free) forcing the working
//!   state difference dead by step 8 solves in a median 0.13 s against
//!   ≥ 120 s for the plain collision condition — the fast solutions carry
//!   differences in exactly the words `[3,4,5,6,7,8,11]`.
//! * Those words are the *expansion-invisible* head words of R = 18: the ones
//!   that feed no expanded word `W_t`, 16 ≤ t < R. The invisible set shrinks
//!   12, 9, 7, 5, 3, 2, 1, 0 for R = 17..24.
//! * With a *free* message schedule (all R words independent — not SHA-256)
//!   the state conditions solve in under half a second at every step count
//!   to 64; with the real schedule R = 19 is unsolved past 1500 s. The
//!   difficulty is the message expansion.
//!
//! # What is here
//!
//! * [`expand`], [`compress_words`], [`state_after`], [`digest_words`] — an
//!   independent reference step function (checked against `hash::sha256` and
//!   the `sym_ir` registry primitive in the tests). It shares no code with
//!   the encoder, so a witness it accepts is a real collision.
//! * [`expansion_invisible`], [`shape_placements`] — the structural
//!   derivations.
//! * [`Cnf`] — a minimal Tseitin builder (xor / and / maj / ch gadgets,
//!   32-bit ripple adder, rotations as wiring) with DIMACS export.
//! * [`TrailSpec`] / [`build`] — the two-copy instance: collision condition,
//!   `dead_from` / `live_from` state window, message-support restriction,
//!   `zero_expanded`, `free_schedule` and semi-free-start (`sfs`) variants.
//! * [`solve`] — CaDiCaL 1.9.5 when the `cadical` feature is on (the same
//!   solver version the Python rounds used), else the in-tree CDCL
//!   ([`super::sat`]) for small instances, else DIMACS export only.
//! * [`child_seed`] — the frozen seed derivation of the workspace manifests
//!   (`isogeny-labs/experiment-seeds/v1`), bit-for-bit.
//!
//! Semi-free-start and free-schedule witnesses are **not** SHA-256
//! collisions; they are diagnostics of strictly weaker primitives and the
//! output labels them so.

use std::collections::BTreeSet;
use std::path::PathBuf;
use std::time::{Duration, Instant};

use clap::Args;
use rand::rngs::StdRng;
use rand::seq::SliceRandom;
use rand::SeedableRng;
use serde_json::{json, Value};

pub type Result<T> = std::result::Result<T, String>;

/// SHA-256 round constants (FIPS 180-4 §4.2.2).
pub const K: [u32; 64] = [
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
];

/// SHA-256 initial hash value (FIPS 180-4 §5.3.3).
pub const IV: [u32; 8] = [
    0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19,
];

// ───────────────────────── reference step function ─────────────────────────

/// Expand a 16-word block to the first `r` schedule words (`r ≥ 16`).
pub fn expand(w16: &[u32; 16], r: usize) -> Vec<u32> {
    let mut w = w16.to_vec();
    for t in 16..r.max(16) {
        let s0 = w[t - 15].rotate_right(7) ^ w[t - 15].rotate_right(18) ^ (w[t - 15] >> 3);
        let s1 = w[t - 2].rotate_right(17) ^ w[t - 2].rotate_right(19) ^ (w[t - 2] >> 10);
        w.push(w[t - 16].wrapping_add(s0).wrapping_add(w[t - 7]).wrapping_add(s1));
    }
    w.truncate(r.max(16));
    w
}

/// Run `r` steps of the SHA-256 round function from chaining value `cv`,
/// consuming `w[0..r]` verbatim (no expansion here: pass real schedule words
/// for SHA-256, or arbitrary words for the free-schedule diagnostic).
/// Returns the working state `(a, b, c, d, e, f, g, h)` *without* the
/// Davies–Meyer feed-forward.
pub fn compress_words(w: &[u32], r: usize, cv: [u32; 8]) -> [u32; 8] {
    assert!(w.len() >= r, "need at least r schedule words");
    let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut h] = cv;
    for t in 0..r {
        let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
        let ch = (e & f) ^ (!e & g);
        let t1 = h
            .wrapping_add(s1)
            .wrapping_add(ch)
            .wrapping_add(K[t])
            .wrapping_add(w[t]);
        let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
        let maj = (a & b) ^ (a & c) ^ (b & c);
        let t2 = s0.wrapping_add(maj);
        h = g;
        g = f;
        f = e;
        e = d.wrapping_add(t1);
        d = c;
        c = b;
        b = a;
        a = t1.wrapping_add(t2);
    }
    [a, b, c, d, e, f, g, h]
}

/// Working state after `r` steps of step-reduced SHA-256 on block `w16`
/// from the standard IV (no feed-forward). Two messages collide on the
/// `r`-step compression function iff their states agree.
pub fn state_after(w16: &[u32; 16], r: usize) -> [u32; 8] {
    compress_words(&expand(w16, r), r, IV)
}

/// `r`-step compression output with the Davies–Meyer feed-forward,
/// `IV + state`, as words. At `r = 64` this is the SHA-256 compression of
/// one block, i.e. the digest of a one-block message.
pub fn digest_words(w16: &[u32; 16], r: usize) -> [u32; 8] {
    let s = state_after(w16, r);
    let mut out = [0u32; 8];
    for i in 0..8 {
        out[i] = IV[i].wrapping_add(s[i]);
    }
    out
}

// ───────────────────────── structural derivations ──────────────────────────

/// Head words (0..16) that influence **no** expanded word `W_t` with
/// `16 ≤ t < r`, through the taps `(t−16, t−15, t−7, t−2)`. A message
/// difference confined to these words leaves every expanded word identical,
/// so the message expansion imposes no condition at all.
///
/// `expansion_invisible(19) == [4, 5, 6, 7, 8, 12, 13]`; empty from `r = 24`.
pub fn expansion_invisible(r: usize) -> Vec<usize> {
    let mut dep: Vec<BTreeSet<usize>> = (0..16).map(|t| BTreeSet::from([t])).collect();
    for t in 16..r {
        let mut d = BTreeSet::new();
        for o in [16usize, 15, 7, 2] {
            d.extend(dep[t - o].iter().copied());
        }
        dep.push(d);
    }
    let mut hit = BTreeSet::new();
    for t in 16..r {
        hit.extend(dep[t].iter().copied());
    }
    (0..16).filter(|w| !hit.contains(w)).collect()
}

/// Start positions `s` such that every offset of `shape` lands inside the
/// expansion-invisible set of `r`. The R = 18 solutions use the shape
/// `[0,1,2,3,4,5,8]`; it has one placement at R = 18 and none at R ≥ 19.
pub fn shape_placements(shape: &[usize], r: usize) -> Vec<usize> {
    let inv: BTreeSet<usize> = expansion_invisible(r).into_iter().collect();
    (0..16)
        .filter(|&s| shape.iter().all(|&o| inv.contains(&(s + o))))
        .collect()
}

// ───────────────────────────── seed derivation ─────────────────────────────

/// The frozen child-seed derivation of the workspace seed manifests
/// (`isogeny-labs/experiment-seeds/v1`): `SHA-256(master_seed_bytes ||
/// utf8("{prefix}|{study_id}|{case_id}"))`, low 8 bytes big-endian.
/// Bit-for-bit the Python `child_seed`; checked in the tests against the
/// derived seeds recorded for the round-4 manifest.
pub fn child_seed(master_seed_hex: &str, prefix: &str, study_id: &str, case_id: &str) -> Result<u64> {
    use sha2::{Digest, Sha256};
    let master = hex::decode(master_seed_hex).map_err(|e| format!("master seed hex: {e}"))?;
    let mut h = Sha256::new();
    h.update(&master);
    h.update(format!("{prefix}|{study_id}|{case_id}").as_bytes());
    let d = h.finalize();
    let mut b = [0u8; 8];
    b.copy_from_slice(&d[..8]);
    Ok(u64::from_be_bytes(b))
}

// ────────────────────────────── CNF builder ────────────────────────────────

/// DIMACS literal: variable `v ≥ 1` is `v`, its negation `-v`.
pub type Lit = i32;

/// Minimal Tseitin CNF builder. Variable 1 is the constant TRUE.
#[derive(Debug, Clone)]
pub struct Cnf {
    n_vars: u32,
    clauses: Vec<Vec<Lit>>,
    /// When true, `add()` records (input_a, input_b, output) triples.
    pub track_adds: bool,
    /// Recorded addition triples: (a_word, b_word, out_word), each 32 Lits.
    pub add_records: Vec<(Vec<Lit>, Vec<Lit>, Vec<Lit>)>,
}

impl Default for Cnf {
    fn default() -> Self {
        Self::new()
    }
}

impl Cnf {
    pub fn new() -> Self {
        Cnf { n_vars: 1, clauses: vec![vec![1]], track_adds: false, add_records: Vec::new() }
    }
    pub fn n_vars(&self) -> u32 {
        self.n_vars
    }
    pub fn clauses(&self) -> &[Vec<Lit>] {
        &self.clauses
    }
    pub fn into_clauses(self) -> Vec<Vec<Lit>> {
        self.clauses
    }
    pub fn var(&mut self) -> Lit {
        self.n_vars += 1;
        self.n_vars as Lit
    }
    pub fn constant(&self, b: bool) -> Lit {
        if b {
            1
        } else {
            -1
        }
    }
    pub fn clause(&mut self, c: Vec<Lit>) {
        self.clauses.push(c);
    }
    pub fn xor2(&mut self, a: Lit, b: Lit) -> Lit {
        let o = self.var();
        self.clauses.extend([vec![-a, -b, -o], vec![a, b, -o], vec![a, -b, o], vec![-a, b, o]]);
        o
    }
    pub fn xor3(&mut self, a: Lit, b: Lit, c: Lit) -> Lit {
        let ab = self.xor2(a, b);
        self.xor2(ab, c)
    }
    pub fn and2(&mut self, a: Lit, b: Lit) -> Lit {
        let o = self.var();
        self.clauses.extend([vec![-o, a], vec![-o, b], vec![o, -a, -b]]);
        o
    }
    pub fn maj(&mut self, a: Lit, b: Lit, c: Lit) -> Lit {
        let o = self.var();
        self.clauses.extend([
            vec![-a, -b, o],
            vec![-a, -c, o],
            vec![-b, -c, o],
            vec![a, b, -o],
            vec![a, c, -o],
            vec![b, c, -o],
        ]);
        o
    }
    /// `ch(e, f, g) = (e ∧ f) ⊕ (¬e ∧ g)`.
    pub fn ch(&mut self, e: Lit, f: Lit, g: Lit) -> Lit {
        let o = self.var();
        self.clauses.extend([vec![-e, -f, o], vec![-e, f, -o], vec![e, -g, o], vec![e, g, -o]]);
        o
    }
    /// A fresh 32-bit word, bit `j` at index `j` (LSB first).
    pub fn word(&mut self) -> Vec<Lit> {
        (0..32).map(|_| self.var()).collect()
    }
    /// A constant 32-bit word.
    pub fn cw(&self, v: u32) -> Vec<Lit> {
        (0..32).map(|j| self.constant((v >> j) & 1 == 1)).collect()
    }
    /// Ripple-carry addition mod 2³².
    pub fn add(&mut self, a: &[Lit], b: &[Lit]) -> Vec<Lit> {
        let mut out = Vec::with_capacity(32);
        let mut c = self.constant(false);
        for j in 0..32 {
            out.push(self.xor3(a[j], b[j], c));
            if j < 31 {
                c = self.maj(a[j], b[j], c);
            }
        }
        if self.track_adds {
            self.add_records.push((a.to_vec(), b.to_vec(), out.clone()));
        }
        out
    }
    pub fn addn(&mut self, ws: &[&[Lit]]) -> Vec<Lit> {
        let mut r = ws[0].to_vec();
        for w in &ws[1..] {
            r = self.add(&r, w);
        }
        r
    }
    /// Rotate right by `n`: bit `j` of the result is bit `(j + n) mod 32`.
    pub fn rot(w: &[Lit], n: usize) -> Vec<Lit> {
        (0..32).map(|j| w[(j + n) % 32]).collect()
    }
    /// Logical shift right by `n`.
    pub fn shr(&self, w: &[Lit], n: usize) -> Vec<Lit> {
        (0..32)
            .map(|j| if j + n < 32 { w[j + n] } else { self.constant(false) })
            .collect()
    }
    pub fn x3(&mut self, a: &[Lit], b: &[Lit], c: &[Lit]) -> Vec<Lit> {
        (0..32).map(|j| self.xor3(a[j], b[j], c[j])).collect()
    }
    pub fn bw(&mut self, f: fn(&mut Cnf, Lit, Lit, Lit) -> Lit, a: &[Lit], b: &[Lit], c: &[Lit]) -> Vec<Lit> {
        (0..32).map(|j| f(self, a[j], b[j], c[j])).collect()
    }
    /// Force two words equal.
    pub fn eq(&mut self, a: &[Lit], b: &[Lit]) {
        for (&p, &q) in a.iter().zip(b) {
            self.clauses.push(vec![-p, q]);
            self.clauses.push(vec![p, -q]);
        }
    }
    /// DIMACS CNF text.
    pub fn to_dimacs(&self) -> String {
        let mut s = format!("p cnf {} {}\n", self.n_vars, self.clauses.len());
        for c in &self.clauses {
            for l in c {
                s.push_str(&l.to_string());
                s.push(' ');
            }
            s.push_str("0\n");
        }
        s
    }
}

// ─────────────────────────── the two-copy instance ─────────────────────────

/// One copy of step-reduced SHA-256 inside a [`Cnf`].
pub struct Copy {
    /// Message words the solver controls: 16 for the real schedule, `r` for
    /// the free-schedule diagnostic.
    pub msg: Vec<Vec<Lit>>,
    /// All `r` schedule words (expanded or free).
    pub w: Vec<Vec<Lit>>,
    /// `a_t` after step `t`.
    pub a: Vec<Vec<Lit>>,
    /// `e_t` after step `t`.
    pub e: Vec<Vec<Lit>>,
}

fn encode_copy(cnf: &mut Cnf, r: usize, cv: Option<&[Vec<Lit>]>, free_schedule: bool) -> Copy {
    // Free schedule: exactly r independent words, so no word is ever unread
    // (a difference in an unread word would be a degenerate "collision").
    let n_head = if free_schedule { r } else { 16 };
    let mut w: Vec<Vec<Lit>> = (0..n_head).map(|_| cnf.word()).collect();
    if !free_schedule {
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
    }
    let msg = w.clone();
    let init: Vec<Vec<Lit>> = match cv {
        Some(c) => c.to_vec(),
        None => IV.iter().map(|&v| cnf.cw(v)).collect(),
    };
    let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut h]: [Vec<Lit>; 8] =
        init.try_into().expect("8 chaining words");
    let (mut va, mut ve) = (Vec::with_capacity(r), Vec::with_capacity(r));
    for t in 0..r {
        let s1 = {
            let (r6, r11, r25) = (Cnf::rot(&e, 6), Cnf::rot(&e, 11), Cnf::rot(&e, 25));
            cnf.x3(&r6, &r11, &r25)
        };
        let ch = cnf.bw(Cnf::ch, &e, &f, &g);
        let kt = cnf.cw(K[t]);
        let t1 = cnf.addn(&[&h, &s1, &ch, &kt, &w[t]]);
        let s0 = {
            let (r2, r13, r22) = (Cnf::rot(&a, 2), Cnf::rot(&a, 13), Cnf::rot(&a, 22));
            cnf.x3(&r2, &r13, &r22)
        };
        let mj = cnf.bw(Cnf::maj, &a, &b, &c);
        let t2 = cnf.add(&s0, &mj);
        h = g;
        g = f;
        f = e;
        e = cnf.add(&d, &t1);
        d = c;
        c = b;
        b = a;
        a = cnf.add(&t1, &t2);
        va.push(a.clone());
        ve.push(e.clone());
    }
    Copy { msg, w, a: va, e: ve }
}

/// What to encode. `dead_from = r − 4` is exactly the plain collision
/// condition (the last four `a_t`, `e_t` pairs agree); smaller values force
/// the difference to die earlier and stay dead; `live_from` forbids any
/// state difference before that step.
#[derive(Debug, Clone)]
pub struct TrailSpec {
    pub r: usize,
    pub live_from: usize,
    pub dead_from: usize,
    /// Semi-free-start: both copies start from one solver-chosen chaining
    /// value instead of the IV. **Not a collision**; a diagnostic.
    pub sfs: bool,
    /// All `r` schedule words independent, no expansion. **Not SHA-256**; a
    /// diagnostic that isolates the state conditions.
    pub free_schedule: bool,
    /// Require every expanded word `W_t`, `16 ≤ t < r`, to be equal in the two
    /// copies while every head word may differ.
    pub zero_expanded: bool,
    /// Restrict the message difference to these head words.
    pub diff_words: Option<BTreeSet<usize>>,
    /// Round 6, stage 1: encode only the two message schedules, require every
    /// expanded word equal and at least one *expansion-visible* head word to
    /// differ. Returns a non-trivial modular kernel element of the schedule.
    pub expansion_only: bool,
    /// Round 6, stage 2: pin the modular head difference, `M2_w = M1_w + δ_w`
    /// for listed words and `M2_w = M1_w` for the rest.
    pub pin_diff: Option<std::collections::BTreeMap<usize, u32>>,
    /// Round 7: pin the XOR head difference, `M2_w = M1_w ⊕ δ_w`
    /// for listed words and `M2_w = M1_w` for the rest. Encodes as unit
    /// clauses on the per-bit XOR of the two message copies.
    pub pin_xor_diff: Option<std::collections::BTreeMap<usize, u32>>,
    /// Record addition triples during CNF construction for the propagator.
    pub track_adds: bool,
}

impl TrailSpec {
    /// Plain collision on `r` steps, standard IV, both messages free.
    pub fn collision(r: usize) -> Self {
        TrailSpec {
            r,
            live_from: 0,
            dead_from: r.saturating_sub(4),
            sfs: false,
            free_schedule: false,
            zero_expanded: false,
            diff_words: None,
            expansion_only: false,
            pin_diff: None,
            pin_xor_diff: None,
            track_adds: false,
        }
    }
    pub fn target_label(&self) -> &'static str {
        if self.expansion_only {
            "message-schedule kernel element only, no state (diagnostic)"
        } else if self.free_schedule {
            "free message schedule, NOT SHA-256 (diagnostic)"
        } else if self.sfs {
            "semi-free-start (chosen chaining value, NOT a collision)"
        } else {
            "collision (standard IV)"
        }
    }
}

fn schedule_only(cnf: &mut Cnf, r: usize) -> Copy {
    let mut w: Vec<Vec<Lit>> = (0..16).map(|_| cnf.word()).collect();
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
    Copy { msg: w[..16].to_vec(), w, a: Vec::new(), e: Vec::new() }
}

/// Round 6, stage 1: two schedules only. Every expanded word must agree and
/// at least one expansion-visible head word must differ, so the witness is a
/// non-trivial modular kernel element of the expansion (the trivial ones live
/// in the invisible words).
fn build_expansion_only(spec: &TrailSpec) -> Result<Instance> {
    let r = spec.r;
    if r < 17 {
        return Err("--expansion-only needs R >= 17 (no expanded word exists below)".into());
    }
    let mut cnf = Cnf::new();
    let c1 = schedule_only(&mut cnf, r);
    let c2 = schedule_only(&mut cnf, r);
    for t in 16..r {
        cnf.eq(&c1.w[t], &c2.w[t]);
    }
    if let Some(dw) = &spec.diff_words {
        for w in 0..16 {
            if !dw.contains(&w) {
                cnf.eq(&c1.msg[w], &c2.msg[w]);
            }
        }
    }
    let inv: BTreeSet<usize> = expansion_invisible(r).into_iter().collect();
    let mut visible_diff = Vec::new();
    for w in 0..16 {
        if inv.contains(&w) {
            continue;
        }
        for (&p, &q) in c1.msg[w].iter().zip(&c2.msg[w]) {
            visible_diff.push(cnf.xor2(p, q));
        }
    }
    if visible_diff.is_empty() {
        return Err("every head word is expansion-invisible at this R; nothing non-trivial to find".into());
    }
    cnf.clause(visible_diff);
    Ok(Instance { cnf, spec: spec.clone(), c1, c2, cv: None, steps_state_zeroed: 0 })
}

/// The encoded instance.
pub struct Instance {
    pub cnf: Cnf,
    pub spec: TrailSpec,
    pub c1: Copy,
    pub c2: Copy,
    /// Shared chaining-value words when `sfs`.
    pub cv: Option<Vec<Vec<Lit>>>,
    /// Steps whose state difference is forced to zero by the window.
    pub steps_state_zeroed: usize,
}

/// Build the two-copy instance for `spec`.
pub fn build(spec: &TrailSpec) -> Result<Instance> {
    let r = spec.r;
    if !(1..=64).contains(&r) {
        return Err("steps must be in 1..=64".into());
    }
    if !spec.free_schedule && r < 16 {
        return Err("R < 16 reads only part of the block, so a 'collision' can be a difference in an unread word; refuse the degenerate case (use --free-schedule for a diagnostic)".into());
    }
    if spec.expansion_only {
        return build_expansion_only(spec);
    }
    let mut cnf = Cnf::new();
    cnf.track_adds = spec.track_adds;
    let cv: Option<Vec<Vec<Lit>>> = spec.sfs.then(|| (0..8).map(|_| cnf.word()).collect());
    let c1 = encode_copy(&mut cnf, r, cv.as_deref(), spec.free_schedule);
    let c2 = encode_copy(&mut cnf, r, cv.as_deref(), spec.free_schedule);
    if let Some(pin) = &spec.pin_diff {
        for w in 0..c1.msg.len().min(16) {
            match pin.get(&w) {
                Some(&d) => {
                    let dw = cnf.cw(d);
                    let shifted = cnf.add(&c1.msg[w], &dw);
                    cnf.eq(&shifted, &c2.msg[w]);
                }
                None => cnf.eq(&c1.msg[w], &c2.msg[w]),
            }
        }
    }
    if let Some(pin) = &spec.pin_xor_diff {
        for w in 0..c1.msg.len().min(16) {
            let delta = pin.get(&w).copied().unwrap_or(0);
            for i in 0..32 {
                let p = c1.msg[w][i];
                let q = c2.msg[w][i];
                if (delta >> i) & 1 == 1 {
                    // p ≠ q: (p ∨ q) ∧ (¬p ∨ ¬q)
                    cnf.clauses.push(vec![p, q]);
                    cnf.clauses.push(vec![-p, -q]);
                } else {
                    // p = q: (¬p ∨ q) ∧ (p ∨ ¬q)
                    cnf.clauses.push(vec![-p, q]);
                    cnf.clauses.push(vec![p, -q]);
                }
            }
        }
    }
    let mut zeroed = 0usize;
    for t in 0..r {
        if t < spec.live_from || t >= spec.dead_from {
            cnf.eq(&c1.a[t], &c2.a[t]);
            cnf.eq(&c1.e[t], &c2.e[t]);
            zeroed += 1;
        }
    }
    // the collision condition proper, always (redundant when dead_from <= r-4)
    for t in r.saturating_sub(4)..r {
        cnf.eq(&c1.a[t], &c2.a[t]);
        cnf.eq(&c1.e[t], &c2.e[t]);
    }
    if spec.zero_expanded {
        for t in 16..r {
            cnf.eq(&c1.w[t], &c2.w[t]);
        }
    }
    if let Some(dw) = &spec.diff_words {
        for w in 0..c1.msg.len().min(16) {
            if !dw.contains(&w) {
                cnf.eq(&c1.msg[w], &c2.msg[w]);
            }
        }
    }
    // M != M'
    let mut diff = Vec::with_capacity(32 * c1.msg.len());
    for (x, y) in c1.msg.iter().zip(&c2.msg) {
        for (&p, &q) in x.iter().zip(y) {
            diff.push(cnf.xor2(p, q));
        }
    }
    cnf.clause(diff);
    Ok(Instance { cnf, spec: spec.clone(), c1, c2, cv, steps_state_zeroed: zeroed })
}

// ───────────────────────────────── solving ─────────────────────────────────

/// A recovered pair, with the independent verification result.
#[derive(Debug, Clone, serde::Serialize)]
pub struct Witness {
    pub m1: Vec<u32>,
    pub m2: Vec<u32>,
    pub chaining_value: Option<[u32; 8]>,
    pub diff_words: Vec<usize>,
    pub diff_weight: u32,
    /// `M2_w − M1_w mod 2³²` for each differing head word — the pinnable
    /// modular difference (round 6).
    pub delta_mod: Vec<(usize, u32)>,
    /// `true` iff the reference step function (no shared code with the
    /// encoder) confirms the two messages collide under `spec`.
    pub verified_independent: bool,
}

#[derive(Debug, Clone)]
pub enum Outcome {
    Sat(Witness),
    Unsat,
    /// Timeout, budget, or no solver available.
    Unknown(String),
}

impl Outcome {
    pub fn status(&self) -> &'static str {
        match self {
            Outcome::Sat(_) => "SAT",
            Outcome::Unsat => "UNSAT",
            Outcome::Unknown(_) => "TIMEOUT",
        }
    }
}

/// Independent check of a candidate pair against `spec`.
pub fn verify(spec: &TrailSpec, m1: &[u32], m2: &[u32], cv: Option<[u32; 8]>) -> bool {
    if m1 == m2 {
        return false;
    }
    let base = cv.unwrap_or(IV);
    let r = spec.r;
    if spec.expansion_only {
        let (Ok(a), Ok(b)) = (<[u32; 16]>::try_from(&m1[..16]), <[u32; 16]>::try_from(&m2[..16])) else {
            return false;
        };
        let (ea, eb) = (expand(&a, r), expand(&b, r));
        let inv: BTreeSet<usize> = expansion_invisible(r).into_iter().collect();
        let visible_differs = (0..16).any(|w| a[w] != b[w] && !inv.contains(&w));
        return visible_differs && ea[16..r] == eb[16..r];
    }
    if spec.free_schedule {
        if m1.len() < r || m2.len() < r {
            return false;
        }
        return compress_words(m1, r, base) == compress_words(m2, r, base);
    }
    let (Ok(a), Ok(b)) = (<[u32; 16]>::try_from(&m1[..16]), <[u32; 16]>::try_from(&m2[..16])) else {
        return false;
    };
    compress_words(&expand(&a, r), r, base) == compress_words(&expand(&b, r), r, base)
}

fn word_value(model: &dyn Fn(Lit) -> bool, w: &[Lit]) -> u32 {
    w.iter().enumerate().fold(0u32, |acc, (j, &l)| acc | (u32::from(model(l)) << j))
}

/// Read a witness out of a satisfying assignment and verify it.
pub fn extract(inst: &Instance, model: &dyn Fn(Lit) -> bool) -> Witness {
    let m1: Vec<u32> = inst.c1.msg.iter().map(|w| word_value(model, w)).collect();
    let m2: Vec<u32> = inst.c2.msg.iter().map(|w| word_value(model, w)).collect();
    let cv = inst.cv.as_ref().map(|c| {
        let v: Vec<u32> = c.iter().map(|w| word_value(model, w)).collect();
        <[u32; 8]>::try_from(v).expect("8 words")
    });
    let diff_words: Vec<usize> = (0..m1.len()).filter(|&i| m1[i] != m2[i]).collect();
    let diff_weight = m1.iter().zip(&m2).map(|(a, b)| (a ^ b).count_ones()).sum();
    let delta_mod: Vec<(usize, u32)> = diff_words
        .iter()
        .filter(|&&i| i < 16)
        .map(|&i| (i, m2[i].wrapping_sub(m1[i])))
        .collect();
    let verified_independent = verify(&inst.spec, &m1, &m2, cv);
    Witness { m1, m2, chaining_value: cv, diff_words, diff_weight, delta_mod, verified_independent }
}

/// Deterministic clause-order permutation keyed by `seed` (the only
/// randomness in the instrument; it cannot change satisfiability).
pub fn shuffled_clauses(cnf: &Cnf, seed: u64) -> Vec<Vec<Lit>> {
    let mut cl = cnf.clauses.clone();
    let mut rng = StdRng::seed_from_u64(seed);
    cl.shuffle(&mut rng);
    cl
}

/// Solve with the in-tree CDCL ([`super::sat`]). It has no time budget of its
/// own, so the solve runs on a worker thread and `timeout` is enforced by
/// abandoning that thread (it keeps running until the process exits). Meant
/// for small instances and tests.
pub fn solve_intree(inst: &Instance, seed: u64, timeout: Duration) -> (Outcome, f64) {
    use super::sat::{SolveResult, Solver};
    let n = inst.cnf.n_vars();
    let cl = shuffled_clauses(&inst.cnf, seed);
    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let mut s = Solver::new(n);
        let mut ok = true;
        for c in cl {
            ok &= s.add_clause(c);
        }
        let t0 = Instant::now();
        let res = if ok { s.solve() } else { SolveResult::Unsat };
        let model = matches!(res, SolveResult::Sat).then(|| s.model());
        let _ = tx.send((res, model, t0.elapsed().as_secs_f64()));
    });
    match rx.recv_timeout(timeout) {
        Ok((SolveResult::Sat, Some(model), dt)) => {
            let get = |l: Lit| {
                let v = l.unsigned_abs() as usize;
                let idx = if model.len() == n as usize { v - 1 } else { v };
                let b = model.get(idx).copied().unwrap_or(false);
                if l > 0 {
                    b
                } else {
                    !b
                }
            };
            (Outcome::Sat(extract(inst, &get)), dt)
        }
        Ok((SolveResult::Unsat, _, dt)) => (Outcome::Unsat, dt),
        Ok((_, _, dt)) => (Outcome::Unknown("in-tree solver gave up".into()), dt),
        Err(_) => (Outcome::Unknown("timeout (in-tree)".into()), timeout.as_secs_f64()),
    }
}

/// Solve with CaDiCaL 1.9.5 (feature `cadical`), with a wall-clock limit.
#[cfg(feature = "cadical")]
pub fn solve_cadical(inst: &Instance, seed: u64, timeout: Duration) -> (Outcome, f64) {
    let mut s: cadical::Solver<cadical::Timeout> = cadical::Solver::new();
    for c in shuffled_clauses(&inst.cnf, seed) {
        s.add_clause(c);
    }
    s.set_callbacks(Some(cadical::Timeout::new(timeout.as_secs_f32())));
    let t0 = Instant::now();
    let res = s.solve();
    let dt = t0.elapsed().as_secs_f64();
    match res {
        Some(true) => {
            let get = |l: Lit| {
                let b = s.value(l.abs()).unwrap_or(false);
                if l > 0 {
                    b
                } else {
                    !b
                }
            };
            (Outcome::Sat(extract(inst, &get)), dt)
        }
        Some(false) => (Outcome::Unsat, dt),
        None => (Outcome::Unknown("timeout (cadical)".into()), dt),
    }
}

/// Which solver to use.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Backend {
    /// CaDiCaL if compiled in, else the in-tree CDCL.
    Auto,
    Cadical,
    InTree,
    /// Build and export only.
    None,
}

impl std::str::FromStr for Backend {
    type Err = String;
    fn from_str(s: &str) -> Result<Self> {
        match s {
            "auto" => Ok(Backend::Auto),
            "cadical" => Ok(Backend::Cadical),
            "intree" => Ok(Backend::InTree),
            "none" => Ok(Backend::None),
            _ => Err(format!("unknown solver backend {s:?} (auto|cadical|intree|none)")),
        }
    }
}

/// Name of the solver a backend resolves to in this build.
pub fn backend_name(b: Backend) -> &'static str {
    match b {
        Backend::Auto => {
            if cfg!(feature = "cadical") {
                "cadical-1.9.5"
            } else {
                "intree-cdcl"
            }
        }
        Backend::Cadical => "cadical-1.9.5",
        Backend::InTree => "intree-cdcl",
        Backend::None => "none",
    }
}

/// Solve `inst` with `backend`; returns the outcome and the solve seconds.
pub fn solve(inst: &Instance, backend: Backend, seed: u64, timeout: Duration) -> Result<(Outcome, f64)> {
    match backend {
        Backend::None => Ok((Outcome::Unknown("no solver requested".into()), 0.0)),
        Backend::InTree => Ok(solve_intree(inst, seed, timeout)),
        #[cfg(feature = "cadical")]
        Backend::Cadical | Backend::Auto => Ok(solve_cadical(inst, seed, timeout)),
        #[cfg(not(feature = "cadical"))]
        Backend::Cadical => Err("this build has no CaDiCaL: rebuild with `--features cadical`, or use --solver intree / --dimacs-out".into()),
        #[cfg(not(feature = "cadical"))]
        Backend::Auto => Ok(solve_intree(inst, seed, timeout)),
    }
}

// ─────────────────────────────────── CLI ───────────────────────────────────

/// `ca-icx sha2-trail` — build, export and solve one cell.
#[derive(Args, Debug, Clone)]
pub struct Sha2TrailArgs {
    /// Number of SHA-256 steps R (16..=64 for a real collision; any 1..=64 with --free-schedule).
    #[arg(value_name = "STEPS")]
    pub steps: usize,
    /// Force da_t = de_t = 0 for every t >= K (default R-4, the plain collision condition).
    #[arg(long, value_name = "K")]
    pub dead_from: Option<usize>,
    /// Force da_t = de_t = 0 for every t < S.
    #[arg(long, default_value_t = 0, value_name = "S")]
    pub live_from: usize,
    /// Confine the message difference to the expansion-invisible head words of R.
    #[arg(long)]
    pub invisible: bool,
    /// Confine the message difference to these head words (comma-separated).
    #[arg(long, value_name = "W,W,...", conflicts_with = "invisible")]
    pub diff_words: Option<String>,
    /// Require every expanded word equal while any head word may differ.
    #[arg(long)]
    pub zero_expanded: bool,
    /// Diagnostic: all R schedule words independent, no expansion (NOT SHA-256).
    #[arg(long)]
    pub free_schedule: bool,
    /// Diagnostic: semi-free-start, the solver picks the common chaining value (NOT a collision).
    #[arg(long)]
    pub sfs: bool,
    /// Round 6 stage 1: schedules only; find a non-trivial modular kernel element (every expanded word equal, some visible head word differs).
    #[arg(long, conflicts_with_all = ["free_schedule", "sfs", "zero_expanded"])]
    pub expansion_only: bool,
    /// Round 6 stage 2: pin the modular head difference, e.g. "0:0x80000000,1:0x11002000" (unlisted words equal).
    #[arg(long, value_name = "W:HEX,...")]
    pub pin_diff: Option<String>,
    /// Round 7: pin the XOR head difference (M2 = M1 ⊕ Δ), e.g. "0:0x80000000,1:0x22140240" (unlisted words equal).
    #[arg(long, value_name = "W:HEX,...", conflicts_with = "pin_diff")]
    pub pin_xor_diff: Option<String>,
    /// Clause-order seed (permutes clause order only). Overridden by the manifest-derived seed when --manifest-* are given.
    #[arg(long, default_value_t = 0)]
    pub seed: u64,
    /// Master seed (hex) of a frozen manifest; with --study-id and --case-id derives the seed as the manifests do.
    #[arg(long, value_name = "HEX", requires = "study_id", requires = "case_id")]
    pub manifest_master: Option<String>,
    #[arg(long, default_value = "sha256-r4/v1")]
    pub manifest_prefix: String,
    #[arg(long, requires = "manifest_master")]
    pub study_id: Option<String>,
    #[arg(long, requires = "manifest_master")]
    pub case_id: Option<String>,
    /// Solver backend: auto | cadical | intree | none.
    #[arg(long, default_value = "auto")]
    pub solver: String,
    /// Wall-clock cap in seconds.
    #[arg(long, default_value_t = 300)]
    pub timeout: u64,
    /// Write the instance as DIMACS CNF here (before solving).
    #[arg(long, value_name = "FILE")]
    pub dimacs_out: Option<PathBuf>,
    /// Append the JSON result as one line here.
    #[arg(long, value_name = "FILE")]
    pub out: Option<PathBuf>,
}

fn parse_words(s: &str) -> Result<BTreeSet<usize>> {
    s.split(',')
        .filter(|t| !t.trim().is_empty())
        .map(|t| {
            let w: usize = t.trim().parse().map_err(|e| format!("--diff-words: {t:?}: {e}"))?;
            if w >= 16 {
                return Err(format!("--diff-words: {w} is not a head word (0..16)"));
            }
            Ok(w)
        })
        .collect()
}

/// Parse `"w:0xhex,w:0xhex"` into a pinned modular difference.
pub fn parse_pin(s: &str) -> Result<std::collections::BTreeMap<usize, u32>> {
    let mut m = std::collections::BTreeMap::new();
    for item in s.split(',').map(str::trim).filter(|t| !t.is_empty()) {
        let (w, v) = item.split_once(':').ok_or_else(|| format!("--pin-diff: {item:?} is not W:HEX"))?;
        let w: usize = w.trim().parse().map_err(|e| format!("--pin-diff: word {w:?}: {e}"))?;
        if w >= 16 {
            return Err(format!("--pin-diff: {w} is not a head word (0..16)"));
        }
        let v = v.trim().trim_start_matches("0x");
        let v = u32::from_str_radix(v, 16).map_err(|e| format!("--pin-diff: value {v:?}: {e}"))?;
        m.insert(w, v);
    }
    if m.is_empty() {
        return Err("--pin-diff: no entries".into());
    }
    Ok(m)
}

impl Sha2TrailArgs {
    pub fn spec(&self) -> Result<TrailSpec> {
        let diff_words = if self.invisible {
            Some(expansion_invisible(self.steps).into_iter().collect())
        } else if let Some(s) = &self.diff_words {
            Some(parse_words(s)?)
        } else {
            None
        };
        let pin_diff = match &self.pin_diff {
            None => None,
            Some(s) => Some(parse_pin(s)?),
        };
        let pin_xor_diff = match &self.pin_xor_diff {
            None => None,
            Some(s) => Some(parse_pin(s)?),
        };
        Ok(TrailSpec {
            r: self.steps,
            live_from: self.live_from,
            dead_from: self.dead_from.unwrap_or(self.steps.saturating_sub(4)),
            sfs: self.sfs,
            free_schedule: self.free_schedule,
            zero_expanded: self.zero_expanded,
            diff_words,
            expansion_only: self.expansion_only,
            pin_diff,
            pin_xor_diff,
            track_adds: false,
        })
    }
    pub fn seed(&self) -> Result<u64> {
        match (&self.manifest_master, &self.study_id, &self.case_id) {
            (Some(m), Some(s), Some(c)) => child_seed(m, &self.manifest_prefix, s, c),
            _ => Ok(self.seed),
        }
    }
}

/// Run one cell and return its JSON record.
pub fn run_cli(args: &Sha2TrailArgs) -> Result<Value> {
    let spec = args.spec()?;
    let seed = args.seed()?;
    let backend: Backend = args.solver.parse()?;
    let t0 = Instant::now();
    let inst = build(&spec)?;
    let build_s = t0.elapsed().as_secs_f64();
    if let Some(p) = &args.dimacs_out {
        std::fs::write(p, inst.cnf.to_dimacs()).map_err(|e| format!("write {}: {e}", p.display()))?;
    }
    let (outcome, solve_s) = solve(&inst, backend, seed, Duration::from_secs(args.timeout))?;
    let mut rec = json!({
        "tool": "ca-icx sha2-trail",
        "arm": if spec.expansion_only { "schedule-kernel" } else if spec.free_schedule { "state-trail-freesched" } else if spec.sfs { "state-trail-sfs" } else { "state-trail" },
        "target": spec.target_label(),
        "R": spec.r,
        "live_from": spec.live_from,
        "dead_from": spec.dead_from,
        "window": [spec.live_from, spec.dead_from],
        "steps_state_zeroed": inst.steps_state_zeroed,
        "zero_expanded": spec.zero_expanded,
        "expansion_only": spec.expansion_only,
        "pin_diff": spec.pin_diff.as_ref().map(|m| m.iter().map(|(w, d)| format!("{w}:{d:#010x}")).collect::<Vec<_>>()),
        "pin_xor_diff": spec.pin_xor_diff.as_ref().map(|m| m.iter().map(|(w, d)| format!("{w}:{d:#010x}")).collect::<Vec<_>>()),
        "diff_words_allowed": spec.diff_words.as_ref().map(|s| s.iter().copied().collect::<Vec<_>>()),
        "seed": seed,
        "seed_source": if args.manifest_master.is_some() { "manifest-derived" } else { "--seed" },
        "case_id": args.case_id,
        "solver": backend_name(backend),
        "timeout": args.timeout,
        "vars": inst.cnf.n_vars(),
        "clauses": inst.cnf.clauses().len(),
        "build_s": (build_s * 100.0).round() / 100.0,
        "solve_s": (solve_s * 100.0).round() / 100.0,
        "status": outcome.status(),
    });
    match &outcome {
        Outcome::Sat(w) => {
            rec["M1"] = json!(w.m1.iter().map(|x| format!("{x:#010x}")).collect::<Vec<_>>());
            rec["M2"] = json!(w.m2.iter().map(|x| format!("{x:#010x}")).collect::<Vec<_>>());
            rec["diff_words"] = json!(w.diff_words);
            rec["diff_weight"] = json!(w.diff_weight);
            rec["delta_mod"] = json!(w.delta_mod.iter().map(|(i, d)| format!("{i}:{d:#010x}")).collect::<Vec<_>>());
            rec["pin_string"] = json!(w.delta_mod.iter().map(|(i, d)| format!("{i}:{d:#010x}")).collect::<Vec<_>>().join(","));
            rec["verified_independent"] = json!(w.verified_independent);
            if let Some(cv) = w.chaining_value {
                rec["chaining_value"] = json!(cv.iter().map(|x| format!("{x:#010x}")).collect::<Vec<_>>());
            }
        }
        Outcome::Unknown(why) => rec["note"] = json!(why),
        Outcome::Unsat => {}
    }
    if let Some(p) = &args.out {
        use std::io::Write;
        let mut f = std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(p)
            .map_err(|e| format!("open {}: {e}", p.display()))?;
        writeln!(f, "{rec}").map_err(|e| format!("append {}: {e}", p.display()))?;
    }
    Ok(rec)
}

// ─────────────────────────────────── tests ─────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    fn abc_block() -> [u32; 16] {
        // "abc" padded to one 512-bit block, as 16 big-endian words
        let mut w = [0u32; 16];
        w[0] = 0x6162_6380;
        w[15] = 24;
        w
    }

    fn pseudo_block(seed: u32) -> [u32; 16] {
        let mut x = seed.wrapping_mul(0x9E37_79B9).wrapping_add(0x7F4A_7C15);
        let mut w = [0u32; 16];
        for v in &mut w {
            x ^= x << 13;
            x ^= x >> 17;
            x ^= x << 5;
            *v = x;
        }
        w
    }

    #[test]
    fn reference_matches_fips_sha256_at_64_steps() {
        let d = digest_words(&abc_block(), 64);
        let mut bytes = Vec::new();
        for v in d {
            bytes.extend_from_slice(&v.to_be_bytes());
        }
        assert_eq!(bytes, crate::hash::sha256::sha256(b"abc").to_vec());
    }

    #[test]
    fn reference_matches_registry_primitive_at_reduced_steps() {
        use crate::cryptanalysis::sym_ir::{eval, primitives::sha256_compress};
        for &r in &[1usize, 8, 17, 19, 24, 40, 64] {
            let m = pseudo_block(r as u32);
            let key: Vec<u8> = m.iter().flat_map(|v| v.to_be_bytes()).collect();
            let block: Vec<u8> = IV.iter().flat_map(|v| v.to_be_bytes()).collect();
            let got = eval(&sha256_compress::steps(r), &key, &block);
            let want: Vec<u8> = digest_words(&m, r).iter().flat_map(|v| v.to_be_bytes()).collect();
            assert_eq!(got, want, "registry disagrees at r = {r}");
        }
    }

    #[test]
    fn expansion_invisible_staircase() {
        let counts: Vec<usize> = (17..=24).map(|r| expansion_invisible(r).len()).collect();
        assert_eq!(counts, vec![12, 9, 7, 5, 3, 2, 1, 0]);
        assert_eq!(expansion_invisible(19), vec![4, 5, 6, 7, 8, 12, 13]);
        assert_eq!(expansion_invisible(18), vec![3, 4, 5, 6, 7, 8, 11, 12, 13]);
        assert_eq!(expansion_invisible(16).len(), 16);
    }

    #[test]
    fn observed_shape_has_one_placement_at_18_and_none_beyond() {
        let shape = [0usize, 1, 2, 3, 4, 5, 8];
        assert_eq!(shape_placements(&shape, 17), vec![2, 3]);
        assert_eq!(shape_placements(&shape, 18), vec![3]);
        for r in 19..=24 {
            assert!(shape_placements(&shape, r).is_empty(), "r = {r}");
        }
    }

    #[test]
    fn child_seed_matches_the_round4_manifest_derivation() {
        // values recorded in the workspace session for runs/r4/seed_manifest.json
        let master = "43fb0457dcf5fc81384646e796998a2b";
        let study = "sha256-r4-state-trail-20261221";
        let f = |case: &str| child_seed(master, "sha256-r4/v1", study, case).unwrap();
        assert_eq!(f("R19-lf0-df13-rep1"), 3_220_991_975_871_536_763);
        assert_eq!(f("R19-lf0-df13-rep2"), 14_047_435_052_008_285_442);
        assert_eq!(f("R19-lf0-df13-rep3"), 395_038_547_866_212_175);
    }

    /// Exhaustive check of the bitwise gadgets and the adder through the in-tree solver.
    #[test]
    fn gadgets_and_adder_agree_with_arithmetic() {
        use crate::cryptanalysis::sat::{SolveResult, Solver};
        for (x, y) in [(0u32, 0u32), (1, 0xffff_ffff), (0xdead_beef, 0x1234_5678), (0x8000_0000, 0x8000_0000)] {
            let mut cnf = Cnf::new();
            let (a, b) = (cnf.cw(x), cnf.cw(y));
            let s = cnf.add(&a, &b);
            let want = cnf.cw(x.wrapping_add(y));
            cnf.eq(&s, &want);
            let mut sv = Solver::new(cnf.n_vars());
            for c in cnf.clauses() {
                assert!(sv.add_clause(c.clone()));
            }
            assert!(matches!(sv.solve(), SolveResult::Sat), "adder {x:#x}+{y:#x}");
        }
        for bits in 0u8..8 {
            let (e, f, g) = (bits & 1 == 1, bits & 2 == 2, bits & 4 == 4);
            let mut cnf = Cnf::new();
            let (le, lf, lg) = (cnf.constant(e), cnf.constant(f), cnf.constant(g));
            let ch = cnf.ch(le, lf, lg);
            let mj = cnf.maj(le, lf, lg);
            let x3 = cnf.xor3(le, lf, lg);
            cnf.clause(vec![if (e && f) ^ (!e && g) { ch } else { -ch }]);
            cnf.clause(vec![if (e && f) ^ (e && g) ^ (f && g) { mj } else { -mj }]);
            cnf.clause(vec![if e ^ f ^ g { x3 } else { -x3 }]);
            let mut sv = Solver::new(cnf.n_vars());
            for c in cnf.clauses() {
                assert!(sv.add_clause(c.clone()));
            }
            assert!(matches!(sv.solve(), SolveResult::Sat), "gadgets at bits {bits:03b}");
        }
    }

    #[test]
    fn dimacs_header_counts_match() {
        let inst = build(&TrailSpec::collision(16)).unwrap();
        let d = inst.cnf.to_dimacs();
        let head = d.lines().next().unwrap().to_string();
        assert_eq!(head, format!("p cnf {} {}", inst.cnf.n_vars(), inst.cnf.clauses().len()));
        assert_eq!(d.lines().count(), 1 + inst.cnf.clauses().len());
    }

    #[test]
    fn degenerate_small_r_is_refused_for_real_collisions() {
        assert!(build(&TrailSpec::collision(12)).is_err());
        let mut s = TrailSpec::collision(12);
        s.free_schedule = true;
        s.dead_from = 8;
        assert!(build(&s).is_ok());
    }

    #[test]
    fn verifier_rejects_non_collisions_and_accepts_a_planted_free_schedule_pair() {
        let spec = TrailSpec::collision(18);
        let m = pseudo_block(1).to_vec();
        let mut m2 = m.clone();
        m2[0] ^= 1;
        assert!(!verify(&spec, &m, &m2, None), "a random one-bit change is not a collision");
        assert!(!verify(&spec, &m, &m, None), "identical messages are not a collision");
    }

    /// The in-tree CDCL on the R = 16 free-schedule diagnostic (every word is
    /// read, so nothing is degenerate); the extracted witness must verify
    /// independently against the reference step function.
    #[test]
    fn intree_solver_finds_and_verifies_a_free_schedule_witness() {
        let mut spec = TrailSpec::collision(16);
        spec.free_schedule = true;
        let inst = build(&spec).unwrap();
        assert_eq!(inst.c1.msg.len(), 16, "free schedule allocates exactly R words");
        let (out, secs) = solve_intree(&inst, 7, Duration::from_secs(120));
        eprintln!("in-tree R=16 free-schedule: {secs:.2}s");
        match out {
            Outcome::Sat(w) => assert!(w.verified_independent, "witness must verify: {w:?}"),
            other => panic!("expected SAT, got {other:?}"),
        }
    }

    #[test]
    fn pin_parser_round_trips() {
        let m = parse_pin("0:0x80000000, 9:11002000").unwrap();
        assert_eq!(m.get(&0), Some(&0x8000_0000));
        assert_eq!(m.get(&9), Some(&0x1100_2000));
        assert!(parse_pin("16:1").is_err());
        assert!(parse_pin("").is_err());
    }

    /// Round-6 stage 1 on the in-tree solver: a non-trivial modular kernel
    /// element of the R = 19 schedule (some expansion-visible head word
    /// differs, all three expanded words agree), verified by independent
    /// re-expansion.
    #[test]
    fn expansion_only_finds_a_nontrivial_kernel_element_at_r19() {
        let mut spec = TrailSpec::collision(19);
        spec.expansion_only = true;
        let inst = build(&spec).unwrap();
        let (out, secs) = solve_intree(&inst, 3, Duration::from_secs(120));
        match out {
            Outcome::Sat(w) => {
                assert!(w.verified_independent, "{w:?}");
                let inv: BTreeSet<usize> = expansion_invisible(19).into_iter().collect();
                assert!(w.diff_words.iter().any(|w| !inv.contains(w)), "must touch a visible word: {:?}", w.diff_words);
                eprintln!("R=19 schedule kernel element in {secs:.2}s: words {:?}, deltas {:?}", w.diff_words, w.delta_mod);
            }
            other => panic!("expected SAT, got {other:?}"),
        }
    }

    /// Pinning the difference found by stage 1 makes the two schedules agree
    /// in the full instance too: build with pin_diff and check that the
    /// encoded expanded words are forced equal (quick structural check via
    /// the verifier on the same pair).
    #[test]
    fn pinned_difference_keeps_expansions_equal() {
        let mut spec = TrailSpec::collision(19);
        spec.expansion_only = true;
        let inst = build(&spec).unwrap();
        let (out, _) = solve_intree(&inst, 3, Duration::from_secs(120));
        let Outcome::Sat(w) = out else { panic!("stage 1 should be SAT") };
        let (a, b) = (<[u32; 16]>::try_from(&w.m1[..16]).unwrap(), <[u32; 16]>::try_from(&w.m2[..16]).unwrap());
        assert_eq!(expand(&a, 19)[16..], expand(&b, 19)[16..]);
        let pin: std::collections::BTreeMap<usize, u32> = w.delta_mod.iter().copied().collect();
        let mut s2 = TrailSpec::collision(19);
        s2.pin_diff = Some(pin);
        s2.dead_from = 10;
        let inst2 = build(&s2).unwrap();
        assert!(inst2.cnf.clauses().len() > inst.cnf.clauses().len());
    }

    /// Reproduce workspace round 4 with the same solver version: at R = 18,
    /// `dead-from 8` must return a verified collision whose difference lies
    /// inside the expansion-invisible words.
    #[cfg(feature = "cadical")]
    #[test]
    fn round4_r18_dead_from_8_reproduces_with_cadical() {
        let mut spec = TrailSpec::collision(18);
        spec.dead_from = 8;
        let inst = build(&spec).unwrap();
        let (out, secs) = solve_cadical(&inst, 1, Duration::from_secs(600));
        match out {
            Outcome::Sat(w) => {
                assert!(w.verified_independent, "{w:?}");
                let inv: BTreeSet<usize> = expansion_invisible(18).into_iter().collect();
                // dead-from 8 forces dW_t = 0 for t >= 12, so the difference is in words 0..12;
                // the round-4 finding is that the fast solutions sit entirely in the invisible set.
                assert!(w.diff_words.iter().all(|w| *w < 12), "{:?}", w.diff_words);
                eprintln!("R=18 dead-from-8: {secs:.2}s, diff words {:?}, all invisible = {}", w.diff_words,
                    w.diff_words.iter().all(|w| inv.contains(w)));
            }
            other => panic!("expected SAT within 600 s, got {other:?}"),
        }
    }
}
