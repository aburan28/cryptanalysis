//! Algebraic-degree structure and XSL linearisation feasibility over the
//! [`sym_ir`](crate::cryptanalysis::sym_ir) cipher IR.
//!
//! The algebraic view of a cipher treats every output bit as a polynomial
//! (ANF) over the input alphabet — the plaintext bits and, for a keyed
//! cipher, the master-key bits — and asks how high that degree climbs.
//! Low-degree structure is what XSL — *eXtended Sparse Linearisation*,
//! introduced by Courtois and Pieprzyk in *Cryptanalysis of Block Ciphers
//! with Overdefined Systems of Equations* (ASIACRYPT 2002; ePrint
//! 2002/044) — exploits: once the equation system is quadratic (degree
//! ≤ 2), multiply-by-selected-monomials plus linearisation replaces the
//! cipher search; higher degrees grow the linearisation cost
//! combinatorially. (Cid and Leurent, *An Analysis of the XSL Algorithm*,
//! ASIACRYPT 2005, found XSL ineffective against AES in its published
//! form — which is exactly why this lane reports *bounds and regimes*,
//! not attack claims.)
//!
//! This lane is the **structural screen**: it propagates sound upper
//! bounds on the algebraic degree of every state bit through the
//! description — no search, no evaluation — and reports the XSL regime
//! the final bound implies.
//!
//! # The bound model
//!
//! Each state bit carries an upper bound on its ANF degree as a
//! function of the input alphabet. Every bound is capped at
//! `block_bits + key_bits` — the trivial maximum for a function of that
//! many variables — and a bound that reaches the cap is reported as
//! *saturated*: the screen is then inconclusive (not "high degree" —
//! cancellations can only lower the true degree). The per-layer rules
//! are the standard ANF algebra, all sound over-approximations:
//!
//! * [`Layer::SboxParallel`]: the per-output-bit ANF degrees of the
//!   table are **exact** ([`crate::cryptanalysis::boolean::algebraic_degree`]
//!   over each output bit's truth table, via [`Sbox::lookup`]);
//!   composing them with input bits of bound `d` multiplies the bound
//!   (a composition's degree is at most the product of the degrees).
//!   This is where degree growth comes from — the first round bounds
//!   are the table degrees themselves.
//! * [`Layer::LinearGf2`], [`Layer::Permute`], [`ArxOp::Xor`],
//!   [`ArxOp::Copy`], [`ArxOp::Shr`], [`ArxOp::Rotl`]: degree-neutral
//!   or max-only — linear maps, relabellings, XOR and shifts cannot
//!   raise a degree.
//! * [`ArxOp::And`]: the bound adds (a product).
//! * [`ArxOp::Add`], [`ArxOp::AddConst`], [`ArxOp::AddKey`]: the carry
//!   recurrence — bit `i` of the sum is `a_i ⊕ b_i ⊕ c_i` and the carry
//!   `c_{i+1} = maj(a_i, b_i, c_i)`, so the carry bound grows by at
//!   most the operand bounds each step (per-bit, exact recurrence).
//! * [`ArxOp::RotlKey`], [`ArxOp::RotlReg`]: rotation by a
//!   key/state-dependent amount — only the amount's low `log2(w)` bits
//!   select (for a power-of-two word width), and each selection is a
//!   conjunction of literals, so the bound adds the summed degrees of
//!   those amount bits.
//! * [`ArxOp::Mul`], [`ArxOp::MulMod65537`]: the bound **saturates**.
//!   A tight per-bit multiplication bound (schoolbook columns plus
//!   carries, and for ⊙₆₅₅₃₇ the modular reduction) is future work;
//!   multiplication is reported as degree-destroying, which is the
//!   honest screen outcome for RC6/IDEA-style designs — their true
//!   degrees do climb fast. (`LoadDyn`/`StoreDyn` are refused before
//!   the analysis; if one is ever reached, the defensive outcome is
//!   saturation, which stays sound.)
//!
//! The key schedule is part of the bound model: `Independent` and
//! `Linear` schedules give every round-key bit degree 1 (the round key
//! is the key bit itself, or a GF(2)-linear function of the key), while
//! a `Nonlinear` schedule's key register starts at the master key
//! (degree 1, the remaining register bits zero) and its `steps` layers
//! are propagated with the same rules — so round-key degrees are
//! computed schedule degrees, not assumptions.
//!
//! # Refusals and limits
//!
//! `SboxLookup`, `LoadDyn` and `StoreDyn` follow the established lane
//! treatment — the impossible-differential, trail-search and MITM
//! analyses refuse them too — and this lane returns `unsupported`.
//! The bound is an over-approximation: a **low** bound is the
//! meaningful signal (a quadratic bound says the XSL regime applies
//! structurally), while a saturated bound proves nothing about
//! security. As always in this library: "not found" proves nothing.
//!
//! The degree algebra used here (composition multiplies degrees,
//! products add, XOR/max, the carry recurrence) is textbook ANF
//! algebra — no new mathematical result, so no formalisation
//! obligation arises.

use crate::cryptanalysis::boolean::algebraic_degree;
use crate::cryptanalysis::sbox::Sbox;
use crate::cryptanalysis::sym_ir::{ArxOp, FeedForward, KeySchedule, Layer, Primitive};

/// The XSL regime a final degree bound implies (screen thresholds:
/// quadratic at ≤ 2; "low degree" up to 8 — beyond that the
/// linearisation constant grows past useful range for these screens).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum XslRegime {
    /// Bound ≤ 2: the equation system is quadratic — the XSL regime
    /// applies structurally.
    Quadratic,
    /// 3..=8: low-degree bound — monomial-extended linearisation, with
    /// cost growing in the degree.
    LowDegree,
    /// 9..cap-1: a real (unsaturated) high-degree bound — the screen
    /// finds no low-degree structure.
    HigherDegree,
    /// The bound reached the cap — the screen is inconclusive.
    Saturated,
}

impl XslRegime {
    /// The machine-readable regime name.
    pub fn as_str(self) -> &'static str {
        match self {
            XslRegime::Quadratic => "quadratic",
            XslRegime::LowDegree => "low_degree",
            XslRegime::HigherDegree => "higher_degree",
            XslRegime::Saturated => "saturated",
        }
    }
}

/// The structural screen's report for one primitive.
#[derive(Clone, Debug)]
pub struct AlgebraicReport {
    /// Number of rounds analysed.
    pub rounds: usize,
    /// Exact ANF degree of each S-box (max over output bits), indexed
    /// by [`SboxId`](crate::cryptanalysis::sym_ir::SboxId).
    pub sbox_degrees: Vec<u32>,
    /// The maximum state-degree bound after each round (over the block
    /// bits), in round order.
    pub per_round_max_degree: Vec<usize>,
    /// The maximum degree bound of the final output (over the block
    /// bits, after the feed-forward).
    pub final_max_degree: usize,
    /// The cap every bound is capped at: `block_bits + key_bits`.
    pub cap: usize,
    /// Whether any per-round or final bound reached the cap.
    pub saturated: bool,
    /// The XSL regime the final bound implies.
    pub regime: XslRegime,
}

/// The exact ANF degree of one S-box: the maximum over its output bits
/// of the truth-table ANF degree of that output bit.
pub fn sbox_anf_degree(sbox: &Sbox) -> u32 {
    let n_in = sbox.n_in() as usize;
    let n_out = sbox.n_out() as usize;
    let mut deg = 0u32;
    for j in 0..n_out {
        let tt: Vec<u8> = (0..(1usize << n_in))
            .map(|x| ((sbox.lookup(x as u32) >> j) & 1) as u8)
            .collect();
        deg = deg.max(algebraic_degree(&tt));
    }
    deg
}

/// Whether the description uses structure this lane refuses, with the
/// reason. The refusals follow the established lane treatment of
/// non-square S-box lookups and dynamic table addressing (the
/// impossible-differential, trail-search and MITM analyses refuse the
/// same structures).
pub fn refusal(p: &Primitive) -> Option<String> {
    fn check_layers(ls: &[Layer]) -> Option<String> {
        for l in ls {
            if let Layer::SboxLookup { .. } = l {
                return Some(
                    "SboxLookup layers are not supported by the algebraic-degree analysis".into(),
                );
            }
            if let Layer::Arx { ops, .. } = l {
                if ops
                    .iter()
                    .any(|op| matches!(op, ArxOp::LoadDyn { .. } | ArxOp::StoreDyn { .. }))
                {
                    return Some(
                        "dynamic table addressing (LoadDyn/StoreDyn) is not supported by the \
                         algebraic-degree analysis"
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
    if let KeySchedule::Nonlinear { steps, .. } = &p.key_schedule {
        for step in steps {
            if let Some(reason) = check_layers(step) {
                return Some(reason);
            }
        }
    }
    None
}

/// The per-bit carry recurrence for `out = a + b` (mod 2^w), with all
/// slices of equal length and `out` distinct from both operands (the
/// caller copies).
///
/// Bit 0 has no carry-in; the carry into bit `i+1` is
/// `maj(a_i, b_i, c_i)`, whose degree bound is the max of the product
/// bound `da_i + db_i` and the two mixed bounds `da_i + e_i`,
/// `db_i + e_i` with `e_i` the carry-in bound.
fn add_bits(out: &mut [u32], da: &[u32], db: &[u32]) {
    let w = out.len();
    let mut e = 0u32;
    for i in 0..w {
        out[i] = da[i].max(db[i]).max(e);
        if i + 1 < w {
            e = (da[i] + db[i]).max(da[i] + e).max(db[i] + e);
        }
    }
}

/// The number of amount bits that select a rotation of a `w`-bit word:
/// for a power-of-two width `w > 1`, the low `log2(w)` bits decide; a
/// 1-bit width cannot rotate at all; a degenerate non-power-of-two
/// width lets every bit matter.
fn amount_bits(w: usize) -> usize {
    if w <= 1 {
        0
    } else if w.is_power_of_two() {
        w.trailing_zeros() as usize
    } else {
        w
    }
}

/// Apply one layer's degree update to `deg` (state-bit granularity).
///
/// `rk_deg[i]` holds the per-bit degree bounds of round key `i`
/// (empty for key-schedule steps, which carry no key operands). Every
/// write is capped at `cap`.
fn apply_layer(
    layer: &Layer,
    deg: &mut [u32],
    sbox_degrees: &[u32],
    rk_deg: &[Vec<u32>],
    cap: u32,
) {
    let state_bits = deg.len();
    match layer {
        Layer::SboxParallel {
            sbox,
            width_bits,
            count,
            bit_offset,
        } => {
            let table_deg = sbox_degrees[sbox.0];
            let w = *width_bits;
            let base = *bit_offset;
            // Read every cell's input bound first: the cells are
            // disjoint, but the output overwrites the input region.
            let ins: Vec<u32> = (0..*count)
                .map(|c| {
                    let off = base + c * w;
                    deg[off..off + w].iter().copied().max().unwrap_or(0)
                })
                .collect();
            for (c, &m) in ins.iter().enumerate() {
                let off = base + c * w;
                for d in deg[off..off + w].iter_mut() {
                    *d = (table_deg * m).min(cap);
                }
            }
        }
        Layer::LinearGf2 { matrix } => {
            // out_i = XOR of the in_j over the row's support: the bound
            // is the row's maximum input degree (no growth).
            let old = deg.to_vec();
            for i in 0..state_bits {
                let mut m = 0u32;
                for j in 0..matrix.cols() {
                    if matrix.get(i, j) && old[j] > m {
                        m = old[j];
                    }
                }
                deg[i] = m.min(cap);
            }
        }
        Layer::Permute { perm } => {
            let old = deg.to_vec();
            for (i, &src) in perm.iter().enumerate() {
                deg[i] = old[src].min(cap);
            }
        }
        Layer::AddRoundKey {
            round_key,
            bit_offset,
        } => {
            // state ^= round key: per-bit max (XOR cannot raise a degree
            // above the larger operand's).
            let rk = rk_deg[*round_key].clone();
            for (d, &k) in deg[*bit_offset..].iter_mut().zip(rk.iter()) {
                *d = (*d).max(k).min(cap);
            }
        }
        Layer::AddConst { .. } => {
            // XOR with a constant: no degree change.
        }
        // Refused before the analysis (`refusal()`); if ever reached,
        // the panic becomes an `"error"` row via `guarded`, never a
        // false bound.
        Layer::SboxLookup { .. } => {
            unreachable!("refusal() rejects SboxLookup before the analysis")
        }
        Layer::Arx { word_bits, ops } => apply_arx(*word_bits, ops, deg, rk_deg, cap),
    }
}

/// Read register `r`'s degree word (register `r` is the state bits
/// `[r·w, (r+1)·w)`).
fn word_at(deg: &[u32], r: usize, w: usize) -> Vec<u32> {
    deg[r * w..(r + 1) * w].to_vec()
}

/// Write degree word `v` into register `r`.
fn set_word(deg: &mut [u32], r: usize, w: usize, v: &[u32]) {
    deg[r * w..(r + 1) * w].copy_from_slice(v);
}

/// Apply one ARX layer's ops at register granularity: register `r` is
/// the state bits `[r·w, (r+1)·w)`.
fn apply_arx(w: usize, ops: &[ArxOp], deg: &mut [u32], rk_deg: &[Vec<u32>], cap: u32) {
    for op in ops {
        match *op {
            ArxOp::Add { dst, a, b } => {
                let (da, db) = (word_at(deg, a, w), word_at(deg, b, w));
                let mut out = da.clone();
                add_bits(&mut out, &da, &db);
                set_word(deg, dst, w, &out);
            }
            ArxOp::Xor { dst, a, b } => {
                let (mut da, db) = (word_at(deg, a, w), word_at(deg, b, w));
                for i in 0..w {
                    da[i] = da[i].max(db[i]).min(cap);
                }
                set_word(deg, dst, w, &da);
            }
            ArxOp::And { dst, a, b } => {
                let (mut da, db) = (word_at(deg, a, w), word_at(deg, b, w));
                for i in 0..w {
                    da[i] = (da[i] + db[i]).min(cap);
                }
                set_word(deg, dst, w, &da);
            }
            ArxOp::Copy { dst, src } => {
                let v = word_at(deg, src, w);
                set_word(deg, dst, w, &v);
            }
            ArxOp::Shr { dst, src, k } => {
                let s = word_at(deg, src, w);
                let mut out = vec![0u32; w];
                for i in 0..w {
                    out[i] = if i + k < w { s[i + k] } else { 0 };
                }
                set_word(deg, dst, w, &out);
            }
            ArxOp::Rotl { dst, src, k } => {
                let s = word_at(deg, src, w);
                let mut out = vec![0u32; w];
                for i in 0..w {
                    out[i] = s[(i + w - k % w) % w];
                }
                set_word(deg, dst, w, &out);
            }
            ArxOp::RotlKey {
                dst,
                src,
                round_key,
                word: wk,
            } => {
                // The amount is the round-key word mod w: only its low
                // `amount_bits(w)` bits select; each selection is a
                // conjunction of literals, so the bound adds their
                // degrees.
                let s = word_at(deg, src, w);
                let rk = &rk_deg[round_key];
                let lo = wk * w;
                let sel: u32 = rk[lo..lo + amount_bits(w)].iter().sum();
                let m = s.iter().copied().max().unwrap_or(0);
                let out = vec![(m + sel).min(cap); w];
                set_word(deg, dst, w, &out);
            }
            ArxOp::RotlReg { dst, src, amt } => {
                let s = word_at(deg, src, w);
                let av = word_at(deg, amt, w);
                let sel: u32 = av[..amount_bits(w)].iter().sum();
                let m = s.iter().copied().max().unwrap_or(0);
                let out = vec![(m + sel).min(cap); w];
                set_word(deg, dst, w, &out);
            }
            ArxOp::XorConst { .. } => {
                // XOR with a constant: no degree change.
            }
            ArxOp::AddConst { dst, .. } => {
                let da = word_at(deg, dst, w);
                let zeros = vec![0u32; w];
                let mut out = da.clone();
                add_bits(&mut out, &da, &zeros);
                set_word(deg, dst, w, &out);
            }
            ArxOp::XorKey {
                dst,
                round_key,
                word: wk,
            } => {
                let mut da = word_at(deg, dst, w);
                let rk = &rk_deg[round_key];
                let lo = wk * w;
                for i in 0..w {
                    da[i] = da[i].max(rk[lo + i]).min(cap);
                }
                set_word(deg, dst, w, &da);
            }
            ArxOp::AddKey {
                dst,
                round_key,
                word: wk,
            } => {
                let da = word_at(deg, dst, w);
                let rk = &rk_deg[round_key];
                let lo = wk * w;
                let db = rk[lo..lo + w].to_vec();
                let mut out = da.clone();
                add_bits(&mut out, &da, &db);
                set_word(deg, dst, w, &out);
            }
            // Multiplication (and IDEA's modular multiplication) and the
            // dynamic-addressing ops: the bound saturates. A tight
            // per-bit product/carry/reduction bound is future work, and
            // saturation is the sound, honest screen outcome for
            // degree-destroying ops. The dynamic ops are refused before
            // the analysis; if one is ever reached, saturation (whole
            // state for the store, whose target cell is data-dependent)
            // keeps the result sound.
            ArxOp::Mul { dst, .. } | ArxOp::MulMod65537 { dst, .. } => {
                for d in deg[dst * w..(dst + 1) * w].iter_mut() {
                    *d = cap;
                }
            }
            ArxOp::LoadDyn { dst, .. } => {
                for d in deg[dst * w..(dst + 1) * w].iter_mut() {
                    *d = cap;
                }
            }
            ArxOp::StoreDyn { .. } => {
                for d in deg.iter_mut() {
                    *d = cap;
                }
            }
        }
    }
}

/// The per-bit degree bounds of every round key the schedule produces.
fn schedule_degrees(p: &Primitive, sbox_degrees: &[u32]) -> Vec<Vec<u32>> {
    let rkb = p.key_schedule.round_key_bits();
    let n = p.key_schedule.num_round_keys();
    match &p.key_schedule {
        KeySchedule::Independent { .. } | KeySchedule::Linear { .. } => {
            // Every round-key bit is the key bit itself (Independent) or
            // a GF(2)-linear combination of key bits (Linear): degree 1.
            vec![vec![1; rkb]; n]
        }
        KeySchedule::Nonlinear {
            state_bits,
            steps,
            extract_offset,
            ..
        } => {
            let cap = (p.block_bits + p.key_bits) as u32;
            // The key register starts at the master key (degree 1), the
            // remaining bits zero; the steps' layers propagate exactly
            // as the cipher's (they carry no key operands).
            let mut reg = vec![0u32; *state_bits];
            for d in reg.iter_mut().take(p.key_bits) {
                *d = 1;
            }
            let window = |reg: &[u32]| reg[*extract_offset..*extract_offset + rkb].to_vec();
            let mut rks = vec![window(&reg)];
            for step in steps {
                for l in step {
                    apply_layer(l, &mut reg, sbox_degrees, &[], cap);
                }
                for d in reg.iter_mut() {
                    *d = (*d).min(cap);
                }
                rks.push(window(&reg));
            }
            rks
        }
    }
}

/// Run the structural screen on `p`. The caller must have checked
/// [`refusal`] (the lane wrapper does); the analysis itself is
/// panic-free for well-formed descriptions (`guarded` catches the rest).
pub fn analyze(p: &Primitive) -> AlgebraicReport {
    let cap = (p.block_bits + p.key_bits) as u32;
    let sbox_degrees: Vec<u32> = p.sboxes.iter().map(sbox_anf_degree).collect();
    let rk_deg = schedule_degrees(p, &sbox_degrees);

    // Input alphabet: plaintext bits degree 1, scratch temporaries
    // zero-initialised (degree 0).
    let mut deg = vec![0u32; p.state_bits()];
    for d in deg.iter_mut().take(p.block_bits) {
        *d = 1;
    }

    let mut per_round_max_degree = Vec::with_capacity(p.rounds.len());
    for r in &p.rounds {
        for l in &r.layers {
            apply_layer(l, &mut deg, &sbox_degrees, &rk_deg, cap);
        }
        for d in deg.iter_mut() {
            *d = (*d).min(cap);
        }
        per_round_max_degree.push(deg[..p.block_bits].iter().copied().max().unwrap_or(0) as usize);
    }

    // Feed-forward onto the output.
    match p.feed_forward {
        FeedForward::None => {}
        FeedForward::Xor => {
            // Output = state ⊕ input block: the block bits are degree-1
            // plaintext functions.
            for d in deg[..p.block_bits].iter_mut() {
                *d = (*d).max(1);
            }
        }
        FeedForward::AddWords { word_bits } => {
            let w = word_bits;
            for r in 0..p.block_bits / w {
                let da = deg[r * w..(r + 1) * w].to_vec();
                let ones = vec![1u32; w];
                let mut out = da.clone();
                add_bits(&mut out, &da, &ones);
                deg[r * w..(r + 1) * w].copy_from_slice(&out);
            }
        }
    }
    for d in deg.iter_mut() {
        *d = (*d).min(cap);
    }

    let final_max_degree = deg[..p.block_bits].iter().copied().max().unwrap_or(0) as usize;
    let saturated =
        per_round_max_degree.iter().any(|&d| d >= cap as usize) || final_max_degree >= cap as usize;
    let regime = if final_max_degree >= cap as usize {
        XslRegime::Saturated
    } else if final_max_degree <= 2 {
        XslRegime::Quadratic
    } else if final_max_degree <= 8 {
        XslRegime::LowDegree
    } else {
        XslRegime::HigherDegree
    };

    AlgebraicReport {
        rounds: p.rounds.len(),
        sbox_degrees,
        per_round_max_degree,
        final_max_degree,
        cap: cap as usize,
        saturated,
        regime,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sbox::Sbox;
    use crate::cryptanalysis::sym_ir::primitives::{aes128, kasumi::kasumi, misty1::misty1};
    use crate::cryptanalysis::sym_ir::{Codec, FeedForward, KeySchedule, Kind, Round, SboxId};

    /// The KAT anchor: the AES S-box's algebraic degree is 7 — the
    /// classic published value the whole algebraic-AES literature is
    /// built on (Courtois–Pieprzyk 2002 single out Rijndael's S-box
    /// among the "bad" ones; the degree-7 value is standard).
    #[test]
    fn aes_sbox_degree_is_seven() {
        let p = aes128::reduced(3, true);
        let r = analyze(&p);
        assert_eq!(r.sbox_degrees.len(), 1);
        assert_eq!(r.sbox_degrees[0], 7, "AES S-box ANF degree");
        // Round 1: S-box composition over degree-1 plaintext bits gives
        // 7·1 = 7; round 2: 7·7 = 49; round 3: 7·49 = 343, capped at
        // block+key = 256 — saturation from round 3 on.
        assert_eq!(r.per_round_max_degree[0], 7);
        assert_eq!(r.per_round_max_degree[1], 49);
        assert_eq!(r.per_round_max_degree[2], 256);
        assert!(r.saturated);
        assert_eq!(r.regime, XslRegime::Saturated);
        assert_eq!(r.cap, 256);
    }

    /// A purely affine primitive (XOR/rotate/key-XOR only — no S-box,
    /// no addition) keeps degree 1 throughout: the bound model's
    /// degree-neutral rules.
    #[test]
    fn affine_primitive_stays_degree_one() {
        let p = affine_synthetic();
        p.validate().expect("test primitive validates");
        let r = analyze(&p);
        assert!(r.sbox_degrees.is_empty());
        assert_eq!(r.per_round_max_degree, vec![1; 4]);
        assert_eq!(r.final_max_degree, 1);
        assert_eq!(r.regime, XslRegime::Quadratic);
        assert!(!r.saturated);
    }

    /// Degree composition through repeated S-box rounds: a degree-3
    /// table gives 3, then 3·3 = 9, then 3·9 = 27 — the composition
    /// bound in action.
    #[test]
    fn sbox_degree_composes_multiplicatively() {
        let p = sbox_synthetic();
        p.validate().expect("test primitive validates");
        let r = analyze(&p);
        assert_eq!(r.sbox_degrees[0], 3, "x0·x1·x2 output bit");
        assert_eq!(r.per_round_max_degree, vec![3, 9, 27]);
        assert_eq!(r.final_max_degree, 27);
        assert_eq!(r.regime, XslRegime::HigherDegree);
    }

    /// MISTY1 exercises the `Nonlinear` key-schedule path: the key
    /// register is propagated through the schedule steps, and the
    /// analysis runs to a sane report.
    #[test]
    fn misty1_nonlinear_schedule_runs() {
        let p = misty1();
        let r = analyze(&p);
        assert_eq!(r.rounds, p.rounds.len());
        assert_eq!(r.cap, p.block_bits + p.key_bits);
        assert!(!r.sbox_degrees.is_empty());
        assert!(r.sbox_degrees.iter().all(|&d| (1..=9).contains(&d)));
        assert_eq!(r.per_round_max_degree.len(), r.rounds);
        assert!(r.final_max_degree <= r.cap);
    }

    /// KASUMI (Independent schedule, 3-bit S-box fields): smoke test of
    /// the word-level path.
    #[test]
    fn kasumi_runs() {
        let p = kasumi();
        let r = analyze(&p);
        assert_eq!(r.rounds, p.rounds.len());
        assert!(r.final_max_degree <= r.cap);
    }

    /// The refusals: non-square S-box lookups and dynamic table
    /// addressing are reported, not analysed.
    #[test]
    fn refusals_are_reported() {
        let mut p = affine_synthetic();
        p.rounds[0].layers[0] = Layer::SboxLookup {
            sbox: SboxId(0),
            in_offset: 0,
            out_offset: 0,
        };
        p.sboxes = vec![Sbox::new(4, 8, (0..16u32).map(|x| x * 17 % 256).collect()).unwrap()];
        assert!(refusal(&p).is_some(), "SboxLookup refused");

        let mut q = affine_synthetic();
        q.rounds[0].layers[0] = Layer::Arx {
            word_bits: 16,
            ops: vec![ArxOp::LoadDyn {
                dst: 0,
                table_base: 0,
                index_reg: 1,
                cells: 2,
            }],
        };
        assert!(refusal(&q).is_some(), "LoadDyn refused");
        assert!(
            refusal(&affine_synthetic()).is_none(),
            "clean description passes"
        );
    }

    /// A 32-bit affine primitive: 2×16-bit registers, four rounds of
    /// key-XOR + rotate + XOR — no S-box, no addition.
    fn affine_synthetic() -> Primitive {
        let round = |rk: usize| Round {
            layers: vec![Layer::Arx {
                word_bits: 16,
                ops: vec![
                    ArxOp::XorKey {
                        dst: 0,
                        round_key: rk,
                        word: 0,
                    },
                    ArxOp::Rotl {
                        dst: 1,
                        src: 1,
                        k: 5,
                    },
                    ArxOp::Xor { dst: 0, a: 0, b: 1 },
                ],
            }],
        };
        Primitive {
            name: "ALG-TEST-AFFINE".into(),
            block_bits: 32,
            key_bits: 64,
            scratch_bits: 0,
            block_codec: Codec::little(16),
            key_codec: Codec::little(16),
            sboxes: vec![],
            rounds: (0..4).map(round).collect(),
            key_schedule: KeySchedule::Independent {
                round_keys: 4,
                round_key_bits: 16,
            },
            feed_forward: FeedForward::None,
            kind: Kind::Arx,
        }
    }

    /// A 32-bit primitive whose rounds are eight parallel 4-bit
    /// S-boxes of degree 3 (output bit 3 = x0·x1·x2).
    fn sbox_synthetic() -> Primitive {
        // table[x] = (x with bit 3 replaced by x0·x1·x2) — output bit 3
        // is exactly the degree-3 monomial (replacing, not OR-ing: bit 3
        // of x is x3, and x3 ∨ x0x1x2 would carry degree 4); the other
        // output bits are projections.
        let table: Vec<u32> = (0..16u32)
            .map(|x| {
                let mono = (x & 1) & ((x >> 1) & 1) & ((x >> 2) & 1);
                (x & !8u32) | (mono << 3)
            })
            .collect();
        Primitive {
            name: "ALG-TEST-SBOX".into(),
            block_bits: 32,
            key_bits: 32,
            scratch_bits: 0,
            block_codec: Codec::little(16),
            key_codec: Codec::little(16),
            sboxes: vec![Sbox::new(4, 4, table).unwrap()],
            rounds: vec![
                Round {
                    layers: vec![Layer::SboxParallel {
                        sbox: SboxId(0),
                        width_bits: 4,
                        count: 8,
                        bit_offset: 0,
                    }],
                };
                3
            ],
            key_schedule: KeySchedule::Independent {
                round_keys: 1,
                round_key_bits: 32,
            },
            feed_forward: FeedForward::None,
            kind: Kind::Spn,
        }
    }
}
