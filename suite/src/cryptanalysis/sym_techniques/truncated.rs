//! Truncated-differential activity screen over the
//! [`sym_ir`](crate::cryptanalysis::sym_ir) cipher IR.
//!
//! A truncated differential (Knudsen, *Truncated and Higher Order
//! Differentials*, FSE 1995) relaxes the differential's output
//! difference to a *mask*: only which state bits may change is
//! specified, not how. The standard first-pass resistance indicator
//! for such characteristics is the **active S-box count** — how many
//! S-boxes a difference must activate per round — because every
//! active S-box contributes at least one bit of nonlinearity to
//! propagate through.
//!
//! This lane is the **structural screen**: for every single-bit input
//! difference (plaintext bit flipped, key held), it propagates the
//! *possibility mask* — the set of state bits that MAY change — through
//! the description's layers, counting the active S-box cells and the
//! final block-bit activity. The propagation rules are sound
//! over-approximations (a real difference may propagate through less):
//!
//! * [`Layer::SboxParallel`]: any active input bit in a cell activates
//!   **all** of the cell's output bits (any S-box output bit may change
//!   under some nonzero input difference); the cell counts as active.
//! * [`Layer::LinearGf2`]: output bit `i` is active iff the row's
//!   support meets the input mask (a linear map propagates the change
//!   vector linearly — the OR over the row is exact for the support).
//! * [`Layer::Permute`]: pure relabelling.
//! * [`Layer::AddRoundKey`], [`Layer::AddConst`], [`ArxOp::XorKey`],
//!   [`ArxOp::XorConst`]: key/constant bits carry no plaintext
//!   difference — the mask is unchanged.
//! * [`ArxOp::Xor`], [`ArxOp::And`]: per-bit OR (the And case is
//!   conservative: a change needs the other operand to be 1, which the
//!   mask cannot see).
//! * [`ArxOp::Add`], [`ArxOp::AddConst`], [`ArxOp::AddKey`]: the carry
//!   chain — output bit `j` depends on operand bits `0..=j`, so the
//!   mask is the **prefix OR**: a change at bit `i` can reach every bit
//!   `≥ i`.
//! * [`ArxOp::Rotl`], [`ArxOp::Shr`], [`ArxOp::Copy`]: relabelling.
//! * [`ArxOp::RotlKey`], [`ArxOp::RotlReg`]: the rotation amount is
//!   key/state-dependent and unknown structurally — an active source
//!   saturates the whole word (the support survives an unknown rotation,
//!   but its position does not).
//! * [`ArxOp::Mul`], [`ArxOp::MulMod65537`]: an active operand
//!   saturates the output word (multiplication diffuses).
//!
//! # What the screen does and does not say
//!
//! It reports, over the exhaustive single-bit-difference sample: the
//! minimum total active-S-box count, the minimum final block activity
//! (ties broken by activity), the per-round activity profile of the
//! argmin pattern, and how many patterns saturate the output. A HIGH
//! minimum active-S-box count is the meaningful signal (every truncated
//! characteristic from a single-bit difference must activate at least
//! that many S-boxes); a LOW one flags structures worth a dedicated
//! truncated-differential search. It is an indicator, not a proof:
//! unstructured multi-bit differences may do better than the sample, and
//! "not found" proves nothing about security.
//!
//! `SboxLookup`, `LoadDyn` and `StoreDyn` follow the established lane
//! treatment (the impossible-differential, trail-search, MITM and
//! algebraic analyses refuse them too): the lane returns `unsupported`.
//!
//! The propagation algebra used here (mask ORs, carry prefix-ORs,
//! relabellings) is textbook possibility-propagation — no new
//! mathematical result, so no formalisation obligation arises.

use crate::cryptanalysis::sym_ir::{ArxOp, Layer, Primitive};

/// The screen's report for one primitive.
#[derive(Clone, Debug)]
pub struct TruncatedReport {
    /// Number of rounds propagated.
    pub rounds: usize,
    /// Number of single-bit input-difference patterns screened
    /// (= `block_bits`: exhaustive over single-bit differences).
    pub patterns: usize,
    /// The minimum total active-S-box count over the patterns (ties
    /// broken by the final activity).
    pub min_active_sboxes: usize,
    /// The minimum final block-bit activity over the patterns.
    pub min_final_activity: usize,
    /// The argmin pattern (the plaintext bit flipped).
    pub argmin_pattern_bit: usize,
    /// The per-round block-bit activity of the argmin pattern.
    pub per_round_activity: Vec<usize>,
    /// How many patterns leave every block bit active at the end.
    pub saturated_patterns: usize,
}

/// Whether the description uses structure this lane refuses, with the
/// reason (the established lane treatment of non-square S-box lookups
/// and dynamic table addressing).
pub fn refusal(p: &Primitive) -> Option<String> {
    fn check_layers(ls: &[Layer]) -> Option<String> {
        for l in ls {
            if let Layer::SboxLookup { .. } = l {
                return Some(
                    "SboxLookup layers are not supported by the truncated-differential analysis"
                        .into(),
                );
            }
            if let Layer::Arx { ops, .. } = l {
                if ops
                    .iter()
                    .any(|op| matches!(op, ArxOp::LoadDyn { .. } | ArxOp::StoreDyn { .. }))
                {
                    return Some(
                        "dynamic table addressing (LoadDyn/StoreDyn) is not supported by the \
                         truncated-differential analysis"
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

// ── mask bit helpers (the mask is a Vec<u64> over state bits) ────────────

fn bit_get(m: &[u64], i: usize) -> bool {
    m[i / 64] >> (i % 64) & 1 == 1
}

fn bit_set(m: &mut [u64], i: usize) {
    m[i / 64] |= 1u64 << (i % 64);
}

/// Any bit set in `[off, off + len)`?
fn slice_any(m: &[u64], off: usize, len: usize) -> bool {
    (0..len).any(|k| bit_get(m, off + k))
}

/// Set every bit in `[off, off + len)`.
fn slice_set_all(m: &mut [u64], off: usize, len: usize) {
    for k in 0..len {
        bit_set(m, off + k);
    }
}

/// Popcount over `[off, off + len)`.
fn slice_popcount(m: &[u64], off: usize, len: usize) -> usize {
    (0..len).filter(|&k| bit_get(m, off + k)).count()
}

// ── layer propagation ─────────────────────────────────────────────────────

/// Apply one layer's possibility-mask update to `masks`, counting the
/// active S-box cells in `sboxes`.
fn apply_layer(layer: &Layer, masks: &mut [u64], sboxes: &mut usize) {
    let state_bits = masks.len() * 64;
    match layer {
        Layer::SboxParallel {
            width_bits,
            count,
            bit_offset,
            ..
        } => {
            let w = *width_bits;
            let base = *bit_offset;
            // Read every cell's input first (the cells are disjoint,
            // but the output overwrites the input region).
            let active: Vec<bool> = (0..*count)
                .map(|c| slice_any(masks, base + c * w, w))
                .collect();
            for (c, &a) in active.iter().enumerate() {
                if a {
                    *sboxes += 1;
                    slice_set_all(masks, base + c * w, w);
                }
            }
        }
        Layer::LinearGf2 { matrix } => {
            // out bit i is active iff the row's support meets the input
            // mask. The matrix is state-square; rows may be shorter than
            // the mask word count when cols < state_bits — guard both.
            let rows = matrix.rows();
            let old = masks.to_vec();
            for i in 0..state_bits.min(rows) {
                let row = matrix.row(i);
                let mut hit = false;
                for (k, &rw) in row.iter().enumerate() {
                    if k * 64 + 64 > old.len() * 64 {
                        break;
                    }
                    if rw & old[k] != 0 {
                        hit = true;
                        break;
                    }
                }
                if hit {
                    bit_set(masks, i);
                }
            }
        }
        Layer::Permute { perm } => {
            // output bit i = input bit perm[i]
            let old = masks.to_vec();
            for (i, &src) in perm.iter().enumerate() {
                if src < old.len() * 64 && bit_get(&old, src) {
                    bit_set(masks, i);
                }
            }
        }
        Layer::AddRoundKey { .. } | Layer::AddConst { .. } => {
            // Key/constant bits carry no plaintext difference.
        }
        // Refused before the analysis (`refusal()`); if ever reached,
        // the panic becomes an `"error"` row via `guarded`, never a
        // false screen result.
        Layer::SboxLookup { .. } => {
            unreachable!("refusal() rejects SboxLookup before the analysis")
        }
        Layer::Arx { word_bits, ops } => apply_arx(*word_bits, ops, masks),
    }
}

/// Register `r`'s mask slice (`[r·w, (r+1)·w)`) as a `Vec<bool>`.
fn reg_mask(masks: &[u64], r: usize, w: usize, state_bits: usize) -> Vec<bool> {
    (0..w)
        .map(|k| r * w + k < state_bits && bit_get(masks, r * w + k))
        .collect()
}

/// Write a `Vec<bool>` into register `r`'s mask slice.
fn set_reg_mask(masks: &mut [u64], r: usize, w: usize, v: &[bool]) {
    for (k, &b) in v.iter().enumerate() {
        if b {
            bit_set(masks, r * w + k);
        }
    }
}

/// Apply one ARX layer's ops at register granularity: register `r` is
/// the state bits `[r·w, (r+1)·w)`.
fn apply_arx(w: usize, ops: &[ArxOp], masks: &mut [u64]) {
    let state_bits = masks.len() * 64;
    for op in ops {
        match *op {
            ArxOp::Add { dst, a, b } => {
                let ra = reg_mask(masks, a, w, state_bits);
                let rb = reg_mask(masks, b, w, state_bits);
                // carry prefix OR: out_j depends on operand bits 0..=j
                let mut out = vec![false; w];
                let mut acc = false;
                for j in 0..w {
                    acc |= ra[j] || rb[j];
                    out[j] = acc;
                }
                set_reg_mask(masks, dst, w, &out);
            }
            ArxOp::Xor { dst, a, b } | ArxOp::And { dst, a, b } => {
                let ra = reg_mask(masks, a, w, state_bits);
                let rb = reg_mask(masks, b, w, state_bits);
                // And is conservative (a change needs the other operand
                // to be 1, which the mask cannot see).
                let out: Vec<bool> = (0..w).map(|j| ra[j] || rb[j]).collect();
                set_reg_mask(masks, dst, w, &out);
            }
            ArxOp::Copy { dst, src } => {
                let v = reg_mask(masks, src, w, state_bits);
                set_reg_mask(masks, dst, w, &v);
            }
            ArxOp::Shr { dst, src, k } => {
                let s = reg_mask(masks, src, w, state_bits);
                let out: Vec<bool> = (0..w)
                    .map(|j| if j + k < w { s[j + k] } else { false })
                    .collect();
                set_reg_mask(masks, dst, w, &out);
            }
            ArxOp::Rotl { dst, src, k } => {
                let s = reg_mask(masks, src, w, state_bits);
                let out: Vec<bool> = (0..w).map(|j| s[(j + w - k % w) % w]).collect();
                set_reg_mask(masks, dst, w, &out);
            }
            ArxOp::RotlKey { dst, src, .. } => {
                // The amount is a round-key word: fixed under a
                // plaintext difference but unknown structurally — an
                // active source saturates the word.
                let s = reg_mask(masks, src, w, state_bits);
                let any = s.iter().any(|&b| b);
                set_reg_mask(masks, dst, w, &vec![any; w]);
            }
            ArxOp::RotlReg { dst, src, amt } => {
                // Data-dependent amount: active source OR active amount
                // saturates the word.
                let s = reg_mask(masks, src, w, state_bits);
                let av = reg_mask(masks, amt, w, state_bits);
                let any = s.iter().any(|&b| b) || av.iter().any(|&b| b);
                set_reg_mask(masks, dst, w, &vec![any; w]);
            }
            ArxOp::XorConst { .. } | ArxOp::XorKey { .. } => {}
            ArxOp::AddConst { dst, .. } | ArxOp::AddKey { dst, .. } => {
                // Constant/key words carry no difference: the prefix OR
                // runs over the destination alone.
                let d = reg_mask(masks, dst, w, state_bits);
                let mut out = vec![false; w];
                let mut acc = false;
                for j in 0..w {
                    acc |= d[j];
                    out[j] = acc;
                }
                set_reg_mask(masks, dst, w, &out);
            }
            // Multiplication diffuses: an active operand saturates the
            // output word. The dynamic-addressing ops are refused before
            // the analysis; the defensive arms below stay sound if one is
            // ever reached (the store's target cell is data-dependent).
            ArxOp::Mul { dst, a, b } | ArxOp::MulMod65537 { dst, a, b } => {
                let ra = reg_mask(masks, a, w, state_bits);
                let rb = reg_mask(masks, b, w, state_bits);
                let any = ra.iter().any(|&x| x) || rb.iter().any(|&x| x);
                set_reg_mask(masks, dst, w, &vec![any; w]);
            }
            ArxOp::LoadDyn {
                dst,
                table_base,
                cells,
                index_reg,
            } => {
                let ir = reg_mask(masks, index_reg, w, state_bits);
                let tlen = cells
                    .saturating_mul(w)
                    .min(state_bits.saturating_sub(table_base));
                let any = ir.iter().any(|&x| x) || slice_any(masks, table_base, tlen);
                set_reg_mask(masks, dst, w, &vec![any; w]);
            }
            ArxOp::StoreDyn {
                table_base,
                cells,
                index_reg,
                src,
            } => {
                let sv = reg_mask(masks, src, w, state_bits);
                let ir = reg_mask(masks, index_reg, w, state_bits);
                let any = sv.iter().any(|&x| x) || ir.iter().any(|&x| x);
                if any {
                    // The written cell's position is data-dependent:
                    // saturate the table region conservatively.
                    let len = cells
                        .saturating_mul(w)
                        .min(state_bits.saturating_sub(table_base));
                    slice_set_all(masks, table_base, len);
                }
            }
        }
    }
}

/// Run the screen on `p`. The caller must have checked [`refusal`] (the
/// lane wrapper does).
pub fn analyze(p: &Primitive) -> TruncatedReport {
    let state_words = p.state_bits().div_ceil(64);
    let mut best: Option<(usize, usize, usize)> = None; // (sboxes, activity, pattern)
    let mut saturated_patterns = 0usize;

    for pat in 0..p.block_bits {
        let mut masks = vec![0u64; state_words];
        bit_set(&mut masks, pat);
        let mut sboxes = 0usize;
        for r in &p.rounds {
            for l in &r.layers {
                apply_layer(l, &mut masks, &mut sboxes);
            }
        }
        let activity = slice_popcount(&masks, 0, p.block_bits);
        if activity >= p.block_bits {
            saturated_patterns += 1;
        }
        let better = match &best {
            None => true,
            Some((b_s, b_a, _)) => (sboxes, activity) < (*b_s, *b_a),
        };
        if better {
            best = Some((sboxes, activity, pat));
        }
    }

    // The argmin pattern's per-round activity profile.
    let (min_sboxes, min_activity, argmin) = best.unwrap_or((0, 0, 0));
    let mut masks = vec![0u64; state_words];
    bit_set(&mut masks, argmin);
    let mut per_round_activity = Vec::with_capacity(p.rounds.len());
    for r in &p.rounds {
        let mut sboxes = 0usize;
        for l in &r.layers {
            apply_layer(l, &mut masks, &mut sboxes);
        }
        per_round_activity.push(slice_popcount(&masks, 0, p.block_bits));
    }

    TruncatedReport {
        rounds: p.rounds.len(),
        patterns: p.block_bits,
        min_active_sboxes: min_sboxes,
        min_final_activity: min_activity,
        argmin_pattern_bit: argmin,
        per_round_activity,
        saturated_patterns,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sbox::Sbox;
    use crate::cryptanalysis::sym_ir::primitives::{aes128, chacha::chacha};
    use crate::cryptanalysis::sym_ir::{
        ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Round, SboxId,
    };

    /// The AES prediction, worked out by hand: one flipped plaintext
    /// bit activates one S-box cell in round 1 (its byte goes active —
    /// 32 bits after MixColumns spreads the column), four cells in
    /// round 2 (the active byte spreads to one per column after
    /// ShiftRows), sixteen from round 3 on. Total for `reduced(3,
    /// true)`: 1 + 4 + 16 = 21 active S-boxes; the activity profile
    /// is [32, 128, 128].
    #[test]
    fn aes_reduced3_active_sbox_prediction() {
        let p = aes128::reduced(3, true);
        let r = analyze(&p);
        assert_eq!(r.patterns, 128);
        assert_eq!(r.min_active_sboxes, 21, "1 + 4 + 16 active S-boxes");
        assert_eq!(r.min_final_activity, 128);
        assert_eq!(r.per_round_activity, vec![32, 128, 128]);
        assert_eq!(r.saturated_patterns, 128, "every pattern saturates");
    }

    /// The full AES-128: rounds 3-10 all-active (16 each), so the
    /// minimum total is 1 + 4 + 8·16 = 133.
    #[test]
    fn aes128_full_active_sbox_prediction() {
        let p = aes128::aes128();
        let r = analyze(&p);
        assert_eq!(r.min_active_sboxes, 133, "1 + 4 + 8*16");
        assert_eq!(r.min_final_activity, 128);
        assert_eq!(r.per_round_activity[0], 32);
        assert_eq!(r.per_round_activity[1], 128);
    }

    /// A purely affine primitive (XOR/rotate/key-XOR — no S-box, no
    /// addition): a single-bit difference stays one bit — zero active
    /// S-boxes, minimal activity. The mask rules are exact here.
    #[test]
    fn affine_primitive_stays_minimal() {
        let p = affine_synthetic();
        p.validate().expect("test primitive validates");
        let r = analyze(&p);
        assert_eq!(r.min_active_sboxes, 0);
        assert_eq!(r.min_final_activity, 1, "Rotl relabels, never spreads");
        assert_eq!(r.saturated_patterns, 0);
    }

    /// The carry prefix OR, directly: one flipped bit at position 0 of
    /// an added register activates every bit of it (a carry can reach
    /// anywhere); a flip at position 15 activates only bit 15.
    #[test]
    fn add_carry_prefix_or_is_exact() {
        let layer = |op: ArxOp| Layer::Arx {
            word_bits: 16,
            ops: vec![op],
        };
        // reg0 bit 0: the carry reaches every bit above 0.
        let mut masks = vec![0u64; 1];
        bit_set(&mut masks, 0);
        let mut sboxes = 0;
        apply_layer(
            &layer(ArxOp::Add { dst: 0, a: 0, b: 1 }),
            &mut masks,
            &mut sboxes,
        );
        assert_eq!(slice_popcount(&masks, 0, 16), 16);
        assert_eq!(sboxes, 0);

        // reg0 bit 15: the carry stays at bit 15.
        let mut masks = vec![0u64; 1];
        bit_set(&mut masks, 15);
        let mut sboxes = 0;
        apply_layer(
            &layer(ArxOp::Add { dst: 0, a: 0, b: 1 }),
            &mut masks,
            &mut sboxes,
        );
        assert_eq!(slice_popcount(&masks, 0, 16), 1);
    }

    /// A 4-bit S-box primitive: one flipped input bit activates its
    /// cell — all 4 output bits of the cell; the other cells stay
    /// quiet. Two rounds: the active byte... (8 parallel 4-bit cells =
    /// 32 bits; one active cell's 4 bits stay within their cells under
    /// no diffusion) — 1 active S-box per round, 4 active bits.
    #[test]
    fn sbox_cell_activation_is_local_without_diffusion() {
        let p = sbox_synthetic();
        p.validate().expect("test primitive validates");
        let r = analyze(&p);
        assert_eq!(r.min_active_sboxes, 2, "one active cell per round");
        assert_eq!(r.min_final_activity, 4, "the cell's 4 output bits");
    }

    /// The refusals: non-square S-box lookups and dynamic table
    /// addressing are reported, not screened.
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

    /// ChaCha smoke: a permutation with XOR/rotate/add structure — the
    /// screen runs to a sane report (addition carries spread, so the
    /// activity is high; no exact hand prediction here).
    #[test]
    fn chacha_runs() {
        let p = chacha(4);
        let r = analyze(&p);
        assert_eq!(r.patterns, p.block_bits);
        assert!(r.min_final_activity <= p.block_bits);
        assert_eq!(r.per_round_activity.len(), r.rounds);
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
            name: "TRUNC-TEST-AFFINE".into(),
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

    /// A 32-bit primitive: three rounds of eight parallel 4-bit
    /// S-boxes (identity permutation table — bijective, any degree), no
    /// diffusion: cell activation stays local.
    fn sbox_synthetic() -> Primitive {
        Primitive {
            name: "TRUNC-TEST-SBOX".into(),
            block_bits: 32,
            key_bits: 32,
            scratch_bits: 0,
            block_codec: Codec::little(16),
            key_codec: Codec::little(16),
            sboxes: vec![Sbox::new(4, 4, (0..16u32).collect()).unwrap()],
            rounds: vec![
                Round {
                    layers: vec![Layer::SboxParallel {
                        sbox: SboxId(0),
                        width_bits: 4,
                        count: 8,
                        bit_offset: 0,
                    }],
                };
                2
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
