//! Division-property integral distinguishers.
//!
//! Two propagations over a [`Primitive`]:
//!
//! * **Bit-based** (conventional bit-based division property): Y. Todo,
//!   "Structural evaluation by generalized integral property" (EUROCRYPT
//!   2015) introduced the division property; Y. Todo and M. Morii,
//!   "Bit-based division property and application to Simon family" (FSE
//!   2016) made it bit-based; Z. Xiang, W. Zhang, Z. Bao and D. Lin,
//!   "Applying MILP method to searching integral distinguishers based on
//!   division property for 6 lightweight block ciphers" (ASIACRYPT 2016)
//!   cast the propagation as a trail search with COPY / XOR / AND rules and
//!   an S-box *division trail table*. Here the table of an S-box is computed
//!   from the algebraic normal forms of its output-coordinate products
//!   ([`division_trail_table`]): `k -> u` is a transition iff the product
//!   `prod_{i: u_i = 1} y_i(x)` contains a monomial `x^v` with `v >= k`
//!   (componentwise). The whole primitive is compiled to a netlist of S-box,
//!   XOR and AND gates (linear layers are XOR trees over copied wires; `Arx`
//!   layers with `Xor`, `And`, rotations, shifts and copies are supported
//!   directly, and modular addition `Add` / `AddConst` / `AddKey` through its
//!   carry recurrence, see [`CarryModel`]), and the question "is `e_i`
//!   reachable from the input division vector?" is a SAT instance for the
//!   repository's CDCL solver ([`crate::cryptanalysis::sat`]); unreachable
//!   means output bit `i` is balanced over the input set. Round-key and
//!   constant additions are ignored (the distinguishers are key
//!   independent); a primitive's feed-forward (ChaCha, SHA-2 Davies-Meyer)
//!   is included as a modular addition or XOR of the final state with the
//!   copied input unless [`DpOptions::feed_forward`] is cleared. The exact
//!   three-subset counterpart of this model is [`super::three_subset`].
//! * **Word-based** (conventional integral properties of J. Daemen, L.
//!   Knudsen and V. Rijmen, "The block cipher Square", FSE 1997, as used by
//!   Todo's word-based division property): every word of an S-box layer is
//!   CONST, ALL, BALANCED or UNKNOWN; bijective S-boxes keep ALL and CONST, any
//!   other S-box keeps only CONST (ALL becomes UNKNOWN), and BALANCED is
//!   destroyed; a linear layer outputs ALL from one ALL word and constants,
//!   BALANCED when no input is UNKNOWN, CONST from constants.
//!
//! Both are sound over-approximations: a bit or word reported balanced is
//! balanced over the whole input set; failure to report one is not a proof
//! that it is unbalanced.

use crate::cryptanalysis::sat::{SolveResult, Solver};
use crate::cryptanalysis::sbox::Sbox;
use crate::cryptanalysis::sym_ir::{ArxOp, FeedForward, Gf2Matrix, Layer, Primitive};
use std::collections::HashMap;

/// Why a division-property computation could not be run or finished.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum IntegralError {
    /// The primitive has a structure the propagation cannot express.
    Unsupported(String),
    /// The SAT conflict budget ran out.
    BudgetExceeded,
}

impl std::fmt::Display for IntegralError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            IntegralError::Unsupported(s) => write!(f, "unsupported: {s}"),
            IntegralError::BudgetExceeded => write!(f, "budget exceeded"),
        }
    }
}

impl std::error::Error for IntegralError {}

// ── S-box division trail table ───────────────────────────────────────────

/// Division trail table of a square S-box of width at most 10: `dt[k][u]` is
/// true iff the division vector `k` on the input can propagate to the
/// vector `u` on the output.
///
/// Computed from the ANF of each product function
/// `f_u(x) = prod_{i: u_i = 1} y_i(x)`: `dt[k][u]` iff some monomial `x^v` of
/// `f_u` has `v >= k` (every bit of `k` set in `v`). The table is monotone
/// decreasing in `k`.
pub fn division_trail_table(sbox: &Sbox) -> Vec<Vec<bool>> {
    let n = sbox.n_in() as usize;
    assert_eq!(n, sbox.n_out() as usize, "square S-box expected");
    assert!(n <= 10, "division trail table needs width <= 10");
    let size = 1usize << n;
    let mut dt = vec![vec![false; size]; size];
    for u in 0..size {
        let mut anf: Vec<u8> = (0..size)
            .map(|x| u8::from((sbox.lookup(x as u32) as usize & u) == u))
            .collect();
        for i in 0..n {
            for x in 0..size {
                if x >> i & 1 == 1 {
                    anf[x] ^= anf[x ^ (1 << i)];
                }
            }
        }
        let mut cover: Vec<bool> = anf.iter().map(|&a| a == 1).collect();
        for i in 0..n {
            for k in 0..size {
                if k >> i & 1 == 0 && cover[k | (1 << i)] {
                    cover[k] = true;
                }
            }
        }
        for (k, row) in dt.iter_mut().enumerate() {
            row[u] = cover[k];
        }
    }
    dt
}

/// Minimal infeasible input vectors `k0` for each output pattern `u`: the
/// clause "not (output = u and input >= k0)" for each pair is exactly the
/// complement of the division trail table.
fn minimal_forbidden(dt: &[Vec<bool>], n: usize) -> Vec<(usize, usize)> {
    let size = 1usize << n;
    let mut out = Vec::new();
    for u in 0..size {
        for k in 0..size {
            if dt[k][u] {
                continue;
            }
            let minimal = (0..n).all(|i| k >> i & 1 == 0 || dt[k & !(1 << i)][u]);
            if minimal {
                out.push((u, k));
            }
        }
    }
    out
}

// ── Model options ────────────────────────────────────────────────────────

/// How the carry of an `n`-bit modular addition `s = x + y mod 2^n` is
/// decomposed into COPY / AND / XOR operations. Every decomposition computes
/// the same function, so each gives a sound division-property model; they
/// differ in precision because the shared inputs are copied differently.
///
/// The carry recurrence is `c_0 = 0`, `s_i = x_i ^ y_i ^ c_i`,
/// `c_{i+1} = maj(x_i, y_i, c_i)`; the approach of expressing modular
/// addition through its carry recurrence in a bit-based division-property
/// model for ARX ciphers is that of L. Sun, W. Wang, M. Wang, "MILP-aided
/// bit-based division property for primitives with non-bit-permutation
/// linear layers / ARX ciphers" (2017); the two exact gate decompositions
/// below are this crate's own choices and are not claimed to equal the
/// paper's.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CarryModel {
    /// `s_i = x ^ y ^ c` (one 3-input XOR), `c' = xy ^ xc ^ yc` (the ANF
    /// of the majority function; three ANDs, every operand copied three
    /// ways).
    Majority,
    /// `t = x ^ y`, `s = t ^ c`, `c' = xy ^ t c` (two ANDs, every operand
    /// copied two ways).
    SharedXor,
}

/// How round-key (and constant) bits enter the netlist.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum KeyModel {
    /// Key bits are unknown constants that are not tracked (conventional
    /// division property: key independent).
    Constant,
    /// Every key bit and every known-one constant bit is a fresh netlist
    /// input wire. Needed by the exact three-subset model, which must
    /// know which key monomials a trail picks; the conventional model gives
    /// identical results in this mode (the wires are forced to division
    /// vector 0).
    Variables,
}

/// Options of the netlist compilation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DpOptions {
    /// Carry decomposition of modular additions.
    pub carry: CarryModel,
    /// Include the primitive's feed-forward (`Xor` / `AddWords`) in the
    /// model. `false` analyses the core permutation only.
    pub feed_forward: bool,
    /// Key handling.
    pub keys: KeyModel,
}

impl Default for DpOptions {
    fn default() -> Self {
        DpOptions {
            carry: CarryModel::Majority,
            feed_forward: true,
            keys: KeyModel::Constant,
        }
    }
}

// ── Netlist ──────────────────────────────────────────────────────────────

pub(super) enum Gate {
    Sbox {
        ins: Vec<usize>,
        outs: Vec<usize>,
        table: usize,
    },
    Xor {
        ins: Vec<usize>,
        out: usize,
    },
    And {
        a: usize,
        b: usize,
        out: usize,
    },
}

/// A round-key bit used as a netlist input in [`KeyModel::Variables`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct KeyVar {
    /// Round-key index.
    pub round_key: usize,
    /// Bit inside the round key.
    pub bit: usize,
}

pub(super) struct Netlist {
    pub(super) n_wires: usize,
    pub(super) gates: Vec<Gate>,
    pub(super) inputs: Vec<usize>,
    pub(super) outputs: Vec<Option<usize>>,
    /// Minimal forbidden `(u, k)` pairs of the S-boxes used (by
    /// `Gate::Sbox::table`), conventional model.
    tables: Vec<Vec<(usize, usize)>>,
    /// ANF coefficient tables `coef[k][u]` of the S-boxes used (exact
    /// model).
    pub(super) coef: Vec<Vec<Vec<bool>>>,
    pub(super) widths: Vec<usize>,
    /// Key-bit input wires.
    pub(super) key_inputs: Vec<(usize, KeyVar)>,
    /// Known-one constant input wires.
    pub(super) const_inputs: Vec<usize>,
}

/// A bit during compilation: a known zero, a constant the netlist cannot
/// evaluate (key or round-constant dependent), or a wire.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Bit {
    Zero,
    Konst,
    Wire(usize),
}

fn bit_of(w: Option<usize>, kd: bool) -> Bit {
    match (w, kd) {
        (Some(x), _) => Bit::Wire(x),
        (None, true) => Bit::Konst,
        (None, false) => Bit::Zero,
    }
}

fn bit_out(b: Bit) -> (Option<usize>, bool) {
    match b {
        Bit::Wire(x) => (Some(x), false),
        Bit::Konst => (None, true),
        Bit::Zero => (None, false),
    }
}

impl Netlist {
    fn new_wire(&mut self) -> usize {
        self.n_wires += 1;
        self.n_wires - 1
    }

    fn xor(&mut self, ins: Vec<usize>) -> Option<usize> {
        match ins.len() {
            0 => None,
            1 => Some(ins[0]),
            _ => {
                let out = self.new_wire();
                self.gates.push(Gate::Xor { ins, out });
                Some(out)
            }
        }
    }

    /// XOR of bits. Constants carry no division vector, so they drop out
    /// next to a wire; the result is a constant only if all operands are.
    fn bxor(&mut self, bits: &[Bit]) -> Bit {
        let wires: Vec<usize> = bits
            .iter()
            .filter_map(|b| match b {
                Bit::Wire(w) => Some(*w),
                _ => None,
            })
            .collect();
        if let Some(w) = self.xor(wires) {
            Bit::Wire(w)
        } else if bits.contains(&Bit::Konst) {
            Bit::Konst
        } else {
            Bit::Zero
        }
    }

    /// AND of bits: a known zero kills; an unknown constant may be 1, so
    /// the wire passes through (and remains a consumer).
    fn band(&mut self, a: Bit, b: Bit) -> Bit {
        match (a, b) {
            (Bit::Zero, _) | (_, Bit::Zero) => Bit::Zero,
            (Bit::Konst, Bit::Konst) => Bit::Konst,
            (Bit::Konst, Bit::Wire(w)) | (Bit::Wire(w), Bit::Konst) => Bit::Wire(w),
            (Bit::Wire(x), Bit::Wire(y)) => {
                let out = self.new_wire();
                self.gates.push(Gate::And { a: x, b: y, out });
                Bit::Wire(out)
            }
        }
    }

    fn key_wire(&mut self, round_key: usize, bit: usize) -> Bit {
        let w = self.new_wire();
        self.key_inputs.push((w, KeyVar { round_key, bit }));
        Bit::Wire(w)
    }

    fn const_wire(&mut self) -> Bit {
        let w = self.new_wire();
        self.const_inputs.push(w);
        Bit::Wire(w)
    }

    /// `a + b mod 2^w` through the carry recurrence of `carry`.
    fn add_words(&mut self, a: &[Bit], b: &[Bit], carry: CarryModel) -> Vec<Bit> {
        let w = a.len();
        let mut c = Bit::Zero;
        let mut out = Vec::with_capacity(w);
        for i in 0..w {
            let (x, y) = (a[i], b[i]);
            match carry {
                CarryModel::Majority => {
                    out.push(self.bxor(&[x, y, c]));
                    if i + 1 < w {
                        let xy = self.band(x, y);
                        let xc = self.band(x, c);
                        let yc = self.band(y, c);
                        c = self.bxor(&[xy, xc, yc]);
                    }
                }
                CarryModel::SharedXor => {
                    let t = self.bxor(&[x, y]);
                    out.push(self.bxor(&[t, c]));
                    if i + 1 < w {
                        let xy = self.band(x, y);
                        let tc = self.band(t, c);
                        c = self.bxor(&[xy, tc]);
                    }
                }
            }
        }
        out
    }
}

fn build_netlist(p: &Primitive, rounds: usize) -> Result<Netlist, IntegralError> {
    build_netlist_with(p, rounds, &DpOptions::default())
}

pub(super) fn build_netlist_with(
    p: &Primitive,
    rounds: usize,
    opts: &DpOptions,
) -> Result<Netlist, IntegralError> {
    if rounds == 0 || rounds > p.num_rounds() {
        return Err(IntegralError::Unsupported(
            "round count out of range".into(),
        ));
    }
    let vars = opts.keys == KeyModel::Variables;
    let sb = p.state_bits();
    let rkb = p.key_schedule.round_key_bits();
    let mut net = Netlist {
        n_wires: 0,
        gates: Vec::new(),
        inputs: Vec::new(),
        outputs: Vec::new(),
        tables: vec![Vec::new(); p.sboxes.len()],
        coef: vec![Vec::new(); p.sboxes.len()],
        widths: vec![0; p.sboxes.len()],
        key_inputs: Vec::new(),
        const_inputs: Vec::new(),
    };
    let mut have_table = vec![false; p.sboxes.len()];
    let mut st: Vec<Option<usize>> = vec![None; sb];
    // A `None` wire is a constant. `st_kd[i]` tells which constant: `false`
    // is a known zero (zero-initialised scratch, `Shr` fill); `true` is a
    // constant the netlist cannot evaluate, i.e. one that depends on a round
    // key or a round constant (`XorKey`, `XorConst`, `AddRoundKey`,
    // `AddConst` on a constant wire). ANDing a data wire with a known zero
    // kills it; ANDing with an unknown constant may pass it unchanged, so
    // the wire must stay a consumer. In `KeyModel::Variables` mode keys and
    // known-one constants are explicit wires instead.
    let mut st_kd: Vec<bool> = vec![false; sb];
    for slot in st.iter_mut().take(p.block_bits) {
        let w = net.new_wire();
        net.inputs.push(w);
        *slot = Some(w);
    }
    for r in &p.rounds[..rounds] {
        for l in &r.layers {
            match l {
                Layer::AddRoundKey {
                    bit_offset,
                    round_key,
                } => {
                    let end = (bit_offset + rkb).min(sb);
                    for i in *bit_offset..end {
                        if vars {
                            let k = net.key_wire(*round_key, i - bit_offset);
                            let cur = bit_of(st[i], st_kd[i]);
                            let v = net.bxor(&[cur, k]);
                            (st[i], st_kd[i]) = bit_out(v);
                        } else if st[i].is_none() {
                            st_kd[i] = true;
                        }
                    }
                }
                Layer::AddConst {
                    bit_offset,
                    bits,
                    value,
                } => {
                    let end = (bit_offset + bits).min(sb);
                    for i in *bit_offset..end {
                        if vars {
                            if value >> (i - bit_offset) & 1 == 1 {
                                let k = net.const_wire();
                                let cur = bit_of(st[i], st_kd[i]);
                                let v = net.bxor(&[cur, k]);
                                (st[i], st_kd[i]) = bit_out(v);
                            }
                        } else if st[i].is_none() {
                            st_kd[i] = true;
                        }
                    }
                }
                Layer::Permute { perm } => {
                    st = perm.iter().map(|&q| st[q]).collect();
                    st_kd = perm.iter().map(|&q| st_kd[q]).collect();
                }
                Layer::LinearGf2 { matrix } => {
                    let old = st.clone();
                    let old_kd = st_kd.clone();
                    for (i, slot) in st.iter_mut().enumerate() {
                        let ins: Vec<usize> = (0..sb)
                            .filter(|&j| matrix.get(i, j))
                            .filter_map(|j| old[j])
                            .collect();
                        *slot = net.xor(ins);
                        st_kd[i] = slot.is_none()
                            && (0..sb).any(|j| matrix.get(i, j) && old[j].is_none() && old_kd[j]);
                    }
                }
                Layer::SboxParallel {
                    sbox,
                    width_bits,
                    count,
                    bit_offset,
                } => {
                    let id = sbox.0;
                    if !have_table[id] {
                        let dt = division_trail_table(&p.sboxes[id]);
                        net.tables[id] = minimal_forbidden(&dt, *width_bits);
                        net.coef[id] = anf_coefficient_table(&p.sboxes[id]);
                        net.widths[id] = *width_bits;
                        have_table[id] = true;
                    }
                    for j in 0..*count {
                        let off = bit_offset + j * width_bits;
                        let ins: Option<Vec<usize>> =
                            (0..*width_bits).map(|i| st[off + i]).collect();
                        let ins = ins.ok_or_else(|| {
                            IntegralError::Unsupported("S-box input is a constant wire".into())
                        })?;
                        let outs: Vec<usize> = (0..*width_bits).map(|_| net.new_wire()).collect();
                        for (i, &o) in outs.iter().enumerate() {
                            st[off + i] = Some(o);
                            st_kd[off + i] = false;
                        }
                        net.gates.push(Gate::Sbox {
                            ins,
                            outs,
                            table: id,
                        });
                    }
                }
                Layer::SboxLookup { .. } => {
                    return Err(IntegralError::Unsupported(
                        "SboxLookup layers are not supported by the division-property analysis"
                            .into(),
                    ));
                }
                Layer::Arx { word_bits, ops } => {
                    let w = *word_bits;
                    let regs = sb / w;
                    let mut rg: Vec<Vec<Bit>> = (0..regs)
                        .map(|r| {
                            (r * w..(r + 1) * w)
                                .map(|i| bit_of(st[i], st_kd[i]))
                                .collect()
                        })
                        .collect();
                    for op in ops {
                        let (dst, val): (usize, Vec<Bit>) = match *op {
                            ArxOp::Rotl { dst, src, k } => {
                                (dst, (0..w).map(|b| rg[src][(b + w - k % w) % w]).collect())
                            }
                            ArxOp::RotlKey { .. } | ArxOp::RotlReg { .. } => {
                                return Err(IntegralError::Unsupported(
                                    "dynamic rotation is not supported by the division-property analysis".into(),
                                ));
                            }
                            ArxOp::MulMod65537 { .. } => {
                                return Err(IntegralError::Unsupported(
                                    "modular multiplication is not supported by the division-property analysis".into(),
                                ));
                            }
                            ArxOp::Mul { .. } => {
                                return Err(IntegralError::Unsupported(
                                    "multiplication is not supported by the division-property analysis".into(),
                                ));
                            }
                            ArxOp::LoadDyn { .. } | ArxOp::StoreDyn { .. } => {
                                return Err(IntegralError::Unsupported(
                                    "dynamic table addressing is not supported by the division-property analysis".into(),
                                ));
                            }
                            ArxOp::Shr { dst, src, k } => (
                                dst,
                                (0..w)
                                    .map(|b| if b + k < w { rg[src][b + k] } else { Bit::Zero })
                                    .collect(),
                            ),
                            ArxOp::Copy { dst, src } => (dst, rg[src].clone()),
                            ArxOp::Xor { dst, a, b } => {
                                let v = (0..w)
                                    .map(|i| {
                                        let (x, y) = (rg[a][i], rg[b][i]);
                                        net.bxor(&[x, y])
                                    })
                                    .collect();
                                (dst, v)
                            }
                            ArxOp::And { dst, a, b } => {
                                let v = (0..w)
                                    .map(|i| {
                                        let (x, y) = (rg[a][i], rg[b][i]);
                                        net.band(x, y)
                                    })
                                    .collect();
                                (dst, v)
                            }
                            ArxOp::XorConst { dst, value } => {
                                let v = (0..w)
                                    .map(|i| {
                                        let cur = rg[dst][i];
                                        if vars {
                                            if value >> i & 1 == 1 {
                                                let k = net.const_wire();
                                                net.bxor(&[cur, k])
                                            } else {
                                                cur
                                            }
                                        } else if cur == Bit::Zero {
                                            Bit::Konst
                                        } else {
                                            cur
                                        }
                                    })
                                    .collect();
                                (dst, v)
                            }
                            ArxOp::XorKey {
                                dst,
                                round_key,
                                word,
                            } => {
                                let v = (0..w)
                                    .map(|i| {
                                        let cur = rg[dst][i];
                                        if vars {
                                            let k = net.key_wire(round_key, word * w + i);
                                            net.bxor(&[cur, k])
                                        } else if cur == Bit::Zero {
                                            Bit::Konst
                                        } else {
                                            cur
                                        }
                                    })
                                    .collect();
                                (dst, v)
                            }
                            ArxOp::Add { dst, a, b } => {
                                let (x, y) = (rg[a].clone(), rg[b].clone());
                                (dst, net.add_words(&x, &y, opts.carry))
                            }
                            ArxOp::AddConst { dst, value } => {
                                let cb: Vec<Bit> = (0..w)
                                    .map(|i| {
                                        if value >> i & 1 == 0 {
                                            Bit::Zero
                                        } else if vars {
                                            net.const_wire()
                                        } else {
                                            Bit::Konst
                                        }
                                    })
                                    .collect();
                                let x = rg[dst].clone();
                                (dst, net.add_words(&x, &cb, opts.carry))
                            }
                            ArxOp::AddKey {
                                dst,
                                round_key,
                                word,
                            } => {
                                let kb: Vec<Bit> = (0..w)
                                    .map(|i| {
                                        if vars {
                                            net.key_wire(round_key, word * w + i)
                                        } else {
                                            Bit::Konst
                                        }
                                    })
                                    .collect();
                                let x = rg[dst].clone();
                                (dst, net.add_words(&x, &kb, opts.carry))
                            }
                        };
                        rg[dst] = val;
                    }
                    for (r, reg) in rg.iter().enumerate() {
                        for (i, &b) in reg.iter().enumerate() {
                            (st[r * w + i], st_kd[r * w + i]) = bit_out(b);
                        }
                    }
                }
            }
        }
    }
    let mut out: Vec<Bit> = (0..p.block_bits).map(|i| bit_of(st[i], st_kd[i])).collect();
    if opts.feed_forward {
        let inp: Vec<Bit> = net.inputs.iter().map(|&w| Bit::Wire(w)).collect();
        match p.feed_forward {
            FeedForward::None => {}
            FeedForward::Xor => {
                out = (0..p.block_bits)
                    .map(|i| net.bxor(&[out[i], inp[i]]))
                    .collect();
            }
            FeedForward::AddWords { word_bits } => {
                let mut res = Vec::with_capacity(p.block_bits);
                for j in 0..p.block_bits / word_bits {
                    let r = j * word_bits..(j + 1) * word_bits;
                    res.extend(net.add_words(&out[r.clone()], &inp[r], opts.carry));
                }
                out = res;
            }
        }
    }
    net.outputs = out.into_iter().map(|b| bit_out(b).0).collect();
    Ok(net)
}

/// ANF coefficient table of a square S-box of width at most 10:
/// `coef[k][u]` is the coefficient of the monomial `x^k` in the product
/// function `prod_{i: u_i = 1} y_i(x)`. This is the exact (three-subset
/// without unknown subset) transition relation `k -> u` of an S-box, as
/// opposed to [`division_trail_table`], which is its up-closure.
pub fn anf_coefficient_table(sbox: &Sbox) -> Vec<Vec<bool>> {
    let n = sbox.n_in() as usize;
    assert_eq!(n, sbox.n_out() as usize, "square S-box expected");
    assert!(n <= 10, "coefficient table needs width <= 10");
    let size = 1usize << n;
    let mut coef = vec![vec![false; size]; size];
    for u in 0..size {
        let mut anf: Vec<u8> = (0..size)
            .map(|x| u8::from((sbox.lookup(x as u32) as usize & u) == u))
            .collect();
        for i in 0..n {
            for x in 0..size {
                if x >> i & 1 == 1 {
                    anf[x] ^= anf[x ^ (1 << i)];
                }
            }
        }
        for (k, row) in coef.iter_mut().enumerate() {
            row[u] = anf[k] == 1;
        }
    }
    coef
}

/// Outputs that depend on at least one input in `active` through gates.
pub(super) fn dependent_outputs(net: &Netlist, active: &[bool]) -> Vec<bool> {
    let mut dep = vec![false; net.n_wires];
    for (i, &w) in net.inputs.iter().enumerate() {
        dep[w] = active[i];
    }
    for g in &net.gates {
        match g {
            Gate::Sbox { ins, outs, .. } => {
                let d = ins.iter().any(|&w| dep[w]);
                for &o in outs {
                    dep[o] = d;
                }
            }
            Gate::Xor { ins, out } => dep[*out] = ins.iter().any(|&w| dep[w]),
            Gate::And { a, b, out } => dep[*out] = dep[*a] || dep[*b],
        }
    }
    net.outputs
        .iter()
        .map(|o| o.is_some_and(|w| dep[w]))
        .collect()
}

/// Division-vector semantics of the SAT encoding.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Semantics {
    /// Conventional (two-subset) propagation: COPY splits the vector
    /// disjointly, AND takes the OR.
    Conventional,
    /// Exact transition relation of the ANF coefficients (three-subset
    /// without unknown subset): COPY of 1 may reach any non-zero pattern,
    /// AND needs both inputs, S-boxes use [`anf_coefficient_table`].
    Exact,
}

/// Wire-level SAT encoding shared by both semantics.
pub(super) struct Encoding {
    pub(super) clauses: Vec<Vec<i32>>,
    pub(super) n_vars: u32,
    pub(super) use_var: HashMap<(usize, usize), i32>,
    /// Pseudo-gate index of the outputs (`use_var[&(og, i)]` is output `i`).
    pub(super) og: usize,
    /// Variables that determine a trail (all others are functions of them).
    pub(super) decision: Vec<i32>,
}

pub(super) fn kv(w: usize) -> i32 {
    (w + 1) as i32
}

pub(super) fn encode(net: &Netlist, sem: Semantics) -> Encoding {
    let mut next = net.n_wires as u32;
    let mut clauses: Vec<Vec<i32>> = Vec::new();
    let mut decision: Vec<i32> = Vec::new();
    let mut consumers: Vec<Vec<(usize, usize)>> = vec![Vec::new(); net.n_wires];
    for (gi, g) in net.gates.iter().enumerate() {
        match g {
            Gate::Sbox { ins, .. } | Gate::Xor { ins, .. } => {
                for (pos, &w) in ins.iter().enumerate() {
                    consumers[w].push((gi, pos));
                }
            }
            Gate::And { a, b, .. } => {
                consumers[*a].push((gi, 0));
                consumers[*b].push((gi, 1));
            }
        }
    }
    let og = net.gates.len();
    for (i, o) in net.outputs.iter().enumerate() {
        if let Some(w) = o {
            consumers[*w].push((og, i));
        }
    }
    let mut use_var: HashMap<(usize, usize), i32> = HashMap::new();
    for (w, cs) in consumers.iter().enumerate() {
        match cs.len() {
            0 => clauses.push(vec![-kv(w)]),
            1 => {
                use_var.insert(cs[0], kv(w));
            }
            _ => {
                let zs: Vec<i32> = cs
                    .iter()
                    .map(|&c| {
                        next += 1;
                        use_var.insert(c, next as i32);
                        next as i32
                    })
                    .collect();
                decision.extend(zs.iter().copied());
                let mut c = vec![-kv(w)];
                c.extend(zs.iter().copied());
                clauses.push(c);
                for (i, &a) in zs.iter().enumerate() {
                    clauses.push(vec![-a, kv(w)]);
                    if sem == Semantics::Conventional {
                        for &b in &zs[i + 1..] {
                            clauses.push(vec![-a, -b]);
                        }
                    }
                }
            }
        }
    }
    if sem == Semantics::Conventional {
        for &(w, _) in &net.key_inputs {
            clauses.push(vec![-kv(w)]);
        }
        for &w in &net.const_inputs {
            clauses.push(vec![-kv(w)]);
        }
    } else {
        decision.extend(net.key_inputs.iter().map(|&(w, _)| kv(w)));
        decision.extend(net.const_inputs.iter().map(|&w| kv(w)));
    }
    for (gi, g) in net.gates.iter().enumerate() {
        match g {
            Gate::Xor { ins, out } => {
                let zs: Vec<i32> = (0..ins.len()).map(|p| use_var[&(gi, p)]).collect();
                let o = kv(*out);
                for (i, &a) in zs.iter().enumerate() {
                    clauses.push(vec![-a, o]);
                    for &b in &zs[i + 1..] {
                        clauses.push(vec![-a, -b]);
                    }
                }
                let mut c = vec![-o];
                c.extend(zs.iter().copied());
                clauses.push(c);
            }
            Gate::And { out, .. } => {
                let (a, b, o) = (use_var[&(gi, 0)], use_var[&(gi, 1)], kv(*out));
                match sem {
                    Semantics::Conventional => {
                        clauses.push(vec![-a, o]);
                        clauses.push(vec![-b, o]);
                        clauses.push(vec![-o, a, b]);
                    }
                    Semantics::Exact => {
                        clauses.push(vec![-a, o]);
                        clauses.push(vec![a, -o]);
                        clauses.push(vec![-b, o]);
                        clauses.push(vec![b, -o]);
                    }
                }
            }
            Gate::Sbox { ins, outs, table } => {
                let w = net.widths[*table];
                let ks: Vec<i32> = (0..ins.len()).map(|p| use_var[&(gi, p)]).collect();
                let us: Vec<i32> = outs.iter().map(|&o| kv(o)).collect();
                match sem {
                    Semantics::Conventional => {
                        for &(u, k0m) in &net.tables[*table] {
                            let mut c = Vec::new();
                            for (i, &uv) in us.iter().enumerate().take(w) {
                                c.push(if u >> i & 1 == 1 { -uv } else { uv });
                            }
                            for (i, &kvar) in ks.iter().enumerate().take(w) {
                                if k0m >> i & 1 == 1 {
                                    c.push(-kvar);
                                }
                            }
                            clauses.push(c);
                        }
                    }
                    Semantics::Exact => {
                        decision.extend(us.iter().copied());
                        let coef = &net.coef[*table];
                        for (k, row) in coef.iter().enumerate() {
                            for (u, &present) in row.iter().enumerate() {
                                if present {
                                    continue;
                                }
                                let mut c = Vec::with_capacity(2 * w);
                                for (i, &uv) in us.iter().enumerate().take(w) {
                                    c.push(if u >> i & 1 == 1 { -uv } else { uv });
                                }
                                for (i, &kvar) in ks.iter().enumerate().take(w) {
                                    c.push(if k >> i & 1 == 1 { -kvar } else { kvar });
                                }
                                clauses.push(c);
                            }
                        }
                    }
                }
            }
        }
    }
    Encoding {
        clauses,
        n_vars: next,
        use_var,
        og,
        decision,
    }
}

/// Which output bits are reachable as a unit division vector from the input
/// vector `k0`, by SAT enumeration. Returns the per-output flags and the
/// conflicts used.
fn reachable_outputs(
    net: &Netlist,
    k0: &[bool],
    budget: u64,
) -> Result<(Vec<bool>, u64), IntegralError> {
    let enc = encode(net, Semantics::Conventional);
    let og = enc.og;
    let mut clauses = enc.clauses;
    for (i, &w) in net.inputs.iter().enumerate() {
        clauses.push(vec![if k0[i] { kv(w) } else { -kv(w) }]);
    }
    let out_vars: Vec<(usize, i32)> = net
        .outputs
        .iter()
        .enumerate()
        .filter_map(|(i, o)| o.map(|_| (i, enc.use_var[&(og, i)])))
        .collect();
    clauses.push(out_vars.iter().map(|&(_, v)| v).collect());
    for (a, &(_, va)) in out_vars.iter().enumerate() {
        for &(_, vb) in &out_vars[a + 1..] {
            clauses.push(vec![-va, -vb]);
        }
    }
    let mut solver = Solver::new(enc.n_vars);
    solver.conflict_budget = budget;
    let mut ok = true;
    for c in clauses {
        ok &= solver.add_clause(c);
    }
    let mut reach = vec![false; net.outputs.len()];
    if ok {
        loop {
            match solver.solve() {
                SolveResult::Sat => {
                    let m = solver.model();
                    let hit = out_vars
                        .iter()
                        .find(|&&(_, v)| m[(v - 1) as usize])
                        .copied()
                        .expect("exactly one output is set");
                    reach[hit.0] = true;
                    solver.reset_search();
                    if !solver.add_clause(vec![-hit.1]) {
                        break;
                    }
                }
                SolveResult::Unsat => break,
                SolveResult::Unknown => return Err(IntegralError::BudgetExceeded),
            }
        }
    }
    Ok((reach, solver.conflicts()))
}

/// Result of a bit-based division-property run.
#[derive(Clone, Debug)]
pub struct BitIntegral {
    /// Output bits proven balanced that depend on the active input bits.
    pub balanced: Vec<usize>,
    /// Output bits for which a division trail from the input vector exists
    /// (not proven balanced).
    pub unproven: Vec<usize>,
    /// Solver conflicts used.
    pub conflicts: u64,
}

/// Bit-based division property of the first `rounds` rounds of `p`: input
/// bits in `active_bits` take all values (the others are constant), `budget`
/// is the SAT conflict budget. Returns the output bits proven balanced.
/// Uses [`DpOptions::default`] (modular addition through the carry
/// recurrence, feed-forward included).
pub fn bit_division_property(
    p: &Primitive,
    rounds: usize,
    active_bits: &[usize],
    budget: u64,
) -> Result<BitIntegral, IntegralError> {
    bit_division_property_with(p, rounds, active_bits, budget, &DpOptions::default())
}

/// [`bit_division_property`] with explicit [`DpOptions`].
pub fn bit_division_property_with(
    p: &Primitive,
    rounds: usize,
    active_bits: &[usize],
    budget: u64,
    opts: &DpOptions,
) -> Result<BitIntegral, IntegralError> {
    let net = build_netlist_with(p, rounds, opts)?;
    let mut k0 = vec![false; p.block_bits];
    for &b in active_bits {
        k0[b] = true;
    }
    let dep = dependent_outputs(&net, &k0);
    let (reach, conflicts) = reachable_outputs(&net, &k0, budget)?;
    let mut balanced = Vec::new();
    let mut unproven = Vec::new();
    for i in 0..net.outputs.len() {
        if reach[i] {
            unproven.push(i);
        } else if dep[i] {
            balanced.push(i);
        }
    }
    Ok(BitIntegral {
        balanced,
        unproven,
        conflicts,
    })
}

// ── Word-based propagation ───────────────────────────────────────────────

/// Conventional integral property of one word over the input set.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WordProp {
    /// Constant over the set.
    Const,
    /// Takes every value equally often.
    All,
    /// XOR over the set is zero.
    Balanced,
    /// Nothing is known.
    Unknown,
}

fn word_linear(m: &Gf2Matrix, w: usize, st: &[WordProp]) -> Vec<WordProp> {
    let n = st.len();
    (0..n)
        .map(|j| {
            let mut involved: Vec<(usize, bool)> = Vec::new();
            for i in 0..n {
                let mut sub = Gf2Matrix::zero(w, w);
                let mut any = false;
                for r in 0..w {
                    for c in 0..w {
                        if m.get(j * w + r, i * w + c) {
                            sub.set(r, c, true);
                            any = true;
                        }
                    }
                }
                if any {
                    involved.push((i, sub.rank() == w));
                }
            }
            if involved.iter().any(|&(i, _)| st[i] == WordProp::Unknown) {
                return WordProp::Unknown;
            }
            let nonconst: Vec<&(usize, bool)> = involved
                .iter()
                .filter(|&&(i, _)| st[i] != WordProp::Const)
                .collect();
            match nonconst.as_slice() {
                [] => WordProp::Const,
                [&(i, inv)] if st[i] == WordProp::All && inv => WordProp::All,
                _ => WordProp::Balanced,
            }
        })
        .collect()
}

/// Word-based propagation through the first `rounds` rounds of `p`; the
/// words of `active_words` start ALL, the rest CONST. One entry per word of
/// the state after every round is returned (`result[r - 1]` after round
/// `r`). The word width is the S-box width, which must be the same in every
/// S-box layer and tile the block.
pub fn word_division_property(
    p: &Primitive,
    rounds: usize,
    active_words: &[usize],
) -> Result<Vec<Vec<WordProp>>, IntegralError> {
    let mut width = None;
    for r in &p.rounds[..rounds.min(p.num_rounds())] {
        for l in &r.layers {
            match l {
                Layer::Arx { .. } => {
                    return Err(IntegralError::Unsupported("ARX in word-based model".into()))
                }
                Layer::SboxParallel {
                    width_bits,
                    count,
                    bit_offset,
                    ..
                } => {
                    if *bit_offset != 0 || width_bits * count != p.state_bits() {
                        return Err(IntegralError::Unsupported(
                            "S-box layer does not cover the state".into(),
                        ));
                    }
                    if *width.get_or_insert(*width_bits) != *width_bits {
                        return Err(IntegralError::Unsupported("mixed S-box widths".into()));
                    }
                }
                _ => {}
            }
        }
    }
    let w = width.ok_or_else(|| IntegralError::Unsupported("no S-box layer".into()))?;
    let words = p.state_bits() / w;
    let mut st = vec![WordProp::Const; words];
    for &a in active_words {
        st[a] = WordProp::All;
    }
    let mut trace = Vec::new();
    for r in &p.rounds[..rounds] {
        for l in &r.layers {
            match l {
                Layer::SboxParallel { sbox, .. } => {
                    // ALL -> ALL needs a bijection; any other S-box gives
                    // UNKNOWN (CONST stays CONST).
                    let bij = p.sboxes[sbox.0].is_bijective();
                    for s in st.iter_mut() {
                        *s = match *s {
                            WordProp::All if bij => WordProp::All,
                            WordProp::Const => WordProp::Const,
                            _ => WordProp::Unknown,
                        };
                    }
                }
                Layer::Permute { perm } => {
                    st = word_linear(&Gf2Matrix::from_permutation(perm), w, &st);
                }
                Layer::LinearGf2 { matrix } => st = word_linear(matrix, w, &st),
                _ => {}
            }
        }
        trace.push(st.clone());
    }
    Ok(trace)
}

// ── Longest distinguisher ────────────────────────────────────────────────

/// Granularity of the propagation that produced a distinguisher.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DpLevel {
    /// Word-based ALL / BALANCED / CONST.
    Word,
    /// Bit-based division property.
    Bit,
}

/// An integral distinguisher: over all plaintexts that take every value on
/// the active bits (others fixed), the listed output bits XOR to zero.
#[derive(Clone, Debug)]
pub struct IntegralDistinguisher {
    /// Number of rounds covered.
    pub rounds: usize,
    /// Propagation that proved it.
    pub level: DpLevel,
    /// Active input bit indices (block bit numbering of the IR).
    pub active_bits: Vec<usize>,
    /// Output bits proven balanced (and dependent on the active bits).
    pub balanced_bits: Vec<usize>,
    /// `log2` of the number of chosen plaintexts (`active_bits.len()`).
    pub log2_data: usize,
}

/// Outcome of [`longest_integral_distinguisher`].
#[derive(Clone, Debug, Default)]
pub struct IntegralSearch {
    /// The longest distinguisher found (most rounds; fewest data among
    /// equals), if any round count at least 1 works.
    pub best: Option<IntegralDistinguisher>,
    /// The word-based result alone (when supported).
    pub best_word: Option<IntegralDistinguisher>,
    /// Number of input sets tried at bit level.
    pub bit_candidates_tried: usize,
    /// True if some bit-level query hit the conflict budget.
    pub budget_exhausted: bool,
}

fn better(a: &IntegralDistinguisher, b: &Option<IntegralDistinguisher>) -> bool {
    match b {
        None => true,
        Some(b) => {
            (a.rounds, std::cmp::Reverse(a.log2_data)) > (b.rounds, std::cmp::Reverse(b.log2_data))
        }
    }
}

/// Most input sets the bit-level driver tries (the single-word families
/// first, then the all-but-one-bit families in bit order).
const MAX_BIT_FAMILIES: usize = 96;

/// Longest integral distinguisher of `p` over at most `max_rounds` rounds
/// that the division-property code finds, trying:
///
/// 1. word-based propagation from every single active word;
/// 2. bit-based propagation (when the primitive compiles to the netlist
///    model) from every S-box word fully active, and from all block bits
///    active except one (each tried only at a round count that would beat
///    the best so far).
///
/// `budget` is the SAT conflict budget of each bit-based query; queries
/// that exceed it are skipped and flagged in
/// [`IntegralSearch::budget_exhausted`]. The result is a lower bound on what
/// the division property can show, not on what exists.
pub fn longest_integral_distinguisher(
    p: &Primitive,
    max_rounds: usize,
    budget: u64,
) -> Result<IntegralSearch, IntegralError> {
    longest_integral_distinguisher_until(p, max_rounds, budget, None)
}

/// [`longest_integral_distinguisher`] with a wall-clock `deadline`, checked
/// between bit-level queries (not preemptive); when it passes the search
/// stops and [`IntegralSearch::budget_exhausted`] is set.
pub fn longest_integral_distinguisher_until(
    p: &Primitive,
    max_rounds: usize,
    budget: u64,
    deadline: Option<std::time::Instant>,
) -> Result<IntegralSearch, IntegralError> {
    let expired = || deadline.is_some_and(|d| std::time::Instant::now() >= d);
    let max_rounds = max_rounds.min(p.num_rounds());
    let mut out = IntegralSearch::default();
    // Word level.
    if let Ok(first) = word_division_property(p, 1, &[0]) {
        let words = first[0].len();
        let w = p.state_bits() / words;
        for a in 0..words {
            let Ok(trace) = word_division_property(p, max_rounds, &[a]) else {
                break;
            };
            for (r, st) in trace.iter().enumerate() {
                let bal: Vec<usize> = st
                    .iter()
                    .enumerate()
                    .filter(|(_, &s)| s == WordProp::All || s == WordProp::Balanced)
                    .flat_map(|(j, _)| (0..w).map(move |b| j * w + b))
                    .collect();
                if bal.is_empty() {
                    continue;
                }
                let d = IntegralDistinguisher {
                    rounds: r + 1,
                    level: DpLevel::Word,
                    active_bits: (0..w).map(|b| a * w + b).collect(),
                    balanced_bits: bal,
                    log2_data: w,
                };
                if better(&d, &out.best_word) {
                    out.best_word = Some(d);
                }
            }
        }
        out.best.clone_from(&out.best_word);
    }
    // Bit level.
    if build_netlist(p, 1).is_err() {
        return Ok(out);
    }
    let mut families: Vec<Vec<usize>> = Vec::new();
    let mut widths: Vec<usize> = Vec::new();
    for r in &p.rounds {
        for l in &r.layers {
            if let Layer::SboxParallel { width_bits, .. } = l {
                if !widths.contains(width_bits) {
                    widths.push(*width_bits);
                }
            }
        }
    }
    if widths.is_empty() {
        // ARX primitive: single fully active words.
        for r in &p.rounds {
            for l in &r.layers {
                if let Layer::Arx { word_bits, .. } = l {
                    if !widths.contains(word_bits) {
                        widths.push(*word_bits);
                    }
                }
            }
        }
    }
    if widths.len() == 1 {
        let w = widths[0];
        for j in 0..p.block_bits / w {
            families.push((j * w..(j + 1) * w).collect());
        }
    }
    for c in 0..p.block_bits {
        families.push((0..p.block_bits).filter(|&b| b != c).collect());
    }
    families.truncate(MAX_BIT_FAMILIES);
    for fam in families {
        if expired() {
            out.budget_exhausted = true;
            break;
        }
        out.bit_candidates_tried += 1;
        let mut r = out.best.as_ref().map_or(1, |b| b.rounds + 1);
        while r <= max_rounds {
            if expired() {
                out.budget_exhausted = true;
                break;
            }
            match bit_division_property(p, r, &fam, budget) {
                Ok(res) if !res.balanced.is_empty() => {
                    let d = IntegralDistinguisher {
                        rounds: r,
                        level: DpLevel::Bit,
                        active_bits: fam.clone(),
                        balanced_bits: res.balanced,
                        log2_data: fam.len(),
                    };
                    if better(&d, &out.best) {
                        out.best = Some(d);
                    }
                    r += 1;
                }
                Ok(_) => break,
                Err(IntegralError::BudgetExceeded) => {
                    out.budget_exhausted = true;
                    break;
                }
                Err(e) => return Err(e),
            }
        }
    }
    Ok(out)
}
