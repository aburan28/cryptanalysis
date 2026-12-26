#![forbid(unsafe_code)]

//! Zero-dependency Low-Hamming-Weight ECDLP Preprocessing Frontier benchmark engine
//! (`LHW-PREPROCESSING-FRONTIER-20261223`, closing `LEAD-RHO-lhw-preprocessing-frontier` /
//! `IDEA-20260930-79abd9`).
//!
//! Verified ordinary prime-order Short Weierstrass curve over 61-bit Mersenne prime `p = 2^61 - 1`:
//!   E(F_p): y^2 = x^3 - 3x + 111
//!   p = 2305843009213693951 (2^61 - 1)
//!   n = 2305843010818082053 (prime, n > 2^61 > 2^40)
//!   j = 1616729741622916372 (ordinary: j != 0, 1728)
//!   G = (1, 509478702933351334)

pub const P: u64 = (1u64 << 61) - 1; // 2305843009213693951
pub const CURVE_A: u64 = P - 3; // 2305843009213693948
pub const CURVE_B: u64 = 111;
pub const CURVE_N: u64 = 2_305_843_010_818_082_053;
pub const CURVE_J: u64 = 1_616_729_741_622_916_372;
pub const GX: u64 = 1;
pub const GY: u64 = 509_478_702_933_351_334;

pub const BATCH_W: usize = 64;
pub const BL_JUMP_ARITY: usize = 64;
pub const BL_DP_BITS: u32 = 1;
pub const BL_MAX_CHAIN: usize = 16;
pub const BL_ONLINE_WALK_CAP: u64 = 4096;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounter {
    pub group_ops: u64,
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_inv: u64,
}

impl OpCounter {
    #[inline]
    pub const fn ops30(&self) -> u64 {
        self.fp_mul + self.fp_sqr + 30 * self.fp_inv
    }
}

#[inline]
pub const fn reduce128(z: u128) -> u64 {
    let lo = (z as u64) & P;
    let mid = ((z >> 61) as u64) & P;
    let hi = (z >> 122) as u64;
    let s1 = lo + mid + hi;
    let s2 = (s1 & P) + (s1 >> 61);
    if s2 >= P {
        s2 - P
    } else {
        s2
    }
}

#[inline]
pub const fn fp_add(a: u64, b: u64) -> u64 {
    let s = a + b;
    if s >= P {
        s - P
    } else {
        s
    }
}

#[inline]
pub const fn fp_sub(a: u64, b: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        P - (b - a)
    }
}

#[inline]
pub const fn fp_neg(a: u64) -> u64 {
    if a == 0 {
        0
    } else {
        P - a
    }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, ctr: &mut OpCounter) -> u64 {
    ctr.fp_mul += 1;
    reduce128((a as u128) * (b as u128))
}

#[inline]
pub fn fp_sqr(a: u64, ctr: &mut OpCounter) -> u64 {
    ctr.fp_sqr += 1;
    reduce128((a as u128) * (a as u128))
}

#[inline]
pub fn fp_inv(a: u64, ctr: &mut OpCounter) -> u64 {
    assert!(a != 0 && a < P, "fp_inv on zero or unreduced element");
    ctr.fp_inv += 1;
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = P as i128;
    let mut new_r: i128 = a as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    debug_assert_eq!(r, 1);
    if t < 0 {
        t += P as i128;
    }
    t as u64
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Point {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl Point {
    pub const INFINITY: Self = Self {
        x: 0,
        y: 0,
        inf: true,
    };

    pub const GENERATOR: Self = Self {
        x: GX,
        y: GY,
        inf: false,
    };

    #[inline]
    pub const fn neg(self) -> Self {
        if self.inf {
            Self::INFINITY
        } else {
            Self {
                x: self.x,
                y: fp_neg(self.y),
                inf: false,
            }
        }
    }

    pub fn is_on_curve(&self) -> bool {
        if self.inf {
            return true;
        }
        if self.x >= P || self.y >= P {
            return false;
        }
        let lhs = reduce128((self.y as u128) * (self.y as u128));
        let x2 = reduce128((self.x as u128) * (self.x as u128));
        let x3 = reduce128((x2 as u128) * (self.x as u128));
        let ax = reduce128((CURVE_A as u128) * (self.x as u128));
        let rhs = fp_add(fp_add(x3, ax), CURVE_B);
        lhs == rhs
    }
}

pub fn ec_double_raw(p: Point, ctr: &mut OpCounter) -> Point {
    if p.inf || p.y == 0 {
        return Point::INFINITY;
    }
    ctr.group_ops += 1;
    let x2 = fp_sqr(p.x, ctr);
    let three_x2 = fp_add(fp_add(x2, x2), x2);
    let num = fp_add(three_x2, CURVE_A);
    let den = fp_add(p.y, p.y);
    let inv_den = fp_inv(den, ctr);
    let lam = fp_mul(num, inv_den, ctr);
    let lam2 = fp_sqr(lam, ctr);
    let x3 = fp_sub(fp_sub(lam2, p.x), p.x);
    let y3 = fp_sub(fp_mul(lam, fp_sub(p.x, x3), ctr), p.y);
    Point {
        x: x3,
        y: y3,
        inf: false,
    }
}

pub fn ec_add_single(p1: Point, p2: Point, ctr: &mut OpCounter) -> Point {
    if p1.inf {
        return p2;
    }
    if p2.inf {
        return p1;
    }
    if p1.x == p2.x {
        if p1.y == p2.y {
            return ec_double_raw(p1, ctr);
        }
        ctr.group_ops += 1;
        return Point::INFINITY;
    }
    ctr.group_ops += 1;
    let dx = fp_sub(p2.x, p1.x);
    let dy = fp_sub(p2.y, p1.y);
    let inv_dx = fp_inv(dx, ctr);
    let lam = fp_mul(dy, inv_dx, ctr);
    let x3 = fp_sub(fp_sub(fp_sqr(lam, ctr), p1.x), p2.x);
    let y3 = fp_sub(fp_mul(lam, fp_sub(p1.x, x3), ctr), p1.y);
    Point {
        x: x3,
        y: y3,
        inf: false,
    }
}

/// Montgomery-batched affine EC addition across chunks of `BATCH_W = 64` lanes.
pub fn ec_batch_add(pairs: &[(Point, Point)], out: &mut Vec<Point>, ctr: &mut OpCounter) {
    out.clear();
    out.reserve(pairs.len());
    let mut dx_buf = [0u64; BATCH_W];
    let mut pref = [0u64; BATCH_W];
    let mut lane_idx = [0usize; BATCH_W];

    for chunk in pairs.chunks(BATCH_W) {
        let base = out.len();
        out.resize(base + chunk.len(), Point::INFINITY);
        let mut k = 0usize;
        for (i, &(p1, p2)) in chunk.iter().enumerate() {
            if p1.inf {
                out[base + i] = p2;
            } else if p2.inf {
                out[base + i] = p1;
            } else if p1.x == p2.x {
                if p1.y == p2.y {
                    out[base + i] = ec_double_raw(p1, ctr);
                } else {
                    ctr.group_ops += 1;
                    out[base + i] = Point::INFINITY;
                }
            } else {
                ctr.group_ops += 1;
                dx_buf[k] = fp_sub(p2.x, p1.x);
                lane_idx[k] = i;
                k += 1;
            }
        }
        if k == 0 {
            continue;
        }
        pref[0] = dx_buf[0];
        for j in 1..k {
            pref[j] = fp_mul(pref[j - 1], dx_buf[j], ctr);
        }
        let mut inv_acc = fp_inv(pref[k - 1], ctr);
        for j in (0..k).rev() {
            let inv_dx = if j > 0 {
                let id = fp_mul(inv_acc, pref[j - 1], ctr);
                inv_acc = fp_mul(inv_acc, dx_buf[j], ctr);
                id
            } else {
                inv_acc
            };
            let idx = lane_idx[j];
            let (p1, p2) = chunk[idx];
            let dy = fp_sub(p2.y, p1.y);
            let lam = fp_mul(dy, inv_dx, ctr);
            let x3 = fp_sub(fp_sub(fp_sqr(lam, ctr), p1.x), p2.x);
            let y3 = fp_sub(fp_mul(lam, fp_sub(p1.x, x3), ctr), p1.y);
            out[base + idx] = Point {
                x: x3,
                y: y3,
                inf: false,
            };
        }
    }
}

/// Uncharged oracle scalar multiplication `[scalar]base` used strictly for test-vector generation
/// and external verification `[x_rec]G == Q`.
pub fn ec_scalar_mul_verify(mut base: Point, mut scalar: u64) -> Point {
    let mut ctr = OpCounter::default();
    let mut acc = Point::INFINITY;
    while scalar > 0 {
        if (scalar & 1) == 1 {
            acc = ec_add_single(acc, base, &mut ctr);
        }
        scalar >>= 1;
        if scalar > 0 {
            base = ec_double_raw(base, &mut ctr);
        }
    }
    acc
}

/// Precompute `[2^0]G, [2^1]G, ..., [2^{m-1}]G` in `m - 1` doublings (`BATCH_W` batching on doublings).
pub fn compute_bit_basis(m: usize, ctr: &mut OpCounter) -> Vec<Point> {
    assert!((2..=60).contains(&m));
    let mut pts = Vec::with_capacity(m);
    pts.push(Point::GENERATOR);
    for i in 1..m {
        let next = ec_double_raw(pts[i - 1], ctr);
        pts.push(next);
    }
    pts
}

/// Exact binomial coefficient `C(n, k)`.
pub fn binom(n: usize, k: usize) -> u64 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut res: u128 = 1;
    for i in 0..k {
        res = res * ((n - i) as u128) / ((i + 1) as u128);
    }
    res as u64
}

/// SplitMix64 deterministic PRNG.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub const fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn gen_range(&mut self, upper: usize) -> usize {
        assert!(upper > 0);
        (self.next_u64() % (upper as u64)) as usize
    }

    pub fn sample_lhw_mask(&mut self, m: usize, w: usize) -> u64 {
        assert!(w <= m && m <= 60);
        let mut arr: Vec<u8> = (0..(m as u8)).collect();
        for i in 0..w {
            let j = i + self.gen_range(m - i);
            arr.swap(i, j);
        }
        let mut mask = 0u64;
        for &b in &arr[..w] {
            mask |= 1u64 << b;
        }
        mask
    }

    pub fn balanced_partition(&mut self, m: usize) -> (Vec<u8>, Vec<u8>) {
        let mut arr: Vec<u8> = (0..(m as u8)).collect();
        for i in 0..m {
            let j = i + self.gen_range(m - i);
            arr.swap(i, j);
        }
        let half = m / 2;
        let mut left = arr[..half].to_vec();
        let mut right = arr[half..].to_vec();
        left.sort_unstable();
        right.sort_unstable();
        (left, right)
    }
}

#[inline]
pub const fn mix_point_x(x: u64) -> u64 {
    let mut z = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

#[derive(Clone, Copy, Debug, Default)]
struct AdviceSlot {
    occupied: bool,
    px: u64,
    py: u64,
    scalar: i128, // exact bitmask (for split arms) or signed scalar offset (for BL DP arm)
    weight: u8,
}

/// Compacted open-addressed hash table enforcing strict stored-entry budget `len <= max_entries`.
#[derive(Clone, Debug)]
pub struct OpenAdviceTable {
    slots: Vec<AdviceSlot>,
    mask: usize,
    len: usize,
    max_entries: usize,
}

impl OpenAdviceTable {
    pub fn with_budget(max_entries: usize) -> Self {
        let cap = (max_entries.saturating_mul(2).max(16)).next_power_of_two();
        Self {
            slots: vec![AdviceSlot::default(); cap],
            mask: cap - 1,
            len: 0,
            max_entries,
        }
    }

    #[inline]
    pub const fn len(&self) -> usize {
        self.len
    }

    #[inline]
    pub const fn is_empty(&self) -> bool {
        self.len == 0
    }

    #[inline]
    pub const fn is_full(&self) -> bool {
        self.len >= self.max_entries
    }

    pub fn clear(&mut self) {
        for s in &mut self.slots {
            s.occupied = false;
        }
        self.len = 0;
    }

    /// Insert `(pt, scalar, weight)` if `pt` is finite, not already present, and `len < max_entries`.
    /// Returns `true` if newly inserted.
    pub fn insert(&mut self, pt: Point, scalar: i128, weight: u8) -> bool {
        if pt.inf || self.len >= self.max_entries {
            return false;
        }
        let mut idx = (mix_point_x(pt.x) as usize) & self.mask;
        loop {
            let slot = &mut self.slots[idx];
            if !slot.occupied {
                *slot = AdviceSlot {
                    occupied: true,
                    px: pt.x,
                    py: pt.y,
                    scalar,
                    weight,
                };
                self.len += 1;
                return true;
            }
            if slot.px == pt.x && slot.py == pt.y {
                return false;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    #[inline]
    pub fn lookup_exact(&self, pt: Point) -> Option<(i128, u8)> {
        if pt.inf {
            return None;
        }
        let mut idx = (mix_point_x(pt.x) as usize) & self.mask;
        loop {
            let slot = &self.slots[idx];
            if !slot.occupied {
                return None;
            }
            if slot.px == pt.x && slot.py == pt.y {
                return Some((slot.scalar, slot.weight));
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

/// Enumerate weight-`k` subset masks of `bits` (`k >= 0`), up to `limit` masks (`usize::MAX` for all).
pub fn enumerate_subset_masks(bits: &[u8], k: usize, limit: usize) -> Vec<u64> {
    fn rec(
        bits: &[u8],
        start: usize,
        rem: usize,
        cur: u64,
        limit: usize,
        out: &mut Vec<u64>,
    ) {
        if out.len() >= limit {
            return;
        }
        if rem == 0 {
            out.push(cur);
            return;
        }
        let max_i = bits.len() - rem;
        for i in start..=max_i {
            rec(bits, i + 1, rem - 1, cur | (1u64 << bits[i]), limit, out);
            if out.len() >= limit {
                return;
            }
        }
    }

    let n = bits.len();
    if k == 0 {
        return vec![0];
    }
    if k > n || limit == 0 {
        return Vec::new();
    }
    let cap = (binom(n, k) as usize).min(limit);
    let mut out = Vec::with_capacity(cap);
    rec(bits, 0, k, 0, limit, &mut out);
    out
}

/// Fast mask -> Point map for offline/online prefix reuse (`u64` scalar mask key).
#[derive(Clone, Debug)]
struct MaskPointMap {
    keys: Vec<u64>,
    vals: Vec<Point>,
    mask: usize,
}

impl MaskPointMap {
    fn with_capacity(cap: usize) -> Self {
        let sz = (cap.saturating_mul(2).max(16)).next_power_of_two();
        Self {
            keys: vec![0; sz],
            vals: vec![Point::INFINITY; sz],
            mask: sz - 1,
        }
    }

    #[inline]
    fn get(&self, key: u64) -> Option<Point> {
        debug_assert!(key != 0);
        let mut idx = (mix_point_x(key) as usize) & self.mask;
        loop {
            let k = self.keys[idx];
            if k == 0 {
                return None;
            }
            if k == key {
                return Some(self.vals[idx]);
            }
            idx = (idx + 1) & self.mask;
        }
    }

    #[inline]
    fn insert(&mut self, key: u64, pt: Point) {
        debug_assert!(key != 0);
        let mut idx = (mix_point_x(key) as usize) & self.mask;
        loop {
            let k = self.keys[idx];
            if k == 0 || k == key {
                self.keys[idx] = key;
                self.vals[idx] = pt;
                return;
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

/// Add `masks` (all of Hamming weight `k in 1..=4`) into `table`, reusing `prefix_map` for
/// weight-2 and weight-3 parents so every distinct subset mask takes 1 batched EC addition,
/// respecting both `table.is_full()` and `ctr.group_ops < max_group_ops`.
fn insert_weight_k_masks(
    masks: &[u64],
    k: u8,
    bit_pts: &[Point],
    table: &mut OpenAdviceTable,
    prefix_map: &mut MaskPointMap,
    max_group_ops: u64,
    ctr: &mut OpCounter,
) {
    if masks.is_empty() || table.is_full() || ctr.group_ops >= max_group_ops {
        return;
    }
    if k == 1 {
        for &mask in masks {
            if table.is_full() {
                break;
            }
            let b = mask.trailing_zeros() as usize;
            let pt = bit_pts[b];
            prefix_map.insert(mask, pt);
            table.insert(pt, mask as i128, 1);
        }
        return;
    }

    let mut pairs_buf: Vec<(Point, Point)> = Vec::with_capacity(BATCH_W);
    let mut masks_buf: Vec<u64> = Vec::with_capacity(BATCH_W);
    let mut out_buf: Vec<Point> = Vec::with_capacity(BATCH_W);

    // Ensure parents of weight 2 (when k >= 3) and weight 3 (when k == 4) exist in `prefix_map`.
    for parent_w in 2..k {
        let mut needed: Vec<u64> = Vec::new();
        for &m_full in masks {
            let mut mp = m_full;
            while mp.count_ones() > (parent_w as u32) {
                mp &= mp - 1;
            }
            if prefix_map.get(mp).is_none() {
                needed.push(mp);
            }
        }
        needed.sort_unstable();
        needed.dedup();
        for mp in needed {
            if ctr.group_ops + (pairs_buf.len() as u64) >= max_group_ops {
                break;
            }
            let low_bit = mp.trailing_zeros() as usize;
            let rem = mp & (mp - 1);
            let p_rem = if parent_w == 2 {
                bit_pts[rem.trailing_zeros() as usize]
            } else if let Some(pt) = prefix_map.get(rem) {
                pt
            } else {
                continue;
            };
            pairs_buf.push((p_rem, bit_pts[low_bit]));
            masks_buf.push(mp);
            if pairs_buf.len() == BATCH_W {
                ec_batch_add(&pairs_buf, &mut out_buf, ctr);
                for (&m_key, &pt) in masks_buf.iter().zip(out_buf.iter()) {
                    prefix_map.insert(m_key, pt);
                }
                pairs_buf.clear();
                masks_buf.clear();
            }
        }
        if !pairs_buf.is_empty() {
            ec_batch_add(&pairs_buf, &mut out_buf, ctr);
            for (&m_key, &pt) in masks_buf.iter().zip(out_buf.iter()) {
                prefix_map.insert(m_key, pt);
            }
            pairs_buf.clear();
            masks_buf.clear();
        }
    }

    // Now stream leaf masks of weight `k` in batches of `BATCH_W`, stopping as soon as `table` is full!
    for &mask in masks {
        if table.is_full() || ctr.group_ops + (pairs_buf.len() as u64) >= max_group_ops {
            break;
        }
        if let Some(existing_pt) = prefix_map.get(mask) {
            table.insert(existing_pt, mask as i128, k);
            continue;
        }
        let low_bit = mask.trailing_zeros() as usize;
        let rem = mask & (mask - 1);
        let p_rem = if k == 2 {
            bit_pts[rem.trailing_zeros() as usize]
        } else if let Some(pt) = prefix_map.get(rem) {
            pt
        } else {
            continue;
        };
        pairs_buf.push((p_rem, bit_pts[low_bit]));
        masks_buf.push(mask);
        let remaining_slots = table.max_entries - table.len();
        if pairs_buf.len() == BATCH_W || pairs_buf.len() >= remaining_slots {
            ec_batch_add(&pairs_buf, &mut out_buf, ctr);
            for (&m_key, &pt) in masks_buf.iter().zip(out_buf.iter()) {
                prefix_map.insert(m_key, pt);
                if !table.is_full() {
                    table.insert(pt, m_key as i128, k);
                }
            }
            pairs_buf.clear();
            masks_buf.clear();
        }
    }
    if !pairs_buf.is_empty() && !table.is_full() {
        ec_batch_add(&pairs_buf, &mut out_buf, ctr);
        for (&m_key, &pt) in masks_buf.iter().zip(out_buf.iter()) {
            prefix_map.insert(m_key, pt);
            if !table.is_full() {
                table.insert(pt, m_key as i128, k);
            }
        }
    }
}

/// Probe `Q - [x_R]G` for `x_R in B(right_bits, k_probe)` (`k_probe in 0..=3`) against `table`,
/// looking for an entry `(mask_L, w_L)` with `w_L + k_probe == target_w` and `(mask_L & mask_R) == 0`.
/// Streams additions in `BATCH_W = 64` Montgomery chunks and returns early on first verified hit!
pub fn probe_right_subsets(
    q: Point,
    right_bits: &[u8],
    k_probe: usize,
    target_w: u8,
    neg_bit_pts: &[Point],
    table: &OpenAdviceTable,
    ctr: &mut OpCounter,
) -> Option<u64> {
    let want_w_l = target_w.checked_sub(k_probe as u8)?;
    let n = right_bits.len();
    if k_probe > n {
        return None;
    }
    match k_probe {
        0 => {
            if let Some((sc, wl)) = table.lookup_exact(q) {
                let m_l = sc as u64;
                if wl == want_w_l && m_l.count_ones() == (target_w as u32) {
                    return Some(m_l);
                }
            }
            None
        }
        1 => {
            let mut pairs = Vec::with_capacity(BATCH_W);
            let mut masks = Vec::with_capacity(BATCH_W);
            let mut out = Vec::with_capacity(BATCH_W);
            for &b0 in right_bits {
                pairs.push((q, neg_bit_pts[b0 as usize]));
                masks.push(1u64 << b0);
                if pairs.len() == BATCH_W {
                    ec_batch_add(&pairs, &mut out, ctr);
                    for (&pt, &m_r) in out.iter().zip(masks.iter()) {
                        if let Some((sc, wl)) = table.lookup_exact(pt) {
                            let m_l = sc as u64;
                            if wl == want_w_l && (m_l & m_r) == 0 {
                                let cand = m_l | m_r;
                                if cand.count_ones() == (target_w as u32) {
                                    return Some(cand);
                                }
                            }
                        }
                    }
                    pairs.clear();
                    masks.clear();
                }
            }
            if !pairs.is_empty() {
                ec_batch_add(&pairs, &mut out, ctr);
                for (&pt, &m_r) in out.iter().zip(masks.iter()) {
                    if let Some((sc, wl)) = table.lookup_exact(pt) {
                        let m_l = sc as u64;
                        if wl == want_w_l && (m_l & m_r) == 0 {
                            let cand = m_l | m_r;
                            if cand.count_ones() == (target_w as u32) {
                                return Some(cand);
                            }
                        }
                    }
                }
            }
            None
        }
        2 => {
            // Process outer index i0 in mini-groups of 8 for early termination without unbatched invs.
            let mut pairs = Vec::with_capacity(BATCH_W);
            let mut masks = Vec::with_capacity(BATCH_W);
            let mut q1_out = Vec::with_capacity(16);
            let mut out = Vec::with_capacity(BATCH_W);

            for g_start in (0..n).step_by(8) {
                let g_end = (g_start + 8).min(n);
                pairs.clear();
                for &b0 in &right_bits[g_start..g_end] {
                    pairs.push((q, neg_bit_pts[b0 as usize]));
                }
                ec_batch_add(&pairs, &mut q1_out, ctr);
                let q1_vec: Vec<Point> = q1_out.clone();

                pairs.clear();
                masks.clear();
                for (offset, i0) in (g_start..g_end).enumerate() {
                    let p1 = q1_vec[offset];
                    let m0 = 1u64 << right_bits[i0];
                    for &b1 in &right_bits[(i0 + 1)..] {
                        pairs.push((p1, neg_bit_pts[b1 as usize]));
                        masks.push(m0 | (1u64 << b1));
                        if pairs.len() == BATCH_W {
                            ec_batch_add(&pairs, &mut out, ctr);
                            for (&pt, &m_r) in out.iter().zip(masks.iter()) {
                                if let Some((sc, wl)) = table.lookup_exact(pt) {
                                    let m_l = sc as u64;
                                    if wl == want_w_l && (m_l & m_r) == 0 {
                                        let cand = m_l | m_r;
                                        if cand.count_ones() == (target_w as u32) {
                                            return Some(cand);
                                        }
                                    }
                                }
                            }
                            pairs.clear();
                            masks.clear();
                        }
                    }
                }
                if !pairs.is_empty() {
                    ec_batch_add(&pairs, &mut out, ctr);
                    for (&pt, &m_r) in out.iter().zip(masks.iter()) {
                        if let Some((sc, wl)) = table.lookup_exact(pt) {
                            let m_l = sc as u64;
                            if wl == want_w_l && (m_l & m_r) == 0 {
                                let cand = m_l | m_r;
                                if cand.count_ones() == (target_w as u32) {
                                    return Some(cand);
                                }
                            }
                        }
                    }
                    pairs.clear();
                    masks.clear();
                }
            }
            None
        }
        3 => {
            // Process outer index i0 in mini-groups of 4 for early exit + full W=64 Montgomery batching.
            let mut pairs = Vec::with_capacity(BATCH_W);
            let mut masks = Vec::with_capacity(BATCH_W);
            let mut tmp_out = Vec::with_capacity(BATCH_W);
            let mut out = Vec::with_capacity(BATCH_W);

            for g_start in (0..n).step_by(4) {
                let g_end = (g_start + 4).min(n);
                pairs.clear();
                for &b0 in &right_bits[g_start..g_end] {
                    pairs.push((q, neg_bit_pts[b0 as usize]));
                }
                ec_batch_add(&pairs, &mut tmp_out, ctr);
                let q1_vec: Vec<Point> = tmp_out.clone();

                // Build Q2 = Q1 - G_{b1} for i1 > i0 across this 4-index group.
                let mut q2_pairs: Vec<(Point, Point)> = Vec::new();
                let mut q2_meta: Vec<(usize, u64)> = Vec::new();
                for (offset, i0) in (g_start..g_end).enumerate() {
                    let p1 = q1_vec[offset];
                    let m0 = 1u64 << right_bits[i0];
                    for (i1_rel, &b1) in right_bits[(i0 + 1)..].iter().enumerate() {
                        let i1 = i0 + 1 + i1_rel;
                        if i1 + 1 < n {
                            q2_pairs.push((p1, neg_bit_pts[b1 as usize]));
                            q2_meta.push((i1, m0 | (1u64 << b1)));
                        }
                    }
                }
                if q2_pairs.is_empty() {
                    continue;
                }
                ec_batch_add(&q2_pairs, &mut tmp_out, ctr);
                let q2_pts: Vec<Point> = tmp_out.clone();

                pairs.clear();
                masks.clear();
                for (&p2, &(i1, m01)) in q2_pts.iter().zip(q2_meta.iter()) {
                    for &b2 in &right_bits[(i1 + 1)..] {
                        pairs.push((p2, neg_bit_pts[b2 as usize]));
                        masks.push(m01 | (1u64 << b2));
                        if pairs.len() == BATCH_W {
                            ec_batch_add(&pairs, &mut out, ctr);
                            for (&pt, &m_r) in out.iter().zip(masks.iter()) {
                                if let Some((sc, wl)) = table.lookup_exact(pt) {
                                    let m_l = sc as u64;
                                    if wl == want_w_l && (m_l & m_r) == 0 {
                                        let cand = m_l | m_r;
                                        if cand.count_ones() == (target_w as u32) {
                                            return Some(cand);
                                        }
                                    }
                                }
                            }
                            pairs.clear();
                            masks.clear();
                        }
                    }
                }
                if !pairs.is_empty() {
                    ec_batch_add(&pairs, &mut out, ctr);
                    for (&pt, &m_r) in out.iter().zip(masks.iter()) {
                        if let Some((sc, wl)) = table.lookup_exact(pt) {
                            let m_l = sc as u64;
                            if wl == want_w_l && (m_l & m_r) == 0 {
                                let cand = m_l | m_r;
                                if cand.count_ones() == (target_w as u32) {
                                    return Some(cand);
                                }
                            }
                        }
                    }
                    pairs.clear();
                    masks.clear();
                }
            }
            None
        }
        _ => panic!("unsupported probe weight k_probe={k_probe}"),
    }
}

#[derive(Clone, Copy)]
pub struct FallbackCtx<'a> {
    pub m: usize,
    pub w: usize,
    pub s_budget: usize,
    pub bit_pts: &'a [Point],
    pub neg_bit_pts: &'a [Point],
}

/// Online `S`-bounded randomized Coppersmith bit-split fallback (`100%` `[x]G == Q` guarantee).
pub fn online_coppersmith_fallback(
    q: Point,
    ctx: FallbackCtx<'_>,
    rng_seed: u64,
    ctr: &mut OpCounter,
) -> u64 {
    let w_l = ctx.w / 2;
    let w_r = ctx.w - w_l;
    let s_cap = ctx.s_budget.min(binom(ctx.m / 2, w_l) as usize);
    let mut rng = SplitMix64::new(rng_seed);
    let mut scratch = OpenAdviceTable::with_budget(s_cap);

    for _trial in 0..100_000 {
        let (left, right) = rng.balanced_partition(ctx.m);
        scratch.clear();
        let mut prefix_map = MaskPointMap::with_capacity(s_cap + 64);
        let mut left_masks = enumerate_subset_masks(&left, w_l, usize::MAX);
        // Deterministic Fisher-Yates prefix sample when `s_cap < left_masks.len()` so every subset is reachable.
        if s_cap < left_masks.len() {
            for i in 0..s_cap {
                let j = i + rng.gen_range(left_masks.len() - i);
                left_masks.swap(i, j);
            }
            left_masks.truncate(s_cap);
        }
        insert_weight_k_masks(
            &left_masks,
            w_l as u8,
            ctx.bit_pts,
            &mut scratch,
            &mut prefix_map,
            u64::MAX,
            ctr,
        );
        if let Some(cand) =
            probe_right_subsets(q, &right, w_r, ctx.w as u8, ctx.neg_bit_pts, &scratch, ctr)
        {
            if ec_scalar_mul_verify(Point::GENERATOR, cand) == q {
                return cand;
            }
        }
    }
    panic!("online_coppersmith_fallback exceeded 100,000 trials on valid LHW target");
}

#[derive(Clone, Debug)]
pub struct SingleSolveOutcome {
    pub recovered_x: u64,
    pub verified: bool,
    pub advice_hit: bool,
    pub advice_ops: OpCounter,
    pub total_online_ops: OpCounter,
}

// ============================================================================
// Arm 1: `coppersmith_split_advice` (Fixed-Half Coppersmith Split Advice)
// ============================================================================

#[derive(Clone, Debug)]
pub struct CoppersmithFixedAdvice {
    pub m: usize,
    pub w: usize,
    pub s_budget: usize,
    pub bit_pts: Vec<Point>,
    pub neg_bit_pts: Vec<Point>,
    pub table: OpenAdviceTable,
    pub probe_layers: Vec<(Vec<u8>, usize)>, // (right_half_bits, k_probe)
    pub offline_ops: OpCounter,
}

impl CoppersmithFixedAdvice {
    pub fn build(m: usize, w: usize, s_budget: usize) -> Self {
        let mut ctr = OpCounter::default();
        let bit_pts = compute_bit_basis(m, &mut ctr);
        let neg_bit_pts: Vec<Point> = bit_pts.iter().map(|p| p.neg()).collect();
        let half = m / 2;
        let left0: Vec<u8> = (0..(half as u8)).collect();
        let right0: Vec<u8> = ((half as u8)..(m as u8)).collect();
        let w_l = w / 2;

        let mut table = OpenAdviceTable::with_budget(s_budget);
        let mut prefix_map = MaskPointMap::with_capacity(s_budget + 512);
        let mut probe_layers = Vec::new();

        // Populate canonical fixed left half `L_0 = {0..m/2-1}` across weights j = w_L, w_L + 1, ... up to w.
        for j in w_l..=w.min(half) {
            if table.is_full() {
                break;
            }
            let before = table.len();
            let masks = enumerate_subset_masks(&left0, j, usize::MAX);
            insert_weight_k_masks(
                &masks,
                j as u8,
                &bit_pts,
                &mut table,
                &mut prefix_map,
                u64::MAX,
                &mut ctr,
            );
            if table.len() > before {
                probe_layers.push((right0.clone(), w - j));
            }
        }
        // If `L_0` exhausted before `s_budget` (only at m=32, w=4, S=4096 where C(16,2)+C(16,3)+C(16,4)=2500 < 4096),
        // fill remaining slots on the canonical right half `R_0` so all `S` entries are utilized on the fixed partition.
        if !table.is_full() {
            for j in (w_l + 1)..=w.min(half) {
                if table.is_full() {
                    break;
                }
                let before = table.len();
                let masks = enumerate_subset_masks(&right0, j, usize::MAX);
                insert_weight_k_masks(
                    &masks,
                    j as u8,
                    &bit_pts,
                    &mut table,
                    &mut prefix_map,
                    u64::MAX,
                    &mut ctr,
                );
                if table.len() > before {
                    probe_layers.push((left0.clone(), w - j));
                }
            }
        }

        Self {
            m,
            w,
            s_budget,
            bit_pts,
            neg_bit_pts,
            table,
            probe_layers,
            offline_ops: ctr,
        }
    }

    pub fn solve(&self, q: Point, fallback_seed: u64) -> SingleSolveOutcome {
        let mut ctr = OpCounter::default();
        for (r_bits, k_probe) in &self.probe_layers {
            if let Some(cand) = probe_right_subsets(
                q,
                r_bits,
                *k_probe,
                self.w as u8,
                &self.neg_bit_pts,
                &self.table,
                &mut ctr,
            ) {
                let ok = cand < (1u64 << self.m)
                    && cand.count_ones() == (self.w as u32)
                    && ec_scalar_mul_verify(Point::GENERATOR, cand) == q;
                if ok {
                    return SingleSolveOutcome {
                        recovered_x: cand,
                        verified: true,
                        advice_hit: true,
                        advice_ops: ctr,
                        total_online_ops: ctr,
                    };
                }
            }
        }
        let advice_ops = ctr;
        let rec = online_coppersmith_fallback(
            q,
            FallbackCtx {
                m: self.m,
                w: self.w,
                s_budget: self.s_budget,
                bit_pts: &self.bit_pts,
                neg_bit_pts: &self.neg_bit_pts,
            },
            fallback_seed,
            &mut ctr,
        );
        let ok = rec < (1u64 << self.m)
            && rec.count_ones() == (self.w as u32)
            && ec_scalar_mul_verify(Point::GENERATOR, rec) == q;
        SingleSolveOutcome {
            recovered_x: rec,
            verified: ok,
            advice_hit: false,
            advice_ops,
            total_online_ops: ctr,
        }
    }
}

// ============================================================================
// Arm 2: `weight_restricted_bl_dp` (Bernstein-Lange Exchange-Vicinity DP Table)
// ============================================================================

#[derive(Clone, Debug)]
pub struct WeightRestrictedBlDp {
    pub m: usize,
    pub w: usize,
    pub s_budget: usize,
    pub bit_pts: Vec<Point>,
    pub neg_bit_pts: Vec<Point>,
    pub jump_pts: Vec<Point>,
    pub jump_deltas: Vec<i128>,
    pub rerand_pts: Vec<Point>,
    pub rerand_deltas: Vec<i128>,
    pub dp_table: OpenAdviceTable,
    pub offline_ops: OpCounter,
}

impl WeightRestrictedBlDp {
    pub fn build(m: usize, w: usize, s_budget: usize, seed: u64) -> Self {
        let mut ctr = OpCounter::default();
        let bit_pts = compute_bit_basis(m, &mut ctr);
        let neg_bit_pts: Vec<Point> = bit_pts.iter().map(|p| p.neg()).collect();
        let mut rng = SplitMix64::new(seed);

        // Build 64 deterministic single-exchange step jumps `[2^u - 2^v]G` (`u != v`).
        let mut j_pairs = Vec::with_capacity(BL_JUMP_ARITY);
        let mut jump_deltas = Vec::with_capacity(BL_JUMP_ARITY);
        while j_pairs.len() < BL_JUMP_ARITY {
            let u = rng.gen_range(m);
            let v = rng.gen_range(m);
            if u == v {
                continue;
            }
            let delta = (1i128 << u) - (1i128 << v);
            if !jump_deltas.contains(&delta) {
                j_pairs.push((bit_pts[u], neg_bit_pts[v]));
                jump_deltas.push(delta);
            }
        }
        let mut jump_pts = Vec::with_capacity(BL_JUMP_ARITY);
        ec_batch_add(&j_pairs, &mut jump_pts, &mut ctr);

        // Build deterministic single-exchange online re-randomizers `[2^u - 2^v]G` (up to 256).
        let mut r_pairs = Vec::new();
        let mut rerand_deltas = Vec::new();
        'outer: for (u, &pu) in bit_pts.iter().enumerate() {
            for (v, &nv) in neg_bit_pts.iter().enumerate() {
                if u != v {
                    r_pairs.push((pu, nv));
                    rerand_deltas.push((1i128 << u) - (1i128 << v));
                    if r_pairs.len() >= 256 {
                        break 'outer;
                    }
                }
            }
        }
        let mut rerand_pts = Vec::with_capacity(r_pairs.len());
        ec_batch_add(&r_pairs, &mut rerand_pts, &mut ctr);

        // Collect `s_budget` distinguished points (`dp_bits = 1`, low bit of mixed x == 0 after >= 1 step)
        // using W=64 parallel walk lanes starting from weight-w seeds `[x_0]G`.
        let mut dp_table = OpenAdviceTable::with_budget(s_budget);
        let dp_mask = (1u64 << BL_DP_BITS) - 1;

        let mut lane_pts = vec![Point::INFINITY; BATCH_W];
        let mut lane_sc = vec![0i128; BATCH_W];
        let mut lane_len = vec![0usize; BATCH_W];
        let mut prefix_map = MaskPointMap::with_capacity(s_budget + 512);

        // Helper to seed active lanes in batched form.
        let seed_lanes = |lanes_to_seed: &[usize],
                          rng: &mut SplitMix64,
                          lane_pts: &mut [Point],
                          lane_sc: &mut [i128],
                          lane_len: &mut [usize],
                          prefix_map: &mut MaskPointMap,
                          ctr: &mut OpCounter| {
            let mut seed_masks = Vec::with_capacity(lanes_to_seed.len());
            for _ in lanes_to_seed {
                seed_masks.push(rng.sample_lhw_mask(m, w));
            }
            // Compute `[mask]G` via batched iterative bit-addition (`w` rounds across all lanes).
            let mut acc = vec![Point::INFINITY; seed_masks.len()];
            for bit_rank in 0..w {
                let mut add_pairs = Vec::with_capacity(seed_masks.len());
                let mut active_idx = Vec::with_capacity(seed_masks.len());
                for (idx, &mk) in seed_masks.iter().enumerate() {
                    // Extract `bit_rank`-th set bit of `mk`.
                    let mut tmp = mk;
                    for _ in 0..bit_rank {
                        tmp &= tmp - 1;
                    }
                    let b = tmp.trailing_zeros() as usize;
                    if bit_rank == 0 {
                        acc[idx] = bit_pts[b];
                    } else {
                        add_pairs.push((acc[idx], bit_pts[b]));
                        active_idx.push(idx);
                    }
                }
                if !add_pairs.is_empty() {
                    let mut out = Vec::with_capacity(add_pairs.len());
                    ec_batch_add(&add_pairs, &mut out, ctr);
                    for (i, pt) in active_idx.into_iter().zip(out) {
                        acc[i] = pt;
                    }
                }
            }
            let _ = prefix_map;
            for ((&lane, &mk), pt) in lanes_to_seed.iter().zip(seed_masks.iter()).zip(acc) {
                lane_pts[lane] = pt;
                lane_sc[lane] = mk as i128;
                lane_len[lane] = 0;
            }
        };

        let all_lanes: Vec<usize> = (0..BATCH_W).collect();
        seed_lanes(
            &all_lanes,
            &mut rng,
            &mut lane_pts,
            &mut lane_sc,
            &mut lane_len,
            &mut prefix_map,
            &mut ctr,
        );

        let mut step_pairs = Vec::with_capacity(BATCH_W);
        let mut step_out = Vec::with_capacity(BATCH_W);
        let mut rounds = 0usize;
        while !dp_table.is_full() && rounds < s_budget * 8 {
            rounds += 1;
            let active = (dp_table.max_entries - dp_table.len()).clamp(1, BATCH_W);
            step_pairs.clear();
            for lane in 0..active {
                let h = mix_point_x(lane_pts[lane].x);
                let br = (h >> 8) as usize & (BL_JUMP_ARITY - 1);
                step_pairs.push((lane_pts[lane], jump_pts[br]));
                lane_sc[lane] += jump_deltas[br];
                lane_len[lane] += 1;
            }
            ec_batch_add(&step_pairs, &mut step_out, &mut ctr);
            let mut reseed = Vec::new();
            for lane in 0..active {
                lane_pts[lane] = step_out[lane];
                let h = mix_point_x(lane_pts[lane].x);
                if (h & dp_mask) == 0 {
                    dp_table.insert(lane_pts[lane], lane_sc[lane], w as u8);
                    reseed.push(lane);
                } else if lane_len[lane] >= BL_MAX_CHAIN || lane_pts[lane].inf {
                    reseed.push(lane);
                }
            }
            if !reseed.is_empty() && !dp_table.is_full() {
                seed_lanes(
                    &reseed,
                    &mut rng,
                    &mut lane_pts,
                    &mut lane_sc,
                    &mut lane_len,
                    &mut prefix_map,
                    &mut ctr,
                );
            }
        }

        Self {
            m,
            w,
            s_budget,
            bit_pts,
            neg_bit_pts,
            jump_pts,
            jump_deltas,
            rerand_pts,
            rerand_deltas,
            dp_table,
            offline_ops: ctr,
        }
    }

    pub fn solve(&self, q: Point, fallback_seed: u64) -> SingleSolveOutcome {
        let mut ctr = OpCounter::default();
        let dp_mask = (1u64 << BL_DP_BITS) - 1;
        let max_valid = 1i128 << self.m;

        // Check if Q itself is already a stored DP!
        if let Some((a_dp, _)) = self.dp_table.lookup_exact(q) {
            if a_dp > 0 && a_dp < max_valid && (a_dp as u64).count_ones() == (self.w as u32) {
                let cand = a_dp as u64;
                if ec_scalar_mul_verify(Point::GENERATOR, cand) == q {
                    return SingleSolveOutcome {
                        recovered_x: cand,
                        verified: true,
                        advice_hit: true,
                        advice_ops: ctr,
                        total_online_ops: ctr,
                    };
                }
            }
        }

        // Launch W=64 parallel walk chains from Q and Q + rerand_pts[r] up to BL_ONLINE_WALK_CAP ops.
        let mut r_cursor = 0usize;
        let mut init_pairs = Vec::with_capacity(BATCH_W);
        let mut lane_pts = vec![q; BATCH_W];
        let mut lane_off = vec![0i128; BATCH_W];
        let mut lane_len = vec![0usize; BATCH_W];

        // Lane 0 starts at Q directly; lanes 1..BATCH_W start at Q + rerand[0..63].
        for _ in 1..BATCH_W {
            let r_idx = r_cursor % self.rerand_pts.len();
            r_cursor += 1;
            init_pairs.push((q, self.rerand_pts[r_idx]));
            lane_off[init_pairs.len()] = self.rerand_deltas[r_idx];
        }
        let mut out_buf = Vec::with_capacity(BATCH_W);
        ec_batch_add(&init_pairs, &mut out_buf, &mut ctr);
        for (i, &pt) in out_buf.iter().enumerate() {
            lane_pts[i + 1] = pt;
        }

        let mut step_pairs = Vec::with_capacity(BATCH_W);
        while ctr.group_ops < BL_ONLINE_WALK_CAP {
            // Check DPs on current lane points before advancing if len >= 1 (or initial rerand).
            for lane in 0..BATCH_W {
                let pt = lane_pts[lane];
                if !pt.inf && (mix_point_x(pt.x) & dp_mask) == 0 {
                    if let Some((a_dp, _)) = self.dp_table.lookup_exact(pt) {
                        let cand_i = a_dp - lane_off[lane];
                        if cand_i > 0 && cand_i < max_valid {
                            let cand = cand_i as u64;
                            if cand.count_ones() == (self.w as u32)
                                && ec_scalar_mul_verify(Point::GENERATOR, cand) == q
                            {
                                return SingleSolveOutcome {
                                    recovered_x: cand,
                                    verified: true,
                                    advice_hit: true,
                                    advice_ops: ctr,
                                    total_online_ops: ctr,
                                };
                            }
                        }
                    }
                }
            }

            let rem_ops = (BL_ONLINE_WALK_CAP - ctr.group_ops) as usize;
            let active = rem_ops.min(BATCH_W);
            if active == 0 {
                break;
            }
            step_pairs.clear();
            for lane in 0..active {
                if lane_len[lane] >= BL_MAX_CHAIN || lane_pts[lane].inf {
                    // Restart lane from next single-exchange re-randomizer Q + rerand!
                    let r_idx = r_cursor % self.rerand_pts.len();
                    r_cursor += 1;
                    step_pairs.push((q, self.rerand_pts[r_idx]));
                    lane_off[lane] = self.rerand_deltas[r_idx];
                    lane_len[lane] = 0;
                } else {
                    let h = mix_point_x(lane_pts[lane].x);
                    let br = (h >> 8) as usize & (BL_JUMP_ARITY - 1);
                    step_pairs.push((lane_pts[lane], self.jump_pts[br]));
                    lane_off[lane] += self.jump_deltas[br];
                    lane_len[lane] += 1;
                }
            }
            ec_batch_add(&step_pairs, &mut out_buf, &mut ctr);
            lane_pts[..active].copy_from_slice(&out_buf[..active]);
        }

        // Final DP check after reaching BL_ONLINE_WALK_CAP.
        for lane in 0..BATCH_W {
            let pt = lane_pts[lane];
            if !pt.inf && (mix_point_x(pt.x) & dp_mask) == 0 {
                if let Some((a_dp, _)) = self.dp_table.lookup_exact(pt) {
                    let cand_i = a_dp - lane_off[lane];
                    if cand_i > 0 && cand_i < max_valid {
                        let cand = cand_i as u64;
                        if cand.count_ones() == (self.w as u32)
                            && ec_scalar_mul_verify(Point::GENERATOR, cand) == q
                        {
                            return SingleSolveOutcome {
                                recovered_x: cand,
                                verified: true,
                                advice_hit: true,
                                advice_ops: ctr,
                                total_online_ops: ctr,
                            };
                        }
                    }
                }
            }
        }

        let advice_ops = ctr;
        let rec = online_coppersmith_fallback(
            q,
            FallbackCtx {
                m: self.m,
                w: self.w,
                s_budget: self.s_budget,
                bit_pts: &self.bit_pts,
                neg_bit_pts: &self.neg_bit_pts,
            },
            fallback_seed,
            &mut ctr,
        );
        let ok = rec < (1u64 << self.m)
            && rec.count_ones() == (self.w as u32)
            && ec_scalar_mul_verify(Point::GENERATOR, rec) == q;
        SingleSolveOutcome {
            recovered_x: rec,
            verified: ok,
            advice_hit: false,
            advice_ops,
            total_online_ops: ctr,
        }
    }
}

// ============================================================================
// Arm 3: `randomized_perm_split_advice` (Multi-Mask Compacted Advice Table)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RandomizedPermSplitAdvice {
    pub m: usize,
    pub w: usize,
    pub s_budget: usize,
    pub k_perm: usize,
    pub bit_pts: Vec<Point>,
    pub neg_bit_pts: Vec<Point>,
    pub table: OpenAdviceTable,
    pub probe_right_masks: Vec<Vec<u8>>,
    pub use_high_tier_first: bool,
    pub offline_ops: OpCounter,
}

impl RandomizedPermSplitAdvice {
    /// Build compacted multi-mask advice table of size `<= s_budget` AND offline group ops
    /// capped at `max_offline_group_ops` (matched to `coppersmith_split_advice`).
    pub fn build(
        m: usize,
        w: usize,
        s_budget: usize,
        masks_seed: u64,
        max_offline_group_ops: u64,
    ) -> Self {
        let mut ctr = OpCounter::default();
        let bit_pts = compute_bit_basis(m, &mut ctr);
        let neg_bit_pts: Vec<Point> = bit_pts.iter().map(|p| p.neg()).collect();
        let half = m / 2;
        let w_l = w / 2;

        // Generate candidate coordinate-split bit-masks: canonical half, complement half, then Fisher-Yates permutations.
        let mut rng = SplitMix64::new(masks_seed ^ ((m as u64) << 16) ^ (w as u64));
        let mut splits: Vec<(Vec<u8>, Vec<u8>)> = Vec::with_capacity(48);
        let left0: Vec<u8> = (0..(half as u8)).collect();
        let right0: Vec<u8> = ((half as u8)..(m as u8)).collect();
        splits.push((left0.clone(), right0.clone()));
        splits.push((right0, left0));
        for _ in 0..46 {
            splits.push(rng.balanced_partition(m));
        }

        let mut table = OpenAdviceTable::with_budget(s_budget);
        let mut prefix_map = MaskPointMap::with_capacity(s_budget + 1024);
        let mut probe_right_masks: Vec<Vec<u8>> = Vec::new();

        // Tier 1: pack distinct weight-w_L subsets across coordinate-split masks.
        for (l_bits, r_bits) in &splits {
            if table.is_full() || ctr.group_ops >= max_offline_group_ops {
                break;
            }
            let before = table.len();
            let l_masks = enumerate_subset_masks(l_bits, w_l, usize::MAX);
            insert_weight_k_masks(
                &l_masks,
                w_l as u8,
                &bit_pts,
                &mut table,
                &mut prefix_map,
                max_offline_group_ops,
                &mut ctr,
            );
            if table.len() > before || probe_right_masks.len() < 2 {
                probe_right_masks.push(r_bits.clone());
            }
        }
        let tier1_entries = table.len();
        let all_wl = binom(m, w_l) as usize;
        if tier1_entries == all_wl && w % 2 == 1 {
            // By Pigeonhole Principle, when all C(m, floor(w/2)) entries are stored and w is odd,
            // probing R_0 and its complement L_0 guarantees 100% coverage in at most 2 masks!
            probe_right_masks.truncate(2);
        }

        // Tier 2: if budget `s_budget` and `max_offline_group_ops` remain (`S > C(m, w_L)`),
        // pack distinct weight-(w_L + 1) subsets across masks.
        let w_hi = w_l + 1;
        let mut tier2_entries = 0usize;
        if !table.is_full() && ctr.group_ops < max_offline_group_ops && w_hi <= w {
            let start_len = table.len();
            for (l_bits, _) in &splits {
                if table.is_full() || ctr.group_ops >= max_offline_group_ops {
                    break;
                }
                let hi_masks = enumerate_subset_masks(l_bits, w_hi, usize::MAX);
                insert_weight_k_masks(
                    &hi_masks,
                    w_hi as u8,
                    &bit_pts,
                    &mut table,
                    &mut prefix_map,
                    max_offline_group_ops,
                    &mut ctr,
                );
            }
            tier2_entries = table.len() - start_len;
        }

        // Enable Tier-2 online fast-probe when expected high-tier hit multiplicity >= 1.
        let use_high_tier_first = tier2_entries > 0
            && (tier2_entries as u64) * binom(w, w_hi) >= binom(m, w_hi);
        let k_perm = probe_right_masks.len();

        Self {
            m,
            w,
            s_budget,
            k_perm,
            bit_pts,
            neg_bit_pts,
            table,
            probe_right_masks,
            use_high_tier_first,
            offline_ops: ctr,
        }
    }

    pub fn solve(&self, q: Point, fallback_seed: u64) -> SingleSolveOutcome {
        let mut ctr = OpCounter::default();
        let w_l = self.w / 2;
        let w_r = self.w - w_l;

        if self.use_high_tier_first {
            let all_bits: Vec<u8> = (0..(self.m as u8)).collect();
            let k_probe_hi = self.w - (w_l + 1);
            if let Some(cand) = probe_right_subsets(
                q,
                &all_bits,
                k_probe_hi,
                self.w as u8,
                &self.neg_bit_pts,
                &self.table,
                &mut ctr,
            ) {
                let ok = cand < (1u64 << self.m)
                    && cand.count_ones() == (self.w as u32)
                    && ec_scalar_mul_verify(Point::GENERATOR, cand) == q;
                if ok {
                    return SingleSolveOutcome {
                        recovered_x: cand,
                        verified: true,
                        advice_hit: true,
                        advice_ops: ctr,
                        total_online_ops: ctr,
                    };
                }
            }
        }

        for r_bits in &self.probe_right_masks {
            if let Some(cand) = probe_right_subsets(
                q,
                r_bits,
                w_r,
                self.w as u8,
                &self.neg_bit_pts,
                &self.table,
                &mut ctr,
            ) {
                let ok = cand < (1u64 << self.m)
                    && cand.count_ones() == (self.w as u32)
                    && ec_scalar_mul_verify(Point::GENERATOR, cand) == q;
                if ok {
                    return SingleSolveOutcome {
                        recovered_x: cand,
                        verified: true,
                        advice_hit: true,
                        advice_ops: ctr,
                        total_online_ops: ctr,
                    };
                }
            }
        }

        let advice_ops = ctr;
        let rec = online_coppersmith_fallback(
            q,
            FallbackCtx {
                m: self.m,
                w: self.w,
                s_budget: self.s_budget,
                bit_pts: &self.bit_pts,
                neg_bit_pts: &self.neg_bit_pts,
            },
            fallback_seed,
            &mut ctr,
        );
        let ok = rec < (1u64 << self.m)
            && rec.count_ones() == (self.w as u32)
            && ec_scalar_mul_verify(Point::GENERATOR, rec) == q;
        SingleSolveOutcome {
            recovered_x: rec,
            verified: ok,
            advice_hit: false,
            advice_ops,
            total_online_ops: ctr,
        }
    }
}

// ============================================================================
// Arm 4: `online_coppersmith_babystep_no_precomp` (`P = 0` Baseline)
// ============================================================================

pub fn solve_online_no_precomp(
    q: Point,
    m: usize,
    w: usize,
    s_budget: usize,
    seed: u64,
) -> SingleSolveOutcome {
    let mut ctr = OpCounter::default();
    let bit_pts = compute_bit_basis(m, &mut ctr);
    let neg_bit_pts: Vec<Point> = bit_pts.iter().map(|p| p.neg()).collect();
    let rec = online_coppersmith_fallback(
        q,
        FallbackCtx {
            m,
            w,
            s_budget,
            bit_pts: &bit_pts,
            neg_bit_pts: &neg_bit_pts,
        },
        seed,
        &mut ctr,
    );
    let ok = rec < (1u64 << m)
        && rec.count_ones() == (w as u32)
        && ec_scalar_mul_verify(Point::GENERATOR, rec) == q;
    SingleSolveOutcome {
        recovered_x: rec,
        verified: ok,
        advice_hit: false,
        advice_ops: OpCounter::default(),
        total_online_ops: ctr,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_mersenne61_field_arithmetic() {
        let mut ctr = OpCounter::default();
        assert_eq!(reduce128(0), 0);
        assert_eq!(reduce128(P as u128), 0);
        assert_eq!(
            reduce128(((P - 1) as u128) * ((P - 1) as u128)),
            1
        );
        let a = 1_234_567_890_123_456_789u64;
        let b = 2_109_876_543_210_987_654u64;
        let prod = fp_mul(a, b, &mut ctr);
        let expected = (((a as u128) * (b as u128)) % (P as u128)) as u64;
        assert_eq!(prod, expected);
        let inv_a = fp_inv(a, &mut ctr);
        assert_eq!(fp_mul(a, inv_a, &mut ctr), 1);
    }

    #[test]
    fn test_curve_prime_order_and_j_invariant() {
        let g = Point::GENERATOR;
        assert!(g.is_on_curve());
        assert!(!g.inf);
        let ng = ec_scalar_mul_verify(g, CURVE_N);
        assert!(ng.inf, "[n]G must equal point at infinity");
        // Verify j-invariant j = 1728 * 4a^3 / (4a^3 + 27b^2) != 0, 1728.
        let mut ctr = OpCounter::default();
        let a2 = fp_sqr(CURVE_A, &mut ctr);
        let a3 = fp_mul(a2, CURVE_A, &mut ctr);
        let four_a3 = fp_mul(4, a3, &mut ctr);
        let b2 = fp_sqr(CURVE_B, &mut ctr);
        let disc_term = fp_add(four_a3, fp_mul(27, b2, &mut ctr));
        assert_ne!(disc_term, 0);
        let j = fp_mul(
            fp_mul(1728, four_a3, &mut ctr),
            fp_inv(disc_term, &mut ctr),
            &mut ctr,
        );
        assert_eq!(j, CURVE_J);
        assert_ne!(j, 0);
        assert_ne!(j, 1728);
    }

    #[test]
    fn test_montgomery_batch_add_matches_single() {
        let mut ctr = OpCounter::default();
        let basis = compute_bit_basis(20, &mut ctr);
        let mut pairs = Vec::new();
        for i in 0..19 {
            pairs.push((basis[i], basis[i + 1]));
            pairs.push((basis[i], basis[i]));
            pairs.push((basis[i], basis[i].neg()));
        }
        let mut batch_out = Vec::new();
        ec_batch_add(&pairs, &mut batch_out, &mut ctr);
        for (idx, &(p1, p2)) in pairs.iter().enumerate() {
            let single = ec_add_single(p1, p2, &mut ctr);
            assert_eq!(batch_out[idx], single, "mismatch at lane {idx}");
            assert!(batch_out[idx].is_on_curve());
        }
    }

    #[test]
    fn test_vandermonde_identity_rust_parity() {
        for (m, w) in [(32usize, 4usize), (32, 5), (32, 6), (40, 4), (40, 5), (40, 6)] {
            let m1 = m / 2;
            let m2 = m - m1;
            let conv: u64 = (0..=w).map(|j| binom(m1, j) * binom(m2, w - j)).sum();
            assert_eq!(conv, binom(m, w));
            let center = binom(m1, w / 2) * binom(m2, w - w / 2);
            assert!(center < binom(m, w));
        }
    }

    #[test]
    fn test_all_four_arms_exact_blind_recovery() {
        let m = 32;
        let w = 4;
        let s = 256;
        let arm1 = CoppersmithFixedAdvice::build(m, w, s);
        let arm2 = WeightRestrictedBlDp::build(m, w, s, 2026122302);
        let arm3 = RandomizedPermSplitAdvice::build(
            m,
            w,
            s,
            2026122301,
            arm1.offline_ops.group_ops,
        );
        assert!(arm1.table.len() <= s);
        assert!(arm2.dp_table.len() <= s);
        assert!(arm3.table.len() <= s);
        assert!(arm3.offline_ops.group_ops <= arm1.offline_ops.group_ops);

        let mut rng = SplitMix64::new(999);
        for idx in 0..8 {
            let x = rng.sample_lhw_mask(m, w);
            let q = ec_scalar_mul_verify(Point::GENERATOR, x);
            let r1 = arm1.solve(q, 1000 + idx);
            let r2 = arm2.solve(q, 2000 + idx);
            let r3 = arm3.solve(q, 3000 + idx);
            let r4 = solve_online_no_precomp(q, m, w, s, 4000 + idx);
            assert!(r1.verified && r1.recovered_x == x);
            assert!(r2.verified && r2.recovered_x == x);
            assert!(r3.verified && r3.recovered_x == x);
            assert!(r4.verified && r4.recovered_x == x);
        }

        // Also test high-S post-saturation regime (m=32, w=5, S=4096) where j=5 layer activates.
        let arm1_hi = CoppersmithFixedAdvice::build(32, 5, 4096);
        let arm3_hi = RandomizedPermSplitAdvice::build(
            32,
            5,
            4096,
            2026122301,
            arm1_hi.offline_ops.group_ops,
        );
        assert_eq!(arm1_hi.table.len(), 4096);
        let x5 = rng.sample_lhw_mask(32, 5);
        let q5 = ec_scalar_mul_verify(Point::GENERATOR, x5);
        assert_eq!(arm1_hi.solve(q5, 5001).recovered_x, x5);
        assert_eq!(arm3_hi.solve(q5, 5002).recovered_x, x5);
    }
}
