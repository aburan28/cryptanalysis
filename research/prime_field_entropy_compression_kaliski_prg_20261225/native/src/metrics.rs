#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Lz77Token {
    Literal(u8),
    Match { dist: u16, len: u8 },
}

pub fn bits_to_bytes(bits: &[u8]) -> Vec<u8> {
    assert_eq!(bits.len() % 8, 0);
    let mut out = Vec::with_capacity(bits.len() / 8);
    let (chunks, _) = bits.as_chunks::<8>();
    for chunk in chunks {
        let mut b = 0u8;
        for (i, &bit) in chunk.iter().enumerate() {
            b |= (bit & 1) << i;
        }
        out.push(b);
    }
    out
}

pub fn bits_to_nibbles(bits: &[u8]) -> Vec<u8> {
    assert_eq!(bits.len() % 4, 0);
    let mut out = Vec::with_capacity(bits.len() / 4);
    let (chunks, _) = bits.as_chunks::<4>();
    for chunk in chunks {
        let mut nib = 0u8;
        for (i, &bit) in chunk.iter().enumerate() {
            nib |= (bit & 1) << i;
        }
        out.push(nib);
    }
    out
}

pub fn lz77_compress(data: &[u8], window: usize, max_len: usize) -> (Vec<Lz77Token>, usize) {
    let n = data.len();
    let mut tokens = Vec::with_capacity(n);
    let mut pos = 0usize;
    let mut total_bits = 0usize;
    while pos < n {
        let win_start = pos.saturating_sub(window);
        let mut best_len = 0usize;
        let mut best_dist = 0usize;
        let lim = max_len.min(n - pos);
        if lim >= 3 {
            for start in win_start..pos {
                let mut l = 0usize;
                while l < lim && data[start + l] == data[pos + l] {
                    l += 1;
                }
                if l > best_len {
                    best_len = l;
                    best_dist = pos - start;
                    if best_len == lim {
                        break;
                    }
                }
            }
        }
        if best_len >= 3 {
            tokens.push(Lz77Token::Match {
                dist: best_dist as u16,
                len: best_len as u8,
            });
            // 1 flag bit + 8-bit dist + 4-bit len = 13 bits (for 4-bit nibble alphabet)
            total_bits += 13;
            pos += best_len;
        } else {
            tokens.push(Lz77Token::Literal(data[pos]));
            // 1 flag bit + 4-bit literal = 5 bits
            total_bits += 5;
            pos += 1;
        }
    }
    (tokens, total_bits)
}

pub fn lz77_decompress(tokens: &[Lz77Token]) -> Vec<u8> {
    let mut out = Vec::new();
    for &tok in tokens {
        match tok {
            Lz77Token::Literal(b) => out.push(b),
            Lz77Token::Match { dist, len } => {
                let start = out.len() - (dist as usize);
                for i in 0..(len as usize) {
                    let b = out[start + i];
                    out.push(b);
                }
            }
        }
    }
    out
}

/// Exact Burrows-Wheeler Transform via cyclic rotation sort.
pub fn bwt_encode(data: &[u8]) -> (Vec<u8>, usize) {
    let n = data.len();
    assert!(n > 0);
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&a, &b| {
        for k in 0..n {
            let ca = data[(a + k) % n];
            let cb = data[(b + k) % n];
            if ca != cb {
                return ca.cmp(&cb);
            }
        }
        a.cmp(&b)
    });
    let mut out = Vec::with_capacity(n);
    let mut primary = 0usize;
    for (rank, &rot) in idx.iter().enumerate() {
        if rot == 0 {
            primary = rank;
        }
        out.push(data[(rot + n - 1) % n]);
    }
    (out, primary)
}

/// Exact inverse Burrows-Wheeler Transform via LF mapping.
pub fn bwt_decode(last_col: &[u8], primary: usize) -> Vec<u8> {
    let n = last_col.len();
    let mut counts = [0usize; 256];
    let mut occ_before = vec![0usize; n];
    for (i, &c) in last_col.iter().enumerate() {
        occ_before[i] = counts[c as usize];
        counts[c as usize] += 1;
    }
    let mut first_occ = [0usize; 256];
    let mut sum = 0usize;
    for c in 0..256 {
        first_occ[c] = sum;
        sum += counts[c];
    }
    let mut out = vec![0u8; n];
    let mut row = primary;
    for pos in (0..n).rev() {
        let c = last_col[row];
        out[pos] = c;
        row = first_occ[c as usize] + occ_before[row];
    }
    out
}

pub fn mtf_encode(data: &[u8]) -> Vec<u8> {
    let mut table: [u8; 256] = [0; 256];
    for (i, slot) in table.iter_mut().enumerate() {
        *slot = i as u8;
    }
    let mut out = Vec::with_capacity(data.len());
    for &b in data {
        let pos = table.iter().position(|&x| x == b).unwrap();
        out.push(pos as u8);
        if pos > 0 {
            table.copy_within(0..pos, 1);
            table[0] = b;
        }
    }
    out
}

pub fn shannon_entropy_bytes(data: &[u8]) -> f64 {
    let n = data.len() as f64;
    let mut counts = [0u32; 256];
    for &b in data {
        counts[b as usize] += 1;
    }
    let mut h = 0.0f64;
    for &c in &counts {
        if c > 0 {
            let p = (c as f64) / n;
            h -= p * p.log2();
        }
    }
    h
}

pub fn rle_runs(data: &[u8]) -> usize {
    if data.is_empty() {
        return 0;
    }
    let mut runs = 1usize;
    for i in 1..data.len() {
        if data[i] != data[i - 1] {
            runs += 1;
        }
    }
    runs
}

/// Exact Order-k Markov conditional entropy rate H_k in bits/bit.
pub fn conditional_entropy_order_k(bits: &[u8], k: usize) -> f64 {
    let n = bits.len();
    assert!(n > k);
    let num_ctx = 1usize << k;
    let mut c0 = vec![0u32; num_ctx];
    let mut c1 = vec![0u32; num_ctx];
    let mask = num_ctx - 1;
    let mut ctx = 0usize;
    for &b in &bits[..k] {
        ctx = ((ctx << 1) | ((b & 1) as usize)) & mask;
    }
    for &b in &bits[k..] {
        if (b & 1) == 0 {
            c0[ctx] += 1;
        } else {
            c1[ctx] += 1;
        }
        ctx = ((ctx << 1) | ((b & 1) as usize)) & mask;
    }
    let total = (n - k) as f64;
    let mut h = 0.0f64;
    for s in 0..num_ctx {
        let tot_s = c0[s] + c1[s];
        if tot_s == 0 {
            continue;
        }
        let w = (tot_s as f64) / total;
        let p0 = (c0[s] as f64) / (tot_s as f64);
        let p1 = (c1[s] as f64) / (tot_s as f64);
        let mut hs = 0.0f64;
        if p0 > 0.0 {
            hs -= p0 * p0.log2();
        }
        if p1 > 0.0 {
            hs -= p1 * p1.log2();
        }
        h += w * hs;
    }
    h
}

/// Exact F_2 Berlekamp-Massey algorithm using bit-packed u64 words.
/// Returns (linear_complexity L, profile_jump_count, connection_poly_bits).
pub fn berlekamp_massey_f2(bits: &[u8]) -> (usize, usize, Vec<u8>) {
    let n = bits.len();
    let words = (n + 64) / 64;
    let mut c = vec![0u64; words];
    let mut b = vec![0u64; words];
    let mut s_rev = vec![0u64; words];
    c[0] = 1;
    b[0] = 1;

    let mut l = 0usize;
    let mut m = 1usize;
    let mut jumps = 0usize;

    for (idx, &bit_val) in bits.iter().enumerate() {
        // Shift s_rev left by 1 bit and insert bits[idx] at bit 0
        let mut carry = (bit_val & 1) as u64;
        for w in s_rev.iter_mut() {
            let next_carry = *w >> 63;
            *w = (*w << 1) | carry;
            carry = next_carry;
        }

        // Discrepancy d = parity of popcount(c & s_rev) over 0..=l
        let active_words = (l / 64) + 1;
        let mut d = 0u32;
        for w in 0..active_words {
            d ^= (c[w] & s_rev[w]).count_ones() & 1;
        }

        if d == 1 {
            let old_c = c.clone();
            // c ^= (b << m)
            let word_shift = m / 64;
            let bit_shift = m % 64;
            for (w, &bw) in b.iter().enumerate() {
                if bw == 0 {
                    continue;
                }
                let dst = w + word_shift;
                if dst < words {
                    c[dst] ^= bw << bit_shift;
                }
                if bit_shift > 0 && dst + 1 < words {
                    c[dst + 1] ^= bw >> (64 - bit_shift);
                }
            }
            if 2 * l <= idx {
                l = idx + 1 - l;
                b = old_c;
                m = 1;
                jumps += 1;
            } else {
                m += 1;
            }
        } else {
            m += 1;
        }
    }

    let mut poly = vec![0u8; l + 1];
    for i in 0..=l {
        poly[i] = ((c[i / 64] >> (i % 64)) & 1) as u8;
    }
    (l, jumps, poly)
}

#[cfg_attr(not(test), allow(dead_code))]
pub fn verify_lfsr_recurrence(bits: &[u8], poly: &[u8], l: usize) -> bool {
    if poly.len() != l + 1 || poly[0] != 1 {
        return false;
    }
    for t in l..bits.len() {
        let mut acc = 0u8;
        for i in 0..=l {
            acc ^= poly[i] & bits[t - i];
        }
        if acc != 0 {
            return false;
        }
    }
    true
}

#[derive(Clone, Debug)]
pub struct StreamMetrics {
    pub lz77_ratio: f64,
    pub lz77_decode_ok: bool,
    pub bwt_decode_ok: bool,
    pub bwt_mtf_h0: f64,
    pub bwt_rle_runs: f64,
    pub h1: f64,
    pub h2: f64,
    pub h3: f64,
    pub bm_l: usize,
    pub bm_l_ratio: f64,
    pub bm_jumps: f64,
    pub monobit_z: f64,
    pub runs_z: f64,
    pub autocorr_max16: f64,
    pub apen_m2: f64,
}

pub fn compute_apen_m2(bits: &[u8]) -> f64 {
    let n = bits.len();
    let mut c2 = [0u32; 4];
    let mut c3 = [0u32; 8];
    for i in 0..n {
        let b0 = (bits[i] & 1) as usize;
        let b1 = (bits[(i + 1) % n] & 1) as usize;
        let b2 = (bits[(i + 2) % n] & 1) as usize;
        c2[(b0 << 1) | b1] += 1;
        c3[(b0 << 2) | (b1 << 1) | b2] += 1;
    }
    let nf = n as f64;
    let phi = |counts: &[u32]| -> f64 {
        let mut s = 0.0f64;
        for &c in counts {
            if c > 0 {
                let p = (c as f64) / nf;
                s += p * p.ln();
            }
        }
        s
    };
    phi(&c2) - phi(&c3)
}

pub fn evaluate_stream(bits: &[u8], lz77_win: usize, lz77_max_len: usize) -> StreamMetrics {
    let n = bits.len();
    let bytes = bits_to_bytes(bits);
    let nibbles = bits_to_nibbles(bits);

    // 1. Exact nibble-aligned LZ77 + round-trip check (non-degenerate on uniform streams)
    let (tokens, lz_bits) = lz77_compress(&nibbles, lz77_win, lz77_max_len.min(18));
    let recon = lz77_decompress(&tokens);
    let lz77_decode_ok = recon == nibbles;
    let lz77_ratio = (lz_bits as f64) / (n as f64);

    // 2. Exact BWT + MTF + RLE + round-trip check
    let (bwt, primary) = bwt_encode(&bytes);
    let bwt_recon = bwt_decode(&bwt, primary);
    let bwt_decode_ok = bwt_recon == bytes;
    let mtf = mtf_encode(&bwt);
    let bwt_mtf_h0 = shannon_entropy_bytes(&mtf);
    let bwt_rle_runs = rle_runs(&mtf) as f64;

    // 3. Order-1, 2, 3 Markov conditional entropy
    let h1 = conditional_entropy_order_k(bits, 1);
    let h2 = conditional_entropy_order_k(bits, 2);
    let h3 = conditional_entropy_order_k(bits, 3);

    // 4. Exact F_2 Berlekamp-Massey
    let (bm_l, bm_jumps, _poly) = berlekamp_massey_f2(bits);
    let bm_l_ratio = (bm_l as f64) / ((n as f64) / 2.0);

    // 5. Monobit, Runs, Autocorrelation (1..16), ApEn(m=2)
    let ones: usize = bits.iter().map(|&b| (b & 1) as usize).sum();
    let nf = n as f64;
    let pi = (ones as f64) / nf;
    let monobit_z = (2.0 * (ones as f64) - nf) / nf.sqrt();

    let mut runs = 1usize;
    for i in 1..n {
        if bits[i] != bits[i - 1] {
            runs += 1;
        }
    }
    let denom = 2.0 * nf.sqrt() * pi * (1.0 - pi);
    let runs_z = if denom > 1e-12 {
        ((runs as f64) - (2.0 * nf * pi * (1.0 - pi) + 1.0)) / denom
    } else {
        -100.0
    };

    let mut autocorr_max16 = 0.0f64;
    for lag in 1..=16usize {
        let len = n - lag;
        let mut s = 0i64;
        for i in 0..len {
            if bits[i] == bits[i + lag] {
                s += 1;
            } else {
                s -= 1;
            }
        }
        let z = (s as f64).abs() / (len as f64).sqrt();
        if z > autocorr_max16 {
            autocorr_max16 = z;
        }
    }

    let apen_m2 = compute_apen_m2(bits);

    StreamMetrics {
        lz77_ratio,
        lz77_decode_ok,
        bwt_decode_ok,
        bwt_mtf_h0,
        bwt_rle_runs,
        h1,
        h2,
        h3,
        bm_l,
        bm_l_ratio,
        bm_jumps: bm_jumps as f64,
        monobit_z,
        runs_z,
        autocorr_max16,
        apen_m2,
    }
}

/// Strictly out-of-sample prequential Order-k PPM next-bit predictor with escape backoff.
pub fn eval_ppm_online(bits: &[u8], max_order: usize, train_len: usize) -> (usize, usize) {
    let mut tables: Vec<Vec<[u32; 2]>> = (0..=max_order)
        .map(|k| vec![[0u32; 2]; 1usize << k])
        .collect();

    let update = |t: usize, tables: &mut [Vec<[u32; 2]>]| {
        let b = (bits[t] & 1) as usize;
        let mut ctx = 0usize;
        tables[0][0][b] += 1;
        for k in 1..=max_order {
            if t < k {
                break;
            }
            ctx |= ((bits[t - k] & 1) as usize) << (k - 1);
            tables[k][ctx][b] += 1;
        }
    };

    for t in 0..train_len {
        update(t, &mut tables);
    }

    let mut correct = 0usize;
    let total = bits.len() - train_len;
    for t in train_len..bits.len() {
        let mut pred = 0u8;
        let mut decided = false;
        // Backoff from max_order down to 0
        for k in (0..=max_order).rev() {
            let mut ctx = 0usize;
            for j in 1..=k {
                ctx |= ((bits[t - j] & 1) as usize) << (j - 1);
            }
            let c0 = tables[k][ctx][0];
            let c1 = tables[k][ctx][1];
            if c0 != c1 {
                pred = u8::from(c1 > c0);
                decided = true;
                break;
            }
        }
        if !decided {
            pred = 0;
        }
        if pred == (bits[t] & 1) {
            correct += 1;
        }
        update(t, &mut tables);
    }
    (correct, total)
}

#[derive(Clone, Copy, Default)]
struct Lz78Node {
    child: [usize; 2],
    count: [u32; 2],
}

/// Strictly out-of-sample online LZ78 incremental phrase-trie next-bit predictor.
pub fn eval_lz78_online(bits: &[u8], train_len: usize) -> (usize, usize) {
    let mut nodes = vec![Lz78Node::default()];
    let mut cur = 0usize;

    let step_trie = |bit: usize, cur: &mut usize, nodes: &mut Vec<Lz78Node>| {
        nodes[*cur].count[bit] += 1;
        let nxt = nodes[*cur].child[bit];
        if nxt == 0 {
            let new_idx = nodes.len();
            nodes.push(Lz78Node::default());
            nodes[*cur].child[bit] = new_idx;
            *cur = 0;
        } else {
            *cur = nxt;
        }
    };

    for &b in &bits[..train_len] {
        step_trie((b & 1) as usize, &mut cur, &mut nodes);
    }

    let mut correct = 0usize;
    let total = bits.len() - train_len;
    for &b in &bits[train_len..] {
        let bit = (b & 1) as usize;
        let node = nodes[cur];
        let pred = if node.count[0] != node.count[1] {
            usize::from(node.count[1] > node.count[0])
        } else {
            let root = nodes[0];
            usize::from(root.count[1] > root.count[0])
        };
        if pred == bit {
            correct += 1;
        }
        step_trie(bit, &mut cur, &mut nodes);
    }
    (correct, total)
}

/// Online F_2 Berlekamp-Massey predictor trained on prefix `0..train_len`.
pub fn eval_bm_online(bits: &[u8], train_len: usize) -> (usize, usize) {
    let (l, _jumps, poly) = berlekamp_massey_f2(&bits[..train_len]);
    let mut correct = 0usize;
    let total = bits.len() - train_len;
    for t in train_len..bits.len() {
        let mut pred = 0u8;
        for i in 1..=l {
            if poly[i] == 1 {
                pred ^= bits[t - i] & 1;
            }
        }
        if pred == (bits[t] & 1) {
            correct += 1;
        }
    }
    (correct, total)
}
