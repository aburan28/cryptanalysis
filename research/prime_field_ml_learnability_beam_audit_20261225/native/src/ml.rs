#![forbid(unsafe_code)]

use crate::ec::{legendre_symbol, Curve, Point, Rng};

pub const FEAT_DIM: usize = 32;

/// Extract 32 FP64 features strictly from affine coordinates (x, y) and public prime p.
pub fn extract_features(x: u64, y: u64, p: u64, bits: u32) -> [f64; FEAT_DIM] {
    let mut f = [0.0f64; FEAT_DIM];
    let pf = p as f64;
    f[0] = (x as f64) / pf;
    f[1] = (y as f64) / pf;
    for i in 0..8 {
        f[2 + i] = ((x >> i) & 1) as f64;
        f[10 + i] = ((y >> i) & 1) as f64;
    }
    let shift_base = bits.saturating_sub(1);
    for i in 0..4u32 {
        let sh = shift_base.saturating_sub(i);
        f[18 + i as usize] = ((x >> sh) & 1) as f64;
        f[22 + i as usize] = ((y >> sh) & 1) as f64;
    }
    f[26] = ((x % 3) as f64) / 2.0;
    f[27] = ((x % 5) as f64) / 4.0;
    f[28] = ((x % 7) as f64) / 6.0;
    f[29] = ((x % 11) as f64) / 10.0;
    f[30] = legendre_symbol(x, p) as f64;
    f[31] = legendre_symbol(y, p) as f64;
    f
}

pub fn target_bit(k: u64, order: u64, target_kind: usize) -> u8 {
    match target_kind {
        0 => (k & 1) as u8,                  // LSB(k)
        1 => u8::from(k >= (order / 2)),     // MSB(k)
        2 => (k.count_ones() & 1) as u8,     // Hamming parity(k)
        _ => unreachable!(),
    }
}

pub fn build_dataset(
    curve: &Curve,
    scalars: &[u64],
    target_kind: usize,
    plant_coord_bit: bool,
) -> (Vec<[f64; FEAT_DIM]>, Vec<u8>) {
    let mut xs = Vec::with_capacity(scalars.len());
    let mut ys = Vec::with_capacity(scalars.len());
    for &k in scalars {
        let y_bit = target_bit(k, curve.order, target_kind);
        let pt = curve.scalar_mul(k, curve.gen);
        let (mut px, py) = match pt {
            Point::Affine(x, y) => (x, y),
            Point::Inf => (0, 0),
        };
        if plant_coord_bit {
            // Positive control: couple LSB of x coordinate directly to target bit.
            px = (px & !1u64) | (y_bit as u64);
        }
        xs.push(extract_features(px, py, curve.p, curve.bits));
        ys.push(y_bit);
    }
    (xs, ys)
}

#[inline]
fn sigmoid(z: f64) -> f64 {
    if z >= 0.0 {
        1.0 / (1.0 + (-z).exp())
    } else {
        let ez = z.exp();
        ez / (1.0 + ez)
    }
}

/// Standardize features using training mean/std.
pub fn standardize(
    x_train: &[[f64; FEAT_DIM]],
    x_test: &[[f64; FEAT_DIM]],
) -> (Vec<[f64; FEAT_DIM]>, Vec<[f64; FEAT_DIM]>) {
    let n = x_train.len() as f64;
    let mut mean = [0.0f64; FEAT_DIM];
    let mut var = [0.0f64; FEAT_DIM];
    for row in x_train {
        for j in 0..FEAT_DIM {
            mean[j] += row[j];
        }
    }
    for m in &mut mean {
        *m /= n;
    }
    for row in x_train {
        for j in 0..FEAT_DIM {
            let d = row[j] - mean[j];
            var[j] += d * d;
        }
    }
    let mut inv_std = [1.0f64; FEAT_DIM];
    for j in 0..FEAT_DIM {
        let sd = (var[j] / n).sqrt();
        inv_std[j] = if sd > 1e-9 { 1.0 / sd } else { 0.0 };
    }
    let norm = |data: &[[f64; FEAT_DIM]]| -> Vec<[f64; FEAT_DIM]> {
        data.iter()
            .map(|r| {
                let mut out = [0.0f64; FEAT_DIM];
                for j in 0..FEAT_DIM {
                    out[j] = (r[j] - mean[j]) * inv_std[j];
                }
                out
            })
            .collect()
    };
    (norm(x_train), norm(x_test))
}

/// Exact ROC-AUC via sorted Mann-Whitney U statistic (handles ties via mid-ranks).
pub fn roc_auc(probs: &[f64], labels: &[u8]) -> f64 {
    let n = probs.len();
    let mut pairs: Vec<(f64, u8)> = probs.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut n_pos = 0usize;
    let mut n_neg = 0usize;
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1 + j) as f64);
        for &(_, lbl) in &pairs[i..j] {
            if lbl == 1 {
                n_pos += 1;
                rank_sum_pos += avg_rank;
            } else {
                n_neg += 1;
            }
        }
        i = j;
    }
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    let np = n_pos as f64;
    let nn = n_neg as f64;
    (rank_sum_pos - 0.5 * np * (np + 1.0)) / (np * nn)
}

pub fn eval_binary(probs: &[f64], labels: &[u8]) -> (f64, f64, usize) {
    let mut correct = 0usize;
    for (&p, &y) in probs.iter().zip(labels.iter()) {
        let pred = u8::from(p >= 0.5);
        if pred == y {
            correct += 1;
        }
    }
    let acc = (correct as f64) / (labels.len() as f64);
    let auc = roc_auc(probs, labels);
    (acc, auc, correct)
}

/// Cholesky solver for SPD matrix A x = b (dimension D).
pub fn cholesky_solve(a: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let d = b.len();
    let mut l = vec![vec![0.0f64; d]; d];
    for i in 0..d {
        for j in 0..=i {
            let mut sum = a[i][j];
            for (&lik, &ljk) in l[i].iter().zip(l[j].iter()).take(j) {
                sum -= lik * ljk;
            }
            if i == j {
                l[i][j] = sum.max(1e-12).sqrt();
            } else {
                l[i][j] = sum / l[j][j];
            }
        }
    }
    // Forward substitution L y = b
    let mut y = vec![0.0f64; d];
    for i in 0..d {
        let mut sum = b[i];
        for k in 0..i {
            sum -= l[i][k] * y[k];
        }
        y[i] = sum / l[i][i];
    }
    // Backward substitution L^T x = y
    let mut x = vec![0.0f64; d];
    for i in (0..d).rev() {
        let mut sum = y[i];
        for (l_row, &xk) in l.iter().zip(x.iter()).skip(i + 1) {
            sum -= l_row[i] * xk;
        }
        x[i] = sum / l[i][i];
    }
    x
}

/// Learner (c): L2-regularized logistic linear probe via damped Newton-IRLS (exact global optimum).
pub fn fit_predict_logreg_l2(
    x_train: &[[f64; FEAT_DIM]],
    y_train: &[u8],
    x_test: &[[f64; FEAT_DIM]],
    lambda: f64,
    iters: usize,
) -> Vec<f64> {
    let d = FEAT_DIM + 1;
    let n = x_train.len() as f64;
    let mut w = vec![0.0f64; d];

    for _ in 0..iters {
        let mut grad = vec![0.0f64; d];
        let mut hess = vec![vec![0.0f64; d]; d];
        for (row, &yb) in x_train.iter().zip(y_train.iter()) {
            let mut z = w[FEAT_DIM];
            for j in 0..FEAT_DIM {
                z += w[j] * row[j];
            }
            let p = sigmoid(z);
            let err = p - (yb as f64);
            let wt = (p * (1.0 - p)).max(1e-6);
            for j in 0..FEAT_DIM {
                grad[j] += err * row[j];
            }
            grad[FEAT_DIM] += err;

            for j in 0..FEAT_DIM {
                let wj = wt * row[j];
                for k in j..FEAT_DIM {
                    hess[j][k] += wj * row[k];
                }
                hess[j][FEAT_DIM] += wj;
            }
            hess[FEAT_DIM][FEAT_DIM] += wt;
        }
        for j in 0..d {
            grad[j] /= n;
            let mut k = j;
            while k < d {
                hess[j][k] /= n;
                hess[k][j] = hess[j][k];
                k += 1;
            }
        }
        for j in 0..FEAT_DIM {
            grad[j] += lambda * w[j];
            hess[j][j] += lambda;
        }
        hess[FEAT_DIM][FEAT_DIM] += 1e-6;
        let step = cholesky_solve(&hess, &grad);
        let mut max_step = 0.0f64;
        for j in 0..d {
            w[j] -= step[j];
            max_step = max_step.max(step[j].abs());
        }
        if max_step < 1e-7 {
            break;
        }
    }

    x_test
        .iter()
        .map(|row| {
            let mut z = w[FEAT_DIM];
            for j in 0..FEAT_DIM {
                z += w[j] * row[j];
            }
            sigmoid(z)
        })
        .collect()
}

#[derive(Clone, Copy, Debug)]
pub struct MlpClsCfg {
    pub hidden: usize,
    pub epochs: usize,
    pub batch_size: usize,
    pub lr_max: f64,
    pub lr_min: f64,
    pub l2: f64,
}

/// Learner (a): 2-layer FP64 MLP (32 -> H=32 ReLU -> 1 sigmoid), mini-batch SGD + cosine LR + L2.
pub fn fit_predict_mlp_h32(
    x_train: &[[f64; FEAT_DIM]],
    y_train: &[u8],
    x_test: &[[f64; FEAT_DIM]],
    cfg: MlpClsCfg,
    rng: &mut Rng,
) -> Vec<f64> {
    let hidden = cfg.hidden;
    let epochs = cfg.epochs;
    let batch_size = cfg.batch_size;
    let lr_max = cfg.lr_max;
    let lr_min = cfg.lr_min;
    let l2 = cfg.l2;
    let scale1 = (2.0 / (FEAT_DIM as f64)).sqrt();
    let scale2 = (1.0 / (hidden as f64)).sqrt();
    let mut w1 = vec![[0.0f64; FEAT_DIM]; hidden];
    let mut b1 = vec![0.0f64; hidden];
    let mut w2 = vec![0.0f64; hidden];
    let mut b2 = 0.0f64;
    for h in 0..hidden {
        for w in &mut w1[h] {
            *w = rng.next_normal() * scale1;
        }
        w2[h] = rng.next_normal() * scale2;
    }

    let n = x_train.len();
    let mut order: Vec<usize> = (0..n).collect();
    let mut gw1 = vec![[0.0f64; FEAT_DIM]; hidden];
    let mut gb1 = vec![0.0f64; hidden];
    let mut gw2 = vec![0.0f64; hidden];
    let mut act = vec![0.0f64; hidden];

    for ep in 0..epochs {
        rng.shuffle(&mut order);
        let frac = (ep as f64) / (epochs.max(1) as f64);
        let lr = lr_min + 0.5 * (lr_max - lr_min) * (1.0 + (std::f64::consts::PI * frac).cos());
        let mut start = 0usize;
        while start < n {
            let end = (start + batch_size).min(n);
            let bs = (end - start) as f64;
            for h in 0..hidden {
                gw1[h] = [0.0f64; FEAT_DIM];
                gb1[h] = 0.0;
                gw2[h] = 0.0;
            }
            let mut gb2 = 0.0f64;

            for &idx in &order[start..end] {
                let row = &x_train[idx];
                let y = y_train[idx] as f64;
                let mut z = b2;
                for h in 0..hidden {
                    let mut pre = b1[h];
                    for j in 0..FEAT_DIM {
                        pre += w1[h][j] * row[j];
                    }
                    let a = if pre > 0.0 { pre } else { 0.0 };
                    act[h] = a;
                    z += w2[h] * a;
                }
                let p = sigmoid(z);
                let dz = p - y;
                gb2 += dz;
                for h in 0..hidden {
                    gw2[h] += dz * act[h];
                    if act[h] > 0.0 {
                        let dh = dz * w2[h];
                        gb1[h] += dh;
                        for j in 0..FEAT_DIM {
                            gw1[h][j] += dh * row[j];
                        }
                    }
                }
            }

            let inv_bs = 1.0 / bs;
            b2 -= lr * gb2 * inv_bs;
            for h in 0..hidden {
                w2[h] -= lr * (gw2[h] * inv_bs + l2 * w2[h]);
                b1[h] -= lr * gb1[h] * inv_bs;
                for j in 0..FEAT_DIM {
                    w1[h][j] -= lr * (gw1[h][j] * inv_bs + l2 * w1[h][j]);
                }
            }
            start = end;
        }
    }

    x_test
        .iter()
        .map(|row| {
            let mut z = b2;
            for h in 0..hidden {
                let mut pre = b1[h];
                for j in 0..FEAT_DIM {
                    pre += w1[h][j] * row[j];
                }
                if pre > 0.0 {
                    z += w2[h] * pre;
                }
            }
            sigmoid(z)
        })
        .collect()
}

#[derive(Clone, Debug)]
struct TreeNode {
    is_leaf: bool,
    feat: usize,
    thresh: f64,
    left: usize,
    right: usize,
    value: f64,
}

fn eval_tree(nodes: &[TreeNode], row: &[f64; FEAT_DIM]) -> f64 {
    let mut cur = 0usize;
    for _ in 0..8 {
        let nd = &nodes[cur];
        if nd.is_leaf {
            return nd.value;
        }
        cur = if row[nd.feat] <= nd.thresh { nd.left } else { nd.right };
    }
    nodes[cur].value
}

struct GbdtCtx<'a> {
    x_train: &'a [[f64; FEAT_DIM]],
    grad: &'a [f64],
    hess: &'a [f64],
    thresholds: &'a [[f64; 15]; FEAT_DIM],
    max_depth: usize,
    l2: f64,
}

fn build_gbdt_tree(ctx: &GbdtCtx<'_>) -> Vec<TreeNode> {
    let mut nodes = Vec::with_capacity(15);
    let root_indices: Vec<usize> = (0..ctx.x_train.len()).collect();

    fn build_node(
        ctx: &GbdtCtx<'_>,
        indices: &[usize],
        depth: usize,
        nodes: &mut Vec<TreeNode>,
    ) -> usize {
        let mut g_tot = 0.0f64;
        let mut h_tot = 0.0f64;
        for &i in indices {
            g_tot += ctx.grad[i];
            h_tot += ctx.hess[i];
        }
        let leaf_val = -g_tot / (h_tot + ctx.l2);
        let my_idx = nodes.len();
        nodes.push(TreeNode {
            is_leaf: true,
            feat: 0,
            thresh: 0.0,
            left: 0,
            right: 0,
            value: leaf_val,
        });
        if depth >= ctx.max_depth || indices.len() < 8 {
            return my_idx;
        }

        let parent_score = (g_tot * g_tot) / (h_tot + ctx.l2);
        let mut best_gain = 1e-7f64;
        let mut best_feat = 0usize;
        let mut best_thresh = 0.0f64;

        for f in 0..FEAT_DIM {
            let mut bin_g = [0.0f64; 16];
            let mut bin_h = [0.0f64; 16];
            let th = &ctx.thresholds[f];
            for &i in indices {
                let v = ctx.x_train[i][f];
                let mut b = 0usize;
                while b < 15 && v > th[b] {
                    b += 1;
                }
                bin_g[b] += ctx.grad[i];
                bin_h[b] += ctx.hess[i];
            }
            let mut gl = 0.0f64;
            let mut hl = 0.0f64;
            for b in 0..15 {
                gl += bin_g[b];
                hl += bin_h[b];
                let gr = g_tot - gl;
                let hr = h_tot - hl;
                if hl < 1e-6 || hr < 1e-6 {
                    continue;
                }
                let gain = 0.5 * ((gl * gl) / (hl + ctx.l2) + (gr * gr) / (hr + ctx.l2) - parent_score);
                if gain > best_gain {
                    best_gain = gain;
                    best_feat = f;
                    best_thresh = th[b];
                }
            }
        }

        if best_gain <= 1e-7 {
            return my_idx;
        }
        let mut left_idx = Vec::with_capacity(indices.len());
        let mut right_idx = Vec::with_capacity(indices.len());
        for &i in indices {
            if ctx.x_train[i][best_feat] <= best_thresh {
                left_idx.push(i);
            } else {
                right_idx.push(i);
            }
        }
        if left_idx.is_empty() || right_idx.is_empty() {
            return my_idx;
        }
        let left = build_node(ctx, &left_idx, depth + 1, nodes);
        let right = build_node(ctx, &right_idx, depth + 1, nodes);
        nodes[my_idx] = TreeNode {
            is_leaf: false,
            feat: best_feat,
            thresh: best_thresh,
            left,
            right,
            value: leaf_val,
        };
        my_idx
    }

    build_node(ctx, &root_indices, 0, &mut nodes);
    nodes
}

/// Learner (b): Boosted decision-tree ensemble (32 depth-3 trees, logistic log-loss, 16-bin splits).
pub fn fit_predict_gbdt_32x3(
    x_train: &[[f64; FEAT_DIM]],
    y_train: &[u8],
    x_test: &[[f64; FEAT_DIM]],
    n_trees: usize,
    max_depth: usize,
    lr: f64,
    l2: f64,
) -> Vec<f64> {
    let n = x_train.len();
    // Compute 15 quantile thresholds per feature from training data.
    let mut thresholds = [[0.0f64; 15]; FEAT_DIM];
    let mut col = vec![0.0f64; n];
    for f in 0..FEAT_DIM {
        for i in 0..n {
            col[i] = x_train[i][f];
        }
        col.sort_by(|a, b| a.total_cmp(b));
        for (b, th_slot) in thresholds[f].iter_mut().enumerate() {
            let idx = ((b + 1) * n) / 16;
            *th_slot = col[idx.min(n - 1)];
        }
    }

    let mut raw_train = vec![0.0f64; n];
    let mut raw_test = vec![0.0f64; x_test.len()];
    let mut grad = vec![0.0f64; n];
    let mut hess = vec![0.0f64; n];

    for _ in 0..n_trees {
        for i in 0..n {
            let p = sigmoid(raw_train[i]);
            grad[i] = p - (y_train[i] as f64);
            hess[i] = (p * (1.0 - p)).max(1e-6);
        }
        let ctx = GbdtCtx {
            x_train,
            grad: &grad,
            hess: &hess,
            thresholds: &thresholds,
            max_depth,
            l2,
        };
        let tree = build_gbdt_tree(&ctx);
        for i in 0..n {
            raw_train[i] += lr * eval_tree(&tree, &x_train[i]);
        }
        for i in 0..x_test.len() {
            raw_test[i] += lr * eval_tree(&tree, &x_test[i]);
        }
    }

    raw_test.into_iter().map(sigmoid).collect()
}
