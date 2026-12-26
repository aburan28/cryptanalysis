#![forbid(unsafe_code)]

use std::collections::BTreeMap;

pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % m as u128) as u64
}

pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        (a - b) % m
    } else {
        let bm = b % m;
        let am = a % m;
        if am >= bm {
            am - bm
        } else {
            m - (bm - am)
        }
    }
}

pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    // Deterministic bases for all u64
    let bases = [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    'outer: for &a in &bases {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

pub fn legendre(a: i128, p: u64) -> i32 {
    let am = a.rem_euclid(p as i128) as u64;
    if am == 0 {
        return 0;
    }
    let r = pow_mod(am, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if pow_mod(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mul_mod(t, t, p);
        while t2 != 1 {
            t2 = mul_mod(t2, t2, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

pub fn primes_up_to(limit: u64) -> Vec<u64> {
    if limit < 2 {
        return Vec::new();
    }
    let lim = limit as usize;
    let mut sieve = vec![true; lim + 1];
    sieve[0] = false;
    sieve[1] = false;
    let mut i = 2usize;
    while i * i <= lim {
        if sieve[i] {
            let mut j = i * i;
            while j <= lim {
                sieve[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    (2..=lim).filter(|&k| sieve[k]).map(|k| k as u64).collect()
}

pub fn is_squarefree_u128(mut n: u128) -> bool {
    if n == 0 {
        return false;
    }
    if n.is_multiple_of(4) {
        return false;
    }
    if n.is_multiple_of(2) {
        n /= 2;
    }
    let mut d = 3u128;
    while d * d <= n {
        if n.is_multiple_of(d) {
            n /= d;
            if n.is_multiple_of(d) {
                return false;
            }
        }
        d += 2;
    }
    true
}

pub fn is_fundamental_discriminant(d: i128) -> bool {
    if d <= 1 {
        return false;
    }
    let du = d as u128;
    if du % 4 == 1 {
        is_squarefree_u128(du)
    } else if du.is_multiple_of(4) {
        let q = du / 4;
        (q % 4 == 2 || q % 4 == 3) && is_squarefree_u128(q)
    } else {
        false
    }
}

/// Exact Euclidean rational reconstruction of `x mod p`:
/// returns `(a, b, steps)` with `b > 0`, `gcd(|a|, b) == 1`,
/// `|a| <= floor(sqrt(p))`, `b <= floor(sqrt(p))`, and `(a - b*x) % p == 0`.
pub fn rational_reconstruct(x: u64, p: u64) -> (i64, i64, u64) {
    let xm = x % p;
    if xm == 0 {
        return (0, 1, 1);
    }
    let bound = isqrt_u64(p) as i128;
    let mut r0 = p as i128;
    let mut r1 = xm as i128;
    let mut t0 = 0i128;
    let mut t1 = 1i128;
    let mut steps = 0u64;
    while r1 > bound {
        let q = r0 / r1;
        let nr = r0 - q * r1;
        let nt = t0 - q * t1;
        r0 = r1;
        r1 = nr;
        t0 = t1;
        t1 = nt;
        steps += 1;
    }
    let (a, b) = if t1 < 0 { (-r1, -t1) } else { (r1, t1) };
    (a as i64, b as i64, steps.max(1))
}

/// Trial-divide `n > 0` over sorted `primes`, returning `(exponents, cofactor, div_ops)`.
pub fn trial_factor_over_primes(mut n: u128, primes: &[u64]) -> (Vec<(usize, u32)>, u128, u64) {
    let mut exps = Vec::new();
    let mut ops = 0u64;
    if n <= u64::MAX as u128 {
        let mut n64 = n as u64;
        let max_p = *primes.last().unwrap_or(&0);
        for (idx, &pr) in primes.iter().enumerate() {
            if pr * pr > n64 {
                if n64 > 1 && n64 <= max_p {
                    ops += 1;
                    if let Ok(j) = primes.binary_search(&n64) {
                        exps.push((j, 1));
                        n64 = 1;
                    }
                }
                break;
            }
            ops += 1;
            if n64.is_multiple_of(pr) {
                let mut e = 0u32;
                while n64.is_multiple_of(pr) {
                    n64 /= pr;
                    e += 1;
                    ops += 1;
                }
                exps.push((idx, e));
                if n64 == 1 {
                    break;
                }
            }
        }
        return (exps, n64 as u128, ops);
    }
    for (idx, &pr) in primes.iter().enumerate() {
        let pr128 = pr as u128;
        if pr128 * pr128 > n {
            if n > 1 && n <= *primes.last().unwrap_or(&0) as u128 {
                ops += 1;
                if let Ok(j) = primes.binary_search(&(n as u64)) {
                    exps.push((j, 1));
                    n = 1;
                }
            }
            break;
        }
        ops += 1;
        if n.is_multiple_of(pr128) {
            let mut e = 0u32;
            while n.is_multiple_of(pr128) {
                n /= pr128;
                e += 1;
                ops += 1;
            }
            exps.push((idx, e));
            if n == 1 {
                break;
            }
        }
    }
    (exps, n, ops)
}

/// Quick B-smoothness test over sorted `primes` (counts ops).
pub fn is_smooth_over_primes(mut n: u128, primes: &[u64]) -> (bool, u64) {
    if n == 0 {
        return (false, 1);
    }
    if n == 1 {
        return (true, 1);
    }
    let max_p = *primes.last().unwrap_or(&0);
    let mut ops = 0u64;
    if n <= u64::MAX as u128 {
        let mut n64 = n as u64;
        for &pr in primes {
            if pr * pr > n64 {
                break;
            }
            ops += 1;
            while n64.is_multiple_of(pr) {
                n64 /= pr;
                ops += 1;
            }
            if n64 == 1 {
                return (true, ops);
            }
        }
        return (n64 <= max_p, ops);
    }
    let max_p128 = max_p as u128;
    for &pr in primes {
        let pr128 = pr as u128;
        if pr128 * pr128 > n {
            break;
        }
        ops += 1;
        while n.is_multiple_of(pr128) {
            n /= pr128;
            ops += 1;
        }
        if n == 1 {
            return (true, ops);
        }
    }
    (n <= max_p128, ops)
}

fn elim_sorted_row(
    target: &[(usize, u64)],
    piv: &[(usize, u64)],
    piv_col: usize,
    factor: u64,
    modulus: u64,
    ops: &mut u64,
) -> Vec<(usize, u64)> {
    let mut out = Vec::with_capacity(target.len() + piv.len());
    let mut i = 0usize;
    let mut j = 0usize;
    while i < target.len() && j < piv.len() {
        let (tc, tv) = target[i];
        let (pc, pv) = piv[j];
        if tc == piv_col {
            i += 1;
            continue;
        }
        if pc == piv_col {
            j += 1;
            continue;
        }
        if tc < pc {
            out.push((tc, tv));
            i += 1;
        } else if pc < tc {
            let delta = mul_mod(factor, pv, modulus);
            *ops += 1;
            let nv = if delta == 0 { 0 } else { modulus - delta };
            if nv != 0 {
                out.push((pc, nv));
            }
            j += 1;
        } else {
            let delta = mul_mod(factor, pv, modulus);
            *ops += 1;
            let nv = sub_mod(tv, delta, modulus);
            if nv != 0 {
                out.push((tc, nv));
            }
            i += 1;
            j += 1;
        }
    }
    while i < target.len() {
        let (tc, tv) = target[i];
        if tc != piv_col {
            out.push((tc, tv));
        }
        i += 1;
    }
    while j < piv.len() {
        let (pc, pv) = piv[j];
        if pc != piv_col {
            let delta = mul_mod(factor, pv, modulus);
            *ops += 1;
            let nv = if delta == 0 { 0 } else { modulus - delta };
            if nv != 0 {
                out.push((pc, nv));
            }
        }
        j += 1;
    }
    out
}

/// Sparse Markowitz Gaussian elimination to find a nontrivial right-nullspace vector
/// `v` (`M * v == 0 mod modulus`) of a sparse matrix with `n_cols` columns.
/// Uses flat sorted `Vec<(usize, u64)>` rows for high cache locality.
pub fn sparse_nullspace_mod(
    rows_in: &[Vec<(usize, u64)>],
    n_cols: usize,
    modulus: u64,
) -> (Option<Vec<u64>>, u64, usize) {
    let mut rows: Vec<Vec<(usize, u64)>> = Vec::with_capacity(rows_in.len());
    for r in rows_in {
        let mut tmp: Vec<(usize, u64)> = r
            .iter()
            .filter_map(|&(c, v)| {
                let vm = v % modulus;
                if vm != 0 { Some((c, vm)) } else { None }
            })
            .collect();
        tmp.sort_unstable_by_key(|&(c, _)| c);
        let mut merged: Vec<(usize, u64)> = Vec::with_capacity(tmp.len());
        for (c, v) in tmp {
            if let Some(last) = merged.last_mut() {
                if last.0 == c {
                    last.1 = add_mod(last.1, v, modulus);
                    if last.1 == 0 {
                        merged.pop();
                    }
                    continue;
                }
            }
            merged.push((c, v));
        }
        if !merged.is_empty() {
            rows.push(merged);
        }
    }

    let mut ops = 0u64;
    let mut pivot_rows: Vec<(usize, Vec<(usize, u64)>)> = Vec::with_capacity(n_cols);
    let mut used_cols = vec![false; n_cols];
    let mut active: Vec<usize> = (0..rows.len()).collect();
    let mut col_deg = vec![0usize; n_cols];

    while !active.is_empty() && pivot_rows.len() < n_cols {
        col_deg.fill(0);
        for &ri in &active {
            for &(c, _) in &rows[ri] {
                col_deg[c] += 1;
            }
        }
        let mut best: Option<(usize, usize, usize, u64)> = None;
        for &ri in &active {
            let rlen = rows[ri].len();
            if rlen == 0 {
                continue;
            }
            let rdeg = rlen - 1;
            for &(c, v) in &rows[ri] {
                let score = rdeg * col_deg[c].saturating_sub(1);
                if best.is_none_or(|(bs, _, _, _)| score < bs) {
                    best = Some((score, ri, c, v));
                    if score == 0 {
                        break;
                    }
                }
            }
            if best.is_some_and(|(bs, _, _, _)| bs == 0) {
                break;
            }
        }
        let Some((_, piv_ri, piv_col, piv_val)) = best else {
            break;
        };

        let mut piv_row = std::mem::take(&mut rows[piv_ri]);
        let Some(inv) = inv_mod(piv_val, modulus) else {
            return (None, ops, pivot_rows.len());
        };
        ops += 1;
        if inv != 1 {
            for (_, v) in &mut piv_row {
                *v = mul_mod(*v, inv, modulus);
                ops += 1;
            }
        }
        used_cols[piv_col] = true;

        let mut next_active = Vec::with_capacity(active.len());
        for &ri in &active {
            if ri == piv_ri {
                continue;
            }
            if let Ok(pos) = rows[ri].binary_search_by_key(&piv_col, |&(c, _)| c) {
                let factor = rows[ri][pos].1;
                rows[ri] = elim_sorted_row(&rows[ri], &piv_row, piv_col, factor, modulus, &mut ops);
            }
            if !rows[ri].is_empty() {
                next_active.push(ri);
            }
        }
        active = next_active;
        pivot_rows.push((piv_col, piv_row));
    }

    let rank = pivot_rows.len();
    if rank >= n_cols {
        return (None, ops, rank);
    }
    let Some(free_col) = used_cols.iter().position(|&u| !u) else {
        return (None, ops, rank);
    };
    let mut sol = vec![0u64; n_cols];
    sol[free_col] = 1;

    for (piv_col, piv_row) in pivot_rows.iter().rev() {
        let mut sum = 0u64;
        for &(c, v) in piv_row {
            if c != *piv_col && sol[c] != 0 {
                sum = add_mod(sum, mul_mod(v, sol[c], modulus), modulus);
                ops += 1;
            }
        }
        sol[*piv_col] = if sum == 0 { 0 } else { modulus - sum };
    }
    (Some(sol), ops, rank)
}

/// Sparse Markowitz Gaussian elimination for an inhomogeneous linear system
/// `A * x == b mod modulus` (`n_cols` unknowns).
/// Returns `(Option<Vec<u64>>, field_ops, rank)`.
pub fn sparse_solve_linear_mod(
    rows_in: &[(Vec<(usize, u64)>, u64)],
    n_cols: usize,
    modulus: u64,
) -> (Option<Vec<u64>>, u64, usize) {
    let mut rows: Vec<(BTreeMap<usize, u64>, u64)> = Vec::with_capacity(rows_in.len());
    for (r, rhs) in rows_in {
        let mut map = BTreeMap::new();
        for &(c, v) in r {
            let vm = v % modulus;
            if vm != 0 {
                let entry = map.entry(c).or_insert(0);
                *entry = add_mod(*entry, vm, modulus);
                if *entry == 0 {
                    map.remove(&c);
                }
            }
        }
        if !map.is_empty() || (*rhs % modulus) != 0 {
            rows.push((map, *rhs % modulus));
        }
    }

    let mut ops = 0u64;
    let mut pivot_rows: Vec<(usize, BTreeMap<usize, u64>, u64)> = Vec::with_capacity(n_cols);
    let mut active: Vec<usize> = (0..rows.len()).collect();

    while !active.is_empty() && pivot_rows.len() < n_cols {
        let mut col_deg = vec![0usize; n_cols];
        for &ri in &active {
            for &c in rows[ri].0.keys() {
                col_deg[c] += 1;
            }
        }
        let mut best: Option<(usize, usize, usize)> = None;
        for &ri in &active {
            let rlen = rows[ri].0.len();
            if rlen == 0 {
                continue;
            }
            for &c in rows[ri].0.keys() {
                let score = (rlen - 1) * (col_deg[c].saturating_sub(1));
                if best.is_none_or(|(bs, _, _)| score < bs) {
                    best = Some((score, ri, c));
                    if score == 0 {
                        break;
                    }
                }
            }
            if best.is_some_and(|(bs, _, _)| bs == 0) {
                break;
            }
        }
        let Some((_, piv_ri, piv_col)) = best else {
            break;
        };

        let (mut piv_map, mut piv_rhs) = std::mem::take(&mut rows[piv_ri]);
        let piv_val = piv_map[&piv_col];
        let Some(inv) = inv_mod(piv_val, modulus) else {
            return (None, ops, pivot_rows.len());
        };
        ops += 1;
        if inv != 1 {
            for v in piv_map.values_mut() {
                *v = mul_mod(*v, inv, modulus);
                ops += 1;
            }
            piv_rhs = mul_mod(piv_rhs, inv, modulus);
            ops += 1;
        }

        let mut next_active = Vec::with_capacity(active.len());
        for &ri in &active {
            if ri == piv_ri {
                continue;
            }
            if let Some(factor) = rows[ri].0.remove(&piv_col) {
                for (&c, &pv) in &piv_map {
                    if c == piv_col {
                        continue;
                    }
                    let delta = mul_mod(factor, pv, modulus);
                    ops += 1;
                    let cur = rows[ri].0.get(&c).copied().unwrap_or(0);
                    let nv = sub_mod(cur, delta, modulus);
                    if nv == 0 {
                        rows[ri].0.remove(&c);
                    } else {
                        rows[ri].0.insert(c, nv);
                    }
                }
                let rdelta = mul_mod(factor, piv_rhs, modulus);
                ops += 1;
                rows[ri].1 = sub_mod(rows[ri].1, rdelta, modulus);
            }
            if !rows[ri].0.is_empty() {
                next_active.push(ri);
            }
        }
        active = next_active;
        pivot_rows.push((piv_col, piv_map, piv_rhs));
    }

    let rank = pivot_rows.len();
    if rank < n_cols {
        // Still allow partial back-substitution if target column is determined
        let mut sol = vec![0u64; n_cols];
        for (piv_col, piv_map, piv_rhs) in pivot_rows.iter().rev() {
            let mut sum = 0u64;
            for (&c, &v) in piv_map {
                if c != *piv_col && sol[c] != 0 {
                    sum = add_mod(sum, mul_mod(v, sol[c], modulus), modulus);
                    ops += 1;
                }
            }
            sol[*piv_col] = sub_mod(*piv_rhs, sum, modulus);
        }
        return (Some(sol), ops, rank);
    }

    let mut sol = vec![0u64; n_cols];
    for (piv_col, piv_map, piv_rhs) in pivot_rows.iter().rev() {
        let mut sum = 0u64;
        for (&c, &v) in piv_map {
            if c != *piv_col && sol[c] != 0 {
                sum = add_mod(sum, mul_mod(v, sol[c], modulus), modulus);
                ops += 1;
            }
        }
        sol[*piv_col] = sub_mod(*piv_rhs, sum, modulus);
    }
    (Some(sol), ops, rank)
}
