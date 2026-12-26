// Probe: fplll via extern "C" shim, exact-integer LLL check (port of suite lattice.rs int_gs / int_gs_is_reduced),
// and p recovery from the first reduced vector. Local development check, not a benchmark record, [pcc:unverified].
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Signed, Zero, Num};
use std::ffi::{CStr, CString};
use std::os::raw::{c_char, c_double, c_int};
use std::time::Instant;

extern "C" {
    fn fplll_lll_reduce(rows: c_int, cols: c_int, entries: *const *const c_char, delta: c_double, eta: c_double, out: *mut *mut *mut c_char) -> c_int;
    fn fplll_shim_free(n: c_int, p: *mut *mut c_char);
}

fn fplll_reduce(b: &[Vec<BigInt>], delta: f64, eta: f64) -> Result<Vec<Vec<BigInt>>, i32> {
    let (r, c) = (b.len(), b[0].len());
    let strs: Vec<CString> = b.iter().flatten().map(|x| CString::new(x.to_string()).unwrap()).collect();
    let ptrs: Vec<*const c_char> = strs.iter().map(|s| s.as_ptr()).collect();
    let mut out: *mut *mut c_char = std::ptr::null_mut();
    let st = unsafe { fplll_lll_reduce(r as c_int, c as c_int, ptrs.as_ptr(), delta, eta, &mut out) };
    if st != 0 { return Err(st); }
    let mut res = vec![vec![BigInt::zero(); c]; r];
    for i in 0..r { for j in 0..c {
        let s = unsafe { CStr::from_ptr(*out.add(i * c + j)) }.to_str().unwrap();
        res[i][j] = BigInt::from_str_radix(s, 10).unwrap();
    }}
    unsafe { fplll_shim_free((r * c) as c_int, out) };
    Ok(res)
}

struct IntGs { d: Vec<BigInt>, lambda: Vec<Vec<BigInt>> }
fn int_gs(basis: &[Vec<BigInt>]) -> Option<IntGs> {
    let n = basis.len();
    let mut d = vec![BigInt::one(); n + 1];
    let mut lambda = vec![vec![BigInt::zero(); n]; n];
    for i in 0..n { for j in 0..=i {
        let mut u: BigInt = basis[i].iter().zip(&basis[j]).map(|(a, b)| a * b).sum();
        for k in 0..j { let num = &d[k + 1] * &u - &lambda[i][k] * &lambda[j][k]; u = num / &d[k]; }
        if j < i { lambda[i][j] = u; } else { if !u.is_positive() { return None; } d[i + 1] = u; }
    }}
    Some(IntGs { d, lambda })
}
fn int_gs_is_reduced(gs: &IntGs, num: &BigInt, den: &BigInt, eta_num: &BigInt, eta_den: &BigInt) -> bool {
    let n = gs.d.len() - 1;
    // size-reduction |mu| <= eta  <=>  |lambda| * eta_den <= eta_num * d_{j+1}
    for i in 1..n { for j in 0..i {
        if gs.lambda[i][j].abs() * eta_den > eta_num * &gs.d[j + 1] { return false; }
    }}
    for k in 1..n {
        let lhs = den * (&gs.d[k + 1] * &gs.d[k - 1] + &gs.lambda[k][k - 1] * &gs.lambda[k][k - 1]);
        let rhs = num * &gs.d[k] * &gs.d[k];
        if lhs < rhs { return false; }
    }
    true
}
/// delta read as floor(delta*2^53)/2^53 as in the suite; eta given as a rational.
fn exact_reduced(b: &[Vec<BigInt>], delta: f64, eta_num: u64, eta_den: u64) -> bool {
    let num = BigInt::from((delta * (1u64 << 53) as f64) as u64);
    let den = BigInt::from(1u64 << 53);
    int_gs(b).is_some_and(|gs| int_gs_is_reduced(&gs, &num, &den, &BigInt::from(eta_num), &BigInt::from(eta_den)))
}

fn poly_eval(c: &[BigInt], x: &BigInt) -> BigInt { c.iter().rev().fold(BigInt::zero(), |acc, k| acc * x + k) }
fn real_root_floors(c: &[BigInt], lo: &BigInt, hi: &BigInt) -> Vec<BigInt> {
    let deg = c.len() - 1;
    if deg == 1 { return vec![(-&c[0]).div_floor(&c[1])]; }
    let dc: Vec<BigInt> = (1..=deg).map(|k| &c[k] * BigInt::from(k)).collect();
    let mut cuts = vec![lo.clone(), hi.clone()];
    for f in real_root_floors(&dc, lo, hi) { for g in [f.clone(), f + 1] { if &g >= lo && &g <= hi { cuts.push(g); } } }
    cuts.sort(); cuts.dedup();
    let vals: Vec<BigInt> = cuts.iter().map(|x| poly_eval(c, x)).collect();
    let mut out = vec![];
    for (i, v) in vals.iter().enumerate() { if v.is_zero() { out.push(cuts[i].clone()); } }
    for w in 0..cuts.len() - 1 {
        let (va, vb) = (&vals[w], &vals[w + 1]);
        if va.is_zero() || vb.is_zero() || va.is_positive() == vb.is_positive() { continue; }
        let (mut l, mut h) = (cuts[w].clone(), cuts[w + 1].clone());
        while &h - &l > BigInt::one() {
            let mid: BigInt = (&l + &h) >> 1;
            let vm = poly_eval(c, &mid);
            if vm.is_zero() { l = mid; break; }
            if vm.is_positive() == va.is_positive() { l = mid; } else { h = mid; }
        }
        out.push(l);
    }
    out.sort(); out.dedup(); out
}

fn main() {
    let path = std::env::args().nth(1).unwrap();
    let n = BigInt::from_str_radix("10941738641570527421809707322040357612003732945449205990913842131476349984288934784717997257891267332497625752899781833797076537244027146743531593354333897", 10).unwrap();
    let p_true = BigInt::from_str_radix("102639592829741105772054196573991675900716567808038066803341933521790711307779", 10).unwrap();
    let u: u32 = 122;
    let text = std::fs::read_to_string(&path).unwrap();
    let b: Vec<Vec<BigInt>> = text.lines().map(|l| l.split_whitespace().map(|x| BigInt::from_str_radix(x, 10).unwrap()).collect()).collect();
    println!("dim={} cols={} max_entry_bits={}", b.len(), b[0].len(), b.iter().flatten().map(|x| x.bits()).max().unwrap());
    let eta: f64 = std::env::args().nth(2).map(|s| s.parse().unwrap()).unwrap_or(0.51); let delta = 0.99;
    let mut red = None;
    for run in 0..3 {
        let t = Instant::now();
        let r = fplll_reduce(&b, delta, eta).expect("fplll status");
        println!("run {run}: fplll_lll_reduce wall {:.3} s", t.elapsed().as_secs_f64());
        red = Some(r);
    }
    let red = red.unwrap();
    let t = Instant::now();
    let ok99 = exact_reduced(&red, 0.99, 1, 2);
    let ok99_eta51 = exact_reduced(&red, 0.99, 51, 100);
    println!("exact check (delta=0.99, eta=1/2) = {ok99}; (delta=0.99, eta=0.51) = {ok99_eta51}; check wall {:.3} s", t.elapsed().as_secs_f64());
    // negative control: the unreduced input must fail
    println!("negative control (input basis exact-reduced?) = {}", exact_reduced(&b, 0.99, 51, 100));
    // lattice same? det check via Gram determinant equality
    let (g0, g1) = (int_gs(&b).unwrap(), int_gs(&red).unwrap());
    println!("Gram determinant preserved = {}", g0.d[b.len()] == g1.d[b.len()]);
    // p recovery from first vector
    let v = &red[0];
    let mut coeffs = vec![];
    let mut exact = true;
    for (k, e) in v.iter().enumerate() { let (q, r) = e.div_rem(&(BigInt::one() << (u as usize * k))); exact &= r.is_zero(); coeffs.push(q); }
    while coeffs.last().is_some_and(|x| x.is_zero()) { coeffs.pop(); }
    let hi = (BigInt::one() << u as usize) - 1;
    let a = (&p_true >> u as usize) << u as usize; // public high bits
    let mut found = None;
    if exact && coeffs.len() >= 2 {
        for f in real_root_floors(&coeffs, &BigInt::zero(), &hi) {
            for x in [f.clone(), f + 1] {
                let cand = &a + &x;
                if cand > BigInt::one() && (&n % &cand).is_zero() { found = Some(cand); }
            }
        }
    }
    println!("first-vector coefficients exact={exact}, degree={}", coeffs.len().saturating_sub(1));
    match found {
        Some(p) => println!("recovered p == known p: {}; p*q == N: {}", p == p_true, &p * (&n / &p) == n),
        None => println!("NOT recovered"),
    }
}
