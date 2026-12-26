//! Deterministic root splitting over `F_p` through the norm-one torus `T2`.
//!
//! Finding the `F_p`-roots of a univariate polynomial is the last step of
//! every summation-polynomial point decomposition over a prime field: the
//! decomposition oracle reduces its system to one variable and needs the
//! roots.  The usual splitter is Cantor–Zassenhaus, which draws random
//! shifts.  This module splits **without randomness** when `p + 1` is smooth,
//! by sending every root to the cyclic group `T2` of order `p + 1` and
//! reading off its discrete logarithm digit by digit (Pohlig–Hellman).
//!
//! # The method
//!
//! Fix a nonsquare `D` and write `F_{p^2} = F_p[s]`, `s^2 = D`.  The Cayley
//! map `phi(t) = (t + s) / (t - s)` is a bijection `P^1(F_p) -> T2`, and
//! the class of `t + s` in `F_{p^2}^* / F_p^*` is `phi(t)` (because
//! `w -> w^{1-p}` identifies that quotient with `T2`).  So for a squarefree
//! `f` that splits over `F_p`, each root `r` gives the element
//! `z_r = [r + s]` of a cyclic group of order `N = p + 1`, and distinct roots
//! give distinct elements.  Given a generator `G` of that group and the
//! factorisation `N = l_1 ... l_k`, the descent tests, factor by factor and
//! prime by prime, which candidate digit `j < l_i` each root's logarithm has,
//! with one polynomial gcd per test.  After the last prime every factor is
//! linear.  All powering is done once, modulo `f`, in `A[s]` with
//! `A = F_p[x]/(f)`; a test is the projective comparison
//! `W_1 * kappa_2 - W_2 * kappa_1 = 0`, a single gcd.
//!
//! For a Mersenne prime `p = 2^k - 1` everything is explicit:
//! `p + 1 = 2^k`, `D = 3` is a nonsquare, and `[3 + s]` corresponds to
//! `phi(3) = 2 + sqrt 3`, the Lucas–Lehmer generator of `T2`.  M31 is such a
//! prime ([`T2Splitter::mersenne`]).
//!
//! # Provenance and standing
//!
//! Promoted from the workspace trunk, `isogeny-labs/workspace`
//! `docs/notes/rootfind-obstruction-sec18-20261125/`:
//!
//! * `idea1-cayley-redei/` (round 1): the Cayley/Rédei algebra, the
//!   Pohlig–Hellman variant `rf_ph`, and the explicit Mersenne instance
//!   (63/63 runs for `k` in {13, 17, 19, 31, 61, 89, 127});
//! * `followup/dickson-ph/` (follow-up): the shared-chain descent engine
//!   `rf_desc` in `ph.gp`, mode `"t2"`, which this module ports line for
//!   line, together with its schoolbook cost model ([`T2Counters`]).
//!
//! The workspace results index records both as `exact-checked`
//! (`RES-rootfind-obstruction-sec18-20261125`,
//! `RES-rootfind-obstruction-sec18-followup-20261125`).  Their verifier
//! notes that the method is the `k = 2` case of Bach–von zur Gathen–Lenstra
//! (Finite Fields Appl. 7 (2001), Theorem 1 and its Corollary, which covers
//! Mersenne primes): it is a known algorithm, not a new one.  What the
//! workspace measured is that, given a generator, this descent costs about
//! 2.4 times fewer `F_p` multiplications than the Dickson / `F_{p^2}^*`
//! descents on the same inputs; that is a cost-model count from PARI/GP, and
//! no wall-clock comparison against this repository's Cantor–Zassenhaus
//! splitters exists.  This module makes no speed claim.
//!
//! The port is checked against golden vectors produced by running the
//! unchanged workspace engine on fixed inputs: every counter of
//! [`T2Counters`] and every root must agree exactly (tests below).  The
//! generator is workspace
//! `docs/notes/rootfind-obstruction-sec18-20261125/followup/dickson-ph/golden.gp`
//! (PARI/GP 2.15.4, reads `ph.gp` beside it), its output `out/golden.txt`.
//! The file is byte-identical in `isogeny-labs/crypto`
//! (`src/cryptanalysis/t2_rootfind.rs`) and `isogeny-labs/cryptanalysis`
//! (`suite/src/cryptanalysis/t2_rootfind.rs`); change both together.
//!
//! # What it needs
//!
//! * `p` an odd prime below `2^64` (arithmetic is `u128`-reduced);
//! * the factorisation of `p + 1` (trial division here, so every prime
//!   factor must be at most the caller's bound: a step at prime `l` costs up
//!   to `l - 1` gcd tests per surviving factor);
//! * a nonsquare `D` and a generator; [`T2Splitter::new`] finds both by the
//!   workspace's deterministic searches (`nonsq`, `gen_t2`), whose cost has
//!   no proved polylogarithmic bound.  [`T2Splitter::mersenne`] needs no
//!   search at all.

use std::fmt;

// ---------------------------------------------------------------- F_p ----

#[inline]
fn mulm(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

#[inline]
fn addm(a: u64, b: u64, p: u64) -> u64 {
    let (s, carry) = a.overflowing_add(b);
    if carry || s >= p {
        s.wrapping_sub(p)
    } else {
        s
    }
}

#[inline]
fn subm(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a.wrapping_sub(b).wrapping_add(p)
    }
}

fn powm(mut a: u64, mut e: u128, p: u64) -> u64 {
    let mut r = 1 % p;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = mulm(r, a, p);
        }
        a = mulm(a, a, p);
        e >>= 1;
    }
    r
}

fn invm(a: u64, p: u64) -> u64 {
    debug_assert!(!a.is_multiple_of(p));
    powm(a, (p - 2) as u128, p)
}

/// Legendre symbol of `a` modulo the odd prime `p`: 1, -1 or 0.
fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    if powm(a, ((p - 1) / 2) as u128, p) == 1 {
        1
    } else {
        -1
    }
}

/// Deterministic Miller–Rabin, exact for every `u64`.
fn is_prime_u64(n: u64) -> bool {
    const BASES: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    if n < 2 {
        return false;
    }
    for &b in &BASES {
        if n == b {
            return true;
        }
        if n.is_multiple_of(b) {
            return false;
        }
    }
    let s = (n - 1).trailing_zeros();
    let d = (n - 1) >> s;
    'bases: for &b in &BASES {
        let mut x = powm(b, d as u128, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mulm(x, x, n);
            if x == n - 1 {
                continue 'bases;
            }
        }
        return false;
    }
    true
}

// --------------------------------------------------------- F_p[x] -------

/// Dense polynomial over `F_p`, coefficients from degree 0 upwards, with no
/// trailing zero coefficient (the zero polynomial is empty).
type Poly = Vec<u64>;

fn trim(mut a: Poly) -> Poly {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}

/// Degree, `-1` for the zero polynomial (PARI's `pdeg`).
fn pdeg(a: &[u64]) -> i64 {
    a.len() as i64 - 1
}

fn padd(a: &[u64], b: &[u64], p: u64) -> Poly {
    let n = a.len().max(b.len());
    let mut c = vec![0u64; n];
    for (i, ci) in c.iter_mut().enumerate() {
        let x = a.get(i).copied().unwrap_or(0);
        let y = b.get(i).copied().unwrap_or(0);
        *ci = addm(x, y, p);
    }
    trim(c)
}

fn psub(a: &[u64], b: &[u64], p: u64) -> Poly {
    let n = a.len().max(b.len());
    let mut c = vec![0u64; n];
    for (i, ci) in c.iter_mut().enumerate() {
        let x = a.get(i).copied().unwrap_or(0);
        let y = b.get(i).copied().unwrap_or(0);
        *ci = subm(x, y, p);
    }
    trim(c)
}

fn pscale(c: u64, a: &[u64], p: u64) -> Poly {
    trim(a.iter().map(|&x| mulm(c, x, p)).collect())
}

fn pmul(a: &[u64], b: &[u64], p: u64) -> Poly {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut c = vec![0u64; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        if x == 0 {
            continue;
        }
        for (j, &y) in b.iter().enumerate() {
            c[i + j] = addm(c[i + j], mulm(x, y, p), p);
        }
    }
    trim(c)
}

/// Quotient and remainder of `a` by the nonzero `b`.
fn pdivrem(a: &[u64], b: &[u64], p: u64) -> (Poly, Poly) {
    assert!(!b.is_empty(), "division by the zero polynomial");
    if a.len() < b.len() {
        return (Vec::new(), a.to_vec());
    }
    let db = b.len() - 1;
    let lc_inv = invm(*b.last().unwrap(), p);
    let mut r = a.to_vec();
    let mut q = vec![0u64; a.len() - db];
    for i in (0..q.len()).rev() {
        let c = mulm(r[i + db], lc_inv, p);
        q[i] = c;
        if c != 0 {
            for (j, &bj) in b.iter().enumerate() {
                r[i + j] = subm(r[i + j], mulm(c, bj, p), p);
            }
        }
    }
    r.truncate(db);
    (trim(q), trim(r))
}

fn prem(a: &[u64], b: &[u64], p: u64) -> Poly {
    pdivrem(a, b, p).1
}

fn pmonic(a: &[u64], p: u64) -> Poly {
    match a.last() {
        None => Vec::new(),
        Some(&lc) => pscale(invm(lc, p), a, p),
    }
}

fn peval(a: &[u64], x: u64, p: u64) -> u64 {
    a.iter()
        .rev()
        .fold(0u64, |acc, &c| addm(mulm(acc, x, p), c, p))
}

/// Plain monic gcd, uncounted (used outside the costed descent).
fn pgcd(a: &[u64], b: &[u64], p: u64) -> Poly {
    let (mut u, mut v) = (trim(a.to_vec()), trim(b.to_vec()));
    while !v.is_empty() {
        let r = prem(&u, &v, p);
        u = v;
        v = r;
    }
    pmonic(&u, p)
}

// ------------------------------------------------------- cost model -----

/// Operation counts of the descent, in the schoolbook model of the
/// workspace engine (`ph.gp`), field for field:
///
/// * `cq`: multiplications in `A[s]` (`A = F_p[x]/(f)`), `CQ`;
/// * `ca`: products in `A`, `CA`;
/// * `cf`: `F_p` multiplications on the polynomial side, `CF` (a product of
///   degrees `a` and `b` costs `(a+1)(b+1)`; reducing degree `m` modulo
///   degree `n` costs `(m-n+1) n`; scalar times polynomial costs `deg + 1`;
///   exact division of degree `a` by degree `g` costs `(a-g+1)(g+1)`);
/// * `cg`: polynomial gcds, `CG`;
/// * `cgf`: `F_p` multiplications inside the gcds, over the Euclid remainder
///   sequence plus the monic normalisation, `CGF`;
/// * `cc`: multiplications in `F_{p^2}` on constants, `CC`;
/// * `ci`: inversions in `F_p` on constants, `CI` (always 0 in this mode).
///
/// The total the workspace reports is `cf + cgf + 5 * cc`
/// ([`T2Counters::total`]).  The counts are a model, not a measurement of
/// this code's instructions: they are reproduced exactly so the port can be
/// checked against the source engine.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct T2Counters {
    pub cq: u64,
    pub ca: u64,
    pub cf: u64,
    pub cg: u64,
    pub cgf: u64,
    pub cc: u64,
    pub ci: u64,
}

impl T2Counters {
    /// `TOT = CF + CGF + 5 CC`, the workspace's single cost figure.
    pub fn total(&self) -> u64 {
        self.cf + self.cgf + 5 * self.cc
    }
}

/// Element `a + b s` of `F_{p^2}`, `s^2 = D`.
type F2 = (u64, u64);

struct Engine {
    p: u64,
    d: u64,
    c: T2Counters,
}

impl Engine {
    /// `amul`: product in `A`, counted unless an operand is zero.
    fn amul(&mut self, a: &[u64], b: &[u64], h: &[u64]) -> Poly {
        let (da, db, n) = (pdeg(a), pdeg(b), pdeg(h));
        if da < 0 || db < 0 {
            return Vec::new();
        }
        self.c.ca += 1;
        self.c.cf += ((da + 1) * (db + 1)) as u64;
        if da + db >= n {
            self.c.cf += ((da + db - n + 1) * n) as u64;
        }
        prem(&pmul(a, b, self.p), h, self.p)
    }

    /// `scal`: scalar times polynomial, counted when the polynomial is nonzero.
    fn scal(&mut self, c: u64, a: &[u64]) -> Poly {
        if !a.is_empty() {
            self.c.cf += (pdeg(a) + 1) as u64;
        }
        pscale(c, a, self.p)
    }

    /// `redp`: reduction modulo `h`, counted when it does any work.
    fn redp(&mut self, w: &[u64], h: &[u64]) -> Poly {
        let (dw, n) = (pdeg(w), pdeg(h));
        if dw >= n {
            self.c.cf += ((dw - n + 1) * n) as u64;
            prem(w, h, self.p)
        } else {
            w.to_vec()
        }
    }

    fn hred(&mut self, w: &(Poly, Poly), h: &[u64]) -> (Poly, Poly) {
        (self.redp(&w.0, h), self.redp(&w.1, h))
    }

    /// `exdiv`: exact division.
    fn exdiv(&mut self, a: &[u64], g: &[u64]) -> Poly {
        let (da, dg) = (pdeg(a), pdeg(g));
        self.c.cf += ((da - dg + 1) * (dg + 1)) as u64;
        let (q, r) = pdivrem(a, g, self.p);
        debug_assert!(r.is_empty(), "exdiv: inexact division");
        q
    }

    /// `hgcd`: monic gcd with the Euclid cost counted.
    fn hgcd(&mut self, a: &[u64], b: &[u64]) -> Poly {
        self.c.cg += 1;
        let (mut u, mut v) = (a.to_vec(), b.to_vec());
        while !v.is_empty() {
            let (du, dv) = (pdeg(&u), pdeg(&v));
            if du < dv {
                std::mem::swap(&mut u, &mut v);
                continue;
            }
            self.c.cgf += ((du - dv + 1) * (dv + 1)) as u64;
            let r = prem(&u, &v, self.p);
            u = v;
            v = r;
        }
        self.c.cgf += pdeg(&u).max(0) as u64;
        pmonic(&u, self.p)
    }

    /// `hmul` in `A[s]`, `s^2 = D`: four products in `A`.
    fn hmul(&mut self, u: &(Poly, Poly), v: &(Poly, Poly), h: &[u64]) -> (Poly, Poly) {
        let a = self.amul(&u.0, &v.0, h);
        let b = self.amul(&u.1, &v.1, h);
        let c1 = self.amul(&u.0, &v.1, h);
        let c2 = self.amul(&u.1, &v.0, h);
        self.c.cq += 1;
        let db = self.scal(self.d, &b);
        (padd(&a, &db, self.p), padd(&c1, &c2, self.p))
    }

    /// `hpow`: left-to-right binary powering in `A[s]`.
    fn hpow(&mut self, u: &(Poly, Poly), n: u128, h: &[u64]) -> (Poly, Poly) {
        let mut r = self.hred(u, h);
        if n == 1 {
            return r;
        }
        let u0 = r.clone();
        let bits = 128 - n.leading_zeros();
        for i in (0..bits - 1).rev() {
            r = self.hmul(&r, &r, h);
            if (n >> i) & 1 == 1 {
                r = self.hmul(&r, &u0, h);
            }
        }
        r
    }

    fn kmul(&mut self, u: F2, v: F2) -> F2 {
        self.c.cc += 1;
        let p = self.p;
        (
            addm(mulm(u.0, v.0, p), mulm(self.d, mulm(u.1, v.1, p), p), p),
            addm(mulm(u.0, v.1, p), mulm(u.1, v.0, p), p),
        )
    }

    /// `kpow` for `n >= 0`, with the workspace's multiplication pattern.
    fn kpow(&mut self, u: F2, mut n: u128) -> F2 {
        let mut r: F2 = (1, 0);
        let mut b = u;
        while n > 0 {
            if n & 1 == 1 {
                r = self.kmul(r, b);
            }
            n >>= 1;
            if n > 0 {
                b = self.kmul(b, b);
            }
        }
        r
    }

    /// The projective test `[W] = [kappa]`: one gcd.
    fn htest(&mut self, cur: &[u64], w: &(Poly, Poly), kap: F2) -> Poly {
        let t1 = self.scal(kap.1, &w.0);
        let t2 = self.scal(kap.0, &w.1);
        let lin = psub(&t1, &t2, self.p);
        self.hgcd(cur, &lin)
    }
}

/// Uncounted `F_{p^2}` power, for the generator search and checks.
fn f2pow(u: F2, mut n: u128, d: u64, p: u64) -> F2 {
    let mul = |x: F2, y: F2| -> F2 {
        (
            addm(mulm(x.0, y.0, p), mulm(d, mulm(x.1, y.1, p), p), p),
            addm(mulm(x.0, y.1, p), mulm(x.1, y.0, p), p),
        )
    };
    let mut r: F2 = (1, 0);
    let mut b = u;
    while n > 0 {
        if n & 1 == 1 {
            r = mul(r, b);
        }
        n >>= 1;
        if n > 0 {
            b = mul(b, b);
        }
    }
    r
}

// ------------------------------------------------------------ public ----

/// The result of a descent: the roots and what the descent cost.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct T2Split {
    /// The distinct roots, ascending.
    pub roots: Vec<u64>,
    /// Descent cost in the workspace's model.
    pub counters: T2Counters,
    /// `Q_i` after which every factor was linear (`Qexit`), 0 if the input
    /// had degree 1.
    pub q_exit: u128,
}

/// The result of [`T2Splitter::roots`] on an arbitrary polynomial.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct T2Roots {
    /// The distinct `F_p`-roots, ascending.
    pub roots: Vec<u64>,
    /// Cost of the descent on the split part (zero if it had degree <= 1).
    pub descent: T2Counters,
    /// Multiplications in `F_p[x]/(f)` spent on `x^p mod f` before the
    /// descent (square-and-multiply), outside the workspace cost model.
    pub frobenius_products: u64,
}

/// A deterministic `F_p` root splitter through `T2` for one prime.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct T2Splitter {
    p: u64,
    nonsquare: u64,
    chain: Vec<u64>,
    generator_t: u64,
    generator_trials: u64,
}

impl fmt::Display for T2Splitter {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "T2 splitter p = {}, D = {}, generator [{} + s], p + 1 = {}",
            self.p,
            self.nonsquare,
            self.generator_t,
            self.chain
                .iter()
                .map(|l| l.to_string())
                .collect::<Vec<_>>()
                .join("*")
        )
    }
}

/// Prime factors of `n` with multiplicity, ascending, by trial division up
/// to `max_prime`; a remaining cofactor is accepted only if it is a prime
/// `<= max_prime`.
fn factor_smooth(mut n: u128, max_prime: u64) -> Result<Vec<u64>, String> {
    let mut out = Vec::new();
    let mut q: u64 = 2;
    while (q as u128) * (q as u128) <= n && q <= max_prime {
        while n.is_multiple_of(q as u128) {
            out.push(q);
            n /= q as u128;
        }
        q += if q == 2 { 1 } else { 2 };
    }
    if n > 1 {
        if n <= max_prime as u128 && is_prime_u64(n as u64) {
            out.push(n as u64);
        } else {
            return Err(format!(
                "p + 1 has a factor {n} that is not a prime <= {max_prime}"
            ));
        }
    }
    out.sort_unstable();
    Ok(out)
}

impl T2Splitter {
    /// The fully explicit Mersenne instance: `p = 2^k - 1` prime, `D = 3`,
    /// generator `[3 + s]` (`phi(3) = 2 + sqrt 3`, Lucas–Lehmer).  No search
    /// of any kind; the Lucas–Lehmer identity is checked.
    pub fn mersenne(k: u32) -> Result<T2Splitter, String> {
        if !(3..=63).contains(&k) {
            return Err(format!("k = {k}: need 3 <= k <= 63"));
        }
        let p = (1u64 << k) - 1;
        if !is_prime_u64(p) {
            return Err(format!("2^{k} - 1 is not prime"));
        }
        if legendre(3, p) != -1 {
            return Err(format!("3 is a square mod 2^{k} - 1"));
        }
        // [3 + s] has order p + 1 = 2^k iff (3 + s)^(2^(k-1)) is not in F_p.
        let half = f2pow((3, 1), 1u128 << (k - 1), 3, p);
        if half.1 == 0 {
            return Err("Lucas-Lehmer check failed".into());
        }
        Ok(T2Splitter {
            p,
            nonsquare: 3,
            chain: vec![2; k as usize],
            generator_t: 3,
            generator_trials: 0,
        })
    }

    /// Any odd prime `p < 2^64` with every prime factor of `p + 1` at most
    /// `max_prime`.  `D` is the workspace rule (`-1` if `p = 3 mod 4`, else
    /// the least nonresidue `a >= 2`); the generator is the least `t >= 0`
    /// with `[t + s]` of order `p + 1` (workspace `gen_t2`).  Both searches
    /// are deterministic; neither has a proved polylogarithmic bound.
    pub fn new(p: u64, max_prime: u64) -> Result<T2Splitter, String> {
        if p < 3 || !is_prime_u64(p) {
            return Err(format!("{p} is not an odd prime"));
        }
        let nonsquare = if p % 4 == 3 {
            p - 1
        } else {
            (2..p)
                .find(|&a| legendre(a, p) == -1)
                .ok_or("no nonsquare found")?
        };
        let chain = factor_smooth(p as u128 + 1, max_prime)?;
        let (generator_t, generator_trials) = Self::search_generator(p, nonsquare, &chain)?;
        Ok(T2Splitter {
            p,
            nonsquare,
            chain,
            generator_t,
            generator_trials,
        })
    }

    /// Caller-supplied parameters, validated: `nonsquare` must be a
    /// nonsquare and `[generator_t + s]` must have order `p + 1`.
    pub fn with_parameters(
        p: u64,
        nonsquare: u64,
        generator_t: u64,
        max_prime: u64,
    ) -> Result<T2Splitter, String> {
        if p < 3 || !is_prime_u64(p) {
            return Err(format!("{p} is not an odd prime"));
        }
        if legendre(nonsquare, p) != -1 {
            return Err(format!("{nonsquare} is not a nonsquare mod {p}"));
        }
        let chain = factor_smooth(p as u128 + 1, max_prime)?;
        if !Self::is_generator(p, nonsquare % p, &chain, generator_t % p) {
            return Err(format!("[{generator_t} + s] does not have order p + 1"));
        }
        Ok(T2Splitter {
            p,
            nonsquare: nonsquare % p,
            chain,
            generator_t: generator_t % p,
            generator_trials: 0,
        })
    }

    fn is_generator(p: u64, d: u64, chain: &[u64], t: u64) -> bool {
        let n = p as u128 + 1;
        let mut distinct = chain.to_vec();
        distinct.dedup();
        distinct
            .iter()
            .all(|&l| f2pow((t, 1), n / l as u128, d, p).1 != 0)
    }

    /// Workspace `gen_t2`: least `t` with `[t + s]` of projective order
    /// `p + 1`, and the number of trials.
    fn search_generator(p: u64, d: u64, chain: &[u64]) -> Result<(u64, u64), String> {
        let mut trials = 0;
        for t in 0..p {
            trials += 1;
            if Self::is_generator(p, d, chain, t) {
                return Ok((t, trials));
            }
        }
        Err("no generator of T2 found".into())
    }

    /// Increment 26: a deterministic T2 splitter for `p` when `p + 1` is a
    /// power of two — the Mersenne case (`p = 2^k - 1`, e.g. M31), where
    /// the instance is fully explicit (Lucas–Lehmer generator, no search).
    /// `None` for every other prime: callers keep their randomized
    /// splitter.
    pub fn mersenne_splitter(p: u64) -> Option<T2Splitter> {
        let np1 = p.checked_add(1)?;
        if !np1.is_power_of_two() {
            return None;
        }
        T2Splitter::mersenne(np1.ilog2()).ok()
    }

    pub fn p(&self) -> u64 {
        self.p
    }

    /// The nonsquare `D` (as a residue in `[0, p)`).
    pub fn nonsquare(&self) -> u64 {
        self.nonsquare
    }

    /// The prime factors of `p + 1`, ascending with multiplicity.
    pub fn chain(&self) -> &[u64] {
        &self.chain
    }

    /// `t` with `[t + s]` generating `T2`.
    pub fn generator_t(&self) -> u64 {
        self.generator_t
    }

    /// Trials the generator search used (0 when supplied or explicit).
    pub fn generator_trials(&self) -> u64 {
        self.generator_trials
    }

    /// Split a monic squarefree `f` (coefficients ascending) that splits
    /// completely over `F_p`.  The roots are verified by evaluation; an `f`
    /// that is not monic, not squarefree or not split is an error.
    pub fn split(&self, f: &[u64]) -> Result<T2Split, String> {
        let p = self.p;
        let f = trim(f.iter().map(|&c| c % p).collect());
        if f.len() < 2 {
            return Err("split: need degree >= 1".into());
        }
        if *f.last().unwrap() != 1 {
            return Err("split: f must be monic".into());
        }
        let deg = f.len() - 1;
        if deg == 1 {
            return Ok(T2Split {
                roots: vec![subm(0, f[0], p)],
                counters: T2Counters::default(),
                q_exit: 0,
            });
        }
        let (factors, left, q_exit, counters) = self.descend(&f)?;
        if left != 0 {
            return Err(format!(
                "split: {left} factor(s) not linear; f is not squarefree and split over F_p"
            ));
        }
        let mut roots: Vec<u64> = factors.iter().map(|g| subm(0, g[0], p)).collect();
        roots.sort_unstable();
        roots.dedup();
        if roots.len() != deg || roots.iter().any(|&r| peval(&f, r, p) != 0) {
            return Err("split: f is not squarefree and split over F_p".into());
        }
        Ok(T2Split {
            roots,
            counters,
            q_exit,
        })
    }

    /// The distinct `F_p`-roots of any nonzero `f`: `gcd(f, x^p - x)` (its
    /// cost reported as `frobenius_products`), then the descent.
    pub fn roots(&self, f: &[u64]) -> Result<T2Roots, String> {
        let p = self.p;
        let f = trim(f.iter().map(|&c| c % p).collect());
        if f.is_empty() {
            return Err("roots: the zero polynomial".into());
        }
        let f = pmonic(&f, p);
        if f.len() == 1 {
            return Ok(T2Roots {
                roots: Vec::new(),
                descent: T2Counters::default(),
                frobenius_products: 0,
            });
        }
        // x^p mod f by left-to-right square-and-multiply.
        let mut frob = 0u64;
        let x: Poly = prem(&[0, 1], &f, p);
        let mut acc = x.clone();
        let bits = 64 - p.leading_zeros();
        for i in (0..bits - 1).rev() {
            acc = prem(&pmul(&acc, &acc, p), &f, p);
            frob += 1;
            if (p >> i) & 1 == 1 {
                acc = prem(&pmul(&acc, &x, p), &f, p);
                frob += 1;
            }
        }
        let g = pgcd(&f, &psub(&acc, &x, p), p);
        if g.len() <= 1 {
            return Ok(T2Roots {
                roots: Vec::new(),
                descent: T2Counters::default(),
                frobenius_products: frob,
            });
        }
        let s = self.split(&g)?;
        Ok(T2Roots {
            roots: s.roots,
            descent: s.counters,
            frobenius_products: frob,
        })
    }

    /// The workspace engine `rf_desc(f, "t2", p + 1, chain, G)`, line for
    /// line: returns (factors, non-linear factors left, `Qexit`, counters).
    #[allow(clippy::type_complexity)]
    fn descend(&self, f: &[u64]) -> Result<(Vec<Poly>, usize, u128, T2Counters), String> {
        let p = self.p;
        let mut e = Engine {
            p,
            d: self.nonsquare,
            c: T2Counters::default(),
        };
        let chain = &self.chain;
        let k = chain.len();
        let n: u128 = p as u128 + 1;
        let mut q = vec![0u128; k];
        q[0] = chain[0] as u128;
        for i in 1..k {
            q[i] = q[i - 1] * chain[i] as u128;
        }
        if !n.is_multiple_of(q[k - 1]) {
            return Err("chain does not divide N".into());
        }
        // V_k = z^(N/Q_k), V_{i-1} = V_i^(l_i), mod f, top-down.
        let z0: (Poly, Poly) = (vec![0, 1], vec![1]);
        let mut v: Vec<(Poly, Poly)> = vec![(Vec::new(), Vec::new()); k];
        v[k - 1] = e.hpow(&z0, n / q[k - 1], f);
        for i in (1..k).rev() {
            let next = e.hpow(&v[i].clone(), chain[i] as u128, f);
            v[i - 1] = next;
        }
        // gam_k = G^(N/Q_k), gam_{i-1} = gam_i^(l_i).
        let g: F2 = (self.generator_t, 1);
        let mut gam: Vec<F2> = vec![(0, 0); k];
        gam[k - 1] = e.kpow(g, n / q[k - 1]);
        for i in (1..k).rev() {
            gam[i - 1] = e.kpow(gam[i], chain[i] as u128);
        }
        let mut done: Vec<Poly> = Vec::new();
        let mut items: Vec<(Poly, u128)> = vec![(f.to_vec(), 0)];
        let mut q_exit: u128 = 0;
        for i in 0..k {
            let l = chain[i];
            let qp: u128 = if i == 0 { 1 } else { q[i - 1] };
            let st = e.kpow(gam[i], qp);
            let mut nx: Vec<(Poly, u128)> = Vec::new();
            for (h, b) in std::mem::take(&mut items) {
                let mut cur = h.clone();
                let mut w = e.hred(&v[i], &h);
                let mut jprev: u64 = 0;
                let mut kap = e.kpow(gam[i], b);
                for j in 0..l {
                    if pdeg(&cur) <= 1 {
                        break;
                    }
                    if j > jprev {
                        let dj = j - jprev;
                        let step = if dj == 1 { st } else { e.kpow(st, dj as u128) };
                        kap = e.kmul(kap, step);
                        jprev = j;
                    }
                    let last = j == l - 1;
                    let gg = if last {
                        cur.clone()
                    } else {
                        e.htest(&cur, &w, kap)
                    };
                    if pdeg(&gg) > 0 {
                        if pdeg(&gg) == 1 {
                            done.push(gg.clone());
                        } else {
                            nx.push((gg.clone(), b + j as u128 * qp));
                        }
                        if !last {
                            cur = e.exdiv(&cur, &gg);
                            if pdeg(&cur) > 1 {
                                w = e.hred(&w, &cur);
                            }
                        } else {
                            cur = vec![1];
                        }
                    }
                }
                if pdeg(&cur) == 1 {
                    done.push(cur);
                } else if pdeg(&cur) > 1 {
                    return Err("unassigned roots".into());
                }
            }
            items = nx;
            if items.is_empty() {
                q_exit = q[i];
                break;
            }
        }
        let left = items.len();
        for (h, _) in items {
            done.push(h);
        }
        Ok((done, left, q_exit, e.c))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Roots `r_i = (7919 i^3 + 12345 i + 1) mod p`, first `d` distinct
    /// (`mkroots` in the golden-vector script).
    fn mkroots(p: u64, d: usize) -> Vec<u64> {
        let mut out = Vec::new();
        let mut i: u128 = 0;
        while out.len() < d {
            i += 1;
            let r = ((7919 * i * i * i + 12345 * i + 1) % p as u128) as u64;
            if !out.contains(&r) {
                out.push(r);
            }
        }
        out
    }

    fn from_roots(rs: &[u64], p: u64) -> Poly {
        rs.iter()
            .fold(vec![1u64], |acc, &r| pmul(&acc, &[subm(0, r, p), 1], p))
    }

    /// Golden vectors from the unchanged workspace engine
    /// (workspace `…/followup/dickson-ph/out/golden.txt`):
    /// p, D, t, trials, d, CQ, CA, CF, CG, CGF, CC, CI.  `D = 3, t = 3` rows
    /// use [`T2Splitter::mersenne`], the others [`T2Splitter::new`].
    #[rustfmt::skip]
    const GOLDEN: &[[u64; 12]] = &[
        [2147483647, 3, 3, 0, 2, 30, 120, 779, 2, 7, 64, 0],
        [2147483647, 3, 3, 0, 3, 30, 120, 1838, 2, 13, 64, 0],
        [2147483647, 3, 3, 0, 5, 30, 120, 5287, 5, 47, 86, 0],
        [2147483647, 3, 3, 0, 8, 30, 120, 13657, 8, 109, 92, 0],
        [2147483647, 3, 3, 0, 16, 30, 120, 54164, 16, 415, 122, 0],
        [2147483647, 3, 3, 0, 32, 30, 120, 213463, 37, 1733, 302, 0],
        [2147483647, 3, 3, 0, 64, 30, 120, 835873, 85, 6805, 690, 0],
        [2147483647, 2147483646, 2, 3, 2, 30, 120, 776, 2, 11, 66, 0],
        [2147483647, 2147483646, 2, 3, 3, 30, 120, 1845, 3, 28, 73, 0],
        [2147483647, 2147483646, 2, 3, 5, 30, 120, 5280, 4, 55, 74, 0],
        [2147483647, 2147483646, 2, 3, 8, 30, 120, 13649, 8, 138, 93, 0],
        [2147483647, 2147483646, 2, 3, 16, 30, 120, 54777, 25, 527, 260, 0],
        [2147483647, 2147483646, 2, 3, 32, 30, 120, 215898, 57, 2054, 673, 0],
        [2147483647, 2147483646, 2, 3, 64, 30, 120, 839759, 98, 7024, 954, 0],
        [2305843009213693951, 3, 3, 0, 2, 60, 240, 1554, 1, 5, 122, 0],
        [2305843009213693951, 3, 3, 0, 8, 60, 240, 28272, 7, 114, 143, 0],
        [2305843009213693951, 3, 3, 0, 32, 60, 240, 456396, 36, 1635, 302, 0],
        [8191, 3, 3, 0, 2, 12, 48, 306, 1, 5, 26, 0],
        [8191, 3, 3, 0, 8, 12, 48, 4924, 9, 141, 76, 0],
        [8191, 3, 3, 0, 32, 12, 48, 69234, 51, 1934, 390, 0],
        [557567, 557566, 2, 3, 2, 22, 88, 555, 2, 7, 38, 0],
        [557567, 557566, 2, 3, 5, 22, 88, 3564, 5, 41, 47, 0],
        [557567, 557566, 2, 3, 16, 22, 88, 34223, 22, 451, 134, 0],
        [557567, 557566, 2, 3, 48, 22, 88, 273159, 71, 3939, 539, 0],
        [1249, 7, 6, 7, 2, 12, 48, 311, 4, 19, 31, 0],
        [1249, 7, 6, 7, 5, 12, 48, 1860, 8, 62, 34, 0],
        [1249, 7, 6, 7, 16, 12, 48, 14702, 24, 608, 72, 0],
        [1249, 7, 6, 7, 48, 12, 48, 95817, 74, 4950, 228, 0],
        [527123, 527122, 2, 3, 2, 26, 104, 638, 1, 5, 33, 0],
        [527123, 527122, 2, 3, 8, 26, 104, 10225, 14, 147, 60, 0],
        [527123, 527122, 2, 3, 24, 26, 104, 87395, 110, 1677, 206, 0],
        [3449539631, 3449539630, 6, 7, 2, 43, 172, 1080, 1, 5, 56, 0],
        [3449539631, 3449539630, 6, 7, 8, 43, 172, 18631, 8, 128, 95, 0],
        [3449539631, 3449539630, 6, 7, 32, 43, 172, 293279, 51, 1900, 247, 0],
        [97, 5, 5, 6, 3, 8, 32, 408, 4, 28, 18, 0],
        [97, 5, 5, 6, 12, 8, 32, 3377, 23, 457, 49, 0],
    ];

    #[test]
    fn descent_matches_the_workspace_engine_counter_for_counter() {
        for row in GOLDEN {
            let [p, d_ns, t, trials, d, cq, ca, cf, cg, cgf, cc, ci] = *row;
            let sp = if d_ns == 3 && t == 3 {
                T2Splitter::mersenne(64 - (p + 1).leading_zeros() - 1).unwrap()
            } else {
                T2Splitter::new(p, 1 << 20).unwrap()
            };
            assert_eq!(sp.p(), p);
            assert_eq!(sp.nonsquare(), d_ns, "D at p = {p}");
            assert_eq!(sp.generator_t(), t, "generator at p = {p}");
            assert_eq!(sp.generator_trials(), trials, "trials at p = {p}");
            let rs = mkroots(p, d as usize);
            let out = sp.split(&from_roots(&rs, p)).unwrap();
            let mut want = rs.clone();
            want.sort_unstable();
            assert_eq!(out.roots, want, "roots at p = {p}, d = {d}");
            let got = out.counters;
            let expect = T2Counters {
                cq,
                ca,
                cf,
                cg,
                cgf,
                cc,
                ci,
            };
            assert_eq!(got, expect, "counters at p = {p}, d = {d}");
        }
    }

    #[test]
    fn mersenne_instances_are_explicit_and_checked() {
        for k in [3u32, 5, 7, 13, 17, 19, 31, 61] {
            let sp = T2Splitter::mersenne(k).unwrap();
            assert_eq!(sp.chain(), vec![2u64; k as usize].as_slice());
            assert_eq!((sp.nonsquare(), sp.generator_t()), (3, 3));
        }
        assert!(T2Splitter::mersenne(11).is_err()); // 2047 = 23 * 89
        assert!(T2Splitter::mersenne(64).is_err());
    }

    #[test]
    fn supplied_parameters_are_validated() {
        let p = 2147483647;
        assert!(T2Splitter::with_parameters(p, 3, 3, 2).is_ok());
        // 2 is a square mod a Mersenne prime (p = 7 mod 8).
        assert!(T2Splitter::with_parameters(p, 2, 3, 2).is_err());
        // [0 + s] has order dividing 2 in F_{p^2}^*/F_p^* (s^2 is in F_p).
        assert!(T2Splitter::with_parameters(p, 3, 0, 2).is_err());
        // p + 1 = 2^31 is not 1-smooth.
        assert!(T2Splitter::with_parameters(p, 3, 3, 1).is_err());
        // 527123 + 1 = 2^2 * 3 * 13 * 31 * 109; refuse a bound below 109.
        assert!(T2Splitter::new(527123, 100).is_err());
        assert!(T2Splitter::new(527123, 109).is_ok());
    }

    #[test]
    fn roots_agree_with_exhaustive_search_on_small_primes() {
        // Arbitrary polynomials, including repeated and non-F_p factors.
        for &p in &[97u64, 1249, 8191] {
            let sp = if p == 8191 {
                T2Splitter::mersenne(13).unwrap()
            } else {
                T2Splitter::new(p, 1 << 16).unwrap()
            };
            let mut seed: u64 = 0x9e37_79b9_7f4a_7c15 ^ p;
            for deg in 1..=24usize {
                for _ in 0..4 {
                    let f: Poly = (0..=deg)
                        .map(|i| {
                            seed ^= seed << 13;
                            seed ^= seed >> 7;
                            seed ^= seed << 17;
                            if i == deg {
                                1 + seed % (p - 1)
                            } else {
                                seed % p
                            }
                        })
                        .collect();
                    // Square a random linear factor in to force a repeat.
                    let f = pmul(&f, &pmul(&[seed % p, 1], &[seed % p, 1], p), p);
                    let want: Vec<u64> = (0..p).filter(|&x| peval(&f, x, p) == 0).collect();
                    let got = sp.roots(&f).unwrap();
                    assert_eq!(got.roots, want, "p = {p}, deg = {deg}");
                }
            }
        }
    }

    #[test]
    fn roots_on_m31_match_planted_roots_with_irreducible_noise() {
        let sp = T2Splitter::mersenne(31).unwrap();
        let p = sp.p();
        for d in [1usize, 2, 7, 20, 40] {
            let rs = mkroots(p, d);
            // x^2 - 3 has no root in F_p; x^2 + 1 neither (p = 3 mod 4).
            let noise = pmul(&[subm(0, 3, p), 0, 1], &[1, 0, 1], p);
            let f = pmul(&from_roots(&rs, p), &noise, p);
            let got = sp.roots(&pscale(5, &f, p)).unwrap();
            let mut want = rs.clone();
            want.sort_unstable();
            assert_eq!(got.roots, want, "d = {d}");
            assert!(got.frobenius_products >= 30);
        }
    }

    #[test]
    fn split_rejects_inputs_outside_its_contract() {
        let sp = T2Splitter::mersenne(13).unwrap();
        let p = sp.p();
        assert!(sp.split(&[1]).is_err()); // constant
        assert!(sp.split(&[1, 2]).is_err()); // not monic
        let sq = pmul(&[5, 1], &[5, 1], p); // (x + 5)^2
        assert!(sp.split(&sq).is_err());
        let irr = [subm(0, 3, p), 0, 1]; // x^2 - 3, no F_p root
        assert!(sp.split(&irr).is_err());
        assert_eq!(sp.split(&[p - 9, 1]).unwrap().roots, vec![9]);
    }

    #[test]
    fn roots_of_constants_and_linear_inputs() {
        let sp = T2Splitter::mersenne(31).unwrap();
        assert!(sp.roots(&[]).is_err());
        assert!(sp.roots(&[0, 0]).is_err());
        assert!(sp.roots(&[7]).unwrap().roots.is_empty());
        assert_eq!(sp.roots(&[0, 4]).unwrap().roots, vec![0]);
        // x^p - x splits completely; test a long product including 0.
        let rs: Vec<u64> = (0..50).map(|i| i * 1_000_003).collect();
        let got = sp.roots(&from_roots(&rs, sp.p())).unwrap();
        assert_eq!(got.roots, rs);
    }

    /// Increment 26: the T2 descent against the pipeline's Cantor–Zassenhaus
    /// splitter (`poly_roots_fp_counted`) on M31 — planted roots times an
    /// irreducible noise factor, the shape the resultant pipeline's back-
    /// substitution sees.  Both must find the same roots; the op counts and
    /// wall times are reported for the wiring decision (T2 into the M31
    /// root-splitting step).
    #[test]
    fn t2_vs_cantor_zassenhaus_on_m31() {
        use crate::cryptanalysis::m31_p256_resultant_multiradix_ic::resultant_cone_ic::fp::poly_roots_fp_counted;
        use std::time::Instant;
        let sp = T2Splitter::mersenne(31).unwrap();
        let p = sp.p();
        let mut report = String::new();
        for d in [4usize, 7, 16, 32, 64, 100] {
            let rs = mkroots(p, d);
            // x^2 - 3 has no root in F_p (the module's noise factor).
            let noise = pmul(&[subm(0, 3, p), 0, 1], &[1, 0, 1], p);
            let f = pmul(&from_roots(&rs, p), &noise, p);
            // Cantor–Zassenhaus: the pipeline's splitter.
            let mut muls = 0u64;
            let reps = 5;
            let mut cz_ns = u128::MAX;
            let mut cz = Vec::new();
            for _ in 0..reps {
                let t0 = Instant::now();
                cz = poly_roots_fp_counted(&f, p, 0x5117_2026, &mut muls);
                let ns = t0.elapsed().as_nanos();
                if ns < cz_ns {
                    cz_ns = ns;
                }
            }
            // T2.
            let mut t2_ns = u128::MAX;
            let mut t2 = sp.roots(&f).unwrap();
            for _ in 0..reps {
                let t0 = Instant::now();
                t2 = sp.roots(&f).unwrap();
                let ns = t0.elapsed().as_nanos();
                if ns < t2_ns {
                    t2_ns = ns;
                }
            }
            let mut want = rs.clone();
            want.sort_unstable();
            assert_eq!(cz, want, "C-Z d = {d}");
            assert_eq!(t2.roots, want, "T2 d = {d}");
            report.push_str(&format!(
                "d = {d:3}: C-Z muls = {muls:8} ({cz_ns:8} ns best of {reps}); \
                 T2 TOT = {:6} + frobenius {:6} ({t2_ns:8} ns)\n",
                t2.descent.total(),
                t2.frobenius_products,
            ));
        }
        eprintln!("{report}");
    }
}
