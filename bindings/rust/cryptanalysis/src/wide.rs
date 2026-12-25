//! The wide (2^256) layer: groups and discrete logs for primes, orders and
//! scalars up to 2^256, over the flat `caw_*` ABI.
//!
//! What is 256 bits wide is the field, the points, the order and the answer;
//! the square-root work (interval width, prime subgroup order) still lives
//! below 2^64, so this is not an attack on cryptographic-size discrete logs.
//! A full 256-bit prime-order discrete log returns [`Error::Unsupported`].

use std::ffi::{CStr, CString};
use std::fmt;
use std::ptr::NonNull;

use cryptanalysis_sys as sys;

use crate::error::{check, last_error_message, Error, Result};
use crate::group::Kind;
use crate::options::{Options, Stats};

/// A 256-bit unsigned integer: four little-endian 64-bit limbs.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(transparent)]
pub struct U256(pub [u64; 4]);

impl U256 {
    /// Zero.
    pub const ZERO: U256 = U256([0, 0, 0, 0]);

    /// From four little-endian 64-bit limbs.
    pub const fn from_limbs(limbs: [u64; 4]) -> U256 {
        U256(limbs)
    }

    /// The four little-endian 64-bit limbs.
    pub const fn limbs(&self) -> [u64; 4] {
        self.0
    }

    /// From a 128-bit value.
    pub const fn from_u128(v: u128) -> U256 {
        U256([v as u64, (v >> 64) as u64, 0, 0])
    }

    /// As a 128-bit value, or `None` if it does not fit.
    pub const fn to_u128(&self) -> Option<u128> {
        if self.0[2] == 0 && self.0[3] == 0 {
            Some((self.0[0] as u128) | ((self.0[1] as u128) << 64))
        } else {
            None
        }
    }

    /// Parse a decimal or `0x`-hex string.
    ///
    /// ```
    /// use cryptanalysis::wide::U256;
    /// assert_eq!(U256::parse("255").unwrap(), U256::from_u128(255));
    /// assert_eq!(U256::parse("0xff").unwrap(), U256::from_u128(255));
    /// ```
    pub fn parse(s: &str) -> Result<U256> {
        let c = CString::new(s).map_err(|_| {
            Error::with_message(
                sys::CA_ERR_INVALID,
                "integer string contains a NUL byte".into(),
            )
        })?;
        let mut out = [0u64; 4];
        // SAFETY: `c` is a valid C string and `out` a valid 4-word buffer.
        check(unsafe { sys::caw_u256_parse(c.as_ptr(), out.as_mut_ptr()) })?;
        Ok(U256(out))
    }

    #[inline]
    fn as_ptr(&self) -> *const u64 {
        self.0.as_ptr()
    }
}

impl From<u64> for U256 {
    fn from(v: u64) -> U256 {
        U256([v, 0, 0, 0])
    }
}

impl From<u128> for U256 {
    fn from(v: u128) -> U256 {
        U256::from_u128(v)
    }
}

impl From<[u64; 4]> for U256 {
    fn from(w: [u64; 4]) -> U256 {
        U256(w)
    }
}

impl fmt::Display for U256 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut buf = [0 as std::ffi::c_char; 96];
        // SAFETY: valid 4-word input and a 96-byte output buffer; the C
        // formatter always NUL-terminates a decimal that fits in 78 digits.
        unsafe { sys::caw_u256_format(self.as_ptr(), buf.as_mut_ptr(), buf.len()) };
        // SAFETY: the buffer is NUL-terminated by the formatter.
        let s = unsafe { CStr::from_ptr(buf.as_ptr()) };
        f.write_str(&s.to_string_lossy())
    }
}

impl fmt::Debug for U256 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "U256({self})")
    }
}

/// Whether `0 <= n < 2^256` is prime (Miller-Rabin, deterministic below
/// ~2^81.5).
pub fn is_prime_256(n: &U256) -> Result<bool> {
    // SAFETY: valid 4-word input.
    let rc = unsafe { sys::caw_u256_is_prime(n.as_ptr()) };
    if rc < 0 {
        return Err(Error::from_status(rc));
    }
    Ok(rc == 1)
}

/// An element of a wide group.
///
/// * `Z_p^*`: a [`U256`] residue ([`WideElem::Residue`]).
/// * `E(F_p)`: an affine point ([`WideElem::Point`]) or the point at infinity
///   ([`WideElem::Infinity`]).
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum WideElem {
    /// A residue of `Z_p^*`.
    Residue(U256),
    /// An affine curve point `(x, y)`.
    Point {
        /// x coordinate.
        x: U256,
        /// y coordinate.
        y: U256,
    },
    /// The point at infinity (the identity of a curve group).
    Infinity,
}

impl WideElem {
    /// A `Z_p^*` residue element.
    pub fn residue(r: impl Into<U256>) -> WideElem {
        WideElem::Residue(r.into())
    }

    /// An affine curve point `(x, y)`.
    pub fn point(x: impl Into<U256>, y: impl Into<U256>) -> WideElem {
        WideElem::Point {
            x: x.into(),
            y: y.into(),
        }
    }

    fn encode(&self, kind: Kind) -> Result<[u64; 9]> {
        let mut w = [0u64; 9];
        match self {
            WideElem::Infinity => {
                if kind != Kind::Ec {
                    return Err(Error::with_message(
                        sys::CA_ERR_INVALID,
                        "the identity is Infinity only for curve groups".into(),
                    ));
                }
                w[8] = 1;
            }
            WideElem::Residue(r) => w[0..4].copy_from_slice(&r.0),
            WideElem::Point { x, y } => {
                w[0..4].copy_from_slice(&x.0);
                w[4..8].copy_from_slice(&y.0);
            }
        }
        Ok(w)
    }

    fn decode(kind: Kind, w: &[u64; 9]) -> WideElem {
        match kind {
            Kind::Zp => WideElem::Residue(U256([w[0], w[1], w[2], w[3]])),
            Kind::Ec if w[8] != 0 => WideElem::Infinity,
            Kind::Ec => WideElem::Point {
                x: U256([w[0], w[1], w[2], w[3]]),
                y: U256([w[4], w[5], w[6], w[7]]),
            },
        }
    }
}

/// A group whose field, order and scalars may be up to 2^256 wide: either a
/// subgroup of `Z_p^*` or of an elliptic curve `E(F_p)`.
///
/// Wraps an opaque `caw_ctx`.  All element and solver operations take `&self`;
/// the only mutator, [`Wide::set_order`], takes `&mut self`.
///
/// # Thread safety
///
/// Like [`Group`](crate::Group), the context is a fully-initialised struct
/// that `const caw_ctx *` calls never write to; solvers keep their mutable
/// state in their own allocations.  Hence `Send + Sync` are sound.
pub struct Wide {
    ptr: NonNull<sys::CawCtx>,
    kind: Kind,
}

// SAFETY: see the "Thread safety" section of the type documentation.
unsafe impl Send for Wide {}
// SAFETY: see the "Thread safety" section of the type documentation.
unsafe impl Sync for Wide {}

impl Drop for Wide {
    fn drop(&mut self) {
        // SAFETY: the pointer came from caw_new_* and is freed exactly once.
        unsafe { sys::caw_free(self.ptr.as_ptr()) }
    }
}

impl fmt::Debug for Wide {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Wide")
            .field("kind", &self.kind)
            .field("p", &self.p())
            .field("order", &self.order())
            .finish()
    }
}

fn construction_error(what: &str) -> Error {
    let msg = last_error_message();
    let msg = if msg.is_empty() {
        format!("invalid {what} parameters")
    } else {
        format!("invalid {what} parameters ({msg})")
    };
    Error::with_message(sys::CA_ERR_INVALID, msg)
}

impl Wide {
    /// The multiplicative group `Z_p^*` for the 256-bit prime `p`.
    ///
    /// `order` is the order of the subgroup of interest (it must divide
    /// `p - 1`); pass `None` for the whole group.
    pub fn zp(p: &U256, order: Option<&U256>) -> Result<Wide> {
        let op = order.map_or(core::ptr::null(), U256::as_ptr);
        // SAFETY: valid 4-word inputs; a null return is handled.
        let ptr = unsafe { sys::caw_new_zp(p.as_ptr(), op) };
        NonNull::new(ptr)
            .map(|ptr| Wide {
                ptr,
                kind: Kind::Zp,
            })
            .ok_or_else(|| construction_error("Z_p^*"))
    }

    /// The elliptic curve `y^2 = x^3 + a x + b` over `F_p`.
    ///
    /// `order` is the order of the (sub)group of interest; pass `None` when it
    /// is unknown and set the prime subgroup order later with
    /// [`Wide::set_order`].
    pub fn ec(p: &U256, a: &U256, b: &U256, order: Option<&U256>) -> Result<Wide> {
        let op = order.map_or(core::ptr::null(), U256::as_ptr);
        // SAFETY: valid 4-word inputs; a null return is handled.
        let ptr = unsafe { sys::caw_new_ec(p.as_ptr(), a.as_ptr(), b.as_ptr(), op) };
        NonNull::new(ptr)
            .map(|ptr| Wide {
                ptr,
                kind: Kind::Ec,
            })
            .ok_or_else(|| construction_error("elliptic curve"))
    }

    #[inline]
    fn raw(&self) -> *const sys::CawCtx {
        self.ptr.as_ptr()
    }

    fn param(&self, f: unsafe extern "C" fn(*const sys::CawCtx, *mut u64)) -> U256 {
        let mut out = [0u64; 4];
        // SAFETY: valid context and a 4-word out buffer.
        unsafe { f(self.raw(), out.as_mut_ptr()) };
        U256(out)
    }

    /// Whether this is `Z_p^*` or a curve.
    pub fn kind(&self) -> Kind {
        self.kind
    }

    /// The field prime.
    pub fn p(&self) -> U256 {
        self.param(sys::caw_p)
    }

    /// The order of the (sub)group of interest.
    pub fn order(&self) -> U256 {
        self.param(sys::caw_order)
    }

    /// The cofactor (full group order / subgroup order).
    pub fn cofactor(&self) -> U256 {
        self.param(sys::caw_cofactor)
    }

    /// Curve coefficient `a` (0 for `Z_p^*`).
    pub fn curve_a(&self) -> U256 {
        self.param(sys::caw_curve_a)
    }

    /// Curve coefficient `b` (0 for `Z_p^*`).
    pub fn curve_b(&self) -> U256 {
        self.param(sys::caw_curve_b)
    }

    /// Change the subgroup order and cofactor, e.g. after choosing a base
    /// point.  The only operation that mutates the context, hence `&mut self`.
    pub fn set_order(&mut self, order: &U256, cofactor: &U256) {
        // SAFETY: valid context (exclusively borrowed) and 4-word inputs.
        unsafe { sys::caw_set_order(self.ptr.as_ptr(), order.as_ptr(), cofactor.as_ptr()) }
    }

    /// Whether `e` is a valid element of this group.
    pub fn validate(&self, e: &WideElem) -> bool {
        match e.encode(self.kind) {
            // SAFETY: valid context and 9-word element.
            Ok(w) => unsafe { sys::caw_validate(self.raw(), w.as_ptr()) != 0 },
            Err(_) => false,
        }
    }

    fn decode_out(&self, out: &[u64; 9]) -> WideElem {
        WideElem::decode(self.kind, out)
    }

    /// The identity element (1, or the point at infinity).
    pub fn identity(&self) -> Result<WideElem> {
        let mut out = [0u64; 9];
        // SAFETY: valid context and 9-word out buffer.
        check(unsafe { sys::caw_identity(self.raw(), out.as_mut_ptr()) })?;
        Ok(self.decode_out(&out))
    }

    /// Whether `e` is the identity.
    pub fn is_identity(&self, e: &WideElem) -> Result<bool> {
        let w = e.encode(self.kind)?;
        // SAFETY: valid context and 9-word element.
        let rc = unsafe { sys::caw_is_identity(self.raw(), w.as_ptr()) };
        if rc < 0 {
            return Err(Error::from_status(rc));
        }
        Ok(rc == 1)
    }

    /// The group operation `a * b` (point addition on curves).
    pub fn op(&self, a: &WideElem, b: &WideElem) -> Result<WideElem> {
        let (ea, eb) = (a.encode(self.kind)?, b.encode(self.kind)?);
        let mut out = [0u64; 9];
        // SAFETY: valid context and 9-word elements.
        check(unsafe { sys::caw_op(self.raw(), out.as_mut_ptr(), ea.as_ptr(), eb.as_ptr()) })?;
        Ok(self.decode_out(&out))
    }

    /// The inverse `a^-1` (point negation on curves).
    pub fn inv(&self, a: &WideElem) -> Result<WideElem> {
        let ea = a.encode(self.kind)?;
        let mut out = [0u64; 9];
        // SAFETY: valid context and 9-word element.
        check(unsafe { sys::caw_inv(self.raw(), out.as_mut_ptr(), ea.as_ptr()) })?;
        Ok(self.decode_out(&out))
    }

    /// Scalar multiplication `a^k` (`[k]a` on curves); `k` may be up to 2^256.
    pub fn mul(&self, a: &WideElem, k: &U256) -> Result<WideElem> {
        let ea = a.encode(self.kind)?;
        let mut out = [0u64; 9];
        // SAFETY: valid context, 9-word element and 4-word scalar.
        check(unsafe { sys::caw_mul(self.raw(), out.as_mut_ptr(), ea.as_ptr(), k.as_ptr()) })?;
        Ok(self.decode_out(&out))
    }

    /// Group equality (false if either element is invalid).
    pub fn equal(&self, a: &WideElem, b: &WideElem) -> Result<bool> {
        let (ea, eb) = (a.encode(self.kind)?, b.encode(self.kind)?);
        // SAFETY: valid context and 9-word elements.
        let rc = unsafe { sys::caw_equal(self.raw(), ea.as_ptr(), eb.as_ptr()) };
        if rc < 0 {
            return Err(Error::from_status(rc));
        }
        Ok(rc == 1)
    }

    /// A generator of the subgroup of order [`Wide::order`]; `seed` 0 => random.
    pub fn find_generator(&self, seed: u64) -> Result<WideElem> {
        let mut out = [0u64; 9];
        // SAFETY: valid context and 9-word out buffer.
        check(unsafe { sys::caw_find_generator(self.raw(), out.as_mut_ptr(), seed) })?;
        Ok(self.decode_out(&out))
    }

    /// A pseudo-random element of the subgroup; `seed` 0 => random.
    pub fn random_element(&self, seed: u64) -> Result<WideElem> {
        let mut out = [0u64; 9];
        // SAFETY: valid context and 9-word out buffer.
        check(unsafe { sys::caw_random_element(self.raw(), out.as_mut_ptr(), seed) })?;
        Ok(self.decode_out(&out))
    }

    /// Curves only: a point with the given x coordinate, or
    /// [`Error::NotFound`] when `x^3 + a x + b` is not a square.
    pub fn lift_x(&self, x: &U256) -> Result<WideElem> {
        let mut out = [0u64; 9];
        // SAFETY: valid context, 4-word input and 9-word out buffer.
        check(unsafe { sys::caw_lift_x(self.raw(), out.as_mut_ptr(), x.as_ptr()) })?;
        Ok(self.decode_out(&out))
    }

    // ---- solvers -----------------------------------------------------------

    #[allow(clippy::too_many_arguments)]
    fn interval(
        &self,
        kangaroo: bool,
        base: &WideElem,
        target: &WideElem,
        lo: &U256,
        width: u64,
        opts: &Options,
    ) -> Result<(U256, Stats)> {
        let (b, t) = (base.encode(self.kind)?, target.encode(self.kind)?);
        let raw = opts.to_raw();
        let mut x = [0u64; 4];
        let mut st = sys::CaStats::default();
        let f = if kangaroo {
            sys::caw_kangaroo
        } else {
            sys::caw_bsgs
        };
        // SAFETY: all pointers are valid for the duration of the call.
        check(unsafe {
            f(
                self.raw(),
                b.as_ptr(),
                t.as_ptr(),
                lo.as_ptr(),
                width,
                &raw,
                x.as_mut_ptr(),
                &mut st,
            )
        })?;
        Ok((U256(x), Stats::from_raw(&st)))
    }

    /// Baby-step giant-step for `base^x = target` with `x` in `[lo, lo+width]`;
    /// `lo` may be up to 2^256, `width` must be below 2^64.
    pub fn bsgs(
        &self,
        base: &WideElem,
        target: &WideElem,
        lo: &U256,
        width: u64,
        opts: &Options,
    ) -> Result<(U256, Stats)> {
        self.interval(false, base, target, lo, width, opts)
    }

    /// Van Oorschot-Wiener kangaroo for `x` in `[lo, lo+width]`; `lo` may be up
    /// to 2^256, `width` must be below 2^64.
    pub fn kangaroo(
        &self,
        base: &WideElem,
        target: &WideElem,
        lo: &U256,
        width: u64,
        opts: &Options,
    ) -> Result<(U256, Stats)> {
        self.interval(true, base, target, lo, width, opts)
    }

    /// Pollard rho in a prime-order subgroup; `q` is that prime order and must
    /// be below 2^64.
    pub fn rho(
        &self,
        base: &WideElem,
        target: &WideElem,
        q: u64,
        opts: &Options,
    ) -> Result<(U256, Stats)> {
        let (b, t) = (base.encode(self.kind)?, target.encode(self.kind)?);
        let raw = opts.to_raw();
        let mut x = [0u64; 4];
        let mut st = sys::CaStats::default();
        // SAFETY: all pointers are valid for the duration of the call.
        check(unsafe {
            sys::caw_rho(
                self.raw(),
                b.as_ptr(),
                t.as_ptr(),
                q,
                &raw,
                x.as_mut_ptr(),
                &mut st,
            )
        })?;
        Ok((U256(x), Stats::from_raw(&st)))
    }

    /// Pohlig-Hellman for `base^x = target` over the group order; every prime
    /// factor of the order must be below 2^64, or this returns
    /// [`Error::Unsupported`].
    pub fn dlog(
        &self,
        base: &WideElem,
        target: &WideElem,
        opts: &Options,
    ) -> Result<(U256, Stats)> {
        let (b, t) = (base.encode(self.kind)?, target.encode(self.kind)?);
        let raw = opts.to_raw();
        let mut x = [0u64; 4];
        let mut st = sys::CaStats::default();
        // SAFETY: all pointers are valid for the duration of the call.
        check(unsafe {
            sys::caw_dlog(
                self.raw(),
                b.as_ptr(),
                t.as_ptr(),
                &raw,
                x.as_mut_ptr(),
                &mut st,
            )
        })?;
        Ok((U256(x), Stats::from_raw(&st)))
    }
}
