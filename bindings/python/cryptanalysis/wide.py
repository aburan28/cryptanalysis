"""Groups and discrete logs for primes, orders and scalars up to 2^256.

The wide layer wraps the flat ``caw_*`` ABI.  Integers are ordinary Python
``int`` (0 <= n < 2^256).  A group element is a Python ``int`` residue for
Z_p^*, an ``(x, y)`` tuple for an affine curve point, or ``None`` for the
identity (the curve point at infinity).  The searched quantity (interval
width, prime subgroup order) must be below 2^64; the field, order, interval
offset and answer may be 256 bits.
"""

from __future__ import annotations

import ctypes
from typing import TYPE_CHECKING, Callable, Optional, Union

from . import _lib
from ._lib import CStats, WordArray, lib
from ._types import GroupKind, Options, Stats
from .errors import Status

if TYPE_CHECKING:
    from ctypes import _CArgObject  # only exists for type checkers

WideElem = Union[int, tuple[int, int], None]

# Runtime constructors only (never used as annotations): four 64-bit limbs for
# an integer, nine words for an element (x[0:4], y[4:8], inf[8]).
_U4 = ctypes.c_uint64 * 4
_U9 = ctypes.c_uint64 * 9


def _limbs(n: int) -> WordArray:
    """Four little-endian 64-bit limbs of ``n`` (0 <= n < 2^256)."""
    if not isinstance(n, int):
        raise TypeError(f"expected int, got {type(n).__name__}")
    if n < 0 or n >> 256:
        raise OverflowError("value must be in [0, 2^256)")
    return _U4(
        n & 0xFFFFFFFFFFFFFFFF,
        (n >> 64) & 0xFFFFFFFFFFFFFFFF,
        (n >> 128) & 0xFFFFFFFFFFFFFFFF,
        (n >> 192) & 0xFFFFFFFFFFFFFFFF,
    )


def _int(w: WordArray) -> int:
    """The integer held by four little-endian 64-bit limbs."""
    return w[0] | (w[1] << 64) | (w[2] << 128) | (w[3] << 192)


def _opts(options: Optional[Options]) -> Optional[_CArgObject]:
    """``ca_ffi_options *`` for the call (NULL => library defaults)."""
    if options is None:
        return None
    if not isinstance(options, Options):
        raise TypeError(f"options must be an Options instance, not {type(options).__name__}")
    return ctypes.byref(options.to_c())


class Wide:
    """A group of order up to 2^256: a subgroup of Z_p^* or of E(F_p)."""

    _handle: Optional[int] = None

    def __init__(self, handle: int, kind: GroupKind) -> None:
        self._handle = handle
        self._kind = GroupKind(kind)

    @classmethod
    def zp(cls, p: int, order: Optional[int] = None) -> Wide:
        """A subgroup of Z_p^* for a 256-bit prime ``p`` (order optional)."""
        h = lib.caw_new_zp(_limbs(p), _limbs(order) if order else None)
        if not h:
            raise _lib.make_error(Status.INVALID, f"cannot build Z_p^* for p={p}, order={order}")
        return cls(h, GroupKind.ZP)

    @classmethod
    def ec(cls, p: int, a: int, b: int, order: Optional[int] = None) -> Wide:
        """A group E(F_p): y^2 = x^3 + a x + b over a 256-bit prime ``p``."""
        h = lib.caw_new_ec(_limbs(p), _limbs(a), _limbs(b), _limbs(order) if order else None)
        if not h:
            raise _lib.make_error(Status.INVALID, f"cannot build E(F_p) for p={p}, a={a}, b={b}")
        return cls(h, GroupKind.EC)

    # -- lifecycle --
    def close(self) -> None:
        """Free the underlying C context (idempotent)."""
        if self._handle is not None:
            lib.caw_free(self._handle)
            self._handle = None

    def __del__(self) -> None:
        self.close()

    def __enter__(self) -> Wide:
        return self

    def __exit__(self, *exc: object) -> None:
        self.close()

    @property
    def _ctx(self) -> int:
        if self._handle is None:
            raise _lib.make_error(Status.INVALID, "use of a closed Wide group")
        return self._handle

    def __repr__(self) -> str:
        k = "zp" if self._kind == GroupKind.ZP else "ec"
        return f"Wide(kind={k}, p={self.p}, order={self.order})"

    # -- parameters --
    def _get(self, fn: Callable[..., object]) -> int:
        out = _U4()
        fn(self._ctx, out)
        return _int(out)

    @property
    def kind(self) -> GroupKind:
        """``GroupKind.ZP`` or ``GroupKind.EC``."""
        return self._kind

    @property
    def p(self) -> int:
        """The field prime."""
        return self._get(lib.caw_p)

    @property
    def order(self) -> int:
        """The subgroup order used by the solvers."""
        return self._get(lib.caw_order)

    @property
    def cofactor(self) -> int:
        """The cofactor (group order / subgroup order)."""
        return self._get(lib.caw_cofactor)

    @property
    def a(self) -> int:
        """Curve coefficient ``a`` (0 for Z_p^*)."""
        return self._get(lib.caw_curve_a)

    @property
    def b(self) -> int:
        """Curve coefficient ``b`` (0 for Z_p^*)."""
        return self._get(lib.caw_curve_b)

    def set_order(self, order: int, cofactor: int = 0) -> None:
        """Set the subgroup order (and optional cofactor) used by the solvers."""
        lib.caw_set_order(self._ctx, _limbs(order), _limbs(cofactor))

    # -- element encoding --
    def _enc(self, e: WideElem) -> WordArray:
        """Element -> nine words (x[0:4], y[4:8], inf[8])."""
        if e is None:
            if self._kind != GroupKind.EC:
                raise TypeError("the identity is None only for curve groups")
            return _U9(0, 0, 0, 0, 0, 0, 0, 0, 1)
        if self._kind == GroupKind.ZP:
            if not isinstance(e, int):
                raise TypeError("a Z_p^* element is an int residue")
            x = _limbs(e)
            return _U9(x[0], x[1], x[2], x[3], 0, 0, 0, 0, 0)
        if not (isinstance(e, tuple) and len(e) == 2):
            raise TypeError("a curve element is an (x, y) tuple or None")
        x, y = _limbs(e[0]), _limbs(e[1])
        return _U9(x[0], x[1], x[2], x[3], y[0], y[1], y[2], y[3], 0)

    def _dec(self, w: WordArray) -> WideElem:
        """Nine words -> element (int for Z_p^*, (x, y) or None for a curve)."""
        if self._kind == GroupKind.ZP:
            return w[0] | (w[1] << 64) | (w[2] << 128) | (w[3] << 192)
        if w[8]:
            return None
        x = w[0] | (w[1] << 64) | (w[2] << 128) | (w[3] << 192)
        y = w[4] | (w[5] << 64) | (w[6] << 128) | (w[7] << 192)
        return (x, y)

    def _call9(self, fn: Callable[..., int], *elems: WideElem) -> WideElem:
        out = _U9()
        args = [self._enc(e) for e in elems]
        _lib.check(fn(self._ctx, out, *args))
        return self._dec(out)

    # -- element operations --
    def validate(self, e: WideElem) -> bool:
        """True if ``e`` is a valid element of this group (never raises)."""
        try:
            enc = self._enc(e)
        except (TypeError, OverflowError):
            return False
        return bool(lib.caw_validate(self._ctx, enc))

    def identity(self) -> WideElem:
        """The group identity (1 for Z_p^*, None for a curve)."""
        out = _U9()
        _lib.check(lib.caw_identity(self._ctx, out))
        return self._dec(out)

    def is_identity(self, e: WideElem) -> bool:
        """True if ``e`` is the group identity."""
        rc = lib.caw_is_identity(self._ctx, self._enc(e))
        if rc < 0:
            _lib.check(rc)
        return bool(rc)

    def op(self, a: WideElem, b: WideElem) -> WideElem:
        """The group operation (``a * b`` in Z_p^*, ``a + b`` on a curve)."""
        return self._call9(lib.caw_op, a, b)

    def inv(self, a: WideElem) -> WideElem:
        """The inverse of ``a``."""
        return self._call9(lib.caw_inv, a)

    def mul(self, a: WideElem, k: int) -> WideElem:
        """Scalar multiple / power ``a^k`` (``[k]a`` on a curve)."""
        out = _U9()
        _lib.check(lib.caw_mul(self._ctx, out, self._enc(a), _limbs(k)))
        return self._dec(out)

    def equal(self, a: WideElem, b: WideElem) -> bool:
        """True if ``a`` and ``b`` are the same element."""
        rc = lib.caw_equal(self._ctx, self._enc(a), self._enc(b))
        if rc < 0:
            _lib.check(rc)
        return bool(rc)

    def find_generator(self, seed: int = 0) -> WideElem:
        """A generator of the group (deterministic in ``seed``)."""
        out = _U9()
        _lib.check(lib.caw_find_generator(self._ctx, out, _lib.u64(seed, "seed")))
        return self._dec(out)

    def random_element(self, seed: int = 0) -> WideElem:
        """A pseudo-random element of the group (deterministic in ``seed``)."""
        out = _U9()
        _lib.check(lib.caw_random_element(self._ctx, out, _lib.u64(seed, "seed")))
        return self._dec(out)

    def lift_x(self, x: int) -> WideElem:
        """A curve point with the given x-coordinate (raises if none exists)."""
        out = _U9()
        _lib.check(lib.caw_lift_x(self._ctx, out, _limbs(x)))
        return self._dec(out)

    # -- solvers (x returned as a Python int) --
    def _solve_interval(
        self,
        fn: Callable[..., int],
        base: WideElem,
        target: WideElem,
        lo: int,
        width: int,
        options: Optional[Options],
    ) -> tuple[int, Stats]:
        if width < 0 or width >> 64:
            raise OverflowError("width must be in [0, 2^64)")
        x = _U4()
        st = CStats()
        _lib.arm()
        _lib.check(
            fn(
                self._ctx,
                self._enc(base),
                self._enc(target),
                _limbs(lo),
                ctypes.c_uint64(width),
                _opts(options),
                x,
                ctypes.byref(st),
            )
        )
        return _int(x), Stats.from_c(st)

    def bsgs(
        self,
        base: WideElem,
        target: WideElem,
        lo: int,
        width: int,
        options: Optional[Options] = None,
    ) -> tuple[int, Stats]:
        """Baby-step/giant-step over ``[lo, lo+width]`` (width < 2^64)."""
        return self._solve_interval(lib.caw_bsgs, base, target, lo, width, options)

    def kangaroo(
        self,
        base: WideElem,
        target: WideElem,
        lo: int,
        width: int,
        options: Optional[Options] = None,
    ) -> tuple[int, Stats]:
        """Van Oorschot-Wiener kangaroo over ``[lo, lo+width]`` (width < 2^64)."""
        return self._solve_interval(lib.caw_kangaroo, base, target, lo, width, options)

    def rho(
        self,
        base: WideElem,
        target: WideElem,
        q: int,
        options: Optional[Options] = None,
    ) -> tuple[int, Stats]:
        """Pollard rho in a prime-order subgroup; ``q`` is that prime (< 2^64)."""
        x = _U4()
        st = CStats()
        _lib.arm()
        _lib.check(
            lib.caw_rho(
                self._ctx,
                self._enc(base),
                self._enc(target),
                _lib.u64(q, "q"),
                _opts(options),
                x,
                ctypes.byref(st),
            )
        )
        return _int(x), Stats.from_c(st)

    def dlog(
        self,
        base: WideElem,
        target: WideElem,
        options: Optional[Options] = None,
    ) -> tuple[int, Stats]:
        """Pohlig-Hellman over the group order (every prime factor < 2^64)."""
        x = _U4()
        st = CStats()
        _lib.arm()
        _lib.check(
            lib.caw_dlog(
                self._ctx,
                self._enc(base),
                self._enc(target),
                _opts(options),
                x,
                ctypes.byref(st),
            )
        )
        return _int(x), Stats.from_c(st)


def is_prime_256(n: int) -> bool:
    """Miller-Rabin primality for 0 <= n < 2^256 (deterministic below ~2^81.5)."""
    rc = lib.caw_u256_is_prime(_limbs(n))
    if rc < 0:
        _lib.check(rc)
    return bool(rc)
