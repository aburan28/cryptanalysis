package cryptanalysis

// The wide layer: groups and discrete logs for primes, orders and scalars up
// to 2^256, over the flat caw_* ABI.  Integers cross the API as *big.Int and
// are packed into four little-endian 64-bit limbs at the boundary.  What is
// 256 bits wide is the field, the points, the order and the answer; the
// square-root work (interval width, prime subgroup order) still lives below
// 2^64, so this is not an attack on cryptographic-size discrete logs.

import (
	"encoding/binary"
	"errors"
	"fmt"
	"math/big"
	"runtime"
)

// errTooWide is returned when an integer does not fit in [0, 2^256).
var errTooWide = errors.New("cryptanalysis: value out of range [0, 2^256)")

// limbs packs a non-negative *big.Int below 2^256 into four little-endian
// 64-bit words.
func limbs(n *big.Int) ([4]uint64, error) {
	var w [4]uint64
	if n == nil {
		return w, errors.New("cryptanalysis: nil integer")
	}
	if n.Sign() < 0 || n.BitLen() > 256 {
		return w, errTooWide
	}
	var buf [32]byte
	n.FillBytes(buf[:]) // big-endian, zero-padded to 32 bytes
	w[0] = binary.BigEndian.Uint64(buf[24:32])
	w[1] = binary.BigEndian.Uint64(buf[16:24])
	w[2] = binary.BigEndian.Uint64(buf[8:16])
	w[3] = binary.BigEndian.Uint64(buf[0:8])
	return w, nil
}

// fromLimbs reassembles the integer held by four little-endian 64-bit words.
func fromLimbs(w [4]uint64) *big.Int {
	var buf [32]byte
	binary.BigEndian.PutUint64(buf[24:32], w[0])
	binary.BigEndian.PutUint64(buf[16:24], w[1])
	binary.BigEndian.PutUint64(buf[8:16], w[2])
	binary.BigEndian.PutUint64(buf[0:8], w[3])
	return new(big.Int).SetBytes(buf[:])
}

// WideElem is an element of a wide (up to 2^256) group, in the word form of
// the flat caw_* ABI: nine 64-bit words holding x[0:4], y[4:8] and an
// infinity flag at word 8.
//
//	Z_p^*  : WideZpElem(residue)  -> {residue limbs, 0.., 0}
//	E(F_p) : WideECPoint(x, y)    -> {x limbs, y limbs, 0}
//	         WideInfinity()       -> {0.., 0.., 1}
type WideElem [9]uint64

// WideZpElem builds the element of Z_p^* with the given residue.
func WideZpElem(residue *big.Int) (WideElem, error) {
	var e WideElem
	x, err := limbs(residue)
	if err != nil {
		return e, err
	}
	copy(e[0:4], x[:])
	return e, nil
}

// WideECPoint builds the affine curve point (x, y).
func WideECPoint(x, y *big.Int) (WideElem, error) {
	var e WideElem
	xl, err := limbs(x)
	if err != nil {
		return e, err
	}
	yl, err := limbs(y)
	if err != nil {
		return e, err
	}
	copy(e[0:4], xl[:])
	copy(e[4:8], yl[:])
	return e, nil
}

// WideInfinity is the point at infinity (the identity of a curve group).
func WideInfinity() WideElem {
	var e WideElem
	e[8] = 1
	return e
}

// Residue returns the residue of a Z_p^* element (words 0..3).
func (e WideElem) Residue() *big.Int { return fromLimbs([4]uint64{e[0], e[1], e[2], e[3]}) }

// XY returns the affine coordinates of a curve point.
func (e WideElem) XY() (x, y *big.Int) {
	return fromLimbs([4]uint64{e[0], e[1], e[2], e[3]}),
		fromLimbs([4]uint64{e[4], e[5], e[6], e[7]})
}

// IsInfinity reports whether e is the point at infinity of a curve.
func (e WideElem) IsInfinity() bool { return e[8] == 1 }

// String formats the element as a residue or a point.
func (e WideElem) String() string {
	if e.IsInfinity() {
		return "O"
	}
	if e[4] == 0 && e[5] == 0 && e[6] == 0 && e[7] == 0 {
		return e.Residue().String()
	}
	x, y := e.XY()
	return fmt.Sprintf("(%s, %s)", x, y)
}

// Wide is a cyclic group (or subgroup) whose field, order and scalars may be
// up to 2^256 wide: a subgroup of (Z/pZ)^* or of E(F_p).  It wraps an opaque
// C context; call [Wide.Close] when done.  A Wide is safe for concurrent
// read-only use (every method except SetOrder and Close).
type Wide struct {
	h wideHandle
}

// NewWideZp creates the subgroup of (Z/pZ)^* of the given order (pass nil for
// the whole group, i.e. order p-1).  p must be an odd prime below 2^256.
func NewWideZp(p, order *big.Int) (*Wide, error) {
	pl, err := limbs(p)
	if err != nil {
		return nil, err
	}
	ol, err := optLimbs(order)
	if err != nil {
		return nil, err
	}
	h, err := cawNewZp(pl, ol)
	if err != nil {
		return nil, err
	}
	return newWide(h), nil
}

// NewWideEC creates the curve y^2 = x^3 + ax + b over F_p with the given group
// order (pass nil when it is unknown; set the prime subgroup order later with
// [Wide.SetOrder]).  p must be a prime below 2^256.
func NewWideEC(p, a, b, order *big.Int) (*Wide, error) {
	pl, err := limbs(p)
	if err != nil {
		return nil, err
	}
	al, err := limbs(a)
	if err != nil {
		return nil, err
	}
	bl, err := limbs(b)
	if err != nil {
		return nil, err
	}
	ol, err := optLimbs(order)
	if err != nil {
		return nil, err
	}
	h, err := cawNewEC(pl, al, bl, ol)
	if err != nil {
		return nil, err
	}
	return newWide(h), nil
}

// optLimbs packs an optional integer: nil => nil pointer (library default).
func optLimbs(n *big.Int) (*[4]uint64, error) {
	if n == nil {
		return nil, nil //nolint:nilnil // nil,nil means "no order given"
	}
	w, err := limbs(n)
	if err != nil {
		return nil, err
	}
	return &w, nil
}

func newWide(h wideHandle) *Wide {
	w := &Wide{h: h}
	runtime.SetFinalizer(w, (*Wide).Close)
	return w
}

// Close frees the underlying C context.  It is safe to call more than once;
// any other use of the group after Close panics.
func (w *Wide) Close() {
	if w.h != nil {
		cawFree(w.h)
		w.h = nil
		runtime.SetFinalizer(w, nil)
	}
}

func (w *Wide) handle() wideHandle {
	if w.h == nil {
		panic(ErrClosed)
	}
	return w.h
}

// Kind returns the kind of the group.
func (w *Wide) Kind() Kind { defer runtime.KeepAlive(w); return cawKind(w.handle()) }

// P returns the field prime.
func (w *Wide) P() *big.Int { defer runtime.KeepAlive(w); return fromLimbs(cawP(w.handle())) }

// Order returns the (sub)group order the context works with.
func (w *Wide) Order() *big.Int { defer runtime.KeepAlive(w); return fromLimbs(cawOrder(w.handle())) }

// Cofactor returns the cofactor (group order / subgroup order).
func (w *Wide) Cofactor() *big.Int {
	defer runtime.KeepAlive(w)
	return fromLimbs(cawCofactor(w.handle()))
}

// CurveA returns the curve coefficient a (0 for Z_p^*).
func (w *Wide) CurveA() *big.Int { defer runtime.KeepAlive(w); return fromLimbs(cawCurveA(w.handle())) }

// CurveB returns the curve coefficient b (0 for Z_p^*).
func (w *Wide) CurveB() *big.Int { defer runtime.KeepAlive(w); return fromLimbs(cawCurveB(w.handle())) }

// SetOrder changes the subgroup order and cofactor used by the solvers,
// typically after determining the order of a chosen base point.
func (w *Wide) SetOrder(order, cofactor *big.Int) error {
	defer runtime.KeepAlive(w)
	ol, err := limbs(order)
	if err != nil {
		return err
	}
	cl, err := limbs(cofactor)
	if err != nil {
		return err
	}
	cawSetOrder(w.handle(), ol, cl)
	return nil
}

// Validate reports whether e is a valid element of the group.
func (w *Wide) Validate(e WideElem) bool {
	defer runtime.KeepAlive(w)
	return cawValidate(w.handle(), e)
}

// Identity returns the neutral element.
func (w *Wide) Identity() (WideElem, error) {
	defer runtime.KeepAlive(w)
	return cawIdentity(w.handle())
}

// IsIdentity reports whether e is the neutral element.
func (w *Wide) IsIdentity(e WideElem) (bool, error) {
	defer runtime.KeepAlive(w)
	return cawIsIdentity(w.handle(), e)
}

// Op returns a*b (multiplication in Z_p^*, point addition on a curve).
func (w *Wide) Op(a, b WideElem) (WideElem, error) {
	defer runtime.KeepAlive(w)
	return cawOp(w.handle(), a, b)
}

// Inv returns the inverse of a.
func (w *Wide) Inv(a WideElem) (WideElem, error) {
	defer runtime.KeepAlive(w)
	return cawInv(w.handle(), a)
}

// Mul returns a^k (scalar multiplication [k]a on a curve); k may be up to
// 2^256.
func (w *Wide) Mul(a WideElem, k *big.Int) (WideElem, error) {
	defer runtime.KeepAlive(w)
	kl, err := limbs(k)
	if err != nil {
		return WideElem{}, err
	}
	return cawMul(w.handle(), a, kl)
}

// Equal reports whether a and b are the same (valid) element.
func (w *Wide) Equal(a, b WideElem) (bool, error) {
	defer runtime.KeepAlive(w)
	return cawEqual(w.handle(), a, b)
}

// FindGenerator returns a generator of the group; seed selects the
// deterministic search start (0 means random).
func (w *Wide) FindGenerator(seed uint64) (WideElem, error) {
	defer runtime.KeepAlive(w)
	return cawFindGenerator(w.handle(), seed)
}

// RandomElement returns a pseudo-random element of the group; seed 0 means
// random.
func (w *Wide) RandomElement(seed uint64) (WideElem, error) {
	defer runtime.KeepAlive(w)
	return cawRandomElement(w.handle(), seed)
}

// LiftX returns a curve point with the given x-coordinate, or ErrNotFound
// when x is not on the curve.  Curves only.
func (w *Wide) LiftX(x *big.Int) (WideElem, error) {
	defer runtime.KeepAlive(w)
	xl, err := limbs(x)
	if err != nil {
		return WideElem{}, err
	}
	return cawLiftX(w.handle(), xl)
}

// BSGS runs baby-step/giant-step for base^x = target with x in
// [lo, lo+width]; lo may be up to 2^256, width must be below 2^64.
func (w *Wide) BSGS(base, target WideElem, lo *big.Int, width uint64, opts *Options) (*big.Int,
	Stats, error) {
	return w.interval(false, base, target, lo, width, opts)
}

// Kangaroo runs the van Oorschot-Wiener kangaroo method for x in
// [lo, lo+width]; lo may be up to 2^256, width must be below 2^64.
func (w *Wide) Kangaroo(base, target WideElem, lo *big.Int, width uint64, opts *Options) (*big.Int,
	Stats, error) {
	return w.interval(true, base, target, lo, width, opts)
}

func (w *Wide) interval(kangaroo bool, base, target WideElem, lo *big.Int, width uint64,
	opts *Options) (*big.Int, Stats, error) {
	defer runtime.KeepAlive(w)
	ll, err := limbs(lo)
	if err != nil {
		return nil, Stats{}, err
	}
	x, st, err := cawInterval(kangaroo, w.handle(), base, target, ll, width, opts)
	if err != nil {
		return nil, st, err
	}
	return fromLimbs(x), st, nil
}

// Rho runs Pollard rho in a prime-order subgroup; q is that prime order and
// must be below 2^64.  The group's cofactor must have been set so that
// [cofactor]base generates the subgroup of order q.
func (w *Wide) Rho(base, target WideElem, q uint64, opts *Options) (*big.Int, Stats, error) {
	defer runtime.KeepAlive(w)
	x, st, err := cawRho(w.handle(), base, target, q, opts)
	if err != nil {
		return nil, st, err
	}
	return fromLimbs(x), st, nil
}

// Dlog solves base^x = target with Pohlig-Hellman over the group order; every
// prime factor of the order must be below 2^64, or the call returns
// ErrUnsupported.
func (w *Wide) Dlog(base, target WideElem, opts *Options) (*big.Int, Stats, error) {
	defer runtime.KeepAlive(w)
	x, st, err := cawDlog(w.handle(), base, target, opts)
	if err != nil {
		return nil, st, err
	}
	return fromLimbs(x), st, nil
}

// IsPrime256 reports whether 0 <= n < 2^256 is prime (Miller-Rabin,
// deterministic below ~2^81.5).
func IsPrime256(n *big.Int) (bool, error) {
	nl, err := limbs(n)
	if err != nil {
		return false, err
	}
	return cawIsPrime256(nl)
}

// ParseU256 parses a decimal or 0x-hex string into an integer in [0, 2^256).
func ParseU256(s string) (*big.Int, error) {
	w, err := cawParse256(s)
	if err != nil {
		return nil, err
	}
	return fromLimbs(w), nil
}

// FormatU256 formats an integer in [0, 2^256) as a decimal string.
func FormatU256(n *big.Int) (string, error) {
	nl, err := limbs(n)
	if err != nil {
		return "", err
	}
	return cawFormat256(nl), nil
}
