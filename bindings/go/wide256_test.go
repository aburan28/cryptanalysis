package cryptanalysis

// Tests for the wide (2^256) layer. Every answer is checked against math/big
// and against secp256k1 / P-256 reference points, mirroring the parameters in
// tests/test_wide_ffi.c and bindings/python/tests/test_wide.py.

import (
	"errors"
	"math/big"
	"testing"
)

// hexBig parses a constant integer literal for a package-level variable; it
// panics on a bad literal (there is no *testing.T at init time).
func hexBig(s string) *big.Int {
	n, ok := new(big.Int).SetString(s, 0)
	if !ok {
		panic("wide256_test: bad integer literal " + s)
	}
	return n
}

// seeded returns the library's default options with the given seed; the zero
// value of Options would set the "auto" sentinels (e.g. RhoDPBits) to 0.
func seeded(seed uint64) *Options {
	o := DefaultOptions()
	o.Seed = seed
	return &o
}

// mustBig parses an integer literal inside a test.
func mustBig(t *testing.T, s string) *big.Int {
	t.Helper()
	n, ok := new(big.Int).SetString(s, 0)
	if !ok {
		t.Fatalf("bad integer literal %q", s)
	}
	return n
}

// secp256k1.
var (
	k1P  = hexBig("0xfffffffffffffffffffffffffffffffffffffffffffffffffffffffefffffc2f")
	k1N  = hexBig("0xfffffffffffffffffffffffffffffffebaaedce6af48a03bbfd25e8cd0364141")
	k1Gx = hexBig("0x79be667ef9dcbbac55a06295ce870b07029bfcdb2dce28d959f2815b16f81798")
	k1Gy = hexBig("0x483ada7726a3c4655da4fbfc0e1108a8fd17b448a68554199c47d08ffb10d4b8")
)

// P-256.
var (
	p256P  = hexBig("0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff")
	p256A  = hexBig("0xffffffff00000001000000000000000000000000fffffffffffffffffffffffc")
	p256B  = hexBig("0x5ac635d8aa3a93e7b3ebbd55769886bc651d06b0cc53b0f63bce3c3e27d2604b")
	p256N  = hexBig("0xffffffff00000000ffffffffffffffffbce6faada7179e84f3b9cac2fc632551")
	p256Gx = hexBig("0x6b17d1f2e12c4247f8bce6e563a440f277037d812deb33a0f4a13945d898c296")
	p256Gy = hexBig("0x4fe342e2fe1a7f9b8ee7eb4a7c0f9e162bce33576b315ececbb6406837bf51f5")
)

type pt struct {
	x, y *big.Int
	inf  bool
}

// ecAdd adds two points of y^2 = x^3 + a x + b over F_p, in math/big.
func ecAdd(p1, p2 pt, a, p *big.Int) pt {
	if p1.inf {
		return p2
	}
	if p2.inf {
		return p1
	}
	if p1.x.Cmp(p2.x) == 0 {
		if new(big.Int).Add(p1.y, p2.y).Mod(new(big.Int).Add(p1.y, p2.y), p).Sign() == 0 {
			return pt{inf: true}
		}
	}
	lam := new(big.Int)
	if p1.x.Cmp(p2.x) == 0 {
		num := new(big.Int).Mul(big.NewInt(3), new(big.Int).Mul(p1.x, p1.x))
		num.Add(num, a)
		den := new(big.Int).ModInverse(new(big.Int).Lsh(p1.y, 1), p)
		lam.Mul(num, den).Mod(lam, p)
	} else {
		num := new(big.Int).Sub(p2.y, p1.y)
		den := new(big.Int).ModInverse(new(big.Int).Sub(p2.x, p1.x), p)
		lam.Mul(num, den).Mod(lam, p)
	}
	x := new(big.Int).Mul(lam, lam)
	x.Sub(x, p1.x).Sub(x, p2.x).Mod(x, p)
	y := new(big.Int).Sub(p1.x, x)
	y.Mul(y, lam).Sub(y, p1.y).Mod(y, p)
	return pt{x: x, y: y}
}

// ecMul is [k]P in math/big.
func ecMul(k *big.Int, p0 pt, a, p *big.Int) pt {
	r := pt{inf: true}
	kk := new(big.Int).Set(k)
	base := p0
	for kk.Sign() > 0 {
		if kk.Bit(0) == 1 {
			r = ecAdd(r, base, a, p)
		}
		base = ecAdd(base, base, a, p)
		kk.Rsh(kk, 1)
	}
	return r
}

func wantXY(t *testing.T, e WideElem, want pt) {
	t.Helper()
	if want.inf {
		if !e.IsInfinity() {
			t.Fatalf("got %s, want O", e)
		}
		return
	}
	x, y := e.XY()
	if x.Cmp(want.x) != 0 || y.Cmp(want.y) != 0 {
		t.Fatalf("got (%s, %s), want (%s, %s)", x, y, want.x, want.y)
	}
}

func TestWide256Secp256k1Multiple(t *testing.T) {
	e, err := NewWideEC(k1P, big.NewInt(0), big.NewInt(7), k1N)
	if err != nil {
		t.Fatal(err)
	}
	defer e.Close()
	if e.P().Cmp(k1P) != 0 || e.Order().Cmp(k1N) != 0 {
		t.Fatalf("p=%s order=%s", e.P(), e.Order())
	}
	g, err := WideECPoint(k1Gx, k1Gy)
	if err != nil {
		t.Fatal(err)
	}
	if !e.Validate(g) {
		t.Fatal("G is not on secp256k1")
	}
	// [n]G = O.
	ng, err := e.Mul(g, k1N)
	if err != nil {
		t.Fatal(err)
	}
	if !ng.IsInfinity() {
		t.Fatalf("[n]G = %s, want O", ng)
	}
	// A known multiple against the reference point and against math/big.
	k := mustBig(t, "0x8000000000000000000000000000000000000000000000000000000000003039")
	h, err := e.Mul(g, k)
	if err != nil {
		t.Fatal(err)
	}
	ref := pt{
		x: mustBig(t, "0xcdd1c738e14ebf6ca7b7aa795f5852110cf730f6553d425bfe53f14132052f1e"),
		y: mustBig(t, "0xc6803f23a50c13736a3c2ee340813e02590d8614930fa18e6985b70994469c63"),
	}
	wantXY(t, h, ref)
	wantXY(t, h, ecMul(k, pt{x: k1Gx, y: k1Gy}, big.NewInt(0), k1P))
	// Group law: G5 * inv(G5) = O.
	g5, err := e.Mul(g, big.NewInt(5))
	if err != nil {
		t.Fatal(err)
	}
	ig5, err := e.Inv(g5)
	if err != nil {
		t.Fatal(err)
	}
	sum, err := e.Op(g5, ig5)
	if err != nil {
		t.Fatal(err)
	}
	if !sum.IsInfinity() {
		t.Fatalf("G5 + (-G5) = %s, want O", sum)
	}
}

func TestWide256P256MultipleAndLift(t *testing.T) {
	e, err := NewWideEC(p256P, p256A, p256B, p256N)
	if err != nil {
		t.Fatal(err)
	}
	defer e.Close()
	k := new(big.Int).Add(new(big.Int).Lsh(big.NewInt(1), 200), big.NewInt(7))
	h, err := e.Mul(WideElemMust(t, p256Gx, p256Gy), k)
	if err != nil {
		t.Fatal(err)
	}
	wantXY(t, h, ecMul(k, pt{x: p256Gx, y: p256Gy}, p256A, p256P))
	// lift_x of Gx gives G or its reflection.
	r, err := e.LiftX(p256Gx)
	if err != nil {
		t.Fatal(err)
	}
	rx, ry := r.XY()
	negY := new(big.Int).Sub(p256P, p256Gy)
	if rx.Cmp(p256Gx) != 0 || (ry.Cmp(p256Gy) != 0 && ry.Cmp(negY) != 0) {
		t.Fatalf("lift_x = (%s, %s)", rx, ry)
	}
}

// WideElemMust builds a curve point or fails the test.
func WideElemMust(t *testing.T, x, y *big.Int) WideElem {
	t.Helper()
	e, err := WideECPoint(x, y)
	if err != nil {
		t.Fatal(err)
	}
	return e
}

func TestWide256IntervalSolvers(t *testing.T) {
	e, err := NewWideEC(k1P, big.NewInt(0), big.NewInt(7), k1N)
	if err != nil {
		t.Fatal(err)
	}
	defer e.Close()
	g := WideElemMust(t, k1Gx, k1Gy)
	lo := new(big.Int).Lsh(big.NewInt(1), 255) // 2^255
	const width = uint64(1) << 20
	for _, off := range []uint64{0, width/3 + 11, width} {
		secret := new(big.Int).Add(lo, new(big.Int).SetUint64(off))
		h, err := e.Mul(g, secret)
		if err != nil {
			t.Fatal(err)
		}
		for name, solve := range map[string]func(WideElem, WideElem, *big.Int, uint64, *Options) (*big.Int, Stats, error){
			"bsgs": e.BSGS, "kangaroo": e.Kangaroo,
		} {
			x, _, err := solve(g, h, lo, width, seeded(3))
			if err != nil || x.Cmp(secret) != 0 {
				t.Fatalf("%s: x=%v err=%v, want %s", name, x, err, secret)
			}
		}
	}
	// A target below the interval is not found.
	below, err := e.Mul(g, new(big.Int).Sub(lo, big.NewInt(1)))
	if err != nil {
		t.Fatal(err)
	}
	if _, _, err := e.BSGS(g, below, lo, width, seeded(3)); !errors.Is(err, ErrNotFound) {
		t.Fatalf("below interval: err=%v, want ErrNotFound", err)
	}
}

func TestWide256RhoSubgroup(t *testing.T) {
	// supersingular y^2 = x^3 + x, p = 3 mod 4, so #E = p + 1 = q * cofactor.
	p := mustBig(t, "0x94aaf57aa186dc269e3764ed6f34f6d5d78d5b841e30eecb3b73be612171f2db")
	const q = uint64(61434260213)
	cof := new(big.Int).Div(new(big.Int).Add(p, big.NewInt(1)), new(big.Int).SetUint64(q))
	if new(big.Int).Mod(new(big.Int).Add(p, big.NewInt(1)), new(big.Int).SetUint64(q)).Sign() != 0 {
		t.Fatal("q does not divide p+1")
	}
	e, err := NewWideEC(p, big.NewInt(1), big.NewInt(0), new(big.Int).SetUint64(q))
	if err != nil {
		t.Fatal(err)
	}
	defer e.Close()
	if err := e.SetOrder(new(big.Int).SetUint64(q), cof); err != nil {
		t.Fatal(err)
	}
	g, err := e.FindGenerator(9)
	if err != nil {
		t.Fatal(err)
	}
	secret := big.NewInt(123456789)
	h, err := e.Mul(g, secret)
	if err != nil {
		t.Fatal(err)
	}
	x, st, err := e.Rho(g, h, q, seeded(5))
	if err != nil || x.Cmp(secret) != 0 {
		t.Fatalf("rho: x=%v err=%v, want %s", x, err, secret)
	}
	if st.GroupOps == 0 {
		t.Fatal("rho reported no group operations")
	}
}

func TestWide256256BitPrimeOrderRefused(t *testing.T) {
	e, err := NewWideEC(k1P, big.NewInt(0), big.NewInt(7), k1N)
	if err != nil {
		t.Fatal(err)
	}
	defer e.Close()
	g := WideElemMust(t, k1Gx, k1Gy)
	h, err := e.Mul(g, big.NewInt(42))
	if err != nil {
		t.Fatal(err)
	}
	if _, _, err := e.Dlog(g, h, nil); !errors.Is(err, ErrUnsupported) {
		t.Fatalf("256-bit prime-order dlog: err=%v, want ErrUnsupported", err)
	}
}

func TestWide256ZpPohligHellman(t *testing.T) {
	// a smooth 128-bit prime field.
	p := mustBig(t, "0xd302d8d87fd531574118980354fb92bb")
	z, err := NewWideZp(p, nil)
	if err != nil {
		t.Fatal(err)
	}
	defer z.Close()
	if z.Order().Cmp(new(big.Int).Sub(p, big.NewInt(1))) != 0 {
		t.Fatalf("order %s, want p-1", z.Order())
	}
	g, err := z.FindGenerator(5)
	if err != nil {
		t.Fatal(err)
	}
	for _, secret := range []*big.Int{
		new(big.Int).Sub(p, big.NewInt(2)),
		mustBig(t, "123456789012345678901234567890"),
	} {
		h, err := z.Mul(g, secret)
		if err != nil {
			t.Fatal(err)
		}
		want := new(big.Int).Exp(g.Residue(), secret, p)
		if h.Residue().Cmp(want) != 0 {
			t.Fatalf("Mul = %s, math/big says %s", h.Residue(), want)
		}
		x, _, err := z.Dlog(g, h, nil)
		if err != nil || x.Cmp(secret) != 0 {
			t.Fatalf("Dlog: x=%v err=%v, want %s", x, err, secret)
		}
	}
}

func TestWide256RangeAndHelpers(t *testing.T) {
	tooWide := new(big.Int).Lsh(big.NewInt(1), 256)
	if _, err := NewWideZp(tooWide, nil); !errors.Is(err, errTooWide) {
		t.Fatalf("p >= 2^256: err=%v, want errTooWide", err)
	}
	if _, err := WideZpElem(big.NewInt(-1)); !errors.Is(err, errTooWide) {
		t.Fatalf("negative residue: err=%v, want errTooWide", err)
	}
	// IsPrime256.
	for _, tc := range []struct {
		n     *big.Int
		prime bool
	}{
		{k1P, true},
		{new(big.Int).Sub(new(big.Int).Lsh(big.NewInt(1), 255), big.NewInt(19)), true},
		{new(big.Int).Sub(new(big.Int).Lsh(big.NewInt(1), 256), big.NewInt(1)), false},
		{mustBig(t, "3317044064679887385961981"), false}, // psi_13
	} {
		got, err := IsPrime256(tc.n)
		if err != nil || got != tc.prime {
			t.Fatalf("IsPrime256(%s) = %v, %v; want %v", tc.n, got, err, tc.prime)
		}
	}
	// Parse / format round-trip.
	n, err := ParseU256("123456789012345678901234567890")
	if err != nil {
		t.Fatal(err)
	}
	s, err := FormatU256(n)
	if err != nil {
		t.Fatal(err)
	}
	if s != "123456789012345678901234567890" {
		t.Fatalf("FormatU256 = %q", s)
	}
}
