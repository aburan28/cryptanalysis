//! Direct divisibility witness on the fixed CM19 curve over F_(7^11).
use serde_json::json;
const SIZE: i64 = 7i64.pow(11);
type Element = [i64; 11];
type Point = Option<(Element, Element)>;
#[derive(Clone, Copy)]
struct Field {
    a: i64,
    b: i64,
}

fn digits(mut n: i64) -> Element {
    std::array::from_fn(|_| {
        let x = n % 7;
        n /= 7;
        x
    })
}
fn plus(x: Element, y: Element) -> Element {
    std::array::from_fn(|i| (x[i] + y[i]) % 7)
}
fn scale(n: i64, x: Element) -> Element {
    x.map(|v| (n * v).rem_euclid(7))
}
impl Field {
    fn mul(self, x: Element, y: Element) -> Element {
        let mut p = [0; 21];
        for (i, u) in x.iter().enumerate() {
            for (j, v) in y.iter().enumerate() {
                p[i + j] += u * v;
            }
        }
        // X^11 = aX+b. No product has degree above 20.
        for i in 11..=20 {
            p[i - 10] += self.a * p[i];
            p[i - 11] += self.b * p[i];
        }
        std::array::from_fn(|i| p[i] % 7)
    }
    fn pow(self, mut x: Element, mut n: i64) -> Element {
        let mut y = digits(1);
        while n > 0 {
            if n % 2 == 1 {
                y = self.mul(y, x);
            }
            x = self.mul(x, x);
            n /= 2;
        }
        y
    }
    fn irreducible(self) -> bool {
        // Factors of X^(7^11)-X have degree one or eleven.
        self.pow(digits(7), SIZE) == digits(7)
            && (0..7i64).all(|x| (x.pow(11) - self.a * x - self.b) % 7 != 0)
    }
    fn rhs(self, x: Element) -> Element {
        plus(self.pow(x, 3), plus(scale(2, x), digits(6)))
    }
    fn checked(self, x: Element, y: Element) -> Point {
        assert_eq!(self.mul(y, y), self.rhs(x));
        Some((x, y))
    }
    fn pi(self, p: Point) -> Point {
        let (x, y) = p?;
        self.checked(self.pow(x, 7), self.pow(y, 7))
    }
    fn add(self, p: Point, q: Point) -> Point {
        let (Some((x, y)), Some((u, v))) = (p, q) else {
            return p.or(q);
        };
        if x == u && plus(y, v) == digits(0) {
            return None;
        }
        let (n, d) = if x == u {
            assert_eq!(y, v);
            (plus(scale(3, self.mul(x, x)), digits(2)), scale(2, y))
        } else {
            (plus(v, scale(-1, y)), plus(u, scale(-1, x)))
        };
        let slope = self.mul(n, self.pow(d, SIZE - 2));
        assert_eq!(self.mul(slope, d), n);
        let z = plus(self.mul(slope, slope), scale(-1, plus(x, u)));
        self.checked(
            z,
            plus(self.mul(slope, plus(x, scale(-1, z))), scale(-1, y)),
        )
    }
    fn times(self, mut n: i64, mut p: Point) -> Point {
        let mut r = None;
        while n > 0 {
            if n % 2 == 1 {
                r = self.add(r, p);
            }
            p = self.add(p, p);
            n /= 2;
        }
        r
    }
}

#[test]
fn cm19_eleven_obstruction() {
    let f = (1..7)
        .flat_map(|a| (1..7).map(move |b| Field { a, b }))
        .find(|f| f.irreducible())
        .unwrap();
    let (mut prev, mut curr) = (2i64, -3i64);
    for _ in 2..=11 {
        (prev, curr) = (curr, -3 * curr - 7 * prev);
    }
    let order = SIZE + 1 - curr;
    assert_eq!(order % 121, 0);
    let cofactor = order / 121;
    assert_ne!(cofactor % 11, 0);
    let (index, s) = (0..128)
        .find_map(|i| {
            let x = digits(i);
            let r = f.rhs(x);
            let y = f.pow(r, (SIZE + 1) / 4);
            if f.mul(y, y) != r {
                return None;
            }
            let s = f.times(cofactor, f.checked(x, y));
            f.times(11, s).map(|_| (i, s))
        })
        .expect("no witness in fixed range");
    let mut points = vec![None];
    for i in 1..=121 {
        let p = f.add(points[i - 1], s);
        assert_eq!(p.is_none(), i == 121);
        assert_eq!(p, f.times(i as i64, s));
        points.push(p);
    }
    let mut fixed = 0;
    for (i, &p) in points[..121].iter().enumerate() {
        let mut q = p;
        let mut tr = None;
        for _ in 0..11 {
            tr = f.add(tr, q);
            q = f.pi(q);
        }
        assert_eq!(q, p);
        assert_eq!(f.pi(p), points[23 * i % 121]);
        assert_eq!(tr, points[11 * i % 121]);
        assert_eq!(f.pi(p) == p, i % 11 == 0);
        fixed += usize::from(f.pi(p) == p);
    }
    assert_eq!(fixed, 11);
    println!(
        "{}",
        json!({"a":f.a,"b":f.b,"order":order,"cofactor":cofactor,"index":index,"S":s,"eleven_S":points[11],"fixed":fixed,"checked":121})
    );
}
