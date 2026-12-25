# Generated from artifacts/p224_descended_quartic.json and
# artifacts/p224_jacobian_prerequisites.json.  Run with Sage, not CPython.
# A successful receipt qualifies arithmetic only; it does not construct pi.

import hashlib
import json
import platform
import sys

Fp = GF(26959946667150639794667015087019630673557916260026308143510066298881)
P2 = ProjectiveSpace(Fp, 2, names=("X", "Y", "Z"))
X, Y, Z = P2.gens()
F = Fp(1)*X^4 + Fp(4125740498905222226979527852321032948724687650253994173794289918150)*X^3*Y + Fp(1710945751490975587055129803251052201632728476860674548324660397912)*X^3*Z + Fp(4397609325665826811043210170048936510164239011430023556885725889345)*X^2*Y^2 + Fp(18488040474615195577215417244148329512856079582698758119102453778645)*X^2*Y*Z + Fp(15595736566798449334316014770932178930698725802035249086972188567835)*X^2*Z^2 + Fp(7818594255296894566294992172131942498062600248344910647308628226477)*X*Y^3 + Fp(3590376189749669651424556682327149105168157848385610464816044676698)*X*Y^2*Z + Fp(9075477206355480721534528702205171939424512829043956351876074452242)*X*Y*Z^2 + Fp(2136553969048946425706583461895193558057581807329126279116741838244)*X*Z^3 + Fp(4820844509965210903154656650018691395109768803919309923232483592888)*Y^4 + Fp(2606918536317247384401097258492456910336664868908690228525338871688)*Y^3*Z + Fp(2191122478227970367639344059218507829246517678805047955930149305147)*Y^2*Z^2 + Fp(4891274673068042537139598676961274321798020328245007740267703397722)*Y*Z^3 + Fp(16357462546507975892052026681520860983692116115217410288188390587272)*Z^4
C = Curve(F, P2)
assert C.is_smooth()
assert C.genus() == 3

P1 = C([0, 22787173778508524698301357359670643493480311217601617318077615795862, 1])
P2_contact = C([0, 13535062028274435351443631403241021304881425966529312421607570796382, 1])
b1 = P1.place()
b2 = P2_contact.place()
assert b1.degree() == 1 and b2.degree() == 1

# km_large requires an effective divisor of degree at least 2g+1 = 7.
D0 = 7*b1
assert D0.degree() == 7
J = C.jacobian(model="km_large", base_div=D0)
G = J.group()
zero = G.zero()
delta = G.point(b2 - b1)

# Exercise encoding, addition, negation, scalar multiplication, addflip, and
# conversion back to a divisor.  These are actual Jacobian group operations.
assert delta + zero == delta
assert delta + (-delta) == zero
assert 2*delta == delta + delta
assert delta.addflip(delta) == -(delta + delta)
assert G.point(delta.divisor()) == delta
assert 7*delta == delta + 2*delta + 4*delta

matrix_text = str(delta.defining_matrix())
receipt = {
    "format": "nist-p224-sage-khuri-makdisi-receipt-v1",
    "status": "arithmetic backend executed",
    "curve": "P-224 accepted descended plane quartic",
    "field_prime": str(Fp.order()),
    "genus": int(C.genus()),
    "model": "km_large",
    "base_divisor": "7*P1",
    "base_divisor_degree": int(D0.degree()),
    "encoded_fixture": "[P2-P1]",
    "defining_matrix_sha256": hashlib.sha256(matrix_text.encode()).hexdigest(),
    "checks": {
        "smooth": True,
        "zero": True,
        "negation": True,
        "addition": True,
        "scalar_multiplication": True,
        "addflip": True,
        "divisor_round_trip": True,
    },
    "sage_version": str(SAGE_VERSION),
    "python_version": platform.python_version(),
    "scope_boundary": {
        "qualified": "divisor encoding and Khuri-Makdisi group arithmetic on the accepted quartic",
        "not_qualified": "source point map, exceptional fibers, transpose correspondence, NIST-subgroup retraction, or timing",
    },
}

encoded = json.dumps(receipt, indent=2, sort_keys=True) + "\n"
if len(sys.argv) == 2:
    with open(sys.argv[1], "w", encoding="utf-8") as handle:
        handle.write(encoded)
elif len(sys.argv) == 1:
    print(encoded, end="")
else:
    raise SystemExit("usage: sage p224_jacobian_km.sage [receipt.json]")
