"""Freeze fresh ordinary prime-order toy curves, querying FactorDB before primality use."""
import hashlib
import json
import random
import subprocess
import sys
from sage.all import EllipticCurve, GF

SEED = bytes.fromhex('a8c7964d28bf6e5a01c34d9821f03b77')
PS = [5003, 20011, 80021, 160001]


def stream(domain, p):
    h = hashlib.sha256(SEED + b'|' + domain.encode() + b'|' + str(p).encode()).digest()
    return random.Random(int.from_bytes(h, 'big'))


def factordb(n):
    raw = subprocess.check_output(['/usr/bin/curl', '-fsS', '--max-time', '15',
                                   f'https://factordb.com/api?query={n}'])
    d = json.loads(raw)
    if d['status'] == 'P' and int(d['id']) != n:
        raise ValueError((n, d))
    return {'fid': d['id'], 'status': d['status']}


def main():
    out = []
    for p in PS:
        prime_record = factordb(p)
        if prime_record['status'] != 'P':
            raise ValueError(('base field is not proven prime', p, prime_record))
        rng = stream('curve', p)
        for attempt in range(1, 301):
            a, b = rng.randrange(p), rng.randrange(p)
            if (4*a*a*a + 27*b*b) % p == 0:
                continue
            E = EllipticCurve(GF(p), [a, b])
            r = int(E.cardinality())
            rec = factordb(r)
            if rec['status'] == 'P' and r > 11:
                out.append({'p': p, 'a': a, 'b': b, 'r': r,
                            'attempt': attempt, 'p_fdb': prime_record, 'r_fdb': rec})
                break
        else:
            raise RuntimeError(('curve search exhausted', p))
    json.dump(out, sys.stdout, sort_keys=True, indent=2)
    print()


if __name__ == '__main__':
    main()
