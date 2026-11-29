"""Go standard library generator: crypto/ecdsa (P-224/256/384/521), crypto/ecdh X25519, crypto/ed25519.

A small Go program is compiled once per run with `go run` (standard library only, no module
downloads) and prints one JSON record per key: the scalar as Go stores it, the SEC1 and PKCS#8
encodings (x509.MarshalECPrivateKey / MarshalPKCS8PrivateKey) and ecdsa.SignASN1 signatures over the
harness messages. Go >= 1.20 draws scalars by rejection sampling; its nonces are hedged
(random bytes mixed with the private key and the message, so repeated signatures differ).
"""

import json
import os
import shutil
import subprocess
import tempfile

from eccbias.core import der
from eccbias.core.key import ECKey
from eccbias.harness import Generator, SIGN_PLAN, MESSAGES, digest

_GO_SOURCE = r'''
package main

import (
	//ECDH// "crypto/ecdh"
	"crypto/ecdsa"
	//ED25519// "crypto/ed25519"
	"crypto/elliptic"
	"crypto/rand"
	"crypto/sha256"
	"crypto/x509"
	"encoding/hex"
	"encoding/json"
	"fmt"
	"os"
	"strconv"
	//OLDSIG// "encoding/asn1"
	//OLDSIG// "math/big"
)

type rec struct {
	D     string   `json:"d"`
	X     string   `json:"x,omitempty"`
	Y     string   `json:"y,omitempty"`
	Pub   string   `json:"pub,omitempty"`
	Sec1  string   `json:"sec1,omitempty"`
	Pkcs8 string   `json:"pkcs8,omitempty"`
	Sigs  []string `json:"sigs,omitempty"`
}

func main() {
	curve := os.Args[1]
	count, _ := strconv.Atoi(os.Args[2])
	msgs := [][]byte{}
	for _, h := range os.Args[3:] {
		b, _ := hex.DecodeString(h)
		msgs = append(msgs, b)
	}
	enc := json.NewEncoder(os.Stdout)
	for i := 0; i < count; i++ {
		var r rec
		switch curve {
		//ECDH// case "X25519":
		//ECDH// 	k, err := ecdh.X25519().GenerateKey(rand.Reader)
		//ECDH// 	if err != nil { panic(err) }
		//ECDH// 	r.D = hex.EncodeToString(k.Bytes())
		//ECDH// 	r.Pub = hex.EncodeToString(k.PublicKey().Bytes())
		//ECDH// 	p8, _ := x509.MarshalPKCS8PrivateKey(k)
		//ECDH// 	r.Pkcs8 = hex.EncodeToString(p8)
		//ED25519// case "Ed25519":
		//ED25519// 	pub, priv, err := ed25519.GenerateKey(rand.Reader)
		//ED25519// 	if err != nil { panic(err) }
		//ED25519// 	r.D = hex.EncodeToString(priv.Seed())
		//ED25519// 	r.Pub = hex.EncodeToString(pub)
		//ED25519// 	p8, _ := x509.MarshalPKCS8PrivateKey(priv)
		//ED25519// 	r.Pkcs8 = hex.EncodeToString(p8)
		default:
			var c elliptic.Curve
			switch curve {
			case "P-224": c = elliptic.P224()
			case "P-256": c = elliptic.P256()
			case "P-384": c = elliptic.P384()
			case "P-521": c = elliptic.P521()
			default: panic("curve")
			}
			k, err := ecdsa.GenerateKey(c, rand.Reader)
			if err != nil { panic(err) }
			r.D = k.D.Text(16)
			r.X = k.X.Text(16)
			r.Y = k.Y.Text(16)
			s1, _ := x509.MarshalECPrivateKey(k)
			r.Sec1 = hex.EncodeToString(s1)
			//PKCS8// p8, _ := x509.MarshalPKCS8PrivateKey(k)
			//PKCS8// r.Pkcs8 = hex.EncodeToString(p8)
			for _, m := range msgs {
				h := sha256.Sum256(m)
				//NEWSIG// sig, err := ecdsa.SignASN1(rand.Reader, k, h[:])
				//OLDSIG// rr, ss, err := ecdsa.Sign(rand.Reader, k, h[:])
				//OLDSIG// var sig []byte
				//OLDSIG// if err == nil { sig, err = asn1.Marshal(struct{ R, S *big.Int }{rr, ss}) }
				if err != nil { panic(err) }
				r.Sigs = append(r.Sigs, hex.EncodeToString(sig))
			}
		}
		if err := enc.Encode(&r); err != nil { panic(err) }
	}
	_ = fmt.Sprintf
}
'''


class Go(Generator):

    library = 'Go'

    def __init__(self, name, **options):
        super().__init__(name, **options)
        self.binary = options.get('binary', shutil.which('go') or 'go')

    def version(self):
        out = subprocess.run([self.binary, 'version'], check=True, capture_output=True, text=True).stdout
        return out.split()[2].lstrip('go')

    def version_tuple(self):
        parts = self.version().split('.')
        return tuple(int(''.join(ch for ch in p if ch.isdigit()) or 0) for p in parts[:2])

    def curves(self):
        v = self.version_tuple()
        out = ['P-224', 'P-256', 'P-384', 'P-521']
        if v >= (1, 20):
            out.append('X25519')   # crypto/ecdh
        if v >= (1, 13):
            out.append('Ed25519')  # crypto/ed25519 in the standard library
        return out

    def go_source(self):
        """Specialise the program for the installed Go: crypto/ecdh needs 1.20, crypto/ed25519 1.13,
        ecdsa.SignASN1 1.15 (older Go signs with ecdsa.Sign and DER-encodes r, s itself), MarshalPKCS8PrivateKey 1.10."""
        v = self.version_tuple()
        text = _GO_SOURCE
        for marker, keep in (('//ECDH// ', v >= (1, 20)), ('//ED25519// ', v >= (1, 13)),
                             ('//NEWSIG// ', v >= (1, 15)), ('//OLDSIG// ', v < (1, 15)),
                             ('//PKCS8// ', v >= (1, 10))):
            lines = []
            for line in text.splitlines():
                stripped = line.lstrip('\t ')
                if stripped.startswith(marker):
                    if keep:
                        lines.append(line.replace(marker, '', 1))
                else:
                    lines.append(line)
            text = '\n'.join(lines) + '\n'
        return text

    def generate(self, curve, count, sign=True):
        with tempfile.TemporaryDirectory(prefix='eccbias-go-') as tmp:
            src = os.path.join(tmp, 'main.go')
            with open(src, 'w') as f:
                f.write(self.go_source())
            msgs = [MESSAGES[m].hex() for m, _ in SIGN_PLAN] if sign else []
            # a standard-library-only program: GOPATH mode, no module flags (GOFLAGS=-mod=mod needs Go 1.14,
            # and Go before 1.11 has no modules at all)
            env = dict(os.environ, GO111MODULE='off', GOCACHE=os.path.join(tmp, 'cache'),
                       GOPATH=os.path.join(tmp, 'gopath'))
            env.pop('GOFLAGS', None)
            proc = subprocess.run([self.binary, 'run', src, curve, str(count)] + msgs, capture_output=True, text=True,
                                  env=env)
            if proc.returncode != 0:
                raise RuntimeError('go run failed ({}): {}'.format(self.version(), proc.stderr.strip()[-2000:]))
            for i, line in enumerate(proc.stdout.splitlines()):
                r = json.loads(line)
                key = ECKey(curve=curve, id=i)
                pkcs8 = bytes.fromhex(r['pkcs8']) if r.get('pkcs8') else None
                if curve in ('X25519', 'Ed25519'):
                    key['d'] = int.from_bytes(bytes.fromhex(r['d']), 'little')
                    key['pub'] = bytes.fromhex(r['pub'])
                    key['enc'] = der.describe_private_key(pkcs8) if pkcs8 else {'container': 'raw'}
                else:
                    key['d'] = int(r['d'], 16)
                    key['x'] = int(r['x'], 16)
                    key['y'] = int(r['y'], 16)
                    enc = der.describe_private_key(bytes.fromhex(r['sec1']))
                    enc['pkcs8'] = der.describe_private_key(pkcs8) if pkcs8 else None
                    key['enc'] = enc
                    for (msg_id, _), sig in zip(SIGN_PLAN, r.get('sigs', [])):
                        key.add_signature(bytes.fromhex(sig), digest(msg_id), 'sha256', msg_id=msg_id)
                yield key
