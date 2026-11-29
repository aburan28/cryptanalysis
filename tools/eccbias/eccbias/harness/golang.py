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
	"crypto/ecdh"
	"crypto/ecdsa"
	"crypto/ed25519"
	"crypto/elliptic"
	"crypto/rand"
	"crypto/sha256"
	"crypto/x509"
	"encoding/hex"
	"encoding/json"
	"fmt"
	"os"
	"strconv"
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
		case "X25519":
			k, err := ecdh.X25519().GenerateKey(rand.Reader)
			if err != nil { panic(err) }
			r.D = hex.EncodeToString(k.Bytes())
			r.Pub = hex.EncodeToString(k.PublicKey().Bytes())
			p8, _ := x509.MarshalPKCS8PrivateKey(k)
			r.Pkcs8 = hex.EncodeToString(p8)
		case "Ed25519":
			pub, priv, err := ed25519.GenerateKey(rand.Reader)
			if err != nil { panic(err) }
			r.D = hex.EncodeToString(priv.Seed())
			r.Pub = hex.EncodeToString(pub)
			p8, _ := x509.MarshalPKCS8PrivateKey(priv)
			r.Pkcs8 = hex.EncodeToString(p8)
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
			p8, _ := x509.MarshalPKCS8PrivateKey(k)
			r.Pkcs8 = hex.EncodeToString(p8)
			for _, m := range msgs {
				h := sha256.Sum256(m)
				sig, err := ecdsa.SignASN1(rand.Reader, k, h[:])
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

    def curves(self):
        return ['P-224', 'P-256', 'P-384', 'P-521', 'X25519', 'Ed25519']

    def generate(self, curve, count, sign=True):
        with tempfile.TemporaryDirectory(prefix='eccbias-go-') as tmp:
            src = os.path.join(tmp, 'main.go')
            with open(src, 'w') as f:
                f.write(_GO_SOURCE)
            msgs = [MESSAGES[m].hex() for m, _ in SIGN_PLAN] if sign else []
            env = dict(os.environ, GOFLAGS='-mod=mod', GO111MODULE='off', GOCACHE=os.path.join(tmp, 'cache'),
                       GOPATH=os.path.join(tmp, 'gopath'))
            proc = subprocess.run([self.binary, 'run', src, curve, str(count)] + msgs, check=True,
                                  capture_output=True, text=True, env=env)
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
