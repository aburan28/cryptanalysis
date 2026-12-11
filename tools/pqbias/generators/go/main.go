// Generator for the Go standard library (crypto/mlkem, crypto/mldsa).
// Emits one JSON object per line: {source, alg, pk, priv, msg, sig} (hex).
// "priv" is the library's default private-key export: PKCS#8 where
// crypto/x509 supports the key type, otherwise the native Bytes() form.
package main

import (
	"crypto/mldsa"
	"crypto/mlkem"
	"crypto/rand"
	"crypto/x509"
	"encoding/hex"
	"encoding/json"
	"flag"
	"fmt"
	"os"
	"runtime"
)

type rec struct {
	Source string `json:"source"`
	Alg    string `json:"alg"`
	Pk     string `json:"pk"`
	Priv   string `json:"priv"`
	Msg    string `json:"msg,omitempty"`
	Sig    string `json:"sig,omitempty"`
}

func die(err error) {
	if err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
}

func export(key any, native []byte) []byte {
	if der, err := x509.MarshalPKCS8PrivateKey(key); err == nil {
		return der
	}
	return native
}

func main() {
	alg := flag.String("alg", "ML-KEM-768", "parameter set")
	n := flag.Int("n", 100, "number of keys")
	flag.Parse()
	source := "go-stdlib-" + runtime.Version()
	enc := json.NewEncoder(os.Stdout)
	for i := 0; i < *n; i++ {
		r := rec{Source: source, Alg: *alg}
		switch *alg {
		case "ML-KEM-768":
			dk, err := mlkem.GenerateKey768()
			die(err)
			r.Pk = hex.EncodeToString(dk.EncapsulationKey().Bytes())
			r.Priv = hex.EncodeToString(export(dk, dk.Bytes()))
		case "ML-KEM-1024":
			dk, err := mlkem.GenerateKey1024()
			die(err)
			r.Pk = hex.EncodeToString(dk.EncapsulationKey().Bytes())
			r.Priv = hex.EncodeToString(export(dk, dk.Bytes()))
		case "ML-DSA-44", "ML-DSA-65", "ML-DSA-87":
			p := map[string]mldsa.Parameters{
				"ML-DSA-44": mldsa.MLDSA44(), "ML-DSA-65": mldsa.MLDSA65(), "ML-DSA-87": mldsa.MLDSA87(),
			}[*alg]
			sk, err := mldsa.GenerateKey(p)
			die(err)
			msg := make([]byte, 32)
			rand.Read(msg)
			// Default signing path: Sign with nil options (hedged per FIPS 204).
			sig, err := sk.Sign(rand.Reader, msg, &mldsa.Options{})
			die(err)
			r.Pk = hex.EncodeToString(sk.PublicKey().Bytes())
			r.Priv = hex.EncodeToString(export(sk, sk.Bytes()))
			r.Msg = hex.EncodeToString(msg)
			r.Sig = hex.EncodeToString(sig)
		default:
			die(fmt.Errorf("unsupported alg %s", *alg))
		}
		die(enc.Encode(r))
	}
}
