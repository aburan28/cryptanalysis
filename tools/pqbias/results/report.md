## ML-KEM-512

2500 keys from 5 sources: kyber-py-1.2.0, kyber-py-1.2.0-round3, openssl-3.6.5, openssl-4.1.0, rustcrypto-ml-kem0.3-ml-dsa0.1.

### public view

Sources fall into **1 group(s)** that can be told apart (chi-square, Bonferroni-corrected, alpha = 0.01):

- kyber-py-1.2.0 = kyber-py-1.2.0-round3 = openssl-3.6.5 = openssl-4.1.0 = rustcrypto-ml-kem0.3-ml-dsa0.1  
  no distinguishing feature

| batch size | source top-1 | group top-1 |
|---|---|---|
| 1 | 0.207 | n/a (one group) |
| 10 | 0.224 | n/a (one group) |
| 50 | 0.200 | n/a (one group) |

Chance for source top-1 is 0.200. Smallest corrected pairwise p-value: 0.522.

### private view

Sources fall into **3 group(s)** that can be told apart (chi-square, Bonferroni-corrected, alpha = 0.01):

- kyber-py-1.2.0 = kyber-py-1.2.0-round3  
  `deriv.seed=no-seed`, `priv.both_consistent=n/a`, `priv.container=raw`, `priv.dk_check=ok`, `priv.format=expanded`, `priv.p8=n/a`
- openssl-3.6.5 = openssl-4.1.0  
  `deriv.seed=fips`, `priv.both_consistent=True`, `priv.container=pkcs8`, `priv.dk_check=ok`, `priv.format=both`, `priv.p8=v0/params-absent/pub-0/attrs-0`
- rustcrypto-ml-kem0.3-ml-dsa0.1  
  `deriv.seed=fips`, `priv.both_consistent=n/a`, `priv.container=pkcs8`, `priv.dk_check=n/a`, `priv.format=seed`, `priv.p8=v0/params-absent/pub-0/attrs-0`

| batch size | source top-1 | group top-1 |
|---|---|---|
| 1 | 0.586 | 1.000 |
| 10 | 0.568 | 1.000 |
| 50 | 0.560 | 1.000 |

Chance for source top-1 is 0.200. Smallest corrected pairwise p-value: 3.98e-217.

### sanity checks

Chi-square p-value of public-seed (rho) bytes against uniform, per source:

- kyber-py-1.2.0: p = 0.935
- kyber-py-1.2.0-round3: p = 0.140
- openssl-3.6.5: p = 0.120
- openssl-4.1.0: p = 0.709
- rustcrypto-ml-kem0.3-ml-dsa0.1: p = 0.013

Random forest on raw public-key bytes, 5-fold CV source accuracy: 0.209 +- 0.023 (chance 0.200).

Population audit (duplicate keys, shared rho): 0 finding(s).

## ML-KEM-768

3500 keys from 7 sources: go-stdlib-go1.27.4, kyber-py-1.2.0, kyber-py-1.2.0-round3, openssl-3.6.5, openssl-4.1.0, pyca-cryptography-51.0.1, rustcrypto-ml-kem0.3-ml-dsa0.1.

### public view

Sources fall into **1 group(s)** that can be told apart (chi-square, Bonferroni-corrected, alpha = 0.01):

- go-stdlib-go1.27.4 = kyber-py-1.2.0 = kyber-py-1.2.0-round3 = openssl-3.6.5 = openssl-4.1.0 = pyca-cryptography-51.0.1 = rustcrypto-ml-kem0.3-ml-dsa0.1  
  no distinguishing feature

| batch size | source top-1 | group top-1 |
|---|---|---|
| 1 | 0.146 | n/a (one group) |
| 10 | 0.149 | n/a (one group) |
| 50 | 0.200 | n/a (one group) |

Chance for source top-1 is 0.143. Smallest corrected pairwise p-value: 0.0951.

### private view

Sources fall into **4 group(s)** that can be told apart (chi-square, Bonferroni-corrected, alpha = 0.01):

- go-stdlib-go1.27.4  
  `deriv.seed=fips`, `priv.both_consistent=n/a`, `priv.container=raw`, `priv.dk_check=n/a`, `priv.format=seed`, `priv.p8=n/a`
- kyber-py-1.2.0 = kyber-py-1.2.0-round3  
  `deriv.seed=no-seed`, `priv.both_consistent=n/a`, `priv.container=raw`, `priv.dk_check=ok`, `priv.format=expanded`, `priv.p8=n/a`
- openssl-3.6.5 = openssl-4.1.0  
  `deriv.seed=fips`, `priv.both_consistent=True`, `priv.container=pkcs8`, `priv.dk_check=ok`, `priv.format=both`, `priv.p8=v0/params-absent/pub-0/attrs-0`
- pyca-cryptography-51.0.1 = rustcrypto-ml-kem0.3-ml-dsa0.1  
  `deriv.seed=fips`, `priv.both_consistent=n/a`, `priv.container=pkcs8`, `priv.dk_check=n/a`, `priv.format=seed`, `priv.p8=v0/params-absent/pub-0/attrs-0`

| batch size | source top-1 | group top-1 |
|---|---|---|
| 1 | 0.575 | 1.000 |
| 10 | 0.560 | 1.000 |
| 50 | 0.543 | 1.000 |

Chance for source top-1 is 0.143. Smallest corrected pairwise p-value: 5.57e-217.

### sanity checks

Chi-square p-value of public-seed (rho) bytes against uniform, per source:

- go-stdlib-go1.27.4: p = 0.290
- kyber-py-1.2.0: p = 0.988
- kyber-py-1.2.0-round3: p = 0.904
- openssl-3.6.5: p = 0.570
- openssl-4.1.0: p = 0.976
- pyca-cryptography-51.0.1: p = 0.462
- rustcrypto-ml-kem0.3-ml-dsa0.1: p = 0.980

Random forest on raw public-key bytes, 5-fold CV source accuracy: 0.140 +- 0.011 (chance 0.143).

Population audit (duplicate keys, shared rho): 0 finding(s).

## ML-KEM-1024

3500 keys from 7 sources: go-stdlib-go1.27.4, kyber-py-1.2.0, kyber-py-1.2.0-round3, openssl-3.6.5, openssl-4.1.0, pyca-cryptography-51.0.1, rustcrypto-ml-kem0.3-ml-dsa0.1.

### public view

Sources fall into **1 group(s)** that can be told apart (chi-square, Bonferroni-corrected, alpha = 0.01):

- go-stdlib-go1.27.4 = kyber-py-1.2.0 = kyber-py-1.2.0-round3 = openssl-3.6.5 = openssl-4.1.0 = pyca-cryptography-51.0.1 = rustcrypto-ml-kem0.3-ml-dsa0.1  
  no distinguishing feature

| batch size | source top-1 | group top-1 |
|---|---|---|
| 1 | 0.135 | n/a (one group) |
| 10 | 0.114 | n/a (one group) |
| 50 | 0.143 | n/a (one group) |

Chance for source top-1 is 0.143. Smallest corrected pairwise p-value: 1.

### private view

Sources fall into **4 group(s)** that can be told apart (chi-square, Bonferroni-corrected, alpha = 0.01):

- go-stdlib-go1.27.4  
  `deriv.seed=fips`, `priv.both_consistent=n/a`, `priv.container=raw`, `priv.dk_check=n/a`, `priv.format=seed`, `priv.p8=n/a`
- kyber-py-1.2.0 = kyber-py-1.2.0-round3  
  `deriv.seed=no-seed`, `priv.both_consistent=n/a`, `priv.container=raw`, `priv.dk_check=ok`, `priv.format=expanded`, `priv.p8=n/a`
- openssl-3.6.5 = openssl-4.1.0  
  `deriv.seed=fips`, `priv.both_consistent=True`, `priv.container=pkcs8`, `priv.dk_check=ok`, `priv.format=both`, `priv.p8=v0/params-absent/pub-0/attrs-0`
- pyca-cryptography-51.0.1 = rustcrypto-ml-kem0.3-ml-dsa0.1  
  `deriv.seed=fips`, `priv.both_consistent=n/a`, `priv.container=pkcs8`, `priv.dk_check=n/a`, `priv.format=seed`, `priv.p8=v0/params-absent/pub-0/attrs-0`

| batch size | source top-1 | group top-1 |
|---|---|---|
| 1 | 0.575 | 1.000 |
| 10 | 0.560 | 1.000 |
| 50 | 0.543 | 1.000 |

Chance for source top-1 is 0.143. Smallest corrected pairwise p-value: 5.57e-217.

### sanity checks

Chi-square p-value of public-seed (rho) bytes against uniform, per source:

- go-stdlib-go1.27.4: p = 0.129
- kyber-py-1.2.0: p = 0.753
- kyber-py-1.2.0-round3: p = 0.750
- openssl-3.6.5: p = 0.098
- openssl-4.1.0: p = 0.377
- pyca-cryptography-51.0.1: p = 0.353
- rustcrypto-ml-kem0.3-ml-dsa0.1: p = 0.970

Random forest on raw public-key bytes, 5-fold CV source accuracy: 0.140 +- 0.015 (chance 0.143).

Population audit (duplicate keys, shared rho): 0 finding(s).

## ML-DSA-44

3500 keys from 7 sources: dilithium-py-1.5.1, dilithium-py-1.5.1-round3, go-stdlib-go1.27.4, openssl-3.6.5, openssl-4.1.0, pyca-cryptography-51.0.1, rustcrypto-ml-kem0.3-ml-dsa0.1.

### public view

Sources fall into **2 group(s)** that can be told apart (chi-square, Bonferroni-corrected, alpha = 0.01):

- dilithium-py-1.5.1 = go-stdlib-go1.27.4 = openssl-3.6.5 = openssl-4.1.0 = pyca-cryptography-51.0.1 = rustcrypto-ml-kem0.3-ml-dsa0.1  
  `sig.verify=fips204-pure-emptyctx`
- dilithium-py-1.5.1-round3  
  `sig.verify=round3`

| batch size | source top-1 | group top-1 |
|---|---|---|
| 1 | 0.289 | 1.000 |
| 10 | 0.309 | 1.000 |
| 50 | 0.343 | 1.000 |

Chance for source top-1 is 0.143. Smallest corrected pairwise p-value: 2.79e-216.

### private view

Sources fall into **5 group(s)** that can be told apart (chi-square, Bonferroni-corrected, alpha = 0.01):

- dilithium-py-1.5.1  
  `deriv.seed=no-seed`, `priv.both_consistent=n/a`, `priv.container=raw`, `priv.format=expanded`, `priv.p8=n/a`, `sign.mode=randomized`
- dilithium-py-1.5.1-round3  
  `deriv.seed=no-seed`, `priv.both_consistent=n/a`, `priv.container=raw`, `priv.format=r3-expanded`, `priv.p8=n/a`, `sign.mode=round3-deterministic`
- go-stdlib-go1.27.4 = pyca-cryptography-51.0.1  
  `deriv.seed=fips`, `priv.both_consistent=n/a`, `priv.container=pkcs8`, `priv.format=seed`, `priv.p8=v0/params-absent/pub-0/attrs-0`, `sign.mode=randomized`
- openssl-3.6.5 = openssl-4.1.0  
  `deriv.seed=fips`, `priv.both_consistent=True`, `priv.container=pkcs8`, `priv.format=both`, `priv.p8=v0/params-absent/pub-0/attrs-0`, `sign.mode=randomized`
- rustcrypto-ml-kem0.3-ml-dsa0.1  
  `deriv.seed=fips`, `priv.both_consistent=n/a`, `priv.container=pkcs8`, `priv.format=seed`, `priv.p8=v0/params-absent/pub-0/attrs-0`, `sign.mode=deterministic`

| batch size | source top-1 | group top-1 |
|---|---|---|
| 1 | 0.724 | 1.000 |
| 10 | 0.749 | 1.000 |
| 50 | 0.743 | 1.000 |

Chance for source top-1 is 0.143. Smallest corrected pairwise p-value: 2.79e-217.

### sanity checks

Chi-square p-value of public-seed (rho) bytes against uniform, per source:

- dilithium-py-1.5.1: p = 0.277
- dilithium-py-1.5.1-round3: p = 0.673
- go-stdlib-go1.27.4: p = 0.653
- openssl-3.6.5: p = 0.070
- openssl-4.1.0: p = 0.985
- pyca-cryptography-51.0.1: p = 0.979
- rustcrypto-ml-kem0.3-ml-dsa0.1: p = 0.209

Random forest on raw public-key bytes, 5-fold CV source accuracy: 0.144 +- 0.019 (chance 0.143).

Population audit (duplicate keys, shared rho): 0 finding(s).

## ML-DSA-65

3500 keys from 7 sources: dilithium-py-1.5.1, dilithium-py-1.5.1-round3, go-stdlib-go1.27.4, openssl-3.6.5, openssl-4.1.0, pyca-cryptography-51.0.1, rustcrypto-ml-kem0.3-ml-dsa0.1.

### public view

Sources fall into **2 group(s)** that can be told apart (chi-square, Bonferroni-corrected, alpha = 0.01):

- dilithium-py-1.5.1 = go-stdlib-go1.27.4 = openssl-3.6.5 = openssl-4.1.0 = pyca-cryptography-51.0.1 = rustcrypto-ml-kem0.3-ml-dsa0.1  
  `sig.len=fips204`, `sig.verify=fips204-pure-emptyctx`
- dilithium-py-1.5.1-round3  
  `sig.len=round3`, `sig.verify=round3`

| batch size | source top-1 | group top-1 |
|---|---|---|
| 1 | 0.277 | 1.000 |
| 10 | 0.234 | 1.000 |
| 50 | 0.143 | 1.000 |

Chance for source top-1 is 0.143. Smallest corrected pairwise p-value: 3.07e-216.

### private view

Sources fall into **5 group(s)** that can be told apart (chi-square, Bonferroni-corrected, alpha = 0.01):

- dilithium-py-1.5.1  
  `deriv.seed=no-seed`, `priv.both_consistent=n/a`, `priv.container=raw`, `priv.format=expanded`, `priv.p8=n/a`, `sign.mode=randomized`
- dilithium-py-1.5.1-round3  
  `deriv.seed=no-seed`, `priv.both_consistent=n/a`, `priv.container=raw`, `priv.format=r3-expanded`, `priv.p8=n/a`, `sign.mode=round3-deterministic`
- go-stdlib-go1.27.4 = pyca-cryptography-51.0.1  
  `deriv.seed=fips`, `priv.both_consistent=n/a`, `priv.container=pkcs8`, `priv.format=seed`, `priv.p8=v0/params-absent/pub-0/attrs-0`, `sign.mode=randomized`
- openssl-3.6.5 = openssl-4.1.0  
  `deriv.seed=fips`, `priv.both_consistent=True`, `priv.container=pkcs8`, `priv.format=both`, `priv.p8=v0/params-absent/pub-0/attrs-0`, `sign.mode=randomized`
- rustcrypto-ml-kem0.3-ml-dsa0.1  
  `deriv.seed=fips`, `priv.both_consistent=n/a`, `priv.container=pkcs8`, `priv.format=seed`, `priv.p8=v0/params-absent/pub-0/attrs-0`, `sign.mode=deterministic`

| batch size | source top-1 | group top-1 |
|---|---|---|
| 1 | 0.724 | 1.000 |
| 10 | 0.749 | 1.000 |
| 50 | 0.743 | 1.000 |

Chance for source top-1 is 0.143. Smallest corrected pairwise p-value: 2.79e-217.

### sanity checks

Chi-square p-value of public-seed (rho) bytes against uniform, per source:

- dilithium-py-1.5.1: p = 0.072
- dilithium-py-1.5.1-round3: p = 0.859
- go-stdlib-go1.27.4: p = 0.616
- openssl-3.6.5: p = 0.869
- openssl-4.1.0: p = 0.886
- pyca-cryptography-51.0.1: p = 0.447
- rustcrypto-ml-kem0.3-ml-dsa0.1: p = 0.845

Random forest on raw public-key bytes, 5-fold CV source accuracy: 0.139 +- 0.016 (chance 0.143).

Population audit (duplicate keys, shared rho): 0 finding(s).

## ML-DSA-87

3500 keys from 7 sources: dilithium-py-1.5.1, dilithium-py-1.5.1-round3, go-stdlib-go1.27.4, openssl-3.6.5, openssl-4.1.0, pyca-cryptography-51.0.1, rustcrypto-ml-kem0.3-ml-dsa0.1.

### public view

Sources fall into **2 group(s)** that can be told apart (chi-square, Bonferroni-corrected, alpha = 0.01):

- dilithium-py-1.5.1 = go-stdlib-go1.27.4 = openssl-3.6.5 = openssl-4.1.0 = pyca-cryptography-51.0.1 = rustcrypto-ml-kem0.3-ml-dsa0.1  
  `sig.len=fips204`, `sig.verify=fips204-pure-emptyctx`
- dilithium-py-1.5.1-round3  
  `sig.len=round3`, `sig.verify=round3`

| batch size | source top-1 | group top-1 |
|---|---|---|
| 1 | 0.286 | 1.000 |
| 10 | 0.297 | 1.000 |
| 50 | 0.286 | 1.000 |

Chance for source top-1 is 0.143. Smallest corrected pairwise p-value: 3.07e-216.

### private view

Sources fall into **5 group(s)** that can be told apart (chi-square, Bonferroni-corrected, alpha = 0.01):

- dilithium-py-1.5.1  
  `deriv.seed=no-seed`, `priv.both_consistent=n/a`, `priv.container=raw`, `priv.format=expanded`, `priv.p8=n/a`, `sign.mode=randomized`
- dilithium-py-1.5.1-round3  
  `deriv.seed=no-seed`, `priv.both_consistent=n/a`, `priv.container=raw`, `priv.format=r3-expanded`, `priv.p8=n/a`, `sign.mode=round3-deterministic`
- go-stdlib-go1.27.4 = pyca-cryptography-51.0.1  
  `deriv.seed=fips`, `priv.both_consistent=n/a`, `priv.container=pkcs8`, `priv.format=seed`, `priv.p8=v0/params-absent/pub-0/attrs-0`, `sign.mode=randomized`
- openssl-3.6.5 = openssl-4.1.0  
  `deriv.seed=fips`, `priv.both_consistent=True`, `priv.container=pkcs8`, `priv.format=both`, `priv.p8=v0/params-absent/pub-0/attrs-0`, `sign.mode=randomized`
- rustcrypto-ml-kem0.3-ml-dsa0.1  
  `deriv.seed=fips`, `priv.both_consistent=n/a`, `priv.container=pkcs8`, `priv.format=seed`, `priv.p8=v0/params-absent/pub-0/attrs-0`, `sign.mode=deterministic`

| batch size | source top-1 | group top-1 |
|---|---|---|
| 1 | 0.724 | 1.000 |
| 10 | 0.749 | 1.000 |
| 50 | 0.743 | 1.000 |

Chance for source top-1 is 0.143. Smallest corrected pairwise p-value: 2.79e-217.

### sanity checks

Chi-square p-value of public-seed (rho) bytes against uniform, per source:

- dilithium-py-1.5.1: p = 0.036
- dilithium-py-1.5.1-round3: p = 0.035
- go-stdlib-go1.27.4: p = 0.352
- openssl-3.6.5: p = 0.686
- openssl-4.1.0: p = 0.466
- pyca-cryptography-51.0.1: p = 0.580
- rustcrypto-ml-kem0.3-ml-dsa0.1: p = 0.859

Random forest on raw public-key bytes, 5-fold CV source accuracy: 0.142 +- 0.014 (chance 0.143).

Population audit (duplicate keys, shared rho): 0 finding(s).
