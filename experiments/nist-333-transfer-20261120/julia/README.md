# Exact Julia backend

The P-224 Tian systems use Julia 1.11.7 with the exact environment in
`Project.toml` and `Manifest.toml`:

- Julia 1.11.7 Linux x86-64 archive SHA-256:
  `aa5924114ecb89fd341e59aa898cd1882b3cb622ca4972582c1518eff5f68c05`
- `Project.toml` SHA-256:
  `5f7381836936ec7a3cfb3e293b589f257eeafe32a6bdf628f68ca1f2e197f6a5`
- `Manifest.toml` SHA-256:
  `241b3f08d754c0865c7686f7c3abaf88a66a4673d1d95ef413792c5d1e7cfda6`
- Nemo 0.57.2 and Groebner 0.10.12.

Instantiate the environment with:

```sh
julia --project=julia -e 'using Pkg; Pkg.instantiate()'
```

From this experiment directory, solve an emitted system and extract its
quotient-algebra roots with separate stdout and stderr transcripts:

```sh
julia --project=julia runs/p224-interpolation-20261207/r.jl \
  > runs/p224-interpolation-20261207/r.gb.log \
  2> runs/p224-interpolation-20261207/r.gb.stderr.log
julia --project=julia src/p224_basis_root_extract.jl \
  runs/p224-interpolation-20261207/r.basis.txt \
  > runs/p224-interpolation-20261207/r.roots.log \
  2> runs/p224-interpolation-20261207/r.roots.stderr.log
```

The basis and root transcripts are evidence only after the Python importer
replays their hashes, all eleven equations, descent, the good-function image,
and the destination Kummer image. Backend installation is not an experiment
result.
