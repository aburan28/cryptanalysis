import Lake
open Lake DSL

package «large_prime_cycle» where
  leanOptions := #[
    ⟨`autoImplicit, false⟩
  ]

@[default_target]
lean_lib «LargePrimeCycle» where
  srcDir := "."
