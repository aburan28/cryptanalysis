import Lake
open Lake DSL

package fp6_jv_walk where
  -- zero external dependencies; core Lean 4 only

@[default_target]
lean_lib Fp6JvWalk where
  roots := #[`Fp6JvWalk]
