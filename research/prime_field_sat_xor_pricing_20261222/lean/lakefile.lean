import Lake
open Lake DSL

package sat_pricing_bound where
  leanOptions := #[]

@[default_target]
lean_lib SatPricingBound where
  roots := #[`SatPricingBound]
