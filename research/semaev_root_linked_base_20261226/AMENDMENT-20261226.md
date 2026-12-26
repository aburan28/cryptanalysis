# Pre-ladder amendment: complete root-linked setup charging

Date: 2026-12-26, before any full-ladder admission.

Independent review found that the first smoke omitted root-membership hash/probe charges, score-increment
filter charges, and selection sorting/truncation filter charges. The construction now calls
`FactorBase::lookup_x` for every root membership test, charges every score increment, and charges actual
score/x comparator and truncation steps. The construction test requires positive hash, bucket-probe, and
filter totals.

The original smoke remains preserved as accounting-incomplete evidence and is ineligible for admission.
A fresh smoke version will be run after independent re-review. Ratios will be computed only from the new
charged smoke and subsequent ladder. No old result is promoted or overwritten.
