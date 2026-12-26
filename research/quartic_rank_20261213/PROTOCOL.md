# P-256 one-sided sampling test, 2026-12-13

[pcc:unverified] PR #2759. Base #2758 at 98b418ca5. Before reading
tickets freeze seeds.json SHA-256
3a333da7f80032a4ee1bfa61669ec91f1e152e0ac633982d7a793c7f3e2404b4
and tape.bin SHA-256
a54b7646ca457f8b69f081eaf759aa12efc6660aca8953799f1508c738a122d4.
The master identifier binds the raw bytes rather than expanding a short
seed. Disjoint byte ranges give independent streams under the ideal
independent uniform byte assumption. No performance comparison.

Take the first valid point in each stream, excluding y equal to the
ordinate of Q = P2 of #2758. No retries after a point has been
selected. Abort on exhaustion, duplicate or collinear points, arithmetic
failure, or unresolved root splitting. Detect repeated stream blocks.
Check n times the sum of the three point differences relative to Q.
Use n+1 as a negative control, reporting an inconclusive control if the
class is zero. If the n check fails also test n³. Freeze
the bound 6n²/(p+1−6·2^128−8)³ on false acceptance under rank at most
two. This is a bound over hypothetical random tapes, not a deterministic
proof about this tape. Retain each selection counter and point.
Validate fiber tickets and noncollinear triple counts on the #2754
F5 a=3 and a=4 curves by brute force. No theta or map inputs.
