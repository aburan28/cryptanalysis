# Cubic orbit residual batches on toy fields

Use the two public curves from the cubic seed study and new target streams.
Every torus arm uses identical columns and checked seed rows. Compare full
signed residual batches using one inversion over cubic orbits, a generic
paired-x inversion batch, and the ordinary signed addition batch. The
width-matched random control also uses paired-x batches. Use the same
C-library Pollard rho and BSGS references from the seed study.

| Field | Curve coefficient b (a = −3) | Group order | Generator | Torus subgroup orders |
| ---: | ---: | ---: | --- | --- |
| 8191 | 3 | 8221 | (1, 1) | 42, 90 |
| 131071 | 38 | 130639 | (1, 6) | 30, 102 |

For each field and order, time each complete cold solve twice per target
and charge the base, seed rows, pair table, residual plan, solve,
certificate checks and additional scalar check. Fix the pair chunk at
64, the target walk cap at 100,000 and the number of lanes at eight.
The C references use one thread and cap group operations at 1,000,000.
Use rotated order and reverse the second pass. Fixture selection and
public target generation are outside the timed call.

For diagnosis, scan another 64 public points per trial with all three
torus residual methods. Use prebuilt pair and orbit data, then time
the decomposition calls, including output and witness checks. Retain
the ordered points and their exact optional witnesses. This diagnostic
uses a separate stream and excludes setup. Its result is a scan-phase
speedup only.

Use 16 distinct nonzero scalars per panel and two panels per field, with
unique scalar selection across the two panels. The targets are shared
between subgroup orders. The study ID is `aux-residuals/v1` and master
seed is `a7e56d20fb810ff81dc524074bfa3e59` as bytes. Derive each seed
from the first eight bytes of SHA-256 over the master, one zero byte,
and ASCII `aux-residuals/v1/<p>/<scope>/<panel>/<trial>/<stream>`.
Interpret the digest prefix as big-endian. Scope is `all` for target
and rho and the decimal subgroup order for walk, random and scan. Use
SplitMix64 with rejection as in the source, share each walk seed across
the IC arms and clamp a zero rho seed to one. Timing launches repeat
the same inputs. The two panels, rather than launches, independently
sample targets.

The primary cell is p = 131071 and torus order 102. For every comparator,
pair by target and take the ratio of its two-call average to the
two-call orbit average. Require a median ratio over 1.10 and at least
12 wins among 16 targets, with no incomplete calls, in each of the
two panels in both launches. A cold success against IC also requires
a pass against the generic paired-x arm. A speedup over the
square-root alternatives requires a pass against the faster generic
reference. Apply the same threshold separately to the scan phase and
report the other cells descriptively. Retain every run and its replay
outcome.
