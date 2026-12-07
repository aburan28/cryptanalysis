"""Operating modes and per-algorithm mode guards (build spec section 2, 11).

Three modes:

* ``EXHAUSTIVE`` (E): full enumeration, Honda-Tate filter, brute-force
  ground-truth sweep and real attack benchmarks.  Default feasibility ceiling
  ``p <= 2**20`` (configurable).
* ``TARGETED``   (T): start from the given E, build transfers with small gluing
  degree via explicit parametrisations; L-polynomials from the construction,
  attack costs estimated from the constants fitted in exhaustive mode.  Any ``p``
  up to 1024 bits.
* ``ESTIMATE_ONLY`` (Est): a step infeasible at the given size is recorded with
  its reason and estimated cost -- never skipped silently.

Every algorithm declares the modes it supports.  A guard raises
``ModeError`` rather than running an algorithm outside its declared modes, and
rather than running an attack above exhaustive size (hard requirement, spec
section 2 and section 11).
"""

from __future__ import annotations

import enum
from dataclasses import dataclass
from typing import FrozenSet, Iterable


class Mode(enum.Enum):
    EXHAUSTIVE = "E"
    TARGETED = "T"
    ESTIMATE_ONLY = "Est"

    def __str__(self) -> str:  # pragma: no cover - trivial
        return self.value


# Default feasibility ceiling for exhaustive mode (configurable per-run).
DEFAULT_EXHAUSTIVE_MAX_P = 1 << 20


class ModeError(RuntimeError):
    """Raised when an algorithm is asked to run outside its declared modes."""


@dataclass(frozen=True)
class ModeSpec:
    """The modes an algorithm supports and its feasibility ceiling."""

    supported: FrozenSet[Mode]
    exhaustive_max_p: int = DEFAULT_EXHAUSTIVE_MAX_P

    @classmethod
    def of(cls, *modes: Mode, exhaustive_max_p: int = DEFAULT_EXHAUSTIVE_MAX_P) -> "ModeSpec":
        return cls(frozenset(modes), exhaustive_max_p)

    def supports(self, mode: Mode) -> bool:
        return mode in self.supported


def select_mode(p: int, requested: Mode | None, spec: ModeSpec) -> Mode:
    """Resolve the mode to run an algorithm in at prime size ``p``.

    If ``requested`` is given it must be supported; otherwise the most capable
    supported mode feasible at ``p`` is chosen:

    * E when ``p <= exhaustive_max_p`` and E is supported;
    * else T when supported;
    * else Est.
    """
    if requested is not None:
        if not spec.supports(requested):
            raise ModeError(
                f"requested mode {requested} not supported "
                f"(supported: {sorted(m.value for m in spec.supported)})"
            )
        if requested is Mode.EXHAUSTIVE and p > spec.exhaustive_max_p:
            raise ModeError(
                f"exhaustive mode refused: p has {p.bit_length()} bits > ceiling "
                f"{spec.exhaustive_max_p.bit_length()} bits (p <= {spec.exhaustive_max_p})"
            )
        return requested

    if spec.supports(Mode.EXHAUSTIVE) and p <= spec.exhaustive_max_p:
        return Mode.EXHAUSTIVE
    if spec.supports(Mode.TARGETED):
        return Mode.TARGETED
    if spec.supports(Mode.ESTIMATE_ONLY):
        return Mode.ESTIMATE_ONLY
    # Only E supported but p too large:
    raise ModeError(
        f"no feasible mode at {p.bit_length()}-bit p for this algorithm "
        f"(supported: {sorted(m.value for m in spec.supported)})"
    )


def guard_attack_size(p: int, exhaustive_max_p: int = DEFAULT_EXHAUSTIVE_MAX_P) -> None:
    """Hard guard: attacks never run above exhaustive size (spec section 2).

    Callers that would *run* an attack (not merely estimate it) must call this
    first; it raises when ``p`` exceeds the exhaustive ceiling.
    """
    if p > exhaustive_max_p:
        raise ModeError(
            f"attack refused above exhaustive size: p has {p.bit_length()} bits, "
            f"ceiling is {exhaustive_max_p} (~2^{exhaustive_max_p.bit_length()-1}). "
            "Report the estimate instead."
        )


def modes_str(modes: Iterable[Mode]) -> str:
    order = {Mode.EXHAUSTIVE: 0, Mode.TARGETED: 1, Mode.ESTIMATE_ONLY: 2}
    return "/".join(m.value for m in sorted(modes, key=lambda m: order[m]))
