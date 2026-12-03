"""Section 2/11: operating modes and hard guards are enforced in code."""

import pytest

from transfer_graph.modes import (
    Mode,
    ModeError,
    ModeSpec,
    guard_attack_size,
    select_mode,
)


def test_exhaustive_refused_above_ceiling():
    spec = ModeSpec.of(Mode.EXHAUSTIVE, exhaustive_max_p=1 << 20)
    # small p -> exhaustive chosen
    assert select_mode(1000, None, spec) is Mode.EXHAUSTIVE
    # large p, only E supported -> no feasible mode
    with pytest.raises(ModeError):
        select_mode(2 ** 256, None, spec)
    # explicitly requesting E above ceiling is refused
    with pytest.raises(ModeError):
        select_mode(2 ** 256, Mode.EXHAUSTIVE, spec)


def test_targeted_chosen_at_large_p():
    spec = ModeSpec.of(Mode.EXHAUSTIVE, Mode.TARGETED)
    assert select_mode(2 ** 256, None, spec) is Mode.TARGETED


def test_requested_mode_must_be_supported():
    spec = ModeSpec.of(Mode.TARGETED, Mode.ESTIMATE_ONLY)
    with pytest.raises(ModeError):
        select_mode(997, Mode.EXHAUSTIVE, spec)


def test_attack_size_guard():
    guard_attack_size(1000, 1 << 20)          # fine
    with pytest.raises(ModeError):
        guard_attack_size(2 ** 64, 1 << 20)   # attacks never run above exhaustive size
