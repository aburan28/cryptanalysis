"""Coverage table integrity: statuses, modes, and the 'no done without a test' rule."""

from transfer_graph import registry
from transfer_graph.modes import Mode


def test_forty_algorithms():
    codes = [a.code for a in registry.REGISTRY]
    assert codes == [f"A{i}" for i in range(1, 41)]


def test_implemented_requires_a_test():
    for a in registry.REGISTRY:
        if a.status == registry.IMPLEMENTED:
            assert a.tests and a.tests != "-", f"{a.code} marked implemented+tested without a test"


def test_modes_nonempty_and_valid():
    for a in registry.REGISTRY:
        assert a.modes, f"{a.code} declares no modes"
        for m in a.modes:
            assert isinstance(m, Mode)


def test_markdown_table_has_all_rows():
    md = registry.markdown_table()
    for a in registry.REGISTRY:
        assert a.code in md
