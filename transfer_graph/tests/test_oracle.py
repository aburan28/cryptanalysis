"""A27: LMFDB oracle degrades gracefully when no dataset is configured."""

from transfer_graph import oracle


def test_oracle_unavailable_is_honest(monkeypatch):
    monkeypatch.delenv("TRANSFER_GRAPH_LMFDB_DATASET_DIR", raising=False)
    res = oracle.av_fq_classes(101, 2)
    assert res.available is False
    assert res.source == "none"
    assert "LMFDB" in res.note or "local" in res.note


def test_jacobian_lookup_matches_poly():
    recs = [
        {"poly": [10201, -1515, 148, -15, 1], "has_jacobian": True},
        {"poly": [10201, 0, 0, 0, 1], "has_jacobian": False},
    ]
    assert oracle.jacobian_existence_from_records(recs, [10201, -1515, 148, -15, 1]) is True
    assert oracle.jacobian_existence_from_records(recs, [10201, 0, 0, 0, 1]) is False
    assert oracle.jacobian_existence_from_records(recs, [1, 2, 3]) is None
