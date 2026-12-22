# Dated selector import correction

At `2026-12-22 19:42:05 UTC`, the first frozen selector launch exited `1` after `0.038 s`, before any FactorDB group-order query, field operation, curve choice or factor-base outcome. Its file name `select.py` shadowed Python's standard-library `select` module when `subprocess` imported `selectors`, causing `AttributeError: module 'select' has no attribute 'select'`. The first benchmark record remains invalid and the failure metadata is retained. [pcc:unverified]

The only source correction is renaming `select.py` to `select_fibers.py`; its contents and the frozen selection algorithm are unchanged. The corrected launch receives a new benchmark record. No candidate outcome or holdout input was seen before the rename. [pcc:unverified]
