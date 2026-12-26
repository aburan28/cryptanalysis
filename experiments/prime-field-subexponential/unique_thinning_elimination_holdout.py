#!/usr/bin/env python3
"""Frozen denser holdout for the unique-witness elimination control."""

import unique_thinning_elimination as control


control.K = 12
control.PROTOCOL = "unique_thinning_elimination_holdout_protocol.md"


if __name__ == "__main__":
    control.main()
