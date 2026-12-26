"""Audit public benchmark JSON only. No external dependencies or network access."""

import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read(f):
    return json.loads(f.read_bytes())


def pencil():
    data = read(
        ROOT.parent / "prime_field_m3_pencil_ratchet_20261213/results-summary.json"
    )
    panels = data["track_4_coordinate_only_dlp_ratchet"]["panels"]
    out = []
    for c in panels:
        arms = {a["arm"]: a for a in c["arms"]}
        rho = arms["matched-negation-pollard-rho"]
        m2 = arms["ic-ratchet-m2-sublinear-setup"]
        for arm, a in arms.items():
            assert c["targets"] == a["targets"] == a["exact_recoveries"]
            fields = a["mean_charged_field_ops"]
            group = a["mean_group_steps_gae"]
            rf = fields / rho["mean_charged_field_ops"]
            rg = group / rho["mean_group_steps_gae"]
            assert math.isclose(
                group / math.sqrt(c["order"]), a["mean_s_group_over_sqrt_r"]
            )
            assert math.isclose(rg, a["ratio_s_vs_matched_rho"])
            assert math.isclose(rf, a["ratio_field_ops_vs_matched_rho"])
            out.append(
                {
                    "p": c["p"],
                    "targets": c["targets"],
                    "arm": arm,
                    "mean_group": group,
                    "mean_field": fields,
                    "mean_trials": a["mean_trials"],
                    "group_vs_rho": rg,
                    "field_vs_rho": rf,
                    "field_vs_m2": fields / m2["mean_charged_field_ops"],
                    "min_field": a["spread_field_ops"][0],
                    "max_field": a["spread_field_ops"][1],
                    "min_field_over_max_rho": a["spread_field_ops"][0]
                    / rho["spread_field_ops"][1],
                }
            )
    assert len(out) == 14
    for row in out:
        print(row)


if __name__ == "__main__":
    pencil()
