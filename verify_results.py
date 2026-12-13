"""Independent checks on the saved scientific tables. Run after all."""

import sys
import json
from pathlib import Path
import numpy as np
import pandas as pd

out = Path(sys.argv[1] if len(sys.argv) > 1 else "results/full")
manifest = json.loads((out / "manifest.json").read_text())
cfg = manifest["config"]
total = 0
for m in ("oseen", "blake"):
    for family in ("spacing", "axes", "planar"):
        d = out / (m + "_" + family)
        a = pd.read_csv(d / "proposals.csv")
        assert len(a) == cfg["chains"] * (cfg["iterations"] + 1), d
        assert (a.groupby("chain").best.diff().dropna() <= 1e-12).all(), d
        r = pd.read_csv(d / "validation_raw.csv")
        assert len(r) == cfg["chains"] * cfg["validation_repeats"], d
        ok = r[r.valid == 1]
        if len(ok):
            np.testing.assert_allclose(
                ok.loss, (1 - ok.f_R) ** 2 + ok.r_R**2, atol=1e-12
            )
        picks = json.loads((d / "finalists.json").read_text())
        print(d.name, len(picks), "finalists")
        for p in picks:
            device = d / ("rank" + str(p["rank"]))
            for stage in (
                "maps",
                "noise",
                "mechanism",
                "disorder",
                "steps",
                "messages",
            ):
                assert (device / (stage + ".done")).exists(), (device, stage)
            bits = pd.read_csv(device / "bits.csv")
            assert len(bits) == 2 * cfg["words"] * cfg["bits"] * len(
                cfg["message_noise"]
            ) * len(cfg["half_cycles"])
            assert (bits.groupby(["word", "bit"]).sent.nunique() == 1).all()
            assert (bits.error == (bits.sent != bits.decoded)).all()
            idx = ["N", "half", "word"]
            words = bits.groupby(idx + ["direction"]).error.mean().unstack()
            saved = pd.read_csv(device / "words.csv").set_index(idx).sort_index()
            np.testing.assert_allclose(words.r - words.f, saved.D, atol=1e-12)
            paired = pd.read_csv(device / "paired.csv").set_index(idx[:2]).sort_index()
            np.testing.assert_allclose(
                saved.D.groupby(level=[0, 1]).mean(), paired["mean"], atol=1e-12
            )
            total += 1
if total:
    assert len(pd.read_csv(out / "comparison/devices.csv")) == total
print(
    manifest["profile"],
    "checks passed for",
    total,
    "devices. Check physical validity separately.",
)
