#!/usr/bin/env python3
import argparse, sys, fcntl, tarfile, hashlib, shutil
from pathlib import Path
from core import model as b
from core.model import C, save, json, np, pd, batches
from experiments import maps
from optimisation import search as opt

stages = [
    "benchmark",
    "calibrate",
    "search",
    "trends",
    "validate",
    "maps",
    "mechanism",
    "noise",
    "disorder",
    "steps",
    "messages",
    "plots",
    "report",
    "pack",
]


def main():
    p = argparse.ArgumentParser(description="Six matched diode campaigns")
    p.add_argument("stage", choices=stages + ["all", "status", "test"])
    p.add_argument("--smoke", action="store_true")
    p.add_argument("--config", default="config.json")
    p.add_argument("--out")
    p.add_argument("--workers", type=int)
    p.add_argument("--batch", choices=batches)
    args = p.parse_args()
    cfg = json.loads(Path(args.config).read_text())
    if args.smoke:
        small = json.loads(Path("smoke.json").read_text())
        cfg["physics"].update(small.pop("physics"))
        cfg.update(small)
    if args.stage == "test":
        import unittest

        b.init(cfg, "unused")
        sys.exit(
            not unittest.TextTestRunner(verbosity=2)
            .run(unittest.defaultTestLoader.discover("tests"))
            .wasSuccessful()
        )
    out = Path(
        args.out or ("results/smoke" if args.smoke else "results/full")
    ).resolve()
    selected = [args.batch] if args.batch else batches
    if args.stage == "status":
        for batch in selected:
            d = out / batch
            logs = list(d.glob("chain_*.jsonl"))
            print(
                batch,
                len(logs),
                "chains",
                sum(sum(1 for _ in f.open()) for f in logs),
                "journal rows",
                [f.name for f in d.glob("*.done")],
                len(list(d.glob("rank*/*.done"))),
                "analysis markers",
            )
        return
    out.mkdir(parents=True, exist_ok=True)
    lock = (out / ".lock").open("w")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    sources = [Path("campaign.py"), Path("core/engine.cpp")] + sorted(
        Path(".").glob("*/*.py")
    )
    manifest = dict(
        profile="smoke" if args.smoke else "science",
        config=cfg,
        hashes={str(s): hashlib.sha256(s.read_bytes()).hexdigest() for s in sources},
    )
    file = out / "manifest.json"
    if file.exists() and json.loads(file.read_text()) != manifest:
        sys.exit("Configuration or source changed. Choose a fresh --out directory.")
    save(file, manifest)
    cfg["workers"] = args.workers or cfg["workers"]
    b.init(cfg, out)
    assert (
        C["settle"] >= 10 and C["post"] >= 16 and C["bits"] % 8 == 0 and C["words"] >= 2
    )
    assert all(k >= 2 and k % 2 == 0 for k in C["half_cycles"])
    assert np.isclose(
        C["physics"]["feedback"] / C["physics"]["dt"],
        round(C["physics"]["feedback"] / C["physics"]["dt"]),
    )

    def do(d, stage, fn, *params):
        marker = d / (stage + ".done")
        if marker.exists():
            return
        print("Starting", stage, d.relative_to(out), flush=True)
        d.mkdir(parents=True, exist_ok=True)
        fn(d, *params)
        marker.touch()

    for s in stages if args.stage == "all" else [args.stage]:
        if s == "benchmark":
            from experiments.benchmark import benchmark

            do(out / "benchmark", s, benchmark)
            continue
        if s == "calibrate":
            do(out / "calibration", s, maps.calibration)
            continue
        if s == "pack":
            dest = out.with_suffix(".tar.gz")
            with tarfile.open(dest, "w:gz") as tar:
                tar.add(
                    out,
                    arcname=out.name,
                    filter=lambda t: None if t.name.endswith(".lock") else t,
                )
            print(dest)
            continue
        if s == "report":
            from analysis.plots import report

            report(out, selected)
            continue
        file = out / "calibration/point.json"
        if not file.exists():
            sys.exit("Run calibrate first")
        C.update(json.loads(file.read_text()))
        if s == "plots":
            from analysis.plots import plot

            plot(out, selected)
            continue
        for batch in selected:
            d = out / batch
            if s in ["search", "validate", "trends"]:
                if s != "search" and not (d / "search.done").exists():
                    sys.exit("Run search first")
                do(d, s, getattr(opt, s), batch)
                continue
            from experiments import signals

            func = dict(
                maps=maps.operating,
                mechanism=maps.mechanism,
                noise=maps.noise,
                disorder=maps.disorder,
                steps=signals.steps,
                messages=signals.messages,
            )[s]
            for w in json.loads((d / "finalists.json").read_text()):
                do(
                    d / ("rank" + str(w["rank"])),
                    s,
                    func,
                    np.array(w["layout"]),
                    batch.split("_")[0],
                )


if __name__ == "__main__":
    main()
