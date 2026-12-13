"""Matched port exchange, calibration, noise and physical controls."""

from itertools import product
import time
from core import model as b
from core.model import C, base, models, seed, save, table, pair, np, pd, tau


def summarise(df, keys):
    rows = []
    for k, allruns in df.groupby(keys, dropna=False):
        row = dict(zip(keys, k if isinstance(k, tuple) else (k,)))
        z = allruns[allruns.valid == 1]
        row.update(n=len(allruns), valid=len(z), failed=len(allruns) - len(z))
        for name in ["D", "loss"] + [
            d + "_" + s
            for d in "fr"
            for s in [
                "R",
                "src",
                "slips",
                "first",
                "rate",
                "signed",
                "mismatch",
                "locked",
                "lag",
            ]
        ]:
            v = z[name].to_numpy() if name in z else np.array([])
            row[name] = np.mean(v) if len(v) else np.nan
            if name.endswith("lag") and len(v):
                row[name] = np.angle(np.exp(1j * v).mean())
            if name in ["loss", "D", "f_R", "r_R", "f_rate", "r_rate"]:
                row[name + "_se"] = (
                    v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan
                )
        for d in "fr":
            if len(z):
                row[d + "_survival"] = (z[d + "_slips"] == 0).mean()
                row[d + "_abs_mismatch"] = abs(z[d + "_mismatch"]).mean()
        row["regime"] = (
            -1
            if row["failed"] or min(row["f_src"], row["r_src"]) < C["min_capture"]
            else (int(row["f_locked"] >= 0.8) + 2 * int(row["r_locked"] >= 0.8))
        )
        rows.append(row)
    return pd.DataFrame(rows)


def grid(path, name, g, cells, n, stream, duration=None):
    def work(job):
        p, k = job
        r = pair(
            g,
            p["model"],
            p["F"],
            p["f"],
            seed(stream, k),
            p.get("N", 0),
            duration,
            h=p.get("h", C["physics"]["h"]),
        )
        return [p | dict(repeat=k) | r]

    raw = table(path / (name + "_raw.csv"), product(cells, range(n)), work)
    data = summarise(raw, list(cells[0]))
    save(path / (name + ".csv"), data)
    return data


def calibration(path):
    def run(job):
        m, n, k, dt = job
        start = time.perf_counter()
        a = b.sim(base[:n], m, 0, 0, 5, seed("natural", k), dt=dt)
        out = []
        for i in range(n):
            x = b.crossings(a, i)
            x = x[x > C["settle"]]
            out.append(
                dict(
                    model=m,
                    size=n,
                    dt=dt,
                    repeat=k,
                    bead=i,
                    frequency=5 / np.diff(x).mean(),
                    seconds=time.perf_counter() - start,
                )
            )
        return out

    dt = C["physics"]["dt"]
    df = table(
        path / "natural.csv",
        product(models, [1, 6], range(C["map_repeats"]), [dt, dt / 2]),
        run,
    )
    C["fref"] = float(
        df.query("model=='oseen' and size==1 and dt==@dt").frequency.mean()
    )
    cells = [
        dict(model=m, F=F, f=f)
        for m, F, f in product(models, C["forces"], C["frequencies"])
    ]
    a = grid(path, "reference", base, cells, C["map_repeats"], "reference")
    f0 = df.query("size==1 and dt==@dt").groupby("model").frequency.mean()
    a["relative_frequency"] = a.f / a.model.map(f0)
    a["relative_force"] = a.F / (
        C["physics"]["kx"]
        * C["physics"]["alpha"]
        * C["physics"]["A"] ** (C["physics"]["alpha"] - 1)
    )
    save(path / "reference.csv", a)
    a["capture"] = a[["f_src", "r_src"]].min(axis=1)
    a["distance"] = abs((a.f_R + a.r_R) / 2 - 0.5)
    scores = (
        a.groupby(["F", "f"])
        .agg(
            capture=("capture", "min"),
            worst=("distance", "max"),
            mean=("distance", "mean"),
            failed=("failed", "sum"),
        )
        .reset_index()
    )
    scores["eligible"] = (
        (scores.capture >= C["min_capture"]) & (scores.failed == 0) & (scores.F > 0)
    )
    scores = scores.sort_values(
        ["eligible", "worst", "mean", "F", "f"],
        ascending=[False, True, True, True, True],
    )
    save(path / "choices.csv", scores)
    if C["operating_point"] == "auto":
        if not scores.eligible.any():
            raise RuntimeError(
                "No common operating point. Inspect choices.csv and expand grid in a fresh output directory."
            )
        F, f = scores.iloc[0][["F", "f"]]
    else:
        F, f = C["operating_point"]
    save(path / "point.json", dict(F=float(F), f=float(f), fref=C["fref"]))
    print("F, f, isolated Oseen frequency", F, f, C["fref"])


def operating(path, g, m):
    F, f = C["F"], C["f"]
    cells = [dict(model=m, F=x, f=y) for x, y in product(C["forces"], C["frequencies"])]
    a = grid(path, "map", g, cells, C["map_repeats"], "operating")
    if C["refine"]:
        extra = set()
        for x, y in [("F", "f"), ("f", "F")]:
            for _, group in a.groupby(x):
                t = group.sort_values(y).to_dict("records")
                for l, r in zip(t, t[1:]):
                    if l["regime"] != r["regime"] or abs(l["D"] - r["D"]) > 0.3:
                        p = {x: l[x], y: (l[y] + r[y]) / 2}
                        extra.add((p["F"], p["f"]))
        if extra:
            grid(
                path,
                "boundary",
                g,
                [dict(model=m, F=x, f=y) for x, y in sorted(extra)],
                C["map_repeats"],
                "operating",
            )
    cells = [
        dict(model=j, F=F, f=f * r, h=h)
        for r in C["detuning"]
        for j in models
        for h in ([C["physics"]["h"]] if j == "oseen" else C["heights"])
    ]
    grid(path, "transfer", g, cells, C["repeats"], "transfer")


def noise(path, g, m):
    cells = [
        dict(model=m, F=C["F"], f=C["f"] * r, N=n)
        for n, r in product(C["noise"], C["detuning"])
    ]
    grid(path, "noise", g, cells, C["repeats"], "noise", C["noise_cycles"])
    raw = pd.read_csv(path / "noise_raw.csv")
    rows = []
    for (N, f), z in raw[raw.valid == 1].groupby(["N", "f"]):
        for d, i in product("fr", range(6)):
            v = z[f"{d}{i}_first"]
            for t in np.linspace(0, C["noise_cycles"], 21):
                rows.append(
                    dict(
                        N=N,
                        f=f,
                        direction=d,
                        bead=i,
                        time=t,
                        survival=((v > t) | (z[f"{d}{i}_slips"] == 0)).mean(),
                        n=len(v),
                    )
                )
    save(
        path / "survival.csv",
        pd.DataFrame(
            rows, columns=["N", "f", "direction", "bead", "time", "survival", "n"]
        ),
    )


def disorder(path, g, m):
    def run(job):
        kind, sigma, i, k = job
        rng = np.random.default_rng(seed("fabrication", k))
        h = g.copy()
        perturb = rng.normal(size=(6, 3)) * [12, 12, 90] * sigma
        if i != -1:
            perturb[np.arange(6) != i] = 0
        if kind == "position":
            perturb[:, 2] = 0
        if kind == "angle":
            perturb[:, :2] = 0
        h += perturb
        r = pair(h, m, C["F"], C["f"], seed("disorder", k))
        return [
            dict(
                kind=kind,
                sigma=sigma,
                bead=i,
                repeat=k,
                layout=b.json.dumps(h.tolist()),
            )
            | r
        ]

    tasks = [
        (kind, s, i, k)
        for kind in ("position", "angle", "both")
        for s in [0] + C["disorder"]
        for i in (range(-1, 6) if s and kind == "both" else [-1])
        for k in range(C["disorder_repeats"])
    ]
    raw = table(path / "disorder_raw.csv", tasks, run)
    save(path / "disorder.csv", summarise(raw, ["kind", "sigma", "bead"]))


def controls(g):
    mirror = g[::-1].copy()
    mirror[:, 0] = 60 - mirror[:, 0]
    mirror[
        :, 2
    ] *= (
        -1
    )  # reflect then reverse local coordinate for identical horizontal port convention
    yield "mirror", 1, mirror
    yield "reference", 0, base
    for mode in ["x", "y", "angle", "xy", "x_angle", "y_angle", "all"]:
        mask = np.array([mode == "all" or k in mode for k in ("x", "y", "angle")])
        for r in C["fractions"]:
            h = g.copy()
            h[:, mask] = base[:, mask] + r * (g - base)[:, mask]
            yield mode, r, h


def mechanism(path, g, m):
    gs = list(controls(g))

    def run(job):
        j, k = job
        label, r, h = gs[j]
        dt = C["physics"]["dt"] * (0.5 if label == "half_dt" else 1)
        row = pair(h, m, C["F"], C["f"], seed("controls", k), dt=dt)
        return [
            dict(control=label, fraction=r, repeat=k, layout=b.json.dumps(h.tolist()))
            | row
        ]

    gs.extend([("original", 1, g), ("half_dt", 1, g)])
    raw = table(
        path / "controls_raw.csv", product(range(len(gs)), range(C["repeats"])), run
    )
    save(path / "controls.csv", summarise(raw, ["control", "fraction"]))
    rows = []
    for j in models:
        M, _ = b.tensor(g, j)
        E = np.zeros((6, 12))
        for i, t in enumerate(np.deg2rad(g[:, 2])):
            E[i, 2 * i : 2 * i + 2] = [np.cos(t), np.sin(t)]
        H = E @ M @ E.T
        for i, k in product(range(6), repeat=2):
            rows.append(
                dict(
                    model=j,
                    i=i,
                    j=k,
                    H=H[i, k],
                    normalised=H[i, k] / np.sqrt(H[i, i] * H[k, k]),
                )
            )
    save(path / "coupling.csv", rows)
