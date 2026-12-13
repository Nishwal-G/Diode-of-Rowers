"""Independent Metropolis chains with an append-only proposal journal."""

from core.model import (
    C,
    base,
    seed,
    pair,
    table,
    save,
    np,
    pd,
    json,
    ThreadPoolExecutor,
)
from experiments.maps import summarise
from itertools import product


def valid(g):
    d = g[:, :2]
    return (
        np.all(np.diff(g[:, 0]) > 0)
        and np.max(abs(g[:, 1])) <= C["ymax"]
        and np.min(np.linalg.norm(d[:, None] - d, axis=2) + np.eye(6) * 1000)
        >= C["min_distance"]
    )


def mutate(g, family, rng):
    h = g.copy()
    i = rng.integers(1, 5)
    j = {"spacing": 0, "axes": 2, "planar": int(rng.integers(3))}[family]
    h[i, j] += rng.normal() * C["angle_step" if j == 2 else "position_step"]
    h[i, 2] = (h[i, 2] + 90) % 180 - 90
    return h, "xya"[j] + str(i)


def score(g, m):
    a = [
        pair(g, m, C["F"], C["f"], seed("training", k), fast=True)
        for k in range(C["search_repeats"])
    ]
    if any(not r["valid"] for r in a):
        return None
    return {
        name: float(np.mean([r[name] for r in a]))
        for name in ("loss", "D", "f_R", "r_R")
    }


def chain(path, batch, id):
    m, family = batch.split("_")
    log = path / f"chain_{id:02}.jsonl"
    cur = None
    best = None
    start = 0
    with log.open("a+b") as stream:
        stream.seek(0)
        for line in iter(stream.readline, b""):
            if not line.endswith(b"\n"):
                stream.truncate(stream.tell() - len(line))
                break
            r = json.loads(line)
            assert r["step"] == start
            start += 1
            if r["accepted"]:
                cur = r
            if r["loss"] is not None and (best is None or r["loss"] < best["loss"]):
                best = r
        for j in range(start, C["iterations"] + 1):
            rng = np.random.default_rng(seed(batch, id, j))
            if j == 0:
                g = base.copy()
                move = "start"
                if id:
                    for _ in range(16):
                        h, _ = mutate(g, family, rng)
                        if valid(h):
                            g = h
            else:
                g, move = mutate(np.array(cur["layout"]), family, rng)
            result = score(g, m) if valid(g) else None
            if not result and not j:
                g = base.copy()
                result = score(g, m)
                if not result:
                    raise RuntimeError("Invalid reference trajectory")
            accept = bool(
                result
                and (
                    not j
                    or result["loss"] <= cur["loss"]
                    or rng.random()
                    < np.exp((cur["loss"] - result["loss"]) / C["temperature"])
                )
            )
            r = dict(
                step=j,
                chain=id,
                move=move,
                layout=g.tolist(),
                accepted=accept,
                loss=None,
            )
            if result:
                r.update(result)
            if accept:
                cur = r
            if result and (best is None or r["loss"] < best["loss"]):
                best = r
            r.update(current=cur["loss"], best=best["loss"])
            stream.write((json.dumps(r) + "\n").encode())
            stream.flush()
            if id == 0 and j % 50 == 0:
                print(batch, "chain 0 step", j, "best", round(best["loss"], 5))
    return best


def search(path, batch):
    path.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(C["workers"]) as ex:
        winners = list(ex.map(lambda i: chain(path, batch, i), range(C["chains"])))
    save(path / "winners.json", winners)


def distance(g, h):
    delta = (g - h)[1:-1]
    delta[:, 2] = (delta[:, 2] + 90) % 180 - 90
    return np.sqrt(np.mean((delta / [12, 12, 90]) ** 2))


def validate(path, batch):
    winners = json.loads((path / "winners.json").read_text())

    def run(job):
        w, k = job
        return [
            dict(chain=w["chain"], repeat=k)
            | pair(
                np.array(w["layout"]),
                batch.split("_")[0],
                C["F"],
                C["f"],
                seed("validation", k),
            )
        ]

    df = table(
        path / "validation_raw.csv",
        product(winners, range(C["validation_repeats"])),
        run,
    )
    z = summarise(df, ["chain"]).sort_values(["loss", "chain"])
    z["train"] = z.chain.map({w["chain"]: w["loss"] for w in winners})
    z["eligible"] = (z.failed == 0) & (
        z[["f_src", "r_src"]].min(axis=1) >= C["min_capture"]
    )
    z["rank"] = 0
    picks = []
    for i, r in z[z.eligible].iterrows():
        w = winners[int(r.chain)]
        if all(
            distance(np.array(w["layout"]), np.array(x["layout"])) >= C["distinct_rms"]
            for x in picks
        ):
            picks.append(
                dict(
                    rank=len(picks) + 1,
                    chain=w["chain"],
                    layout=w["layout"],
                    validation_loss=float(r.loss),
                )
            )
            z.loc[i, "rank"] = len(picks)
        if len(picks) == C["finalists"]:
            break
    save(path / "ranking.csv", z)
    save(path / "finalists.json", picks)
    print(batch, len(picks), "eligible distinct finalists")


def trends(path, batch):
    rows = []
    for j in range(C["chains"]):
        with (path / f"chain_{j:02}.jsonl").open() as f:
            for line in f:
                r = json.loads(line)
                g = np.array(r.pop("layout"))
                for i, (x, y, a) in enumerate(g):
                    r.update({f"x{i}": x, f"y{i}": y, f"a{i}": a})
                    if i:
                        r[f"d{i}"] = np.linalg.norm(g[i, :2] - g[i - 1, :2])
                rows.append(r)
    df = pd.DataFrame(rows)
    save(path / "proposals.csv", df)
    cols = [f"{p}{i}" for p in "xya" for i in range(1, 5)]
    ordered = df.dropna(subset=["loss"]).sort_values(["loss", "chain", "step"])
    unique = ordered.drop_duplicates(cols)
    groups = {
        "global": unique.head(int(np.ceil(0.1 * len(unique)))),
        "winners": ordered.drop_duplicates("chain").head(
            int(np.ceil(0.1 * C["chains"]))
        ),
        "within": pd.concat(
            [
                t.head(int(np.ceil(len(t) / 10)))
                for _, t in ordered.drop_duplicates(["chain"] + cols).groupby("chain")
            ]
        ),
    }
    for name, t in groups.items():
        save(path / f"top_{name}.csv", t)
    t = groups["global"].copy()
    for i in range(1, 5):
        t[f"cos{i}"] = np.cos(2 * np.deg2rad(t[f"a{i}"]))
        t[f"sin{i}"] = np.sin(2 * np.deg2rad(t[f"a{i}"]))
    save(
        path / "correlation.csv",
        t.filter(regex="^(x|y|d|cos|sin)[1-5]$|^loss$").corr().reset_index(),
    )
    summaries = []
    for name, t in groups.items():
        for i in range(6):
            z = np.exp(2j * np.deg2rad(t[f"a{i}"])).mean()
            summaries.append(
                dict(
                    group=name,
                    n=len(t),
                    bead=i,
                    x=t[f"x{i}"].mean(),
                    y=t[f"y{i}"].mean(),
                    angle=np.angle(z, deg=True) / 2,
                    concentration=abs(z),
                )
            )
    save(path / "trends.csv", summaries)
