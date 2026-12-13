"""Rebuild figures and tables from saved data, without trajectory reruns."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from core.model import C, save, np, pd, json, base
from itertools import combinations

plt.rcParams.update(
    {
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titlelocation": "left",
        "axes.titleweight": "bold",
        "pdf.fonttype": 42,
        "axes.prop_cycle": plt.cycler(
            color=[
                "#087e86",
                "#ca5126",
                "#60438d",
                "#9f9321",
                "#2062a1",
                "#444444",
                "#558429",
                "#b13980",
                "#954f1d",
            ]
        ),
    }
)


def page(title, n=2, k=3):
    fig, axes = plt.subplots(
        n, k, figsize=(4 * k, 3.15 * n), layout="constrained", squeeze=False
    )
    fig.suptitle(title, fontsize=13, fontweight="bold")
    return fig, axes.ravel()


def finish(fig, path, name):
    folder = path / "figures"
    folder.mkdir(exist_ok=True)
    for ext in ["png", "pdf"]:
        fig.savefig(folder / (name + "." + ext), dpi=145)
    plt.close(fig)


def heat(ax, x, y, arr, title, xlabel, ylabel, cmap="viridis", bounds=(None, None)):
    v = ax.pcolormesh(
        x, y, arr, shading="nearest", cmap=cmap, vmin=bounds[0], vmax=bounds[1]
    )
    ax.set(title=title, xlabel=xlabel, ylabel=ylabel)
    ax.figure.colorbar(v, ax=ax, shrink=0.8)


def field(ax, a, x, y, col, title, limits=(0, 1), div=False):
    g = a.pivot(index=y, columns=x, values=col).sort_index()
    heat(
        ax,
        g.columns,
        g.index,
        g.values,
        title,
        x,
        y,
        "RdBu_r" if div else "viridis",
        limits,
    )
    if (x, y) == ("f", "F"):
        ax.scatter(C["f"], C["F"], marker="*", s=100, c="white", edgecolor="k")
        ax.scatter(5.41375, 3, marker="x", s=32, c="black")


def diagram(path, a, title, name):
    fig, ax = page(title + "   |   ★ chosen drive     × previous drive", 3)
    specs = [
        ("f_R", "Forward R"),
        ("r_R", "Reverse R"),
        ("D", "Forward − reverse R"),
        ("f_src", "Left sender lock probability"),
        ("r_src", "Right sender lock probability"),
        ("regime", "Regime code (see guide)"),
        ("f_locked", "Right receiver lock probability"),
        ("r_locked", "Left receiver lock probability"),
        ("f_rate", "Forward slips per cycle"),
    ]
    for t, (col, label) in zip(ax, specs):
        field(
            t,
            a,
            "f",
            "F",
            col,
            label,
            {"D": (-1, 1), "regime": (-1, 3), "f_rate": (0, None)}.get(col, (0, 1)),
            col == "D",
        )
    finish(fig, path, name)
    fig, ax = page(title + "   |   Timing diagnostics")
    for t, (col, label) in zip(
        ax,
        [
            ("f_lag", "Forward lag (rad)"),
            ("r_lag", "Reverse lag (rad)"),
            ("r_rate", "Reverse slips per cycle"),
            ("f_mismatch", "Forward frequency mismatch"),
            ("r_mismatch", "Reverse frequency mismatch"),
            ("loss", "Mean loss"),
        ],
    ):
        field(
            t,
            a,
            "f",
            "F",
            col,
            label,
            (-np.pi, np.pi) if "lag" in col else (None, None),
            "mismatch" in col,
        )
    finish(fig, path, name + "_timing")


def layout(ax, g, title):
    ax.plot(*g[:, :2].T, "o--", color="#819397", lw=0.8)
    for i, (x, y, a) in enumerate(g):
        dx, dy = 4 * np.array([np.cos(np.deg2rad(a)), np.sin(np.deg2rad(a))])
        ax.plot(
            [x - dx, x + dx],
            [y - dy, y + dy],
            lw=3,
            color="#ca5126" if i in (0, 5) else "#087e86",
        )
        ax.text(x, y + 4.5, str(i), ha="center")
    ax.set(
        xlim=(-6, 66),
        ylim=(-17, 20),
        aspect="equal",
        xlabel="x",
        ylabel="y",
        title=title,
    )


def trends(path, batch):
    a = pd.read_csv(path / "proposals.csv")
    z = pd.read_csv(path / "ranking.csv")
    fig, ax = page(batch + "   |   Independent searches", 1)
    for _, v in a.groupby("chain"):
        ax[0].plot(v.step, v.best, alpha=0.45, lw=0.85)
    ax[0].set(xlabel="Proposal", ylabel="Best loss", title="Convergence")
    for _, r in z.iterrows():
        ax[1].scatter(r.train, r.loss, c="#ca5126" if r["rank"] else "#087e86")
        if r["rank"]:
            ax[1].annotate(str(int(r.chain)), (r.train, r.loss))
    ax[1].set(
        xlabel="Training loss", ylabel="Validation loss", title="Finalists in orange"
    )
    ax[2].scatter(z.r_R, z.f_R, c=z.loss, cmap="viridis_r")
    ax[2].plot([0, 1], [0, 1], "--", c="gray")
    ax[2].set(xlabel="Reverse R", ylabel="Forward R", title="Chain winners")
    finish(fig, path, "search")
    for name in ["global", "within", "winners"]:
        t = pd.read_csv(path / f"top_{name}.csv")
        fig, ax = page(batch + f"   |   Top decile • {name} • n = {len(t)}", 1)
        for j, (col, n, bins, title) in enumerate(
            [
                ("d", 5, np.linspace(6, 32, 32), "Neighbour distance"),
                ("a", 4, np.linspace(-90, 90, 31), "Axis (degrees)"),
            ]
        ):
            counts = np.array(
                [np.histogram(t[col + str(i)], bins)[0] for i in range(1, n + 1)]
            ).T
            heat(
                ax[j],
                np.arange(1, n + 1),
                (bins[1:] + bins[:-1]) / 2,
                counts / len(t),
                "Fraction per bin",
                "Bond" if not j else "Bead",
                title,
            )
        X, Y = [t[[p + str(i) for i in range(1, 5)]].values.ravel() for p in "xy"]
        ax[2].hist2d(
            X,
            Y,
            bins=[40, 24],
            range=[[0, 60], [-13, 13]],
            weights=np.ones(len(X)) / len(t),
            cmap="magma",
        )
        ax[2].set(title="Interior centres per design", xlabel="x", ylabel="y")
        finish(fig, path, "top_" + name)


def curves(ax, df, x, y, by, title):
    for v, t in df.groupby(by):
        t = t.sort_values(x)
        ax.plot(t[x], t[y], ".-", label=str(v))
    ax.set(xlabel=x, ylabel=y, title=title)
    ax.legend(fontsize=7, ncol=2, frameon=False)


def device(path, g, title):
    def read(name):
        return pd.read_csv(path / (name + ".csv"))

    diagram(path, read("map"), title, "operating")
    fig, ax = page(title + "   |   Mechanism and wall sensitivity")
    layout(ax[0], g, "Selected geometry")
    c = read("controls")
    curves(
        ax[1],
        c[~c.control.isin(["mirror", "original", "half_dt", "reference"])],
        "fraction",
        "D",
        "control",
        "Restore each feature",
    )
    t = c[c.control.isin(["mirror", "original", "half_dt", "reference"])]
    ax[2].bar(t.control, t.D, color="#087e86")
    ax[2].set(title="Port contrast", ylabel="Forward − reverse R")
    h = read("coupling")
    for a, m in zip(ax[3:5], ["oseen", "blake"]):
        z = h[h.model == m].pivot(index="i", columns="j", values="normalised").values
        np.fill_diagonal(z, np.nan)
        heat(
            a,
            np.arange(6),
            np.arange(6),
            z,
            m + " projected coupling",
            "j",
            "i",
            "RdBu_r",
            (-0.2, 0.2),
        )
    t = read("transfer")
    t["case"] = np.where(t.model == "oseen", "Bulk", "h=" + t.h.astype(str))
    curves(ax[5], t, "f", "D", "case", "Unchanged geometry")
    finish(fig, path, "mechanism")
    fig, ax = page(title + "   |   Robustness")
    t = read("noise")
    for a, col, label in zip(
        ax,
        ["D", "f_rate", "r_rate"],
        ["Directional contrast", "Forward slips / cycle", "Reverse slips / cycle"],
    ):
        field(
            a, t, "f", "N", col, label, (-1, 1) if col == "D" else (0, None), col == "D"
        )
    z = read("survival")
    for a, d, i in zip(ax[3:5], "fr", [5, 0]):
        curves(
            a,
            z[(z.direction == d) & (z.bead == i) & np.isclose(z.f, C["f"])],
            "time",
            "survival",
            "N",
            d + " • no receiver slip yet",
        )
    z = read("disorder")
    curves(ax[5], z[z.bead == -1], "sigma", "D", "kind", "Fabrication errors")
    finish(fig, path, "robustness")
    fig, ax = page(title + "   |   Isolated steps")
    t = read("steps")
    z = t[(t.N == 0) & np.isclose(t.F, C["F"])]
    if "received" in z:
        curves(ax[0], z, "angle", "received", "direction", "Phase transfer (degrees)")
        ax[0].plot([-90, 90], [-90, 90], ":", color="grey")
        curves(ax[1], z, "angle", "reached", "direction", "Half-step reached")
        curves(ax[2], z, "angle", "repeat_coherence", "direction", "Repeat consistency")
    t = read("steps_raw")
    t = t[(t.valid == 1) & (t.N == 0) & np.isclose(t.F, C["F"]) & (t.angle.abs() == 45)]
    for (d, s), u in t.groupby(["direction", "angle"]):
        i = 5 if d == "f" else 0
        v = u[[f"trace{i}_{j+1}" for j in range(C["post"])]].to_numpy()
        ax[3].plot(
            np.arange(C["post"]) + 1,
            np.angle(np.exp(1j * np.deg2rad(v)).mean(axis=0), deg=True),
            label=f"{d} {s}°",
        )
        if s == 45:
            ax[4].plot(
                range(6),
                [
                    u.get(f"cross{j}_1", pd.Series(dtype=float)).mean()
                    for j in (range(6) if i else reversed(range(6)))
                ],
                "o-",
                label=d,
            )
        a = np.deg2rad(u.received)
        ax[5].scatter(np.cos(a), np.sin(a), s=20, label=f"{d} {s}°", alpha=0.6)
    ax[3].set(title="Receiver phase (degrees)", xlabel="Cycle after step")
    ax[4].set(
        title="First crossing advance (+45°)",
        xlabel="Steps from sender",
        ylabel="Cycles",
    )
    x = np.linspace(0, 2 * np.pi, 200)
    ax[5].plot(np.cos(x), np.sin(x), color="grey", lw=0.7)
    ax[5].set(aspect="equal", title="Phase circle", xlabel="cos", ylabel="sin")
    for a in ax[3:]:
        if a.has_data() and a.get_legend_handles_labels()[0]:
            a.legend(fontsize=7, frameon=False)
    finish(fig, path, "steps")
    fig, ax = page(title + "   |   Matched words")
    t = read("messages")
    for a, d in zip(ax, "fr"):
        field(a, t[t.direction == d], "rate", "N", "error", d + " • bit errors")
    p = read("paired")
    field(ax[2], p, "rate", "N", "mean", "Reverse − forward errors", (-1, 1), True)
    for d, z in t[t.N == 0].groupby("direction"):
        ax[3].errorbar(z.rate, z.error, yerr=z.se, fmt=".-", label=d)
    ax[3].axhline(C["error_limit"], ls=":", color="grey")
    ax[3].set(
        title="Zero-noise errors ± SE",
        xlabel="Bits per second",
        ylabel="Error fraction",
    )
    ax[3].legend()
    z = read("bits")
    z = z[
        (z.N == 0)
        & (z.word == 0)
        & (z.half == min(C["half_cycles"], key=lambda x: abs(16 - x)))
    ]
    for a, (d, q) in zip(ax[4:], z.groupby("direction")):
        a.plot(q.bit, (q.sent * 2 - 1) * 45, "o:", label="Input")
        a.plot(q.bit, q.received, ".-", label="Readout")
        a.scatter(
            q.bit[q.error == 1],
            np.zeros(q.error.sum()),
            marker="x",
            color="red",
            label="Error",
        )
        a.set(title=d + " • word 0", xlabel="Bit", ylabel="Degrees")
        a.legend(fontsize=7, ncol=3)
    finish(fig, path, "messages")


def plot(out, selected):
    smoke = json.loads((out / "manifest.json").read_text())["profile"] == "smoke"
    path = out / "calibration"
    t = pd.read_csv(path / "reference.csv")
    for m, z in t.groupby("model"):
        diagram(path, z, m + " • straight reference", m)
        fig, ax = page(m + " • dimensionless straight reference", 1)
        for a, col in zip(ax, ["f_src", "f_R", "r_R"]):
            field(a, z, "relative_frequency", "relative_force", col, col)
        finish(fig, path, m + "_scaled")
    for batch in selected:
        d = out / batch
        if smoke and batch != selected[0]:
            continue
        if (d / "trends.done").exists() and (d / "validate.done").exists():
            trends(d, batch)
        if not (d / "finalists.json").exists():
            continue
        for w in json.loads((d / "finalists.json").read_text()):
            if smoke and w["rank"] > 1:
                continue
            path = d / ("rank" + str(w["rank"]))
            if all(
                (path / (s + ".done")).exists()
                for s in ["maps", "steps", "messages", "noise", "disorder", "mechanism"]
            ):
                print("Plotting", path.relative_to(out))
                device(path, np.array(w["layout"]), batch + " • " + path.name)


def widths(a):
    x = np.sort(a.unique())
    return dict(zip(x, np.gradient(x) / np.where(np.isin(x, [x[0], x[-1]]), 2, 1)))


def report(out, selected):
    save_dir = out / (
        "comparison" if len(selected) > 1 else selected[0] + "/comparison"
    )
    save_dir.mkdir(exist_ok=True)
    rows = []
    masks = {}
    bands = []
    aggregate = []
    for batch in selected:
        d = out / batch
        z = pd.read_csv(d / "ranking.csv")
        z["batch"] = batch
        aggregate.append(z)
        for w in json.loads((d / "finalists.json").read_text()):
            rank = w["rank"]
            path = d / f"rank{rank}"
            name = batch + "_" + str(rank)
            r = z[z["rank"] == rank].iloc[0]
            row = dict(
                device=name,
                batch=batch,
                rank=rank,
                chain=w["chain"],
                loss=r.loss,
                forward=r.f_R,
                reverse=r.r_R,
                contrast=r.D,
                contrast_se=r.D_se,
            )
            if (path / "maps.done").exists():
                a = pd.read_csv(path / "map.csv").sort_values(["F", "f"])
                a["weight"] = a.F.map(widths(a.F)) * a.f.map(widths(a.f))
                for cutoff in [0.7, 0.8, 0.9]:
                    mask = (
                        (a.regime != -1)
                        & (a.f_locked >= cutoff)
                        & (a.r_locked <= 1 - cutoff + 1e-9)
                    )
                    row[f"area_{cutoff}"] = a.weight[mask].sum()
                    if cutoff == 0.8:
                        masks[name] = mask.to_numpy()
                        weights = a.weight.to_numpy()
                        row["fraction"] = row["area_0.8"] / weights.sum()
                        for x, y in [("F", "f"), ("f", "F")]:
                            for val, t in a.assign(good=mask).groupby(x):
                                bands.append(
                                    dict(
                                        device=name,
                                        fixed=x,
                                        value=val,
                                        width=sum(t.loc[t.good, y].map(widths(a[y]))),
                                        axis=y,
                                    )
                                )
            if (path / "noise.done").exists():
                t = pd.read_csv(path / "noise.csv")
                row["noisy_D"] = t[
                    np.isclose(t.f, C["f"]) & (t.N == t.N.max())
                ].D.mean()
            if (path / "messages.done").exists():
                t = pd.read_csv(path / "messages.csv")
                for direction in "fr":
                    v = t[(t.N == 0) & (t.direction == direction)].sort_values("rate")
                    row["max_pass_" + direction] = v[v.passed == 1].rate.max()
                    row["next_fail_" + direction] = v[
                        v.rate > row["max_pass_" + direction]
                    ].rate.min()
                    row["slow_error_" + direction] = v.iloc[0].error
            rows.append(row)
    q = pd.concat(aggregate)
    save(save_dir / "all_winners.csv", q)
    save(
        save_dir / "family_summary.csv",
        q.groupby("batch")
        .agg(
            winners=("chain", "size"),
            eligible=("eligible", "sum"),
            selected=("rank", lambda t: (t > 0).sum()),
            median_loss=("loss", "median"),
            median_D=("D", "median"),
            q10_D=("D", lambda t: t.quantile(0.1)),
            q90_D=("D", lambda t: t.quantile(0.9)),
        )
        .reset_index(),
    )
    if not rows:
        print("No eligible designs. Inspect ranking and source capture.")
        return
    t = pd.DataFrame(rows)
    save(save_dir / "devices.csv", t)
    if masks:
        save(save_dir / "widths.csv", bands)
        overlap = []
        for left, right in combinations(masks, 2):
            x, y = masks[left], masks[right]
            union = weights[x | y].sum()
            overlap.append(
                dict(
                    left=left,
                    right=right,
                    intersection=weights[x & y].sum(),
                    union=union,
                    Jaccard=weights[x & y].sum() / union if union else np.nan,
                )
            )
        if overlap:
            save(save_dir / "overlap.csv", overlap)
    fig, ax = page("Comparison • same drive for all devices", 2, 2)
    for i, (col, label) in enumerate(
        [
            ("contrast", "Validation contrast ± SE"),
            ("fraction", "Strong diode area fraction"),
            ("noisy_D", "Contrast at highest noise"),
            ("slow_error_f", "Slowest forward bit error"),
        ]
    ):
        if col not in t:
            continue
        for rank, v in t.groupby("rank"):
            ax[i].errorbar(
                [selected.index(k) + (rank - 2) * 0.16 for k in v.batch],
                v[col],
                yerr=v.contrast_se if i == 0 else None,
                fmt="o",
                label="Rank " + str(rank),
            )
        ax[i].set_xticks(range(len(selected)), selected, rotation=26, ha="right")
        ax[i].set_title(label)
    ax[0].legend(fontsize=7)
    finish(fig, save_dir, "comparison")
    fig, ax = page(
        "Validated geometries • ranks run left to right", len(selected), C["finalists"]
    )
    for i, batch in enumerate(selected):
        for w in json.loads((out / batch / "finalists.json").read_text()):
            layout(
                ax[i * C["finalists"] + w["rank"] - 1],
                np.array(w["layout"]),
                batch + " #" + str(w["rank"]),
            )
    finish(fig, save_dir, "layouts")
    profile = json.loads((out / "manifest.json").read_text())["profile"]
    point = json.loads((out / "calibration/point.json").read_text())
    (save_dir / "READ_ME.txt").write_text(
        f"Profile {profile}\nDrive {point}\n{len(rows)} devices selected of {len(selected)*C['finalists']} requested.\n"
        + (
            "SMOKE DATA ONLY. Do not interpret as physical results.\n"
            if profile == "smoke"
            else ""
        )
        + "Forward is left to right. Positive contrast favours forward. Check failed counts, sender capture, time-step controls and sampled rates before drawing conclusions.\n"
    )
