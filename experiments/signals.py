"""Paired isolated steps and continuous (no reset) word transmission."""

from core.model import C, seed, save, table, sim, Invalid, crossings, lag, np, pd, tau
from itertools import product


def circular(x):
    return np.angle(np.exp(1j * x).mean())


def single_step(g, m, s, F, angle, N, key):
    pre = C["settle"]
    post = C["post"]
    phase = np.zeros(pre + post + 4)
    a = sim(g, m, s, F, C["f"], key, N, phase)
    phase[pre:] = np.deg2rad(angle)
    b = sim(g, m, s, F, C["f"], key, N, phase)
    t = np.arange(-8 * C["samples"], post * C["samples"]) / C["samples"] + pre
    data = {}
    for i in range(6):
        y = lag(b, i, t) - lag(a, i, t)
        if not np.isfinite(y).all():
            raise Invalid(-5)
        z = (
            np.exp(1j * (y - circular(y[t < pre])))
            .reshape(-1, C["samples"])
            .mean(axis=1)[8:]
        )
        tail = z[8:16].mean()
        sign = np.sign(angle)
        over = sign * np.angle(z) >= abs(np.deg2rad(angle)) * 0.5
        hit = np.flatnonzero(over[1:] & over[:-1]) if angle else []
        data[f"angle{i}"] = np.angle(tail, deg=True)
        data[f"C{i}"] = abs(tail)
        data[f"delay{i}"] = int(hit[0] + 1) if len(hit) else np.nan
        if i == 5 - s:
            data.update(
                received=np.angle(tail, deg=True),
                coherence=abs(tail),
                transfer=tail.imag / np.sin(np.deg2rad(angle)) if angle else np.nan,
                error=1 - (tail * np.exp(-1j * np.deg2rad(angle))).real,
                delay=data[f"delay{i}"],
            )
        if abs(angle) == 45 and F == C["F"] and N == 0:
            for j, v in enumerate(z):
                data[f"trace{i}_{j+1}"] = np.angle(v, deg=True)
            for kind, label in [(0, "cross"), (1, "positive"), (-1, "negative")]:
                x, y = [crossings(arr, i, kind) for arr in (a, b)]
                x, y = x[x >= pre], y[y >= pre]
                for j in range(min(16, len(x), len(y))):
                    data[f"{label}{i}_{j+1}"] = x[j] - y[j]
    return data


def steps(path, g, m):
    jobs = [
        (F, angle, n, s, k)
        for F in sorted(set([C["F"], 0.8 * C["F"], 1.2 * C["F"]]))
        for angle in C["angles"]
        for n in C["step_noise"]
        if (F == C["F"] and n == 0) or (abs(angle) == 45 and (F == C["F"] or n == 0))
        for s in (0, 5)
        for k in range(C["repeats"])
    ]

    def work(job):
        F, a, N, s, k = job
        row = dict(F=F, angle=a, N=N, direction="f" if s == 0 else "r", repeat=k)
        try:
            r = single_step(g, m, s, F, a, N, seed("step", k))
        except Invalid as e:
            return [row | dict(valid=0, code=e.args[0])]
        return [row | dict(valid=1, code=0) | r]

    raw = table(path / "steps_raw.csv", jobs, work)
    rows = []
    for keys, z in raw.groupby(["F", "angle", "N", "direction"]):
        ok = z[z.valid == 1]
        rec = dict(zip(["F", "angle", "N", "direction"], keys))
        rec.update(n=len(z), valid=len(ok))
        if len(ok):
            x = np.exp(1j * np.deg2rad(ok.received)).mean()
            rec.update(
                received=np.angle(x, deg=True),
                repeat_coherence=abs(x),
                coherence=ok.coherence.mean(),
                error=ok.error.mean(),
                transfer=ok.transfer.mean(),
                delay=ok.delay.dropna().median() if ok.delay.notna().any() else np.nan,
                reached=ok.delay.notna().mean(),
            )
        rows.append(rec)
    save(path / "steps.csv", rows)


def word(k):
    rng = np.random.default_rng(seed("word", k))
    return np.concatenate([rng.permutation([0, 1] * 4) for _ in range(C["bits"] // 8)])


def decide(delta):
    return np.where(np.isfinite(delta), (delta > 0).astype(int), -1)


def transmit(g, m, N, h, s, k):
    bits = word(k)
    pre = C["settle"]
    phase = np.zeros(pre + 2 * h * len(bits) + 4)
    phase[pre:-4] = np.repeat(
        np.stack((np.zeros(len(bits)), (2 * bits - 1) * np.pi / 4), axis=1).ravel(), h
    )
    code = 0
    try:
        a = sim(g, m, s, C["F"], C["f"], seed("message", k), N, phase)
        windows = (
            pre
            + np.arange(2 * len(bits))[:, None] * h
            + h / 2
            + np.arange(h * C["samples"] // 2) / C["samples"]
        )
        z = (
            np.exp(1j * lag(a, 5 - s, windows.ravel()).reshape(windows.shape))
            .mean(axis=1)
            .reshape(-1, 2)
        )
        delta = np.angle(z[:, 1] * z[:, 0].conj())
        delta[(abs(z) < 1e-10).any(axis=1)] = np.nan
    except Invalid as e:
        code = e.args[0]
        delta = np.full(len(bits), np.nan)
        z = np.full((len(bits), 2), np.nan + 0j)
    decoded = decide(delta)
    return [
        dict(
            N=N,
            half=h,
            rate=C["f"] / (2 * h),
            direction="fr"[s == 5],
            word=k,
            bit=i,
            sent=v,
            previous=bits[i - 1] if i else -1,
            received=np.rad2deg(delta[i]),
            ref=np.angle(z[i, 0], deg=True),
            pulse=np.angle(z[i, 1], deg=True),
            ref_R=abs(z[i, 0]),
            pulse_R=abs(z[i, 1]),
            decoded=decoded[i],
            error=int(decoded[i] != v),
            code=code,
        )
        for i, v in enumerate(bits)
    ]


def information(sent, decoded):
    count = np.zeros((2, 3))
    np.add.at(count, (sent, decoded + 1), 1)
    p = count / count.sum()
    q = p.sum(axis=0) * p.sum(axis=1)[:, None]
    return float((p[p > 0] * np.log2(p[p > 0] / q[p > 0])).sum())


def messages(path, g, m):
    jobs = product(C["message_noise"], C["half_cycles"], [0, 5], range(C["words"]))
    df = table(path / "bits.csv", jobs, lambda args: transmit(g, m, *args))
    rows = []
    for (N, h, d), z in df.groupby(["N", "half", "direction"]):
        theta = np.deg2rad(z.received.to_numpy())
        X = np.stack([np.ones(len(z)), np.cos(theta), np.sin(theta)], axis=1)
        test = (z.word.to_numpy() % 2) == 1
        good = np.isfinite(theta)
        train = ~test & good
        decoded = np.full(len(z), -1)
        if train.any():
            w = np.linalg.solve(
                X[train].T @ X[train] + 1e-4 * np.eye(3),
                X[train].T @ (2 * z.sent.to_numpy()[train] - 1),
            )
            decoded[test & good] = (X[test & good] @ w > 0).astype(int)
        e = z.groupby("word").error.mean()
        rows.append(
            dict(
                N=N,
                half=h,
                direction=d,
                rate=C["f"] / (2 * h),
                error=e.mean(),
                se=e.sem(),
                passed=int(e.mean() <= C["error_limit"]),
                undefined=(~good).mean(),
                MI=information(z.sent.to_numpy(), z.decoded.to_numpy()),
                heldout_sign=z.error[test].mean(),
                heldout_linear=(decoded[test] != z.sent.to_numpy()[test]).mean(),
            )
        )
    save(path / "messages.csv", rows)
    a = (
        df.groupby(["N", "half", "rate", "word", "direction"])
        .error.mean()
        .unstack()
        .reset_index()
    )
    a["D"] = a.r - a.f
    save(path / "words.csv", a)
    save(
        path / "paired.csv",
        a.groupby(["N", "half", "rate"]).D.agg(["mean", "sem", "count"]).reset_index(),
    )
    rows = []
    for k, z in df[df.previous >= 0].groupby(
        ["N", "half", "direction", "previous", "sent"]
    ):
        x = z.received.dropna().to_numpy()
        rows.append(
            dict(zip(["N", "half", "direction", "previous", "sent"], k))
            | dict(
                n=len(z),
                error=z.error.mean(),
                angle=np.rad2deg(circular(np.deg2rad(x))) if len(x) else np.nan,
            )
        )
    save(path / "transitions.csv", rows)
