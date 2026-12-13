"""Native bridge. All event times and windows are in carrier cycles."""

import ctypes as ct
import json, os, subprocess, hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd

C = {}
base = np.column_stack((np.arange(6) * 12.0, np.zeros((6, 2))))
models = ["oseen", "blake"]
families = ["spacing", "axes", "planar"]
batches = [m + "_" + k for m in models for k in families]
tau = 2 * np.pi
D, I = ct.c_double, ct.c_int
A = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")


class Params(ct.Structure):
    _fields_ = [(s, D) for s in "a eta A eps kx ky alpha beta dt feedback h".split()]


def init(cfg, out):
    global lib, root
    root = Path(out)
    C.clear()
    C.update(cfg)
    src = Path("core/engine.cpp")
    obj = src.with_suffix(".so").resolve()
    if not obj.exists() or obj.stat().st_mtime_ns < src.stat().st_mtime_ns:
        temp = obj.with_suffix(".tmp" + str(os.getpid()))
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-O3",
                "-std=c++17",
                "-shared",
                "-fPIC",
                str(src),
                "-o",
                str(temp),
            ],
            check=True,
        )
        temp.replace(obj)
    lib = ct.CDLL(str(obj))
    lib.tensor.argtypes = [Params, A, I, A]
    lib.simulate.argtypes = [Params, A, I, I, I, D, D, D, ct.c_uint32, A, I, A, I]


def seed(*keys):
    return int.from_bytes(
        hashlib.blake2s(str((C["seed"], *keys)).encode(), digest_size=4).digest(),
        "little",
    )


def save(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".part")
    if path.suffix == ".json":
        tmp.write_text(json.dumps(data, indent=2, allow_nan=False))
    else:
        pd.DataFrame(data).to_csv(tmp, index=False)
    tmp.replace(path)


def table(path, jobs, fn, chunk=48):
    """Each job returns a list of records. Resume at complete chunks."""
    if path.exists():
        return pd.read_csv(path)
    jobs = list(jobs)
    parts = []
    with ThreadPoolExecutor(C["workers"]) as pool:
        for i in range(0, len(jobs), chunk):
            part = path.parent / ("." + path.stem) / f"{i}.csv"
            if not part.exists():
                save(
                    part,
                    [r for block in pool.map(fn, jobs[i : i + chunk]) for r in block],
                )
            parts.append(part)
    df = pd.concat([pd.read_csv(p) for p in parts], ignore_index=True)
    save(path, df)
    for p in parts:
        p.unlink()
    parts[0].parent.rmdir()
    return df


def tensor(g, m, **kwargs):
    a = np.zeros((13, 12))
    code = lib.tensor(
        Params(**(C["physics"] | kwargs)),
        np.ascontiguousarray(g[:, :2], float),
        m == "blake",
        a,
    )
    if code:
        raise ValueError(code)
    return a[:12], a[12]


def sim(g, m, s, F, f, key, N=0, phase=None, **kwargs):
    p = Params(**(C["physics"] | kwargs))
    assert m in models and g.shape in ((6, 3), (1, 3)) and N >= 0 and f > 0
    if phase is None:
        phase = np.zeros(C["settle"] + C["observe"] + 4)
    phase = np.ascontiguousarray(phase, float)
    kBT = (N * p.A) ** 2 * 3 * np.pi * p.eta * p.a * C.get("fref", f)
    cap = len(phase) * len(g) * 6
    for _ in range(6):
        a = np.empty((cap, 3))
        n = lib.simulate(
            p,
            np.ascontiguousarray(g, float),
            len(g),
            m == "blake",
            s,
            F,
            f,
            kBT,
            key,
            phase,
            len(phase),
            a,
            cap,
        )
        if n >= 0:
            return a[:n]
        if n != -3:
            raise Invalid(n)
        cap *= 2
    raise Invalid(-3)


class Invalid(Exception):
    pass


def crossings(a, i, kind=0):
    return a[(a[:, 1] == i) & (a[:, 2] == kind), 0]


def lag(a, i, t):
    x = crossings(a, i)
    if len(x) < 2:
        return np.full_like(t, np.nan, dtype=float)
    return tau * (np.interp(t, x, np.arange(len(x)), left=np.nan, right=np.nan) - t)


def slips(y):
    ref = y[0]
    hits = []
    for j, v in enumerate(y):
        while abs(v - ref) >= tau + 0.2:
            d = np.sign(v - ref)
            hits.append((j, d))
            ref += d * tau
    return hits


def measure(a, i, duration, detail=True):
    t = C["settle"] + np.arange(duration * C["samples"] + 1) / C["samples"]
    y = lag(a, i, t)
    if not np.isfinite(y).all():
        raise Invalid(-5)
    z = np.exp(1j * y[:-1]).mean()
    res = dict(R=abs(z), lag=np.angle(z), mismatch=(y[-1] - y[0]) / (tau * duration))
    if detail:
        h = slips(y) if np.ptp(y) >= tau + 0.2 else []
        res.update(
            slips=len(h),
            first=h[0][0] / C["samples"] if h else duration,
            signed=sum(v for _, v in h) / duration,
            rate=len(h) / duration,
            locked=int(
                abs(z) >= C["Rmin"] and abs(res["mismatch"]) <= C["mismatch"] and not h
            ),
        )
    return res


def pair(g, m, F, f, key, N=0, duration=None, fast=False, **kw):
    L = duration or C["observe"]
    row = {"seed": key, "valid": 1, "code": 0}
    for d, s in [("f", 0), ("r", 5)]:
        try:
            a = sim(g, m, s, F, f, key, N, np.zeros(C["settle"] + L + 4), **kw)
            for i in ([5 - s] if fast else range(6)):
                stats = measure(a, i, L, not fast)
                if i == 5 - s:
                    row.update({d + "_" + k: v for k, v in stats.items()})
                if not fast:
                    row.update({f"{d}{i}_{k}": v for k, v in stats.items()})
                    if i == s:
                        row[d + "_src"] = stats["locked"]
        except Invalid as e:
            return dict(seed=key, valid=0, code=e.args[0], loss=np.nan, D=np.nan)
    x, y = row["f_R"], row["r_R"]
    return row | dict(loss=(1 - x) ** 2 + y * y, D=x - y)
