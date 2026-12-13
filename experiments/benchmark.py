from core.model import *
import time


def benchmark(path):
    rows = []
    for m in models:
        for dt in [C["physics"]["dt"], C["physics"]["dt"] / 2]:
            for N in (0, 0.05):
                start = time.perf_counter()
                r = pair(base, m, 3, 5.41375, seed("benchmark"), N, dt=dt)
                sec = time.perf_counter() - start
                rows.append(
                    dict(
                        model=m,
                        dt=dt,
                        N=N,
                        seconds=sec,
                        estimated_search_core_hours=(
                            sec
                            * 3
                            * C["chains"]
                            * (1 + C["iterations"])
                            * C["search_repeats"]
                            / 3600
                            if not N
                            else np.nan
                        ),
                    )
                    | r
                )
                print(m, dt, N, round(sec, 4), "seconds per pair")
    save(path / "timings.csv", rows)
