"""Empirical scaling of the divide-and-conquer Delaunay/Voronoi construction.

Fits T(n) = c * n log2 n + b, compares against the O(n^2) Bowyer–Watson
oracle on small inputs, and cross-checks the Delaunay EMST against Prim.

Besides the console table it writes, into code/results/:
    timings.csv            raw mean timings
    runtime_scaling.svg    log-log runtime of both algorithms
    nlogn_fit.svg          divide-and-conquer time against n log2 n with the fit

Run from code/:  python3 -m benchmarks.run_experiments
"""
import csv
import math
import os
import random
import time

from benchmarks.svg_plot import Series, line_chart, TEXT_SECONDARY

from src.bowyer_watson import bowyer_watson
from src.divide_conquer import divide_and_conquer
from src.emst import emst_from_dcel, emst_prim
from src.primitives import Point
from src.voronoi import voronoi_from_delaunay

# The brief asks for n = 10^2, 10^3, 10^4, 10^5 with at least 5 trials each;
# the intermediate sizes make the fit and the plots more informative.
SIZES = [100, 300, 1000, 3000, 10000, 30000, 100000]
BW_SIZES = [250, 500, 1000, 2000]
SEEDS = 5
RESULTS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")


def random_points(n: int, seed: int):
    rng = random.Random(seed)
    return [Point(rng.random(), rng.random(), i) for i in range(n)]


def mean_time(fn, n: int) -> float:
    total = 0.0
    for s in range(SEEDS):
        pts = random_points(n, 1000 * n + s)
        t0 = time.perf_counter()
        fn(pts)
        total += time.perf_counter() - t0
    return total / SEEDS


def linear_fit(xs, ys):
    """Least squares y = slope * x + intercept; returns (slope, intercept, R^2)."""
    x_bar, y_bar = sum(xs) / len(xs), sum(ys) / len(ys)
    slope = sum((x - x_bar) * (y - y_bar) for x, y in zip(xs, ys)) / sum((x - x_bar) ** 2 for x in xs)
    intercept = y_bar - slope * x_bar
    ss_res = sum((y - (slope * x + intercept)) ** 2 for x, y in zip(xs, ys))
    ss_tot = sum((y - y_bar) ** 2 for y in ys)
    return slope, intercept, 1.0 - ss_res / ss_tot


def run_benchmarks():
    print("Divide-and-conquer Delaunay + Voronoi dualization (sort included)")
    print(f"{'n':>8} | {'n log2 n':>12} | {'mean time (s)':>14} | {'T / (n log2 n)':>15}")
    print("-" * 60)
    xs, ys = [], []
    for n in SIZES:
        t = mean_time(lambda pts: voronoi_from_delaunay(divide_and_conquer(pts)[0]), n)
        nlogn = n * math.log2(n)
        xs.append(nlogn)
        ys.append(t)
        print(f"{n:8d} | {nlogn:12.1f} | {t:14.6f} | {t / nlogn:15.3e}")
    slope, intercept, r2 = linear_fit(xs, ys)
    print("-" * 60)
    print(f"Fit against n log2 n: T(n) = {slope:.4e} * n log2 n + {intercept:.4e},  R^2 = {r2:.6f}")
    # Log-log slope: ~1 for n log n (slightly above), 2 for quadratic.
    k_dc, _, _ = linear_fit([math.log(n) for n in SIZES], [math.log(y) for y in ys])
    print(f"Log-log slope (empirical exponent): {k_dc:.3f}")

    print("\nBowyer–Watson oracle, O(n^2)")
    print(f"{'n':>8} | {'mean time (s)':>14} | {'T / n^2':>12}")
    print("-" * 42)
    bw = []
    for n in BW_SIZES:
        t = mean_time(bowyer_watson, n)
        bw.append(t)
        print(f"{n:8d} | {t:14.6f} | {t / n ** 2:12.3e}")
    k_bw, _, _ = linear_fit([math.log(n) for n in BW_SIZES], [math.log(y) for y in bw])
    print(f"Log-log slope (empirical exponent): {k_bw:.3f}")

    os.makedirs(RESULTS, exist_ok=True)
    with open(os.path.join(RESULTS, "timings.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["algorithm", "n", "mean_seconds", "seeds"])
        w.writerows(["divide_and_conquer", n, f"{t:.6f}", SEEDS] for n, t in zip(SIZES, ys))
        w.writerows(["bowyer_watson", n, f"{t:.6f}", SEEDS] for n, t in zip(BW_SIZES, bw))
    line_chart(
        os.path.join(RESULTS, "runtime_scaling.svg"),
        "Runtime scaling on uniform random sites",
        f"Mean of {SEEDS} seeds per size, log-log axes; slope = empirical exponent",
        "number of sites n", "time (s)",
        [Series("Divide-and-conquer", list(zip(SIZES, ys)),
                label=f"Divide-and-conquer\nslope {k_dc:.2f}"),
         Series("Bowyer–Watson", list(zip(BW_SIZES, bw)),
                label=f"Bowyer–Watson\nslope {k_bw:.2f}")],
        log=True)
    line_chart(
        os.path.join(RESULTS, "nlogn_fit.svg"),
        "Divide-and-conquer time is linear in n log₂ n",
        f"Measured mean times and least-squares line, R² = {r2:.4f}",
        "n log₂ n", "time (s)",
        [Series("Least-squares fit", [(0, intercept), (xs[-1], slope * xs[-1] + intercept)],
                label=f"least-squares fit: {slope * 1e6:.2f} µs · n log₂ n", markers=False, dashed=True,
                color=TEXT_SECONDARY),
         Series("Measured", list(zip(xs, ys)), label="measured mean time", line=False)],
        legend=True)
    print(f"\nWrote timings.csv, runtime_scaling.svg, nlogn_fit.svg to {RESULTS}")

    pts = random_points(1000, 2026)
    t0 = time.perf_counter()
    kruskal = emst_from_dcel(divide_and_conquer(pts)[0])
    t1 = time.perf_counter()
    prim = emst_prim(pts)
    t2 = time.perf_counter()
    w_k, w_p = sum(w for _, _, w in kruskal), sum(w for _, _, w in prim)
    assert len(kruskal) == len(prim) == len(pts) - 1
    print(f"\nEMST (n=1000): Delaunay+Kruskal weight {w_k:.10f} in {t1 - t0:.3f}s, "
          f"Prim weight {w_p:.10f} in {t2 - t1:.3f}s, diff {abs(w_k - w_p):.2e}")


if __name__ == "__main__":
    run_benchmarks()
