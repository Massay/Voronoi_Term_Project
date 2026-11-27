"""Empirical scaling of the divide-and-conquer Delaunay/Voronoi construction.

Fits T(n) = c * n log2 n + b, compares against the O(n^2) Bowyer–Watson
oracle on small inputs, and cross-checks the Delaunay EMST against Prim.

Run from code/:  python3 -m benchmarks.run_experiments
"""
import math
import random
import time

from src.bowyer_watson import bowyer_watson
from src.divide_conquer import divide_and_conquer
from src.emst import emst_from_dcel, emst_prim
from src.primitives import Point
from src.voronoi import voronoi_from_delaunay

SIZES = [250, 500, 1000, 2500, 5000, 10000, 20000]
BW_SIZES = [250, 500, 1000, 2000]
SEEDS = 3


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
    k, _, _ = linear_fit([math.log(n) for n in SIZES], [math.log(y) for y in ys])
    print(f"Log-log slope (empirical exponent): {k:.3f}")

    print("\nBowyer–Watson oracle, O(n^2)")
    print(f"{'n':>8} | {'mean time (s)':>14} | {'T / n^2':>12}")
    print("-" * 42)
    bw = []
    for n in BW_SIZES:
        t = mean_time(bowyer_watson, n)
        bw.append(t)
        print(f"{n:8d} | {t:14.6f} | {t / n ** 2:12.3e}")
    k, _, _ = linear_fit([math.log(n) for n in BW_SIZES], [math.log(y) for y in bw])
    print(f"Log-log slope (empirical exponent): {k:.3f}")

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
