"""Correctness log: validate the divide-and-conquer output on many inputs.

Every trial builds the Delaunay triangulation by divide-and-conquer and checks

    delaunay  every triangle is CCW with an empty circumcircle (exact
              predicates), and the triangle/edge counts match Euler's formula
              (2n-2-h triangles, 3n-3-h edges for h sites on the hull)
    oracle    the triangle set equals Bowyer–Watson's            (n <= 400;
              skipped on degenerate inputs, where it is not unique)
    voronoi   the dual's vertices equal the vertices of the brute-force
              half-plane-clipped Voronoi cells                   (n <= 200)
    emst      Kruskal on the Delaunay edges gives n-1 edges with the same
              total weight as Prim on the complete graph

Writes code/results/correctness_log.txt and exits non-zero on any failure.

Run from code/:  python3 -m benchmarks.correctness_log
"""
import math
import os
import random
import sys

from src.bowyer_watson import bowyer_watson
from src.bruteforce import bounding_box, brute_force_voronoi
from src.divide_conquer import divide_and_conquer
from src.emst import emst_from_dcel, emst_prim
from src.primitives import Point, incircle, orient
from src.voronoi import voronoi_vertices

RESULTS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
ORACLE_MAX_N = 400
BRUTE_FORCE_MAX_N = 200


# ------------------------------------------------------------ input families
def uniform(rng, n):
    return [(rng.random(), rng.random()) for _ in range(n)]


def clustered(rng, n):
    centers = [(rng.random(), rng.random()) for _ in range(4)]
    return [(cx + rng.gauss(0, 0.02), cy + rng.gauss(0, 0.02))
            for cx, cy in (rng.choice(centers) for _ in range(n))]


def lattice(rng, n):
    k = max(2, math.isqrt(n))
    return [(float(rng.randint(0, k)), float(rng.randint(0, k))) for _ in range(n)]


def circle(rng, n):
    return [(0.0, 0.0)] + [(math.cos(2 * math.pi * i / (n - 1)), math.sin(2 * math.pi * i / (n - 1)))
                           for i in range(n - 1)]


def collinear(rng, n):
    dx, dy = rng.choice([(1, 0), (0, 1), (1, 2), (3, -1)])
    ts = rng.sample(range(-5 * n, 5 * n), n)
    return [(float(t * dx), float(t * dy)) for t in ts]


def shared_x(rng, n):
    """Many sites on the same vertical lines: stresses the lexicographic split."""
    return [(float(rng.randint(0, 4)), rng.random()) for _ in range(n)]


# (name, generator, in general position?, sizes)
FAMILIES = [
    ("uniform", uniform, True, [3, 4, 5, 8, 16, 33, 60, 100, 200, 500, 1000]),
    ("clustered", clustered, True, [10, 40, 100, 200, 400]),
    ("shared-x", shared_x, True, [10, 40, 100, 200]),
    ("lattice", lattice, False, [9, 25, 100, 200, 400]),
    ("circle", circle, False, [5, 13, 33, 100, 200]),
    ("collinear", collinear, False, [3, 4, 10, 100, 200]),
]
SEEDS = 5


# ------------------------------------------------------------------- checks
def hull_size(points):
    pts = sorted(points, key=lambda p: (p.x, p.y))

    def chain(seq):
        out = []
        for p in seq:
            while len(out) >= 2 and orient(out[-2], out[-1], p) < 0:
                out.pop()
            out.append(p)
        return out

    return len(chain(pts)) + len(chain(pts[::-1])) - 2


def check_delaunay(dcel, points):
    P = dcel.points
    tris = dcel.triangles()
    for a, b, c in tris:
        if orient(P[a], P[b], P[c]) <= 0:
            return False
        if any(incircle(P[a], P[b], P[c], p) > 0 for p in points):
            return False
    n, h = len(points), hull_size(points)
    if tris:
        return len(tris) == 2 * n - 2 - h and len(dcel.edge) // 2 == 3 * n - 3 - h
    return len(dcel.edge) // 2 == n - 1          # all collinear: a path


def check_oracle(dcel, points):
    return {frozenset(t) for t in dcel.triangles()} == {frozenset(t) for t in bowyer_watson(points)}


def check_voronoi(dcel, points):
    xmin, xmax, ymin, ymax = bounding_box(points)
    tol = 1e-6 * (xmax - xmin)

    def interior(q, margin):
        return xmin + margin < q[0] < xmax - margin and ymin + margin < q[1] < ymax - margin

    def close(q, pts):
        return any(math.hypot(q[0] - x, q[1] - y) < tol for x, y in pts)

    bf = [q for poly in brute_force_voronoi(points).values() for q in poly if interior(q, tol)]
    dc = list(voronoi_vertices(dcel).values())
    return all(close(q, dc) for q in bf) and all(close(q, bf) for q in dc if interior(q, 10 * tol))


def check_emst(dcel, points):
    kruskal = emst_from_dcel(dcel)
    prim = emst_prim(points)
    w_k, w_p = sum(w for *_, w in kruskal), sum(w for *_, w in prim)
    return len(kruskal) == len(points) - 1 and abs(w_k - w_p) <= 1e-9 * max(1.0, w_p)


def run():
    lines = []
    totals = {"delaunay": [0, 0], "oracle": [0, 0], "voronoi": [0, 0], "emst": [0, 0]}
    header = f"{'family':<10} {'n':>5} {'seed':>4} {'sites':>5} {'tri':>5}  {'delaunay':<8} {'oracle':<6} {'voronoi':<7} {'emst':<4}"
    lines += [header, "-" * len(header)]
    failures = 0
    for name, gen, general, sizes in FAMILIES:
        for n in sizes:
            for seed in range(SEEDS):
                rng = random.Random(f"{name}-{n}-{seed}")
                coords = list(dict.fromkeys(gen(rng, n)))        # distinct, order kept
                points = [Point(x, y, i) for i, (x, y) in enumerate(coords)]
                dcel, _, _ = divide_and_conquer(points)
                m = len(points)
                checks = {
                    "delaunay": check_delaunay(dcel, points),
                    "oracle": check_oracle(dcel, points) if general and m <= ORACLE_MAX_N else None,
                    "voronoi": check_voronoi(dcel, points) if m <= BRUTE_FORCE_MAX_N else None,
                    "emst": check_emst(dcel, points),
                }
                cells = []
                for key, ok in checks.items():
                    if ok is None:
                        cells.append("-")
                        continue
                    totals[key][0] += ok
                    totals[key][1] += 1
                    failures += not ok
                    cells.append("PASS" if ok else "FAIL")
                lines.append(f"{name:<10} {n:>5} {seed:>4} {m:>5} {len(dcel.triangles()):>5}  "
                             f"{cells[0]:<8} {cells[1]:<6} {cells[2]:<7} {cells[3]:<4}")
    lines.append("-" * len(header))
    trials = totals["delaunay"][1]
    lines.append(f"{trials} trials. Passed: " + ", ".join(f"{k} {p}/{t}" for k, (p, t) in totals.items()))
    lines.append("'-' = check not applicable (oracle: degenerate input or n > "
                 f"{ORACLE_MAX_N}; voronoi: n > {BRUTE_FORCE_MAX_N}). 'sites' = distinct sites.")
    lines.append("RESULT: " + ("ALL CHECKS PASSED" if failures == 0 else f"{failures} CHECKS FAILED"))

    os.makedirs(RESULTS, exist_ok=True)
    path = os.path.join(RESULTS, "correctness_log.txt")
    with open(path, "w", encoding="utf-8") as f:
        f.write("Correctness log — divide-and-conquer Delaunay/Voronoi and EMST\n")
        f.write("Generated by: python3 -m benchmarks.correctness_log (deterministic seeds)\n\n")
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines[-3:]))
    print(f"Wrote {path}")
    return failures


if __name__ == "__main__":
    sys.exit(1 if run() else 0)
