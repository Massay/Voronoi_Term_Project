"""Checkpoint tests. Run with pytest, or directly: python3 -m tests.test_checkpoints"""
import math
import random


# ---------------------------------------------------------------- helpers
def _dc_triangles(dcel):
    """Triangles as frozensets, extracted through the face pointers."""
    tris = set()
    for e in dcel.edge.values():
        if e.nxt is None or e.nxt.nxt is None:
            continue
        tri = frozenset([e.origin, e.dest, e.nxt.dest])
        if len(tri) == 3:
            tris.add(tri)
    return tris


def _hull_size(points):
    """Number of input points on the convex hull boundary (collinear ones included)."""
    from src.primitives import orient
    pts = sorted(points, key=lambda p: (p.x, p.y))

    def chain(seq):
        out = []
        for p in seq:
            while len(out) >= 2 and orient(out[-2], out[-1], p) < 0:
                out.pop()
            out.append(p)
        return out

    return len(chain(pts)) + len(chain(pts[::-1])) - 2


def _assert_delaunay(dcel, points):
    """Empty-circumcircle property, edge/triangle counts and face wiring."""
    from src.primitives import incircle, orient
    P = dcel.points
    tris = dcel.triangles()
    for a, b, c in tris:
        assert orient(P[a], P[b], P[c]) > 0
        scale = max(abs(P[v].x) + abs(P[v].y) for v in (a, b, c)) + 1.0
        for p in points:
            assert incircle(P[a], P[b], P[c], p) <= 1e-9 * scale ** 4, (a, b, c, p)
    n, h = len(points), _hull_size(points)
    if tris:
        assert len(tris) == 2 * n - 2 - h
        assert len(dcel.edge) // 2 == 3 * n - 3 - h
    for e in dcel.edge.values():
        assert e.twin.twin is e and e.onext.oprev is e
        if e.nxt is not None:
            assert e.nxt.nxt.nxt is e and e.nxt.prev is e


# ------------------------------------------------------------ checkpoints
def test_primitives():
    from src.primitives import Point, orient, incircle, circumcenter
    O = Point(0, 0); X = Point(1, 0); Y = Point(0, 1); D = Point(0.3, 0.3)
    assert orient(O, X, Y) > 0            # Y is left of O→X
    assert orient(O, Y, X) < 0            # X is right of O→Y
    assert orient(O, X, Point(2, 0)) == 0
    # Circumcircle of the right triangle is centered at (0.5, 0.5), radius √0.5
    assert incircle(O, X, Y, D) > 0                   # (0.3,0.3) is inside
    # The lab sheet uses (0.9, 0.9) as the "outside" point, but that point is
    # 0.566 from the center and so inside; (1.1, 1.1) is genuinely outside.
    assert incircle(O, X, Y, Point(0.9, 0.9)) > 0
    assert incircle(O, X, Y, Point(1.1, 1.1)) < 0     # outside
    assert incircle(O, X, Y, Point(1, 1)) == 0        # on the circle
    cc = circumcenter(O, X, Y)
    assert abs(cc.x - 0.5) < 1e-9 and abs(cc.y - 0.5) < 1e-9
    assert circumcenter(O, X, Point(2, 0)) is None
    print("Checkpoint 1.1 PASSED")


def test_bruteforce():
    from src.primitives import Point
    from src.bruteforce import brute_force_voronoi
    # Two sites on x-axis: bisector is x = 0.5
    P = [Point(0, 0, 0), Point(1, 0, 1)]
    cells = brute_force_voronoi(P, bbox_pad=1.0)
    for x, y in cells[0]:
        assert x <= 0.5 + 1e-9
    for x, y in cells[1]:
        assert x >= 0.5 - 1e-9
    print("Checkpoint 2.1 PASSED")


def test_bowyer_watson():
    from src.primitives import Point, incircle, orient
    from src.bowyer_watson import bowyer_watson
    random.seed(7)
    P = [Point(random.random(), random.random(), i) for i in range(40)]
    T = bowyer_watson(P)
    assert len(T) > 0
    used = {v for t in T for v in t}
    assert len(used) >= 30
    # Stronger than the sanity check: Euler count and empty circumcircles.
    assert used == set(range(40))
    assert len(T) == 2 * 40 - 2 - _hull_size(P)
    for a, b, c in T:
        assert orient(P[a], P[b], P[c]) > 0
        assert all(incircle(P[a], P[b], P[c], p) <= 1e-12 for p in P)
    print("Checkpoint 3.1 PASSED, triangles:", len(T))


def test_dcel():
    from src.primitives import Point
    from src.dcel import DCEL
    D = DCEL()
    for i, (x, y) in enumerate([(0, 0), (1, 0), (0, 1)]):
        D.add_vertex(Point(x, y, i))
    D.add_triangle(0, 1, 2)
    e01 = D.half_edge(0, 1)
    assert e01.nxt.origin == 1 and e01.nxt.dest == 2
    assert e01.prev.origin == 2 and e01.prev.dest == 0
    assert e01.twin.twin is e01
    print("Checkpoint 4.1 PASSED")


def test_base_cases():
    from src.primitives import Point
    from src.divide_conquer import base_case
    # Non-collinear triangle: 3 directed edges, 3 twins → 6 half-edges total
    P = [Point(0, 0, 0), Point(1, 0, 1), Point(0, 1, 2)]
    d, l, r = base_case(P)
    assert len(d.edge) == 6
    assert (l, r) == (0, 1)     # leftmost = (0,0), rightmost = (1,0)
    # Collinear: hull endpoints returned, middle vertex stays connected
    P = [Point(0, 0, 0), Point(1, 0, 1), Point(2, 0, 2)]
    d, l, r = base_case(P)
    assert (l, r) == (0, 2)
    assert set(d.undirected_edges()) == {(0, 1), (1, 2)}
    print("Checkpoint 5.1 PASSED")


def test_rotation():
    from src.primitives import Point
    from src.dcel import DCEL
    from src.divide_conquer import neighbors_ccw, next_ccw, next_cw
    d = DCEL()
    for i, (x, y) in enumerate([(0, 0), (1, 0), (0, 1)]):
        d.add_vertex(Point(x, y, i))
    d.add_triangle(0, 1, 2)
    nbrs = neighbors_ccw(d, 0)
    assert set(nbrs) == {1, 2}
    # Triangle is CCW 0→1→2→0, so at vertex 0 going CCW from 1 must be 2
    assert next_ccw(d, 0, 1) == 2
    assert next_ccw(d, 0, 2) == 1
    assert next_cw(d, 0, 2) == 1
    # A vertex with four neighbors inserted in scrambled order
    d = DCEL()
    for i, (x, y) in enumerate([(0, 0), (1, 0), (0, 1), (-1, 0), (0, -1)]):
        d.add_vertex(Point(x, y, i))
    for v in (3, 1, 4, 2):
        d.half_edge(0, v)
    assert [next_ccw(d, 0, v) for v in (1, 2, 3, 4)] == [2, 3, 4, 1]
    print("Checkpoint 6.1 PASSED")


def test_worked_example():
    """The hand trace from the lab sheet: two vertical triples."""
    from src.primitives import Point
    from src.divide_conquer import base_case, lower_tangent, merge
    L = [Point(0, 0, 0), Point(0, 1, 1), Point(0, 2, 2)]
    R = [Point(3, 0, 3), Point(3, 1, 4), Point(3, 2, 5)]
    dl, ll, lr = base_case(L)
    dr, rl, rr = base_case(R)
    assert lower_tangent(dl, lr, dr, rl) == (0, 3)
    d, left, right = merge(dl, ll, lr, dr, rl, rr)
    d.rebuild_faces()
    assert (left, right) == (0, 5)
    assert {(0, 3), (2, 5)} <= set(d.undirected_edges())    # both tangents
    assert len(d.triangles()) == 4
    _assert_delaunay(d, L + R)
    print("Checkpoint 6.1b PASSED (worked example)")


def test_dc_matches_bowyer_watson():
    from src.primitives import Point
    from src.bowyer_watson import bowyer_watson
    from src.divide_conquer import divide_and_conquer
    random.seed(42)
    for trial in range(200):
        n = random.randint(3, 20)
        P = [Point(random.random(), random.random(), i) for i in range(n)]
        P.sort(key=lambda p: (p.x, p.y))
        T_bw = {frozenset(t) for t in bowyer_watson(P)}
        dcel, _, _ = divide_and_conquer(P)
        T_dc = _dc_triangles(dcel)
        if T_bw != T_dc:
            print(f"MISMATCH on trial {trial}: n={n}")
            print("  BW:", sorted(map(sorted, T_bw)))
            print("  DC:", sorted(map(sorted, T_dc)))
            assert False
    print("Checkpoint 6.2 PASSED (200 random inputs match Bowyer–Watson)")


def test_dc_larger_inputs():
    """Larger random inputs: oracle agreement plus structural invariants."""
    from src.primitives import Point
    from src.bowyer_watson import bowyer_watson
    from src.divide_conquer import divide_and_conquer
    for n in (50, 200, 500):
        rng = random.Random(n)
        P = [Point(rng.uniform(0, 100), rng.uniform(0, 100), i) for i in range(n)]
        dcel, _, _ = divide_and_conquer(P)
        assert _dc_triangles(dcel) == {frozenset(t) for t in bowyer_watson(P)}
        _assert_delaunay(dcel, P)
    print("Checkpoint 6.3 PASSED")


def test_dc_degenerate_inputs():
    """Collinear, cocircular and duplicate-x inputs (no unique triangulation,
    so check the Delaunay property instead of comparing to the oracle)."""
    from src.primitives import Point
    from src.divide_conquer import divide_and_conquer, delaunay

    def run(coords):
        P = [Point(float(x), float(y), i) for i, (x, y) in enumerate(coords)]
        dcel, _, _ = divide_and_conquer(P)
        _assert_delaunay(dcel, P)
        return dcel

    # All collinear: a path, no triangles
    for coords in ([(i, 0) for i in range(7)], [(0, i) for i in range(7)], [(i, 2 * i) for i in range(7)]):
        d = run(coords)
        assert d.triangles() == [] and len(d.edge) // 2 == 6
    # Cocircular square: one of the two diagonals
    assert len(run([(0, 0), (1, 0), (1, 1), (0, 1)]).triangles()) == 2
    # Integer grids: many cocircular quadruples and collinear hull points
    for k in (3, 5, 8):
        run([(i, j) for i in range(k) for j in range(k)])
    # Points on a circle plus the center
    run([(0, 0)] + [(math.cos(2 * math.pi * i / 12), math.sin(2 * math.pi * i / 12)) for i in range(12)])
    # Single point, pair, duplicates dropped by the convenience wrapper
    assert len(run([(0, 0)]).edge) == 0
    assert len(run([(0, 0), (1, 1)]).edge) == 2
    assert len(delaunay([(0, 0), (1, 0), (0, 1), (1, 0), (0, 0)]).triangles()) == 1
    print("Checkpoint 6.4 PASSED")


def test_voronoi_matches_bruteforce():
    """Every finite brute-force cell vertex is a Delaunay circumcenter and
    vice versa (inside the clipping box)."""
    from src.primitives import Point
    from src.bruteforce import brute_force_voronoi, bounding_box
    from src.divide_conquer import divide_and_conquer
    from src.voronoi import voronoi_vertices, voronoi_from_delaunay, voronoi_edges
    random.seed(5)
    for trial in range(60):
        n = random.randint(3, 15)
        P = [Point(random.random(), random.random(), i) for i in range(n)]
        dcel, _, _ = divide_and_conquer(P)
        xmin, xmax, ymin, ymax = bounding_box(P)
        tol = 1e-6 * (xmax - xmin)

        def interior(q, margin):
            return xmin + margin < q[0] < xmax - margin and ymin + margin < q[1] < ymax - margin

        def close(q, pts):
            return any(math.hypot(q[0] - x, q[1] - y) < tol for x, y in pts)

        cells = brute_force_voronoi(P)
        bf = [q for poly in cells.values() for q in poly if interior(q, tol)]
        dc = list(voronoi_vertices(dcel).values())
        assert all(close(q, dc) for q in bf), trial
        assert all(close(q, bf) for q in dc if interior(q, 10 * tol)), trial

        # Per-cell agreement, and Voronoi edge count = Delaunay edge count
        dc_cells = voronoi_from_delaunay(dcel)
        for i, poly in cells.items():
            assert all(close(q, dc_cells[i]) for q in poly if interior(q, tol)), trial
        segments, rays = voronoi_edges(dcel)
        assert len(segments) + len(rays) == len(dcel.edge) // 2
    print("Checkpoint 7.1 PASSED (Voronoi dual matches brute force)")


def test_voronoi_dcel():
    """The Voronoi DCEL: every finite vertex is equidistant from its three
    sites and no site is closer; cells are closed cycles of consistent edges."""
    from src.primitives import Point
    from src.divide_conquer import divide_and_conquer
    from src.voronoi import voronoi_dcel
    for n, seed in ((3, 0), (4, 1), (12, 2), (60, 3), (200, 4)):
        rng = random.Random(seed)
        P = [Point(rng.random(), rng.random(), i) for i in range(n)]
        dcel, _, _ = divide_and_conquer(P)
        vor = voronoi_dcel(dcel)
        assert len(vor.vertices) == len(dcel.triangles())
        assert len(vor.half_edges) == len(dcel.edge)
        assert set(vor.faces) == set(range(n))
        for tri, (x, y) in vor.vertices.items():
            r = [math.hypot(x - P[v].x, y - P[v].y) for v in tri]
            assert max(r) - min(r) <= 1e-7 * max(1.0, r[0])
            assert all(math.hypot(x - p.x, y - p.y) >= r[0] * (1 - 1e-9) - 1e-12 for p in P)
        for (u, v), h in vor.half_edges.items():
            assert h.site == u and h.twin.site == v and h.twin.twin is h
            assert h.origin == h.twin.dest and h.dest == h.twin.origin
            assert h.nxt.prev is h and h.nxt.site == u
            assert h.dest == h.nxt.origin               # consecutive edges meet (None = infinity)
            assert (h.direction is not None) == (h.origin is None or h.dest is None)
        unbounded = 0
        for site in range(n):
            cell = vor.cell(site)
            assert len(cell) == sum(1 for _ in dcel.ring(site))
            unbounded += any(h.dest is None for h in cell)
        assert unbounded == _hull_size(P)               # unbounded cells = hull sites
    print("Checkpoint 7.2 PASSED (Voronoi DCEL)")


def test_emst_matches_bruteforce():
    from src.primitives import Point
    from src.bowyer_watson import bowyer_watson
    from src.emst import emst_from_dcel
    from src.dcel import DCEL
    random.seed(11)
    P = [Point(random.random(), random.random(), i) for i in range(50)]
    dcel = DCEL()
    for p in P:
        dcel.add_vertex(p)
    for (a, b, c) in bowyer_watson(P):
        dcel.add_triangle(a, b, c)
    emst_d = sorted(w for _, _, w in emst_from_dcel(dcel))
    # Brute-force Prim
    n = len(P)
    in_tree = [False] * n
    best = [float('inf')] * n
    best[0] = 0
    total = []
    for _ in range(n):
        u = min((i for i in range(n) if not in_tree[i]), key=lambda i: best[i])
        in_tree[u] = True
        if best[u] > 0:
            total.append(best[u])
        for v in range(n):
            if not in_tree[v]:
                d = math.hypot(P[u].x - P[v].x, P[u].y - P[v].y)
                if d < best[v]:
                    best[v] = d
    emst_p = sorted(total)
    assert len(emst_d) == len(emst_p) == n - 1
    for a, b in zip(emst_d, emst_p):
        assert abs(a - b) < 1e-9
    print("Checkpoint 8.1 PASSED: Delaunay EMST == brute-force EMST")


def test_emst_from_divide_conquer():
    """End to end: divide-and-conquer Delaunay → Kruskal equals Prim."""
    from src.primitives import Point
    from src.divide_conquer import divide_and_conquer
    from src.emst import emst_from_dcel, emst_prim
    for n in (2, 10, 50, 150, 300):
        rng = random.Random(100 + n)
        P = [Point(rng.uniform(0, 100), rng.uniform(0, 100), i) for i in range(n)]
        dcel, _, _ = divide_and_conquer(P)
        kruskal = sorted(w for _, _, w in emst_from_dcel(dcel))
        prim = sorted(w for _, _, w in emst_prim(P))
        assert len(kruskal) == len(prim) == n - 1
        assert all(abs(a - b) < 1e-9 for a, b in zip(kruskal, prim))
    print("Checkpoint 8.2 PASSED")


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
    print("ALL CHECKPOINTS PASSED")
