"""Divide-and-conquer Delaunay construction (Guibas & Stolfi 1985, §4).

Design:
    divide_and_conquer(points) returns (DCEL, leftmost_vertex_id, rightmost_vertex_id)
    where the DCEL holds the Delaunay triangulation of those points.

"Leftmost" / "rightmost" always mean lexicographic order on (x, y), so the
left and right halves of a split are separated even when x-coordinates tie.
"""
from typing import List, Optional, Sequence, Tuple

from .dcel import DCEL, HalfEdge
from .primitives import Point, incircle, orient


# ------------------------------------------------------------------ divide
def base_case(points: List[Point]) -> Tuple[DCEL, int, int]:
    """Handle |points| ≤ 3 explicitly.

    - 1 point: empty DCEL, left = right = that vertex.
    - 2 points: single edge, left = smaller, right = larger.
    - 3 points:
        * non-collinear: single triangle.
        * collinear: the path a–b–c (both edges are Delaunay; the middle
          vertex must stay connected or the merge can never reach it).
    """
    assert 1 <= len(points) <= 3
    d = DCEL()
    for p in points:
        d.add_vertex(p)
    if len(points) == 1:
        return d, points[0].id, points[0].id
    if len(points) == 2:
        a, b = points
        d.half_edge(a.id, b.id)
        if a.x < b.x or (a.x == b.x and a.y <= b.y):
            return d, a.id, b.id
        return d, b.id, a.id
    # 3 points — ensure sorted by x then y
    a, b, c = sorted(points, key=lambda p: (p.x, p.y))
    s = orient(a, b, c)
    if s > 0:
        d.add_triangle(a.id, b.id, c.id)
    elif s < 0:
        d.add_triangle(a.id, c.id, b.id)
    else:
        d.half_edge(a.id, b.id)
        d.half_edge(b.id, c.id)
    return d, a.id, c.id


def _recurse(points: List[Point]) -> Tuple[DCEL, int, int]:
    if len(points) <= 3:
        return base_case(points)
    mid = len(points) // 2
    dcl, l_left, l_right = _recurse(points[:mid])
    dcr, r_left, r_right = _recurse(points[mid:])
    return merge(dcl, l_left, l_right, dcr, r_left, r_right)


def divide_and_conquer(points: Sequence[Point]) -> Tuple[DCEL, int, int]:
    """Delaunay triangulation of distinct points with distinct ids.

    Returns (dcel, leftmost_id, rightmost_id). Triangle faces are wired
    (nxt/prev); half-edges facing the unbounded face have nxt = None.
    """
    if not points:
        raise ValueError("need at least one point")
    pts = sorted(points, key=lambda p: (p.x, p.y))
    dcel, left, right = _recurse(pts)
    dcel.rebuild_faces()
    return dcel, left, right


def delaunay(coords: Sequence[Tuple[float, float]]) -> DCEL:
    """Convenience wrapper: Delaunay DCEL of raw (x, y) tuples.

    Vertex ids are indices into `coords`; exact duplicates are dropped
    (the first occurrence keeps its index).
    """
    seen = set()
    pts = []
    for i, (x, y) in enumerate(coords):
        if (x, y) not in seen:
            seen.add((x, y))
            pts.append(Point(float(x), float(y), i))
    return divide_and_conquer(pts)[0]


# ------------------------------------------------------- rotational system
def neighbors_ccw(dcel: DCEL, v: int) -> List[int]:
    """Return v's neighbors in CCW order (starting point is arbitrary)."""
    return [e.dest for e in dcel.ring(v)]


def next_ccw(dcel: DCEL, v: int, u: int) -> Optional[int]:
    """Return the neighbor of v that is CCW-next from direction v→u."""
    e = dcel.edge.get((v, u))
    if e is None or e.onext is e:
        return None
    return e.onext.dest


def next_cw(dcel: DCEL, v: int, u: int) -> Optional[int]:
    """Return the neighbor of v that is CW-next from direction v→u."""
    e = dcel.edge.get((v, u))
    if e is None or e.oprev is e:
        return None
    return e.oprev.dest


# ------------------------------------------------------------------- merge
def _lower_tangent(P, ldi: HalfEdge, rdi: HalfEdge) -> Tuple[HalfEdge, HalfEdge]:
    """Walk to the lower common tangent.

    ldi: hull edge leaving the rightmost vertex of L, hull interior on its right.
    rdi: hull edge leaving the leftmost vertex of R, hull interior on its left.
    On return, ldi.origin—rdi.origin is the lower common tangent.
    """
    while True:
        if orient(P[ldi.origin], P[ldi.dest], P[rdi.origin]) > 0:
            ldi = ldi.twin.oprev        # advance along L's hull
        elif orient(P[rdi.origin], P[rdi.dest], P[ldi.origin]) < 0:
            rdi = rdi.twin.onext        # advance along R's hull
        else:
            return ldi, rdi


def lower_tangent(dl: DCEL, l_right: int, dr: DCEL, r_left: int) -> Tuple[int, int]:
    """Find the lower common tangent between two separated Delaunay
    triangulations. Returns (ll, rr) with ll on the left structure and rr on
    the right structure: every other site lies on or above the line ll→rr."""
    P = dl.points if dl is dr else {**dl.points, **dr.points}
    ldi, rdi = _lower_tangent(P, dl.hull_edge_cw(l_right), dr.hull_edge_ccw(r_left))
    return ldi.origin, rdi.origin


def merge(dl: DCEL, l_left: int, l_right: int,
          dr: DCEL, r_left: int, r_right: int) -> Tuple[DCEL, int, int]:
    """Zipper merge. Returns (merged_dcel, leftmost, rightmost).

    Every vertex of dl must be lexicographically smaller than every vertex
    of dr, and both must contain at least one edge. dr is fused into dl.
    """
    # --- Fuse the two DCELs into one (half-edge objects are reused) ---
    if dr is not dl:
        dl.points.update(dr.points)
        dl.edge.update(dr.edge)
        dl.out.update(dr.out)
    d, P = dl, dl.points

    ldi, rdi = _lower_tangent(P, d.hull_edge_cw(l_right), d.hull_edge_ccw(r_left))

    # Initial bridge = lower common tangent, directed R → L.
    base = d.connect(rdi.twin, ldi)

    def valid(e: HalfEdge) -> bool:
        """Is e.dest strictly above the bridge?"""
        return orient(P[e.dest], P[base.dest], P[base.origin]) > 0

    # --- Zipper upward ---
    while True:
        ll, rr = P[base.dest], P[base.origin]

        # L candidate: first edge counter-clockwise from the bridge at ll.
        # Delete it while the next one would be inside the circle (ll, rr, cand).
        lcand = base.twin.onext
        if valid(lcand):
            while incircle(ll, rr, P[lcand.dest], P[lcand.onext.dest]) > 0:
                nxt = lcand.onext
                d.delete_edge(lcand)
                lcand = nxt

        # R candidate: first edge clockwise from the bridge at rr.
        rcand = base.oprev
        if valid(rcand):
            while incircle(ll, rr, P[rcand.dest], P[rcand.oprev.dest]) > 0:
                nxt = rcand.oprev
                d.delete_edge(rcand)
                rcand = nxt

        l_ok, r_ok = valid(lcand), valid(rcand)
        if not l_ok and not r_ok:
            break                       # bridge is the upper common tangent

        # Commit whichever candidate's circle does not contain the other one.
        if not l_ok or (r_ok and incircle(P[lcand.dest], ll, rr, P[rcand.dest]) > 0):
            base = d.connect(rcand, base.twin)          # new bridge rcand.dest → ll
        else:
            base = d.connect(base.twin, lcand.twin)     # new bridge rr → lcand.dest

    return d, l_left, r_right
