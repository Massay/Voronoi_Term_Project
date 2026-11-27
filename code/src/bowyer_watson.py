"""Bowyer–Watson incremental Delaunay triangulation (validation oracle #2).

O(n^2): every insertion scans all current triangles for conflicts.

Instead of a finite "super-triangle" (which silently drops thin hull
triangles when it is not large enough), the outside of the convex hull is
covered by *ghost triangles* (a, b, GHOST), one per hull edge. A ghost
triangle is in conflict with a point lying strictly outside that hull edge.
"""
from typing import List, Set, Tuple

from .primitives import Point, incircle, orient

GHOST = None

Triangle = Tuple[int, int, int]


def _normalize(a, b, c):
    """Rotate a triangle so that the ghost vertex (if any) comes last."""
    if a is GHOST:
        return (b, c, a)
    if b is GHOST:
        return (c, a, b)
    return (a, b, c)


def bowyer_watson(points: List[Point]) -> List[Triangle]:
    """Return the Delaunay triangles of `points` as CCW tuples of point ids.

    Points must be distinct. Returns [] if all points are collinear.
    """
    if len(points) < 3:
        return []
    P = {p.id: p for p in points}
    p0, p1 = points[0], points[1]

    # Seed with the first non-collinear triple.
    seed = next((p for p in points[2:] if orient(p0, p1, p) != 0), None)
    if seed is None:
        return []
    a, b, c = (p0.id, p1.id, seed.id) if orient(p0, p1, seed) > 0 else (p1.id, p0.id, seed.id)
    tris: Set[tuple] = {(a, b, c), (b, a, GHOST), (c, b, GHOST), (a, c, GHOST)}

    def in_conflict(t, d: Point) -> bool:
        u, v, w = t
        if w is not GHOST:
            return incircle(P[u], P[v], P[w], d) > 0
        # Ghost triangle on hull edge u→v (hull interior is on the right).
        s = orient(P[u], P[v], d)
        if s != 0:
            return s > 0
        # Collinear with the hull edge: conflict only strictly between u and v.
        return (d.x - P[u].x) * (d.x - P[v].x) + (d.y - P[u].y) * (d.y - P[v].y) < 0

    for p in points:
        if p.id in (a, b, c):
            continue
        bad = [t for t in tris if in_conflict(t, p)]
        cavity_edges = set()
        for u, v, w in bad:
            cavity_edges.update(((u, v), (v, w), (w, u)))
        for t in bad:
            tris.remove(t)
        # Boundary of the cavity: directed edges whose reverse is not in it.
        for u, v in cavity_edges:
            if (v, u) not in cavity_edges:
                tris.add(_normalize(u, v, p.id))

    return [t for t in tris if t[2] is not GHOST]
